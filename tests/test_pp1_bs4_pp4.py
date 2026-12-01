"""PP4 + PP1/BS4 (ClinGen 2024, Biesecker et al., AJHG 111:24-38).

Three layers, bottom up:
  * pp1_pp4_strength_table.combined_pp1_pp4_strength() - Table 4 as a pure function;
  * pp4_pp1_bs4.evaluate_locus_evidence() - Tables 2/3 point scoring;
  * pp1_bs4_pp4_engine.evaluate() - the glue to classify()/VA-Spec, with its two
    live literature searches and HPO normalization replaced by fakes.
"""

import asyncio

import pytest

from acmg_pipeline import hpo_mondo_extraction, pp1_segregation_search, pp4_literature_search
from acmg_pipeline.classification import CriterionStatus, Strength
from acmg_pipeline.clinical_note import (
    ClinicalFeature, ClinicalNoteExtraction, Family, Proband, ProbandPhenotype, Relative,
)
from acmg_pipeline.constants import PHENOTYPE_SEGREGATION_CODES
from acmg_pipeline.criteria import pp1_bs4_pp4_engine as engine
from acmg_pipeline.criteria.pp1_pp4_strength_table import combined_pp1_pp4_strength
from acmg_pipeline.criteria.pp4_pp1_bs4 import PP4ReferenceRecord, evaluate_locus_evidence
from acmg_pipeline.pp1_segregation_search import SegregationRelative
from conftest import make_variant

S, M, ST = Strength.SUPPORTING, Strength.MODERATE, Strength.STRONG


# ---------------------------------------------------------------------------
# Table 4: combined PP1 + PP4 strength
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("pp1_points, pp4_points, pp1, pp4", [
    # Only one criterion has evidence: its ordinary floor.
    (0.0, 4.0, None, ST),
    (1.0, 0.0, S, None),
    (0.0, 0.0, None, None),
    # The +5.0 cap covers all locus evidence, PP1 alone included: 10.0 floors as 5.0.
    (10.0, 0.0, ST, None),
    # Both contribute (Table 4): the larger raw share gets the larger tier ...
    (1.0, 4.0, S, ST),
    (4.0, 1.0, ST, S),
    # ... and a tie (6.0 capped to 5.0) goes to PP4, evaluated first in Figure 1.
    (3.0, 3.0, S, ST),
    (2.0, 2.0, M, M),  # total 4.0: the combined option, not solo Strong
    (1.0, 2.0, S, M),  # total 3.0: no solo option exists in this bucket
    (2.0, 1.0, M, S),
    (1.0, 1.0, S, S),
    (0.4, 0.4, None, None),  # total 0.8 is below the first bucket
    # Bucket 1.0-1.9 has no both-nonzero split: the minor share rounds down to nothing.
    (0.4, 1.0, None, S),
])
def test_combined_pp1_pp4_strength(pp1_points, pp4_points, pp1, pp4):
    result = combined_pp1_pp4_strength(pp1_points=pp1_points, pp4_points=pp4_points)
    assert (result.pp1, result.pp4) == (pp1, pp4)


def test_combined_pp1_pp4_strength_rejects_negative_points():
    with pytest.raises(ValueError):
        combined_pp1_pp4_strength(pp1_points=-1.0, pp4_points=0.0)


# ---------------------------------------------------------------------------
# Tables 2/3: evaluate_locus_evidence()
# ---------------------------------------------------------------------------

def reference(*, locus_model="heterogeneous", diagnostic_yield=0.70,
              phenotype_hpo=("HP:0000001", "HP:0000002")):
    return PP4ReferenceRecord(
        reference_id="demo", gene="GENE1", phenotype_label="Demo phenotype",
        phenotype_hpo=phenotype_hpo, locus_model=locus_model,
        diagnostic_yield=diagnostic_yield, testing_method="sequencing",
        source_citation="demo source",
    )


def case(*relatives, inheritance="autosomal dominant"):
    return ClinicalNoteExtraction(
        proband=Proband(phenotype=ProbandPhenotype(
            affected_status=True,
            clinical_features=[ClinicalFeature("feature A", "HP:0000001"),
                               ClinicalFeature("feature B", "HP:0000002")],
        )),
        family=Family(inheritance_pattern=inheritance, relatives=list(relatives)),
    )


AFFECTED_CARRIER_SISTER = Relative("sister", affected_status=True, variant_status=True)


def test_pp4_is_scored_without_family_data():
    r = evaluate_locus_evidence(case(), reference(), method_comparable=True)
    assert r.pp4.points == 4.0
    assert r.segregation.pp1_points_raw == 0.0
    assert r.combined_positive_locus_points == 4.0


def test_heterogeneous_locus_adds_pp1_to_pp4_up_to_the_cap():
    r = evaluate_locus_evidence(case(AFFECTED_CARRIER_SISTER), reference(), method_comparable=True)
    assert r.pp4.points == 4.0
    assert r.segregation.pp1_points_raw == 1.0
    assert r.combined_positive_locus_points == 5.0


def test_high_yield_homogeneous_locus_does_not_add_pp1():
    r = evaluate_locus_evidence(case(AFFECTED_CARRIER_SISTER),
                                reference(locus_model="homogeneous", diagnostic_yield=0.958),
                                method_comparable=True)
    assert r.pp4.points == 5.0
    assert r.segregation.pp1_points_raw == 1.0
    assert r.segregation.pp1_points_used == 0.0
    assert r.combined_positive_locus_points == 5.0


def test_clear_dominant_non_segregation_is_bs4():
    r = evaluate_locus_evidence(
        case(Relative("sister", affected_status=True, variant_status=False)),
        reference(), method_comparable=True, low_phenocopy=True)
    assert r.segregation.bs4_met is True
    assert r.bs4_points == -4.0
    assert r.combined_positive_locus_points == 0.0
    assert r.net_locus_points == -4.0


def test_reference_without_hpo_skips_pp4_but_still_scores_segregation():
    r = evaluate_locus_evidence(case(AFFECTED_CARRIER_SISTER), reference(phenotype_hpo=()),
                                method_comparable=True)
    assert r.pp4 is None
    assert r.segregation.pp1_points_raw == 1.0
    assert r.combined_positive_locus_points == 1.0


def test_two_candidate_variants_on_the_allele_halve_the_evidence():
    """Table 2 footnote a and Table 3 footnote b: 0.70/2 floors to 2.0 PP4 points;
    PP1's raw count stays undivided but only half of it is used."""
    r = evaluate_locus_evidence(case(AFFECTED_CARRIER_SISTER), reference(),
                                method_comparable=True, candidate_variants_on_allele=2)
    assert r.pp4.points == 2.0
    assert r.segregation.pp1_points_raw == 1.0
    assert r.segregation.pp1_points_used == 0.5
    assert r.combined_positive_locus_points == 2.5


def test_x_linked_unaffected_carrier_mother_counts_for_pp1():
    """Figure 6: affected brother + affected son + unaffected carrier mother = +3.0.
    The AD/AR parent exclusion (Table 3 footnote a) does not apply here."""
    r = evaluate_locus_evidence(
        case(Relative("brother", affected_status=True, variant_status=True),
             Relative("son", affected_status=True, variant_status=True),
             Relative("mother", affected_status=False, variant_status=True),
             inheritance="x-linked recessive"),
        reference(), method_comparable=True)
    assert r.segregation.pp1_points_raw == 3.0
    assert r.segregation.bs4_met is False
    mother = next(o for o in r.segregation.observations if o.relationship == "mother")
    assert (mother.role, mother.points) == ("PP1", 1.0)


def test_x_linked_unaffected_non_carrier_female_is_not_counted():
    r = evaluate_locus_evidence(
        case(Relative("sister", affected_status=False, variant_status=False),
             inheritance="x-linked recessive"),
        reference(), method_comparable=True)
    assert r.segregation.pp1_points_raw == 0.0
    sister = next(o for o in r.segregation.observations if o.relationship == "sister")
    assert sister.role != "PP1"


# ---------------------------------------------------------------------------
# pp1_bs4_pp4_engine.evaluate()
# ---------------------------------------------------------------------------

class FakeSearches:
    """Stands in for the PP4 diagnostic-yield and PP1/BS4 segregation searches.

    By default neither finds anything, so a note without relatives means
    exactly "no family data" rather than a live PubMed/LLM call.
    """

    def __init__(self):
        self.yield_result = pp4_literature_search.LiteratureYieldResult(found=False, reason="test")
        self.segregation_result = pp1_segregation_search.LiteratureSegregationResult(
            found=False, reason="test")
        self.yield_calls = 0
        self.segregation_calls = 0

    def find_yield(self, yield_fraction, sample_size=100, pmid="99999999", quote=None):
        self.yield_result = pp4_literature_search.LiteratureYieldResult(
            found=True, yield_fraction=yield_fraction, sample_size=sample_size,
            denominator_description="all patients tested with this phenotype",
            pmid=pmid, quote=quote)

    def find_segregation(self, *relatives):
        self.segregation_result = pp1_segregation_search.LiteratureSegregationResult(
            found=True, inheritance_pattern="autosomal dominant", relatives=list(relatives),
            pmid="88888888")

    async def search_diagnostic_yield(self, gene, phenotype_description, **kwargs):
        self.yield_calls += 1
        return self.yield_result

    async def search_family_segregation(self, gene, hgvsc, hgvsp=None, **kwargs):
        self.segregation_calls += 1
        return self.segregation_result


@pytest.fixture
def searches(monkeypatch):
    fake = FakeSearches()

    async def identity(extraction):
        return extraction

    monkeypatch.setattr(hpo_mondo_extraction, "normalize_hpo", identity)
    monkeypatch.setattr(pp4_literature_search, "search_diagnostic_yield", fake.search_diagnostic_yield)
    monkeypatch.setattr(pp1_segregation_search, "search_family_segregation",
                        fake.search_family_segregation)
    return fake


def evaluate(*relatives, diagnosis="some well-studied disease"):
    variant = make_variant({"GENE": "GENE1", "HGVSC": "c.1A>G"})
    note = ClinicalNoteExtraction(
        proband=Proband(phenotype=ProbandPhenotype(affected_status=True)),
        family=Family(inheritance_pattern="autosomal dominant", relatives=list(relatives)),
        diagnosis=diagnosis,
    )
    return asyncio.run(engine.evaluate(variant, note, {}))


def is_(evidence, status, strength=None):
    return evidence.status == status and evidence.strength == strength


def test_no_diagnosis_leaves_pp4_unknown_without_searching(searches):
    searches.find_yield(0.70)
    results = evaluate(diagnosis=None)
    assert searches.yield_calls == 0
    assert all(results[code].status == CriterionStatus.UNKNOWN for code in ("PP4", "PP1", "BS4"))


def test_no_diagnosis_does_not_stop_pp1_from_family_data(searches):
    results = evaluate(AFFECTED_CARRIER_SISTER, diagnosis=None)
    assert results["PP4"].status == CriterionStatus.UNKNOWN
    assert is_(results["PP1"], CriterionStatus.MET, S)


def test_nothing_found_leaves_pp4_unknown(searches):
    results = evaluate()
    assert results["PP4"].status == CriterionStatus.UNKNOWN
    assert results["PP1"].status == CriterionStatus.UNKNOWN


def test_nothing_found_does_not_stop_pp1_from_family_data(searches):
    results = evaluate(AFFECTED_CARRIER_SISTER)
    assert results["PP4"].status == CriterionStatus.UNKNOWN
    assert is_(results["PP1"], CriterionStatus.MET, S)


def test_confirmed_yield_and_a_segregating_sibling(searches):
    """70% -> 4.0 PP4 points plus 1.0 PP1 point, capped at +5. Below the 90%
    homogeneous approximation, so PP1 is not suppressed."""
    searches.find_yield(0.70, pmid="99999999", quote="70 of 100 patients had a pathogenic variant.")
    results = evaluate(AFFECTED_CARRIER_SISTER)
    assert is_(results["PP4"], CriterionStatus.MET, ST)
    assert is_(results["PP1"], CriterionStatus.MET, S)
    assert results["BS4"].status == CriterionStatus.NOT_MET
    assert "auto-extracted via literature search" in results["PP4"].source
    assert "99999999" in results["PP4"].source


def test_high_yield_suppresses_pp1_as_double_counting(searches):
    searches.find_yield(0.958, pmid="22222222")
    results = evaluate(AFFECTED_CARRIER_SISTER)
    assert is_(results["PP4"], CriterionStatus.MET, ST)
    assert results["PP1"].status == CriterionStatus.NOT_MET


def test_pp4_without_family_data_leaves_pp1_and_bs4_unknown(searches):
    searches.find_yield(0.70)
    results = evaluate()
    assert results["PP4"].status == CriterionStatus.MET
    assert results["PP1"].status == CriterionStatus.UNKNOWN
    assert results["BS4"].status == CriterionStatus.UNKNOWN


def test_small_sample_is_flagged_not_blocked(searches):
    searches.find_yield(0.70, sample_size=3, pmid="11111111")
    pp4 = evaluate()["PP4"]
    assert pp4.status == CriterionStatus.MET
    assert "CAUTION" in pp4.source and "n=3" in pp4.source


def test_every_call_searches_again(searches):
    searches.find_yield(0.70)
    evaluate()
    evaluate()
    assert searches.yield_calls == 2


def test_segregation_search_fills_in_missing_family_data(searches):
    searches.find_segregation(SegregationRelative("sister", affected_status=True, variant_status=True))
    assert is_(evaluate()["PP1"], CriterionStatus.MET, S)


def test_segregation_search_is_skipped_when_the_caller_has_relatives(searches):
    searches.find_segregation(SegregationRelative("sister", affected_status=True, variant_status=True))
    evaluate(AFFECTED_CARRIER_SISTER)
    assert searches.segregation_calls == 0


def test_evidence_lines(searches):
    searches.find_yield(0.70)
    met = evaluate(AFFECTED_CARRIER_SISTER)
    variant = make_variant({"GENE": "GENE1", "HGVSC": "c.1A>G"})

    pp4 = engine.build_evidence_line("PP4", met["PP4"], variant)
    assert pp4["specifiedBy"]["methodType"] == "PP4"
    assert pp4["directionOfEvidenceProvided"] == "supports"
    assert pp4["strengthOfEvidenceProvided"]["primaryCoding"]["code"] == "strong"
    assert any(e["name"] == "status" and e["value"] == "met" for e in pp4["extensions"])

    bs4 = engine.build_evidence_line("BS4", met["BS4"], variant)  # NOT_MET
    assert bs4["directionOfEvidenceProvided"] == "neutral"
    assert "strengthOfEvidenceProvided" not in bs4

    unknown = engine.build_evidence_line("PP1", evaluate(diagnosis=None)["PP1"], variant)
    assert unknown["directionOfEvidenceProvided"] == "neutral"
    assert "evidenceOutcome" not in unknown


def test_this_engine_owns_pp1_bs4_pp4():
    """That these codes are implemented, not stubs, is checked in test_main_constants.py."""
    assert PHENOTYPE_SEGREGATION_CODES == {"PP1", "BS4", "PP4"}
