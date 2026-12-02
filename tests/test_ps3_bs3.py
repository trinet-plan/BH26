import unittest

import pytest

from acmg_pipeline.literature_common import MatchStatus, PaperContribution, VariantMatchingResult
from acmg_pipeline.criteria import ps3_bs3


def _judgment(rationale, directions):
    experiments = [
        ps3_bs3.ExperimentExtraction(
            assay_type=f"assay_{i}", experimental_system="cells", readout="readout",
            comparator="wild type", result_direction=d, key_findings=["a measured value of 1.0"],
        )
        for i, d in enumerate(directions)
    ]
    return ps3_bs3.PS3BS3Judgment(
        variant_matching=VariantMatchingResult(match_status=MatchStatus.MATCHED),
        experiments=experiments,
        overall_evidence=ps3_bs3.OverallEvidence(
            direction=ps3_bs3.OverallDirection.PS3, rationale=rationale,
        ),
    )


class ConflictReasoningTests(unittest.TestCase):
    """detect_experiment_conflict() still detects a paper whose extracted experiments
    disagree on direction, but finalize() no longer blanket-forces not_clear - see
    ps3_bs3._conflict_reasoned_in_rationale()'s own docstring for why the original
    "always force not_clear" behavior was itself suppressing a real MET (PTEN
    c.112C>T, ground truth PS3=MET, moderate)."""

    PTEN_C112CT_RATIONALE = (
        "Although VAMP-seq showed p.Pro38Ser has WT-like/enhanced protein "
        "abundance (not a loss-of-stability mechanism), a direct functional "
        "assay demonstrated that this variant drives increased Akt "
        "phosphorylation in the presence of endogenous wild-type PTEN, "
        "consistent with a dominant-negative pathogenic mechanism, and it "
        "is significantly enriched in melanoma. This functional (Akt "
        "phosphorylation) evidence, which most directly assays PTEN "
        "pathway activity, supports a damaging effect (PS3), even though "
        "the abundance assay alone would suggest a benign/normal result."
    )

    def test_detect_experiment_conflict_still_fires_on_mixed_directions(self):
        judgment = _judgment(
            self.PTEN_C112CT_RATIONALE,
            [ps3_bs3.ResultDirection.FUNCTIONALLY_NORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        self.assertTrue(ps3_bs3.detect_experiment_conflict(judgment))

    def test_a_reasoned_rationale_keeps_the_direction_not_forced_to_not_clear(self):
        judgment = _judgment(
            self.PTEN_C112CT_RATIONALE,
            [ps3_bs3.ResultDirection.FUNCTIONALLY_NORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        result = ps3_bs3.finalize(judgment, "PTEN", None, "PS3", pmid="29785012")
        self.assertEqual(result.effective_direction, ps3_bs3.OverallDirection.PS3)
        self.assertTrue(any(h.severity == "caution" for h in result.curator_hints))

    def test_an_unreasoned_rationale_still_forces_not_clear(self):
        """The original failure mode this whole check exists for: the LLM picks one
        direction and never even mentions the conflicting experiment."""
        judgment = _judgment(
            "The Akt phosphorylation assay showed a clear damaging effect, "
            "supporting PS3.",
            [ps3_bs3.ResultDirection.FUNCTIONALLY_NORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        result = ps3_bs3.finalize(judgment, "PTEN", None, "PS3", pmid="29785012")
        self.assertEqual(result.effective_direction, ps3_bs3.OverallDirection.NOT_CLEAR)
        self.assertTrue(any(h.severity == "warning" and "forced to not_clear" in h.message
                            for h in result.curator_hints))
        # The LLM's own call is kept for audit.
        self.assertEqual(judgment.overall_evidence.direction, ps3_bs3.OverallDirection.PS3)

    def test_no_conflict_at_all_is_unaffected(self):
        judgment = _judgment(
            "Both assays showed a clear damaging effect.",
            [ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        self.assertFalse(ps3_bs3.detect_experiment_conflict(judgment))
        result = ps3_bs3.finalize(judgment, "PTEN", None, "PS3", pmid="1")
        self.assertEqual(result.effective_direction, ps3_bs3.OverallDirection.PS3)


_BS3_ANSWER = {
    "variant_matching": {"match_status": "matched", "match_type": "hgvsc", "confidence": "high",
                         "notes": ""},
    "experiments": [{
        "assay_type": "ATPase assay", "experimental_system": "purified protein",
        "readout": "ATPase rate", "comparator": "wild-type protein",
        "result_direction": "functionally_normal",
        "key_findings": ["ATPase rate 98% of wild type (n=4, p=0.71)"],
    }],
    "multiple_assay_types_in_paper": False,
    "single_study_only": True,
    "overall_evidence": {"direction": "BS3", "strength_hint": "not_clear",
                         "rationale": "Activity is comparable to wild type."},
}


def test_ps3_and_bs3_make_one_llm_call_per_paper():
    """PS3 and BS3 share one prompt: each paper is read once and finalized per criterion."""
    import asyncio
    from unittest.mock import AsyncMock, patch

    from acmg_pipeline import literature
    from acmg_pipeline.clinical_note import ClinicalNoteExtraction
    from conftest import make_variant

    texts = {"1": "paper one", "2": "paper two", "3": None, "4": "paper four"}

    async def fetch(mcp, pmid, cache=None):
        return texts[pmid], f"note for {pmid}"

    prompts = []

    async def llm(prompt, cache=None):
        prompts.append(prompt)
        if "paper four" in prompt:
            return {"not": "the schema"}, {"elapsed_sec": 0.0, "prompt_tokens": 1,
                                           "completion_tokens": 1}
        return _BS3_ANSWER, {"elapsed_sec": 0.0, "prompt_tokens": 1, "completion_tokens": 1}

    variant = make_variant({"GENE": "MYH7", "HGVSC": "c.1594T>C", "HGVSP": "p.Ser532Pro"},
                           chrom="14", ref="G")
    with (
        patch.object(literature, "resolve_pmids_for_variant",
                     new=AsyncMock(return_value=(list(texts), "erepo"))),
        patch.object(literature, "fetch_full_text", new=fetch),
        patch.object(literature, "call_llm_for_judgment", new=llm),
    ):
        results = asyncio.run(literature.judge_variant_from_shared_input(
            variant, ClinicalNoteExtraction(), object(), object(), criteria=("PS3", "BS3")))

    # Three papers have text; paper 3 has none and is never sent to the LLM.
    assert len(prompts) == 3
    assert len(set(prompts)) == 3
    for code in ("PS3", "BS3"):
        contributions = results[code].contributions
        # Paper 4's answer did not parse: dropped for both criteria, as before.
        assert [c.pmid for c in contributions] == ["1", "2", "3"]
        placeholder = contributions[2].result
        assert placeholder.judgment.variant_matching.match_status == MatchStatus.UNSUCCESSFUL
        assert placeholder.effective_direction == ps3_bs3.OverallDirection.NOT_CLEAR
    # Both criteria judged the same answer, so they agree about every paper.
    assert results["PS3"].contributions[0].result.judgment is results["BS3"].contributions[0].result.judgment
    assert results["BS3"].aggregated_direction == ps3_bs3.OverallDirection.BS3
    assert results["PS3"].aggregated_direction == ps3_bs3.OverallDirection.BS3


def test_from_aggregated_judgment_does_not_count_an_unmatched_paper():
    """An unsuccessful-match paper is not relevant evidence, whatever its direction says."""
    from acmg_pipeline import gate
    from acmg_pipeline.classification import CriterionStatus, Strength, from_aggregated_judgment
    from acmg_pipeline.literature_common import AggregatedJudgment, FinalResult, PaperContribution

    def contribution(pmid, status):
        judgment = _judgment("Both assays showed a clear damaging effect.",
                             [ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL])
        judgment.variant_matching = VariantMatchingResult(match_status=status)
        return PaperContribution(pmid, FinalResult(judgment, [], ps3_bs3.OverallDirection.PS3))

    aggregated = AggregatedJudgment(
        [contribution("1", MatchStatus.MATCHED), contribution("2", MatchStatus.UNSUCCESSFUL)],
        ps3_bs3.OverallDirection.PS3, [])
    evidence = from_aggregated_judgment(aggregated, "PS3")

    assert gate.MatchStatus is MatchStatus
    assert evidence.status == CriterionStatus.MET
    assert evidence.source == "llm_pipeline:PMID1"
    assert evidence.strength == Strength.SUPPORTING  # one paper, not two


def _experiment(direction="functionally_abnormal", assay="ERK Activation Assay", *key_findings):
    return {"assay_type": assay, "experimental_system": "HEK293T", "readout": "readout",
            "comparator": "WT", "result_direction": direction, "key_findings": list(key_findings)}


def _from_json(*experiments, direction="PS3", rationale="test", match_status="matched",
               multiple_assays=False):
    """Parse an LLM answer the way the pipeline does."""
    return ps3_bs3.PS3BS3Judgment.from_json({
        "variant_matching": {"match_status": match_status},
        "experiments": list(experiments),
        "multiple_assay_types_in_paper": multiple_assays,
        "single_study_only": True,
        "overall_evidence": {"direction": direction, "rationale": rationale},
    })


def _messages(result):
    return [h.message for h in result.curator_hints]


def test_from_json_parses_a_minimal_answer():
    judgment = _from_json(_experiment())
    assert judgment.variant_matching.match_status == MatchStatus.MATCHED
    assert judgment.overall_evidence.direction == ps3_bs3.OverallDirection.PS3
    assert len(judgment.experiments) == 1


def test_from_json_strips_parenthesised_glosses():
    """gemma-4 wrote 'PS3(damaging)' and 'functionally_abnormal(gain-of-function)'."""
    judgment = _from_json(_experiment("functionally_abnormal(gain-of-function)"), direction="PS3(damaging)")
    assert judgment.overall_evidence.direction == ps3_bs3.OverallDirection.PS3
    assert judgment.experiments[0].result_direction.value == "functionally_abnormal"


def test_from_json_accepts_a_bare_string_variant_matching():
    """It used to crash with "string indices must be integers" (MYH7/PTEN run)."""
    judgment = ps3_bs3.PS3BS3Judgment.from_json({
        "variant_matching": "matched", "experiments": [_experiment()],
        "overall_evidence": {"direction": "PS3", "rationale": "test"},
    })
    assert judgment.variant_matching.match_status == MatchStatus.MATCHED


def test_an_approved_assay_and_a_single_study_are_both_hinted():
    result = ps3_bs3.finalize(_from_json(_experiment()), gene="RIT1", vcep_name="RASopathy VCEP",
                              criterion="PS3")
    assert any("matches an approved assay" in m for m in _messages(result))
    assert any("single study only" in m for m in _messages(result))


def test_an_unapproved_assay_is_warned_about():
    judgment = _from_json(_experiment(assay="totally unknown assay type"))
    result = ps3_bs3.finalize(judgment, gene="RIT1", vcep_name="RASopathy VCEP", criterion="PS3")
    assert any("did not match any" in m for m in _messages(result))


def test_bs3_where_the_vcep_does_not_apply_it_is_warned_about():
    judgment = _from_json(_experiment(), direction="BS3")
    result = ps3_bs3.finalize(judgment, gene="RIT1", vcep_name="RASopathy VCEP", criterion="BS3")
    assert any("BS3 itself is not applicable" in m for m in _messages(result))


def test_an_unmatched_paper_gets_no_hints():
    judgment = _from_json(direction="not_clear", match_status="unsuccessful")
    result = ps3_bs3.finalize(judgment, gene="RIT1", vcep_name="RASopathy VCEP", criterion="PS3")
    assert result.curator_hints == []


def test_a_narrative_that_contradicts_the_labels_forces_not_clear():
    """Second PTEN misjudgment (2026-09-15): both experiments labelled abnormal, but the
    rationale itself reports WT-like abundance."""
    judgment = _from_json(
        _experiment("functionally_abnormal", "VAMP-seq (steady-state protein abundance)"),
        _experiment("functionally_abnormal", "Akt phosphorylation assay"),
        rationale=("The variant p.Pro38Ser was explicitly tested using VAMP-seq, showing a "
                   "WT-like abundance score (1.14), and a functional assay demonstrating a "
                   "dominant negative effect through increased Akt phosphorylation."),
        multiple_assays=True,
    )
    assert not ps3_bs3.detect_experiment_conflict(judgment)
    assert ps3_bs3.detect_narrative_categorical_mismatch(judgment)
    result = ps3_bs3.finalize(judgment, gene="PTEN", vcep_name=None, criterion="PS3")
    assert result.effective_direction == ps3_bs3.OverallDirection.NOT_CLEAR


def test_a_definitive_call_with_no_experiments_forces_not_clear():
    """TP53 misjudgment: the data was only in supplementary material, yet the LLM said PS3."""
    judgment = _from_json(
        rationale="Although the specific Z-score for K292R is in the supplementary data, the "
                  "paper's methodology supports a damaging effect.",
        match_status="heuristic",
    )
    assert ps3_bs3.detect_empty_experiments_with_definitive_direction(judgment)
    result = ps3_bs3.finalize(judgment, gene="TP53", vcep_name=None, criterion="PS3")
    assert result.effective_direction == ps3_bs3.OverallDirection.NOT_CLEAR
    assert any("no concrete supporting experiment" in m for m in _messages(result))


def test_negated_wild_type_wording_is_not_read_as_a_normal_result():
    """Real TP53 run: 'lack WT-like activity' is a loss of function. Without any number
    the no-quantitative-evidence check catches it instead."""
    judgment = _from_json(
        _experiment("functionally_abnormal", "Pooled screen (Nutlin-3)",
                    "The screen identifies alleles that interfere with p53 function "
                    "(dominant-negative) or lack function (loss-of-function)."),
        _experiment("functionally_abnormal", "Pooled screen (Etoposide)",
                    "The screen identifies alleles that lack WT-like activity (loss-of-function)."),
        rationale="The target variant K292R is part of this comprehensive functional dataset "
                  "showing loss of function/dominant-negative activity.",
        match_status="heuristic",
        multiple_assays=True,
    )
    assert not ps3_bs3.detect_narrative_categorical_mismatch(judgment)
    assert ps3_bs3.detect_no_quantitative_evidence(judgment)
    result = ps3_bs3.finalize(judgment, gene="TP53", vcep_name="TP53 VCEP", criterion="PS3")
    assert result.effective_direction == ps3_bs3.OverallDirection.NOT_CLEAR


@pytest.mark.parametrize("finding", [
    # MYH7 (S532P/+ mice)
    "S532P/+ mice had lower developed pressure at 31 and 35 μL balloon volumes than controls.",
    # PTEN p.Pro38Ser
    "p.Pro38Ser had a slightly higher abundance score than WT (1.14)",
])
def test_variant_specific_numbers_count_as_quantitative_evidence(finding):
    judgment = _from_json(_experiment("functionally_abnormal", "assay", finding), multiple_assays=True)
    assert not ps3_bs3.detect_no_quantitative_evidence(judgment)


def _finalized(direction, result_direction, finding):
    judgment = _from_json(_experiment(result_direction, "assay", finding), direction=direction)
    return ps3_bs3.finalize(judgment, gene="MYH7", vcep_name="Cardiomyopathy VCEP", criterion=direction)


def test_aggregation_with_no_usable_paper_is_not_clear():
    unmatched = ps3_bs3.finalize(_from_json(direction="not_clear", match_status="unsuccessful"),
                                 gene="X", vcep_name=None, criterion="PS3")
    aggregated = ps3_bs3.aggregate_multi_paper_results([PaperContribution("11111111", unmatched)])
    assert aggregated.aggregated_direction == ps3_bs3.OverallDirection.NOT_CLEAR
    assert any("None of the" in h.message for h in aggregated.aggregation_hints)


def test_aggregation_of_one_two_and_conflicting_papers():
    ps3 = _finalized("PS3", "functionally_abnormal", "lower developed pressure at 31 and 35 uL")
    bs3 = _finalized("BS3", "functionally_normal", "activity was 98% of wild-type (p=0.6)")

    def aggregate(*pairs):
        result = ps3_bs3.aggregate_multi_paper_results([PaperContribution(p, r) for p, r in pairs])
        return result.aggregated_direction, [h.message for h in result.aggregation_hints]

    direction, hints = aggregate(("23313350", ps3))
    assert direction == ps3_bs3.OverallDirection.PS3
    assert any("Only 1 of 1 paper" in m for m in hints)

    direction, hints = aggregate(("23313350", ps3), ("99999999", ps3))
    assert direction == ps3_bs3.OverallDirection.PS3
    assert any("2 independent papers agree" in m for m in hints)

    direction, hints = aggregate(("23313350", ps3), ("88888888", bs3))
    assert direction == ps3_bs3.OverallDirection.NOT_CLEAR
    assert any("23313350=PS3" in m and "88888888=BS3" in m for m in hints)


if __name__ == "__main__":
    unittest.main()
