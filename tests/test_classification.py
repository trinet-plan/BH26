"""classify(), from_aggregated_judgment() and the 28-code registry."""

import pytest

from acmg_pipeline.classification import (
    ALL_ACMG_CODES, BENIGN_CODES, IMPLEMENTED_CODES, PATHOGENIC_CODES,
    ClassificationCategory, CriterionEvidence, CriterionStatus, Strength,
    classify, from_aggregated_judgment,
)
from acmg_pipeline.literature_common import MatchStatus, PaperContribution, VariantMatchingResult
from acmg_pipeline.constants import STUB_CODES
from acmg_pipeline.criteria import bp5, ps4, segregation, stubs
from acmg_pipeline.criteria.registry import get_criterion_evidence

MATCHED = VariantMatchingResult(match_status=MatchStatus.MATCHED)


def test_pathogenic_and_benign_code_lists_do_not_overlap():
    assert not set(PATHOGENIC_CODES) & set(BENIGN_CODES)


@pytest.mark.parametrize("evidence, expected", [
    ([("PVS1", Strength.VERY_STRONG), ("PM2", Strength.MODERATE)], ClassificationCategory.PATHOGENIC),
    ([("PVS1", Strength.VERY_STRONG)], ClassificationCategory.LIKELY_PATHOGENIC),
    ([], ClassificationCategory.UNCERTAIN_SIGNIFICANCE),
    ([("BS3", Strength.STRONG), ("BP4", Strength.SUPPORTING)], ClassificationCategory.LIKELY_BENIGN),
    ([("BS3", Strength.VERY_STRONG), ("BS4", Strength.VERY_STRONG)], ClassificationCategory.BENIGN),
])
def test_point_score_thresholds(evidence, expected):
    result = classify([CriterionEvidence(code, CriterionStatus.MET, s) for code, s in evidence])
    assert result.category == expected


def test_ba1_forces_benign_but_keeps_the_overridden_evidence_visible():
    result = classify([
        CriterionEvidence("BA1", CriterionStatus.MET, Strength.STAND_ALONE),
        CriterionEvidence("PVS1", CriterionStatus.MET, Strength.VERY_STRONG),
    ])
    assert result.category == ClassificationCategory.BENIGN
    assert result.ba1_override
    assert any(e.code == "PVS1" for e in result.met)


def test_duplicate_evidence_for_one_code_is_rejected():
    with pytest.raises(ValueError):
        classify([
            CriterionEvidence("PS3", CriterionStatus.MET, Strength.STRONG),
            CriterionEvidence("PS3", CriterionStatus.MET, Strength.SUPPORTING),
        ])


def test_one_ps4_paper_is_met_at_supporting():
    judgment = ps4.PS4Judgment(
        variant_matching=MATCHED,
        study_design=ps4.StudyDesign.CASE_CONTROL,
        case_control_data=ps4.CaseControlData(odds_ratio=20.0, p_value=0.0001),
        overall_evidence=ps4.CaseControlEvidence(direction=ps4.CaseControlDirection.PS4,
                                                 rationale="OR=20, p<0.0001"),
    )
    aggregated = ps4.aggregate_multi_paper_results(
        [PaperContribution("31160754", ps4.finalize(judgment, pmid="31160754"))])
    evidence = from_aggregated_judgment(aggregated, "PS4")
    assert evidence.status == CriterionStatus.MET
    assert evidence.strength == Strength.SUPPORTING


def test_evidence_is_met_only_for_the_direction_actually_found():
    judgment = segregation.SegregationJudgment(
        variant_matching=MATCHED,
        families=[segregation.FamilySegregationData(
            family_id="F1", affected_with_variant=3, affected_without_variant=0,
            unaffected_with_variant=0, unaffected_without_variant=2)],
        overall_evidence=segregation.SegregationEvidence(
            direction=segregation.SegregationDirection.PP1, rationale="segregates"),
    )
    aggregated = segregation.aggregate_multi_paper_results(
        [PaperContribution("99999999", segregation.finalize(judgment, pmid="99999999"))])
    assert from_aggregated_judgment(aggregated, "PP1").status == CriterionStatus.MET
    assert from_aggregated_judgment(aggregated, "BS4").status == CriterionStatus.NOT_MET


def test_a_not_clear_aggregate_is_unknown():
    aggregated = ps4.aggregate_multi_paper_results([])
    assert from_aggregated_judgment(aggregated, "PS4").status == CriterionStatus.UNKNOWN


def test_one_bp5_paper_is_met_at_supporting():
    judgment = bp5.BP5Judgment(
        variant_matching=MATCHED,
        alternate_diagnosis_data=bp5.AlternateDiagnosisData(
            alternate_gene="MYBPC3", alternate_variant="c.1224-52G>A",
            phenotype_explained_by_alternate=True),
        overall_evidence=bp5.AlternateBasisEvidence(
            direction=bp5.AlternateBasisDirection.BP5,
            rationale="Phenotype re-attributed to a de novo MYBPC3 variant."),
    )
    aggregated = bp5.aggregate_multi_paper_results(
        [PaperContribution("11112222", bp5.finalize(judgment, pmid="11112222"))])
    evidence = from_aggregated_judgment(aggregated, "BP5")
    assert evidence.status == CriterionStatus.MET
    assert evidence.strength == Strength.SUPPORTING


def test_registry_returns_one_entry_per_code_and_stubs_stay_not_evaluated():
    real = {code: CriterionEvidence(code, CriterionStatus.MET, Strength.SUPPORTING)
            for code in IMPLEMENTED_CODES}
    evidence = [get_criterion_evidence(code, real.get(code)) for code in ALL_ACMG_CODES]

    assert [e.code for e in evidence] == list(ALL_ACMG_CODES)
    assert all(e.status == CriterionStatus.MET for e in evidence if e.code in IMPLEMENTED_CODES)
    assert all(e.status == CriterionStatus.UNKNOWN for e in evidence if e.code in STUB_CODES)
    assert set(classify(evidence).not_evaluated_codes) == STUB_CODES
    assert len(stubs.all_stub_evidence()) == len(STUB_CODES)


def test_registry_rejects_an_implemented_code_without_real_evidence():
    with pytest.raises(ValueError):
        get_criterion_evidence("PS3", None)
