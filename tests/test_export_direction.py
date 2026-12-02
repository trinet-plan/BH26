"""acmg_pipeline.export._direction_of_evidence() - directionOfEvidenceProvided
means "for/against pathogenicity", not "for/against the criterion under test".

Found 2026-09-18: a real BS3 line (LDLR c.2575G>A, live run_integrated_validation_64
run) whose literature evidence genuinely established BS3 (benign) raised
check_acmg_semantics()'s ValueError, because this function unconditionally
returned SUPPORTS whenever the established direction matched the criterion
being tested - correct for a pathogenic criterion (PS3 evidence supporting a
PS3 test) but backwards for a benign one (BS3 evidence disputes pathogenicity,
it does not support it). acmg_pipeline.criteria.pp1_bs4_pp4_engine's own
build_evidence_line() already got this right via PATHOGENIC_CODES; export.py's
literature-engine counterpart did not.
"""

import pytest
from ga4gh.va_spec.base.core import Direction

from acmg_pipeline.automated_va_spec import check_acmg_semantics
from acmg_pipeline.criteria.ps3_bs3 import OverallDirection
from acmg_pipeline.export import _direction_of_evidence


@pytest.mark.parametrize("established, criterion, expected", [
    (OverallDirection.PS3, "PS3", Direction.SUPPORTS),
    (OverallDirection.BS3, "BS3", Direction.DISPUTES),
    (OverallDirection.BS3, "PS3", Direction.DISPUTES),
    (OverallDirection.PS3, "BS3", Direction.DISPUTES),
    (OverallDirection.NOT_CLEAR, "PS3", Direction.NEUTRAL),
    (OverallDirection.NOT_CLEAR, "BS3", Direction.NEUTRAL),
])
def test_direction_is_relative_to_pathogenicity(established, criterion, expected):
    assert _direction_of_evidence(established, criterion) == expected


def scored_line(criterion, outcome, direction):
    return {"specifiedBy": {"methodType": criterion},
            "evidenceOutcome": {"primaryCoding": {"code": outcome}},
            "directionOfEvidenceProvided": direction}


@pytest.mark.parametrize("criterion, outcome, direction", [
    ("PS3", "PS3", "supports"),
    ("BS3", "BS3_supporting", "disputes"),
    ("PM2", "PM2_not_met", "neutral"),
])
def test_both_callers_accept_a_line_coded_for_its_own_criterion(criterion, outcome, direction):
    line = scored_line(criterion, outcome, direction)
    check_acmg_semantics(line, criterion)
    check_acmg_semantics(line, criterion, allow_dispute_sibling=True)


@pytest.mark.parametrize("criterion, outcome", [("BS3", "PS3_moderate"), ("PS3", "BS3")])
def test_only_the_literature_check_accepts_the_disputing_sibling(criterion, outcome):
    line = scored_line(criterion, outcome, "disputes")
    check_acmg_semantics(line, criterion, allow_dispute_sibling=True)
    with pytest.raises(ValueError, match=f"methodType/evidenceOutcome mismatch for {criterion}"):
        check_acmg_semantics(line, criterion)


def test_a_sibling_outcome_must_dispute():
    with pytest.raises(ValueError, match="direction/evidenceOutcome mismatch for BS3"):
        check_acmg_semantics(scored_line("BS3", "PS3", "supports"), "BS3", allow_dispute_sibling=True)


def test_the_sibling_allowance_covers_only_ps3_and_bs3():
    with pytest.raises(ValueError, match="methodType/evidenceOutcome mismatch for PM2"):
        check_acmg_semantics(scored_line("PM2", "BA1", "disputes"), "PM2", allow_dispute_sibling=True)
