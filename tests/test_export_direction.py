"""acmg_pipeline.export._direction_of_evidence() - directionOfEvidenceProvided
means "for/against pathogenicity", not "for/against the criterion under test".

Found 2026-09-18: a real BS3 line (LDLR c.2575G>A, live run_integrated_validation_64
run) whose literature evidence genuinely established BS3 (benign) raised
_check_acmg_semantics()'s ValueError, because this function unconditionally
returned SUPPORTS whenever the established direction matched the criterion
being tested - correct for a pathogenic criterion (PS3 evidence supporting a
PS3 test) but backwards for a benign one (BS3 evidence disputes pathogenicity,
it does not support it). acmg_pipeline.criteria.pp1_bs4_pp4_engine's own
build_evidence_line() already got this right via PATHOGENIC_CODES; export.py's
literature-engine counterpart did not.
"""

import pytest
from ga4gh.va_spec.base.core import Direction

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
