"""Integrity of test_data/full_criteria_ground_truth.py, the dataset the run_*validation*.py scripts score against."""

from collections import Counter

from acmg_pipeline.classification import ALL_ACMG_CODES, AUTOMATED_CODES, LITERATURE_CODES
from acmg_pipeline.gate import CriterionStatus
from test_data.full_criteria_ground_truth import GROUND_TRUTH


def test_entries_are_well_formed():
    assert len(GROUND_TRUTH) >= 300
    for e in GROUND_TRUTH:
        assert e.criterion in ALL_ACMG_CODES
        assert e.source in ("erepo", "democase")
        assert e.tier in ("A", "B", "C")
        if e.status == CriterionStatus.MET:
            assert e.strength is not None
        if e.status == CriterionStatus.NOT_MET:
            assert e.strength is None


def test_no_duplicate_rows():
    keys = [(e.gene, e.hgvsc, e.criterion, e.source) for e in GROUND_TRUTH]
    assert len(set(keys)) == len(keys)


def test_coverage_of_the_implemented_criteria():
    """PP5/BP6 (ClinVar/reputable-source pass-through) are rarely cited by VCEPs,
    so two of the automated codes may have no entries."""
    covered = {code for code, n in Counter(e.criterion for e in GROUND_TRUTH).items() if n}
    assert LITERATURE_CODES <= covered
    assert "PP4" in covered
    assert len(AUTOMATED_CODES & covered) >= len(AUTOMATED_CODES) - 2
