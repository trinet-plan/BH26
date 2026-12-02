"""The per-paper description a curator reads: the LLM's rationale, or why the paper did not count."""

from types import SimpleNamespace

from acmg_pipeline.literature_common import MatchStatus, VariantMatchingResult
from acmg_pipeline.export import _paper_description


def _judgment(rationale, status=MatchStatus.MATCHED, notes=""):
    return SimpleNamespace(
        variant_matching=VariantMatchingResult(match_status=status, notes=notes),
        overall_evidence=SimpleNamespace(rationale=rationale),
    )


def test_the_rationale_is_used_when_there_is_one():
    assert _paper_description(_judgment("Assay shows loss of function.")) == "Assay shows loss of function."


def test_an_unmatched_paper_without_a_rationale_says_why_it_does_not_count():
    """Qwen and GLM leave the rationale empty after an unsuccessful match, as the prompt says."""
    j = _judgment("", MatchStatus.UNSUCCESSFUL, "Only c.2905+1G>C is reported.")
    assert _paper_description(j) == "The target variant was not found in this paper: Only c.2905+1G>C is reported."
    assert _paper_description(_judgment(None, MatchStatus.UNSUCCESSFUL)) == "The target variant was not found in this paper."


def test_a_matched_paper_without_a_rationale_falls_back_to_the_matching_note_or_nothing():
    assert _paper_description(_judgment("  ", notes="matched by protein notation")) == "matched by protein notation"
    assert _paper_description(_judgment("")) is None
