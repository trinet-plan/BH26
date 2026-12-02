"""Canonical ACMG criterion groups and the pipeline's three assessment states."""

from __future__ import annotations

from enum import Enum


PATHOGENIC_CODES = (
    "PVS1", "PS1", "PS2", "PS3", "PS4", "PM1", "PM2", "PM3", "PM4",
    "PM5", "PM6", "PP1", "PP2", "PP3", "PP4", "PP5",
)
BENIGN_CODES = ("BA1", "BS1", "BS2", "BS3", "BS4", "BP1", "BP2", "BP3", "BP4", "BP5", "BP6", "BP7")
ALL_ACMG_CODES = PATHOGENIC_CODES + BENIGN_CODES

# The VEP consequence terms of a canonical (+/-1,2) splice-site change: PVS1's
# splice branch, the NMD rule and the splice-default provider all key on them.
CANONICAL_SPLICE_CONSEQUENCES = frozenset({"splice_donor_variant", "splice_acceptor_variant"})

# The literature workflow deliberately owns only these four criteria. The
# remaining historical literature criteria remain explicit UNKNOWN stubs.
# BP5 ("alternate molecular basis") joined 2026-09-22 via
# acmg_pipeline.criteria.bp5 - it reuses the same PMID-fetch + LLM-judgment
# infrastructure PS3/BS3/PS4 already have (see that module's own docstring
# for why PM3/BP2, the other two remaining stubs, could NOT be automated the
# same way: they need case-level trans/cis phasing data no provider in this
# pipeline has access to).
LITERATURE_CODES = frozenset({"PS3", "BS3", "PS4", "BP5"})
AUTOMATED_CODES = frozenset({
    "PVS1", "PS1", "PM1", "PM2", "PM4", "PM5", "PP2", "PP3", "PP5",
    "BA1", "BS1", "BS2", "BP1", "BP3", "BP4", "BP6", "BP7",
})
# Connected 2026-09-17 via acmg_pipeline.criteria.pp1_bs4_pp4_engine (the
# ClinGen 2024 PP4+PP1/BS4 Bayesian-points evaluator pulled in from
# r-kobayashi's pp4_pp1_bs4 branch, see that module's own docstring). Real
# evidence for these 3 requires a diagnostic-yield statistic that
# acmg_pipeline.pp4_literature_search finds via a live PubMed+LLM search -
# with no diagnosis to search for, or nothing confirmed found, they
# correctly evaluate to UNKNOWN, the same "honest gap" behavior every
# other unimplemented code already uses, so keeping them in
# IMPLEMENTED_CODES (as opposed to STUB_CODES) does not overstate today's
# real coverage.
PHENOTYPE_SEGREGATION_CODES = frozenset({"PP1", "BS4", "PP4"})
# Connected 2026-09-19 via acmg_pipeline.criteria.ps2_pm6 - a rule-based
# evaluator (no literature/LLM call) over ClinicalNoteExtraction.de_novo,
# the exact fields that dataclass's own docstring names as "exactly the
# data PS2 ... and PM6 ... need". See ps2_pm6.py's own module docstring.
DE_NOVO_CODES = frozenset({"PS2", "PM6"})
IMPLEMENTED_CODES = LITERATURE_CODES | AUTOMATED_CODES | PHENOTYPE_SEGREGATION_CODES | DE_NOVO_CODES
STUB_CODES = frozenset(ALL_ACMG_CODES) - IMPLEMENTED_CODES
AUTOMATED_CRITERIA = tuple(code for code in ALL_ACMG_CODES if code in AUTOMATED_CODES)


# ACMG/AMP 2015 evidence strengths. Internally they are written with an underscore
# ("very_strong", "stand_alone", as in acmg_pipeline.classification.Strength); GA4GH's own
# ACMG coding, which VA-Spec lines carry, writes "very strong" and "standalone".
# "standalone" is accepted as an internal spelling too.
STRENGTH_TO_GA4GH = {
    "stand_alone": "standalone",
    "standalone": "standalone",
    "very_strong": "very strong",
    "strong": "strong",
    "moderate": "moderate",
    "supporting": "supporting",
}
# GA4GH code -> internal strength. Written out rather than inverted from the map above: two
# internal spellings share "standalone", and an inversion would pick whichever came last.
# The internal spellings are accepted as well, so a line that carries "very_strong" is read
# rather than rejected.
_INTERNAL_STRENGTH = {
    "standalone": "stand_alone",
    "stand_alone": "stand_alone",
    "very strong": "very_strong",
    "very_strong": "very_strong",
    "strong": "strong",
    "moderate": "moderate",
    "supporting": "supporting",
}
# The graded strengths, weakest first (stand-alone is not on this scale).
STRENGTH_ORDER = {"supporting": 1, "moderate": 2, "strong": 3, "very_strong": 4}


def default_strength(code: str) -> str:
    """The ACMG/AMP 2015 default strength of one criterion code.

    The prefix rule covers all 28 codes, so it is derived rather than listed.
    """
    if code == "PVS1":
        return "very_strong"
    if code == "BA1":
        return "stand_alone"
    return {"PS": "strong", "BS": "strong", "PM": "moderate",
            "PP": "supporting", "BP": "supporting"}[code[:2]]


DEFAULT_STRENGTH = {code: default_strength(code) for code in ALL_ACMG_CODES}


def outcome_code(code: str, strength: str) -> str:
    """The ACMG outcome code for a met criterion: the bare code at its default strength.

    "PP1_supporting" is not a legal code, because supporting is what plain PP1 already means;
    any other strength is a suffix ("PVS1_strong").
    """
    return code if strength == default_strength(code) else f"{code}_{strength}"


def internal_strength(code: str) -> str | None:
    """The internal strength for a GA4GH (or internal) strength code, or None if unknown."""
    return _INTERNAL_STRENGTH.get(code)


class CriterionStatus(str, Enum):
    """Every criterion is either applied, ruled out, or explicitly unknown."""

    MET = "met"
    NOT_MET = "not_met"
    UNKNOWN = "unknown"
