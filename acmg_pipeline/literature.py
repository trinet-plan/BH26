"""
literature.py
Per-paper literature judgment for PS3/BS3, PS4, PP1/BS4 and BP5: finding the
papers (resolve_pmids_for_variant()), reading each one with the LLM
(judge_single_paper()) and aggregating them per criterion (judge_variant()).

Reuses the connection pattern from mcp_sample_multi.py (PubMed MCP + an
OpenAI-compatible client) as-is, and wires together the following:

  Given a PMID
    -> fetch full text via PubMed MCP (acmg_pipeline.pubmed.fetch_full_text())
    -> build the prompt via criteria.ps3_bs3.build_prompt()
    -> send it to gemma-4 (vLLM) and get structured JSON output back
    -> parse it with PS3BS3Judgment.from_json()
    -> run criteria.ps3_bs3.finalize() to attach the approved-assay
       cross-check and human-curator hints
    -> display and log the result, and compare against ground truth if known

[Important note]
  This script assumes reachability to the vLLM server (VLLM_BASE_URL)
  and the PubMed MCP server (pubmed.mcp.claude.com). Neither is reachable
  from the development sandbox, so actual runtime verification has to happen
  in the user's own environment (see the design doc appendix on known
  network-allowlist constraints).

[Requirements]
  pip install mcp openai
"""

import asyncio
import json
import types

from mcp import ClientSession

from acmg_pipeline.criteria import ps3_bs3 as ps3bs3_mod
from acmg_pipeline.criteria import ps4 as ps4_mod
from acmg_pipeline.criteria import bp5 as bp5_mod
from acmg_pipeline.criteria import segregation as seg_mod
from acmg_pipeline.literature_common import (
    PaperContribution, AggregatedJudgment, FinalResult, CuratorHint,
    MatchStatus, VariantMatchingResult,
)
from acmg_pipeline.gate import ERepoClient, _prompt_equivalents
from acmg_pipeline.classification import LITERATURE_CODES
from acmg_pipeline.api_input import ApiCaseInput
from acmg_pipeline import hpo_mondo_extraction
from acmg_pipeline.clinical_note import ClinicalNoteExtraction, extract_clinical_note
from acmg_pipeline.inputs import empty_clinical_note
from acmg_pipeline.vcf_record import VariantRecord
from acmg_pipeline.concurrency import run_bounded
from acmg_pipeline.llm_client import chat_json
from acmg_pipeline.pubmed import fetch_full_text, search_candidate_pmids
from acmg_pipeline.run_log import log, paper_block, show

# ---------------------------------------------------------------------------
# Judgment engines: one per criterion family (PS3/BS3, PS4, PP1/BS4)
# ---------------------------------------------------------------------------
#
# Added 2026-09-15 alongside ps4_judgment.py / segregation_judgment.py. Each
# criterion family has its own extraction schema, prompt, and finalize()
# safety nets, but judge_single_paper()/judge_variant() below don't need to
# know any of that - they just need, for whichever family is running: how
# to build a prompt, how to parse the LLM's JSON, how to finalize one
# paper's judgment, and how to aggregate multiple papers. A JudgmentEngine
# bundles exactly those four functions so the same judge_single_paper()/
# judge_variant() work for all three families unmodified.
#
# The call site (judge_single_paper) always calls finalize(judgment, gene=,
# vcep_name=, criterion=, pmid=): PS3/BS3's own finalize() needs all of them
# (for the approved-assay cross-check) and takes them directly. PS4/PP1/BS4/
# BP5's finalize() only takes (judgment, pmid=...), so _paper_only() drops
# the rest for them.

def _paper_only(finalize):
    return lambda judgment, *, pmid, **_context: finalize(judgment, pmid=pmid)


class JudgmentEngine:
    def __init__(self, name, build_prompt, from_json, finalize, aggregate, not_clear):
        self.name = name
        self.build_prompt = build_prompt
        self.from_json = from_json
        self.finalize = finalize
        self.aggregate = aggregate
        # This engine's own "no confident direction" Enum member (e.g.
        # OverallDirection.NOT_CLEAR) - needed by judge_single_paper() to
        # build a placeholder contribution when full text can't be fetched
        # at all (see the full_text-unavailable branch below), so that
        # PMID's "why it was never evaluated" reason still shows up in the
        # aggregated EvidenceLine's curator hints instead of the PMID
        # silently vanishing.
        self.not_clear = not_clear


PS3BS3_ENGINE = JudgmentEngine(
    name="PS3/BS3",
    build_prompt=ps3bs3_mod.build_prompt,
    from_json=ps3bs3_mod.PS3BS3Judgment.from_json,
    finalize=ps3bs3_mod.finalize,
    aggregate=ps3bs3_mod.aggregate_multi_paper_results,
    not_clear=ps3bs3_mod.OverallDirection.NOT_CLEAR,
)

PS4_ENGINE = JudgmentEngine(
    name="PS4",
    build_prompt=ps4_mod.build_prompt,
    from_json=ps4_mod.PS4Judgment.from_json,
    finalize=_paper_only(ps4_mod.finalize),
    aggregate=ps4_mod.aggregate_multi_paper_results,
    not_clear=ps4_mod.CaseControlDirection.NOT_CLEAR,
)

SEGREGATION_ENGINE = JudgmentEngine(
    name="PP1/BS4",
    build_prompt=seg_mod.build_prompt,
    from_json=seg_mod.SegregationJudgment.from_json,
    finalize=_paper_only(seg_mod.finalize),
    aggregate=seg_mod.aggregate_multi_paper_results,
    not_clear=seg_mod.SegregationDirection.NOT_CLEAR,
)

BP5_ENGINE = JudgmentEngine(
    name="BP5",
    build_prompt=bp5_mod.build_prompt,
    from_json=bp5_mod.BP5Judgment.from_json,
    finalize=_paper_only(bp5_mod.finalize),
    aggregate=bp5_mod.aggregate_multi_paper_results,
    not_clear=bp5_mod.AlternateBasisDirection.NOT_CLEAR,
)

ENGINE_BY_CRITERION = {
    "PS3": PS3BS3_ENGINE, "BS3": PS3BS3_ENGINE,
    "PS4": PS4_ENGINE,
    "PP1": SEGREGATION_ENGINE, "BS4": SEGREGATION_ENGINE,
    "BP5": BP5_ENGINE,
}

# ---------------------------------------------------------------------------
# LLM call + JSON extraction
# ---------------------------------------------------------------------------

# Which LLM backend every module downstream of this one talks to (PS3/BS3/
# PS4, PP4/PP1 literature search, MONDO resolution, ...) is decided in one
# place now - acmg_pipeline.llm_client - via LLM_PROVIDER in .env. Default
# stays this project's original self-hosted vLLM server; set
# LLM_PROVIDER=claude (plus ANTHROPIC_API_KEY) to switch to Claude instead,
# see that module's own docstring. Every request goes through that module's async
# gateway (chat_json() and friends); its client is made on first use, not at import.

JUDGMENT_SYSTEM_PROMPT = (
    "You are an assistant supporting a clinical genetics "
    "curator. Output only the JSON as instructed, with no "
    "other explanatory text."
)


async def call_llm_for_judgment(prompt: str, cache=None) -> tuple[dict, dict]:
    """
    Sends the prompt to the configured LLM through llm_client.chat_json() (the
    one async gateway) and gets structured JSON output back.
    Returns (parsed JSON, raw API response stats).

    `cache`, when passed (an acmg_pipeline.llm_cache.DiskBackedLLMCache or
    anything with the same dict protocol), is checked first keyed on
    (model, prompt) - see that module's own docstring for why freezing one
    sampled answer per prompt is an acceptable tradeoff here (opt-in,
    validation/development reruns, not production curator-facing use). A
    cache hit returns instantly with elapsed_sec=0.0 and a cache_hit=True
    marker in stats so callers/logs can tell it apart from a fresh call.
    """
    return await chat_json(JUDGMENT_SYSTEM_PROMPT, prompt, cache=cache)


# ---------------------------------------------------------------------------
# Main function tying the whole flow together
# ---------------------------------------------------------------------------
#
# Restructured 2026-09-15 to support multiple papers per variant, in
# response to a design gap the user pointed out: the original version only
# ever looked at one PMID per variant, whereas a real ClinGen classification
# typically cites several papers for a single criterion (e.g., 4 PMIDs for
# RUNX1 c.601C>T, seen during design doc section 9). judge_single_paper()
# now handles exactly one paper and returns a PaperContribution (or None if
# that paper could not be used at all); judge_variant() calls it once per
# PMID and then runs aggregate_multi_paper_results() over the results.

class _PaperOutcome:
    """What reading one paper produced, before any criterion-specific finalize().

    Exactly one of these holds: `unavailable_note` (no text could be fetched),
    `judgment` (the parsed LLM answer), or neither (the LLM call or the parse
    failed - the paper contributes nothing).
    """

    def __init__(self, judgment=None, unavailable_note: str | None = None):
        self.judgment = judgment
        self.unavailable_note = unavailable_note


async def judge_single_paper(
    engine: JudgmentEngine,
    mcp: ClientSession,
    pmid: str,
    gene: str,
    hgvsc: str,
    hgvsp: str,
    equivalents: list[str],
    vcep_name: str | None,
    criterion: str,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
    paper_outcomes: dict | None = None,
) -> PaperContribution | None:
    """Judge one paper for one criterion: read it (fetch, prompt, LLM, parse), then finalize.

    `paper_outcomes`, when passed, is a per-job dict that remembers what reading each paper
    produced, keyed by engine and paper. Two criteria that share an engine (PS3 and BS3 share
    one prompt) then read the paper once and only finalize it separately - one LLM call per
    paper, and both criteria judge the same answer instead of two independent samples.

    Everything this paper prints and logs is written as one block when it is done.

    [Concurrent criteria share one read]
      The dict holds the read as a Task, stored before its first await, so when PS3 and BS3
      judge the same paper at the same time the second one waits for the first one's read
      instead of missing the entry and calling the LLM again. The read's own lines go to the
      block of the paper that started it, as they did when the criteria ran one after another.
      The waiter is shielded: one criterion being cancelled does not cancel a read another
      one is waiting for. Whoever owns the dict settles what is left in it
      (_settle_reads(), see judge_variant_from_shared_input()).
    """
    with paper_block():
        show(f"\n--- PMID:{pmid} [{criterion}] ---")
        if paper_outcomes is None:
            outcome = await _read_paper(engine, mcp, pmid, gene, hgvsc, hgvsp, equivalents,
                                        full_text_cache=full_text_cache, llm_cache=llm_cache)
        else:
            key = (engine.name, pmid, gene, hgvsc, hgvsp)
            reading = paper_outcomes.get(key)
            if reading is None:
                reading = paper_outcomes[key] = asyncio.ensure_future(_read_paper(
                    engine, mcp, pmid, gene, hgvsc, hgvsp, equivalents,
                    full_text_cache=full_text_cache, llm_cache=llm_cache,
                    fetch_turns=paper_outcomes))
            else:
                show(f"  [reused] PMID:{pmid} was already read for {engine.name} in this job - no new LLM call")
            outcome = await asyncio.shield(reading)
        return _finalize_paper(engine, outcome, pmid, gene, vcep_name, criterion)


async def _settle_reads(paper_outcomes: dict) -> None:
    """Cancel and wait out every read in `paper_outcomes` that is still running.

    Only matters on a failure or cancellation: on success every read has been awaited by
    the paper that needed it. Nothing is left running on the job's PubMed session after the
    caller returns.
    """
    pending = [task for task in paper_outcomes.values() if isinstance(task, asyncio.Future)]
    for task in pending:
        if not task.done():
            task.cancel()
    await asyncio.gather(*pending, return_exceptions=True)


async def _fetch_in_turn(mcp: ClientSession, pmid: str, full_text_cache, fetch_turns: dict | None):
    """fetch_full_text(), one fetch of a given paper at a time per job when there is a cache.

    PS4 and BP5 read the same papers as PS3, with their own prompts. Run one after another,
    the first fetch of a paper filled the full-text cache and the later ones were cache hits
    (their note says so, and with a cache that keeps failures an unreadable paper's note
    reaches the output). Run concurrently, they would all miss. Taking turns per paper - in
    the order the reads started, which is the criteria order - gives each fetch exactly what
    it saw when the criteria ran sequentially. Different papers still fetch concurrently.
    """
    if full_text_cache is None or fetch_turns is None:
        return await fetch_full_text(mcp, pmid, cache=full_text_cache)
    turn = fetch_turns.get(("full_text", pmid))
    if turn is None:
        turn = fetch_turns[("full_text", pmid)] = asyncio.Lock()
    async with turn:
        return await fetch_full_text(mcp, pmid, cache=full_text_cache)


async def _read_paper(
    engine: JudgmentEngine,
    mcp: ClientSession,
    pmid: str,
    gene: str,
    hgvsc: str,
    hgvsp: str,
    equivalents: list[str],
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
    fetch_turns: dict | None = None,
) -> _PaperOutcome:
    """Fetch the paper, build the engine's prompt, call the LLM and parse its answer."""
    full_text, note = await _fetch_in_turn(mcp, pmid, full_text_cache, fetch_turns)
    show(f"[Full text] {note}")
    if not full_text:
        show(f"  -> Full text unavailable; PMID:{pmid} contributes no evidence (skipping the LLM call)")
        return _PaperOutcome(unavailable_note=note)

    # engine.build_prompt() takes (variant, clinical_note, full_text) as of
    # h.muroda's 2026-09-16 "unify criterion input interfaces" refactor
    # (ps3_bs3.py/ps4.py/segregation.py all match this now) - this function
    # only has the already-flattened gene/hgvsc/hgvsp/equivalents (its own
    # signature predates that refactor and several callers, e.g.
    # run_validation_64.py, only ever have those flat values, not a real
    # VariantRecord/ClinicalNoteExtraction), so a minimal VariantRecord is
    # reconstructed here rather than threading a real one through every
    # caller. EQUIVALENTS is stored in INFO because variant_identity()
    # (which every build_prompt() calls) reads it from there - without it,
    # protein-equivalent notation matching within a paper would be lost.
    variant = VariantRecord(
        chrom="", pos=1, id="", ref="", alt="", qual="", filter="",
        info={"GENE": gene, "HGVSC": hgvsc, "HGVSP": hgvsp, "EQUIVALENTS": equivalents},
    )
    prompt = engine.build_prompt(variant, empty_clinical_note(), full_text)
    log(f"--- Prompt (first 1000 chars) ---\n{prompt[:1000]}")

    try:
        raw_json, stats = await call_llm_for_judgment(prompt, cache=llm_cache)
    except Exception as e:
        show(f"  -> Error during the LLM call / JSON parsing: {e}")
        return _PaperOutcome()

    cache_note = " [llm_cache hit - no LLM call made]" if stats.get("cache_hit") else ""
    wait = stats.get("wait_sec") or 0.0
    wait_note = f" (after {wait:.1f}s waiting for an LLM slot)" if wait >= 0.5 else ""
    show(f"[LLM response] {stats['elapsed_sec']:.1f}s{wait_note}, "
         f"prompt={stats['prompt_tokens']}tok, completion={stats['completion_tokens']}tok{cache_note}")
    log(f"--- Raw LLM JSON ---\n{json.dumps(raw_json, ensure_ascii=False, indent=2)}")

    try:
        judgment = engine.from_json(raw_json)
    except Exception as e:
        show(f"  -> Failed to parse the structured output: {e} (the LLM may not have followed the schema)")
        show(f"     Raw JSON (first 500 chars): {json.dumps(raw_json, ensure_ascii=False)[:500]}")
        return _PaperOutcome()
    return _PaperOutcome(judgment=judgment)


def _finalize_paper(
    engine: JudgmentEngine,
    outcome: _PaperOutcome,
    pmid: str,
    gene: str,
    vcep_name: str | None,
    criterion: str,
) -> PaperContribution | None:
    """Turn what reading a paper produced into this criterion's PaperContribution."""
    if outcome.unavailable_note is not None:
        note = outcome.unavailable_note
        # Still return a PaperContribution (not None) so this PMID and the
        # reason it could never be evaluated survive into the aggregation
        # and the VA-Spec output's curatorHints, instead of silently
        # vanishing. match_status=UNSUCCESSFUL keeps it correctly excluded
        # from the "relevant" (usable-evidence) set in aggregate_multi_
        # paper_results, so it never counts toward direction agreement or
        # the paper-count strength heuristic - it only adds a record of
        # "this paper was cited but could not be read."
        placeholder_judgment = types.SimpleNamespace(
            variant_matching=VariantMatchingResult(match_status=MatchStatus.UNSUCCESSFUL, notes=note),
            overall_evidence=types.SimpleNamespace(direction=engine.not_clear, rationale=note),
        )
        result = FinalResult(
            judgment=placeholder_judgment,
            curator_hints=[CuratorHint("info", f"Full text could not be obtained for PMID:{pmid}: {note}")],
            effective_direction=engine.not_clear,
        )
        return PaperContribution(pmid=pmid, result=result)
    if outcome.judgment is None:
        return None

    judgment = outcome.judgment
    result = engine.finalize(judgment, gene=gene, vcep_name=vcep_name, criterion=criterion, pmid=pmid)

    show(f"LLM's raw judgment: direction = {judgment.overall_evidence.direction.value}")
    show(f"Rationale: {judgment.overall_evidence.rationale}")
    if result.effective_direction != judgment.overall_evidence.direction:
        show(f"-> Forced override due to conflict detection: PMID:{pmid}'s judgment = {result.effective_direction.value}")
    for hint in result.curator_hints:
        show(f"  [{hint.severity:7s}] {hint.message}")

    return PaperContribution(pmid=pmid, result=result)


async def judge_variant(
    engine: JudgmentEngine,
    mcp: ClientSession,
    pmids: list[str],
    gene: str,
    hgvsc: str,
    hgvsp: str,
    equivalents: list[str],
    vcep_name: str | None,
    criterion: str,
    ground_truth: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
    paper_outcomes: dict | None = None,
) -> AggregatedJudgment:
    """
    Judges a variant using ALL of the given PMIDs (not just the first one),
    then aggregates the per-paper results into a single variant-level
    direction via `engine.aggregate`. Pass a single-element list for the
    common case of only having one known citing paper.

    `engine` selects which criterion family is being run (PS3/BS3, PS4, or
    PP1/BS4 - see ENGINE_BY_CRITERION) - everything else about this
    function is identical across all three.

    `full_text_cache`, when passed, is forwarded to fetch_full_text() via
    judge_single_paper() - added 2026-09-16 for the 227-pair validation run
    (test_case_ground_truth.md) where the same variant is judged once per
    implemented criterion it has ground truth for (up to 5x), each call
    citing the same PMIDs. Any object satisfying the dict protocol (`in`,
    `[...]`, `[...] = ...`) works here - a plain dict for simple ad hoc
    reuse across a handful of judge_variant() calls, or (preferred for a
    real batch run) acmg_pipeline.fulltext_cache.DiskBackedFullTextCache
    passed as ONE instance for the WHOLE run: since a paper's full text
    never changes, sharing it across variants (not just within one) and
    across separate runs of the script is strictly better, not a risk -
    see that module's docstring for why a per-variant-only cache still
    left cross-variant and cross-run reuse on the table.

    Returns the AggregatedJudgment itself (not just its direction), so the
    caller can both score it against ground_truth (see
    scripts/literature_demo.py's score_direction()) and build a VA-Spec
    EvidenceLine from it (see export.py) -
    the aggregate function already handles an empty contributions list
    correctly (falls through to not_clear with an explanatory hint), so
    there is no separate early-return branch here for "no paper yielded
    usable output".

    `paper_outcomes` is passed through to judge_single_paper(): give every
    judge_variant() call of one job the same dict, and criteria sharing an
    engine read each paper once (see judge_variant_from_shared_input()).
    """
    show(f"\n{'='*70}\n[{engine.name} as {criterion}] {gene} {hgvsc} ({hgvsp}) - {len(pmids)} paper(s): {', '.join(pmids)}\n{'='*70}")

    # Every paper is judged at once (the LLM gateway and the per-session MCP limit bound how
    # much really runs), and the contributions are aggregated in the order of `pmids`, exactly
    # as the sequential loop did - the aggregate never sees completion order.
    judged = await run_bounded([
        lambda pmid=pmid: judge_single_paper(
            engine, mcp, pmid, gene, hgvsc, hgvsp, equivalents, vcep_name, criterion,
            full_text_cache=full_text_cache, llm_cache=llm_cache, paper_outcomes=paper_outcomes,
        )
        for pmid in pmids
    ])
    contributions = [contribution for contribution in judged if contribution is not None]

    aggregated = engine.aggregate(contributions)
    show(f"\n[Aggregated across {len(pmids)} paper(s), {len(contributions)} usable]: "
         f"direction = {aggregated.aggregated_direction.value}")
    for hint in aggregated.aggregation_hints:
        show(f"  [{hint.severity:7s}] {hint.message}")

    if ground_truth is not None:
        show(f"\n[Scoring] Ground truth: {ground_truth} / Adopted judgment: {aggregated.aggregated_direction.value}")

    return aggregated


# ---------------------------------------------------------------------------
# Driving the literature criteria from structured API-shaped input
# ---------------------------------------------------------------------------
#
# Added 2026-09-16: the first wiring between acmg_pipeline.api_input.
# ApiCaseInput (this project's real input contract, built from a plain dict
# - e.g. an HTTP request body already run through json.loads(), never a
# file - see api_input.py's own from_dict()/from_json_file() split) and the
# existing literature JudgmentEngines. Takes VariantRecord directly (via
# case_input.parse_vcf().record) rather than a separate wrapper class, per
# the user's direction (2026-09-16): a criterion's input is one of the
# pulled-in entity classes (VariantRecord / ClinicalNoteExtraction), not a
# new parallel dataclass, so a later new VCF INFO key or clinical_note
# field needs no call-site signature change here.
#
# Only drives PS3/BS3/PS4/PP1/BS4 (ENGINE_BY_CRITERION) - the literature
# path. It does NOT touch case_input.clinical_note at all: none of these 5
# codes' literature path needs it (see test_case_ground_truth.md's
# criterion-input-group design). The clinical-note-only paths (PP1/BS4's
# alternative "patient's own family" route via acmg_pipeline.criteria.
# segregation.from_clinical_note_family(), and PS2/PM6's de-novo rule) are
# separate, not-yet-wired call sites - this function covers literature
# only.
#
# PMIDs come from ERepoClient first; when ERepo has zero citations for this
# variant (e.g. it's genuinely novel/unregistered - the gap raised by the
# user 2026-09-16, "PMIDありきの実装を変更しないといけない"), fall back to
# acmg_pipeline.pubmed.search_candidate_pmids(), a live PubMed search. See that function's
# docstring for the query strategy and its real-data validation.

async def resolve_pmids_for_variant(
    mcp: ClientSession, erepo_client: ERepoClient, gene: str, hgvsc: str,
    hgvsp: str | None = None, disease: str | None = None,
) -> tuple[list[str], str]:
    """
    The single, shared "how do we get PMIDs for this variant" resolver:
    ERepo's curated evidenceLinks first, a live PubMed search (acmg_pipeline.
    pubmed.search_candidate_pmids()) only when ERepo has nothing. Returns
    (pmids, source) where source is "erepo" or "pubmed_search" - an empty
    pmids list means neither source found anything at all.

    Extracted 2026-09-16 so every caller shares one resolution path rather
    than each hand-rolling its own ERepo-only lookup: run_validation_64.py
    used to call erepo_client.lookup() directly and never got the search
    fallback judge_variant_from_structured_input() (below) already had,
    silently skipping the exact variants (e.g. MYBPC3 c.1000G>A, DSG2
    c.1592T>G - no ERepo record at all) that most needed it. Per the
    user's explicit direction (2026-09-16): no caller should reference
    ERepo directly anymore - always go through this function instead, so
    a future change to the resolution strategy (e.g. a better search query,
    or a third PMID source) only needs to happen in one place.
    """
    # A blocking HTTP request: off the event loop, so other jobs and polls are still served.
    erepo_result = await asyncio.to_thread(erepo_client.lookup, gene, hgvsc)
    pmids = erepo_result.evidence_pmids
    show(f"\n[ERepo] {gene} {hgvsc}: found_in_erepo={erepo_result.found_in_erepo}, evidence_pmids={pmids}")
    if pmids:
        return pmids, "erepo"

    show("  -> No evidence PMIDs from ERepo; falling back to a live PubMed search "
         "(this variant has no curated citations, e.g. it may be novel/unregistered)")
    pmids = await search_candidate_pmids(mcp, gene, hgvsp, disease)
    show(f"[PubMed search] candidate PMIDs: {pmids}")
    if pmids:
        show("  [caution] These PMIDs came from a live PubMed search, not a VCEP-curated "
             "citation list - unlike ERepo's evidenceLinks, a search hit is not confirmed to "
             "actually discuss this variant until the per-paper judgment checks it.")
    else:
        show("  -> PubMed search also found nothing; this variant cannot be evaluated by the literature path at all")
    return pmids, "pubmed_search"


async def judge_variant_from_structured_input(
    case_input: ApiCaseInput,
    mcp: ClientSession,
    erepo_client: ERepoClient,
    criteria: tuple[str, ...] = ("PS3", "BS3", "PS4", "BP5"),
    vcep_name: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
) -> dict[str, AggregatedJudgment]:
    """
    Parses `case_input`'s embedded VCF (exactly 1 variant, per ApiCaseInput's
    own contract) and runs judge_variant() once per requested literature
    criterion, using resolve_pmids_for_variant() above (ERepo first, live
    PubMed search fallback) to find citing PMIDs. Returns {criterion:
    AggregatedJudgment}; a criterion is omitted from the result (not given a
    not_clear placeholder) only when neither PMID source found anything for
    this variant at all, in which case the whole result dict is empty and
    the caller should treat this variant as "nothing this pipeline could
    evaluate".

    clinical_note.condition_id is resolved here (EBI OLS4, real candidates
    only) rather than trusted from extract_clinical_note() alone, which
    never sets it - see clinical_extraction._force_condition_id_null()'s
    own docstring for why that path was removed (2026-09-18).
    """
    variant = case_input.parse_vcf().record
    clinical_note = await extract_clinical_note(case_input.clinical_note)
    clinical_note = await hpo_mondo_extraction.resolve_diagnosis_mondo(clinical_note, case_input.clinical_note)
    return await judge_variant_from_shared_input(
        variant,
        clinical_note,
        mcp,
        erepo_client,
        criteria=criteria,
        vcep_name=vcep_name,
        full_text_cache=full_text_cache,
        llm_cache=llm_cache,
    )


async def judge_variant_from_shared_input(
    variant: VariantRecord,
    clinical_note: ClinicalNoteExtraction,
    mcp: ClientSession,
    erepo_client: ERepoClient,
    criteria: tuple[str, ...] = ("PS3", "BS3", "PS4", "BP5"),
    vcep_name: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
) -> dict[str, AggregatedJudgment]:
    """Run the five literature criteria directly from main's shared input class."""
    if not isinstance(variant, VariantRecord):
        raise TypeError("variant must be acmg_pipeline.vcf_record.VariantRecord")
    if not isinstance(clinical_note, ClinicalNoteExtraction):
        raise TypeError("clinical_note must be acmg_pipeline.clinical_note.ClinicalNoteExtraction")
    unknown = set(criteria) - LITERATURE_CODES
    if unknown:
        raise ValueError(f"Unsupported literature criteria: {sorted(unknown)}")
    gene = variant.info.get("GENE", "")
    hgvsc = variant.info.get("HGVSC", "")
    hgvsp = variant.info.get("HGVSP", "N/A")
    equivalents = _prompt_equivalents(hgvsp, hgvsc)

    disease = clinical_note.diagnosis
    pmids, _pmid_source = await resolve_pmids_for_variant(mcp, erepo_client, gene, hgvsc, hgvsp, disease)
    if not pmids:
        return {}

    # PS3 and BS3 share one engine and one prompt: each paper is read (fetched, prompted,
    # answered by the LLM, parsed) once for both, and only finalized and aggregated per
    # criterion. Two separate LLM calls would be two independent samples of the same
    # question, and PS3 and BS3 could then disagree about the same paper.
    #
    # The criteria run concurrently; each one's result depends only on its own papers, so the
    # dict comes back in `criteria` order with the same contents as the sequential loop.
    paper_outcomes: dict = {}
    try:
        judged = await run_bounded([
            lambda criterion=criterion: judge_variant(
                ENGINE_BY_CRITERION[criterion], mcp, pmids=pmids, gene=gene, hgvsc=hgvsc,
                hgvsp=hgvsp, equivalents=equivalents, vcep_name=vcep_name, criterion=criterion,
                full_text_cache=full_text_cache, llm_cache=llm_cache, paper_outcomes=paper_outcomes,
            )
            for criterion in criteria
        ])
    finally:
        await _settle_reads(paper_outcomes)
    return dict(zip(criteria, judged))
