"""
pipeline.py
Integration script that connects the PS3/BS3 judgment pipeline to a real LLM
(gemma-4 on vLLM).

Reuses the connection pattern from mcp_sample_multi.py (PubMed MCP + an
OpenAI-compatible client) as-is, and wires together the following:

  Given a PMID
    -> fetch full text via PubMed MCP (convert_article_ids -> get_full_text_article)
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
import re
import threading
import time
import weakref
from contextlib import AsyncExitStack, contextmanager, nullcontext
from contextvars import ContextVar
from datetime import datetime
from functools import lru_cache
from pathlib import Path

from mcp import ClientSession
try:
    from mcp.client.streamable_http import streamable_http_client
except ImportError:
    # Depending on the mcp version, the function may be named
    # streamablehttp_client (no underscore). An ImportError was actually
    # observed in the user's environment (mcp.client.streamable_http), so
    # both spellings are supported here.
    from mcp.client.streamable_http import streamablehttp_client as streamable_http_client
from mcp import types as mcp_types

import types

from acmg_pipeline.criteria import ps3_bs3 as ps3bs3_mod
from acmg_pipeline.criteria import ps4 as ps4_mod
from acmg_pipeline.criteria import bp5 as bp5_mod
from acmg_pipeline.criteria import segregation as seg_mod
from acmg_pipeline.literature_common import (
    PaperContribution, AggregatedJudgment, FinalResult, CuratorHint,
    MatchStatus, VariantMatchingResult,
)
from acmg_pipeline.gate import ERepoClient, _prompt_equivalents, _protein_equivalents
from acmg_pipeline.export import (
    build_automated_evidence_line,
    build_evidence_line,
    build_stub_evidence_line,
    build_workflow_evidence_line,
)
from acmg_pipeline.classification import (
    ALL_ACMG_CODES,
    AUTOMATED_CODES,
    DE_NOVO_CODES,
    IMPLEMENTED_CODES,
    LITERATURE_CODES,
    PHENOTYPE_SEGREGATION_CODES,
)
from acmg_pipeline.criteria import pp1_bs4_pp4_engine
from acmg_pipeline.criteria import ps2_pm6
from acmg_pipeline.api_input import ApiCaseInput
from acmg_pipeline import hpo_mondo_extraction
from acmg_pipeline.clinical_note import ClinicalNoteExtraction, extract_clinical_note
from acmg_pipeline.inputs import empty_clinical_note
from acmg_pipeline.vcf_record import VariantRecord
from acmg_pipeline.automated_core.identity import reconcile_with_provider
from acmg_pipeline.automated_core.models import Variant as AutomatedVariant
from acmg_pipeline.gene_disease import build_assessment_document
from acmg_pipeline.services.resolve import ProviderEvidenceResolver
from acmg_pipeline.automated_engine import evaluate_record as evaluate_automated_record, make_services
from acmg_pipeline.concurrency import mcp_concurrency, run_bounded
# extract_json is used through this module by the literature-search modules.
from acmg_pipeline.llm_client import chat_json, extract_json  # noqa: F401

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
# Configuration (reused from mcp_sample_multi.py)
# ---------------------------------------------------------------------------
MCP_SERVERS = {
    "pubmed": "https://pubmed.mcp.claude.com/mcp",
}

# Which LLM backend every module downstream of this one talks to (PS3/BS3/
# PS4, PP4/PP1 literature search, MONDO resolution, ...) is decided in one
# place now - acmg_pipeline.llm_client - via LLM_PROVIDER in .env. Default
# stays this project's original self-hosted vLLM server; set
# LLM_PROVIDER=claude (plus ANTHROPIC_API_KEY) to switch to Claude instead,
# see that module's own docstring. Every request goes through that module's async
# gateway (chat_json() and friends); its client is made on first use, not at import.

LOG_DIR = Path("logs")


@lru_cache(maxsize=None)
def _log_path() -> Path:
    """One log file per process, named when the first line is written."""
    LOG_DIR.mkdir(exist_ok=True)
    return LOG_DIR / f"ps3bs3_run_{datetime.now():%Y%m%d_%H%M%S}.log"


# While judge_single_paper() runs, its show()/log() lines are collected here and written as
# one block when the paper is done, so two papers judged at the same time never interleave
# their lines. Tasks started inside (the full-text fetch's) inherit the same buffer.
_paper_lines: ContextVar[list[tuple[bool, str]] | None] = ContextVar("pipeline_paper_lines", default=None)


# Lines are also written from worker threads (stage timings, see _stage_timer()).
_log_lock = threading.Lock()


def _append_to_log(text: str) -> None:
    with _log_lock, _log_path().open("a", encoding="utf-8") as f:
        f.write(text)


def log(text: str = ""):
    buffer = _paper_lines.get()
    if buffer is not None:
        buffer.append((False, text))
        return
    _append_to_log(text + "\n")


@contextmanager
def _stage_timer(stage: str):
    """Log how long `stage` took, in the run log (also when it fails)."""
    started = time.perf_counter()
    try:
        yield
    finally:
        log(f"[timing] {stage}: {time.perf_counter() - started:.2f}s")


def show(text: str):
    buffer = _paper_lines.get()
    if buffer is not None:
        buffer.append((True, text))
        return
    print(text)
    log(text)


@contextmanager
def _paper_block():
    """Hold this paper's show()/log() lines and write them together on the way out."""
    buffer: list[tuple[bool, str]] = []
    token = _paper_lines.set(buffer)
    try:
        yield
    finally:
        _paper_lines.reset(token)
        if buffer:
            shown = [text for is_shown, text in buffer if is_shown]
            if shown:
                print("\n".join(shown))
            _append_to_log("".join(text + "\n" for _is_shown, text in buffer))


# ---------------------------------------------------------------------------
# A safe wrapper around tool calls
# ---------------------------------------------------------------------------
#
# In mcp==2.2.0, ClientSession.call_tool() internally calls send_request()
# and then re-validates the structured output via validate_tool_result(),
# which raises a RuntimeError if the tool declares an outputSchema but
# result.structured_content is None (confirmed directly against the source
# of mcp/client/session.py). This happens when the PubMed MCP server does
# not return structuredContent.
#
# Calling send_request() directly bypasses this re-validation
# (validate_tool_result), since it is never invoked on that path. This
# construction (how to build CallToolRequest / CallToolRequestParams) was
# confirmed directly against the mcp==2.2.0 source. It has not, however,
# been tested against the real PubMed MCP server (unreachable from this
# sandbox).

#
# [Rate limit - found 2026-10 on the unmerged fix/reproducible-records branch]
#   The PubMed MCP server answers a burst of requests with a valid-looking tool result whose
#   body is {"code": "RATE_LIMIT_EXCEEDED", "details": {"retryAfter": 2}} instead of data.
#   Every caller read that as "no such field" - fetch_full_text() logged "Failed to parse the
#   full-text fetch result ... 'articles'" and fell back to the abstract - so a throttled call
#   quietly weakened the evidence instead of failing. call_tool_safe() therefore waits out a
#   rate-limited reply and asks again, so callers only see real answers (or, after
#   MCP_RATE_LIMIT_RETRIES tries, the throttle reply, as before).

MCP_RATE_LIMIT_RETRIES = 6
# Added to the server's retryAfter, once more per attempt, so retries spread out.
MCP_RATE_LIMIT_BACKOFF_SEC = 0.5


def _rate_limit_retry_after(result) -> float | None:
    """Seconds the server asks us to wait if `result` is its RATE_LIMIT_EXCEEDED reply, else None."""
    for block in getattr(result, "content", None) or []:
        text = getattr(block, "text", None)
        # A real payload (an article's full text) is large; the throttle reply is tiny.
        if not isinstance(text, str) or len(text) > 2000 or "RATE_LIMIT_EXCEEDED" not in text:
            continue
        try:
            body = json.loads(text)
        except json.JSONDecodeError:
            continue
        if isinstance(body, dict) and body.get("code") == "RATE_LIMIT_EXCEEDED":
            try:
                return max(0.0, float((body.get("details") or {}).get("retryAfter", 2)))
            except (TypeError, ValueError):
                return 2.0
    return None


#
# [Concurrent requests on one session]
#   Papers are now read concurrently, so one session can be asked several things at once.
#   At most ACMG_MCP_CONCURRENCY (default 4) requests are in flight per session; the rest wait
#   for a slot (not while a rate-limited request sleeps). The limit is per session, not per
#   process: each job and each literature search has its own session, and a session is never
#   shared across jobs or variants (see _fetch_full_text_uncached's docstring for why).

_mcp_slots: "weakref.WeakKeyDictionary[ClientSession, asyncio.Semaphore]" = weakref.WeakKeyDictionary()


def _mcp_slot(mcp: ClientSession):
    """The in-flight limit for `mcp`'s requests (`async with`), made on first use."""
    try:
        slot = _mcp_slots.get(mcp)
        if slot is None:
            slot = _mcp_slots[mcp] = asyncio.Semaphore(mcp_concurrency())
        return slot
    except TypeError:
        # A session that cannot be weakly referenced (a bare test double such as object()).
        return nullcontext()


async def call_tool_safe(mcp: ClientSession, name: str, arguments: dict):
    for attempt in range(MCP_RATE_LIMIT_RETRIES + 1):
        async with _mcp_slot(mcp):
            result = await _call_tool_once(mcp, name, arguments)
        retry_after = _rate_limit_retry_after(result)
        if retry_after is None:
            return result
        if attempt == MCP_RATE_LIMIT_RETRIES:
            show(f"  [PubMed MCP] still rate limited on {name} after {MCP_RATE_LIMIT_RETRIES} retries; giving up")
            return result
        wait = retry_after + MCP_RATE_LIMIT_BACKOFF_SEC * (attempt + 1)
        show(f"  [PubMed MCP] rate limited on {name}; retrying in {wait:.1f}s "
             f"(attempt {attempt + 1}/{MCP_RATE_LIMIT_RETRIES})")
        await asyncio.sleep(wait)


async def _call_tool_once(mcp: ClientSession, name: str, arguments: dict):
    try:
        return await mcp.call_tool(name, arguments)
    except RuntimeError as e:
        if "did not return structured content" not in str(e):
            raise
        # Confirmed in mcp==2.2.0: call_tool() calls send_request()
        # internally and then re-validates the structured output in
        # validate_tool_result(), which is where this RuntimeError is
        # raised. Calling send_request() directly skips that re-validation
        # (no need to wrap in ClientRequest; the method field is set
        # automatically inside CallToolRequest).
        return await mcp.send_request(
            mcp_types.CallToolRequest(
                params=mcp_types.CallToolRequestParams(name=name, arguments=arguments),
            ),
            mcp_types.CallToolResult,
        )


# ---------------------------------------------------------------------------
# Fetching full text via PubMed MCP
# ---------------------------------------------------------------------------

async def fetch_full_text(
    mcp: ClientSession, pmid: str, cache: dict[str, tuple[str | None, str]] | None = None,
) -> tuple[str | None, str]:
    """
    Fetches the full text for a PMID. Returns None with an explanatory note
    if the article is not in PMC. As noted in design doc section 2-3, only
    about 20% of articles are in PMC, so this branch is mandatory.

    `cache`, when passed, is checked first and populated on the way out -
    added 2026-09-16 so that testing a single variant against all 5
    implemented criteria (test_case_ground_truth.md's 227-pair validation
    run) doesn't re-fetch the same PMID's full text from PubMed MCP once
    per criterion. The caller owns the cache's lifetime: pass a fresh dict
    per variant (not a single dict for the whole run) so a variant's PMIDs
    don't linger in memory or get reused for an unrelated variant that
    happens to cite the same paper.
    """
    # One get(), not `in` then []: a shared cache may evict the entry in between.
    cached = cache.get(pmid) if cache is not None else None
    if cached is not None:
        cached_text, cached_note = cached
        return cached_text, f"{cached_note} [full_text_cache hit - no PubMed MCP call made]"

    result = await _fetch_full_text_uncached(mcp, pmid)
    if cache is not None:
        cache[pmid] = result
    return result


async def _fetch_full_text_uncached(mcp: ClientSession, pmid: str) -> tuple[str | None, str]:
    """
    [Why convert_article_ids and get_article_metadata run concurrently, 2026-09-22]
      PMC full text is only available for ~20% of PMIDs (see the abstract-fallback
      comment below), so the abstract fetch below is needed for the other ~80%
      regardless of what convert_article_ids reports - the two calls don't depend on
      each other's result (get_article_metadata takes the PMID directly, not the
      PMCID), so running them sequentially like this function used to just adds one
      PubMed MCP round trip's worth of latency for no reason on the common (no-PMC)
      path, and buys nothing extra on the PMC path either (the abstract is also used
      there as the empty-full-text fallback a few lines down - see that comment).
      Measured against a real 679-variant run (2026-09-22) where PubMed MCP round
      trips were about half of total wall time: this halves that half for any PMID
      not already in full_text_cache. Two concurrent calls for the SAME paper on this
      variant's OWN session is a much smaller-scoped concurrency than the multi-
      variant, shared-session parallelism this project's own run_integrated_
      validation_64_parallel.py tried and found broke the MCP transport outright at
      just 5 concurrent variants - this is 2 calls, not dozens, and was verified
      stable before being folded in here.
    """
    unavailable_reason = None
    convert_task = asyncio.create_task(
        call_tool_safe(mcp, "convert_article_ids", {"ids": [pmid], "id_type": "pmid"}))
    # Started now, alongside convert_task, not after it - see this function's own
    # docstring. If the PMC path answers and this turns out not to be needed, `finally`
    # below still lets it finish (see _drain()) rather than cancelling it.
    abstract_task = asyncio.create_task(_fetch_abstract(mcp, pmid))

    try:
        convert_result = await convert_task
        convert_text = "\n".join(getattr(b, "text", str(b)) for b in convert_result.content)
        try:
            convert_data = json.loads(convert_text)
            pmcid = convert_data["records"][0].get("pmcid")
        except (json.JSONDecodeError, KeyError, IndexError):
            pmcid = None

        if not pmcid:
            unavailable_reason = f"PMID:{pmid} is not in PMC (no PMCID)."
        else:
            ft_result = await call_tool_safe(mcp, "get_full_text_article", {"pmc_ids": [pmcid]})
            ft_text = "\n".join(getattr(b, "text", str(b)) for b in ft_result.content)
            try:
                ft_data = json.loads(ft_text)
                article = ft_data["articles"][0]
                full_text = article.get("full_text", "")
                doi = article.get("doi", "")
                if full_text:
                    return full_text, f"Fetched from PubMed. PMCID={pmcid}, DOI={doi}"
                # Real bug found 2026-09-15 running the democase variants: the
                # PubMed MCP server can return a 200-ish "articles" record for a
                # PMCID with an empty/missing full_text field (e.g. PMID:8282798,
                # PMID:19645038 - both have a PMCID but no body text came back).
                # The caller only ever checked `full_text is None`, so an empty
                # string silently passed as "fetched successfully" and got
                # substituted into the prompt as a blank "Full text of the
                # paper:" section - the LLM then correctly complained it had no
                # text to work with ("Please provide the full text..."), which
                # broke JSON parsing and looked like a flaky LLM failure rather
                # than the real cause (no text was ever sent). Treat this the
                # same as "not in PMC" so it falls through to the abstract
                # fallback below instead of being prompted with blank text.
                unavailable_reason = f"PMID:{pmid} has a PMCID ({pmcid}) but no full_text came back from PubMed MCP (empty article body)."
            except (json.JSONDecodeError, KeyError, IndexError) as e:
                unavailable_reason = f"Failed to parse the full-text fetch result for PMID:{pmid}: {e}"

        # Abstract fallback, added 2026-09-16: PMC full text is only available
        # for ~20% of PMIDs (design doc section 2-3) - before this fallback
        # existed, the other ~80% contributed literally nothing, even when
        # get_article_metadata's abstract directly discusses the target variant
        # (confirmed against real data: PMID:17351073, cited for MYH7 c.1594T>C's
        # PP1 evidence, was skipped as "not in PMC" in every run to date, but its
        # abstract explicitly reports the S532P mutant's force-generation data -
        # exactly the kind of PS3-relevant finding this pipeline was missing).
        # The `[ABSTRACT ONLY ...]` marker is prepended to the text itself
        # (rather than added as a separate return value) so every build_prompt()
        # caller sees the caveat with no signature change anywhere downstream -
        # a real fingerprint of what evidence quality this judgment rests on.
        abstract, abstract_note = await abstract_task
        if abstract:
            marked_text = (
                "[ABSTRACT ONLY - full text was not available for this paper; the excerpt "
                "below is the PubMed abstract, not the full article. Numeric details, "
                "specific experiment counts, and per-family/per-patient data that would "
                "normally only appear in the full text may be absent. Judge accordingly - "
                "prefer not_clear over inferring specifics the abstract doesn't state.]\n\n"
                + abstract
            )
            return marked_text, f"{unavailable_reason} {abstract_note}"

        return None, f"{unavailable_reason} Abstract fallback also unavailable ({abstract_note}). Judgment marked insufficient_data."
    finally:
        await _drain(abstract_task)


# How long a speculative request that is no longer needed may take to finish on its own.
DRAIN_TIMEOUT_SEC = 60.0


async def _drain(task: asyncio.Task) -> None:
    """Let `task` finish (up to DRAIN_TIMEOUT_SEC) instead of cancelling it; ignore its outcome.

    Cancelling the speculative abstract request only abandoned the waiter: its MCP request
    was still in flight, and when the caller then closed its session (pp4_literature_search
    and pp1_segregation_search each open their own) the late reply hit a closed stream and
    the close raised ExceptionGroup(ClosedResourceError) - seen twice in ordinary sequential
    runs, killing the whole pipeline. This runs on every path out of the fetch, errors
    included. Only a request that is still not done after the time limit is cancelled.
    """
    if not task.done():
        await asyncio.wait({task}, timeout=DRAIN_TIMEOUT_SEC)
        if not task.done():
            task.cancel()
            await asyncio.wait({task})
    if not task.cancelled():
        task.exception()  # retrieved, so an unused failure is not reported as never retrieved


async def _fetch_abstract(mcp: ClientSession, pmid: str) -> tuple[str | None, str]:
    """
    Fetches just the title/abstract via get_article_metadata() - used by
    _fetch_full_text_uncached() when PMC full text isn't available. Returns
    (abstract, note); abstract is None (with an explanatory note) if
    get_article_metadata has no abstract for this PMID either (e.g. a very
    old record, or a non-journal source).
    """
    try:
        result = await call_tool_safe(mcp, "get_article_metadata", {"pmids": [pmid]})
        text = "\n".join(getattr(b, "text", str(b)) for b in result.content)
        data = json.loads(text)
        article = data["articles"][0]
        abstract = article.get("abstract")
    except (json.JSONDecodeError, KeyError, IndexError) as e:
        return None, f"get_article_metadata failed to parse for PMID:{pmid}: {e}"

    if not abstract:
        return None, f"get_article_metadata returned no abstract for PMID:{pmid}."
    return abstract, "Using the PubMed abstract instead (via get_article_metadata)."


# ---------------------------------------------------------------------------
# LLM call + JSON extraction
# ---------------------------------------------------------------------------

# extract_json() lives in acmg_pipeline.llm_client (imported above).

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
    with _paper_block():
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
# search_candidate_pmids() below, a live PubMed search. See that function's
# docstring for the query strategy and its real-data validation.

async def search_candidate_pmids(
    mcp: ClientSession, gene: str, hgvsp: str | None = None, disease: str | None = None,
    max_results: int = 10,
) -> list[str]:
    """
    Live PubMed search fallback for when ERepo has no curated citations at
    all for a variant. Tries several query strategies, in order, stopping
    once max_results candidates are collected - validated 2026-09-16
    against real cases in this project's own demo data:

      - "<gene> AND <protein change>" (e.g. "MYH7 AND Arg719Trp") works
        well for missense variants - 5/5 real hits for a known MYH7
        variant, including PMIDs already in this project's own ERepo-
        sourced ground truth. Both the 3-letter (standard HGVS, "Ser532Pro")
        and 1-letter ("S532P") amino-acid forms are tried, never just one -
        confirmed empirically (2026-09-24) that neither convention
        reliably wins: MYH7 Ser532Pro/S532P found 0/1 results, PTEN
        Pro38Ser/P38S found 1/0, RUNX1 Arg201Ter/R201* found 0/1, BRCA1
        Cys61Gly/C61G found 17/68 - real papers and PubMed's own indexing
        are inconsistent about which convention they use, so trying only
        the standard HGVS 3-letter form (the previous version of this
        query) silently missed real hits for an arbitrary subset of
        variants.
      - Exact HGVS c./p. notation (e.g. "MYBPC3 AND c.278delA",
        "MYBPC3 AND Lys93Argfs") returns ZERO results even for a variant
        whose own source paper is indexed in PubMed - confirmed
        empirically, not assumed. PubMed's indexing does not reliably
        match this notation as literal text.
      - "<gene>[Title] AND <disease, keywords>" works well as a fallback,
        especially for indel/frameshift variants where the protein-change
        query above doesn't apply well - found the exact real source paper
        for MYBPC3 c.278delA (democase Case 1) via "MYBPC3[Title] AND
        hypertrophic cardiomyopathy AND apical aneurysm" -> PMID 42428486,
        the correct paper.
      - A last-resort "<gene> AND novel variant" query, if the above
        didn't find enough.

    Results are CANDIDATES, not confirmed citations - unlike ERepo's
    evidenceLinks (a VCEP already verified these papers discuss the
    variant), a search hit is not guaranteed relevant until judge_single_
    paper()'s own variant-matching/not_clear handling checks it against
    the actual text. That's an acceptable tradeoff: the alternative is
    finding nothing at all for a variant ERepo has never curated.
    """
    queries: list[str] = []
    if hgvsp and hgvsp != "N/A":
        aa_change = hgvsp.strip().removeprefix("p.").strip("()")
        if aa_change:
            queries.append(f"{gene} AND {aa_change}")
            one_letter = next(
                (eq for eq in sorted(_protein_equivalents(hgvsp)) if re.fullmatch(r"[A-Za-z]\d+[A-Za-z*]", eq)),
                None,
            )
            if one_letter and one_letter != aa_change:
                queries.append(f"{gene} AND {one_letter}")
    if disease:
        queries.append(f"{gene}[Title] AND {disease.replace('_', ' ')}")
    queries.append(f"{gene} AND novel variant")

    seen: list[str] = []
    for query in queries:
        if len(seen) >= max_results:
            break
        try:
            result = await call_tool_safe(mcp, "search_articles", {"query": query, "max_results": max_results})
            text = "\n".join(getattr(b, "text", str(b)) for b in result.content)
            data = json.loads(text)
        except Exception as e:
            show(f"  [PubMed search] query {query!r} failed: {e}")
            continue
        for pmid in data.get("pmids", []):
            if pmid not in seen:
                seen.append(pmid)
    return seen[:max_results]


async def resolve_pmids_for_variant(
    mcp: ClientSession, erepo_client: ERepoClient, gene: str, hgvsc: str,
    hgvsp: str | None = None, disease: str | None = None,
) -> tuple[list[str], str]:
    """
    The single, shared "how do we get PMIDs for this variant" resolver:
    ERepo's curated evidenceLinks first, a live PubMed search (search_
    candidate_pmids() above) only when ERepo has nothing. Returns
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


_IDENTITY_INFO_KEYS = ("GENE", "TRANSCRIPT", "HGVSC", "HGVSP", "CLNVARIATIONID")


def _identity_from_info(variant: VariantRecord) -> dict:
    """The INFO subset the providers need to look this variant up.

    Deliberately an allowlist, not the whole INFO dict: CLNSIG and
    ACMG_CODES sit in the same column and are conclusions, not lookup
    keys - nothing downstream should be able to reach them by accident.
    Disease context is deliberately absent: it is supplied separately by the clinical-note
    parser, so a VCF CONDITION or DISEASE_ASSOCIATION value cannot select the disease.
    """
    wanted = {key.casefold(): key for key in _IDENTITY_INFO_KEYS}
    identity = {}
    for name, value in variant.info.items():
        key = wanted.get(name.casefold())
        if key is not None and value not in (None, ""):
            identity[key] = str(value)
    return identity


def _provider_identity(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction,
) -> dict:
    """Provider lookup identity plus the parser-owned MONDO disease context."""
    identity = _identity_from_info(variant)
    if clinical_note.condition_id:
        identity["CONDITION"] = clinical_note.condition_id
    return identity


_VCF_DISEASE_INFO_KEYS = {
    "condition", "condition_label", "condition_mapping", "condition_ancestors",
    "disease_association",
}


def _variant_without_vcf_disease_context(variant: VariantRecord) -> VariantRecord:
    """Copy a request variant while dropping every VCF-supplied disease field."""
    return VariantRecord(
        chrom=variant.chrom,
        pos=variant.pos,
        id=variant.id,
        ref=variant.ref,
        alt=variant.alt,
        qual=variant.qual,
        filter=variant.filter,
        info={name: value for name, value in variant.info.items()
              if name.casefold() not in _VCF_DISEASE_INFO_KEYS},
    )


_curated_context_cache: dict[str, dict] = {}


def _apply_curated_context(variant: VariantRecord, automated_config: dict) -> None:
    """Merge non-disease curated context such as the BA1 exception check.

    Opt-in via automated_config["curated_context_path"] (unset by default, so existing
    callers are unaffected). Before this, InitiationProvider/UpstreamPathogenicProvider's
    fix pattern repeated: acmg_pipeline.automated_core.context's load_context()/
    apply_context() already resolve the BA1 exception list precisely for every variant
    (not just the ones it lists - "complete": true means absence from it is itself
    resolved as is_exception=False), but only automated_cli.py's separate batch path ever
    called them - a live BA1 evaluation through this module always saw
    ba1_exception_assessment as absent, regardless of what curated-context.json already
    had recorded. See acmg_pipeline.automated_core.context's own docstring for why this
    lives in a separate versioned document rather than being read off VCF INFO directly.
    """
    path = automated_config.get("curated_context_path")
    if not path:
        return
    if path not in _curated_context_cache:
        from acmg_pipeline.automated_core.context import load_context
        document = json.loads(Path(path).read_text(encoding="utf-8"))
        _curated_context_cache[path] = load_context(document)
    from acmg_pipeline.automated_core.context import apply_context
    record = {
        "variant": {"assembly": "GRCh38", "chrom": variant.chrom, "pos": variant.pos,
                    "ref": variant.ref, "alt": variant.alt},
        "record_id": variant.id,
        # Read directly off this VariantRecord's own INFO, not resolved - apply_context()'s
        # gene_frequency_thresholds lookup is gene-keyed, and by the time curated context is
        # applied (before annotation), GENE is already on INFO for every caller that
        # constructs one (see run_automated_validation_64.py/run_integrated_validation_64.py).
        "gene": variant.info.get("GENE"),
    }
    updated = apply_context(record, _curated_context_cache[path])
    # condition/condition_label entries in legacy documents are intentionally ignored. The
    # clinical-note parser is the only owner of the disease selected for this case.
    for key in ("inheritance", "disease_frequency_threshold", "ba1_exception_assessment",
                "ba1_threshold_override", "gene_critical_domains"):
        if key in updated:
            variant.info[key] = updated[key]


# What a request carries about which variant it means, in the shape reconcile() audits.
_IDENTITY_KEYS = ("TRANSCRIPT", "HGVSC", "CLNVARIATIONID")


def _resolve_identity(variant: VariantRecord, resolver) -> None:
    """Settle which variant a request means, and say so, before anything is evaluated.

    A request names a variant twice: as coordinates, and as a transcript HGVS or a ClinVar
    accession. Those can disagree, and one of them can be missing - the project's own demo
    request bodies leave ALT as "." and put the identity in TRANSCRIPT/HGVSC, which nothing
    on this path was resolving, so evaluation stopped before it began.

    acmg_pipeline.automated_core.identity.reconcile() is what settles it, and it is an audit
    rather than a lookup: a candidate has to match the identifiers this request supplied,
    version included, and carry its own provenance, and a coordinate the request got wrong is
    corrected only on corroborated evidence. It already backs the batch command; this is the
    same function, on the same Ensembl provider the evidence comes from.

    Evaluation continues either way. An unresolved identity is reported, not raised: the
    criteria will see whatever coordinates the request gave and answer from those, and a
    caller that cannot tell a verified variant from an unverified one is worse off than one
    holding an answer it has been told to check. The status and the issues travel on the
    variant's INFO (identity_status, identity_issues) for the caller to surface.
    """
    record = {
        "record_id": variant.id,
        "raw_variant": {"assembly": "GRCh38", "chrom": variant.chrom, "pos": variant.pos,
                        "ref": variant.ref, "alt": variant.alt},
        "parsed_variant": None,
        "identity": {key: value for key, value in variant.info.items()
                     if key.upper() in _IDENTITY_KEYS},
        "issues": [],
    }
    try:
        record["parsed_variant"] = AutomatedVariant(
            assembly="GRCh38", chrom=variant.chrom, pos=int(variant.pos),
            ref=variant.ref, alt=variant.alt).to_dict()
    except (ValueError, TypeError):
        # ALT "." and the like: nothing to compare a candidate against, which is exactly the
        # case reconcile() reports as CORRECTED rather than VERIFIED.
        pass
    provider = getattr(resolver, "identity_provider", None)
    if provider is None:
        # A caller that injected its own resolver supplied the evidence itself and has said,
        # by doing so, which variant it is about. There is nothing independent to audit
        # against, so the request's own coordinates stand.
        return
    outcome = reconcile_with_provider(record, provider)
    variant.info["identity_status"] = outcome["identity_status"]
    resolution = outcome.get("resolution")
    if resolution:
        settled = resolution["variant"]
        variant.chrom, variant.pos = settled["chrom"], settled["pos"]
        variant.ref, variant.alt = settled["ref"], settled["alt"]
        variant.info["identity_provenance"] = resolution["evidence"]
    if outcome["issues"]:
        variant.info["identity_issues"] = list(outcome["issues"])


def _automated_variant(variant: VariantRecord) -> AutomatedVariant:
    """The evidence-cli Variant for provider lookups (GRCh38 unless INFO says otherwise)."""
    assembly = next(
        (str(value) for name, value in variant.info.items() if name.casefold() == "assembly"),
        "GRCh38",
    )
    return AutomatedVariant(
        assembly=assembly,
        chrom=variant.chrom,
        pos=variant.pos,
        ref=variant.ref,
        alt=variant.alt,
    )


@lru_cache(maxsize=4)
def _reviewed_gene_disease_document(path: str) -> tuple[dict, ...]:
    """The reviewed gene-disease assessments, expanded once per server process.

    Cached on the path: this is server-owned configuration, read on every request and
    identical between them, so re-expanding 7 groups per criterion evaluation buys nothing.
    A change to the file takes effect on restart, like the rest of load_automated_config().
    """
    document = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    return tuple(build_assessment_document(document)["evidence"])


def _reviewed_gene_disease_records(variant: AutomatedVariant, automated_config: dict) -> list[dict]:
    """The reviewed mechanism assessments for exactly this variant, or [].

    PP2 and BP1 read a transcript-scoped mechanism and variant-spectrum review. No provider
    produces one: ClinGen Dosage and Gene2Phenotype state whether loss of function is a
    mechanism, which answers PVS1's gate and nothing else. Until this was wired in, the
    server had no way to reach a reviewed record at all and always fell through to
    mechanism.py's gene_disease_draft suggestion - so the same variant could be answered
    from a curator's review through the CLI and from gnomAD constraint through the API.

    Matching is on the exact variant key, never on the gene: a reviewed decision about one
    variant in a gene is not a decision about another one. A variant with no reviewed record
    still reaches the draft suggestion, which is the behavior this replaces only where a
    review exists.
    """
    path = automated_config.get("gene_disease_assessments")
    if not path:
        return []
    key = variant.key
    return [dict(item) for item in _reviewed_gene_disease_document(str(path))
            if item.get("variant_key") == key]


async def evaluate_variant_evidence_lines(
    variant: VariantRecord,
    clinical_note: ClinicalNoteExtraction,
    *,
    automated_config: dict,
    mcp: ClientSession,
    erepo_client: ERepoClient,
    evidence_resolver=None,
    vcep_name: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
) -> list[dict]:
    """Return exactly one VA-Spec EvidenceLine for each of the 28 ACMG codes.

    This is evaluate_selected_criteria() for all 28 codes, checked to come back
    complete and in ACMG order. Evidence for the automated criteria is retrieved and normalized by the
    server-side ProviderEvidenceResolver. The VCF INFO column supplies variant
    identity only (GENE, TRANSCRIPT, HGVS and ClinVar accession). Disease context
    comes exclusively from ClinicalNoteExtraction. INFO is never read as evidence:
    the demo VCFs' CLNSIG/ACMG_CODES are already-reached conclusions, the
    AM_*/AG_* scores have no calibration entry, and no population
    frequency is present at all. See acmg/services/resolve.py.
    """
    by_code = await evaluate_selected_criteria(
        variant,
        clinical_note,
        ALL_ACMG_CODES,
        automated_config=automated_config,
        mcp=mcp,
        erepo_client=erepo_client,
        evidence_resolver=evidence_resolver,
        vcep_name=vcep_name,
        full_text_cache=full_text_cache,
        llm_cache=llm_cache,
    )
    lines = [by_code[code] for code in ALL_ACMG_CODES]
    ids = [line["id"] for line in lines]
    method_codes = [line["specifiedBy"]["methodType"] for line in lines]
    if len(lines) != 28 or len(set(ids)) != 28 or tuple(method_codes) != ALL_ACMG_CODES:
        raise RuntimeError("Integrated ACMG output must contain 28 ordered, unique criteria")
    return lines


async def evaluate_selected_criteria(
    variant: VariantRecord,
    clinical_note: ClinicalNoteExtraction,
    criteria: tuple[str, ...],
    *,
    automated_config: dict,
    mcp: ClientSession | None = None,
    erepo_client: ERepoClient | None = None,
    evidence_resolver=None,
    vcep_name: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
) -> dict[str, dict]:
    """Return one VA-Spec EvidenceLine per requested code only.

    evaluate_variant_evidence_lines() is this function for all 28 codes. It
    only runs the automated and/or literature machinery actually needed for
    `criteria` - a stub-only or automated-only request never touches
    PubMed/the LLM, and mcp/erepo_client may be left None in that case.
    Raises ValueError up front if `criteria` needs LITERATURE_CODES but
    mcp/erepo_client weren't given, so a caller's sync/async routing mistake
    fails loudly instead of silently returning UNKNOWN literature lines.
    """
    if not isinstance(variant, VariantRecord):
        raise TypeError("variant must be acmg_pipeline.vcf_record.VariantRecord")
    if not isinstance(clinical_note, ClinicalNoteExtraction):
        raise TypeError("clinical_note must be acmg_pipeline.clinical_note.ClinicalNoteExtraction")
    if not isinstance(automated_config, dict):
        raise TypeError("automated_config must be a dictionary")

    unknown = [code for code in criteria if code not in ALL_ACMG_CODES]
    if unknown:
        raise ValueError(f"Unrecognized ACMG code(s): {unknown}")

    requested = set(criteria)
    automated_subset = tuple(code for code in ALL_ACMG_CODES if code in requested and code in AUTOMATED_CODES)
    literature_subset = tuple(code for code in ALL_ACMG_CODES if code in requested and code in LITERATURE_CODES)
    phenotype_segregation_subset = tuple(
        code for code in ALL_ACMG_CODES if code in requested and code in PHENOTYPE_SEGREGATION_CODES
    )
    de_novo_subset = tuple(code for code in ALL_ACMG_CODES if code in requested and code in DE_NOVO_CODES)
    stub_subset = [code for code in criteria if code not in IMPLEMENTED_CODES]

    if literature_subset and (mcp is None or erepo_client is None):
        raise ValueError(
            f"criteria {literature_subset} require the literature workflow "
            "(mcp + erepo_client), but none were provided"
        )

    with _stage_timer(f"all stages ({len(criteria)} criteria)"):
        resolver = None
        if automated_subset:
            resolver = evidence_resolver or ProviderEvidenceResolver.from_config(automated_config)
            # Identity first: the curated context is looked up by the variant's own key, and a
            # request that named its variant only as a transcript HGVS has no key until this
            # runs. It also settles the coordinates every stage's lines are built from, so it
            # finishes before any stage starts. Blocking (Ensembl), so in a thread.
            with _stage_timer("identity"):
                await asyncio.to_thread(_settle_variant, variant, resolver, automated_config)

        # The stages are independent of each other once the variant is settled, so they run at
        # the same time: the automated providers in a thread, the literature criteria and the
        # PP1/BS4/PP4 engine on the event loop (they mostly wait on the LLM and PubMed). Each
        # returns its own {code: line}; nothing here depends on which finishes first.
        stages = []
        if automated_subset:
            stages.append(lambda: asyncio.to_thread(
                _automated_lines, variant, clinical_note, resolver, automated_config, automated_subset))
        if literature_subset:
            stages.append(lambda: _literature_lines(
                variant, clinical_note, literature_subset, mcp, erepo_client,
                vcep_name=vcep_name, full_text_cache=full_text_cache, llm_cache=llm_cache))
        if phenotype_segregation_subset:
            stages.append(lambda: _phenotype_segregation_lines(
                variant, clinical_note, phenotype_segregation_subset, automated_config, erepo_client))
        if de_novo_subset or stub_subset:
            stages.append(lambda: asyncio.to_thread(
                _rule_and_stub_lines, variant, clinical_note, automated_config, de_novo_subset, stub_subset))

        by_code: dict[str, dict] = {}
        for lines in await run_bounded(stages):
            by_code.update(lines)
    return {code: by_code[code] for code in criteria}


# ---------------------------------------------------------------------------
# The stages of evaluate_selected_criteria()
#
# Building a line can fetch (the reference links and curator info in export.py use blocking
# `requests`), and so can everything the automated stage does, so that work runs in threads
# (asyncio.to_thread copies the context, so the LLM provenance recorder and the paper log
# buffer still apply there). The event loop is then free to serve other jobs and polls.
# ---------------------------------------------------------------------------

def _settle_variant(variant: VariantRecord, resolver, automated_config: dict) -> None:
    _resolve_identity(variant, resolver)
    _apply_curated_context(variant, automated_config)


def _automated_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction, resolver,
    automated_config: dict, automated_subset: tuple[str, ...],
) -> dict[str, dict]:
    automated_variant = _automated_variant(variant)
    with _stage_timer("automated providers"):
        resolved = resolver.resolve(
            _provider_identity(variant, clinical_note), automated_variant)
    with _stage_timer("automated criteria and export"):
        # The reviewed assessments are added whatever was asked for: a caller asking only for
        # PP2 must not be answered from a weaker source than one asking for everything.
        services = make_services(
            [*resolved.records,
             *_reviewed_gene_disease_records(automated_variant, automated_config)],
            automated_config.get("population_providers"),
            failures=resolved.failures)
        criterion_variant = _variant_without_vcf_disease_context(variant)
        automated_results = evaluate_automated_record(
            criterion_variant, clinical_note, services, automated_config, criteria=automated_subset,
        )
        automated_by_code = {result.criterion: result for result in automated_results}
        lines = {}
        for code in automated_subset:
            result = automated_by_code.get(code)
            if result is None:
                lines[code] = build_workflow_evidence_line(
                    code, variant, status="unknown",
                    description=f"{code} automated evaluation returned no result.",
                    details={"missingInputs": ["automated criterion result"]},
                )
            else:
                lines[code] = build_automated_evidence_line(result, variant)
        return lines


async def _literature_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction,
    literature_subset: tuple[str, ...], mcp: ClientSession, erepo_client: ERepoClient, *,
    vcep_name: str | None, full_text_cache, llm_cache,
) -> dict[str, dict]:
    with _stage_timer("literature"):
        literature_results = await judge_variant_from_shared_input(
            variant, clinical_note, mcp, erepo_client, criteria=literature_subset,
            vcep_name=vcep_name, full_text_cache=full_text_cache, llm_cache=llm_cache,
        )

    def export() -> dict[str, dict]:
        gene = str(variant.info.get("GENE", ""))
        hgvsc = str(variant.info.get("HGVSC", ""))
        lines = {}
        with _stage_timer("literature export"):
            for code in literature_subset:
                aggregated = literature_results.get(code)
                if aggregated is None:
                    lines[code] = build_workflow_evidence_line(
                        code, variant, status="unknown",
                        description=f"{code} was not evaluated because no literature was resolved.",
                        details={"missingInputs": ["resolvable literature PMID"]},
                    )
                else:
                    lines[code] = build_evidence_line(
                        aggregated, gene, hgvsc, code, vcep_name=vcep_name, variant=variant,
                    )
        return lines

    return await asyncio.to_thread(export)


async def _phenotype_segregation_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction,
    phenotype_segregation_subset: tuple[str, ...], automated_config: dict, erepo_client,
) -> dict[str, dict]:
    with _stage_timer("PP1/BS4/PP4 engine"):
        results = await pp1_bs4_pp4_engine.evaluate(variant, clinical_note, automated_config, erepo_client)

    def export() -> dict[str, dict]:
        with _stage_timer("PP1/BS4/PP4 export"):
            return {code: pp1_bs4_pp4_engine.build_evidence_line(code, results[code], variant)
                    for code in phenotype_segregation_subset}

    return await asyncio.to_thread(export)


def _rule_and_stub_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction, automated_config: dict,
    de_novo_subset: tuple[str, ...], stub_subset: list[str],
) -> dict[str, dict]:
    with _stage_timer("de novo and stub export"):
        lines = {}
        if de_novo_subset:
            de_novo_results = ps2_pm6.evaluate(variant, clinical_note, automated_config)
            for code in de_novo_subset:
                lines[code] = ps2_pm6.build_evidence_line(code, de_novo_results[code], variant)
        for code in stub_subset:
            lines[code] = build_stub_evidence_line(code, variant)
        return lines


async def connect_pubmed(stack: AsyncExitStack) -> ClientSession:
    """
    Connects to the PubMed MCP server. The number of values returned by
    streamablehttp_client differs by mcp version (confirmed with mcp==1.9.4:
    3 values - read_stream, write_stream, get_session_id_callback. Directly
    unpacking as `read, write = ...` assuming 2 values raises
    "ValueError: too many values to unpack", which actually occurred). Using
    only the first two elements makes this work whether the installed mcp
    version returns 2 or 3 values.
    """
    ctx = await stack.enter_async_context(streamable_http_client(MCP_SERVERS["pubmed"]))
    read, write = ctx[0], ctx[1]
    mcp = await stack.enter_async_context(ClientSession(read, write))
    await mcp.initialize()
    return mcp
