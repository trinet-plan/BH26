"""
pubmed.py
Everything this project reads from the PubMed MCP server: the connection (connect_pubmed()),
the tool-call wrapper that waits out rate limits and bounds in-flight requests per session
(call_tool_safe()), full-text fetching with the abstract fallback (fetch_full_text()), and
the live candidate search used when ERepo cites nothing (search_candidate_pmids()).

Used by acmg_pipeline.literature (per-paper judgment) and by the PP4/PP1/condition
literature searches; it imports none of them.

[Important note]
  This module assumes reachability to the PubMed MCP server (pubmed.mcp.claude.com), which
  is not reachable from the development sandbox, so actual runtime verification has to
  happen in the user's own environment (see the design doc appendix on known
  network-allowlist constraints).

[Requirements]
  pip install mcp
"""

import asyncio
import json
import re
import weakref
from contextlib import AsyncExitStack, nullcontext

from mcp import ClientSession
from mcp import types as mcp_types

from acmg_pipeline.concurrency import mcp_concurrency
from acmg_pipeline.gate import _protein_equivalents
from acmg_pipeline.mcp_compat import streamable_http_client
from acmg_pipeline.run_log import show

# ---------------------------------------------------------------------------
# Configuration (reused from mcp_sample_multi.py)
# ---------------------------------------------------------------------------
MCP_SERVERS = {
    "pubmed": "https://pubmed.mcp.claude.com/mcp",
}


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
# Live PubMed search for candidate PMIDs (when ERepo cites nothing)
# ---------------------------------------------------------------------------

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
