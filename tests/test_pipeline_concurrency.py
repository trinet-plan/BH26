"""Concurrency inside the literature workflow: what runs at once, and that results do not change.

The output-level check (the whole API output at LLM_MAX_CONCURRENCY=4 against the golden files)
is in test_golden_pipeline.py; these are the pieces underneath it.
"""

import asyncio
import json
import time

import httpx2
import pytest
from mcp import types as mcp_types

from acmg_pipeline import literature, pipeline, pp4_literature_search, pubmed, run_log
from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.concurrency import judge_in_windows, run_bounded
from conftest import make_variant

LLM_DELAY = 0.2

_PS3_ANSWER = {
    "variant_matching": {"match_status": "matched", "match_type": "hgvsc", "confidence": "high",
                         "notes": "x"},
    "experiments": [], "multiple_assay_types_in_paper": False, "single_study_only": True,
    "overall_evidence": {"direction": "not_clear", "strength_hint": "not_clear",
                         "rationale": "No assay of the target variant."},
}


@pytest.fixture
def slow_llm(monkeypatch):
    """A fake LLM server behind the real gateway that takes LLM_DELAY per answer."""
    monkeypatch.setenv("LLM_PROVIDER", "vllm")
    monkeypatch.setenv("VLLM_BASE_URL", "http://llm.test/v1/")
    monkeypatch.setenv("VLLM_API_KEY", "test-key")
    for name in ("LLM_MAX_CONCURRENCY", "LLM_TIMEOUT_SEC", "LLM_MAX_RETRIES"):
        monkeypatch.delenv(name, raising=False)

    class Server:
        prompts: list[str] = []
        in_flight = 0
        max_in_flight = 0
        started: list[float] = []
        finished: list[float] = []

        @property
        def busy_span(self) -> float:
            """From the first request arriving to the last answer leaving."""
            return max(self.finished) - min(self.started)

    server = Server()
    server.prompts, server.started, server.finished = [], [], []

    async def handle_async_request(transport, request):
        await request.aread()
        body = json.loads(request.content)
        server.prompts.append(body["messages"][-1]["content"])
        server.started.append(time.perf_counter())
        server.in_flight += 1
        server.max_in_flight = max(server.max_in_flight, server.in_flight)
        try:
            await asyncio.sleep(LLM_DELAY)
        finally:
            server.in_flight -= 1
            server.finished.append(time.perf_counter())
        return httpx2.Response(200, request=request, json={
            "id": "x", "object": "chat.completion", "created": 0, "model": "fake",
            "choices": [{"index": 0, "finish_reason": "stop",
                         "message": {"role": "assistant", "content": json.dumps(_PS3_ANSWER)}}],
            "usage": {"prompt_tokens": 3, "completion_tokens": 2, "total_tokens": 5},
        })

    monkeypatch.setattr(httpx2.AsyncHTTPTransport, "handle_async_request", handle_async_request)
    return server


@pytest.fixture
def quiet(monkeypatch, tmp_path):
    monkeypatch.setattr(run_log, "_log_path", lambda: tmp_path / "run.log")


def _papers(monkeypatch, pmids):
    async def fetch(mcp, pmid, cache=None):
        return f"paper {pmid} text", f"note for {pmid}"

    monkeypatch.setattr(literature, "fetch_full_text", fetch)
    return list(pmids)


# -- run_bounded / judge_in_windows ----------------------------------------------------

def test_run_bounded_keeps_input_order():
    async def item(i):
        await asyncio.sleep(0.01 * (5 - i))  # the last one finishes first
        return i

    assert asyncio.run(run_bounded([lambda i=i: item(i) for i in range(5)])) == [0, 1, 2, 3, 4]


def test_run_bounded_fails_fast_and_leaves_nothing_running():
    finished, cancelled = [], []

    async def slow(i):
        try:
            await asyncio.sleep(5)
            finished.append(i)
        except asyncio.CancelledError:
            cancelled.append(i)
            raise

    async def boom():
        await asyncio.sleep(0.01)
        raise ValueError("boom")

    async def main():
        t0 = time.perf_counter()
        with pytest.raises(ValueError, match="boom"):
            await run_bounded([lambda: slow(0), boom, lambda: slow(2)])
        return time.perf_counter() - t0

    assert asyncio.run(main()) < 1
    assert finished == [] and sorted(cancelled) == [0, 2]


def test_run_bounded_respects_its_limit():
    running, peak = 0, 0

    async def item():
        nonlocal running, peak
        running += 1
        peak = max(peak, running)
        await asyncio.sleep(0.01)
        running -= 1

    asyncio.run(run_bounded([item] * 6, limit=2))
    assert peak == 2


@pytest.mark.parametrize("window, judged", [(1, [0, 1, 2]), (4, [0, 1, 2, 3])])
def test_windows_take_the_first_accepted_item_in_order(window, judged):
    """At window 1 the loop judges exactly what the one-by-one loop did; wider windows may
    judge a few more items, but the accepted one is still the first in order."""
    seen = []

    async def judge(i):
        seen.append(i)
        await asyncio.sleep(0.01 * (6 - i))
        return i >= 2  # items 2, 3, ... would be accepted

    async def first():
        async for item, accepted in judge_in_windows(range(6), judge, window=window):
            if accepted:
                return item

    assert asyncio.run(first()) == 2
    assert sorted(seen) == judged


# -- per-paper LLM calls overlap -----------------------------------------------------

def _judge_four_papers(monkeypatch):
    pmids = _papers(monkeypatch, ["1", "2", "3", "4"])
    return asyncio.run(literature.judge_variant(
        literature.PS3BS3_ENGINE, object(), pmids, "MYH7", "c.1594T>C", "p.Ser532Pro",
        ["S532P"], None, "PS3"))


def test_papers_llm_calls_overlap_when_the_gateway_allows(slow_llm, monkeypatch, quiet):
    monkeypatch.setenv("LLM_MAX_CONCURRENCY", "4")
    aggregated = _judge_four_papers(monkeypatch)

    assert len(slow_llm.prompts) == 4
    assert slow_llm.max_in_flight == 4
    # Four calls of LLM_DELAY each, answered together: well under two calls' worth. (Timed at
    # the server, so the client's one-off start-up cost is not counted.)
    assert slow_llm.busy_span < 2 * LLM_DELAY
    # Aggregated in PMID order whatever order the answers came back in.
    assert [c.pmid for c in aggregated.contributions] == ["1", "2", "3", "4"]


def test_papers_llm_calls_queue_at_the_default_of_one(slow_llm, monkeypatch, quiet):
    aggregated = _judge_four_papers(monkeypatch)

    assert slow_llm.max_in_flight == 1
    assert slow_llm.busy_span >= 4 * LLM_DELAY * 0.9
    assert [c.pmid for c in aggregated.contributions] == ["1", "2", "3", "4"]


def test_concurrent_ps3_and_bs3_still_read_each_paper_once(slow_llm, monkeypatch, quiet):
    """PS3 and BS3 run at the same time; the second waits for the first one's read."""
    monkeypatch.setenv("LLM_MAX_CONCURRENCY", "4")
    pmids = _papers(monkeypatch, ["1", "2", "3"])

    async def resolve(*args, **kwargs):
        return pmids, "erepo"

    monkeypatch.setattr(literature, "resolve_pmids_for_variant", resolve)
    variant = make_variant({"GENE": "MYH7", "HGVSC": "c.1594T>C", "HGVSP": "p.Ser532Pro"})
    results = asyncio.run(literature.judge_variant_from_shared_input(
        variant, ClinicalNoteExtraction(), object(), object(), criteria=("PS3", "BS3")))

    assert len(slow_llm.prompts) == 3
    for code in ("PS3", "BS3"):
        assert [c.pmid for c in results[code].contributions] == pmids
    assert all(a.result.judgment is b.result.judgment
               for a, b in zip(results["PS3"].contributions, results["BS3"].contributions))


def test_a_cached_paper_is_fetched_once_and_then_read_from_the_cache(monkeypatch, quiet):
    """With a full-text cache, PS4 and BP5 see the cache hit PS3's fetch left, as they did
    when the criteria ran one after another, rather than all missing at once."""
    fetched = []

    async def uncached(mcp, pmid):
        fetched.append(pmid)
        await asyncio.sleep(0.02)
        return None, f"PMID:{pmid} is not in PMC (no PMCID)."

    async def resolve(*args, **kwargs):
        return ["1", "2"], "erepo"

    monkeypatch.setattr(pubmed, "_fetch_full_text_uncached", uncached)
    monkeypatch.setattr(literature, "resolve_pmids_for_variant", resolve)
    variant = make_variant({"GENE": "MYH7", "HGVSC": "c.1594T>C", "HGVSP": "p.Ser532Pro"})
    cache: dict = {}
    results = asyncio.run(literature.judge_variant_from_shared_input(
        variant, ClinicalNoteExtraction(), object(), object(),
        criteria=("PS3", "PS4", "BP5"), full_text_cache=cache))

    assert sorted(fetched) == ["1", "2"]
    ps3_hint = results["PS3"].contributions[0].result.curator_hints[0].message
    ps4_hint = results["PS4"].contributions[0].result.curator_hints[0].message
    assert "full_text_cache hit" not in ps3_hint
    assert "full_text_cache hit" in ps4_hint


# -- stage timings ---------------------------------------------------------------------------

def test_each_stage_logs_how_long_it_took(monkeypatch, tmp_path):
    from acmg_pipeline.classification import ALL_ACMG_CODES, IMPLEMENTED_CODES

    log_file = tmp_path / "run.log"
    monkeypatch.setattr(run_log, "_log_path", lambda: log_file)
    stub = next(code for code in ALL_ACMG_CODES if code not in IMPLEMENTED_CODES)
    lines = asyncio.run(pipeline.evaluate_selected_criteria(
        make_variant({"GENE": "MYH7", "HGVSC": "c.1594T>C"}), ClinicalNoteExtraction(),
        ("PS2", stub), automated_config={}))

    assert list(lines) == ["PS2", stub]
    logged = log_file.read_text(encoding="utf-8")
    # Written from the worker thread that built the lines, and by the caller at the end.
    assert "[timing] de novo and stub export: " in logged
    assert "[timing] all stages (2 criteria): " in logged


# -- PubMed MCP: a bounded number of requests per session ---------------------------------

def test_one_session_has_at_most_the_configured_requests_in_flight(monkeypatch):
    monkeypatch.setenv("ACMG_MCP_CONCURRENCY", "2")

    class Session:
        in_flight = 0
        peak = 0

        async def call_tool(self, name, arguments):
            Session.in_flight += 1
            Session.peak = max(Session.peak, Session.in_flight)
            await asyncio.sleep(0.01)
            Session.in_flight -= 1
            return mcp_types.CallToolResult(content=[mcp_types.TextContent(type="text", text="{}")])

    async def many():
        session = Session()
        await asyncio.gather(*[pubmed.call_tool_safe(session, "x", {}) for _ in range(6)])

    asyncio.run(many())
    assert Session.peak == 2


# -- first-hit literature searches ------------------------------------------------------

class _NoSession:
    pass


def test_yield_search_judges_one_paper_at_a_time_by_default(monkeypatch):
    judged = []

    async def connect(stack):
        return _NoSession()

    async def search(mcp, gene, hgvsp=None, disease=None, max_results=10):
        return []

    async def fetch(mcp, pmid, cache=None):
        return f"text {pmid}", "note"

    async def judge(gene, phenotype, text, pmid):
        judged.append(pmid)
        if pmid == "2":
            return {"yield_percent_stated": 40, "is_overall_yield": True,
                    "cohort_ascertainment": "gene_specific", "no_yield_statistic_found": False}
        return {"no_yield_statistic_found": True}

    monkeypatch.delenv("LLM_MAX_CONCURRENCY", raising=False)
    monkeypatch.setattr(pubmed, "connect_pubmed", connect)
    monkeypatch.setattr(pubmed, "search_candidate_pmids", search)
    monkeypatch.setattr(pubmed, "fetch_full_text", fetch)
    monkeypatch.setattr(pp4_literature_search, "_judge_paper_for_yield", judge)
    preferred = ("1", "2", "3", "4", "5")

    result = asyncio.run(pp4_literature_search.search_diagnostic_yield(
        "MYH7", "hypertrophic cardiomyopathy", preferred_pmids=preferred))
    assert (result.found, result.pmid, judged) == (True, "2", ["1", "2"])

    judged.clear()
    monkeypatch.setenv("LLM_MAX_CONCURRENCY", "4")
    result = asyncio.run(pp4_literature_search.search_diagnostic_yield(
        "MYH7", "hypertrophic cardiomyopathy", preferred_pmids=preferred))
    # Same answer; the rest of the first window was judged alongside it.
    assert (result.found, result.pmid, sorted(judged)) == (True, "2", ["1", "2", "3", "4"])
