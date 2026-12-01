"""PubMed MCP rate limits, the speculative abstract request, cache eviction under concurrent
removal, and per-paper log blocks (ported from the unmerged fix/reproducible-records branch)."""

import asyncio
import json
from pathlib import Path

import pytest
from mcp import types as mcp_types

from acmg_pipeline import pipeline
from acmg_pipeline.atomic_write import oldest_first
from acmg_pipeline.fulltext_cache import DiskBackedFullTextCache
from acmg_pipeline.llm_cache import DiskBackedLLMCache

THROTTLED = {"code": "RATE_LIMIT_EXCEEDED", "message": "Too many requests", "details": {"retryAfter": 0}}


def _result(payload) -> mcp_types.CallToolResult:
    text = payload if isinstance(payload, str) else json.dumps(payload)
    return mcp_types.CallToolResult(content=[mcp_types.TextContent(type="text", text=text)])


@pytest.fixture(autouse=True)
def quiet_log(monkeypatch, tmp_path):
    """show()/log() write to a temporary log file, not to logs/."""
    path = tmp_path / "run.log"
    monkeypatch.setattr(pipeline, "_log_path", lambda: path)
    monkeypatch.setattr(pipeline, "MCP_RATE_LIMIT_BACKOFF_SEC", 0.0)
    return path


class FakeMCP:
    """Answers the four PubMed tools; `answers[name]` is a list of replies, used in turn."""

    def __init__(self, answers, delays=None):
        self.answers = {name: list(replies) for name, replies in answers.items()}
        self.delays = delays or {}
        self.calls: list[str] = []
        self.finished: list[str] = []

    async def call_tool(self, name, arguments=None, *args, **kwargs):
        self.calls.append(name)
        if name in self.delays:
            await asyncio.sleep(self.delays[name])
        replies = self.answers[name]
        reply = replies.pop(0) if len(replies) > 1 else replies[0]
        self.finished.append(name)
        if isinstance(reply, Exception):
            raise reply
        return _result(reply)


PMC = {"records": [{"pmid": "1", "pmcid": "PMC1"}]}
NO_PMC = {"records": [{"pmid": "1"}]}
ARTICLE = {"articles": [{"full_text": "the full text", "doi": "10.1/x"}]}
METADATA = {"articles": [{"abstract": "the abstract"}]}


# -- rate limits -------------------------------------------------------------------

def test_a_rate_limited_reply_is_waited_out_and_asked_again():
    mcp = FakeMCP({"search_articles": [THROTTLED, THROTTLED, {"pmids": ["7"]}]})
    result = asyncio.run(pipeline.call_tool_safe(mcp, "search_articles", {"query": "x"}))
    assert json.loads(result.content[0].text) == {"pmids": ["7"]}
    assert mcp.calls == ["search_articles"] * 3


def test_it_waits_for_retry_after_plus_a_backoff(monkeypatch):
    waits = []

    async def fake_sleep(seconds):
        waits.append(seconds)

    monkeypatch.setattr(pipeline, "MCP_RATE_LIMIT_BACKOFF_SEC", 0.5)
    monkeypatch.setattr(pipeline.asyncio, "sleep", fake_sleep)
    throttled = {**THROTTLED, "details": {"retryAfter": 2}}
    mcp = FakeMCP({"search_articles": [throttled, throttled, {"pmids": []}]})
    asyncio.run(pipeline.call_tool_safe(mcp, "search_articles", {}))
    assert waits == [2.5, 3.0]


def test_it_gives_up_after_the_last_retry(monkeypatch):
    monkeypatch.setattr(pipeline, "MCP_RATE_LIMIT_RETRIES", 2)
    mcp = FakeMCP({"search_articles": [THROTTLED]})
    result = asyncio.run(pipeline.call_tool_safe(mcp, "search_articles", {}))
    assert json.loads(result.content[0].text)["code"] == "RATE_LIMIT_EXCEEDED"
    assert len(mcp.calls) == 3


def test_only_the_throttle_reply_counts_as_one():
    assert pipeline._rate_limit_retry_after(_result(THROTTLED)) == 0.0
    assert pipeline._rate_limit_retry_after(_result({"pmids": []})) is None
    assert pipeline._rate_limit_retry_after(_result("RATE_LIMIT_EXCEEDED but not JSON")) is None
    # A paper that merely mentions the phrase is not a throttle reply.
    paper = {"articles": [{"full_text": "RATE_LIMIT_EXCEEDED " + "x" * 3000}]}
    assert pipeline._rate_limit_retry_after(_result(paper)) is None
    assert pipeline._rate_limit_retry_after(_result({**THROTTLED, "details": {}})) == 2.0


def test_a_throttled_full_text_fetch_no_longer_falls_back_to_the_abstract():
    mcp = FakeMCP({
        "convert_article_ids": [PMC],
        "get_full_text_article": [THROTTLED, ARTICLE],
        "get_article_metadata": [METADATA],
    })
    text, note = asyncio.run(pipeline.fetch_full_text(mcp, "1"))
    assert text == "the full text"
    assert note.startswith("Fetched from PubMed. PMCID=PMC1")


# -- the speculative abstract request ----------------------------------------------

def test_the_abstract_request_is_finished_not_cancelled_when_the_full_text_wins():
    mcp = FakeMCP({"convert_article_ids": [PMC], "get_full_text_article": [ARTICLE],
                   "get_article_metadata": [METADATA]},
                  delays={"get_article_metadata": 0.1})
    text, _note = asyncio.run(pipeline.fetch_full_text(mcp, "1"))
    assert text == "the full text"
    # Done before fetch_full_text returned, so its reply cannot land on a closed session.
    assert "get_article_metadata" in mcp.finished


def test_the_abstract_request_is_finished_when_the_fetch_fails():
    mcp = FakeMCP({"convert_article_ids": [RuntimeError("MCP down")],
                   "get_article_metadata": [METADATA]},
                  delays={"get_article_metadata": 0.05})
    with pytest.raises(RuntimeError, match="MCP down"):
        asyncio.run(pipeline.fetch_full_text(mcp, "1"))
    assert "get_article_metadata" in mcp.finished


def test_an_unused_failed_abstract_request_is_ignored():
    mcp = FakeMCP({"convert_article_ids": [PMC], "get_full_text_article": [ARTICLE],
                   "get_article_metadata": [RuntimeError("metadata down")]},
                  delays={"get_article_metadata": 0.05})
    text, _note = asyncio.run(pipeline.fetch_full_text(mcp, "1"))
    assert text == "the full text"


def test_a_hung_abstract_request_is_cancelled_after_the_time_limit(monkeypatch):
    monkeypatch.setattr(pipeline, "DRAIN_TIMEOUT_SEC", 0.05)
    mcp = FakeMCP({"convert_article_ids": [PMC], "get_full_text_article": [ARTICLE],
                   "get_article_metadata": [METADATA]},
                  delays={"get_article_metadata": 30})

    async def timed():
        loop = asyncio.get_running_loop()
        t0 = loop.time()
        result = await pipeline.fetch_full_text(mcp, "1")
        return result, loop.time() - t0

    (text, _note), elapsed = asyncio.run(timed())
    assert text == "the full text"
    assert elapsed < 5
    assert "get_article_metadata" not in mcp.finished


def test_the_abstract_path_is_unchanged():
    mcp = FakeMCP({"convert_article_ids": [NO_PMC], "get_article_metadata": [METADATA]})
    text, note = asyncio.run(pipeline.fetch_full_text(mcp, "1"))
    assert text.startswith("[ABSTRACT ONLY") and text.endswith("the abstract")
    assert note.startswith("PMID:1 is not in PMC")


# -- eviction while another job removes files --------------------------------------

def test_oldest_first_skips_files_that_vanished(tmp_path):
    old, new = tmp_path / "old.json", tmp_path / "new.json"
    old.write_text("{}")
    new.write_text("{}")
    import os
    os.utime(old, (1, 1))
    assert oldest_first([new, tmp_path / "gone.json", old]) == [old, new]


def _age(directory: Path) -> None:
    """Make every entry so far clearly older than the next one written."""
    import os
    for path in directory.glob("*.json"):
        os.utime(path, (1, 1))


def _vanishing(monkeypatch, victim: str):
    """Make `victim` disappear between the directory listing and its stat()."""
    real_stat = Path.stat

    def stat(self, *args, **kwargs):
        if self.name == victim:
            raise FileNotFoundError(self)
        return real_stat(self, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", stat)


def test_llm_cache_eviction_tolerates_a_vanished_file(tmp_path, monkeypatch):
    cache = DiskBackedLLMCache(tmp_path, max_files=2, evict_batch=1)
    cache[("m", "a")] = ({}, {})
    cache[("m", "b")] = ({}, {})
    _age(tmp_path)
    _vanishing(monkeypatch, cache._path("m", "a").name)
    cache[("m", "c")] = ({}, {})  # over capacity: evicts, and must not raise
    assert cache.get(("m", "c")) == ({}, {})


def test_fulltext_cache_eviction_tolerates_a_vanished_file(tmp_path, monkeypatch):
    cache = DiskBackedFullTextCache(tmp_path, max_files=2, evict_batch=1)
    cache["1"] = ("a", "n")
    cache["2"] = ("b", "n")
    _age(tmp_path)
    _vanishing(monkeypatch, "1.json")
    cache["3"] = ("c", "n")
    assert cache.get("3") == ("c", "n")


# -- one block of output per paper ------------------------------------------------

def _judge_two_papers_at_once(monkeypatch):
    delays = {"slow": 0.1, "fast": 0.01}

    async def fetch(mcp, pmid, cache=None):
        await asyncio.sleep(delays[pmid])
        return None, f"no text for {pmid}"

    monkeypatch.setattr(pipeline, "fetch_full_text", fetch)

    async def both():
        return await asyncio.gather(*[
            pipeline.judge_single_paper(pipeline.PS3BS3_ENGINE, object(), pmid, "G", "c.1A>G",
                                        "p.Met1Val", ["M1V"], None, "PS3")
            for pmid in ("slow", "fast")
        ])

    return asyncio.run(both())


def test_a_papers_lines_are_printed_and_logged_as_one_block(monkeypatch, capsys, quiet_log):
    contributions = _judge_two_papers_at_once(monkeypatch)
    assert [c.pmid for c in contributions] == ["slow", "fast"]

    printed = capsys.readouterr().out
    fast_block = ("\n--- PMID:fast [PS3] ---\n[Full text] no text for fast\n"
                  "  -> Full text unavailable; PMID:fast contributes no evidence (skipping the LLM call)\n")
    slow_block = fast_block.replace("fast", "slow")
    # The fast paper finishes first; neither paper's lines are split by the other's.
    assert printed == fast_block + slow_block
    assert quiet_log.read_text(encoding="utf-8") == fast_block + slow_block


def test_a_failing_paper_still_writes_its_lines(monkeypatch, capsys):
    async def fetch(mcp, pmid, cache=None):
        pipeline.show("about to fail")
        raise RuntimeError("boom")

    monkeypatch.setattr(pipeline, "fetch_full_text", fetch)
    with pytest.raises(RuntimeError):
        asyncio.run(pipeline.judge_single_paper(pipeline.PS3BS3_ENGINE, object(), "9", "G", "c.1A>G",
                                                "p.Met1Val", ["M1V"], None, "PS3"))
    assert capsys.readouterr().out == "\n--- PMID:9 [PS3] ---\nabout to fail\n"


def test_outside_a_paper_lines_are_written_at_once(capsys, quiet_log):
    pipeline.show("hello")
    pipeline.log("only logged")
    assert capsys.readouterr().out == "hello\n"
    assert quiet_log.read_text(encoding="utf-8") == "hello\nonly logged\n"
