"""The async LLM gateway (acmg_pipeline.llm_client): concurrency limit, timeout, retries,
cache, served-model counting, and the one JSON extractor."""

import asyncio
import contextvars
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import httpx2
import openai
import pytest

from acmg_pipeline import llm_client
from acmg_pipeline.llm_client import chat_json, chat_text, extract_json, recording_served_models

REPO = Path(__file__).resolve().parent.parent


def _completion(request, content="{}", model="served-model"):
    return httpx2.Response(200, request=request, json={
        "id": "x", "object": "chat.completion", "created": 0, "model": model,
        "choices": [{"index": 0, "finish_reason": "stop",
                     "message": {"role": "assistant", "content": content}}],
        "usage": {"prompt_tokens": 3, "completion_tokens": 2, "total_tokens": 5},
    })


@pytest.fixture
def llm(monkeypatch):
    """A fake LLM server behind the real gateway; `llm.handler` decides each answer."""
    monkeypatch.setenv("LLM_PROVIDER", "vllm")
    monkeypatch.setenv("VLLM_BASE_URL", "http://llm.test/v1/")
    monkeypatch.setenv("VLLM_API_KEY", "test-key")
    monkeypatch.setenv("VLLM_MODEL", "model-a")
    for name in ("LLM_MAX_CONCURRENCY", "LLM_TIMEOUT_SEC", "LLM_MAX_RETRIES", "LLM_REASONING_EFFORT"):
        monkeypatch.delenv(name, raising=False)

    class Server:
        requests: list = []
        in_flight = 0
        max_in_flight = 0

        async def handler(self, request):
            return _completion(request)

    server = Server()
    server.requests = []

    async def handle_async_request(transport, request):
        await request.aread()
        server.requests.append(request)
        server.in_flight += 1
        server.max_in_flight = max(server.max_in_flight, server.in_flight)
        try:
            return await server.handler(request)
        finally:
            server.in_flight -= 1

    monkeypatch.setattr(httpx2.AsyncHTTPTransport, "handle_async_request", handle_async_request)
    return server


def _slow(seconds, content="{}"):
    """A handler that takes `seconds`, and times out the way the real transport would."""
    async def handler(request):
        read_timeout = request.extensions["timeout"]["read"]
        if read_timeout is not None and seconds > read_timeout:
            await asyncio.sleep(read_timeout)
            raise httpx2.ReadTimeout("fake read timeout", request=request)
        await asyncio.sleep(seconds)
        return _completion(request, content)
    return handler


async def _ask_many(n):
    return await asyncio.gather(*[chat_text("system", f"question {i}") for i in range(n)])


# -- concurrency -----------------------------------------------------------------

def test_one_request_at_a_time_by_default(llm):
    llm.handler = _slow(0.02)
    answers = asyncio.run(_ask_many(4))
    assert [text for text, _ in answers] == ["{}"] * 4
    assert llm.max_in_flight == 1


def test_the_limit_comes_from_the_environment(llm, monkeypatch):
    monkeypatch.setenv("LLM_MAX_CONCURRENCY", "2")
    llm.handler = _slow(0.05)
    asyncio.run(_ask_many(5))
    assert llm.max_in_flight == 2


def test_each_event_loop_gets_its_own_limit_and_client(llm):
    """asyncio.run() again and again (scripts, tests) must not reuse a dead loop's semaphore."""
    llm.handler = _slow(0.01)
    for _ in range(3):
        asyncio.run(_ask_many(3))
    assert len(llm.requests) == 9
    assert llm.max_in_flight == 1


def test_stats_separate_waiting_for_a_slot_from_the_request(llm):
    """With one slot, the second of two calls waits about one call's time and then takes
    about one call's time; logging the sum as the request time read as a slow model."""
    llm.handler = _slow(0.2)
    (_, first), (_, second) = asyncio.run(_ask_many(2))
    waits = sorted([first["wait_sec"], second["wait_sec"]])
    assert waits[0] < 0.1 and waits[1] >= 0.15
    assert all(0.15 <= s["elapsed_sec"] < 0.35 for s in (first, second))


# -- reasoning effort ------------------------------------------------------------

def _body(request) -> dict:
    return json.loads(request.content)


def test_no_reasoning_effort_is_sent_by_default(llm):
    asyncio.run(chat_text("system", "q"))
    assert "chat_template_kwargs" not in _body(llm.requests[0])
    assert "reasoningEffort" not in llm_client.llm_provenance({})


def test_the_reasoning_effort_goes_to_the_chat_template(llm, monkeypatch):
    """Qwen's template takes low/medium/xhigh, GLM's low/high/max (2026-12-02)."""
    monkeypatch.setenv("LLM_REASONING_EFFORT", " low ")
    asyncio.run(chat_text("system", "q"))
    assert _body(llm.requests[0])["chat_template_kwargs"] == {"reasoning_effort": "low"}
    assert llm_client.llm_provenance({})["reasoningEffort"] == "low"


def test_the_effort_joins_a_caller_s_own_template_options(llm, monkeypatch):
    monkeypatch.setenv("LLM_REASONING_EFFORT", "medium")
    asyncio.run(llm_client.chat_completion(
        [{"role": "user", "content": "q"}],
        extra_body={"chat_template_kwargs": {"other": 1}, "top_k": 5}))
    body = _body(llm.requests[0])
    assert body["chat_template_kwargs"] == {"other": 1, "reasoning_effort": "medium"}
    assert body["top_k"] == 5


def test_answers_at_another_effort_do_not_share_a_cache_entry(llm, monkeypatch):
    cache = {}
    asyncio.run(chat_json("system", "q", cache=cache))
    monkeypatch.setenv("LLM_REASONING_EFFORT", "low")
    asyncio.run(chat_json("system", "q", cache=cache))
    assert len(llm.requests) == 2
    assert sorted(model for model, _ in cache) == ["model-a", "model-a [reasoning_effort=low]"]


# -- timeout and retries ---------------------------------------------------------

def test_waiting_for_a_slot_does_not_count_against_the_timeout(llm, monkeypatch):
    monkeypatch.setenv("LLM_TIMEOUT_SEC", "0.3")
    monkeypatch.setenv("LLM_MAX_RETRIES", "0")
    llm.handler = _slow(0.15)
    t0 = time.perf_counter()
    answers = asyncio.run(_ask_many(4))  # 0.6 s in all, 0.15 s each once sent
    assert time.perf_counter() - t0 >= 0.6
    assert len(answers) == 4
    assert all(r.extensions["timeout"]["read"] == 0.3 for r in llm.requests)


def test_a_request_slower_than_the_timeout_fails(llm, monkeypatch):
    monkeypatch.setenv("LLM_TIMEOUT_SEC", "0.05")
    monkeypatch.setenv("LLM_MAX_RETRIES", "0")
    llm.handler = _slow(0.2)
    with pytest.raises(openai.APITimeoutError):
        asyncio.run(chat_text("system", "slow"))


def test_the_timeout_defaults_to_600_seconds(llm):
    asyncio.run(chat_text("system", "hi"))
    assert llm.requests[0].extensions["timeout"]["read"] == 600.0


def _failing_first(times):
    calls = {"n": 0}

    async def handler(request):
        calls["n"] += 1
        if calls["n"] <= times:
            return httpx2.Response(500, request=request, headers={"retry-after-ms": "1"},
                                   json={"error": {"message": "busy"}})
        return _completion(request)
    return handler


def test_the_sdk_retries_twice_by_default(llm):
    llm.handler = _failing_first(2)
    text, _ = asyncio.run(chat_text("system", "hi"))
    assert text == "{}"
    assert len(llm.requests) == 3


def test_retries_come_from_the_environment(llm, monkeypatch):
    monkeypatch.setenv("LLM_MAX_RETRIES", "0")
    llm.handler = _failing_first(1)
    with pytest.raises(openai.InternalServerError):
        asyncio.run(chat_text("system", "hi"))
    assert len(llm.requests) == 1


def test_a_bad_setting_is_reported_by_name(llm, monkeypatch):
    monkeypatch.setenv("LLM_MAX_CONCURRENCY", "0")
    with pytest.raises(RuntimeError, match="LLM_MAX_CONCURRENCY"):
        asyncio.run(chat_text("system", "hi"))


# -- what is sent and returned ---------------------------------------------------

def test_messages_model_and_stats(llm):
    text, stats = asyncio.run(chat_text("the system", "the user"))
    body = json.loads(llm.requests[0].content)
    assert body["model"] == "model-a"
    assert body["messages"] == [{"role": "system", "content": "the system"},
                                {"role": "user", "content": "the user"}]
    assert text == "{}"
    assert stats["prompt_tokens"] == 3 and stats["completion_tokens"] == 2
    assert stats["cache_hit"] is False and stats["elapsed_sec"] >= 0


def test_chat_json_parses_the_answer(llm):
    async def handler(request):
        return _completion(request, 'Sure:\n```json\n{"direction": "PS3"}\n```')
    llm.handler = handler
    parsed, _ = asyncio.run(chat_json("system", "user"))
    assert parsed == {"direction": "PS3"}


# -- cache -----------------------------------------------------------------------

def test_a_cache_hit_makes_no_request(llm):
    cache = {("model-a", "the prompt"): ({"direction": "BS3"}, {"elapsed_sec": 9.0, "prompt_tokens": 1})}
    parsed, stats = asyncio.run(chat_json("system", "the prompt", cache=cache))
    assert parsed == {"direction": "BS3"}
    assert stats == {"elapsed_sec": 0.0, "prompt_tokens": 1, "cache_hit": True}
    assert llm.requests == []


def test_a_miss_is_stored_under_model_and_user_prompt(llm, tmp_path):
    from acmg_pipeline.llm_cache import DiskBackedLLMCache

    async def handler(request):
        return _completion(request, '{"a": 1}')
    llm.handler = handler
    cache = DiskBackedLLMCache(tmp_path)
    parsed, stats = asyncio.run(chat_json("system", "the prompt", cache=cache))
    assert parsed == {"a": 1} and stats["cache_hit"] is False
    assert cache.get(("model-a", "the prompt")) == ({"a": 1}, stats)
    # And the next identical question is answered from it.
    _, again = asyncio.run(chat_json("system", "the prompt", cache=cache))
    assert again["cache_hit"] is True
    assert len(llm.requests) == 1


def test_an_unparseable_answer_raises_and_is_not_cached(llm):
    async def handler(request):
        return _completion(request, "I cannot answer that.")
    llm.handler = handler
    cache = {}
    with pytest.raises(ValueError):
        asyncio.run(chat_json("system", "the prompt", cache=cache))
    assert cache == {}


# -- served-model counting -------------------------------------------------------

def test_concurrent_answers_are_all_counted(llm, monkeypatch):
    monkeypatch.setenv("LLM_MAX_CONCURRENCY", "8")
    llm.handler = _slow(0.01)
    with recording_served_models() as served:
        asyncio.run(_ask_many(24))
    assert served == {"served-model": 24}


def test_counting_from_many_threads_loses_nothing():
    request = httpx2.Request("POST", "http://llm.test/v1/chat/completions")

    def one_thread(context):
        async def note_many():
            for _ in range(300):
                response = httpx2.Response(200, request=request, json={"model": "m"})
                await llm_client._note_served_model(response)
        context.run(asyncio.run, note_many())

    with recording_served_models() as served:
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(one_thread, [contextvars.copy_context() for _ in range(8)]))
    assert served == {"m": 2400}


# -- the one JSON extractor ------------------------------------------------------

def test_fenced_and_prose_wrapped_json_parse_as_before():
    assert extract_json('```json\n{"a": {"b": 1}}\n```') == {"a": {"b": 1}}
    assert extract_json('Here it is: {"a": 1} - done') == {"a": 1}


def test_a_think_block_is_skipped():
    raw = '<think>maybe {"a": 0} or {not json</think>\n{"a": 1}'
    assert extract_json(raw) == {"a": 1}
    assert extract_json('reasoning {x}</think>{"a": 2}') == {"a": 2}


def test_text_after_the_object_no_longer_spoils_it():
    assert extract_json('{"a": 1}\nNote: values are in {curly} braces') == {"a": 1}
    assert extract_json('The {placeholder} first, then {"a": 1}') == {"a": 1}


def test_no_object_raises_the_original_error():
    with pytest.raises(ValueError, match="Could not extract JSON"):
        extract_json("no json here")
    with pytest.raises(json.JSONDecodeError):
        extract_json("{broken: json}")


def test_the_clinical_extraction_checks_stay_at_that_site():
    from acmg_pipeline.clinical_extraction import _extract_json_object

    with pytest.raises(ValueError, match="empty"):
        _extract_json_object("   ")
    assert _extract_json_object('{"diagnosis": "x"} trailing {') == {"diagnosis": "x"}


# -- no blocking LLM calls left ----------------------------------------------------

def test_only_the_gateway_talks_to_the_llm():
    offenders = []
    for path in [*(REPO / "acmg_pipeline").rglob("*.py"), *(REPO / "api").rglob("*.py")]:
        if path.name == "llm_client.py":
            continue
        text = path.read_text(encoding="utf-8")
        for needle in ("chat.completions.create", "OpenAI(", "get_client("):
            if needle in text:
                offenders.append(f"{path.relative_to(REPO)}: {needle}")
    assert offenders == []
