"""Which model actually answered: recorded per job from the LLM server's responses.

A llama.cpp server ignores the model name a call asks for (seen 2026-12-01: asked for gemma-4,
answered by qwen3.8-flash-next), so the requested name alone would mislabel a result.
"""

import asyncio
from unittest.mock import AsyncMock, patch

import httpx2
from openai import OpenAI

from acmg_pipeline import llm_client
from acmg_pipeline.llm_client import llm_provenance, recording_served_models


def _fake_llm(served_as: str) -> OpenAI:
    def handler(request: httpx2.Request) -> httpx2.Response:
        return httpx2.Response(200, json={
            "id": "x", "object": "chat.completion", "created": 0, "model": served_as,
            "choices": [{"index": 0, "finish_reason": "stop",
                         "message": {"role": "assistant", "content": "{}"}}],
            "usage": {"prompt_tokens": 1, "completion_tokens": 1, "total_tokens": 2},
        })

    http = httpx2.Client(transport=httpx2.MockTransport(handler),
                         event_hooks={"response": [llm_client._note_served_model]})
    return OpenAI(base_url="http://llm.test/v1/", api_key="secret-key", http_client=http)


def _ask(client: OpenAI) -> str:
    res = client.chat.completions.create(model="google/gemma-4-26B-A4B-it",
                                         messages=[{"role": "user", "content": "hi"}])
    return res.choices[0].message.content


def test_the_served_model_is_counted_while_recording():
    client = _fake_llm("qwen3.8-flash-next")
    with recording_served_models() as served:
        assert _ask(client) == "{}"  # the SDK still reads the body the hook read
        _ask(client)
    assert served == {"qwen3.8-flash-next": 2}


def test_nothing_is_recorded_outside_a_job():
    client = _fake_llm("qwen3.8-flash-next")
    _ask(client)  # no error, nothing to record into
    with recording_served_models() as served:
        pass
    assert served == {}


def test_tasks_started_inside_share_the_record():
    client = _fake_llm("glm-5.3-flash")

    async def job():
        async def call():
            _ask(client)
        await asyncio.gather(call(), call())

    with recording_served_models() as served:
        asyncio.run(job())
    assert served == {"glm-5.3-flash": 2}


def test_provenance_names_the_host_only(monkeypatch):
    monkeypatch.setenv("LLM_PROVIDER", "vllm")
    monkeypatch.setenv("VLLM_BASE_URL", "http://10.0.10.180:8000/v1/")
    monkeypatch.setenv("VLLM_API_KEY", "secret-key")
    monkeypatch.delenv("VLLM_MODEL", raising=False)
    p = llm_provenance({"qwen3.8-flash-next": 3})
    assert p == {
        "provider": "vllm",
        "server": "10.0.10.180:8000",
        "requestedModel": "google/gemma-4-26B-A4B-it",
        "servedModels": [{"model": "qwen3.8-flash-next", "calls": 3}],
    }
    assert "secret" not in str(p)


def test_a_classify_job_records_what_answered(monkeypatch):
    from api import job_store
    from api import main as api_main

    monkeypatch.setenv("LLM_PROVIDER", "vllm")
    monkeypatch.setenv("VLLM_BASE_URL", "http://10.0.10.185:8000/v1/")
    client = _fake_llm("glm-5.3-flash")

    async def fake_pipeline(*args, **kwargs):
        _ask(client)
        return object()

    captured = {}

    def fake_statement(output, **kwargs):
        captured.update(kwargs)
        return {"ok": True}

    job = job_store.create_job(variant={})
    with patch.object(api_main, "connect_pubmed", new=AsyncMock()), \
         patch.object(api_main, "run_pipeline", new=fake_pipeline), \
         patch.object(api_main, "build_variant_statement", new=fake_statement), \
         patch.object(api_main, "save_result"):
        asyncio.run(api_main._execute_classify_job(job.job_id, None, "", "G", "c.1A>G", ""))
    assert job_store.get_job(job.job_id).status == "succeeded"
    assert captured["llm"]["servedModels"] == [{"model": "glm-5.3-flash", "calls": 1}]
    assert captured["llm"]["server"] == "10.0.10.185:8000"


def test_a_failed_job_says_what_answered_before_it_failed():
    from api import job_store
    from api import main as api_main

    client = _fake_llm("qwen3.8-flash-next")

    async def failing_pipeline(*args, **kwargs):
        _ask(client)
        raise ValueError("bad JSON from the model")

    job = job_store.create_job(variant={})
    with patch.object(api_main, "connect_pubmed", new=AsyncMock()), \
         patch.object(api_main, "run_pipeline", new=failing_pipeline), \
         patch.object(api_main, "save_result"):
        asyncio.run(api_main._execute_classify_job(job.job_id, None, "", "G", "c.1A>G", ""))
    error = job_store.get_job(job.job_id).error
    assert error["message"] == "bad JSON from the model"
    assert error["llm"]["servedModels"] == [{"model": "qwen3.8-flash-next", "calls": 1}]


def test_a_failed_target_criteria_job_says_what_answered_before_it_failed():
    from api import job_store
    from api import main as api_main

    client = _fake_llm("glm-5.3-flash")

    async def failing_criteria(*args, **kwargs):
        _ask(client)
        raise ValueError("no MONDO match")

    job = job_store.create_job(variant={})
    with patch.object(api_main, "connect_pubmed", new=AsyncMock()), \
         patch.object(api_main, "run_selected_criteria", new=failing_criteria), \
         patch.object(api_main, "save_result") as save:
        asyncio.run(api_main._execute_target_criteria_job(job.job_id, None, "", ("PS3",), {}))
    error = job_store.get_job(job.job_id).error
    assert error["message"] == "no MONDO match"
    assert error["llm"]["servedModels"] == [{"model": "glm-5.3-flash", "calls": 1}]
    assert save.call_args.kwargs["status"] == "failed"


def test_a_cancelled_job_is_marked_failed_and_the_cancellation_goes_on():
    import pytest

    from api import job_store
    from api import main as api_main

    async def cancelled_pipeline(*args, **kwargs):
        raise asyncio.CancelledError()

    job = job_store.create_job(variant={})
    with patch.object(api_main, "connect_pubmed", new=AsyncMock()), \
         patch.object(api_main, "run_pipeline", new=cancelled_pipeline), \
         patch.object(api_main, "save_result"):
        with pytest.raises(asyncio.CancelledError):
            asyncio.run(api_main._execute_classify_job(job.job_id, None, "", "G", "c.1A>G", ""))
    stored = job_store.get_job(job.job_id)
    assert stored.status == "failed"
    assert stored.error["type"] == "CancelledError"
    assert "llm" in stored.error


def test_a_base_exception_group_marks_the_job_failed():
    import pytest

    from api import job_store
    from api import main as api_main

    async def interrupted_pipeline(*args, **kwargs):
        raise BaseExceptionGroup("unhandled errors in a TaskGroup",
                                 [ValueError("bad input"), KeyboardInterrupt()])

    job = job_store.create_job(variant={})
    with patch.object(api_main, "connect_pubmed", new=AsyncMock()), \
         patch.object(api_main, "run_pipeline", new=interrupted_pipeline), \
         patch.object(api_main, "save_result"):
        with pytest.raises(BaseExceptionGroup):
            asyncio.run(api_main._execute_classify_job(job.job_id, None, "", "G", "c.1A>G", ""))
    stored = job_store.get_job(job.job_id)
    assert stored.status == "failed"
    assert stored.error["message"] == "bad input"
    assert stored.error["raised_as"] == "BaseExceptionGroup"
