"""
llm_client.py

One place that decides which LLM backend every module in this project talks
to, so switching providers means changing environment variables, not code -
and, since 2026-12, the one place every LLM request goes through (the async
gateway below: chat_completion() / chat_text() / chat_json()).

[Why an OpenAI-compatible client works for both]
  Every call site in this project (acmg_pipeline.literature, .clinical_
  extraction, .hpo_mondo_extraction, and everything downstream of them -
  ps3_bs3.py, pp4_literature_search.py, pp1_segregation_search.py,
  condition_from_literature_search.py) only ever does the same simple thing:
  a system message, a user message, and the answer's
  `choices[0].message.content` (one site also forces a tool call). Anthropic's
  Claude API offers an OpenAI SDK compatibility endpoint that accepts exactly
  this shape, so switching from the self-hosted vLLM server to Claude needs no
  new SDK and no call-site changes - only which base_url/api_key/model this
  module uses.

[Why this project would want to switch at all]
  Empirically (2026-09-19), every LLM call in this project's logs takes
  9-16 seconds even for a short prompt (~1200 input tokens, ~250 output
  tokens) - a floor that does not track prompt size, pointing at the
  self-hosted vLLM server itself (not PubMed fetching, which is either an
  instant cache hit or, when live, has never been the slow step in any log
  this project has produced) as the bottleneck. Claude's API is a
  candidate for a faster, more reliable backend for the exact same prompts.

[What still needs to be true for LLM_PROVIDER=claude to work]
  A real ANTHROPIC_API_KEY the user controls, added to .env by the user
  themselves (never pasted into a chat/agent session) - this module raises
  a clear error rather than silently falling back when it is missing so a
  misconfigured run fails loudly instead of quietly hitting the wrong
  backend. Not yet verified end-to-end against a real ANTHROPIC_API_KEY in
  this environment - the vLLM path (the default, unchanged) has been
  exercised all hackathon; test with a real key before relying on this for
  anything that matters.

[The gateway, 2026-12]
  Every call used to be a synchronous openai call, even inside `async def`,
  so a 300 s GLM answer froze the whole event loop (other jobs, the API's
  polling endpoints). Every call now awaits an AsyncOpenAI client. Settings,
  all read from the environment / .env:
    LLM_MAX_CONCURRENCY  requests in flight at once, per event loop (default 1,
                         one llama.cpp slot; raise it with the server's --parallel)
    LLM_TIMEOUT_SEC      per-request timeout once the request is sent (default 600;
                         GLM's long reasoning needs minutes). Time spent queued for
                         a slot never counts against it.
    LLM_MAX_RETRIES      the OpenAI SDK's own retries (default 2, the SDK's default)
"""

from __future__ import annotations

import asyncio
import contextvars
import json
import os
import re
import threading
import time
import weakref
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import urlsplit

import httpx2
from openai import AsyncOpenAI

ROOT_DIR = Path(__file__).resolve().parent.parent


def _load_env_file(path: Path = ROOT_DIR / ".env") -> None:
    if not path.is_file():
        return
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, value = line.partition("=")
        os.environ.setdefault(key.strip(), value.strip())


_load_env_file()

DEFAULT_VLLM_MODEL = "google/gemma-4-26B-A4B-it"
DEFAULT_CLAUDE_MODEL = "claude-sonnet-5"
DEFAULT_CLAUDE_BASE_URL = "https://api.anthropic.com/v1/"

DEFAULT_TIMEOUT_SEC = 600.0
DEFAULT_MAX_RETRIES = 2
DEFAULT_MAX_CONCURRENCY = 1


def get_provider() -> str:
    """'vllm' (default, this project's original self-hosted backend) or
    'claude' - set via LLM_PROVIDER in the environment or .env."""
    return os.environ.get("LLM_PROVIDER", "vllm").strip().lower()


def _is_claude(provider: str) -> bool:
    return provider in ("claude", "anthropic")


def requested_model() -> str:
    """The model name every request asks for (not necessarily what answers - see below)."""
    if _is_claude(get_provider()):
        return os.environ.get("ANTHROPIC_MODEL", DEFAULT_CLAUDE_MODEL)
    return os.environ.get("VLLM_MODEL", DEFAULT_VLLM_MODEL)


def _base_url() -> str:
    if _is_claude(get_provider()):
        return os.environ.get("ANTHROPIC_BASE_URL_OPENAI_COMPAT", DEFAULT_CLAUDE_BASE_URL)
    return os.environ.get("VLLM_BASE_URL", "")


def _backend() -> tuple[str, str, str]:
    """(base_url, api_key, model) for whichever provider is configured; raises if incomplete."""
    if _is_claude(get_provider()):
        api_key = os.environ.get("ANTHROPIC_API_KEY", "")
        if not api_key:
            raise RuntimeError(
                "LLM_PROVIDER=claude/anthropic requires ANTHROPIC_API_KEY to be set "
                "(add it to .env yourself - never paste an API key into a chat/agent session)."
            )
        return _base_url(), api_key, requested_model()

    base_url = _base_url()
    api_key = os.environ.get("VLLM_API_KEY", "")
    if not base_url or not api_key:
        raise RuntimeError(
            "VLLM_BASE_URL / VLLM_API_KEY が設定されていません。"
            "リポジトリ直下に .env を作成してください(.env.example を参照)。"
        )
    return base_url, api_key, requested_model()


def _env_number(name: str, default, cast, minimum):
    raw = os.environ.get(name, "").strip()
    if not raw:
        return default
    try:
        value = cast(raw)
    except ValueError:
        raise RuntimeError(f"{name} must be a number, got {raw!r}") from None
    if value < minimum:
        raise RuntimeError(f"{name} must be at least {minimum}, got {raw!r}")
    return value


def timeout_sec() -> float:
    return _env_number("LLM_TIMEOUT_SEC", DEFAULT_TIMEOUT_SEC, float, 0.001)


def max_retries() -> int:
    return _env_number("LLM_MAX_RETRIES", DEFAULT_MAX_RETRIES, int, 0)


def max_concurrency() -> int:
    return _env_number("LLM_MAX_CONCURRENCY", DEFAULT_MAX_CONCURRENCY, int, 1)


def reasoning_effort() -> str | None:
    """How hard a reasoning model should think, from LLM_REASONING_EFFORT; None when unset.

    Sent as chat_template_kwargs.reasoning_effort, which the llama.cpp servers' chat
    templates read (2026-12-02): Qwen takes low / medium / xhigh (default xhigh; anything
    else is an error), GLM takes low / high / max (anything else means max). The value is
    passed through unchecked, because what is valid depends on the model the server loaded.
    Unset sends nothing, so the server's own default applies. Not sent to the Claude API,
    which has no chat template.
    """
    value = os.environ.get("LLM_REASONING_EFFORT", "").strip()
    return value or None


def _request_options(options: dict) -> dict:
    """The caller's options, plus the reasoning effort when one is set."""
    effort = reasoning_effort()
    if effort is None or _is_claude(get_provider()):
        return options
    extra_body = dict(options.get("extra_body") or {})
    template_kwargs = {**(extra_body.get("chat_template_kwargs") or {}), "reasoning_effort": effort}
    return {**options, "extra_body": {**extra_body, "chat_template_kwargs": template_kwargs}}


# ---------------------------------------------------------------------------
# Which model actually answered
#
# The model name a call asks for is not proof of what answered: a llama.cpp
# server serves whatever model it loaded and ignores the requested name (seen
# 2026-12-01: asked for google/gemma-4-26B-A4B-it, answered by
# qwen3.8-flash-next). So every chat completion's response `model` field is
# collected, per job, by a response hook on the gateway's HTTP client.
# ---------------------------------------------------------------------------

_served: contextvars.ContextVar[dict[str, int] | None] = contextvars.ContextVar("llm_served", default=None)
# One job's dict can be filled from several requests at once (and, via copied contexts,
# from several threads), so the read-modify-write below is done under a lock.
_served_lock = threading.Lock()


async def _note_served_model(response: httpx2.Response) -> None:
    served = _served.get()
    if served is None or not response.url.path.endswith("/chat/completions") or response.status_code != 200:
        return
    await response.aread()
    try:
        model = json.loads(response.content).get("model")
    except (ValueError, AttributeError):
        return
    if isinstance(model, str) and model:
        with _served_lock:
            served[model] = served.get(model, 0) + 1


@contextmanager
def recording_served_models() -> Iterator[dict[str, int]]:
    """Collect, while inside, how many chat completions each served model answered.

    The dict is filled in place. Tasks and threads started inside get a copy of
    the context, which points at this same dict.
    """
    served: dict[str, int] = {}
    token = _served.set(served)
    try:
        yield served
    finally:
        _served.reset(token)


def llm_provenance(served: dict[str, int]) -> dict:
    """What a job's output says about its LLM: the server, the name asked for, what answered.

    Only the host of the base URL is given (no key, no path).
    """
    provenance = {
        "provider": get_provider(),
        "server": urlsplit(_base_url()).netloc,
        "requestedModel": requested_model(),
        "servedModels": [{"model": m, "calls": n} for m, n in sorted(served.items())],
    }
    effort = reasoning_effort()
    if effort is not None and not _is_claude(get_provider()):
        provenance["reasoningEffort"] = effort
    return provenance


# ---------------------------------------------------------------------------
# The gateway
# ---------------------------------------------------------------------------

class _LoopState:
    """The client and the concurrency limit for one event loop.

    Both are bound to the loop they were made on: an asyncio.Semaphore or an httpx2
    connection pool from a loop that has since closed fails on the next use. Scripts and
    tests call asyncio.run() many times, so each loop gets its own, made on first use.
    """

    def __init__(self) -> None:
        self.semaphore = asyncio.Semaphore(max_concurrency())
        self._client: tuple[AsyncOpenAI, str] | None = None

    def client(self) -> tuple[AsyncOpenAI, str]:
        if self._client is None:
            base_url, api_key, model = _backend()
            timeout = httpx2.Timeout(timeout_sec(), connect=5.0)
            http_client = httpx2.AsyncClient(timeout=timeout,
                                             event_hooks={"response": [_note_served_model]})
            self._client = (AsyncOpenAI(base_url=base_url, api_key=api_key, timeout=timeout,
                                        max_retries=max_retries(), http_client=http_client), model)
        return self._client


_loop_states: weakref.WeakKeyDictionary[asyncio.AbstractEventLoop, _LoopState] = weakref.WeakKeyDictionary()
_loop_states_lock = threading.Lock()


def _loop_state() -> _LoopState:
    loop = asyncio.get_running_loop()
    with _loop_states_lock:
        state = _loop_states.get(loop)
        if state is None:
            state = _loop_states[loop] = _LoopState()
        return state


async def chat_completion(messages: list[dict], **options):
    """One chat completion: the raw response, for a site that needs more than the text.

    Holds one of LLM_MAX_CONCURRENCY slots only while the request (and the SDK's own
    retries of it) is in flight. The timeout is httpx2's, so it starts when the request
    is sent - after the slot is acquired - and a queued request never times out.
    """
    response, _wait = await _complete(messages, **options)
    return response


async def _complete(messages: list[dict], **options):
    """chat_completion(), plus how long the request waited for a free slot (seconds)."""
    state = _loop_state()
    queued = time.perf_counter()
    async with state.semaphore:
        wait = time.perf_counter() - queued
        client, model = state.client()
        response = await client.chat.completions.create(
            model=model, messages=messages, **_request_options(options))
        return response, wait


def _stats(response, elapsed: float, wait: float = 0.0) -> dict:
    """`elapsed_sec` is the request itself; `wait_sec` the time spent queued for a slot
    before it, which grows with how many calls run at once, not with the model's speed."""
    return {
        "elapsed_sec": elapsed,
        "wait_sec": wait,
        "prompt_tokens": response.usage.prompt_tokens,
        "completion_tokens": response.usage.completion_tokens,
        "cache_hit": False,
    }


async def chat_text(system: str, user: str) -> tuple[str, dict]:
    """Ask with one system and one user message; returns (answer text, stats).

    The text is the message content as sent ("" when there is none), not stripped.
    """
    t0 = time.perf_counter()
    response, wait = await _complete([
        {"role": "system", "content": system},
        {"role": "user", "content": user},
    ])
    elapsed = time.perf_counter() - t0 - wait
    return response.choices[0].message.content or "", _stats(response, elapsed, wait)


async def chat_json(
    system: str,
    user: str,
    *,
    cache=None,
    parse: Callable[[str], dict] | None = None,
) -> tuple[dict, dict]:
    """Ask, and parse the answer as JSON; returns (parsed JSON, stats).

    `parse` defaults to extract_json(). A parse failure raises (and nothing is cached).

    `cache`, when passed (an acmg_pipeline.llm_cache.DiskBackedLLMCache or anything with
    its get()/[...]= protocol), is checked first, keyed on (model, user prompt) - with the
    reasoning effort appended to the model when LLM_REASONING_EFFORT is set - the key
    literature.call_llm_for_judgment() always used, so existing cache files still hit. The
    system prompt is not part of the key: a cache must only be shared by calls with the
    same system prompt. A hit returns at once with elapsed_sec=0.0 and cache_hit=True.
    See llm_cache.py for why freezing one sampled answer per prompt is acceptable there.
    """
    parse = parse or extract_json
    model = requested_model()
    effort = reasoning_effort()
    if effort is not None and not _is_claude(get_provider()):
        # An answer thought out at another level is a different answer. Keys without an
        # effort stay as they were, so existing cache files still hit when none is set.
        model = f"{model} [reasoning_effort={effort}]"
    cached = cache.get((model, user)) if cache is not None else None
    if cached is not None:
        parsed, stats = cached
        # A hit neither waited nor ran: drop the stored call's wait along with its time.
        hit = {key: value for key, value in stats.items() if key != "wait_sec"}
        return parsed, {**hit, "elapsed_sec": 0.0, "cache_hit": True}
    text, stats = await chat_text(system, user)
    parsed = parse(text)
    if cache is not None:
        cache[(model, user)] = (parsed, stats)
    return parsed, stats


# ---------------------------------------------------------------------------
# JSON out of an LLM answer
# ---------------------------------------------------------------------------

_FENCED_OBJECT = re.compile(r"```(?:json)?\s*(\{.*?\})\s*```", re.DOTALL)
_THINK_BLOCK = re.compile(r"<think>.*?</think>", re.DOTALL | re.IGNORECASE)
_THINK_END = re.compile(r"</think>", re.IGNORECASE)


def _extract_json_strict(raw_text: str) -> dict:
    fence_match = _FENCED_OBJECT.search(raw_text)
    if fence_match:
        candidate = fence_match.group(1)
    else:
        # naively take everything from the first '{' to the matching last '}'
        start = raw_text.find("{")
        end = raw_text.rfind("}")
        if start == -1 or end == -1 or end <= start:
            raise ValueError(f"Could not extract JSON from the response: {raw_text[:300]!r}")
        candidate = raw_text[start:end + 1]
    return json.loads(candidate)


def _extract_json_lenient(raw_text: str) -> dict | None:
    """The first JSON object in `raw_text` once any reasoning block is removed, or None."""
    text = _THINK_BLOCK.sub("", raw_text)
    # A template that prints only the closing tag leaves the reasoning in front of it.
    ends = list(_THINK_END.finditer(text))
    if ends:
        text = text[ends[-1].end():]
    decoder = json.JSONDecoder()
    start = text.find("{")
    while start != -1:
        try:
            value, _end = decoder.raw_decode(text, start)
        except ValueError:
            pass
        else:
            if isinstance(value, dict):
                return value
        start = text.find("{", start + 1)
    return None


def extract_json(raw_text: str) -> dict:
    """
    Extracts a JSON object from the LLM's response, handling both the case
    where it is wrapped in a code fence (```json ... ```) and the case where
    it has explanatory text before/after it.

    Only when that fails: a reasoning model's <think>...</think> block is
    removed and the first `{` that starts a complete JSON object wins (text
    after the object, or a stray brace in the prose, no longer spoils it).
    If that finds nothing either, the first attempt's error is raised.
    """
    try:
        return _extract_json_strict(raw_text)
    except ValueError as error:  # json.JSONDecodeError is a ValueError
        lenient = _extract_json_lenient(raw_text)
        if lenient is None:
            raise error
        return lenient
