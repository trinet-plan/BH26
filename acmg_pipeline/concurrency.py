"""
concurrency.py

How the pipeline runs independent work at the same time, in one place.

[What runs at the same time]
  * Jobs: each API job is a task on the server's one event loop. Blocking work (provider
    lookups, ERepo, building evidence lines, which fetch reference links) runs in threads via
    asyncio.to_thread, so the loop keeps serving other jobs and polls.
  * Stages of one variant (pipeline.evaluate_selected_criteria): the automated providers,
    the literature criteria, the PP1/BS4/PP4 engine and the rule/stub lines.
  * Inside the literature stage: the criteria, and each criterion's papers.
  * Inside the engine: the PP4 yield search, HPO normalization, the segregation search;
    inside HPO normalization, its labels (at most ACMG_MCP_CONCURRENCY on its TogoMCP session).
  * Inside the automated stage: the provider steps of ProviderEvidenceResolver.resolve().

[What bounds it]
  * LLM requests: llm_client's per-event-loop semaphore (LLM_MAX_CONCURRENCY, default 1).
    Everything below may start as many tasks as it likes; only that many requests are ever
    in flight, across every job on the loop.
  * PubMed MCP requests: at most ACMG_MCP_CONCURRENCY (default 4) in flight per session
    (pubmed.call_tool_safe). Each job and each literature search opens its own session;
    one session is never shared across jobs or variants - sharing one broke the transport at
    5 concurrent variants (see pubmed._fetch_full_text_uncached).
  * Provider steps (services/resolve.py): at most ACMG_PROVIDER_CONCURRENCY (default 8)
    threads per resolve() call, and CachedHttpClient keeps its own per-host spacing.

[Output does not depend on any of it]
  Results are always gathered in input order (run_bounded) and aggregated in the order the
  sequential code used, so a run gives the same output at any setting. The one place where
  a setting changes work done is a "first paper that answers" loop (judge_in_windows): it
  judges LLM_MAX_CONCURRENCY papers at a time and still takes the first accepted one in
  input order, so its RESULT is unchanged but, with more than one slot, it may judge a few
  papers a sequential run would never have reached. At the default of 1 it is exactly the
  sequential loop, call for call.
"""

from __future__ import annotations

import asyncio
import os
from collections.abc import AsyncIterator, Awaitable, Callable, Sequence
from typing import TypeVar

from acmg_pipeline.llm_client import max_concurrency as llm_max_concurrency

T = TypeVar("T")
R = TypeVar("R")

DEFAULT_MCP_CONCURRENCY = 4
DEFAULT_PROVIDER_CONCURRENCY = 8


def _env_int(name: str, default: int) -> int:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        raise RuntimeError(f"{name} must be an integer, got {raw!r}") from None
    if value < 1:
        raise RuntimeError(f"{name} must be at least 1, got {raw!r}")
    return value


def mcp_concurrency() -> int:
    """PubMed MCP requests in flight at once per session (ACMG_MCP_CONCURRENCY, default 4)."""
    return _env_int("ACMG_MCP_CONCURRENCY", DEFAULT_MCP_CONCURRENCY)


def provider_concurrency() -> int:
    """Provider steps run at once by one resolve() (ACMG_PROVIDER_CONCURRENCY, default 8)."""
    return _env_int("ACMG_PROVIDER_CONCURRENCY", DEFAULT_PROVIDER_CONCURRENCY)


async def run_bounded(factories: Sequence[Callable[[], Awaitable[T]]], limit: int | None = None) -> list[T]:
    """Run zero-argument awaitable factories concurrently and return their results in input order.

    * At most `limit` run at once (None: all of them).
    * Fail fast: the first item to raise has its exception re-raised unchanged, after every
      other item has been cancelled and has finished - nothing is left running behind the
      caller. An item that has not started by then never starts.
    * Cancelling the caller cancels and drains every item the same way.

    Factories rather than coroutines, so an item that never starts never leaves a coroutine
    that was not awaited.
    """
    items = list(factories)
    if not items:
        return []
    if limit is not None and limit < 1:
        raise ValueError("limit must be at least 1")
    semaphore = asyncio.Semaphore(limit) if limit is not None else None

    async def run_one(factory: Callable[[], Awaitable[T]]) -> T:
        if semaphore is None:
            return await factory()
        async with semaphore:
            return await factory()

    tasks = [asyncio.ensure_future(run_one(factory)) for factory in items]
    try:
        await asyncio.wait(tasks, return_when=asyncio.FIRST_EXCEPTION)
        failed = next((t for t in tasks if t.done() and not t.cancelled() and t.exception() is not None),
                      None)
        if failed is not None:
            raise failed.exception()
        return [t.result() for t in tasks]
    finally:
        for task in tasks:
            if not task.done():
                task.cancel()
        # Drain: every item has finished (or been cancelled) before anything is re-raised.
        await asyncio.gather(*tasks, return_exceptions=True)


async def judge_in_windows(
    items: Sequence[T], judge: Callable[[T], Awaitable[R]], *, window: int | None = None,
) -> AsyncIterator[tuple[T, R]]:
    """Yield (item, judge(item)) in input order, judging `window` items at a time.

    For a loop that stops at the first acceptable answer: the caller breaks out as soon as it
    has one, and the items of later windows are never judged. `window` defaults to
    LLM_MAX_CONCURRENCY, so at the default of 1 this is the plain sequential loop - the same
    calls in the same order. With more slots, a window's items are judged together, so up to
    window-1 items past the accepted one may also be judged; the accepted answer is still the
    first in input order, so the result does not change.
    """
    size = window or llm_max_concurrency()
    for start in range(0, len(items), size):
        chunk = list(items[start:start + size])
        results = await run_bounded([lambda item=item: judge(item) for item in chunk])
        for item, result in zip(chunk, results):
            yield item, result
