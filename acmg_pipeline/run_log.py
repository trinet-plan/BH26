"""
run_log.py
The run log the pipeline and its literature modules write to: show() prints and logs a line, log() only
logs it, and paper_block() holds one paper's lines so that papers judged at the same time
never interleave theirs. One log file per process, under logs/.
"""

import threading
from contextlib import contextmanager
from contextvars import ContextVar
from datetime import datetime
from functools import lru_cache
from pathlib import Path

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


# Lines are also written from worker threads (stage timings, see pipeline._stage_timer()).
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


def show(text: str):
    buffer = _paper_lines.get()
    if buffer is not None:
        buffer.append((True, text))
        return
    print(text)
    log(text)


@contextmanager
def paper_block():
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
