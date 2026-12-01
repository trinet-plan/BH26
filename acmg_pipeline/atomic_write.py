"""
acmg_pipeline/atomic_write.py

Writing a cache file so that a concurrent reader never sees it half-written,
and listing a cache directory for eviction while others change it.
Used by every on-disk cache in this project (fulltext_cache, llm_cache,
providers/http), each of which may be shared by several jobs of one API
process, or by several processes on one volume.
"""

from __future__ import annotations

import os
import threading
from pathlib import Path


def oldest_first(files: list[Path]) -> list[Path]:
    """`files` by modification time, oldest first, skipping any that vanished since listing.

    A cache directory is shared, so another job may evict or replace an entry between the
    directory listing and the stat() - sorting with `key=lambda p: p.stat().st_mtime` then
    raises FileNotFoundError in the middle of a write that had already succeeded.
    """
    stamped = []
    for path in files:
        try:
            stamped.append((path.stat().st_mtime, path))
        except FileNotFoundError:
            continue
    stamped.sort(key=lambda item: item[0])
    return [path for _mtime, path in stamped]


def write_text_atomically(path: Path, text: str) -> None:
    """Write `text` to `path` through a temporary file in the same directory and a rename.

    A reader sees either the old file or the new one, never a partial write. The temporary
    name is unique per process and thread, so two writers of the same key never share one,
    and it does not end in .json, so it is never mistaken for a cache entry.
    """
    tmp = path.with_name(f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    try:
        tmp.write_text(text, encoding="utf-8")
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
