import os

import pytest

from acmg_pipeline.llm_cache import DiskBackedLLMCache

KEY = ("model-a", "the prompt")


def test_stores_and_reads_back(tmp_path):
    cache = DiskBackedLLMCache(tmp_path)
    cache[KEY] = ({"direction": "PS3"}, {"prompt_tokens": 1})
    assert KEY in cache
    assert cache[KEY] == ({"direction": "PS3"}, {"prompt_tokens": 1})
    assert DiskBackedLLMCache(tmp_path).get(KEY) == ({"direction": "PS3"}, {"prompt_tokens": 1})


def test_get_is_none_for_a_missing_entry_and_creates_no_file(tmp_path):
    cache = DiskBackedLLMCache(tmp_path)
    assert cache.get(KEY) is None
    with pytest.raises(KeyError):
        cache[KEY]
    assert list(tmp_path.iterdir()) == []


def test_get_is_none_after_another_job_evicts_the_entry(tmp_path):
    """Jobs share one cache: an entry can vanish between `in` and reading it."""
    cache = DiskBackedLLMCache(tmp_path)
    cache[KEY] = ({}, {})
    assert KEY in cache
    for path in tmp_path.glob("*.json"):
        path.unlink()  # another job's eviction
    assert cache.get(KEY) is None
    assert KEY not in cache  # and the lookup did not leave an empty file behind


def test_a_write_leaves_no_partial_or_temporary_file(tmp_path, monkeypatch):
    """A concurrent reader must never see a half-written file."""
    cache = DiskBackedLLMCache(tmp_path)
    cache[KEY] = ({"v": "old"}, {})
    seen = {}
    real_replace = os.replace

    def checking_replace(src, dst):
        seen["during"] = cache.get(KEY)  # the old entry is whole until the rename
        real_replace(src, dst)

    monkeypatch.setattr(os, "replace", checking_replace)
    cache[KEY] = ({"v": "new"}, {})
    assert seen["during"] == ({"v": "old"}, {})
    assert cache.get(KEY) == ({"v": "new"}, {})
    assert len(list(tmp_path.iterdir())) == 1


def test_call_llm_for_judgment_still_takes_a_plain_dict(monkeypatch):
    import asyncio

    from acmg_pipeline import literature

    monkeypatch.setenv("LLM_PROVIDER", "vllm")
    monkeypatch.setenv("VLLM_MODEL", "model-a")
    parsed, stats = asyncio.run(literature.call_llm_for_judgment(
        "the prompt", cache={KEY: ({"direction": "PS3"}, {"elapsed_sec": 9.0})}))
    assert parsed == {"direction": "PS3"}
    assert stats == {"elapsed_sec": 0.0, "cache_hit": True}
