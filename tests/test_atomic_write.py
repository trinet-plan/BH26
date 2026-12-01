import io
import os

import pytest

from acmg_pipeline.atomic_write import write_text_atomically
from acmg_pipeline.providers.http import CachedHttpClient


def test_the_old_file_is_whole_until_the_rename(tmp_path, monkeypatch):
    target = tmp_path / "entry.json"
    target.write_text("old", encoding="utf-8")
    seen = {}
    real_replace = os.replace

    def checking_replace(src, dst):
        seen["during"] = target.read_text(encoding="utf-8")
        real_replace(src, dst)

    monkeypatch.setattr(os, "replace", checking_replace)
    write_text_atomically(target, "new")
    assert seen["during"] == "old"
    assert target.read_text(encoding="utf-8") == "new"
    assert [p.name for p in tmp_path.iterdir()] == ["entry.json"]


def test_a_failed_write_leaves_neither_a_partial_file_nor_a_temporary_one(tmp_path, monkeypatch):
    target = tmp_path / "entry.json"
    target.write_text("old", encoding="utf-8")

    def failing_replace(src, dst):
        raise OSError("disk full")

    monkeypatch.setattr(os, "replace", failing_replace)
    with pytest.raises(OSError):
        write_text_atomically(target, "new")
    assert target.read_text(encoding="utf-8") == "old"
    assert [p.name for p in tmp_path.iterdir()] == ["entry.json"]


def test_the_http_cache_writes_through_a_rename(tmp_path, monkeypatch):
    renamed = []
    real_replace = os.replace

    def recording_replace(src, dst):
        assert not os.path.exists(dst)  # nothing is visible under the entry's name before the rename
        renamed.append(os.path.basename(dst))
        real_replace(src, dst)

    monkeypatch.setattr(os, "replace", recording_replace)
    client = CachedHttpClient(tmp_path, opener=lambda request, timeout: io.BytesIO(b'{"value": 2}'),
                              sleeper=lambda _: None)
    document = client.fetch("https://example.org/data")
    assert [p.name for p in tmp_path.iterdir()] == renamed
    client.offline = True
    assert client.fetch("https://example.org/data") == document
