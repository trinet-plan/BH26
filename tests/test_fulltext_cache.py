from acmg_pipeline.fulltext_cache import DiskBackedFullTextCache


def test_stores_and_reads_back(tmp_path):
    cache = DiskBackedFullTextCache(tmp_path)
    cache["123"] = ("body", "Fetched from PubMed.")
    assert "123" in cache
    assert cache["123"] == ("body", "Fetched from PubMed.")
    # A new instance on the same directory sees it too (survives a restart).
    assert DiskBackedFullTextCache(tmp_path)["123"] == ("body", "Fetched from PubMed.")


def test_a_write_leaves_no_partial_or_temporary_file(tmp_path, monkeypatch):
    """Two pipeline containers may share the directory: a reader must never see a half-written file."""
    import os

    cache = DiskBackedFullTextCache(tmp_path)
    cache["7"] = ("old", "n")
    seen = {}
    real_replace = os.replace

    def checking_replace(src, dst):
        seen["during"] = cache["7"]  # the old entry is whole until the rename
        real_replace(src, dst)

    monkeypatch.setattr(os, "replace", checking_replace)
    cache["7"] = ("new", "n")
    assert seen["during"] == ("old", "n")
    assert cache["7"] == ("new", "n")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["7.json"]


def test_keeps_failures_by_default(tmp_path):
    cache = DiskBackedFullTextCache(tmp_path)
    cache["1"] = (None, "Abstract fallback also unavailable.")
    assert "1" in cache


def test_skips_failures_when_asked(tmp_path):
    cache = DiskBackedFullTextCache(tmp_path, keep_failures=False)
    cache["1"] = (None, "PMID:1 is not in PMC (no PMCID). Abstract fallback also unavailable.")
    cache["2"] = ("[ABSTRACT ONLY ...] abstract", "Failed to parse the full-text fetch result for PMID:2: x")
    cache["3"] = ("[ABSTRACT ONLY ...] abstract", "PMID:3 is not in PMC (no PMCID).")
    assert "1" not in cache
    assert "2" not in cache
    assert "3" in cache
    assert len(cache) == 1


def test_api_cache_is_off_without_env(monkeypatch):
    from api import main

    monkeypatch.delenv("FULLTEXT_CACHE_DIR", raising=False)
    main.full_text_cache.cache_clear()
    try:
        assert main.full_text_cache() is None
    finally:
        main.full_text_cache.cache_clear()


def test_api_cache_uses_env_dir(monkeypatch, tmp_path):
    from api import main

    monkeypatch.setenv("FULLTEXT_CACHE_DIR", str(tmp_path / "ft"))
    main.full_text_cache.cache_clear()
    try:
        cache = main.full_text_cache()
        assert cache is not None and cache.directory == tmp_path / "ft"
        assert cache.keep_failures is False
        assert main.full_text_cache() is cache  # one cache shared by every job
    finally:
        main.full_text_cache.cache_clear()
