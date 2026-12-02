"""The protein-change notations that go into every judgment prompt must not depend on the
process's hash seed (a set was iterated before), or the (model, prompt) LLM-cache key and any
recorded run differ from process to process."""
import os
import subprocess
import sys
from pathlib import Path

from acmg_pipeline.gate import _prompt_equivalents

REPO = Path(__file__).resolve().parent.parent
SEEDS = ("0", "1", "2", "3", "4", "5", "6", "7")


def test_equivalents_are_sorted_and_complete():
    assert _prompt_equivalents("p.Arg943Ter", "c.2827C>T") == sorted(
        ["Arg943Ter", "p.(Arg943Ter)", "R943*"]
    )


def test_missing_protein_change_falls_back_to_the_coding_change():
    assert _prompt_equivalents("N/A", "c.2827C>T") == ["c.2827C>T"]
    assert _prompt_equivalents("", "c.2827C>T") == ["c.2827C>T"]


def _under_each_seed(code: str) -> set[str]:
    outputs = set()
    for seed in SEEDS:
        env = {**os.environ, "PYTHONHASHSEED": seed}
        done = subprocess.run([sys.executable, "-c", code], cwd=REPO, env=env,
                              capture_output=True, text=True, check=True)
        outputs.add(done.stdout.strip())
    return outputs


def test_order_does_not_depend_on_the_hash_seed():
    outputs = _under_each_seed(
        "from acmg_pipeline.gate import _prompt_equivalents;"
        "print(_prompt_equivalents('p.Ser532Pro', 'c.1594T>C'))"
    )
    assert len(outputs) == 1, outputs


class _ReversedSet(set):
    """A set that iterates in reverse-sorted order: what some hash seed could give."""

    def __iter__(self):
        return iter(sorted(super().__iter__(), reverse=True))


def test_the_judgment_prompt_lists_the_notations_in_sorted_order(monkeypatch, tmp_path):
    """The prompt judge_variant_from_shared_input() sends for a paper, however the set iterates.

    In-process rather than one subprocess per seed: importing the whole pipeline eight times
    takes about a minute.
    """
    import asyncio
    from unittest.mock import AsyncMock

    from acmg_pipeline import gate, literature, pubmed, run_log
    from acmg_pipeline.clinical_note import ClinicalNoteExtraction
    from conftest import make_variant

    real = gate._protein_equivalents
    monkeypatch.setattr(gate, "_protein_equivalents", lambda s: _ReversedSet(real(s)))
    monkeypatch.setattr(pubmed, "_protein_equivalents", lambda s: _ReversedSet(real(s)))
    monkeypatch.setattr(run_log, "_log_path", lambda: tmp_path / "run.log")
    prompts = []

    async def fetch(mcp, pmid, cache=None):
        return "paper text", "note"

    async def llm(prompt, cache=None):
        prompts.append(prompt)
        raise ValueError("stop here")

    monkeypatch.setattr(literature, "resolve_pmids_for_variant", AsyncMock(return_value=(["1"], "erepo")))
    monkeypatch.setattr(literature, "fetch_full_text", fetch)
    monkeypatch.setattr(literature, "call_llm_for_judgment", llm)
    variant = make_variant({"GENE": "MYH7", "HGVSC": "c.1594T>C", "HGVSP": "p.Ser532Pro"})
    asyncio.run(literature.judge_variant_from_shared_input(
        variant, ClinicalNoteExtraction(), object(), object(), criteria=("PS3",)))

    assert "aliases: S532P, Ser532Pro, p.(Ser532Pro)" in prompts[0]


def test_the_one_letter_search_query_does_not_depend_on_set_order(monkeypatch):
    import asyncio

    from acmg_pipeline import pubmed

    real = pubmed._protein_equivalents
    monkeypatch.setattr(pubmed, "_protein_equivalents", lambda s: _ReversedSet(real(s) | {"X532Y"}))
    queries = []

    async def call_tool_safe(mcp, name, arguments):
        queries.append(arguments["query"])
        raise RuntimeError("no network")

    monkeypatch.setattr(pubmed, "call_tool_safe", call_tool_safe)
    monkeypatch.setattr(pubmed, "show", lambda text: None)
    asyncio.run(pubmed.search_candidate_pmids(object(), "MYH7", hgvsp="p.Ser532Pro"))
    assert "MYH7 AND S532P" in queries
