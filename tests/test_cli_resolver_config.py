"""prepare-demo-online builds its resolver through ProviderEvidenceResolver.from_config(), like the
API, and its flags still reach the resolver exactly as they did when it called the constructor."""

import json
from pathlib import Path

import pytest

from acmg_pipeline import automated_cli
from acmg_pipeline.pipeline_interface import load_automated_config
from acmg_pipeline.services.resolve import ProviderEvidenceResolver

ROOT = Path(__file__).resolve().parents[1]
RULES = ROOT / "config" / "demo-rules.json"
DEMO_RULES = json.loads(RULES.read_text(encoding="utf-8"))

# The constructor's defaults: what every combination below starts from.
OFF = {
    "offline": False, "ensembl_release": None, "clinvar_release": "2026-01-01",
    "population_sources": [], "hotspot_policy": None, "with_clingen_dosage": False,
    "with_gene2phenotype": False, "cspec_applicability_path": None, "with_disease_matching": False,
    "with_gene_disease_associations": False, "with_pvs1_transcript_gates": False,
    "with_initiation_assessment": False, "with_splice_default": False,
    "splice_default_policy_version": None, "with_clinvar_spectrum": False,
    "with_gene_disease_draft": False, "gene_disease_draft_policy": None,
    "with_region_assessment": False, "with_bp7_splice_assessment": False,
}


class _Built(BaseException):
    pass


@pytest.fixture
def resolver_arguments(monkeypatch, tmp_path):
    """Run prepare-demo-online with `flags` and return the (cache_dir, kwargs) it built its
    resolver with; nothing after that runs."""
    calls = []

    def record(self, cache_dir, **kwargs):
        calls.append((cache_dir, kwargs))
        raise _Built

    monkeypatch.setattr(ProviderEvidenceResolver, "__init__", record)

    def run(*flags):
        with pytest.raises(_Built):
            automated_cli.main(["prepare-demo-online", "--input-dir", str(ROOT / "demo-data"),
                                "--cache-dir", "identity-cache", "--output-dir", str(tmp_path / "out"),
                                "--clinvar-release", "2026-01-01", *flags])
        return calls.pop()

    return run


def test_without_flags_every_producer_is_off(resolver_arguments):
    cache_dir, kwargs = resolver_arguments()
    assert str(cache_dir) == "identity-cache"
    assert str(kwargs.pop("evidence_cache_dir")) == "identity-cache"
    assert kwargs == OFF


def test_every_flag_reaches_the_resolver(resolver_arguments):
    cache_dir, kwargs = resolver_arguments(
        "--evidence-cache-dir", "evidence-cache", "--ensembl-release", "116", "--offline",
        "--with-togovar", "--with-pm1-hotspot", "--with-clingen-dosage", "--with-gene2phenotype",
        "--cspec-applicability", "snapshot.json", "--with-clingen-gene-validity",
        "--with-splice-default", "--with-nmd-prediction", "--with-region-assessment",
        "--with-bp7-splice-assessment", "--with-clinvar-spectrum", "--with-gene-disease-draft",
        "--with-mondo-hierarchy", "--rules", str(RULES))
    assert str(cache_dir) == "identity-cache"
    assert str(kwargs.pop("evidence_cache_dir")) == "evidence-cache"
    assert [source["provider"] for source in kwargs["population_sources"]] == \
        [source["provider"] for source in DEMO_RULES["population_sources"]]
    assert kwargs == {
        **OFF, "population_sources": kwargs["population_sources"],
        "offline": True, "ensembl_release": "116",
        "hotspot_policy": DEMO_RULES["PM1"]["hotspot"], "with_clingen_dosage": True,
        "with_gene2phenotype": True, "cspec_applicability_path": "snapshot.json",
        "with_disease_matching": True, "with_gene_disease_associations": True,
        "with_pvs1_transcript_gates": True, "with_initiation_assessment": True,
        "with_splice_default": True,
        "splice_default_policy_version": DEMO_RULES["PVS1"]["splice_default_policy_version"],
        "with_clinvar_spectrum": True, "with_gene_disease_draft": True,
        "gene_disease_draft_policy": DEMO_RULES["gene_disease_draft"],
        "with_region_assessment": True, "with_bp7_splice_assessment": True,
    }


@pytest.mark.parametrize("flag", ["--with-mondo-mapping", "--with-clingen-lumping", "--with-mondo-hierarchy"])
def test_any_disease_matching_flag_switches_disease_matching_on(resolver_arguments, flag):
    assert resolver_arguments(flag)[1]["with_disease_matching"] is True


def test_the_flags_not_a_policy_version_switch_splice_default_and_the_hotspot(resolver_arguments, tmp_path):
    rules = tmp_path / "rules.json"
    rules.write_text("{}", encoding="utf-8")
    _, kwargs = resolver_arguments("--with-splice-default", "--with-pm1-hotspot", "--rules", str(rules))
    assert kwargs["with_splice_default"] is True
    assert kwargs["splice_default_policy_version"] is None
    assert kwargs["hotspot_policy"] == {}


def test_the_api_rule_set_builds_the_resolver_as_before(monkeypatch):
    calls = []
    monkeypatch.setattr(ProviderEvidenceResolver, "__init__",
                        lambda self, cache_dir, **kwargs: calls.append((cache_dir, kwargs)))
    config = load_automated_config()
    ProviderEvidenceResolver.from_config(config)
    cache_dir, kwargs = calls[0]
    # One cache client for identity and evidence alike, and ClinVar's release left to today.
    assert cache_dir == config.get("evidence_cache_dir", "cache/evidence")
    assert kwargs["evidence_cache_dir"] is None
    assert kwargs["clinvar_release"] is None
    assert kwargs["with_splice_default"] is bool(config["PVS1"].get("splice_default_policy_version"))
