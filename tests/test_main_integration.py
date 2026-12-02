import json
import asyncio
from pathlib import Path
from unittest.mock import AsyncMock, patch

import pytest
from ga4gh.va_spec.base.core import EvidenceLine
from jsonschema import Draft202012Validator

from acmg_pipeline.services.resolve import StaticEvidenceResolver
from acmg_pipeline.automated_core.models import CriterionResult
from acmg_pipeline.classification import ALL_ACMG_CODES
from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.literature_common import MatchStatus, PaperContribution, VariantMatchingResult
from acmg_pipeline.constants import CriterionStatus
from acmg_pipeline.criteria import segregation
from acmg_pipeline.export import build_automated_evidence_line, build_evidence_line
from acmg_pipeline.literature import judge_variant_from_shared_input
from acmg_pipeline.pipeline import evaluate_variant_evidence_lines
from acmg_pipeline.pp1_segregation_search import LiteratureSegregationResult
from conftest import make_variant


def test_integrated_entrypoint_returns_one_ordered_line_per_acmg_code():
    variant = make_variant({"ASSEMBLY": "GRCh38", "GENE": "GENE1", "HGVSC": "c.1A>G"},
                           pos=100, id="case-1")
    clinical_note = ClinicalNoteExtraction()
    config = json.loads((Path("config") / "demo-rules.json").read_text(encoding="utf-8"))

    with (
        patch(
            "acmg_pipeline.pipeline.judge_variant_from_shared_input",
            new=AsyncMock(return_value={}),
        ),
        patch(
            "acmg_pipeline.export.reference_links.reference_urls_for_criterion",
            side_effect=lambda code, _variant: [
                f"https://example.test/{code}",
                f"https://franklin.example/{code}",
            ],
        ),
        patch.dict("acmg_pipeline.export._CODE_CURATOR_INFO_FETCHERS", {}, clear=True),
        patch(
            "acmg_pipeline.pp1_segregation_search.search_family_segregation",
            new=AsyncMock(return_value=LiteratureSegregationResult(found=False)),
        ),
    ):
        lines = asyncio.run(
            evaluate_variant_evidence_lines(
                variant,
                clinical_note,
                automated_config=config,
                evidence_resolver=StaticEvidenceResolver([]),
                mcp=object(),
                erepo_client=object(),
            )
        )

    assert len(lines) == 28
    assert tuple(line["specifiedBy"]["methodType"] for line in lines) == ALL_ACMG_CODES
    assert len({line["id"] for line in lines}) == 28

    schema_validator = Draft202012Validator(EvidenceLine.model_json_schema())
    for line in lines:
        EvidenceLine.model_validate(line)
        schema_validator.validate(line)
        code = line["specifiedBy"]["methodType"]
        links = [
            item["value"] for item in line["extensions"]
            if item["name"] == "referenceLink"
        ]
        assert links == [
            f"https://example.test/{code}",
            f"https://franklin.example/{code}",
        ]
        assert "reportedIn" not in line


def test_integrated_entrypoint_requires_shared_input_classes():
    with pytest.raises(TypeError, match="VariantRecord"):
        asyncio.run(
            evaluate_variant_evidence_lines(
                {},
                ClinicalNoteExtraction(),
                automated_config={},
                evidence_resolver=StaticEvidenceResolver([]),
                mcp=object(),
                erepo_client=object(),
            )
        )


def test_literature_search_uses_clinical_note_diagnosis_not_vcf_disease():
    variant = make_variant({"GENE": "GENE1", "HGVSC": "c.1A>G", "HGVSP": "p.Lys1Arg",
                            "DISEASE_ASSOCIATION": "wrong_vcf_disease"}, pos=100, id="case-1")
    clinical_note = ClinicalNoteExtraction(
        diagnosis="right clinical diagnosis", condition_id="MONDO:0005045")
    mcp = object()
    erepo = object()

    with patch(
        "acmg_pipeline.literature.resolve_pmids_for_variant",
        new=AsyncMock(return_value=([], "pubmed_search")),
    ) as resolve_pmids:
        result = asyncio.run(judge_variant_from_shared_input(
            variant, clinical_note, mcp, erepo, criteria=("PS3",),
        ))

    assert result == {}
    resolve_pmids.assert_awaited_once_with(
        mcp, erepo, "GENE1", "c.1A>G", "p.Lys1Arg", "right clinical diagnosis")


def test_one_job_asks_erepo_once_for_literature_and_the_pp1_engine():
    from acmg_pipeline.gate import ERepoLookupResult
    from acmg_pipeline.pipeline import evaluate_selected_criteria

    class CountingERepo:
        calls = 0

        def lookup(self, gene, hgvs):
            self.calls += 1
            return ERepoLookupResult(found_in_erepo=True, evidence_pmids=["11", "22"])

    erepo = CountingERepo()
    variant = make_variant({"GENE": "GENE1", "HGVSC": "c.1A>G", "HGVSP": "p.Lys1Arg"},
                           pos=100, id="case-1")
    search = AsyncMock(return_value=LiteratureSegregationResult(found=False))
    with (
        patch("acmg_pipeline.literature.judge_single_paper", new=AsyncMock(return_value=None)),
        patch("acmg_pipeline.pp1_segregation_search.search_family_segregation", new=search),
        patch.dict("acmg_pipeline.export._CODE_CURATOR_INFO_FETCHERS", {}, clear=True),
        patch("acmg_pipeline.export.reference_links.reference_urls_for_criterion",
              side_effect=lambda code, _variant: []),
    ):
        asyncio.run(evaluate_selected_criteria(
            variant, ClinicalNoteExtraction(), ("PS3", "PP1"),
            automated_config={}, mcp=object(), erepo_client=erepo))

    assert erepo.calls == 1
    assert search.await_args.kwargs["preferred_pmids"] == ("11", "22")


def test_a_shared_erepo_failure_reaches_every_caller():
    from acmg_pipeline.gate import SharedERepoLookup

    class Down:
        calls = 0

        def lookup(self, gene, hgvs):
            self.calls += 1
            raise RuntimeError("ERepo unreachable")

    down = Down()
    shared = SharedERepoLookup(down)
    for _ in range(2):
        with pytest.raises(RuntimeError, match="unreachable"):
            shared.lookup("GENE1", "c.1A>G")
    assert down.calls == 1


def test_pp1_reference_is_attached_to_real_literature_line():
    variant = make_variant({"GENE": "MYH7", "HGVSC": "c.2155C>T"},
                           chrom="14", pos=23883114, ref="G", alt="A", id="case-pp1")
    judgment = segregation.SegregationJudgment(
        variant_matching=VariantMatchingResult(match_status=MatchStatus.MATCHED),
        families=[segregation.FamilySegregationData(
            family_id="F1", affected_with_variant=3, affected_without_variant=0,
            unaffected_with_variant=0, unaffected_without_variant=2,
        )],
        overall_evidence=segregation.SegregationEvidence(
            direction=segregation.SegregationDirection.PP1,
            rationale="Variant segregates with disease.",
        ),
    )
    result = segregation.finalize(judgment, pmid="12345678")
    aggregated = segregation.aggregate_multi_paper_results([
        PaperContribution("12345678", result)
    ])

    with patch(
        "acmg_pipeline.export.reference_links.reference_urls_for_criterion",
        return_value=["https://example.test/PP1", "https://franklin.example/PP1"],
    ):
        line = build_evidence_line(
            aggregated, "MYH7", "c.2155C>T", "PP1", variant=variant,
        )

    links = [
        item["value"] for item in line["extensions"]
        if item["name"] == "referenceLink"
    ]
    assert links == ["https://example.test/PP1", "https://franklin.example/PP1"]
    assert line["reportedIn"][0]["pmid"] == "12345678"


def test_reference_lookup_failure_does_not_remove_criterion_line():
    variant = make_variant({"GENE": "MYH7", "HGVSC": "c.2155C>T"},
                           chrom="14", pos=23883114, ref="G", alt="A", id="case-pm1")
    with (
        patch(
            "acmg_pipeline.export.reference_links.reference_urls_for_criterion",
            side_effect=RuntimeError("TogoID unavailable"),
        ),
        patch.dict("acmg_pipeline.export._CODE_CURATOR_INFO_FETCHERS", {}, clear=True),
    ):
        from acmg_pipeline.export import build_workflow_evidence_line

        line = build_workflow_evidence_line(
            "PM1", variant, status="unknown", description="Review required."
        )

    assert line["specifiedBy"]["methodType"] == "PM1"
    assert not any(item["name"] == "referenceLink" for item in line["extensions"])


def test_unknown_automated_line_keeps_review_points_as_curator_hints():
    variant = make_variant({"GENE": "GENE1", "HGVSC": "c.1A>G"}, pos=100, id="case-pm1")
    result = CriterionResult(
        "PM1", CriterionStatus.UNKNOWN,
        {"assembly": "GRCh38", "chrom": "1", "pos": 100, "ref": "A", "alt": "G"},
        "Reviewed region unavailable",
        missing_inputs=["region"],
        review_points=["Curate a disease-relevant functional region"],
    )
    with (
        patch(
            "acmg_pipeline.export.reference_links.reference_urls_for_criterion",
            return_value=[],
        ),
        patch.dict("acmg_pipeline.export._CODE_CURATOR_INFO_FETCHERS", {}, clear=True),
    ):
        line = build_automated_evidence_line(result, variant)

    extensions = {item["name"]: item["value"] for item in line["extensions"]}
    assert "reviewPoints" not in extensions
    # An implemented-but-inconclusive line reports not_met, not unknown (see
    # export.build_automated_evidence_line()'s note, 2026-09-18) - the real
    # review_points-derived hint is joined by a second one disclosing that.
    # `status` is its own top-level extension now, not grouped under one
    # bh26AssessmentDetails object (2026-09-18, per the user's direction).
    assert extensions["status"] == "not_met"
    assert {
        "severity": "caution",
        "category": "review",
        "message": "Curate a disease-relevant functional region",
    } in extensions["curatorHints"]
    assert any(h["category"] == "unevaluated" for h in extensions["curatorHints"])


def test_the_server_reaches_the_same_reviewed_mechanism_the_cli_does():
    """PP2/BP1 must not be answered from a weaker source on the server than on the CLI.

    The providers the server can fetch (ClinGen Dosage, Gene2Phenotype) state whether loss
    of function is a mechanism, which answers PVS1's gate and nothing else, so PP2 and BP1
    used to fall through to mechanism.py's gnomAD-constraint suggestion while the CLI
    answered the same variant from a curator's review. Both paths now read
    config/gene-disease-review-decisions.json.
    """
    from acmg_pipeline.automated_core.models import Variant
    from acmg_pipeline.pipeline import _reviewed_gene_disease_records
    from acmg_pipeline.pipeline_interface import load_automated_config

    config = load_automated_config()
    assert config["gene_disease_assessments"] == "config/gene-disease-review-decisions.json"

    reviewed = _reviewed_gene_disease_records(
        Variant("GRCh38", "19", 55156239, "G", "A"), config)
    assert reviewed, "the reviewed decisions must cover this demo variant"
    assert all(item["category"] == "gene_disease" for item in reviewed)
    # What the gene-level providers do not carry, and what PP2/BP1 read.
    assert any(item.get("missense_mechanism_established") is not None for item in reviewed)
    assert all(item.get("transcript") for item in reviewed)

    # A variant with no reviewed decision gets nothing rather than another variant's, so the
    # draft suggestion still covers it.
    assert _reviewed_gene_disease_records(
        Variant("GRCh38", "1", 100, "A", "G"), config) == []

    # Absent configuration disables the lookup rather than defaulting to a path.
    assert _reviewed_gene_disease_records(
        Variant("GRCh38", "19", 55156239, "G", "A"), {}) == []
