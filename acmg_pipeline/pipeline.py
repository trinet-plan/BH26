"""
pipeline.py
The 28-criteria orchestration: evaluate_selected_criteria() settles which variant a request
means (identity, curated context), then runs the stages it needs at the same time - the
automated providers and criteria, the literature criteria (acmg_pipeline.literature), the
PP1/BS4/PP4 engine and the de-novo rule plus stubs - and returns one VA-Spec EvidenceLine
per requested code. evaluate_variant_evidence_lines() is the same for all 28 codes.

The PubMed connection lives in acmg_pipeline.pubmed, per-paper LLM judgment in
acmg_pipeline.literature, and the run log in acmg_pipeline.run_log.
"""

import asyncio
import json
import time
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path

from mcp import ClientSession

from acmg_pipeline.gate import ERepoClient, SharedERepoLookup
from acmg_pipeline.export import (
    build_automated_evidence_line,
    build_evidence_line,
    build_stub_evidence_line,
    build_workflow_evidence_line,
)
from acmg_pipeline.classification import (
    ALL_ACMG_CODES,
    AUTOMATED_CODES,
    DE_NOVO_CODES,
    IMPLEMENTED_CODES,
    LITERATURE_CODES,
    PHENOTYPE_SEGREGATION_CODES,
)
from acmg_pipeline.criteria import pp1_bs4_pp4_engine
from acmg_pipeline.criteria import ps2_pm6
from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.vcf_record import VariantRecord, info_key
from acmg_pipeline.automated_core.identity import reconcile_with_provider
from acmg_pipeline.automated_core.interface import variant_from_record
from acmg_pipeline.automated_core.models import Variant as AutomatedVariant
from acmg_pipeline.gene_disease import build_assessment_document
from acmg_pipeline.services.resolve import ProviderEvidenceResolver
from acmg_pipeline.automated_engine import evaluate_record as evaluate_automated_record, make_services
from acmg_pipeline.concurrency import run_bounded
from acmg_pipeline.literature import judge_variant_from_shared_input
from acmg_pipeline.run_log import log


@contextmanager
def _stage_timer(stage: str):
    """Log how long `stage` took, in the run log (also when it fails)."""
    started = time.perf_counter()
    try:
        yield
    finally:
        log(f"[timing] {stage}: {time.perf_counter() - started:.2f}s")


_IDENTITY_INFO_KEYS = ("GENE", "TRANSCRIPT", "HGVSC", "HGVSP", "CLNVARIATIONID")


def _identity_from_info(variant: VariantRecord) -> dict:
    """The INFO subset the providers need to look this variant up.

    Deliberately an allowlist, not the whole INFO dict: CLNSIG and
    ACMG_CODES sit in the same column and are conclusions, not lookup
    keys - nothing downstream should be able to reach them by accident.
    Disease context is deliberately absent: it is supplied separately by the clinical-note
    parser, so a VCF CONDITION or DISEASE_ASSOCIATION value cannot select the disease.
    """
    wanted = {info_key(key): key for key in _IDENTITY_INFO_KEYS}
    identity = {}
    for name, value in variant.info.items():
        key = wanted.get(info_key(name))
        if key is not None and value not in (None, ""):
            identity[key] = str(value)
    return identity


def _provider_identity(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction,
) -> dict:
    """Provider lookup identity plus the parser-owned MONDO disease context."""
    identity = _identity_from_info(variant)
    if clinical_note.condition_id:
        identity["CONDITION"] = clinical_note.condition_id
    return identity


_VCF_DISEASE_INFO_KEYS = {
    "condition", "condition_label", "condition_mapping", "condition_ancestors",
    "disease_association",
}


def _variant_without_vcf_disease_context(variant: VariantRecord) -> VariantRecord:
    """Copy a request variant while dropping every VCF-supplied disease field."""
    return VariantRecord(
        chrom=variant.chrom,
        pos=variant.pos,
        id=variant.id,
        ref=variant.ref,
        alt=variant.alt,
        qual=variant.qual,
        filter=variant.filter,
        info={name: value for name, value in variant.info.items()
              if info_key(name) not in _VCF_DISEASE_INFO_KEYS},
    )


_curated_context_cache: dict[str, dict] = {}


def _apply_curated_context(variant: VariantRecord, automated_config: dict) -> None:
    """Merge non-disease curated context such as the BA1 exception check.

    Opt-in via automated_config["curated_context_path"] (unset by default, so existing
    callers are unaffected). Before this, InitiationProvider/UpstreamPathogenicProvider's
    fix pattern repeated: acmg_pipeline.automated_core.context's load_context()/
    apply_context() already resolve the BA1 exception list precisely for every variant
    (not just the ones it lists - "complete": true means absence from it is itself
    resolved as is_exception=False), but only automated_cli.py's separate batch path ever
    called them - a live BA1 evaluation through this module always saw
    ba1_exception_assessment as absent, regardless of what curated-context.json already
    had recorded. See acmg_pipeline.automated_core.context's own docstring for why this
    lives in a separate versioned document rather than being read off VCF INFO directly.
    """
    path = automated_config.get("curated_context_path")
    if not path:
        return
    if path not in _curated_context_cache:
        from acmg_pipeline.automated_core.context import load_context
        document = json.loads(Path(path).read_text(encoding="utf-8"))
        _curated_context_cache[path] = load_context(document)
    from acmg_pipeline.automated_core.context import apply_context
    record = {
        "variant": {"assembly": "GRCh38", "chrom": variant.chrom, "pos": variant.pos,
                    "ref": variant.ref, "alt": variant.alt},
        "record_id": variant.id,
        # Read directly off this VariantRecord's own INFO, not resolved - apply_context()'s
        # gene_frequency_thresholds lookup is gene-keyed, and by the time curated context is
        # applied (before annotation), GENE is already on INFO for every caller that
        # constructs one (see run_automated_validation_64.py/run_integrated_validation_64.py).
        "gene": variant.info.get("GENE"),
    }
    updated = apply_context(record, _curated_context_cache[path])
    # condition/condition_label entries in legacy documents are intentionally ignored. The
    # clinical-note parser is the only owner of the disease selected for this case.
    for key in ("inheritance", "disease_frequency_threshold", "ba1_exception_assessment",
                "ba1_threshold_override", "gene_critical_domains"):
        if key in updated:
            variant.info[key] = updated[key]


# What a request carries about which variant it means, in the shape reconcile() audits.
_IDENTITY_KEYS = {info_key(key) for key in ("TRANSCRIPT", "HGVSC", "CLNVARIATIONID")}


def _resolve_identity(variant: VariantRecord, resolver) -> None:
    """Settle which variant a request means, and say so, before anything is evaluated.

    A request names a variant twice: as coordinates, and as a transcript HGVS or a ClinVar
    accession. Those can disagree, and one of them can be missing - the project's own demo
    request bodies leave ALT as "." and put the identity in TRANSCRIPT/HGVSC, which nothing
    on this path was resolving, so evaluation stopped before it began.

    acmg_pipeline.automated_core.identity.reconcile() is what settles it, and it is an audit
    rather than a lookup: a candidate has to match the identifiers this request supplied,
    version included, and carry its own provenance, and a coordinate the request got wrong is
    corrected only on corroborated evidence. It already backs the batch command; this is the
    same function, on the same Ensembl provider the evidence comes from.

    Evaluation continues either way. An unresolved identity is reported, not raised: the
    criteria will see whatever coordinates the request gave and answer from those, and a
    caller that cannot tell a verified variant from an unverified one is worse off than one
    holding an answer it has been told to check. The status and the issues travel on the
    variant's INFO (identity_status, identity_issues) for the caller to surface.
    """
    record = {
        "record_id": variant.id,
        "raw_variant": {"assembly": "GRCh38", "chrom": variant.chrom, "pos": variant.pos,
                        "ref": variant.ref, "alt": variant.alt},
        "parsed_variant": None,
        "identity": {key: value for key, value in variant.info.items()
                     if info_key(key) in _IDENTITY_KEYS},
        "issues": [],
    }
    try:
        record["parsed_variant"] = AutomatedVariant(
            assembly="GRCh38", chrom=variant.chrom, pos=int(variant.pos),
            ref=variant.ref, alt=variant.alt).to_dict()
    except (ValueError, TypeError):
        # ALT "." and the like: nothing to compare a candidate against, which is exactly the
        # case reconcile() reports as CORRECTED rather than VERIFIED.
        pass
    provider = getattr(resolver, "identity_provider", None)
    if provider is None:
        # A caller that injected its own resolver supplied the evidence itself and has said,
        # by doing so, which variant it is about. There is nothing independent to audit
        # against, so the request's own coordinates stand.
        return
    outcome = reconcile_with_provider(record, provider)
    variant.info["identity_status"] = outcome["identity_status"]
    resolution = outcome.get("resolution")
    if resolution:
        settled = resolution["variant"]
        variant.chrom, variant.pos = settled["chrom"], settled["pos"]
        variant.ref, variant.alt = settled["ref"], settled["alt"]
        variant.info["identity_provenance"] = resolution["evidence"]
    if outcome["issues"]:
        variant.info["identity_issues"] = list(outcome["issues"])


@lru_cache(maxsize=4)
def _reviewed_gene_disease_document(path: str) -> tuple[dict, ...]:
    """The reviewed gene-disease assessments, expanded once per server process.

    Cached on the path: this is server-owned configuration, read on every request and
    identical between them, so re-expanding 7 groups per criterion evaluation buys nothing.
    A change to the file takes effect on restart, like the rest of load_automated_config().
    """
    document = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    return tuple(build_assessment_document(document)["evidence"])


def _reviewed_gene_disease_records(variant: AutomatedVariant, automated_config: dict) -> list[dict]:
    """The reviewed mechanism assessments for exactly this variant, or [].

    PP2 and BP1 read a transcript-scoped mechanism and variant-spectrum review. No provider
    produces one: ClinGen Dosage and Gene2Phenotype state whether loss of function is a
    mechanism, which answers PVS1's gate and nothing else. Until this was wired in, the
    server had no way to reach a reviewed record at all and always fell through to
    mechanism.py's gene_disease_draft suggestion - so the same variant could be answered
    from a curator's review through the CLI and from gnomAD constraint through the API.

    Matching is on the exact variant key, never on the gene: a reviewed decision about one
    variant in a gene is not a decision about another one. A variant with no reviewed record
    still reaches the draft suggestion, which is the behavior this replaces only where a
    review exists.
    """
    path = automated_config.get("gene_disease_assessments")
    if not path:
        return []
    key = variant.key
    return [dict(item) for item in _reviewed_gene_disease_document(str(path))
            if item.get("variant_key") == key]


async def evaluate_variant_evidence_lines(
    variant: VariantRecord,
    clinical_note: ClinicalNoteExtraction,
    *,
    automated_config: dict,
    mcp: ClientSession,
    erepo_client: ERepoClient,
    evidence_resolver=None,
    vcep_name: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
) -> list[dict]:
    """Return exactly one VA-Spec EvidenceLine for each of the 28 ACMG codes.

    This is evaluate_selected_criteria() for all 28 codes, checked to come back
    complete and in ACMG order. Evidence for the automated criteria is retrieved and normalized by the
    server-side ProviderEvidenceResolver. The VCF INFO column supplies variant
    identity only (GENE, TRANSCRIPT, HGVS and ClinVar accession). Disease context
    comes exclusively from ClinicalNoteExtraction. INFO is never read as evidence:
    the demo VCFs' CLNSIG/ACMG_CODES are already-reached conclusions, the
    AM_*/AG_* scores have no calibration entry, and no population
    frequency is present at all. See acmg/services/resolve.py.
    """
    by_code = await evaluate_selected_criteria(
        variant,
        clinical_note,
        ALL_ACMG_CODES,
        automated_config=automated_config,
        mcp=mcp,
        erepo_client=erepo_client,
        evidence_resolver=evidence_resolver,
        vcep_name=vcep_name,
        full_text_cache=full_text_cache,
        llm_cache=llm_cache,
    )
    lines = [by_code[code] for code in ALL_ACMG_CODES]
    ids = [line["id"] for line in lines]
    method_codes = [line["specifiedBy"]["methodType"] for line in lines]
    if len(lines) != 28 or len(set(ids)) != 28 or tuple(method_codes) != ALL_ACMG_CODES:
        raise RuntimeError("Integrated ACMG output must contain 28 ordered, unique criteria")
    return lines


async def evaluate_selected_criteria(
    variant: VariantRecord,
    clinical_note: ClinicalNoteExtraction,
    criteria: tuple[str, ...],
    *,
    automated_config: dict,
    mcp: ClientSession | None = None,
    erepo_client: ERepoClient | None = None,
    evidence_resolver=None,
    vcep_name: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
) -> dict[str, dict]:
    """Return one VA-Spec EvidenceLine per requested code only.

    evaluate_variant_evidence_lines() is this function for all 28 codes. It
    only runs the automated and/or literature machinery actually needed for
    `criteria` - a stub-only or automated-only request never touches
    PubMed/the LLM, and mcp/erepo_client may be left None in that case.
    Raises ValueError up front if `criteria` needs LITERATURE_CODES but
    mcp/erepo_client weren't given, so a caller's sync/async routing mistake
    fails loudly instead of silently returning UNKNOWN literature lines.
    """
    if not isinstance(variant, VariantRecord):
        raise TypeError("variant must be acmg_pipeline.vcf_record.VariantRecord")
    if not isinstance(clinical_note, ClinicalNoteExtraction):
        raise TypeError("clinical_note must be acmg_pipeline.clinical_note.ClinicalNoteExtraction")
    if not isinstance(automated_config, dict):
        raise TypeError("automated_config must be a dictionary")

    unknown = [code for code in criteria if code not in ALL_ACMG_CODES]
    if unknown:
        raise ValueError(f"Unrecognized ACMG code(s): {unknown}")

    requested = set(criteria)
    automated_subset = tuple(code for code in ALL_ACMG_CODES if code in requested and code in AUTOMATED_CODES)
    literature_subset = tuple(code for code in ALL_ACMG_CODES if code in requested and code in LITERATURE_CODES)
    phenotype_segregation_subset = tuple(
        code for code in ALL_ACMG_CODES if code in requested and code in PHENOTYPE_SEGREGATION_CODES
    )
    de_novo_subset = tuple(code for code in ALL_ACMG_CODES if code in requested and code in DE_NOVO_CODES)
    stub_subset = [code for code in criteria if code not in IMPLEMENTED_CODES]

    if literature_subset and (mcp is None or erepo_client is None):
        raise ValueError(
            f"criteria {literature_subset} require the literature workflow "
            "(mcp + erepo_client), but none were provided"
        )
    if erepo_client is not None:
        # The literature stage and the PP1/BS4/PP4 engine both look this variant up in ERepo;
        # one request answers both.
        erepo_client = SharedERepoLookup(erepo_client)

    with _stage_timer(f"all stages ({len(criteria)} criteria)"):
        resolver = None
        if automated_subset:
            resolver = evidence_resolver or ProviderEvidenceResolver.from_config(automated_config)
            # Identity first: the curated context is looked up by the variant's own key, and a
            # request that named its variant only as a transcript HGVS has no key until this
            # runs. It also settles the coordinates every stage's lines are built from, so it
            # finishes before any stage starts. Blocking (Ensembl), so in a thread.
            with _stage_timer("identity"):
                await asyncio.to_thread(_settle_variant, variant, resolver, automated_config)

        # The stages are independent of each other once the variant is settled, so they run at
        # the same time: the automated providers in a thread, the literature criteria and the
        # PP1/BS4/PP4 engine on the event loop (they mostly wait on the LLM and PubMed). Each
        # returns its own {code: line}; nothing here depends on which finishes first.
        stages = []
        if automated_subset:
            stages.append(lambda: asyncio.to_thread(
                _automated_lines, variant, clinical_note, resolver, automated_config, automated_subset))
        if literature_subset:
            stages.append(lambda: _literature_lines(
                variant, clinical_note, literature_subset, mcp, erepo_client,
                vcep_name=vcep_name, full_text_cache=full_text_cache, llm_cache=llm_cache))
        if phenotype_segregation_subset:
            stages.append(lambda: _phenotype_segregation_lines(
                variant, clinical_note, phenotype_segregation_subset, automated_config, erepo_client))
        if de_novo_subset or stub_subset:
            stages.append(lambda: asyncio.to_thread(
                _rule_and_stub_lines, variant, clinical_note, automated_config, de_novo_subset, stub_subset))

        by_code: dict[str, dict] = {}
        for lines in await run_bounded(stages):
            by_code.update(lines)
    return {code: by_code[code] for code in criteria}


# ---------------------------------------------------------------------------
# The stages of evaluate_selected_criteria()
#
# Building a line can fetch (the reference links and curator info in export.py use blocking
# `requests`), and so can everything the automated stage does, so that work runs in threads
# (asyncio.to_thread copies the context, so the LLM provenance recorder and the paper log
# buffer still apply there). The event loop is then free to serve other jobs and polls.
# ---------------------------------------------------------------------------

def _settle_variant(variant: VariantRecord, resolver, automated_config: dict) -> None:
    _resolve_identity(variant, resolver)
    _apply_curated_context(variant, automated_config)


def _automated_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction, resolver,
    automated_config: dict, automated_subset: tuple[str, ...],
) -> dict[str, dict]:
    automated_variant = variant_from_record(variant)
    with _stage_timer("automated providers"):
        resolved = resolver.resolve(
            _provider_identity(variant, clinical_note), automated_variant)
    with _stage_timer("automated criteria and export"):
        # The reviewed assessments are added whatever was asked for: a caller asking only for
        # PP2 must not be answered from a weaker source than one asking for everything.
        services = make_services(
            [*resolved.records,
             *_reviewed_gene_disease_records(automated_variant, automated_config)],
            automated_config.get("population_providers"),
            failures=resolved.failures)
        criterion_variant = _variant_without_vcf_disease_context(variant)
        automated_results = evaluate_automated_record(
            criterion_variant, clinical_note, services, automated_config, criteria=automated_subset,
        )
        automated_by_code = {result.criterion: result for result in automated_results}
        lines = {}
        for code in automated_subset:
            result = automated_by_code.get(code)
            if result is None:
                lines[code] = build_workflow_evidence_line(
                    code, variant, status="unknown",
                    description=f"{code} automated evaluation returned no result.",
                    details={"missingInputs": ["automated criterion result"]},
                )
            else:
                lines[code] = build_automated_evidence_line(result, variant)
        return lines


async def _literature_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction,
    literature_subset: tuple[str, ...], mcp: ClientSession, erepo_client: ERepoClient, *,
    vcep_name: str | None, full_text_cache, llm_cache,
) -> dict[str, dict]:
    with _stage_timer("literature"):
        literature_results = await judge_variant_from_shared_input(
            variant, clinical_note, mcp, erepo_client, criteria=literature_subset,
            vcep_name=vcep_name, full_text_cache=full_text_cache, llm_cache=llm_cache,
        )

    def export() -> dict[str, dict]:
        gene = str(variant.info.get("GENE", ""))
        hgvsc = str(variant.info.get("HGVSC", ""))
        lines = {}
        with _stage_timer("literature export"):
            for code in literature_subset:
                aggregated = literature_results.get(code)
                if aggregated is None:
                    lines[code] = build_workflow_evidence_line(
                        code, variant, status="unknown",
                        description=f"{code} was not evaluated because no literature was resolved.",
                        details={"missingInputs": ["resolvable literature PMID"]},
                    )
                else:
                    lines[code] = build_evidence_line(
                        aggregated, gene, hgvsc, code, vcep_name=vcep_name, variant=variant,
                    )
        return lines

    return await asyncio.to_thread(export)


async def _phenotype_segregation_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction,
    phenotype_segregation_subset: tuple[str, ...], automated_config: dict, erepo_client,
) -> dict[str, dict]:
    with _stage_timer("PP1/BS4/PP4 engine"):
        results = await pp1_bs4_pp4_engine.evaluate(variant, clinical_note, automated_config, erepo_client)

    def export() -> dict[str, dict]:
        with _stage_timer("PP1/BS4/PP4 export"):
            return {code: pp1_bs4_pp4_engine.build_evidence_line(code, results[code], variant)
                    for code in phenotype_segregation_subset}

    return await asyncio.to_thread(export)


def _rule_and_stub_lines(
    variant: VariantRecord, clinical_note: ClinicalNoteExtraction, automated_config: dict,
    de_novo_subset: tuple[str, ...], stub_subset: list[str],
) -> dict[str, dict]:
    with _stage_timer("de novo and stub export"):
        lines = {}
        if de_novo_subset:
            de_novo_results = ps2_pm6.evaluate(variant, clinical_note, automated_config)
            for code in de_novo_subset:
                lines[code] = ps2_pm6.build_evidence_line(code, de_novo_results[code], variant)
        for code in stub_subset:
            lines[code] = build_stub_evidence_line(code, variant)
        return lines
