"""Helpers for reading the shared criterion input objects."""

from __future__ import annotations

from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.vcf_record import VariantRecord


def variant_identity(variant: VariantRecord) -> tuple[str, str, str, list[str]]:
    """Return ``gene, hgvsc, hgvsp, equivalents`` from a VariantRecord."""
    gene = str(variant.info_value("GENE", ""))
    hgvsc = str(variant.info_value("HGVSC", ""))
    hgvsp = str(variant.info_value("HGVSP", "N/A") or "N/A")
    raw_equivalents = variant.info_value("EQUIVALENTS", [])
    if isinstance(raw_equivalents, str):
        equivalents = [raw_equivalents] if raw_equivalents else []
    else:
        equivalents = [str(value) for value in raw_equivalents]
    return gene, hgvsc, hgvsp, equivalents


def empty_clinical_note() -> ClinicalNoteExtraction:
    """Explicit empty note for literature-only callers."""
    return ClinicalNoteExtraction()
