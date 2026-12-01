"""acmg_pipeline.gate: variant matching, the ERepo gate and the approved-assay check.

The CSV checks replay the 102 PS3/BS3 rows of the corrected CGBench table
(design doc sections 6 and 9).
"""

import csv
from pathlib import Path

import pytest

from acmg_pipeline.gate import (
    AssayApplicability, CriterionStatus, CsvBackedERepoClient, GateMode, MatchStatus,
    OfflineERepoClient, check_approved_assay, match_variant_in_text, run_gate,
)

CORRECTED_CSV = Path(__file__).resolve().parents[1] / "clingen_vci_pubmed_fulltext_dedup_pmid_CORRECTED.csv"


def erepo_response(gene, caid, hgvs, codes, pmids=()):
    return {"variantInterpretations": [{
        "gene": {"label": gene},
        "caid": caid,
        "hgvs": [hgvs],
        "guidelines": [{
            "outcome": {"label": "Pathogenic"},
            "agents": [{"evidenceCodes": [{"label": c, "status": "Met"} for c in codes]}],
        }],
        "evidenceLinks": [{"@id": f"https://www.ncbi.nlm.nih.gov/pubmed/{p}"} for p in pmids],
    }]}


RIT1 = erepo_response("RIT1", "CAR:CA342802812", "NM_006912.6(RIT1):c.268A>G (p.Met90Val)",
                      ["PS3_Supporting", "PS2_Very Strong"])
RUNX1 = erepo_response("RUNX1", "CAR:CA16602487", "NM_001754.4(RUNX1):c.601C>T (p.Arg201Ter)",
                       ["PVS1", "PS4", "PM2_Supporting"],
                       pmids=["20549580", "10508512", "28513614", "19387465"])


# --- variant matching -------------------------------------------------------

def test_an_off_by_one_coordinate_is_a_heuristic_match():
    """MT-ND6, design doc section 6-2."""
    result = match_variant_in_text("m.14513_14514del", "single fiber PCR shows m.14512_14513del segregation")
    assert result.status == MatchStatus.HEURISTIC
    assert result.tolerance_used == 1


def test_a_different_splice_position_does_not_match():
    result = match_variant_in_text("c.387+5G>A", "the CDH1 c.387+1G>A variant was...")
    assert result.status == MatchStatus.UNSUCCESSFUL


# --- ERepo lookup and the gate ------------------------------------------------

def test_erepo_lookup_reads_codes_and_evidence_pmids():
    lookup = OfflineERepoClient([RIT1]).lookup("RIT1", "c.268A>G")
    assert lookup.found_in_erepo
    assert lookup.evidence_code_status.get("PS3_Supporting") == CriterionStatus.MET

    runx1 = OfflineERepoClient([RUNX1]).lookup("RUNX1", "c.601C>T")
    assert runx1.evidence_pmids == ["20549580", "10508512", "28513614", "19387465"]


@pytest.mark.parametrize("gene, hgvsc, criterion, response", [
    ("RIT1", "c.268A>G", "PS3_Supporting", RIT1),
    ("RUNX1", "c.601C>T", "PS4", RUNX1),  # the gate is criterion-agnostic
])
def test_production_mode_resolves_a_curated_variant_without_the_pipeline(gene, hgvsc, criterion, response):
    decision = run_gate(gene, hgvsc, criterion, OfflineERepoClient([response]), mode=GateMode.PRODUCTION)
    assert decision.should_run_pipeline is False
    assert decision.resolved_status == CriterionStatus.MET


def test_validation_mode_runs_the_pipeline_and_hides_the_truth():
    decision = run_gate("RIT1", "c.268A>G", "PS3_Supporting", OfflineERepoClient([RIT1]),
                        mode=GateMode.VALIDATION)
    assert decision.should_run_pipeline is True
    assert decision.resolved_status is None
    assert decision._hidden_ground_truth == CriterionStatus.MET


def test_an_uncurated_variant_runs_the_pipeline_even_in_production():
    decision = run_gate("BRCA2", "c.9999X>Y", "PS3", OfflineERepoClient([RIT1]), mode=GateMode.PRODUCTION)
    assert decision.should_run_pipeline is True


# --- approved-assay cross-check ---------------------------------------------

@pytest.mark.parametrize("vcep, gene, description, criterion, expected", [
    ("RASopathy VCEP", "RIT1", "ERK1/2 phosphorylation assay in HEK293T cells", "PS3",
     AssayApplicability.APPROVED),
    ("RASopathy VCEP", "RIT1", "elevated and prolonged ERK1/2 phosphorylation in HEK293 cells", "PS3",
     AssayApplicability.APPROVED),
    ("RASopathy VCEP", "LZTR1", "ERK1/2 phosphorylation assay", "PS3", AssayApplicability.APPROVED),
    ("RASopathy VCEP", "PIK3CA", "PI3K activity and S6 phosphorylation assay", "PS3",
     AssayApplicability.ASSAY_NOT_APPROVED),
    ("RASopathy VCEP", "PIK3CA", "increased PI3K activity and S6 phosphorylation", "PS3",
     AssayApplicability.ASSAY_NOT_APPROVED),
    ("RASopathy VCEP", "PIK3R2", "increased PI3K activity and S6 phosphorylation", "PS3",
     AssayApplicability.ASSAY_NOT_APPROVED),
    ("RASopathy VCEP", "RIT1", "any assay", "BS3", AssayApplicability.BS3_NOT_APPLICABLE),
    ("Unknown VCEP", "GENE1", "some assay", "PS3", AssayApplicability.NO_SPEC_AVAILABLE),
    # The right VCEP for PIK3CA, but its table is not registered yet.
    ("Brain Malformations VCEP", "PIK3CA", "increased PI3K activity and S6 phosphorylation", "PS3",
     AssayApplicability.NO_SPEC_AVAILABLE),
])
def test_check_approved_assay(vcep, gene, description, criterion, expected):
    assert check_approved_assay(vcep, gene, description, criterion).applicability == expected


def test_erk_assay_is_not_matched_to_mek_through_a_shared_stopword():
    """Both descriptions contain "after"; MEK is listed first."""
    result = check_approved_assay(
        "RASopathy VCEP", "RIT1",
        "ERK Activation Assay (phospho-ERK1/2 western blot after serum stimulation)", "PS3")
    assert result.applicability == AssayApplicability.APPROVED
    assert result.matched_assay.name == "ERK Activation Assay"


# --- the corrected CGBench CSV -----------------------------------------------

@pytest.fixture(scope="module")
def ps3_bs3_rows():
    with open(CORRECTED_CSV, newline="", encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if r["evidence_code"].split("-")[0] in ("PS3", "BS3")]
    assert len(rows) == 102
    return rows


@pytest.fixture(scope="module")
def csv_erepo():
    return CsvBackedERepoClient(str(CORRECTED_CSV))


def test_matching_reproduces_the_design_doc_counts(ps3_bs3_rows):
    counts = {status.value: 0 for status in MatchStatus}
    for row in ps3_bs3_rows:
        counts[match_variant_in_text(row["variant"], row["ft"]).status.value] += 1
    assert (counts["matched"], counts["heuristic"], counts["unsuccessful"]) == (57, 1, 44)


def test_the_gate_agrees_with_every_row_it_resolves(ps3_bs3_rows, csv_erepo):
    resolved, disagreements = 0, []
    for row in ps3_bs3_rows:
        decision = run_gate(row["hgnc_gene"], row["variant"], row["evidence_code"], csv_erepo,
                            mode=GateMode.PRODUCTION)
        if decision.resolved_status is None:
            continue
        resolved += 1
        expected = CriterionStatus.MET if row["met_status"] == "met" else CriterionStatus.NOT_MET
        if decision.resolved_status != expected:
            disagreements.append((row["hgnc_gene"], row["variant"], row["evidence_code"]))
    assert resolved > 0
    assert disagreements == []


# Section 9: 26 rows corrected not_met -> met against the live ClinGen API.
@pytest.mark.parametrize("gene, variant, code", [
    ("MT-ND1", "m.3890G>A", "PS3-Supporting"), ("DICER1", "c.2642T>C", "PS3-Supporting"),
    ("LDLR", "c.-136C>G", "PS3-Moderate"), ("LDLR", "c.1003G>T", "PS3-Moderate"),
    ("LDLR", "c.1444G>C", "PS3-Moderate"), ("LDLR", "c.1739C>T", "PS3-Supporting"),
    ("MT-TL1", "m.3291T>C", "PS3-Supporting"), ("MT-TN", "m.5690A>G", "PS3-Supporting"),
    ("MT-TS1", "m.7497G>A", "PS3-Supporting"), ("HNF1A", "c.66C>G", "PS3-Supporting"),
    ("MT-ND6", "m.14513_14514del", "PS3-Supporting"), ("MT-ND6", "m.14487T>C", "PS3-Moderate"),
    ("GCK", "c.447C>A", "PS3-Moderate"), ("RAG1", "c.2690G>A", "PS3-Moderate"),
    ("VHL", "c.273C>A", "PS3-Supporting"), ("MT-TK", "m.8340G>A", "PS3-Supporting"),
    ("MT-ND6", "m.14597A>G", "PS3-Supporting"), ("RIT1", "c.268A>G", "PS3-Supporting"),
    ("DYSF", "c.953T>A", "PS3-Moderate"), ("DYSF", "c.1906G>A", "PS3-Moderate"),
    ("DYSF", "c.1717C>T", "PS3-Moderate"), ("SGCB", "c.452C>G", "PS3-Moderate"),
    ("GUCY2D", "c.1762C>T", "PS3-Supporting"), ("GUCY2D", "c.1724C>T", "BS3-Supporting"),
    ("TP53", "c.329G>A", "BS3-Supporting"), ("MYOC", "c.898G>A", "PS3"),
])
def test_corrected_rows_resolve_to_met(csv_erepo, gene, variant, code):
    decision = run_gate(gene, variant, code, csv_erepo, mode=GateMode.PRODUCTION)
    assert decision.resolved_status == CriterionStatus.MET


# Section 9: rows confirmed correct as not_met.
@pytest.mark.parametrize("gene, variant, code", [
    ("USH2A", "c.12295-3T>A", "PS3"), ("MYOC", "c.731G>T", "BS3"), ("MYOC", "c.1412A>G", "BS3"),
    ("RUNX1", "c.496C>T", "PS3"), ("HNF1A", "c.347C>T", "PS3"), ("GUCY2D", "c.3271C>T", "BS3"),
    ("MYOC", "c.1037G>C", "PS3"),
])
def test_confirmed_rows_resolve_to_not_met(csv_erepo, gene, variant, code):
    decision = run_gate(gene, variant, code, csv_erepo, mode=GateMode.PRODUCTION)
    assert decision.resolved_status == CriterionStatus.NOT_MET


def test_validation_mode_hides_the_csv_truth_too(csv_erepo):
    decision = run_gate("RIT1", "c.268A>G", "PS3-Supporting", csv_erepo, mode=GateMode.VALIDATION)
    assert decision.should_run_pipeline is True
    assert decision.resolved_status is None
    assert decision._hidden_ground_truth == CriterionStatus.MET
