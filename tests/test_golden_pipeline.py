"""Golden-output regression test for the whole pipeline, driven through the API.

What it is for
  A safety net for refactoring the pipeline's internals (how LLM clients are made and called,
  how PubMed MCP sessions are shared, concurrency, merged helpers). It runs the real API code
  path the ExpertBoard app uses - POST /v1/classify_criteria with structured `extraction`, then
  GET the job - for two variants, and compares the whole `va_spec` document with a committed
  golden file. Any change in output fails with a readable diff.

What is faked, and where (only at the outermost boundaries, never inside the pipeline)
  * LLM: the HTTP transport. httpx2.HTTPTransport.handle_request and
    httpx2.AsyncHTTPTransport.handle_async_request are replaced, so every OpenAI-SDK client -
    whenever and however it was created, whatever its base_url - gets a canned chat completion
    for a request whose path ends with /chat/completions. The answer is a pure function of the
    request (which prompt template, and the [GOLDEN pmid=... profile=...] marker in the
    synthetic paper text), so it does not depend on call order or concurrency. Any other
    httpx2 request fails loudly.
  * PubMed MCP: `connect_pubmed` is replaced everywhere it is bound (scanned across the
    acmg_pipeline/api modules, so a module that imports it by name is covered too) with a
    fake session that answers search_articles / convert_article_ids / get_full_text_article /
    get_article_metadata from the synthetic table below. The paper texts are synthetic.
  * ClinGen ERepo: answered at the `requests` transport (HTTPAdapter.send), and at the httpx2
    transport too, with a canned ERepo JSON document - the real ERepoClient and its parser run.
    TogoID's gene-symbol -> UniProt conversion (reference links) gets the real accession for
    the two genes. Every other `requests` call (UniProt entries and ClinVar eutils in the
    curator info) gets a deterministic 404.
  * Automated-criteria providers: load_automated_config() is wrapped so the evidence cache is
    the one packed in tests/fixtures/golden_pipeline/evidence-cache.tar.xz and `offline` is
    True. That cache was fetched once from the public sources (gnomAD, ClinVar, Ensembl,
    TogoVar, ClinGen, MONDO, MANE, Gene2Phenotype, myvariant.info) by running these same
    requests online - see --refresh-evidence-cache below.
  * Clock: `datetime` is frozen to FROZEN_NOW in the acmg_pipeline/api modules. The ClinVar
    cache keys include "today" as the release, so without this the offline cache would miss
    on any other day.
  * A socket guard makes any other network access raise, and the test fails on it.

Regenerate the golden files after an intended output change:
    UPDATE_GOLDEN=1 .venv/bin/python -m pytest tests/test_golden_pipeline.py -q
Refetch the evidence cache (network needed; review the diff before committing):
    .venv/bin/python tests/test_golden_pipeline.py --refresh-evidence-cache
"""

from __future__ import annotations

import argparse
import asyncio
import difflib
import hashlib
import json
import lzma
import os
import re
import socket
import sys
import tarfile
import tempfile
import threading
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

os.environ.setdefault("VLLM_BASE_URL", "http://127.0.0.1:8000/v1")
os.environ.setdefault("VLLM_API_KEY", "test-only")

import httpx2  # noqa: E402
import pytest  # noqa: E402
import requests  # noqa: E402
from fastapi.testclient import TestClient  # noqa: E402
from mcp import types as mcp_types  # noqa: E402
from requests.structures import CaseInsensitiveDict  # noqa: E402

from acmg_pipeline import pipeline as pipeline_module  # noqa: E402
from acmg_pipeline import pipeline_interface  # noqa: E402
from acmg_pipeline.clinical_note import ClinicalNoteExtraction  # noqa: E402
from acmg_pipeline.services.resolve import ProviderEvidenceResolver  # noqa: E402
from api.job_store import create_job, delete_job  # noqa: E402
from acmg_pipeline.criteria import reference_links  # noqa: E402
# Imported up front so that every module binding connect_pubmed/datetime is in sys.modules
# when the patches below scan for them.
from acmg_pipeline import (  # noqa: E402,F401
    clinical_extraction,
    condition_from_literature_search,
    hpo_mondo_extraction,
    pp1_segregation_search,
    pp4_literature_search,
)
from api import main as api_main  # noqa: E402

FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "golden_pipeline"
# The provider HTTP cache (CachedHttpClient files), packed: 38 MB of JSON as files, 2.7 MB as
# tar.xz. Extracted into a temporary directory once per test session.
EVIDENCE_ARCHIVE = FIXTURE_DIR / "evidence-cache.tar.xz"
GOLDEN_DIR = REPO_ROOT / "tests" / "golden"
UPDATE_GOLDEN = os.environ.get("UPDATE_GOLDEN") == "1"

FAKE_MODEL = "golden-fake-llm"
FROZEN_NOW = datetime(2026, 12, 1, 0, 0, 0, tzinfo=timezone.utc)

_ORIGINAL_CONNECT_PUBMED = pipeline_module.connect_pubmed
_ORIGINAL_LOAD_AUTOMATED_CONFIG = pipeline_interface.load_automated_config
_REAL_DATETIME = datetime


# ---------------------------------------------------------------------------
# The two cases, shaped like expertboard-app backend/app/pipeline.py build_request()
# ---------------------------------------------------------------------------

_VCF_HEADER = "\n".join([
    "##fileformat=VCFv4.2",
    "##reference=GRCh38",
    '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene symbol">',
    '##INFO=<ID=TRANSCRIPT,Number=1,Type=String,Description="RefSeq transcript">',
    '##INFO=<ID=HGVSC,Number=1,Type=String,Description="HGVS coding">',
    '##INFO=<ID=HGVSP,Number=1,Type=String,Description="HGVS protein">',
    '##INFO=<ID=ZYGOSITY,Number=1,Type=String,Description="Zygosity in the proband">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
])


def _vcf(chrom: str, pos: int, ref: str, alt: str, info: str) -> str:
    return f"{_VCF_HEADER}\n{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\n"


MYBPC3_VCF = _vcf("11", 47333191, "C", "T",
                  "GENE=MYBPC3;TRANSCRIPT=NM_000256.3;HGVSC=c.2905+1G>A;ZYGOSITY=heterozygous")
MYH7_VCF = _vcf("14", 23883114, "G", "A",
                "GENE=MYH7;TRANSCRIPT=NM_000257.4;HGVSC=c.1594T>C;HGVSP=p.Ser532Pro;ZYGOSITY=heterozygous")

CASES = {
    # Canonical splice donor, the ExpertBoard demo case. ERepo has citations for it, and the
    # proband's own family is given, so PP1/BS4 are scored from it (no segregation search).
    "mybpc3_c2905p1GA": {
        "vcf": MYBPC3_VCF,
        "extraction": {
            "proband": {
                "phenotype": {
                    "affected_status": True,
                    "clinical_features": [
                        {"label": "Asymmetric septal hypertrophy", "hpo_id": "HP:0001670"},
                        {"label": "Syncope", "hpo_id": "HP:0001279"},
                    ],
                    "age": "34",
                    "age_of_onset": "28",
                },
                "genotype": {"variant_status": True, "zygosity": "heterozygous"},
            },
            "family": {
                "inheritance_pattern": "autosomal dominant",
                "family_history_status": True,
                "relatives": [
                    {"relationship": "father", "affected_status": True, "variant_status": True},
                    {"relationship": "brother", "affected_status": True, "variant_status": True},
                    {"relationship": "paternal aunt", "affected_status": True, "variant_status": True},
                    {"relationship": "sister", "affected_status": False, "variant_status": False},
                    {"relationship": "mother", "affected_status": False, "variant_status": False},
                ],
            },
            # Inherited from the father: PS2/PM6 take their "present in a parent" branch.
            "de_novo": {
                "father_variant_status": True,
                "mother_variant_status": False,
                "paternity_confirmed": True,
                "maternity_confirmed": True,
            },
            "diagnosis": "hypertrophic cardiomyopathy",
            "condition_id": "MONDO:0005045",
        },
    },
    # Missense from tests/test_cross_stack_integration.py. ERepo has nothing, so the PubMed
    # search fallback runs, and with no relatives given the segregation search runs too.
    "myh7_c1594TC": {
        "vcf": MYH7_VCF,
        "extraction": {
            "proband": {
                "phenotype": {
                    "affected_status": True,
                    "clinical_features": [
                        {"label": "Hypertrophic cardiomyopathy", "hpo_id": "HP:0001639"},
                        {"label": "Dyspnea", "hpo_id": "HP:0002094"},
                    ],
                    "age": "19",
                    "age_of_onset": "15",
                },
                "genotype": {"variant_status": True, "zygosity": "heterozygous"},
            },
            "family": {"inheritance_pattern": None, "family_history_status": False, "relatives": []},
            "de_novo": {
                "father_variant_status": False,
                "mother_variant_status": False,
                "paternity_confirmed": True,
                "maternity_confirmed": True,
            },
            "diagnosis": "hypertrophic cardiomyopathy",
            "condition_id": "MONDO:0005045",
        },
    },
}

TARGET_CRITERIA_REQUEST = {
    "vcf": MYBPC3_VCF,
    "clinical_note": "SYNTHETIC NOTE for the golden test. 34-year-old with septal hypertrophy.",
    "criteria": ["PVS1", "PS2", "PM2", "PM6"],
}


# ---------------------------------------------------------------------------
# Synthetic literature: who cites what, what each paper "says"
# ---------------------------------------------------------------------------

# access: "pmc" (full text via convert_article_ids + get_full_text_article),
#         "abstract" (no PMCID, abstract fallback), "none" (nothing retrievable).
PAPERS = {
    "900001": {"profile": "functional_abnormal", "access": "pmc"},
    "900002": {"profile": "case_control_cohort", "access": "pmc"},
    "900003": {"profile": "unrelated", "access": "abstract"},
    "900004": {"profile": "functional_unclear", "access": "abstract"},
    "900005": {"profile": None, "access": "none"},
    "900011": {"profile": "functional_normal", "access": "pmc"},
    "900012": {"profile": "family_study", "access": "pmc"},
    "900013": {"profile": "functional_normal", "access": "abstract"},
    "900014": {"profile": "panel_cohort", "access": "pmc"},
}

EREPO_PMIDS = {"MYBPC3": ["900001", "900002", "900003", "900004", "900005"]}

# Exact PubMed queries the pipeline is expected to send; anything else finds nothing.
SEARCH_RESULTS = {
    "MYH7 AND Ser532Pro": ["900011", "900012"],
    "MYH7 AND S532P": ["900012", "900013"],
    "MYH7[Title] AND hypertrophic cardiomyopathy": ["900014"],
    "MYH7[Title] AND hypertrophic cardiomyopathy diagnostic yield genetic testing": ["900014"],
}

UNIPROT_ACCESSIONS = {"MYBPC3": "Q14896", "MYH7": "P12883"}

_MARKER = re.compile(r"\[GOLDEN pmid=(\d+) profile=(\w+)\]")


def _paper_text(pmid: str) -> str:
    profile = PAPERS[pmid]["profile"]
    return (f"[GOLDEN pmid={pmid} profile={profile}]\n"
            "SYNTHETIC TEST DOCUMENT written for the golden regression test; it is not a real "
            "publication and contains no real study data.")


def _erepo_document(gene: str, hgvs: str) -> dict:
    pmids = EREPO_PMIDS.get(gene.upper())
    if not pmids:
        return {"variantInterpretations": []}
    return {"variantInterpretations": [{
        "caid": "CA-GOLDEN-0001",
        "gene": {"label": gene.upper()},
        "hgvs": [f"NM_000256.3:{hgvs}"],
        "condition": {"@id": "MONDO:0005045", "label": "hypertrophic cardiomyopathy"},
        "evidenceLinks": [{"@id": f"https://www.ncbi.nlm.nih.gov/pubmed/{p}"} for p in pmids],
        "guidelines": [{
            "outcome": {"label": "Pathogenic"},
            "agents": [{"evidenceCodes": [{"label": "PVS1", "status": "Met"},
                                          {"label": "PM2", "status": "Met"}]}],
        }],
    }]}


# ---------------------------------------------------------------------------
# Fake LLM answers: (call site, paper profile) -> JSON
# ---------------------------------------------------------------------------

def _matched(note: str = "synthetic marker") -> dict:
    return {"match_status": "matched", "match_type": "hgvsc", "confidence": "high", "notes": note}


_UNSUCCESSFUL = {"match_status": "unsuccessful", "match_type": None, "confidence": "high",
                 "notes": "target variant not discussed"}


def _ps3_answer(profile: str) -> dict:
    if profile == "unrelated":
        return {"variant_matching": _UNSUCCESSFUL, "experiments": None,
                "multiple_assay_types_in_paper": False, "single_study_only": True,
                "overall_evidence": None}
    experiments: list[dict] = []
    direction, rationale = "not_clear", "No functional assay of the target variant is reported."
    if profile == "functional_abnormal":
        experiments = [{
            "assay_type": "minigene splicing assay",
            "experimental_system": "HEK293T cells",
            "readout": "exon skipping",
            "comparator": "wild-type minigene",
            "result_direction": "functionally_abnormal",
            "key_findings": ["exon skipping in 92% of transcripts versus 3% for wild type (n=3, p<0.001)"],
        }]
        direction, rationale = "PS3", "The splicing assay shows aberrant splicing of the variant transcript."
    elif profile == "functional_normal":
        experiments = [{
            "assay_type": "actin-activated ATPase assay",
            "experimental_system": "purified recombinant protein",
            "readout": "ATPase rate",
            "comparator": "wild-type protein",
            "result_direction": "functionally_normal",
            "key_findings": ["ATPase rate 98% of wild type (n=4, p=0.71)"],
        }]
        direction, rationale = "BS3", "Activity is comparable to wild type in the reported assay."
    elif profile == "functional_unclear":
        experiments = [{
            "assay_type": "reporter assay",
            "experimental_system": "patient fibroblasts",
            "readout": "reporter signal",
            "comparator": "healthy donor fibroblasts",
            "result_direction": "unclear",
            "key_findings": ["signal 1.4-fold of control in a single replicate"],
        }]
        rationale = "A single unreplicated measurement does not settle the direction."
    return {"variant_matching": _matched(), "experiments": experiments,
            "multiple_assay_types_in_paper": False, "single_study_only": True,
            "overall_evidence": {"direction": direction, "strength_hint": "not_clear",
                                 "rationale": rationale}}


def _ps4_answer(profile: str) -> dict:
    if profile == "unrelated":
        return {"variant_matching": _UNSUCCESSFUL, "study_design": "not_case_control",
                "case_control_data": None, "single_study_only": True, "overall_evidence": None}
    design, data, direction = "not_case_control", {}, "not_clear"
    if profile == "case_control_cohort":
        design, direction = "case_control", "PS4"
        data = {"affected_carriers": 12, "unaffected_carriers": 0, "total_affected": 400,
                "total_unaffected": 1000, "odds_ratio": 63.2, "p_value": 0.000001}
    elif profile == "panel_cohort":
        design, direction = "case_control", "PS4"
        data = {"affected_carriers": 7, "unaffected_carriers": 1, "total_affected": 5201,
                "total_unaffected": 15000, "odds_ratio": 20.2, "p_value": 0.0001}
    elif profile == "family_study":
        design = "family_cohort"
        data = {"affected_carriers": 4, "total_affected": 4}
    elif profile == "functional_abnormal":
        design = "case_series"
        data = {"affected_carriers": 2, "total_affected": 2}
    return {"variant_matching": _matched(), "study_design": design, "case_control_data": data,
            "single_study_only": True,
            "overall_evidence": {"direction": direction, "strength_hint": "not_clear",
                                 "rationale": f"Synthetic {design} summary."}}


def _bp5_answer(profile: str) -> dict:
    if profile == "unrelated":
        return {"variant_matching": _UNSUCCESSFUL, "alternate_diagnosis_data": None,
                "single_study_only": True, "overall_evidence": None}
    return {"variant_matching": _matched(),
            "alternate_diagnosis_data": {"alternate_gene": None, "alternate_variant": None,
                                         "phenotype_explained_by_alternate": None},
            "single_study_only": True,
            "overall_evidence": {"direction": "not_clear", "strength_hint": "not_clear",
                                 "rationale": "No alternate molecular basis is reported."}}


def _yield_answer(profile: str) -> dict:
    if profile == "case_control_cohort":
        return {"yield_percent_stated": 42.2, "is_overall_yield": True,
                "cohort_ascertainment": "gene_specific",
                "denominator_description": "all 225 probands with hypertrophic cardiomyopathy tested",
                "sample_size": 225, "quote": "Synthetic: 95 of 225 probands (42.2%) carried a variant.",
                "no_yield_statistic_found": False}
    if profile == "panel_cohort":
        return {"yield_percent_stated": 4.5, "is_overall_yield": True,
                "cohort_ascertainment": "broad_panel",
                "denominator_description": "all 5201 patients tested on a multigene panel",
                "sample_size": 5201, "quote": "Synthetic: 4.5% of 5201 panel patients.",
                "no_yield_statistic_found": False}
    return {"yield_percent_stated": None, "is_overall_yield": False, "cohort_ascertainment": "unclear",
            "denominator_description": None, "sample_size": None, "quote": None,
            "no_yield_statistic_found": True}


def _segregation_answer(profile: str) -> dict:
    if profile == "family_study":
        return {"family_segregation_described": True, "inheritance_pattern": "autosomal dominant",
                "ar_case_mode": None,
                "relatives": [
                    {"relationship": "father", "affected_status": True, "variant_status": True,
                     "zygosity": "heterozygous"},
                    {"relationship": "sister", "affected_status": True, "variant_status": True,
                     "zygosity": "heterozygous"},
                    {"relationship": "paternal uncle", "affected_status": True, "variant_status": True,
                     "zygosity": "heterozygous"},
                    {"relationship": "brother", "affected_status": False, "variant_status": False,
                     "zygosity": None},
                    {"relationship": "mother", "affected_status": False, "variant_status": False,
                     "zygosity": None},
                ],
                "quote": "Synthetic pedigree description.", "no_segregation_data_found": False}
    return {"family_segregation_described": False, "inheritance_pattern": None, "ar_case_mode": None,
            "relatives": [], "quote": None, "no_segregation_data_found": True}


def _condition_answer(profile: str) -> dict:
    if profile == "unrelated":
        return {"variant_condition_described": False, "condition_name": None, "quote": None,
                "no_condition_found": True}
    return {"variant_condition_described": True, "condition_name": "hypertrophic cardiomyopathy",
            "quote": "Synthetic.", "no_condition_found": False}


# The clinical-note extraction for the synchronous target-criteria request. No diagnosis, so
# no MONDO lookup is attempted; no clinical features, so no HPO lookup either.
_CLINICAL_EXTRACTION_ANSWER = {
    "proband": {"phenotype": {"affected_status": True, "clinical_features": [], "age": "34 years",
                              "age_of_onset": None},
                "genotype": {"variant_status": None, "zygosity": None}},
    "family": {"inheritance_pattern": None, "family_history_status": None, "relatives": []},
    "de_novo": {"father_variant_status": None, "mother_variant_status": None,
                "father_phenotype": None, "mother_phenotype": None,
                "paternity_confirmed": None, "maternity_confirmed": None},
    "diagnosis": None,
    "condition_id": None,
}

# (distinctive template text, where it appears, call site, answer builder)
_PAPER_SITES = [
    ("evaluating ACMG/AMP PS3/BS3 functional evidence", "user", "ps3_bs3", _ps3_answer),
    ("supporting ACMG/AMP PS4 (case-control", "user", "ps4", _ps4_answer),
    ("supporting ACMG/AMP BP5 (alternate", "user", "bp5", _bp5_answer),
    ("find candidate PP4 (ACMG/AMP) diagnostic-yield", "system", "pp4_yield", _yield_answer),
    ("PP1/BS4 (ACMG/AMP family co-segregation)", "system", "pp1_segregation", _segregation_answer),
    ("what disease/condition a specific genetic variant", "system", "condition", _condition_answer),
]


# ---------------------------------------------------------------------------
# The harness
# ---------------------------------------------------------------------------

class _FrozenDatetime(_REAL_DATETIME):
    @classmethod
    def now(cls, tz=None):
        return cls.fromtimestamp(FROZEN_NOW.timestamp(), tz)

    @classmethod
    def utcnow(cls):
        return cls.fromtimestamp(FROZEN_NOW.timestamp(), timezone.utc).replace(tzinfo=None)

    @classmethod
    def today(cls):
        return cls.now()


def _tool_result(payload: dict) -> mcp_types.CallToolResult:
    return mcp_types.CallToolResult(content=[mcp_types.TextContent(type="text", text=json.dumps(payload))])


class GoldenHarness:
    """Answers every outside call the pipeline makes, and records anything unexpected."""

    def __init__(self) -> None:
        self.unexpected: list[str] = []
        self.llm_sites: list[str] = []
        self.mcp_calls: list[str] = []
        self.requests_seen: list[str] = []

    # -- LLM -----------------------------------------------------------------

    def llm_answer(self, body: dict) -> str:
        messages = body.get("messages") or []
        system = "\n".join(str(m.get("content", "")) for m in messages if m.get("role") == "system")
        user = "\n".join(str(m.get("content", "")) for m in messages if m.get("role") == "user")
        if "clinical genetics information-extraction assistant" in system:
            self.llm_sites.append("clinical_extraction")
            return json.dumps(_CLINICAL_EXTRACTION_ANSWER)
        for needle, where, site, build in _PAPER_SITES:
            if needle in (user if where == "user" else system):
                marker = _MARKER.search(user)
                if marker is None:
                    self.unexpected.append(f"LLM {site} prompt without a GOLDEN marker")
                    return "NO_MARKER"
                self.llm_sites.append(site)
                return json.dumps(build(marker.group(2)), sort_keys=True)
        self.unexpected.append(f"LLM prompt not recognized: system={system[:120]!r} user={user[:120]!r}")
        return "UNRECOGNIZED_PROMPT"

    def chat_completion(self, request: httpx2.Request) -> httpx2.Response:
        body = json.loads(request.content or b"{}")
        content = self.llm_answer(body)
        digest = hashlib.sha256(request.content).hexdigest()[:24]
        prompt_chars = sum(len(str(m.get("content", ""))) for m in body.get("messages") or [])
        payload = {
            "id": f"chatcmpl-golden-{digest}",
            "object": "chat.completion",
            "created": 0,
            "model": FAKE_MODEL,
            "choices": [{"index": 0, "finish_reason": "stop",
                         "message": {"role": "assistant", "content": content}}],
            "usage": {"prompt_tokens": prompt_chars // 4, "completion_tokens": len(content) // 4,
                      "total_tokens": prompt_chars // 4 + len(content) // 4},
        }
        return httpx2.Response(200, json=payload, request=request)

    # -- HTTP ------------------------------------------------------------------

    def httpx2_request(self, request: httpx2.Request) -> httpx2.Response:
        if request.url.path.endswith("/chat/completions"):
            return self.chat_completion(request)
        if request.url.host == "erepo.clinicalgenome.org":
            params = dict(request.url.params)
            return httpx2.Response(200, json=_erepo_document(params.get("gene", ""), params.get("hgvs", "")),
                                   request=request)
        self.unexpected.append(f"httpx2 {request.method} {request.url}")
        raise httpx2.ConnectError(f"golden test: unexpected HTTP request {request.url}", request=request)

    def requests_send(self, request) -> requests.Response:
        parts = urlsplit(request.url)
        self.requests_seen.append(f"{request.method} {parts.scheme}://{parts.netloc}{parts.path}")
        query = {k: v[0] for k, v in parse_qs(parts.query).items()}
        if parts.hostname == "erepo.clinicalgenome.org":
            status, body = 200, _erepo_document(query.get("gene", ""), query.get("hgvs", ""))
        elif parts.hostname == "api.togoid.dbcls.jp" and query.get("ids") in UNIPROT_ACCESSIONS:
            # Gene symbol -> UniProt accession for the reference links (real mapping).
            symbol = query["ids"]
            status, body = 200, {"results": [[symbol, UNIPROT_ACCESSIONS[symbol]]]}
        else:
            status, body = 404, {"error": "golden test: network disabled"}
        response = requests.Response()
        response.status_code = status
        response.reason = "OK" if status == 200 else "Not Found"
        response._content = json.dumps(body).encode()
        response.headers = CaseInsensitiveDict({"Content-Type": "application/json"})
        response.encoding = "utf-8"
        response.url = request.url
        response.request = request
        return response

    # -- PubMed MCP ----------------------------------------------------------------

    def mcp_tool(self, name: str, arguments: dict) -> mcp_types.CallToolResult:
        self.mcp_calls.append(f"{name} {json.dumps(arguments, sort_keys=True)}")
        if name == "search_articles":
            return _tool_result({"pmids": SEARCH_RESULTS.get(arguments.get("query"), [])})
        if name == "convert_article_ids":
            records = []
            for pmid in arguments.get("ids") or []:
                record = {"pmid": pmid}
                if PAPERS.get(pmid, {}).get("access") == "pmc":
                    record["pmcid"] = f"PMC{pmid}"
                records.append(record)
                if pmid not in PAPERS:
                    self.unexpected.append(f"PubMed convert_article_ids for unknown PMID {pmid}")
            return _tool_result({"records": records})
        if name == "get_full_text_article":
            articles = []
            for pmcid in arguments.get("pmc_ids") or []:
                pmid = pmcid.removeprefix("PMC")
                if pmid not in PAPERS:
                    self.unexpected.append(f"PubMed get_full_text_article for unknown {pmcid}")
                    continue
                articles.append({"pmcid": pmcid, "pmid": pmid, "doi": f"10.0000/golden.{pmid}",
                                 "full_text": _paper_text(pmid)})
            return _tool_result({"articles": articles})
        if name == "get_article_metadata":
            articles = []
            for pmid in arguments.get("pmids") or []:
                if pmid not in PAPERS:
                    self.unexpected.append(f"PubMed get_article_metadata for unknown PMID {pmid}")
                    continue
                abstract = _paper_text(pmid) if PAPERS[pmid]["access"] != "none" else None
                articles.append({"pmid": pmid, "title": f"Synthetic paper {pmid}", "abstract": abstract})
            return _tool_result({"articles": articles})
        self.unexpected.append(f"PubMed MCP tool not faked: {name}")
        raise RuntimeError(f"golden test: PubMed MCP tool {name!r} is not faked")


class FakePubMedSession:
    """Stands in for the mcp ClientSession connect_pubmed() returns."""

    def __init__(self, harness: GoldenHarness) -> None:
        self._harness = harness

    async def initialize(self):
        return None

    async def call_tool(self, name, arguments=None, *args, **kwargs):
        return self._harness.mcp_tool(name, dict(arguments or {}))

    async def send_request(self, request, result_type=None, *args, **kwargs):
        params = request.params
        return self._harness.mcp_tool(params.name, dict(params.arguments or {}))


def _rebind_everywhere(mp: pytest.MonkeyPatch, original, replacement) -> int:
    """Replace every module-level binding of `original` in acmg_pipeline/api modules."""
    count = 0
    for name, module in list(sys.modules.items()):
        if module is None or not (name == "api" or name.startswith(("api.", "acmg_pipeline"))):
            continue
        for attr, value in list(vars(module).items()):
            if value is original:
                mp.setattr(module, attr, replacement)
                count += 1
    return count


def install(mp: pytest.MonkeyPatch, harness: GoldenHarness, *, cache_dir: Path, offline: bool,
            guard_network: bool) -> None:
    mp.chdir(REPO_ROOT)
    # Deterministic provenance, no artifact writing, no full-text cache from the environment.
    mp.setenv("LLM_PROVIDER", "vllm")
    mp.setenv("VLLM_BASE_URL", "http://golden-llm.invalid/v1")
    mp.setenv("VLLM_API_KEY", "golden-test-key")
    mp.setenv("VLLM_MODEL", "golden-requested-model")
    mp.delenv("ACMG_API_OUTPUT_DIR", raising=False)
    mp.delenv("FULLTEXT_CACHE_DIR", raising=False)
    # Process-wide memoized lookups that other tests may have filled with their own fakes.
    for memoized in (getattr(api_main, "full_text_cache", None),
                     getattr(reference_links, "gene_to_uniprot_accession", None)):
        cache_clear = getattr(memoized, "cache_clear", None)
        if cache_clear is not None:
            cache_clear()

    def handle_request(transport, request):
        request.read()
        return harness.httpx2_request(request)

    async def handle_async_request(transport, request):
        await request.aread()
        return harness.httpx2_request(request)

    mp.setattr(httpx2.HTTPTransport, "handle_request", handle_request)
    mp.setattr(httpx2.AsyncHTTPTransport, "handle_async_request", handle_async_request)
    mp.setattr(requests.adapters.HTTPAdapter, "send",
               lambda adapter, request, *args, **kwargs: harness.requests_send(request))

    async def connect_pubmed(stack):
        return FakePubMedSession(harness)

    assert _rebind_everywhere(mp, _ORIGINAL_CONNECT_PUBMED, connect_pubmed) >= 2
    _rebind_everywhere(mp, _REAL_DATETIME, _FrozenDatetime)

    def load_automated_config() -> dict:
        return {**_ORIGINAL_LOAD_AUTOMATED_CONFIG(), "evidence_cache_dir": str(cache_dir), "offline": offline}

    mp.setattr(pipeline_interface, "load_automated_config", load_automated_config)

    if guard_network:
        def blocked(what):
            def refuse(*args, **kwargs):
                harness.unexpected.append(f"network: {what} {args[1:2] if what.startswith('socket.') else args[:1]}")
                raise OSError(f"golden test: network access is disabled ({what})")
            return refuse

        mp.setattr(socket.socket, "connect", blocked("socket.connect"))
        mp.setattr(socket.socket, "connect_ex", blocked("socket.connect_ex"))
        mp.setattr(socket, "create_connection", blocked("create_connection"))
        mp.setattr(socket, "getaddrinfo", blocked("getaddrinfo"))


# ---------------------------------------------------------------------------
# Running and comparing
# ---------------------------------------------------------------------------

def run_classify(client: TestClient, case: dict) -> dict:
    submitted = client.post("/v1/classify_criteria", json={"vcf": case["vcf"], "extraction": case["extraction"]})
    assert submitted.status_code == 202, submitted.text
    job_id = submitted.json()["job_id"]
    job = client.get(f"/v1/classify_criteria/{job_id}").json()
    client.delete(f"/v1/classify_criteria/{job_id}")
    assert job["status"] == "succeeded", json.dumps(job.get("error"), indent=2)
    return job["va_spec"]


def run_target_criteria(client: TestClient) -> dict:
    response = client.post("/v1/get_evidence_line_by_target_criteria", json=TARGET_CRITERIA_REQUEST)
    assert response.status_code == 200, response.text
    body = response.json()
    assert body.get("status") == "succeeded", body
    return body


_ISO_TIMESTAMP = re.compile(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?(?:Z|[+-]\d{2}:?\d{2})?")
_DATE_KEYS = {"date", "retrieved_at", "retrievedAt", "completed_at", "created_at", "started_at",
              "generated_at", "evaluated_at", "finished_at"}
_UUID = re.compile(r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b")


def normalize(value, cache_dir: Path, key: str | None = None):
    """Mask what legitimately varies per run: timestamps, dates, ids, local paths."""
    if isinstance(value, dict):
        return {k: normalize(v, cache_dir, k) for k, v in value.items()}
    if isinstance(value, list):
        return [normalize(v, cache_dir) for v in value]
    if isinstance(value, str):
        if key in _DATE_KEYS:
            return "<DATE>"
        value = value.replace(str(cache_dir), "<EVIDENCE_CACHE>").replace(str(REPO_ROOT), "<REPO>")
        value = _ISO_TIMESTAMP.sub("<TIMESTAMP>", value)
        return _UUID.sub("<UUID>", value)
    return value


def _dump(document) -> str:
    return json.dumps(document, indent=2, sort_keys=True, ensure_ascii=False) + "\n"


def compare_with_golden(name: str, document, cache_dir: Path) -> None:
    path = GOLDEN_DIR / f"{name}.json"
    actual = _dump(normalize(document, cache_dir))
    # Every provider response the run needs is in the packed cache; a miss means the cache is
    # stale or a provider now asks for something new (refresh with --refresh-evidence-cache).
    assert "OFFLINE_CACHE_MISS" not in actual, f"{name}: the evidence cache misses a request"
    if UPDATE_GOLDEN:
        GOLDEN_DIR.mkdir(parents=True, exist_ok=True)
        path.write_text(actual, encoding="utf-8")
        return
    assert path.exists(), f"{path} is missing - run with UPDATE_GOLDEN=1 to create it"
    expected = path.read_text(encoding="utf-8")
    if actual != expected:
        diff = list(difflib.unified_diff(expected.splitlines(), actual.splitlines(),
                                         f"golden/{name}.json", "actual", lineterm="", n=4))
        shown = "\n".join(diff[:300])
        more = f"\n... {len(diff) - 300} more diff lines" if len(diff) > 300 else ""
        pytest.fail(f"{name}: output differs from tests/golden/{name}.json "
                    f"(UPDATE_GOLDEN=1 regenerates it if the change is intended)\n{shown}{more}",
                    pytrace=False)


def criterion_statuses(va_spec: dict) -> dict[str, str]:
    statuses = {}
    for line in va_spec.get("hasEvidenceLines") or []:
        for extension in line.get("extensions") or []:
            if extension.get("name") == "status":
                statuses[line["specifiedBy"]["methodType"]] = extension["value"]
    return statuses


def unpack_evidence_cache(destination: Path) -> Path:
    with tarfile.open(EVIDENCE_ARCHIVE, "r:xz") as archive:
        archive.extractall(destination, filter="data")
    return destination / "evidence-cache"


def pack_evidence_cache(source: Path) -> None:
    """Write `source` as a reproducible tar.xz: sorted names, no timestamps or owners."""
    def clean(info: tarfile.TarInfo) -> tarfile.TarInfo:
        info.mtime, info.uid, info.gid, info.uname, info.gname = 0, 0, 0, "", ""
        info.mode = 0o755 if info.isdir() else 0o644
        return info

    with tarfile.open(EVIDENCE_ARCHIVE, "w:xz", preset=9 | lzma.PRESET_EXTREME) as archive:
        archive.add(source, arcname="evidence-cache", recursive=False, filter=clean)
        for path in sorted(source.iterdir()):
            archive.add(path, arcname=f"evidence-cache/{path.name}", filter=clean)


@pytest.fixture(scope="session")
def evidence_cache(tmp_path_factory) -> Path:
    return unpack_evidence_cache(tmp_path_factory.mktemp("golden-evidence"))


@pytest.fixture
def harness(monkeypatch, evidence_cache):
    harness = GoldenHarness()
    install(monkeypatch, harness, cache_dir=evidence_cache, offline=True, guard_network=True)
    return harness


@pytest.mark.parametrize("name", sorted(CASES))
def test_classify_criteria_matches_golden(name, harness, evidence_cache):
    va_spec = run_classify(TestClient(api_main.app), CASES[name])

    assert harness.unexpected == [], "\n".join(harness.unexpected)
    provenance = next(e["value"] for e in va_spec["extensions"] if e["name"] == "llmProvenance")
    served = provenance["servedModels"]
    assert [m["model"] for m in served] == [FAKE_MODEL], served
    assert served[0]["calls"] == len(harness.llm_sites) > 0
    assert len(criterion_statuses(va_spec)) == 28

    compare_with_golden(name, va_spec, evidence_cache)


def test_target_criteria_matches_golden(harness, evidence_cache):
    body = run_target_criteria(TestClient(api_main.app))

    assert harness.unexpected == [], "\n".join(harness.unexpected)
    assert harness.llm_sites == ["clinical_extraction"]
    assert sorted(body["evidence_lines"]) == sorted(TARGET_CRITERIA_REQUEST["criteria"])

    compare_with_golden("target_criteria_mybpc3", body, evidence_cache)


# ---------------------------------------------------------------------------
# The same output under concurrency
# ---------------------------------------------------------------------------

# The only LLM calls LLM_MAX_CONCURRENCY=4 may add: the first-hit literature searches judge
# four papers at a time (acmg_pipeline.concurrency.judge_in_windows) and still take the first
# accepted paper in PMID order, so papers past the answer in its window are judged too.
WINDOW_EXTRA_CALLS = {
    # PP4 yield search over the ERepo citations 900001-900005: the answer is the second paper,
    # 900002; its window also judges 900003 and 900004 (900005 has no text).
    "mybpc3_c2905p1GA": {"pp4_yield": 2},
    # PP1 segregation search over 900011-900013: the answer is 900012; its window also
    # judges 900013. (The PP4 search finds a single paper, so it judges the same one.)
    "myh7_c1594TC": {"pp1_segregation": 1},
}


def _served_models(va_spec: dict) -> list[dict]:
    provenance = next(e["value"] for e in va_spec["extensions"] if e["name"] == "llmProvenance")
    return provenance["servedModels"]


@pytest.mark.parametrize("name", sorted(CASES))
def test_classify_criteria_at_concurrency_four_matches_golden(name, harness, evidence_cache,
                                                             monkeypatch):
    """Four LLM slots and four MCP requests per session: the same document as the golden one,
    and the same LLM calls apart from the documented first-hit windows."""
    client = TestClient(api_main.app)
    monkeypatch.delenv("LLM_MAX_CONCURRENCY", raising=False)
    monkeypatch.delenv("ACMG_MCP_CONCURRENCY", raising=False)
    run_classify(client, CASES[name])
    sequential = Counter(harness.llm_sites)

    harness.llm_sites.clear()
    monkeypatch.setenv("LLM_MAX_CONCURRENCY", "4")
    monkeypatch.setenv("ACMG_MCP_CONCURRENCY", "4")
    va_spec = run_classify(client, CASES[name])

    assert harness.unexpected == [], "\n".join(harness.unexpected)
    concurrent = Counter(harness.llm_sites)
    extra = Counter(WINDOW_EXTRA_CALLS[name])
    assert concurrent - sequential == extra
    assert sequential - concurrent == Counter()
    served = _served_models(va_spec)
    assert [m["model"] for m in served] == [FAKE_MODEL]
    assert served[0]["calls"] == sum(concurrent.values()) == sum(sequential.values()) + sum(extra.values())

    # Apart from that count, every byte is the golden one.
    served[0]["calls"] -= sum(extra.values())
    compare_with_golden(name, va_spec, evidence_cache)


def test_two_jobs_run_together_while_polls_are_answered(harness, evidence_cache, monkeypatch):
    """Both classify jobs run at once on the API's event loop and each gives its golden
    output (its own LLM call count included, so provenance does not leak between jobs), and
    GET polls are answered while they run - including while a provider sits in a blocking
    call, which holds on until a poll has been answered. That call now happens in a worker
    thread; were it on the event loop, no poll could start and finish while it was in progress.

    Deliberately no latency bound: worker threads doing CPU-bound work (parsing cached
    evidence) share the GIL with the loop, and the first LLM call in a process imports the SDK's
    lazily loaded modules on the loop, so a poll can take a few hundred ms (seconds, on the
    first job of a cold process on a slow filesystem)."""
    real_resolve = ProviderEvidenceResolver.resolve
    blocking = {"now": 0}
    blocking_lock = threading.Lock()
    poll_answered_during_block = threading.Event()

    def slow_resolve(self, *args, **kwargs):
        # A slow provider, blocking like the real urllib requests: it does not return until a
        # poll has been answered while it was blocked (or 5 s have passed, which fails the test).
        with blocking_lock:
            blocking["now"] += 1
        try:
            poll_answered_during_block.wait(timeout=5)
        finally:
            with blocking_lock:
                blocking["now"] -= 1
        return real_resolve(self, *args, **kwargs)

    monkeypatch.setattr(ProviderEvidenceResolver, "resolve", slow_resolve)
    monkeypatch.delenv("LLM_MAX_CONCURRENCY", raising=False)

    async def scenario():
        # What POST /v1/classify_criteria does, with the job started as a task of this loop:
        # an in-process ASGI client only returns a POST once its background task is done.
        jobs, tasks = {}, []
        for name in sorted(CASES):
            record = pipeline_interface.parse_request_vcf(CASES[name]["vcf"])
            extraction = ClinicalNoteExtraction.from_json(CASES[name]["extraction"])
            variant = api_main._variant_identity(record)
            job = create_job(variant=variant)
            jobs[name] = job.job_id
            tasks.append(asyncio.create_task(api_main._execute_classify_job(
                job.job_id, record, "", variant["gene"], variant["hgvsc"], variant["hgvsp"],
                extraction)))

        polls = []
        transport = httpx2.ASGITransport(app=api_main.app)
        async with httpx2.AsyncClient(transport=transport, base_url="http://golden.test") as client:
            while not all(task.done() for task in tasks):
                blocked_before = blocking["now"] > 0
                statuses = [(await client.get(f"/v1/classify_criteria/{job_id}")).json()["status"]
                            for job_id in jobs.values()]
                if blocked_before and blocking["now"] > 0:
                    poll_answered_during_block.set()
                polls.append(statuses)
                await asyncio.sleep(0.01)
            await asyncio.gather(*tasks)
            finals = {name: (await client.get(f"/v1/classify_criteria/{job_id}")).json()
                      for name, job_id in jobs.items()}
        for job_id in jobs.values():
            delete_job(job_id)
        return polls, finals

    polls, finals = asyncio.run(scenario())

    assert harness.unexpected == [], "\n".join(harness.unexpected)
    for name, job in finals.items():
        assert job["status"] == "succeeded", json.dumps(job.get("error"), indent=2)
        compare_with_golden(name, job["va_spec"], evidence_cache)
    assert ["running", "running"] in polls
    assert poll_answered_during_block.is_set(), "no poll was answered during a blocking call"


# ---------------------------------------------------------------------------
# Refreshing the evidence cache (network needed)
# ---------------------------------------------------------------------------

def refresh_evidence_cache() -> None:
    """Fetch the automated-criteria evidence for both cases from the public sources.

    Runs the same requests as the test, online, into an empty directory, so the directory ends
    up holding exactly the responses this test reads, then packs it into EVIDENCE_ARCHIVE.
    Only the provider HTTP cache is online: the LLM, PubMed, ERepo and `requests` stay faked.
    """
    with tempfile.TemporaryDirectory() as scratch:
        cache_dir = Path(scratch) / "evidence-cache"
        cache_dir.mkdir()
        with pytest.MonkeyPatch.context() as mp:
            harness = GoldenHarness()
            install(mp, harness, cache_dir=cache_dir, offline=False, guard_network=False)
            client = TestClient(api_main.app)
            for name in sorted(CASES):
                va_spec = run_classify(client, CASES[name])
                print(name, json.dumps(criterion_statuses(va_spec), sort_keys=True))
            run_target_criteria(client)
            if harness.unexpected:
                print("UNEXPECTED:", *harness.unexpected, sep="\n  ")
        files = list(cache_dir.iterdir())
        print(f"{len(files)} files, {sum(f.stat().st_size for f in files) / 1e6:.1f} MB fetched")
        FIXTURE_DIR.mkdir(parents=True, exist_ok=True)
        pack_evidence_cache(cache_dir)
    print(f"wrote {EVIDENCE_ARCHIVE} ({EVIDENCE_ARCHIVE.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refresh-evidence-cache", action="store_true")
    if parser.parse_args().refresh_evidence_cache:
        refresh_evidence_cache()
    else:
        parser.print_help()
