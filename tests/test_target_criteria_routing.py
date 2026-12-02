"""Which /v1/get_evidence_line_by_target_criteria requests are answered in the request handler.

Anything that searches PubMed or asks the LLM about a criterion must go through the job: the
literature criteria (PS3/BS3/PS4/BP5) and the PP1/BS4/PP4 engine. Everything else - the
automated, de-novo and stub criteria - is answered synchronously.
"""

import asyncio
from unittest.mock import AsyncMock, patch

import pytest

fastapi = pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402

from acmg_pipeline import clinical_extraction, pipeline_interface  # noqa: E402
from acmg_pipeline.constants import ALL_ACMG_CODES  # noqa: E402
from acmg_pipeline.pipeline_interface import needs_literature_workflow, parse_request_vcf  # noqa: E402
from api import main as api_main  # noqa: E402
from api.job_store import delete_job  # noqa: E402
from api.result_store import OUTPUT_DIR_ENV  # noqa: E402


VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "14\t23420189\tcase3-noise6\tC\tT\t80\tPASS\t"
    "ASSEMBLY=GRCh38;GENE=MYH7;TRANSCRIPT=NM_000257.4;HGVSC=c.3382G>A;HGVSP=p.(Ala1128Thr)\n"
)
ASYNC_CODES = {"PS3", "BS3", "PS4", "BP5", "PP1", "BS4", "PP4"}


@pytest.mark.parametrize("code", ALL_ACMG_CODES)
def test_only_pubmed_and_llm_criteria_need_the_job(code):
    assert needs_literature_workflow((code,)) is (code in ASYNC_CODES)


def test_one_pubmed_criterion_sends_the_whole_request_to_the_job():
    assert needs_literature_workflow(("PVS1", "PM2", "PP4"))
    assert not needs_literature_workflow(("PVS1", "PM2", "PS2", "PM6", "PM3"))


@pytest.fixture
def client(tmp_path, monkeypatch):
    monkeypatch.setenv(OUTPUT_DIR_ENV, str(tmp_path))
    return TestClient(api_main.app)


def post(client, criteria):
    sync = AsyncMock(return_value={code: {"id": f"evline:{code}"} for code in criteria})
    job = AsyncMock()
    with patch.object(api_main, "run_selected_criteria", new=sync), \
            patch.object(api_main, "_execute_target_criteria_job", new=job):
        response = client.post(
            "/v1/get_evidence_line_by_target_criteria",
            json={"vcf": VCF, "clinical_note": "", "criteria": list(criteria)},
        )
    return response, sync, job


@pytest.mark.parametrize("criteria", [("PP1",), ("BS4",), ("PP4",), ("PM2", "PP4"), ("PS3",)])
def test_pubmed_criteria_are_answered_by_a_job(client, criteria):
    response, sync, job = post(client, criteria)
    assert response.status_code == 202, response.text
    body = response.json()
    try:
        assert body["poll_url"] == f"/v1/get_evidence_line_by_target_criteria/{body['job_id']}"
        assert "evidence_lines" not in body
        sync.assert_not_awaited()
        job.assert_awaited_once()
    finally:
        delete_job(body["job_id"])


@pytest.mark.parametrize("criteria", [("BA1",), ("PVS1", "PS2", "PM2", "PM6"), ("PM3", "BP2")])
def test_other_criteria_are_answered_synchronously(client, criteria):
    response, sync, job = post(client, criteria)
    assert response.status_code == 200, response.text
    body = response.json()
    assert body["status"] == "succeeded"
    assert set(body["evidence_lines"]) == set(criteria)
    sync.assert_awaited_once()
    job.assert_not_awaited()


def test_the_synchronous_route_asks_the_llm_nothing_for_a_blank_note():
    record = parse_request_vcf(VCF)
    llm = AsyncMock(side_effect=AssertionError("the LLM was called"))
    evaluate = AsyncMock(return_value={"BA1": {}})
    with patch.object(clinical_extraction, "chat_text", new=llm), \
            patch.object(pipeline_interface, "evaluate_selected_criteria", new=evaluate):
        asyncio.run(pipeline_interface.run_selected_criteria(record, "  \n", ("BA1",)))
    llm.assert_not_awaited()
    evaluate.assert_awaited_once()
