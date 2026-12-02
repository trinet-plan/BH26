"""
main.py
doc/docker_api_deployment_plan_v1_ja.md の実装(2章エンドポイント設計、
7章エラーハンドリング)。ジョブ管理(job_store.py)とva_spec変換
(acmg_pipeline/va_spec_statement.py)のみを担い、判定ロジック自体は
acmg_pipeline/pipeline_interface.py の run_pipeline() に委譲する。

起動: uvicorn api.main:app --reload (9章のcurl手順を参照)
"""

from __future__ import annotations

import os
import uuid
from contextlib import AsyncExitStack
from functools import cache

from fastapi import BackgroundTasks, FastAPI, HTTPException, Response
from pydantic import BaseModel

from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.constants import ALL_ACMG_CODES
from acmg_pipeline.fulltext_cache import DiskBackedFullTextCache
from acmg_pipeline.gate import ERepoClient
from acmg_pipeline.llm_client import llm_provenance, recording_served_models
from acmg_pipeline.pubmed import connect_pubmed
from acmg_pipeline.pipeline_interface import (
    needs_literature_workflow,
    parse_request_vcf,
    run_pipeline,
    run_selected_criteria,
)
from acmg_pipeline.va_spec_statement import build_variant_statement
from api.job_store import Job, create_job, delete_job, get_job, mark_failed, mark_running, mark_succeeded
from api.result_store import save as save_result

app = FastAPI(title="ACMG判定API")


@cache
def full_text_cache() -> DiskBackedFullTextCache | None:
    """The paper full-text cache shared by every job, or None when FULLTEXT_CACHE_DIR is unset.

    Only full texts are cached, not LLM answers: a paper's text never changes, so this only
    saves PubMed MCP round trips and never changes a result. Failed fetches are not stored, so
    a passing PubMed problem is retried on the next run.
    """
    directory = os.environ.get("FULLTEXT_CACHE_DIR")
    return DiskBackedFullTextCache(directory, keep_failures=False) if directory else None


class ClassifyCriteriaRequest(BaseModel):
    vcf: str
    clinical_note: str = ""
    # Structured case data in ClinicalNoteExtraction's JSON shape. When given, the pipeline
    # uses it instead of extracting one from clinical_note with the LLM (ExpertBoard sends
    # structured input only, spec I3).
    extraction: dict | None = None


class EvidenceLineByTargetCriteriaRequest(BaseModel):
    vcf: str
    clinical_note: str = ""
    criteria: list[str]


def describe_failure(exc: BaseException) -> dict:
    """The job's error, with the cause dug out of any TaskGroup that wrapped it.

    run_pipeline() runs its providers inside an anyio task group, so a plain ValueError from
    one of them reaches this handler as "ExceptionGroup: unhandled errors in a TaskGroup
    (1 sub-exception)" - a message that says only that something failed. The curator reading
    the saved result gets the actual reason instead, with the chain kept when there is more
    than one.
    """
    causes = []
    pending = [exc]
    while pending:
        current = pending.pop(0)
        nested = getattr(current, "exceptions", None)
        if nested:
            pending.extend(nested)
            continue
        causes.append({"type": type(current).__name__, "message": str(current)})
    error = dict(causes[0])  # A group cannot be empty, so there is always at least one.
    if len(causes) > 1:
        error["also_failed"] = causes[1:]
    if type(exc).__name__ != error["type"]:
        error["raised_as"] = type(exc).__name__
    return error


def _variant_identity(record) -> dict:
    """The gene/hgvsc/hgvsp a job and its saved result are labelled with."""
    return {"gene": record.info.get("GENE", ""), "hgvsc": record.info.get("HGVSC", ""),
            "hgvsp": record.info.get("HGVSP", "")}


async def _run_job(job_id: str, *, endpoint: str, variant: dict, criteria, evaluate) -> None:
    """Run one background job and record how it ended, in the job store and as a saved result.

    `evaluate(served)` returns the job's payload; `served` is the dict recording_served_models()
    fills, so a payload can carry its own LLM provenance. Whatever escapes it marks the job
    failed with the LLM provenance up to that point, so no job is left at "running". Anything
    that is not an Exception (a cancellation, KeyboardInterrupt, or a group holding one) is
    re-raised once recorded, so it still stops what it was meant to stop.
    """
    mark_running(job_id)
    with recording_served_models() as served:
        try:
            payload = await evaluate(served)
        except BaseException as e:
            error = describe_failure(e) | {"llm": llm_provenance(served)}
            mark_failed(job_id, error)
            save_result(endpoint=endpoint, variant=variant, criteria=criteria, payload=error,
                        status="failed", identifier=job_id)
            if not isinstance(e, Exception):
                raise
            return
    mark_succeeded(job_id, payload)
    save_result(endpoint=endpoint, variant=variant, criteria=criteria, payload=payload,
                status="succeeded", identifier=job_id)


async def _execute_classify_job(job_id: str, record, clinical_note: str, gene: str, hgvsc: str, hgvsp: str,
                                extraction: ClinicalNoteExtraction | None = None) -> None:
    async def evaluate(served):
        async with AsyncExitStack() as stack:
            mcp = await connect_pubmed(stack)
            output = await run_pipeline(
                record, clinical_note,
                mcp=mcp, erepo_client=ERepoClient(), extraction=extraction,
                full_text_cache=full_text_cache(),
            )
        return build_variant_statement(output, gene=gene, hgvsc=hgvsc, hgvsp=hgvsp,
                                       llm=llm_provenance(served))

    await _run_job(job_id, endpoint="classify_criteria",
                   variant={"gene": gene, "hgvsc": hgvsc, "hgvsp": hgvsp}, criteria=None,
                   evaluate=evaluate)


@app.post("/v1/classify_criteria", status_code=202)
def submit_classify_criteria(request: ClassifyCriteriaRequest, background_tasks: BackgroundTasks) -> dict:
    """全28基準を評価し、ACMG分類(P/LP/VUS/LB/B)まで出す。常に非同期(job_id + polling)。"""
    try:
        record = parse_request_vcf(request.vcf)
        extraction = (
            ClinicalNoteExtraction.from_json(request.extraction) if request.extraction is not None else None
        )
    except (ValueError, KeyError, TypeError) as e:
        raise HTTPException(status_code=400, detail=str(e))

    variant = _variant_identity(record)
    job = create_job(variant=variant)
    background_tasks.add_task(
        _execute_classify_job, job.job_id, record, request.clinical_note,
        variant["gene"], variant["hgvsc"], variant["hgvsp"], extraction,
    )
    return {"job_id": job.job_id, "status": job.status, "poll_url": f"/v1/classify_criteria/{job.job_id}"}


@app.get("/v1/classify_criteria/{job_id}")
def get_classify_criteria(job_id: str) -> Job:
    job = get_job(job_id)
    if job is None:
        raise HTTPException(status_code=404, detail="job not found")
    return job


@app.delete("/v1/classify_criteria/{job_id}", status_code=204)
def delete_classify_criteria(job_id: str) -> None:
    if not delete_job(job_id):
        raise HTTPException(status_code=404, detail="job not found")


def _canonicalize_criteria(criteria: list[str]) -> tuple[str, ...]:
    if not criteria:
        raise HTTPException(status_code=400, detail="criteria must not be empty")
    unknown = sorted(set(criteria) - set(ALL_ACMG_CODES))
    if unknown:
        raise HTTPException(status_code=400, detail=f"Unrecognized ACMG code(s): {unknown}")
    requested = set(criteria)
    return tuple(code for code in ALL_ACMG_CODES if code in requested)


async def _execute_target_criteria_job(job_id: str, record, clinical_note: str,
                                       criteria: tuple[str, ...], variant: dict) -> None:
    # The payload is {code: EvidenceLine} with no place for provenance, so here the LLM
    # provenance is recorded only when the job fails.
    async def evaluate(served):
        async with AsyncExitStack() as stack:
            mcp = await connect_pubmed(stack)
            return await run_selected_criteria(
                record, clinical_note, criteria,
                mcp=mcp, erepo_client=ERepoClient(),
                full_text_cache=full_text_cache(),
            )

    await _run_job(job_id, endpoint="get_evidence_line_by_target_criteria", variant=variant,
                   criteria=criteria, evaluate=evaluate)


@app.post("/v1/get_evidence_line_by_target_criteria")
async def submit_evidence_line_by_target_criteria(
    request: EvidenceLineByTargetCriteriaRequest, background_tasks: BackgroundTasks, response: Response
) -> dict:
    """指定した基準だけを評価し、VA-Spec EvidenceLineを返す(分類は行わない)。

    自動判定基準/未実装基準のみなら同期で200即返し、PubMed/LLMを使う基準
    (文献基準PS3/BS3/PS4/BP5、PP1/BS4/PP4)を1つでも含む場合は非同期
    (202 + job_id + polling)になる。同期でも、clinical_noteが空でなければ
    その抽出にLLMを1回使う(空ならLLMは呼ばない)。
    """
    try:
        record = parse_request_vcf(request.vcf)
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))

    criteria = _canonicalize_criteria(request.criteria)
    variant = _variant_identity(record)

    if not needs_literature_workflow(criteria):
        evidence_lines = await run_selected_criteria(record, request.clinical_note, criteria)
        # No job is created for a synchronous answer, so without this the result
        # exists only in the response body.
        save_result(
            endpoint="get_evidence_line_by_target_criteria", variant=variant,
            criteria=criteria, payload=evidence_lines, status="succeeded",
            identifier=uuid.uuid4().hex,
        )
        return {"status": "succeeded", "criteria": list(criteria), "evidence_lines": evidence_lines}

    job = create_job(variant=variant | {"criteria": list(criteria)})
    background_tasks.add_task(_execute_target_criteria_job, job.job_id, record,
                              request.clinical_note, criteria, job.variant)
    response.status_code = 202
    return {
        "job_id": job.job_id,
        "status": job.status,
        "poll_url": f"/v1/get_evidence_line_by_target_criteria/{job.job_id}",
    }


@app.get("/v1/get_evidence_line_by_target_criteria/{job_id}")
def get_evidence_line_by_target_criteria(job_id: str) -> Job:
    job = get_job(job_id)
    if job is None:
        raise HTTPException(status_code=404, detail="job not found")
    return job


@app.delete("/v1/get_evidence_line_by_target_criteria/{job_id}", status_code=204)
def delete_evidence_line_by_target_criteria(job_id: str) -> None:
    if not delete_job(job_id):
        raise HTTPException(status_code=404, detail="job not found")


@app.get("/health")
def health() -> dict:
    return {"status": "ok"}
