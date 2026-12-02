"""
literature_demo.py
The hard-coded literature-judgment demo that used to be acmg_pipeline.pipeline's main(), and
the script-only helpers that go with it (moved out of the library unchanged):

  classify_variant_from_structured_input() - the older classification-only entry point
  parse_ground_truth() / score_direction()   - scoring a judgment against ground truth

Needs a live LLM (VLLM_BASE_URL/VLLM_API_KEY), PubMed MCP and ClinGen ERepo.
Run from the repository root:
    python -m scripts.literature_demo
Results go to logs/ps3bs3_run_YYYYmmdd_HHMMSS.log and va_spec_output/.
"""

import asyncio
import json
import sys
from contextlib import AsyncExitStack
from datetime import datetime
from pathlib import Path

from mcp import ClientSession

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from acmg_pipeline.api_input import ApiCaseInput  # noqa: E402
from acmg_pipeline.classification import (  # noqa: E402
    ALL_ACMG_CODES,
    IMPLEMENTED_CODES,
    ClassificationResult,
    classify,
    from_aggregated_judgment,
)
from acmg_pipeline.criteria import stubs  # noqa: E402
from acmg_pipeline.export import build_evidence_line  # noqa: E402
from acmg_pipeline.gate import ERepoClient  # noqa: E402
from acmg_pipeline.literature import (  # noqa: E402
    ENGINE_BY_CRITERION,
    judge_variant,
    judge_variant_from_structured_input,
)
from acmg_pipeline.pubmed import connect_pubmed  # noqa: E402
from acmg_pipeline.run_log import show  # noqa: E402

VA_SPEC_OUTPUT_DIR = Path("va_spec_output")


# ---------------------------------------------------------------------------
# Full 28-code classification from structured input
# ---------------------------------------------------------------------------
#
# Added 2026-09-16, per the user's decision that criteria this project
# This older classification-only entry point runs the five literature
# criteria. Use acmg_pipeline.pipeline.evaluate_variant_evidence_lines() for the integrated
# 28-code VA-Spec output (five literature, sixteen automated, seven stubs).
# classify() exactly the same way test_full_criteria_ground_truth.py
# already does for the ground-truth dataset.
#
# Execution order (cheapest-first, matching classification.classify()'s own
# BA1-short-circuit philosophy): stub lookups are instant, so in practice
# they're computed after the (comparatively expensive) literature judgment
# here - there's nothing today for a stub to short-circuit, since this
# project doesn't compute the Layer-1 values (gnomAD AF, ClinVar assertions,
# etc.) that would make e.g. a BA1 short-circuit meaningful. Once another
# team's real Layer-1/PP4 modules exist, swap their real CriterionEvidence
# in place of stubs.stub_evidence(code) below - registry.get_criterion_
# evidence() already supports exactly that swap without any other change
# here.

async def classify_variant_from_structured_input(
    case_input: ApiCaseInput,
    mcp: ClientSession,
    erepo_client: ERepoClient,
    vcep_name: str | None = None,
    full_text_cache: dict[str, tuple[str | None, str]] | None = None,
    llm_cache=None,
) -> ClassificationResult:
    literature_results = await judge_variant_from_structured_input(
        case_input, mcp, erepo_client, vcep_name=vcep_name,
        full_text_cache=full_text_cache, llm_cache=llm_cache,
    )

    evidence = [
        from_aggregated_judgment(aggregated, code)
        for code, aggregated in literature_results.items()
    ]
    evaluated_codes = set(literature_results)
    for code in ALL_ACMG_CODES:
        if code in evaluated_codes:
            continue
        if code in IMPLEMENTED_CODES:
            # Implemented by this project, but not evaluated for this
            # particular variant (e.g. ERepo had zero PMIDs at all, so
            # judge_variant_from_structured_input() returned {} - see its
            # own docstring). Distinct from "not our team's job" (the stub
            # branch below): this is "should have been run, wasn't", so
            # classify()'s not_evaluated_codes correctly flags it rather
            # than silently treating it as a stub.
            continue
        evidence.append(stubs.stub_evidence(code))

    result = classify(evidence)
    show(f"\n{'='*70}\n[Classification]\n{'='*70}")
    show(f"category = {result.category.value} (score={result.score}"
         f"{', BA1 override' if result.ba1_override else ''})")
    show(f"  met: {', '.join(f'{e.code}({e.strength.value})' for e in result.met) or '(none)'}")
    show(f"  not_met: {', '.join(e.code for e in result.not_met) or '(none)'}")
    if result.not_evaluated_codes:
        show(f"  not_evaluated (implemented but not run for this variant): "
             f"{', '.join(c for c in result.not_evaluated_codes if c in IMPLEMENTED_CODES) or '(none)'}")
    return result


def parse_ground_truth(ground_truth: str) -> tuple[str, bool]:
    """Parses a 'PS3-Moderate = met' style string into (code, is_met)."""
    code, status = (s.strip() for s in ground_truth.split("="))
    return code, status == "met"


def score_direction(direction, criterion: str, gt_is_met: bool) -> str:
    """
    Buckets one variant's outcome as 'match' / 'mismatch' / 'reserved',
    following the same 3-way scheme used for the manual CGBench pilot in
    the design doc (section 7): a not_clear direction is always 'reserved'
    (the pipeline declined to commit, which is the safe failure mode, not
    a scored error). Otherwise, 'match' iff the committed direction
    matching `criterion` agrees with whether ground truth says the
    criterion was met.

    Checks `direction.value == "not_clear"` rather than comparing against a
    specific Enum's NOT_CLEAR member, so this works for any of the three
    engines' direction Enums (OverallDirection / CaseControlDirection /
    SegregationDirection) - same convention as acmg_pipeline/export.py.
    """
    if direction.value == "not_clear":
        return "reserved"
    implied_met = (direction.value == criterion)
    return "match" if implied_met == gt_is_met else "mismatch"


async def main():
    VA_SPEC_OUTPUT_DIR.mkdir(exist_ok=True)
    # One timestamp for the whole run, prefixed onto every output filename so
    # files from different runs sort together and never silently clobber an
    # earlier run's output for the same variant.
    run_ts = datetime.now().strftime("%Y%m%d%H%M%S")
    async with AsyncExitStack() as stack:
        mcp = await connect_pubmed(stack)
        show(f"[MCP] Connected to PubMed")

        erepo_client = ERepoClient()

        # Test cases reproducing, with a real LLM (gemma-4), the "genuinely
        # blind" verification done manually by Claude earlier in the design
        # conversation (3 cases), so the results can be compared directly.
        #
        # "pmids" is no longer hard-coded here: it is looked up live from
        # ClinGen ERepo (ERepoLookupResult.evidence_pmids) for each variant
        # just before judge_variant() runs, in the loop below. This can
        # return more (or fewer/different) PMIDs than the single
        # PS3/BS3-evidence-code-row citation used previously, since
        # evidenceLinks is the full citation list for the variant's overall
        # classification, not filtered to one criterion.
        test_cases = [
            dict(
                gene="MYH7", hgvsc="c.1594T>C", hgvsp="p.Ser532Pro",
                equivalents=["S532P", "p.(Ser532Pro)"],
                vcep_name="Cardiomyopathy VCEP", criterion="PS3",
                ground_truth="PS3 = met",
            ),
            dict(
                gene="PTEN", hgvsc="c.112C>T", hgvsp="p.Pro38Ser",
                equivalents=["P38S", "p.(Pro38Ser)"],
                vcep_name="PTEN VCEP", criterion="PS3",
                # Corrected 2026-09-15: originally "PS3-Moderate = not_met",
                # carried over from pre-ERepo-integration design-doc work and
                # never cross-checked against live ERepo. A user-prompted
                # audit of all main() ground_truth values against live
                # ERepoClient found this (and 3 other cases below) to be the
                # same CGBench met_status labeling bug documented in design
                # doc sections 8-9, recurring here independently of the
                # audited 36-case list. Live ERepo: PS3_Moderate = met.
                ground_truth="PS3_Moderate = met",
            ),
            dict(
                gene="TP53", hgvsc="c.875A>G", hgvsp="p.Lys292Arg",
                equivalents=["K292R", "p.(Lys292Arg)"],
                vcep_name="TP53 VCEP", criterion="BS3",
                ground_truth="BS3 = met",
            ),
            # Added 2026-09-15: 4 fresh variants from the previously-untouched
            # CGBench pool (clingen_vci_pubmed_var_na_filtered.csv), selected
            # to expand the sample size beyond the original 3 (see design doc
            # section 14, "next step"). Chosen from candidates confirmed to
            # have PMC full text.
            dict(
                gene="PTEN", hgvsc="c.170T>G", hgvsp="p.Leu57Trp",
                equivalents=["L57W", "p.(Leu57Trp)"],
                vcep_name="PTEN VCEP", criterion="PS3",
                # Corrected 2026-09-15: live ERepo has no bare "PS3" key for
                # this variant, only "PS3_Moderate" (met) - the strength
                # suffix was simply missing before, not a met/not_met error.
                ground_truth="PS3_Moderate = met",
            ),
            dict(
                gene="PTEN", hgvsc="c.278A>G", hgvsp="p.His93Arg",
                equivalents=["H93R", "p.(His93Arg)"],
                vcep_name="PTEN VCEP", criterion="PS3",
                # Corrected 2026-09-15 (see PTEN c.112C>T above for context):
                # live ERepo: PS3_Supporting = met, not not_met. This was the
                # sole "mismatch" reported in the earlier 19-case LLM run -
                # the LLM's PS3 call was actually correct; the recorded
                # ground truth was the error.
                ground_truth="PS3_Supporting = met",
            ),
            dict(
                gene="MTOR", hgvsc="c.4447T>C", hgvsp="p.Cys1483Arg",
                equivalents=["C1483R", "p.(Cys1483Arg)"],
                vcep_name="Brain Malformations VCEP", criterion="PS3",
                # Corrected 2026-09-15: live ERepo: PS3_Supporting = met.
                ground_truth="PS3_Supporting = met",
            ),
            dict(
                gene="MYOC", hgvsc="c.1187_1188insCCCAGA", hgvsp="N/A",
                equivalents=["c.1187_1188insCCCAGA"],
                vcep_name="Glaucoma VCEP", criterion="PS3",
                # Corrected 2026-09-15: live ERepo: PS3_Moderate = met.
                ground_truth="PS3_Moderate = met",
            ),
            # Added 2026-09-15 (2nd expansion): 12 more variants, mined from
            # the same CGBench pool (clingen_vci_pubmed_fulltext_dedup_pmid_
            # CORRECTED.csv) for PS3/BS3 rows with a clear single-criterion
            # met status, across genes/VCEPs not already covered above. Each
            # one was checked against the now-working live ERepoClient before
            # being added here (found_in_erepo=True with non-empty
            # evidence_pmids for all 12).
            dict(
                gene="BRCA1", hgvsc="c.191G>A", hgvsp="p.Cys64Tyr",
                equivalents=["C64Y", "p.(Cys64Tyr)"],
                vcep_name="ENIGMA BRCA1 and BRCA2 VCEP", criterion="PS3",
                ground_truth="PS3 = met",
            ),
            dict(
                gene="BRCA2", hgvsc="c.831T>G", hgvsp="p.Asn277Lys",
                equivalents=["N277K", "p.(Asn277Lys)"],
                vcep_name="ENIGMA BRCA1 and BRCA2 VCEP", criterion="BS3",
                ground_truth="BS3 = met",
            ),
            dict(
                gene="CDH1", hgvsc="c.1057G>A", hgvsp="p.Glu353Lys",
                equivalents=["E353K", "p.(Glu353Lys)"],
                vcep_name="CDH1 VCEP", criterion="PS3",
                ground_truth="PS3 = met",
            ),
            dict(
                gene="CDH1", hgvsc="c.387+5G>A", hgvsp="N/A",
                equivalents=["c.387+5G>A"],
                vcep_name="CDH1 VCEP", criterion="BS3",
                ground_truth="BS3 = met",
            ),
            dict(
                gene="DYSF", hgvsc="c.1717C>T", hgvsp="p.Arg573Trp",
                equivalents=["R573W", "p.(Arg573Trp)"],
                vcep_name="Limb Girdle Muscular Dystrophy VCEP", criterion="PS3",
                ground_truth="PS3-Moderate = met",
            ),
            dict(
                gene="GUCY2D", hgvsc="c.1762C>T", hgvsp="p.Arg588Trp",
                equivalents=["R588W", "p.(Arg588Trp)"],
                vcep_name="Leber Congenital Amaurosis/early onset Retinal Dystrophy VCEP",
                criterion="PS3",
                ground_truth="PS3-Supporting = met",
            ),
            dict(
                gene="LDLR", hgvsc="c.2575G>A", hgvsp="p.Val859Met",
                equivalents=["V859M", "p.(Val859Met)"],
                vcep_name="Familial Hypercholesterolemia VCEP", criterion="BS3",
                ground_truth="BS3 = met",
            ),
            dict(
                gene="MSH2", hgvsc="c.1012G>A", hgvsp="p.Gly338Arg",
                equivalents=["G338R", "p.(Gly338Arg)"],
                vcep_name="InSiGHT Hereditary Colorectal Cancer/Polyposis VCEP",
                criterion="PS3",
                ground_truth="PS3 = met",
            ),
            dict(
                gene="PTPN11", hgvsc="c.184T>G", hgvsp="p.Tyr62Asp",
                equivalents=["Y62D", "p.(Tyr62Asp)"],
                vcep_name="RASopathy VCEP", criterion="PS3",
                ground_truth="PS3 = met",
            ),
            dict(
                gene="RIT1", hgvsc="c.268A>G", hgvsp="p.Met90Val",
                equivalents=["M90V", "p.(Met90Val)"],
                vcep_name="RASopathy VCEP", criterion="PS3",
                ground_truth="PS3-Supporting = met",
            ),
            dict(
                gene="SCN2A", hgvsc="c.5317G>A", hgvsp="p.Ala1773Thr",
                equivalents=["A1773T", "p.(Ala1773Thr)"],
                vcep_name="Epilepsy Sodium Channel VCEP", criterion="PS3",
                ground_truth="PS3 = met",
            ),
            dict(
                gene="VHL", hgvsc="c.273C>A", hgvsp="p.Phe91Leu",
                equivalents=["F91L", "p.(Phe91Leu)"],
                vcep_name="VHL VCEP", criterion="PS3",
                ground_truth="PS3-Supporting = met",
            ),
            # Added 2026-09-15 (3rd expansion): PS4 (case-control) and PP1/BS4
            # (family segregation) - the two other literature-backed criteria
            # in scope per the user's decision (see doc/BH26_participant_
            # briefing_v3_en.md line 66 for the full "manual" Layer-3 list;
            # PS2/PM3/PM6/BS2/BP2/BP5 depend on the patient's own clinical/
            # genetic-testing records rather than papers, so stay out of
            # scope for this LLM pipeline). Each variant/criterion pair below
            # was checked against the live ERepoClient before being added
            # (found_in_erepo=True, non-empty evidence_pmids, and the named
            # evidence code present in evidence_code_status).
            dict(
                gene="RUNX1", hgvsc="c.601C>T", hgvsp="p.Arg201Ter",
                equivalents=["R201*", "p.(Arg201Ter)"],
                vcep_name="Myeloid Malignancy VCEP", criterion="PS4",
                ground_truth="PS4 = met",
            ),
            dict(
                gene="GJB2", hgvsc="c.109G>A", hgvsp="p.Val37Ile",
                equivalents=["V37I", "p.(Val37Ile)"],
                vcep_name="Hearing Loss VCEP", criterion="PS4",
                ground_truth="PS4 = met",
            ),
            dict(
                gene="RUNX1", hgvsc="c.601C>T", hgvsp="p.Arg201Ter",
                equivalents=["R201*", "p.(Arg201Ter)"],
                vcep_name="Myeloid Malignancy VCEP", criterion="PP1",
                ground_truth="PP1_Strong = met",
            ),
            dict(
                gene="USH2A", hgvsc="c.8559-2A>G", hgvsp="N/A",
                equivalents=["c.8559-2A>G"],
                vcep_name="Hearing Loss VCEP", criterion="PP1",
                ground_truth="PP1_Strong = met",
            ),
            dict(
                gene="RUNX1", hgvsc="c.601C>T", hgvsp="p.Arg201Ter",
                equivalents=["R201*", "p.(Arg201Ter)"],
                vcep_name="Myeloid Malignancy VCEP", criterion="BS4",
                ground_truth="BS4 = not_met",
            ),
            dict(
                gene="GJB2", hgvsc="c.109G>A", hgvsp="p.Val37Ile",
                equivalents=["V37I", "p.(Val37Ile)"],
                vcep_name="Hearing Loss VCEP", criterion="BS4",
                ground_truth="BS4 = not_met",
            ),
        ]

        tally = {"match": 0, "mismatch": 0, "reserved": 0}
        mismatches = []
        # Accumulates this run's real CriterionEvidence per variant (gene,
        # hgvsc), keyed by which of the 5 implemented codes were actually
        # evaluated for it - test_cases above often covers only one or two
        # of the 5 per variant (e.g. MYH7 c.1594T>C is only ever run for
        # PS3 here), not all 5, so this can't reuse registry.
        # get_criterion_evidence()'s all-28-codes contract (it requires real
        # evidence for every implemented code, by design - see registry.py).
        # Instead the final classification pass below combines whatever was
        # actually run with the 23 stub codes directly, and lets classify()
        # itself report the implemented-but-not-run-here codes as
        # not_evaluated_codes - an honest reflection of this demo's partial
        # coverage, not a claim that this project doesn't implement them.
        variant_evidence: dict[tuple[str, str], dict[str, object]] = {}

        for case in test_cases:
            gene, hgvsc = case["gene"], case["hgvsc"]
            engine = ENGINE_BY_CRITERION[case["criterion"]]
            erepo_result = erepo_client.lookup(gene, hgvsc)
            pmids = erepo_result.evidence_pmids
            show(f"\n[ERepo] {gene} {hgvsc}: found_in_erepo={erepo_result.found_in_erepo}, "
                 f"evidence_pmids={pmids}")
            if not pmids:
                show("  -> No evidence PMIDs from ERepo; skipping this variant")
                continue

            aggregated = await judge_variant(engine, mcp, pmids=pmids, **case)
            direction = aggregated.aggregated_direction

            criterion_evidence = from_aggregated_judgment(aggregated, case["criterion"])
            variant_evidence.setdefault((gene, hgvsc), {})[case["criterion"]] = criterion_evidence

            evidence_line = build_evidence_line(
                aggregated, gene=gene, hgvsc=hgvsc,
                criterion=case["criterion"], vcep_name=case.get("vcep_name"),
            )
            out_path = VA_SPEC_OUTPUT_DIR / f"{run_ts}_{evidence_line['id'].replace('evline:', '')}.json"
            with out_path.open("w", encoding="utf-8") as f:
                json.dump(evidence_line, f, ensure_ascii=False, indent=2)
            show(f"[VA-Spec] Wrote EvidenceLine -> {out_path}")

            ground_truth = case.get("ground_truth")
            if ground_truth is not None:
                _, gt_is_met = parse_ground_truth(ground_truth)
                bucket = score_direction(direction, case["criterion"], gt_is_met)
                tally[bucket] += 1
                if bucket == "mismatch":
                    mismatches.append(
                        f"{gene} {hgvsc} ({case['criterion']}): "
                        f"ground_truth={ground_truth}, LLM direction={direction.value}"
                    )

        show(f"\n{'='*70}\n[Final tally over {sum(tally.values())} scored variant(s)]\n{'='*70}")
        show(f"match={tally['match']}  mismatch={tally['mismatch']}  reserved(not_clear)={tally['reserved']}")
        committed = tally["match"] + tally["mismatch"]
        if committed:
            show(f"Accuracy among committed judgments: {tally['match']}/{committed} = "
                 f"{tally['match'] / committed:.1%}")
        else:
            show("No committed judgments to score (every case resolved to not_clear).")
        if mismatches:
            show("\nMismatches:")
            for m in mismatches:
                show(f"  - {m}")

        # Final ACMG/AMP classification per variant (classification.classify(),
        # see acmg_pipeline/classification.py). Combines whichever of the 5
        # implemented codes were actually run above for that variant with
        # NOT_EVALUATED placeholders for the 23 codes this project doesn't
        # implement (acmg_pipeline/criteria/stubs.py) - this is a pipeline
        # demo, not a real curation, so the category shown here is only as
        # complete as the evidence gathered above.
        show(f"\n{'='*70}\n[Final ACMG/AMP classification per variant]\n{'='*70}")
        stub_evidence = stubs.all_stub_evidence()
        for (v_gene, v_hgvsc), real_by_code in variant_evidence.items():
            full_evidence = list(real_by_code.values()) + stub_evidence
            result = classify(full_evidence)
            show(f"\n{v_gene} {v_hgvsc}:")
            met_str = ", ".join(f"{e.code}({e.strength.value})" for e in result.met) or "(none)"
            not_met_str = ", ".join(e.code for e in result.not_met) or "(none)"
            show(f"  category = {result.category.value}  (score={result.score}"
                 f"{', BA1 override' if result.ba1_override else ''})")
            show(f"  met: {met_str}")
            show(f"  not_met: {not_met_str}")
            implemented_not_run = [c for c in result.not_evaluated_codes if c not in stubs.STUB_CODES]
            if implemented_not_run:
                show(f"  not run in this demo (implemented, but no test case above covered it): {', '.join(implemented_not_run)}")


if __name__ == "__main__":
    asyncio.run(main())
