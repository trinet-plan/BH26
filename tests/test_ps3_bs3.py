import unittest

from acmg_pipeline.common import MatchStatus, VariantMatchingResult
from acmg_pipeline.criteria import ps3_bs3


def _judgment(rationale, directions):
    experiments = [
        ps3_bs3.ExperimentExtraction(
            assay_type=f"assay_{i}", experimental_system="cells", readout="readout",
            comparator="wild type", result_direction=d, key_findings=["a measured value of 1.0"],
        )
        for i, d in enumerate(directions)
    ]
    return ps3_bs3.PS3BS3Judgment(
        variant_matching=VariantMatchingResult(match_status=MatchStatus.MATCHED),
        experiments=experiments,
        overall_evidence=ps3_bs3.OverallEvidence(
            direction=ps3_bs3.OverallDirection.PS3, rationale=rationale,
        ),
    )


class ConflictReasoningTests(unittest.TestCase):
    """detect_experiment_conflict() still detects a paper whose extracted experiments
    disagree on direction, but finalize() no longer blanket-forces not_clear - see
    ps3_bs3._conflict_reasoned_in_rationale()'s own docstring for why the original
    "always force not_clear" behavior was itself suppressing a real MET (PTEN
    c.112C>T, ground truth PS3=MET, moderate)."""

    PTEN_C112CT_RATIONALE = (
        "Although VAMP-seq showed p.Pro38Ser has WT-like/enhanced protein "
        "abundance (not a loss-of-stability mechanism), a direct functional "
        "assay demonstrated that this variant drives increased Akt "
        "phosphorylation in the presence of endogenous wild-type PTEN, "
        "consistent with a dominant-negative pathogenic mechanism, and it "
        "is significantly enriched in melanoma. This functional (Akt "
        "phosphorylation) evidence, which most directly assays PTEN "
        "pathway activity, supports a damaging effect (PS3), even though "
        "the abundance assay alone would suggest a benign/normal result."
    )

    def test_detect_experiment_conflict_still_fires_on_mixed_directions(self):
        judgment = _judgment(
            self.PTEN_C112CT_RATIONALE,
            [ps3_bs3.ResultDirection.FUNCTIONALLY_NORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        self.assertTrue(ps3_bs3.detect_experiment_conflict(judgment))

    def test_a_reasoned_rationale_keeps_the_direction_not_forced_to_not_clear(self):
        judgment = _judgment(
            self.PTEN_C112CT_RATIONALE,
            [ps3_bs3.ResultDirection.FUNCTIONALLY_NORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        result = ps3_bs3.finalize(judgment, "PTEN", None, "PS3", pmid="29785012")
        self.assertEqual(result.effective_direction, ps3_bs3.OverallDirection.PS3)
        self.assertTrue(any(h.severity == "caution" for h in result.curator_hints))

    def test_an_unreasoned_rationale_still_forces_not_clear(self):
        """The original failure mode this whole check exists for: the LLM picks one
        direction and never even mentions the conflicting experiment."""
        judgment = _judgment(
            "The Akt phosphorylation assay showed a clear damaging effect, "
            "supporting PS3.",
            [ps3_bs3.ResultDirection.FUNCTIONALLY_NORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        result = ps3_bs3.finalize(judgment, "PTEN", None, "PS3", pmid="29785012")
        self.assertEqual(result.effective_direction, ps3_bs3.OverallDirection.NOT_CLEAR)
        self.assertTrue(any(h.severity == "warning" for h in result.curator_hints))

    def test_no_conflict_at_all_is_unaffected(self):
        judgment = _judgment(
            "Both assays showed a clear damaging effect.",
            [ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL, ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL],
        )
        self.assertFalse(ps3_bs3.detect_experiment_conflict(judgment))
        result = ps3_bs3.finalize(judgment, "PTEN", None, "PS3", pmid="1")
        self.assertEqual(result.effective_direction, ps3_bs3.OverallDirection.PS3)


_BS3_ANSWER = {
    "variant_matching": {"match_status": "matched", "match_type": "hgvsc", "confidence": "high",
                         "notes": ""},
    "experiments": [{
        "assay_type": "ATPase assay", "experimental_system": "purified protein",
        "readout": "ATPase rate", "comparator": "wild-type protein",
        "result_direction": "functionally_normal",
        "key_findings": ["ATPase rate 98% of wild type (n=4, p=0.71)"],
    }],
    "multiple_assay_types_in_paper": False,
    "single_study_only": True,
    "overall_evidence": {"direction": "BS3", "strength_hint": "not_clear",
                         "rationale": "Activity is comparable to wild type."},
}


def test_ps3_and_bs3_make_one_llm_call_per_paper():
    """PS3 and BS3 share one prompt: each paper is read once and finalized per criterion."""
    import asyncio
    from unittest.mock import AsyncMock, patch

    from acmg_pipeline import pipeline
    from acmg_pipeline.clinical_note import ClinicalNoteExtraction
    from acmg_pipeline.vcf_record import VariantRecord

    texts = {"1": "paper one", "2": "paper two", "3": None, "4": "paper four"}

    async def fetch(mcp, pmid, cache=None):
        return texts[pmid], f"note for {pmid}"

    prompts = []

    def llm(prompt, cache=None):
        prompts.append(prompt)
        if "paper four" in prompt:
            return {"not": "the schema"}, {"elapsed_sec": 0.0, "prompt_tokens": 1,
                                           "completion_tokens": 1}
        return _BS3_ANSWER, {"elapsed_sec": 0.0, "prompt_tokens": 1, "completion_tokens": 1}

    variant = VariantRecord(chrom="14", pos=1, id=".", ref="G", alt="A", qual=".", filter="PASS",
                            info={"GENE": "MYH7", "HGVSC": "c.1594T>C", "HGVSP": "p.Ser532Pro"})
    with (
        patch.object(pipeline, "resolve_pmids_for_variant",
                     new=AsyncMock(return_value=(list(texts), "erepo"))),
        patch.object(pipeline, "fetch_full_text", new=fetch),
        patch.object(pipeline, "call_llm_for_judgment", new=llm),
    ):
        results = asyncio.run(pipeline.judge_variant_from_shared_input(
            variant, ClinicalNoteExtraction(), object(), object(), criteria=("PS3", "BS3")))

    # Three papers have text; paper 3 has none and is never sent to the LLM.
    assert len(prompts) == 3
    assert len(set(prompts)) == 3
    for code in ("PS3", "BS3"):
        contributions = results[code].contributions
        # Paper 4's answer did not parse: dropped for both criteria, as before.
        assert [c.pmid for c in contributions] == ["1", "2", "3"]
        placeholder = contributions[2].result
        assert placeholder.judgment.variant_matching.match_status == MatchStatus.UNSUCCESSFUL
        assert placeholder.effective_direction == ps3_bs3.OverallDirection.NOT_CLEAR
    # Both criteria judged the same answer, so they agree about every paper.
    assert results["PS3"].contributions[0].result.judgment is results["BS3"].contributions[0].result.judgment
    assert results["BS3"].aggregated_direction == ps3_bs3.OverallDirection.BS3
    assert results["PS3"].aggregated_direction == ps3_bs3.OverallDirection.BS3


def test_from_aggregated_judgment_does_not_count_an_unmatched_paper():
    """An unsuccessful-match paper is not relevant evidence, whatever its direction says."""
    from acmg_pipeline import gate
    from acmg_pipeline.classification import CriterionStatus, Strength, from_aggregated_judgment
    from acmg_pipeline.common import AggregatedJudgment, FinalResult, PaperContribution

    def contribution(pmid, status):
        judgment = _judgment("Both assays showed a clear damaging effect.",
                             [ps3_bs3.ResultDirection.FUNCTIONALLY_ABNORMAL])
        judgment.variant_matching = VariantMatchingResult(match_status=status)
        return PaperContribution(pmid, FinalResult(judgment, [], ps3_bs3.OverallDirection.PS3))

    aggregated = AggregatedJudgment(
        [contribution("1", MatchStatus.MATCHED), contribution("2", MatchStatus.UNSUCCESSFUL)],
        ps3_bs3.OverallDirection.PS3, [])
    evidence = from_aggregated_judgment(aggregated, "PS3")

    assert gate.MatchStatus is MatchStatus
    assert evidence.status == CriterionStatus.MET
    assert evidence.source == "llm_pipeline:PMID1"
    assert evidence.strength == Strength.SUPPORTING  # one paper, not two


if __name__ == "__main__":
    unittest.main()
