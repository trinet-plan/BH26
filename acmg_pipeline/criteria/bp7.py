from acmg_pipeline.constants import CriterionStatus
from acmg_pipeline.automated_core.interface import criterion_input
from acmg_pipeline.criteria.rule_support import NOT_APPLICABLE, annotation_context, curated_context, described_result as result, require_boolean_fields
from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.vcf_record import VariantRecord


def evaluate(variant: VariantRecord, clinical_note: ClinicalNoteExtraction, services, config):
    input_data = criterion_input(variant, clinical_note)
    early, annotation = annotation_context("BP7", input_data, services)
    if early:
        return early
    if "synonymous_variant" not in annotation["consequences"]:
        # A noncoding consequence is a candidate for BP7's published extension, so it stays
        # open for a curator; anything else is simply outside the criterion.
        noncoding = any("intron" in c or "non_coding" in c or "UTR" in c for c in annotation["consequences"])
        listed = ", ".join(sorted(annotation["consequences"]))
        if noncoding:
            return result("BP7", input_data, CriterionStatus.UNKNOWN,
                          f"BP7's noncoding extension requires review: the annotation reports "
                          f"{listed}, which needs a dedicated splice/position assessment.",
                          evidence=[annotation], review=["Review noncoding BP7 applicability"])
        return result("BP7", input_data, CriterionStatus.UNKNOWN,
                      f"BP7 is not applicable: it evaluates synonymous changes outside "
                      f"splice-critical regions, and the annotation reports {listed}.",
                      evidence=[annotation], provenance=NOT_APPLICABLE)
    early, assessment = curated_context("BP7", "synonymous_assessment", input_data, services,
                                       annotation, disease_required=False)
    if early:
        return early
    evidence = [annotation, assessment]
    # ClinGen SVI's 2023 splicing recommendations (Walker et al., PMID 37352859) state BP7 as
    # exactly two conditions - a synonymous/deep-intronic position outside the splice-critical
    # window, and SpliceAI predicting no impact (score <0.1) - with no separate conservation
    # requirement. A prior version of this rule additionally required `not_conserved`, which
    # made BP7 strictly harder to reach than the published criterion; that field is no longer
    # read here (see bp7.py's own git history for the correction).
    fields = ("outside_splice_critical_region", "no_predicted_splice_impact", "contradictory_rna_evidence")
    early = require_boolean_fields("BP7", input_data, evidence, assessment, fields)
    if early:
        return early
    if not all(assessment.get(key) for key in ("splice_prediction_evidence", "calibration_source", "position_rule_version")):
        return result("BP7", input_data, CriterionStatus.UNKNOWN, "Prediction/position provenance missing",
                      evidence=evidence, missing=["BP7_prediction_and_position_policy"])
    if assessment["contradictory_rna_evidence"]:
        return result("BP7", input_data, CriterionStatus.UNKNOWN, "RNA evidence contradicts prediction",
                      evidence=evidence, review=["Resolve RNA contradiction"])
    met = all(assessment[field] for field in fields[:2])
    return result("BP7", input_data, CriterionStatus.MET if met else CriterionStatus.NOT_MET,
                  "Reviewed synonymous position and splice prediction",
                  strength="supporting" if met else None, evidence=evidence)
