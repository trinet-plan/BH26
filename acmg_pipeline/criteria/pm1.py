from acmg_pipeline.automated_core.interface import criterion_input
from acmg_pipeline.criteria.rule_support import with_description
from acmg_pipeline.criteria.regions import evaluate_region
from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.vcf_record import VariantRecord


def evaluate(variant: VariantRecord, clinical_note: ClinicalNoteExtraction, services, config):
    input_data = criterion_input(variant, clinical_note)
    return with_description("PM1", evaluate_region("PM1", input_data, services, config))
