import inspect
import unittest
from importlib import import_module

import pytest

from acmg_pipeline.automated_core.models import CRITERIA
from acmg_pipeline.automated_core.interface import criterion_input
from acmg_pipeline.automated_engine import evaluate_record, make_services
from acmg_pipeline.automated_va_spec import export_document
from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.criteria import ps3_bs3, ps4, segregation
from acmg_pipeline.vcf_record import VariantRecord
from conftest import make_variant


class SharedInputInterfaceTests(unittest.TestCase):
    def setUp(self):
        self.variant = make_variant({"GENE": "TEST", "HGVSC": "c.2C>T"},
                                    pos=2, ref="C", alt="T", id="shared-input-test")
        self.clinical_note = ClinicalNoteExtraction.from_json({
            "proband": {
                "phenotype": {"affected_status": True},
                "genotype": {"variant_status": True, "zygosity": "heterozygous"},
            },
            "family": {"inheritance_pattern": "autosomal_dominant"},
        })

    def test_every_criterion_has_the_shared_public_signature(self):
        for code in CRITERIA:
            with self.subTest(code=code):
                evaluate = import_module(f"acmg_pipeline.criteria.{code.lower()}").evaluate
                parameters = list(inspect.signature(evaluate).parameters.values())
                self.assertEqual([value.name for value in parameters[:2]],
                                 ["variant", "clinical_note"])
                self.assertIs(parameters[0].annotation, VariantRecord)
                self.assertIs(parameters[1].annotation, ClinicalNoteExtraction)

    def test_engine_accepts_shared_objects_and_va_spec_remains_valid(self):
        results = evaluate_record(
            self.variant,
            self.clinical_note,
            make_services([]),
            {},
        )
        self.assertEqual({result.criterion for result in results}, set(CRITERIA))
        self.assertTrue(all(result.variant["assembly"] == "GRCh38" for result in results))
        document = export_document([{
            "record_id": self.variant.id,
            "variant": results[0].variant,
            "results": [result.to_dict() for result in results],
        }])
        self.assertEqual(document["validated_by"]["schema_version"], "1.0.1")
        self.assertEqual(len(document["records"][0]["criterion_assessments"]), len(CRITERIA))

    def test_disease_context_comes_from_clinical_note_not_vcf_info(self):
        self.variant.info.update({
            "CONDITION": "MONDO:9999999",
            "condition_label": "wrong VCF disease",
            "DISEASE_ASSOCIATION": "also_wrong",
        })
        clinical_note = ClinicalNoteExtraction(
            diagnosis="hypertrophic cardiomyopathy",
            condition_id="MONDO:0005045",
        )

        data = criterion_input(self.variant, clinical_note)

        self.assertEqual(data["condition"], "MONDO:0005045")
        self.assertEqual(data["condition_label"], "hypertrophic cardiomyopathy")
        self.assertNotIn("condition_mapping", data)
        self.assertNotIn("condition_ancestors", data)

    def test_condition_id_must_be_mondo(self):
        with self.assertRaisesRegex(ValueError, "must be a MONDO identifier"):
            ClinicalNoteExtraction(condition_id="OMIM:192600")


MYH7_R719W = make_variant({"GENE": "MYH7", "HGVSC": "c.2155C>T", "HGVSP": "p.(Arg719Trp)",
                           "EQUIVALENTS": ["R719W"]}, chrom="14", pos=23425971, ref="G", alt="A")


@pytest.mark.parametrize("module", [ps3_bs3, ps4, segregation], ids=lambda m: m.__name__)
def test_literature_prompts_name_the_variant_in_every_notation(module):
    prompt = module.build_prompt(MYH7_R719W, ClinicalNoteExtraction(), "paper body")
    for text in ("MYH7", "c.2155C>T", "R719W"):
        assert text in prompt


if __name__ == "__main__":
    unittest.main()
