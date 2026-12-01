"""run_pipeline() can take structured case data instead of a free-text clinical note.

ExpertBoard sends structured input only (spec I2/I3), so the LLM extraction of the note must be
skipped, and a MONDO id the caller already has must not be re-resolved.
"""

import asyncio
import sys
import types
import unittest
from unittest import mock

from acmg_pipeline import pipeline_interface
from acmg_pipeline.clinical_note import ClinicalNoteExtraction
from acmg_pipeline.constants import ALL_ACMG_CODES, CriterionStatus

NOT_MET_LINE = {"extensions": [{"name": "status", "value": CriterionStatus.NOT_MET.value}]}

STRUCTURED = {
    "proband": {
        "phenotype": {
            "affected_status": True,
            "clinical_features": [{"label": "Hypertrophic cardiomyopathy", "hpo_id": "HP:0001639"}],
            "age": "38",
        },
        "genotype": {"variant_status": True, "zygosity": "heterozygous"},
    },
    "family": {"inheritance_pattern": "autosomal dominant", "relatives": [{"relationship": "father", "affected_status": True}]},
    "diagnosis": "hypertrophic cardiomyopathy",
}


class StructuredExtractionTests(unittest.TestCase):

    def run_with(self, extraction, resolver):
        seen = {}

        async def fake_lines(variant, extraction, **kwargs):
            seen["extraction"] = extraction
            return [NOT_MET_LINE for _ in ALL_ACMG_CODES]

        fake_module = types.SimpleNamespace(resolve_diagnosis_mondo=resolver)
        with (
            mock.patch.dict(sys.modules, {"acmg_pipeline.hpo_mondo_extraction": fake_module}),
            mock.patch("acmg_pipeline.hpo_mondo_extraction", fake_module, create=True),
            mock.patch.object(pipeline_interface, "extract_clinical_note",
                              side_effect=AssertionError("the note must not be extracted")),
            mock.patch.object(pipeline_interface, "evaluate_variant_evidence_lines", fake_lines),
        ):
            output = asyncio.run(pipeline_interface.run_pipeline(
                object(), "", mcp=None, erepo_client=None, extraction=extraction,
            ))
        return output, seen["extraction"]

    def test_structured_data_is_used_and_its_diagnosis_resolved(self):
        async def resolver(extraction, note=None):
            self.assertIsNone(note)
            extraction.condition_id = "MONDO:0005045"
            return extraction

        output, used = self.run_with(ClinicalNoteExtraction.from_json(STRUCTURED), resolver)
        self.assertEqual(used.proband.phenotype.clinical_features[0].hpo_id, "HP:0001639")
        self.assertEqual(used.condition_id, "MONDO:0005045")
        self.assertEqual(output.diagnosis, "hypertrophic cardiomyopathy")

    def test_structured_hpo_ids_are_marked_as_chosen_by_a_person(self):
        async def resolver(extraction, note=None):
            return extraction

        _, used = self.run_with(ClinicalNoteExtraction.from_json(STRUCTURED), resolver)
        self.assertTrue(used.proband.phenotype.clinical_features[0].hpo_id_verified)

    def test_json_cannot_mark_an_id_as_verified(self):
        """The LLM's output also goes through from_json; it must not be able to skip the lookup."""
        data = {"label": "x", "hpo_id": "HP:0000001", "hpo_id_verified": True}
        from acmg_pipeline.clinical_note import ClinicalFeature
        self.assertFalse(ClinicalFeature.from_json(data).hpo_id_verified)

    def test_a_given_mondo_id_is_kept(self):
        async def resolver(extraction, note=None):
            raise AssertionError("a supplied condition_id must not be re-resolved")

        data = dict(STRUCTURED, condition_id="MONDO:0005045")
        _, used = self.run_with(ClinicalNoteExtraction.from_json(data), resolver)
        self.assertEqual(used.condition_id, "MONDO:0005045")


if __name__ == "__main__":
    unittest.main()
