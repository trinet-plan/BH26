"""normalize_hpo() keeps HPO ids a person chose and looks up only the others."""

import asyncio
import unittest
from unittest import mock

from acmg_pipeline import hpo_mondo_extraction
from acmg_pipeline.clinical_note import ClinicalNoteExtraction, mark_hpo_ids_verified


class NormalizeHpoVerifiedTests(unittest.TestCase):

    def test_verified_ids_are_kept_and_not_looked_up(self):
        extraction = ClinicalNoteExtraction.from_json({
            "proband": {"phenotype": {"clinical_features": [
                {"label": "Asymmetric septal hypertrophy", "hpo_id": "HP:0005157"},
            ]}},
            "family": {"relatives": [
                {"relationship": "father", "clinical_features": [{"label": "Syncope"}]},
            ]},
        })
        mark_hpo_ids_verified(extraction)
        looked_up = []

        async def fake_resolve(labels):
            looked_up.extend(labels)
            return {"syncope": {"hpo_id": "HP:0001279", "hpo_label": "Syncope"}}

        with mock.patch.object(hpo_mondo_extraction, "resolve_hpo_labels", fake_resolve):
            result = asyncio.run(hpo_mondo_extraction.normalize_hpo(extraction))

        self.assertEqual(looked_up, ["Syncope"])  # the verified feature was not looked up
        self.assertEqual(result.proband.phenotype.clinical_features[0].hpo_id, "HP:0005157")
        self.assertEqual(result.family.relatives[0].clinical_features[0].hpo_id, "HP:0001279")

    def test_unverified_ids_are_still_re_derived(self):
        """An id the LLM wrote is not trusted, as before."""
        extraction = ClinicalNoteExtraction.from_json({
            "proband": {"phenotype": {"clinical_features": [{"label": "Syncope", "hpo_id": "HP:9999999"}]}},
        })

        async def fake_resolve(labels):
            return {"syncope": {"hpo_id": "HP:0001279", "hpo_label": "Syncope"}}

        with mock.patch.object(hpo_mondo_extraction, "resolve_hpo_labels", fake_resolve):
            result = asyncio.run(hpo_mondo_extraction.normalize_hpo(extraction))
        self.assertEqual(result.proband.phenotype.clinical_features[0].hpo_id, "HP:0001279")


if __name__ == "__main__":
    unittest.main()
