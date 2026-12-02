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


class ResolveHpoLabelsTests(unittest.TestCase):

    def test_labels_are_looked_up_at_the_same_time_and_kept_in_order(self):
        from contextlib import asynccontextmanager
        from types import SimpleNamespace

        @asynccontextmanager
        async def fake_client(url):
            yield (None, None, None)

        class FakeSession:
            def __init__(self, read, write):
                pass

            async def __aenter__(self):
                return self

            async def __aexit__(self, *exc):
                return False

            async def initialize(self):
                return None

            async def list_tools(self):
                return SimpleNamespace(tools=[SimpleNamespace(name="get_MIE_file"),
                                              SimpleNamespace(name="run_sparql")])

        in_flight = 0
        most = 0

        async def search(*, mcp, run_sparql_tool, mie, expression):
            nonlocal in_flight, most
            in_flight += 1
            most = max(most, in_flight)
            # Later labels finish first, so order has to come from the input, not completion.
            await asyncio.sleep(0.01 * (4 - len(expression)))
            in_flight -= 1
            return [{"hpo_id": f"HP:{expression}", "hpo_label": expression}]

        async def choose(label, candidates):
            return None if label == "BB" else candidates[0]

        with (
            mock.patch.object(hpo_mondo_extraction, "streamable_http_client", fake_client),
            mock.patch.object(hpo_mondo_extraction, "ClientSession", FakeSession),
            mock.patch.object(hpo_mondo_extraction, "to_openai_tools", lambda tools: [{}]),
            mock.patch.object(hpo_mondo_extraction, "get_ontology_mie", mock.AsyncMock(return_value="")),
            mock.patch.object(hpo_mondo_extraction, "search_hpo_candidates", search),
            mock.patch.object(hpo_mondo_extraction, "choose_best_hpo", choose),
            mock.patch("builtins.print"),
        ):
            resolved = asyncio.run(hpo_mondo_extraction.resolve_hpo_labels(["a", "BB", "ccc", "bb"]))

        self.assertEqual(list(resolved), ["a", "bb", "ccc"])
        self.assertEqual(resolved["a"], {"hpo_id": "HP:a", "hpo_label": "a"})
        self.assertIsNone(resolved["bb"])
        self.assertEqual(resolved["ccc"], {"hpo_id": "HP:ccc", "hpo_label": "ccc"})
        self.assertGreater(most, 1)


if __name__ == "__main__":
    unittest.main()
