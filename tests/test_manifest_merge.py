"""Provider manifest entries for one provider merge by one rule, within a variant and across them."""

from acmg_pipeline.services.resolve import ResolvedEvidence, merge_manifests


def noted(*calls):
    resolved = ResolvedEvidence()
    for kwargs in calls:
        resolved.note("ClinVar", use_restriction="NOT_PP5_BP6", **kwargs)
    return resolved.manifest


FIRST = {"records": [{}], "error": "timeout", "queried_accessions": 1, "provider_version": "2026-09",
         "window_aa": 15, "offline": True, "unresolved": ["MONDO:1"]}
SECOND = {"records": [{}, {}], "error": "timeout", "queried_accessions": 1, "provider_version": "2026-10",
          "window_aa": 15, "offline": True, "unresolved": ["MONDO:1", "MONDO:2"]}
MERGED = [{"provider": "ClinVar", "evidence": 3, "use_restriction": "NOT_PP5_BP6",
           "errors": ["timeout"], "queried_accessions": 2, "provider_version": "2026-09",
           "window_aa": 15, "offline": True, "unresolved": ["MONDO:1", "MONDO:2"]}]


def test_notes_for_one_provider_merge_by_the_manifest_rule():
    # Counters add up; a repeated error, a flag and a policy threshold do not.
    assert noted(FIRST, SECOND) == MERGED


def test_merging_per_variant_manifests_gives_the_same_entry():
    assert merge_manifests([noted(FIRST), noted(SECOND)]) == MERGED


def test_merging_does_not_change_the_manifests_it_was_given():
    first, second = noted(FIRST), noted(SECOND)
    merge_manifests([first, second])
    assert first == noted(FIRST) and second == noted(SECOND)
