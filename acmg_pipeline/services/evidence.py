"""Validated local evidence transport for annotation, prediction and curation."""

# What a record must carry, non-empty, for EvidenceService to hand it to a criterion.
REQUIRED_PROVENANCE = ("evidence_id", "source", "source_version", "retrieved_at")


def evidence_record(category, variant_key, *, evidence_id, source, source_version, retrieved_at,
                    quality_status="PASS", **fields):
    """One normalized evidence record, in the shape EvidenceService accepts.

    A criterion only ever sees a record that names its category and variant, has
    quality_status "PASS", and records REQUIRED_PROVENANCE (see get_candidates()). Those keys
    come first, in this order; `fields` follow in the order given.
    """
    return {
        "category": category, "variant_key": variant_key, "evidence_id": evidence_id,
        "source": source, "source_version": source_version, "retrieved_at": retrieved_at,
        "quality_status": quality_status, **fields,
    }


class EvidenceService:
    def __init__(self, records):
        self.records = records

    def get(self, category, variant, context):
        selected = []
        for item in self.get_candidates(category, variant):
            if item.get("transcript") and item["transcript"] != context.get("transcript"):
                continue
            if item.get("condition") and item["condition"] != context.get("condition"):
                continue
            selected.append(item)
        return selected

    def get_candidates(self, category, variant):
        """Return provenance-complete records before transcript/condition resolution.

        Most criteria can use the default context filter in ``get``. PVS1 must explicitly
        prefer condition-specific mechanism evidence and then fall back to gene-level evidence,
        so it needs to inspect both scopes without accidentally borrowing another condition.
        """
        return [item for item in self.records
                if item.get("category") == category
                and item.get("variant_key") == variant.key
                and item.get("quality_status") == "PASS"
                and all(item.get(key) for key in REQUIRED_PROVENANCE)]
