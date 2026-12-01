"""Builders shared by several test modules.

unittest-style modules cannot take pytest fixtures, so these are plain
callables; import them with `from conftest import ...`.
"""

from acmg_pipeline.vcf_record import VariantRecord


def make_variant(info=None, *, chrom="1", pos=1, ref="A", alt="G", id="v") -> VariantRecord:
    """A VariantRecord whose QUAL/FILTER are placeholders; only `info` and the
    coordinates are ever read by the code under test."""
    return VariantRecord(chrom=chrom, pos=pos, id=id, ref=ref, alt=alt, qual=".",
                         filter="PASS", info=dict(info or {}))


class FixedBodyClient:
    """An HTTP client fake: every fetch() returns the same body, and each call is recorded."""

    def __init__(self, body, retrieved_at="2026-09-17T00:00:00Z"):
        self.body = body
        self.retrieved_at = retrieved_at
        self.calls: list[tuple[str, dict]] = []

    def fetch(self, url, **kwargs):
        self.calls.append((url, kwargs))
        return {"body": self.body, "retrieved_at": self.retrieved_at}

    @property
    def urls(self) -> list[str]:
        return [url for url, _ in self.calls]

    @property
    def kwargs(self) -> dict:
        """The keyword arguments of the most recent call."""
        return self.calls[-1][1]
