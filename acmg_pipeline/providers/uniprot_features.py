"""Shared UniProt feature-fetch, sequence-complexity, and isoform helpers.

Two providers answer "does UniProt record something over this protein interval?"
against the same UniProt entry: protein_region.py (PVS1's NF04/NF06, over the
LOST interval [protein_start, total_protein_length]) and region_repeat.py
(PM4/BP3's repeat-region question, over the ALTERED interval
[protein_start, protein_end]). The fetch and overlap logic is identical between
them - only the interval and the feature types each one reads differ - so it is
factored once here rather than duplicated per criterion.

fetch_uniprot_accession() is the gene symbol -> accession step both start from.

sequence_complexity() and resolve_covering_entry() exist for region_repeat.py
alone (protein_region.py never needs a sequence, only features), but live here
because they operate on the same UniProt entry shape fetch_entry() returns.
"""

from __future__ import annotations

import math
from collections import Counter
from urllib.parse import urlencode

from acmg_pipeline.providers.http import FetchError

_UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
# TogoID's public REST API, the same conversion the TogoMCP connector's togoid_convertId
# tool calls. A gene symbol reaches UniProt only through HGNC: TogoID has no direct
# hgnc_symbol -> uniprot route (asking for one returns HTTP 400 "no route").
TOGOID_CONVERT_URL = "https://api.togoid.dbcls.jp/convert"
_TOGOID_ROUTE = "hgnc_symbol,hgnc,uniprot"


def togoid_convert_url(gene_symbol: str) -> str:
    """The TogoID request that maps a gene symbol (e.g. "MYH7") to UniProt accessions."""
    return f"{TOGOID_CONVERT_URL}?" + urlencode(
        {"ids": gene_symbol, "route": _TOGOID_ROUTE, "report": "pair", "format": "json"})


def accession_from_togoid(body, gene_symbol: str) -> str | None:
    """The UniProt accession TogoID paired with `gene_symbol`, or None when it paired none.

    None is TogoID's own answer (an unknown symbol, a gene with no UniProt entry). A body
    that is not TogoID's answer shape raises FetchError: that is unavailable data, not "no
    accession".
    """
    pairs = body.get("results") if isinstance(body, dict) else None
    if not isinstance(pairs, list):
        raise FetchError("INVALID_TOGOID_RESPONSE")
    for pair in pairs:
        if isinstance(pair, (list, tuple)) and len(pair) == 2 and pair[0] == gene_symbol:
            return pair[1]
    return None


def fetch_uniprot_accession(client, gene_symbol: str) -> str | None:
    """Gene symbol -> UniProt accession through the provider cache (CachedHttpClient).

    Replays from the cache and honours offline mode like every other provider request.
    Raises FetchError when TogoID could not be reached (or, offline, the answer is not
    cached) - callers must report that as a failure, never read it as "no accession".
    """
    response = client.fetch(togoid_convert_url(gene_symbol), response_format="json")
    return accession_from_togoid(response["body"], gene_symbol)
# "Chain" is UniProt's whole-protein-span feature - callers exclude it on purpose,
# since it always overlaps any interval and would make an overlap check meaningless.
#
# "Binding site" and "Motif" are excluded for the same reason, just less extreme:
# confirmed as a real false-positive source (2026-09-24, PVS1-only validation
# against the 679-variant ground truth). A "Binding site" is a single residue
# (start==end) marking one biochemical contact point in a structure - e.g. MYOC
# has 5 separate single-residue Ca2+-binding sites (residues 380/428/429/477/478
# of a 504-residue protein, PDB-backed, genuinely real) scattered across nearly
# the whole back half of the protein, so almost any sufficiently-upstream
# truncating variant's lost interval [protein_start, total] overlaps at least
# one. A "Motif" is UniProt's category for short (2-10 residue) linear sequence
# signals - PTEN's "PDZ domain-binding" motif (401-403 of 403) and MYOC's
# "Microbody targeting signal" (502-504 of 504) both sit right at the C-terminal
# tail and, again, are overlapped by almost every upstream truncation. Neither
# category is what ACMG PVS1's "critical functional domain" concept means
# (Tayoun et al. 2018's own examples: a DNA-binding domain, an activation
# domain, a catalytic domain - an identifiable functional REGION, not a single
# biochemical contact residue or a short trafficking/interaction signal).
# "Domain"/"Active site"/"Coiled coil"/non-disordered "Region" are kept: a
# whole domain or a genuine catalytic residue is exactly the kind of thing
# PVS1's NF04 gate is asking about.
CRITICAL_FEATURE_TYPES = {"Domain", "Region", "Active site", "Coiled coil"}


def is_disordered(feature: dict) -> bool:
    return "disordered" in str(feature.get("description", "")).lower()


def feature_interval(feature: dict) -> tuple[int, int] | None:
    """(start, end) as a real integer pair, or None - UniProt records an unresolved or
    fuzzy boundary (e.g. "?" or an unknown terminus) with a null `value`, which parses
    without a KeyError/TypeError and must be rejected explicitly rather than compared."""
    try:
        start = feature["location"]["start"]["value"]
        end = feature["location"]["end"]["value"]
    except (KeyError, TypeError):
        return None
    if type(start) is not int or type(end) is not int:
        return None
    return start, end


def overlaps(feature_start: int, feature_end: int, query_start: int, query_end: int) -> bool:
    return feature_start <= query_end and query_start <= feature_end


def fetch_entry(client, accession: str):
    """(body, response) for one UniProt entry.

    Keeps the whole parsed entry - sequence and comments as well as features -
    for callers (resolve_covering_entry(), sequence_complexity()'s callers) that
    need more than the feature list fetch_features() returns.

    Raises FetchError when UniProt could not be reached (or, offline, the entry is not
    cached) or answered with something that is not an entry: unavailable data, which the
    resolver records as a provider failure, never an empty answer.
    """
    response = client.fetch(_UNIPROT_ENTRY_URL.format(accession=accession), response_format="json")
    body = response["body"]
    if not isinstance(body, dict):
        raise FetchError("INVALID_UNIPROT_RESPONSE")
    return body, response


def fetch_features(client, accession: str):
    """(features, response), or (None, None) when the entry lists no features.

    Raises FetchError as fetch_entry() does."""
    body, response = fetch_entry(client, accession)
    features = body.get("features")
    if not isinstance(features, list):
        return None, None
    return features, response


def isoform_accessions(canonical_body: dict) -> list[str]:
    """This entry's non-canonical isoform accessions, in UniProt's own listed order.

    Read from the ALTERNATIVE PRODUCTS comment - the canonical ("Displayed") isoform
    is excluded since the caller already has it (it is the entry just fetched).
    """
    for comment in canonical_body.get("comments", []) or []:
        if comment.get("commentType") != "ALTERNATIVE PRODUCTS":
            continue
        return [
            iso["isoformIds"][0]
            for iso in comment.get("isoforms", []) or []
            if iso.get("isoformSequenceStatus") != "Displayed" and iso.get("isoformIds")
        ]
    return []


def resolve_covering_entry(client, accession: str, min_length: int):
    """(body, response, accession) for the first UniProt entry whose own sequence
    is at least `min_length` residues long - the canonical entry, or (only when
    that is too short) the first of its isoforms that is - or (None, None, None)
    when nothing covers it. Raises FetchError as fetch_entry() does, for the canonical
    entry or an isoform: an isoform that could not be read might have been the one that
    covers it.

    Why this is needed: a gene's canonical UniProt entry is one specific isoform,
    and a transcript's own protein numbering can run past its length when the
    evaluated transcript corresponds to a longer alternatively-spliced isoform
    instead (found on RPGR: NM_001034853.2/RPGR-ORF15 reaches residue ~1040, but
    the canonical entry Q92834 is only 1020 residues; UniProt's own isoform 6,
    accession Q92834-6, is named "ORF15" and is 1152 residues - its sequence is
    identical to the canonical entry's up to residue 584, which is what makes
    reading the ORF15 transcript's numbering against it - rather than at a guess
    - reasonable). Untested past that one confirmed case, so this is a first pass
    like the rest of this module: it picks the first isoform long enough, not
    necessarily the biologically correct one, and a caller should record which
    accession was actually used.
    """
    body, response = fetch_entry(client, accession)
    length = (body.get("sequence") or {}).get("length")
    # An unreadable length is not evidence the entry is too short - only a length we
    # can actually compare tells us that, so escalation is attempted only then.
    if not isinstance(length, int) or length >= min_length:
        return body, response, accession
    for candidate in isoform_accessions(body):
        iso_body, iso_response = fetch_entry(client, candidate)
        iso_length = (iso_body.get("sequence") or {}).get("length")
        if isinstance(iso_length, int) and iso_length >= min_length:
            return iso_body, iso_response, candidate
    return None, None, None


def sequence_complexity(window: str) -> float | None:
    """Wootton-Federhen (SEG) local complexity of a residue window, in bits.

    K = (1/L) * log2( L! / prod(n_i!) ) over the window's own amino-acid counts
    n_i - the measure SEG (Wootton & Federhen, Methods Enzymol. 1993;266:554-71;
    parameters corroborated in Wootton, Comput Chem 1994;18(3):269-85) scans a
    sequence with to find low-complexity regions. Low K means a small number of
    residue types dominate the window (a homopolymeric or near-homopolymeric
    run); high K means the window looks like a typical, diverse stretch of
    protein. None for an empty window - there is nothing to measure.

    This computes K directly over one caller-chosen window rather than running
    SEG's own trigger/extend/merge scan across a whole sequence: region_repeat.py
    only ever asks about one specific altered interval, not "where are all the
    low-complexity segments in this protein", so the scanning half of the
    original algorithm has nothing to add here - only the complexity measure and
    its published default trigger threshold (K1=2.2 bits, see region_repeat.py)
    are reused.
    """
    if not window:
        return None
    length = len(window)
    counts = Counter(window)
    log_length_factorial = math.lgamma(length + 1)
    log_denominator = sum(math.lgamma(n + 1) for n in counts.values())
    return (log_length_factorial - log_denominator) / math.log(2) / length


__all__ = [
    "CRITICAL_FEATURE_TYPES", "is_disordered", "feature_interval", "overlaps",
    "fetch_entry", "fetch_features", "isoform_accessions", "resolve_covering_entry",
    "sequence_complexity",
]
