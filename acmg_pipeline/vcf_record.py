"""
vcf_record.py
Classes for the embedded VCF text found in a
democase/case*_api_input_*.json file's "vcf" field (e.g.
democase/case1_api_input_case1-noise2.json): that field is a *string*
containing header meta-lines + one column-header line + exactly 1 data
line (per this project's own "1 variant per request" contract - doc/
docker_api_deployment_plan_v1_ja.md section 0-1), not structured JSON on
its own, so parse_vcf() turns it into:
  - `meta`: every ##key=value header line (fileformat, source, reference,
    the free-text ##triage_expansion/##caveat provenance notes, etc.)
  - `info_defs`: every ##INFO=<ID=...,Number=...,Type=...,Description=...>
    declaration, used to type-cast the record's INFO values (Float for
    AM_PATHOGENICITY, etc.) instead of leaving everything as raw strings
  - `record`: the single VariantRecord, with core VCF columns
    (chrom/pos/id/ref/alt/qual/filter) plus a typed `info` dict

parse_vcf() raises ValueError if the text doesn't contain exactly 1 data
line - there is no other caller of this module that reads multi-row VCF
text, so it isn't built to handle that case.

This only has to read this already-annotated demo text back into Python
objects - producing/annotating the VCF itself (real VEP output, plugin
config, etc.) is a separate, external concern this module doesn't touch.

[Undeclared INFO keys - a real gap in the demo data itself]
  Cross-checking the "declared via ##INFO" list against what actually shows
  up in data rows found GNOMAD_AF and TAVTIGIAN_POINTS used in
  case1_api_input_case1-noise2.json / case1-var1.json / case1-var2.json
  without a matching ##INFO=<ID=GNOMAD_AF,...> / ##INFO=<ID=TAVTIGIAN_
  POINTS,...> declaration anywhere in that same file's header. Rather than
  raising on this, an undeclared key falls back to best-effort numeric
  sniffing (see _coerce_unknown) so GNOMAD_AF=0.0130 still comes back as a
  float instead of the raw string "0.0130".
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterator, Optional

_CORE_COLUMNS = ("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER")

# The VCF missing value, in QUAL/INFO alike.
_MISSING = "."


@dataclass
class InfoFieldDef:
    """One ##INFO=<ID=...,Number=...,Type=...,Description="..."> declaration."""
    id: str
    number: str  # "1", "0" (Flag), "." (variable/list), or a small integer as a string
    type: str  # String / Integer / Float / Character / Flag
    description: str = ""


def info_key(name: str) -> str:
    """The one rule for matching INFO keys: case-insensitively, by casefold().

    VCF keys are ASCII, where this is the same as comparing upper-cased names."""
    return name.casefold()


@dataclass
class VariantRecord:
    chrom: str
    pos: int
    id: str
    ref: str
    alt: str
    qual: str
    filter: str
    info: dict[str, Any] = field(default_factory=dict)

    def info_value(self, key: str, default: Any = None) -> Any:
        """The value of the first INFO key matching `key` (see info_key()), or `default`."""
        wanted = info_key(key)
        return next(
            (value for name, value in self.info.items() if info_key(name) == wanted),
            default,
        )


@dataclass
class ParsedVcf:
    meta: dict[str, str]
    info_defs: dict[str, InfoFieldDef]
    record: VariantRecord


def _parse_info_def_line(line: str) -> InfoFieldDef:
    """Parses a ##INFO=<ID=...,Number=...,Type=...,Description="..."> line.

    The angle-bracket body is a comma-separated key=value list, except
    Description's value is a quoted string that may itself contain commas -
    so Description (always declared last per the VCF spec, and last in
    every line this project's demo data actually uses) is split off first
    by locating `Description="` and taking everything up to the final `"`,
    and only the remainder is split on plain commas.
    """
    body = line.split("=<", 1)[1].rstrip(">\n")
    desc_marker = 'Description="'
    desc_idx = body.find(desc_marker)
    description = ""
    if desc_idx != -1:
        description = body[desc_idx + len(desc_marker):]
        # Only the closing quote: a description may itself end in a quoted value
        # (Description="Allele frequency,Source="gnomAD",Version="4.1.1"").
        if description.endswith('"'):
            description = description[:-1]
        body = body[:desc_idx].rstrip(",")

    fields: dict[str, str] = {}
    for part in body.split(","):
        if "=" not in part:
            continue
        key, _, value = part.partition("=")
        fields[key.strip()] = value.strip()

    return InfoFieldDef(
        id=fields["ID"],
        number=fields.get("Number", "1"),
        type=fields.get("Type", "String"),
        description=description,
    )


def _coerce_unknown(raw: str) -> Any:
    """Best-effort typing for an INFO key with no ##INFO declaration (see
    module docstring: GNOMAD_AF/TAVTIGIAN_POINTS in the current demo data).
    Tries int, then float, then falls back to the raw string."""
    if raw == _MISSING:
        return None
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        return raw


def _cast_scalar(raw: str, type_: str) -> Any:
    # "." is the VCF missing value, for a declared INFO field of any Type -
    # not a number and not the literal string ".". Without this, a real
    # demo row (SG10K_AF=., declared Number=1,Type=Float, in case3-var1 and
    # case4-var2/var3) raised ValueError out of float(".") and the variant
    # could not be parsed at all. QUAL's own "." is handled separately in
    # parse_vcf(); this is the INFO-column counterpart.
    if raw == _MISSING:
        return None
    if type_ == "Integer":
        return int(raw)
    if type_ == "Float":
        return float(raw)
    return raw  # String / Character, and anything unrecognized


def _cast_info_value(raw: str, info_def: Optional[InfoFieldDef]) -> Any:
    if info_def is None:
        return _coerce_unknown(raw)
    if info_def.type == "Flag":
        return True
    if info_def.number == "1":
        return _cast_scalar(raw, info_def.type)
    # Number="." or a fixed count >1: a comma-separated list of values.
    # NOTE/ACMG_CODES both declare Number="." - see the module docstring on
    # why splitting on comma is safe for this project's demo data (free-text
    # fields were written without embedded commas specifically to keep this
    # simple split-based parsing correct).
    return [_cast_scalar(v, info_def.type) for v in raw.split(",")]


def _info_entries(raw_info: str) -> Iterator[tuple[str, Any]]:
    """Each ;-separated INFO entry as (key, raw value), in file order. A bare flag
    (e.g. "SOMEFLAG" with no "=") is present -> True."""
    for entry in raw_info.split(";"):
        if not entry:
            continue
        key, separator, value = entry.partition("=")
        yield key, (value if separator else True)


def _parse_info_string(raw_info: str, info_defs: dict[str, InfoFieldDef]) -> dict[str, Any]:
    # A key written twice keeps its last value; every occurrence is still cast,
    # so an invalid earlier value is rejected as it always was.
    info: dict[str, Any] = {}
    for key, value in _info_entries(raw_info):
        info[key] = True if value is True else _cast_info_value(value, info_defs.get(key))
    return info


def split_info(raw_info: str) -> dict[str, Any]:
    """An INFO column as the file wrote it: raw string values, untyped, True for a
    bare flag. Stricter than parse_vcf()'s reading, for the batch audit
    (automated_core.input.audit_vcf), which keeps source values verbatim: a key
    written twice raises ValueError instead of keeping the last value, and a "."
    entry (the VCF missing value) contributes nothing."""
    result: dict[str, Any] = {}
    for key, value in _info_entries(raw_info):
        if key == _MISSING and value is True:
            continue
        if key in result:
            raise ValueError(f"Duplicate INFO key: {key}")
        result[key] = value
    return result


def parse_vcf(text: str) -> ParsedVcf:
    """Parses one embedded mini-VCF string (the "vcf" field of a
    democase/case*_api_input_*.json file) into meta/info_defs/record.
    Raises ValueError if no #CHROM column-header line is found (a truncated
    or non-VCF input), or if the data line count isn't exactly 1 (this
    project's api_input.json contract - see the module docstring)."""
    meta: dict[str, str] = {}
    info_defs: dict[str, InfoFieldDef] = {}
    records: list[VariantRecord] = []
    saw_column_header = False

    for line in text.splitlines():
        if not line:
            continue
        if line.startswith("##INFO=<"):
            info_def = _parse_info_def_line(line)
            info_defs[info_def.id] = info_def
        elif line.startswith("##"):
            key, _, value = line[2:].partition("=")
            meta[key] = value
        elif line.startswith("#CHROM"):
            saw_column_header = True
        else:
            fields = line.split("\t")
            if len(fields) < len(_CORE_COLUMNS) + 1:
                raise ValueError(f"Expected {len(_CORE_COLUMNS) + 1} tab-separated columns, got {len(fields)}: {line!r}")
            chrom, pos, vid, ref, alt, qual, filter_, raw_info = fields[:8]
            records.append(VariantRecord(
                chrom=chrom,
                pos=int(pos),
                id=vid,
                ref=ref,
                alt=alt,
                qual=None if qual == "." else float(qual),
                filter=filter_,
                info=_parse_info_string(raw_info, info_defs),
            ))

    if not saw_column_header:
        raise ValueError("No #CHROM column-header line found; this does not look like a VCF")
    if len(records) != 1:
        raise ValueError(f"Expected exactly 1 VCF data line, got {len(records)}")

    return ParsedVcf(meta=meta, info_defs=info_defs, record=records[0])
