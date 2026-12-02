"""Regression tests for the VCF parser (acmg_pipeline.vcf_record).

This is the one VCF/INFO parser: parse_request_vcf() calls it for an API
request, and the batch audit reads raw INFO through its split_info(). It once
did not map VCF's "." missing value to None, so a declared Number=1,Type=Float
field written as "." raised ValueError out of float(".") and the variant could
not be parsed at all. Three real demo rows carry one (SG10K_AF=. in
case3-var1, case4-var2, case4-var3).
"""
import unittest
from pathlib import Path

from acmg_pipeline.vcf_record import VariantRecord, parse_vcf, split_info

ROOT = Path(__file__).resolve().parents[1]

HEADER = "\n".join([
    "##fileformat=VCFv4.2",
    '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene symbol">',
    '##INFO=<ID=SG10K_AF,Number=1,Type=Float,Description="SG10K allele frequency">',
    '##INFO=<ID=DEPTHS,Number=.,Type=Integer,Description="Per-sample depth">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
])


def _parse(info: str):
    line = f"14\t23425971\tv1\tG\tA\t99\tPASS\t{info}"
    return parse_vcf(HEADER + "\n" + line + "\n").record


class MissingInfoValueTests(unittest.TestCase):
    def test_missing_float_becomes_none_instead_of_raising(self):
        record = _parse("GENE=MYH7;SG10K_AF=.")
        self.assertIsNone(record.info["SG10K_AF"])

    def test_present_float_is_still_cast(self):
        record = _parse("GENE=MYH7;SG10K_AF=0.0027")
        self.assertEqual(record.info["SG10K_AF"], 0.0027)

    def test_missing_value_in_a_list_field_becomes_none(self):
        record = _parse("GENE=MYH7;DEPTHS=30,.,12")
        self.assertEqual(record.info["DEPTHS"], [30, None, 12])

    def test_missing_value_of_an_undeclared_key_becomes_none(self):
        record = _parse("GENE=MYH7;GNOMAD_AF=.")
        self.assertIsNone(record.info["GNOMAD_AF"])


class InfoReadingTests(unittest.TestCase):
    def test_a_repeated_key_keeps_its_last_value_but_every_value_is_cast(self):
        self.assertEqual(_parse("GENE=MYH7;SG10K_AF=0.1;SG10K_AF=0.2").info["SG10K_AF"], 0.2)
        with self.assertRaises(ValueError):
            _parse("GENE=MYH7;SG10K_AF=abc;SG10K_AF=0.2")

    def test_the_audit_reading_keeps_raw_strings_and_refuses_a_repeated_key(self):
        self.assertEqual(split_info("GENE=MYH7;SG10K_AF=0.0027;FLAG;."),
                         {"GENE": "MYH7", "SG10K_AF": "0.0027", "FLAG": True})
        with self.assertRaisesRegex(ValueError, "Duplicate INFO key: GENE"):
            split_info("GENE=MYH7;GENE=MYBPC3")

    def test_lookup_ignores_case_and_takes_the_first_match(self):
        record = VariantRecord(chrom="1", pos=2, id=".", ref="C", alt="T", qual=".",
                               filter="PASS", info={"gene": "MYH7", "GENE": "TTN"})
        self.assertEqual(record.info_value("Gene"), "MYH7")
        self.assertIsNone(record.info_value("HGVSC"))
        self.assertEqual(record.info_value("HGVSC", ""), "")

    def test_a_description_ending_in_a_quoted_value_keeps_its_own_quote(self):
        header = HEADER.replace(
            "#CHROM",
            '##INFO=<ID=gnomAD_AF,Number=1,Type=Float,'
            'Description="Allele frequency,Source="gnomAD",Version="4.1.1"">\n#CHROM')
        parsed = parse_vcf(header + "\n14\t1\tv1\tG\tA\t.\tPASS\tgnomAD_AF=0.1\n")
        self.assertEqual(parsed.info_defs["gnomAD_AF"].description,
                         'Allele frequency,Source="gnomAD",Version="4.1.1"')
        self.assertEqual(parsed.info_defs["GENE"].description, "Gene symbol")


class DemoVcfTests(unittest.TestCase):
    def test_every_demo_variant_parses(self):
        """case3-var1 (the MYH7 c.2155C>T this was found on) and case4-var2/var3
        carry SG10K_AF=. and used to raise here."""
        for path in sorted((ROOT / "demo-data").glob("case*_variants_v2.vcf")):
            text = path.read_text(encoding="utf-8")
            header = [l for l in text.splitlines() if l.startswith("#")]
            for body in [l for l in text.splitlines() if l and not l.startswith("#")]:
                with self.subTest(vcf=path.name, variant=body.split("\t")[2]):
                    record = parse_vcf("\n".join([*header, body]) + "\n").record
                    self.assertTrue(record.info.get("GENE"))
                    if record.id == "case1-var2":
                        self.assertEqual(record.info["AM_PATHOGENICITY"], 0.9485)


if __name__ == "__main__":
    unittest.main()
