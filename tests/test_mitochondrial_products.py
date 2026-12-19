from pathlib import Path
import unittest

from Bio import SeqIO

from arkhe.accession_input import AccessionRequest, AccessionStatus, assess_accessions
from arkhe.ncbi_records import record_from_seqrecord


class MitochondrialProducts(unittest.TestCase):
    def test_select_only_first_oxidase_subunit_with_both_numbering_styles(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        for group, accession, length, table in (
            ("arthropoda", "U37541.1", 1539, "5"),
            ("vertebrata", "D38113.1", 1542, "2"),
        ):
            with self.subTest(accession=accession):
                path = examples / group / (accession + ".embl")
                record = record_from_seqrecord(SeqIO.read(path, "embl"))
                hits = assess_accessions([AccessionRequest(accession, "COI")], [record])
                self.assertEqual(1, len(hits))
                self.assertEqual(AccessionStatus.CONFIRMED, hits[0].status)
                self.assertEqual(length, len(hits[0].sequence))
                self.assertEqual((table,), hits[0].transl_tables)
