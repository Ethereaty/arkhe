from pathlib import Path
import unittest

from Bio import SeqIO

from arkhe.application import (FastaRecord, back_translate_protein_alignment,
                               prepare_coding_sequences, validate_codon_alignment)


class TerminalStopTests(unittest.TestCase):
    def test_mafft_input_and_back_translation_exclude_only_the_terminal_stop(self):
        for group, acc, code, stop in [("vertebrata", "D38113.1", 2, "AGA"),
                                       ("arthropoda", "U37541.1", 5, "TAA")]:
            with self.subTest(acc=acc):
                path = Path(__file__).resolve().parents[1] / "examples" / group / (acc + ".embl")
                record = SeqIO.read(path, "embl")
                feature, = [f for f in record.features if f.type == "CDS" and 1500 < len(f) < 1600]
                source = str(feature.extract(record.seq))
                protein = feature.qualifiers["translation"][0]
                item, = prepare_coding_sequences([FastaRecord(acc, source)], code)
                self.assertEqual(protein, item.translation)
                self.assertEqual(stop, item.terminal_stop_removed)
                self.assertEqual(source[:-3], item.coding_sequence)
                restored, = back_translate_protein_alignment([FastaRecord(acc, protein)], [item])
                self.assertEqual(source[:-3], restored.sequence)

    def test_internal_aga_agg_are_stops_only_in_vertebrate_example(self):
        for codon in ["AGA", "AGG"]:
            records = [FastaRecord("check", "ATG" + codon + "TGA")]
            with self.assertRaisesRegex(ValueError, "internal stop"):
                validate_codon_alignment(records, reading_frame=1, genetic_code=2)
            result = validate_codon_alignment(records, reading_frame=1, genetic_code=5)
            self.assertEqual("MSW", result.translations["check"])
