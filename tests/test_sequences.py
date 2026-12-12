"""Run with pytest or: python -m unittest discover -s tests -p test_sequences.py."""

import unittest

from Bio.Data.CodonTable import TranslationError

from biocrate.sequence import (
    align_pairwise, protein_properties, reverse_complement,
    sequence_stats, translate_sequence,
)


class SequenceTests(unittest.TestCase):
    def test_statistics_and_normalization(self):
        self.assertEqual(sequence_stats(" acg\ntN "), {
            "length": 5, "counts": {"A": 1, "C": 1, "G": 1, "T": 1, "N": 1},
            "gc_fraction": 0.5,
        })
        self.assertEqual(sequence_stats("MW", molecule_type="protein")["length"], 2)
        self.assertEqual(sequence_stats("NN")["gc_fraction"], 0.5)

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ARYN"), "NRYT")
        self.assertEqual(reverse_complement("AUGC", rna=True), "GCAU")

    def test_translation(self):
        self.assertEqual(translate_sequence("ATGAAATAA"), "MK*")
        self.assertEqual(translate_sequence("AUGAAAUAA", rna=True, cds=True), "MK")
        self.assertEqual(translate_sequence("ATGTAAGGG", to_stop=True), "M")
        self.assertEqual(translate_sequence("ATGTGA", table=2), "MW")
        self.assertEqual(translate_sequence("NNN"), "X")
        with self.assertRaises(ValueError):
            translate_sequence("ATGA")
        with self.assertRaises(TranslationError):
            translate_sequence("ATGAAA", cds=True)

    def test_protein_properties(self):
        result = protein_properties("A")
        self.assertAlmostEqual(result["molecular_weight"], 89.0932, places=3)
        self.assertAlmostEqual(result["gravy"], 1.8)
        self.assertEqual(protein_properties("FWY")["aromaticity"], 1.0)

    def test_alignments(self):
        alignment = align_pairwise("ACGT", "AGT")
        self.assertEqual((alignment[0], alignment[1]), ("ACGT", "A-GT"))
        self.assertEqual(alignment.score, 1.0)
        local = align_pairwise("TTACGTAA", "ACGT", mode="local")
        self.assertEqual(local.coordinates.tolist(), [[2, 6], [0, 4]])
        self.assertIsNone(align_pairwise("AAAA", "CCCC", mode="local"))
        self.assertEqual(align_pairwise("MW", "MW", molecule_type="protein").score, 2)

    def test_invalid_inputs(self):
        for sequence in ("", "  ", "AC-G", "AC?G", "ACUG"):
            with self.subTest(sequence=sequence), self.assertRaises(ValueError):
                sequence_stats(sequence)
        with self.assertRaises(ValueError):
            protein_properties("MX")
        with self.assertRaises(ValueError):
            sequence_stats("AC", molecule_type="unknown")
        with self.assertRaises(ValueError):
            align_pairwise("AC", "AC", mode="unknown")


if __name__ == "__main__":
    unittest.main()
