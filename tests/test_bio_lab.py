"""Unit tests verifying bioinformatics algorithms, SEIR ODE conservation, and genetics."""

import unittest

from bio_lab.alignment import needleman_wunsch, smith_waterman
from bio_lab.epidemic import effective_r, herd_immunity_threshold, simulate_seir
from bio_lab.genomics import (
    classify_point_mutation,
    gc_content,
    kyte_doolittle_profile,
    molecular_weight_kda,
    transcribe,
    translate,
)


class TestSequenceAlignment(unittest.TestCase):
    def test_needleman_wunsch_exact_match(self) -> None:
        res = needleman_wunsch("ACGTAC", "ACGTAC", match=2, mismatch=-1, gap=-2)
        self.assertEqual(res.score, 12)
        self.assertEqual(res.identity_pct, 100.0)
        self.assertEqual(res.gaps, 0)
        self.assertEqual(res.aligned_a, "ACGTAC")

    def test_needleman_wunsch_gap_alignment(self) -> None:
        res = needleman_wunsch("GCATGCU", "GATTACA", match=1, mismatch=-1, gap=-1)
        self.assertEqual(res.score, 0)
        self.assertEqual(len(res.aligned_a), len(res.aligned_b))

    def test_smith_waterman_finds_local_motif(self) -> None:
        res = smith_waterman("AAAAACGTACGTAAAA", "TTTTACGTACGTTTTT", match=2, mismatch=-1, gap=-2)
        self.assertEqual(res.aligned_a, "ACGTACGT")
        self.assertEqual(res.aligned_b, "ACGTACGT")
        self.assertEqual(res.score, 16)
        self.assertEqual(res.identity_pct, 100.0)


class TestEpidemicSEIR(unittest.TestCase):
    def test_herd_immunity_and_re(self) -> None:
        self.assertAlmostEqual(herd_immunity_threshold(4.0), 0.75, places=6)
        self.assertAlmostEqual(effective_r(3.0, vaccinated_fraction=0.5, distancing_reduction=0.0), 1.5, places=6)

    def test_seir_conservation_and_suppression(self) -> None:
        outbreak = simulate_seir(r0=3.0, vaccinated_fraction=0.0, days=160)
        self.assertAlmostEqual(outbreak["final_sum"], 1.0, places=5)
        self.assertGreater(outbreak["peak_infected"], 0.10)

        # Above herd immunity threshold (1 - 1/3 = 66.7%), epidemic cannot grow
        contained = simulate_seir(r0=3.0, vaccinated_fraction=0.75, days=160)
        self.assertLess(contained["r_effective"], 1.0)
        self.assertLess(contained["attack_rate"], 0.01)


class TestGenomics(unittest.TestCase):
    def test_sickle_cell_hbb_mutation(self) -> None:
        wt = "ATGGTGCACCTGACTCCTGAGGAGAAG"
        sc = "ATGGTGCACCTGACTCCTGTGGAGAAG"
        self.assertEqual(translate(transcribe(wt)), "MVHLTPEEK")
        self.assertEqual(translate(transcribe(sc)), "MVHLTPVEK")

        report = classify_point_mutation(wt, sc)
        self.assertEqual(report["type"], "Missense")
        self.assertEqual(report["changes"][0]["wt_aa"], "E")
        self.assertEqual(report["changes"][0]["mut_aa"], "V")
        self.assertEqual(report["changes"][0]["wt_class"], "Acidic (-)")
        self.assertEqual(report["changes"][0]["mut_class"], "Hydrophobic")

    def test_silent_and_nonsense_mutations(self) -> None:
        # GAA -> GAG both code for Glu (E) => Silent
        silent = classify_point_mutation("ATGGAA", "ATGGAG")
        self.assertEqual(silent["type"], "Silent (Synonymous)")

        # CAG (Q) -> TAG (STOP) => Nonsense
        nonsense = classify_point_mutation("ATGCAGTTT", "ATGTAGTTT")
        self.assertEqual(nonsense["type"], "Nonsense (Premature Stop)")
        self.assertEqual(translate(transcribe("ATGTAGTTT")), "M")

    def test_gc_hydropathy_and_mw(self) -> None:
        self.assertAlmostEqual(gc_content("ATGCGC"), 66.67, places=2)
        prof = kyte_doolittle_profile("IIIVVVKKK", window=3)
        self.assertGreater(prof[1], 3.5)   # Hydrophobic core
        self.assertLess(prof[-1], -3.0)    # Hydrophilic tail
        self.assertGreater(molecular_weight_kda("MVHLTPEEK"), 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
