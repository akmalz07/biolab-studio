"""CLI demonstration for BioLab Studio (`python -m bio_lab.cli`)."""

from __future__ import annotations

from .alignment import needleman_wunsch, smith_waterman
from .epidemic import simulate_seir
from .genomics import (
    classify_point_mutation,
    gc_content,
    melting_temperature,
    molecular_weight_kda,
    transcribe,
    translate,
)


def run_demo() -> None:
    print("=" * 68)
    print("  BIOLAB STUDIO — Bioinformatics & Computational Biology Suite")
    print("=" * 68)

    # 1. Needleman-Wunsch & Smith-Waterman
    hbb_wt = "ATGGTGCACCTGACTCCTGAGGAGAAG"
    hbb_sc = "ATGGTGCACCTGACTCCTGTGGAGAAG"  # Sickle-cell A->T (Glu6Val)
    nw = needleman_wunsch(hbb_wt, hbb_sc, match=2, mismatch=-1, gap=-2)
    print("\n[1] Needleman-Wunsch Global Alignment (HBB Wild-Type vs Sickle-Cell)")
    print(f"    Score={nw.score}, Identity={nw.identity_pct}%, Gaps={nw.gaps}")
    print(f"    WT : {nw.aligned_a}")
    print(f"         {nw.midline}")
    print(f"    MUT: {nw.aligned_b}")

    sw = smith_waterman("TTTACGGTGACCTAAG", "GGACGTGACCTTT")
    print("\n[2] Smith-Waterman Local Alignment (Conserved Motif Discovery)")
    print(f"    Score={sw.score}, Identity={sw.identity_pct}%")
    print(f"    A: {sw.aligned_a}  /  B: {sw.aligned_b}")

    # 2. SEIR Epidemic Simulation
    unmit = simulate_seir(r0=2.8, vaccinated_fraction=0.0, distancing_reduction=0.0)
    mit = simulate_seir(r0=2.8, vaccinated_fraction=0.45, distancing_reduction=0.30)
    print("\n[3] SEIR Epidemic Simulation (R0 = 2.8)")
    print(
        f"    Unmitigated : Re={unmit['r_effective']}, Peak I={unmit['peak_infected']*100:.1f}% "
        f"(Day {unmit['peak_day']}), Attack Rate={unmit['attack_rate']*100:.1f}%"
    )
    print(
        f"    45% Vax+30% : Re={mit['r_effective']}, Peak I={mit['peak_infected']*100:.1f}% "
        f"(Day {mit['peak_day']}), Herd Immunity={unmit['herd_immunity']*100:.1f}%"
    )

    # 3. Genomics & Mutation Impact
    prot_wt = translate(transcribe(hbb_wt))
    prot_sc = translate(transcribe(hbb_sc))
    impact = classify_point_mutation(hbb_wt, hbb_sc)
    print("\n[4] Central Dogma & Clinical Variant Classification (HBB Glu6Val)")
    print(f"    GC={gc_content(hbb_wt)}%, Tm={melting_temperature(hbb_wt)} C, MW={molecular_weight_kda(prot_wt)} kDa")
    print(f"    WT Protein : {prot_wt}")
    print(f"    SC Protein : {prot_sc}")
    print(f"    Variant    : {impact['type']} -> {impact['changes']}")
    print("\nLaunch the interactive Web Studio with: python app.py\n")


if __name__ == "__main__":
    run_demo()
