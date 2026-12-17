"""Central Dogma Genomics, Codon Translation, Point Mutation Impact & Hydropathy."""

from __future__ import annotations

from typing import Dict, List

CODON_TABLE: Dict[str, str] = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Kyte-Doolittle hydropathy index (>0 hydrophobic, <0 hydrophilic)
KYTE_DOOLITTLE: Dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

# Average residue molecular weights (Daltons)
AA_WEIGHT_DA: Dict[str, float] = {
    "A": 89.1, "R": 174.2, "N": 132.1, "D": 133.1, "C": 121.2,
    "E": 147.1, "Q": 146.2, "G": 75.1, "H": 155.2, "I": 131.2,
    "L": 131.2, "K": 146.2, "M": 149.2, "F": 165.2, "P": 115.1,
    "S": 105.1, "T": 119.1, "W": 204.2, "Y": 181.2, "V": 117.1,
}

AA_CLASS: Dict[str, str] = {
    "A": "Hydrophobic", "V": "Hydrophobic", "I": "Hydrophobic", "L": "Hydrophobic",
    "M": "Hydrophobic", "F": "Aromatic", "W": "Aromatic", "Y": "Aromatic",
    "S": "Polar", "T": "Polar", "N": "Polar", "Q": "Polar", "C": "Special",
    "G": "Special", "P": "Special", "D": "Acidic (-)", "E": "Acidic (-)",
    "K": "Basic (+)", "R": "Basic (+)", "H": "Basic (+)", "*": "STOP",
}


def clean_dna(dna: str) -> str:
    return "".join(ch for ch in dna.upper() if ch in "ATGC")


def complement(dna: str) -> str:
    table = str.maketrans("ATGC", "TACG")
    return clean_dna(dna).translate(table)


def transcribe(dna: str) -> str:
    """Transcribe coding strand DNA (5'->3') into mRNA (5'->3')."""
    return clean_dna(dna).replace("T", "U")


def translate(mrna: str, stop_at_terminator: bool = True) -> str:
    """Translate mRNA sequence into single-letter amino acid polypeptide chain."""
    rna = "".join(ch for ch in mrna.upper() if ch in "AUGC")
    aa: List[str] = []
    for i in range(0, len(rna) - 2, 3):
        codon = rna[i : i + 3]
        res = CODON_TABLE.get(codon, "?")
        if res == "*" and stop_at_terminator:
            break
        aa.append(res)
    return "".join(aa)


def gc_content(dna: str) -> float:
    seq = clean_dna(dna)
    if not seq:
        return 0.0
    gc = sum(1 for ch in seq if ch in "GC")
    return round(100.0 * gc / len(seq), 2)


def melting_temperature(dna: str) -> float:
    """Estimate DNA duplex melting temperature Tm (Celsius)."""
    seq = clean_dna(dna)
    n = len(seq)
    if n == 0:
        return 0.0
    a = seq.count("A")
    t = seq.count("T")
    g = seq.count("G")
    c = seq.count("C")
    if n < 14:
        return float(2 * (a + t) + 4 * (g + c))
    return round(64.9 + 41.0 * (g + c - 16.4) / n, 2)


def molecular_weight_kda(protein: str) -> float:
    """Compute polypeptide molecular weight in kilodaltons (kDa)."""
    residues = [ch for ch in protein.upper() if ch in AA_WEIGHT_DA]
    if not residues:
        return 0.0
    water_loss = 18.015 * (len(residues) - 1)
    daltons = sum(AA_WEIGHT_DA[r] for r in residues) - water_loss
    return round(daltons / 1000.0, 3)


def kyte_doolittle_profile(protein: str, window: int = 5) -> List[float]:
    """Compute sliding-window Kyte-Doolittle hydropathy profile."""
    residues = [ch for ch in protein.upper() if ch in KYTE_DOOLITTLE]
    if not residues:
        return []
    w = max(1, min(window, len(residues)))
    half = w // 2
    profile: List[float] = []
    for idx in range(len(residues)):
        lo = max(0, idx - half)
        hi = min(len(residues), idx + half + 1)
        vals = [KYTE_DOOLITTLE[r] for r in residues[lo:hi]]
        profile.append(round(sum(vals) / len(vals), 3))
    return profile


def classify_point_mutation(wt_dna: str, mut_dna: str) -> Dict[str, object]:
    """Compare wild-type vs mutated DNA and classify single-nucleotide variants."""
    wt = clean_dna(wt_dna)
    mut = clean_dna(mut_dna)
    if len(wt) != len(mut):
        return {"type": "Frameshift / Indel", "changes": []}

    wt_rna = transcribe(wt)
    mut_rna = transcribe(mut)
    changes = []
    overall = "Wild-Type (No Change)"

    for codon_idx in range(len(wt) // 3):
        c1 = wt_rna[codon_idx * 3 : codon_idx * 3 + 3]
        c2 = mut_rna[codon_idx * 3 : codon_idx * 3 + 3]
        if c1 == c2:
            continue
        aa1 = CODON_TABLE.get(c1, "?")
        aa2 = CODON_TABLE.get(c2, "?")
        if aa1 == aa2:
            kind = "Silent (Synonymous)"
        elif aa2 == "*":
            kind = "Nonsense (Premature Stop)"
        elif aa1 == "*":
            kind = "Readthrough (Stop Loss)"
        else:
            kind = "Missense"
        changes.append(
            {
                "codon_position": codon_idx + 1,
                "wt_codon": c1,
                "mut_codon": c2,
                "wt_aa": aa1,
                "mut_aa": aa2,
                "wt_class": AA_CLASS.get(aa1, ""),
                "mut_class": AA_CLASS.get(aa2, ""),
                "impact": kind,
            }
        )
        if kind.startswith("Nonsense"):
            overall = kind
        elif kind == "Missense" and not overall.startswith("Nonsense"):
            overall = kind
        elif overall == "Wild-Type (No Change)":
            overall = kind

    return {"type": overall, "changes": changes}
