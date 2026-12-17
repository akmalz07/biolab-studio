"""Exact Dynamic Programming sequence alignment: Needleman-Wunsch & Smith-Waterman."""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Tuple
import numpy as np


@dataclass
class AlignmentResult:
    algorithm: str
    seq_a: str
    seq_b: str
    aligned_a: str
    aligned_b: str
    midline: str
    score: int
    identity_pct: float
    gaps: int
    matrix: List[List[int]]
    path: List[Tuple[int, int]]


def _clean_seq(seq: str) -> str:
    return "".join(ch for ch in seq.upper() if ch.isalpha())


def needleman_wunsch(
    seq_a: str,
    seq_b: str,
    match: int = 2,
    mismatch: int = -1,
    gap: int = -2,
) -> AlignmentResult:
    """Global pairwise sequence alignment using Needleman-Wunsch dynamic programming."""
    a = _clean_seq(seq_a)
    b = _clean_seq(seq_b)
    m, n = len(a), len(b)

    dp = np.zeros((m + 1, n + 1), dtype=int)
    tb = np.zeros((m + 1, n + 1), dtype=int)  # 1: diag, 2: up, 3: left

    for i in range(1, m + 1):
        dp[i, 0] = i * gap
        tb[i, 0] = 2
    for j in range(1, n + 1):
        dp[0, j] = j * gap
        tb[0, j] = 3

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = dp[i - 1, j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
            up = dp[i - 1, j] + gap
            left = dp[i, j - 1] + gap
            best = max(diag, up, left)
            dp[i, j] = best
            if best == diag:
                tb[i, j] = 1
            elif best == up:
                tb[i, j] = 2
            else:
                tb[i, j] = 3

    # Traceback from (m, n) to (0, 0)
    i, j = m, n
    al_a: List[str] = []
    al_b: List[str] = []
    path: List[Tuple[int, int]] = [(i, j)]

    while i > 0 or j > 0:
        move = tb[i, j]
        if move == 1:
            al_a.append(a[i - 1])
            al_b.append(b[j - 1])
            i -= 1
            j -= 1
        elif move == 2:
            al_a.append(a[i - 1])
            al_b.append("-")
            i -= 1
        else:
            al_a.append("-")
            al_b.append(b[j - 1])
            j -= 1
        path.append((i, j))

    al_a.reverse()
    al_b.reverse()
    path.reverse()

    aligned_a = "".join(al_a)
    aligned_b = "".join(al_b)
    midline = "".join(
        "|" if ca == cb else (" " if ca == "-" or cb == "-" else ".")
        for ca, cb in zip(aligned_a, aligned_b)
    )
    matches = sum(1 for ca, cb in zip(aligned_a, aligned_b) if ca == cb and ca != "-")
    gaps = sum(1 for ca, cb in zip(aligned_a, aligned_b) if ca == "-" or cb == "-")
    identity = (matches / len(aligned_a) * 100.0) if aligned_a else 0.0

    return AlignmentResult(
        algorithm="needleman_wunsch",
        seq_a=a,
        seq_b=b,
        aligned_a=aligned_a,
        aligned_b=aligned_b,
        midline=midline,
        score=int(dp[m, n]),
        identity_pct=round(identity, 2),
        gaps=gaps,
        matrix=dp.tolist(),
        path=path,
    )


def smith_waterman(
    seq_a: str,
    seq_b: str,
    match: int = 2,
    mismatch: int = -1,
    gap: int = -2,
) -> AlignmentResult:
    """Local pairwise sequence alignment using Smith-Waterman dynamic programming."""
    a = _clean_seq(seq_a)
    b = _clean_seq(seq_b)
    m, n = len(a), len(b)

    dp = np.zeros((m + 1, n + 1), dtype=int)
    tb = np.zeros((m + 1, n + 1), dtype=int)  # 0: stop, 1: diag, 2: up, 3: left

    max_score = 0
    max_pos = (0, 0)

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = dp[i - 1, j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
            up = dp[i - 1, j] + gap
            left = dp[i, j - 1] + gap
            best = max(0, diag, up, left)
            dp[i, j] = best
            if best == 0:
                tb[i, j] = 0
            elif best == diag:
                tb[i, j] = 1
            elif best == up:
                tb[i, j] = 2
            else:
                tb[i, j] = 3
            if best > max_score:
                max_score = int(best)
                max_pos = (i, j)

    i, j = max_pos
    al_a: List[str] = []
    al_b: List[str] = []
    path: List[Tuple[int, int]] = [(i, j)] if max_score > 0 else []

    while i > 0 and j > 0 and dp[i, j] > 0:
        move = tb[i, j]
        if move == 1:
            al_a.append(a[i - 1])
            al_b.append(b[j - 1])
            i -= 1
            j -= 1
        elif move == 2:
            al_a.append(a[i - 1])
            al_b.append("-")
            i -= 1
        elif move == 3:
            al_a.append("-")
            al_b.append(b[j - 1])
            j -= 1
        else:
            break
        path.append((i, j))

    al_a.reverse()
    al_b.reverse()
    path.reverse()

    aligned_a = "".join(al_a)
    aligned_b = "".join(al_b)
    midline = "".join(
        "|" if ca == cb else (" " if ca == "-" or cb == "-" else ".")
        for ca, cb in zip(aligned_a, aligned_b)
    )
    matches = sum(1 for ca, cb in zip(aligned_a, aligned_b) if ca == cb and ca != "-")
    gaps = sum(1 for ca, cb in zip(aligned_a, aligned_b) if ca == "-" or cb == "-")
    identity = (matches / len(aligned_a) * 100.0) if aligned_a else 0.0

    return AlignmentResult(
        algorithm="smith_waterman",
        seq_a=a,
        seq_b=b,
        aligned_a=aligned_a,
        aligned_b=aligned_b,
        midline=midline,
        score=max_score,
        identity_pct=round(identity, 2),
        gaps=gaps,
        matrix=dp.tolist(),
        path=path,
    )
