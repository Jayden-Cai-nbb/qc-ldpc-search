"""I/O helpers shared by the LDPC family pipeline."""

from __future__ import annotations

import csv
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

from .models import CandidateMetrics


def lifted_qc_matrix(base: Sequence[Sequence[int]], shifts: Dict[Tuple[int, int], int]) -> List[List[int]]:
    return [[shifts[(r, c)] if base[r][c] else -1 for c in range(len(base[0]))] for r in range(len(base))]


def write_matrix(path: Path, matrix: Sequence[Sequence[int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii", newline="") as f:
        for row in matrix:
            f.write(" ".join(str(int(v)) for v in row) + "\n")


def read_matrix(path: Path) -> List[List[int]]:
    rows: List[List[int]] = []
    for line in path.read_text(encoding="ascii", errors="ignore").splitlines():
        line = line.strip()
        if not line:
            continue
        rows.append([int(x) for x in line.split()])
    if not rows:
        raise ValueError(f"empty matrix: {path}")
    width = len(rows[0])
    if any(len(row) != width for row in rows):
        raise ValueError(f"ragged matrix: {path}")
    return rows


def write_aff3ct_qc(path: Path, qc: Sequence[Sequence[int]], z: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    mb = len(qc)
    nb = len(qc[0]) if qc else 0
    with path.open("w", encoding="ascii", newline="") as f:
        f.write(f"{nb} {mb} {z}\n\n")
        for row in qc:
            f.write(" ".join(str(int(v)) for v in row) + "\n")
        f.write("\n")
        f.write(" ".join("1" for _ in range(nb)) + "\n")


def write_candidate_csv(path: Path, rows: Sequence[CandidateMetrics]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(CandidateMetrics.__dataclass_fields__.keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(asdict(row))
