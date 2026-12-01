"""Dataclasses shared across the LDPC family pipeline."""

from __future__ import annotations

from dataclasses import dataclass
from typing import List


@dataclass(frozen=True)
class ModeSpec:
    mode: int
    family: str
    rate_label: str
    k: int
    n: int
    z: int
    mb: int
    nb: int = 32

    @property
    def info_cols(self) -> int:
        return self.k // self.z

    @property
    def parity_cols(self) -> int:
        return self.nb - self.info_cols

    @property
    def rate(self) -> float:
        return self.k / self.n

    @property
    def stem(self) -> str:
        return f"{self.family}_mode{self.mode}_k{self.k}_n{self.n}_z{self.z}"


@dataclass
class H2Meta:
    variant: str
    flex_cols: List[int]
    flex_weights: List[int]
    lower_triangular: bool
    diagonal_ones: bool
    rank: int


@dataclass
class CandidateMetrics:
    candidate_id: str
    mode: int
    family: str
    h2_variant: str
    h2_rank: int
    h2_lower_triangular: bool
    h2_diagonal_ones: bool
    h2_flex_cols: str
    h2_flex_weights: str
    row_weight_min: int
    row_weight_max: int
    row_weight_mean: float
    row_weight_var: float
    odd_row_count: int
    info_row_weight_min: int
    info_row_weight_var: float
    info_col_weights: str
    parity_col_weights: str
    four_cycle_pairs_base: int
    degree2_cycle_ok: bool
    pexit_threshold_db: float
    de_fitness: float
    base_pass: bool
    lift_success: bool = False
    lift_four_cycles: int = -1
    lift_six_cycles: int = -1
    lift_six_ace_risk: float = 0.0
    lift_emd_score: float = -1.0
    edge_count: int = 0
    qc_path: str = ""
