#!/usr/bin/env python3
"""Rebuild the 32-column LDPC family search and validation pipeline.

The script is intentionally self-contained.  It owns the 0..10 family
definition, the H2 construction rules, a DE-style protograph search, QC lifting
with short-cycle avoidance, and optional AFF3CT evaluation.

Candidate validation uses the frozen delivery model through tools/simulate.py
or the mode7/8 search harness. AFF3CT remains an optional SPA diagnostic.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import random
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from ldpc_family.mode_settings import (
    MODES,
    default_info_weight_bounds,
    expanded_tbp_edge_phase,
    expanded_tbp_shift_preference,
    h2_control_limits,
    leftbound_tbp_prefer_lower_score,
    min_info_col_weight,
    r12_anchor_target,
    r12_edge_band,
    r12_finite_profile_enabled,
    r12_finite_scoring_enabled,
    r12_fitness_weights,
    r14_edge_band,
    r14_nms_anchor_target,
    row_placement_weights,
)
from ldpc_family.models import CandidateMetrics, H2Meta, ModeSpec
from ldpc_family.h2_generators import (
    base_four_cycle_pair_count as external_base_four_cycle_pair_count,
    base_six_cycle_ace_stats as external_base_six_cycle_ace_stats,
    degree2_subgraph_acyclic as external_degree2_subgraph_acyclic,
    make_h2 as external_make_h2,
)
from ldpc_family.profiles import (
    EXPANDED_TBP_Q,
    R12_MODE10_SINGLE_DIAG_LIGHTFLEX_PROFILE,
    R12_LATENCY_BALANCED_PROFILE,
    R12_MODE7_FLOOR_LATENCY_PROFILE,
    R12_MODE8_FLOOR_AWARE_PROFILE,
    R18_MODE1_SINGLE_DIAG_BALANCED_PROFILE,
    R18_LOWEDGE_ODDWARM_PROFILE,
    R18_ODDROW_LT8_PROFILE,
    R14_NMS_PROFILE,
    h2_banded_ldgm_profile_enabled,
    pexit_ldgm_tail_profile_enabled,
    pexit_relaxed_h2_profile_enabled,
    r12_expanded_tbp_profile_enabled,
    r12_leftbound_tbp_any_profile_enabled,
    r12_latency_balanced_profile_enabled,
    r12_mode7_floor_latency_profile_enabled,
    r12_mode8_floor_aware_profile_enabled,
    r12_mode10_targeted_profile_enabled,
    r12_rowfree_profile_enabled,
    r12_tbp_phase_profile_enabled,
    r14_nms_joint_profile_enabled,
    r18_lowedge_oddwarm_profile_enabled,
    relaxed_h2_profile_enabled,
    r18_mode1_diagflex_profile_enabled,
    r18_mode1_single_diag_balanced_profile_enabled,
    set_search_profile,
)


R18_LOWEDGE_REFERENCE_INFO_WEIGHTS = {
    0: [
        [7, 6, 9, 10],  # final11 cand002
        [9, 7, 10, 9],
        [9, 6, 8, 10],
        [7, 10, 9, 8],
    ],
    1: [
        [8, 6, 13, 8],  # final11 cand057
        [7, 11, 8, 7],
        [11, 6, 8, 7],
        [9, 8, 8, 8],
    ],
    2: [
        [10, 3, 11, 9],  # final11 cand047 neighborhood family
        [10, 4, 10, 9],
        [12, 3, 10, 8],
        [10, 5, 10, 8],
    ],
}

R18_LOWEDGE_REFERENCE_H2_CONTROLS = {
    0: [(102, 5), (78, 8), (96, 5), (84, 6)],
    1: [(102, 8), (78, 8), (96, 8), (84, 6)],
    2: [(102, 8), (78, 8), (90, 5), (72, 6)],
}
from ldpc_family.search_scoring import (
    candidate_from_vector as external_candidate_from_vector,
    evaluate_base as external_evaluate_base,
    place_info_edges as external_place_info_edges,
)
from ldpc_family.io_utils import (
    lifted_qc_matrix,
    read_matrix,
    write_aff3ct_qc,
    write_candidate_csv,
    write_matrix,
)
from ldpc_family.runners import (
    aff3ct_cmd,
    aff3ct_rows_score,
    parse_aff3ct_output,
    run_aff3ct,
    run_aff3ct_screen,
)
from ldpc_family.search_pipeline import (
    build_mode_search_plan,
    build_search_config,
    build_search_manifest,
    finalize_search_archive,
    generate_mode_candidates,
    lift_and_rank_mode_candidates,
    record_mode_selection,
    resolve_search_modes,
)


def gf2_rank(matrix: Sequence[Sequence[int]]) -> int:
    rows = [list(map(lambda x: x & 1, row)) for row in matrix]
    rank = 0
    n_rows = len(rows)
    n_cols = len(rows[0]) if rows else 0
    for col in range(n_cols):
        pivot = None
        for r in range(rank, n_rows):
            if rows[r][col]:
                pivot = r
                break
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for r in range(n_rows):
            if r != rank and rows[r][col]:
                rows[r] = [a ^ b for a, b in zip(rows[r], rows[rank])]
        rank += 1
        if rank == n_rows:
            break
    return rank


def row_weights(matrix: Sequence[Sequence[int]]) -> List[int]:
    return [sum(row) for row in matrix]


def col_weights(matrix: Sequence[Sequence[int]]) -> List[int]:
    if not matrix:
        return []
    return [sum(matrix[r][c] for r in range(len(matrix))) for c in range(len(matrix[0]))]


def variance(values: Sequence[int]) -> float:
    if not values:
        return 0.0
    mean = sum(values) / len(values)
    return sum((v - mean) ** 2 for v in values) / len(values)


MODE10_STRONG_INFO_SEEDS: List[List[int]] = [
    [4, 3, 2, 4, 3, 3, 3, 3, 4, 2, 3, 6, 2, 6, 4, 2],
    [4, 2, 4, 4, 3, 3, 6, 3, 2, 6, 3, 4, 2, 3, 3, 2],
    [3, 6, 6, 3, 3, 2, 4, 3, 3, 3, 2, 3, 4, 2, 3, 4],
    [3, 2, 3, 4, 4, 2, 2, 3, 3, 6, 6, 3, 3, 3, 2, 4],
    [2, 3, 2, 4, 4, 2, 3, 6, 3, 3, 3, 6, 3, 4, 3, 2],
    [3, 3, 4, 4, 3, 2, 4, 2, 6, 6, 3, 2, 3, 3, 2, 3],
]


def make_h2(mode: ModeSpec, variant_idx: int, flex_hint: int) -> Tuple[List[List[int]], H2Meta]:
    return external_make_h2(mode, variant_idx, flex_hint, gf2_rank)


def make_h2_lower_triangular(mode: ModeSpec, variant_idx: int, flex_hint: int) -> Tuple[List[List[int]], H2Meta]:
    """Strict lower-triangular H2 with a bidiagonal backbone.

    Backbone:
      H2[c, c] = 1
      H2[c + 1, c] = 1 for c < p - 1

    Flexible columns stay within the lower triangle, but unlike the earlier
    version they are selected in a type-based spread and can cover more of the
    matrix.  This keeps the bidiagonal backbone while giving the DE search a
    few controlled 3/4/5 columns to tune against the H1 placement.
    """
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1
        if c + 1 < p:
            h2[c + 1][c] = 1

    rng = random.Random(0xC0DEC0DE + 7919 * variant_idx + 17 * p)
    max_flex = max(2, min(h2_control_limits(mode)[1], max(2, p // 2)))
    flex_count = 1 + (flex_hint % max_flex)
    valid_cols = list(range(max(1, p - 2)))
    # Split the selectable columns into coarse "types" so the search can
    # express a broader family of H2 patterns without abandoning the bidiagonal
    # backbone.  This is closer in spirit to the type-based low-rate designs in
    # the literature than a fully random flex selection.
    buckets = [
        [c for c in valid_cols if c < max(1, p // 3)],
        [c for c in valid_cols if max(1, p // 3) <= c < max(2, (2 * p) // 3)],
        [c for c in valid_cols if c >= max(2, (2 * p) // 3)],
    ]
    bucket_order = [(variant_idx + flex_hint + i) % len(buckets) for i in range(len(buckets))]
    chosen: List[int] = []
    seen_cols = set()
    for j in range(flex_count):
        bucket = buckets[bucket_order[j % len(bucket_order)]]
        if not bucket:
            bucket = valid_cols
        bucket = sorted(bucket, key=lambda c: ((c * 37 + variant_idx * 11 + flex_hint * 19 + j * 23) % max(3, p), c))
        pick = None
        for c in bucket:
            if c not in seen_cols:
                pick = c
                break
        if pick is None:
            for c in valid_cols:
                if c not in seen_cols:
                    pick = c
                    break
        if pick is None:
            break
        seen_cols.add(pick)
        chosen.append(pick)
    flex_cols = sorted(chosen)
    flex_weights: List[int] = []
    for j, c in enumerate(flex_cols):
        room = p - c
        target = 3 + ((variant_idx + flex_hint + j) % 3)
        target = min(target, room)
        target = max(target, 2)
        flex_weights.append(target)
        current = sum(h2[r][c] for r in range(p))
        needed = max(0, target - current)
        rows = list(range(c + 2, p))
        # Spread extras across the lower triangle to avoid a single dense tail.
        if r12_tbp_phase_profile_enabled(mode):
            used_phases = {expanded_tbp_edge_phase(r, mode.info_cols + c) for r in range(p) if h2[r][c]}
            rows.sort(
                key=lambda r: (
                    expanded_tbp_edge_phase(r, mode.info_cols + c) in used_phases,
                    (r * 37 + variant_idx * 11 + c * 5) % p,
                    r,
                )
            )
        else:
            rows.sort(key=lambda r: ((r * 37 + variant_idx * 11 + c * 5) % p, r))
        for r in rows[:needed]:
            h2[r][c] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"lt_bidiag_joint{variant_idx:03d}_f{flex_hint:02d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank(h2),
    )
    return h2, meta


def make_h2_r14_nms_joint(mode: ModeSpec, variant_idx: int, flex_hint: int) -> Tuple[List[List[int]], H2Meta]:
    """r14 H2 profile for NMS/Cmodel-aware searching.

    r14 has only eight information columns, so the parity-side propagation
    pattern matters a lot.  This profile keeps the hardware-friendly strict
    lower-triangular bidiagonal backbone, but allows a wider, role-aware set of
    3/4/5 flex columns.  The tail is kept mostly degree 1/2 to avoid creating a
    dense NMS bottleneck; front/mid flex columns are what H1 anchors couple to.
    """
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1
        if c + 1 < p:
            h2[c + 1][c] = 1

    rng = random.Random(0xB14C0DE + 7919 * variant_idx + 193 * flex_hint + 17 * p)
    front = list(range(0, max(2, p // 4)))
    mid = list(range(max(2, p // 4), max(3, (2 * p) // 3)))
    tail_start = max(3, (2 * p) // 3)
    tail = list(range(tail_start, max(tail_start, p - 2)))

    # Most variants flex front/mid columns, with occasional light tail flex so
    # the search can still discover tail-supported winners.
    flex_budget = 2 + (flex_hint % max(2, min(5, p // 4)))
    pools = [front, mid, mid, front, tail]
    chosen: List[int] = []
    seen = set()
    for j in range(flex_budget):
        pool = pools[(variant_idx + flex_hint + j) % len(pools)]
        valid = [c for c in pool if 0 <= c < p - 2 and c not in seen]
        if not valid:
            valid = [c for c in range(p - 2) if c not in seen]
        if not valid:
            break
        valid.sort(key=lambda c: ((c * 41 + variant_idx * 17 + flex_hint * 23 + j * 7) % p, c))
        pick = valid[0]
        seen.add(pick)
        chosen.append(pick)

    flex_cols = sorted(chosen)
    flex_weights: List[int] = []
    for j, c in enumerate(flex_cols):
        # Front/mid columns can reach 5; tail flex is capped lower because NMS
        # suffered when late parity columns became dense bottlenecks.
        if c >= tail_start:
            target = 3 + ((variant_idx + j) % 2)
        else:
            target = 3 + ((variant_idx + flex_hint + j) % 3)
        target = min(target, p - c)
        target = max(target, 2)
        flex_weights.append(target)
        current = sum(h2[r][c] for r in range(p))
        candidates = list(range(c + 2, p))
        candidates.sort(
            key=lambda r: (
                r >= tail_start and c < tail_start,
                (r * 37 + c * 13 + variant_idx * 11 + flex_hint) % p,
                r,
            )
        )
        for r in candidates[: max(0, target - current)]:
            h2[r][c] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"r14_nms_joint_v{variant_idx:03d}_f{flex_hint:02d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank(h2),
    )
    return h2, meta


def make_h2_role_tail(mode: ModeSpec, variant_idx: int, flex_hint: int) -> Tuple[List[List[int]], H2Meta]:
    """Role-partitioned r12 H2: front starts propagation, mid flexes, tail stays light.

    The matrix is still strictly lower triangular with diagonal ones, hence
    trivially invertible.  Compared with the generic bidiagonal H2, the tail has
    more degree-1/2 columns and the 3/4/5 flex budget is concentrated in the
    front/mid region where it can couple with H1 anchors without overloading the
    parity tail.
    """
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    rng = random.Random(0xA17A11 + 7919 * variant_idx + 193 * flex_hint + 17 * p)
    front_end = max(2, p // 4)
    tail_start = max(front_end + 1, p - max(3, p // 3))
    mid_cols = list(range(front_end, max(front_end, tail_start - 1)))
    front_cols = list(range(0, max(1, front_end)))
    tail_cols = list(range(tail_start, p))

    # Front columns keep a strong degree-2 chain, occasionally degree 3.
    for c in front_cols:
        if c + 1 < p:
            h2[c + 1][c] = 1
        if c + 2 < p and ((variant_idx + c + flex_hint) % 4 == 0):
            h2[c + 2][c] = 1

    # Middle columns keep the chain and host most 3/4/5 flex degrees.
    for c in mid_cols:
        if c + 1 < p:
            h2[c + 1][c] = 1

    # Tail columns are deliberately light: about half remain degree 1 and the
    # rest degree 2.  This avoids turning the low-rate parity tail into a dense
    # check bottleneck.
    for c in tail_cols:
        if c + 1 < p and ((c + variant_idx + flex_hint) % 2 == 0):
            h2[c + 1][c] = 1

    flex_pool = [c for c in (front_cols + mid_cols) if c + 2 < p]
    rng.shuffle(flex_pool)
    flex_budget = 1 + (flex_hint % max(2, min(5, max(2, p // 4))))
    flex_cols = sorted(flex_pool[: min(flex_budget, len(flex_pool))])
    flex_weights: List[int] = []
    for j, c in enumerate(flex_cols):
        target = 3 + ((variant_idx + flex_hint + j) % 3)
        target = min(target, p - c)
        target = max(target, sum(h2[r][c] for r in range(p)))
        flex_weights.append(target)
        current = sum(h2[r][c] for r in range(p))
        candidates = list(range(c + 2, p))
        # Prefer front/mid rows; only spill into the tail if needed.
        candidates.sort(key=lambda r: (r >= tail_start, (r * 37 + c * 13 + variant_idx) % p, r))
        for r in candidates[: max(0, target - current)]:
            h2[r][c] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"role_tail_f{front_end}_t{tail_start}_v{variant_idx:03d}_h{flex_hint:02d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank(h2),
    )
    return h2, meta


def make_h2_banded_ldgm(parity_cols: int, variant_idx: int) -> Tuple[List[List[int]], H2Meta]:
    """Lower-triangular H2 with mostly degree-1/2 columns and a few 3/4/5 flex columns."""
    p = parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    rng = random.Random(0x4B4E444C + 7919 * variant_idx + 17 * p)
    if p >= 24:
        flex_count = max(4, p // 6)
    elif p >= 16:
        flex_count = max(3, p // 5)
    else:
        flex_count = max(2, p // 4)
    valid_cols = list(range(max(1, p - 2)))
    rng.shuffle(valid_cols)
    flex_cols = sorted(valid_cols[: min(flex_count, len(valid_cols))])
    flex_weights: List[int] = []

    for j, c in enumerate(flex_cols):
        target = 3 + ((variant_idx + j) % 3)
        target = min(target, p - c)
        target = max(target, 1)
        flex_weights.append(target)
        rows = list(range(c + 1, p))
        rows.sort(key=lambda r: ((r * 31 + variant_idx * 17 + c * 13) % p, r))
        for r in rows[: max(0, target - 1)]:
            h2[r][c] = 1

    # Lightweight lower-banded links: most non-flex columns become degree 2,
    # while a controlled subset remains pure diagonal degree 1.
    for c in range(p - 1):
        if c in flex_cols:
            continue
        if (c + variant_idx) % 3 != 0:
            h2[c + 1][c] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"banded_ldgm_{variant_idx:03d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank(h2),
    )
    return h2, meta


def relaxed_h2_order(parity_cols: int, variant_idx: int) -> List[int]:
    """Return a hidden topological order for a triangularizable H2 chain.

    The relaxed H2 profile keeps a bidiagonal *chain* but does not force that
    chain to follow the natural row order.  Edges are added from each column to
    the next row in this hidden order.  Therefore H2 is still I + nilpotent(A)
    under the hidden order, hence invertible over GF(2), while the visible
    matrix is no longer necessarily lower triangular.

    To keep the construction hardware-plausible, most variants only shuffle
    small local blocks instead of using an unconstrained random permutation.
    """
    p = parity_cols
    rng = random.Random(0xB1D14A6 + 1009 * variant_idx + 31 * p)
    style = variant_idx % 6
    if style == 0:
        return list(range(p))
    if style == 1:
        return list(reversed(range(p)))

    window = 3 + (variant_idx % 4)
    order: List[int] = []
    for start in range(0, p, window):
        block = list(range(start, min(p, start + window)))
        rng.shuffle(block)
        order.extend(block)

    # A second, still-local perturbation gives more H2 diversity without turning
    # the parity part into a fully random dense encoder.
    if style in {4, 5} and p >= 6:
        swaps = 1 + (variant_idx % max(1, p // 4))
        for _ in range(swaps):
            i = rng.randrange(0, p - 1)
            j = min(p - 1, i + rng.randrange(1, min(4, p - i)))
            order[i], order[j] = order[j], order[i]
    return order


def make_h2_relaxed(parity_cols: int, variant_idx: int) -> Tuple[List[List[int]], H2Meta]:
    """Triangularizable but not fixed-lower H2 with a bidiagonal chain.

    The diagonal is kept at one.  The second bidiagonal-like edge follows a
    hidden topological order, so the visible H2 can have both lower and upper
    off-diagonal entries.  A small number of columns are then lifted to target
    weights 3/4/5 by adding later nodes in the same hidden order, preserving
    nilpotence of the off-diagonal part and therefore invertibility.
    """
    p = parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    order = relaxed_h2_order(p, variant_idx)
    pos = {col: idx for idx, col in enumerate(order)}
    for a, b in zip(order, order[1:]):
        h2[b][a] = 1

    rng = random.Random(0xC0DEF1E2 + 7919 * variant_idx + 17 * p)
    if pexit_relaxed_h2_profile_enabled():
        max_flex = max(2, min(8, p // 3))
    else:
        max_flex = max(1, min(5, p // 5))
    flex_count = 1 + (variant_idx % max_flex)
    valid_cols = [c for c in range(p) if pos[c] + 2 < p]
    rng.shuffle(valid_cols)
    flex_cols = sorted(valid_cols[:flex_count])
    flex_weights: List[int] = []
    for j, c in enumerate(flex_cols):
        later_rows = order[pos[c] + 2 :]
        if pexit_relaxed_h2_profile_enabled():
            target = 3 + ((variant_idx + j) % 4)
        else:
            target = 3 + ((variant_idx + j) % 3)
        target = min(target, 2 + len(later_rows))
        target = max(target, 2)
        flex_weights.append(target)
        current = sum(h2[r][c] for r in range(p))
        needed = max(0, target - current)
        later_rows = sorted(later_rows, key=lambda r: ((r * 37 + variant_idx * 11 + c * 5) % p, r))
        for r in later_rows[:needed]:
            h2[r][c] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"relaxed_bidiag_order{variant_idx:03d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank(h2),
    )
    return h2, meta


def ldgm_tail_count(parity_cols: int) -> int:
    """Number of parity columns forced to degree one in LDGM-tail profile."""
    if parity_cols >= 28:
        return 12 + (parity_cols % 4)
    if parity_cols >= 24:
        return 8 + (parity_cols % 3)
    if parity_cols >= 16:
        return 4
    return max(1, parity_cols // 4)


def make_h2_ldgm_tail(parity_cols: int, variant_idx: int) -> Tuple[List[List[int]], H2Meta]:
    """Relaxed core plus pure diagonal LDGM tail.

    This follows the low-rate protograph idea from the CV-QKD/TBP literature:
    fix a simple LDGM-like parity tail to reduce the effective search space and
    let the core carry the higher-degree protection.  The last tail columns are
    degree-one parity variables.  The core remains a hidden-order bidiagonal
    chain with a few 3/4/5 flex columns.
    """
    p = parity_cols
    tail = min(max(0, ldgm_tail_count(p)), max(0, p - 4))
    core = p - tail
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    order = relaxed_h2_order(core, variant_idx)
    pos = {col: idx for idx, col in enumerate(order)}
    for a, b in zip(order, order[1:]):
        h2[b][a] = 1

    rng = random.Random(0x1D6D7A11 + 7919 * variant_idx + 17 * p)
    max_flex = max(1, min(5, core // 4))
    flex_count = 1 + (variant_idx % max_flex)
    valid_cols = [c for c in range(core) if pos[c] + 2 < core]
    rng.shuffle(valid_cols)
    flex_cols = sorted(valid_cols[:flex_count])
    flex_weights: List[int] = []
    for j, c in enumerate(flex_cols):
        later_rows = order[pos[c] + 2 :]
        target = 3 + ((variant_idx + j) % 3)
        target = min(target, 2 + len(later_rows))
        target = max(target, 2)
        flex_weights.append(target)
        current = sum(h2[r][c] for r in range(p))
        needed = max(0, target - current)
        later_rows = sorted(later_rows, key=lambda r: ((r * 37 + variant_idx * 11 + c * 5) % max(1, core), r))
        for r in later_rows[:needed]:
            h2[r][c] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"pexit_ldgm_tail{tail:02d}_order{variant_idx:03d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank(h2),
    )
    return h2, meta


def degree2_subgraph_acyclic(base: Sequence[Sequence[int]], info_cols: int) -> bool:
    return external_degree2_subgraph_acyclic(base, info_cols, col_weights)


def base_four_cycle_pair_count(base: Sequence[Sequence[int]]) -> int:
    return external_base_four_cycle_pair_count(base)


def base_six_cycle_ace_stats(base: Sequence[Sequence[int]], cap: int = 100000) -> Tuple[int, float]:
    return external_base_six_cycle_ace_stats(base, col_weights, cap=cap)


@lru_cache(maxsize=1)
def ga_hermite_nodes() -> Tuple[np.ndarray, np.ndarray]:
    return np.polynomial.hermite.hermgauss(20)


@lru_cache(maxsize=4096)
def j_function_cached(sigma_key: int) -> float:
    """ten-Brink J(sigma) by Gauss-Hermite quadrature.

    The input is an integer key for caching; actual sigma is key / 1000.  For a
    consistent Gaussian LLR L ~ N(sigma^2/2, sigma^2),
    J(sigma) = 1 - E[log2(1 + exp(-L))].
    """
    sigma = sigma_key / 1000.0
    if sigma <= 0.0:
        return 0.0
    if sigma >= 20.0:
        return 1.0
    xs, ws = ga_hermite_nodes()
    mu = 0.5 * sigma * sigma
    vals = mu + math.sqrt(2.0) * sigma * xs
    # log1p(exp(-x)) with a stable branch.
    logs = np.where(vals > 40.0, np.exp(-vals), np.log1p(np.exp(-vals)))
    expectation = float(np.dot(ws, logs) / math.sqrt(math.pi) / math.log(2.0))
    return max(0.0, min(1.0, 1.0 - expectation))


def j_function(sigma: float) -> float:
    return j_function_cached(int(round(max(0.0, min(20.0, sigma)) * 1000.0)))


@lru_cache(maxsize=4096)
def j_inverse_cached(mi_key: int) -> float:
    mi = mi_key / 1000000.0
    if mi <= 0.0:
        return 0.0
    if mi >= 1.0:
        return 20.0
    lo, hi = 0.0, 20.0
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        if j_function(mid) < mi:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def j_inverse(mi: float) -> float:
    return j_inverse_cached(int(round(max(0.0, min(1.0, mi)) * 1000000.0)))


def pexit_converges(
    base: Sequence[Sequence[int]],
    rate: float,
    ebn0_db: float,
    max_iter: int = 27,
    target_info_mi: float = 0.995,
    target_avg_all_mi: float = 0.0,
) -> bool:
    """Run Gaussian-approximation PEXIT on the concrete protograph topology."""
    mb = len(base)
    nb = len(base[0]) if base else 0
    if mb == 0 or nb == 0:
        return False
    info_cols = max(1, round(nb * rate))
    row_edges: List[List[int]] = [[] for _ in range(mb)]
    col_edges: List[List[int]] = [[] for _ in range(nb)]
    edge_rc: List[Tuple[int, int]] = []
    for r in range(mb):
        for c in range(nb):
            if base[r][c]:
                idx = len(edge_rc)
                edge_rc.append((r, c))
                row_edges[r].append(idx)
                col_edges[c].append(idx)
    if not edge_rc or any(not col_edges[c] for c in range(nb)):
        return False

    ebn0 = 10.0 ** (ebn0_db / 10.0)
    sigma_ch = math.sqrt(max(0.0, 8.0 * rate * ebn0))
    i_cv = [0.0 for _ in edge_rc]

    app_mi = [0.0 for _ in range(nb)]
    for _ in range(max_iter):
        i_vc = [0.0 for _ in edge_rc]
        for c in range(nb):
            ch2 = sigma_ch * sigma_ch
            inv_sq_sum = sum(j_inverse(i_cv[e]) ** 2 for e in col_edges[c])
            app_mi[c] = j_function(math.sqrt(ch2 + inv_sq_sum))
            for e in col_edges[c]:
                sigma2 = ch2 + sum(j_inverse(i_cv[e2]) ** 2 for e2 in col_edges[c] if e2 != e)
                i_vc[e] = j_function(math.sqrt(max(0.0, sigma2)))

        new_cv = [0.0 for _ in edge_rc]
        for r in range(mb):
            for e in row_edges[r]:
                sigma2 = 0.0
                for e2 in row_edges[r]:
                    if e2 == e:
                        continue
                    sigma2 += j_inverse(1.0 - i_vc[e2]) ** 2
                new_cv[e] = 1.0 - j_function(math.sqrt(max(0.0, sigma2)))
        i_cv = new_cv
        # Test the posterior after this round's CN update, not the previous one.
        for c in range(nb):
            sigma2 = sigma_ch * sigma_ch + sum(j_inverse(i_cv[e]) ** 2 for e in col_edges[c])
            app_mi[c] = j_function(math.sqrt(max(0.0, sigma2)))

        all_ok = True if target_avg_all_mi <= 0.0 else (sum(app_mi) / nb >= target_avg_all_mi)
        if min(app_mi[:info_cols]) >= target_info_mi and all_ok:
            return True
    return False


@lru_cache(maxsize=20000)
def pexit_threshold_from_key(base_key: Tuple[Tuple[int, ...], ...], rate: float, max_iter: int = 27) -> float:
    base = [list(row) for row in base_key]
    lo, hi = -1.0, 8.0
    if pexit_converges(base, rate, lo, max_iter=max_iter):
        return lo
    if not pexit_converges(base, rate, hi, max_iter=max_iter):
        return hi + 1.0
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if pexit_converges(base, rate, mid, max_iter=max_iter):
            hi = mid
        else:
            lo = mid
    return hi


def pexit_threshold_surrogate(base: Sequence[Sequence[int]], rate: float, max_iter: int = 27) -> float:
    """Concrete GA-PEXIT threshold estimate for the actual protograph topology.

    This replaces the earlier average-degree heuristic.  Lower is better.  The
    DE optimizes a message-passing threshold proxy. Final performance must be
    measured with the delivery fixed-point NMS model; AFF3CT SPA is diagnostic.
    """
    key = tuple(tuple(int(v) for v in row) for row in base)
    if max_iter < 1:
        raise ValueError("PEXIT iterations must be positive")
    return pexit_threshold_from_key(key, rate, max_iter)


def place_info_edges(
    mode: ModeSpec,
    h2: Sequence[Sequence[int]],
    info_weights: Sequence[int],
    seed: int,
) -> List[List[int]]:
    return external_place_info_edges(
        mode,
        h2,
        info_weights,
        seed,
        row_weights,
        min_info_col_weight,
        expanded_tbp_edge_phase,
    )


def candidate_from_vector(mode: ModeSpec, vector: Sequence[float], seed: int) -> Tuple[List[List[int]], H2Meta, List[int]]:
    return external_candidate_from_vector(
        mode,
        vector,
        seed,
        make_h2,
        default_info_weight_bounds,
        place_info_edges,
    )


def r14_nms_robustness_score(mode: ModeSpec, base: Sequence[Sequence[int]], cws: Sequence[int], rws: Sequence[int]) -> float:
    h2_rows = [sum(row[mode.info_cols :]) for row in base]
    info_rows = [sum(row[: mode.info_cols]) for row in base]
    h2_cols = cws[mode.info_cols :]
    info_cols = cws[: mode.info_cols]
    tail = h2_cols[-max(4, mode.parity_cols // 3) :]

    overloaded_rows = sum(max(0, r - 6) for r in rws)
    coupled_hot_rows = sum(max(0, info_rows[r] - 3) * max(0, h2_rows[r] - 3) for r in range(mode.mb))
    tail_heavy = sum(max(0, v - 2) for v in tail)
    high_anchor = sum(1 for v in info_cols if v >= 7)
    very_high_anchor = sum(1 for v in info_cols if v >= 10)
    low_info = sum(1 for v in info_cols if v <= 3)

    score = 0.0
    score += 0.045 * overloaded_rows
    score += 0.018 * coupled_hot_rows
    score += 0.030 * tail_heavy
    score += 0.070 * max(0, r14_nms_anchor_target(mode) - high_anchor)
    score += 0.030 * max(0, very_high_anchor - 1)
    score += 0.012 * max(0, low_info - 3)
    return score


def fast_leftbound_tbp_search_proxy(
    mode: ModeSpec,
    cws: Sequence[int],
    rws: Sequence[int],
    short4: int,
) -> float:
    """Cheap structural score for DE inner loops; lower is better.

    This is intentionally *not* a PEXIT threshold estimate.  It is a fast
    left-boundary prior that keeps the expensive GA-PEXIT out of the DE loop and
    leaves final performance comparisons to the delivery fixed-point NMS model.
    """
    edge_count = sum(cws)
    lo_edge, hi_edge, target_edge = r12_edge_band(mode)
    info_degrees = list(cws[: mode.info_cols])
    parity_degrees = list(cws[mode.info_cols :])
    anchor_count = sum(1 for v in info_degrees if v >= 6)
    strong_anchor_count = sum(1 for v in info_degrees if v >= 8)
    deg2_count = sum(1 for v in info_degrees if v == 2)
    tail = parity_degrees[-max(3, mode.parity_cols // 3) :]
    tail_heavy = sum(1 for v in tail if v >= 3)

    edge_penalty = 0.0
    if edge_count < lo_edge:
        edge_penalty += 0.080 * (lo_edge - edge_count)
    elif edge_count > hi_edge:
        edge_penalty += 0.045 * (edge_count - hi_edge)
    else:
        # Left-boundary screening favored cand063-like higher edge counts, so
        # weakly reward being above target while staying inside the band.
        edge_penalty += 0.0018 * max(0, target_edge - edge_count)
        edge_penalty -= 0.0012 * max(0, edge_count - target_edge)

    score = 1.05
    score += edge_penalty
    score += 0.0045 * variance(rws)
    score += 0.0030 * short4
    score += 0.060 * max(0, r12_anchor_target(mode) - anchor_count)
    score += 0.040 * max(0, 1 - strong_anchor_count) if mode.mode in {7, 8} else 0.0
    score += 0.020 * max(0, deg2_count - 6)
    score += 0.025 * max(0, tail_heavy - 2)
    score -= 0.010 * min(anchor_count, 4)
    return max(0.05, score)


def evaluate_base(mode: ModeSpec, cid: str, base: Sequence[Sequence[int]], meta: H2Meta, info_weights: Sequence[int]) -> CandidateMetrics:
    return external_evaluate_base(
        mode,
        cid,
        base,
        meta,
        info_weights,
        col_weights_fn=col_weights,
        row_weights_fn=row_weights,
        gf2_rank_fn=gf2_rank,
        min_info_col_weight_fn=min_info_col_weight,
        degree2_subgraph_acyclic_fn=degree2_subgraph_acyclic,
        base_four_cycle_pair_count_fn=base_four_cycle_pair_count,
        base_six_cycle_ace_stats_fn=base_six_cycle_ace_stats,
        variance_fn=variance,
        pexit_threshold_surrogate_fn=pexit_threshold_surrogate,
    )


def differential_search(mode: ModeSpec, seed: int, population: int, generations: int, keep: int) -> List[Tuple[List[float], float]]:
    rng = random.Random(seed)
    min_w, max_w = default_info_weight_bounds(mode)
    variant_max, flex_max = h2_control_limits(mode)
    if relaxed_h2_profile_enabled():
        variant_max = max(48, mode.parity_cols * 3)
        flex_max = max(2, min(8, mode.parity_cols // 3))
    bounds = [(float(min_w), float(max_w)) for _ in range(mode.info_cols)] + [
        (0.0, float(variant_max)),
        (0.0, float(flex_max)),
    ]

    def clip(vec: Sequence[float]) -> List[float]:
        return [max(lo, min(hi, v)) for v, (lo, hi) in zip(vec, bounds)]

    def rand_vec() -> List[float]:
        return [rng.uniform(lo, hi) for lo, hi in bounds]

    def mode10_seed_vec(seed_idx: int) -> List[float]:
        weights = [float(v) for v in MODE10_STRONG_INFO_SEEDS[seed_idx % len(MODE10_STRONG_INFO_SEEDS)]]
        # Keep the historical shape but allow a little drift, so the search can
        # improve rather than simply replay.
        for _ in range(1 + (seed_idx % 3)):
            src = rng.randrange(mode.info_cols)
            dst = rng.randrange(mode.info_cols)
            if src == dst or weights[src] <= min_w:
                continue
            if weights[dst] >= max_w:
                continue
            weights[src] -= 1.0
            weights[dst] += 1.0
        for _ in range(80):
            cur = int(round(sum(weights)))
            if cur == 50:
                break
            if cur < 50:
                k = rng.randrange(mode.info_cols)
                weights[k] = min(float(max_w), weights[k] + 1.0)
            else:
                candidates = [i for i, v in enumerate(weights) if v > min_w and v < 7]
                if not candidates:
                    candidates = [i for i, v in enumerate(weights) if v > min_w]
                weights[rng.choice(candidates)] -= 1.0
        variant = float((seed_idx * 7 + rng.randrange(0, max(1, variant_max))) % max(1, variant_max))
        flex_hint = float((seed_idx + rng.randrange(0, max(1, flex_max + 1))) % max(1, flex_max + 1))
        return weights + [variant, flex_hint]

    def r12_latency_seed_vec(seed_idx: int) -> List[float]:
        lo_edge, hi_edge, target_edge = r12_edge_band(mode)
        parity_edges_nominal = mode.parity_cols * 2 - 1
        info_target = target_edge - parity_edges_nominal - rng.choice([0, 1, 2, 3])
        info_target = max(mode.info_cols * min_w, min(mode.info_cols * max_w, info_target))
        templates = [
            [4, 3, 2, 4, 3, 3, 3, 3, 4, 2, 3, 6, 2, 6, 4, 2],
            [4, 2, 4, 4, 3, 3, 6, 3, 2, 6, 3, 4, 2, 3, 3, 2],
            [3, 3, 4, 4, 3, 2, 4, 2, 6, 6, 3, 2, 3, 3, 2, 3],
            [2, 3, 3, 4, 4, 5, 2, 4, 3, 6, 3, 5, 2, 4, 3, 3],
        ]
        weights = [float(v) for v in templates[seed_idx % len(templates)]]
        for i in range(len(weights)):
            if rng.random() < 0.28:
                weights[i] = float(rng.choice([2, 3, 3, 4, 4, 5]))
        for _ in range(r12_anchor_target(mode)):
            weights[rng.randrange(mode.info_cols)] = float(rng.choice([6, 7, 8]))
        for _ in range(120):
            cur = int(round(sum(weights)))
            if abs(cur - info_target) <= 2:
                break
            if cur < info_target:
                k = rng.randrange(mode.info_cols)
                weights[k] = min(float(max_w), weights[k] + 1.0)
            else:
                candidates = [i for i, v in enumerate(weights) if v > min_w and v < 7]
                if not candidates:
                    candidates = [i for i, v in enumerate(weights) if v > min_w]
                weights[rng.choice(candidates)] -= 1.0
        variant = float((seed_idx * 11 + rng.randrange(0, max(1, variant_max))) % max(1, variant_max))
        flex_hint = float(rng.randrange(0, max(1, flex_max + 1)))
        return weights + [variant, flex_hint]

    def r12_dense_seed_vec() -> List[float]:
        lo_edge, hi_edge, target_edge = r12_edge_band(mode)
        parity_edges = mode.parity_cols * 2 - 1
        # make_h2 always has at least one flex column, typically adding one or
        # more parity edges; keep info target slightly conservative.
        info_target = max(mode.info_cols * min_w, min(mode.info_cols * max_w, target_edge - parity_edges - 1))
        if r12_rowfree_profile_enabled(mode):
            weights = [float(rng.choice([2, 2, 3, 3, 4, 5, 6])) for _ in range(mode.info_cols)]
        else:
            weights = [float(rng.choice([2, 3, 3, 4, 4, 5])) for _ in range(mode.info_cols)]
        for _ in range(r12_anchor_target(mode)):
            weights[rng.randrange(mode.info_cols)] = float(rng.choice([7, 8, 9, 10, 11] if r12_rowfree_profile_enabled(mode) else [7, 8, 9, 10]))
        # Nudge total information edges into the desired band without removing
        # all degree-2 columns, which can still help threshold behavior.
        for _ in range(100):
            cur = int(round(sum(weights)))
            if abs(cur - info_target) <= 1:
                break
            if cur < info_target:
                k = rng.randrange(mode.info_cols)
                weights[k] = min(float(max_w), weights[k] + 1.0)
            else:
                candidates = [i for i, v in enumerate(weights) if v > min_w and v < 7]
                if not candidates:
                    candidates = [i for i, v in enumerate(weights) if v > min_w]
                weights[rng.choice(candidates)] -= 1.0
        variant = float(rng.randrange(0, max(13, mode.parity_cols // 2 + 1)))
        flex_hint = float(rng.randrange(0, max(1, flex_max)))
        return weights + [variant, flex_hint]

    def r14_nms_seed_vec() -> List[float]:
        lo_edge, hi_edge, target_edge = r14_edge_band(mode)
        parity_edges = mode.parity_cols * 2 - 1
        info_target = max(mode.info_cols * min_w, min(mode.info_cols * max_w, target_edge - parity_edges - 2))
        weights = [float(rng.choice([3, 4, 4, 5, 5, 6, 7])) for _ in range(mode.info_cols)]
        for _ in range(r14_nms_anchor_target(mode)):
            weights[rng.randrange(mode.info_cols)] = float(rng.choice([7, 8, 9, 10]))
        for _ in range(120):
            cur = int(round(sum(weights)))
            if abs(cur - info_target) <= 2:
                break
            if cur < info_target:
                k = rng.randrange(mode.info_cols)
                weights[k] = min(float(max_w), weights[k] + 1.0)
            else:
                candidates = [i for i, v in enumerate(weights) if v > min_w and v < 8]
                if not candidates:
                    candidates = [i for i, v in enumerate(weights) if v > min_w]
                weights[rng.choice(candidates)] -= 1.0
        variant = float(rng.randrange(0, max(24, mode.parity_cols * 3)))
        flex_hint = float(rng.randrange(0, max(1, flex_max)))
        return weights + [variant, flex_hint]

    def r18_mode1_seed_vec() -> List[float]:
        target_by_mode = {0: (31, 34), 1: (32, 35), 2: (34, 38)}
        target_lo, target_hi = target_by_mode.get(mode.mode, (32, 36))
        weights = [float(rng.choice([4, 5, 6, 7])) for _ in range(mode.info_cols)]
        anchor_count = 1 if mode.mode == 0 else min(2, mode.info_cols)
        anchor_slots = rng.sample(range(mode.info_cols), k=anchor_count)
        for idx in anchor_slots:
            weights[idx] = float(rng.choice([8, 9, 10, 11, 12, 13]))
        for _ in range(80):
            cur = int(round(sum(weights)))
            if target_lo <= cur <= target_hi:
                break
            if cur < target_lo:
                k = rng.randrange(mode.info_cols)
                weights[k] = min(float(max_w), weights[k] + 1.0)
            else:
                candidates = [i for i, v in enumerate(weights) if v > min_w and v < 8]
                if not candidates:
                    candidates = [i for i, v in enumerate(weights) if v > min_w]
                weights[rng.choice(candidates)] -= 1.0
        variant = float(rng.randrange(0, max(48, variant_max)))
        flex_hint = float(rng.randrange(0, max(1, flex_max + 1)))
        return weights + [variant, flex_hint]

    def r18_lowedge_seed_vec(seed_idx: int) -> List[float]:
        templates = R18_LOWEDGE_REFERENCE_INFO_WEIGHTS.get(mode.mode, [[8, 7, 9, 9]])
        controls = R18_LOWEDGE_REFERENCE_H2_CONTROLS.get(mode.mode, [(102, 5), (78, 8)])
        weights = [float(v) for v in templates[seed_idx % len(templates)]]
        target_by_mode = {0: (31, 34), 1: (32, 36), 2: (32, 34)}
        target_lo, target_hi = target_by_mode.get(mode.mode, (32, 35))
        # Small conservative drift around the archived low-edge families.
        for _ in range(seed_idx % 4):
            src = rng.randrange(mode.info_cols)
            dst = rng.randrange(mode.info_cols)
            if src == dst or weights[src] <= min_w or weights[dst] >= max_w:
                continue
            if sum(weights) <= target_lo and rng.random() < 0.65:
                continue
            if sum(weights) >= target_hi and rng.random() < 0.65:
                continue
            weights[src] -= 1.0
            weights[dst] += 1.0
        for _ in range(80):
            cur = int(round(sum(weights)))
            if target_lo <= cur <= target_hi:
                break
            if cur < target_lo:
                k = rng.randrange(mode.info_cols)
                weights[k] = min(float(max_w), weights[k] + 1.0)
            else:
                candidates = [i for i, v in enumerate(weights) if v > min_w]
                weights[rng.choice(candidates)] -= 1.0
        variant, flex_hint = controls[seed_idx % len(controls)]
        variant = float((variant + rng.choice([-6, -3, 0, 3, 6])) % max(1, variant_max + 1))
        flex_hint = float(max(0, min(flex_max, flex_hint + rng.choice([-1, 0, 0, 1]))))
        return weights + [variant, flex_hint]

    cache: Dict[Tuple[int, ...], float] = {}

    def score(vec: Sequence[float], idx: int) -> float:
        key = tuple(int(round(v)) for v in vec)
        if key not in cache:
            base, meta, profile = candidate_from_vector(mode, vec, seed + idx * 104729)
            metrics = evaluate_base(mode, "tmp", base, meta, profile)
            cache[key] = metrics.de_fitness + (0.0 if metrics.base_pass else 100.0)
        return cache[key]

    pop = [rand_vec() for _ in range(population)]
    if r12_mode10_targeted_profile_enabled(mode):
        seeded = min(population, max(16, population // 2))
        strong_count = min(seeded, max(8, population // 4))
        for i in range(strong_count):
            pop[i] = clip(mode10_seed_vec(i))
        for i in range(strong_count, seeded):
            pop[i] = clip(r12_dense_seed_vec())
    elif r12_latency_balanced_profile_enabled(mode):
        seeded = min(population, max(18, population // 2))
        light_count = min(seeded, max(10, population // 3))
        for i in range(light_count):
            pop[i] = clip(r12_latency_seed_vec(i))
        for i in range(light_count, seeded):
            pop[i] = clip(r12_dense_seed_vec())
    elif r12_finite_scoring_enabled(mode):
        seeded = min(population, max(8, population // 3))
        for i in range(seeded):
            pop[i] = clip(r12_dense_seed_vec())
    elif r14_nms_joint_profile_enabled(mode):
        seeded = min(population, max(8, population // 3))
        for i in range(seeded):
            pop[i] = clip(r14_nms_seed_vec())
    elif r18_lowedge_oddwarm_profile_enabled(mode):
        seeded = min(population, max(14, (2 * population) // 3))
        for i in range(seeded):
            pop[i] = clip(r18_lowedge_seed_vec(i))
    elif r18_mode1_single_diag_balanced_profile_enabled(mode):
        seeded = min(population, max(10, population // 2))
        for i in range(seeded):
            pop[i] = clip(r18_mode1_seed_vec())
    scores = [score(v, i) for i, v in enumerate(pop)]
    f = 0.72
    cr = 0.82
    for gen in range(generations):
        for i, target in enumerate(pop):
            choices = [j for j in range(population) if j != i]
            a, b, c = rng.sample(choices, 3)
            mutant = clip([pop[a][k] + f * (pop[b][k] - pop[c][k]) for k in range(len(bounds))])
            trial = target[:]
            forced = rng.randrange(len(bounds))
            for k in range(len(bounds)):
                if rng.random() < cr or k == forced:
                    trial[k] = mutant[k]
            trial_score = score(trial, gen * population + i)
            if trial_score <= scores[i]:
                pop[i] = trial
                scores[i] = trial_score

    ranked = sorted(zip(pop, scores), key=lambda x: x[1])
    out: List[Tuple[List[float], float]] = []
    seen = set()
    for vec, sc in ranked:
        key = tuple(int(round(v)) for v in vec)
        if key in seen:
            continue
        seen.add(key)
        out.append((vec, sc))
        if len(out) >= keep:
            break
    return out


def local_refine_vectors(mode: ModeSpec, vectors: Sequence[Tuple[List[float], float]], seed: int, steps: int, keep: int) -> List[Tuple[List[float], float]]:
    """Mode-specific finite-length local refinement around DE winners."""
    if steps <= 0:
        return list(vectors)[:keep]
    rng = random.Random(seed ^ 0x5EEDFACE)
    min_w, max_w = default_info_weight_bounds(mode)
    variant_max, flex_max = h2_control_limits(mode)
    if relaxed_h2_profile_enabled():
        variant_max = max(48, mode.parity_cols * 3)
        flex_max = max(2, min(8, mode.parity_cols // 3))

    def norm(vec: Sequence[float]) -> List[float]:
        out = [float(max(min_w, min(max_w, int(round(v))))) for v in vec[: mode.info_cols]]
        out.append(float(max(0, min(variant_max, int(round(vec[mode.info_cols]))))))
        out.append(float(max(0, min(flex_max, int(round(vec[mode.info_cols + 1]))))))
        return out

    def score(vec: Sequence[float], idx: int) -> float:
        base, meta, profile = candidate_from_vector(mode, vec, seed + idx * 104729)
        metrics = evaluate_base(mode, "local", base, meta, profile)
        if r14_nms_joint_profile_enabled(mode):
            base_six_count, base_six_risk = base_six_cycle_ace_stats(base, cap=18000)
            return (
                metrics.de_fitness
                + 0.002 * metrics.row_weight_var
                + 0.006 * metrics.four_cycle_pairs_base
                + 0.006 * base_six_risk
                + 0.0004 * base_six_count
                + (0.0 if metrics.base_pass else 100.0)
            )
        if r18_lowedge_oddwarm_profile_enabled(mode):
            cws = col_weights(base)
            rws = row_weights(base)
            info_edge_total = sum(cws[: mode.info_cols])
            edge_count = sum(cws)
            targets = {
                0: (86, 84, 92, 32, 30, 36),
                1: (89, 86, 92, 35, 32, 38),
                2: (89, 86, 92, 33, 31, 36),
            }.get(mode.mode, (88, 85, 92, 33, 31, 37))
            edge_target, edge_floor, edge_cap, info_target, info_floor, info_cap = targets
            odd_rows = sum(1 for value in rws if value % 2)
            base_six_count, base_six_risk = base_six_cycle_ace_stats(base, cap=18000)
            return (
                metrics.de_fitness
                + 0.010 * metrics.four_cycle_pairs_base
                + 0.006 * metrics.row_weight_var
                + 0.010 * base_six_risk
                + 0.0005 * base_six_count
                + 0.260 * max(0, edge_target - edge_count)
                + 1.000 * max(0, edge_floor - edge_count)
                + 0.045 * abs(edge_count - edge_target)
                + 0.850 * max(0, edge_count - edge_cap)
                + 0.200 * abs(info_edge_total - info_target)
                + 1.100 * max(0, info_floor - info_edge_total)
                + 0.950 * max(0, info_edge_total - info_cap)
                + 1.200 * max(0, odd_rows - 7)
                + (0.0 if metrics.base_pass else 100.0)
            )
        if r18_mode1_single_diag_balanced_profile_enabled(mode):
            cws = col_weights(base)
            parity_degrees = cws[mode.info_cols :]
            info_degrees = cws[: mode.info_cols]
            parity_edge_count = sum(parity_degrees)
            deg1_count = sum(1 for v in parity_degrees if v == 1)
            deg3_count = sum(1 for v in parity_degrees if v == 3)
            deg4p_count = sum(1 for v in parity_degrees if v >= 4)
            parity_var = variance(parity_degrees)
            anchor_count = sum(1 for v in info_degrees if v >= 8)
            info_edge_total = sum(info_degrees)
            base_six_count, base_six_risk = base_six_cycle_ace_stats(base, cap=24000)
            if parity_edge_count < 52:
                parity_edge_penalty = 0.030 * (52 - parity_edge_count)
            elif parity_edge_count > 58:
                parity_edge_penalty = 0.022 * (parity_edge_count - 58)
            else:
                parity_edge_penalty = 0.003 * abs(parity_edge_count - 55)
            return (
                metrics.de_fitness
                + 0.006 * metrics.four_cycle_pairs_base
                + 0.002 * metrics.row_weight_var
                + 0.008 * base_six_risk
                + 0.0006 * base_six_count
                + 0.028 * max(0, deg1_count - 6)
                + 0.014 * max(0, deg3_count - 4)
                + 0.100 * deg4p_count
                + 0.004 * parity_var
                + 0.016 * max(0, 2 - anchor_count)
                + 0.004 * abs(info_edge_total - 33)
                + parity_edge_penalty
                + (0.0 if metrics.base_pass else 100.0)
            )
        if r12_finite_scoring_enabled(mode):
            base_six_count, base_six_risk = base_six_cycle_ace_stats(base, cap=12000 if r12_rowfree_profile_enabled(mode) else 30000)
            if r12_mode10_targeted_profile_enabled(mode):
                info_rows = [sum(row[: mode.info_cols]) for row in base]
                return (
                    metrics.de_fitness
                    + 0.020 * max(0, metrics.four_cycle_pairs_base - 10)
                    + 0.010 * metrics.row_weight_var
                    + 0.050 * metrics.info_row_weight_var
                    + 0.200 * max(0, 2 - metrics.info_row_weight_min)
                    + 0.012 * base_six_risk
                    + 0.0010 * base_six_count
                    + 0.035 * abs(metrics.edge_count - 92)
                    + 0.003 * sum(max(0, v - 5) for v in info_rows)
                    + (0.0 if metrics.base_pass else 100.0)
                )
            row_var_weight = 0.0004 if r12_rowfree_profile_enabled(mode) else 0.004
            six_risk_weight = 0.006 if r12_rowfree_profile_enabled(mode) else 0.010
            six_count_weight = 0.0005 if r12_rowfree_profile_enabled(mode) else 0.001
            return (
                metrics.de_fitness
                + 0.006 * metrics.four_cycle_pairs_base
                + row_var_weight * metrics.row_weight_var
                + six_risk_weight * base_six_risk
                + six_count_weight * base_six_count
                + (0.0 if metrics.base_pass else 100.0)
            )
        # Stronger finite-length bias than the DE stage: prefer no base 4-cycle
        # opportunities and smooth row weights before lifting.
        return (
            metrics.de_fitness
            + 0.05 * metrics.four_cycle_pairs_base
            + 0.03 * metrics.row_weight_var
            + (0.0 if metrics.base_pass else 100.0)
        )

    pool: List[Tuple[List[float], float]] = []
    for idx, (vec, _) in enumerate(vectors):
        cur = norm(vec)
        cur_score = score(cur, idx)
        pool.append((cur, cur_score))
        temp = 1.0
        for step in range(steps):
            trial = cur[:]
            if rng.random() < 0.80:
                k = rng.randrange(mode.info_cols)
                trial[k] += rng.choice([-2, -1, 1, 2])
            else:
                if rng.random() < 0.5:
                    trial[mode.info_cols] += rng.choice([-3, -2, -1, 1, 2, 3])
                else:
                    trial[mode.info_cols + 1] += rng.choice([-2, -1, 1, 2])
            trial = norm(trial)
            trial_score = score(trial, idx * 10000 + step)
            if trial_score <= cur_score or rng.random() < math.exp(-(trial_score - cur_score) / max(temp, 1e-9)):
                cur, cur_score = trial, trial_score
                pool.append((cur, cur_score))
            temp *= 0.990
    seen = set()
    ranked: List[Tuple[List[float], float]] = []
    for vec, sc in sorted(pool, key=lambda item: item[1]):
        key = tuple(int(round(v)) for v in vec)
        if key in seen:
            continue
        seen.add(key)
        ranked.append((vec, sc))
        if len(ranked) >= keep:
            break
    return ranked


def parse_int_list(text: str) -> List[int]:
    if not text:
        return []
    return [int(x) for x in text.split(";") if x != ""]


def mode10_family_signature(row: CandidateMetrics) -> Tuple[str, str]:
    return row.h2_flex_cols, row.h2_flex_weights


def mode10_funnel_priority(row: CandidateMetrics) -> Tuple[float, ...]:
    cols = parse_int_list(row.h2_flex_cols)
    late_anchor = max(cols) if cols else -1
    return (
        0.0 if len(cols) == 5 else 1.0,
        0.0 if late_anchor >= 10 else 1.0,
        0.0 if row.edge_count == 92 else abs(float(row.edge_count) - 92.0),
        float(row.four_cycle_pairs_base),
        float(row.info_row_weight_min < 2),
        float(row.info_row_weight_var),
        float(row.row_weight_var),
        float(row.lift_four_cycles if row.lift_four_cycles >= 0 else 10**9),
        float(row.lift_six_ace_risk),
        float(row.pexit_threshold_db),
        float(row.de_fitness),
    )


def select_mode10_family_quota(
    rows: Sequence[CandidateMetrics],
    limit: int,
    *,
    max_per_signature: int,
    priority_key,
) -> List[CandidateMetrics]:
    counts: Dict[Tuple[str, str], int] = {}
    selected: List[CandidateMetrics] = []
    for row in sorted(rows, key=priority_key):
        key = mode10_family_signature(row)
        if counts.get(key, 0) >= max_per_signature:
            continue
        counts[key] = counts.get(key, 0) + 1
        selected.append(row)
        if len(selected) >= limit:
            return selected
    if len(selected) >= limit:
        return selected
    selected_ids = {id(row) for row in selected}
    for row in sorted(rows, key=priority_key):
        if id(row) in selected_ids:
            continue
        selected.append(row)
        if len(selected) >= limit:
            break
    return selected


def candidate_diversity_distance(a: CandidateMetrics, b: CandidateMetrics) -> float:
    """Distance used only to diversify which candidates enter lifting."""
    ai = parse_int_list(a.info_col_weights)
    bi = parse_int_list(b.info_col_weights)
    n = max(1, min(len(ai), len(bi)))
    info_dist = sum(abs(ai[i] - bi[i]) for i in range(n)) / n

    afc = set(parse_int_list(a.h2_flex_cols))
    bfc = set(parse_int_list(b.h2_flex_cols))
    union = afc | bfc
    flex_col_dist = 0.0 if not union else 1.0 - len(afc & bfc) / len(union)

    afw = parse_int_list(a.h2_flex_weights)
    bfw = parse_int_list(b.h2_flex_weights)
    m = max(1, min(len(afw), len(bfw)))
    flex_weight_dist = sum(abs(afw[i] - bfw[i]) for i in range(m)) / m if afw and bfw else float(bool(afw) != bool(bfw))

    edge_dist = abs(a.edge_count - b.edge_count) / 8.0
    h2_variant_dist = 0.0 if a.h2_variant == b.h2_variant else 1.0
    return info_dist + 1.2 * flex_col_dist + 0.6 * flex_weight_dist + edge_dist + 0.5 * h2_variant_dist


def lift_order_rows(mode: ModeSpec, rows: Sequence[CandidateMetrics], lift_top: int) -> List[CandidateMetrics]:
    """Order candidates for lifting.

    Historical profiles keep the old DE-ranked order.  r12_rowfree keeps a
    DE-ranked prefix, then greedily fills the rest of the lifting budget with
    candidates that are structurally different from the selected set.
    """
    ranked = sorted(rows, key=lambda r: (not r.base_pass, r.de_fitness, r.four_cycle_pairs_base, r.row_weight_var))
    if r18_lowedge_oddwarm_profile_enabled(mode):
        ranked = sorted(
            rows,
            key=lambda r: (
                not r.base_pass,
                r.edge_count,
                r.odd_row_count,
                r.four_cycle_pairs_base,
                r.row_weight_var,
                r.de_fitness,
            ),
        )
    if r12_leftbound_tbp_any_profile_enabled(mode):
        ranked = sorted(
            rows,
            key=lambda r: (
                not r.base_pass,
                r.pexit_threshold_db,
                -r.edge_count,
                r.de_fitness,
                r.row_weight_var,
            ),
        )
    if not (
        r12_rowfree_profile_enabled(mode)
        or r14_nms_joint_profile_enabled(mode)
        or r12_mode10_targeted_profile_enabled(mode)
        or r18_lowedge_oddwarm_profile_enabled(mode)
    ) or lift_top <= 2:
        return ranked

    eligible = [r for r in ranked if r.base_pass]
    ineligible = [r for r in ranked if not r.base_pass]
    if len(eligible) <= lift_top:
        return eligible + ineligible

    if r12_mode10_targeted_profile_enabled(mode):
        grouped: Dict[Tuple[str, str], List[CandidateMetrics]] = {}
        for cand in eligible:
            key = mode10_family_signature(cand)
            grouped.setdefault(key, []).append(cand)
        for items in grouped.values():
            items.sort(key=mode10_funnel_priority)
        ordered_groups = sorted(grouped.values(), key=lambda items: mode10_funnel_priority(items[0]))
        selected: List[CandidateMetrics] = []
        prefix_goal = max(4, min(lift_top, (2 * lift_top) // 3))
        round_idx = 0
        while len(selected) < prefix_goal:
            added = False
            for items in ordered_groups:
                if round_idx < len(items):
                    selected.append(items[round_idx])
                    added = True
                    if len(selected) >= prefix_goal:
                        break
            if not added:
                break
            round_idx += 1
        selected_ids = {id(item) for item in selected}
        remaining = [cand for cand in eligible if id(cand) not in selected_ids]
    else:
        prefix_count = max(2, min(len(eligible), lift_top // 2))
        selected = eligible[:prefix_count]
        remaining = eligible[prefix_count:]
    while len(selected) < lift_top and remaining:
        best_idx = 0
        best_score = -1e18
        for idx, cand in enumerate(remaining):
            min_dist = min(candidate_diversity_distance(cand, prev) for prev in selected)
            score = min_dist - 0.015 * idx
            if score > best_score:
                best_score = score
                best_idx = idx
        selected.append(remaining.pop(best_idx))
    return selected + remaining + ineligible


def run_mode10_aff3ct_funnel(
    mode_dir: Path,
    mode: ModeSpec,
    rows: Sequence[CandidateMetrics],
    *,
    snr_min: float = 1.85,
    snr_max: float = 2.00,
    snr_step: float = 0.05,
    max_fe: int = 30,
    max_frames: int = 40000,
    jobs: int = 3,
) -> Tuple[List[CandidateMetrics], List[Dict[str, object]]]:
    aff3ct = Path("external_tools/aff3ct/build/bin/aff3ct-4.2.1.exe")
    if not aff3ct.exists():
        return list(rows), []
    eligible = [row for row in rows if row.lift_success and row.qc_path]
    candidates = select_mode10_family_quota(
        eligible,
        20,
        max_per_signature=2,
        priority_key=mode10_funnel_priority,
    )
    if not candidates:
        return list(rows), []

    out_dir = mode_dir / "aff3ct_funnel"
    out_dir.mkdir(parents=True, exist_ok=True)

    def evaluate(row: CandidateMetrics) -> Dict[str, object]:
        qc_path = Path(row.qc_path)
        cmd = aff3ct_cmd(
            aff3ct,
            mode,
            qc_path,
            snr_min,
            snr_max,
            snr_step,
            max_fe,
            max_frames,
            20260526 + mode.mode * 100 + int(row.candidate_id[-3:]),
            1,
        )
        log_path = out_dir / f"{mode.stem}_{row.candidate_id}.log"
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(Path.cwd()),
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=1800,
            )
            stdout = proc.stdout
            returncode = proc.returncode
        except Exception as exc:
            stdout = f"# mode10 AFF3CT funnel failed for {row.candidate_id}: {exc}\n"
            returncode = -1
        log_path.write_text(stdout, encoding="utf-8", errors="replace")
        parsed = parse_aff3ct_output(stdout, mode, qc_path)
        score = aff3ct_rows_score(parsed) + 0.020 * row.lift_six_ace_risk
        if returncode != 0 or not parsed:
            score += 1e6
        first_below = ""
        for point in sorted(parsed, key=lambda item: float(item["ebn0_db"])):
            if float(point["ber"]) < 1.0e-5:
                first_below = f"{float(point['ebn0_db']):.2f}"
                break
        return {
            "candidate_id": row.candidate_id,
            "score": score,
            "returncode": returncode,
            "points": len(parsed),
            "first_below_1e5_db": first_below,
            "min_ber": min((float(p["ber"]) for p in parsed), default=1.0),
            "source_qc_path": row.qc_path,
        }

    results: List[Dict[str, object]] = []
    with ThreadPoolExecutor(max_workers=min(jobs, len(candidates))) as executor:
        futures = [executor.submit(evaluate, row) for row in candidates]
        for future in as_completed(futures):
            results.append(future.result())

    results.sort(key=lambda item: (float(item["score"]), str(item["candidate_id"])))
    fields = ["candidate_id", "score", "returncode", "points", "first_below_1e5_db", "min_ber", "source_qc_path"]
    with (out_dir / "aff3ct_funnel_summary.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)

    score_map = {str(item["candidate_id"]): float(item["score"]) for item in results}
    successful = {str(item["candidate_id"]) for item in results if int(item["returncode"]) == 0}
    reordered = sorted(
        rows,
        key=lambda row: (
            row.candidate_id not in successful,
            score_map.get(row.candidate_id, 1e18),
            not row.lift_success,
            row.lift_four_cycles if row.lift_four_cycles >= 0 else 10**9,
            row.lift_emd_score if row.lift_emd_score >= 0 else 10**18,
            row.lift_six_ace_risk,
            row.de_fitness,
        ),
    )
    return reordered, results


def edges(base: Sequence[Sequence[int]]) -> List[Tuple[int, int]]:
    return [(r, c) for r, row in enumerate(base) for c, v in enumerate(row) if v]


def count_lift_four_cycles(base: Sequence[Sequence[int]], shifts: Dict[Tuple[int, int], int], z: int) -> int:
    mb = len(base)
    nb = len(base[0]) if base else 0
    count = 0
    for r1 in range(mb):
        for r2 in range(r1 + 1, mb):
            common = [c for c in range(nb) if base[r1][c] and base[r2][c]]
            for i, c1 in enumerate(common):
                for c2 in common[i + 1 :]:
                    val = shifts[(r1, c1)] - shifts[(r1, c2)] - shifts[(r2, c1)] + shifts[(r2, c2)]
                    if val % z == 0:
                        count += 1
    return count


def count_lift_six_cycles(base: Sequence[Sequence[int]], shifts: Dict[Tuple[int, int], int], z: int, cap: int = 100000) -> int:
    mb = len(base)
    nb = len(base[0]) if base else 0
    count = 0
    for r1 in range(mb):
        for r2 in range(r1 + 1, mb):
            for r3 in range(r2 + 1, mb):
                common12 = [c for c in range(nb) if base[r1][c] and base[r2][c]]
                common23 = [c for c in range(nb) if base[r2][c] and base[r3][c]]
                common13 = [c for c in range(nb) if base[r1][c] and base[r3][c]]
                for c12 in common12:
                    for c23 in common23:
                        if c23 == c12:
                            continue
                        for c13 in common13:
                            if c13 == c12 or c13 == c23:
                                continue
                            val = (
                                shifts[(r1, c12)]
                                - shifts[(r2, c12)]
                                + shifts[(r2, c23)]
                                - shifts[(r3, c23)]
                                + shifts[(r3, c13)]
                                - shifts[(r1, c13)]
                            )
                            if val % z == 0:
                                count += 1
                                if count >= cap:
                                    return count
    return count


def lift_six_cycle_stats(base: Sequence[Sequence[int]], shifts: Dict[Tuple[int, int], int], z: int, cap: int = 1000000) -> Tuple[int, float]:
    """Return (number of lifted 6-cycles, low-ACE weighted risk).

    ACE/EMD intuition from the external SA/EMD tools: short cycles made of
    low-degree variable nodes are much more dangerous than cycles that have many
    extrinsic edges.  For a base 6-cycle, ACE is approximated as
    sum(column_degree - 2).  A zero/low ACE cycle is heavily penalized.
    """
    mb = len(base)
    nb = len(base[0]) if base else 0
    cdeg = col_weights(base)
    count = 0
    risk = 0.0
    for r1 in range(mb):
        for r2 in range(r1 + 1, mb):
            for r3 in range(r2 + 1, mb):
                common12 = [c for c in range(nb) if base[r1][c] and base[r2][c]]
                common23 = [c for c in range(nb) if base[r2][c] and base[r3][c]]
                common13 = [c for c in range(nb) if base[r1][c] and base[r3][c]]
                for c12 in common12:
                    for c23 in common23:
                        if c23 == c12:
                            continue
                        for c13 in common13:
                            if c13 == c12 or c13 == c23:
                                continue
                            val = (
                                shifts[(r1, c12)]
                                - shifts[(r2, c12)]
                                + shifts[(r2, c23)]
                                - shifts[(r3, c23)]
                                + shifts[(r3, c13)]
                                - shifts[(r1, c13)]
                            )
                            if val % z == 0:
                                ace = max(0, cdeg[c12] - 2) + max(0, cdeg[c23] - 2) + max(0, cdeg[c13] - 2)
                                count += 1
                                risk += 1.0 / float((ace + 1) ** 2)
                                if count >= cap:
                                    return count, risk
    return count, risk


def lift_proxy_score(base: Sequence[Sequence[int]], shifts: Dict[Tuple[int, int], int], z: int) -> Tuple[float, int, int, float]:
    """Fast ACE-dominant score used inside lifting retries.

    External EMD is used later to re-rank the best beam.  This proxy keeps the
    inner loop cheap while already prioritizing low-ACE risk over raw cycle
    counts.
    """
    f4 = count_lift_four_cycles(base, shifts, z)
    if f4:
        return 1.0e9 + 100000.0 * f4, f4, -1, 0.0
    s6, ace_risk = lift_six_cycle_stats(base, shifts, z, cap=100000)
    score = 250.0 * ace_risk + 1.0 * s6
    return score, f4, s6, ace_risk


def parse_emd_distribution_score(text: str) -> float:
    """Score EMD spectrum text from external_tools/EMD-Spectrum-LDPC.

    Lower is better.  Counts at small girth and small EMD are dangerous, so they
    receive much larger weights than high-EMD cycles.
    """
    current_girth: Optional[int] = None
    score = 0.0
    for raw in text.splitlines():
        line = raw.strip()
        m = re.match(r"girth\s*=\s*(\d+)\s+(\d+)\s+cycles", line)
        if m:
            current_girth = int(m.group(1))
            cycles = int(m.group(2))
            score += {4: 1.0e6, 6: 3.0e4, 8: 800.0, 10: 80.0, 12: 8.0}.get(current_girth, 1.0) * cycles
            continue
        if current_girth is None or not line or line.startswith("EMD"):
            continue
        parts = re.findall(r"\d+", line)
        if len(parts) < 2:
            continue
        emd, count = int(parts[0]), int(parts[1])
        girth_weight = {4: 2.0e6, 6: 6.0e4, 8: 1500.0, 10: 120.0, 12: 10.0}.get(current_girth, 1.0)
        score += girth_weight * count / float((emd + 1) ** 2)
    return score


def exact_lift_emd_score(base: Sequence[Sequence[int]], shifts: Dict[Tuple[int, int], int], z: int, upper_girth: int = 8) -> Optional[float]:
    exe = Path("external_tools/EMD-Spectrum-LDPC/bin/getEMDDistribution.exe")
    if not exe.exists():
        return None
    qc = lifted_qc_matrix(base, shifts)
    with tempfile.TemporaryDirectory(prefix="ldpc_emd_") as td:
        td_path = Path(td)
        in_path = td_path / "candidate.qc"
        out_path = td_path / "emd.out"
        write_aff3ct_qc(in_path, qc, z)
        try:
            subprocess.run(
                [str(exe), "-file", str(in_path), "-out", str(out_path), "-upperGirth", str(upper_girth)],
                cwd=str(Path.cwd()),
                text=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=20,
                check=False,
            )
        except Exception:
            return None
        if not out_path.exists():
            return None
        return parse_emd_distribution_score(out_path.read_text(encoding="ascii", errors="replace"))


def lift_greedy_sa(base: Sequence[Sequence[int]], z: int, seed: int, retries: int, sa_steps: int) -> Optional[Dict[Tuple[int, int], int]]:
    rng = random.Random(seed)
    e = edges(base)
    edge_set = set(e)
    mb = len(base)
    nb = len(base[0]) if base else 0

    best: Optional[Dict[Tuple[int, int], int]] = None
    best_score = 10**18
    beam: List[Tuple[float, Dict[Tuple[int, int], int]]] = []

    def remember(score: float, shifts: Dict[Tuple[int, int], int]) -> None:
        if any(old == shifts for _, old in beam):
            return
        beam.append((score, dict(shifts)))
        beam.sort(key=lambda item: item[0])
        del beam[6:]

    def choose_shift(r: int, c: int, choices: Sequence[int]) -> int:
        if not r12_tbp_phase_profile_enabled() or not choices:
            return rng.choice(list(choices))
        lo, hi = expanded_tbp_shift_preference(r, c, z)
        band_choices = [x for x in choices if lo <= x < hi]
        if band_choices and rng.random() < 0.82:
            return rng.choice(band_choices)
        return rng.choice(list(choices))

    def mutate_shift(r: int, c: int) -> int:
        if r12_tbp_phase_profile_enabled() and rng.random() < 0.72:
            lo, hi = expanded_tbp_shift_preference(r, c, z)
            if hi > lo:
                return rng.randrange(lo, hi)
        return rng.randrange(z)

    for attempt in range(retries):
        shifts: Dict[Tuple[int, int], int] = {}
        order = e[:]
        rng.shuffle(order)
        failed = False
        for r, c in order:
            forbidden = set()
            for r2 in range(mb):
                if r2 == r or (r2, c) not in shifts:
                    continue
                for c2 in range(nb):
                    if c2 == c:
                        continue
                    if (r, c2) in shifts and (r2, c2) in shifts and (r2, c) in edge_set:
                        forbidden.add((shifts[(r, c2)] + shifts[(r2, c)] - shifts[(r2, c2)]) % z)
            choices = [x for x in range(z) if x not in forbidden]
            if not choices:
                failed = True
                break
            shifts[(r, c)] = choose_shift(r, c, choices)
        if failed:
            continue
        score, f4, s6, risk = lift_proxy_score(base, shifts, z)
        if f4 == 0:
            remember(score, shifts)
            if score < best_score:
                best = dict(shifts)
                best_score = score
                if s6 == 0 and risk == 0.0:
                    break
    if best is None:
        return None

    current, current_score = dict(best), best_score
    temperature = max(1.0, float(current_score + 1))
    for step in range(sa_steps):
        trial = dict(current)
        changed = rng.choice(e)
        trial[changed] = mutate_shift(*changed)
        score, f4, _s6, _risk = lift_proxy_score(base, trial, z)
        if f4:
            temperature *= 0.995
            continue
        remember(score, trial)
        accept = score <= current_score
        if not accept:
            accept = rng.random() < math.exp(-(score - current_score) / max(temperature, 1e-9))
        if accept:
            current, current_score = trial, score
        if score < best_score:
            best, best_score = dict(trial), score
        temperature *= 0.995
    if (
        h2_banded_ldgm_profile_enabled()
        or pexit_relaxed_h2_profile_enabled()
        or r12_expanded_tbp_profile_enabled()
        or r12_leftbound_tbp_any_profile_enabled()
        or r18_mode1_diagflex_profile_enabled()
        or r18_mode1_single_diag_balanced_profile_enabled()
    ) and beam:
        exact_items: List[Tuple[float, float, Dict[Tuple[int, int], int]]] = []
        for proxy, shifts in beam[:4]:
            emd = exact_lift_emd_score(base, shifts, z, upper_girth=8)
            if emd is not None:
                exact_items.append((emd, proxy, shifts))
        if exact_items:
            exact_items.sort(key=lambda item: (item[0], item[1]))
            best = exact_items[0][2]
    return best


def infer_h2_meta(mode: ModeSpec, base: Sequence[Sequence[int]], variant: str) -> H2Meta:
    h2 = [list(row[mode.info_cols :]) for row in base]
    p = mode.parity_cols
    weights = col_weights(h2)
    backbone = [1 if c < p - 1 else 0 for c in range(p)]
    flex_cols = [c for c, w in enumerate(weights) if w > 1 + backbone[c]]
    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    return H2Meta(
        variant=variant,
        flex_cols=flex_cols,
        flex_weights=[weights[c] for c in flex_cols],
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank(h2),
    )


def warm_start_base_paths(text: str) -> List[Path]:
    if not text:
        return []
    return [Path(part.strip()) for part in text.split(",") if part.strip()]


def move_h1_edge(base: List[List[int]], mode: ModeSpec, rng: random.Random, prefer_anchor: bool = False) -> None:
    h2_rows = [sum(base[r][c] for c in range(mode.info_cols, mode.nb)) for r in range(mode.mb)]
    loads = row_weights(base)
    candidates = []
    for c in range(mode.info_cols):
        deg = sum(base[r][c] for r in range(mode.mb))
        if deg <= min_info_col_weight(mode):
            continue
        if prefer_anchor and deg < 5:
            continue
        rows = [r for r in range(mode.mb) if base[r][c]]
        if rows:
            candidates.append((c, rows))
    if not candidates:
        return
    c, rows = rng.choice(candidates)
    remove_r = max(rows, key=lambda r: (loads[r] + 0.8 * h2_rows[r], rng.random()))
    current = set(rows)
    add_options = [r for r in range(mode.mb) if r not in current]
    if not add_options:
        return
    add_r = min(add_options, key=lambda r: (loads[r] + 1.25 * h2_rows[r], rng.random()))
    if loads[remove_r] <= 1:
        return
    base[remove_r][c] = 0
    base[add_r][c] = 1


def break_h1_collision(base: List[List[int]], mode: ModeSpec, rng: random.Random) -> None:
    pair_count: Dict[Tuple[int, int], int] = {}
    for c in range(mode.nb):
        rows = [r for r in range(mode.mb) if base[r][c]]
        for i, a in enumerate(rows):
            for b in rows[i + 1 :]:
                key = (a, b) if a < b else (b, a)
                pair_count[key] = pair_count.get(key, 0) + 1

    best: Optional[Tuple[int, int, float]] = None
    for c in range(mode.info_cols):
        rows = [r for r in range(mode.mb) if base[r][c]]
        if len(rows) <= min_info_col_weight(mode):
            continue
        for r in rows:
            collision = 0
            for other in rows:
                if other == r:
                    continue
                key = (r, other) if r < other else (other, r)
                collision += pair_count.get(key, 0)
            score = collision + 0.01 * rng.random()
            if best is None or score > best[2]:
                best = (c, r, score)
    if best is None or best[2] <= 1.0:
        move_h1_edge(base, mode, rng)
        return
    c, remove_r, _ = best
    rows = [r for r in range(mode.mb) if base[r][c]]
    current = set(rows)
    loads = row_weights(base)
    add_options = [r for r in range(mode.mb) if r not in current]
    if not add_options or loads[remove_r] <= 1:
        return
    def add_score(r: int) -> float:
        coll = 0
        for other in rows:
            if other == remove_r:
                continue
            key = (r, other) if r < other else (other, r)
            coll += pair_count.get(key, 0)
        return 100.0 * coll + loads[r] + rng.random()
    add_r = min(add_options, key=add_score)
    base[remove_r][c] = 0
    base[add_r][c] = 1


def tweak_h2_flex(base: List[List[int]], mode: ModeSpec, rng: random.Random) -> None:
    p = mode.parity_cols
    h2_col0 = mode.info_cols
    if p <= 2:
        return
    c = rng.randrange(0, p - 1)
    rows = [r for r in range(p) if base[r][h2_col0 + c]]
    target = max(2, min(5, len(rows) + rng.choice([-1, 1, 1])))
    target = min(target, p - c)

    # Preserve strict lower-triangular invertibility and the bidiagonal chain.
    keep = {c}
    if c + 1 < p:
        keep.add(c + 1)
    extras = [r for r in range(c + 2, p)]
    rng.shuffle(extras)
    keep.update(extras[: max(0, target - len(keep))])
    for r in range(p):
        base[r][h2_col0 + c] = 1 if r in keep else 0


def generate_joint_warm_bases(mode: ModeSpec, paths: Sequence[Path], count: int, seed: int) -> List[Tuple[List[List[int]], H2Meta, List[int]]]:
    if not paths:
        raise ValueError("r12_joint_warm requires --warm-start-bases with one or more base matrix paths")
    sources = []
    for path in paths:
        base = read_matrix(path)
        if len(base) != mode.mb or len(base[0]) != mode.nb:
            raise ValueError(f"warm-start base shape mismatch for mode {mode.mode}: {path}")
        sources.append((path, base))

    rng = random.Random(seed ^ 0x51A7E)
    out: List[Tuple[List[List[int]], H2Meta, List[int]]] = []
    seen = set()
    if r12_mode10_targeted_profile_enabled(mode):
        for path, src in sources:
            key = tuple(tuple(row) for row in src)
            if key in seen:
                continue
            meta = infer_h2_meta(mode, src, f"mode10_warm_exact_{path.stem}")
            profile = col_weights(src)[: mode.info_cols]
            metrics = evaluate_base(mode, "warm_exact", src, meta, profile)
            if metrics.base_pass:
                seen.add(key)
                out.append(([row[:] for row in src], meta, profile))
            if len(out) >= count:
                return out
    attempts = 0
    while len(out) < count and attempts < count * 40:
        attempts += 1
        path, src = sources[attempts % len(sources)]
        base = [row[:] for row in src]
        if r12_mode10_targeted_profile_enabled(mode):
            # Old mode10 winners already have unusually low base 4-cycles.
            # Stay close to that topology: mostly move H1 edges, only rarely
            # touch H2 flex so a small exploration branch remains alive.
            mut_steps = 1 + (attempts % 4)
        else:
            mut_steps = 1 + (attempts % 7)
        for _ in range(mut_steps):
            roll = rng.random()
            if r12_mode10_targeted_profile_enabled(mode):
                if roll < 0.58:
                    break_h1_collision(base, mode, rng)
                elif roll < 0.90:
                    move_h1_edge(base, mode, rng, prefer_anchor=True)
                else:
                    tweak_h2_flex(base, mode, rng)
            elif roll < 0.45:
                break_h1_collision(base, mode, rng)
            elif roll < 0.75:
                move_h1_edge(base, mode, rng, prefer_anchor=True)
            else:
                tweak_h2_flex(base, mode, rng)

        key = tuple(tuple(row) for row in base)
        if key in seen:
            continue
        seen.add(key)
        meta = infer_h2_meta(mode, base, f"joint_warm_{path.stem}_v{len(out):03d}")
        profile = col_weights(base)[: mode.info_cols]
        metrics = evaluate_base(mode, "warm", base, meta, profile)
        if metrics.base_pass:
            out.append((base, meta, profile))
    return out


def generate_mode10_hybrid_candidates(
    plan,
    mode: ModeSpec,
    base_dir: Path,
    warm_paths: Sequence[Path],
) -> Tuple[List[CandidateMetrics], Dict[str, List[List[int]]]]:
    """Generate mode10 candidates from old-best neighborhoods plus free search.

    The warm branch preserves the low-4-cycle topology found in the historical
    winners.  The free branch keeps enough DE/refine budget to catch structures
    outside the old family instead of overfitting to cand026-like bases.
    """
    if not warm_paths:
        raise ValueError("mode10 hybrid generation requires warm_start_bases")
    warm_count = max(len(warm_paths), int(round(plan.num_base * 0.70)))
    warm_count = min(plan.num_base, warm_count)
    free_count = max(0, plan.num_base - warm_count)
    generated = generate_joint_warm_bases(mode, warm_paths, warm_count, plan.candidate_seed_base)
    if free_count:
        specs0 = differential_search(
            mode,
            plan.generation_seed,
            plan.de_population,
            plan.de_generations,
            max(free_count, plan.refine_keep // 2),
        )
        specs = local_refine_vectors(mode, specs0, plan.refine_seed, plan.local_steps, free_count)
        generated.extend(
            candidate_from_vector(mode, vec, plan.candidate_seed_base + (warm_count + idx) * 104729)
            for idx, (vec, _score) in enumerate(specs)
        )

    rows: List[CandidateMetrics] = []
    matrices: Dict[str, List[List[int]]] = {}
    seen = set()
    for _idx, (base, meta, profile) in enumerate(generated):
        key = tuple(tuple(row) for row in base)
        if key in seen:
            continue
        seen.add(key)
        candidate_id = f"cand{len(rows):03d}"
        rows.append(evaluate_base(mode, candidate_id, base, meta, profile))
        matrices[candidate_id] = base
        write_matrix(base_dir / f"{mode.stem}_{candidate_id}_base.txt", base)
        if len(rows) >= plan.num_base:
            break
    return rows, matrices


def generate_floor_latency_hybrid_candidates(
    plan,
    mode: ModeSpec,
    base_dir: Path,
    warm_paths: Sequence[Path],
) -> Tuple[List[CandidateMetrics], Dict[str, List[List[int]]]]:
    """Generate floor/latency candidates with warm neighborhoods plus free search.

    Warm starts keep known floor-relevant topologies in the pool, while the free
    branch preserves enough diversity to avoid overfitting to one old winner.
    """
    if not warm_paths:
        raise ValueError("floor/latency hybrid generation requires warm_start_bases")
    warm_count = max(len(warm_paths), int(round(plan.num_base * 0.65)))
    warm_count = min(plan.num_base, warm_count)
    free_count = max(0, plan.num_base - warm_count)
    generated = generate_joint_warm_bases(mode, warm_paths, warm_count, plan.candidate_seed_base)
    if free_count:
        specs0 = differential_search(
            mode,
            plan.generation_seed,
            plan.de_population,
            plan.de_generations,
            max(free_count, plan.refine_keep // 2),
        )
        specs = local_refine_vectors(mode, specs0, plan.refine_seed, plan.local_steps, free_count)
        generated.extend(
            candidate_from_vector(mode, vec, plan.candidate_seed_base + (warm_count + idx) * 104729)
            for idx, (vec, _score) in enumerate(specs)
        )

    rows: List[CandidateMetrics] = []
    matrices: Dict[str, List[List[int]]] = {}
    seen = set()
    for _idx, (base, meta, profile) in enumerate(generated):
        key = tuple(tuple(row) for row in base)
        if key in seen:
            continue
        seen.add(key)
        candidate_id = f"cand{len(rows):03d}"
        rows.append(evaluate_base(mode, candidate_id, base, meta, profile))
        matrices[candidate_id] = base
        write_matrix(base_dir / f"{mode.stem}_{candidate_id}_base.txt", base)
        if len(rows) >= plan.num_base:
            break
    return rows, matrices

def run_search(args: argparse.Namespace) -> None:
    set_search_profile(args.search_profile)
    config = build_search_config(args)
    root = Path(config.out_root)
    modes = resolve_search_modes(config)
    manifest = build_search_manifest(config, modes)
    all_rows: List[CandidateMetrics] = []
    warm_paths = warm_start_base_paths(config.warm_start_bases)
    for mode_id in modes:
        mode = MODES[mode_id]
        plan = build_mode_search_plan(config, mode)
        manifest.setdefault("effective_mode_plans", {})[str(mode.mode)] = {
            "num_base": plan.num_base,
            "de_population": plan.de_population,
            "de_generations": plan.de_generations,
            "refine_keep": plan.refine_keep,
            "local_steps": plan.local_steps,
            "lift_top": plan.lift_top,
            "lift_retries": plan.lift_retries,
            "sa_steps": plan.sa_steps,
            "keep_candidates": plan.keep_candidates,
            "search_profile": plan.search_profile,
            "use_joint_warm": plan.use_joint_warm,
            "compute_lift_emd": plan.compute_lift_emd,
        }
        mode_dir = root / mode.family / f"mode{mode.mode}_{mode.stem}"
        base_dir = mode_dir / "base"
        qc_dir = mode_dir / "qc"
        print(f"[SEARCH] mode={mode.mode} {mode.stem} mb={mode.mb} info={mode.info_cols} parity={mode.parity_cols}", flush=True)
        if (r12_mode7_floor_latency_profile_enabled(mode) or r12_mode8_floor_aware_profile_enabled(mode)) and warm_paths:
            rows, matrices = generate_floor_latency_hybrid_candidates(plan, mode, base_dir, warm_paths)
        elif r12_mode10_targeted_profile_enabled(mode) and warm_paths:
            rows, matrices = generate_mode10_hybrid_candidates(plan, mode, base_dir, warm_paths)
        else:
            rows, matrices = generate_mode_candidates(
                plan,
                mode,
                base_dir,
                warm_paths,
                generate_joint_warm_bases,
                differential_search,
                local_refine_vectors,
                candidate_from_vector,
                evaluate_base,
            )
        rows, lifted = lift_and_rank_mode_candidates(
            plan,
            mode,
            rows,
            matrices,
            qc_dir,
            lift_order_rows,
            lift_greedy_sa,
            count_lift_four_cycles,
            lift_six_cycle_stats,
            exact_lift_emd_score,
        )
        if r12_mode10_targeted_profile_enabled(mode):
            rows, funnel_results = run_mode10_aff3ct_funnel(mode_dir, mode, rows)
            if funnel_results:
                best_item = funnel_results[0]
                print(
                    f"[AFF3CT-FUNNEL] mode={mode.mode} top20_selected={best_item['candidate_id']} "
                    f"score={float(best_item['score']):.4f} first<1e-5={best_item['first_below_1e5_db'] or 'none'}",
                    flush=True,
                )
        write_candidate_csv(mode_dir / "candidate_summary.csv", rows)
        all_rows.extend(rows)
        record_mode_selection(root, manifest, mode, rows, plan.keep_candidates)
        print(f"[SEARCH] mode={mode.mode} lifted={lifted} best={manifest['selected'].get(str(mode.mode), {}).get('candidate_id', 'NONE')}", flush=True)
    finalize_search_archive(root, manifest, all_rows)
    print(f"[OK] search archive: {root}", flush=True)


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("search", help="run per-mode DE search and QC lifting")
    s.add_argument("--out-root", default="experiments/family_final")
    s.add_argument("--modes", default="all")
    s.add_argument("--seed", type=int, default=20260517)
    s.add_argument("--num-base", type=int, default=36)
    s.add_argument("--de-population", type=int, default=56)
    s.add_argument("--de-generations", type=int, default=18)
    s.add_argument("--local-steps", type=int, default=80)
    s.add_argument("--refine-keep", type=int, default=48)
    s.add_argument("--lift-top", type=int, default=18)
    s.add_argument("--lift-retries", type=int, default=2500)
    s.add_argument("--sa-steps", type=int, default=320)
    s.add_argument("--keep-candidates", type=int, default=4)
    s.add_argument(
        "--warm-start-bases",
        default="",
        help="comma-separated base matrix paths for r12_joint_warm; each base must match the requested mode shape",
    )
    s.add_argument(
        "--search-profile",
        choices=[
            "standard",
            "r12_finite",
            "r12_rowfree",
            "r12_joint_warm",
            "r12_h2_roles",
            "r12_expanded_tbp",
            "r12_leftbound_tbp",
            "r12_leftbound_tbp_fast",
            "r12_mode10_leftboost",
            R12_MODE10_SINGLE_DIAG_LIGHTFLEX_PROFILE,
            R12_LATENCY_BALANCED_PROFILE,
            R12_MODE7_FLOOR_LATENCY_PROFILE,
            R12_MODE8_FLOOR_AWARE_PROFILE,
            R14_NMS_PROFILE,
            "r18_mode1_diagflex",
            R18_MODE1_SINGLE_DIAG_BALANCED_PROFILE,
            R18_ODDROW_LT8_PROFILE,
            R18_LOWEDGE_ODDWARM_PROFILE,
            "relaxed_h2",
            "pexit_ldgm_tail",
            "pexit_relaxed_h2",
            "h2_banded_ldgm",
        ],
        default="standard",
        help="opt-in construction bias; r18_lowedge_oddwarm starts DE near the archived r18 low-edge bases and jointly gates odd row count <= 7, edge_count <= 92, and low H1 edge count; r18_oddrow_lt8 reuses the r18 single-diagonal balanced DE/lifting flow but requires odd row count <= 7 before candidates can pass to lifting; r18_mode1_single_diag_balanced is a r18 profile with strict lower-triangular single-diagonal H2, many light flex columns, mostly degree-2 parity repair, and near-band extra edges; r18_mode1_diagflex is a mode1-only r18 profile with strict lower-triangular single-diagonal H2 and 9 fixed 2/3/3/4/4/4/4/5/5 flex columns; r14_nms_joint is a r14-only Cmodel/NMS-aware profile with H1/H2 coupled row placement, wider H2 front/mid flex, candidate diversity lifting, and ACE/EMD finite-length screening; r12_latency_balanced applies mode10-inspired lighter H1 seeding and soft edge pressure to mode7/8/9 without hard edge filtering; r12_mode10_leftboost is a mode10-only targeted profile with a strict lower-triangular double-diagonal backbone, 5..8 light flex columns, stronger H1/H2 coupling, diversity-aware lifting, and a top-20 AFF3CT left-boundary funnel; r12_mode10_single_diag_lightflex is a mode10-only sibling profile with a strict lower-triangular single-diagonal backbone and many low-degree flex columns under the same targeted funnel; r12_leftbound_tbp_fast uses role-tail H2 plus q=4 TBP placement/lifting but replaces inner-loop GA-PEXIT with a fast structural proxy; r12_leftbound_tbp combines role-tail H2, q=4 TBP-style phase-aware placement/lifting, and low-PEXIT/high-edge lifting priority; r12_expanded_tbp keeps the external 32-column base but uses q=4 phase-aware H1/H2 placement and lifting initialization; r12_joint_warm mutates provided strong r12 bases with H1/H2-coupled local moves; r12_h2_roles uses a front/mid/tail H2 partition with a light parity tail; r12_rowfree keeps triangular H2 but weakens row-balance pressure and widens edge/anchor preferences; relaxed_h2 keeps H2 full-rank/diagonal/bidiagonal-chain but not fixed lower-triangular",
    )
    s.set_defaults(func=run_search)

    a = sub.add_parser("aff3ct", help="evaluate selected candidates with AFF3CT BP_HORIZONTAL_LAYERED + SPA")
    a.add_argument("--out-root", default="experiments/final11")
    a.add_argument("--modes", default="all")
    a.add_argument("--aff3ct", default=str(Path("external_tools/aff3ct/build/bin/aff3ct-4.2.1.exe")))
    a.add_argument("--snr-min", type=float, default=None)
    a.add_argument("--snr-max", type=float, default=None)
    a.add_argument("--snr-margin", type=float, default=0.35)
    a.add_argument("--snr-step", type=float, default=0.05)
    a.add_argument("--max-fe", type=int, default=30)
    a.add_argument("--max-frames", type=int, default=200000)
    a.add_argument("--threads", type=int, default=0)
    a.add_argument("--seed", type=int, default=20260517)
    a.add_argument("--timeout", type=int, default=3600)
    a.set_defaults(func=run_aff3ct)

    sc = sub.add_parser("aff3ct-screen", help="evaluate top lifted candidates per mode and update selected best by AFF3CT BP/SPA")
    sc.add_argument("--out-root", default="experiments/family_final")
    sc.add_argument("--modes", default="all")
    sc.add_argument("--aff3ct", default=str(Path("external_tools/aff3ct/build/bin/aff3ct-4.2.1.exe")))
    sc.add_argument("--screen-top", type=int, default=8)
    sc.add_argument("--snr-min", type=float, default=None)
    sc.add_argument("--snr-max", type=float, default=None)
    sc.add_argument("--snr-margin", type=float, default=0.25)
    sc.add_argument("--snr-step", type=float, default=0.25)
    sc.add_argument("--max-fe", type=int, default=12)
    sc.add_argument("--max-frames", type=int, default=3000)
    sc.add_argument("--threads", type=int, default=1)
    sc.add_argument("--jobs", type=int, default=1, help="number of concurrent AFF3CT candidate processes per mode")
    sc.add_argument("--seed", type=int, default=20260517)
    sc.add_argument("--timeout", type=int, default=900)
    sc.set_defaults(func=run_aff3ct_screen)

    return ap


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
