"""Base-matrix placement and scoring helpers."""

from __future__ import annotations

import random
from typing import Dict, List, Sequence, Tuple

from .mode_settings import (
    EXPANDED_TBP_Q,
    default_info_weight_bounds,
    r12_anchor_target,
    r12_edge_band,
    r12_finite_scoring_enabled,
    r12_fitness_weights,
    r14_edge_band,
    r14_nms_anchor_target,
    row_placement_weights,
)
from .models import CandidateMetrics, H2Meta, ModeSpec
from .profiles import (
    h2_banded_ldgm_profile_enabled,
    r18_lowedge_oddwarm_profile_enabled,
    r18_mode1_single_diag_balanced_profile_enabled,
    r18_oddrow_lt8_profile_enabled,
    r12_leftbound_tbp_fast_profile_enabled,
    r12_latency_balanced_profile_enabled,
    r12_mode7_floor_latency_profile_enabled,
    r12_mode8_floor_aware_profile_enabled,
    r12_mode10_leftboost_profile_enabled,
    r12_mode10_targeted_profile_enabled,
    r12_rowfree_profile_enabled,
    r12_tbp_phase_profile_enabled,
    r14_nms_joint_profile_enabled,
    relaxed_h2_profile_enabled,
)


R18_LOWEDGE_TARGETS = {
    0: {"edge": 86, "edge_floor": 84, "edge_cap": 92, "info": 32, "info_floor": 30, "info_cap": 36},
    1: {"edge": 89, "edge_floor": 86, "edge_cap": 92, "info": 35, "info_floor": 32, "info_cap": 38},
    2: {"edge": 89, "edge_floor": 86, "edge_cap": 92, "info": 33, "info_floor": 31, "info_cap": 36},
}


def r18_lowedge_targets(mode: ModeSpec) -> Dict[str, int]:
    return R18_LOWEDGE_TARGETS.get(
        mode.mode,
        {"edge": 88, "edge_floor": 85, "edge_cap": 92, "info": 33, "info_floor": 31, "info_cap": 37},
    )


def place_info_edges(
    mode: ModeSpec,
    h2: Sequence[Sequence[int]],
    info_weights: Sequence[int],
    seed: int,
    row_weights_fn,
    min_info_col_weight_fn,
    expanded_tbp_edge_phase_fn,
) -> List[List[int]]:
    rng = random.Random(seed)
    mb = mode.mb
    base = [[0 for _ in range(mode.nb)] for _ in range(mb)]
    for r in range(mb):
        for pc in range(mode.parity_cols):
            base[r][mode.info_cols + pc] = h2[r][pc]

    load = row_weights_fn(base)
    h2_row = row_weights_fn(h2)
    h2_mean = sum(h2_row) / len(h2_row) if h2_row else 0.0
    info_total = sum(info_weights)
    avg_info_per_row = info_total / mb if mb else 0.0
    coupling_gain = 0.35 if r12_mode10_targeted_profile_enabled(mode) else 0.40
    row_targets = [
        max(1.0, min(float(mode.info_cols), avg_info_per_row + coupling_gain * (h2_mean - rw)))
        for rw in h2_row
    ]
    balance_weight, load_weight = row_placement_weights(mode)
    pair_count: Dict[Tuple[int, int], int] = {}
    for c in range(mode.info_cols, mode.nb):
        rows = [r for r in range(mb) if base[r][c]]
        for i, a in enumerate(rows):
            for b in rows[i + 1 :]:
                pair_count[(a, b)] = pair_count.get((a, b), 0) + 1

    col_order = list(range(mode.info_cols))
    col_order.sort(key=lambda c: (-info_weights[c], c))
    for c in col_order:
        target = min(max(min_info_col_weight_fn(mode), int(info_weights[c])), mb)
        chosen: List[int] = []
        for _ in range(target):
            best_r = None
            best_score = None
            for r in range(mb):
                if r in chosen:
                    continue
                collision = 0
                for a in chosen:
                    key = (a, r) if a < r else (r, a)
                    collision += pair_count.get(key, 0)
                balance = abs((load[r] + 1) - row_targets[r])
                phase_penalty = 0.0
                if r12_tbp_phase_profile_enabled(mode):
                    phase = expanded_tbp_edge_phase_fn(r, c)
                    used_phases = [expanded_tbp_edge_phase_fn(a, c) for a in chosen]
                    phase_penalty += 30.0 * used_phases.count(phase)
                    if info_weights[c] >= 5:
                        phase_penalty += 6.0 * abs(len(set(used_phases + [phase])) - min(len(chosen) + 1, EXPANDED_TBP_Q))
                h2_penalty = 0.0
                if r12_mode10_targeted_profile_enabled(mode):
                    h1_load = load[r] - h2_row[r]
                    h2_penalty += 1.0 * max(0.0, h2_row[r] - h2_mean)
                    h2_penalty += 0.20 * abs(h2_row[r] - h2_mean)
                    h2_penalty += 12.0 * max(0.0, 2.0 - (h1_load + 1.0))
                parity_penalty = 0.0
                if r18_lowedge_oddwarm_profile_enabled(mode):
                    after_load = load[r] + 1
                    h1_load = load[r] - h2_row[r]
                    parity_penalty += 35.0 if after_load % 2 else -8.0
                    parity_penalty += 20.0 * max(0.0, after_load - 4.0)
                    parity_penalty += 1.0 * max(0.0, h1_load - 2.0)
                score = (
                    collision * 1000.0
                    + balance * balance_weight
                    + load[r] * load_weight
                    + h2_penalty
                    + parity_penalty
                    + phase_penalty
                    + rng.random()
                    + 0.03 * abs(r - (mb - 1) * (c + 1) / (mode.info_cols + 1))
                )
                if best_score is None or score < best_score:
                    best_score = score
                    best_r = r
            assert best_r is not None
            chosen.append(best_r)
            base[best_r][c] = 1
            load[best_r] += 1
        chosen.sort()
        for i, a in enumerate(chosen):
            for b in chosen[i + 1 :]:
                pair_count[(a, b)] = pair_count.get((a, b), 0) + 1
    if r12_mode10_targeted_profile_enabled(mode):
        _rebalance_mode10_info_edges(base, mode, pair_count, min_info_col_weight_fn, rng)
    if r18_lowedge_oddwarm_profile_enabled(mode):
        _rebalance_r18_lowedge_parity(base, mode, rng)
    return base


def _rebalance_r18_lowedge_parity(base: List[List[int]], mode: ModeSpec, rng: random.Random) -> None:
    """Repair H1 placement parity while preserving information column weights."""
    for _ in range(240):
        rws = [sum(row) for row in base]
        odd_rows = [r for r, value in enumerate(rws) if value % 2]
        if len(odd_rows) <= 7:
            return
        odd_set = set(odd_rows)
        best_move = None
        best_score = None
        for c in range(mode.info_cols):
            col_rows = [r for r in range(mode.mb) if base[r][c]]
            col_set = set(col_rows)
            sources = [r for r in col_rows if r in odd_set and rws[r] > 1]
            targets = [r for r in odd_rows if r not in col_set and rws[r] < 4]
            for src in sources:
                other_rows = [r for r in col_rows if r != src]
                removed_pairs = sum(1 for r in other_rows if src != r)
                for dst in targets:
                    if dst == src:
                        continue
                    added_pairs = sum(1 for r in other_rows if dst != r)
                    row_shape_penalty = 0.25 * abs((rws[src] - 1) - 2.0) + 0.25 * abs((rws[dst] + 1) - 4.0)
                    score = (added_pairs - removed_pairs) + row_shape_penalty + 0.01 * rng.random()
                    if best_score is None or score < best_score:
                        best_score = score
                        best_move = (c, src, dst)
        if best_move is None:
            return
        c, src, dst = best_move
        base[src][c] = 0
        base[dst][c] = 1


def _rebalance_mode10_info_edges(
    base: List[List[int]],
    mode: ModeSpec,
    pair_count: Dict[Tuple[int, int], int],
    min_info_col_weight_fn,
    rng: random.Random,
) -> None:
    mb = mode.mb
    h2_row = [sum(base[r][c] for c in range(mode.info_cols, mode.nb)) for r in range(mb)]
    h2_mean = sum(h2_row) / len(h2_row) if h2_row else 0.0
    for _ in range(max(6, mode.info_cols)):
        loads = [sum(base[r]) for r in range(mb)]
        h1_loads = [sum(base[r][c] for c in range(mode.info_cols)) for r in range(mb)]
        best_move = None
        best_gain = 0.0
        for c in range(mode.info_cols):
            rows = [r for r in range(mb) if base[r][c]]
            if len(rows) <= min_info_col_weight_fn(mode):
                continue
            remove_r = max(
                rows,
                key=lambda r: (
                    1.0 * max(0.0, h2_row[r] - h2_mean)
                    + 0.8 * loads[r]
                    + sum(pair_count.get((min(r, o), max(r, o)), 0) for o in rows if o != r),
                    r,
                ),
            )
            current = set(rows)
            add_options = [r for r in range(mb) if r not in current]
            for add_r in add_options:
                if h1_loads[remove_r] <= 2:
                    continue
                collision_delta = 0
                for other in rows:
                    if other == remove_r:
                        continue
                    collision_delta += pair_count.get((min(add_r, other), max(add_r, other)), 0)
                    collision_delta -= pair_count.get((min(remove_r, other), max(remove_r, other)), 0)
                gain = (
                    1.0 * max(0.0, h2_row[remove_r] - h2_mean)
                    - 1.0 * max(0.0, h2_row[add_r] - h2_mean)
                    + 0.5 * (loads[remove_r] - loads[add_r])
                    + 1.5 * max(0, 2 - h1_loads[add_r])
                    - 0.8 * collision_delta
                )
                gain += 0.02 * rng.random()
                if gain > best_gain:
                    best_gain = gain
                    best_move = (c, remove_r, add_r)
        if best_move is None or best_gain <= 0.35:
            break
        c, remove_r, add_r = best_move
        base[remove_r][c] = 0
        base[add_r][c] = 1


def candidate_from_vector(
    mode: ModeSpec,
    vector: Sequence[float],
    seed: int,
    make_h2_fn,
    min_info_weight_bounds_fn,
    place_info_edges_fn,
) -> Tuple[List[List[int]], H2Meta, List[int]]:
    min_w, max_w = min_info_weight_bounds_fn(mode)
    info_weights = [min(max_w, max(min_w, int(round(v)))) for v in vector[: mode.info_cols]]
    variant_idx = max(0, int(round(vector[mode.info_cols])))
    flex_hint = max(0, int(round(vector[mode.info_cols + 1])))
    h2, meta = make_h2_fn(mode, variant_idx, flex_hint)
    base = place_info_edges_fn(mode, h2, info_weights, seed)
    return base, meta, info_weights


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
    variance_fn,
) -> float:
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
        edge_penalty += 0.0018 * max(0, target_edge - edge_count)
        edge_penalty -= 0.0012 * max(0, edge_count - target_edge)

    score = 1.05
    score += edge_penalty
    score += 0.0045 * variance_fn(rws)
    score += 0.0030 * short4
    score += 0.060 * max(0, r12_anchor_target(mode) - anchor_count)
    score += 0.040 * max(0, 1 - strong_anchor_count) if mode.mode in {7, 8} else 0.0
    score += 0.020 * max(0, deg2_count - 6)
    score += 0.025 * max(0, tail_heavy - 2)
    score -= 0.010 * min(anchor_count, 4)
    return max(0.05, score)


def evaluate_base(
    mode: ModeSpec,
    cid: str,
    base: Sequence[Sequence[int]],
    meta: H2Meta,
    info_weights: Sequence[int],
    *,
    col_weights_fn,
    row_weights_fn,
    gf2_rank_fn,
    min_info_col_weight_fn,
    degree2_subgraph_acyclic_fn,
    base_four_cycle_pair_count_fn,
    base_six_cycle_ace_stats_fn,
    variance_fn,
    pexit_threshold_surrogate_fn,
) -> CandidateMetrics:
    cws = col_weights_fn(base)
    rws = row_weights_fn(base)
    odd_rows = sum(1 for value in rws if value % 2)
    info_row_degrees = [sum(row[: mode.info_cols]) for row in base]
    h2 = [row[mode.info_cols :] for row in base]
    h2_rank = gf2_rank_fn(h2)
    info_ok = all(cws[c] >= min_info_col_weight_fn(mode) for c in range(mode.info_cols))
    if h2_banded_ldgm_profile_enabled():
        h2_ok = h2_rank == mode.parity_cols and meta.lower_triangular and meta.diagonal_ones
    elif relaxed_h2_profile_enabled():
        h2_ok = h2_rank == mode.parity_cols and meta.diagonal_ones
    else:
        h2_ok = h2_rank == mode.parity_cols and meta.lower_triangular and meta.diagonal_ones
    deg2_ok = degree2_subgraph_acyclic_fn(base, mode.info_cols)
    short4 = base_four_cycle_pair_count_fn(base)
    if r12_leftbound_tbp_fast_profile_enabled(mode) or r12_mode10_targeted_profile_enabled(mode):
        pexit = fast_leftbound_tbp_search_proxy(mode, cws, rws, short4, variance_fn)
    else:
        pexit = pexit_threshold_surrogate_fn(base, mode.rate)

    if r14_nms_joint_profile_enabled(mode):
        edge_count = sum(cws)
        lo_edge, hi_edge, target_edge = r14_edge_band(mode)
        base_six_count, base_six_risk = base_six_cycle_ace_stats_fn(base, cap=30000)
        if edge_count < lo_edge:
            edge_penalty = 0.070 * (lo_edge - edge_count)
        elif edge_count > hi_edge:
            edge_penalty = 0.050 * (edge_count - hi_edge)
        else:
            edge_penalty = 0.0025 * abs(edge_count - target_edge)
        fitness = (
            pexit
            + 0.0015 * variance_fn(rws)
            + 0.0050 * short4
            + 0.0100 * base_six_risk
            + 0.0007 * base_six_count
            + edge_penalty
            + r14_nms_robustness_score(mode, base, cws, rws)
            + (0 if deg2_ok else 3.0)
        )
    elif r18_mode1_single_diag_balanced_profile_enabled(mode):
        info_degrees = cws[: mode.info_cols]
        parity_degrees = cws[mode.info_cols :]
        edge_count = sum(cws)
        parity_edge_count = sum(parity_degrees)
        deg1_count = sum(1 for v in parity_degrees if v == 1)
        deg3_count = sum(1 for v in parity_degrees if v == 3)
        deg4p_count = sum(1 for v in parity_degrees if v >= 4)
        anchor_count = sum(1 for v in info_degrees if v >= 8)
        light_info = sum(1 for v in info_degrees if v <= 4)
        info_edge_total = sum(info_degrees)
        parity_var = variance_fn(parity_degrees)
        oddrow_over = max(0, odd_rows - 7) if r18_oddrow_lt8_profile_enabled(mode) else 0
        lowedge_odd_over = max(0, odd_rows - 7) if r18_lowedge_oddwarm_profile_enabled(mode) else 0
        lowedge_penalty = 0.0
        if r18_lowedge_oddwarm_profile_enabled(mode):
            targets = r18_lowedge_targets(mode)
            edge_target = targets["edge"]
            info_target = targets["info"]
            edge_floor = targets["edge_floor"]
            edge_cap = targets["edge_cap"]
            info_floor = targets["info_floor"]
            info_cap = targets["info_cap"]
            lowedge_penalty += 0.240 * max(0, edge_target - edge_count)
            lowedge_penalty += 0.900 * max(0, edge_floor - edge_count)
            lowedge_penalty += 0.030 * abs(edge_count - edge_target)
            lowedge_penalty += 0.550 * max(0, edge_count - edge_cap)
            lowedge_penalty += 0.180 * abs(info_edge_total - info_target)
            lowedge_penalty += 0.950 * max(0, info_floor - info_edge_total)
            lowedge_penalty += 0.700 * max(0, info_edge_total - info_cap)
            lowedge_penalty += 0.850 * lowedge_odd_over
            lowedge_penalty += 0.020 * max(0, max(rws) - 4)
        if parity_edge_count < 52:
            parity_edge_penalty = 0.020 * (52 - parity_edge_count)
        elif parity_edge_count > 58:
            parity_edge_penalty = 0.015 * (parity_edge_count - 58)
        else:
            parity_edge_penalty = 0.0025 * abs(parity_edge_count - 55)
        pexit_weight = 0.18 if r18_lowedge_oddwarm_profile_enabled(mode) else 1.0
        info_target_penalty = (
            0.004 * abs(info_edge_total - 33)
            if not r18_lowedge_oddwarm_profile_enabled(mode)
            else 0.0
        )
        anchor_penalty = (
            0.018 * max(0, 2 - anchor_count)
            if not r18_lowedge_oddwarm_profile_enabled(mode)
            else 0.006 * max(0, 1 - anchor_count)
        )
        fitness = (
            pexit_weight * pexit
            + 0.008 * variance_fn(rws)
            + 0.010 * short4
            + 0.028 * max(0, deg1_count - 6)
            + 0.016 * max(0, deg3_count - 4)
            + 0.080 * deg4p_count
            + 0.006 * parity_var
            + anchor_penalty
            + 0.010 * max(0, light_info - 1)
            + info_target_penalty
            + parity_edge_penalty
            + 0.45 * oddrow_over
            + lowedge_penalty
            + (0 if deg2_ok else 3.0)
        )
    elif r12_finite_scoring_enabled(mode):
        edge_count = sum(cws)
        lo_edge, hi_edge, target_edge = r12_edge_band(mode)
        info_degrees = cws[: mode.info_cols]
        anchor_count = sum(1 for v in info_degrees if v >= 6)
        strong_anchor_count = sum(1 for v in info_degrees if v >= 8)
        deg2_count = sum(1 for v in info_degrees if v == 2)
        weights = r12_fitness_weights(mode)
        base_six_cap = 20000 if r12_rowfree_profile_enabled(mode) else 50000
        base_six_count, base_six_risk = base_six_cycle_ace_stats_fn(base, cap=base_six_cap)
        edge_penalty = 0.0
        if edge_count < lo_edge:
            edge_penalty += weights["edge_low"] * (lo_edge - edge_count)
        elif edge_count > hi_edge:
            edge_penalty += weights["edge_high"] * (edge_count - hi_edge)
        else:
            edge_penalty += weights["edge_target"] * abs(edge_count - target_edge)
        anchor_penalty = weights["anchor"] * max(0, r12_anchor_target(mode) - anchor_count)
        if mode.mode in {7, 8}:
            anchor_penalty += weights["strong_anchor"] * max(0, 1 - strong_anchor_count)
        deg2_penalty = weights["deg2"] * max(0, deg2_count - 7)
        mode10_penalty = 0.0
        if r12_mode10_targeted_profile_enabled(mode):
            mode10_penalty += 0.18 * max(0, 2 - min(info_row_degrees))
            mode10_penalty += 0.018 * max(0, short4 - 14)
            mode10_penalty += 0.012 * max(0.0, variance_fn(rws) - 0.5)
            mode10_penalty += 0.025 * abs(edge_count - 92)
        latency_penalty = 0.0
        if r12_latency_balanced_profile_enabled(mode):
            latency_penalty += 0.030 * max(0, edge_count - 99)
            latency_penalty += 0.010 * max(0, 5 - min(info_row_degrees))
        if r12_mode7_floor_latency_profile_enabled(mode):
            latency_penalty += 0.070 * max(0, 95 - edge_count)
            latency_penalty += 0.012 * max(0, 4 - min(info_row_degrees))
        floor_penalty = 0.0
        if r12_mode8_floor_aware_profile_enabled(mode):
            floor_penalty += 0.016 * max(0, short4 - 14)
            floor_penalty += 0.010 * max(0, 4 - min(info_row_degrees))
            floor_penalty += 0.006 * max(0, deg2_count - 7)
        fitness = (
            pexit
            + weights["row_var"] * variance_fn(rws)
            + weights["short4"] * short4
            + weights["six_risk"] * base_six_risk
            + weights["six_count"] * base_six_count
            + edge_penalty
            + anchor_penalty
            + deg2_penalty
            + mode10_penalty
            + latency_penalty
            + floor_penalty
            + (0 if deg2_ok else 3.0)
        )
    else:
        fitness = pexit + 0.020 * variance_fn(rws) + 0.012 * short4 + (0 if deg2_ok else 3.0)

    edge_cap_ok = not (
        (r12_mode7_floor_latency_profile_enabled(mode) and sum(cws) > 100)
        or (r12_mode8_floor_aware_profile_enabled(mode) and sum(cws) > 98)
    )
    if r18_lowedge_oddwarm_profile_enabled(mode):
        targets = r18_lowedge_targets(mode)
        total_edges = sum(cws)
        info_edges = sum(cws[: mode.info_cols])
        edge_cap_ok = edge_cap_ok and targets["edge_floor"] <= total_edges <= targets["edge_cap"]
        edge_cap_ok = edge_cap_ok and targets["info_floor"] <= info_edges <= targets["info_cap"]
    oddrow_ok = not (
        r18_oddrow_lt8_profile_enabled(mode) or r18_lowedge_oddwarm_profile_enabled(mode)
    ) or odd_rows <= 7
    base_pass = h2_ok and info_ok and min(rws) > 0 and deg2_ok and edge_cap_ok and oddrow_ok
    return CandidateMetrics(
        candidate_id=cid,
        mode=mode.mode,
        family=mode.family,
        h2_variant=meta.variant,
        h2_rank=h2_rank,
        h2_lower_triangular=meta.lower_triangular,
        h2_diagonal_ones=meta.diagonal_ones,
        h2_flex_cols=";".join(map(str, meta.flex_cols)),
        h2_flex_weights=";".join(map(str, meta.flex_weights)),
        row_weight_min=min(rws),
        row_weight_max=max(rws),
        row_weight_mean=sum(rws) / len(rws),
        row_weight_var=variance_fn(rws),
        odd_row_count=odd_rows,
        info_row_weight_min=min(info_row_degrees),
        info_row_weight_var=variance_fn(info_row_degrees),
        info_col_weights=";".join(map(str, cws[: mode.info_cols])),
        parity_col_weights=";".join(map(str, cws[mode.info_cols :])),
        four_cycle_pairs_base=short4,
        degree2_cycle_ok=deg2_ok,
        pexit_threshold_db=pexit,
        de_fitness=fitness,
        base_pass=base_pass,
        edge_count=sum(cws),
    )
