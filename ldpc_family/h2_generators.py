"""H2 construction helpers and base-graph structural checks."""

from __future__ import annotations

import random
from typing import Dict, List, Sequence, Tuple

from .mode_settings import EXPANDED_TBP_Q, expanded_tbp_edge_phase, h2_control_limits
from .models import H2Meta, ModeSpec
from .profiles import (
    h2_banded_ldgm_profile_enabled,
    h2_role_tail_profile_enabled,
    pexit_ldgm_tail_profile_enabled,
    pexit_relaxed_h2_profile_enabled,
    r18_lowedge_oddwarm_profile_enabled,
    r18_mode1_diagflex_profile_enabled,
    r18_mode1_single_diag_balanced_profile_enabled,
    r12_leftbound_tbp_any_profile_enabled,
    r12_mode7_floor_latency_profile_enabled,
    r12_mode8_floor_aware_profile_enabled,
    r12_tbp_phase_profile_enabled,
    r12_mode10_leftboost_profile_enabled,
    r12_mode10_single_diag_lightflex_profile_enabled,
    r14_nms_joint_profile_enabled,
    relaxed_h2_profile_enabled,
)


def make_h2(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    if r18_lowedge_oddwarm_profile_enabled(mode) and mode.mode == 2:
        return make_h2_r18_lowedge_mode2_reference(mode, variant_idx, flex_hint, gf2_rank_fn)
    if r18_mode1_single_diag_balanced_profile_enabled(mode):
        return make_h2_r18_mode1_single_diag_balanced(mode, variant_idx, flex_hint, gf2_rank_fn)
    if r18_mode1_diagflex_profile_enabled(mode):
        return make_h2_r18_mode1_diagflex(mode, variant_idx, flex_hint, gf2_rank_fn)
    if r14_nms_joint_profile_enabled(mode):
        return make_h2_r14_nms_joint(mode, variant_idx, flex_hint, gf2_rank_fn)
    if r12_mode10_leftboost_profile_enabled(mode):
        return make_h2_r12_mode10_bidiag_flex(mode, variant_idx, flex_hint, gf2_rank_fn)
    if r12_mode10_single_diag_lightflex_profile_enabled(mode):
        return make_h2_r12_mode10_single_diag_lightflex(mode, variant_idx, flex_hint, gf2_rank_fn)
    if r12_leftbound_tbp_any_profile_enabled():
        return make_h2_role_tail(mode, variant_idx, flex_hint, gf2_rank_fn)
    if h2_role_tail_profile_enabled():
        return make_h2_role_tail(mode, variant_idx, flex_hint, gf2_rank_fn)
    if h2_banded_ldgm_profile_enabled():
        return make_h2_banded_ldgm(mode.parity_cols, variant_idx, gf2_rank_fn)
    if pexit_ldgm_tail_profile_enabled():
        return make_h2_ldgm_tail(mode.parity_cols, variant_idx, gf2_rank_fn)
    if relaxed_h2_profile_enabled():
        return make_h2_relaxed(mode.parity_cols, variant_idx, gf2_rank_fn)
    return make_h2_lower_triangular(mode, variant_idx, flex_hint, gf2_rank_fn)


def make_h2_r18_lowedge_mode2_reference(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    """Mode2 low-edge H2 family inspired by the promoted cand047 neighborhood."""
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1
    for c in range(p - 1):
        h2[c + 1][c] = 1

    anchor_choices = [10, 12, 14, 8, 15, 11, 13]
    anchor_col = anchor_choices[(variant_idx + flex_hint) % len(anchor_choices)]
    anchor_col = min(max(0, anchor_col), p - 3)
    row_choices = list(range(anchor_col + 2, min(p, anchor_col + 8)))
    if not row_choices:
        row_choices = [min(p - 1, anchor_col + 2)]
    anchor_row = row_choices[(variant_idx // max(1, len(anchor_choices)) + flex_hint) % len(row_choices)]
    h2[anchor_row][anchor_col] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"r18_lowedge_mode2_ref_v{variant_idx:03d}_f{flex_hint:02d}_a{anchor_col:02d}",
        flex_cols=[anchor_col],
        flex_weights=[3],
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def _pick_mode10_flex_cols(
    p: int,
    variant_idx: int,
    flex_hint: int,
    counts: Sequence[int],
) -> List[int]:
    front_cut = max(4, p // 3)
    mid_cut = max(front_cut + 3, (2 * p) // 3)
    pools = [
        list(range(0, min(front_cut, p - 1))),
        list(range(front_cut, min(mid_cut, p - 1))),
        list(range(mid_cut, max(mid_cut, p - 1))),
    ]

    chosen: List[int] = []
    used = set()
    for bucket_idx, (pool, count) in enumerate(zip(pools, counts)):
        if not pool or count <= 0:
            continue
        order = sorted(
            pool,
            key=lambda c: (
                ((c * 37 + variant_idx * 17 + flex_hint * 19 + bucket_idx * 29) % max(5, p)),
                c,
            ),
        )
        stride = max(1, len(order) // max(1, count))
        start = (variant_idx * 3 + flex_hint * 5 + bucket_idx * 7) % len(order)
        idx = start
        attempts = 0
        while len([x for x in chosen if x in pool]) < count and attempts < len(order) * 3:
            cand = order[idx % len(order)]
            if cand not in used:
                used.add(cand)
                chosen.append(cand)
            idx += stride + 1
            attempts += 1
        if len([x for x in chosen if x in pool]) < count:
            for cand in order:
                if cand not in used:
                    used.add(cand)
                    chosen.append(cand)
                if len([x for x in chosen if x in pool]) >= count:
                    break
    return sorted(chosen)


def _apply_mode10_flex(
    h2: List[List[int]],
    p: int,
    variant_idx: int,
    flex_hint: int,
    flex_cols: Sequence[int],
    target_weights: Sequence[int],
    base_degree_fn,
) -> List[int]:
    rng = random.Random(0x10B1D1A6 + 6151 * variant_idx + 313 * flex_hint + 29 * p)
    row_loads = [0 for _ in range(p)]
    for c in range(p):
        for r in range(p):
            row_loads[r] += h2[r][c]

    flex_weights: List[int] = []
    for j, c in enumerate(flex_cols):
        base_degree = base_degree_fn(c)
        target = target_weights[min(j, len(target_weights) - 1)]
        target = max(target, base_degree)
        target = min(target, p - c)
        flex_weights.append(target)
        needed = max(0, target - base_degree)
        rows = list(range(c + 1 + max(0, base_degree - 1), p))
        rows.sort(
            key=lambda r: (
                row_loads[r],
                abs((r - c) - max(1, target - base_degree)),
                ((r * 47 + c * 13 + variant_idx * 11 + flex_hint * 23 + rng.randrange(0, max(3, p))) % p),
                r,
            )
        )
        for r in rows[:needed]:
            h2[r][c] = 1
            row_loads[r] += 1
    return flex_weights


def _mode10_bidiag_template_catalog(p: int) -> List[Tuple[List[int], List[int], str]]:
    """Focused mode10 double-diagonal templates.

    Historical AFF3CT winners for mode10 all came from a narrow 5-flex family
    with a clear tail anchor around columns 12/13.  We keep a small amount of
    nearby 6-flex exploration, but the catalog is intentionally centered on the
    old successful neighborhood instead of the wider 7/8-flex families that
    recently collapsed into repetitive low-quality candidates.
    """
    if p == 16:
        return [
            ([1, 4, 5, 7, 13], [3, 3, 4, 4, 3], "tail_a"),
            ([2, 4, 5, 7, 13], [3, 3, 4, 4, 3], "tail_b"),
            ([1, 3, 6, 8, 12], [3, 3, 4, 4, 4], "tail_c"),
            ([0, 2, 5, 7, 12], [3, 3, 3, 4, 4], "tail_d"),
            ([0, 2, 6, 8, 11], [3, 3, 3, 4, 4], "mid_tail_a"),
            ([0, 2, 5, 8, 11], [3, 3, 4, 4, 4], "old_mid_a"),
            ([1, 3, 7, 9, 10], [3, 3, 4, 4, 4], "old_mid_b"),
            ([1, 4, 5, 7, 10], [3, 3, 4, 4, 4], "old_tail_c"),
            ([1, 4, 6, 8, 12], [3, 3, 4, 4, 3], "mid_tail_b"),
            ([2, 5, 6, 8, 13], [3, 3, 4, 4, 3], "tail_e"),
            ([2, 4, 7, 9, 11], [3, 3, 3, 4, 3], "mid_tail_c"),
            ([1, 3, 5, 7, 10, 13], [3, 3, 3, 4, 4, 3], "n6_tail_a"),
            ([0, 2, 5, 7, 10, 12], [3, 3, 3, 4, 4, 3], "n6_tail_b"),
            ([1, 4, 5, 7, 10, 13], [3, 3, 4, 4, 3, 3], "n6_tail_c"),
            ([2, 4, 5, 8, 10, 13], [3, 3, 4, 4, 3, 3], "n6_tail_d"),
        ]

    # Generic fallback for unexpected parity sizes: keep the same spirit by
    # favoring five flex columns with one late anchor and a small six-flex tail.
    tail_a = max(2, p - 3)
    tail_b = max(2, p - 4)
    return [
        ([1, max(2, p // 4), max(3, p // 3), max(4, p // 2), tail_a], [3, 3, 4, 4, 3], "generic5_a"),
        ([0, max(2, p // 5), max(3, p // 3), max(4, (p + 2) // 2), tail_b], [3, 3, 3, 4, 4], "generic5_b"),
        ([1, max(2, p // 4), max(3, p // 3), max(4, p // 2), max(5, (2 * p) // 3), tail_a], [3, 3, 3, 4, 4, 3], "generic6"),
    ]


def _instantiate_mode10_bidiag_template(
    p: int,
    variant_idx: int,
    flex_hint: int,
) -> Tuple[List[int], List[int], str]:
    catalog = _mode10_bidiag_template_catalog(p)
    if p == 16:
        # Most mass stays on the proven five-flex families, while a small
        # six-flex tail keeps the search from becoming a pure replay.
        schedule = [0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 5, 6, 2, 3, 8, 9, 10, 11, 12, 13]
    else:
        schedule = list(range(len(catalog)))
    template_idx = schedule[(variant_idx * 3 + flex_hint * 5) % len(schedule)]
    cols, weights, label = catalog[template_idx]
    cols = list(cols)
    weights = list(weights)

    # Explore a tight neighborhood around the successful skeletons while
    # keeping the late anchor fixed.  This avoids drifting into the heavy
    # seven/eight-flex families that regressed badly.
    is_old_anchor = label.startswith("old_")
    if len(cols) >= 5:
        mutable_positions = list(range(max(1, len(cols) - 2)))
        mutate_period = 5 if is_old_anchor else 3
        if mutable_positions and ((variant_idx + flex_hint) % mutate_period == 0):
            pos = mutable_positions[(variant_idx + 2 * flex_hint) % len(mutable_positions)]
            deltas = [-1, 1] if ((variant_idx + flex_hint) % 2 == 0) else [1, -1]
            for delta in deltas:
                cand = cols[pos] + delta
                if cand <= 0 or cand >= p - 1:
                    continue
                if cand in cols:
                    continue
                left = cols[pos - 1] if pos > 0 else -1
                right = cols[pos + 1] if pos + 1 < len(cols) else p
                if not (left < cand < right):
                    continue
                cols[pos] = cand
                break

    return cols, weights, label


def make_h2_r12_mode10_bidiag_flex(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    """mode10-focused lower-triangular bidiagonal H2.

    The search is intentionally biased toward the historically successful
    5-flex double-diagonal families, with only a small amount of adjacent
    six-flex exploration.
    """
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1
        if c + 1 < p:
            h2[c + 1][c] = 1

    if p < 8:
        raise ValueError(f"mode10 bidiag-flex expects parity_cols >= 8, got p={p}")

    flex_cols, target_weights, label = _instantiate_mode10_bidiag_template(p, variant_idx, flex_hint)
    flex_weights = _apply_mode10_flex(
        h2,
        p,
        variant_idx,
        flex_hint,
        flex_cols,
        target_weights,
        lambda c: 2 if c < p - 1 else 1,
    )

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"mode10_bidiag_focus_{label}_v{variant_idx:03d}_f{flex_hint:02d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def make_h2_r12_mode10_single_diag_lightflex(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    """mode10 single-diagonal lower-triangular H2 with many low-degree flex columns."""
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    if p < 8:
        raise ValueError(f"mode10 single-diag lightflex expects parity_cols >= 8, got p={p}")

    family_specs = [
        ((2, 2, 2), [2, 2, 3, 3, 3, 4]),
        ((3, 2, 1), [2, 2, 2, 3, 3, 4]),
        ((3, 2, 2), [2, 2, 3, 3, 3, 3, 4]),
        ((2, 3, 2), [2, 2, 3, 3, 3, 4, 4]),
        ((3, 3, 1), [2, 2, 2, 3, 3, 3, 4]),
        ((3, 3, 2), [2, 2, 3, 3, 3, 3, 4, 4]),
    ]
    counts, target_weights = family_specs[(variant_idx + flex_hint) % len(family_specs)]
    flex_cols = _pick_mode10_flex_cols(p, variant_idx, flex_hint, counts)
    flex_weights = _apply_mode10_flex(
        h2,
        p,
        variant_idx,
        flex_hint,
        flex_cols,
        target_weights,
        lambda _c: 1,
    )

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"mode10_single_diag_lightflex_v{variant_idx:03d}_f{flex_hint:02d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def make_h2_r18_mode1_diagflex(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    """mode1-specific single-diagonal H2 with a fixed 9-column flex pattern.

    The parity side keeps only the identity backbone for guaranteed full rank.
    Nine front/mid-biased columns receive fixed target degrees
    {2,3,3,4,4,4,4,5,5}, keeping the total H2 edge count close to the
    historical bidiagonal density while avoiding a heavy tail.
    """
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    front = list(range(0, max(6, p // 3)))
    mid = list(range(max(6, p // 3), max(12, (2 * p) // 3)))
    late = list(range(max(12, (2 * p) // 3), max(max(12, (2 * p) // 3), p - 4)))
    if len(front) < 4 or len(mid) < 4 or len(late) < 1:
        raise ValueError(f"mode1 diagflex expects a sufficiently wide parity block, got p={p}")

    rng = random.Random(0x18D1A6F1 + 7919 * variant_idx + 193 * flex_hint + 17 * p)

    def pick_spread(pool: Sequence[int], count: int, salt: int) -> List[int]:
        order = sorted(pool, key=lambda c: ((c * 37 + variant_idx * 17 + flex_hint * 19 + salt * 23) % max(5, p), c))
        chosen: List[int] = []
        used = set()
        stride = max(1, len(order) // max(1, count))
        start = (variant_idx + flex_hint + salt) % len(order)
        idx = start
        attempts = 0
        while len(chosen) < count and attempts < len(order) * 3:
            candidate = order[idx % len(order)]
            if candidate not in used:
                used.add(candidate)
                chosen.append(candidate)
            idx += stride + 1
            attempts += 1
        if len(chosen) < count:
            for candidate in order:
                if candidate not in used:
                    used.add(candidate)
                    chosen.append(candidate)
                    if len(chosen) == count:
                        break
        return sorted(chosen)

    front_cols = pick_spread(front, 4, 1)
    mid_cols = pick_spread(mid, 4, 2)
    late_cols = pick_spread(late, 1, 3)
    flex_cols = sorted(front_cols + mid_cols + late_cols)
    target_weights = {
        front_cols[0]: 5,
        front_cols[1]: 5,
        front_cols[2]: 4,
        front_cols[3]: 4,
        mid_cols[0]: 4,
        mid_cols[1]: 4,
        mid_cols[2]: 3,
        mid_cols[3]: 3,
        late_cols[0]: 2,
    }
    flex_weights = [target_weights[c] for c in flex_cols]

    for c in flex_cols:
        target = min(target_weights[c], p - c)
        current = 1
        needed = max(0, target - current)
        rows = list(range(c + 1, p))
        anchor = c + 1 + ((variant_idx * 5 + flex_hint * 7 + c * 3) % max(1, p - c - 1))
        rows.sort(
            key=lambda r: (
                abs((r - c) - max(1, target - 1)),
                abs(r - anchor),
                (r * 41 + c * 13 + variant_idx * 11 + flex_hint * 17 + rng.randrange(0, max(2, p))) % p,
                r,
            )
        )
        for r in rows[:needed]:
            h2[r][c] = 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"mode1_diagflex_v{variant_idx:03d}_f{flex_hint:02d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def make_h2_r18_mode1_single_diag_balanced(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    """mode1 single-diagonal H2 with many light flex columns and near-band repair.

    The design goal is to preserve the user's requested single-diagonal lower-
    triangular backbone while avoiding the heavy 4/5-weight hotspots that hurt
    mode1 waterfall performance.  Flex columns are spread across the parity
    block, most columns are repaired only to degree 2, and a small minority may
    reach degree 3.  Extra edges stay close to the diagonal to mimic a weak,
    distributed bidiagonal repair rather than a few long heavy jumps.
    """
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    candidate_cols = list(range(0, max(0, p - 2)))
    if len(candidate_cols) < 10:
        raise ValueError(f"mode1 balanced single-diagonal profile expects parity_cols >= 12, got p={p}")

    rng = random.Random(0x18BADA55 + 6151 * variant_idx + 313 * flex_hint + 29 * p)

    front_cut = max(4, p // 4)
    mid_cut = max(front_cut + 4, (3 * p) // 4)
    buckets = [
        [c for c in candidate_cols if c < front_cut],
        [c for c in candidate_cols if front_cut <= c < mid_cut],
        [c for c in candidate_cols if c >= mid_cut],
    ]
    desired_counts = [
        6 + ((variant_idx + flex_hint) % 3),
        8 + ((variant_idx // 2 + flex_hint) % 3),
        5 + (flex_hint % 2),
    ]
    chosen: List[int] = []
    used = set()
    for bucket_idx, (bucket, count) in enumerate(zip(buckets, desired_counts)):
        ordered = sorted(
            bucket,
            key=lambda c: (
                ((c * 43 + variant_idx * 19 + flex_hint * 17 + bucket_idx * 31) % max(5, p)),
                c,
            ),
        )
        stride = max(1, len(ordered) // max(1, count))
        start = (variant_idx * 3 + flex_hint * 5 + bucket_idx) % max(1, len(ordered))
        idx = start
        attempts = 0
        while len([c for c in chosen if c in bucket]) < count and attempts < len(ordered) * 3:
            c = ordered[idx % len(ordered)]
            if c not in used:
                used.add(c)
                chosen.append(c)
            idx += stride + 1
            attempts += 1
        for c in ordered:
            if len([x for x in chosen if x in bucket]) >= count:
                break
            if c not in used:
                used.add(c)
                chosen.append(c)

    flex_cols = sorted(chosen)
    # Most columns are repaired only once (degree 2 total); a small minority
    # receives one extra close-by edge (degree 3 total).  No degree 4/5 hotspots.
    # Compared with the earlier diagflex profile, the intent is to lift most
    # parity columns out of degree-1 status, not to create a few very heavy columns.
    deg3_budget = 2 + ((variant_idx + flex_hint) % 3)
    deg4_budget = 1 if ((variant_idx + 2 * flex_hint) % 5 == 0) else 0
    deg3_priority = sorted(
        flex_cols,
        key=lambda c: (
            c >= mid_cut,
            abs(c - p // 2),
            ((c * 29 + variant_idx * 7 + flex_hint * 11) % max(7, p)),
            c,
        ),
    )
    deg4_cols = set(deg3_priority[:deg4_budget])
    deg3_cols = set(deg3_priority[deg4_budget : deg4_budget + deg3_budget])
    flex_weights = [4 if c in deg4_cols else 3 if c in deg3_cols else 2 for c in flex_cols]

    row_loads = [1] * p

    def candidate_rows(c: int) -> List[int]:
        rows = [r for r in range(c + 1, min(p, c + 5))]
        rows.sort(
            key=lambda r: (
                row_loads[r],
                abs((r - c) - 1),
                ((r * 47 + c * 13 + variant_idx * 17 + flex_hint * 23 + rng.randrange(0, max(3, p))) % p),
                r,
            )
        )
        return rows

    for c in flex_cols:
        target = 4 if c in deg4_cols else 3 if c in deg3_cols else 2
        needed = target - 1
        selected: List[int] = []
        for r in candidate_rows(c):
            if r not in selected:
                selected.append(r)
            if len(selected) == needed:
                break
        if len(selected) < needed:
            fallback = list(range(c + 1, p))
            fallback.sort(key=lambda r: (row_loads[r], abs((r - c) - 1), r))
            for r in fallback:
                if r not in selected:
                    selected.append(r)
                if len(selected) == needed:
                    break
        for r in selected:
            h2[r][c] = 1
            row_loads[r] += 1

    lower_tri = all(h2[r][c] == 0 for r in range(p) for c in range(p) if r < c)
    diag = all(h2[i][i] == 1 for i in range(p))
    meta = H2Meta(
        variant=f"mode1_single_diag_balanced_v{variant_idx:03d}_f{flex_hint:02d}",
        flex_cols=flex_cols,
        flex_weights=flex_weights,
        lower_triangular=lower_tri,
        diagonal_ones=diag,
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def make_h2_lower_triangular(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1
        if c + 1 < p:
            h2[c + 1][c] = 1

    max_flex = max(2, min(h2_control_limits(mode)[1], max(2, p // 2)))
    flex_count = 1 + (flex_hint % max_flex)
    valid_cols = list(range(max(1, p - 2)))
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
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def make_h2_r14_nms_joint(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1
        if c + 1 < p:
            h2[c + 1][c] = 1

    front = list(range(0, max(2, p // 4)))
    mid = list(range(max(2, p // 4), max(3, (2 * p) // 3)))
    tail_start = max(3, (2 * p) // 3)
    tail = list(range(tail_start, max(tail_start, p - 2)))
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
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def make_h2_role_tail(
    mode: ModeSpec,
    variant_idx: int,
    flex_hint: int,
    gf2_rank_fn,
) -> Tuple[List[List[int]], H2Meta]:
    p = mode.parity_cols
    h2 = [[0 for _ in range(p)] for _ in range(p)]
    for c in range(p):
        h2[c][c] = 1

    front_end = max(2, p // 4)
    tail_start = max(front_end + 1, p - max(3, p // 3))
    mid_cols = list(range(front_end, max(front_end, tail_start - 1)))
    front_cols = list(range(0, max(1, front_end)))
    tail_cols = list(range(tail_start, p))

    for c in front_cols:
        if c + 1 < p:
            h2[c + 1][c] = 1
        if c + 2 < p and ((variant_idx + c + flex_hint) % 4 == 0):
            h2[c + 2][c] = 1
    for c in mid_cols:
        if c + 1 < p:
            h2[c + 1][c] = 1
    for c in tail_cols:
        if c + 1 < p and ((c + variant_idx + flex_hint) % 2 == 0):
            h2[c + 1][c] = 1

    rng = random.Random(0xA17A11 + 7919 * variant_idx + 193 * flex_hint + 17 * p)
    flex_pool = [c for c in (front_cols + mid_cols) if c + 2 < p]
    rng.shuffle(flex_pool)
    max_role_tail_flex = 7 if (
        r12_mode7_floor_latency_profile_enabled(mode)
        or r12_mode8_floor_aware_profile_enabled(mode)
    ) else 5
    flex_budget = 1 + (flex_hint % max(2, min(max_role_tail_flex, max(2, p // 2))))
    flex_cols = sorted(flex_pool[: min(flex_budget, len(flex_pool))])
    flex_weights: List[int] = []
    for j, c in enumerate(flex_cols):
        target = 3 + ((variant_idx + flex_hint + j) % 3)
        target = min(target, p - c)
        target = max(target, sum(h2[r][c] for r in range(p)))
        flex_weights.append(target)
        current = sum(h2[r][c] for r in range(p))
        candidates = list(range(c + 2, p))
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
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def make_h2_banded_ldgm(parity_cols: int, variant_idx: int, gf2_rank_fn) -> Tuple[List[List[int]], H2Meta]:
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
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def relaxed_h2_order(parity_cols: int, variant_idx: int) -> List[int]:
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
    if style in {4, 5} and p >= 6:
        swaps = 1 + (variant_idx % max(1, p // 4))
        for _ in range(swaps):
            i = rng.randrange(0, p - 1)
            j = min(p - 1, i + rng.randrange(1, min(4, p - i)))
            order[i], order[j] = order[j], order[i]
    return order


def make_h2_relaxed(parity_cols: int, variant_idx: int, gf2_rank_fn) -> Tuple[List[List[int]], H2Meta]:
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
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def ldgm_tail_count(parity_cols: int) -> int:
    if parity_cols >= 28:
        return 12 + (parity_cols % 4)
    if parity_cols >= 24:
        return 8 + (parity_cols % 3)
    if parity_cols >= 16:
        return 4
    return max(1, parity_cols // 4)


def make_h2_ldgm_tail(parity_cols: int, variant_idx: int, gf2_rank_fn) -> Tuple[List[List[int]], H2Meta]:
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
        rank=gf2_rank_fn(h2),
    )
    return h2, meta


def degree2_subgraph_acyclic(base: Sequence[Sequence[int]], info_cols: int, col_weights_fn) -> bool:
    parent: Dict[int, int] = {}

    def find(x: int) -> int:
        parent.setdefault(x, x)
        if parent[x] != x:
            parent[x] = find(parent[x])
        return parent[x]

    def union(a: int, b: int) -> bool:
        ra, rb = find(a), find(b)
        if ra == rb:
            return False
        parent[rb] = ra
        return True

    cws = col_weights_fn(base)
    for c in range(info_cols):
        if cws[c] != 2:
            continue
        rows = [r for r, row in enumerate(base) if row[c]]
        if len(rows) == 2 and not union(rows[0], rows[1]):
            return False
    return True


def base_four_cycle_pair_count(base: Sequence[Sequence[int]]) -> int:
    mb = len(base)
    nb = len(base[0]) if base else 0
    count = 0
    for r1 in range(mb):
        for r2 in range(r1 + 1, mb):
            common = 0
            for c in range(nb):
                if base[r1][c] and base[r2][c]:
                    common += 1
            if common >= 2:
                count += common * (common - 1) // 2
    return count


def base_six_cycle_ace_stats(base: Sequence[Sequence[int]], col_weights_fn, cap: int = 100000) -> Tuple[int, float]:
    mb = len(base)
    nb = len(base[0]) if base else 0
    cdeg = col_weights_fn(base)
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
                            ace = max(0, cdeg[c12] - 2) + max(0, cdeg[c23] - 2) + max(0, cdeg[c13] - 2)
                            count += 1
                            risk += 1.0 / float((ace + 1) ** 2)
                            if count >= cap:
                                return count, risk
    return count, risk
