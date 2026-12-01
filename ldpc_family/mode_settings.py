"""Centralized per-mode and per-profile configuration tables."""

from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

from .models import ModeSpec
from .profiles import (
    EXPANDED_TBP_Q,
    R12_LATENCY_BALANCED_PROFILE,
    R12_MODE7_FLOOR_LATENCY_PROFILE,
    h2_banded_ldgm_profile_enabled,
    pexit_ldgm_tail_profile_enabled,
    r18_lowedge_oddwarm_profile_enabled,
    r18_mode1_single_diag_balanced_profile_enabled,
    r12_leftbound_tbp_any_profile_enabled,
    r12_latency_balanced_profile_enabled,
    r12_mode7_floor_latency_profile_enabled,
    r12_mode8_floor_aware_profile_enabled,
    r12_mode10_leftboost_profile_enabled,
    r12_mode10_targeted_profile_enabled,
    r12_rowfree_profile_enabled,
    r12_tbp_phase_profile_enabled,
    r14_nms_joint_profile_enabled,
)


MODES: Dict[int, ModeSpec] = {
    0: ModeSpec(0, "r18", "R1-8", 128, 1024, 32, 28),
    1: ModeSpec(1, "r18", "R1-8", 256, 2048, 64, 28),
    2: ModeSpec(2, "r18", "R1-8", 512, 4096, 128, 28),
    3: ModeSpec(3, "r14", "R1-4", 128, 512, 16, 24),
    4: ModeSpec(4, "r14", "R1-4", 256, 1024, 32, 24),
    5: ModeSpec(5, "r14", "R1-4", 512, 2048, 64, 24),
    6: ModeSpec(6, "r14", "R1-4", 1024, 4096, 128, 24),
    7: ModeSpec(7, "r12", "R1-2", 128, 256, 8, 16),
    8: ModeSpec(8, "r12", "R1-2", 256, 512, 16, 16),
    9: ModeSpec(9, "r12", "R1-2", 512, 1024, 32, 16),
    10: ModeSpec(10, "r12", "R1-2", 1024, 2048, 64, 16),
}

R12_EDGE_BANDS = {
    "default": {
        7: (90, 100, 94),
        8: (90, 100, 94),
        9: (86, 96, 90),
        10: (86, 96, 90),
    },
    "r12_rowfree": {
        7: (86, 106, 96),
        8: (86, 106, 96),
        9: (82, 102, 92),
        10: (82, 102, 92),
    },
    "r12_leftbound_tbp": {
        7: (94, 110, 100),
        8: (94, 110, 100),
        9: (90, 106, 98),
        10: (90, 106, 98),
    },
    "r12_mode10_leftboost": {
        10: (91, 96, 92),
    },
    "r12_latency_balanced": {
        7: (94, 101, 96),
        8: (94, 101, 96),
        9: (94, 101, 96),
    },
    "r12_mode7_floor_latency": {
        7: (95, 100, 98),
    },
    "r12_mode8_floor_aware": {
        8: (90, 98, 97),
    },
}

R12_ANCHOR_TARGETS = {
    "default": {7: 3, 8: 3, 9: 2, 10: 2},
    "r12_rowfree": {7: 2, 8: 2, 9: 1, 10: 1},
    "r12_leftbound_tbp": {7: 3, 8: 3, 9: 2, 10: 2},
    "r12_mode10_leftboost": {10: 2},
    "r12_latency_balanced": {7: 2, 8: 2, 9: 1},
    "r12_mode7_floor_latency": {7: 3},
    "r12_mode8_floor_aware": {8: 3},
}

R14_EDGE_BANDS = {
    3: (88, 102, 94),
    4: (88, 100, 93),
    5: (86, 98, 92),
    6: (86, 98, 92),
}

R14_ANCHOR_TARGETS = {
    3: 3,
    4: 3,
    5: 2,
    6: 2,
}

R12_FITNESS_WEIGHTS = {
    "default": {
        "row_var": 0.006,
        "short4": 0.0035,
        "six_risk": 0.018,
        "six_count": 0.0015,
        "edge_low": 0.110,
        "edge_high": 0.055,
        "edge_target": 0.008,
        "anchor": 0.160,
        "strong_anchor": 0.100,
        "deg2": 0.015,
    },
    "r12_rowfree": {
        "row_var": 0.0006,
        "short4": 0.0035,
        "six_risk": 0.014,
        "six_count": 0.0009,
        "edge_low": 0.070,
        "edge_high": 0.035,
        "edge_target": 0.002,
        "anchor": 0.060,
        "strong_anchor": 0.030,
        "deg2": 0.006,
    },
    "r12_leftbound_tbp": {
        "row_var": 0.0006,
        "short4": 0.0035,
        "six_risk": 0.010,
        "six_count": 0.0007,
        "edge_low": 0.095,
        "edge_high": 0.045,
        "edge_target": 0.0025,
        "anchor": 0.080,
        "strong_anchor": 0.050,
        "deg2": 0.005,
    },
    "r12_mode10_leftboost": {
        "row_var": 0.0035,
        "short4": 0.0070,
        "six_risk": 0.014,
        "six_count": 0.00090,
        "edge_low": 0.085,
        "edge_high": 0.045,
        "edge_target": 0.0100,
        "anchor": 0.040,
        "strong_anchor": 0.0,
        "deg2": 0.002,
    },
    "r12_latency_balanced": {
        "row_var": 0.0012,
        "short4": 0.0045,
        "six_risk": 0.012,
        "six_count": 0.0008,
        "edge_low": 0.135,
        "edge_high": 0.028,
        "edge_target": 0.0100,
        "anchor": 0.055,
        "strong_anchor": 0.025,
        "deg2": 0.006,
    },
    "r12_mode7_floor_latency": {
        "row_var": 0.0010,
        "short4": 0.0045,
        "six_risk": 0.012,
        "six_count": 0.0007,
        "edge_low": 0.060,
        "edge_high": 0.220,
        "edge_target": 0.0035,
        "anchor": 0.055,
        "strong_anchor": 0.030,
        "deg2": 0.005,
    },
    "r12_mode8_floor_aware": {
        "row_var": 0.0009,
        "short4": 0.0055,
        "six_risk": 0.020,
        "six_count": 0.0012,
        "edge_low": 0.018,
        "edge_high": 0.260,
        "edge_target": 0.0025,
        "anchor": 0.050,
        "strong_anchor": 0.025,
        "deg2": 0.005,
    },
}

DEFAULT_SNR_CENTERS = {
    0: 2.25,
    1: 1.55,
    2: 0.95,
    3: 2.80,
    4: 2.50,
    5: 2.00,
    6: 1.70,
    7: 3.20,
    8: 2.70,
    9: 2.20,
    10: 1.90,
}


def parse_modes(text: str) -> List[int]:
    if text.strip().lower() in {"all", "0-10"}:
        return list(range(11))
    out: List[int] = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            lo, hi = part.split("-", 1)
            out.extend(range(int(lo), int(hi) + 1))
        else:
            out.append(int(part))
    bad = [mode for mode in out if mode not in MODES]
    if bad:
        raise ValueError(f"unknown modes: {bad}; expected 0..10")
    return sorted(dict.fromkeys(out))


def h2_control_limits(mode: ModeSpec) -> Tuple[int, int]:
    variant_limit = max(16, mode.parity_cols * 2)
    if mode.family == "r18":
        if r18_mode1_single_diag_balanced_profile_enabled(mode):
            variant_limit = max(96, mode.parity_cols * 4)
            flex_limit = 8
        else:
            flex_limit = 3
    elif mode.family == "r14":
        if r14_nms_joint_profile_enabled(mode):
            variant_limit = max(72, mode.parity_cols * 4)
            flex_limit = 7
        else:
            flex_limit = 4
    else:
        if r12_mode7_floor_latency_profile_enabled(mode):
            variant_limit = max(128, mode.parity_cols * 8)
            flex_limit = 7
        elif r12_mode8_floor_aware_profile_enabled(mode):
            variant_limit = max(128, mode.parity_cols * 8)
            flex_limit = 7
        elif r12_mode10_targeted_profile_enabled(mode):
            variant_limit = max(128, mode.parity_cols * 8)
            flex_limit = 5
        else:
            flex_limit = 5
    return variant_limit, flex_limit


def expanded_tbp_edge_phase(r: int, c: int, q: int = EXPANDED_TBP_Q) -> int:
    return (r - c) % q


def leftbound_tbp_prefer_lower_score(mode: ModeSpec) -> bool:
    return r12_leftbound_tbp_any_profile_enabled(mode)


def expanded_tbp_shift_preference(r: int, c: int, z: int, q: int = EXPANDED_TBP_Q) -> Tuple[int, int]:
    if z <= 0:
        return 0, 0
    q_eff = max(1, min(q, z))
    band = max(1, z // q_eff)
    phase = expanded_tbp_edge_phase(r, c, q_eff)
    lo = min(z - 1, phase * band)
    hi = z if phase == q_eff - 1 else min(z, lo + band)
    return lo, hi


def row_placement_weights(mode: ModeSpec) -> Tuple[float, float]:
    if r12_mode10_targeted_profile_enabled(mode):
        return 18.0, 1.20
    if r12_rowfree_profile_enabled(mode):
        return 1.5, 0.25
    if r18_lowedge_oddwarm_profile_enabled(mode):
        return 0.8, 0.05
    if r18_mode1_single_diag_balanced_profile_enabled(mode):
        return 7.5, 1.0
    if r14_nms_joint_profile_enabled(mode):
        return 4.0, 0.65
    return 11.0, 1.5


def r12_finite_profile_enabled(mode: ModeSpec) -> bool:
    from . import profiles

    return profiles.SEARCH_PROFILE == "r12_finite" and mode.family == "r12"


def r12_finite_scoring_enabled(mode: ModeSpec) -> bool:
    from . import profiles

    if profiles.SEARCH_PROFILE == R12_LATENCY_BALANCED_PROFILE:
        return mode.family == "r12" and mode.mode in {7, 8, 9}
    if profiles.SEARCH_PROFILE == R12_MODE7_FLOOR_LATENCY_PROFILE:
        return mode.mode == 7
    return mode.family == "r12" and profiles.SEARCH_PROFILE in {
        "standard",
        "r12_finite",
        "pexit_relaxed_h2",
        "h2_banded_ldgm",
        "r12_rowfree",
        "r12_joint_warm",
        "r12_h2_roles",
        "r12_expanded_tbp",
        "r12_leftbound_tbp",
        "r12_leftbound_tbp_fast",
        "r12_mode10_leftboost",
        "r12_mode10_single_diag_lightflex",
        "r12_mode8_floor_aware",
    }


def min_info_col_weight(mode: ModeSpec) -> int:
    if pexit_ldgm_tail_profile_enabled() and mode.family in {"r18", "r14"}:
        return 1
    return 2


def active_r12_profile_bucket(mode: ModeSpec) -> str:
    if r12_mode7_floor_latency_profile_enabled(mode):
        return "r12_mode7_floor_latency"
    if r12_mode8_floor_aware_profile_enabled(mode):
        return "r12_mode8_floor_aware"
    if r12_mode10_targeted_profile_enabled(mode):
        return "r12_mode10_leftboost"
    if r12_latency_balanced_profile_enabled(mode):
        return "r12_latency_balanced"
    if r12_leftbound_tbp_any_profile_enabled(mode):
        return "r12_leftbound_tbp"
    if r12_rowfree_profile_enabled(mode):
        return "r12_rowfree"
    return "default"


def r12_edge_band(mode: ModeSpec) -> Tuple[int, int, int]:
    return R12_EDGE_BANDS[active_r12_profile_bucket(mode)][mode.mode]


def r12_anchor_target(mode: ModeSpec) -> int:
    return R12_ANCHOR_TARGETS[active_r12_profile_bucket(mode)][mode.mode]


def r14_edge_band(mode: ModeSpec) -> Tuple[int, int, int]:
    return R14_EDGE_BANDS[mode.mode]


def r14_nms_anchor_target(mode: ModeSpec) -> int:
    return R14_ANCHOR_TARGETS[mode.mode]


def r12_fitness_weights(mode: ModeSpec) -> Dict[str, float]:
    return R12_FITNESS_WEIGHTS[active_r12_profile_bucket(mode)]


def default_info_weight_bounds(mode: ModeSpec) -> Tuple[int, int]:
    if pexit_ldgm_tail_profile_enabled():
        if mode.family == "r18":
            return 1, 14
        if mode.family == "r14":
            return 1, 13
        return 2, 12
    if mode.family == "r18":
        if r18_lowedge_oddwarm_profile_enabled(mode):
            return 3, 13
        return 3, 14
    if mode.family == "r14":
        return 3, 13
    if mode.family == "r12":
        return 2, 14
    return 2, 12


def default_snr_window(mode: ModeSpec, margin: float) -> Tuple[float, float]:
    center = DEFAULT_SNR_CENTERS[mode.mode]
    return max(0.0, center - margin), center + margin
