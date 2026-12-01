"""Search profile state and profile classification helpers."""

from __future__ import annotations

from typing import Optional

from .models import ModeSpec


SEARCH_PROFILE = "standard"
EXPANDED_TBP_Q = 4
R14_NMS_PROFILE = "r14_nms_joint"
R18_MODE1_DIAGFLEX_PROFILE = "r18_mode1_diagflex"
R18_MODE1_SINGLE_DIAG_BALANCED_PROFILE = "r18_mode1_single_diag_balanced"
R18_ODDROW_LT8_PROFILE = "r18_oddrow_lt8"
R18_LOWEDGE_ODDWARM_PROFILE = "r18_lowedge_oddwarm"
R12_MODE10_SINGLE_DIAG_LIGHTFLEX_PROFILE = "r12_mode10_single_diag_lightflex"
R12_LATENCY_BALANCED_PROFILE = "r12_latency_balanced"
R12_MODE7_FLOOR_LATENCY_PROFILE = "r12_mode7_floor_latency"
R12_MODE8_FLOOR_AWARE_PROFILE = "r12_mode8_floor_aware"

R12_LOOSE_PROFILES = {
    "r12_rowfree",
    "r12_joint_warm",
    "r12_h2_roles",
    "r12_expanded_tbp",
    "r12_leftbound_tbp",
    "r12_leftbound_tbp_fast",
    "r12_mode10_leftboost",
    "r12_latency_balanced",
    R12_MODE7_FLOOR_LATENCY_PROFILE,
    R12_MODE8_FLOOR_AWARE_PROFILE,
}


def set_search_profile(profile: str) -> None:
    global SEARCH_PROFILE
    SEARCH_PROFILE = profile


def relaxed_h2_profile_enabled() -> bool:
    return SEARCH_PROFILE in {"relaxed_h2", "pexit_ldgm_tail", "pexit_relaxed_h2", "h2_banded_ldgm"}


def h2_banded_ldgm_profile_enabled() -> bool:
    return SEARCH_PROFILE == "h2_banded_ldgm"


def pexit_ldgm_tail_profile_enabled() -> bool:
    return SEARCH_PROFILE == "pexit_ldgm_tail"


def pexit_relaxed_h2_profile_enabled() -> bool:
    return SEARCH_PROFILE == "pexit_relaxed_h2"


def r12_rowfree_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE not in R12_LOOSE_PROFILES:
        return False
    return mode is None or mode.family == "r12"


def r14_nms_joint_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R14_NMS_PROFILE:
        return False
    return mode is None or mode.family == "r14"


def r18_mode1_diagflex_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R18_MODE1_DIAGFLEX_PROFILE:
        return False
    return mode is None or (mode.family == "r18" and mode.mode == 1)


def r18_mode1_single_diag_balanced_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE not in {
        R18_MODE1_SINGLE_DIAG_BALANCED_PROFILE,
        R18_ODDROW_LT8_PROFILE,
        R18_LOWEDGE_ODDWARM_PROFILE,
    }:
        return False
    return mode is None or mode.family == "r18"


def r18_oddrow_lt8_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R18_ODDROW_LT8_PROFILE:
        return False
    return mode is None or mode.family == "r18"


def r18_lowedge_oddwarm_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R18_LOWEDGE_ODDWARM_PROFILE:
        return False
    return mode is None or mode.family == "r18"


def r12_joint_warm_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != "r12_joint_warm":
        return False
    return mode is None or mode.family == "r12"


def h2_role_tail_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != "r12_h2_roles":
        return False
    return mode is None or mode.family == "r12"


def r12_expanded_tbp_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != "r12_expanded_tbp":
        return False
    return mode is None or mode.family == "r12"


def r12_leftbound_tbp_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != "r12_leftbound_tbp":
        return False
    return mode is None or mode.family == "r12"


def r12_leftbound_tbp_fast_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != "r12_leftbound_tbp_fast":
        return False
    return mode is None or mode.family == "r12"


def r12_mode10_leftboost_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != "r12_mode10_leftboost":
        return False
    return mode is None or (mode.family == "r12" and mode.mode == 10)


def r12_mode10_single_diag_lightflex_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R12_MODE10_SINGLE_DIAG_LIGHTFLEX_PROFILE:
        return False
    return mode is None or (mode.family == "r12" and mode.mode == 10)


def r12_latency_balanced_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R12_LATENCY_BALANCED_PROFILE:
        return False
    return mode is None or (mode.family == "r12" and mode.mode in {7, 8, 9})


def r12_mode7_floor_latency_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R12_MODE7_FLOOR_LATENCY_PROFILE:
        return False
    return mode is None or (mode.family == "r12" and mode.mode == 7)


def r12_mode8_floor_aware_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    if SEARCH_PROFILE != R12_MODE8_FLOOR_AWARE_PROFILE:
        return False
    return mode is None or (mode.family == "r12" and mode.mode == 8)


def r12_mode10_targeted_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    return r12_mode10_leftboost_profile_enabled(mode) or r12_mode10_single_diag_lightflex_profile_enabled(mode)


def r12_leftbound_tbp_any_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    return (
        r12_leftbound_tbp_profile_enabled(mode)
        or r12_leftbound_tbp_fast_profile_enabled(mode)
        or r12_mode10_targeted_profile_enabled(mode)
        or r12_latency_balanced_profile_enabled(mode)
        or r12_mode7_floor_latency_profile_enabled(mode)
        or r12_mode8_floor_aware_profile_enabled(mode)
    )


def r12_tbp_phase_profile_enabled(mode: Optional[ModeSpec] = None) -> bool:
    return (
        r12_expanded_tbp_profile_enabled(mode)
        or r12_leftbound_tbp_profile_enabled(mode)
        or r12_leftbound_tbp_fast_profile_enabled(mode)
        or r12_mode10_targeted_profile_enabled(mode)
        or r12_latency_balanced_profile_enabled(mode)
        or r12_mode7_floor_latency_profile_enabled(mode)
        or r12_mode8_floor_aware_profile_enabled(mode)
    )
