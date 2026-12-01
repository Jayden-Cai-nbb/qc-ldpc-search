"""Search orchestration helpers for the LDPC family pipeline."""

from __future__ import annotations

import argparse
import json
import shutil
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable, Dict, List, Sequence, Tuple

from .io_utils import lifted_qc_matrix, write_aff3ct_qc, write_candidate_csv, write_matrix
from .mode_settings import MODES, parse_modes
from .models import CandidateMetrics, H2Meta, ModeSpec
from .profiles import (
    R12_LATENCY_BALANCED_PROFILE,
    R12_MODE7_FLOOR_LATENCY_PROFILE,
    R12_MODE8_FLOOR_AWARE_PROFILE,
    R12_MODE10_SINGLE_DIAG_LIGHTFLEX_PROFILE,
    R18_MODE1_DIAGFLEX_PROFILE,
    R18_MODE1_SINGLE_DIAG_BALANCED_PROFILE,
    R18_LOWEDGE_ODDWARM_PROFILE,
    R18_ODDROW_LT8_PROFILE,
    R14_NMS_PROFILE,
    h2_banded_ldgm_profile_enabled,
    h2_role_tail_profile_enabled,
    r18_lowedge_oddwarm_profile_enabled,
    r18_mode1_diagflex_profile_enabled,
    r18_mode1_single_diag_balanced_profile_enabled,
    r12_expanded_tbp_profile_enabled,
    r12_leftbound_tbp_fast_profile_enabled,
    r12_leftbound_tbp_profile_enabled,
    r12_latency_balanced_profile_enabled,
    r12_mode7_floor_latency_profile_enabled,
    r12_mode10_leftboost_profile_enabled,
    r12_mode10_single_diag_lightflex_profile_enabled,
    r14_nms_joint_profile_enabled,
    relaxed_h2_profile_enabled,
)
from .runners import discover_tools


GeneratedBase = Tuple[List[List[int]], H2Meta, List[int]]


@dataclass(frozen=True)
class SearchConfig:
    out_root: str
    modes_text: str
    seed: int
    num_base: int
    de_population: int
    de_generations: int
    local_steps: int
    refine_keep: int
    lift_top: int
    lift_retries: int
    sa_steps: int
    keep_candidates: int
    warm_start_bases: str
    search_profile: str


@dataclass(frozen=True)
class ModeSearchPlan:
    mode_id: int
    generation_seed: int
    refine_seed: int
    candidate_seed_base: int
    lift_seed_base: int
    num_base: int
    de_population: int
    de_generations: int
    refine_keep: int
    local_steps: int
    lift_top: int
    lift_retries: int
    sa_steps: int
    keep_candidates: int
    search_profile: str
    use_joint_warm: bool
    compute_lift_emd: bool


@dataclass(frozen=True)
class SearchPlanOverride:
    num_base: int | None = None
    de_population: int | None = None
    de_generations: int | None = None
    refine_keep: int | None = None
    local_steps: int | None = None
    lift_top: int | None = None
    lift_retries: int | None = None
    sa_steps: int | None = None
    keep_candidates: int | None = None
    use_joint_warm: bool | None = None
    compute_lift_emd: bool | None = None


PROFILE_SEARCH_PLAN_OVERRIDES: Dict[str, SearchPlanOverride] = {
    "r12_joint_warm": SearchPlanOverride(use_joint_warm=True),
    "h2_banded_ldgm": SearchPlanOverride(compute_lift_emd=True),
    "pexit_relaxed_h2": SearchPlanOverride(compute_lift_emd=True),
    "r12_mode10_leftboost": SearchPlanOverride(
        num_base=160,
        de_population=128,
        de_generations=2200,
        refine_keep=192,
        local_steps=900,
        lift_top=96,
        lift_retries=12000,
        sa_steps=900,
        keep_candidates=48,
        compute_lift_emd=True,
    ),
    R12_MODE10_SINGLE_DIAG_LIGHTFLEX_PROFILE: SearchPlanOverride(
        num_base=160,
        de_population=128,
        de_generations=2200,
        refine_keep=192,
        local_steps=900,
        lift_top=96,
        lift_retries=12000,
        sa_steps=900,
        keep_candidates=48,
        compute_lift_emd=True,
    ),
    R12_LATENCY_BALANCED_PROFILE: SearchPlanOverride(compute_lift_emd=True),
    R12_MODE7_FLOOR_LATENCY_PROFILE: SearchPlanOverride(compute_lift_emd=False),
    R12_MODE8_FLOOR_AWARE_PROFILE: SearchPlanOverride(compute_lift_emd=False),
    R14_NMS_PROFILE: SearchPlanOverride(compute_lift_emd=True),
    R18_MODE1_DIAGFLEX_PROFILE: SearchPlanOverride(
        num_base=48,
        de_population=72,
        de_generations=24,
        refine_keep=64,
        local_steps=120,
        lift_top=24,
        lift_retries=3200,
        sa_steps=384,
        keep_candidates=6,
    ),
    R18_MODE1_SINGLE_DIAG_BALANCED_PROFILE: SearchPlanOverride(
        num_base=64,
        de_population=88,
        de_generations=28,
        refine_keep=80,
        local_steps=160,
        lift_top=30,
        lift_retries=4200,
        sa_steps=448,
        keep_candidates=6,
    ),
    R18_ODDROW_LT8_PROFILE: SearchPlanOverride(compute_lift_emd=True),
    R18_LOWEDGE_ODDWARM_PROFILE: SearchPlanOverride(compute_lift_emd=False),
}


def _profile_override_applies(profile: str, mode: ModeSpec) -> bool:
    if profile == "r12_joint_warm":
        return mode.family == "r12"
    if profile == "r12_mode10_leftboost":
        return mode.family == "r12" and mode.mode == 10
    if profile == R12_MODE10_SINGLE_DIAG_LIGHTFLEX_PROFILE:
        return mode.family == "r12" and mode.mode == 10
    if profile == R12_LATENCY_BALANCED_PROFILE:
        return mode.family == "r12" and mode.mode in {7, 8, 9}
    if profile == R12_MODE7_FLOOR_LATENCY_PROFILE:
        return mode.family == "r12" and mode.mode == 7
    if profile == R12_MODE8_FLOOR_AWARE_PROFILE:
        return mode.family == "r12" and mode.mode == 8
    if profile == R18_MODE1_DIAGFLEX_PROFILE:
        return mode.family == "r18" and mode.mode == 1
    if profile == R18_MODE1_SINGLE_DIAG_BALANCED_PROFILE:
        return mode.family == "r18"
    if profile == R18_ODDROW_LT8_PROFILE:
        return mode.family == "r18"
    if profile == R18_LOWEDGE_ODDWARM_PROFILE:
        return mode.family == "r18"
    return True


def _mode_search_plan_overrides(_profile: str, _mode: ModeSpec) -> Sequence[SearchPlanOverride]:
    # Reserved for future experiment-backed per-mode tuning.  Keeping the hook
    # explicit lets us add mode-level search-space overrides without touching
    # the orchestration code again.
    return ()


def build_search_config(args: argparse.Namespace) -> SearchConfig:
    return SearchConfig(
        out_root=args.out_root,
        modes_text=args.modes,
        seed=args.seed,
        num_base=args.num_base,
        de_population=args.de_population,
        de_generations=args.de_generations,
        local_steps=args.local_steps,
        refine_keep=args.refine_keep,
        lift_top=args.lift_top,
        lift_retries=args.lift_retries,
        sa_steps=args.sa_steps,
        keep_candidates=args.keep_candidates,
        warm_start_bases=getattr(args, "warm_start_bases", ""),
        search_profile=args.search_profile,
    )


def build_mode_search_plan(config: SearchConfig, mode: ModeSpec) -> ModeSearchPlan:
    plan_fields = {
        "mode_id": mode.mode,
        "generation_seed": config.seed + 1000 * mode.mode,
        "refine_seed": config.seed + 2000 * mode.mode,
        "candidate_seed_base": config.seed + mode.mode * 10007,
        "lift_seed_base": config.seed + mode.mode * 7919,
        "num_base": config.num_base,
        "de_population": config.de_population,
        "de_generations": config.de_generations,
        "refine_keep": config.refine_keep,
        "local_steps": config.local_steps,
        "lift_top": config.lift_top,
        "lift_retries": config.lift_retries,
        "sa_steps": config.sa_steps,
        "keep_candidates": config.keep_candidates,
        "search_profile": config.search_profile,
        "use_joint_warm": False,
        "compute_lift_emd": False,
    }
    profile_override = PROFILE_SEARCH_PLAN_OVERRIDES.get(config.search_profile)
    overrides: List[SearchPlanOverride] = []
    if profile_override is not None and _profile_override_applies(config.search_profile, mode):
        overrides.append(profile_override)
    overrides.extend(_mode_search_plan_overrides(config.search_profile, mode))
    for override in overrides:
        for field_name, value in asdict(override).items():
            if value is not None:
                plan_fields[field_name] = value
    return ModeSearchPlan(
        mode_id=plan_fields["mode_id"],
        generation_seed=plan_fields["generation_seed"],
        refine_seed=plan_fields["refine_seed"],
        candidate_seed_base=plan_fields["candidate_seed_base"],
        lift_seed_base=plan_fields["lift_seed_base"],
        num_base=plan_fields["num_base"],
        de_population=plan_fields["de_population"],
        de_generations=plan_fields["de_generations"],
        refine_keep=plan_fields["refine_keep"],
        local_steps=plan_fields["local_steps"],
        lift_top=plan_fields["lift_top"],
        lift_retries=plan_fields["lift_retries"],
        sa_steps=plan_fields["sa_steps"],
        keep_candidates=plan_fields["keep_candidates"],
        search_profile=plan_fields["search_profile"],
        use_joint_warm=plan_fields["use_joint_warm"],
        compute_lift_emd=plan_fields["compute_lift_emd"],
    )


def _describe_h2_constraints() -> str:
    if r18_lowedge_oddwarm_profile_enabled():
        return "r18 low-edge odd-warm H2/H1: starts DE near archived r18 low-edge bases, reuses balanced single-diagonal H2 search, adds parity-aware H1 placement, and gates odd row count <= 7, edge_count <= 92, low H1 edge count before lifting"
    if r18_mode1_single_diag_balanced_profile_enabled():
        return "r18 balanced H2: strict lower-triangular single-diagonal backbone with distributed light flex repair, mostly degree-2 parity columns, a few degree-3 columns, rare degree-4 candidates, near-band extra edges; r18_oddrow_lt8 additionally requires odd row count <= 7 before lifting"
    if r18_mode1_diagflex_profile_enabled():
        return "mode1-only r18 H2: strict lower-triangular single-diagonal backbone with 9 front/mid-biased flex columns using fixed weights 2/3/3/4/4/4/4/5/5"
    if r14_nms_joint_profile_enabled():
        return "r14 NMS-joint H2: strict lower-triangular bidiagonal backbone, wider front/mid 3/4/5 flex search, light tail, H1/H2-coupled row placement"
    if h2_role_tail_profile_enabled():
        return "role-partitioned r12 H2: front/mid chain plus selected 3/4/5 flex, light degree-1/2 tail, strict lower-triangular full-rank"
    if r12_mode10_leftboost_profile_enabled():
        return "mode10 targeted TBP r12: strict lower-triangular double-diagonal backbone, focused historical 5-flex families plus a small 6-flex neighborhood, stronger H1/H2 coupling, diversity-aware lifting, and a top-20 AFF3CT left-boundary funnel"
    if r12_mode10_single_diag_lightflex_profile_enabled():
        return "mode10 targeted single-diag r12: strict lower-triangular single-diagonal backbone, many low-degree flex columns, stronger H1/H2 coupling, diversity-aware lifting, and a top-20 AFF3CT left-boundary funnel"
    if r12_latency_balanced_profile_enabled():
        return "latency-balanced r12: role-tail/TBP-style H2 with mode10-inspired lighter H1 seeding, soft edge-count pressure, q=4 phase-aware placement/lifting, and AFF3CT-final selection"
    from .profiles import r12_mode7_floor_latency_profile_enabled, r12_mode8_floor_aware_profile_enabled

    if r12_mode7_floor_latency_profile_enabled():
        return "mode7 floor/latency r12: role-tail/TBP H2 with <=100 edge cap, 95..100 preferred edge band, diversified H2 flex, anti-sparse pressure, and real high-SNR screening"
    if r12_mode8_floor_aware_profile_enabled():
        return "mode8 floor-aware r12: role-tail/TBP H2 with <=98 edge latency cap, loose lower edge pressure, diversified H2 flex, soft low-ACE/6-cycle pressure, and high-SNR post-screening"
    if r12_leftbound_tbp_fast_profile_enabled():
        return "fast left-boundary TBP r12: role-tail H2, q=4 phase-aware placement/lifting, fast structural DE proxy, AFF3CT-final selection"
    if r12_leftbound_tbp_profile_enabled():
        return "left-boundary TBP r12: role-tail H2, q=4 phase-aware H1/H2 placement and lifting, high-edge left-boundary candidate priority"
    if r12_expanded_tbp_profile_enabled():
        return "expanded-TBP-inspired r12 H2/H1: external 32 columns, internal q=4 phase-aware H1/H2 placement and lifting initialization"
    if h2_banded_ldgm_profile_enabled():
        return "lower triangular H2: diagonal backbone, mostly degree 1/2 columns, selected 3/4/5 flex columns, full-rank by diagonal ones"
    if not relaxed_h2_profile_enabled():
        return "strict lower triangular, diagonal ones, bidiagonal backbone, type-spread 3/4/5 flex columns, full-rank required"
    return "relaxed triangularizable H2: diagonal ones, hidden-order bidiagonal chain, limited flex columns with weights 3/4/5, full-rank required"


def build_search_manifest(config: SearchConfig, modes: Sequence[int]) -> Dict[str, object]:
    search_args = {
        "out_root": config.out_root,
        "modes": config.modes_text,
        "seed": config.seed,
        "num_base": config.num_base,
        "de_population": config.de_population,
        "de_generations": config.de_generations,
        "local_steps": config.local_steps,
        "refine_keep": config.refine_keep,
        "lift_top": config.lift_top,
        "lift_retries": config.lift_retries,
        "sa_steps": config.sa_steps,
        "keep_candidates": config.keep_candidates,
        "warm_start_bases": config.warm_start_bases,
        "search_profile": config.search_profile,
    }
    return {
        "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "description": "32-column per-mode LDPC family rebuild",
        "modes": [asdict(MODES[m]) for m in modes],
        "constraints": {
            "columns": 32,
            "h2": _describe_h2_constraints(),
            "h1_h2_coupling": "H1 row placement is H2-aware: rows with heavier H2 load are down-weighted and light rows become anchors",
            "multi_edges": "forbidden",
            "truth_metric": "AFF3CT BP_HORIZONTAL_LAYERED + SPA",
            "search_profile": config.search_profile,
        },
        "search_args": search_args,
        "external_tools": discover_tools(Path.cwd()),
        "selected": {},
    }


def generate_mode_candidates(
    plan: ModeSearchPlan,
    mode: ModeSpec,
    base_dir: Path,
    warm_paths: Sequence[Path],
    generate_joint_warm_bases_fn: Callable[[ModeSpec, Sequence[Path], int, int], List[GeneratedBase]],
    differential_search_fn: Callable[[ModeSpec, int, int, int, int], List[Tuple[List[float], float]]],
    local_refine_vectors_fn: Callable[[ModeSpec, Sequence[Tuple[List[float], float]], int, int, int], List[Tuple[List[float], float]]],
    candidate_from_vector_fn: Callable[[ModeSpec, Sequence[float], int], GeneratedBase],
    evaluate_base_fn: Callable[[ModeSpec, str, Sequence[Sequence[int]], H2Meta, Sequence[int]], CandidateMetrics],
) -> Tuple[List[CandidateMetrics], Dict[str, List[List[int]]]]:
    rows: List[CandidateMetrics] = []
    matrices: Dict[str, List[List[int]]] = {}
    if plan.use_joint_warm:
        generated = generate_joint_warm_bases_fn(mode, warm_paths, plan.num_base, plan.candidate_seed_base)
    else:
        specs0 = differential_search_fn(
            mode,
            plan.generation_seed,
            plan.de_population,
            plan.de_generations,
            max(plan.num_base, plan.refine_keep),
        )
        specs = local_refine_vectors_fn(mode, specs0, plan.refine_seed, plan.local_steps, plan.num_base)
        generated = [
            candidate_from_vector_fn(mode, vec, plan.candidate_seed_base + idx * 104729)
            for idx, (vec, _score) in enumerate(specs)
        ]
    for idx, (base, meta, profile) in enumerate(generated):
        candidate_id = f"cand{idx:03d}"
        rows.append(evaluate_base_fn(mode, candidate_id, base, meta, profile))
        matrices[candidate_id] = base
        write_matrix(base_dir / f"{mode.stem}_{candidate_id}_base.txt", base)
    return rows, matrices


def lift_and_rank_mode_candidates(
    plan: ModeSearchPlan,
    mode: ModeSpec,
    rows: Sequence[CandidateMetrics],
    matrices: Dict[str, List[List[int]]],
    qc_dir: Path,
    lift_order_rows_fn: Callable[[ModeSpec, Sequence[CandidateMetrics], int], List[CandidateMetrics]],
    lift_greedy_sa_fn: Callable[[Sequence[Sequence[int]], int, int, int, int], Dict[Tuple[int, int], int] | None],
    count_lift_four_cycles_fn: Callable[[Sequence[Sequence[int]], Dict[Tuple[int, int], int], int], int],
    lift_six_cycle_stats_fn: Callable[[Sequence[Sequence[int]], Dict[Tuple[int, int], int], int], Tuple[int, float]],
    exact_lift_emd_score_fn: Callable[[Sequence[Sequence[int]], Dict[Tuple[int, int], int], int, int], float | None],
) -> Tuple[List[CandidateMetrics], int]:
    ranked_rows = lift_order_rows_fn(mode, rows, plan.lift_top)
    lifted = 0
    for row in ranked_rows:
        if lifted >= plan.lift_top:
            break
        if not row.base_pass:
            continue
        shifts = lift_greedy_sa_fn(
            matrices[row.candidate_id],
            mode.z,
            plan.lift_seed_base + int(row.candidate_id[-3:]) * 15485863,
            plan.lift_retries,
            plan.sa_steps,
        )
        if shifts is None:
            row.lift_success = False
            row.lift_four_cycles = -1
            row.lift_six_cycles = -1
            continue
        qc = lifted_qc_matrix(matrices[row.candidate_id], shifts)
        qc_path = qc_dir / f"{mode.stem}_{row.candidate_id}.qc"
        txt_path = qc_dir / f"{mode.stem}_{row.candidate_id}_shift.txt"
        write_aff3ct_qc(qc_path, qc, mode.z)
        write_matrix(txt_path, qc)
        row.lift_success = True
        row.lift_four_cycles = count_lift_four_cycles_fn(matrices[row.candidate_id], shifts, mode.z)
        row.lift_six_cycles, row.lift_six_ace_risk = lift_six_cycle_stats_fn(matrices[row.candidate_id], shifts, mode.z)
        if plan.compute_lift_emd:
            emd_score = exact_lift_emd_score_fn(matrices[row.candidate_id], shifts, mode.z, 8)
            row.lift_emd_score = -1.0 if emd_score is None else emd_score
        row.qc_path = qc_path.as_posix()
        lifted += 1
    ranked_rows.sort(
        key=lambda row: (
            not row.lift_success,
            row.lift_four_cycles if row.lift_four_cycles >= 0 else 10**9,
            row.lift_emd_score if row.lift_emd_score >= 0 else 10**18,
            row.lift_six_ace_risk,
            row.lift_six_cycles if row.lift_six_cycles >= 0 else 10**9,
            row.de_fitness,
        )
    )
    return ranked_rows, lifted


def record_mode_selection(root: Path, manifest: Dict[str, object], mode: ModeSpec, rows: Sequence[CandidateMetrics], keep_candidates: int) -> None:
    keep_rows = list(rows[:keep_candidates])
    if not keep_rows or not keep_rows[0].lift_success:
        return
    best = keep_rows[0]
    best_dir = root / "best" / mode.family
    best_dir.mkdir(parents=True, exist_ok=True)
    dst = best_dir / f"{mode.stem}_best.qc"
    shutil.copyfile(Path(best.qc_path), dst)
    manifest["selected"][str(mode.mode)] = {
        "candidate_id": best.candidate_id,
        "family": mode.family,
        "k": mode.k,
        "n": mode.n,
        "z": mode.z,
        "qc_path": dst.as_posix(),
        "source_qc_path": best.qc_path,
        "de_fitness": best.de_fitness,
        "lift_six_cycles": best.lift_six_cycles,
        "lift_six_ace_risk": best.lift_six_ace_risk,
        "lift_emd_score": best.lift_emd_score,
        "h2_variant": best.h2_variant,
    }


def finalize_search_archive(root: Path, manifest: Dict[str, object], all_rows: Sequence[CandidateMetrics]) -> None:
    write_candidate_csv(root / "all_candidate_summary.csv", all_rows)
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def resolve_search_modes(config: SearchConfig) -> List[int]:
    return parse_modes(config.modes_text)
