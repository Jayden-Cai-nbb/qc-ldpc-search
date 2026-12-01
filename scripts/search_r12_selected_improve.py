"""Improve the selected 94/93-edge matrices without changing their edge budgets."""
from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path
from types import SimpleNamespace

import search_r12_lowedge as core
import relift_r12_lowedge as lifting

SCREEN = {7: [3.45, 3.70], 8: [2.80, 3.05]}
REFINE = {7: [3.55, 3.65, 3.75], 8: [2.85, 2.95, 3.05]}
VALIDATE = {7: [3.45, 3.55, 3.65, 3.75], 8: [2.75, 2.85, 2.95, 3.05]}
TAIL = {7: [4.15], 8: [3.55]}


def selected_sources():
    selected = {}
    for mode in (7, 8):
        index, parents = core.sources(mode)
        selected[mode] = dict(mode=mode, candidate=index["candidate_id"],
                              delivered_matrix=str(parents[0][0]), sha256=index["sha256"])
    return selected


def save_qc(root, mode, cid, qc, parent, branch):
    spec = core.fp.MODES[mode]
    stat = core.structure(qc, spec.z)
    expected_edges = 94 if mode == 7 else 93
    if not stat["valid"] or stat["four_cycles"] or stat["edges"] != expected_edges:
        raise ValueError(f"Invalid candidate {mode}:{cid}")
    stem = root / f"mode{mode}" / "matrices" / cid
    core.write_aff3ct_qc(stem.with_suffix(".qc"), qc, spec.z)
    core.write_matrix(stem.with_suffix(".txt"), qc)
    core.write_matrix(stem.with_name(cid + "_base.txt"), core.support(qc))
    return dict(mode=mode, candidate=cid, matrix=str(stem.with_suffix(".txt")),
                parent=parent, branch=branch, **stat)


def support_swaps(qc, mode, count, rng):
    z = core.fp.MODES[mode].z
    found, seen = [], set()
    for _ in range(count * 150):
        r1, r2 = rng.sample(range(16), 2)
        first = [c for c in range(16) if qc[r1][c] >= 0 and qc[r2][c] < 0]
        second = [c for c in range(16) if qc[r2][c] >= 0 and qc[r1][c] < 0]
        if not first or not second:
            continue
        c1, c2 = rng.choice(first), rng.choice(second)
        trial = [row[:] for row in qc]
        trial[r1][c1] = trial[r2][c2] = -1
        trial[r1][c2] = trial[r2][c1] = 0
        base = core.support(trial)
        if not core.fp.degree2_subgraph_acyclic(base, 16):
            continue
        for encoded in rng.sample(range(z*z), min(z*z, 20)):
            trial[r1][c2], trial[r2][c1] = divmod(encoded, z)
            if core.fp.count_lift_four_cycles(base, core.shifts(trial), z):
                continue
            key = tuple(tuple(row) for row in trial)
            if key not in seen:
                seen.add(key)
                found.append([row[:] for row in trial])
            break
        if len(found) == count:
            break
    return found


def generate(args, sources):
    saved = args.out / "candidates.csv"
    if saved.exists():
        return core.read_csv(saved)
    all_rows = []
    for mode, source in sources.items():
        qc = core.read_qc(source["delivered_matrix"], core.fp.MODES[mode].z)
        baseline = save_qc(args.out, mode, "baseline", qc, source["delivered_matrix"], "selected_reference")
        rows = [baseline]
        opts = SimpleNamespace(out=args.out, limit=args.single_count, seed=args.seed + mode)
        rows.extend(lifting.single_shift_pool([baseline], opts))
        for i, trial in enumerate(support_swaps(qc, mode, args.swap_count, random.Random(args.seed + mode * 1009))):
            assert core.fp.row_weights(core.support(trial)) == core.fp.row_weights(core.support(qc))
            assert core.fp.col_weights(core.support(trial)) == core.fp.col_weights(core.support(qc))
            assert [row[16:] for row in trial] == [row[16:] for row in qc]
            rows.append(save_qc(args.out, mode, f"swap{i:03d}", trial, baseline["matrix"], "H1_degree_preserving_swap"))
        for i in range(args.relifts):
            trial = lifting.lift_one((baseline, i, args.seed + mode * 100003 + i * 104729, 400, 200, args.out))
            if trial:
                rows.append(trial)
        unique, seen = [], set()
        for row in rows:
            sha = core.digest(row["matrix"])
            if sha not in seen:
                seen.add(sha)
                unique.append(dict(row, sha256=sha))
        core.write_csv(args.out / f"mode{mode}" / "candidates.csv", unique)
        all_rows.extend(unique)
        print(f"[POOL] mode={mode} candidates={len(unique)-1} edges={baseline['edges']}", flush=True)
    core.write_csv(saved, all_rows)
    return all_rows


def final_pool(rows, results, keep):
    chosen = []
    for mode in (7, 8):
        group = [row for row in rows if int(row["mode"]) == mode]
        baseline = next(row for row in group if row["candidate"] == "baseline")
        def rank(row):
            points = [r for r in results if int(r["mode"]) == mode and r["candidate"] == row["candidate"]]
            cross = core.crossing(points)
            if cross is None:
                cross = min(float(r["ebn0_db"]) for r in points) if all(float(r["ber"]) < 1e-5 for r in points) else math.inf
            high = max(points, key=lambda r: float(r["ebn0_db"]))
            return cross, float(high["fer"]), float(high["ber"]), row["candidate"]
        candidates = sorted([row for row in group if row != baseline], key=rank)
        chosen.extend([baseline] + candidates[:keep])
    return chosen


def summarize(root, rows, results, tails, filename="validation_summary.csv"):
    summary = []
    for mode in (7, 8):
        group = [r for r in results if int(r["mode"]) == mode]
        reference = core.crossing([r for r in group if r["candidate"] == "baseline"])
        baseline_tail = next(r for r in tails if int(r["mode"]) == mode and r["candidate"] == "baseline")
        for row in [r for r in rows if int(r["mode"]) == mode]:
            cross = core.crossing([r for r in group if r["candidate"] == row["candidate"]])
            gain = reference-cross if reference is not None and cross is not None else None
            tail = next(r for r in tails if int(r["mode"]) == mode and r["candidate"] == row["candidate"])
            summary.append(dict(row, quant=group[0]["quant"], baseline_crossing_db=reference, crossing_db=cross, gain_db=gain,
                                loss_db=-gain if gain is not None else None,
                                tail_fer=tail["fer"], tail_frame_errors=tail["frame_err"],
                                baseline_tail_fer=baseline_tail["fer"], baseline_tail_frame_errors=baseline_tail["frame_err"],
                                status="reference" if row["candidate"] == "baseline" else "point_estimate_only"))
    core.write_csv(root / filename, summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--stage", choices=["generate", "screen", "refine", "validate"], default="generate")
    parser.add_argument("--seed", type=int, default=20261021)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--single-count", type=int, default=96)
    parser.add_argument("--swap-count", type=int, default=24)
    parser.add_argument("--relifts", type=int, default=8)
    parser.add_argument("--screen-frames", type=int, default=60000)
    parser.add_argument("--refine-frames", type=int, default=500000)
    parser.add_argument("--validate-frames", type=int, default=2000000)
    parser.add_argument("--keep", type=int, default=6)
    parser.add_argument("--final-keep", type=int, default=2)
    args = parser.parse_args()
    if min(args.jobs, args.single_count, args.keep, args.final_keep, args.screen_frames, args.refine_frames, args.validate_frames) < 1:
        parser.error("Counts must be positive")
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    args.exe_hash = core.digest(core.EXE)
    args.reuse_root = []
    sources = selected_sources()
    config = dict(seed=args.seed, seed_scheme=core.SEED_SCHEME, executable_sha256=args.exe_hash,
                  **core.simulation_config(), alpha=[0.875, 1.0, 20],
                  single_count=args.single_count, swap_count=args.swap_count, relifts=args.relifts,
                  screen_frames=args.screen_frames, refine_frames=args.refine_frames, validate_frames=args.validate_frames,
                  sources={str(mode): source for mode, source in sources.items()}, edge_budgets={"7": 94, "8": 93})
    path = args.out / "config.json"
    if path.exists() and json.loads(path.read_text()) != config:
        raise ValueError("Output directory configuration differs")
    path.write_text(json.dumps(config, indent=2), encoding="utf-8")
    rows = generate(args, sources)
    if args.stage == "generate":
        return
    screen = core.scan(rows, SCREEN, "screen", args.screen_frames, args)
    rows = core.shortlist(rows, screen, args.keep)
    core.write_csv(args.out / "screen_shortlist.csv", rows)
    if args.stage == "screen":
        return
    refine = core.scan(rows, REFINE, "refine", args.refine_frames, args)
    rows = final_pool(rows, refine, args.final_keep)
    core.write_csv(args.out / "final_pool.csv", rows)
    if args.stage == "refine":
        return
    # Freeze finalists before seeing validation streams with separate seeds.
    validate = core.scan(rows, VALIDATE, "validate", args.validate_frames, args)
    tail = core.scan(rows, TAIL, "tail", args.validate_frames, args)
    summary = summarize(args.out, rows, validate, tail)
    review = core.scan(rows, VALIDATE, "validate", args.validate_frames, args, core.delivery.REVIEW_QUANT)
    review_tail = core.scan(rows, TAIL, "tail", args.validate_frames, args, core.delivery.REVIEW_QUANT)
    summarize(args.out, rows, review, review_tail, "validation_summary_9_7.csv")
    for row in summary:
        print(f"[RESULT] mode={row['mode']} {row['candidate']} gain_db={row['gain_db']} tail_FE={row['tail_frame_errors']}", flush=True)


if __name__ == "__main__":
    main()
