"""Generate fresh QC lifts of decoder-screened 90..94-edge R1/2 bases."""
from __future__ import annotations

import argparse
import json
import random
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import search_r12_lowedge as search


def lift_one(task):
    parent, index, seed, retries, sa_steps, out = task
    mode = int(parent["mode"])
    z = search.fp.MODES[mode].z
    qc = search.read_qc(Path(parent["matrix"]).with_suffix(".qc"), z)
    base = search.support(qc)
    new = search.fp.lift_greedy_sa(base, z, seed, retries, sa_steps)
    if new is None:
        return None
    qc = search.fp.lifted_qc_matrix(base, new)
    stat = search.structure(qc, z)
    if not stat["valid"] or stat["four_cycles"] or not 90 <= stat["edges"] <= 94:
        return None
    cid = f"relift_{parent['candidate']}_{index:02d}"
    stem = out / f"mode{mode}" / "matrices" / cid
    search.write_matrix(stem.with_suffix(".txt"), qc)
    search.write_matrix(stem.with_name(cid + "_base.txt"), base)
    search.write_aff3ct_qc(stem.with_suffix(".qc"), qc, z)
    return dict(mode=mode, candidate=cid, matrix=str(stem.with_suffix(".txt")),
                parent=parent["matrix"], branch="fresh_lift", seed=seed, **stat)


def single_shift_pool(parents, args):
    candidates = []
    for parent in parents:
        mode = int(parent["mode"])
        z = search.fp.MODES[mode].z
        original = search.read_qc(Path(parent["matrix"]).with_suffix(".qc"), z)
        base = search.support(original)
        col_weights = search.fp.col_weights(base)
        for (r, c), old in search.shifts(original).items():
            if col_weights[c] == 1:
                continue
            for value in range(z):
                if value == old:
                    continue
                qc = [row[:] for row in original]
                qc[r][c] = value
                stat = search.structure(qc, z)
                if stat["valid"] and not stat["four_cycles"]:
                    candidates.append((parent, qc, r, c, old, value, stat))
    candidates.sort(key=lambda item: (item[-1]["six_ace_risk"], item[-1]["six_cycles"]))
    if len(candidates) > args.limit:
        # Retain structural winners and a reproducible random half for diversity.
        keep = args.limit // 2
        candidates = candidates[:keep] + random.Random(args.seed).sample(candidates[keep:], args.limit-keep)
    rows = []
    for parent, qc, r, c, old, value, stat in candidates:
        mode = int(parent["mode"])
        cid = f"shift_{parent['candidate']}_r{r:02d}c{c:02d}s{value}"
        stem = args.out / f"mode{mode}" / "matrices" / cid
        search.write_matrix(stem.with_suffix(".txt"), qc)
        search.write_matrix(stem.with_name(cid + "_base.txt"), search.support(qc))
        search.write_aff3ct_qc(stem.with_suffix(".qc"), qc, search.fp.MODES[mode].z)
        rows.append(dict(mode=mode, candidate=cid, matrix=str(stem.with_suffix(".txt")),
                         parent=parent["matrix"], branch="single_shift", change=f"{r},{c}:{old}->{value}", **stat))
    return rows


def combine_shift_pool(parents, args):
    origins = {parent["parent"] for parent in parents}
    if len(origins) != 1:
        raise ValueError("Single-shift variants must share one origin")
    mode = int(parents[0]["mode"])
    z = search.fp.MODES[mode].z
    original = search.read_qc(Path(next(iter(origins))).with_suffix(".qc"), z)
    changes = []
    for parent in parents:
        qc = search.read_qc(Path(parent["matrix"]).with_suffix(".qc"), z)
        diff = [(r, c, qc[r][c]) for r in range(16) for c in range(32) if qc[r][c] != original[r][c]]
        if len(diff) != 1:
            raise ValueError("Expected exactly one changed shift per parent")
        changes.append((parent, diff[0]))
    rows = []
    for (first, a), (second, b) in combinations(changes, 2):
        if a[:2] == b[:2]:
            continue
        qc = [row[:] for row in original]
        for r, c, value in (a, b):
            qc[r][c] = value
        stat = search.structure(qc, z)
        if not stat["valid"] or stat["four_cycles"]:
            continue
        cid = f"pair{len(rows):03d}"
        stem = args.out / f"mode{mode}" / "matrices" / cid
        search.write_matrix(stem.with_suffix(".txt"), qc)
        search.write_matrix(stem.with_name(cid + "_base.txt"), search.support(qc))
        search.write_aff3ct_qc(stem.with_suffix(".qc"), qc, z)
        rows.append(dict(mode=mode, candidate=cid, matrix=str(stem.with_suffix(".txt")),
                         parent=json.dumps([first["matrix"], second["matrix"]]), branch="combined_shifts", **stat))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pool", type=Path, required=True)
    parser.add_argument("--parents", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--lifts", type=int, default=12)
    parser.add_argument("--retries", type=int, default=800)
    parser.add_argument("--sa-steps", type=int, default=400)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20260924)
    parser.add_argument("--single-shift", action="store_true")
    parser.add_argument("--limit", type=int, default=128)
    parser.add_argument("--combine-shifts", action="store_true")
    args = parser.parse_args()
    if min(args.lifts, args.retries, args.jobs, args.limit) < 1 or args.sa_steps < 0:
        parser.error("Invalid counts")
    if args.single_shift and args.combine_shifts:
        parser.error("Choose single-shift enumeration or combining variants")
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    rows = search.read_csv(args.source_pool)
    requested = args.parents.split(",")
    parents = [row for row in rows if row["candidate"] in requested]
    if len(parents) != len(requested) or len({row["mode"] for row in rows}) != 1:
        raise ValueError("Use one mode and unique existing parent IDs")
    baseline = next(row for row in rows if row["candidate"] == "baseline")
    config = {key: str(value) if isinstance(value, Path) else value for key, value in vars(args).items()}
    if not args.single_shift:
        config.pop("single_shift")
        config.pop("limit")
    if not args.combine_shifts:
        config.pop("combine_shifts")
    config["source_pool_sha256"] = search.digest(args.source_pool)
    config_path = args.out / "relift_config.json"
    if config_path.exists() and json.loads(config_path.read_text()) != config:
        raise ValueError("Output belongs to another configuration")
    config_path.write_text(json.dumps(config, indent=2), encoding="utf-8")
    results = [baseline] + parents
    if args.combine_shifts:
        results = [baseline] + combine_shift_pool(parents, args)
        if len(results) == 1:
            raise ValueError("No valid combined shift candidates")
        search.write_csv(args.out / "candidates.csv", results)
        print(f"[DONE] {len(results)-1} combined-shift candidates", flush=True)
        return
    if args.single_shift:
        results.extend(single_shift_pool(parents, args))
        search.write_csv(args.out / "candidates.csv", results)
        print(f"[DONE] {len(results)-len(parents)-1} single-shift candidates", flush=True)
        return
    tasks = [(parent, i, args.seed + p * 1009 + i * 104729, args.retries, args.sa_steps, args.out)
             for p, parent in enumerate(parents) for i in range(args.lifts)]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(lift_one, task) for task in tasks]
        for i, future in enumerate(as_completed(futures), 1):
            row = future.result()
            if row:
                results.append(row)
            print(f"[RELIFT] {i}/{len(tasks)} valid={len(results)-len(parents)-1}", flush=True)
    results.sort(key=lambda row: row["candidate"])
    search.write_csv(args.out / "candidates.csv", results)
    print(f"[DONE] {len(results)-1} candidates including unchanged parents", flush=True)


if __name__ == "__main__":
    main()
