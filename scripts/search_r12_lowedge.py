"""Reproducible mode7/8 QC neighborhood search with delivery SSE2 selection.

The canonical archive is read-only. Search outputs are never promoted automatically.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import family_pipeline as fp
from ldpc_family.io_utils import write_aff3ct_qc, write_matrix
from ldpc_family import delivery

EXE = delivery.EXE
SEED_SCHEME = "delivery_continuous_pcg_point_seeds_v1"
FRAME_BLOCK = 1 << 24
SNRS = {7: [3.25, 3.40, 3.55, 3.70, 3.85], 8: [2.65, 2.80, 2.95, 3.10, 3.25]}


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"No rows for {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def point_seed(master, mode, stage, snr, frames):
    stage_id = {"screen": 0, "refine": 1, "validate": 2, "tail": 3}[stage]
    snr_centi = round(snr * 100)
    if not (0 <= master < 1 << 25 and 0 <= mode < 16 and 0 < frames < FRAME_BLOCK
            and 0 <= snr_centi < 512 and abs(snr - snr_centi / 100) < 1e-8):
        raise ValueError("Seed layout requires master<2^25, mode<16, frames<2^24, and SNR on the 0.01 dB grid in [0,5.11]")
    # Retain the injective uint64 layout for run/mode/stage/SNR identities.
    # Delivery uses continuous PCG streams, not per-frame seed increments.
    # Spacing these seeds does not prove disjoint RNG subsequences.
    return (((master * 16 + mode) * 4 + stage_id) * 512 + snr_centi) * FRAME_BLOCK


def simulation_identity(request):
    command = request["command"]
    parameters = [(command[i], command[i + 1]) for i in range(1, len(command), 2)
                  if command[i] not in ("--out", "--matrix")]
    return (request.get("seed_scheme", "legacy"), request["executable_sha256"],
            request["matrix_sha256"], request.get("baseline_config_sha256"),
            request.get("command_cwd"), parameters)


def simulation_config():
    return dict(iterations=delivery.ITERATIONS, primary_quant=delivery.PRIMARY_QUANT,
                review_quant=delivery.REVIEW_QUANT, kernel=delivery.CONFIG["kernel"],
                ber_scope=delivery.CONFIG["ber_scope"], source=delivery.CONFIG["source"],
                baseline_config_sha256=digest(REPO / "baseline/config.json"),
                baseline_index_sha256=digest(REPO / "matrices/index.json"))


def read_qc(path, z):
    return delivery.read_matrix(path, z, 16)


def support(qc):
    return [[int(value >= 0) for value in row] for row in qc]


def shifts(qc):
    return {(r, c): v for r, row in enumerate(qc) for c, v in enumerate(row) if v >= 0}


def structure(qc, z):
    base = support(qc)
    cws = fp.col_weights(base)
    rws = fp.row_weights(base)
    # A lower-triangular H2 with permutation blocks on its diagonal is invertible
    # after lifting, not merely full rank at the binary base level.
    triangular = all(qc[r][16 + r] >= 0 for r in range(16)) and all(
        qc[r][16 + c] < 0 for r in range(16) for c in range(r + 1, 16)
    )
    valid = (triangular and min(cws[:16]) >= 2 and min(cws[16:]) >= 1
             and min(rws) >= 3 and fp.degree2_subgraph_acyclic(base, 16))
    four = fp.count_lift_four_cycles(base, shifts(qc), z)
    six, risk = fp.lift_six_cycle_stats(base, shifts(qc), z)
    return dict(edges=sum(rws), max_row=max(rws), valid=valid,
                four_cycles=four, six_cycles=six, six_ace_risk=risk)


def sources(mode):
    z = fp.MODES[mode].z
    index, archive = delivery.baseline(mode)
    found = [(archive, read_qc(archive, z), "delivery")]
    return index, found


def mutate(qc, target, z, rng, relift=False):
    qc = [row[:] for row in qc]
    while len(shifts(qc)) > target:
        base = support(qc)
        cws = fp.col_weights(base)
        rws = fp.row_weights(base)
        removable = [(r, c) for r, c in shifts(qc)
                     if rws[r] > 3 and cws[c] > 2
                     and (c < 16 or r > c - 16 + 1)]
        if not removable:
            return None
        # Keep several deletion policies so the structural proxy cannot choose
        # the entire population before the real decoder has evaluated it.
        if rng.random() < 0.5:
            r, c = rng.choice(removable)
        else:
            r, c = max(rng.sample(removable, min(5, len(removable))),
                       key=lambda edge: rws[edge[0]] + 0.3 * cws[edge[1]])
        qc[r][c] = -1
    if len(shifts(qc)) != target:
        return None
    base = support(qc)
    if not fp.degree2_subgraph_acyclic(base, 16):
        return None
    if relift:
        new = fp.lift_greedy_sa(base, z, rng.randrange(2**31), retries=12, sa_steps=24)
        return fp.lifted_qc_matrix(base, new) if new else None
    # Shift perturbations preserve the pruned topology and prohibit 4-cycles.
    for _ in range(rng.randrange(1, 6)):
        r, c = rng.choice(list(shifts(qc)))
        old = qc[r][c]
        qc[r][c] = rng.randrange(z)
        if fp.count_lift_four_cycles(base, shifts(qc), z):
            qc[r][c] = old
    return qc


def prepare_mode(mode, args):
    root = args.out / f"mode{mode}"
    path = root / "candidates.csv"
    if path.exists():
        return read_csv(path)
    spec = fp.MODES[mode]
    index, parents = sources(mode)
    write_csv(root / "sources.csv", [dict(path=str(path), kind=kind, sha256=digest(path),
                                          **structure(qc, spec.z)) for path, qc, kind in parents])
    rows, seen = [], set()

    def save(qc, parent, branch, cid):
        key = tuple(tuple(row) for row in qc)
        if key in seen:
            return False
        stat = structure(qc, spec.z)
        if not stat["valid"] or stat["four_cycles"]:
            return False
        if cid != "baseline" and not 90 <= stat["edges"] <= 94:
            return False
        seen.add(key)
        stem = root / "matrices" / cid
        write_aff3ct_qc(stem.with_suffix(".qc"), qc, spec.z)
        write_matrix(stem.with_suffix(".txt"), qc)
        write_matrix(stem.with_name(cid + "_base.txt"), support(qc))
        rows.append(dict(mode=mode, candidate=cid, parent=str(parent), branch=branch,
                         matrix=str(stem.with_suffix(".txt").resolve()), **stat))
        return True

    if not save(parents[0][1], parents[0][0], index["candidate_id"], "baseline"):
        raise ValueError("Baseline failed structural checks")
    for parent, qc, kind in parents[1:]:
        if len(rows) - 1 >= max(1, args.candidates // 3):
            break
        save(qc, parent, kind, f"cand{len(rows):03d}")
    rng = random.Random(args.seed + mode * 1009)
    attempts = 0
    while len(rows) < args.candidates + 1 and attempts < args.candidates * 80:
        attempts += 1
        parent, qc, _ = parents[0] if attempts % 2 else rng.choice(parents)
        target = rng.choice([92] * 6 + [90, 91, 93, 94])
        relift = attempts % 9 == 0
        trial = mutate(qc, target, spec.z, rng, relift)
        if trial is not None:
            save(trial, parent, "relift" if relift else "prune_shift", f"cand{len(rows):03d}")
        if attempts % 20 == 0:
            print(f"[GENERATE] mode={mode} accepted={len(rows)-1} attempts={attempts}", flush=True)
    if len(rows) < 2:
        raise RuntimeError("No valid low-edge candidates")
    write_csv(path, rows)
    print(f"[POOL] mode={mode} candidates={len(rows)-1}", flush=True)
    return rows


def simulate(row, snr, stage, frames, args, quant=delivery.PRIMARY_QUANT):
    mode = int(row["mode"])
    spec = fp.MODES[mode]
    if row["candidate"] == "baseline":
        _, frozen = delivery.baseline(mode)
        if read_qc(row["matrix"], spec.z) != read_qc(frozen, spec.z):
            raise ValueError(f"Candidate pool uses a different baseline for mode {mode}")
    stem = args.out / f"mode{mode}" / stage / f"{row['candidate']}_{snr:.3f}_{quant.replace('/', '_')}"
    stem.parent.mkdir(parents=True, exist_ok=True)
    output = Path(str(stem) + ".csv")
    seed = point_seed(args.seed, mode, stage, snr, frames)
    cmd = delivery.command(mode, row["matrix"], quant, [snr], frames, seed)
    request = dict(command=cmd, executable_sha256=args.exe_hash, matrix_sha256=digest(row["matrix"]),
                   seed_scheme=SEED_SCHEME, command_cwd=str(delivery.MODEL),
                   baseline_config_sha256=digest(REPO / "baseline/config.json"),
                   quant=quant, ber_scope=delivery.CONFIG["ber_scope"])
    request_path = Path(str(stem) + ".json")
    if output.exists() and request_path.exists() and json.loads(request_path.read_text()) == request:
        old = read_csv(output)
        if len(old) == 1 and int(old[0]["frames"]) == frames and float(old[0]["avg_iter"]) == delivery.ITERATIONS:
            return dict(old[0], mode=mode, candidate=row["candidate"], edges=row["edges"], stage=stage)
    for reuse_root in getattr(args, "reuse_root", []):
        source_stem = reuse_root / f"mode{mode}" / stage / stem.name
        source_csv = Path(str(source_stem) + ".csv")
        source_json = Path(str(source_stem) + ".json")
        if not source_csv.exists() or not source_json.exists():
            continue
        original_request = json.loads(source_json.read_text())
        if simulation_identity(original_request) != simulation_identity(request):
            continue
        cached = read_csv(source_csv)
        if len(cached) == 1 and int(cached[0]["frames"]) == frames and float(cached[0]["avg_iter"]) == delivery.ITERATIONS:
            return dict(cached[0], mode=mode, candidate=row["candidate"], edges=row["edges"],
                        stage=stage, reused_source_csv=str(source_csv.resolve()))
    request_path.write_text(json.dumps(request, indent=2), encoding="utf-8")
    log_path = Path(str(stem) + ".log")
    with log_path.open("w", encoding="utf-8") as log:
        subprocess.run(cmd, cwd=delivery.MODEL, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=7200)
    results = delivery.completed_events(log_path.read_text(encoding="utf-8"))
    if len(results) != 1:
        raise RuntimeError(f"Incomplete simulation: {output}")
    result = results[0]
    delivery.validate_point(result, mode, snr, frames)
    # Retain existing search CSV names while using information-bit counts.
    result.update(bits=result["information_bits"], bit_err=result["bit_errors"],
                  frame_err=result["frame_errors"], avg_iter=result["mean_iterations_per_block"],
                  quant=quant, ber_scope=delivery.CONFIG["ber_scope"])
    write_csv(output, [result])
    return dict(result, mode=mode, candidate=row["candidate"], edges=row["edges"], stage=stage)


def scan(rows, points, stage, frames, args, quant=delivery.PRIMARY_QUANT):
    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        jobs = [pool.submit(simulate, row, snr, stage, frames, args, quant)
                for row in rows for snr in points[int(row["mode"])]]
        for future in as_completed(jobs):
            result = future.result()
            results.append(result)
            print(f"[{stage.upper()}] {len(results)}/{len(jobs)} mode={result['mode']} "
                  f"{result['candidate']} snr={result['ebn0_db']} BER={result['ber']}", flush=True)
    suffix = "" if quant == delivery.PRIMARY_QUANT else "_" + quant.replace("/", "_")
    write_csv(args.out / (stage + suffix + "_results.csv"), results)
    return results


def shortlist(rows, results, keep):
    picked = []
    for mode in sorted({int(row["mode"]) for row in rows}):
        group = [row for row in rows if int(row["mode"]) == mode]
        def score(row):
            values = [r for r in results if int(r["mode"]) == mode and r["candidate"] == row["candidate"]]
            return sum(math.log10((int(r["bit_err"]) + 1) / int(r["bits"]))
                       + 0.25 * math.log10((int(r["frame_err"]) + 1) / int(r["frames"])) for r in values)
        baseline = next(row for row in group if row["candidate"] == "baseline")
        candidates = sorted([row for row in group if row != baseline], key=score)
        picked.extend([baseline] + candidates[:keep])
    return picked


def crossing(rows):
    points = sorted((float(r["ebn0_db"]), float(r["ber"])) for r in rows)
    crosses = []
    for (x0, b0), (x1, b1) in zip(points, points[1:]):
        if b0 > 1e-5 >= b1 > 0:
            crosses.append(x0 + (math.log10(1e-5) - math.log10(b0)) * (x1-x0) / (math.log10(b1)-math.log10(b0)))
    return crosses[0] if len(crosses) == 1 else None


def validation_candidates(rows, results):
    def rank(row):
        points = [r for r in results if int(r["mode"]) == int(row["mode"]) and r["candidate"] == row["candidate"]]
        estimate = crossing(points)
        if estimate is None:
            # A curve entirely below target has an upper bound, not a measured
            # crossing. It merits validation on the wider SNR grid.
            estimate = min(float(r["ebn0_db"]) for r in points) if all(float(r["ber"]) < 1e-5 for r in points) else math.inf
        endpoint = max(points, key=lambda r: float(r["ebn0_db"]))
        return estimate, float(endpoint["ber"]), float(endpoint["fer"]), row["candidate"]

    picked = []
    for mode in sorted({int(row["mode"]) for row in rows}):
        group = [row for row in rows if int(row["mode"]) == mode]
        picked.append(next(row for row in group if row["candidate"] == "baseline"))
        candidates = sorted([row for row in group if row["candidate"] != "baseline"], key=rank)
        picked.extend(candidates[:2])
        for edge_count in (92, 94):
            band = [row for row in candidates if int(row["edges"]) == edge_count]
            for row in band[:1]:
                if not any(int(old["mode"]) == mode and old["candidate"] == row["candidate"] for old in picked):
                    picked.append(row)
    return picked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--stage", choices=["generate", "screen", "refine", "validate"], default="generate")
    parser.add_argument("--candidate-csv", type=Path, help="Evaluate an existing candidate pool with one baseline per mode")
    parser.add_argument("--validation-only", action="store_true", help="Validate the exact input pool without selecting on new validation data")
    parser.add_argument("--reuse-root", type=Path, action="append", default=[], help="Reuse identical completed simulation points, recording provenance")
    parser.add_argument("--modes", default="7,8")
    parser.add_argument("--seed", type=int, default=20260922)
    parser.add_argument("--candidates", type=int, default=64)
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--screen-frames", type=int, default=60000)
    parser.add_argument("--refine-frames", type=int, default=250000)
    parser.add_argument("--validate-frames", type=int, default=1500000)
    args = parser.parse_args()
    args.out = args.out.resolve()
    modes = [int(value) for value in args.modes.split(",")]
    if any(mode not in (7, 8) for mode in modes) or args.candidates < 1 or args.jobs < 1:
        parser.error("Only modes 7/8 and positive counts are supported")
    if args.validation_only and (args.stage != "validate" or not args.candidate_csv):
        parser.error("--validation-only requires --stage validate and --candidate-csv")
    args.out.mkdir(parents=True, exist_ok=True)
    args.exe_hash = digest(EXE)
    config = dict(seed=args.seed, candidates=args.candidates, modes=modes, edges=[90, 92, 94],
                  max_loss_db=0.1, **simulation_config(),
                  alpha=[0.875, 1.0, 20], executable_sha256=args.exe_hash,
                  seed_scheme=SEED_SCHEME, validation_only=args.validation_only)
    config_path = args.out / "config.json"
    if args.candidate_csv:
        config["candidate_csv"] = str(args.candidate_csv.resolve())
        config["candidate_csv_sha256"] = digest(args.candidate_csv)
    if config_path.exists() and json.loads(config_path.read_text()) != config:
        raise ValueError("Output directory belongs to a different configuration")
    config_path.write_text(json.dumps(config, indent=2), encoding="utf-8")
    if args.candidate_csv:
        rows = [row for row in read_csv(args.candidate_csv) if int(row["mode"]) in modes]
        for mode in modes:
            if sum(int(row["mode"]) == mode and row["candidate"] == "baseline" for row in rows) != 1:
                raise ValueError(f"Mode {mode} needs exactly one baseline")
        for row in rows:
            if row["candidate"] != "baseline" and not 90 <= int(row["edges"]) <= 94:
                raise ValueError("Candidate edge count outside requested bounds")
    else:
        rows = [row for mode in modes for row in prepare_mode(mode, args)]
    if args.stage == "generate":
        return
    if not args.validation_only:
        if not args.candidate_csv or args.stage == "screen":
            results = scan(rows, {mode: [SNRS[mode][2], SNRS[mode][3]] for mode in modes},
                           "screen", args.screen_frames, args)
            if args.stage == "screen":
                write_csv(args.out / "screen_shortlist.csv", shortlist(rows, results, 8))
                return
            rows = shortlist(rows, results, 8)
        results = scan(rows, {mode: SNRS[mode][1:4] for mode in modes}, "refine", args.refine_frames, args)
        if args.stage == "refine":
            write_csv(args.out / "refine_shortlist.csv", validation_candidates(rows, results))
            return
        rows = validation_candidates(rows, results)
    results = scan(rows, SNRS, "validate", args.validate_frames, args)
    tail = scan(rows, {mode: [SNRS[mode][-1] + 0.3] for mode in modes}, "tail", args.validate_frames, args)
    review = scan(rows, SNRS, "validate", args.validate_frames, args, delivery.REVIEW_QUANT)
    review_tail = scan(rows, {mode: [SNRS[mode][-1] + 0.3] for mode in modes},
                       "tail", args.validate_frames, args, delivery.REVIEW_QUANT)
    summary = []
    for mode in modes:
        baseline_cross = crossing([r for r in results if int(r["mode"]) == mode and r["candidate"] == "baseline"])
        review_baseline = crossing([r for r in review if int(r["mode"]) == mode and r["candidate"] == "baseline"])
        for row in [r for r in rows if int(r["mode"]) == mode]:
            pts = [r for r in results if int(r["mode"]) == mode and r["candidate"] == row["candidate"]]
            cross = crossing(pts)
            loss = cross - baseline_cross if cross is not None and baseline_cross is not None else None
            tail_row = next(r for r in tail if int(r["mode"]) == mode and r["candidate"] == row["candidate"])
            review_cross = crossing([r for r in review if int(r["mode"]) == mode and r["candidate"] == row["candidate"]])
            review_tail_row = next(r for r in review_tail if int(r["mode"]) == mode and r["candidate"] == row["candidate"])
            summary.append(dict(row, quant=delivery.PRIMARY_QUANT, crossing_db=cross, baseline_crossing_db=baseline_cross, loss_db=loss,
                                ber_point_estimate_pass=loss is not None and loss <= 0.1,
                                tail_fer=tail_row["fer"], tail_frame_errors=tail_row["frame_err"],
                                review_quant=delivery.REVIEW_QUANT, review_crossing_db=review_cross,
                                review_baseline_crossing_db=review_baseline,
                                review_loss_db=review_cross-review_baseline if review_cross is not None and review_baseline is not None else None,
                                review_tail_fer=review_tail_row["fer"],
                                note="Monte Carlo point estimate; FER review required; not auto-promoted"))
    write_csv(args.out / "validation_summary.csv", summary)


if __name__ == "__main__":
    main()
