"""Run delivery baseline/candidate matrices with the workspace's fixed contract."""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ldpc_family import delivery


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", type=int, choices=range(11), required=True)
    parser.add_argument("--matrix", type=Path, help="Candidate headerless shift matrix; otherwise frozen baseline")
    parser.add_argument("--quant", choices=["10/8", "9/7", "both"], default="10/8")
    parser.add_argument("--snrs", required=True, help="Comma-separated information-bit Eb/N0 in dB")
    parser.add_argument("--frames", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261028)
    parser.add_argument("--verify", action="store_true", help="Serialize 1..10 random-information frames")
    parser.add_argument("--noiseless", action="store_true")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    spec, baseline = delivery.baseline(args.mode)
    matrix = args.matrix.resolve() if args.matrix else baseline
    snrs = [float(value) for value in args.snrs.split(",")]
    quants = [delivery.PRIMARY_QUANT, delivery.REVIEW_QUANT] if args.quant == "both" else [args.quant]
    commands = {q: delivery.command(args.mode, matrix, q, snrs, args.frames, args.seed,
                                    verify=args.verify, noiseless=args.noiseless) for q in quants}
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    manifest = dict(status="running",baseline=spec, matrix=str(matrix),
                    matrix_sha256=delivery.digest(matrix), baseline_config=delivery.CONFIG,
                    command_cwd=str(delivery.MODEL), commands=commands)
    points = []
    try:
        for quant, command in commands.items():
            log_path = out / (quant.replace("/", "_") + ".jsonl")
            with log_path.open("w", encoding="utf-8") as log, log_path.with_suffix(".stderr.log").open("w", encoding="utf-8") as err:
                subprocess.run(command, cwd=delivery.MODEL, stdout=log, stderr=err,
                               timeout=7200, check=True)
            rows = delivery.completed_events(log_path.read_text(encoding="utf-8"))
            if len(rows) != len(snrs):
                raise ValueError("Missing simulation points")
            for point, snr in zip(rows, snrs):
                delivery.validate_point(point, args.mode, snr, args.frames)
                points.append(dict(quant=quant, **point))
                print(f"mode={args.mode} quant={quant} Eb/N0={snr:g} frames={point['frames']} "
                      f"information_BER={point['ber']} FER={point['fer']}", flush=True)
        with (out / "points.csv").open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(points[0]))
            writer.writeheader()
            writer.writerows(points)
        manifest.update(status="complete", points=len(points))
    except Exception as error:
        manifest.update(status="failed", error=str(error))
        raise
    finally:
        manifest["files_sha256"] = {p.name: delivery.digest(p) for p in out.iterdir() if p.is_file()}
        (out / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
