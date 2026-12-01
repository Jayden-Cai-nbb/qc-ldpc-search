"""Execution-layer helpers for AFF3CT and Cmodel workflows."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from .io_utils import write_matrix
from .mode_settings import MODES, default_snr_window, parse_modes
from .models import ModeSpec


def load_selected_entries(root: Path) -> Dict[str, Dict[str, object]]:
    manifest_path = root / "manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        return dict(manifest.get("selected", {}))

    archive_index = root / "final11_archive_index.csv"
    if archive_index.exists():
        repo_root = root.resolve().parents[1]
        selected: Dict[str, Dict[str, object]] = {}
        with archive_index.open("r", encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                mode_id = int(row["mode"])
                mode = MODES[mode_id]
                qc_path = Path(row["archived_qc_path"])
                if not qc_path.is_absolute():
                    qc_path = repo_root / qc_path
                source_qc = Path(row["source_qc_path"])
                if not source_qc.is_absolute():
                    source_qc = repo_root / source_qc
                selected[str(mode_id)] = {
                    "candidate_id": row["candidate_id"],
                    "family": mode.family,
                    "k": mode.k,
                    "n": mode.n,
                    "z": mode.z,
                    "qc_path": qc_path.as_posix(),
                    "source_qc_path": source_qc.as_posix(),
                    "selection_source": "final11_archive_index",
                }
        return selected

    raise FileNotFoundError(f"missing manifest/archive index under: {root}")


def discover_tools(root: Path) -> Dict[str, str]:
    return {
        "aff3ct": str(root / "external_tools" / "aff3ct" / "build" / "bin" / "aff3ct-4.2.1.exe"),
        "classic_peg": str(root / "external_tools" / "classic-PEG-"),
        "density_evolution": str(root / "external_tools" / "Density-Evolution-AWGN"),
        "sa_lifting": str(root / "external_tools" / "Simulated-annealing-lifting-QC-LDPC"),
        "emd": str(root / "external_tools" / "EMD-Spectrum-LDPC"),
    }


def aff3ct_cmd(
    aff3ct: Path,
    mode: ModeSpec,
    qc_path: Path,
    snr_min: float,
    snr_max: float,
    snr_step: float,
    max_fe: int,
    max_frames: int,
    seed: int,
    threads: int,
) -> List[str]:
    return [
        str(aff3ct),
        "-C",
        "LDPC",
        "--sim-type",
        "BFER",
        "--sim-coded",
        "--sim-noise-type",
        "EBN0",
        "-R",
        f"{snr_min:.4f}:{snr_step:.4f}:{snr_max:.4f}",
        "-K",
        str(mode.k),
        "-N",
        str(mode.n),
        "--src-type",
        "AZCW",
        "--enc-type",
        "LDPC_H",
        "--enc-g-method",
        "LU_DEC",
        "--dec-h-path",
        str(qc_path),
        "--dec-type",
        "BP_HORIZONTAL_LAYERED",
        "--dec-implem",
        "SPA",
        "--dec-ite",
        "30",
        "--dec-no-synd",
        "--chn-type",
        "AWGN",
        "--mdm-type",
        "BPSK",
        "--src-implem",
        "FAST",
        "--mnt-max-fe",
        str(max_fe),
        "--sim-max-fra",
        str(max_frames),
        "--sim-seed",
        str(seed),
        "--sim-threads",
        str(threads),
        "--sim-inter-fra",
        "1",
        "--no-colors",
    ]


def parse_aff3ct_output(text: str, mode: ModeSpec, qc_path: Path) -> List[Dict[str, object]]:
    by_snr: Dict[float, Dict[str, object]] = {}
    for line in text.splitlines():
        if "|" not in line or "||" not in line:
            continue
        nums = [float(x) for x in re.findall(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?", line, flags=re.IGNORECASE)]
        if len(nums) < 7:
            continue
        try:
            ebn0 = nums[1]
            frames = int(nums[2])
            bit_err = int(nums[3])
            frame_err = int(nums[4])
            ber = nums[5]
            fer = nums[6]
        except ValueError:
            continue
        by_snr[round(ebn0, 6)] = {
            "mode": mode.mode,
            "family": mode.family,
            "k": mode.k,
            "n": mode.n,
            "z": mode.z,
            "qc_path": qc_path.as_posix(),
            "ebn0_db": ebn0,
            "frames": frames,
            "bit_err": bit_err,
            "frame_err": frame_err,
            "ber": ber,
            "fer": fer,
            "raw": line,
        }
    return [by_snr[k] for k in sorted(by_snr)]


def run_aff3ct(args: argparse.Namespace) -> None:
    root = Path(args.out_root)
    selected_map = load_selected_entries(root)
    aff3ct = Path(args.aff3ct)
    if not aff3ct.exists():
        raise FileNotFoundError(f"AFF3CT executable not found: {aff3ct}")
    modes = parse_modes(args.modes)
    out_dir = root / "aff3ct"
    out_dir.mkdir(parents=True, exist_ok=True)
    all_rows: List[Dict[str, object]] = []
    for mode_id in modes:
        mode = MODES[mode_id]
        selected = selected_map.get(str(mode_id))
        if not selected:
            print(f"[AFF3CT] skip mode={mode_id}: no selected candidate", flush=True)
            continue
        qc_path = Path(selected["qc_path"])
        snr_min, snr_max = default_snr_window(mode, args.snr_margin)
        if args.snr_min is not None:
            snr_min = args.snr_min
        if args.snr_max is not None:
            snr_max = args.snr_max
        cmd = aff3ct_cmd(
            aff3ct,
            mode,
            qc_path,
            snr_min,
            snr_max,
            args.snr_step,
            args.max_fe,
            args.max_frames,
            args.seed + mode.mode,
            args.threads,
        )
        log_path = out_dir / f"{mode.stem}_aff3ct.log"
        print(f"[AFF3CT] mode={mode.mode} snr={snr_min:.2f}:{args.snr_step:.2f}:{snr_max:.2f}", flush=True)
        proc = subprocess.run(
            cmd,
            cwd=str(Path.cwd()),
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=args.timeout,
        )
        log_path.write_text(proc.stdout, encoding="utf-8", errors="replace")
        rows = parse_aff3ct_output(proc.stdout, mode, qc_path)
        all_rows.extend(rows)
        if proc.returncode != 0:
            print(f"[AFF3CT] warning mode={mode.mode} returncode={proc.returncode}; see {log_path}", flush=True)
    if all_rows:
        fields = list(all_rows[0].keys())
        summary_path = out_dir / "aff3ct_results_summary.csv"
        try:
            fobj = summary_path.open("w", encoding="utf-8", newline="")
        except PermissionError:
            summary_path = out_dir / f"aff3ct_results_summary_{time.strftime('%Y%m%d_%H%M%S')}.csv"
            fobj = summary_path.open("w", encoding="utf-8", newline="")
            print(f"[AFF3CT] summary locked, writing fallback: {summary_path}", flush=True)
        with fobj as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(all_rows)
    print(f"[OK] aff3ct logs/results: {out_dir}", flush=True)


def load_candidate_rows(root: Path, mode: ModeSpec) -> List[Dict[str, str]]:
    path = root / mode.family / f"mode{mode.mode}_{mode.stem}" / "candidate_summary.csv"
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    rows = [r for r in rows if r.get("lift_success") == "True" and r.get("qc_path")]
    rows.sort(
        key=lambda r: (
            float(r.get("lift_emd_score") if r.get("lift_emd_score") not in {"", None, "-1", "-1.0"} else 1e18),
            float(r.get("lift_six_ace_risk") or 1e9),
            float(r.get("lift_six_cycles") or 1e9),
            float(r.get("de_fitness") or 1e9),
        )
    )
    return rows


def aff3ct_rows_score(rows: Sequence[Dict[str, object]]) -> float:
    if not rows:
        return 1e9
    score = 0.0
    for row in rows:
        frames = max(1, int(row["frames"]))
        n = max(1, int(row["n"]))
        bit_err = int(row["bit_err"])
        frame_err = int(row["frame_err"])
        ber = max(float(row["ber"]), 0.5 / float(frames * n))
        fer = max(float(row["fer"]), 0.5 / float(frames))
        score += math.log10(ber) + 0.25 * math.log10(fer)
        score += 0.002 * frame_err + 0.0001 * bit_err
    return score / len(rows)


def run_aff3ct_screen(args: argparse.Namespace) -> None:
    root = Path(args.out_root)
    manifest_path = root / "manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"missing manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    aff3ct = Path(args.aff3ct)
    if not aff3ct.exists():
        raise FileNotFoundError(f"AFF3CT executable not found: {aff3ct}")
    modes = parse_modes(args.modes)
    out_dir = root / "aff3ct_screen"
    out_dir.mkdir(parents=True, exist_ok=True)
    summary: List[Dict[str, object]] = []
    selected = manifest.setdefault("selected", {})
    jobs = max(1, int(args.jobs))
    for mode_id in modes:
        mode = MODES[mode_id]
        candidates = load_candidate_rows(root, mode)[: args.screen_top]
        if not candidates:
            print(f"[SCREEN] mode={mode_id}: no lifted candidates", flush=True)
            continue
        snr_min, snr_max = default_snr_window(mode, args.snr_margin)
        if args.snr_min is not None:
            snr_min = args.snr_min
        if args.snr_max is not None:
            snr_max = args.snr_max
        best_item: Optional[Dict[str, object]] = None
        print(
            f"[SCREEN] mode={mode.mode} candidates={len(candidates)} jobs={jobs} snr={snr_min:.2f}:{args.snr_step:.2f}:{snr_max:.2f}",
            flush=True,
        )

        def evaluate_candidate(cand: Dict[str, str]) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
            cid = cand["candidate_id"]
            qc_path = Path(cand["qc_path"])
            cmd = aff3ct_cmd(
                aff3ct,
                mode,
                qc_path,
                snr_min,
                snr_max,
                args.snr_step,
                args.max_fe,
                args.max_frames,
                args.seed + mode.mode * 100 + int(cid[-3:]),
                args.threads,
            )
            log_path = out_dir / f"{mode.stem}_{cid}.log"
            timed_out = False
            try:
                proc = subprocess.run(
                    cmd,
                    cwd=str(Path.cwd()),
                    text=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    timeout=args.timeout,
                )
                stdout = proc.stdout
                returncode = proc.returncode
            except subprocess.TimeoutExpired as exc:
                timed_out = True
                stdout_raw = exc.stdout or ""
                stdout = stdout_raw.decode("utf-8", errors="replace") if isinstance(stdout_raw, bytes) else str(stdout_raw)
                stdout += f"\n# AFF3CT screening timed out after {args.timeout} seconds.\n"
                returncode = -999
            except Exception as exc:
                stdout = f"# AFF3CT screening failed for mode={mode.mode} candidate={cid}: {exc}\n"
                returncode = -998
            log_path.write_text(stdout, encoding="utf-8", errors="replace")
            rows = parse_aff3ct_output(stdout, mode, qc_path)
            score = aff3ct_rows_score(rows) + 0.015 * float(cand.get("lift_six_ace_risk") or 0.0)
            if returncode != 0 or timed_out:
                score += 1e6
            item = {
                "mode": mode.mode,
                "family": mode.family,
                "candidate_id": cid,
                "qc_path": qc_path.as_posix(),
                "returncode": returncode,
                "timed_out": timed_out,
                "score": score,
                "points": len(rows),
                "lift_six_cycles": cand.get("lift_six_cycles", ""),
                "lift_six_ace_risk": cand.get("lift_six_ace_risk", ""),
                "lift_emd_score": cand.get("lift_emd_score", ""),
                "de_fitness": cand.get("de_fitness", ""),
            }
            row_entries: List[Dict[str, object]] = []
            if rows:
                for row in rows:
                    row_entry = dict(row)
                    row_entry["candidate_id"] = cid
                    row_entry["screen_score"] = score
                    row_entry["timed_out"] = timed_out
                    row_entries.append(row_entry)
            return item, row_entries

        if jobs == 1:
            evaluated = [evaluate_candidate(cand) for cand in candidates]
        else:
            evaluated = []
            with ThreadPoolExecutor(max_workers=min(jobs, len(candidates))) as executor:
                futures = [executor.submit(evaluate_candidate, cand) for cand in candidates]
                for future in as_completed(futures):
                    evaluated.append(future.result())

        for item, row_entries in evaluated:
            summary.append(item)
            summary.extend(row_entries)
            if item["returncode"] == 0 and item["points"] and (best_item is None or float(item["score"]) < float(best_item["score"])):
                best_item = item
            print(
                f"[SCREEN] mode={mode.mode} cand={item['candidate_id']} "
                f"score={float(item['score']):.4f} points={item['points']} rc={item['returncode']}",
                flush=True,
            )
        if best_item is not None:
            cid = str(best_item["candidate_id"])
            src = Path(str(best_item["qc_path"]))
            dst = root / "best" / mode.family / f"{mode.stem}_best.qc"
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
            selected[str(mode.mode)] = {
                "candidate_id": cid,
                "family": mode.family,
                "k": mode.k,
                "n": mode.n,
                "z": mode.z,
                "qc_path": dst.as_posix(),
                "source_qc_path": src.as_posix(),
                "aff3ct_screen_score": best_item["score"],
                "lift_six_cycles": best_item["lift_six_cycles"],
                "lift_six_ace_risk": best_item["lift_six_ace_risk"],
                "lift_emd_score": best_item.get("lift_emd_score", ""),
            }
            print(f"[SCREEN] mode={mode.mode} selected={cid} score={float(best_item['score']):.4f}", flush=True)
    if summary:
        fields = sorted({k for row in summary for k in row.keys()})
        with (out_dir / "aff3ct_screen_summary.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(summary)
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[OK] AFF3CT screening complete: {out_dir}", flush=True)


def run_export_cmodel_registry(_: argparse.Namespace) -> None:
    path = Path("Cmodel/tools/cmodel_mode_registry.py")
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Auto-generated lightweight registry for 32-column family modes 0..10.",
        "MODE_TABLE = {",
    ]
    for mode in MODES.values():
        lines.append(
            f"    {mode.mode}: {{'L': {mode.k}, 'N': {mode.n}, 'Z': {mode.z}, 'MB': {mode.mb}, 'NB': {mode.nb}, 'family': '{mode.family}'}},"
        )
    lines.append("}")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
    print(f"[OK] wrote {path}", flush=True)


def parse_cmodel_matrix_names(cpp_path: Path) -> Dict[int, str]:
    text = cpp_path.read_text(encoding="utf-8", errors="replace")
    out: Dict[int, str] = {}
    pat = re.compile(r"\{\s*(\d+)\s*,\s*\d+\s*,\s*\d+\s*,\s*\d+\s*,\s*\d+\s*,\s*\d+\s*,\s*\"([^\"]+)\"\s*\}")
    for mode_s, name in pat.findall(text):
        mode = int(mode_s)
        if 0 <= mode <= 10:
            out[mode] = name
    return out


def read_aff3ct_qc(path: Path) -> Tuple[int, int, int, List[List[int]]]:
    lines = [ln.strip() for ln in path.read_text(encoding="ascii", errors="ignore").splitlines() if ln.strip()]
    if not lines:
        raise ValueError(f"empty QC file: {path}")
    nb, mb, z = [int(x) for x in lines[0].split()[:3]]
    rows: List[List[int]] = []
    for line in lines[1:]:
        vals = [int(x) for x in line.split()]
        if len(vals) == nb:
            rows.append(vals)
            if len(rows) == mb:
                break
    if len(rows) != mb:
        raise ValueError(f"QC row count mismatch in {path}: got {len(rows)}, need {mb}")
    return nb, mb, z, rows


def run_export_cmodel_matrices(args: argparse.Namespace) -> None:
    root = Path(args.out_root)
    selected_map = load_selected_entries(root)
    names = parse_cmodel_matrix_names(Path("Cmodel/src/ldpc_cmodel.cpp"))
    matrix_dir = Path(args.matrix_dir)
    matrix_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for mode_s, selected in sorted(selected_map.items(), key=lambda item: int(item[0])):
        mode = int(mode_s)
        if mode not in names:
            continue
        src = Path(selected["qc_path"])
        dst = matrix_dir / names[mode]
        dst.parent.mkdir(parents=True, exist_ok=True)
        _nb, _mb, _z, rows_qc = read_aff3ct_qc(src)
        write_matrix(dst, rows_qc)
        rows.append(
            {
                "mode": mode,
                "family": selected["family"],
                "k": selected["k"],
                "n": selected["n"],
                "z": selected["z"],
                "candidate_id": selected.get("candidate_id", ""),
                "selection_source": selected.get("selection_source", "manifest"),
                "source": src.as_posix(),
                "cmodel_matrix": dst.as_posix(),
            }
        )
    if rows:
        fields = list(rows[0].keys())
        with (root / "cmodel_matrix_mapping.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    print(f"[OK] exported {len(rows)} Cmodel matrix files to {matrix_dir}", flush=True)


def run_cmodel_wide(args: argparse.Namespace) -> None:
    root = Path(args.out_root)
    script = Path("Cmodel/tools/run_cmodel_scan_mmodel_style.py")
    if not script.exists():
        raise FileNotFoundError(script)
    groups = [
        ("r18_two_a0p875_s20_a1p0", "0,1,2", ["--nms_alpha", "0.875", "--nms_iter_switch", "20", "--nms_alpha2", "1.0"]),
        ("r14_single_a0p875", "3,4,5,6", ["--nms_alpha", "0.875", "--nms_iter_switch", "0"]),
        ("r12_single_a0p875", "7,8,9,10", ["--nms_alpha", "0.875", "--nms_iter_switch", "0"]),
    ]
    output_files: List[Path] = []
    for name, modes, alpha_args in groups:
        out_csv = root / "cmodel" / f"{name}.csv"
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        cmd = [
            sys.executable,
            str(script),
            "--proj_root",
            ".",
            "--matrix_dir",
            args.matrix_dir,
            "--modes",
            modes,
            "--ebn0_start",
            str(args.snr_start),
            "--ebn0_stop",
            str(args.snr_stop),
            "--ebn0_step",
            str(args.snr_step),
            "--target_frame_errors",
            str(args.target_frame_errors),
            "--max_frames",
            str(args.max_frames),
            "--min_frames",
            str(args.min_frames),
            "--max_iter",
            str(args.max_iter),
            "--nms_round",
            "floor",
            "--edge_src",
            "matrix",
            "--output_csv",
            str(out_csv),
        ] + alpha_args
        print(f"[CMODEL] {name}: modes={modes} snr={args.snr_start}:{args.snr_step}:{args.snr_stop}", flush=True)
        subprocess.run(cmd, cwd=str(Path.cwd()), check=True, timeout=args.timeout)
        output_files.append(out_csv)

    merged = root / "cmodel" / "cmodel_results_summary.csv"
    rows: List[Dict[str, str]] = []
    for path in output_files:
        with path.open("r", encoding="ascii", newline="") as f:
            for row in csv.DictReader(f):
                row["source_csv"] = path.name
                rows.append(row)
    if rows:
        fields = list(rows[0].keys())
        with merged.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    print(f"[OK] Cmodel merged summary: {merged}", flush=True)
