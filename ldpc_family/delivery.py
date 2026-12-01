"""Read the frozen delivery baseline and build explicit simulation commands."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "baseline/config.json").read_text(encoding="utf-8"))
MODEL = ROOT / CONFIG["delivery_root"] / "01_Cmodel"
EXE = ROOT / CONFIG["executable"]
ITERATIONS = CONFIG["iterations"]
PRIMARY_QUANT = CONFIG["primary_quant"]
REVIEW_QUANT = CONFIG["review_quant"]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def entries():
    return json.loads((ROOT / CONFIG["matrix_index"]).read_text(encoding="utf-8"))


def baseline(mode):
    entry = next(item for item in entries() if item["mode"] == mode)
    path = ROOT / entry["matrix"]
    if digest(path) != entry["sha256"]:
        raise ValueError(f"Frozen baseline matrix changed: mode {mode}")
    return entry, path


def read_matrix(path, z, rows=None):
    values = [[int(v) for v in line.split()] for line in
              Path(path).read_text(encoding="utf-8-sig").splitlines() if line.strip()]
    # Candidate pools can contain AFF3CT QC files or headerless shift matrices.
    if values and len(values[0]) == 3:
        columns, count, lift = values[0]
        if columns != 32 or lift != z or len(values) != count + 2 or values[-1] != [1] * 32:
            raise ValueError(f"Invalid QC header or transmission flags: {path}")
        values = values[1:-1]
    if not values or (rows is not None and len(values) != rows) or any(len(row) != 32 for row in values):
        raise ValueError(f"Invalid matrix dimensions: {path}")
    if any(v < -1 or v >= z for row in values for v in row):
        raise ValueError(f"Invalid shift value: {path}")
    return values


def command(mode, matrix, quant, snrs, frames, seed, *, kernel=None,
            min_frames=None, target_fe=0, verify=False, noiseless=False):
    spec, _ = baseline(mode)
    if quant not in CONFIG["quantizations"]:
        raise ValueError(f"Unsupported fixed-point quantization: {quant}")
    if digest(EXE) != CONFIG["executable_sha256"]:
        raise ValueError("Delivery executable changed; review baseline/config.json before running")
    matrix = Path(matrix).resolve()
    read_matrix(matrix, spec["z"], spec["rows"])
    first_line = next(line for line in matrix.read_text(encoding="utf-8-sig").splitlines() if line.strip())
    if len(first_line.split()) != 32:
        raise ValueError("Simulation requires a headerless shift matrix; QC files are generation artifacts")
    if not snrs or any(not math.isfinite(float(s)) or not -20 <= float(s) <= 30 for s in snrs):
        raise ValueError("Eb/N0 must be finite and between -20 and 30 dB")
    minimum = frames if min_frames is None else min_frames
    if not 1 <= minimum <= frames <= 100000000 or not 0 <= seed < (1 << 64) or target_fe < 0:
        raise ValueError("Invalid simulation budget or uint64 seed")
    if verify and (frames > 10 or target_fe or minimum != frames or len(snrs) != 1):
        raise ValueError("Verification requires one point, 1..10 fixed frames and no error-count stop")
    return [str(EXE), "--matrix", os.path.relpath(matrix, MODEL),
            "--k", str(spec["k"]), "--n", str(spec["n"]), "--z", str(spec["z"]),
            "--rate", str(spec["n"] // spec["k"]), "--quant", quant,
            "--kernel", kernel or CONFIG["kernel"], "--iterations", str(ITERATIONS),
            "--alpha-switch", str(CONFIG["alpha"][2]), "--early", str(CONFIG["early"]),
            "--min-iterations", "1", "--frames", str(frames), "--min-frames", str(minimum),
            "--target-fe", str(target_fe), "--seed", str(seed), "--warmup", "0",
            "--snrs", ",".join(str(s) for s in snrs), "--all-zero", "0",
            "--verify", str(int(verify)), "--noiseless", str(int(noiseless))]


def completed_events(text):
    return [event for line in text.splitlines() if line.startswith("{")
            for event in [json.loads(line)] if event["event"] == "point_done"]


def validate_point(point, mode, snr, frames=None, *, kernel="sse2"):
    spec, _ = baseline(mode)
    if (point["k"] != spec["k"] or point["code_bits"] != spec["n"]
            or abs(float(point["ebn0_db"]) - float(snr)) > 1e-8
            or point["information_bits"] != point["frames"] * spec["k"]
            or point["iterations_total"] != point["frames"] * ITERATIONS
            or (frames is not None and point["frames"] != frames)):
        raise ValueError("Incomplete simulation or incompatible statistics")
    if kernel == "sse2" and point["decoder_backend"] != "sse2-qc-nms":
        raise ValueError("The requested SSE2 backend did not run")
