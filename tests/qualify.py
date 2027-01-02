"""Local end-to-end qualification. Use a freshly built release on one Linux host."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
import numpy as np

BASE = Path(__file__).resolve().parents[1]


def run(*args, reject=None):
    cmd = [sys.executable, "-B", *map(str, args)]
    if reject is None:
        subprocess.run(cmd, cwd=BASE, check=True, timeout=180)
    else:
        outcome = subprocess.run(cmd, cwd=BASE, capture_output=True, text=True, timeout=60)
        if not outcome.returncode or reject not in outcome.stderr:
            raise RuntimeError(f"Expected rejection: {reject}\n{outcome.stderr}")


def read(path):
    return json.loads(path.read_bytes())


def exercise(root, mode, ranks, expected):
    case = root / mode
    run("examples/make_fixture.py", case, "--mode", mode, "--ranks", ranks,
        *(["--expected"] if expected else []))
    stage, recon = case / "acquisition/ab6", case / "recon"
    data = case / "acquisition/readout"
    run("acquisition.py", stage, "--check")
    if mode == "conventional":
        # This must succeed even when the original activity image is unavailable.
        run("acquisition.py", stage)
        truth = case / "acquisition/truth.npy"
        hidden = case / "held-out.npy"
        truth.rename(hidden)
        try:
            run("reqon.py", recon, "--input", case, "--check", reject="differs from the execution plan")
            run("reqon.py", recon, "--input", data, "--trace")
        finally:
            hidden.rename(truth)
    else:
        run("acquisition.py", stage, "--then", recon, "--trace")
    run("acquisition.py", stage, "--check", reject="fresh stage")
    run("reqon.py", recon, "--check", reject="fresh stage")
    run("examples/check_fixture.py", case)
    status = read(stage / "batch-status.json")
    if status["stage"] != "complete" or status.get("engineVersion") != "0.12":
        raise ValueError("Engine receipt missing")
    if mode == "ultrafast":
        first, second = status["reuse"]
        if first["geometryLoads"] != ranks or second["geometryLoads"] != 0:
            raise ValueError("Resident geometry was reloaded or never loaded")
    if mode == "onfly":
        for phase in ("acquire", "recon-01"):
            audit = read(stage / (phase + "-io.json"))
            if len(audit) != ranks or any(r["storedCoefficientOpens"] for r in audit):
                raise ValueError("Invalid on-the-fly I/O audit")
    return read(recon / "summary.json")


def qualify(root, ranks, expected):
    reference = None
    for mode in ("conventional", "ultrafast", "onfly"):
        summary = exercise(root, mode, ranks, expected)
        if reference is None:
            reference = summary
            continue
        if not expected and summary["measuredSha"] != reference["measuredSha"]:
            raise ValueError("Seeded measurements differ across modes")
        worst = 0.
        for step in range(1, 25):
            path = f"recon/update-{step:02d}.npy"
            x, y = (np.load(root / tag / path, allow_pickle=False) for tag in ("conventional", mode))
            np.testing.assert_allclose(x, y, rtol=2e-11, atol=2e-12, equal_nan=False)
            worst = max(worst, np.max(np.abs(x - y)))
        print(f"PASS {mode} vs conventional | 24 updates | max absolute difference {worst:.6g}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranks", type=int, default=2, choices=range(1, 9))
    parser.add_argument("--expected", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        qualify(Path(tmp), args.ranks, args.expected)
