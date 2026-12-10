"""Run a matched single-threaded native arm from the staged data directory."""

import argparse
import json
import os
import subprocess
from pathlib import Path

arm_names = ("stock-no-grid", "stock-grid", "pr-grid", "pr-grid-direction")
p = argparse.ArgumentParser()
p.add_argument("binary", type=Path)
p.add_argument("arm", choices=arm_names)
p.add_argument("--root", type=Path, default=Path.cwd())
args = p.parse_args()
binary = args.binary.resolve()
root = args.root.resolve()
out = root / "outputs" / args.arm
if out.exists():
    raise SystemExit(f"Output exists: {out}")
out.parent.mkdir(exist_ok=True)
(root / "logs").mkdir(exist_ok=True)
cfg = Path("configs", args.arm + ".json")
seed = json.loads((root / cfg).read_text())["seed_anchor_xyz"]
env = dict(
    os.environ,
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    VC_NORMAL_GRID_RANGE_READS="1",
    VC_NORMAL_GRID_RANGE_AHEAD="1",
    VC_NORMAL_GRID_RANGE_THREADS="4",
    VC_NORMAL_GRID_RANGE_STATS="1",
)
command = [
    str(binary),
    "-v",
    "ct.zarr",
    "-t",
    str(out.relative_to(root)),
    "-p",
    str(cfg),
    "--seed",
    *map(str, seed),
    "--rng-seed",
    "2653",
    "--segment-name",
    args.arm,
]
with (root / "logs" / (args.arm + ".log")).open("w") as log:
    subprocess.run(
        command, cwd=root, env=env, stdout=log, stderr=subprocess.STDOUT, check=True
    )
