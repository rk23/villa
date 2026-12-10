"""Measure all four matched native grows from decoded surface coordinates."""

import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
from PIL import Image

root = Path(sys.argv[1] if len(sys.argv) == 2 else ".").resolve()
inputs = json.loads((root / "inputs.json").read_text())
seed = np.asarray(inputs["seed_xyz"])
normal = np.asarray(inputs["encoded_direction_xyz"], dtype=float) - 128
normal /= np.linalg.norm(normal)
chunk_keys = np.array(inputs["ct_available_chunk_keys_zyx"])[:, ::-1]
lo = 128 * chunk_keys.min(axis=0)
hi = 128 * (chunk_keys.max(axis=0) + 1)
assert len(chunk_keys) == np.prod((hi - lo) // 128)
arms = {}
surfaces = {}
cells = {}

for arm in ("stock-no-grid", "stock-grid", "pr-grid", "pr-grid-direction"):
    (path,) = (root / "outputs" / arm).rglob("generations.tif")
    with Image.open(path) as im:
        generations = np.array(im)
    xyz = []
    for axis in "xyz":
        with Image.open(path.with_name(axis + ".tif")) as im:
            xyz.append(np.array(im))
    xyz = np.stack(xyz, axis=-1)
    valid = (generations > 0) & np.isfinite(xyz).all(-1) & (xyz >= 0).all(-1)
    (seed_cell,) = np.argwhere(valid & (generations == 1) & (xyz == seed).all(-1))
    normals = []
    for v, p in ((valid, xyz), (valid[::-1, ::-1], xyz[::-1, ::-1])):
        faces = v[:-1, :-1] & v[:-1, 1:] & v[1:, :-1]
        base = p[:-1, :-1][faces].astype(float)
        n = np.cross(p[1:, :-1][faces] - base, p[:-1, 1:][faces] - base)
        norm = np.linalg.norm(n, axis=-1)
        normals.extend(n[norm > 0] / norm[norm > 0, None])
    angles = np.rad2deg(np.arccos(np.clip(np.abs(np.array(normals) @ normal), 0, 1)))
    points = xyz[valid]
    margin = np.minimum((points - lo).min(), (hi - 1 - points).min())
    if margin < 4:
        raise ValueError(f"{arm}: outside the staged CT margin ({margin} voxels)")
    log = (root / "logs" / (arm + ".log")).read_text()
    assert ("Loaded normal grid level 0" in log) == (arm != "stock-no-grid"), arm
    if arm == "pr-grid-direction":
        assert "GrowPatch direction fields: 1" in log
    if any(
        x in log for x in ("normal grid reads failed", "failed:", "NaN", "Failed to")
    ):
        raise ValueError(log[-2000:])
    cells[arm] = {tuple(uv - seed_cell): xyz[tuple(uv)] for uv in np.argwhere(valid)}
    surfaces[arm] = xyz, generations
    arms[arm] = {
        "valid_vertices": int(valid.sum()),
        "valid_triangles": len(normals),
        "max_generation": int(generations.max()),
        "median_unsigned_normal_angle_deg": float(np.median(angles)),
        "min_margin_to_staged_ct_vx": float(margin),
        "xyz_min": points.min(axis=0).tolist(),
        "xyz_max": points.max(axis=0).tolist(),
        "decoded_xyz_sha256": hashlib.sha256(xyz.tobytes()).hexdigest(),
        "decoded_generations_sha256": hashlib.sha256(generations.tobytes()).hexdigest(),
        "area_vx2": float(re.search(r"generated surface ([\d.]+) vx\^2", log)[1]),
    }


def compare(ref, test):
    common = sorted(cells[ref].keys() & cells[test].keys())
    displacements = np.linalg.norm(
        np.array([cells[ref][c] - cells[test][c] for c in common]), axis=1
    )
    lhs, rhs = surfaces[ref], surfaces[test]
    return {
        "reference": ref,
        "test": test,
        "xyz_identical": bool(np.array_equal(lhs[0], rhs[0])),
        "generations_identical": bool(np.array_equal(lhs[1], rhs[1])),
        "common_seed_relative_uv_vertices": len(common),
        "median_displacement_vx": float(np.median(displacements)),
        "max_displacement_vx": float(np.max(displacements)),
    }


result = {
    "arms": arms,
    "grid_activity": compare("stock-no-grid", "stock-grid"),
    "no_direction_control": compare("stock-grid", "pr-grid"),
    "additional_direction": compare("stock-grid", "pr-grid-direction"),
}
print(json.dumps(result, indent=2, allow_nan=False))
