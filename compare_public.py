#!/usr/bin/env python3
"""Compare decoded TIFF payloads and orientation on the public seed demo."""

import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
from PIL import Image


ROOT = Path(__file__).resolve().parent
ARMS = ("baseline", "baseline-ct-guided", "patched", "disabled", "guided", "ct-guided")
SEED_XYZ = np.array((1408, 1408, 1024))
LO_XYZ, HI_XYZ = np.array((1280, 1280, 896)), np.array((1536, 1536, 1152))
TARGETS = {"control": np.array((64.0, 0.0, 110.0)), "ct": np.asarray(
    json.loads((ROOT / "ct-normal.json").read_text())["encoded_direction_xyz"], dtype=float) - 128}
TARGETS = {name: vector / np.linalg.norm(vector) for name, vector in TARGETS.items()}


def load(arm):
    root = ROOT / "outputs" / arm
    generation_path, = list(root.rglob("generations.tif"))
    arrays = []
    for name in ("x", "y", "z", "generations"):
        with Image.open(generation_path.with_name(f"{name}.tif")) as image:
            arrays.append(np.array(image))
    return np.stack(arrays[:3], axis=-1), arrays[-1]


def geometry(xyz, generation):
    valid = (generation > 0) & np.isfinite(xyz).all(axis=-1) & (xyz >= 0).all(axis=-1)
    seed_cell, = np.argwhere(valid & (generation == 1) & (xyz == SEED_XYZ).all(axis=-1))
    local = {tuple(cell - seed_cell): xyz[tuple(cell)] for cell in np.argwhere(valid)}
    normals = []
    for flip in (False, True):
        points = xyz[::-1, ::-1] if flip else xyz
        present = valid[::-1, ::-1] if flip else valid
        triangles = present[:-1, :-1] & present[:-1, 1:] & present[1:, :-1]
        origin = points[:-1, :-1][triangles]
        horizontal = points[:-1, 1:][triangles] - origin
        vertical = points[1:, :-1][triangles] - origin
        normal = np.cross(horizontal, vertical)
        length = np.linalg.norm(normal, axis=1)
        nondegenerate = length > 0
        normals.append(normal[nondegenerate] / length[nondegenerate, None])
    normals = np.concatenate(normals)
    alignments = {}
    for name, target in TARGETS.items():
        cosine = np.clip(np.abs(normals @ target), 0.0, 1.0)
        alignments[name] = {"median_abs_cos": float(np.median(cosine)),
                            "median_angle_deg": float(np.median(np.degrees(np.arccos(cosine))))}
    values = xyz[valid]
    margin = float(min(np.min(values - LO_XYZ), np.min(HI_XYZ - values)))
    if margin < 16:
        raise ValueError(f"Candidate approaches the downloaded chunk boundary: {margin:.3f} voxels")
    return local, {"valid_vertices": int(valid.sum()), "valid_triangles": len(normals),
                   "max_generation": int(generation[valid].max()),
                   "xyz_min": values.min(axis=0).tolist(), "xyz_max": values.max(axis=0).tolist(),
                   "min_margin_to_downloaded_box_vx": margin,
                   "alignment_to_reference_normal": alignments,
                   "decoded_xyz_sha256": hashlib.sha256(xyz.tobytes()).hexdigest(),
                   "decoded_generations_sha256": hashlib.sha256(generation.tobytes()).hexdigest()}


def terminal_report(summary):
    stock, patch = "baseline-ct-guided", "ct-guided"
    native = {}
    for arm in (stock, patch):
        log = (ROOT / "logs" / f"{arm}.log").read_text()
        voxel_size = re.search(r"^voxelsize: (\d+\.\d+)$", log, re.MULTILINE)[1]
        seed = re.search(r"^seed val \[(\d+, \d+, \d+)\] (\d+)$", log, re.MULTILINE)
        area = re.search(r"^generated surface [\d.]+ vx\^2 \(([\d.]+) cm\^2\)$", log, re.MULTILINE)[1]
        native[arm] = (voxel_size, seed[1], seed[2], float(area))
    assert native[stock][:3] == native[patch][:3]
    voxel_size, seed_xyz, seed_value = native[stock][:3]
    field_weight = json.loads((ROOT / "ct-guided.json").read_text())["direction_fields"][0]["weight"]
    print(f"PHercParis4 public CT   {voxel_size} µm/voxel")
    print(f"Level-0 seed XYZ ({seed_xyz})   CT intensity {seed_value}")
    print(f"Same CT-derived normal field in both binaries   Weight {field_weight:.1f}")
    print()
    print(f"{'Native run':<23}{'Vertices':>9}{'Triangles':>11}{'Median angle':>15}{'Area cm²':>11}")
    for label, arm in (("Upstream + CT field", stock), ("Patched + CT field", patch)):
        item = summary["arms"][arm]
        angle = f"{item['alignment_to_reference_normal']['ct']['median_angle_deg']:.2f}°"
        print(f"{label:<23}{item['valid_vertices']:>9}{item['valid_triangles']:>11}{angle:>15}{native[arm][3]:>11.4f}")
    print()
    equal = summary["decoded_payload_equals_baseline"]
    generations = summary["arms"][stock]["decoded_generations_sha256"] == summary["arms"][patch]["decoded_generations_sha256"]
    print(f"Upstream field on/off     XYZ {'identical' if equal[stock] else 'different'}, generations {'identical' if equal[stock] else 'different'}")
    print(f"Upstream vs patched       XYZ {'identical' if equal[patch] else 'different'}, generations {'identical' if generations else 'different'}")


def main():
    payloads = {arm: load(arm) for arm in ARMS}
    local = {}
    metrics = {}
    for arm, (xyz, generation) in payloads.items():
        local[arm], metrics[arm] = geometry(xyz, generation)
    payload_matches = {
        arm: all(np.array_equal(a, b) for a, b in zip(payloads[arm], payloads["baseline"]))
        for arm in ARMS[1:]
    }
    shifts = {}
    for arm in ("guided", "ct-guided"):
        common = sorted(local["baseline"].keys() & local[arm].keys())
        shift = np.linalg.norm(np.array([local[arm][k] - local["baseline"][k] for k in common]), axis=1)
        shifts[arm] = {"common_seed_relative_uv_vertices": len(common),
                       "median_displacement_vx": float(np.median(shift)),
                       "max_displacement_vx": float(np.max(shift))}
    summary = {"arms": metrics, "decoded_payload_equals_baseline": payload_matches,
               "displacement_from_baseline": shifts}
    if sys.argv[1:] == ["--terminal"]:
        terminal_report(summary)
    elif not sys.argv[1:]:
        print(json.dumps(summary, indent=2))
    else:
        raise SystemExit(f"Usage: {sys.argv[0]} [--terminal]")
    if not all(payload_matches[arm] for arm in ("baseline-ct-guided", "patched", "disabled")):
        raise SystemExit("Disabled direction guidance changed the decoded output")
    for arm, reference in (("guided", "control"), ("ct-guided", "ct")):
        cosine = metrics[arm]["alignment_to_reference_normal"][reference]["median_abs_cos"]
        stock_cosine = metrics["baseline"]["alignment_to_reference_normal"][reference]["median_abs_cos"]
        if payload_matches[arm] or cosine <= stock_cosine:
            raise SystemExit(f"Positive direction guidance did not increase alignment in {arm}")


if __name__ == "__main__":
    main()
