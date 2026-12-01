#!/usr/bin/env python3
"""Stage the eight raw public CT chunks used by the documented seed demo."""

import concurrent.futures
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
from urllib.error import HTTPError
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parent
URL = ("https://vesuvius-challenge-open-data.s3.amazonaws.com/PHercParis4/volumes/"
       "20260310173927-45.532um-11.0m-110keV-masked.zarr")
CT = ROOT / "paris4-public-subset.zarr"
FIELD = ROOT / "demo-normal.zarr"
CHUNKS = list(itertools.product(range(7, 9), range(10, 12), range(10, 12)))
PROVENANCE = ROOT / "source-metadata"


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n")


def download(key, path, limit, optional=False):
    try:
        with urlopen(f"{URL}/{key}", timeout=20) as response:
            if response.url != f"{URL}/{key}":
                raise ValueError(f"Unexpected public Zarr redirect for {key}")
            data = response.read(limit + 1)
    except HTTPError as error:
        if error.code == 404 and optional:
            return None
        raise
    if len(data) > limit:
        raise ValueError(f"Download exceeds {limit} bytes: {key}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return {"key": key, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}


def stage_ct():
    jobs = [(".zgroup", CT / ".zgroup", 65536, False),
            (".zattrs", CT / ".zattrs", 65536, False),
            ("metadata.json", PROVENANCE / "metadata.json", 65536, True),
            ("meta.json", PROVENANCE / "meta.json", 65536, True)]
    for level in range(6):
        for name in (".zarray", ".zattrs"):
            key = f"{level}/{name}"
            jobs.append((key, CT / key, 65536, name == ".zattrs"))
    for chunk in CHUNKS:
        key = "0/" + "/".join(map(str, chunk))
        jobs.append((key, CT / key, 128 ** 3, False))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        receipts = list(pool.map(lambda job: download(*job), jobs))
    level = json.loads((CT / "0/.zarray").read_text())
    assert level["shape"] == [4066, 2264, 2264]
    assert level["chunks"] == [128, 128, 128] and level["compressor"] is None
    assert level["dimension_separator"] == "/" and level["dtype"] == "|u1"
    for record in receipts:
        if record and record["key"].startswith(("0/7/", "0/8/")):
            assert record["bytes"] == 128 ** 3, record
    write_json(CT / "meta.json", {"type": "vol", "format": "zarr",
               "uuid": "20260310173927", "name": "Public PHercParis4 level-0 subset",
               "width": 2264, "height": 2264, "slices": 4066, "voxelsize": 45.532,
               "min": 0, "max": 255})
    write_json(ROOT / "source-receipt.json", {"source": URL,
               "actual_level_0_chunk_box_zyx": [[7, 9], [10, 12], [10, 12]],
               "bounds_zyx_half_open": [[896, 1152], [1280, 1536], [1280, 1536]],
               "retrieved": [record for record in receipts if record]})


def stage_field(root, encoded_xyz):
    for axis, value in zip("xyz", encoded_xyz):
        target = root / axis / "2"
        write_json(target / ".zarray", {"zarr_format": 2,
                   "shape": [math.ceil(n / 4) for n in (4066, 2264, 2264)],
                   "chunks": [32, 32, 32], "dtype": "|u1", "fill_value": 128,
                   "order": "C", "compressor": None, "filters": None,
                   "dimension_separator": "."})
        if value != 128:
            for chunk in CHUNKS:
                (target / ".".join(map(str, chunk))).write_bytes(bytes([value]) * (32 ** 3))


def derive_ct_normal():
    import numpy as np
    from scipy.ndimage import gaussian_filter

    raw = np.empty((256, 256, 256), dtype=np.uint8)
    for z, y, x in CHUNKS:
        local = tuple(slice(i * 128, (i + 1) * 128) for i in (z - 7, y - 10, x - 10))
        raw[local] = np.fromfile(CT / f"0/{z}/{y}/{x}", dtype=np.uint8).reshape((128,) * 3)

    radius, padding, sigma = 20, 5, 1.25
    bounds = slice(128 - radius - padding, 128 + radius + padding + 1)
    sample = raw[bounds, bounds, bounds].astype(np.float64)
    valid = slice(padding, -padding)
    gradients_xyz = []
    for axis in (2, 1, 0):
        order = [0, 0, 0]
        order[axis] = 1
        derivative = gaussian_filter(sample, sigma, order=order)
        gradients_xyz.append(derivative[valid, valid, valid].ravel())
    gradients = np.column_stack(gradients_xyz)
    eigenvalues, eigenvectors = np.linalg.eigh(gradients.T @ gradients / len(gradients))
    direction = eigenvectors[:, -1]
    if direction[0] < 0:
        direction = -direction
    encoded = np.rint(direction * 127 + 128).astype(np.uint8)
    write_json(ROOT / "ct-normal.json", {"seed_xyz": [1408, 1408, 1024],
               "method": "principal eigenvector of the mean gradient outer product",
               "window_width_vx": 2 * radius + 1, "gaussian_sigma_vx": sigma,
               "eigenvalues": eigenvalues.tolist(), "direction_xyz": direction.tolist(),
               "encoded_direction_xyz": encoded.tolist()})
    return encoded


def stage_field_and_configs():
    # Tilt the control normal about 30 degrees from +Z to make the response measurable.
    stage_field(FIELD, (192, 128, 238))
    field_from_ct = ROOT / "demo-ct-normal.zarr"
    stage_field(field_from_ct, derive_ct_normal())

    base = {"mode": "seed", "cache_size": 96000000, "generations": 5,
            "thread_limit": 1, "min_area_cm": 0, "step_size": 20,
            "seed_anchor_xyz": [1408, 1408, 1024]}
    fields = [{"zarr": str(FIELD), "dir": "normal", "scale": 2, "weight": 4.0}]
    write_json(ROOT / "base.json", base)
    write_json(ROOT / "disabled.json", {**base, "direction_fields": fields, "direction_weight": 0.0})
    write_json(ROOT / "guided.json", {**base, "direction_fields": fields})
    write_json(ROOT / "ct-guided.json", {**base, "direction_fields": [{**fields[0], "zarr": str(field_from_ct)}]})


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1:] != ["--configs-only"]:
        raise SystemExit(f"Usage: {sys.argv[0]} [--configs-only]")
    if len(sys.argv) == 1:
        stage_ct()
    stage_field_and_configs()
