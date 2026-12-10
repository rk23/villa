"""Stage public Paris4 CT, determine the seed, and create the portable configs."""

import concurrent.futures
import hashlib
import itertools
import json
import sys
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from numcodecs import get_codec
from scipy.ndimage import gaussian_filter

BEAM = "https://vesuvius-challenge-open-data.s3.amazonaws.com/PHercParis4"
SCAN = BEAM + "/volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr"
SURFACE = (
    BEAM
    + "/representations/predictions/surfaces/20260411134726-surface-20260413141734-surface-recto-2um-ps256-L0-th0.45"
)
GRID = SURFACE + ".normal-grids"
PRED = SURFACE + ".zarr"
GRID_PATH = Path("grid-cache/https") / GRID.split("://")[1]
FOCUS = np.array([37952, 9904, 13056])  # ZYX
ROOT = Path(sys.argv[1] if len(sys.argv) == 2 else "work").resolve()
manifest = json.loads(Path(__file__).with_name("inputs.json").read_text())
expected_digests = {
    entry["url"]: entry["sha256"] for entry in manifest["input_objects"]
}
records = []


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def fetch(url, path, cap=20_000_000):
    path.parent.mkdir(parents=True, exist_ok=True)
    cached = path.exists()
    if not cached:
        with urlopen(url, timeout=45) as src:
            data = src.read(cap + 1)
        if len(data) > cap:
            raise ValueError("Object exceeds limit: " + url)
    else:
        data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected_digests[url]:
        raise ValueError(f"SHA-256 differs from the published replay for {url}")
    if not cached:
        path.write_bytes(data)
    records.append(
        {
            "url": url,
            "file": str(path.relative_to(ROOT)),
            "bytes": len(data),
            "sha256": digest,
        }
    )
    return data


def load_cube(base, local, lo, hi):
    spec = json.loads(fetch(base + "/0/.zarray", local / "0/.zarray"))
    shape = np.array(spec["shape"])
    chunk = np.array(spec["chunks"])
    assert spec["dtype"] == "|u1" and spec["order"] == "C" and not spec["filters"]
    if np.any(lo < 0) or np.any(hi > shape):
        raise ValueError("Box outside scan")
    keys = list(
        itertools.product(
            *(range(a, b + 1) for a, b in zip(lo // chunk, (hi - 1) // chunk))
        )
    )
    cube = np.empty(hi - lo, dtype=np.uint8)

    def read(key):
        key = np.array(key)
        offset = key * chunk
        k = "0/" + "/".join(map(str, key))
        data = fetch(base + "/" + k, local / k)
        if spec["compressor"]:
            data = get_codec(spec["compressor"]).decode(data)
        piece = np.frombuffer(data, dtype=np.uint8).reshape(chunk)
        start, end = np.maximum(lo, offset), np.minimum(hi, offset + chunk)
        local_slice = tuple(slice(a, b) for a, b in zip(start - offset, end - offset))
        target_slice = tuple(slice(a, b) for a, b in zip(start - lo, end - lo))
        cube[target_slice] = piece[local_slice]

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(read, keys))
    return cube, shape, keys


def direction_bytes(raw, center):
    radius, padding, sigma = 20, 5, 1.25
    sample = raw[
        tuple(slice(c - radius - padding, c + radius + padding + 1) for c in center)
    ].astype(np.float64)
    valid = (slice(padding, -padding),) * 3
    gradients = []
    for axis in (2, 1, 0):
        order = [0, 0, 0]
        order[axis] = 1
        gradients.append(gaussian_filter(sample, sigma, order=order)[valid].ravel())
    gradients = np.column_stack(gradients)
    vals, vecs = np.linalg.eigh(gradients.T @ gradients / len(gradients))
    v = vecs[:, -1]
    if v[0] < 0:
        v = -v
    return vals, v, np.rint(128 + 127 * v).astype(np.uint8)


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    pred, _, _ = load_cube(PRED, ROOT / "recto.zarr", FOCUS - 32, FOCUS + 33)
    candidates = np.argwhere(pred)
    if not len(candidates):
        raise RuntimeError("No nonzero recto voxel within seed selection box")
    seed = candidates[np.argmin(np.sum((candidates - 32) ** 2, axis=1))] + FOCUS - 32
    lo, hi = seed - 104, seed + 105
    raw, shape, keys = load_cube(SCAN, ROOT / "ct.zarr", lo, hi)
    for k in (".zgroup", ".zattrs", *(f"{i}/.zarray" for i in range(1, 6))):
        fetch(SCAN + "/" + k, ROOT / "ct.zarr" / k)
    write(
        ROOT / "ct.zarr/meta.json",
        {
            "type": "vol",
            "format": "zarr",
            "name": "PHercParis4",
            "uuid": "20260411134726",
            "voxelsize": 2.4,
            "width": int(shape[2]),
            "height": int(shape[1]),
            "slices": int(shape[0]),
        },
    )
    metadata = json.loads(
        fetch(GRID + "/metadata.json", ROOT / GRID_PATH / "metadata.json")
    )
    assert metadata["input-level"] == 0 and metadata["spiral-step"] == 20
    write(ROOT / GRID_PATH / "normal-grids-remote.json", {"url": GRID})
    for axis in ("xy", "xz", "yz"):
        (ROOT / GRID_PATH / axis).mkdir(exist_ok=True)
    vals, v, encoded = direction_bytes(raw, seed - lo)
    # Global level-2 sparse XYZ arrays. Each field chunk covers one staged CT chunk.
    for axis, value in zip("xyz", encoded):
        path = ROOT / "direction.zarr" / axis / "2"
        write(
            path / ".zarray",
            {
                "zarr_format": 2,
                "shape": ((shape + 3) // 4).tolist(),
                "chunks": [32] * 3,
                "dtype": "|u1",
                "compressor": None,
                "fill_value": 128,
                "filters": None,
                "order": "C",
                "dimension_separator": ".",
            },
        )
        if value != 128:
            for key in keys:
                (path / ".".join(map(str, key))).write_bytes(
                    bytes([int(value)]) * 32**3
                )
    params = {
        "mode": "seed",
        "cache_size": 96000000,
        "generations": 5,
        "thread_limit": 1,
        "min_area_cm": 0,
        "step_size": 20,
        "seed_anchor_xyz": seed[::-1].tolist(),
    }
    for arm in ("stock-no-grid", "stock-grid", "pr-grid", "pr-grid-direction"):
        cfg = dict(params)
        if arm != "stock-no-grid":
            cfg["normal_grid_path"] = str(GRID_PATH)
        if arm == "pr-grid-direction":
            cfg["direction_fields"] = [
                {"zarr": "direction.zarr", "dir": "normal", "scale": 2, "weight": 4.0}
            ]
        write(ROOT / "configs" / (arm + ".json"), cfg)
    out = {
        "ct_url": SCAN,
        "grid_url": GRID,
        "surface_prediction_url": PRED,
        "focus_xyz": FOCUS[::-1].tolist(),
        "seed_xyz": seed[::-1].tolist(),
        "seed_intensity": int(raw[tuple(seed - lo)]),
        "seed_prediction": int(pred[tuple(seed - FOCUS + 32)]),
        "decoded_ct_bounds_zyx_half_open": [lo.tolist(), hi.tolist()],
        "ct_available_chunk_keys_zyx": keys,
        "ct_shape_zyx": shape.tolist(),
        "ct_voxel_um": 2.4,
        "direction_xyz": v.tolist(),
        "encoded_direction_xyz": encoded.tolist(),
        "structure_eigenvalues": vals.tolist(),
        "input_objects": sorted(records, key=lambda r: r["file"]),
    }
    write(ROOT / "inputs.json", out)
    print(
        json.dumps(
            {
                k: v
                for k, v in out.items()
                if k not in ("input_objects", "ct_available_chunk_keys_zyx")
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
