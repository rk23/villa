"""Prepare and run the optional published Lasagna guide on the paired-grid replay."""

import argparse
import hashlib
import itertools
import json
import os
import subprocess
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from numcodecs import get_codec
from PIL import Image

BASE = (
    "https://vesuvius-challenge-open-data.s3.amazonaws.com/PHercParis4/"
    "representations/predictions/lasagna/20260411134726-lasagna-20260419180421-L2"
)
MANIFEST = "PHercParis4-20260411134726-las-sd2-5b17ff6c.lasagna.json"
ARM = "pr-grid-lasagna"


def save(path, value):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def download(root, key, records):
    dest = root / "published-lasagna" / key
    dest.parent.mkdir(exist_ok=True, parents=True)
    if not dest.exists():
        with urlopen(f"{BASE}/{key}", timeout=40) as response:
            data = response.read(8000000)
        if len(data) >= 8000000:
            raise ValueError(f"Unexpectedly large object at {key}")
        dest.write_bytes(data)
    data = dest.read_bytes()
    records[key] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
    return data


def prepare(root):
    main = json.loads((root / "inputs.json").read_text())
    records = {}
    manifest = json.loads(download(root, MANIFEST, records))
    assert manifest["base_shape_zyx"] == main["ct_shape_zyx"]
    assert manifest["source_to_base"] == 1
    groups = [manifest["groups"][s] for s in ("nx", "ny")]
    assert all(s["scaledown"] == 4 and s["zarr"].endswith("/4") for s in groups)
    factors = [16] * 3
    for g in groups:
        attrs = json.loads(
            download(root, g["zarr"].rsplit("/", 1)[0] + "/.zattrs", records)
        )
        (row,) = [r for r in attrs["multiscales"][0]["datasets"] if r["path"] == "4"]
        assert row["coordinateTransformations"] == [{"type": "scale", "scale": factors}]
    arrays = [
        json.loads(download(root, g["zarr"] + "/.zarray", records)) for g in groups
    ]
    assert arrays[0] == arrays[1]
    arr = arrays[0]
    assert (
        arr["dtype"] == "|u1"
        and arr["chunks"] == [64, 64, 64]
        and arr["dimension_separator"] == "/"
    )
    codec = get_codec(arr["compressor"])
    # Export an explicit level-0 reference and select the actual source samples at /4.
    # Both datasets share origin zero. A bare numbered level would use a +7.5 center instead.
    attrs = {
        "multiscales": [
            {
                "version": "0.4",
                "axes": [{"name": s, "type": "space", "unit": "pixel"} for s in "zyx"],
                "datasets": [
                    {
                        "path": str(level),
                        "coordinateTransformations": [
                            {"type": "scale", "scale": [2**level] * 3},
                            {"type": "translation", "translation": [0, 0, 0]},
                        ],
                    }
                    for level in (0, 4)
                ],
            }
        ]
    }
    for axis in "xyz":
        part = root / "lasagna-direction.zarr" / axis
        save(part / ".zattrs", attrs)
        save(part / ".zgroup", {"zarr_format": 2})
        for level, shape in [("0", main["ct_shape_zyx"]), ("4", arr["shape"])]:
            save(
                part / level / ".zarray",
                {**arr, "shape": shape, "fill_value": 128, "compressor": None},
            )
    ct_keys = np.array(main["ct_available_chunk_keys_zyx"])
    lo, hi = np.min(ct_keys, axis=0) * 128, (np.max(ct_keys, axis=0) + 1) * 128 - 1
    first = np.floor(lo / 16 + 0.5).astype(int) // 64
    last = np.floor(hi / 16 + 0.5).astype(int) // 64
    for key in itertools.product(*(range(l, h + 1) for l, h in zip(first, last))):
        name = "/".join(map(str, key))
        raw = [
            np.frombuffer(
                codec.decode(download(root, g["zarr"] + "/" + name, records)),
                dtype=np.uint8,
            ).reshape(64, 64, 64)
            for g in groups
        ]
        x, y = [(a.astype(float) - 128) / 127 for a in raw]
        z = np.sqrt(np.maximum(0, 1 - x * x - y * y))
        vec = np.stack([x, y, z], axis=-1)
        vec /= np.linalg.norm(vec, axis=-1)[..., None]
        encoded = np.floor(128 + 127 * vec + 0.5).clip(0, 255).astype(np.uint8)
        encoded[(raw[0] == 0) & (raw[1] == 0)] = 128
        for i, axis in enumerate("xyz"):
            f = root / "lasagna-direction.zarr" / axis / "4" / name
            f.parent.mkdir(exist_ok=True, parents=True)
            f.write_bytes(encoded[..., i].tobytes())
    cfg = json.loads((root / "configs" / "pr-grid-direction.json").read_text())
    cfg["direction_fields"] = [
        {"zarr": "lasagna-direction.zarr", "dir": "normal", "scale": 4, "weight": 4.0}
    ]
    save(root / "configs" / (ARM + ".json"), cfg)
    save(
        root / "lasagna-inputs.json",
        {
            "source": BASE,
            "lasagna_manifest": MANIFEST,
            "normal_stride": 16,
            "normal_translation_zyx": [0, 0, 0],
            "objects": records,
        },
    )


def run(root, binary):
    out = root / "outputs" / ARM
    if out.exists():
        raise ValueError(f"Output exists: {out}")
    cfg = Path("configs") / (ARM + ".json")
    seed = json.loads((root / cfg).read_text())["seed_anchor_xyz"]
    cmd = [
        str(binary.resolve()),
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
        ARM,
    ]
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
    with (root / "logs" / (ARM + ".log")).open("w") as log:
        subprocess.run(
            cmd, cwd=root, env=env, stdout=log, stderr=subprocess.STDOUT, check=True
        )


def score(root):
    inputs = json.loads((root / "inputs.json").read_text())
    fixed = np.array(inputs["encoded_direction_xyz"], float) - 128
    fixed /= np.linalg.norm(fixed)
    cache = {}

    def local_axis(point):
        zyx = np.floor(point[::-1] / 16 + 0.5).astype(int)
        chunk = tuple(zyx // 64)
        if chunk not in cache:
            name = "/".join(map(str, chunk))
            cache[chunk] = np.stack(
                [
                    np.fromfile(
                        root / "lasagna-direction.zarr" / axis / "4" / name,
                        dtype=np.uint8,
                    ).reshape(64, 64, 64)
                    for axis in "xyz"
                ],
                axis=-1,
            )
        encoded = cache[chunk][tuple(zyx % 64)].astype(float) - 128.0
        length = np.linalg.norm(encoded)
        return encoded / length if length else np.full(3, np.nan)

    obj = {}
    for arm in ("stock-grid", "pr-grid-direction", ARM):
        path = root / "outputs" / arm
        xyz = np.stack(
            [np.array(Image.open(path / (axis + ".tif"))) for axis in "xyz"], axis=-1
        )
        generations = np.array(Image.open(path / "generations.tif"))
        valid = (generations > 0) & (xyz >= 0).all(-1)
        angles, ref_angles, vectors = [], [], []
        for present, points in ((valid, xyz), (valid[::-1, ::-1], xyz[::-1, ::-1])):
            faces = present[:-1, :-1] & present[1:, :-1] & present[:-1, 1:]
            a, b, c = (
                points[:-1, :-1][faces],
                points[1:, :-1][faces],
                points[:-1, 1:][faces],
            )
            surface = np.cross(b.astype(float) - a, c.astype(float) - a)
            lengths = np.linalg.norm(surface, axis=-1)
            if not np.all(lengths > 0):
                raise ValueError("Degenerate triangle")
            surface /= lengths[:, None]
            local = np.array([local_axis(p) for p in (a + b + c) / 3])
            angles.extend(
                np.rad2deg(np.arccos(np.clip(np.abs((surface * local).sum(-1)), 0, 1)))
            )
            ref_angles.extend(
                np.rad2deg(np.arccos(np.clip(np.abs(surface @ fixed), 0, 1)))
            )
            vectors.extend(local)
        seed = local_axis(np.array(inputs["seed_xyz"]))
        obj[arm] = {
            "valid_vertices": int(valid.sum()),
            "triangles": len(angles),
            "triangles_with_lasagna": int(np.isfinite(angles).sum()),
            "median_angle_to_local_lasagna_deg": float(np.nanmedian(angles)),
            "median_angle_to_seed_ct_normal_deg": float(np.median(ref_angles)),
            "unique_local_lasagna_axes_at_triangle_centroids": len(
                np.unique(np.round(vectors, 7), axis=0)
            ),
            "lasagna_normal_at_seed_xyz": seed.tolist(),
            "decoded_xyz_sha256": hashlib.sha256(xyz.tobytes()).hexdigest(),
            "decoded_generations_sha256": hashlib.sha256(
                generations.tobytes()
            ).hexdigest(),
        }
    save(root / "lasagna-results.json", obj)
    print(json.dumps(obj, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("action", choices=["prepare", "run", "score"])
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--binary", type=Path)
    args = p.parse_args()
    root = args.root.resolve()
    if args.action == "prepare":
        prepare(root)
    if args.action == "run":
        if not args.binary:
            p.error("run requires --binary")
        run(root, args.binary)
    if args.action == "score":
        score(root)
