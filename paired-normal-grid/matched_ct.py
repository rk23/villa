"""Show GrowPatch mesh/CT intersections and measure CT intensity along each mesh.

Inputs are a level-0 CT Zarr array (ZYX) and two GrowPatch output directories.
The figure uses three native slices through the seed, identical CT display
limits, and the same triangulation used by the Paris 4 orientation benchmark.
"""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import zarr
from matplotlib.collections import LineCollection
from scipy.ndimage import map_coordinates
from tifffile import imread

PLANES = (
    (2, 0, 1),  # XY at fixed Z
    (1, 0, 2),  # XZ at fixed Y
    (0, 1, 2),  # YZ at fixed X
)
AXES = "XYZ"
COLORS = ("#47def2", "#ffaf38")


def read_mesh(directory):
    xyz = np.stack([imread(directory / f"{name}.tif") for name in "xyz"], axis=-1)
    generations = imread(directory / "generations.tif")
    valid = (generations > 0) & np.isfinite(xyz).all(axis=-1) & (xyz >= 0).all(axis=-1)
    xyz = xyz.astype(float)
    corners = (
        (slice(None, -1), slice(None, -1)),
        (slice(None, -1), slice(1, None)),
        (slice(1, None), slice(None, -1)),
        (slice(1, None), slice(1, None)),
    )
    triangles = []
    for indices in ((0, 1, 2), (3, 2, 1)):
        selected = [corners[i] for i in indices]
        active = np.logical_and.reduce([valid[corner] for corner in selected])
        triangles.append(np.stack([xyz[corner][active] for corner in selected], axis=1))
    triangles = np.concatenate(triangles)
    normals = np.cross(
        triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    )
    keep = np.linalg.norm(normals, axis=1) > 0
    if not keep.any():
        raise ValueError(f"No valid triangles in {directory}")
    return triangles[keep]


def section(triangles, axis, value, horizontal, vertical):
    """Intersect native-coordinate triangles with the exact slice-center plane."""
    segments = {}
    coplanar_edges = {}

    def add_edge(edges, a, b):
        key = tuple(sorted(tuple(p.round(8)) for p in (a, b)))
        if key[0] != key[1]:
            edges[key] = edges.get(key, 0) + 1

    for tri in triangles:
        d = tri[:, axis] - value
        if (d == 0).all():
            for i, j in ((0, 1), (1, 2), (2, 0)):
                add_edge(coplanar_edges, tri[i], tri[j])
            continue
        crossings = list(tri[d == 0])
        for i, j in ((0, 1), (1, 2), (2, 0)):
            if d[i] * d[j] < 0:
                crossings.append(tri[i] + (d[i] / (d[i] - d[j])) * (tri[j] - tri[i]))
        if len(crossings) == 2:
            add_edge(segments, *crossings)

    for edge, count in coplanar_edges.items():
        if count == 1:
            segments[edge] = 1
    return [np.array(edge)[:, [horizontal, vertical]] for edge in segments]


def ct_summary(triangles, cube, lo_xyz):
    """Area-weighted sampling at equal-area subtriangle centroids; offsets in voxels."""
    n = 32
    uv = []
    for i in range(n):
        for j in range(n - i):
            uv.append(((i + 1 / 3) / n, (j + 1 / 3) / n))
            if i + j < n - 1:
                uv.append(((i + 2 / 3) / n, (j + 2 / 3) / n))
    uv = np.asarray(uv)
    areas, intensity, contrast = [], [], []
    for a, b, c in triangles:
        normal = np.cross(b - a, c - a)
        twice_area = np.linalg.norm(normal)
        normal /= twice_area
        xyz = a - lo_xyz + uv[:, :1] * (b - a) + uv[:, 1:] * (c - a)
        values = []
        for distance in (0, -2, 2):
            coords = (xyz + distance * normal)[:, ::-1].T
            samples = map_coordinates(
                cube,
                coords,
                order=1,
                mode="constant",
                cval=np.nan,
                prefilter=False,
                output=np.float64,
            )
            if not np.isfinite(samples).all():
                raise ValueError(
                    "CT does not cover the entire mesh and its two-voxel offsets"
                )
            values.append(samples.mean())
        areas.append(twice_area / 2)
        intensity.append(values[0])
        contrast.append(values[0] - (values[1] + values[2]) / 2)
    return {
        "triangles": len(triangles),
        "surface_area_vx2": float(np.sum(areas)),
        "area_weighted_mean_ct": float(np.average(intensity, weights=areas)),
        "area_weighted_mean_ct_minus_mean_at_plus_minus_2vx": float(
            np.average(contrast, weights=areas)
        ),
    }


def plot(cube, lo, seed, radius, triangles, pixel_um, label, figure, window=None):
    images, extents = [], []
    for axis, horizontal, vertical in PLANES:
        ranges = [
            slice(int(s - radius - l), int(s + radius - l + 1))
            for s, l in zip(seed, lo)
        ]
        ranges[axis] = int(seed[axis] - lo[axis])
        images.append(cube[tuple(reversed(ranges))])
        x, y = seed[[horizontal, vertical]]
        extents.append(
            [x - radius - 0.5, x + radius + 0.5, y + radius + 0.5, y - radius - 0.5]
        )
    vmin, vmax = np.percentile(np.ravel(images), [1, 99]) if window is None else window
    if vmin == vmax:
        raise ValueError("CT display window has zero range")
    fig, axes = plt.subplots(3, 3, figsize=(10.8, 11.7))
    fig.subplots_adjust(
        left=0.085, right=0.985, bottom=0.083, top=0.88, wspace=0.12, hspace=0.34
    )
    fig.suptitle(
        f"{label}  |  GrowPatch on native CT",
        x=0.081,
        y=0.98,
        ha="left",
        fontweight="bold",
        fontsize=19,
    )
    fig.text(
        0.082,
        0.94,
        f"Seed XYZ {tuple(map(int, seed))}    ·    {pixel_um:g} µm / voxel"
        f"    ·    {2 * radius + 1} voxels ({(2 * radius + 1) * pixel_um / 1000:.3f} mm) per side"
        f"    ·    CT window {vmin:g}–{vmax:g}",
        fontsize=10,
    )
    for col, title in enumerate(
        ("CT only", "Stock + normal grid", "PR + normal grid + field")
    ):
        axes[0, col].set_title(title, fontsize=12, pad=9, fontweight="bold")
    for row, (axis, horizontal, vertical) in enumerate(PLANES):
        for col, ax in enumerate(axes[row]):
            ax.imshow(
                images[row],
                origin="upper",
                extent=extents[row],
                cmap="gray",
                vmin=vmin,
                vmax=vmax,
                interpolation="nearest",
                aspect="equal",
            )
            if col:
                lines = section(
                    triangles[col - 1], axis, seed[axis], horizontal, vertical
                )
                ax.add_collection(
                    LineCollection(lines, colors=COLORS[col - 1], linewidths=1.0)
                )
            ax.set_xlim(extents[row][:2])
            ax.set_ylim(extents[row][2:])
            ax.set_xlabel(f"{AXES[horizontal]} (voxels)", fontsize=9, labelpad=2)
            ax.tick_params(labelsize=8, length=2, pad=2)
            if col == 0:
                ax.plot(
                    seed[horizontal],
                    seed[vertical],
                    marker="o",
                    markersize=7,
                    markeredgewidth=0.8,
                    markerfacecolor="none",
                    markeredgecolor="#f3d5ff",
                )
                ax.set_ylabel(f"{AXES[vertical]} (voxels)", fontsize=9)
                ax.text(
                    0.035,
                    0.955,
                    f"{AXES[axis]} = {seed[axis]}",
                    transform=ax.transAxes,
                    color="white",
                    ha="left",
                    va="top",
                    fontsize=9,
                    bbox={
                        "facecolor": "black",
                        "edgecolor": "none",
                        "alpha": 0.72,
                        "pad": 2.5,
                    },
                )
            else:
                ax.tick_params(labelleft=False)
    fig.text(
        0.082,
        0.032,
        "Circles mark the seed in the CT reference. Lines show where the mesh triangles intersect each slice.",
        fontsize=10,
    )
    fig.savefig(figure, dpi=145, facecolor="white")
    plt.close(fig)
    return [float(vmin), float(vmax)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ct", type=Path, required=True, help="Path to the CT level-0 Zarr array"
    )
    parser.add_argument(
        "--stock",
        type=Path,
        required=True,
        help="Stock + normal grid surface directory",
    )
    parser.add_argument(
        "--guided",
        type=Path,
        required=True,
        help="PR + normal grid + field surface directory",
    )
    parser.add_argument("--seed-xyz", nargs=3, type=int, required=True)
    parser.add_argument(
        "--pixel-um",
        type=float,
        required=True,
        help="Isotropic native voxel size in microns",
    )
    parser.add_argument("--label", default="PHercParis4")
    parser.add_argument(
        "--radius",
        type=int,
        default=90,
        help="Half-width of every displayed view in voxels",
    )
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument(
        "--detail",
        type=Path,
        help="Also save a seed-centered close-up with the same display limits",
    )
    parser.add_argument("--detail-radius", type=int, default=30)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    if args.pixel_um <= 0 or args.radius < 1:
        parser.error("--radius and --pixel-um must be positive")
    if args.detail and not 0 < args.detail_radius < args.radius:
        parser.error("--detail-radius must be positive and smaller than --radius")
    seed = np.array(args.seed_xyz, dtype=int)
    meshes = [read_mesh(directory) for directory in (args.stock, args.guided)]
    points = np.concatenate(meshes).reshape(-1, 3)
    lo = np.minimum(seed - args.radius, np.floor(points.min(axis=0)).astype(int) - 3)
    hi = np.maximum(seed + args.radius, np.ceil(points.max(axis=0)).astype(int) + 3) + 1
    volume = zarr.open_array(str(args.ct), mode="r")
    if np.any(lo < 0) or np.any(hi > np.asarray(volume.shape[::-1])):
        raise ValueError(f"CT crop {lo}..{hi} outside array shape ZYX {volume.shape}")
    cube = volume[tuple(slice(a, b) for a, b in zip(lo[::-1], hi[::-1]))]
    window = plot(
        cube, lo, seed, args.radius, meshes, args.pixel_um, args.label, args.figure
    )
    if args.detail:
        plot(
            cube,
            lo,
            seed,
            args.detail_radius,
            meshes,
            args.pixel_um,
            args.label,
            args.detail,
            window,
        )
    report = {
        "seed_xyz": seed.tolist(),
        "display_radius_vx": args.radius,
        "voxel_size_um": args.pixel_um,
        "detail_radius_vx": args.detail_radius if args.detail else None,
        "ct_window_p01_p99_shared": window,
        "ct_crop_min_xyz": lo.tolist(),
        "ct_crop_exclusive_max_xyz": hi.tolist(),
        "ct_samples_per_triangle": 32 * 32,
        "stock_grid": ct_summary(meshes[0], cube, lo),
        "pr_grid_and_field": ct_summary(meshes[1], cube, lo),
    }
    args.report.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
