# GrowPatch on Paris 4 with the paired normal grid enabled

This is a four-arm native replay for [Villa #2827](https://github.com/ScrollPrize/villa/pull/2827#issuecomment-7586486728). The public catalog lists a recto normal grid for the PHercParis4 2.400 µm, 78 keV scan, volume 20260411134726. We used that acquisition to keep stock GrowPatch's grid active in both primary arms. The 45.532 µm acquisition used for the earlier example has only CT representations in the same catalog. [Volume catalog](https://vesuvius-challenge-open-data.s3.amazonaws.com/metadata.min.json)

The seed was the nearest nonzero voxel in the thresholded public recto prediction to the scan location used in Villa #2894. This gave level-0 XYZ (13044, 9892, 37949) before any grow was run. The extra guide is a single CT-derived normal estimated in a 41³ neighborhood around that point. All four runs use the same raw CT, fixed seed, generation limit 5, 20-voxel step, RNG seed 2653 and one thread. The paired grid keeps its default normal and snap loss weights. The extra guide has weight 4. [Public focus](https://github.com/ScrollPrize/villa/pull/2894) · [Settings fixed before the run](protocol.md) · [Four native configurations](configs/)

| Native run | Median angle to the supplied normal | Vertices | Measured triangles |
| --- | ---: | ---: | ---: |
| Stock without grid | 75.71° | 64 | 98 |
| **Stock with the paired normal grid** | **10.87°** | **64** | **98** |
| PR with the same grid, direction field omitted | 10.87° | 64 | 98 |
| **PR with the same grid and the direction field** | **8.00°** | **64** | **98** |

The grid-only PR output reproduced stock's decoded XYZ and generations exactly. In each grid-enabled run, the native reader reported 587 tiles used by queries and zero read failures. The added field reduced the median angle to the supplied normal by 2.87°.

## What the meshes do on the CT

Near the seed, both meshes follow the visible edge of the same bright band. Toward increasing Z, around 38005–38030 in the lower two rows, the stock trace bends closer to the bright tip. With the constant field added, the trace extends into the adjacent dark pocket. This example demonstrates steering. It gives no clear improvement in following the sheet at the bend. Determining winding identity would require independent reference geometry.

![Matched stock and guided mesh intersections on three native CT sections](matched-ct.png)

Each row shows one native slice through the seed. The two overlays use identical CT pixels, display limits and scale. Lines mark the intersection of each mesh's triangles with the slice. The mean native CT intensity over the mesh fell from 72.65 to 66.48 on a 0–255 scale. This describes where the meshes sit relative to the bright material. [Magnified views](matched-ct-detail.png) · [CT measurements](ct-appearance.json) · [Figure script](matched_ct.py)

[Machine-readable results](result.json) · [Mesh TIFFs](meshes/) · [Native logs](logs/) · [Source revisions and build fingerprints](builds.json)

The requested follow-up also tested the published spatially varying Lasagna normals on the same CT, seed and normal grid. Stock already measured 2.54° to those local normals. Adding them produced 3.71°, and both traces followed a similar visible boundary. [Lasagna configurations, meshes and CT views](lasagna/)

## Reproduce

Use Python with NumPy, SciPy, Pillow and numcodecs. The figures also use matplotlib, tifffile and zarr. Build `vc_grow_seg_from_seed` at both revisions and set `VILLA_STOCK_BIN` and `VILLA_PR_BIN` to the absolute binary paths. Each executable must load its corresponding tracer library. This replay used macOS arm64, Clang and one OpenMP runtime for both builds. Floating-point outputs may differ between toolchains. [Stock revision](https://github.com/ScrollPrize/villa/tree/514d256b8c73e4bf6f6ac8037245ec8237ae6d71) · [PR revision](https://github.com/rk23/villa/tree/f1c54e954dace134cb82429546df8ea66b22568c)

Run from this directory with the two binary paths exported:

```sh
python prepare.py work
python run.py "$VILLA_STOCK_BIN" stock-no-grid --root work
python run.py "$VILLA_STOCK_BIN" stock-grid --root work
python run.py "$VILLA_PR_BIN" pr-grid --root work
python run.py "$VILLA_PR_BIN" pr-grid-direction --root work
python score.py work > work/result.json
python grid_versions.py work > work/grid-versions.json
python matched_ct.py --ct work/ct.zarr/0 --stock work/outputs/stock-grid \
  --guided work/outputs/pr-grid-direction --seed-xyz 13044 9892 37949 --pixel-um 2.4 \
  --figure work/matched-ct.png --detail work/matched-ct-detail.png --report work/ct-appearance.json
```

The preparation reads 18 native CT chunks, two recto-prediction chunks and metadata. It preserves the scan's global level-0 coordinates. Every final mesh vertex is at least 49 voxels inside the staged CT chunk box. The native reader streams the original normal-grid paths and reuses an on-disk range cache across runs. Native read-ahead and requested ranges can vary with the platform. [Source objects and SHA-256 digests](inputs.json) · [Official scan-to-grid association](catalog-selection.json) · [Grid object versions](grid-versions.json)

The figures use slices of the Vesuvius Challenge Open Data PHercParis4 volume, cropped and windowed with mesh outlines added. The catalog lists the scan under CC BY-NC 4.0. [Dataset](https://scrollprize.org/data) · [License](https://creativecommons.org/licenses/by-nc/4.0/)
