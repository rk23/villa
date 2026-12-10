# Reproduce the GrowPatch direction-field comparison

For the comparison using the same published normal grid in both builds, see the [matched Paris 4 CT views and configurations](paired-normal-grid/).

This example runs the public PHercParis4 seed against the stock and patched native Villa grower. The measured median angle between the mesh triangles and the specified direction changes from 37.51° to 10.33°. An identical run with the field omitted checks the default behavior. [Villa PR #2827](https://github.com/ScrollPrize/villa/pull/2827)

![Native comparison output](public-native-terminal.png)

## Run it

Build `vc_grow_seg_from_seed` at the [stock revision](https://github.com/ScrollPrize/villa/tree/8e24544e6c463b374be012008199ae0f9698ad73) and the [patched revision](https://github.com/rk23/villa/tree/e29468cdd0333b50ea3504686b06b658b380c145) using the same compiler and dependencies. Use Python with NumPy, SciPy and Pillow. Run these commands from a fresh checkout of this example with write access.

```bash
export VILLA_STOCK_BIN=/absolute/path/to/stock/bin/vc_grow_seg_from_seed
export VILLA_PATCHED_BIN=/absolute/path/to/patched/bin/vc_grow_seg_from_seed
python3 prepare_public.py
for run in baseline baseline-ct-guided patched disabled guided ct-guided; do
    bash run_public.sh "$run" || break
done
python3 compare_public.py --terminal
python3 compare_public.py > local-comparison.json
```

The preparation script downloads metadata and eight unmodified 128³ chunks from the official public dataset, totaling 16 MiB of voxel data. It preserves level-0 coordinates while staging the CT. It constructs a constant field from the principal eigenvector of the CT gradient structure tensor over a 41³ window centered at XYZ (1408, 1408, 1024), plus a fixed direction for a separate control. The component arrays use local Zarr v2 at scale 2. The comparison checks that every measured vertex is at least 16 voxels inside the staged CT. [Villa’s dataset and seed](https://github.com/ScrollPrize/villa/blob/8e24544e6c463b374be012008199ae0f9698ad73/volume-cartographer/README.md#working-on-remote-volumes-from-the-command-line)

All runs use one thread, a 20-voxel step, an exclusive generation limit of 5 and RNG seed 2653. The direction weight is 4 in both guided runs. The stock and patched runs produced 64 vertices, 98 evaluated triangles and identical generation arrays. The minimum distance to the CT staging boundary across all six runs was 43.24 voxels. The terminal report reads the actual meshes and native program logs. [Six-run measurements and hashes](comparison.json) · [Public input object hashes](source-receipt.json) · [Text transcript](public-native-terminal.txt)

The fixed-direction control gave a median angle of 38.47° on stock and 21.33° on the patched grower. Before the fix for rounded vectors longer than one, the control gave 20.10°. The CT-derived field produced byte-identical geometry across both PR revisions. [Prior comparison](https://github.com/rk23/villa/blob/20de0be8d56d660fa9ae80b6fdbbde0302b5d8be/comparison.json)

This experiment measures response to a prescribed orientation at one seed. Physical sheet identity and ink recognition require independent evaluation. On the macOS arm64 machine used for this comparison, we set `VILLA_OMP_RUNTIME_DIR` to the directory containing a single OpenMP runtime for both binaries.
