# Additional arm with published Lasagna normals

The matched scan also has a public spatially varying prediction of sheet orientation. We replaced the constant direction field with those normals and kept the stock paired normal grid enabled, using the same seed, settings, 4.0 guide weight, binary and RNG as the primary comparison. [Source manifest](https://vesuvius-challenge-open-data.s3.amazonaws.com/PHercParis4/representations/predictions/lasagna/20260411134726-lasagna-20260419180421-L2/PHercParis4-20260411134726-las-sd2-5b17ff6c.lasagna.json) · [Frozen protocol](protocol.md)

The manifest declares compact nx/ny channels at stride 16 in CT coordinates. We converted their two unsigned bytes into unsigned XYZ axes using Villa's compact-normal decoder and declared zero translation on both levels of the exported XYZ store. The public OME attributes supply a scale and omit translation. Villa's native Lasagna reader uses XYZ/16, whereas GrowPatch interprets a scale-only coarse pyramid level as block-centered. Declaring zero explicitly makes the two readers agree. Before this run a native check verified all three component placements and 732 samples against the index used by the scorer. [Native check](check_lattice.cpp) · [Check output](native-lattice.json)

Four published normal chunks covered the entire staged CT box. The native grower used the nearest source sample at each query. The per-triangle measure below uses the local guide at each triangle's centroid. [Native axis decoding](https://github.com/ScrollPrize/villa/blob/514d256b8c73e4bf6f6ac8037245ec8237ae6d71/vc_reader/include/vc_reader/compact_normal.hpp#L20-L26) · [Native working-coordinate lookup](https://github.com/ScrollPrize/villa/blob/514d256b8c73e4bf6f6ac8037245ec8237ae6d71/volume-cartographer/core/src/lasagna/ChannelSampler.cpp#L727-L735)

| Grow | Median angle to the local Lasagna axis | Median angle to the fixed CT normal |
| --- | ---: | ---: |
| Stock with its paired grid | 2.54° | 10.87° |
| PR with the same grid and Lasagna normals | 3.71° | 11.34° |

Stock already aligned closely with the prediction. Adding the varying field changed the mesh and increased the median angle to the local prediction by 1.18°. Both meshes contained 64 vertices and 98 triangles. All triangles had a local Lasagna sample. The guided run used 33 distinct axes at its triangle centroids, and the stock grid reader recorded 581 tiles used by queries with zero failures. The predictions and surface-normal angles do not supply labeled winding identities. [Results](lasagna-results.json) · [Mesh TIFFs](mesh/) · [Native log](pr-grid-lasagna.log) · [Configuration](pr-grid-lasagna.json) · [Input hashes](lasagna-inputs.json)

The stock and Lasagna-guided intersections follow a similar visible boundary near the seed. Both reach the bright tip toward increasing Z. The area-weighted mean CT intensity over the mesh was 72.65 for stock and 75.69 with Lasagna guidance. The three views give no clear overall advantage in following the sheet. [Magnified view](matched-ct-lasagna-detail.png) · [CT measurements](ct-appearance-lasagna.json)

![Stock and Lasagna-guided meshes on identical native CT sections](matched-ct-lasagna.png)

## Repeat

After running the main comparison, use its working directory as `--root` and the same final PR binary:

```sh
python lasagna.py prepare --root /path/to/work
python lasagna.py run --root /path/to/work --binary "$VILLA_PR_BIN"
python lasagna.py score --root /path/to/work
python ../matched_ct.py --ct /path/to/work/ct.zarr/0 --stock /path/to/work/outputs/stock-grid \
  --guided /path/to/work/outputs/pr-grid-lasagna --seed-xyz 13044 9892 37949 --pixel-um 2.4 \
  --label 'PHercParis4 · Lasagna normals' --figure /path/to/work/matched-ct-lasagna.png \
  --detail /path/to/work/matched-ct-lasagna-detail.png --report /path/to/work/ct-appearance-lasagna.json
```

The scoring step reads the stock-grid and constant-guide surfaces in that directory as well as the new Lasagna-guided surface. The source downloads and the generated direction field stay in the working directory.
