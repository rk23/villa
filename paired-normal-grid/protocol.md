# Paired normal-grid replay on PHercParis4

The open-data catalog pairs the recto normal grid produced by model 20260413141734 with PHercParis4 volume 20260411134726 (2.400 µm, 78 keV). The 45.532 µm acquisition in the earlier demo has no normal-grid entry in the catalog. Use native level 0 throughout this replay.

Decisions before growing any meshes:

- Start at the nearest nonzero published thresholded recto-prediction voxel within 32 voxels per axis of XYZ (13056, 9904, 37952), the public focus from [Villa #2894](https://github.com/ScrollPrize/villa/pull/2894). Break equal distances by ascending Z, Y, then X. This seed rule uses the same prediction that supplied the stock grid and is applied before comparing methods.
- Use the acquisition's own published level-0 XYZ path grid with its default normal and snap weights. Compare unmodified upstream with this grid, the PR with this grid, and the PR with this grid plus an XYZ direction field. Also run stock with the grid omitted to check that supplying the paired grid changes this example.
- Derive a constant normal from the original CT in a 41³ box around the fixed seed. Use the principal eigenvector of the mean gradient outer product, Gaussian derivative sigma 1.25 voxels, encode in unsigned bytes and use field weight 4.0. This repeats the previous public example's method. Do not choose the field after looking at the meshes.
- Fix 20-voxel steps, generation limit 5, RNG seed 2653, a single grower/OpenMP thread and all other growth settings across arms. Report the count of valid vertices and triangles, angle to the supplied normal, and decoded-array comparisons.
- Show each mesh on the axial, coronal and sagittal CT sections through the starting voxel, at identical scale, zoom and intensity window. The primary visual comparison is stock with the grid against the PR with the same grid and the added field. Closeness to the guide measures steering. Physical winding identity requires additional independent evidence.
