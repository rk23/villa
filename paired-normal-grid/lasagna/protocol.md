# Optional spatially varying guide

The published Paris4 Lasagna manifest belongs to CT 20260411134726. The normal channel entries are nx and ny at stored level 4, with scaledown 4 and source_to_base 1. Source OME metadata declares scale 16 and omits translation. The native Lasagna reader divides level-0 XYZ by 16 to reach this source lattice. To preserve that origin in GrowPatch, explicitly declare zero translation for both exported levels (0 and 4). Before the scored grow, verify this placement with the native reader and compare the native sampler with the scoring index.

Before running the fifth grow, fix the following choices.

- Use the original primary replay seed, CT, normal grid, generation cap, step, single thread and RNG. Change only the optional direction field: use the spatially varying published Lasagna normals, with the same field weight 4.0 and default global weight as the constant-field arm.
- Decode nx and ny using Villa's compact undirected-axis formula. Set x=(nx−128)/127 and y=(ny−128)/127, z=sqrt(max(0,1−x²−y²)), and normalize XYZ. Encode in the unsigned-byte XYZ format consumed by GrowPatch. Treat raw (0,0) fill as no direction. A physical unit normal cannot encode that pair. Use the source sample positions and GrowPatch's native nearest-voxel lookup. Do not smooth, tune, add a confidence threshold, or use ink.
- Measure both the stock-grid and fifth-arm triangle normals against the local encoded Lasagna normal nearest each triangle's centroid. Also report the previous seed CT normal as a fixed secondary reference. Count coverage, report all triangles, and retain the same seed-centered orthogonal CT view criteria.
