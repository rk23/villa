# Review a grow against the CT

Start at the tracer's original mark. Follow the extension out to its new edge
and compare the CT with the surface contour hidden and visible at each stop.

1. **Save the mark before selecting the grow.** Read `vc3d_get_state()` and
   keep the scan (`volume.id` and `volume.path`), the mark's XYZ in that
   volume's voxels, the pane and the active segment ID. If the mark is under
   the cursor, use `vc3d_get_cursor_point`; the shared focus is a separate
   point. Save `vc3d_get_render_settings()` and check `vc3d_get_overlay()`.
   Use a single CT slice with editing off and the candidate as the only
   surface drawn. An attached overlay volume or a multi-slice composite
   can obscure which wall the CT shows. Record the zoom and slice orientation
   before changing either.
2. **Choose three locations.** Keep the original mark. Compare the seed and
   grown surfaces, follow adjoining valid mesh cells from the seed to newly
   added material, and take a midpoint and an edge on that path. When the
   resume preserved generation numbers, `generations.tif` can identify the
   new cells. If nothing connected to the seed was added, report that and stop.
3. **Put the slice through the point.** Activate the candidate by its segment
   ID and check `activeSurface.id` and the scan in `vc3d_get_state()`.
   On the main workspace, Ctrl-click the point on the surface
   (`vc3d_click(viewer="segmentation", position=xyz, modifiers=["ctrl"])`).
   Read back `focusPoi.position`, then use `vc3d_center_viewer` to frame a
   visible cross-section. Centering alone only pans that pane. If the edge
   cannot be picked on the surface, use two unrotated, axis-aligned slices.
   Ctrl-click the target X and Y on the current XY slice, then its Y and Z
   on the resulting YZ slice. Check the focus coordinates before capturing.
4. **Read the CT first.** Call `vc3d_set_render_settings(intersection_opacity=0.0)`
   and inspect `vc3d_screenshot(target="seg yz")` (or the cross-section you
   chose). Identify the wall through the mark, or record that two walls are
   plausible. Set a visible `intersection_opacity` and capture the **same
   pane**, with the focus, rotation, zoom and CT window held fixed. The
   `plane_intersection_lines_visible` toggle alone leaves surface contours
   visible on slice panes. Check that the contour actually appears in the
   second image. Repeat at the midpoint and edge, saving each pair separately.
5. **Return to the mark**, including if a capture fails. Restore the original
   active segment and the display settings you changed. Read back the focus.
   Report what the CT supports at each stop and where the sheet is ambiguous.

## Example on Paris 4

This uses the [documented Paris 4 seed](../../../../README.md#growing-a-segment)
on the 45.532 µm scan. A 20-voxel grid grew from four vertices to 64.
The marked vertex stayed fixed. Another seed vertex moved 3.1 voxels during
growth. The three stops follow one grid column to its fourth generation. Coordinates
below are XYZ in level-0 voxels, rounded as in the viewer.

| Stop | CT | Same slice with the candidate |
| --- | --- | --- |
| Seed · (1408, 1408, 1024) | ![YZ slice at the seed](images/paris4-seed-ct.png) | ![The yellow contour crosses the seed mark](images/paris4-seed-contour.png) |
| Midpoint · (1408, 1448, 1021) | ![YZ slice at the midpoint](images/paris4-mid-ct.png) | ![The yellow contour continues through the midpoint](images/paris4-mid-contour.png) |
| New edge · (1408, 1488, 1017) | ![YZ slice at the new edge](images/paris4-frontier-ct.png) | ![The yellow contour ends at the edge mark](images/paris4-frontier-contour.png) |

At the edge the yellow line stops at the cyan mark. With the line hidden,
several faint bands pass near that point. Sheet identity there remains ambiguous.
