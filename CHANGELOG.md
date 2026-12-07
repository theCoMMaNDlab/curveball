# CHANGELOG

## v2.1 - Shape index sign and robustness fixes - December 2026

v2.0 gives the wrong sign of the shape index (SI) at most vertices of adult FreeSurfer surfaces. Two errors combine:

- v2.0 reversed the sign of the SI formula. Before v2.0 a cap was +1; in v2.0 a cap is -1.
- Each vertex's one-ring took its direction from whichever triangle happened to seed it, so some rings ran clockwise about the outward normal. H, k1 and k2 changed sign at those vertices.

Where both errors apply they cancel, which is why v2.0 still has the right SI sign at about a fifth of vertices.

Numbers below are from FreeSurfer's public cvs_avg35 template, left pial surface, after the default decimation and smoothing (55,734 vertices), run with v2.0 and with v2.1.

### What changes

- SI changes sign at 78.6% of vertices. The SI category (cup, trough, rut, saddle rut, saddle, saddle ridge, ridge, dome, cap) changes at 70.7%.
- H changes sign where the v2.0 ring ran clockwise (21.8% of vertices); its magnitude does not change. k1 and k2 follow H: at those vertices they swap and change sign.
- SI at umbilic vertices (k1 = k2, where the square root term is clamped to 0) is now -sign(H), that is +1 or -1, instead of 0. This is 2.2% of the template.
- {h}.sulc.shrink.asc: the centring before the 7 mm shrink had no effect under current pyvista, so the shrink ran about the coordinate origin. Each surface is now centred on its vertex centroid. The sign changes at 23.6% of vertices, and the share of positive (sulcal) values goes from 43.0% to 51.4%.
- Values computed from k1, k2 or H: the gyral and sulcal split in {h}.pial.ICI.FI.asc, FI for saddles (it uses k1), and {h}.thickness.ratio.asc.
- Vertices next to a degenerate triangle (zero-length edge or collinear vertices) get finite K, H, k1, k2 and SI instead of NaN.
- {h}.pial.neighbor.asc is padded with -1 instead of 0, because 0 is also a vertex index.

### What does not change

K, area, curvedness, thickness, smoothed thickness and {h}.sulc.asc are identical at every vertex of the template.

### Sign convention from v2.1

- H, k1 and k2 are negative on convex surface (gyral crowns) and positive on concave surface (sulcal fundi).
- SI is positive on convex surface: +1 for a cap, -1 for a cup.
- {h}.sulc.shrink.asc is positive inside the shrunken alpha surface (sulcal) and negative outside (gyral), as before.

On the template, among the 10% of vertices closest to the alpha surface (gyral crowns), SI > 0 at 95% and H < 0 at 95%. In v2.0, SI > 0 at 22% of them.

### Before and after on the template

| Measure | v2.0 | v2.1 |
|---|---|---|
| SI > 0 | 41.0% | 60.5% |
| SI = 0 | 2.2% | 0.0% |
| Cap, dome, ridge | 0.3%, 7.6%, 17.4% | 2.3%, 15.7%, 23.8% |
| Saddle ridge, saddle, saddle rut | 10.9%, 12.0%, 13.6% | 13.6%, 9.8%, 10.8% |
| Rut, trough, cup | 23.7%, 13.9%, 0.6% | 17.3%, 5.8%, 0.8% |
| Mean H (1/mm) | -0.0089 | +0.0114 |
| Spearman correlation of SI with sulcal depth | +0.23 | -0.44 |
| ICI gyral, sulcal, saddle | 99.43, 83.00, -184.29 | 98.78, 83.66, -184.29 |
| FI gyral, sulcal, saddle | 65.24, 607.38, 1060.67 | 63.02, 740.28, 1290.77 |
| Mean thickness gyral, sulcal (mm) | 2.51, 2.00 | 2.63, 1.67 |
| Area gyral, sulcal (mm2) | 33137.73, 18372.30 | 36344.33, 15165.70 |
| Thickness ratio gyral/sulcal at 1%, 10%, 100% coverage | 1.216, 1.245, 1.152 | 1.454, 1.519, 1.291 |
| sulc.shrink > 0 | 43.0% | 51.4% |

### Fixes for scripts that stopped

- sulcal_depth.py failed under numpy 2. Because curveball.py runs every stage of a hemisphere inside one try, nothing after it ran either: no neighbor file and no curvature. It now uses a KDTree and runs in about a second (142 s in v2.0 on the template).
- Gaussian_curvature.py raised IndexError when vertex 0 had no closed one-ring, which skipped every later stage of the hemisphere.
- smooth.py raised IndexError on a vertex whose ring fills all 35 columns.
- t_ratio.py raised ValueError on meshes with fewer than about 10,000 gyral or sulcal vertices, where the smallest coverage levels hold no vertex. Those levels are now written as 0.
- t_ratio.py and ICI_FI_area.py raised IndexError when the thickness and curvature files had different lengths.
- A surface whose face winding is inconsistent now stops with an error that names the file. v2.0 ran on such a surface with wrong signs.

### Speed

- t_ratio.py: min and max are computed once per coverage level instead of once per vertex. The output is identical; on the template the stage takes 0.4 s instead of 527 s.
- Gaussian_curvature.py and mean_curvature.py keep the skipped vertices in a set.

### Other

- mesh_pial_white.py no longer saves the input .vtk files back over themselves.

### White surface

- coords_nodes.py, neighbor_info.py, Gaussian_curvature.py, mean_curvature.py, k1_k2_SI_CVD.py, ICI_FI_area.py and t_ratio.py take a surf argument ('pial' by default), and curveball.py runs them on the white surface as well as the pial surface.
- New files per hemisphere: {h}.white.neighbor.asc, {h}.white.K.asc, {h}.white.area.asc, {h}.white.H.asc, {h}.white.k1.asc, {h}.white.k2.asc, {h}.white.SI.asc, {h}.white.cvd.asc, {h}.white.ICI.FI.asc and {h}.white.thickness.ratio.asc.
- cort_thick.py also writes {h}.white.thickness.asc, thickness at the white vertices, with the formula that v2.0 kept as a comment.
- The pial files keep their names and their values. Smoothing still runs on pial thickness only ({h}.thickness.w2.asc).
- The surface metric stages take about twice as long. `--pial-only` runs them on the pial surface only, as v2.0 did.

### New options

- `--recipe none` skips decimation and smoothing, so every metric is computed on the full-resolution surfaces after the open3d clean-up. `--recipe standard`, the default, is the v2.0 recipe and gives the same output as before.
- With `--recipe none`, cort_thick.py also writes paired thickness, {h}.pial.thickness.paired.asc and {h}.white.thickness.paired.asc: the distance between the pial and white vertices of the same index. FreeSurfer's pial and white surfaces share vertex indexing, and decimation destroys it, so paired thickness is only offered here. It is written only when the two surfaces have the same number of vertices and at least 5% of pial vertices have the same-index white vertex as their nearest white vertex; otherwise it is skipped with a message.
- With `--recipe none`, the alpha surface is built from a copy of the pial surface decimated to at most 40,000 vertices. qhull, which builds the alpha shape, can stop with error QH6271 on near-coincident vertices of full-resolution surfaces; the alpha surface is a smooth wrap and does not need full resolution. Depth is still measured at every full-resolution pial vertex. Under the standard recipe the alpha surface is built as in v2.0. On the cvs_avg35 template at full resolution, where the alpha shape also runs without the cap (in 4 s), the cap changes {h}.sulc.asc by 0.05 mm at the median vertex (2.0 mm at most) and {h}.sulc.shrink.asc by 1.0 mm at the median vertex, and the sign of {h}.sulc.shrink.asc at 7.0% of vertices.
- `--shrink-mm` sets how far the alpha surface is shrunk for {h}.sulc.shrink.asc (7 mm by default, as before). The 7 mm value was chosen for adult brains.

## v2.0 - Curvedness addition and Major Optimization - June 2026

This release delivers two improvements: a dramatic speedup of the slowest script in the pipeline (`neighbor_info.py`) and the addition of curvedness (CVD) computation. Minor fixes improve portability, robustness, and clarity for new users.

### Major Changes

- **neighbor_info.py – Performance Optimization**  
  Original version bottlenecked entire pipeline due to nested loops scanning all triangles for every vertex → O(V × T) time complexity (V = vertices, T = triangles).  
  **New version reduces complexity to O(T + V × N)** (N ≈ average triangles per vertex, typically ~6).  
  - Built a **vertex-to-triangle mapping** upfront in O(T) time (list of triangles per vertex).  
  - Finding first two neighbors: now uses only the relevant triangles per vertex (no full scan).  
  - Finding remaining neighbors in circular order: checks only triangles connected to the vertex.  
  - Logic fully preserved: initializes `ndl`, finds initial neighbors, walks cycle, cleans up remaining entries when cycle closes.  
  Result: significantly faster neighbor discovery on typical cortical meshes (~40k–150k vertices).

- **Curvedness (CVD) Calculation – New Metric**  
  New script `k1_k2_SI_CVD.py` (replaces old `k1_k2_SI.py`):  
  - Computes **curvedness** = √((k₁² + k₂²)/2) and saves to `{h}.pial.cvd.asc`.  
  - Improved stability: clamps negative sqrt terms to 0, uses `atan2` for shape index.  
  - Added file existence checks and better error messages.

### Minor Changes & Cleanups

- **Path handling**: All scripts now use `os.path.join(subjects_dir, 'surf', ...)` consistently. Removed redundant `subject` argument from paths.
- **Robustness**: Added `try-except` for missing files, handled empty arrays (`np.mean` with fallback to 0), avoided division by zero in ratios, capped extreme curvature values.
- **curveball.py**: Generalized with editable `subjects_base_dir` placeholder, uses `subjects.txt`, supports single-subject CLI runs, commented out optional region atlas calls.
- **Other scripts**: Completed truncated code (e.g. `sulcal_depth.py` centering/shrinkage), improved docstrings/comments, minor efficiency tweaks.
- **Repo files**: updated README with clearer setup instructions.

## v1.0 – Original Release (2021)
- Initial pipeline focused on ABIDE dataset analysis: mean and gaussian curvature, thickness, sulcal depth, ICI/FI calculations.
