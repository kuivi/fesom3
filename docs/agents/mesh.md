# Mesh: files, partitions, the in-memory mesh and its geometry

For a coding agent that reads, builds or changes FESOM3 mesh code: the mesh files, the partition
folder `dist_<NP>/` and how a run picks it, `fesom_ini` and the check tools, the in-memory `t_mesh`
(4-slot elements, bottom at vertices), geometry with call order and units, rotation and the cyclic
wrap, the analytic test patches, and the halo rings as far as needed to index mesh arrays. Pointers
are `file:line` or a subroutine, paths from the repository root; where docs and code disagree, this
page follows the code. Depth: README.md §5, IMPLEMENTATION.md §7 and §13, docs/HANDOFF.md "Hybrid
(mixed triangle + quad) meshes", docs/LESSONS.md L5, L8, L53, L55, L56, L63, L68, L69.

## 1. Where the code is

| File | Content |
|---|---|
| `src/types/mod_mesh.F90` | `t_mesh`; `MAX_NV = 4`, `MAX_ADJACENT = 32` (:30-31); the vertical contract (comment block :99-150) |
| `src/types/mod_partit.F90` | `t_partit`, `com_struct`, `MAX_NEIGHBOR_PARTITIONS = 32` (:12) |
| `src/infra/mod_partitioning.F90` | `set_partition`: 1-rank synthesis or the `dist_<NP>/` reader |
| `src/mesh/mod_mesh_read.F90` | `read_mesh` (1 rank) / `read_mesh_local` (N ranks), orientation, vertical bounds, invariants |
| `src/mesh/mod_mesh_areas.F90` | `compute_geometry`: centroids, areas, kite weights, gradients, edge vectors, adjacency |
| `src/mesh/mod_mesh_rotate.F90` | rotation matrix, `g2r`/`r2g`, `trim_cyclic` (module state) |
| `src/mesh/mod_mesh_analytic.F90` | in-memory Cartesian test patches |
| `src/infra/mod_part_bounds.F90`, `mod_halo.F90`, `mod_shared_elem.F90` | loop bounds; halo exchanges; shared border elements |
| `mesh_part/` (+ `lib/metis-5.1.0/`), `tools/mesh/` | `fesom_ini` (FESOM2's `mesh_part`, ported, mixed-mesh capable); Python mesh tools |

Setup in the production driver `src/drivers/fesom_lifecycle_native_mr.F90`: `set_partition` (:341) →
`read_mesh` (:342) → `compute_geometry(..., cartesian=.false.)` (:344) → ALE arrays `hnode`, `helem`,
`zbar_e_bot`, `zbar_3d_n`, `Z_3d_n` filled inline, full cells (:372-405) → `init_stiff_mat_ale` (:657).

## 2. Mesh directory and file formats

All files are ASCII, list-directed, ids 1-based.

| File | Content | Model reads? | fesom_ini |
|---|---|---|---|
| `nod2d.out` | `nod2D`, then `id lon lat flag` (degrees; flag 1 = boundary node) | yes | reads |
| `elem2d.out` | `elem2D`, then 3 or 4 node ids per line | yes | reads (never rewrites) |
| `aux3d.out` | `nl`, `zbar(1:nl)`, `nod2D` node depths | yes, if present | reads (`use_depthfile='aux3d'`) |
| `depth.out` (NEMO meshes) | `nl`, positive levels, positive node depths, per-node layer counts | only if `aux3d.out` is absent; counts ignored | reads (`'nemo'`) |
| `nlvls.out` | level count per node | yes: the authority for the bottom | writes |
| `elvls.out`, `elvls_raw.out` | level count per element | **never** | writes |
| `edgenum.out` | `edge2D`, `edge2D_in` | yes | writes |
| `edges.out` | 2 node ids per edge, interior edges first | yes | writes |
| `edge_tri.out` | 2 element ids per edge; 2nd = -999 on a boundary edge | yes | writes |
| `dist_<NP>/` | partition files (section 3) | at NP > 1 | writes |

Reader details (`src/mesh/mod_mesh_read.F90`):

- **`elem2d.out` columns**: the token count of the first element line (3 or 4) fixes the format and
  every later line must match (`read_elem_line` :132-169); 3 columns → slot 4 := slot 1. A bad line
  stops with a message (`elem_line_error` :171). `fesom_ini` detects it differently: it tries to
  read 4×`elem2D` integers and falls back to 3 columns on a read error (`read_mesh_ini`,
  `mesh_part/src/fvom_init.F90:214`).
- **Depth file**: `open_depth_file` (:179-207) takes `aux3d.out` if it exists (:191), else
  `depth.out`, else stops (:195-198). `zbar` is negated when `zbar(2) > 0` (:205); `Z` = mid levels
  (:206). Node depths go to `mesh%depth` (negated for `depth.out`, :122, :555), but no kernel reads
  `mesh%depth` (grep of `src/`): the vertical grid is `zbar` plus `nlvls.out` (:109-114, :485-491),
  full cells; `elvls.out` is never opened.
- **Edges**: line 2 of `edgenum.out` is optional; without it `edge2D_in = edge2D` (:85-86), so every
  edge counts as interior. The sea-ice boundary mask relies on "global edge id > `edge2D_in`"
  (`build_bc_index_nod2D`, `src/ice/mod_ice_setup.F90:56-63`). A 2nd `edge_tri` entry ≤ 0 becomes the
  1st element (:102-104, :539-543).
- **Node ids**: the 1-rank reader stores a node at the `id` read from the line (:55-62); the
  multi-rank reader uses the line number and ignores `id` (:458-469). Keep `id` = line number.
- **Missing files**: the `open(..., iostat=ios)` result is not checked for `nod2d.out`, `elem2d.out`,
  the edge files and `nlvls.out` (:50, :72, :83, :89, :94, :110), so a missing file fails as a read
  error, not with a clear message. Only the depth file has an explicit stop.

## 3. The partition folder `dist_<NP>/` and how a run picks it

`set_partition(partit, mesh_dir)` (`src/infra/mod_partitioning.F90:74-84`):

- **1 rank**: `synthesize_1rank` (:86-109) builds identity lists from the file headers
  (`read_mesh_dims` :57) with empty communication lists (`set_empty_comms` :111). No `dist_*`
  file is read and no `dist_1/` is needed; `read_mesh` reads the global files directly
  (`src/mesh/mod_mesh_read.F90:41-130`), as README §5 says.
- **N ranks**: `read_dist_partition` (:137-232) opens `mesh_dir//'/dist_'//<npes>//'/'` (:152): the
  folder is chosen by the MPI rank count alone. A missing file or a count mismatch calls `die`
  (`MPI_Abort` on all ranks, :273-281). Each rank then reads **every global mesh file in full** and
  keeps its part (`read_mesh_local` :414-574).

| File (rank as `%05d`, :151) | Read at | Content |
|---|---|---|
| `rpart.out` | :155-166 | `npes` (must equal the rank count), then nodes per rank → `partit%part` (cumulative, npes+1). The per-node map that follows is not read. |
| `format.out` | :169-179 | optional; one integer, must be 1 (`DIST_FORMAT_VERSION` :25); announces the appended sections |
| `my_list<rank>.out` | :182-210 | owned/halo node ids; owned/eDim/eXDim element ids; owned/halo edge ids; with `format.out` also `eXDim_nod2D` + ids |
| `com_info<rank>.out` | :213-230 | `com_nod2D`, `com_elem2D`, `com_elem2D_full`; with `format.out` also `com_nod2D_full`, `com_edge2D` |

- At most 32 peers per communication list: `read_com` stops above (`check_pe_count` :260), so does
  `fesom_ini` (`mesh_part/src/gen_comm.F90:119-122`); raise both constants together. Without
  `format.out` a run works, but `exchange_edge`/`exchange_nod_full` stop (`src/infra/mod_halo.F90:256`).

## 4. Making a mesh usable: `fesom_ini` and the check tools

`fesom_ini` is built with the model (`CMakeLists.txt:136`) as `<build>/bin/fesom_ini`. It is serial,
reads `namelist.config` from the current directory (`mesh_part/src/fvom_init.F90:103-118`) and
writes into `MeshPath`. It reads the groups `&paths`, `&geometry`, `&run_config`, `&machine` in this
order without rewinding and without `iostat` (:114-117), so keep that order and write all four, even
empty (inferred from the code). Keys it uses (defaults in `mesh_part/src/gen_modules_config.F90`):

| Group | Key (default) | Effect |
|---|---|---|
| `paths` | `MeshPath` (`'./mesh/'`) | mesh directory; **needs the trailing `/`** (names are appended directly, :186) |
| `geometry` | `use_depthfile` (`'aux3d'`) | `'aux3d'`; `'depth@'` (`depth_zlev.out` + `depth@node.out`/`depth@elem.out`); `'nemo'` (`depth.out`) |
| `geometry` | `force_rotation` (`.true.`), `alphaEuler`/`betaEuler`/`gammaEuler` (50/15/-90) | rotation of the `nod2d.out` coordinates (:196-201) |
| `geometry` | `cyclic_length` (360, degrees) | longitude wrap in orientation, centroids and edge sides |
| `geometry` | `which_depth_n2e` (`'mean'`), `use_depthonelem` (`.false.`) | element depth from vertex depths (FESOM2 level finder) |
| `run_config` | `use_cavity` (`.false.`) | cavity files; the model itself has no cavity reader |
| `machine` | `n_levels` (1), `n_part` (0) | parts = product of `n_part(1:n_levels)`; must be ≥ 2 (:1915) |

Steps of `program MAIN` (:103-159): `read_mesh_ini` → `test_tri_ini` (:305; makes elements
clockwise in memory only; stops on a self-intersecting or non-convex quad) → `find_edges_ini` (:389;
interior edges first, `edge_tri(1)` left of `edges(1)→edges(2)`, :616-654) →
`find_elem_neighbors_ini` (:1645; stops on an element with fewer than 2 neighbours) → `find_levels`
(:744) → `stiff_mat_ini` → `set_par_support_ini` (:1859; METIS with node weights `nlevels_nod2D`,
:1921) → `communication_ini` (:1807) → `save_dist_mesh` (`mesh_part/src/oce_local.F90:403`).

Level finder (`find_levels`): with `aux3d`/`depth@`, node depths shallower than `zbar(5)` are set to
`zbar(5)` (:923), every element gets at least `thers_zbar_lev = 5` levels, isolated cells are
iterated away, and `nlvls.out` = max over the adjacent elements (:1086-1097), which makes the model's
bottom invariant hold. With `nemo` the `depth.out` counts are taken as given (+1, :932), a count
outside 2..nl-1 layers stops, element level = min over the vertices, no thresholding.

Traps (LESSONS L69):

- It STOPs with exit status 0 also on errors. Success = `Total time` in its log (:157) and
  `dist_<N>/rpart.out` written.
- It **keeps** existing `edgenum.out`/`edges.out`/`edge_tri.out` (:711-731) and
  `elvls.out`/`nlvls.out` (:1106-1127) but partitions with what it just computed. After any change
  of `nod2d.out`/`elem2d.out` delete `edges.out edge_tri.out edgenum.out elvls.out elvls_raw.out
  nlvls.out dist_*` first (the Python tools' `write_mesh` does it, `tools/mesh/mesh_io.py:97-110`).
- It cannot write `dist_1`; one run per part count.

| Tool | Purpose |
|---|---|
| `tools/mesh/nemo_meshq.py <nemo_dir> <out>` | NEMO grid (`mesh_hgr.nc`, `mesh_zgr.nc`, `mask.nc`) → quad mesh `nod2d.out`, `elem2d.out`, `depth.out` |
| `tools/mesh/remove_deadends.py <in> <out>` | removes elements with fewer than 2 neighbours, iteratively (fesom_ini rejects them) |
| `tools/mesh/split_quads.py <in> <out> [--band LAT0 LAT1] [--every K]` | splits selected quads into two triangles → mixed mesh |
| `tools/mesh/cut_region.py <in> <out> --lon .. --lat ..` | cuts a lon/lat box; keeps the largest piece, fixes boundary flags and `depth.out` counts |
| `tools/mesh/check_mesh.py <dir>` | validity: clockwise, convex, degenerate, unused nodes, edges in > 2 elements, dead ends, bottom invariant of `depth.out`; `SUMMARY` line, PASS/FAIL |
| `tools/mesh/check_dist.py <dir> <N>...` | re-derives edges, edge order, `edge_tri` sides, levels and every `dist_N` list from the mesh files and compares; PASS/FAIL |
| `tools/make_dist1.py <dir>` | hand-written `dist_1` for `check_dist.py` and FESOM2 tools (METIS cannot make one; the model does not need it) |
| `tools/check_fesom_ini.sh <ini> <quad_mesh> <work> <case>` | ctest `fesom_ini_*`: fesom_ini on a copy of a quad mesh, the aux3d level finder plus four error cases |
| `tools/lib_ini.sh` | sourced harness of `tools/run_ini_compare.sh` (fesom_ini vs FESOM2's mesh_part, bytewise) and `tools/run_ini_mixed.sh` (NEMO meshes + `check_dist.py`); the Python tools have `tools/mesh/test_*.sh` |

The Python tools (shared code in `tools/mesh/mesh_io.py`) need numpy/scipy (Levante: `module load
python3`). `check_mesh.py` and `check_dist.py` work with 3-D points on the sphere (`mesh_io.xyz`).

**A new mesh into a run**: write `nod2d.out`, `elem2d.out`, `aux3d.out` (or `depth.out`) →
`check_mesh.py` → `fesom_ini` once per rank count → `check_dist.py <dir> <N>` and the model's own
reader (ctest `test_mesh_read` with `FESOM3_MESH_DIR`, header of `test/test_mesh_read.F90`) →
`FESOM3_MESH_DIR=<dir>` and `srun -n <N>`. The full NEMO workflow with commands is in docs/HANDOFF.md
"Mixed-mesh setup workflow". There is no other mesh setting: rotation and cyclic length are
hard-coded (section 7).

**Default mesh** when `FESOM3_MESH_DIR` is unset: the production driver and the lifecycle, ice and
forcing drivers use CORE2 at `/pool/data/AWICM/FESOM2/MESHES_FESOM2.1/core2` (Levante;
`fesom_lifecycle_native_mr.F90:205-207`). The step, geometry, restart and output smoke drivers and
many tests use the pi mesh at a Levante path hard-coded in each file (e.g.
`src/drivers/fesom_geomdump.F90:28-30`).

## 5. The in-memory mesh `t_mesh`

**Counts** `nod2D`, `elem2D`, `edge2D`, `edge2D_in` are the GLOBAL counts also at npes > 1
(`read_mesh_local` :442-444). Never loop to `mesh%nod2D` in multi-rank code; take bounds from
`owned_bounds`/`local_dims` (section 9).

**4-slot convention** (`src/types/mod_mesh.F90:6-19`, IMPLEMENTATION.md §7): every element has 4
slots, vertices clockwise in the (rotated lon, lat) plane (`enforce_cw_orientation` in
`src/mesh/mod_mesh_read.F90:238-272` reverses an element when `b1*c2 - b2*c1 > 0` for vertices
1-2-3; `check_mesh.py`: "clockwise seen from outside the sphere"). A triangle repeats vertex 1 in
slot 4; `elem2D_nnodes(e) = 3` exactly when `elem2D_nodes(4,e) == elem2D_nodes(1,e)`
(`read_elem_line` :164-168). Reversal swaps slots 2 and nv, vertex 1 stays.
Weighted sums and max/min over the 4 slots are safe (slot 4 has weight 0 or repeats a value); counts
and per-vertex updates must loop to `elem2D_nnodes` (LESSONS L63).

| Array | Shape | Meaning | Local size at npes > 1 |
|---|---|---|---|
| `coord_nod2D` | (2,·) | rotated lon, lat [rad] | nNodX |
| `geo_coord_nod2D` | (2,·) | geographic lon, lat [rad] = `r2g(coord_nod2D)` | nNodX |
| `bc_index_nod2D`, `depth` | (·) | 4th column of `nod2d.out`; node depth (unused) | nNodX |
| `elem2D_nodes`, `elem2D_nnodes` | (4,·), (·) | vertices (clockwise), 3 or 4 | owned elements only |
| `edges` | (2,·) | end nodes | nEdgeL |
| `edge_tri` | (2,·) | element left (1) / right (2) of `edges(1)→edges(2)`; boundary: (2) = (1) | nEdgeL |
| `elem_edges` | (4,·) | edge k joins slots k and k+1 (4 joins 4-1); triangle slot 4 = slot 1 | owned elements |
| `elem_neighbors` | (4,·) | element across edge k; **missing = e itself** | owned elements |
| `nod_in_elem2D`, `_num` | (32,·), (·) | elements around a node (dense) | nNodL |
| `nod_in_elem2D_w` | (32,·) | kite weight of node n in its k-th element | nNodL |

- No index is ever zero. Boundary tests are `edge_tri(2,ed) /= edge_tri(1,ed)` (interior) and
  `elem_neighbors(k,e) == e`; an old `> 0` test counts boundary edges twice (LESSONS L63;
  `mod_mesh_read.F90:99-104`, `build_elem_adjacency` in `src/mesh/mod_mesh_areas.F90:358-418`).
- A neighbour id can be an eDim halo element, never eXDim, so a standard `exchange_elem` makes
  its values readable (`build_elem_adjacency` comment :365-370, LESSONS L56).
- `edge_tri(1)` left of `edges(1)→edges(2)` comes from `fesom_ini` (above); the SSH stiffness matrix
  relies on it (`tools/mesh/check_dist.py` header).

**Vertical arrays** (line numbers in `src/mesh/mod_mesh_read.F90`). Level indexing: a column's layers
run from its upper level to its bottom level minus one.

| Array | Meaning | Source |
|---|---|---|
| `nl`, `zbar(nl)`, `Z(nl-1)` | level count, level depths (≤ 0), mid-layer depths | depth file (:202-206) |
| `nlevels_nod2D(n)` | vertex level count; layers `ulevels_nod2D(n)..nlevels_nod2D(n)-1` | `nlvls.out` |
| `ulevels_nod2D(n)` | 1 everywhere (no cavity) | :282, :673 |
| `nlevels(e)` / `ulevels(e)` | min / max over the element's vertices of `nlevels_nod2D` / `ulevels_nod2D` | derived |
| `nlevels_nod2D_min(n)` / `ulevels_nod2D_max(n)` | min / max over the adjacent elements of `nlevels` / `ulevels` | derived |
| `elem_depth(e)` | `zbar(nlevels(e))` | derived |

**Bottom at vertices** (`src/types/mod_mesh.F90:99-150`, IMPLEMENTATION.md §13): the vertex column
is authoritative and the element bounds are derived, so an element is wet only where all its corners
are. `derive_vertical_bounds` (`src/mesh/mod_mesh_read.F90:286-334`) does it for the 1-rank reader
and the analytic patches; the multi-rank reader derives `nlevels`/`ulevels` for the whole element
halo from the global vertex levels during the scatter (:493-517) and then calls it with
`derive_elems=.false.` (:676). Asserted once at setup:

- `assert_min_layers` (:336-371): every column has ≥ 2 layers; collective at npes > 1.
- `assert_bottom_invariant` (:373-399): `maxval(nlevels(adjacent elements)) == nlevels_nod2D(n)` on
  every owned node; a rank-local `error stop`. It holds for `fesom_ini` output; a `depth.out` mesh
  must satisfy it already (`check_mesh.py` checks it). The comments name three unguarded divides
  that need it; in the current code only `smooth_nod` (`src/oce/oce_pressure_bv.F90:369`) divides by
  a wet-element sum, while `compute_vel_nodes` and `vert_vel_ale` divide by the full `area(n)`
  (`src/oce/oce_ale.F90:99-111`, :475).
- `nlevels_nod2D_min`/`ulevels_nod2D_max` are not aliases of the vertex column (pi: several levels
  shallower at most nodes); MUSCL and GM use them as bounds and as a wetness guard (LESSONS L53).

## 6. Geometry: `compute_geometry` (`src/mesh/mod_mesh_areas.F90:68-111`)

Everything is computed in rotated lon/lat radians, then scaled by `r_earth`. Order of calls:

| # | Routine (line) | Produces | Units, notes |
|---|---|---|---|
| 1 | `compute_centers` (:126) → `elem_center` (:181) | centroids (local), lon/lat areas | rad; owned elements |
| 2 | `compute_elem_metric` (:231) | `elem_cos` = cos(centroid lat), `metric_factor` = tan(lat)/`r_earth` | -, 1/m; cartesian: 1 and 0 |
| 3 | `compute_coriolis` (:142) | `coriolis` (owned elements), `coriolis_node` | 1/s; geographic latitude via `r2g` |
| 4 | `compute_elem_area` (:250) | `elem_area` = lon/lat area × `elem_cos` | rad², scaled in step 7 |
| 5 | `compute_elem_weights` (:267) | `elem_w(4,·)` kite weights, sum 1; triangle 1/3,1/3,1/3,0 | owned elements |
| 6 | `compute_nod_weights` (:301) | `nod_in_elem2D_w` | owned nodes, then `exchange_nod` |
| - | (npes > 1) | centroids and `elem_cos` exchanged over the eDim ring (:86-91) | |
| 7 | `compute_node_areas` (:472) | `area` = Σ `elem_area·nod_in_elem2D_w`; `areasvol` = `area`; `*_inv`; `ocean_area` | m²; 1-D: the full median-dual area at every wet layer (`mod_mesh.F90:152-166`); one `r_earth²` scaling of `elem_area`, `area`, `areasvol` together |
| 8 | `build_elem_adjacency` (:358) | `elem_edges`, `elem_neighbors` | owned elements |
| - | (npes > 1) | `exchange_elem_full(elem_area)`, `exchange_nod` of the areas (:94-106) | |
| 9 | `compute_mesh_resolution` (:558) | `mesh_resolution` = 2·sqrt(`areasvol`/π), 3 smoothing sweeps | m |
| 10 | `compute_edge_geometry` (:420) | `edge_dxdy(2,·)`, `edge_len`, `edge_cross_dxdy(4,·)` | m; owned edges only |
| 11 | `compute_gradient_sca` (:326) | `gradient_sca(8,·)`: x in rows 1:4, y in 5:8 | 1/m; owned elements |

- **Centroid** (`elem_center` :181-212): the area-weighted mean of the centroids of the
  sub-triangles (1,3,4) and (1,2,3) in the lon/lat plane (no cosine weight); for a triangle the
  vertex mean. Longitudes are wrapped relative to the element's minimum longitude with FESOM2's
  `>=`/`<` rule against `cyclic_length/2`, not `trim_cyclic`. Also the output element coordinate
  (`src/io/mod_io_coords.F90:33`).
- **Kite weights**: vertex j gets ½[A(j,j−1,c) + A(j,j+1,c)], normalised by the sum of the four side
  triangles (:267-299). Element mean = `sum(elem_w(:,e)*f(elem2D_nodes(:,e)))`; node gather =
  Σ_k `nod_in_elem2D_w(k,n)*elem_area(e_k)*x(e_k) / area(n)` (`mod_mesh.F90:89-93`).
- **Edge vectors**: `edge_dxdy` = (Δlon·mean(`elem_cos` of the edge's elements)·`r_earth`,
  Δlat·`r_earth`) along `edges(1)→edges(2)`; `edge_cross_dxdy(1:2)` / `(3:4)` = edge centre →
  centroid of `edge_tri(1)` / `edge_tri(2)`, 0 on a boundary edge (:441-469). These are metres;
  FESOM2 stored `edge_dxdy` in radians (R7, `mod_mesh.F90:76-82`). Only owned edges have them, and
  an owned element can have one halo edge, so element-wise code rebuilds edge vectors from its own
  vertices (comment :373-377, LESSONS L55).
- **Gradient**: vertex j gets (−(y_{j+1}−y_{j−1}), `elem_cos`·(x_{j+1}−x_{j−1}))·`r_earth`/(2·`elem_area`),
  longitudes relative to vertex 1 (:326-356). It assumes clockwise order, which is why orientation
  runs before geometry (LESSONS L5, L68).
- Declared but never filled: `gradient_vec`, `x_corners`, `y_corners`, `nn_num`, `nn_pos` (grep).

## 7. Rotation and the cyclic wrap (`src/mesh/mod_mesh_rotate.F90`)

- `init_mesh_rotation(alpha_deg, beta_deg, gamma_deg, cyclic_deg)` (:17-31): Euler angles in degrees
  (about z, new x, new z) → `r2g_matrix`; `cyclic_length_rad = cyclic_deg*rad`. Both are module
  `save` variables (:12-13; default 2π), so the last call wins. Called by `read_mesh`
  (`src/mesh/mod_mesh_read.F90:47`), `read_mesh_local` (:430) and the analytic patches (0, 0, 0, 1e12: wrap off,
  `mod_mesh_analytic.F90:170`).
- `g2r`/`r2g` (:33, :50) convert points (radians); `vector_g2r`/`vector_r2g` (:67, :98) rotate vector
  components. `trim_cyclic(b)` (:133) wraps a longitude difference into ±L/2; `get_cyclic_length()`
  (:140) serves `elem_center`/`edge_center`.
- Reader (`src/mesh/mod_mesh_read.F90:56-69`): `nod2d.out` degrees → radians; with
  `force_rotation=.true.` `coord_nod2D = g2r(file)`, otherwise the file values are taken as rotated
  coordinates; `geo_coord_nod2D = r2g(coord_nod2D)` always.
- **Every driver hard-codes the rotation.** All 28 drivers in `src/drivers/` that read a mesh file
  pass `50, 15, -90, 360, force_rotation=.true.` (e.g. `fesom_lifecycle_native_mr.F90:342-343`). No
  environment variable changes it. `src/params/mod_config.F90:45-55` has a `&geometry` group with
  these keys, but only `test/test_params.F90` calls `read_config`. Tests can read a mesh unrotated
  with `FESOM3_TEST_ROTATE=0` (0, 0, 0, 360, `.false.`; e.g. `test/test_vinv.F90:121-130`).
- **Rotated** `coord_nod2D` feeds all geometry and the kernels that rebuild element geometry
  (`src/oce/oce_muscl_adv.F90:86`, `oce_dyn_vinv.F90:275-287`, `oce_ssh_se.F90:1035-1040`).
  **Geographic** `geo_coord_nod2D` feeds IC and forcing interpolation (`oce_initial_state.F90:152`,
  `src/forcing/mod_forcing_read.F90:331`), latitude-dependent mixing (`oce_mixing_kpp.F90:412`),
  sea-ice thermodynamics and mesh diagnostics. Coriolis takes the geographic latitude (`r2g`).

Facts that matter for a non-global mesh, e.g. a channel periodic over 40°:

- The 360° cyclic length and the 50/15/−90 rotation are constants in each driver's `read_mesh`
  call; a different value needs a code change (or a new knob) at those call sites.
- In `src/` every longitude difference of mesh points goes through `trim_cyclic` or
  `get_cyclic_length` (grep for `cyclic` and `coord_nod2D(1`), so one `init_mesh_rotation` value
  sets the wrap for geometry, orientation, MUSCL, vector-invariant and split-explicit code.
- `fesom_ini` has its own `cyclic_length` and rotation keys; they must equal the model's values.
- A wrap of length L applies to the rotated longitude; with a non-zero rotation a channel periodic
  in geographic longitude is not periodic in rotated longitude (inference: a periodic channel
  needs the identity rotation or `force_rotation=.false.`).
- As at the dateline of the global meshes, a periodic seam exists only through elements that use
  nodes from both sides; only longitude differences are wrapped.
- The 360 in the IC and forcing readers belongs to the regular data grids, not to the mesh. The
  analytic patches are closed (no periodic variant, `mod_mesh_analytic.F90:5`). `check_mesh.py` and
  `check_dist.py` know no seam other than the sphere's.

## 8. The analytic test patches (`src/mesh/mod_mesh_analytic.F90`)

`build_patch` (:58-177) makes a closed, flat-bottomed rectangle on an nx×ny node grid with `nl`
uniform levels down to `max_depth`, no file I/O:

- `generate_analytic_mesh` (:27): 2 triangles per cell.
- `generate_mixed_patch` (:35): quads, and triangle pairs where `mod(i+2j,3) == 0`; interior nodes
  jittered by up to 0.15 of the spacing, so the quads are general convex quadrilaterals.
- `generate_quad_patch` (:47): all quads, parallelograms sheared by `skew`.

Coordinates are metres/`r_earth` ("radians-like", :84-86) so the shared geometry gives m²;
`geo_coord_nod2D = coord_nod2D`; the wrap is off; `compute_geometry(cartesian=.true.)` sets
`elem_cos = 1`, `metric_factor = 0`. Edges come from `build_edges` (:200-258: interior first,
`edge_tri(1)` left of the edge, as `fesom_ini`). `synth_partit` (:260) gives a 1-rank partition and
allocates only `myList_nod2D`; `bc_index_nod2D` is 0 everywhere. Users: `fesom_analytic` (via
`model_init_analytic`, `src/step/mod_model.F90:36`; its `model_step` only counts steps, LESSONS L53),
`test_vinv` and `test_ivertvisc` with `FESOM3_TEST_PATCH=mixed|quad` at np 1
(`test/CMakeLists.txt:130-141`), and at np 1 `test_geom_mixed`, `test_pgf_mixed`, `test_updown_mixed`,
`test_ssh_stiff`, the sea-ice and coupling mixed tests, `test_mesh`, `test_bottom`.

## 9. Halo rings, owned vs halo, shared elements

| Entity | 1..myDim (owned) | then eDim | then eXDim |
|---|---|---|---|
| nodes | nodes of this rank's METIS part | vertices of owned elements owned elsewhere | double halo (only with `format.out`): other vertices of all local elements |
| elements | every element with an owned vertex | edge neighbours of owned elements without an owned vertex | node-only neighbours |
| edges | every edge with an owned node (overlaps between ranks) | sides of owned elements without an owned node | - |

Sources: `tools/mesh/check_dist.py` header, `src/types/mod_partit.F90:56-65`, LESSONS L56. Sizes:
nNodO/nNodL/nNodX = myDim/+eDim/+eXDim nodes; nElemO/nElemL/nElemF likewise; nEdgeO/nEdgeL.

- `owned_bounds(mesh, nNodO, nNodL, nEdgeO, nElemO, partit[, nNodX])` (`src/infra/mod_part_bounds.F90:52`)
  and `local_dims(mesh, partit, nNodO, nNodL, nEdgeO, nEdgeL, nElemO, nElemL, nElemF)` (:22; note
  `partit` is the 2nd argument here) return the global counts when `partit` is absent or npes = 1.
- `elem2D_nodes` exists for owned elements only (`src/mesh/mod_mesh_read.F90:501`), while
  `nod_in_elem2D` of a halo node can list eXDim elements (`complete_nod_in_elem_halo` :613-653).
  Do not index `elem2D_nodes(:,e)` with a halo `e`; read neighbour values from exchanged element
  fields (LESSONS L55). `nlevels`/`ulevels`/`elem_area` are valid on the full element halo,
  `elem_cos` on owned + eDim, `metric_factor`/`elem_w`/`gradient_sca`/`coriolis` on owned only.
- Exchanges (`src/infra/mod_halo.F90`, owner overwrites halo): `exchange_nod` (eDim nodes),
  `exchange_elem` (eDim elements), `exchange_elem_full` (eDim + eXDim), and with `format.out`
  `exchange_nod_full` (eDim + eXDim nodes) and `exchange_edge`.
- **Shared elements**: a border element is owned by every rank owning one of its vertices.
  `build_com_elem2D_shared` (`src/infra/mod_shared_elem.F90:30`, called at
  `src/mesh/mod_mesh_read.F90:573`) names the highest vertex-owner rank as the designated owner, whose `uv`
  `update_vel` copies to the others each step unless `FESOM3_SHARED_SYNC=0` (IMPLEMENTATION.md §5).

## 10. More traps

- `MAX_ADJACENT = 32` elements per node: `build_nod_in_elem` stops above it (`mod_mesh_read.F90:222`);
  `fesom_ini` has its own 32 (`mesh_part/src/MOD_MESH.F90:9`).
- `read_mesh` and `read_mesh_local` are separate code paths: a change to file reading or the vertical
  setup goes into both (and the analytic patches). The model re-orients at every read (`n_cw_swaps`).
- A new `t_mesh` component must go into `write_t_mesh` and `read_t_mesh` (`mod_mesh.F90:205`, :274).
  LESSONS L36 reports an ifort error cascade when one was added; later ones (`elem_w`, `edge_len`)
  were added fine (whether L36 still applies is unverified).
