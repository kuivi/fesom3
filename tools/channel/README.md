# tools/channel: meshes and partitions for the channel toy setup

Python (numpy only) and shell tools that make, check and partition the meshes of the idealised
baroclinic channel (Danilov and Wang 2015 setup): a zonally periodic channel between two walls near 30 N and 45 N, 1600 m deep and flat.
They work on the uniform meshes made here and on the meshes delivered by meshom.

Environment (Levante): `module load python3`. The tools need numpy only; `check_channel_mesh.py
--dist` also runs FESOM3's `tools/mesh/check_dist.py`, which needs scipy. A numpy in
`~/.local` breaks the module's scipy; the checker then re-runs itself with
`PYTHONNOUSERSITE=1` (or set it yourself).

| Tool | What it does |
|---|---|
| `make_channel_mesh.py` | uniform periodic quad mesh: `nod2d.out`, `elem2d.out`, `meta.txt` |
| `add_vertical.py <meshdir>` | `aux3d.out` (25 levels, flat bottom -1600 m) and `zbar.txt` for any `nod2d.out` |
| `check_channel_mesh.py <meshdir> --cyclic-deg L` | periodic-aware checks; exit 1 on any failure |
| `partition.sh <meshdir> <NP> <cyclic_deg>` | `namelist.config` + `fesom_ini` → `dist_<NP>/` (compute node only) |
| `partition.sbatch <plan>` | Slurm job: `partition.sh` + `check_channel_mesh.py --dist` per plan line |
| `channel_mesh.py` | shared helpers (file reading, wrap, Mercator, the zbar list) |

## make_channel_mesh.py

```
make_channel_mesh.py --dlon D [--lat-s 30] [--lat-n 45] [--anchor-lat A] [--cyclic-deg 40] --out DIR
```

- Columns `lon_i = i * L/nx`, `i = 0 .. nx-1`, `nx = L/dlon` (an integer). The seam nodes are
  shared: no node at `lon = L`; the last column's elements use the nodes of column 0 (FESOM3
  unwraps longitude differences with `cyclic_length = L`).
- Rows on the Mercator lattice `y = ln tan(pi/4 + phi/2)`, step `dy = dlon` (radians): cells are
  `dlon x dlon cos(phi)`, near square, the spacing of ORCA's Mercator part.
  - default: `n = round((y(lat_n) - y(lat_s))/dy)` steps placed symmetrically about the target
    middle (both walls miss their targets by the same y amount). For 30 / 45 N this gives the
    walls 30.0112849595 N / 44.9907846042 N at 1, 1/4 and 1/12 deg alike (19, 76, 228 steps).
  - `--anchor-lat A`: rows on the lattice through `A`; each wall is the lattice row nearest its
    target (`--lat-s`, `--lat-n`). The anchor row is written as `A` exactly.
- Walls = the southern and northern rows: their nodes have flag 1, all others 0.
- Quads in the order SW, NW, NE, SE: clockwise in (lon, lat) seen from outside the sphere, the
  order FESOM3 keeps (`enforce_cw_orientation` in `src/mesh/mod_mesh_read.F90` and `test_tri_ini`
  in `mesh_part/src/fvom_init.F90` swap only when `b1*c2 - b2*c1 > 0`).
- Node ids row by row from the south: `id = j*nx + i + 1`. Coordinates with 10 decimals.
- Refuses an output folder that already holds mesh or `fesom_ini` files.
- Predicted counts for nx columns and ny rows (an annulus, V - E + F = 0): nodes `nx*ny`,
  elements `nx*(ny-1)`, edges `nx*(2*ny-1)` of which `2*nx` on the walls.

**The uniform meshes of the toy setup are anchored on meshom's walls** (2026-11-30): `--anchor-lat 29.9151593474 --lat-s 29.9151593474 --lat-n 44.9122610802`. Their
walls are 29.9151593474 N / 44.9122610802 N, the ORCA025 F rows of meshom's channel meshes, so
walls and channel width are identical in the uniform references (E0) and the meshom meshes (E1),
and `uni_q4` is meshom's coarse parent grid (every coarse node of `ch40_merid_off` west of the
frame is a `uni_q4` node to 1e-9 deg). `--lat-s/--lat-n` are given as the meshom walls because
with targets 30 / 45 the nearest 1/12-deg lattice rows would be 29.987 / 44.971 N.

## add_vertical.py

```
add_vertical.py <meshdir>
```

Writes `aux3d.out` (`nl` = 25, then 25 lines `zbar`, then `nod2D` lines `-1600.00`; read by
`fesom_ini` with `use_depthfile = 'aux3d'` and by the model) and `zbar.txt`; prints the list.
24 layers, thickness `10 m * r**(k-1)` with `r` = 1.1405665276 so that the layers sum to 1600 m;
level depths rounded to 0.01 m, the bottom level exactly -1600.00. Refuses a folder that holds
`fesom_ini` outputs (`edges.out`, `edge_tri.out`, `edgenum.out`, `nlvls.out`, `elvls.out`,
`elvls_raw.out`, `dist_*/`): `fesom_ini` keeps existing ones. An existing `aux3d.out` is kept
only if byte-identical. It touches no other file (meshom's `meta.txt` and csv files stay).

The zbar list (m; the layer above each level):

| level | zbar | dz | level | zbar | dz | level | zbar | dz |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.00 | | 10 | -161.24 | 28.64 | 19 | -687.94 | 93.55 |
| 2 | -10.00 | 10.00 | 11 | -193.91 | 32.67 | 20 | -794.64 | 106.70 |
| 3 | -21.41 | 11.41 | 12 | -231.16 | 37.25 | 21 | -916.34 | 121.70 |
| 4 | -34.41 | 13.00 | 13 | -273.66 | 42.50 | 22 | -1055.15 | 138.81 |
| 5 | -49.25 | 14.84 | 14 | -322.13 | 48.47 | 23 | -1213.47 | 158.32 |
| 6 | -66.18 | 16.93 | 15 | -377.41 | 55.28 | 24 | -1394.04 | 180.57 |
| 7 | -85.48 | 19.30 | 16 | -440.46 | 63.05 | 25 | -1600.00 | 205.96 |
| 8 | -107.49 | 22.01 | 17 | -512.37 | 71.91 | | | |
| 9 | -132.60 | 25.11 | 18 | -594.39 | 82.02 | | | |

`fesom_ini` gives every node and element 25 levels (24 layers): `nlvls.out` = `elvls.out` = 25.

## check_channel_mesh.py

```
check_channel_mesh.py <meshdir> --cyclic-deg L [--wall-tol DEG] [--nl 25] [--bottom 1600] [--dist NP ...]
```

Longitude differences are wrapped into [-L/2, L/2), as FESOM3 does. FESOM3's
`tools/mesh/check_mesh.py` and `check_dist.py` assume 360 deg (seam elements look 40 deg wide the
wrong way) and are not used directly. The full list is in the script header; in short:

- nodes: ids, flags 0/1, longitudes within one period, no duplicates, none unused;
- elements: distinct vertices, clockwise (no flip by `fesom_ini` or the model), convex (also
  `fesom_ini`'s own quad test), area > 0, lon extent < L/4;
- edges: 1 or 2 elements per edge, consistent orientation, >= 2 neighbours per element (else
  `fesom_ini` stops), <= 32 elements per node, one piece, V - E + F = 0;
- walls: the boundary edges form exactly two closed chains, each once around the period, the
  southern running west and the northern east, holding the southernmost / northernmost node;
  each chain node within `--wall-tol` deg of its row (default 0: exactly one row); flag 1 if and
  only if the node is on a wall;
- uniform lattice (detected): counts as predicted above, equal columns, Mercator rows, the
  boundary edges exactly the two rows;
- `aux3d.out` if present: 25 levels from 0 to -1600, flat bottom;
- `fesom_ini` outputs if present: edge counts, `edges.out` = element sides, interior edges
  first, boundary edges = the wall chains, `edge_tri.out` holding elements and left/right sides
  (periodic), `nlvls.out` = `elvls.out` = 25;
- `--dist NP`: `dist_<NP>/rpart.out`, then `check_dist.py`'s checks of the edge files and every
  `dist_<NP>` list, with its unit-sphere positions taken at longitudes scaled by 360/L (the seam
  closes; orientation is unchanged).

meshom's nest-frame meshes have walls that leave the row inside the two frame strips (a chain of
frame edges up to 0.0693 deg off the row): check them with `--wall-tol 0.1`. The zonal-transition
mesh `ch385_zonal_off` has exact rows (default tolerance).

## partition.sh and partition.sbatch

```
partition.sh <meshdir> <NP> <cyclic_deg>          # on a compute node only
sbatch -o <project>/meshes/logs/f3p_%j.log tools/channel/partition.sbatch <plan file>
```

`partition.sh` writes `<meshdir>/ini_<NP>/namelist.config` and runs `fesom_ini` there
(`FESOM_INI`, default `/work/ab0995/a270126/projects/fesom3/builds/intel_dp/bin/fesom_ini`;
`env.sh intel` of the checkout holding the script):

```
&paths      MeshPath = '<meshdir>/' /
&geometry   cyclic_length = <cyclic_deg>, force_rotation = .false.,
            alphaEuler = 0.0, betaEuler = 0.0, gammaEuler = 0.0, use_depthfile = 'aux3d' /
&run_config use_cavity = .false. /
&machine    n_levels = 1, n_part = <NP> /
```

(groups in the order `fesom_ini` reads them, `mesh_part/src/fvom_init.F90:114-117`; keys in
`mesh_part/src/gen_modules_config.F90`). `fesom_ini` writes `dist_<NP>/` and, where absent, the
edge and level files into `<meshdir>`. It exits 0 also on errors: success = `Total time` in
`ini_<NP>/fesom_ini.log` and `dist_<NP>/rpart.out`. `partition.sh` refuses a missing
`aux3d.out`, an existing `dist_<NP>/` and edge/level files older than the mesh files; files from
an earlier NP of the same mesh (newer) are reused, as `fesom_ini` does.

`partition.sbatch` (job name `f3p`, partition `shared`, 1 CPU, 8 GB, 1 h, account ab0995,
`TMPDIR=/work/ab0995/a270126/tmp`) reads a plan file, one partition per line,
`<meshdir> <NP> <cyclic_deg> [check options]`, and runs `partition.sh` and then
`check_channel_mesh.py <meshdir> --cyclic-deg <L> --dist <NP> [options]` for each line.

The model needs the same geometry: the channel driver must read the mesh with
`read_mesh(..., 0, 0, 0, L, force_rotation=.false.)` and the same L as `fesom_ini`.

## Commands used for the toy setup's meshes (2026-11-30)

```bash
module load python3
T=/work/ab0995/a270126/projects/fesom3/worktrees/meshtools/tools/channel   # or tools/channel of the clone
M=/work/ab0995/a270126/projects/fesom3/meshes
A="--anchor-lat 29.9151593474 --lat-s 29.9151593474 --lat-n 44.9122610802 --cyclic-deg 40"
python3 $T/make_channel_mesh.py --dlon 1                     $A --out $M/uni_1deg
python3 $T/make_channel_mesh.py --dlon 0.25                  $A --out $M/uni_q4
python3 $T/make_channel_mesh.py --dlon 0.0833333333333333333 $A --out $M/uni_q12
for d in uni_1deg uni_q4 uni_q12 ch40_merid_off band_merid_off ch385_zonal_off; do
    python3 $T/add_vertical.py $M/$d
done
python3 $T/check_channel_mesh.py $M/uni_q4 --cyclic-deg 40                       # likewise the others:
python3 $T/check_channel_mesh.py $M/ch40_merid_off --cyclic-deg 40 --wall-tol 0.1
python3 $T/check_channel_mesh.py $M/band_merid_off --cyclic-deg 360 --wall-tol 0.1
python3 $T/check_channel_mesh.py $M/ch385_zonal_off --cyclic-deg 38.5
sbatch -o $M/logs/f3p_%j.log $T/partition.sbatch $M/jobs/f3p_plan1.txt
```

| mesh | period (deg) | nx x ny | nodes | elements | edges | wall edges | walls (N) |
|---|---:|---|---:|---:|---:|---:|---|
| `uni_1deg` | 40 | 40 x 20 | 800 | 760 | 1 560 | 80 | 29.9151593474 / 44.9122610802 |
| `uni_q4` | 40 | 160 x 77 | 12 320 | 12 160 | 24 480 | 320 | same |
| `uni_q12` | 40 | 480 x 229 | 109 920 | 109 440 | 219 360 | 960 | same |
| `ch40_merid_off` (meshom) | 40 | mixed, 304 triangles | 71 794 | 71 588 | 143 382 | 716 | rows as above, frame chains up to 0.0693 deg off |
| `band_merid_off` (meshom) | 360 | mixed, 304 triangles | 170 354 | 168 868 | 339 222 | 3 276 | as `ch40_merid_off` |
| `ch385_zonal_off` (meshom) | 38.5 | mixed, 308 triangles | 58 520 | 58 366 | 116 886 | 616 | exact rows 29.9151593474 / 44.9122610802 |

Each uniform mesh folder has a `meta.txt` (command, anchor, walls, spacing, counts); meshom's
folders keep meshom's `meta.txt`. Partitions (Slurm job 29393412, log `meshes/logs/f3p_29393412.log`,
plan `meshes/jobs/f3p_plan1.txt`): `dist_128/` in every folder, `dist_16/` in `uni_1deg`;
`fesom_ini`'s `edgenum.out` equals the counts above in every folder (the uniform ones as
predicted), its boundary edges are exactly the wall rows / chains, `nlvls.out` = `elvls.out` = 25
everywhere, and `check_channel_mesh.py --dist` passes on all seven partitions. Nodes per part:

| partition | nodes per part |
|---|---|
| `uni_1deg/dist_16` | 50 |
| `uni_1deg/dist_2` | 400 (job 29393438, plan `f3p_plan2.txt`) |
| `uni_1deg/dist_128` | 6-7 (a wiring test only: almost every node is a halo node) |
| `uni_q4/dist_16` | 769-771 (job 29393438) |
| `uni_q4/dist_128` | 96-97 |
| `uni_q12/dist_128` | 855-862 |
| `ch40_merid_off/dist_128` | 559-563 |
| `band_merid_off/dist_128` | 1326-1336 |
| `ch385_zonal_off/dist_128` | 456-458 |

A new meshom delivery (e.g. `ch40_merid_centroid`): `add_vertical.py`, `check_channel_mesh.py`
with its period (and `--wall-tol 0.1` for nest-frame walls), then a plan line for
`partition.sbatch`.
