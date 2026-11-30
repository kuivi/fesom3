# I/O: input files, Zarr output, mesh diagnostics, restart

This page shows where FESOM3 reads its input (mesh, initial conditions, forcing), how it writes field
output (hand-rolled Zarr v2, partition-independent), what the mesh-diagnostics store holds, how
checkpoints are written, found and read back, where dumps, step diagnostics and timers come from, and the
minimal steps to add an output variable or a restart field. All I/O of a production run is wired in
`src/drivers/fesom_lifecycle_native_mr.F90` ("the driver" below; it reads the `FESOM3_*` variables unless
another file is named). Lines drift: search for the subroutine name.

## Map

| File | Role |
|---|---|
| `src/io/mod_io_netcdf.F90`, `src/oce/oce_initial_state.F90` | netCDF read wrapper; T/S initial conditions (`do_ic3d`) |
| `src/forcing/mod_forcing_read.F90`, `mod_forcing_other.F90` | atmospheric forcing (read, interpolation, rollover); `read_other_NetCDF` (runoff, SSS, chl) |
| `src/io/mod_io_zarr.F90`, `mod_io_decomp.F90`, `mod_io_coords.F90` | Zarr v2 writer/reader; partition <-> writer ranks in global-id order; lon/lat embedding |
| `src/io/mod_io_means.F90`, `mod_io_meshdiag.F90` | field output (registration, mean/snapshot, cadence); `fesom.mesh.diag.zarr` |
| `src/io/mod_io_restart.F90`, `mod_io_posix.F90` | checkpoint write/read; `bind(C)` rename/fsync/rmtree/listdir |

## 1. Input

**Mesh.** `FESOM3_MESH_DIR` (default the Levante path `/pool/data/AWICM/FESOM2/MESHES_FESOM2.1/core2`,
driver:205) must contain `dist_<NP>/` at NP > 1; at 1 rank `set_partition` builds the partition itself
and reads no `dist_*` folder (`src/infra/mod_partitioning.F90:79-109`). `set_partition` + `read_mesh` at
driver:341. See `docs/agents/mesh.md`.

**Initial conditions.** `FESOM3_IC_FILE` (default the Levante file
`/pool/data/AWICM/FESOM2/INITIAL/phc3.0/phc3.0_winter.nc`, driver:208). The driver fills the IC config
(driver:461-469: variables `salt` then `temp`, in-situ temperature converted to potential, cyclic
longitude) and calls `do_ic3d` (`src/oce/oce_initial_state.F90:534`): real64 cube, bilinear in the
horizontal, linear onto `Z_3d_n`, land holes filled by `extrap_nod3D`, which depends on the decomposition.
`FESOM3_IC_EXTRAP_DET` (presence) selects `extrap_nod3D_det`, the same on every `dist_<NP>`;
`FESOM3_IC_EXTRAP_TOL` sets its tolerance (`ic3d_extrap_from_env`, :517).

**Forcing.**

| Variable | Default | Effect |
|---|---|---|
| `FESOM3_FORCING` | `CORE2` | `JRA55` = gregorian with leap years, cold start year 1958; else CORE2 NCAR, `noleap`, 1948 (driver:722, 776) |
| `FESOM3_FORCING_DIR` | none: the run stops | directory of the yearly atmosphere files (driver:803) |
| `FESOM3_RUNOFF_FILE` | Levante `/pool/data/AWICM/FESOM2/FORCING/JRA55-do-v1.4.0/CORE2_runoff.nc` | variable `Foxx_o_roff`, record 1, read once, /1000 (driver:860) |
| `FESOM3_SSS_FILE` | Levante `.../JRA55-do-v1.4.0/PHC2_salx.nc` | variable `SALT`, monthly (driver:863) |
| `FESOM3_CHL_FILE` | Levante `/pool/data/AWICM/FESOM2/FORCING/Sweeney/Sweeney_2005.nc` | variable `chl`, monthly; only with `FESOM3_SW_PENE` and `FESOM3_CHL_SWEENEY` (driver:877) |
| `FESOM3_FORCING_PERSIST` | on | `0` = reopen the file and read both bracket slices at each crossing (A/B only; `forcing_getcoeffld`) |

File names are `<FESOM3_FORCING_DIR>/<base>.<YYYY>.nc` (driver:817-840, `forcing_read_grid`). JRA55: base =
variable = `uas vas huss rsds rlds tas prra prsn` (days since 1900-01-01, records at interval start,
shifted to mid-points: `tmid=0`). CORE2, base (variable): `u_10` (U_10_MOD), `v_10` (V_10_MOD), `q_10`
(Q_10_MOD), `ncar_rad` (SWDN_MOD, LWDN_MOD), `t_10` (T_10_MOD), `ncar_precip` (RAIN, SNOW). Slots: 1-2
wind, 3 humidity, 4 SW, 5 LW, 6 Tair (-273.15), 7 rain, 8 snow (/1000) (`compute_native_forcing`, driver:1425).

- **Time interpolation.** `forcing_getcoeffld` (`mod_forcing_read.F90:362`) binary-searches the model
  Julian day `rdate` (real64 in every build) in the time axis, reads the two bracketing real32 slices,
  interpolates bilinearly to each node and stores `coef_a`/`coef_b`; `forcing_timeinterp` (:523) evaluates
  `rdate*coef_a + coef_b` (single precision: point-slope form). Do not "simplify" it (header :14-21).
  `forcing_sbc_do` (:557), every step, refreshes the coefficients when `rdate` passes the bracket end;
  wind coefficients are rotated g2r (`forcing_rotate_wind`).
- **Year rollover.** On `yearnew /= yearold`, `forcing_sbc_do` re-reads every field's grid and time axis
  from the next year's file and resets the bracket (:572-592; the reset fixes an out-of-bounds read when
  leaving a leap year).
- **Monthly climatologies.** `roll_monthly_clim` (driver:1462) re-reads SSS (and chl) for the next month at
  the last step of each month and at step 1.
- **Partition independence.** Every rank opens the files, reads whole global slices and interpolates to
  its own owned+halo nodes (`frc%nnod = nNodL`, driver:812); no exchange. `read_other_NetCDF` does the same.
- **netCDF.** `mod_io_netcdf.F90` accepts `LON/lon`, `LAT/lat`, `TIME/time`, reads slices as real32 (the
  on-disk type) and axes as real64; any error stops (`nc_check`). FESOM3 writes no netCDF.

## 2. Field output (Zarr)

### Switches and `namelist.io`

Output is on only with `FESOM3_OUTPUT=<dir>` (driver:936-972). The driver then reads `namelist.io` from
`FESOM3_NAMELIST_IO`, default `./namelist.io` in the working directory (`means_read_namelist`,
`mod_io_means.F90:184`; example `config/namelist.io`):

- `&nml_general` (optional): `n_writers` (0 = min(npes, nchunks)), `chunk_time` (1), `chunk_vert` (0 = full
  depth), `chunk_horiz` (500000), `compressor` (`none`|`lz4`), `filesplit_freq` (`y`|`m`), `vec_frame`
  (`geographic`|`native`); `io_listsize` is accepted and ignored.
- `&nml_list` (required when the file exists; a parse error stops): `io_list` rows
  `'<id>', <freq>, '<unit y|m|d|h|s>', <precision 4|8>, '<mean|snap>'`.
- No file: `register_default_outputs` (driver:1392): ssh, sst, sss, a_ice, m_ice, m_snow, temp, salt, w,
  unod/vnod, u/v, Av (+ bolus_u/v with GM), float32 snapshots every `FESOM3_OUTPUT_EVERY` steps (default
  1). `FESOM3_OUTPUT_EVERY` is ignored when `namelist.io` exists.

`means_init` (:221) lets the environment override the namelist: `FESOM3_N_WRITERS`, `FESOM3_CHUNK_HORIZ`,
`FESOM3_CHUNK_TIME`, `FESOM3_CHUNK_VERT`, `FESOM3_COMPRESSOR`, `FESOM3_FILESPLIT`, `FESOM3_VEC_FRAME`.
`N_WRITERS`, `CHUNK_HORIZ`, `CHUNK_VERT` and `COMPRESSOR` also drive restart stores (section 4).

Known ids (`register_output_var`, driver:1317): `ssh sst sss a_ice m_ice m_snow` (node 2-D), `temp salt`
(node 3-D layers `nz1`), `w` (node levels `nz`), `unod` (the unod/vnod pair; a `vnod` row is a no-op), `u`
(element u/v pair), `Av` (element levels), `bolus_u` (pair, only with `FESOM3_FER_GM`). Unknown ids are
skipped with a warning. sss/salt are written absolute even with `FESOM3_SALT_ANOMALY`.

### Stores

One store per variable per period: `<FESOM3_OUTPUT>/<var>.fesom.<YYYY>.zarr`, or `.<YYYY>_<MM>.zarr` with
filesplit `m` (`open_field_store`, :790; the clock's year/month at the period's first write). A vector
pair gives two stores. Contents (`def_field_store`, :874):

- data `(time, nod2|elem)` or `(time, nz1|nz, nod2|elem)`, `<f4` (default) or `<f8`, with `long_name`,
  `units`, `standard_name`, `cell_methods` (`time: mean`/`time: point`), `coordinates`; group
  `Conventions: CF-1.8`.
- `time` float64 `seconds since <YYYY>-01-01 00:00:00`, calendar `noleap` (CORE2) / `gregorian` (JRA55),
  value `(daynew-1)*86400 + timenew` at the write; `lon`/`lat` float64 geographic degrees; `nz` = -zbar or
  `nz1` = -Z, positive down.
- 2-D data has `fill_value: null`; 3-D cells below `nlevels` hold 9.969e36 (`NC_FILL_DOUBLE`, :74), NaN in xarray.
- No `.zmetadata` (only the mesh-diag store is consolidated). Each record rewrites `.zarray` (shape[0]+1,
  `finish_record`, :683); `chunk_time > 1` read-modify-writes the partial time chunk.

**Mean vs snapshot, cadence.** Every step the driver calls `means_accumulate` (:444, :471) for each
registered field (mean = sum in the output precision: float32 for `<f4` in double precision, real64 in a
single-precision build; snapshot = overwrite), then `means_output` (:508). Per field `event_due` (:844)
decides: `y`/`m` = last step of the year/month, `d` = end of a day with `mod(daynew,freq)==0`, `h` = `timenew`
a multiple of 3600*freq, `s` = `mod(istep,freq)==0`. A due field is divided by its count, written, reset.
Only the clock decides, so all ranks agree (the write is collective).

**Vectors.** `means_define_vector3d`/`_elem` link two fields; at write time the summed pair is rotated r2g
(`vector_r2g`) at the rotated node or element-centroid coordinates when `vec_frame` is `geographic`
(default), then divided (`write_vec_pair`, :626). `native` keeps the rotated-mesh components.

**Writer stack.**
- `mod_io_zarr.F90`: `.zgroup`/`.zattrs`/`.zarray` JSON, C-order chunks (Fortran arrays packed transposed:
  the last Zarr dimension varies fastest), `.` separator, little-endian `<f4/<f8/<i4`, the last chunk padded
  with the fill value (header :1-23). Codec `none` or `lz4` in numcodecs framing (`write_chunk_bytes`,
  :468); lz4 exists only if CMake found liblz4 and defined `HAVE_LZ4` (`CMakeLists.txt:70-90, 114-117`),
  else an lz4 request stops. `mkdir` is bound with `bind(C)`: never use `execute_command_line` (a fork
  after `MPI_Init` segfaults on Levante, :34-36).
- `mod_io_decomp.F90`: `decomp_init` (:95) splits N entities into chunks of C (clamped to N), block-assigns
  chunks to `n_writers` ranks and builds the plan once; `decomp_redistribute` (interface :58) moves owned
  values to the writers' canonical buffers with one `MPI_Alltoallv`; `decomp_gather` (:71) is the inverse
  (restart read); `decomp_init_entity` (:175) takes node/element/edge lists from `partit` (identity at 1
  rank). No rank-0 gather; stores are byte-identical at any rank count. Rank 0 creates the store and
  defines arrays, barrier, then writers write chunks. A shared element (owned by 2-3 ranks) keeps the
  highest rank's copy (last write wins; `mod_shared_elem.F90` header).
- `mod_io_coords.F90`: `io_coords_compute` (:51) gives node lon/lat from `geo_coord_nod2D`, element lon/lat
  from `elem_center` (area-weighted, cyclic-wrapped rotated centroid, then r2g) and `nlevels` for the 3-D
  mask; `io_coords_put` (:110) writes them.

### Adding an output variable

1. Register: add `case ('myvar')` to `register_output_var` (driver:1317) calling `means_define_node2d`,
   `_node3d`, `_elem2d`, `_elem3d`, `_vector3d` or `_vector3d_elem` (`mod_io_means.F90:340-423`) with name,
   long name, units, `on_full_levels` for 3-D (`.false.` = nl-1 layers `nz1`, `.true.` = nl levels `nz`)
   and `precision=prec, mean=ismean, freq=fr, unit=un`. Model: `case ('Av')`, driver:1371.
2. Optional: the same call in `register_default_outputs` (driver:1392).
3. Accumulate: in the `if (do_output)` block (driver:1111-1133), before `means_output`, add
   `if (means_has(oio,'myvar')) call means_accumulate(oio,'myvar', <owned slice>)` with `(1:nNodO)` /
   `(1:nElemO)` for 2-D, `(1:nl-1, 1:nNodO)` for layers, `(1:nl, 1:nNodO)` for levels. There is no size
   check: a shorter slice reads out of bounds.
4. Add a `namelist.io` row; ids have at most 15 characters (`t_io_entry`, :92), at most 128 fields (`MEANS_MAXF`).
5. Check with `tools/run_output_gate.sh` / `tools/zarr_diff.py --output` (TESTING.md §8).

**Trap: output across a restart.** `mod_io_means` keeps no restart state: a resumed run re-creates the
current period's store at its first write (shape 0, record 0), overwriting the previous segment's records,
and means restart from zero (read from the code, not run). Use a new `FESOM3_OUTPUT` per segment or end
segments on a period boundary.

## 3. The mesh-diag store `fesom.mesh.diag.zarr`

Written once, after setup and before the time loop, when `FESOM3_MESHDIAG` is non-empty; path
`FESOM3_MESHDIAG_OUT`, default `./fesom.mesh.diag.zarr` in the working directory, not under
`FESOM3_OUTPUT` (driver:925-934). Standalone: `src/drivers/fesom_meshdiagdump.F90` (`FESOM3_MESH_DIR`,
`FESOM3_MESHDIAG_OUT`, `FESOM3_CHUNK_HORIZ`, `FESOM3_N_WRITERS`; it sets `zbar_e_bot = zbar(nlevels)`).
`meshdiag_write` (`mod_io_meshdiag.F90:49`) writes a UGRID-1.0 group with topology variable `fesom_mesh`:

| Dims | Arrays |
|---|---|
| `nod2` | `lon`, `lat` (geographic deg), `nlevels_nod2D`, `nod_in_elem2D_num`, `nod_part`, `zbar_n_bottom` |
| `elem` | `elem_area`, `nlevels`, `elem_part`, `zbar_e_bottom` |
| `(n4, elem)` | `face_nodes`, `face_edges`, `face_links`, `gradient_sca_x`, `gradient_sca_y` |
| `(n2, edg_n)`, `(n4, edg_n)` | `edge_nodes`, `edge_face_links`; `edge_cross_dxdy` |
| `(nz, nod2)` | `nod_area`: the 1-D vertex area copied over the wet levels, 0 elsewhere |
| `(N, nod2)` | `nod_in_elem2D` (N = global max adjacency, unused slots 0) |
| `nz`, `nz1` | level / layer depths, positive down |

- Connectivity holds 1-based **global** ids (`start_index 1`), so the store is partition-independent
  (FESOM2 writes local ids in face_edges/face_links); only `nod_part`/`elem_part` (writing rank) differ.
- Face columns follow the model slot order (clockwise; edge k joins vertices k and k+1). A triangle's 4th
  column is the fill value: `face_nodes`/`face_edges` -1, `face_links` -999 (also a missing neighbour),
  gradient coefficient 0. `edge_face_links` has -999 in slot 2 of a boundary edge but no declared fill.
  xarray returns filled integer arrays as float with NaN; use `mask_and_scale=False`.
- No element lon/lat here: the cyclic-wrapped element centroids are in element output and restart stores.
- Consolidated (`.zmetadata`, :256).

`tools/check_meshdiag.py <mesh_dir> <work_dir> <fesom_meshdiagdump> <np[,np...]> [launcher]` runs the
driver per np and checks shapes, fill values, `face_nodes` against `elem2d.out`, `face_edges` against
`edge_nodes`, mutual `face_links`, gradient sums, and equality across np (standard library only, so
uncompressed stores only); ctest `meshdiag_*` (`test/CMakeLists.txt:188`).

## 4. Restart / checkpoint

```
<FESOM3_RESTART>/
  restart.latest                  one line: the folder name of the newest complete checkpoint
  test1.clock                     <runid>.clock, written by clock_finish after each checkpoint
  fesom.<YYYY>.<DDD>.<SSSSS>/     one immutable checkpoint (SSSSS = seconds of the day)
    checkpoint.json
    eta_n.zarr  u.zarr  temp.zarr ...   one snapshot store per registered field
```

`runid` is `test1` (`src/params/mod_config.F90:16`; the driver keeps it). A field store
(`restart_write_field`, `mod_io_restart.F90:835`) holds `(nod2|elem)` or `(nz1|nz|nstiff, nod2|elem)`, no
time dimension, `<f8` (the carry `<f4`), no fill, and the lon/lat/depth coordinates of output stores.
`checkpoint.json` (`write_checkpoint_json`, :1260), one key per line: `format_version` (1), `year`, `day`,
`time_sec`, `globalstep`, `fesom_git` (`$FESOM3_GIT` or `unknown`), `npes_wrote`, and `"time_scheme": "rk3"`
only from an RK3 run (absent = AB2); the reader is line-based (`read_checkpoint_json`, :1189). At the last
step of a year the tag is `fesom.<Y+1>.001.00000` (driver:1144-1147).

**Atomic write** (`restart_write`, :659): rank 0 removes a stale `fesom.<tag>.tmp/` and recreates it;
barrier; writers write their stores into it, rank 0 writes `checkpoint.json`; barrier; rank 0 fsyncs,
renames `.tmp` to the final name, fsyncs the parent, writes `restart.latest.tmp` and renames it onto
`restart.latest` (`update_restart_latest`, :708), then prunes (`restart_prune`, :727): `FESOM3_RESTART_KEEP=N`
keeps the newest N folders (0 = all), never the one just published; errors only warn.
`restart_resolve_latest` (:803) follows `restart.latest` (the folder must hold `checkpoint.json`) and
never scans, so stray `.tmp` folders are ignored and never pruned. File operations use `mod_io_posix.F90`
(libc via `bind(C)`, no fork; `posix_listdir` hard-codes the glibc x86-64 `dirent` offset, :38).

**Registered fields** (`restart_register_state`, :352; 27 stores in the default CORE2 run):

| Group | Stores |
|---|---|
| node 2-D | `eta_n`, `d_eta` (CG initial guess), `hbar` (MP), `ssh_rhs_old`, `area`, `hice`, `hsnow`, `uice`, `vice`, `t_skin` |
| node 3-D `nz1` | `hnode` (WP_full), `temp`, `temp_AB`, `temp_M1`, `salt`, `salt_AB`, `salt_M1` (`_M2` with tracer AB order 3; names from `tracer_name`) |
| node 3-D `nz` | `w`, `w_expl`, `w_impl`; `tke` with mix_scheme 5 (TKE) |
| element | `u`, `v` (halo ELEM), `urhs_AB`, `vrhs_AB` (`nz1`; `urhs_AB3`/`vrhs_AB3` with AB order 3); `sigma11`, `sigma12`, `sigma22` (2-D EVP stress) |
| `FESOM3_SSH_SE=1` | `se_eta1`, `se_eta2` (node); `se_ubt{0,1,2}_{u,v}` (element, ELEM); `se_sbar_old_{u,v}` (element, NONE): 10 stores |
| `FESOM3_RK3=1` without SE | `rk3_ubold_u`, `rk3_ubold_v` (element; may be absent) |
| zstar + `FESOM3_RESTART_ZSTAR_EXACT=1` | `ssh_stiff` (`(nstiff, nod2)` float64: slot 0 diagonal, then off-diagonals by ascending global column), `dhe` (element 2-D) |
| single precision | `carry_t`, `carry_s` (float32 tracer carry, owned nodes; may be absent) |

At most `RESTART_MAXF = 64` stores. An external JAX port reads and writes the same stores (module
header): do not rename them.

**Read** (`restart_read`, :975): resolve `restart.latest`, check the SE and zstar-exact preconditions, warn
(not stop) if `time_sec` differs from the clock, then per field `restart_read_field` (:1059): writers read
their chunks, `decomp_gather` returns owned values, `restart_halo_exchange_field` (:1136) rebuilds the halo
with the variant the consumer needs: NODE (`exchange_nod`, node default), ELEM (`exchange_elem`), ELEM_FULL
(rank-1 only), NONE (owned-only consumers; element default). A missing store stops unless `may_be_absent`.
The reader builds chunk handles from the current `FESOM3_CHUNK_HORIZ`, `FESOM3_CHUNK_VERT` and
`FESOM3_COMPRESSOR`, not from the store's `.zarray`: keep them equal for the writing and the reading run (a
change stops with a chunk size mismatch). The rank count and `FESOM3_N_WRITERS` may change.

| Variable | Effect |
|---|---|
| `FESOM3_RESTART=<dir>` | turns the restart machinery on (`do_restart`, driver:752-754): registers the state; checkpoints and `<runid>.clock` go there |
| `FESOM3_RESTART_IN=<dir>` | where a launch looks for `restart.latest` and `<runid>.clock` (`RestartInPath`); default the directory of `FESOM_DUMP_FILE`, else `./` (driver:738-747). It does not turn restarts on: without `FESOM3_RESTART` no checkpoint is looked up (driver:762-766). Set it to the `FESOM3_RESTART` directory, as the gate scripts do (`tools/run_restart_lifecycle.sh:44`) |
| `FESOM3_RESTART_LENGTH`, `_UNIT` | cadence, default `1` `y`; units `y m d h s off`; the last step always writes (`restart_due`, driver:1288) |
| `FESOM3_RESTART_KEEP` | keep-N prune (`restart_init`, :212) |
| `FESOM3_RESTART_ZSTAR_EXACT` | `1` on, `0`/unset off, other values stop (:216); set it for the writing and the reading run |
| `FESOM3_CHUNK_HORIZ`, `_CHUNK_VERT`, `_N_WRITERS`, `_COMPRESSOR` | environment only: `namelist.io` does not apply to restarts (`restart_init` without arguments, driver:1003) |

**To write checkpoints and resume, a run must set both** `FESOM3_RESTART=<dir>` and
`FESOM3_RESTART_IN=<dir>` (the same directory) **and create it before the cold start**
(`mkdir -p <dir>`, as `tools/run_restart_lifecycle.sh:31-32` does). The cold start writes
`<RestartInPath>test1.clock` with `status='replace'` and no `iostat` before anything creates the
directory (driver:783-788), so a missing directory stops the run at startup. This write happens on
every launch without a checkpoint, also with `FESOM3_RESTART` unset (then into `./` by default).

**Cold start vs resume** (driver):
1. `FESOM3_RESTART` set: `restart_mode` = a complete checkpoint resolves under `RestartInPath` (driver:762).
2. Cold: rank 0 writes `<RestartInPath><runid>.clock` with two equal lines from `FESOM3_START_CLOCK`
   (driver:783). Resume: that write is skipped and `clock_init` (driver:794, `src/infra/mod_clock.F90:92`)
   reads the previous segment's two different lines, so `r_restart` is set.
3. After the whole cold init (incl. `rk3_init`, `se_init`): `restart_init`, `tracer_carry_alloc`,
   `stiff_full_seed` (zstar exact), `restart_register_state` (driver:1002-1006). If `r_restart`: the SSH
   preconditioner from the cold matrix (zstar exact), `restart_read`, the zstar geometry rebuild
   (`hnode_new = hnode`, `update_thickness_ale`), `se_cold_resume` for a checkpoint without SE state, the
   `time_scheme` check (`rk3_cold_ab_start`), the salt-anomaly conversion (driver:1009-1060).
4. AB2 guard: `step_oce` gets `lfirst = (n == 1) .and. (cold_ab .or. .not. r_restart)` (driver:1102): a
   resumed AB2 run blends with the restored `uv_rhsAB`; `cold_ab` forces the Euler first step when AB2
   resumes an RK3 checkpoint or an AB2 SE run resumes a checkpoint without SE state.
5. Writes: each step after `means_output` if `restart_due(n)`, then `clock_finish` (driver:1142-1157); an
   end-of-run safety net at driver:1219-1229.

**Known limits.** (a) zstar without `FESOM3_RESTART_ZSTAR_EXACT=1` does not resume exactly (stiffness values,
`dhe` and preconditioner start cold; the geometry is always rebuilt); with the switch on, a checkpoint
without `ssh_stiff`/`dhe` stops the run; under linfs the switch is ignored. (b) SI to SE is detected (no
`se_eta1.zarr`: cold rings); SE to SI is not: the `se_*` stores are silently ignored. (c) M and chi
(`FESOM3_SE_M`, `FESOM3_SE_CHI`) are not stored: keep them fixed in a chain. (d) The physics configuration is
not stored or checked; a store the new configuration needs but the checkpoint lacks (e.g. `tke` after
switching TKE on) stops the read (from the code). (e) Another rank count restores the state exactly, but
the continuation is not bitwise (CG reductions). Details: IMPLEMENTATION.md §10, §14 and §15 "Restart";
TESTING.md §8.

**Adding a prognostic field to the restart set.** The set is every array a step reads before it writes
it, of any kind: setup objects a step modifies (the SSH matrix), lagged values (`dhe`), geometry read
before it is rebuilt, caches frozen at first use (the preconditioner), real64 (`WP_full`) arrays whose kind
the I/O path must keep, and arrays allocated lazily inside the step (LESSONS L78, L79).
1. In `restart_register_state`: `p2 => <array>` (or `p3`), then `call restart_register_field(R, '<name>',
   '<units>', DECOMP_NODE|DECOMP_ELEM, p2d=p2 | p3d=p3, on_full_levels=..., halo=...)`; MP 2-D or WP_full
   3-D arrays use `restart_register_field_mp` (:268). Models: `t_skin` (node 2-D), `rk3_ubold_u` (optional).
2. Pick the halo variant of the field's consumer (above). Element values must agree over the owners of a
   shared element: the store keeps one copy.
3. If older checkpoints lack the store, set `R%f(R%nf)%may_be_absent = .true.` after the call.
4. The array must be allocated before driver:1006; allocate lazy arrays there (as `tracer_carry_alloc`).
5. Rebuild derived state after `restart_read` in the driver (as `update_thickness_ale`) instead of storing it.
6. Gate straight N steps against K + (N-K) resumed with the option on (`tools/run_restart_gate_core2.sh`,
   `run_restart_gate_zstar.sh`, `run_restart_gate_multirank.sh`); skip each restored piece once (L78).

## 5. Dumps, step diagnostics, timers

- **Dumps** (`src/infra/mod_dump.F90`): gid-keyed per-substep records in the FESOM2 shim format,
  `int32 step | int32 substep_id | int32 probe_gid | int32 nlevels | char[24] name | real64 values[nlevels]`,
  one file per rank `<prefix>.<mype:05d>`. `FESOM_DUMP_FILE` (nodes), `FESOM_DUMP_FILE_ELEM` (elements),
  `FESOM_DUMP_MAXSTEPS` (default 10), `FESOM_DUMP_ALL` (every owned entity, not the 5 probes),
  `FESOM_DUMP_MINSTEP`; probe gids and `DUMP_SUBSTEP_*` ids at :30-55. Compare with `tools/dump_diff.py`
  (TESTING.md §3). The directory of `FESOM_DUMP_FILE` is also the default `RestartInPath`.
  `mod_geom_dump.F90` and `mod_advhor_dump.F90` serve the geometry and advection gate drivers.
- **`mod_binary_arrays.F90`**: behind the `write(unformatted)` bindings of `t_mesh`, `t_partit`, `t_dyn`,
  `t_tracer` (`mod_mesh.F90:195-198`); used by `test/test_types.F90`, by no driver (grep).
- **`FESOM3_STEP_DIAG`** is a presence switch: `FESOM3_STEP_DIAG=0` also turns it on (driver:303). Rank 0
  prints `fesom_lifecycle_native_mr: step N  max|eta|= ... Smax= divsum= dUV= dAB= dsig=`, a `CFL_z step`
  line and under zstar a `salt step` line (driver:1170-1215), at the cost of extra collectives.
  `tools/run_cutout_short.sh` reads fields of the step line: append, do not reorder.
- **Timers** (`src/infra/mod_timer.F90`): `timer_start`/`timer_stop` with `TMR_*` ids (:26-48);
  `timer_report` (:111, collective) prints mean/min/max per component at the end (`FINAL`, driver:1237) and
  every `FESOM3_TIMING_EVERY` steps (driver:1163); `FESOM3_TIMING=0` silences it.

## 6. I/O tests and further reading

ctest `test_io_decomp`, `test_io_decomp_gather`, `test_io_posix`, `test_io_means` (namelist), `meshdiag_*`;
`tools/run_zarrsmoke.sh`, `run_output_gate.sh`, `tools/check_meshdiag.py` (behind the `meshdiag_*` cases),
`run_restart{smoke,state,roundtrip,crash}.sh`, `run_restart_gate_*`. `tools/run_meshdiag_gate.sh` is a retired
FESOM2-oracle gate (`src/drivers/fesom_meshdiagdump.F90:7-10`). README.md §4 "Restart", §6; IMPLEMENTATION.md §10; TESTING.md §8; docs/HANDOFF.md
"Output format changes"; docs/LESSONS.md L73, L78, L79.
