# Doc drift and code findings

This page lists places where the human docs (README.md, IMPLEMENTATION.md, TESTING.md, docs/LESSONS.md,
docs/HANDOFF.md) or comments in the code and scripts disagree with the code, and, at the end, a few
code problems found while writing the agent guide. It was checked against commit `e47c045` on 2026-11-30.
Line numbers are from that commit; search for the quoted text or the subroutine if they have moved. When an item is fixed upstream, delete it here. The guide itself starts
at [AGENTS.md](../../AGENTS.md).

## Doc drift found

Places where a doc or comment and the code disagree, checked against the code on 2026-11-30. The
code is right in each case. "drv" = `src/drivers/fesom_lifecycle_native_mr.F90`.

**README.md**

1. `:373` (§5): pi is the default mesh when `FESOM3_MESH_DIR` is unset. The production, conserve and
   icgather drivers default to CORE2 (drv:205-207, `fesom_conserve.F90:170`, `fesom_icgather.F90:48`).
2. `:277` and drv:31: the mesh dir "must contain `dist_<NP>/`". At 1 rank nothing under `dist_*` is
   read (`set_partition`, `src/infra/mod_partitioning.F90:79-80, 86-109`).
3. `:268-271` and IMPLEMENTATION.md:283: the env block at the top of the driver is "the authoritative
   list". The driver reads 42 `FESOM3_*` names over drv:205-321 and 722-948; about 30 more are read
   in library modules ([config.md](config.md)).
4. `:261-266`: the presence-switch note misses `FESOM3_KPP_NONLCL`, `FESOM3_MESHDIAG`,
   `FESOM3_IC_EXTRAP_DET`, `FESOM3_CONSERVE_ICE` (drv:298, 927; `oce_initial_state.F90:521`;
   `fesom_conserve.F90:248`).
5. `:279-298`: the variable table lacks `FESOM3_RESTART_IN`, `_RESTART_KEEP`, `_NAMELIST_IO`,
   `_MESHDIAG(_OUT)`, `_TIMING(_EVERY)`, `_KPP_NONLCL`, `_SALT_ANOMALY`, `_CHL_FILE`,
   `_ATMFLUX_CHECK`, `_CHUNK_*`, `_N_WRITERS`, `_COMPRESSOR`, `_FILESPLIT`, `_VEC_FRAME`,
   `_FORCING_PERSIST`, `_GIT`.
6. `:295`: `FESOM3_OUTPUT_EVERY` is "the step cadence". It is used only when no `namelist.io` is found
   (drv:944-962).
7. `:333-336`: a resume checkpoint is found "under that directory" (`FESOM3_RESTART`). The code looks
   under `FESOM3_RESTART_IN`, default the folder of `FESOM_DUMP_FILE`, else `./` (drv:738-747, 762;
   `mod_clock.F90:106`).
8. `:402-406`: `fesom.mesh.diag.zarr` sits in the output dir. It is written only with
   `FESOM3_MESHDIAG`, to `FESOM3_MESHDIAG_OUT`, default `./` (drv:925-934).
9. `:419-420`: element lon/lat are in the mesh-diag store. They are not
   (`src/io/mod_io_meshdiag.F90:94-133`); they are in element output and restart stores
   (`mod_io_coords.F90:51`).
10. `:434-439` (§7) and IMPLEMENTATION.md:86-102 (§2): 105 files, 72 library modules, oce 28, step 2,
    drivers 33. `src/` has 109 files: 75 library modules, oce 30, step 3 (`mod_step_oce_rk3.F90`),
    drivers 34.

**IMPLEMENTATION.md**

11. `:301-304` (§9): the schematic step sequence omits `compute_shear2`, the slope producers
    (`sw_alpha_beta`, `compute_sigma_xy`, `compute_neutral_slope`) and the GM calls
    (`src/step/mod_step_oce.F90:181-302`). The SE replacement block is described in the next
    paragraph (`IMPLEMENTATION.md:307-308`).
12. `:325-326`: field output has consolidated metadata. Field and restart stores have no
    `.zmetadata` (`mod_io_means.F90:528-529`); only the mesh-diag store does (`mod_io_meshdiag.F90:256`).
13. `:474-476`: the area array "stays 2-D". `area`/`areasvol` are 1-D (`src/types/mod_mesh.F90:165-166`);
    the comments at `mod_mesh_areas.F90:473, 492-497` say the same old thing.
14. `:503-505` (also `mod_mesh.F90:141-144`, `mod_mesh_read.F90:378-381`): three unguarded divides at
    `oce_ale.F90:88, :377` and `oce_pressure_bv.F90:310`. The lines moved; only `smooth_nod`
    (`oce_pressure_bv.F90:369`) still divides by a wet-element sum.
15. `:792-793`: RK3 "AB stores are still written, never read". `restart_read` reads every registered
    store (`mod_io_restart.F90:1028-1039`); RK3 does not use them.

**TESTING.md**

16. `:22, :113, :164, :565, :599`: 176/177 ctest cases; docs/HANDOFF.md:732 says 153.
    `test/CMakeLists.txt` registers 222 (hand count, [testing.md](testing.md) §1.2).
17. `:92` and `tools/dump_diff.py:15`: `--threshold T`. The parser accepts only `--threshold=T`
    (`dump_diff.py:233-235`); with a space the call prints usage and exits 2.
18. `:224-227` (§6a): `run_conserve_pi.sh` runs zstar np 1/2, zstar+Redi and linfs. The script runs
    about 67 configurations, including np 8, SE and RK3 (`tools/run_conserve_pi.sh:135-430`).
19. `:186-191`: the retired list misses oracle gates (`run_evp_gate_core2`, `run_forcing_gate`,
    `run_step(dyn)_gate_multirank`, `run_tke_replay_gate_core2`, `run_kppinit_oracle`, the
    `run_*dump*.sh` runners). `:208` lists `run_meshdiag_gate.sh` as current, but it compares with
    FESOM2 output (`tools/run_meshdiag_gate.sh:16`).
20. `:481-483`: `zarr_diff.py --meshdiag` checks against the FESOM2 oracle. That gate is retired;
    `check_meshdiag.py` replaces it (`fesom_meshdiagdump.F90:6-9`).
21. `:204`: `fesom_cutoff_conserve_pi_w` at ranks "1, 2". It is one ctest case whose script runs both
    (`test/CMakeLists.txt:526`).

**docs/LESSONS.md and docs/HANDOFF.md**

22. L5 (`LESSONS.md:113-114`): edge orientation on the analytic mesh is not FESOM2's. `build_edges`
    now puts `edge_tri(1)` left of the edge, as `fesom_ini` does (`mod_mesh_analytic.F90:200-258`).
23. L69 (`LESSONS.md:2832`): `read_com` has no guard. It has `check_pe_count`
    (`mod_partitioning.F90:245-270`).
24. L36 (`LESSONS.md:1534`): never add a component to `t_mesh`. Later components were added
    (`elem_w`, `edge_len`; `mod_mesh.F90:225, 234-235`). Whether L36 still applies is unverified.
25. `HANDOFF.md:576-651`: line pointers moved: `read_elem_line` :122 → 132, `enforce_cw_orientation`
    :228 → 238, `open_depth_file` :169 → 179, `mod_partitioning.F90:125` → 137,
    `mod_part_bounds.F90:53` → 52.

**Comments in code and scripts**

26. `configure.sh:4`: `--precision dp|sp`. `configure.sh:37` also accepts `hp`.
27. drv:40: `FESOM3_NSTEPS` default 3. Unset, the driver runs `clock_nsteps` of 2 years
    (drv:731-736, 796).
28. `fesom_conserve.F90:36` lists `zlevel` as a value of `FESOM3_WHICH_ALE`. zlevel is not ported and
    no driver checks the value (README §4).
29. `mod_config.F90:2-3`, `mod_param_phys.F90:2-3`: values are "populated once by `read_config()` /
    `read_param_phys()`". Only `test/test_params.F90` calls them. `mod_config.F90:22`: the run unit
    takes "y, d, s"; `clock_nsteps` also takes `m` (`mod_clock.F90:247-275`).
30. `mod_step_oce.F90:7`, `oce_ale.F90:28`: cite `tools/run_step_gate.sh` / `run_pressure_gate.sh` as
    the gate. Both are retired FESOM2-oracle gates (TESTING.md §6).
31. `mod_io_restart.F90:773-775`: "fesom.clock". The file is `<runid>.clock` = `test1.clock`
    (`mod_config.F90:16`, `mod_clock.F90:205`).
32. `mod_partit.F90:54`: `part` is a "global owner map (nod2D)". It holds cumulative node counts per
    rank, size npes+1 (`mod_partitioning.F90:155-166`).
33. `config/namelist.io:27-29`: "known names" lists node fields only. `register_output_var` also takes
    `u`, `v`, `Av`, `bolus_u` (drv:1366-1384).
34. `fesom_conserve.F90:31`: "drift is judged by `tools/run_conserve_pi.sh`" is imprecise about where
    the verdict is made: the script supplies the tolerance (`tools/run_conserve_pi.sh:137`) and the
    driver enforces it with `FESOM3_CONSERVE_TOL` (`fesom_conserve.F90:639-654`). Without the
    variable the driver only reports.

## Code findings (not doc drift)

Problems in the code itself, found while reading it (not run, not fixed).

1. **A resume looks under `FESOM3_RESTART_IN`, not `FESOM3_RESTART`.** `restart_resolve_latest` and
   `clock_init` use `RestartInPath` (`src/drivers/fesom_lifecycle_native_mr.F90:738-747, 762-766`;
   `src/infra/mod_clock.F90:106`), which defaults to the folder of `FESOM_DUMP_FILE`, else `./`.
   Consequence: a run that sets only `FESOM3_RESTART` silently cold-starts unless it runs inside that
   folder.
2. **Field output stores restart from zero on a resume.** `mod_io_means` keeps no restart state;
   the first write of a period calls `open_field_store` → `def_field_store` → `zarr_create_store`
   (`src/io/mod_io_means.F90:790, 814, 896`), which defines the store again with an empty time axis,
   and the running means start from zero (read from the code, not run). Consequence: a resumed run
   overwrites the previous segment's records of the current year (or month) and its first mean
   covers only the resumed part (the output state starts closed with record
   index zero, `mod_io_means.F90:124-135, 772-779`).
3. **`fesom_conserve` does not check `FESOM3_MOMADV_OPT`.** It reads the value without a range check
   (`src/drivers/fesom_conserve.F90:211-213`), while `compute_vel_rhs` calls an advection routine only
   for 1 or 2 (`src/oce/oce_dyn_velrhs.F90:157-161`). Consequence: any other value runs the gate with
   no momentum advection and no message; the production driver stops instead
   (`fesom_lifecycle_native_mr.F90:258-259`).
4. **22 pi-mesh ctests fail, not disable, without the mesh.** The plain `add_fesom_test` cases of
   `test_partit`, `test_halo`, `test_mesh`, `test_vinv`, `test_muscl_onthefly`, `test_ivertvisc`,
   `test_wsplit`, `test_wimpl_tra`, `test_bottom` (`test/CMakeLists.txt:12-33`), `test_minlayers_np1`
   (:474) and `test_shared_elem_np1` (:486) have no `require_files`. Consequence: on a machine without
   the pi mesh path, ctest reports 22 failures that are a missing file, not a bug
   (from a static audit of the registrations: the failures were not run, and a usable
   `FESOM3_MESH_DIR` in the environment can change the outcome for some cases).
5. **`assert_bottom_invariant` detects and stops per rank.** Each rank checks its own owned nodes
   and stops with a rank-local `error stop 1` (`src/mesh/mod_mesh_read.F90:386-396`), while
   `assert_min_layers` first sums the bad count over all ranks with `allreduce_sum` and then stops on
   every rank (:363-369). Consequence: at np > 1 only the ranks that own a bad node report and stop;
   what the other ranks do then depends on the MPI launcher (the
   rank-local detection and stop are certain; a hang is not claimed).
6. **A checkpoint and its clock are published separately, and a resume does not compare them.** At a
   checkpoint the production driver calls `restart_write` (which ends by pointing `restart.latest` at
   the new folder) and then, on rank 0, `clock_finish` (`src/drivers/fesom_lifecycle_native_mr.F90:1148-1149`).
   A resume reads the two independently: `clock_init` the `.clock`, `restart_read` the folder named by
   `restart.latest`, and `restart_read` compares only the seconds of the day, as a warning
   (`src/io/mod_io_restart.F90:1011-1017`). Consequence: a launch killed between the two calls leaves
   the new state with the previous clock; at yearly checkpoints both have 0 s, so the next launch
   resumes one year early in model time without a message, and its outputs and later checkpoints carry
   the wrong dates. The channel driver inherited the
   sequence; `fesom_channel` now stops on such a mismatch (`check_clock_vs_checkpoint`,
   [channel.md](channel.md) section 1 item 7). The production driver is unchanged
   (from the code; not reproduced with the production driver).
   The same seconds-only comparison also warns falsely: on every resume from an end-of-day checkpoint
   (`fesom.YYYY.DDD.86400`) `restart_read` prints `[restart] WARN: checkpoint time_sec= 8.6400000000000000E+04
   differs from clock time_sec= 0.0000000000000000E+00 (continuing)` (`mod_io_restart.F90:1011-1017`), because it compares the checkpoint's raw seconds with the clock after
   `clock_init` has turned 86400 s of day d into 0 s of day d+1. Seen in every V9 split run of the
   channel driver; the production driver prints it too. Harmless, but it teaches readers to
   ignore the one warning meant for the case above.
