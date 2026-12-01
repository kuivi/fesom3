#!/bin/bash
#SBATCH --job-name=f3c
#SBATCH --account=ab0995
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=128
#SBATCH --hint=nomultithread
#SBATCH --mem=0
#SBATCH --time=08:00:00
#SBATCH --output=/work/ab0995/a270126/projects/fesom3/runs/f3c_%j.log
#
# One run of the channel toy setup (driver fesom_channel; agent guide docs/agents/channel.md) on one node.
#
#   sbatch [--time=HH:MM:SS] tools/channel/run_channel.sbatch <experiment> <mesh_dir> <momadv 1|2> [np]
#
#   <experiment>  run folder name: /work/ab0995/a270126/projects/fesom3/runs/<experiment>/ (may contain
#                 a subfolder, e.g. set2/q4_m1)
#   <mesh_dir>    channel mesh folder with dist_<np>/ (tools/channel/partition.sh)
#   <momadv>      FESOM3_MOMADV_OPT: 1 = vector invariant, 2 = flux form
#   [np]          MPI ranks, default 128 (one compute node)
#
# The block below sets every knob of the channel setup to its default; export a FESOM3_* variable
# before sbatch to override it (sbatch passes the environment; run_config.txt records the result).
# Two defaults of this template differ from the driver's built-in ones: FESOM3_RVO_UPWIND = 0 (the
# vector-invariant form without upwinding; the driver's default 1.0 is the FESOM3 production value)
# and FESOM3_VISC_CAP = 1/128 (the option-7 coefficient capped at len/(128 dt); the driver's default 0
# is off). Both only change a run's physics when exported here; the binary run by hand keeps its own.
# Restart: checkpoints every FESOM3_RESTART_LENGTH FESOM3_RESTART_UNIT into <run>/restart (created
# here). Submitting the same experiment again RESUMES from the newest checkpoint: the driver
# continues the clock and writes the output of the new launch into out_means_r<tag>/,
# out_snap_r<tag>/ and run_config_r<tag>.txt. Run length: FESOM3_RUN_LENGTH x FESOM3_RUN_UNIT from
# the clock of the launch (a resumed launch runs another full length unless FESOM3_NSTEPS is set).
# The Slurm log goes to runs/f3c_<jobid>.log and is copied to <run>/ at the end.
set -u
P=/work/ab0995/a270126/projects/fesom3
export TMPDIR=/scratch/a/a270126/tmp; mkdir -p "$TMPDIR"
[ $# -ge 3 ] || { echo "usage: sbatch run_channel.sbatch <experiment> <mesh_dir> <momadv 1|2> [np]"; exit 2; }
EXP=$1; MESH=$(readlink -f "$2"); MOMADV=$3; NP=${4:-128}
# the build to run: default = the build of the current cd-driver tree (update this line whenever a
# change to the driver is built into a new folder); FESOM3_CHANNEL_BIN overrides it
BIN=${FESOM3_CHANNEL_BIN:-$P/builds/intel_dp_drv4/bin/fesom_channel}
SRC=${FESOM3_CHANNEL_SRC:-$P/worktrees/driver}                         # its source (env.sh, git)
RUN=$P/runs/$EXP
GIT=/sw/spack-levante/git-2.50.1-nrsgo3/bin/git
[ -x "$BIN" ] || { echo "no executable $BIN"; exit 2; }
[ "$NP" -eq 1 ] || [ -d "$MESH/dist_$NP" ] || { echo "no $MESH/dist_$NP"; exit 2; }
mkdir -p "$RUN/restart"

source "$SRC/env.sh" intel
ulimit -s unlimited

# ---- run --------------------------------------------------------------------------------------
export FESOM3_MESH_DIR=$MESH
export FESOM3_MOMADV_OPT=$MOMADV
export FESOM3_CHANNEL_RUN_DIR=$RUN
export FESOM3_GIT=${FESOM3_GIT:-$($GIT -C "$SRC" describe --always --dirty 2> /dev/null || echo unknown)}
# ---- geometry and time ----------------------------------------------------------------------
export FESOM3_CYCLIC_DEG=${FESOM3_CYCLIC_DEG:-40}
export FESOM3_CHANNEL_LAT_S=${FESOM3_CHANNEL_LAT_S:-29.9151593474}
export FESOM3_CHANNEL_LAT_N=${FESOM3_CHANNEL_LAT_N:-44.9122610802}
export FESOM3_STEP_PER_DAY=${FESOM3_STEP_PER_DAY:-144}
export FESOM3_START_CLOCK=${FESOM3_START_CLOCK:-"0 1 1"}
export FESOM3_RUN_LENGTH=${FESOM3_RUN_LENGTH:-5}
export FESOM3_RUN_UNIT=${FESOM3_RUN_UNIT:-y}
export FESOM3_WHICH_ALE=${FESOM3_WHICH_ALE:-linfs}
# ---- physics --------------------------------------------------------------------------------
export FESOM3_RVO_UPWIND=${FESOM3_RVO_UPWIND:-0}             # driver default 1.0 (production)
export FESOM3_EOS=${FESOM3_EOS:-linear}
export FESOM3_EOS_ALPHA=${FESOM3_EOS_ALPHA:-2.5e-4}
export FESOM3_EOS_BETA=${FESOM3_EOS_BETA:-0}
export FESOM3_EOS_TREF=${FESOM3_EOS_TREF:-20}
export FESOM3_EOS_SREF=${FESOM3_EOS_SREF:-35}
export FESOM3_CHANNEL_T0=${FESOM3_CHANNEL_T0:-20}
export FESOM3_CHANNEL_T0Y=${FESOM3_CHANNEL_T0Y:--0.5e-5}
export FESOM3_CHANNEL_T0Z=${FESOM3_CHANNEL_T0Z:-8e-3}
export FESOM3_CHANNEL_S0=${FESOM3_CHANNEL_S0:-35}
export FESOM3_CHANNEL_PERT_AMP=${FESOM3_CHANNEL_PERT_AMP:-0.05}
export FESOM3_CHANNEL_PERT_K=${FESOM3_CHANNEL_PERT_K:-10}
export FESOM3_CHANNEL_RELAX=${FESOM3_CHANNEL_RELAX:-1}
export FESOM3_CHANNEL_RELAX_DAYS=${FESOM3_CHANNEL_RELAX_DAYS:-3}
export FESOM3_CHANNEL_RELAX_DEG=${FESOM3_CHANNEL_RELAX_DEG:-1.5}
export FESOM3_CD=${FESOM3_CD:-0.001}
export FESOM3_VISC_GAMMA0=${FESOM3_VISC_GAMMA0:-0.003}
export FESOM3_VISC_GAMMA1=${FESOM3_VISC_GAMMA1:-0.1}
export FESOM3_VISC_GAMMA2=${FESOM3_VISC_GAMMA2:-0.285}
export FESOM3_VISC_CAP=${FESOM3_VISC_CAP:-0.0078125}         # 1/128; driver default 0 (off)
export FESOM3_MIX_PP=${FESOM3_MIX_PP:-0.01}
export FESOM3_A_VER=${FESOM3_A_VER:-1e-4}
export FESOM3_K_VER=${FESOM3_K_VER:-1e-5}
export FESOM3_INSTABMIX_KV=${FESOM3_INSTABMIX_KV:-0.1}
export FESOM3_SSH_PRECOND=${FESOM3_SSH_PRECOND:-jacobi}
export FESOM3_SSH_SOLTOL=${FESOM3_SSH_SOLTOL:-1e-5}
# not used by the channel runs (AB2 + CG SSH solve): a leftover setting would change the scheme
unset FESOM3_RK3 FESOM3_SSH_SE
# ---- output and restart ---------------------------------------------------------------------
# moments (yearly, float64) and snapshots (5-daily, float32): the driver's built-in lists; point
# FESOM3_NAMELIST_IO_MEANS / _SNAP at a namelist.io to change them
export FESOM3_RESTART=$RUN/restart
export FESOM3_RESTART_IN=$RUN/restart
export FESOM3_RESTART_LENGTH=${FESOM3_RESTART_LENGTH:-1}
export FESOM3_RESTART_UNIT=${FESOM3_RESTART_UNIT:-y}

echo "run_channel: $EXP  mesh $MESH  momadv $MOMADV  np $NP  bin $BIN  git $FESOM3_GIT  host $(hostname)  $(date '+%F %T')"
cd "$RUN" || exit 2
mpirun --mca pml ob1 --mca btl self,vader --mca btl_vader_single_copy_mechanism none \
       -np "$NP" "$BIN" >> "$RUN/run.log" 2>&1
rc=$?
echo "run_channel: rc=$rc  $(date '+%F %T')"
tail -n 5 "$RUN/run.log"
[ -n "${SLURM_JOB_ID:-}" ] && cp "$P/runs/f3c_${SLURM_JOB_ID}.log" "$RUN/" 2> /dev/null
exit $rc
