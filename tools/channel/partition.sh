#!/bin/bash
# partition.sh <meshdir> <NP> <cyclic_deg>
#
# Partitions a channel mesh for NP MPI ranks with fesom_ini (serial; METIS). Writes
# <meshdir>/ini_<NP>/namelist.config and runs fesom_ini in that folder. fesom_ini writes
# dist_<NP>/ and, where absent, edgenum.out, edges.out, edge_tri.out, elvls_raw.out,
# elvls.out, nlvls.out into <meshdir>; its log is <meshdir>/ini_<NP>/fesom_ini.log.
#
# namelist.config (groups in the order fesom_ini reads them, mesh_part/src/fvom_init.F90:114-117;
# keys and defaults in mesh_part/src/gen_modules_config.F90):
#   &paths      MeshPath = '<meshdir>/' (trailing slash needed)
#   &geometry   cyclic_length = <cyclic_deg> (degrees), force_rotation = .false.,
#               alphaEuler = betaEuler = gammaEuler = 0, use_depthfile = 'aux3d'
#   &run_config use_cavity = .false.
#   &machine    n_levels = 1, n_part = <NP>
#
# Run it on a compute node (a Slurm job: partition.sbatch), not on a login node.
# Refuses: a missing nod2d.out / elem2d.out / aux3d.out; an existing dist_<NP>/; edge or level
# files older than the mesh files (fesom_ini keeps existing ones: they would be stale).
# Edge and level files newer than the mesh files (from an earlier NP of the same mesh) are kept.
# fesom_ini exits 0 also on errors: success here = "Total time" in its log and
# dist_<NP>/rpart.out written; exit status 1 otherwise.
#
# Environment: FESOM_INI (default: the project's builds/intel_dp/bin/fesom_ini),
#              FESOM3_SRC (checkout whose env.sh is sourced; default: the one holding this script).
set -u

usage() { sed -n '2p' "$0" | sed 's/^# /usage: /'; exit 2; }
[ $# -eq 3 ] || usage
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
src=${FESOM3_SRC:-$(cd "$here/../.." && pwd)}
ini=${FESOM_INI:-/work/ab0995/a270126/projects/fesom3/builds/intel_dp/bin/fesom_ini}
meshdir=$(readlink -f "$1") || { echo "partition.sh: no folder $1" >&2; exit 1; }
np=$2
cyc=$3

die() { echo "partition.sh: $*" >&2; exit 1; }
[[ $np =~ ^[0-9]+$ ]] && [ "$np" -ge 2 ] || die "NP must be an integer >= 2 (fesom_ini cannot write dist_1)"
[[ $cyc =~ ^[0-9]+([.][0-9]+)?$ ]] || die "cyclic_deg must be a positive number (degrees), got '$cyc'"
[ -x "$ini" ] || die "fesom_ini not found or not executable: $ini"
[ -f "$src/env.sh" ] || die "no env.sh in $src (set FESOM3_SRC)"
for f in nod2d.out elem2d.out aux3d.out; do
    [ -s "$meshdir/$f" ] || die "$meshdir/$f missing (aux3d.out: run add_vertical.py first)"
done
[ -e "$meshdir/dist_$np" ] && die "$meshdir/dist_$np exists: delete it by hand to re-partition"
for f in edges.out edge_tri.out edgenum.out nlvls.out elvls.out elvls_raw.out; do
    [ -e "$meshdir/$f" ] || continue
    for g in nod2d.out elem2d.out aux3d.out; do
        [ "$meshdir/$f" -ot "$meshdir/$g" ] && \
            die "$meshdir/$f is older than $g: stale fesom_ini output (fesom_ini keeps it); delete the edge and level files and dist_* by hand"
    done
done

work=$meshdir/ini_$np
mkdir -p "$work" || die "cannot create $work"
cat > "$work/namelist.config" <<EOF
&paths
MeshPath = '$meshdir/'
/
&geometry
cyclic_length = $cyc
force_rotation = .false.
alphaEuler = 0.0
betaEuler = 0.0
gammaEuler = 0.0
use_depthfile = 'aux3d'
/
&run_config
use_cavity = .false.
/
&machine
n_levels = 1
n_part = $np
/
EOF

# shellcheck disable=SC1091
source "$src/env.sh" intel > /dev/null || die "env.sh failed"
ulimit -s unlimited 2> /dev/null || true

echo "partition.sh: $meshdir NP=$np cyclic_length=$cyc fesom_ini=$ini host=$(hostname) $(date '+%F %T')"
cd "$work" || die "cannot cd to $work"
t0=$(date +%s)
"$ini" > fesom_ini.log 2>&1
rc=$?
t1=$(date +%s)
if grep -q 'Total time' fesom_ini.log && [ -s "$meshdir/dist_$np/rpart.out" ]; then
    echo "partition.sh: OK in $((t1 - t0)) s (fesom_ini rc $rc); edgenum.out: $(tr -s ' \n' ' ' < "$meshdir/edgenum.out")"
    grep -iE 'warning|error' fesom_ini.log | sed 's/\x1b\[[0-9;]*m//g' | head -5
    exit 0
fi
echo "partition.sh: FAILED (fesom_ini rc $rc, no 'Total time' or no dist_$np/rpart.out); log tail:" >&2
sed 's/\x1b\[[0-9;]*m//g' fesom_ini.log | tail -20 >&2
exit 1
