#!/bin/bash
#SBATCH --job-name=f3p
#SBATCH --account=ab0995
#SBATCH --partition=shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#
# Partition channel meshes with fesom_ini and check each result, one plan line at a time.
#   sbatch -o <project>/meshes/logs/f3p_%j.log tools/channel/partition.sbatch <plan file>
# Plan file: one line per partition, "<meshdir> <NP> <cyclic_deg> [check options]", e.g.
#   /work/.../meshes/uni_q4          128 40
#   /work/.../meshes/ch40_merid_off  128 40 --wall-tol 0.1
# (# comments and blank lines skipped). Per line: partition.sh <meshdir> <NP> <cyclic_deg>, then
#   check_channel_mesh.py <meshdir> --cyclic-deg <cyclic_deg> --dist <NP> [check options].
# The job continues after a failed line and exits 1 if any line failed; the last log line is
# "partition.sbatch: <n> lines, <k> failed".
set -u
export TMPDIR=/scratch/a/a270126/tmp; mkdir -p "$TMPDIR"
[ $# -eq 1 ] && [ -f "$1" ] || { echo "usage: sbatch -o <log> partition.sbatch <plan file>"; exit 2; }
plan=$(readlink -f "$1")
# sbatch runs a spooled copy of this script: find the tools folder from the job's command
tools=${CHANNEL_TOOLS:-}
if [ -z "$tools" ]; then
    cmd=$(scontrol show job "${SLURM_JOB_ID:-0}" 2> /dev/null | sed -n 's/^ *Command=\([^ ]*\).*/\1/p')
    tools=$(dirname "$(readlink -f "${cmd:-$0}")")
fi
[ -x "$tools/partition.sh" ] || { echo "partition.sbatch: no partition.sh in '$tools' (set CHANNEL_TOOLS)"; exit 2; }

if ! type module > /dev/null 2>&1; then
    for f in /usr/share/Modules/init/bash /etc/profile.d/modules.sh; do
        # shellcheck disable=SC1090
        [ -f "$f" ] && source "$f" && break
    done
fi
module load python3 > /dev/null 2>&1
export PYTHONNOUSERSITE=1          # the module's numpy + scipy (tools/mesh/check_dist.py needs scipy)

echo "partition.sbatch: plan $plan, tools $tools, host $(hostname), $(date '+%F %T')"
n=0; nfail=0
while read -r meshdir np cyc opts; do
    case "$meshdir" in ''|'#'*) continue ;; esac
    n=$((n + 1))
    echo; echo "######## $meshdir NP=$np cyclic=$cyc ${opts:-}"
    if bash "$tools/partition.sh" "$meshdir" "$np" "$cyc" < /dev/null; then
        # shellcheck disable=SC2086
        out=$(python3 "$tools/check_channel_mesh.py" "$meshdir" --cyclic-deg "$cyc" --dist "$np" \
              ${opts:-} < /dev/null 2>&1)
        st=$?
        printf '%s\n' "$out" | grep -vE '^  ok: '
        [ "$st" -eq 0 ] || { echo "!!!!!!!! check FAILED: $meshdir NP=$np"; nfail=$((nfail + 1)); }
    else
        echo "!!!!!!!! partition FAILED: $meshdir NP=$np"; nfail=$((nfail + 1))
    fi
done < "$plan"
echo; echo "partition.sbatch: $n lines, $nfail failed  $(date '+%F %T')"
[ "$nfail" -eq 0 ]
