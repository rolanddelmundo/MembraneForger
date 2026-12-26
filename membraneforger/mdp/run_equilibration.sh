#!/bin/bash
# Equilibrate a MembraneForger build and prepare the production tpr.
#
#   bash membraneforger/mdp/run_equilibration.sh [--short] BUILD_DIR [GMX] [NTOMP]
#
# BUILD_DIR is the --out of a build that passed (em.gro, topol.top, index_ini.ndx). GMX is the GROMACS command (default
# gmx) and NTOMP the OpenMP threads (default 8). Extra mdrun options (for example "-nb gpu -pme gpu -bonded gpu") go in
# the environment variable MDRUN_FLAGS.
#
# Default: the 78 ns Nose-Hoover protocol of nose_hoover/ (310 K), the one the incretin production runs were equilibrated with.
# A restrained minimization (emr), NVT 0.5 ns with V-rescale, then NPT 77.5 ns with Nose-Hoover and Parrinello-Rahman:
#   npt 2.5 ns at 1 fs with 10000 kJ/mol/nm^2 on backbone, side chains and lipids; npt5k, npt4k, npt3k, npt2k, npt1k, 5 ns
#   each at 2 fs with 5000, 4000, 3000, 2000, 1000 kJ/mol/nm^2; npt0k 50 ns at 2 fs without restraints.
# The lipid dihedral restraints (DIHRES_FC 4.0) stay on through npt4k and are off from npt3k on.
# Production (md200_nh.mdp, 200 ns) is prepared from npt0k.gro and npt0k.cpt, as md200.tpr.
#
# --short: the 1.875 ns CHARMM-GUI-style schedule of this folder (step6.1 to step6.6, restrained to em.gro, V-rescale and
# C-rescale), production from step6.6 as step7_production.tpr.
#
# Every step starts from the structure the previous step wrote. The run leaves the step files (.gro, .cpt, .xtc, .edr, .log)
# in BUILD_DIR; a step whose .gro and finished .log already exist is skipped, so an interrupted run can be started again.
# A later rebuild into the same folder is refused by MembraneForger unless --overwrite --overwrite-restart is given, and
# never deletes these files. grompp runs with -maxwarn 0, except in
# npt3k, npt2k, npt1k and npt0k, which allow one warning: the define lines are those of the 65 runs and carry a macro that
# step does not use (-DDIHRES_FC without -DDIHRES, or -DLIG_CONSTRAINTS and -DFORCE), and grompp warns about an unused macro.
# See membraneforger/docs/equilibration.md for what each step does and how to grade the result.

set -euo pipefail

SHORT=0
if [ "${1:-}" = "--short" ]; then
    SHORT=1
    shift
fi
BUILD="${1:?usage: run_equilibration.sh [--short] BUILD_DIR [GMX] [NTOMP]}"
GMX="${2:-gmx}"
NTOMP="${3:-8}"
MDRUN_FLAGS="${MDRUN_FLAGS:-}"
MDP="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

cd "$BUILD"
for f in em.gro topol.top index_ini.ndx; do
    [ -f "$f" ] || { echo "ERROR: $BUILD has no $f: equilibrate a build that passed (its last log line says PASS)"; exit 1; }
done

finished() {   # a step is finished when its .gro and a log that ends with "Finished mdrun" exist
    [ -f "$1.gro" ] && [ -f "$1.log" ] && grep -q "^Finished mdrun" "$1.log"
}

run_step() {   # name  mdp-file  start.gro  checkpoint-or-empty  restraint-reference
    local name="$1" mdp="$2" start="$3" cpt="$4" ref="$5"
    if finished "$name"; then
        echo "== $name: already finished, skipped"
        return 0
    fi
    local maxwarn=0
    case "$name" in npt3k|npt2k|npt1k|npt0k) maxwarn=1 ;; esac   # one unused-macro warning, see the header
    echo "== $name ($(date '+%F %T'))"
    # shellcheck disable=SC2086
    $GMX grompp -f "$mdp" -c "$start" ${cpt:+-t "$cpt"} -r "$ref" -p topol.top -n index_ini.ndx \
        -o "$name.tpr" -po "${name}_mdout.mdp" -maxwarn "$maxwarn"
    # shellcheck disable=SC2086
    $GMX mdrun -deffnm "$name" -ntomp "$NTOMP" -cpt 5 $MDRUN_FLAGS
    grep -q "^Finished mdrun" "$name.log" || { echo "ERROR: $name did not finish"; exit 1; }
}

nojump_copy() {   # a restraint reference that follows the molecules through the periodic box: <step>.ref.gro from <step>.gro
    echo System | $GMX trjconv -f "$1.gro" -s emr.gro -pbc nojump -o "$1.ref.gro" > "$1.ref.log" 2>&1 \
        || { echo "ERROR: trjconv for $1.ref.gro failed, see $BUILD/$1.ref.log"; exit 1; }
}

if [ "$SHORT" = 1 ]; then
    previous=em.gro
    for step in 6.1 6.2 6.3 6.4 6.5 6.6; do
        name="step${step}_equilibration"
        run_step "$name" "$MDP/$name.mdp" "$previous" "" em.gro
        previous="$name.gro"
    done
    echo "== step7_production: grompp only ($(date '+%F %T'))"
    $GMX grompp -f "$MDP/step7_production.mdp" -c step6.6_equilibration.gro -t step6.6_equilibration.cpt \
        -p topol.top -n index_ini.ndx -o step7_production.tpr -po step7_production_mdout.mdp -maxwarn 0
    echo "equilibration done; start production with:"
    echo "    $GMX mdrun -deffnm step7_production -ntomp $NTOMP"
    exit 0
fi

NH="$MDP/nose_hoover"
run_step emr  "$NH/minim_2.mdp" em.gro  ""        em.gro
run_step nvt  "$NH/nvt.mdp"     emr.gro ""        emr.gro
run_step npt  "$NH/npt.mdp"     nvt.gro ""        emr.gro
previous=npt
for step in npt5k npt4k npt3k npt2k npt1k; do
    [ -f "$previous.ref.gro" ] || nojump_copy "$previous"
    run_step "$step" "$NH/$step.mdp" "$previous.gro" "$previous.cpt" "$previous.ref.gro"
    previous="$step"
done
run_step npt0k "$NH/npt0k.mdp" npt1k.gro npt1k.cpt npt1k.gro   # no restraints in this step; grompp still needs a reference

echo "== md200: grompp only ($(date '+%F %T'))"
$GMX grompp -f "$NH/md200_nh.mdp" -c npt0k.gro -t npt0k.cpt -p topol.top -n index_ini.ndx \
    -o md200.tpr -po md200_mdout.mdp -maxwarn 0
echo "equilibration done (78 ns); start production (200 ns) with:"
echo "    $GMX mdrun -deffnm md200 -ntomp $NTOMP"
