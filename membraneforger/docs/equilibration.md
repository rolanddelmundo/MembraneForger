# Equilibrating a build

`em.gro` is minimized, not equilibrated. Equilibrate it before production. The default is a 78 ns Nose-Hoover protocol
(the files in `membraneforger/mdp/nose_hoover/`); the option `--short` runs the 1.875 ns CHARMM-GUI-style schedule
(`step6.1` to `step6.6`) instead. Both work with a build's files as they are.

## In one command

```bash
bash membraneforger/mdp/run_equilibration.sh my_build            # 78 ns protocol; gmx on PATH, 8 threads
bash membraneforger/mdp/run_equilibration.sh my_build gmx_mpi 16
bash membraneforger/mdp/run_equilibration.sh --short my_build    # 1.875 ns schedule
MDRUN_FLAGS="-nb gpu -pme gpu -bonded gpu" bash membraneforger/mdp/run_equilibration.sh my_build
```

The script runs the steps below in `my_build/`, writes `md200.tpr` (`--short`: `step7_production.tpr`) and prints the
`mdrun` command for it. `MDRUN_FLAGS` holds extra `mdrun` options, such as GPU flags. A step whose `.gro` and finished
`.log` exist is skipped, so an interrupted run can be started again. `grompp` runs with `-maxwarn 0`, except in `npt3k`, `npt2k`, `npt1k` and `npt0k`, which allow one warning (see below).
The path above is for a clone. After `pip install`, use
`bash "$(python -c 'import membraneforger, os; print(os.path.dirname(membraneforger.__file__))')/mdp/run_equilibration.sh" my_build`.
On a cluster, load your GROMACS module first or pass the command as the second argument.

## The 78 ns protocol (default)

| Step | Ensemble | dt (fs) | Length | `POSRES_FC_BB`, `_SC`, `_LIPID` | `DIHRES_FC` | Restraint reference |
|---|---|---|---|---|---|---|
| `emr` | restrained minimization | - | up to 500000 steps | 10000 | 4.0 | `em.gro` |
| `nvt` | NVT, V-rescale, velocities generated | 1 | 0.5 ns | 10000 | 4.0 | `emr.gro` |
| `npt` | NPT | 1 | 2.5 ns | 10000 | 4.0 | `emr.gro` |
| `npt5k` | NPT | 2 | 5 ns | 5000 | 4.0 | `npt` (no-jump copy) |
| `npt4k` | NPT | 2 | 5 ns | 4000 | 4.0 | `npt5k` (no-jump copy) |
| `npt3k` | NPT | 2 | 5 ns | 3000 | off | `npt4k` (no-jump copy) |
| `npt2k` | NPT | 2 | 5 ns | 2000 | off | `npt3k` (no-jump copy) |
| `npt1k` | NPT | 2 | 5 ns | 1000 | off | `npt2k` (no-jump copy) |
| `npt0k` | NPT, no restraints | 2 | 50 ns | - | - | `npt1k.gro` (not used) |

That is the minimization and eight MD steps, 78.0 ns in all: the first 28 ns are restrained, the last 50 ns are not.
Force constants are in kJ mol^-1 nm^-2 (positions) and kJ mol^-1 rad^-2 (dihedrals). Temperature 310 K, V-rescale in
`nvt` (`tau_t` 0.1 ps), Nose-Hoover (`tau_t` 0.5 ps) and Parrinello-Rahman (`tau_p` 5.0 ps, semi-isotropic, 1 bar) from
`npt` on. The three coupling groups are the index groups of `index_ini.ndx`: `Protein_LIG`, `MEMB` and `SOL_ION`.
Change `ref_t` and `gen_temp` in every file to simulate at another temperature.

Production is `nose_hoover/md200_nh.mdp` (200 ns, 2 fs, no restraints), prepared as `md200.tpr` from `npt0k.gro` and
`npt0k.cpt`; the script prints the `mdrun` command.

These files carry the settings of the 65 incretin runs, including their `define` lines. All 65 runs (13 systems, 5 runs
each, on Apollo) completed this protocol with these settings, apart from a different random seed for the starting
velocities in each run, and finished every step, 78.0 ns in all. Four steps (`npt3k`, `npt2k`, `npt1k`, `npt0k`) define a
macro that the step does not use (`-DDIHRES_FC` without `-DDIHRES`, or `-DLIG_CONSTRAINTS` and `-DFORCE`), for which `grompp`
gives one warning that `run_equilibration.sh` allows. Over the last 50 ns of `npt0k` the
mean temperature was 310.000 K (65 runs, 309.998 to 310.002 K) and the mean pressure 0.96 bar (0.76 to 1.13 bar).
With these files, the default chain was run on a GLP1R_MGLP build for 2,000 steps per step (about 2 to 4 ps), ending with `grompp` for `md200.tpr`: `grompp` gave no warning in `emr` to `npt4k` and the one unused-macro warning in each of `npt3k` to `npt0k`. The `--short` schedule was not rerun with these files.

## The short schedule (`--short`)

| Step | Ensemble | dt (fs) | Length | `POSRES_FC_BB` | `POSRES_FC_SC` | `POSRES_FC_LIPID` | `DIHRES_FC` |
|---|---|---|---|---|---|---|---|
| 6.1 | NVT, velocities generated | 1 | 125 ps | 4000 | 2000 | 1000 | 1000 |
| 6.2 | NVT | 1 | 125 ps | 2000 | 1000 | 400 | 400 |
| 6.3 | NPT semi-isotropic | 1 | 125 ps | 1000 | 500 | 400 | 200 |
| 6.4 | NPT | 2 | 500 ps | 500 | 200 | 200 | 200 |
| 6.5 | NPT | 2 | 500 ps | 200 | 50 | 40 | 100 |
| 6.6 | NPT | 2 | 500 ps | 50 | 0 | 0 | 0 |
| 7 | NPT, no restraints | 2 | 100 ns in the template | - | - | - | - |

Force constants are in kJ mol^-1 nm^-2 (positions) and kJ mol^-1 rad^-2 (dihedrals). Steps 6.1 to 6.6 are restrained to
`em.gro`; step 7 is `step7_production.mdp`. Temperature 310 K with
v-rescale (Nose-Hoover in production), pressure 1 bar semi-isotropic with C-rescale (Parrinello-Rahman in production),
CHARMM36 non-bonded settings (1.2 nm force-switched LJ from 1.0 nm, PME), `h-bonds` constraints. The three coupling
groups are the index groups of `index_ini.ndx`: `Protein_LIG`, `MEMB` and `SOL_ION`. Change `ref_t` and `gen-temp` in
every file to simulate at another temperature.

## The restraint switches

The topology a build writes declares four position-restraint macros (`topol.top` defines them as 0 when nothing sets
them) and includes the restraint rows under `#ifdef POSRES`; the lipid topologies carry their CHARMM-GUI dihedral
restraints under `#ifdef DIHRES`. The mdp `define` line sets them:

| Macro | Restrains | Where it comes from |
|---|---|---|
| `POSRES_FC_BB` | protein backbone heavy atoms (N, CA, C, O and the cap atoms), and every heavy atom of a ligand | `toppar/posre_PRO*.itp`, `toppar/posre_<LIGAND>.itp` (a ligand whose `.itp` brought its own block uses the same macro) |
| `POSRES_FC_SC` | protein side-chain heavy atoms | `toppar/posre_PRO*.itp` |
| `POSRES_FC_LIPID` | lipid heavy atoms | `toppar/posre_<LIPID>.itp`, for lipids that came without a restraint block |
| `DIHRES` / `DIHRES_FC` | lipid dihedral restraints: ring chairs, double bonds, the GM3 and PSM amides, inositol | `[ dihedral_restraints ]` of the lipid `.itp` files |
| `BBDIHRES` | the EM-only backbone phi/psi restraints of `--backbone-restraints` | **never define it in MD**; the templates do not |
| `POSRES_FC_LIG` | nothing (kept at 0 for topologies of earlier releases) | - |

Ligand heavy atoms were frozen in the two minimizations (`freezegrps = LIG` in `int/em.mdp`). The templates do not
freeze anything: the ligand follows the backbone schedule through `POSRES_FC_BB`, so it relaxes gently with the
protein. If you write your own mdp files, keep `-DPOSRES` with the four force constants and `-DDIHRES -DDIHRES_FC=...`
in the equilibration steps, and leave every define out of production.

## Checking the result

A later rebuild into the same folder is refused once the equilibration `.cpt` or `.xtc` files exist, unless
`--overwrite --overwrite-restart` is given; MembraneForger never deletes them.

`python -m membraneforger.equilibration` grades the equilibrated system (box convergence, area per lipid, thickness,
core hydration, TM helix tilt, lateral diffusion, area compressibility) from the energy file and evenly spaced frames:

```bash
cd my_build        # the commands use the production output of the default run; for --short, use step7_production.*
echo "Box-X Box-Y Box-Z" | gmx energy -f md200.edr -o box.xvg
gmx trjconv -s md200.tpr -f md200.xtc -o frame.gro -sep -pbc mol -dt 1000   # one frame per ns
python -m membraneforger.equilibration --out . --energy box.xvg --frames frame*.gro --temperature 310
```

The report is `equilibration_validation.md`; the [tutorial](validation/integrity.md#59-gates-3-and-4-equilibration-and-equilibrium-properties)
explains what each record measures and its thresholds. The box z shrank by 1.4 to 1.6 nm over the six
short steps ([Advanced options](advanced.md#choosing-z-pad-nm)); this was measured on those steps only, not on the 78 ns
protocol. With that shrinkage the default 2.25 nm water padding left about 2.7 nm between periodic images of the solute,
which the report checks.
