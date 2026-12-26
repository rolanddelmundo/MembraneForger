# MembraneForger module map

All-atom protein/ligand complex (+ a bundled or own Martini 3 coarse-grained membrane) -> validated,
energy-minimized all-atom CHARMM36/GROMACS system.

```bash
python -m membraneforger --aa complex.pdb --orient-chain R --out output_directory     # bundled membrane
python -m membraneforger --aa prot-lig.pdb --cg system.gro --orient-chain R --out output_directory   # own frame
python -m membraneforger slice|backmap ...                 # the same run, stopped after that stage
python -m membraneforger solvate --membrane aa.pdb ...     # from an assembled protein + membrane PDB
```

| File | Role |
|---|---|
| `__main__.py` | `python -m membraneforger` and the `membraneforger` command: checks the requirements import, then `cli.main` |
| `cli.py` | command line (`build`, `check`, `slice`, `backmap`, `solvate`, `equilibration`; `split_command`), resource discovery |
| `preflight.py` | `--check`: inputs, programs and output directory reported in seconds, nothing built |
| `pipeline.py` | stage order, timing, fail-closed publication of `em.gro`; `Session.stop_after` ends the run after the slice gate (`write_slice_outputs`) or after gate 2 |
| `config.py` | CHARMM/GROMACS constants and the tunable `Settings` |
| `martini.py` | the Martini 3 classification layer and residue-name aliases |
| `validation.py` | input validation, input/stale-output protection |
| `orientation.py` | membrane orientation from the anchor chain(s): OPM exact reference or local PPM 3.0, one rigid transform for the whole complex, validation, `orientation_report.json` |
| `alignment.py` | sequence correspondence and rigid placement of the all-atom complex on its own CG frame (a free fit, or, after orientation, a rotation about z plus a translation that keeps the orientation) |
| `embedding.py` | placing the complex into a bundled membrane, `--dellipid`/`--addlipid` |
| `lipids.py` | the one table of lipid anchors (Martini bead / atomistic atom per species) used by slicing and every analysis |
| `slicing.py` | `BOX = auto`: PBC-aware, anchor-based, whole-lipid crop of the coarse-grained membrane to the complex plus a buffer (offset search, seam relaxation) before backmapping; also applies a `--box` x and y |
| `packing.py` | periodic Voronoi area per lipid, global and species APL, composition, equal-window distributions |
| `rdf.py` | lateral headgroup RDFs per leaflet and their comparison |
| `structure_metrics.py` | bilayer thickness, TM helix tilt and depth, Z-density profiles, core hydration, tail interdigitation |
| `trajectory.py` | convergence, S_CD order parameters, MSD and diffusion, K_A, leaflet tension (gates 3 and 4) |
| `qc.py` | the metric record and the PASS / WARNING / FAIL / INSUFFICIENT SAMPLING classification |
| `contacts.py` | force-field-aware contact validator and bond-crossing detector (gate 2 and the build's contact gates) |
| `stereo.py` | geometric stereochemistry checks: GM3 sugar stereocentres and ceramide trans bonds, SAPI25 inositol stereocentres |
| `membrane_report.py` | the staged validation of a build: slice gate, all-atom stages, `membrane_validation.md/.json`, figures |
| `equilibration.py` | `python -m membraneforger.equilibration`: gates 3 and 4 on a finished trajectory |
| `backmapping.py`, `mstool_worker.py` | membrane backmapping; the worker is the only file that imports mstool |
| `topology.py` | structure repair and CHARMM36 topology construction |
| `solvation.py` | box (`BOX = auto` around the bilayer midplane, or an opt-in user box), water, ions, index groups (`LIG`, the ligand heavy atoms, when there is a ligand) |
| `minimization.py` | EM (ligand heavy atoms frozen) and its validation, including the check that the frozen ligand did not move |
| `audit.py` | independent audit (own parsers, `grompp -maxwarn 0`, `gmx check`, `gmx energy`, geometry) |
| `reporting.py` | `run_manifest.json` |
| `visualization.py` | VMD + Tachyon stage renders (runs in a python that can import `vmd`) |
| `runtools.py`, `structio.py` | logging/subprocess wrapper, file readers and writers |
| `../examples/build_from_python.py`, `../slurm/examples/array_cases.sbatch` | use from Python, and a Slurm array template |
| `../examples/measure_tutorial_numbers.py`, `../examples/make_tutorial_figures.py` | re-measure the tutorial numbers on the bundled frames, and redraw the tutorial figures and tables from that output |
| `../mdp/` | equilibration and production mdp templates and `run_equilibration.sh` ([equilibration.md](equilibration.md)) |
| `tests/` | `python -m unittest discover -s membraneforger/tests -t .` from the repository root |

Requirements are in `pyproject.toml` (`pip install .`): Python >= 3.10 with numpy, scipy, networkx, pandas < 3, openmm and
mstool 0.3.9 or 0.3.10 (matplotlib optional, for the validation figures); GROMACS. Installation, example and outputs are
described in the top-level `README.md`.
