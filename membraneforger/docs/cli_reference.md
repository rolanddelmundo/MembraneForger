# Command-line reference

After `pip install .`, `membraneforger` and `python -m membraneforger` are the same command:

```bash
membraneforger [build|check|slice|backmap|solvate|equilibration] --aa complex.pdb --orient-chain R --nterm-side out --out my_build
```

## Commands

The command word comes first and the options after it; every command takes the same options, and a command line without
a command word is a `build`, so earlier command lines still work.

| Command | What runs | Result |
|---|---|---|
| `build` (default) | the whole pipeline: orient, grade the frame, embed, slice and its gate, backmap and gate 2, topology, box, water, ions, minimization, audit | `em.gro`, `topol.top`, `toppar/`, `index_ini.ndx`, the reports |
| `check` | the pre-flight of a build, in seconds, nothing written (the same as `--check`) | OK/WARN/FAIL/INFO lines, `CHECK PASS` or `CHECK FAIL` |
| `slice` | up to and including the slice gate | `slice_cg.gro` (the cut Martini 3 membrane, Martini names, in the cut box), `placed_complex.pdb` (the oriented complex in that box, with `CRYST1`), `membrane_validation.md` and its figures, `orientation_report.json`, `run_manifest.json` |
| `backmap` | up to gate 2: the backmapped membrane has been assembled with the complex, repaired, given a topology and checked for ring threading, bond crossings and lipid stereochemistry (backmapping again with another seed when needed) | `membrane.pdb` (the all-atom complex plus membrane, with `CRYST1`) at the top level, the topology scratch in `int/` |
| `solvate` | from an assembled protein + membrane PDB (`--membrane`): structure repair, topology, box, water, ions, both minimizations, validation, audit | the same as `build` |
| `equilibration` | gates 3 and 4 on an equilibrated trajectory; `membraneforger equilibration --help` lists its own options | `equilibration_validation.md` |

```bash
membraneforger slice   --aa complex.pdb --cg KOR_Run1 --orient-chain R --nterm-side out --out cut
membraneforger backmap --aa complex.pdb --cg KOR_Run1 --orient-chain R --nterm-side out --out aa
membraneforger solvate --membrane aa/membrane.pdb --out system
```

`slice` and `backmap` need `--aa` and `--cg` (`--membrane` is already past those stages); `solvate` needs `--membrane`. `--runs N`
works with `slice` and `backmap` too, one folder per frame. The log and `run_manifest.json` of a stopped run say `PASS` when the
stage and its gate passed; `stop_after` in the manifest records the command.

`python -m membraneforger --help` prints the same options with their current defaults. Lengths on the command line
are in nm; the options that took Å before (`--box`, `--bilayer-z`, `--fit-max-core-rmsd`) are now `--box-nm`, `--bilayer-z-nm` and `--fit-max-core-rmsd-nm`. The old Å spellings still work, print a conversion warning and cannot be combined with the nm form.

## Inputs and output

| Option | Meaning | Default |
|---|---|---|
| `--aa PDB` (`--all-atom`) | All-atom protein or protein–ligand structure. The only source of protein and ligand chemistry. | required, unless `--membrane` |
| <code>--cg 1&#124;2&#124;NAME&#124;FILE</code> (`--coarse-grain`) | The membrane. `1` picks a random bundled GPR139 frame, `2` a random bundled kappa opioid receptor frame, so two runs with the same command differ. A name picks that bundled frame, so the build is repeatable: `KOR_Run1` or `GPR139_Run5`, or the full name in quotes (`"κ-opioid receptor (Run 1)"`, `"GPR139 (Run 5)"`); any case, and `--list-membranes` shows which exist. The file names `KOR_Membrane1` and the older `KOR1` still work. A file (or `custom=FILE`) is a Martini 3 frame of your own complex. | `1` |
| `--runs N` | Build the complex N times, each time in a different bundled membrane of the `--cg 1` or `--cg 2` series (its first N frames, so `--runs 5` with `--cg 2` is κ-opioid receptor (Runs 1-5)), one system per run in `<out>/<frame>/`. Needs `--cg 1` or `2`; at most the number of frames in the series (9 for KOR, 9 for GPR139). | `1` |
| `--list-membranes` | Print the bundled frames by name and exit. | — |
| `--version` | Print the version and exit. | — |
| `--check` | With the options of a build: check GROMACS, the Python requirements, mstool, the all-atom input (chains, termini, histidines, disulfides, ligands, orientation options), the coarse-grained frame, PPM/OPM, the backmapping data and the output directory, print one OK/WARN/FAIL/INFO line each and exit (1 when anything failed). Nothing is written. See [Preparing the input](preparing_inputs.md). | off |
| `--embed` | With `--cg FILE`, embed the protein into that frame's membrane instead of fitting it onto the frame's own protein. Always on for the bundled frames (`1`, `2` or a name). | off |
| <code>--embed-site hole&#124;free</code> | Where an embedded complex goes. `hole` is where the frame's receptor was. `free` is unbroken membrane at least 1 nm from that receptor, for a much smaller protein such as one transmembrane helix. | `hole` |
| `-o`, `--out DIR` | Output directory (with `--runs`, the parent of one directory per run). | `./<all-atom structure stem>_membraneforger` (the `--membrane` stem with `--membrane`), the same for a single build and `--runs` |
| `--overwrite` | Allow a build into an `--out` that already holds an earlier build; its generated outputs are replaced. Without it the build stops before touching anything, so a restart from `<out>/int/membrane.pdb` into the same `--out` needs it (or a new `--out`). | off |
| `--overwrite-restart` | Additionally allow replacing checkpoints and trajectories (`*.cpt`, `*.xtc`, `*.trr`, `*.tng`) in `--out`. The build never deletes them otherwise. GROMACS `-cpi`/`-append` continuation of a run is not affected. | off |
| <code>--archive-previous no&#124;reports&#124;all</code> | Needs `--overwrite` (an error without it). First copy the earlier build's reports (`reports`) or reports and structures (`all`: `em.gro` or `int/em.unverified.gro`, `topol.top`, `index_ini.ndx`) to `<out>/previous_builds/<start time>_<status>/`, so a rejected attempt survives its rebuild. Nothing is deleted; a copy that fails stops the build before anything is replaced. | `no` |
| `--name NAME` | System name used in logs and in `[ system ]`. | output directory name |
| `--membrane PDB` | Skip orientation and backmapping and start from an assembled protein + membrane PDB with a `CRYST1` record, for example the `membrane.pdb` of a `backmap` command or `<out>/int/membrane.pdb` of an earlier build. Replaces `--aa` and `--cg`; the `solvate` command is this entry by name. | — |

## Membrane orientation

The complete complex (partners, peptides, ligands, ions) is moved as one rigid body. See
[Advanced options](advanced.md#membrane-orientation) for how each mode decides.

| Option | Meaning | Default |
|---|---|---|
| <code>--orientation auto&#124;ppm&#124;opm&#124;none</code> | `auto` uses the exact OPM entry when a PDB ID is known and matches, otherwise local PPM 3.0. `none` uses your coordinates as given; the membrane normal must already be along z. | `auto` |
| `--orient-chain C` | Chain that spans or associates with the membrane. Required when the input has more than one protein chain, unless an exact OPM entry singles out one membrane-spanning chain; `--orient-chains` is the alternative for several. | the only protein chain |
| `--orient-chains A,B` | Several anchor chains; the first one sets the N-terminus side. | — |
| `--orient-residues FIRST-LAST` | Orient on these residues of the anchor chain only, for example a transmembrane helix `343-363` (several: `343-363,370-380`). With `--orientation none` it names the membrane-embedded segment instead, and the bilayer centre goes at the midpoint of that segment's CA z range. Needs `--nterm-side in` or `out` (the side of the first selected residue) unless `--orientation none`; not with `--orientation opm` or `--opm-file`. | whole anchor chain |
| <code>--nterm-side in&#124;out</code> | Side of the membrane on which residue 1 of the first anchor chain, as it appears in your file, lies. Needed by PPM when no OPM entry gives it. | `auto`: read from OPM, else required |
| `--pdb-id ID` | Exact PDB ID for the OPM reference. | `HEADER` record of the input (never the file name) |
| `--ppm-exe PATH` | PPM 3.0 executable (`immers`) with `res.lib` next to it. | `$MEMBRANEFORGER_PPM`, then `immers`/`ppm3` on `PATH` |
| `--bilayer-z-nm Z` | With `--orientation none`, z of the bilayer centre in your structure, in nm. | found from the hydrophobic belt |
| `--ppm-membrane CODE` | Advanced: PPM 3.0 membrane code such as `PMm` or `GnI`. | undefined flat bilayer |
| `--ppm-heteroatoms` | Advanced: also submit the anchor chains' heteroatoms to PPM. | off |
| `--opm-file PDB` | An already downloaded OPM/OPRLM coordinate file, for offline use. | — |
| `--opm-cache DIR` | Cache for downloaded OPM files. | `~/.cache/membraneforger/opm` |

## Box and membrane composition

| Option | Meaning | Default |
|---|---|---|
| `--xy-buffer NM` | Must be positive. Membrane kept around the complex on each side in x and y when the box is automatic. `1.0` and `1.6` (two 0.8 nm lipid shells) stay available; the xy check after slicing warns when the lipids fill fewer than two. Large complexes and single helices often need 2–3. | `1.2` nm |
| `--z-pad-nm NM` | Must be positive. Water above the highest and below the lowest atom in the automatic box. | 2.25 (1.5 with `--symmetric-box-z`) |
| `--symmetric-box-z` | Size the automatic box z symmetrically about the bilayer midplane with the `--z-pad-nm` padding (default 1.5 nm in this mode) of water, as releases before the asymmetric layout did; `--symmetric-box-z --z-pad-nm 1.5` is the earlier box. By default z is the extent of the complex and membrane plus the padding at both ends. | off |
| `--box-nm X Y Z` | Opt-in box edges in nm. x and y may be at most the membrane patch size; an axis smaller than the patch is cut around the complex. z must be at least the automatic height (the default water padding above and below the complex and membrane), else the build is refused before backmapping. | automatic |
| `--dellipid LIPID` | Remove every molecule of this lipid (repeatable): `CHOL`, `POPC`, `DOPC`, `POPE`, `DOPE`, `POPS`, `DOPS`, `PSM`, `DPG3`, `SAP6`. The aliases `GM3` (for `DPG3`) and `PIP2`/`SAPI25` (for `SAP6`) are accepted. | — |
| `--addlipid LIPID` | Turn the lipids named by `--dellipid` into this lipid instead (needs `--dellipid`; the target may not also be in `--dellipid`). Both must be among `POPC`, `DOPC`, `POPE`, `DOPE`, `POPS`, `DOPS`, `PSM`; `CHOL`, `DPG3` and `SAP6` can be removed but not converted. | — |

## Slice validation

The slice gate compares the cut membrane with the membrane it was cut from, before the expensive backmapping step.

| Option | Meaning | Default |
|---|---|---|
| <code>--apl-validate yes&#124;no</code> | Stop before backmapping when the slice fails its composition, RDF or integrity checks. A leaflet area per lipid outside its range is flagged, not stopped. | `yes` |
| <code>--backbone-check yes&#124;report&#124;no</code> | After EM, compare the protein backbone with the structure EM started from (`solv_ions.gro`). `yes` stops the build on a peptide bond EM twisted or changed to the other isomer, a C-alpha or Thr/Ile C-beta it inverted, a phi/psi that moved more than 30 degrees beyond the restraint width (backbone restraints on), or a Ramachandran outlier in a `--strict-segments` range; `report` lists the same as warnings; `no` skips it. Report: `backbone_check.json`. | `report` |
| <code>--prenyl-configuration report&#124;yes&#124;fix&#124;no</code> | E/Z configuration of the S-geranylgeranyl cysteines (`CYSG`, `CYSM`). A natural geranylgeranyl group is all-E and minimization cannot turn a Z double bond into E. `report` lists Z bonds in the input as warnings; `yes` stops the build on one and fails the audit if one remains after EM; `fix` converts each Z bond to E in the input by a rigid 180 degree rotation of the group beyond it (bond lengths and angles unchanged) and stops if a moved atom would end within 2.0 A of another residue; `no` skips the check. The decision is recorded under `prenyl` in `run_manifest.json`. | `report` |
| `--backbone-drift-margin DEG` | Must not be negative. Only with `--backbone-restraints fixed` or `clipped`: degrees added to the 30 degree backbone-restraint width before a phi/psi drift fails the backbone check. | `30` |
| <code>--backbone-restraints off&#124;fixed&#124;clipped</code> | EM-only flat-bottom phi/psi restraints on every protein residue (`#ifdef BBDIHRES`, never defined in MD). `fixed`: zero force within 30 degrees of the input angle. `clipped`: that window cut back to the backbone check's allowed Ramachandran region, `--backbone-restraint-inset` degrees inside its boundary, so EM cannot push a residue that starts near a boundary across it. Residues the check does not judge, inputs already outside the region and inputs too close to a boundary keep 30 degrees; every window, and every residue flagged for refinement, is listed in `backbone_restraints.tsv`. Known gap: in chains with ACE/CT3 caps the cap atoms (`CY`, `NT`) are folded into the first and last residue, so those two residues get no phi/psi restraint (and are not protected by `clipped`). `clipped` requires `--backbone-check yes` (refused otherwise, and a check that was skipped stops the build), because the check after EM is what catches a flipped centre or a crossed boundary that the finite restraint does not prevent. | `off` |
| `--backbone-restraint-inset DEG` | With `--backbone-restraints clipped`: from 0 to below 25 degrees; how far inside the allowed region the windows stay. A numerical guard for the finite restraint, not a physical tolerance. | `5` |
| `--strict-segments CHAIN:FIRST-LAST[,...]` | Input residues that were modelled rather than observed (for example `R:338-345,A:5-9`). A Ramachandran outlier in one of them after EM fails the backbone check even if the residue was not an outlier before. Chain letters and residue numbers are those of the all-atom input. | none |
| <code>--cg-validate yes&#124;no</code> | Stop before embedding when the coarse-grained frame has an empty leaflet, a broken molecule, a strongly tilted bilayer or pervasive bead overlaps; `no` only reports it. | `yes` |
| `--apl-tolerance PERCENT` | Must be positive. Flag a leaflet whose area per lipid changes across slicing by more than this many percent in either direction; the build continues. Default: a range per leaflet, upper -4.87 to +4.92 % and lower -6.81 to +8.18 % (mean ± 3 SD of 18 membranes cut around the GCGR_MGCG complex, patch 10.07 × 11.83 nm). The range may not fit other proteins or patch sizes; set your own limit here. | range |
| <code>--rdf-validate yes&#124;no</code> | Compare the lateral headgroup RDF of the slice with its source. Warns only. | `yes` |
| `--slice-offset-search` | Opt in to shifting the slice window by up to 0.5 nm to the offset that best preserves lipid density. The default is a window centred on the complex, which has the smaller construction deviation on the bundled frames. (`--no-slice-offset` is a hidden no-op.) | off |
| <code>--counterion-mode additive&#124;inclusive</code> | `additive` adds the neutralizing ions and the requested salt pairs; `inclusive` counts the neutralizing ions toward the salt. | `additive` |

## Programs, resources and run control

| Option | Meaning | Default |
|---|---|---|
| `--gmx CMD` | GROMACS command, for example `gmx_mpi` or a container wrapper. | `gmx`, `gmx_mpi` or `gmx_d` on `PATH` |
| `--mstool-python PATH` | Python interpreter that can import mstool. | the interpreter running MembraneForger |
| `--ntomp N` | Threads. | all cores |
| `--nsteps N` | Maximum energy-minimization steps. | `50000` |
| `--toppar DIR` | Force-field directory with `charmm36.ff/`, `toppar/` and `protein_parameters/`. | `$MEMBRANEFORGER_TOPPAR`, else `membraneforger/forcefield/` |
| `--data DIR` | Backmapping data directory with `map.dat` and extra force-field XML such as `GM3.xml`. | `$MEMBRANEFORGER_DATA`, else `membraneforger/backmap_data/` |
| `--fit-max-core-rmsd-nm D` | Largest accepted core RMSD of the rigid fit onto your own frame's protein. | `0.5` nm |
| `--fit-min-core-fraction F` | Smallest accepted fraction of backbone pairs kept by that fit. | `0.5` |

## Environment variables

| Variable | Used for |
|---|---|
| `MEMBRANEFORGER_PPM` | default for `--ppm-exe` |
| `MEMBRANEFORGER_TOPPAR` | default for `--toppar` |
| `MEMBRANEFORGER_DATA` | default for `--data` |

## Equilibration

`membraneforger/mdp/` holds the mdp templates of the equilibration steps (`nose_hoover/` for the 78 ns default, `step6.*` for `--short`) and of production, and
`run_equilibration.sh [--short] BUILD_DIR [GMX] [NTOMP]` runs them; see [Equilibration](equilibration.md). After you have equilibrated the system, `python -m membraneforger.equilibration --help` lists the options of the
trajectory gates (convergence and equilibrium properties). The [tutorial](validation/integrity.md#59-gates-3-and-4-equilibration-and-equilibrium-properties)
describes what they measure.
