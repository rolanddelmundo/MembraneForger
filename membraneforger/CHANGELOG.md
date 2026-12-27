# Changelog

## 1.2.0 (2026-12-27)

- **Ligand input fixes.** A ligand's CGenFF supplement (`toppar/<RES>.prm.itp`) is included after the force field; without it a ligand such as
  JNJ stopped grompp for a missing angle (CG2R61-CG311-NG2S1) and nine dihedrals. The Maestro names `HAY1`-`HAY3` are accepted for the hydrogens of
  the ACE cap methyl group. Virtual sites in ligand topologies (halogen lone pairs) are read, skipped in graph matching and placed, and massless
  sites are left out of the frozen `LIG` group. The CI install pins `gromacs-data` to the `gromacs` version, and CI runs the Ubuntu `gromacs`
  package. The bundled GPR139 frames are no longer labelled with a wrong PDB code; GPR139 is PDB 7VUH.
- **Tested GROMACS version.** The README and the install page list GROMACS 2026.3, the version of the final incretin builds; `slurm/setup.sh` installs GROMACS 2026.3 from conda-forge. The CI installs the Ubuntu `gromacs` package.
- **Cleanups.** `--toppar` and the data directory no longer fall back to folders that were never part of the package; the shortfall warning no longer repeats "WARNING:" in its log line; the Slurm examples no longer hard-code a user's scratch path.
- **Bundled membranes are named by run.** `--cg` accepts `KOR_Run1` to `KOR_Run9` and `GPR139_Run1` to `GPR139_Run9`, or the full name in quotes (`"κ-opioid receptor (Run 1)"`, `"GPR139 (Run 1)"`, also `"kappa-opioid receptor (Run 1)"`). `--list-membranes` shows the full name, the short name and the file. With `--runs`, each system is built in `<out>/KOR_Run1/` and so on. The frame files keep their names (`KOR_Membrane1_cg_cellmem.gro`), and `KOR_Membrane1` and `KOR1` still work.
- **The GCGR example is GCGR_MGCG.** `GCGR_MGCG_prot-lig.pdb` and `GCGR_MGCG_cg_cellmem.gro` (the frame of its published build, simulated with GIP bound) replace `GCGR_MTZP_prot-lig.pdb` and `GCGR_MTZP_cg_cellmem.gro` in the README, the CI check, the Slurm templates, the examples and the tests.
- **Slice anchors stay inside the cell.** After the seam relaxation, a lipid whose headgroup anchor was carried out of the cell is moved back as one rigid body by whole cell vectors (`slicing.wrap_anchors_into_cell`), so every anchor lies in [0, width) of the new cell as documented. The same lipid in the periodic system: no minimum-image distance, count or gate result changes.
- **A large area change at the slice is flagged, not a stop.** A leaflet whose area per lipid changes across slicing outside a range is marked OUTLIER in the log, `membrane_validation.json` (`slice_check.outliers`), `run_manifest.json` (`slice_outliers`) and the one-line verdict, and the build continues; composition, RDF and integrity failures still stop it. The default range per leaflet is mean ± 3 SD of 18 membranes cut around the GCGR_MGCG complex (upper -4.87 to +4.92 %, lower -6.81 to +8.18 %, patch 10.07 × 11.83 nm), so it may not fit other proteins or patch sizes. More than 10 % either way is logged as ERROR (the cut looks faulty); the largest change of a correct cut at any window position was 9.91 %. `--apl-tolerance PERCENT` is now optional and sets one symmetric limit instead of the range.
- **Hand-set limits are provisional and never reject.** The PASS and WARNING limits of tail order (S_CD), core water, tail interdigitation,
  area compressibility K_A, protein tilt and depth change, leaflet tension and the lateral diffusion exponent, and the drift limits of the
  box, area per lipid and thickness in an equilibration, have no published source and no measured basis. A value beyond the FAIL limit is now
  reported as a WARNING marked "provisional band, not calibrated" (`provisional: true` in the JSON records), not as a FAIL. In a build none
  of these checks stopped anything before; the equilibration report and `membrane_validation.json` no longer give a FAIL verdict for them.
- **Example and documentation.** The first build and the validation pages use GLP1R_MGLP, whose input complex and coarse-grained frame are bundled in `examples/preeq_cg_cellmem/`; the numbers on those pages come from its build. The documentation site has a dark mode and smooth scrolling, and the validation plots use all 18 frames.

- **Convergence limits measured on 65 equilibrations; insertion depth from a fixed residue set.** The slope drift of the box area, volume,
  area per lipid and thickness is graded 3 / 6 % (was 1 / 3 %) and the monotonic-trend rule uses 3 % (was 1 %); the half-window difference stays
  2 / 5 %, the tilt and depth drifts stay 3 / 7 degrees and 1 / 2 A. Series are graded on their last 25 ns (`trajectory.window_convergence`,
  `GRADING_WINDOW_PS`); a shorter series is shown and not graded. A tilt drift is graded only with at least 3 transmembrane helices. The
  insertion depth is now the mean z of the C-alpha atoms of a fixed residue set (the transmembrane helices, else the residues inside the
  membrane) minus the midplane, not of the heavy atoms within 1.5 nm of it; `protein_orientation` takes an optional `depth_residues`, and
  records `depth_set`, `depth_source` and `n_depth_residues`. Depth values are not comparable with earlier ones, and a coarse-grained frame, which has no C-alpha atoms, has no depth (it had a slab value before). The checks stay provisional
  and warn only; the limits were measured on 65 class B1 GPCR runs (13 systems, five runs each, 310 K) and are starting points for other proteins.
- **The protein tilt is measured from the transmembrane helix axes** (`structure_metrics.transmembrane_helices`,
  `helix_axis_tilt`). It was the leading eigenvector of the covariance of all protein heavy atoms within 1.5 nm of the midplane,
  G protein and peptide included; for a receptor complex that axis lies in the membrane plane, so the three final incretin builds
  (GLP1R_MGLP, GCGR_MGCG, GIPR_MGIP) read 75-79 degrees while their helices are 6-12 degrees from the normal. The helices are
  found from the C-alpha trace alone (no chain labels), the tilt is the angle from z of the mean of their unit axes, and the same
  residues are measured at every stage (chosen once, in the embedded structure; the first frame in `equilibration`). With no
  transmembrane helix, or different residues at a later stage, the tilt is not measured and the record says so instead of giving a
  number. Renamed: the record "protein tilt" is "TM helix tilt"; the JSON key `tilt_deg` of the protein summary, the orientation
  result and the equilibration series is `helix_tilt_deg` (with `n_helices`); `protein_orientation` takes `ca` and `box_nm` in
  place of `ca_mask`. Insertion depth, inversion and the PO4 bilayer-normal tilt are unchanged. The gate limits are unchanged
  (change of 1 / 3 degrees at CG and 2 / 5 at AA, drift 3 / 7): on the three builds backmapping leaves the helix tilt as it was
  and minimization changes it by 0.00-0.17 degrees (the old measure changed by 0.33-0.78). Values from before this change are not
  comparable with values after it.

- **The final `em` keeps the lipid dihedral restraints (`-DDIHRES`) of `emres`, at a force constant of 250 instead of 1000**
  (`DIHRES_FINAL_EM_FC`). Without them GM3 and PIP2 rings that `emres` had put in the chair could leave it again: on Gemini, 5 of 69
  rings were out of chair after `em` in one GC8N build and 1 of 97 in another (0 after `emres`). Six other builds, among them
  GLP1R_MGLP, GCGR_MGCG and GIPR_MGIP, had none out of chair even without the restraints. With them, at 250 or at 1000, no ring was
  out of chair in any of the 8 builds, wrong configurations and wrong double bonds stayed at 0, and `em` reached Fmax < 500. In
  these reruns the six clean builds took 9 to 14 `em` steps at 250 and 757 to 3573 at 1000; a later full GCGR_MGCG build at 250 took
  5754, so a short `em` is usual, not certain. The EM-only backbone restraints share `DIHRES_FC`, so they are at 250 in the final
  `em` as well, and the Fmax that is validated includes the restraint forces.

- **Restrained minimization stops at Fmax < 1000** (`EMRES_FMAX_TARGET`); the final `em` that is validated and published
  still has to reach Fmax < 500 (`FMAX_TARGET`), and every gate after it is unchanged. On GCGR this cuts `emres` from about 3000 to
  about 1950 steps (about 60 s per build) with all lipid dihedral restraints (inositol and sugar chairs, ceramide amide,
  cis/trans bonds) in range after `em`.
- **Stage commands.** `membraneforger build|check|slice|backmap|solvate|equilibration`: one pipeline, entered or left at a stage, with
  the same options for every command (`cli.split_command`, `Session.stop_after`). `slice` stops after the slice gate and writes
  `slice_cg.gro` (the cut Martini 3 membrane) and `placed_complex.pdb`; `backmap` stops once a backmapped membrane has passed gate 2 and
  keeps `membrane.pdb` at the top level; `solvate` is the `--membrane` entry by name; `check` is `--check`; `equilibration` runs
  `membraneforger.equilibration`. A command line without a command word is a `build`, so earlier command lines still work. `--help`
  names the program `membraneforger` (it said `membraneforger.py`) and `--version` prints the version.
- **`CYSM`, the methyl ester of the S-geranylgeranyl cysteine, is a supported residue.** It is the processed C terminus of Ggamma. The
  E/Z check already knew the name, but the force field had no entry for it and the input check stopped. The entry is `CYSG` with the
  CHARMM36 methylated C terminus (`PRES CT1`): no new parameters, net charge 0. A chain ending in `CYSM` takes the `None` C terminus.
- **`--membrane` (solvate) judges its input as a backmapped membrane is judged.** It stopped on any membrane contact inside the
  LJ limit, while a build lets such contacts go into minimization unless `membrane_overlap_before_em` is `stop` (the check after
  EM decides); the `membrane.pdb` of a `backmap` command therefore could not be solvated (a GCGR test: ARG13 against a cholesterol
  hydrogen, 0.80 A). Both entries now use `backmap_verdict`: a heavy-atom ring threading or a contact closer than
  `min_start_contact_nm` stops, membrane contacts stop only with `stop`, and the verdict is recorded under `backmap_attempts`.
- **`CYSG` and `CYSP` carry the backbone terms of `CYS`.** In `merged.rtp`, `CYSG` (S-geranylgeranyl cysteine) had no `[ impropers ]`
  and no `[ cmap ]`, and `CYSP` (S-palmitoyl cysteine) had no `[ cmap ]`; pdb2gmx does not warn about either. Every chain with a
  `CYSG` lacked its backbone impropers. The CMAP term at `CYSG` or `CYSP` was missing only in chains without an ACE or CT3 cap
  (such as a Galpha that starts at `GLYP`), because the capping step writes the CMAP rows of the whole chain itself. The rows are
  now those of `CYS`; atoms, charges, bonds and the other residues are unchanged. **Rebuild any topology that contains `CYSG` or
  `CYSP`.**
- **The package installs with pip.** `pyproject.toml` declares the Python requirements once (the README, `slurm/setup.sh` and the CI
  install from it), ships the force field, the backmapping data, the bundled membranes and the new mdp templates as package data, and
  adds the `membraneforger` command, the same as `python -m membraneforger`, usable from any directory. Running from the clone still
  works. A missing requirement now prints the `pip install` line instead of a traceback (`__main__.missing_dependencies`).
- **`--check` runs the pre-flight of a build in seconds** (`preflight.py`): GROMACS, the Python requirements, mstool in the backmapping
  interpreter, the all-atom input with what pdb2gmx will do to it (chains, termini, `HIS` renamed to `HSD`, disulfides, ligands), the
  orientation options against the chains, the coarse-grained frame, PPM 3.0 and the OPM reference, the backmapping data and the output
  directory, each as an OK, WARN, FAIL or INFO line; exit 1 when anything failed, and nothing is written. The Slurm template did part
  of this in shell; the command line now does it for every way of running.
- **Equilibration templates.** `membraneforger/mdp/` holds `step6.1` to `step6.6_equilibration.mdp` and `step7_production.mdp` (the
  CHARMM-GUI membrane schedule, 1.875 ns, 310 K, v-rescale/C-rescale, Nose-Hoover/Parrinello-Rahman in production; the `--short`
  option) and the 78 ns Nose-Hoover protocol in `nose_hoover/` (see the next entry), with the
  `define` lines the topology expects (`POSRES_FC_BB/SC/LIPID`, `DIHRES`; never `BBDIHRES`) and the `Protein_LIG MEMB SOL_ION`
  coupling groups of `index_ini.ndx`, and `run_equilibration.sh [--short] BUILD_DIR [GMX] [NTOMP]` runs them and writes the production tpr. `docs/equilibration.md` explains the schedule and every restraint macro.
- **Default equilibration is the 78 ns Nose-Hoover protocol.** `run_equilibration.sh BUILD_DIR [GMX] [NTOMP]` now runs the protocol of
  `mdp/nose_hoover/` at 310 K: a restrained minimization, NVT 0.5 ns with V-rescale, NPT 2.5 ns at 1 fs, then Nose-Hoover and
  Parrinello-Rahman NPT at 2 fs with position restraints of 5000, 4000, 3000, 2000 and 1000 kJ/mol/nm^2 (5 ns each) and 50 ns without
  restraints (78 ns in all, 28 ns of it restrained). The files carry the settings of the 65 incretin runs, `define` lines included (all 65 finished, 78.0 ns each; the runs differ
  only in a random seed for the starting velocities). `npt3k` to `npt0k` define a macro they do not use, so `run_equilibration.sh` allows
  one `grompp` warning there and none elsewhere. The default chain was also run for 2,000 steps per step on a GLP1R_MGLP build, ending with grompp for `md200.tpr`. The six-step 1.875 ns schedule remains as `--short`. The environment variable `MDRUN_FLAGS` passes
  extra options (for example GPU flags) to every `mdrun`, and finished steps are skipped on a restart. The production input is `md200.tpr`
  (`md200_nh.mdp`, 200 ns, 2 fs) for the default and `step7_production.tpr` for `--short`; `docs/equilibration.md` describes both.
- **New documentation for first-time users:** `docs/preparing_inputs.md` (what the all-atom PDB must contain: termini with `OXT` or a
  cap, histidine naming, disulfides, hydrogens and missing atoms, orientation inputs, size against the bundled membranes) and
  `docs/ligands.md` (how to add a topology for a ligand, ion or cofactor; how the ligand is matched to it by bond graph; restraints).
  The README gains the network and runtime requirements, the install command and the equilibration step; troubleshooting gains rows
  for a missing requirement, a residue without topology, a ligand that does not match its `.itp`, an unrecognized C terminus and a
  failed OPM download.

- **All nine GPR139 runs are bundled.** `GPR139_Membrane1`, `GPR139_Membrane6`, `GPR139_Membrane7`, `GPR139_Membrane8` and
  `GPR139_Membrane9` reached 50 µs and join `GPR139_Membrane2` to `GPR139_Membrane5`, for 18 frames (9 KOR, 9 GPR139). Each is
  the unmodified `run50.gro` of its run (md5 checked against the simulation directory). `--cg 1` now draws from nine frames,
  `--runs N --cg 1` accepts N up to 9 and starts at `GPR139_Membrane1`, and `--runs 5 --cg 2` is KOR_Membrane1-5 (the docs and
  `gemini_GCGR.sbatch` still listed 1, 2, 3, 5, 6). All 18 frames pass the coarse-grained frame gate, no frame is rotated, and
  the leaflet composition averaged over the 18 frames is unchanged to the whole percent. The frame-dependent numbers of the tutorial
  (embedding, slicing, seam, construction and whole-cell deviation, the per-frame APL and first-shell tables, figures 1 and 2)
  were re-measured on the 18 frames with `measure_tutorial_numbers.py` (`slurm/examples/gemini_tutorial_numbers.sbatch`, new).
  With the centred window every frame completes the slice step (construction deviation median 1.44 %, largest 6.38 %
  over 36 leaflets, measured with the GCGR_MGCG complex; see the next bullets for how a large change is flagged).
- **The E/Z configuration of the S-geranylgeranyl cysteine is checked and can be corrected.** A natural geranylgeranyl group is all-E, but the
  bundled GCGR-Gs input (and the models derived from it) carry the three CH=C(CH3) bonds of `CYSG` in Z (dihedral 0 to 5 degrees), which
  minimization and the force field keep. `--prenyl-configuration report` (default, as in earlier releases) warns, `yes` stops the build on a
  Z bond and fails the audit if one remains after EM (new audit check `prenyl_configuration`), `fix` converts each Z bond to E by a
  rigid 180 degree rotation of the group beyond it (bond lengths and angles unchanged) and refuses a conversion that would leave a prenyl atom
  within 2.0 A of another residue. Applies to `CYSG` and its methyl ester `CYSM`.
- **Core hydration is graded by occupancy, not by a drift fit.** The gate 3 core-water check fitted a line to a few frames with 0-9 free
  waters each and failed on counting noise (drift +48 / +51 % on the archived KOR frames). `core_water_record` grades the mean percent of
  bulk water with the single-frame limits and tests a trend (second against first half, Poisson error) only with at least 20 frames and
  10 free waters per frame; a passing level with less data is INSUFFICIENT SAMPLING. The per-frame free-water count is stored in the
  frame series and in `equilibration_validation.json` (`core_water_free`).
- **A lipidated residue no longer discards what `setup_forcefield` or an earlier lipidated residue put in the private force field.**
  `add_lipidated_residue` rebuilt `merged.rtp` and `ffbonded.itp` from the pristine files, so an RTP block or backbone CMAP added
  before it was lost and a second lipidated residue type replaced the first. It now appends to the working copy, adds its block
  only if absent, and skips supplemental bonded rows that are already there. Nothing changes for a system with one lipidated
  residue type.

- **The PSM ceramide amide is restrained during `emres`.** PSM has the same unrestrained amide as GM3: its CHARMM36
  torsion C2S-NF-C1F-C2F (`CTL1 NHL C CTL2`) has a zero force constant and no DIHRES row covered it. Across 349 archived builds about
  3 % of the PSM amides ended `emres` below 150 degrees (none cis; the lowest was 113.8 degrees). `PSM.itp` gains the row
  `30 28 80 82 1 180.0 2.5 DIHRES_FC` (the `map.dat` `[ trans ]` amide definition) after the C4=C5 row, so its DIHRES block has 4
  rows. It acts only under `-DDIHRES`, i.e. in `emres`, as for GM3. The audit's dihedral-restraint check reads the new row and
  fails a PSM amide under 90 degrees.

- **Ligands are position-restrained in the equilibration.** The restraint file written for a ligand without its own (GDP, Mg,
  other small molecules) used `POSRES_FC_LIG`, which the topology defaults to 0 and no equilibration mdp sets, so grompp
  compiled it with zero force constant and the ligand moved freely in every restrained step. The rows now use `POSRES_FC_BB`,
  as the bundled `7V7.itp` already does, so a ligand follows the backbone schedule (4000 to 50 over steps 6.0 to 6.6). The
  minimizations are unchanged: the ligand is frozen there and no `-DPOSRES` is defined. `POSRES_FC_LIG` stays defined as 0
  for itps that still name it.

- **The audit tests the six inositol stereocentres of SAPI25.** Its DIHRES rows restrain the ring chairs (six +-60 rows)
  but not the configuration at each carbon, and swapping the hydrogen and the hydroxyl or phosphate at one carbon leaves
  every row satisfied, so an inverted inositol carbon passed. `check_pi_stereo` evaluates the six chirality definitions of
  the SAPI25 block of `map.dat` on the final structure (molecules made whole across the cell, as for GM3) and fails the
  audit on any inverted centre; the report has a `sapi25_stereochemistry` entry.

- **EM-only backbone phi/psi restraints (`--backbone-restraints off|fixed|clipped`, default `off`; `--backbone-restraint-inset DEG`,
  default 5).** `fixed` adds to every protein `.itp` a flat-bottom `[ dihedral_restraints ]` row per phi and psi at the input angle,
  +-30 degrees with zero force and `DIHRES_FC` beyond, under `#ifdef BBDIHRES`; both minimizations define it, MD never does, and the
  lipid restraint audit skips these rows. `clipped` cuts each window back to the allowed Ramachandran region of the backbone check
  (`rama_outlier`, through `PARENT_RESIDUE`, so HSD/HSE/HSP, CYSG/CYSP, GLYP and the lipidated lysines are judged as their parents),
  `--backbone-restraint-inset` degrees inside its boundary: per residue, the largest phi x psi box around the input in which every
  point is allowed, re-centred because GROMACS restraints are symmetric, with windows that run through +-180 handled. Without it a
  residue that starts near a boundary can be pushed across it while staying inside +-30 degrees: in a GLP-1R/Gs build the Gamma
  Phe66 phi went from -29 to +1..+4 (the phi > -20 band) in 19 of 19 minimizations of two membrane frames, which the drift test cannot
  see and `--strict-segments` then fails; with clipped windows both frames passed. Residues the check does not judge (no standard
  parent, Gly, chain ends and breaks), inputs already outside the region, inputs inside the inset band (`flag_margin`) and windows
  narrower than 5 degrees (`flag_narrow`) keep +-30, and the flags are named in the log as residues to refine. Every window is in
  `backbone_restraints.tsv` in the output directory (not in `toppar/`, where the audit requires every file to be included). The
  restraint is finite, so a window bounds where it starts to push, not where the angle ends: `clipped` is therefore accepted only with
  `--backbone-check yes` (the command line refuses it otherwise, and a Session built without the CLI fails before any work), and a
  backbone check that was skipped stops a clipped build.
  The audit's `grompp (posres)` rebuild now adds `-DPOSRES` to an existing `define` line of `em.mdp` instead of writing a second
  `define` key, which grompp rejects (every restrained build failed the audit before this).
- **Backbone check after minimization (`--backbone-check yes|report|no`, default `report`).** The audit looked at C-alpha positions and
  contacts but never at peptide planes, alpha-carbon handedness or phi/psi, so a build could PASS with a twisted peptide bond or an
  inverted centre. A new `backbone` stage runs after `validate` and compares `em.unverified.gro` with `solv_ions.gro` (the same atoms before
  EM). With `yes` it stops the build, with the residues named, on: a peptide bond EM twisted (non-Pro `|omega| < 120`; Xaa-Pro changed between cis and
  trans or twisted); a C-alpha, or Thr/Ile C-beta, whose handedness differs from the start (so D residues in the input are not an error);
  a phi/psi that moved more than the 30 degree restraint width plus `--backbone-drift-margin` (default 30), only when the EM-only
  backbone restraints were on; and a Ramachandran outlier in a `--strict-segments CHAIN:FIRST-LAST[,...]` range (residues the caller
  knows were modelled, not observed; chain letters and numbers as in the input). Everything else (new Ramachandran outliers elsewhere,
  omega between 120 and 150, bonds already twisted before EM, drift without restraints) is a warning. The report is `backbone_check.json`
  and a summary goes to `run_manifest.json`. The default `report` lists the failures as warnings and does not stop the build; `no` skips the stage. What it cannot do:
  tell a modelled residue from an observed one without `--strict-segments`; on the five restrained GIPR/Gs builds checked (1214 residues each)
  the largest drift was 35.5 degrees, so a residue that drifts inside the restraint width into a borderline region is not caught. A start and an end
  structure whose protein residues do not correspond are skipped with a warning, not failed.
- **`--archive-previous reports|all` (with `--overwrite`).** Before the earlier build is replaced, its reports (`reports`: log, manifest,
  audit, backbone check, contacts, ring piercing, membrane validation, orientation, mapping) or reports and structures (`all`: also `em.gro` or
  `int/em.unverified.gro`, `topol.top`, `index_ini.ndx`) are copied to `<out>/previous_builds/<start time>_<status>/` with an `ARCHIVED.json`.
  Nothing is deleted, the folder survives the rerun, and a copy that fails stops the build with the earlier outputs intact. Without the option
  nothing changes.
- **Faster seam and embedding relaxation.** `relax_seam` keeps a neighbour list (pairs within the repulsion range plus a
  0.1 nm skin, rebuilt once a bead has moved 0.05 nm) instead of rebuilding a KD-tree every step, and accumulates forces with
  `np.bincount` instead of `np.add.at`, and applies the intra-lipid shape restraints only to lipids that something has pushed
  (a lipid at its starting coordinates has zero such force). The relaxed coordinates agree with the previous code to rounding error
  (1e-11 nm after 200 steps); `embed_complex` on KOR_Membrane1 (15,161 beads, 1200 steps) takes 16 s instead of 59 s.
  `align_frame_to_box` no longer scans 130 rotations of a frame that is already periodic (about 3 s per build; output
  unchanged, since such a frame was always returned as read). The unused `slicing.seam_clashes` (superseded by `inherent_pairs` and `created_pairs`) is removed.
- **The slice composition gate is graded against shell-stratified draws.** The control for the composition distance was the
  144 equal-size windows spread over the embedded cell, which rarely contain the protein, while a slice is cut around the
  complex and always holds its annular shell (cholesterol and PIP2 are enriched there). The control is now 5000 random
  re-draws of the slice that keep its number of lipids in each shell of 0.5, 1.0, 1.5, 2.0 and 3.0 nm around the protein
  (`packing.shell_stratified_null`, `Settings.slice_shell_edges_nm`, `Settings.slice_null_draws`). The grading is unchanged
  (PASS up to the 95th percentile, WARNING up to the 99th, FAIL above); the percentile against the equal-size windows is
  still recorded as `composition_percentile_uniform_windows`. On the 50 µs frames cut around the GCGR complex, a slice with 10 %
  of its lipids relabelled as another species fails under both controls, and `GPR139_Membrane2`, whose lower leaflet failed
  against the equal-size windows (percentile 0.993), is at percentile 0.80 under the new control.

- **Five more 50 µs bundled membranes.** `KOR_Membrane4` and `KOR_Membrane8` complete the nine kappa opioid receptor
  runs, and `GPR139_Membrane2`, `GPR139_Membrane3` and `GPR139_Membrane4` join `GPR139_Membrane5`, for 13 frames
  (9 KOR, 4 GPR139). Each is the unmodified 50 µs frame of its run (runs 1 and 6-9 of GPR139 had not reached 50 µs). `--cg 1`
  now draws from four GPR139 frames, `--runs N` takes the first N of the longer series (`--runs 5 --cg 2` is now
  KOR_Membrane1-5 instead of 1, 2, 3, 5, 6), and the leaflet composition is unchanged to the whole percent. The ranges the
  documentation quotes for the bundled frames (for example the 8-frame tutorial tables) were measured on the original
  eight frames and were not re-measured at this step; the 18-frame entry above re-measures them.
- **The automatic box z is asymmetric, with 2.25 nm of water at each end.** z is the full extent of the complex and
  membrane (hydrogens included) plus 2.25 nm (22.5 A, the CHARMM-GUI water default; Park & Im 2026,
  doi:10.1016/j.jmb.2026.169672, and the CHARMM-GUI FAQ) above the highest and below the lowest atom, with equal
  clearances at both ends, instead of twice the larger distance from the bilayer midplane plus 1.5 nm. At equal padding
  the asymmetric box is shorter (a receptor reaching 4 nm out and 3 nm in: 10.0 nm against 11.0 nm at 1.5 nm), but the
  2.25 nm default can make a box, and so the atom count, larger than before; `--z-pad-nm 1.5` gives the smaller box.
  `--symmetric-box-z --z-pad-nm 1.5` (or `--symmetric-box-z` alone, `Settings.box_z_symmetric`) restores the earlier
  centred box. The water across the periodic boundary is never less than 2.0 nm or two cutoffs in the asymmetric
  layout. The `box` entry of `run_manifest.json` gains `z_layout`, `z_source`, the clearances, `midplane_fraction_z`,
  `periodic_z_gap_nm`, `symmetric_box_z_nm` and `estimated_z_reduction_pct` (against the centred box at the same padding).
  The `--box-nm` z check before backmapping uses the same rule.
- **Periodic xy check after slicing (reported, never enforced).** `--xy-buffer` now defaults to 1.2 nm, the smallest
  buffer that clears the check on the bundled KOR and GPR139 frames; 1.0 and 1.6 (two 0.8 nm lipid shells) remain available. The slice report gains `xy_check` with two different numbers. `estimated_shell_equivalents_per_side`
  is a geometric proxy: half the closest approach of the transmembrane region to its image, in 0.8 nm units.
  `voronoi_shells` (per leaflet) and `voronoi_shells_per_side` (the lower leaflet) count shells by molecular adjacency
  on the lipid coordinates: a periodic 2D Voronoi tessellation of the leaflet's lipid anchors and the receptor's
  heavy atoms within 1.5 nm of the midplane; first-shell lipids share a cell edge with a receptor atom, each next shell
  is the lipids adjacent to the previous one, with no fixed shell width. The lipid rows between the receptor and its
  own image are the smallest shell number of a lipid adjacent to an image's receptor atom, and each receptor owns half of
  them. The check also gives the lipids in the first three shells and the distance between the complex and its image in
  x and y. Fewer than 2 shells by either measure (Feng et al. 2023, JCTC, section 10.1, recommends at least 2-3;
  doi:10.1021/acs.jctc.2c01246) or a complex closer to its image than the 1.2 nm cutoff is logged as a WARN and listed
  in `xy_check.flags`; no dimension changes. The adjacency measure follows the idea of Voronoi nearest-neighbour lipid
  shells (Nguyen et al. 2015, "Characterization of 3D Voronoi Tessellation Nearest Neighbor Lipid Shells"; "Molecular basis
  for the regulation of membrane proteins through preferential lipid solvation") but is not a re-implementation of
  them, and a count of two shells here is not a statement of CHARMM-GUI compliance. `python -m membraneforger.equilibration`
  also reports, over every analysed frame, the closest approach of the protein (and of its transmembrane slab) to its own
  image in x and y.
- **The GM3 ceramide amide is restrained during `emres`.** In the CHARMM36 topology the torsion C2S-NF-C1F-C2F
  (`CTL1 NHL C CTL2`) has a zero force constant and no DIHRES row covered the amide, so nothing but two symmetric
  planarity terms resisted its rotation. In one test build (GCGR, 27 GM3) the restrained minimization turned one amide from
  -173.5 to -70.7 degrees, which the audit then counted as a cis bond; backmapping had produced it trans. `GLPA.itp` and
  `GM3.itp` gain the row `6 4 56 58 1 180.0 2.5 DIHRES_FC` (the `map.dat` `[ trans ]` amide definition) after the C4=C5 row,
  so the DIHRES block has 24 rows. The row acts only under `-DDIHRES`, i.e. in `emres`; the unrestrained `em` that
  follows keeps the amide trans. The GM3 stereochemistry check places each ceramide trans bond in a band, trans
  (|dihedral| >= 150), twisted (30 to 150) or cis (<= 30), and `bands_by_bond` in the report and in the backmapping
  isomer review shows them; a bond is still refused below 90 degrees, and one between 90 and 150 degrees is reported, not
  refused. PSM has the same unrestrained amide and is unchanged here.

- **Ligands are frozen during minimization.** `index_ini.ndx` gains a trailing `LIG` group (the heavy atoms of the ligand
  molecules, i.e. every non-protein residue of the input, a subset of `Protein_LIG`; hydrogens stay free so EM can correct any that were synthesized), and both minimizations (`emres` and `em`) set `freezegrps = LIG` with
  `freezedim = Y Y Y`, so a ligand keeps its placed coordinates and the receptor, lipids and solvent relax around it.
  Validation fails the build if a ligand atom moved during EM, and the audit accepts the optional `LIG` group. Systems
  without a ligand are unchanged. A deep clash with a frozen ligand can no longer be relieved by moving the ligand, so
  it shows up as an Fmax or contact failure that names the ligand pair.

- **N-acylated N termini and S-palmitoyl cysteine.** `GLYP` (N-palmitoyl glycine: the CHARMM `GLYM` N-myristoyl
  glycine of `toppar_all36_lipid_prot.str` with the chain extended to C16 using the palmitate atom types and charges of
  `CYSP`) is a protein residue, and `merged.hdb` gains hydrogen entries for `CYSP` and `GLYP`, so both can be given as
  heavy atoms in the input and are protonated by pdb2gmx. A chain whose first residue is `GLYP` gets the `None` N
  terminus (its backbone N carries the acyl chain). Built for the Galpha N terminus of the receptor-Gs complexes
  (Met1 removed, Gly2 N-palmitoylated, Cys3 S-palmitoylated); the acyl coordinates are the user's, as for `CYSG`.
- **Cleanup, no change to any build output.** The two `grompp` rebuilds of the final audit (`as_built`, `posres`) run side by side
  instead of one after the other (same files, same gates; about 25 s less on a 270k-atom system). Removed `embedding.trim_membrane`
  and its tests: nothing called it since `slice_membrane_cg` replaced it. `relax_seam` asks the complex's KD-tree only about the
  beads that can be within reach before the next neighbour-list rebuild instead of every bead every step (the query was half of the
  embedding time); relaxed coordinates and reports are bit-identical, embedding the example complex takes 8 s instead of 13 s. A few
  lint-level simplifications (`prenyl.py`, `solvation.py`, `backbone_check.py`).

## 1.1.0 (2026-10-18)

MembraneForger now needs only an all-atom structure. It orients the complex in the membrane, embeds it in a bundled
pre-equilibrated Martini 3 cell membrane, cuts the membrane to size, and validates every stage before and after
backmapping.

Two defaults changed since 1.0.0, and the review decisions below change more. Commands written for 1.0.0 may need updating:

- **Orientation is on by default** (`--orientation auto`). An input with several protein chains now needs
  `--orient-chain`, and PPM needs `--nterm-side` when no OPM entry matches. Add `--orientation none` to use your
  coordinates as given, as 1.0.0 did.
- **Intermediates move to `<out>/int/`.** `oriented.pdb`, `membrane.pdb`, `boxed.gro`, the minimization files and
  the other steps on the way to `em.gro` are kept there instead of in the top-level output directory.

### Review decisions, 50 µs frames and repository layout

- **Review decisions (defaults changed).**
  - The slice window is centred by default; the offset search is opt-in (`--slice-offset-search`). Construction deviation median/95th/max on the eight bundled frames: 0.71/1.88/2.19 % centred, 1.55/3.39/4.87 % searched.
  - Counterions default to `additive` (neutralizing ions plus the requested salt pairs); `--counterion-mode inclusive` restores the old behaviour. The manifest and log report neutralizing ions, salt pairs, Na/Cl totals and ionic strength separately.
  - The slice-stage thickness record was dropped from the report by a name-collision in `all_records()`; it is now graded (3 % PASS / 5 % WARNING). Protein tilt and insertion depth at the slice are diagnostics (NOT RUN), since slicing does not move the complex.
  - A build into an `--out` that already holds an earlier build is refused unless `--overwrite` is given; checkpoints and trajectories also need `--overwrite-restart`. Slurm reruns into an existing folder must pass `--overwrite` (for example through `EXTRA`).
  - The default `--out` is `./<all-atom structure stem>_membraneforger` for a single build and for `--runs`; duplicate run folders are refused.
  - Geometry options are in nm: `--box-nm`, `--bilayer-z-nm`, `--fit-max-core-rmsd-nm`. The Å spellings still work with a conversion warning. `--no-slice-offset` is a hidden no-op.
  - New accessible-shell-area normalization of the lateral headgroup RDF (`rdf.lateral_rdf_shell`), reported separately and not used by any gate; `examples/validate_rdf_normalization.py` compares it with the existing curve and with random geometry-matched references.

- **Definitions of the graded quantities** (tutorial 5.13): the formulas the code computes for the Voronoi area, g(r), the
  protein-density profile, thickness, tilt, core water, interdigitation, ion count, drift, S_CD, MSD, K_A and leaflet
  tension, with the conventions that were implicit (S_CD sign, fit windows, periodic-cell D, anchor-based APL). The
  composition distance is written D_comp. The seam-repulsion docstring now states the force and the potential.
- **The coarse-grained frame is graded before embedding** (gate 0, `membrane_validation.md`): both leaflets populated, absolute
  leaflet APL and bilayer thickness, bilayer tilt, lipids on the wrong leaflet, broken molecules and lipid-protein bead
  overlaps, as PASS / WARNING / FAIL records. The eight bundled frames pass. A FAIL stops the build
  unless `--cg-validate no`.
- **Repository layout.** The repository root is now `README.md`, `LICENSE.txt`, `AUTHORS`, `CITATION.cff` and the
  `membraneforger/` folder, as in BaNDyT. `forcefield/`, `backmap_data/`, `examples/`, `docs/`, `slurm/`,
  `CHANGELOG.md` and `ruff.toml` moved into `membraneforger/` (`python -m membraneforger` still runs from the root;
  Slurm: `bash membraneforger/slurm/setup.sh`). The command-line, tutorial, advanced and troubleshooting guides are back in
  `docs/` and `CITATION.cff` is back in the root; both had been moved into `archive/`, which broke the README links.
  `archive/` (the unmaintained 0.1/0.2 workflow, with its licence texts and notices for the vendored mstool and Martini
  files) is removed from main; commit `7e26de9` still holds it. `membraneforger/cpu.submit` is now
  `slurm/examples/array_cases.sbatch`, `membraneforger/example.py` is `examples/build_from_python.py`, the module map
  is `docs/modules.md` and `test_contact_gates.sbatch` is in `slurm/examples/`. The README is shorter. No code logic,
  option, output or data file changed; only the folders the program looks in for its bundled files.
- **Bundled frames and example files have clearer names.** `KOR1` to `KOR9` are now `KOR_Membrane1` to `KOR_Membrane9`,
  `GPR5` is `GPR139_Membrane5`, and `6WHC_MTZP_*` is `GCGR_MTZP_*`; the tutorial and guides call the example complex
  GCGR. `--cg` still accepts the old names (`KOR5`, `GPR5`). Output folders of `--runs` take the new names.
- **Bundled membranes are now 50 µs frames.** The 18 frames at 30 µs are replaced by the 50 µs frame of every
  simulation that reached 50 µs: `KOR1`, `KOR2`, `KOR3`, `KOR5`, `KOR6`, `KOR7`, `KOR9` and `GPR5` (the number is the
  simulation run, so the numbering has gaps). `KOR4`, `KOR8` and `GPR1` to `GPR4`, `GPR6` to `GPR9` are gone: the
  GPR139 series now holds one frame, so `--cg 1 --runs N` accepts N = 1 only. The earlier frames stay in the git
  history. The leaflet composition is unchanged at the precision of the table.
- **Tutorial numbers re-measured on the 50 µs frames.** Lipids removed by embedding, pocket volumes, single-helix
  pockets, seam removals, the slice-offset effect and the construction deviation now come from the eight bundled
  frames (`membraneforger/examples/measure_tutorial_numbers.py`); on these frames the offset search no longer reduces the whole-cell
  spread. The `KOR1` stage table and its RDF statements are re-measured as well. Remaining 30 µs-frame, GIPR and unmeasured statements in the tutorial were removed or replaced by 50 µs values; gate 0 is now in the tutorial's flow diagram and settings, `advanced.md` uses Upper/Lower like the other guides, and the README mstool pin matches the supported range (0.3.9 or 0.3.10). New tutorial figures and tables: the KOR1 membrane before and after embedding, the per-frame APL table (section 5.3) and the lipid density around the protein (section 5.6a), drawn by `examples/make_tutorial_figures.py`. Removed the unused `pipeline.refuse_wrong_stereochemistry` (the backmapping verdict already stops on a wrong configuration) and two unused variables in `audit.py`; the README steps and the module map now list gate 0, `contacts.py` and `stereo.py`.
- **Series and `--runs` limit come from the frames present.** The nine-frame limit is gone: `--runs` is bounded by
  the number of frames the series holds, and the error message names them; `--list-membranes` and the unknown-name
  error list the names that exist.
- **`--runs N`** builds the complex in N different bundled membranes, the first N frames of the `--cg 1` or `--cg 2`
  series (at most the number of frames the series holds), one validated system per run in `<out>/<frame>/`. `RUNS` in `membraneforger/slurm/run_membraneforger.sbatch` passes it.
- **Bundled frames by name.** `--cg NAME` builds in one particular bundled membrane (`--list-membranes` lists the names) instead of a random one. `--cg 1`, `--cg 2` and `--cg FILE`
  are unchanged.
- **Portable Slurm script.** `slurm/run_membraneforger.sbatch` keeps every cluster-specific value in three marked
  blocks (scheduler, software, this run) with working defaults, so only those are edited; submitted as is it builds
  the bundled 6WHC example. `slurm/examples/gemini_6WHC.sbatch` is the filled-in Gemini version.

### New

- **Single-input builds.** `--cg 1` (default) and `--cg 2` embed the complex in a bundled GPR139 or kappa opioid
  receptor membrane: the 50 µs Martini 3 frames of an asymmetric ten-species cell membrane (eight frames, see below), in
  `examples/preeq_cg_cellmem/`. `--cg FILE --embed` embeds into a frame of your own.
- **Membrane orientation** from an exact OPM/OPRLM entry or a local PPM 3.0 run, applied to the whole complex as one
  rigid body (`--orientation`, `--orient-chain(s)`, `--nterm-side`, `--pdb-id`, `--ppm-exe`).
- **`--orient-residues`** orients on a transmembrane segment only, or with `--orientation none` names the embedded
  segment that sets the bilayer centre.
- **`--embed-site free`** places a small protein, such as a single transmembrane helix, on unbroken membrane away
  from the frame's receptor hole.
- **Automatic box (`BOX = auto`).** The coarse-grained membrane is cut to the complex plus `--xy-buffer` before
  backmapping, lipid by lipid under periodic boundaries, with a density-preserving window offset and seam
  relaxation. `--box X Y Z` sets the box instead.
- **Slice gate** before backmapping: per-leaflet Voronoi area per lipid, composition, lateral headgroup RDF,
  thickness and protein orientation against the source membrane (`--apl-validate`, `--apl-tolerance`,
  `--rdf-validate`, `--no-slice-offset`).
- **Membrane validation report** for every build: `membrane_validation.md` / `.json`, a per-lipid table and figures,
  including per-species density around the protein.
- **Equilibration gates.** `python -m membraneforger.equilibration` grades convergence, order parameters, diffusion,
  area compressibility and leaflet tension on a finished trajectory.
- **Lipid composition edits** with `--dellipid` and `--addlipid`.
- **Slurm support.** `slurm/setup.sh` builds a self-contained environment (Python packages, GROMACS, PPM 3.0
  compilation) and `slurm/run_membraneforger.sbatch` runs one structure per array task.

### Changed

- A membrane contact or bond crossing found before EM no longer rejects a backmapping seed or stops the build: it is logged as a
  warning and the check after EM (0.6 of Rmin, no crossings) decides. Another seed leaves the same overlaps (the quick start and 28
  GLP1R builds start with 23 to 585 such pairs) and plain EM removes them, so retrying only added minutes.
  `membrane_overlap_before_em = "stop"` restores the earlier behaviour.
- **Ligand force-field packages trimmed.** The four packages under `forcefield/` (MTZP, MRTR, MSEM, V6G) keep only the files the build reads (the ligand `.top`, `charmm36.ff/ffbonded.itp`, and for V6G `V6G_gmx.top`, `V6G_base_ff_params.itp` and `charmm36.ff/V6G_ffbonded.itp`) plus their `.pdb` and `posre` files; the unused copies of `charmm36.ff` inside them are gone (`forcefield/` 64 MB to 22 MB). The build uses the shared `forcefield/charmm36.ff/`, so no output changes.
- Lipids that overlap the embedded complex are pushed aside at the coarse-grained level, and only those still
  overlapping are removed. An empty pocket larger than 1.0 nm³ in a leaflet stops the build.
- Minimization runs first with the lipid dihedral restraints, then without them, and both are audited.
- When minimization ends above the force target, the log names the atom and its neighbours, and
  `em_clash_trace.json` traces a lipid culprit back to the first stage at which it clashes.
- Disulfides are detected from the input geometry, listed in `run_manifest.json`, and their SG–SG distances are
  audited after minimization.
- Every coarse-grained frame is checked for coordinates rotated relative to its box and is rotated back when needed.
  The bundled frames were corrected on disk.

### Fixed

- The GM3 stereochemistry audit makes every molecule whole across the periodic boundary before testing, using the
  `.gro` box or the PDB `CRYST1` record. A GPU `mdrun` writes minimization output with molecules wrapped into the
  cell atom by atom, which the audit read as inverted sugar stereocentres — a false positive that failed correct
  builds.
- GM3 backmapping: swapped glucose and galactose bead assignments, six wrong chirality definitions, the missing sialic
  acid C7 chirality definition and the missing ceramide trans definitions. Every GM3 sugar stereocentre is now
  checked in the built membrane.
- GM3 molecules split into CHARMM sugar residues, and GM3 and PIP2 in `.gro` stages, are read correctly.
- A `--box` z too short for the complex is refused before backmapping.

### Documentation

- The README is rewritten as a short getting-started guide. The full option table moved to
  `docs/cli_reference.md`, and orientation, membrane, box and output details moved to `docs/advanced.md`.
- New `docs/troubleshooting.md`.
- The bundled-example command in `examples/preeq_cg_cellmem/README.md` now includes `--orientation none`, which the
  multi-chain example needs under the new orientation default.

## 1.0.0 (2026-10-03)

Two-input pipeline: an all-atom protein–ligand complex plus one Martini 3 coarse-grained frame of the same complex
become a validated, energy-minimized CHARMM36/GROMACS system. The earlier four-stage workflow (0.1.0, 0.2.0) is kept
unchanged under `archive/` (removed in 1.1.0, see git history) and is no longer maintained. Tagged as `v1.0.0` without a GitHub release.

## 0.2.0 (2026-09-02) and 0.1.0 (2026-07-15)

The earlier four-stage workflow. See the GitHub releases.
