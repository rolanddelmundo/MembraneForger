# Pre-equilibrated coarse-grained cell membranes (Martini 3)

Eighteen frames of a single GPCR in an asymmetric, ten-species cell-membrane model, each taken at 50 µs of a
Martini 3 simulation (nine kappa opioid receptor frames and nine GPR139 frames). They are the bundled membranes of MembraneForger: `--cg 1` picks one of the GPR139 frames, `--cg 2`
one of the kappa opioid receptor frames, and `--cg NAME` (for example `--cg KOR_Run5`) a particular frame.
`python -m membraneforger --list-membranes` lists them, and `--runs N` builds one complex in the first N frames of a
series (at most as many as the series holds: nine for KOR, nine for GPR139), giving N replicate systems that differ in
their lipid arrangement.

| Files | Receptor | Replicates |
|---|---|---|
| κ-opioid receptor (Run 1) to (Run 9), typed `KOR_Run1` to `KOR_Run9` (files `KOR_Membranen_cg_cellmem.gro`) | kappa opioid receptor (PDB 8F7W) | 9 |
| GPR139 (Run 1) to (Run 9), typed `GPR139_Run1` to `GPR139_Run9` (files `GPR139_Membranen_cg_cellmem.gro`) | human GPR139 (PDB 7VUH) | 9 |

The number in a name is the replicate (run) of the simulation the frame was taken from: the frames are the 50 µs
frame of runs 1 to 9 of the kappa opioid receptor (8F7W) and of runs 1 to 9 of GPR139 (7VUH). Each is the unmodified `run50.gro` of its run. `--list-membranes` shows the names present.

Each frame holds about 60,000 beads in a cell of about 18.3 × 18.3 × 19.2 nm: the receptor (about 290 residues),
about 1,300 lipids, water and ions. The membranes were built with INSANE at CHOL:POPC:DOPC:POPE:DOPE:PSM:DPG3 =
25:20:20:5:5:15:10 (upper leaflet) and CHOL:POPC:DOPC:POPE:DOPE:POPS:DOPS:SAP6 = 25:5:5:20:20:8:7:10 (lower
leaflet). Composition at 50 µs, mole percent of each leaflet averaged over the 18 frames
(`python membraneforger/examples/leaflet_composition.py membraneforger/examples/preeq_cg_cellmem/KOR_Membrane?_cg_cellmem.gro membraneforger/examples/preeq_cg_cellmem/GPR139_Membrane?_cg_cellmem.gro`):

| Leaflet | CHOL | POPC | DOPC | POPE | DOPE | PSM | DPG3 | POPS | DOPS | SAP6 |
|---|---|---|---|---|---|---|---|---|---|---|
| Upper | 28 | 19 | 19 | 5 | 5 | 14 | 10 | 0 | 0 | 0 |
| Lower | 22 | 5 | 5 | 21 | 21 | 0 | 0 | 8 | 7 | 10 |

## Lipid contacts around the receptor

Number of lipids in contact with the receptor over the 50 µs of the simulation the frame comes from, per lipid species
and leaflet (the leaflet is assigned from the lipid's position relative to the bilayer midplane). A lipid counts when
any of its beads is within 5 Å (shell 0-5 Å) or 5-10 Å of any receptor bead, averaged over 501 frames (every 10th) of
each 5 µs segment; the first column, 0 µs, is the energy-minimized start. DPG3 counts as one molecule. A white cell
means no lipid of that species contacted the receptor in that leaflet.

| Simulation | Figure |
|---|---|
| 8F7W (kappa opioid receptor), run 5, the run of `KOR_Run5` | [KOR_Membrane5_lipid_contacts_0-50us.svg](figures/KOR_Membrane5_lipid_contacts_0-50us.svg) |
| GPR139, run 5, the run of `GPR139_Run5` | [GPR139_Membrane5_lipid_contacts_0-50us.svg](figures/GPR139_Membrane5_lipid_contacts_0-50us.svg) |

Each is a single replicate, so differences between species are not averaged over runs.

The figures come from the simulation trajectories, which are not part of the repository, with a MDAnalysis script (a
residue counts once per frame when any of its beads is within the cutoff of any receptor bead; segments `run5` to `run50`
at 5 µs each, every 10th frame). The text in the SVGs is editable Arial, 12 pt and larger.

`GCGR_MGCG_cg_cellmem.gro` and `GCGR_MGCG_prot-lig.pdb` are a complete input pair: the glucagon receptor–glucagon–Gs
complex (already oriented) and the coarse-grained membrane it was built in. The frame was simulated with GIP bound. They
are used by the tests:

```bash
python -m membraneforger --aa membraneforger/examples/preeq_cg_cellmem/GCGR_MGCG_prot-lig.pdb \
    --cg membraneforger/examples/preeq_cg_cellmem/GCGR_MGCG_cg_cellmem.gro --orientation none --out example_out
```

## GLP1R_MGLP: the example of the documentation

`GLP1R_MGLP_prot-lig.pdb` and `GLP1R_MGLP_cg_cellmem.gro` are the input pair of the build shown on the home page and in
the validation overview, and the example of [Your first build](../../docs/first_build.md). They are not part of the 18
frames: `--cg 1`, `--cg 2`, `--runs` and `--list-membranes` do not use them, so pass both files by path.

- **All-atom input** (`GLP1R_MGLP_prot-lig.pdb`, 9,951 atoms, no ligands and no water): the GLP-1 receptor (chain R) and
  the Gs heterotrimer (A, B, C) from the 7FIM template, a tirzepatide-bound GLP-1R-Gs complex (RCSB 7FIM), whose own
  peptide is tirzepatide. The peptide (chain P) in this build is the 30-residue GLP-1(7-36) sequence
  HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR, with a C-terminal amide.
- **Coarse-grained frame** (`GLP1R_MGLP_cg_cellmem.gro`, 24,127 beads, 11.08 x 11.08 x 20.68 nm): the Martini 3 complex
  in the membrane model above (393 lipids; its title line is that of an INSANE-built system). The files do not state
  how long it was simulated.

```bash
python -m membraneforger --aa membraneforger/examples/preeq_cg_cellmem/GLP1R_MGLP_prot-lig.pdb \
    --cg membraneforger/examples/preeq_cg_cellmem/GLP1R_MGLP_cg_cellmem.gro \
    --orientation none --name GLP1R_MGLP --prenyl-configuration yes --backbone-check yes \
    --backbone-restraints clipped \
    --strict-segments R:130-135,R:339-343,A:1-10,A:65-86,A:255-261,B:2-2,C:2-6,C:63-68,A:1-4,B:2-4 \
    --out example_out
```

A build takes about 9 minutes on 16 threads (`--ntomp 16`). From a clean checkout, the system has 370 lipids (190 upper,
180 lower), an audit of 20 of 20 checks, 0 of 679 rings pierced and no waters in the bilayer core, as in the published
build. Its water and ion counts differ by a few tenths of a percent (62,720 against 62,641 waters), so the atom count
(252,644 against 252,405) and the minimization differ slightly. [Your first build](../../docs/first_build.md) lists
what to compare.

Every frame is periodic in its box: `python membraneforger/examples/align_frames.py membraneforger/examples/preeq_cg_cellmem/*_cg_cellmem.gro` finds
no bead pairs of different lipids within 0.30 nm once wrapped. MembraneForger runs the same check on every frame it
reads (`align_frame_to_box`) and corrects a rotated frame with a warning that names the angle.
