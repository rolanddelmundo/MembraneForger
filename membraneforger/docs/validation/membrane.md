# Membrane quality checks { #5-validation }

What is measured on the membrane at each stage, and how to read areas per lipid, composition and thickness in `membrane_validation.md`.


## 5.1 What is measured, and where

Every stage is reduced to one record per lipid (anchor position, leaflet, species) and the heavy atoms of the
complex, so the same code measures the coarse-grained and the atomistic stages. The report's stage matrix:

| Validation | CG frame | Embed | Slice | Backmap | Minimized | Equilibrated | Final |
|---|---|---|---|---|---|---|---|
| CG frame quality (absolute, before embedding) | ✓ | | | | | | |
| Ring penetration / clashes (build) | | | ✓ | ✓ | ✓ | | |
| Voronoi APL (global and per species) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Lateral headgroup RDF | ✓ | ✓ | ✓ | | | | |
| Lipids around the protein (per species, per leaflet) | | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Bilayer thickness (global, local map) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Composition / leaflet asymmetry | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Z-density / core hydration | | | | | ✓ | ✓ | ✓ |
| Tail interdigitation | | | | ✓ | ✓ | ✓ | ✓ |
| TM helix tilt / insertion depth | ✓ | ✓ | ✓ (diagnostic) | ✓ | ✓ | ✓ | ✓ |
| Tail order S_CD | | | | | | ✓ | ✓ |
| Area / volume convergence | | | | | | ✓ | ✓ |
| Lateral diffusion, K_A, leaflet tension | | | | | | | ✓ |

The build runs the first five columns. The last two need a trajectory and are run afterwards with
`python -m membraneforger.equilibration` (section 5.9). The lateral RDF is confined to the coarse-grained stages
because the all-atom anchors (P, O3, NF) are not the Martini beads: a cross-resolution curve is reported in the
JSON but not graded. Everything ends in one record format (`membraneforger/qc.py`): metric, stage, leaflet, value,
units, reference, uncertainty, N, deviation, status (PASS / WARNING / FAIL / INSUFFICIENT SAMPLING / REFERENCE
NEEDED / NOT RUN) and the reason. Poor sampling is never turned into a PASS or a FAIL.

## 5.2 Two different areas per lipid

Keep these apart; the report does.

- **Global leaflet APL**: `APL_global = (A_xy - A_protein) / N_lipids`. It tests overall packing.
- **Local, per-lipid area**: the cell of each lipid in a 2D periodic Voronoi tessellation of its leaflet, generated
  from the headgroup anchors with the heavy atoms of the complex that lie between the midplane and the headgroup
  plane as additional generators whose cells are discarded. The protein footprint is therefore never assigned to a
  lipid, `sum(A_i) = A_xy - A_protein` exactly (A_protein is the summed area of the protein generators' cells), and the
  global APL is the mean of the per-lipid areas. This is an anchor-based area, one generator per lipid; it is not the
  all-atom APL@Voro sum of atom cells, so the two are not interchangeable.
- **Species APL**: the mean (and median, SD, IQR) of the per-lipid areas of that species, per leaflet.
  "Available area divided by the number of POPC" is not the APL of POPC in a mixed bilayer and is not computed.
- **Head-plane area**: a second tessellation of the phosphate/amide anchors alone, sterols left out because their
  ROH sits about 0.5 nm below the phosphate plane. This is the area per lipid head in the headgroup plane
  (62.9-66.7 A^2 in the KOR build at the embedded stage against 46.8-50.7 A^2 for the all-lipid value, the difference being the cholesterol).

## 5.3 Slicing and the global APL

The slice is compared with the embedded membrane in two ways, and only the first is a pass/fail criterion:

- **Construction check**: the leaflet APL of the slice against the Voronoi areas of the **same lipids in the
  uncut embedded membrane**. The cut keeps those lipids with their neighbours; only the new seam can change their
  areas, so this isolates what slicing did. PASS within 3 %, WARNING inside the range of 18 membranes (upper -4.87 to +4.92 %, lower -6.81 to +8.18 %, mean ± 3 SD, GCGR_MGCG complex,
  patch 10.07 × 11.83 nm), OUTLIER beyond it. An outlier is flagged and the build continues; more than 10 % is logged as ERROR (the cut looks
  faulty). `--apl-tolerance PERCENT` sets one symmetric limit instead.
- **Representativeness**: the slice against the whole embedded cell, and the lipid count against the count the
  reference APL predicts for the accessible area of the new cell. A finite crop around a protein samples the
  membrane next to that protein, not the cell average, so this is graded against the empirical distribution of
  equal-size windows cut everywhere in the embedded membrane (central 95 % PASS, 95-99 % WARNING) and never stops
  the build.

Measured on the bundled kappa opioid receptor frame KOR with the oriented glucagon receptor complex (GCGR)
embedded, sliced with the default settings (centred window; the values come from `membrane_validation.md`; the old-rule row is the lipid
count the all-beads-inside rule keeps in the same window, with the APL that count implies):

| Stage / algorithm | Upper lipids | Lower lipids | Upper APL (A^2) | Lower APL (A^2) | dAPL upper vs embed | dAPL lower vs embed | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| CG frame (frame's own receptor) | 671 | 631 | 48.0 | 51.0 | | | |
| Embedded CG membrane (reference) | 664 | 612 | 47.8 | 48.8 | reference | reference | |
| Old all-beads-inside slice | 177 | 160 | 57.6 | 52.3 | +20.6 % | +7.1 % | FAIL |
| New anchor slice, centred + relaxed seam | 210 | 196 | 48.5 | 42.7 | +1.6 % | -12.6 % | PASS |
| same lipids in the uncut membrane | 210 | 196 | 47.8 | 41.9 | construction: +1.57 % | +1.78 % | PASS |

The old rule deleted 69 lipids whose anchor was inside the window because one tail bead
crossed the edge. The new slice keeps them; the seam relaxation moved 222 lipids by 0.023 nm on average (0.30 nm at
most) and removed none. With the offset search (`--slice-offset-search`) the same frame keeps 407 lipids, with -1.21 % /
-10.26 % against the whole cell and -1.95 % / +3.23 % construction deviation.

Over all 18 bundled 50 us frames (36 leaflets, GCGR_MGCG complex, centred window) the construction deviation of the
new slice has a median of 1.44 %, a 95th percentile of 3.79 % and a largest value of 6.38 %. All 18 frames complete the slice step
(4 PASS, 14 PASS WITH WARNINGS) and no leaflet lies outside the range of the 18 membranes, so there is no outlier. With
`--slice-offset-search` the values over the same 36 leaflets are 1.64, 4.58 and 8.89 %. Six of the 36 leaflets are above the 3 % PASS level and are graded WARNING; the old
all-beads-inside rule would have failed on every frame (+7.7 to +26.9 % upper, +6.0 to +17.4 % lower, 61-91 fewer lipids). The whole-cell
deviation of a correct crop scatters more (sample standard deviation over the 18 membranes 3.7 % upper and 3.3 % lower leaflet, worst case 16.9 %, lower leaflet of κ-opioid receptor (Run 7)), which is why it is reported as representativeness
and not used to stop the build; of the 14 frames that end PASS WITH WARNINGS, eleven do so because of it.

The repaired slice therefore changes the packing of a leaflet by a median of 1.44 % against the same lipids in the uncut
membrane, and none of the 18 bundled frames is an outlier; it does not preserve it "perfectly", and the
report says by how much.

Area per lipid (A^2, Voronoi, protein footprint excluded) at each stage for the 18 bundled frames with the GCGR complex
(centred window; the last column is the construction deviation with `--slice-offset-search`). "Uncut" is the same lipids as the slice, in the embedded membrane; the construction
deviation is the slice against them. Head-plane is the area per phosphate/amide anchor (section 5.2).

| Frame | Leaflet | CG frame | Embedded | Slice | Uncut | Construction | Head-plane embedded | Head-plane slice | Construction, offset search |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| κ-opioid receptor (Run 1) | upper | 47.99 | 47.76 | 48.53 | 47.78 | +1.57 % | 65.70 | 63.81 | -1.95 % |
| κ-opioid receptor (Run 1) | lower | 51.04 | 48.79 | 42.67 | 41.92 | +1.78 % | 63.37 | 56.32 | +3.23 % |
| κ-opioid receptor (Run 2) | upper | 47.87 | 48.05 | 46.75 | 45.95 | +1.75 % | 66.68 | 66.86 | +1.10 % |
| κ-opioid receptor (Run 2) | lower | 51.66 | 49.25 | 42.08 | 41.76 | +0.76 % | 63.59 | 53.64 | +2.03 % |
| κ-opioid receptor (Run 3) | upper | 47.36 | 47.21 | 44.47 | 44.89 | -0.93 % | 66.26 | 60.51 | +1.58 % |
| κ-opioid receptor (Run 3) | lower | 52.11 | 50.58 | 44.83 | 46.38 | -3.35 % | 64.71 | 57.98 | +1.42 % |
| κ-opioid receptor (Run 4) | upper | 48.10 | 47.84 | 45.88 | 46.42 | -1.16 % | 65.77 | 60.43 | +1.11 % |
| κ-opioid receptor (Run 4) | lower | 50.80 | 49.31 | 45.94 | 45.85 | +0.20 % | 64.15 | 57.21 | +1.18 % |
| κ-opioid receptor (Run 5) | upper | 46.76 | 46.75 | 43.69 | 44.20 | -1.15 % | 65.34 | 63.06 | +1.49 % |
| κ-opioid receptor (Run 5) | lower | 51.63 | 49.55 | 42.81 | 41.83 | +2.35 % | 62.86 | 54.82 | +1.71 % |
| κ-opioid receptor (Run 6) | upper | 47.12 | 46.94 | 46.62 | 45.39 | +2.71 % | 65.87 | 67.30 | +0.56 % |
| κ-opioid receptor (Run 6) | lower | 51.92 | 50.20 | 42.65 | 44.31 | -3.75 % | 63.97 | 54.07 | +1.80 % |
| κ-opioid receptor (Run 7) | upper | 46.90 | 46.82 | 46.68 | 46.29 | +0.83 % | 66.27 | 64.38 | -0.38 % |
| κ-opioid receptor (Run 7) | lower | 52.72 | 50.75 | 42.15 | 41.46 | +1.67 % | 64.09 | 55.06 | +4.07 % |
| κ-opioid receptor (Run 8) | upper | 48.05 | 47.96 | 45.75 | 45.88 | -0.29 % | 66.20 | 64.51 | +2.42 % |
| κ-opioid receptor (Run 8) | lower | 51.20 | 49.23 | 42.72 | 43.02 | -0.70 % | 63.71 | 55.51 | +1.37 % |
| κ-opioid receptor (Run 9) | upper | 47.75 | 47.56 | 46.37 | 45.97 | +0.87 % | 66.30 | 63.20 | +0.18 % |
| κ-opioid receptor (Run 9) | lower | 51.89 | 50.07 | 43.81 | 43.83 | -0.05 % | 64.06 | 56.93 | +3.13 % |
| GPR139 (Run 1) | upper | 46.87 | 46.86 | 44.76 | 43.92 | +1.90 % | 64.77 | 62.45 | +1.35 % |
| GPR139 (Run 1) | lower | 50.12 | 48.81 | 45.34 | 44.86 | +1.08 % | 63.43 | 60.56 | +3.72 % |
| GPR139 (Run 2) | upper | 47.39 | 47.38 | 44.86 | 46.70 | -3.93 % | 64.99 | 58.74 | +0.41 % |
| GPR139 (Run 2) | lower | 50.06 | 48.57 | 42.56 | 43.16 | -1.39 % | 63.32 | 58.00 | +2.30 % |
| GPR139 (Run 3) | upper | 46.57 | 46.62 | 46.01 | 46.19 | -0.38 % | 64.96 | 64.14 | +0.57 % |
| GPR139 (Run 3) | lower | 50.85 | 48.59 | 41.82 | 39.31 | +6.38 % | 62.10 | 55.88 | +8.89 % |
| GPR139 (Run 4) | upper | 46.49 | 46.69 | 47.65 | 47.26 | +0.83 % | 65.33 | 64.47 | +1.88 % |
| GPR139 (Run 4) | lower | 51.24 | 48.82 | 45.21 | 43.68 | +3.50 % | 62.46 | 56.49 | +6.13 % |
| GPR139 (Run 5) | upper | 46.86 | 46.81 | 42.49 | 43.37 | -2.03 % | 65.51 | 61.49 | +2.95 % |
| GPR139 (Run 5) | lower | 51.39 | 49.83 | 45.61 | 46.03 | -0.91 % | 63.68 | 59.39 | +3.35 % |
| GPR139 (Run 6) | upper | 46.76 | 46.79 | 48.39 | 48.72 | -0.67 % | 65.60 | 65.46 | -0.31 % |
| GPR139 (Run 6) | lower | 51.51 | 49.77 | 44.68 | 43.92 | +1.72 % | 63.21 | 56.93 | +3.06 % |
| GPR139 (Run 7) | upper | 46.93 | 47.02 | 45.77 | 46.14 | -0.81 % | 65.22 | 60.69 | +1.58 % |
| GPR139 (Run 7) | lower | 51.29 | 49.56 | 47.17 | 45.79 | +3.02 % | 63.75 | 57.96 | +2.67 % |
| GPR139 (Run 8) | upper | 47.65 | 47.56 | 45.99 | 46.04 | -0.11 % | 65.35 | 62.99 | -2.31 % |
| GPR139 (Run 8) | lower | 50.99 | 49.09 | 42.78 | 43.63 | -1.94 % | 63.72 | 55.99 | +1.13 % |
| GPR139 (Run 9) | upper | 47.52 | 47.41 | 49.81 | 49.07 | +1.50 % | 65.41 | 62.53 | +0.10 % |
| GPR139 (Run 9) | lower | 50.61 | 48.31 | 42.69 | 41.86 | +1.98 % | 62.37 | 56.75 | +1.31 % |

The κ-opioid receptor (Run 1) rows are the stage table above. With the centred window six leaflets cross the 3 % construction warning level
(inside the range of the 18 membranes: WARNING, PASS WITH WARNINGS); with the search eight of 36 do, and one of them, the lower leaflet of GPR139 (Run 3) at +8.89 %, lies outside the range
and is flagged as an outlier (the build continues).

## 5.4 Composition and leaflet asymmetry

For each leaflet and species the report gives N and the mole fraction in the reference and in the slice, the
difference in mole percent, the sampling standard deviation a random crop of that many lipids would have, and the
composition distance `D_comp = 0.5 * sum |x_slice - x_reference|` (the total variation distance). D_comp is graded against shell-stratified draws around the complex
(5000 random re-draws of the slice that keep its number of lipids in each shell of 0.5, 1.0, 1.5, 2.0 and 3.0 nm around the protein,
so the cholesterol and PIP2 enrichment next to the protein is part of the expectation and only the bulk the slice samples varies;
`packing.shell_stratified_null`). The percentile of the equal-size windows is still reported beside it, and a distance within three
times the multinomial expectation is accepted as before unless the percentile grade is already FAIL. Rare species (PIP2, GM3,
10-20 molecules in a cut) are shown with their N and flagged "(few)" below 10; their mole fractions move by one or
two points between reference and slice and their species APL has a standard deviation of 20-25 A^2 across molecules,
so a difference of a few percent in their mean carries no weight.

## 5.5 Species-specific APL

The species table (and `membrane_validation_species.png`) lists, per stage, leaflet and species: N, mean, median,
SD and head-plane area of the per-lipid Voronoi cells, the mole fraction, and the change against the reference.
In the KOR build the well-sampled species (here N >= 30; the code marks "few" only below 10) change by -15.2 to +3.2 % between the embedded membrane and
the slice (largest: lower CHOL -15.2 %, N = 50; upper DOPC +3.2 %, N = 45), a wider spread than the global check; upper DOPE, with 7
molecules, moves by +1.0 % and is marked. Cholesterol's cell (38.5 A^2 in the upper leaflet, 33.2 in the lower) is at the low end
of a phospholipid's (38-61 A^2 for N >= 10) because its anchor shares the plane with the phosphates it sits between;
the head-plane column, which excludes it, is the area a phospholipid head occupies among heads (50-75 A^2 for N >= 10).
Per-lipid areas are written to `membrane_validation_lipids.tsv`.

## 5.6 Bilayer thickness and protein orientation

Thickness is the distance between the median anchor z of the two leaflets (non-sterol lipids), plus a 1 nm local
map whose spread is reported. Protein orientation is the TM helix tilt, the insertion depth (mean z of the C-alpha atoms of a fixed residue set, relative to the midplane; the set is defined below) and an inversion flag. The TM helix tilt is the angle from z of the
mean axis of the transmembrane helices. Helices are found from the C-alpha trace alone (no chain labels, no database): a
run of regular helical residues (C-alpha i to i+3 within 0.45-0.55 nm and i to i+4 within 0.54-0.66 nm; runs up to 8 residues
apart that point within 37 degrees of each other are joined, so a proline-kinked helix stays one helix), cut to the part within
2.0 nm of the midplane, with at least 10 residues spanning at least 1.2 nm along z. A G protein or a peptide on the membrane
surface has no such helix and is left out without being named. Each helix axis is the leading eigenvector of the covariance
of its C-alpha atoms, pointed up; the unit axes are averaged and the angle of the mean to z is the tilt (antiparallel
helices therefore add up instead of cancelling). The helices are chosen once, in the embedded structure, and the same
residues are measured at every later stage, so a change between stages is movement of the protein and never a different
selection; if a later stage has different residues the tilt is not measured (INSUFFICIENT SAMPLING, with the reason). A
protein without a helix of that kind (a beta barrel, a surface protein) has no tilt and says so; a single-pass protein
has the tilt of its one helix, with N = 1 helix in the record (a tilt drift in an equilibration is graded only with at least 3 helices). The coarse-grained frame has no all-atom C-alpha trace, so
its protein tilt and insertion depth are not measured. The three incretin builds of 26 December 2026 read 9 / 6 / 7 degrees at the embedded stage (GLP1R_MGLP,
GCGR_MGCG, GIPR_MGIP; seven helices each, one structure each); a fit over the GPCRdb helix boundaries instead gives
12 / 8 / 11, because a kinked, outward-swung TM6 contributes only its intracellular half to the first. Treat the
absolute value as good to a few degrees; stage-to-stage changes cancel most of that, since the same residues are used.
The insertion depth is d = (1 / N) sum_i (z_i - z_mid) over the C-alpha atoms i of a residue set chosen once, in the embedded structure, and then
kept (z_mid is the midplane of the same frame; positive towards +z, wrapped by whole box heights). The set is the residues of the
transmembrane helices found above; a fold without such helices (a beta barrel) uses its C-alpha atoms within 2.0 nm of the midplane, if there are
at least 10 spanning at least 1.2 nm along z; a protein with neither (a surface protein) has no depth and is not graded. A different residue
set can be passed as `depth_residues` (residue numbers) to `protein_orientation`, for example the TM1-TM7 residues of a class B1 receptor from a
Wootten numbering table. Because the set is fixed, d changes only when the protein moves relative to the membrane; it no longer
changes when residues enter or leave a slab. Values are not comparable with the earlier slab depth (the heavy atoms within 1.5 nm of the midplane),
and the three incretin builds read different numbers.
Across slicing (gate 1) thickness is graded: it may change by 3 / 5 % (PASS / WARNING) against the embedded membrane.
Slicing only removes and shifts lipids and never moves the complex, so its tilt, insertion depth and side of the membrane are the embedded values to
rounding; they are reported at the slice stage as diagnostics (NOT RUN, deviation 0.0) and graded where they can change,
across backmapping and minimization (TM helix tilt 2 / 5 degrees, depth 1 / 2.5 A; on the three incretin builds backmapping does not move the protein and minimization changes the tilt by 0.00-0.17 degrees: 0.00-0.02 in a rebuild of all three, up to 0.17 recalculated on the earlier outputs). In the 50 us KOR example embedding changes thickness by 0.1 %
(42.58 to 42.63 A) and slicing by -0.8 % (42.29 A, PASS). An earlier version of the report dropped this
slice-stage thickness record: its merge with the gate's own records compared metric names across all stages, so the
`bilayer thickness` of the CG frame and of the embedded membrane hid the slice's. It is now compared with the gate's records only.

## 5.6a Lipids around the protein

The lateral RDF above is lipid to lipid; how each species is distributed around the protein is a separate profile
(`rdf.protein_density_profiles`, section "Lipids around the protein" of `membrane_validation.md`, figure
`membrane_validation_protein_density.png`). For every lipid of a leaflet it takes the in-plane distance from the
headgroup anchor to the nearest protein heavy atom of the protein's cross-section at headgroup depth (within 0.6 nm
of the leaflet's median anchor z). Each distance shell's membrane area is measured on a 0.05 nm grid (the protein is
not a cylinder), and the species' density is divided by its mean density over the leaflet's lipid-accessible area:
1 = as common as anywhere, > 1 enriched next to the protein, < 1 depleted. One frame puts zero or one molecule of a
species in each shell, so the figure shows the cumulative ratio, the density within R over the leaflet mean (a
depletion-enrichment index), which tends to 1 far from the protein; the table gives its value at 10 A, the first
shell, with the counting uncertainty (ratio / sqrt(n)). The cross-section is taken at headgroup depth because a
tilted helix shifts laterally by up to 2 nm across a leaflet: against all protein atoms of the leaflet, even the
total lipid density read 1.3-1.4 at the protein for a single-pass protein tilted 53 degrees (0.9-1.1 at headgroup
depth). The CG frame stage is left out: its protein is the frame's own receptor, not the complex.

![All-lipid density around the protein, slice stage, 18 bundled frames](../figures/protein_density_by_frame.png)

*Figure 2. Cumulative density of all lipids within R of the protein over the leaflet mean, slice stage, GCGR complex,
for each bundled frame and leaflet; 1 = as common as anywhere. The first shell (R = 10 A) is marked.*

Ratio at 10 A, with the lipids in the shell and in the leaflet in brackets:

| Frame | Upper, embedded | Upper, slice | Lower, embedded | Lower, slice |
|---|---|---|---|---|
| κ-opioid receptor (Run 1) | 0.91 (22/664) | 0.97 (23/210) | 1.55 (66/612) | 1.43 (67/196) |
| κ-opioid receptor (Run 2) | 0.93 (23/665) | 0.92 (22/219) | 1.68 (66/606) | 1.45 (66/192) |
| κ-opioid receptor (Run 3) | 1.06 (26/676) | 1.03 (26/231) | 1.29 (53/591) | 1.21 (53/184) |
| κ-opioid receptor (Run 4) | 1.04 (25/665) | 1.00 (24/225) | 1.27 (53/603) | 1.24 (52/179) |
| κ-opioid receptor (Run 5) | 1.14 (29/676) | 1.09 (29/235) | 1.61 (64/598) | 1.46 (64/196) |
| κ-opioid receptor (Run 6) | 1.04 (25/675) | 1.04 (24/218) | 1.29 (52/591) | 1.19 (51/190) |
| κ-opioid receptor (Run 7) | 0.94 (24/684) | 0.96 (24/221) | 1.51 (58/591) | 1.25 (59/202) |
| κ-opioid receptor (Run 8) | 1.04 (26/667) | 1.01 (26/226) | 1.51 (62/606) | 1.34 (61/193) |
| κ-opioid receptor (Run 9) | 1.11 (27/674) | 1.11 (27/223) | 1.39 (58/600) | 1.29 (58/190) |
| GPR139 (Run 1) | 0.91 (23/664) | 0.91 (22/228) | 1.26 (53/594) | 1.31 (54/178) |
| GPR139 (Run 2) | 1.23 (31/662) | 1.27 (32/230) | 1.33 (53/601) | 1.25 (57/191) |
| GPR139 (Run 3) | 0.90 (23/672) | 0.96 (24/222) | 1.70 (68/605) | 1.44 (71/204) |
| GPR139 (Run 4) | 0.94 (24/674) | 0.98 (24/216) | 1.49 (59/598) | 1.45 (61/182) |
| GPR139 (Run 5) | 0.87 (22/674) | 0.84 (22/241) | 1.45 (60/595) | 1.40 (60/182) |
| GPR139 (Run 6) | 0.95 (24/673) | 1.01 (24/211) | 1.38 (57/593) | 1.33 (55/185) |
| GPR139 (Run 7) | 1.14 (28/671) | 1.14 (28/224) | 1.36 (57/597) | 1.35 (57/176) |
| GPR139 (Run 8) | 1.08 (27/667) | 1.06 (27/224) | 1.50 (60/608) | 1.34 (59/197) |
| GPR139 (Run 9) | 1.04 (26/665) | 1.07 (25/206) | 1.68 (68/614) | 1.55 (72/198) |

The lower leaflet is enriched next to the protein in every frame (1.19-1.70) and the upper leaflet ranges from 0.84
(GPR139 (Run 5)) to 1.27 (GPR139 (Run 2)). Figure 2 is drawn from the same centred slices as the table.

**Reading the minimized and trajectory .gro files.** The .gro format keeps 5 characters of a residue name (SAPI25 is
written SAPI2) and the GM3 topology splits each molecule into four residues (CER160 BGLC BGAL ANE5AC, written CER16
BGLC BGAL ANE5A). The minimized stage and the equilibration frames therefore take their molecules from the build's
topology (`topol.top` and its .itp files), which is exact; without a topology that matches the file, the residue
names are mapped back with those two rules. A molecule that is neither lipid, protein nor solvent is reported
(`WARNING`, "molecules identified") and left out of every measurement.
