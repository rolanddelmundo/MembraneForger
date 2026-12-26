"""Packing, composition, RDF and QC: Voronoi areas per lipid, global and species APL, composition, lateral RDF under PBC.

Synthetic membranes with known answers, plus the real GCGR frame cut and compared with itself.
"""
import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

from membraneforger.pipeline import log_slice_gate, slice_outlier_suffix

from .common import AA_PDB, CG_GRO, MAPPING, REPO, mf

CELL = [8.0, 8.0, 12.0]
MIDPLANE = 6.0
SETTINGS = mf.Settings()
# the configured RDF criteria: first-shell shift PASS within 0.5 A, WARNING within 1.0 A, FAIL beyond or above 3 x counting noise
RDF_CRITERIA = (SETTINGS.rdf_max_peak_shift_a, SETTINGS.rdf_max_noise_units, SETTINGS.rdf_peak_warning_a)


def lattice(nx, ny, spacing, z, name="POPC", jitter=0.0, seed=0, spread=0.2):
    """A square lattice of two-bead lipids (PO4 head at z, tail bead 1 nm towards the midplane and `spread` along x)."""
    rng = np.random.default_rng(seed)
    out = []
    for i in range(nx):
        for j in range(ny):
            x, y = (i + 0.5) * spacing + jitter * rng.normal(), (j + 0.5) * spacing + jitter * rng.normal()
            tail = z - 1.0 if z > MIDPLANE else z + 1.0
            beads = [{"atom": "PO4", "x": x, "y": y, "z": z}, {"atom": "C1A", "x": x + spread, "y": y, "z": tail}]
            out.append({"cg": name, "aa": name, "cls": "phospholipid", "beads": beads, "xyz": np.array([[b["x"], b["y"], b["z"]] for b in beads])})
    return out


def bilayer(nx=10, ny=10, spacing=0.8, jitter=0.0, species=("POPC",), spread=0.2):
    """Two lattice leaflets; species are assigned round-robin so every species has a known count."""
    upper = lattice(nx, ny, spacing, MIDPLANE + 2.0, jitter=jitter, seed=1, spread=spread)
    lower = lattice(nx, ny, spacing, MIDPLANE - 2.0, jitter=jitter, seed=2, spread=spread)
    for k, mol in enumerate(upper + lower):
        mol["cg"] = mol["aa"] = species[k % len(species)]
    return upper + lower


class Voronoi(unittest.TestCase):
    def test_a_square_lattice_gives_one_cell_of_spacing_squared_per_lipid(self):
        box = np.array([8.0, 8.0])
        points = np.array([[(i + 0.5) * 0.8, (j + 0.5) * 0.8] for i in range(10) for j in range(10)])
        areas = mf.periodic_voronoi_areas(points, box)
        self.assertEqual(len(areas), 100)                                     # one value per lipid
        self.assertTrue(np.allclose(areas, 0.64, atol=1e-6))
        self.assertAlmostEqual(float(areas.sum()), 64.0, places=6)            # the cells tile the periodic cell exactly

    def test_cells_tile_the_cell_with_jittered_points_and_extra_generators(self):
        rng = np.random.default_rng(3)
        points = rng.uniform(0, 8, size=(60, 2))
        extra = rng.uniform(3, 5, size=(200, 2))                               # a dense "protein" in the middle
        areas = mf.periodic_voronoi_areas(points, np.array([8.0, 8.0]), extra)
        protein = mf.periodic_voronoi_areas(extra, np.array([8.0, 8.0]), points)
        self.assertAlmostEqual(float(areas.sum() + protein.sum()), 64.0, places=5)  # lipid cells + discarded protein cells = A_xy
        self.assertTrue((areas > 0).all())

    def test_a_lattice_bilayer_has_the_lattice_apl_in_both_leaflets(self):
        stage = mf.cg_stage("t", bilayer(), [], CELL, MIDPLANE)
        measure = mf.measure_packing(stage)
        for leaflet in ("upper", "lower"):
            self.assertEqual(measure[leaflet]["lipids"], 100)
            self.assertAlmostEqual(measure[leaflet]["apl_A2"], 64.0, places=4)
            self.assertAlmostEqual(measure[leaflet]["protein_area_nm2"], 0.0, places=6)
        self.assertEqual(sum("voronoi_area_nm2" in r for r in stage["lipids"]), 200)   # one area per lipid

    def test_the_protein_footprint_is_removed_from_the_lipid_area(self):
        membrane = [m for m in bilayer() if not (3.0 < m["beads"][0]["x"] < 5.0 and 3.0 < m["beads"][0]["y"] < 5.0)]  # a 2 x 2 nm hole, 4 lipids
        rng = np.random.default_rng(0)
        protein = [{"atom": "CA", "x": 10 * x, "y": 10 * y, "z": 10 * z}
                   for x, y, z in np.column_stack([rng.uniform(3.1, 4.9, 400), rng.uniform(3.1, 4.9, 400), rng.uniform(3.0, 9.0, 400)])]
        stage = mf.cg_stage("t", membrane, protein, CELL, MIDPLANE)
        measure = mf.measure_packing(stage)
        for leaflet in ("upper", "lower"):
            self.assertEqual(measure[leaflet]["lipids"], 96)
            self.assertGreater(measure[leaflet]["protein_area_nm2"], 2.0)      # about the 4 nm^2 hole, less half a cell at its rim
            self.assertLess(measure[leaflet]["protein_area_nm2"], 5.5)
            self.assertLess(abs(measure[leaflet]["apl_A2"] - 64.0), 3.0)      # lipids next to the protein are not inflated by the hole
        without = mf.measure_packing(mf.cg_stage("t", membrane, [], CELL, MIDPLANE))
        self.assertAlmostEqual(without["upper"]["apl_A2"], 6400.0 / 96, places=3)   # without the protein the hole is assigned to lipids


class Species(unittest.TestCase):
    def test_species_apl_is_the_mean_cell_of_that_species_and_n_is_reported(self):
        stage = mf.cg_stage("t", bilayer(species=("POPC", "CHOL", "SAP6", "POPC"), jitter=0.01), [], CELL, MIDPLANE)
        measure = mf.measure_packing(stage)
        rows = mf.species_table(stage)
        by = {(r["leaflet"], r["lipid"]): r for r in rows}
        self.assertEqual(by[("upper", "POPC")]["n"], 50)
        self.assertEqual(by[("upper", "CHOL")]["n"], 25)
        self.assertAlmostEqual(by[("upper", "CHOL")]["apl_mean_A2"], 64.0, delta=1.0)      # the local cell, not 6400 / 25
        self.assertAlmostEqual(by[("lower", "SAP6")]["mole_fraction"], 0.25, places=6)
        self.assertIsNone(by[("upper", "CHOL")]["head_apl_mean_A2"])                        # sterols have no head-plane cell
        self.assertAlmostEqual(measure["upper"]["head_apl_A2"], 6400.0 / 75, places=3)         # the 75 heads alone share the plane
        self.assertIsNotNone(by[("upper", "POPC")]["head_apl_mean_A2"])
        self.assertTrue(all(r["well_sampled"] for r in rows))

    def test_composition_distance_and_finite_crop_noise(self):
        reference = Counter({"POPC": 60, "CHOL": 30, "SAP6": 10})
        self.assertAlmostEqual(mf.composition_distance(reference, Counter({"POPC": 6, "CHOL": 3, "SAP6": 1})), 0.0)
        self.assertAlmostEqual(mf.composition_distance(reference, Counter({"POPC": 10})), 0.4)
        self.assertGreater(mf.expected_composition_distance(reference, 20), mf.expected_composition_distance(reference, 200))
        table = mf.composition_table({"upper": {"composition": dict(reference)}, "lower": {"composition": dict(reference)}},
                                     {"upper": {"composition": {"POPC": 30, "CHOL": 15, "SAP6": 5}}, "lower": {"composition": {"POPC": 50}}})
        self.assertAlmostEqual(table["upper"]["distance"], 0.0)
        self.assertTrue(table["upper"]["within_finite_crop_variability"])
        self.assertFalse(table["lower"]["within_finite_crop_variability"])
        self.assertIn("POPC", table["lower"]["flagged_species"])


class LateralRDF(unittest.TestCase):
    def test_rdf_of_a_periodic_lattice_peaks_at_the_lattice_spacing_and_is_the_same_in_every_image(self):
        rng = np.random.default_rng(7)
        points = np.array([[(i + 0.5) * 0.8, (j + 0.5) * 0.8] for i in range(10) for j in range(10)]) + 0.05 * rng.normal(size=(100, 2))
        curve = mf.lateral_rdf(points, np.array([8.0, 8.0]))
        features = mf.rdf_features(curve)
        self.assertAlmostEqual(features["first_peak_A"], 8.0, delta=1.5)                    # the smoothed first shell sits at the spacing
        self.assertGreater(features["first_peak_height"], 1.5)
        shifted = mf.lateral_rdf(np.mod(points + 3.3, 8.0), np.array([8.0, 8.0]))      # the same arrangement, moved across the boundary
        self.assertTrue(np.allclose(curve["g"], shifted["g"], atol=1e-9))

    def test_rdf_normalisation_of_random_points_is_one(self):
        rng = np.random.default_rng(5)
        points = rng.uniform(0, 20, size=(4000, 2))
        curve = mf.lateral_rdf(points, np.array([20.0, 20.0]))
        self.assertAlmostEqual(float(curve["g"][5:].mean()), 1.0, delta=0.03)

    def test_an_unchanged_periodic_arrangement_passes_the_comparison(self):
        stage = mf.cg_stage("a", bilayer(jitter=0.08), [], CELL, MIDPLANE)
        same = mf.cg_stage("b", bilayer(jitter=0.08), [], CELL, MIDPLANE)
        comparison = mf.rdf_comparison(mf.leaflet_rdfs(stage), mf.leaflet_rdfs(same), *RDF_CRITERIA)
        self.assertEqual(comparison["status"], "PASS")
        for leaflet in ("upper", "lower"):
            self.assertEqual(comparison["leaflets"][leaflet]["all"]["first_peak_shift_A"], 0.0)
            self.assertAlmostEqual(comparison["leaflets"][leaflet]["all"]["rms_difference"], 0.0)

    def test_a_dilated_arrangement_fails_the_comparison(self):
        stage = mf.cg_stage("a", bilayer(jitter=0.05), [], CELL, MIDPLANE)
        wide = mf.cg_stage("b", bilayer(nx=8, ny=8, spacing=1.0, jitter=0.05), [], CELL, MIDPLANE)   # the same cell, 1.0 nm lattice
        comparison = mf.rdf_comparison(mf.leaflet_rdfs(stage), mf.leaflet_rdfs(wide), *RDF_CRITERIA)
        self.assertEqual(comparison["status"], "FAIL")
        self.assertGreater(abs(comparison["leaflets"]["upper"]["all"]["first_peak_shift_A"]), 1.0)


class ProteinDensityProfiles(unittest.TestCase):
    """Per-species density around the protein, relative to the leaflet mean, on a lattice with a known arrangement."""

    def stage(self):
        # a 12 x 12 nm cell, anchors on a 0.8 nm lattice at z 3 (lower) and 7 (upper); a protein column of radius 1 nm at the
        # centre reaching only the lower leaflet's headgroups (z 2.8-4); lipids within 2 nm of its axis are ENR, the rest
        # alternate POPC / CHOL
        lipids, k = [], 0
        for i in range(15):
            for j in range(15):
                x, y = 0.4 + 0.8 * i, 0.4 + 0.8 * j
                r = np.hypot(x - 6.0, y - 6.0)
                if r < 1.05:
                    continue
                name = "ENR" if r < 2.0 else ("POPC" if k % 2 else "CHOL")
                k += 1
                for leaflet, z in (("lower", 3.0), ("upper", 7.0)):
                    lipids.append({"index": len(lipids), "resname": name, "leaflet": leaflet, "x_nm": x, "y_nm": y, "z_nm": z,
                                   "z_range_nm": (z - 1.0, z + 1.0)})
        angles = np.linspace(0, 2 * np.pi, 40, endpoint=False)
        protein = np.array([[6.0 + rad * np.cos(a), 6.0 + rad * np.sin(a), z] for rad in (0.3, 0.6, 0.9) for a in angles
                            for z in (2.8, 3.4, 4.0)])
        return {"name": "test", "resolution": "cg", "box_nm": [12.0, 12.0, 10.0], "midplane_nm": 5.0, "lipids": lipids,
                "protein_nm": protein}

    def test_enriched_and_depleted_species_and_a_flat_total(self):
        profiles = mf.protein_density_profiles(self.stage())
        self.assertIsNone(profiles["upper"])  # no protein atom at the upper leaflet's headgroup depth
        lower = profiles["lower"]["curves"]
        self.assertGreater(lower["ENR"]["first_shell_ratio"], 3.0)            # all ENR sit next to the protein
        self.assertLess(lower["POPC"]["first_shell_ratio"] or 0.0, 0.5)       # none of the others do
        far = (lower["all"]["r_nm"] > 1.5) & (lower["all"]["r_nm"] < 2.8)
        self.assertLess(abs(np.nanmean(lower["all"]["density_ratio"][far]) - 1.0), 0.2)  # all lipids: flat beyond the annulus
        self.assertEqual(lower["all"]["n"], sum(c["n"] for name, c in lower.items() if name != "all"))

    def test_cumulative_ratio_matches_the_first_shell_and_tends_to_one(self):
        lower = mf.protein_density_profiles(self.stage())["lower"]["curves"]
        for c in lower.values():
            at_shell = int(np.argmin(np.abs(c["R_nm"] - 1.0)))
            if c["first_shell_ratio"] is not None:
                self.assertAlmostEqual(c["cumulative_ratio"][at_shell], c["first_shell_ratio"], places=2)
        self.assertLess(abs(lower["all"]["cumulative_ratio"][-1] - 1.0), 0.1)  # 3 nm out, most of the 12 nm cell

    def test_a_tilted_protein_is_measured_at_headgroup_depth(self):
        stage = self.stage()
        # add a long arm of protein deep in the lower leaflet (z 4.6, near the midplane), 2 nm off to the side: the
        # headgroup-depth cross-section ignores it, the whole-slab definition counts the lipids above it as next to it
        arm = np.array([[8.0 + 0.3 * k, 6.0, 4.6] for k in range(8)])
        stage["protein_nm"] = np.vstack([stage["protein_nm"], arm])
        head = mf.protein_density_profiles(stage)["lower"]
        whole = mf.protein_density_profiles(stage, band_nm=None)["lower"]
        column = self.stage()["protein_nm"]
        self.assertEqual(head["protein_atoms_in_slab"], int((np.abs(column[:, 2] - 3.0) <= 0.6).sum()))  # z 2.8 and 3.4, not the arm
        self.assertGreater(whole["curves"]["POPC"]["first_shell_n"], head["curves"]["POPC"]["first_shell_n"])

    def test_summary_json_and_markdown_table(self):
        summary = mf.membrane_report.density_summary(mf.protein_density_profiles(self.stage()))
        json.dumps(summary)  # serializable
        enr = summary["lower"]["species"]["ENR"]
        self.assertEqual(len(enr["r_A"]), len(enr["density_ratio"]))
        record = {"stages": [{"label": "Minimized", "protein_density": summary}]}
        table = mf.membrane_report.density_markdown(record)
        self.assertIn("**lower leaflet**", table)
        self.assertIn("| all lipids |", table)
        error = enr["first_shell_ratio"] / np.sqrt(enr["first_shell_n"])
        self.assertIn(f"{enr['first_shell_ratio']:.2f} ± {error:.2f} (N {enr['n']}/{enr['first_shell_n']})", table)
        framed = {"stages": [{"name": "cg_frame", "label": "CG frame", "protein_density": summary}]}
        self.assertIn("No stage", mf.membrane_report.density_markdown(framed))  # the frame's own receptor is not the complex


class QC(unittest.TestCase):
    def test_classification_tiers(self):
        self.assertEqual(mf.classify(2.0, 3.0, 5.0), "PASS")
        self.assertEqual(mf.classify(-4.0, 3.0, 5.0), "WARNING")
        self.assertEqual(mf.classify(8.0, 3.0, 5.0), "FAIL")
        self.assertEqual(mf.classify(None, 3.0, 5.0), "INSUFFICIENT SAMPLING")
        control = np.linspace(-1, 1, 200)
        self.assertEqual(mf.classify_percentile(0.0, control)[0], "PASS")
        self.assertEqual(mf.classify_percentile(0.97, control)[0], "WARNING")
        self.assertEqual(mf.classify_percentile(5.0, control)[0], "FAIL")
        self.assertEqual(mf.classify_percentile(0.0, control[:5])[0], "INSUFFICIENT SAMPLING")
        # one-sided (a deviation): the low tail is never a defect, the upper tail grades as before
        self.assertEqual(mf.classify_percentile(control.min() - 1.0, control, one_sided=True), ("PASS", 0.0))
        self.assertEqual(mf.classify_percentile(0.97, control, one_sided=True)[0], "WARNING")
        self.assertEqual(mf.classify_percentile(5.0, control, one_sided=True), ("FAIL", 1.0))
        self.assertEqual(mf.classify_percentile(0.0, control[:5], one_sided=True)[0], "INSUFFICIENT SAMPLING")

    def test_overall_status(self):
        rec = lambda status: mf.metric("m", "s", 1.0, "u", status=status)
        self.assertEqual(mf.overall_status([rec("PASS"), rec("PASS")])["status"], "PASS")
        self.assertEqual(mf.overall_status([rec("PASS"), rec("WARNING")])["status"], "PASS WITH WARNINGS")
        self.assertEqual(mf.overall_status([rec("PASS"), rec("INSUFFICIENT SAMPLING")])["status"], "INSUFFICIENT SAMPLING")
        self.assertEqual(mf.overall_status([rec("WARNING"), rec("FAIL")])["status"], "FAIL")
        self.assertEqual(mf.overall_status([rec("PASS")], required=("other",))["status"], "INSUFFICIENT SAMPLING")


class SliceGate(unittest.TestCase):
    """A lattice bilayer cut to half its size: the anchor rule keeps the lattice density, the old rule would not."""

    def test_anchor_crop_keeps_the_density_and_the_old_rule_loses_it(self):
        membrane = bilayer(nx=20, ny=20, spacing=0.8, jitter=0.03, species=("POPC", "DOPC", "CHOL", "POPE"), spread=0.5)  # tails cross edges
        cell = [16.0, 16.0, 12.0]
        solute = [{"atom": "CA", "resname": "ALA", "chain": "A", "resid": 1, "x": 60.0, "y": 60.0, "z": 60.0},
                  {"atom": "CA", "resname": "ALA", "chain": "A", "resid": 2, "x": 100.0, "y": 100.0, "z": 60.0}]
        embed = mf.cg_stage("embed", membrane, solute, cell, MIDPLANE)
        reference = mf.reference_packing(embed)
        centred = mf.Settings(box_xy_buffer_nm=2.0, slice_optimize_offset=False)
        cut = mf.slice_membrane_cg(membrane, solute, cell, MIDPLANE, centred, reference=reference)
        self.assertEqual(cut["box"][:2], [8.0, 8.0])
        shifted = mf.slice_membrane_cg(membrane, solute, cell, MIDPLANE, mf.Settings(box_xy_buffer_nm=2.0, slice_optimize_offset=True),
                                       reference=reference)
        self.assertLess(abs(shifted["report"]["lipids_after"] - 200), 12)                        # an offset window keeps the density too
        stage = mf.cg_stage("slice", cut["membrane"], cut["placed"], cut["box"], MIDPLANE)
        comparison = mf.compare_packing(embed, stage, 5.0)
        for leaflet in ("upper", "lower"):
            self.assertEqual(comparison["leaflets"][leaflet]["lipids"], 100)                    # 8 x 8 nm of a 0.8 nm lattice
            self.assertLess(abs(comparison["leaflets"][leaflet]["delta_apl_percent"]), 1.0)
            self.assertTrue(comparison["composition"][leaflet]["within_finite_crop_variability"])
        selection = cut["report"]["selection"]
        self.assertLess(selection["kept_by_all_beads_inside_rule"], selection["kept_by_anchor_rule"])   # the old rule drops edge lipids
        self.assertEqual(len(cut["kept_indices"]), len(set(cut["kept_indices"])))                        # no duplicates
        region = mf.region_reference(embed, cut["kept_indices"])
        self.assertEqual(region["upper"]["lipids"], 100)
        rdf = mf.rdf_comparison(mf.leaflet_rdfs(embed), mf.leaflet_rdfs(stage), *RDF_CRITERIA)
        self.assertEqual(rdf["status"], "PASS")

    def test_window_distribution_of_a_lattice_is_narrow(self):
        membrane = bilayer(nx=20, ny=20, spacing=0.8, jitter=0.03)
        embed = mf.cg_stage("embed", membrane, [], [16.0, 16.0, 12.0], MIDPLANE)
        mf.measure_packing(embed)
        windows = mf.window_distribution(embed, np.array([8.0, 8.0]), [True, True], samples=6)
        self.assertEqual(windows["upper"]["windows"], 36)
        self.assertLess(float(np.ptp(windows["upper"]["window_apl_A2"])), 2.0)


class ShellStratifiedNull(unittest.TestCase):
    """The composition control of the slice gate: draws that keep the slice's number of lipids in each shell around the protein."""

    EDGES = (0.5, 1.0, 1.5, 2.0, 3.0)

    def setUp(self):
        self.membrane = bilayer(nx=20, ny=20, spacing=0.8)
        for mol, name in zip(self.membrane, np.random.default_rng(5).choice(["POPC", "DOPC", "CHOL", "POPE"], len(self.membrane))):
            mol["cg"] = mol["aa"] = str(name)                                # random species: the slice is a sample of the leaflet
        solute = [{"atom": "CA", "resname": "ALA", "chain": "A", "resid": k, "x": 80.0 + dx, "y": 80.0 + dy, "z": 60.0}
                  for k, (dx, dy) in enumerate([(-8, -8), (8, -8), (-8, 8), (8, 8), (0, 0)])]
        self.stage = mf.cg_stage("embed", self.membrane, solute, [16.0, 16.0, 12.0], MIDPLANE)
        mf.measure_packing(self.stage)
        self.kept = [r["index"] for r in self.stage["lipids"] if 4.0 <= r["x_nm"] < 12.0 and 4.0 <= r["y_nm"] < 12.0]

    def distance(self, leaflet, relabel=0):
        rows = [r for r in self.stage["lipids"] if r["leaflet"] == leaflet and "voronoi_area_nm2" in r]
        whole = Counter(r["resname"] for r in rows)
        kept = [r["resname"] for r in rows if r["index"] in set(self.kept)]
        for k in range(relabel):
            kept[k] = "CHOL"
        return mf.composition_distance(whole, Counter(kept))

    def test_it_returns_the_requested_draws_per_leaflet_and_is_repeatable(self):
        first = mf.shell_stratified_null(self.stage, self.kept, self.EDGES, 200)
        again = mf.shell_stratified_null(self.stage, self.kept, self.EDGES, 200)
        for leaflet in ("upper", "lower"):
            self.assertEqual(len(first[leaflet]["strata_composition_distance"]), 200)
            self.assertTrue(np.array_equal(first[leaflet]["strata_composition_distance"], again[leaflet]["strata_composition_distance"]))

    def test_a_typical_slice_is_inside_the_null_and_a_relabelled_one_is_far_outside(self):
        null = mf.shell_stratified_null(self.stage, self.kept, self.EDGES, 500)
        for leaflet in ("upper", "lower"):
            control = null[leaflet]["strata_composition_distance"]
            status, _ = mf.classify_percentile(self.distance(leaflet), control, one_sided=True)
            self.assertEqual(status, "PASS")
            status, percentile = mf.classify_percentile(self.distance(leaflet, relabel=20), control, one_sided=True)
            self.assertEqual(status, "FAIL")                                 # 20 of ~100 lipids turned into cholesterol
            self.assertGreater(percentile, 0.99)

    def test_shells_held_completely_have_no_variance(self):
        # every lipid of the nearest shell is in the slice, so a draw takes all of them; only the outer shells vary
        null = mf.shell_stratified_null(self.stage, self.kept, self.EDGES, 300)["upper"]["strata_composition_distance"]
        self.assertGreater(float(null.std()), 0.0)
        self.assertLess(float(null.max()), 0.5)

    def test_without_a_complex_the_control_is_empty(self):
        bare = mf.cg_stage("embed", self.membrane, [], [16.0, 16.0, 12.0], MIDPLANE)
        mf.measure_packing(bare)
        null = mf.shell_stratified_null(bare, self.kept, self.EDGES, 50)
        self.assertEqual(len(null["upper"]["strata_composition_distance"]), 0)


class RealFrameGate(unittest.TestCase):
    """The real GCGR frame: embedded membrane -> slice -> gate, with the report written to a temporary directory."""

    def test_an_area_change_beyond_the_limit_is_flagged_and_does_not_stop_the_build(self):
        aa, _ = mf.read_all_atom(AA_PDB, REPO / "membraneforger" / "forcefield")
        raw, box = mf.read_cg(CG_GRO)
        cg = mf.classify_cg(raw, MAPPING)
        slab = mf.make_membrane_whole(cg["membrane"], box)
        midplane = mf.bilayer_midplane(cg["membrane"], slab)[0]
        settings = mf.Settings(apl_slice_warning_percent=0.001, apl_slice_tolerance_percent=0.002,
                               apl_outlier_severe_percent=0.001)  # every real change is an outlier
        fit = mf.map_all_atom_to_cg(aa, cg["protein"], box, slab, settings)
        placed = mf.apply_transform(aa, fit["R"], fit["t"])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / mf.LOG_NAME).write_text("")
            analysis = mf.MembraneValidation(out, settings)
            analysis.add_cg("cg_frame", cg["membrane"], [], box, midplane, mf.protein_of_cg_frame(cg["protein"]))
            analysis.add_cg("embed", cg["membrane"], placed, box, midplane)
            cut = mf.slice_membrane_cg(cg["membrane"], placed, box, midplane, settings, None, analysis.slice_reference())
            analysis.add_cg("slice", cut["membrane"], cut["placed"], cut["box"], midplane)
            check = analysis.validate_slice(cut, cg["membrane"], placed, box)             # no SystemExit
            self.assertEqual(check["status"], "PASS WITH WARNINGS")
            self.assertTrue(check["pass"])                                                   # no check that stops the build failed
            self.assertEqual({o["leaflet"] for o in check["outliers"]}, {"upper", "lower"})
            for o in check["outliers"]:
                self.assertEqual(o["range_percent"], [-0.002, 0.002])
                self.assertIn("another membrane", o["advice"])
            for leaflet in ("upper", "lower"):
                v = check["leaflets"][leaflet]
                self.assertTrue(v["construction_outlier"])
                self.assertEqual(v["construction_status"], "WARNING")
            log_text = (out / mf.LOG_NAME).read_text()
            severe = [line for line in log_text.splitlines() if line.startswith("ERROR: OUTLIER")]   # far beyond the limit: ERROR level
            self.assertEqual(len(severe), 2)
            self.assertIn("the cut looks faulty", severe[0])
            self.assertTrue(all(o["severe"] for o in check["outliers"]))
            self.assertIn("OUTLIER: slice upper leaflet APL differs by", log_text)
            self.assertIn("the build continues", log_text)
            gate_out = out / "gate"
            gate_out.mkdir()
            (gate_out / mf.LOG_NAME).write_text("")
            analysis.cut = cut
            analysis.write(cut)                                                              # the report writer, which only reads the flags when something is flagged
            record = analysis.record(cut)
            self.assertEqual(len(record["slice_check"]["outliers"]), 2)
            self.assertIn("OUTLIER", (out / "membrane_validation.md").read_text())
            log_slice_gate(gate_out, check)                                                  # no KeyError: the build goes on
            gate_line = (gate_out / mf.LOG_NAME).read_text()
            self.assertIn("slice gate: PASS", gate_line)
            self.assertIn("OUTLIER: upper leaflet APL", gate_line)
            self.assertIn(" [slice outlier: ", slice_outlier_suffix(check["outliers"]))
            self.assertIn(", severe]", slice_outlier_suffix(check["outliers"]))
            records = [r for r in check["records"] if r["metric"] == "leaflet APL, same lipids uncut"]
            self.assertTrue(all(r["status"] == "WARNING" and r["reason"].startswith("OUTLIER") for r in records))

    def test_the_6whc_slice_passes_the_gate_and_writes_the_report(self):
        aa, _ = mf.read_all_atom(AA_PDB, REPO / "membraneforger" / "forcefield")
        raw, box = mf.read_cg(CG_GRO)
        cg = mf.classify_cg(raw, MAPPING)
        slab = mf.make_membrane_whole(cg["membrane"], box)
        midplane = mf.bilayer_midplane(cg["membrane"], slab)[0]
        settings = mf.Settings()
        fit = mf.map_all_atom_to_cg(aa, cg["protein"], box, slab, settings)
        placed = mf.apply_transform(aa, fit["R"], fit["t"])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / mf.LOG_NAME).write_text("")
            analysis = mf.MembraneValidation(out, settings)
            analysis.add_cg("cg_frame", cg["membrane"], [], box, midplane, mf.protein_of_cg_frame(cg["protein"]))
            embedded = analysis.add_cg("embed", cg["membrane"], placed, box, midplane)
            for leaflet in ("upper", "lower"):
                self.assertTrue(44.0 < embedded["leaflets"][leaflet]["apl_A2"] < 58.0)        # about 50 A^2 per lipid, protein removed
            cut = mf.slice_membrane_cg(cg["membrane"], placed, box, midplane, settings, None, analysis.slice_reference())
            analysis.add_cg("slice", cut["membrane"], cut["placed"], cut["box"], midplane)
            check = analysis.validate_slice(cut, cg["membrane"], placed, box)
            self.assertEqual(check["status"], "PASS")                                         # the configured gate as a whole
            self.assertTrue(all(check["verdict"].values()))
            for leaflet in ("upper", "lower"):
                v = check["leaflets"][leaflet]
                self.assertEqual(v["construction_status"], "PASS")                         # <= apl_slice_warning_percent (3 %)
                self.assertLessEqual(abs(v["construction_delta_percent"]), settings.apl_slice_warning_percent)
                self.assertIn(v["composition_status"], ("PASS",))
            records = {(r["metric"], r["leaflet"]): r for r in check["records"]}
            self.assertEqual(records[("slice integrity", None)]["status"], "PASS")
            self.assertTrue(all(records[("headgroup RDF first-shell peak shift", l)]["status"] == "PASS" for l in ("upper", "lower")))
            slice_records = {r["metric"]: r for r in analysis.all_records() if r["stage"] == "slice" and r["leaflet"] is None}
            thickness = slice_records["bilayer thickness"]                                        # graded: the lipid set changes
            self.assertIn(thickness["status"], ("PASS", "WARNING", "FAIL"))
            self.assertIn("PASS <= 3.0 %, WARNING <= 5.0 %", thickness["reason"])
            for name in ("TM helix tilt", "protein insertion depth", "protein inversion"):       # cannot fail by construction: diagnostics
                self.assertEqual(slice_records[name]["status"], "NOT RUN")
                self.assertIn("unchanged by construction", slice_records[name]["reason"])
            self.assertAlmostEqual(slice_records["TM helix tilt"]["deviation"], 0.0, places=6)
            self.assertAlmostEqual(slice_records["protein insertion depth"]["deviation"], 0.0, places=6)
            self.assertEqual(slice_records["protein inversion"]["value"], 0.0)
            files = analysis.write(cut)
            names = {f.name for f in files}
            self.assertTrue({"membrane_validation.json", "membrane_validation.md", "membrane_validation_lipids.tsv"} <= names)
            record = json.loads((out / "membrane_validation.json").read_text())
            self.assertEqual([s["name"] for s in record["stages"]], ["cg_frame", "embed", "slice"])
            self.assertIn("Old versus new slicing algorithm", (out / "membrane_validation.md").read_text())
            rows = (out / "membrane_validation_lipids.tsv").read_text().splitlines()
            self.assertEqual(len(rows) - 1, sum(s["leaflets"]["upper"]["lipids"] + s["leaflets"]["lower"]["lipids"] for s in record["stages"]))


if __name__ == "__main__":
    unittest.main()


class ParentWindowRDF(unittest.TestCase):
    def test_window_rdf_distribution_of_a_lattice_is_narrow_and_a_window_of_it_passes(self):
        membrane = bilayer(nx=20, ny=20, spacing=0.8, jitter=0.04)
        embed = mf.cg_stage("embed", membrane, [], [16.0, 16.0, 12.0], MIDPLANE)
        windows = mf.window_rdf_distribution(embed, np.array([8.0, 8.0]), [True, True], 2.5, samples=6)
        self.assertEqual(windows["upper"]["windows"], 36)
        self.assertLess(float(windows["upper"]["rms"].max()), 0.6)
        whole = mf.leaflet_rdfs(embed)["upper"]["all"]
        inside = [r for r in embed["lipids"] if r["leaflet"] == "upper" and r["x_nm"] < 8.0 and r["y_nm"] < 8.0]
        one = mf.lateral_rdf(np.array([[r["x_nm"], r["y_nm"]] for r in inside]), np.array([16.0, 16.0]), r_max=2.5, area=64.0)
        rms = float(np.sqrt(np.mean((one["g"][3:20] - whole["g"][3:20]) ** 2)))
        self.assertNotEqual(mf.classify_percentile(rms, windows["upper"]["rms"])[0], "FAIL")   # a parent window is within its own distribution
