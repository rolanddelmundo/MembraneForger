"""Gates 3 and 4 from files: box series, stress profile, report writing, and the honest statuses when data are missing."""
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

from .common import mf


def write_xvg(path: Path, time, x, y, z):
    """A gmx energy box series."""
    lines = ["# gmx energy", '@    title "Energy"', '@ s0 legend "Box-X"', '@ s1 legend "Box-Y"', '@ s2 legend "Box-Z"']
    lines += [f"{t:10.3f} {a:10.5f} {b:10.5f} {c:10.5f}" for t, a, b, c in zip(time, x, y, z)]
    path.write_text("\n".join(lines) + "\n")


class EquilibrationFromFiles(unittest.TestCase):
    def setUp(self):
        self.out = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.out, True)
        rng = np.random.default_rng(0)
        self.time = np.arange(0, 30000.0, 10.0)                                   # 30 ns, 10 ps frames (the limits are for the last 25 ns)
        n = len(self.time)
        self.flat = 10.0 + 0.02 * rng.normal(size=n)                                # a converged box edge (nm)
        self.ramp = np.linspace(10.0, 9.0, n) + 0.01 * rng.normal(size=n)          # a shrinking box edge
        (self.out / "membrane_validation.json").write_text(json.dumps({"stages": [{"name": "slice"}], "records": [], "gates": {}}))
        (self.out / "membrane_validation.md").write_text("# x\n## 3. Equilibration convergence (gate 3)\n"
                                                         "## 4. Equilibrium physical validation (gate 4)\n")

    def test_a_converged_box_series_passes_gate_3_and_ka_needs_a_reference(self):
        write_xvg(self.out / "ener.xvg", self.time, self.flat, self.flat, 12.0 + 0.0 * self.flat)
        code = mf.equilibration.main(["--out", str(self.out), "--energy", str(self.out / "ener.xvg")]) if hasattr(mf, "equilibration") else None
        if code is None:
            from membraneforger import equilibration
            code = equilibration.main(["--out", str(self.out), "--energy", str(self.out / "ener.xvg")])
        self.assertEqual(code, 0)
        result = json.loads((self.out / "equilibration_validation.json").read_text())
        by = {(r["metric"], r["stage"]): r for r in result["records"]}
        self.assertEqual(by[("box area", "equilibrated")]["status"], "PASS")
        self.assertEqual(by[("box volume", "equilibrated")]["status"], "PASS")
        self.assertEqual(by[("area compressibility K_A", "final")]["status"], "REFERENCE NEEDED")   # no --reference-ka
        self.assertGreater(by[("area compressibility K_A", "final")]["value"], 0.0)
        self.assertEqual(by[("APL", "equilibrated")]["status"], "NOT RUN")                           # no frames given
        self.assertEqual(by[("leaflet differential tension", "final")]["status"], "NOT RUN")
        merged = json.loads((self.out / "membrane_validation.json").read_text())
        self.assertIn("3 equilibration convergence", merged["gates"])
        self.assertIn("| box area |", (self.out / "membrane_validation.md").read_text())

    def test_a_shrinking_box_is_flagged_at_gate_3(self):
        from membraneforger import equilibration
        write_xvg(self.out / "ener.xvg", self.time, self.ramp, self.ramp, 12.0 + 0.0 * self.ramp)
        equilibration.main(["--out", str(self.out), "--energy", str(self.out / "ener.xvg")])
        result = json.loads((self.out / "equilibration_validation.json").read_text())
        area = next(r for r in result["records"] if r["metric"] == "box area")
        self.assertEqual(area["status"], "WARNING")   # beyond the FAIL limit: provisional band, a WARNING
        self.assertTrue(area["provisional"])
        self.assertIn("monotonic", area["reason"].lower())
        self.assertEqual(result["gates"]["3 equilibration convergence"]["status"], "PASS WITH WARNINGS")

    def test_a_stress_profile_gives_leaflet_tensions(self):
        from membraneforger import equilibration
        z = np.linspace(-3.0, 3.0, 61)
        pi = 150.0 * np.sign(z) * np.exp(-((np.abs(z) - 1.5) ** 2) / 0.2)           # antisymmetric: equal and opposite leaflets
        (self.out / "stress.dat").write_text("# z pi\n" + "\n".join(f"{a:.3f} {b:.4f}" for a, b in zip(z, pi)) + "\n")
        equilibration.main(["--out", str(self.out), "--stress", str(self.out / "stress.dat")])
        result = json.loads((self.out / "equilibration_validation.json").read_text())
        delta = next(r for r in result["records"] if r["metric"] == "leaflet differential tension")
        upper = next(r for r in result["records"] if r["metric"] == "leaflet tension" and r["leaflet"] == "upper")
        lower = next(r for r in result["records"] if r["metric"] == "leaflet tension" and r["leaflet"] == "lower")
        self.assertAlmostEqual(upper["value"], -lower["value"], places=3)
        self.assertAlmostEqual(delta["value"], upper["value"] - lower["value"], places=3)
        self.assertIn(delta["status"], ("FAIL", "WARNING", "INSUFFICIENT SAMPLING"))    # a large imbalance never passes


class OrientationDriftAndWaterPath(unittest.TestCase):
    def test_tilt_drift_is_graded_in_degrees(self):
        from membraneforger import equilibration
        time = np.arange(0, 10000.0, 10.0)
        steady = equilibration.absolute_drift_record("TM helix tilt", "equilibrated", mf.convergence(time, 70.0 + 0.2 * np.sin(time / 300.0)),
                                                     "deg", equilibration.ORIENTATION_DRIFT["helix_tilt_deg"])
        self.assertEqual(steady["status"], "PASS")
        drifting = equilibration.absolute_drift_record("TM helix tilt", "equilibrated", mf.convergence(time, 70.0 + 0.002 * time), "deg",
                                                       equilibration.ORIENTATION_DRIFT["helix_tilt_deg"])
        self.assertEqual(drifting["status"], "WARNING")                                          # 10 degrees over the final window, monotonic
        self.assertGreater(abs(drifting["deviation"]), 7.0)

    def test_a_series_shorter_than_the_grading_window_is_shown_and_not_graded(self):
        from membraneforger import equilibration
        time = np.arange(0, 10000.0, 10.0)                                                       # 10 ns: shorter than the 25 ns window
        record = equilibration.absolute_drift_record("TM helix tilt", "equilibrated", mf.window_convergence(time, 70.0 + 0.002 * time), "deg",
                                                     equilibration.ORIENTATION_DRIFT["helix_tilt_deg"])
        self.assertEqual(record["status"], "INSUFFICIENT SAMPLING")
        self.assertIn("value shown, not graded", record["reason"])
        self.assertIsNotNone(record["value"])

    def test_a_long_series_is_graded_on_its_last_25_ns(self):
        time = np.arange(0, 50000.0, 10.0)
        settled = np.where(time < 20000.0, 100.0 - 0.0005 * (20000.0 - time), 100.0)         # compaction in the first 20 ns, then flat
        whole = mf.convergence(time, settled)
        last = mf.window_convergence(time, settled)
        self.assertEqual(last["status"], "PASS")
        self.assertNotEqual(whole["status"], "PASS")
        self.assertGreaterEqual(last["window_start_ps"], 24990.0)

    def test_the_drift_limits_are_3_and_6_percent_and_the_half_difference_2_and_5(self):
        time = np.arange(0, 25000.0, 10.0)
        def with_drift(percent):   # a linear ramp whose final-half drift is `percent` of the window mean
            return 100.0 * (1.0 + percent / 100.0 * (time - time.mean()) / (0.5 * (time[-1] - time[0])) / 1.0)
        self.assertEqual(mf.window_convergence(time, 100.0 + 0.0 * time)["status"], "PASS")
        self.assertEqual(mf.DRIFT_LIMITS, (3.0, 6.0))
        self.assertEqual(mf.HALF_DIFFERENCE_LIMITS, (2.0, 5.0))
        self.assertEqual(mf.GRADING_WINDOW_PS, 25000.0)
        noisy = 100.0 + 0.4 * np.sin(time / 50.0)
        self.assertEqual(mf.window_convergence(time, noisy)["status"], "PASS")
        ramp = 100.0 + 10.0 * (time / time[-1])                                                   # about 5 % over the final half, monotonic
        self.assertEqual(mf.window_convergence(time, ramp)["status"], "FAIL")

    def test_the_tilt_of_fewer_than_three_helices_is_shown_and_not_graded(self):
        from membraneforger import equilibration
        time = np.arange(0, 30000.0, 100.0)
        n = len(time)
        values = np.full(n, 20.0)
        frames = {"frame": list(range(n)), "helix_tilt_deg": values, "depth_A": np.full(n, 1.0), "n_helices": [1] * n,
                  "apl_upper_A2": np.full(n, np.nan), "apl_lower_A2": np.full(n, np.nan), "thickness_A": np.full(n, np.nan),
                  "core_water_percent": np.full(n, np.nan), "core_water_free": np.full(n, np.nan),
                  "water_path": [None] * n, "image_clearance_nm": [], "anchors": [], "interdigitation": []}
        records = equilibration.convergence_gate(None, frames, time, mf.Settings())
        by = {r["metric"]: r for r in records}
        self.assertEqual(by["TM helix tilt"]["status"], "NOT RUN")
        self.assertIsNotNone(by["TM helix tilt"]["value"])
        self.assertIn("fewer than 3", by["TM helix tilt"]["reason"])
        self.assertEqual(by["protein insertion depth"]["status"], "PASS")

    def test_water_path_persistence(self):
        from membraneforger import equilibration
        self.assertEqual(equilibration.water_path_persistence([False] * 10)["status"], "PASS")
        self.assertEqual(equilibration.water_path_persistence([True] + [False] * 9)["status"], "WARNING")
        self.assertEqual(equilibration.water_path_persistence([True] * 6 + [False] * 4)["status"], "FAIL")
        self.assertEqual(equilibration.water_path_persistence([None, None])["status"], "NOT RUN")


class CoreWaterRecord(unittest.TestCase):
    """Core hydration over frames: occupancy first, a trend only with enough frames and waters."""
    def record(self, counts, bulk=31.5, area=130.0):
        from membraneforger.equilibration import core_water_record
        counts = np.asarray(counts, dtype=float)
        return core_water_record(100.0 * counts / (area * 1.6) / bulk, counts)

    def test_a_few_frames_with_a_handful_of_waters_is_inconclusive_not_a_fail(self):
        record = self.record([5, 9, 5, 6, 4, 5, 3, 0, 4, 6, 5])                                   # the KOR config A series
        self.assertEqual(record["status"], "INSUFFICIENT SAMPLING")
        self.assertIn("water in 10 of 11 frames", record["reason"])

    def test_a_steady_well_sampled_core_passes_and_a_rising_one_warns(self):
        steady = self.record(np.full(40, 12.0) + np.tile([-1.0, 1.0], 20))
        self.assertEqual(steady["status"], "PASS")
        rising = self.record(np.linspace(8.0, 20.0, 40))
        self.assertEqual(rising["status"], "WARNING")

    def test_a_high_level_is_flagged_whatever_the_sampling(self):
        self.assertEqual(self.record([400, 410, 390])["status"], "WARNING")   # beyond the FAIL limit: provisional band, a WARNING

    def test_no_measurable_water_is_not_run(self):
        from membraneforger.equilibration import core_water_record
        self.assertEqual(core_water_record([np.nan, np.nan])["status"], "NOT RUN")

    def test_the_report_keeps_the_free_water_counts_the_trend_verdict_used(self):
        import json
        import tempfile
        from pathlib import Path

        from membraneforger.equilibration import write_equilibration_report
        keys = ("frame", "apl_upper_A2", "apl_lower_A2", "thickness_A", "core_water_percent", "core_water_free", "helix_tilt_deg", "depth_A",
                "area_nm2")
        series = {k: [1.0, 2.0] for k in keys}
        series["core_water_free"] = [5.0, float("nan")]
        with tempfile.TemporaryDirectory() as tmp:
            write_equilibration_report(Path(tmp), [], series)
            saved = json.loads((Path(tmp) / "equilibration_validation.json").read_text())["series"]
        self.assertEqual(saved["core_water_free"], [5.0, None])


if __name__ == "__main__":
    unittest.main()


class PeriodicImageClearance(unittest.TestCase):
    def test_image_gap_of_a_slab_and_of_the_protein(self):
        from membraneforger.equilibration import image_gap
        protein = np.array([[1.0, 1.0, 5.0], [2.0, 1.0, 5.0], [0.5, 1.0, 9.0]])
        box = [6.0, 6.0, 12.0]
        full = image_gap(protein, box, None, mf.Settings())
        slab = image_gap(protein, box, 5.0, mf.Settings())
        self.assertAlmostEqual(full, 4.5, places=6)   # the atom at x = 0.5 is 4.5 nm from the image of the one at x = 2
        self.assertAlmostEqual(slab, 5.0, places=6)   # only the two atoms at the midplane count: 2 to 1 + 6


class ProfileChange(unittest.TestCase):
    def profile(self, length, shift):
        n = int(round(length / 0.1))
        z = (np.arange(n) + 0.5) * (length / n)
        return {"z_nm": z, "bin_nm": length / n, "density_nm3": {"water": 1.0 / (1.0 + np.exp(-(z - length / 2.0 - shift) * 4.0))}}

    def test_profiles_of_different_box_height_and_position_compare_after_shifting_to_the_midplane(self):
        from membraneforger.equilibration import profile_change
        first, last = self.profile(20.9, 0.0), self.profile(23.7, 1.0)  # taller box, membrane moved up by 1 nm
        change = profile_change(first, last, 20.9 / 2.0, 23.7 / 2.0 + 1.0)
        self.assertLess(change["water"], 0.05)  # the same shape relative to the midplane
        self.assertGreater(profile_change(first, last, 20.9 / 2.0, 23.7 / 2.0)["water"], 0.1)  # misplaced midplane: a real change


class ScdRecord(unittest.TestCase):
    def test_per_carbon_counts_become_one_count_per_chain(self):
        from membraneforger.equilibration import scd_record
        values = {"carbon": ["C22", "C23", "C24"], "index": [2, 3, 4], "scd": [0.20, 0.21, 0.19], "sem": [0.01] * 3, "n": [120, 118, 120]}
        record = scd_record("POPC", "sn1", values, None)
        self.assertEqual((record["n"], record["status"]), (120, "REFERENCE NEEDED"))
        self.assertAlmostEqual(record["value"], 0.20, places=6)


class ProvisionalBands(unittest.TestCase):
    """The eight hand-set checks and the convergence drifts are reported and flagged, never a failure."""

    def test_a_fail_limit_gives_a_warning_and_the_flag_for_every_provisional_check(self):
        from membraneforger import qc
        for name in ("S_CD POPC sn-1", "core water", "final core water", "tail interdigitation", "tail interdigitation vs reference",
                     "area compressibility K_A", "TM helix tilt", "protein insertion depth", "leaflet tension",
                     "leaflet differential tension", "lateral diffusion D (all lipids)"):
            record = qc.metric(name, "final", 1.0, "x", status="FAIL", reason="beyond")
            self.assertEqual((record["status"], record["provisional"]), ("WARNING", True), name)
            self.assertIn("provisional band, not calibrated", record["reason"], name)
            self.assertEqual(qc.overall_status([record])["status"], "PASS WITH WARNINGS", name)
        for name in ("box area", "box volume", "APL", "bilayer thickness"):
            self.assertEqual(qc.metric(name, "equilibrated", 1.0, "x", status="FAIL")["status"], "WARNING", name)

    def test_checks_that_are_not_provisional_still_fail(self):
        from membraneforger import qc
        self.assertEqual(qc.metric("bilayer thickness", "minimize", 1.0, "A", status="FAIL")["status"], "FAIL")   # same name, other stage
        self.assertEqual(qc.metric("bilayer thickness vs reference", "final", 1.0, "x", status="FAIL")["status"], "FAIL")
        self.assertEqual(qc.metric("ring piercing", "backmap", 1.0, "n", status="FAIL")["status"], "FAIL")
        self.assertNotIn("provisional", qc.metric("bilayer thickness", "minimize", 1.0, "A", status="FAIL"))
        self.assertEqual(qc.overall_status([qc.metric("ring piercing", "backmap", 1.0, "n", status="FAIL")])["status"], "FAIL")

    def test_a_pass_stays_a_pass_but_carries_the_note(self):
        from membraneforger import qc
        record = qc.metric("core water", "final", 0.1, "%", status="PASS")
        self.assertEqual(record["status"], "PASS")
        self.assertIn("provisional band, not calibrated", record["reason"])
