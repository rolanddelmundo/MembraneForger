#//=============================================================
#// MembraneForger - (c) 2026 Roland Del Mundo
#// Gates 3 and 4: equilibration convergence and equilibrium physical properties of a finished trajectory.
#//=============================================================
"""Grade an atomistic equilibration / production run of a built system and append the result to its validation report.

    python -m membraneforger.equilibration --out BUILD_DIR --energy ener.xvg [--frames f1.gro f2.gro ...]
        [--production-fraction 0.5] [--temperature 310] [--stress profile.dat] [--reference-ka 250] [--reference-d 8]

The build directory is the one MembraneForger wrote (em.gro, membrane_validation.json). `--energy` is a `gmx energy`
output with Box-X, Box-Y and Box-Z (area and volume series); `--frames` are evenly spaced frames of the trajectory
written as .gro files (`gmx trjconv -sep`, whole molecules), from which the per-frame APL, thickness, core hydration,
TM helix tilt and depth, tail order parameters and the lipid MSD are computed. Convergence (gate 3) is judged on the
final analysis window of every series; the equilibrium properties (gate 4) on the production fraction only. A
lateral pressure profile (`--stress`, z and P_N - P_L in bar, from a local-stress tool) gives the leaflet tensions.

Everything is reported with qc.metric records; what cannot be measured from the data given is NOT RUN, what has no
matched reference is REFERENCE NEEDED, and what is too short is INSUFFICIENT SAMPLING. Nothing is turned into a PASS
or a FAIL that the data do not support.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

from .config import Settings
from .membrane_report import AA_LIPIDS, CORE_HALF_NM, matrix_markdown, stage_from_gro, stage_matrix
from .packing import measure_packing
from .qc import classify, metric, overall_status, records_table
from .slicing import periodic_image_gap
from .structure_metrics import bilayer_thickness, core_hydration, layered_order, protein_orientation, tail_interdigitation, z_density_profiles
from .trajectory import (
    CHARMM36_CHAINS,
    area_compressibility,
    box_series_from_xvg,
    convergence_record,
    diffusion_fit,
    diffusion_vs_reference,
    ka_vs_reference,
    leaflet_tension,
    msd_xy,
    read_stress_profile,
    scd_profile_from_residues,
    scd_profile_rmse,
    unwrap_xy,
    window_convergence,
)

__all__ = ['frame_series', 'convergence_gate', 'equilibrium_gate', 'write_equilibration_report', 'main']


def image_gap(protein_nm: np.ndarray, box_nm, midplane_nm: float | None, settings: Settings) -> float:
    """Closest x/y distance (nm) of the protein, or of its transmembrane slab, to its own periodic image in one frame."""
    points = np.asarray(protein_nm, dtype=float)
    if midplane_nm is not None and len(points):
        points = points[np.abs(points[:, 2] - midplane_nm) <= settings.tmd_half_nm]
    return periodic_image_gap(points, np.asarray(box_nm[:2], dtype=float)) if len(points) > 1 else np.nan


def profile_change(first: dict, last: dict, midplane_first: float, midplane_last: float) -> dict:
    """RMS change of every group's density profile over its peak, on a common z grid relative to each frame's midplane."""
    # The box height drifts during NPT, so the two profiles may have different bin counts and the membrane may have moved:
    # both are shifted to their own midplane and resampled (periodically) onto the span the two boxes share.
    def relative(profile: dict, midplane: float, grid: np.ndarray) -> dict:
        length = float(profile["z_nm"][-1] - profile["z_nm"][0] + profile["bin_nm"])
        rel = ((profile["z_nm"] - midplane + length / 2.0) % length) - length / 2.0
        order = np.argsort(rel)
        return {k: np.interp(grid, rel[order], v[order], period=None) for k, v in profile["density_nm3"].items()}

    half = 0.5 * min(float(first["z_nm"][-1] - first["z_nm"][0] + first["bin_nm"]), float(last["z_nm"][-1] - last["z_nm"][0] + last["bin_nm"]))
    grid = np.arange(-half + 0.05, half - 0.05, 0.1)
    a, b = relative(first, midplane_first, grid), relative(last, midplane_last, grid)
    return {k: float(np.sqrt(np.mean((b[k] - a[k]) ** 2)) / max(float(a[k].max()), 1e-9)) for k in b if k in a}


def frame_series(paths: list[Path], settings: Settings, topology: Path | None = None) -> dict:
    """Per-frame APL, thickness, core hydration and protein orientation from .gro frames, plus anchor and box series."""
    series = {"frame": [], "apl_upper_A2": [], "apl_lower_A2": [], "thickness_A": [], "core_water_percent": [], "core_water_free": [],
              "helix_tilt_deg": [], "n_helices": [], "depth_A": [], "area_nm2": [], "water_path": [], "interdigitation": [],
              "image_clearance_nm": [], "tmd_image_gap_nm": []}
    anchors, boxes = [], []
    first_orientation = None
    for k, path in enumerate(paths):
        stage = stage_from_gro(Path(path), name="equilibrated", topology=topology)  # falls back to names for stripped frames
        measure = measure_packing(stage)
        thickness = bilayer_thickness(stage)
        # The helices are chosen from the first frame and the same residues are measured in every later one.
        orientation = protein_orientation(stage["protein_nm"], stage["midplane_nm"], ca=stage.get("protein_ca"), box_nm=stage["box_nm"],
                                          reference=first_orientation) if len(stage["protein_nm"]) else None
        if k == 0:
            first_orientation = orientation
        hydration = core_hydration(stage["water_nm"], stage["protein_nm"], stage["midplane_nm"], CORE_HALF_NM, stage["box_nm"],
                                   thickness_nm=thickness["thickness_nm"], stage="equilibrated") if len(stage["water_nm"]) else None
        series["frame"].append(k)
        series["apl_upper_A2"].append(measure["upper"]["apl_A2"])
        series["apl_lower_A2"].append(measure["lower"]["apl_A2"])
        series["thickness_A"].append(thickness["thickness_A"])
        series["core_water_percent"].append(hydration["ratio_percent"] if hydration else np.nan)
        series["core_water_free"].append(hydration["n_core_free"] if hydration else np.nan)
        series["helix_tilt_deg"].append(orientation["helix_tilt_deg"] if orientation else np.nan)
        series["n_helices"].append(orientation["n_helices"] if orientation else 0)
        series["depth_A"].append(orientation["depth_A"] if orientation else np.nan)
        series["area_nm2"].append(stage["box_nm"][0] * stage["box_nm"][1])
        series["image_clearance_nm"].append(image_gap(stage["protein_nm"], stage["box_nm"], None, settings))
        series["tmd_image_gap_nm"].append(image_gap(stage["protein_nm"], stage["box_nm"], stage["midplane_nm"], settings))
        series["water_path"].append(bool(hydration["transmembrane_water_path"]) if hydration else None)
        series["interdigitation"].append(tail_interdigitation(stage["tails"][0], stage["tails"][1], stage["midplane_nm"])["overlap"]
                                         if "tails" in stage else np.nan)
        if k == 0:
            series["first_profiles"] = z_density_profiles(stage["z_groups"], stage["box_nm"]) if "z_groups" in stage else None
            series["first_midplane_nm"] = stage["midplane_nm"]
        anchors.append(np.array([[r["x_nm"], r["y_nm"]] for r in stage["lipids"]]))
        boxes.append(stage["box_nm"][:2])
        if k == len(paths) - 1:
            series["last_stage"] = stage
            series["last_profiles"] = z_density_profiles(stage["z_groups"], stage["box_nm"]) if "z_groups" in stage else None
    series["anchors"] = anchors
    series["boxes"] = np.array(boxes)
    series["species"] = [r["resname"] for r in series["last_stage"]["lipids"]] if paths else []
    return series


SERIES_NAMES = {"apl_upper_A2": "APL", "apl_lower_A2": "APL", "thickness_A": "bilayer thickness", "core_water_percent": "core water",
                "helix_tilt_deg": "TM helix tilt", "depth_A": "protein insertion depth"}
# Protein orientation drifts are judged in their own units, not in percent of a mean angle: (PASS, WARNING) ceilings.
ORIENTATION_DRIFT = {"helix_tilt_deg": (3.0, 7.0), "depth_A": (1.0, 2.0)}
# The tilt of one helix, or of two, is not the tilt of a bundle: with fewer than this many transmembrane helices it is shown, not graded.
MIN_TILT_HELICES = 3


def absolute_drift_record(name: str, stage: str, result: dict, units: str, ceilings: tuple) -> dict:
    """A convergence record graded on the absolute drift over the final window (slope x window length) in the series' units."""
    drift = result["slope_per_ps"] * result["window_ps"] if result.get("slope_per_ps") is not None else None
    status = "INSUFFICIENT SAMPLING" if result["status"] == "INSUFFICIENT SAMPLING" else classify(drift, *ceilings)
    if status != "INSUFFICIENT SAMPLING" and result.get("monotonic") and drift is not None and abs(drift) > ceilings[0]:
        status = "FAIL"
    reason = (f"drift {drift:+.2f} {units} over the final window (PASS <= {ceilings[0]}, WARNING <= {ceilings[1]})"
              + ("; monotonic trend" if result.get("monotonic") else "")) if drift is not None and status != "INSUFFICIENT SAMPLING" \
        else result["reason"]
    return metric(name, stage, result["mean"], units, uncertainty=result["sem"], n=result["n"], deviation=drift, status=status, reason=reason)


def water_path_persistence(flags: list, stage: str = "equilibrated") -> dict:
    """Fraction of frames with a water column through the core: none PASS, transient (< half) WARNING, persistent FAIL."""
    seen = [f for f in flags if f is not None]
    if not seen:
        return metric("transmembrane water path persistence", stage, None, "fraction of frames", status="NOT RUN", reason="no water in the frames")
    fraction = sum(bool(f) for f in seen) / len(seen)
    status = "PASS" if fraction == 0 else "WARNING" if fraction < 0.5 else "FAIL"
    return metric("transmembrane water path persistence", stage, fraction, "fraction of frames", n=len(seen), status=status,
                  reason=f"a spanning water column in {sum(bool(f) for f in seen)} of {len(seen)} frames"
                  + (" (transient)" if 0 < fraction < 0.5 else " (persistent)" if fraction >= 0.5 else ""))


CORE_WATER_MIN_FRAMES, CORE_WATER_MIN_MEAN_COUNT = 20, 10   # a trend needs this many frames and this many free waters per frame


def core_water_record(ratios, counts=None, stage: str = "equilibrated") -> dict:
    """Core hydration over the frames: occupancy statistics first, a trend only when there are enough waters to see one.

    Level: the mean percent of bulk is graded like a single frame (PASS <= 1, WARNING <= 5, FAIL beyond). Trend: the
    first-half and second-half mean counts are compared (Poisson error) only with at least CORE_WATER_MIN_FRAMES frames
    and CORE_WATER_MIN_MEAN_COUNT free waters per frame; a significantly higher second half is a WARNING. With less data
    a level that passes is INSUFFICIENT SAMPLING (the inconclusive verdict), not PASS, and a failing level still fails.
    """
    ratios = np.asarray(ratios, dtype=float)
    ratios = ratios[np.isfinite(ratios)]
    if not len(ratios):
        return metric("core water", stage, None, "% of bulk", status="NOT RUN", reason="not measurable in these frames")
    n, mean = len(ratios), float(ratios.mean())
    level = classify(mean, 1.0, 5.0)
    note = f"mean {mean:.3f} % of bulk, range {ratios.min():.3f}-{ratios.max():.3f}, water in {int((ratios > 0).sum())} of {n} frames"
    trend = None
    if counts is not None:
        counts = np.asarray(counts, dtype=float)
        counts = counts[np.isfinite(counts)]
        if len(counts) == n:
            note += f"; {counts.mean():.1f} free waters per frame on average"
            if n >= CORE_WATER_MIN_FRAMES and counts.mean() >= CORE_WATER_MIN_MEAN_COUNT:
                first, second = counts[:n // 2], counts[n // 2:]
                sigma = float(np.sqrt(first.mean() / len(first) + second.mean() / len(second)))
                trend = second.mean() - first.mean() > 2.0 * sigma
                note += f"; second - first half {second.mean() - first.mean():+.1f} waters (2 sigma = {2.0 * sigma:.1f})"
    if level in ("WARNING", "FAIL"):
        status = level
    elif trend:
        status = "WARNING"
    elif trend is None:
        status = "INSUFFICIENT SAMPLING"
        note += f"; no trend test (needs >= {CORE_WATER_MIN_FRAMES} frames and >= {CORE_WATER_MIN_MEAN_COUNT} free waters per frame)"
    else:
        status = "PASS"
    return metric("core water", stage, mean, "% of bulk", n=n, deviation=mean, status=status, reason=note)


def convergence_gate(energy: dict | None, frames: dict | None, frame_time_ps: np.ndarray | None, settings: Settings) -> list[dict]:
    """Gate 3 records: drift and half-window tests of area, volume, APL, thickness, core hydration, helix tilt and depth."""
    records = []
    if energy is not None:
        for key, units in (("area_nm2", "nm^2"), ("volume_nm3", "nm^3")):
            records.append(convergence_record(f"box {key.split('_')[0]}", "equilibrated", window_convergence(energy["time_ps"], energy[key]), units))
    else:
        records.append(metric("box area", "equilibrated", None, "nm^2", status="NOT RUN", reason="no --energy xvg given"))
    if frames is not None and frame_time_ps is not None and len(frame_time_ps) == len(frames["frame"]):
        for key, units, leaflet in (("apl_upper_A2", "A^2", "upper"), ("apl_lower_A2", "A^2", "lower"), ("thickness_A", "A", None),
                                    ("core_water_percent", "% of bulk", None), ("helix_tilt_deg", "deg", None), ("depth_A", "A", None)):
            values = np.array(frames[key], dtype=float)
            if key == "core_water_percent":
                records.append(core_water_record(values, frames.get("core_water_free")))
                continue
            if not np.isfinite(values).all():
                records.append(metric(key, "equilibrated", None, units, leaflet, status="NOT RUN", reason="not measurable in these frames"))
                continue
            result = window_convergence(frame_time_ps, values)
            counts = frames.get("n_helices")
            if key == "helix_tilt_deg" and counts is not None and len(counts) and min(counts) < MIN_TILT_HELICES:
                records.append(metric(SERIES_NAMES[key], "equilibrated", result["mean"], units, uncertainty=result["sem"], n=result["n"],
                                      status="NOT RUN", reason=f"{int(min(counts))} transmembrane helices, fewer than {MIN_TILT_HELICES}: "
                                      "the tilt is shown, not graded"))
                continue
            if key in ORIENTATION_DRIFT:
                records.append(absolute_drift_record(SERIES_NAMES[key], "equilibrated", result, units, ORIENTATION_DRIFT[key]))
            else:
                records.append(convergence_record(SERIES_NAMES[key], "equilibrated", result, units, leaflet))
        records.append(water_path_persistence(frames["water_path"]))
        if frames.get("last_profiles"):
            layered = layered_order(frames["last_profiles"], frames["last_stage"]["midplane_nm"], stage="equilibrated")
            records.append(layered["record"])
            if frames.get("first_profiles"):
                change = profile_change(frames["first_profiles"], frames["last_profiles"], frames["first_midplane_nm"],
                                        frames["last_stage"]["midplane_nm"])
                records.append(metric("Z-density profile change first-to-last frame", "equilibrated", max(change.values()) if change else None,
                                      "fraction of peak", status="NOT RUN", reason="largest RMS change of a group profile over its peak; reported"))
    else:
        records.append(metric("APL", "equilibrated", None, "A^2", status="NOT RUN", reason="no --frames given (or their times are unknown)"))
    return records


def scd_record(name: str, chain: str, values: dict, reference) -> dict:
    """The qc.metric record of one chain's S_CD profile (n is the number of lipids behind its best-sampled carbon)."""
    graded = scd_profile_rmse(reference, values["scd"])
    return metric(f"S_CD {name} {chain}", "final", float(np.nanmean(values["scd"])), "-", n=int(max(values["n"])),
                  deviation=graded["rmse"], status=graded["status"], reason="mean S_CD over the chain; " + graded["reason"])


def equilibrium_gate(energy: dict | None, frames: dict | None, frame_time_ps: np.ndarray | None, args, settings: Settings) -> list[dict]:
    """Gate 4 records on the production fraction: lateral diffusion, K_A, leaflet tension, final hydration and order."""
    records = []
    if energy is not None:
        n = len(energy["time_ps"])
        production = slice(int(n * (1.0 - args.production_fraction)), n)
        ka = area_compressibility(energy["area_nm2"][production], args.temperature)
        versus = ka_vs_reference(ka["ka_mn_per_m"], args.reference_ka)
        status = versus["status"] if ka["status"] == "PASS" else ka["status"]
        records.append(metric("area compressibility K_A", "final", ka["ka_mn_per_m"], "mN/m", reference=args.reference_ka,
                              uncertainty=ka["uncertainty_mn_per_m"], n=ka["n"], deviation=versus.get("deviation_percent"), status=status,
                              reason=f"{ka['reason']}; {versus['reason']}"))
    else:
        records.append(metric("area compressibility K_A", "final", None, "mN/m", status="NOT RUN", reason="no --energy xvg given"))
    if frames is not None and len(frames["image_clearance_nm"]):
        worst = float(np.nanmin(frames["image_clearance_nm"])) if np.isfinite(frames["image_clearance_nm"]).any() else None
        tmd = float(np.nanmin(frames["tmd_image_gap_nm"])) if np.isfinite(frames["tmd_image_gap_nm"]).any() else float("nan")
        limit = settings.min_image_clearance_nm
        records.append(metric("periodic image clearance (x/y)", "final", worst, "nm", reference=limit, n=len(frames["image_clearance_nm"]),
                              status="NOT RUN" if worst is None else "PASS" if worst >= limit else "WARNING",
                              reason="closest approach of the protein to its own image over every frame (not only production); "
                                     f"transmembrane slab {tmd:.2f} nm; limit is the non-bonded cutoff" if worst is not None
                                     else "no protein in the frames"))
    if frames is not None and frame_time_ps is not None and len(frames["anchors"]) >= 10:
        n = len(frames["anchors"])
        start = int(n * (1.0 - args.production_fraction))
        positions = unwrap_xy(np.array(frames["anchors"][start:]), frames["boxes"][start:])
        time = frame_time_ps[start:] - frame_time_ps[start]
        species = np.array(frames["species"])
        groups = [("all lipids", np.ones(len(species), bool))] + [(s, species == s) for s in sorted(set(species)) if (species == s).sum() >= 20]
        for label, mask in groups:
            msd = msd_xy(positions[:, mask], time)
            fit = diffusion_fit(msd["lag_ps"], msd["msd_nm2"])
            versus = (diffusion_vs_reference(fit["d_um2_per_s"], args.reference_d) if fit["status"] in ("PASS", "WARNING")
                      else {"status": fit["status"], "reason": fit["reason"]})
            records.append(metric(f"lateral diffusion D ({label})", "final", fit["d_um2_per_s"], "um^2/s", reference=args.reference_d,
                                  n=int(mask.sum()), deviation=fit["alpha"], status=versus["status"] if fit["status"] == "PASS" else fit["status"],
                                  reason=f"alpha {fit['alpha']}, R^2 {fit['r2']}; {versus['reason']}"))
        last = frames["last_stage"]
        thickness = float(np.nanmean(frames["thickness_A"][-max(1, len(frames["thickness_A"]) // 2):]))
        if args.reference_thickness:
            deviation = 100.0 * (thickness - args.reference_thickness) / args.reference_thickness
            records.append(metric("bilayer thickness vs reference", "final", thickness, "A", reference=args.reference_thickness, deviation=deviation,
                                  status=classify(deviation, 3.0, 5.0), reason=f"{deviation:+.1f} % vs the matched reference (production mean)"))
        else:
            records.append(metric("bilayer thickness vs reference", "final", thickness, "A", status="REFERENCE NEEDED",
                                  reason="production-window mean; no matched reference given (--reference-thickness)"))
        inter = float(np.nanmean(frames["interdigitation"][-max(1, len(frames["interdigitation"]) // 2):]))
        if np.isfinite(inter):
            if args.reference_interdigitation:
                deviation = 100.0 * (inter - args.reference_interdigitation) / args.reference_interdigitation
                records.append(metric("tail interdigitation vs reference", "final", inter, "overlap", reference=args.reference_interdigitation,
                                      deviation=deviation, status=classify(deviation, 10.0, 20.0),
                                      reason=f"{deviation:+.1f} % vs the matched reference"))
            else:
                records.append(metric("tail interdigitation vs reference", "final", inter, "overlap", status="REFERENCE NEEDED",
                                      reason="production-window mean; no matched reference given (--reference-interdigitation)"))
        if "core_hydration" in last:
            records.append(metric("final core water", "final", last["core_hydration"]["ratio_percent"], "% of bulk",
                                  status=last["core_hydration"]["status"], reason="last frame; see the convergence series for persistence"))
        for name in sorted({r["resname"] for r in last["lipids"]}):
            residues = [res for res in last.get("residues", []) if res and res[0]["resname"] == name]
            if len(residues) >= 20 and name in AA_LIPIDS and name not in ("CHL1",):
                profile = scd_profile_from_residues(residues, CHARMM36_CHAINS)
                reference_scd = (args.reference_scd or {}).get(name, {})
                for chain, values in profile.items():
                    if values["n"]:
                        records.append(scd_record(name, chain, values, reference_scd.get(chain)))
    else:
        records.append(metric("lateral diffusion D", "final", None, "um^2/s", status="INSUFFICIENT SAMPLING",
                              reason="fewer than 10 frames (or no --frames)"))
    if args.stress:
        profile = read_stress_profile(Path(args.stress))
        midplane = frames["last_stage"]["midplane_nm"] if frames else float(np.median(profile["z_nm"]))
        tension = leaflet_tension(profile["z_nm"], profile["pi_bar"], midplane, profile.get("error_bar"))
        for key, leaflet in (("gamma_upper_mn_per_m", "upper"), ("gamma_lower_mn_per_m", "lower")):
            records.append(metric("leaflet tension", "final", tension[key], "mN/m", leaflet, uncertainty=tension[f"uncertainty_{leaflet}_mn_per_m"],
                                  status="NOT RUN", reason="per-leaflet value; the difference is graded"))
        records.append(metric("leaflet differential tension", "final", tension["delta_mn_per_m"], "mN/m",
                              uncertainty=tension["uncertainty_delta_mn_per_m"], status=tension["status"], reason=tension["reason"]))
    else:
        records.append(metric("leaflet differential tension", "final", None, "mN/m", status="NOT RUN", reason="no --stress profile given"))
    return records


def write_equilibration_report(out: Path, records: list[dict], series: dict | None) -> Path:
    """Write equilibration_validation.json/.md and append gates 3 and 4 to membrane_validation.json when it exists."""
    gate3 = [r for r in records if r["stage"] == "equilibrated"]
    gate4 = [r for r in records if r["stage"] == "final"]
    keys = ("frame", "apl_upper_A2", "apl_lower_A2", "thickness_A", "core_water_percent", "core_water_free", "helix_tilt_deg", "depth_A", "area_nm2")
    clean = lambda v: None if (isinstance(v, float) and not np.isfinite(v)) else v
    result = {"records": records,
              "gates": {"3 equilibration convergence": overall_status(gate3), "4 equilibrium physical properties": overall_status(gate4)},
              "series": {k: [clean(v) for v in series[k]] for k in keys} if series else None}
    (out / "equilibration_validation.json").write_text(json.dumps(result, indent=2, default=str) + "\n")
    text = ["# Equilibration and equilibrium validation\n",
            f"Gate 3 (convergence): **{result['gates']['3 equilibration convergence']['status']}**; "
            f"gate 4 (equilibrium properties): **{result['gates']['4 equilibrium physical properties']['status']}**\n",
            "## 3. Equilibration convergence\n", records_table(gate3), "## 4. Equilibrium physical validation\n", records_table(gate4)]
    (out / "equilibration_validation.md").write_text("\n".join(text))
    validation = out / "membrane_validation.json"
    if validation.is_file():
        record = json.loads(validation.read_text())
        record["records"] = [r for r in record.get("records", []) if r["stage"] not in ("equilibrated", "final")] + records
        record["gates"] = {**record.get("gates", {}), **result["gates"]}
        graded = [r for r in record["records"] if r["stage"] in ("slice", "backmap", "minimize", "equilibrated", "final")]
        record["overall"] = overall_status(graded)
        stages = {s["name"]: {} for s in record.get("stages", [])}
        stages["equilibrated"] = {"measure": True, "thickness": True, "orientation": True, "core_hydration": True}
        record["stage_matrix"] = stage_matrix(stages)
        validation.write_text(json.dumps(record, indent=2, default=str) + "\n")
        md = out / "membrane_validation.md"
        if md.is_file():
            body = md.read_text()
            sections = (("## 3. Equilibration convergence (gate 3)\n", gate3), ("## 4. Equilibrium physical validation (gate 4)\n", gate4))
            for heading, table in sections:
                body = body.replace(heading, heading + "\n" + records_table(table) + "\n", 1)
            previous = matrix_markdown(stage_matrix({s["name"]: {} for s in record.get("stages", [])}))
            body = body.replace(previous, matrix_markdown(record["stage_matrix"]), 1)
            md.write_text(body)
    return out / "equilibration_validation.md"


def main(argv: list | None = None) -> int:
    """Command line: grade an equilibration run and append it to the build's validation report."""
    parser = argparse.ArgumentParser(prog="python -m membraneforger.equilibration", description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True, help="the MembraneForger build directory")
    parser.add_argument("--energy", type=Path, help="gmx energy .xvg with Box-X, Box-Y, Box-Z (time in ps)")
    parser.add_argument("--frames", type=Path, nargs="*", default=[], help="evenly spaced .gro frames of the trajectory (whole molecules)")
    parser.add_argument("--frame-dt", type=float, default=None, metavar="PS",
                        help="time between frames in ps (default: spread over the energy series)")
    parser.add_argument("--production-fraction", type=float, default=0.5, help="final fraction of the run treated as production (default 0.5)")
    parser.add_argument("--temperature", type=float, default=310.0, metavar="K", help="simulation temperature for K_A (default 310 K)")
    parser.add_argument("--stress", type=Path, help="lateral pressure profile: z (nm), P_N - P_L (bar)[, error]")
    parser.add_argument("--reference-ka", type=float, default=None, metavar="MN_PER_M", help="matched reference K_A (mN/m)")
    parser.add_argument("--reference-d", type=float, default=None, metavar="UM2_PER_S", help="matched reference lipid diffusion (um^2/s)")
    parser.add_argument("--reference-thickness", type=float, default=None, metavar="A", help="matched reference bilayer thickness (A)")
    parser.add_argument("--reference-interdigitation", type=float, default=None, metavar="OVERLAP",
                        help="matched reference tail interdigitation (overlap fraction)")
    parser.add_argument("--reference-scd", type=Path, default=None, metavar="JSON",
                        help='matched S_CD profiles: {"POPC": {"sn1": [...], "sn2": [...]}, ...} in CHARMM36 carbon order')
    args = parser.parse_args(argv)
    args.reference_scd = json.loads(args.reference_scd.read_text()) if args.reference_scd else None
    settings = Settings()
    energy = box_series_from_xvg(args.energy) if args.energy else None
    frames = frame_series(args.frames, settings, args.out / "topol.top") if args.frames else None
    times = None
    if frames is not None:
        if args.frame_dt:
            times = np.arange(len(args.frames)) * args.frame_dt
        elif energy is not None:
            times = np.linspace(energy["time_ps"][0], energy["time_ps"][-1], len(args.frames))
    records = convergence_gate(energy, frames, times, settings) + equilibrium_gate(energy, frames, times, args, settings)
    path = write_equilibration_report(args.out, records, frames)
    verdict = overall_status(records)
    print(f"{args.out.name}\t{verdict['status']}\t{path}")
    for line in verdict["failures"] + verdict["warnings"]:
        print("  " + line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
