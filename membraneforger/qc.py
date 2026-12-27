#//=============================================================
#// MembraneForger - (c) 2026 Roland Del Mundo
#// One record format and one classification rule for every validation metric of the build.
#//=============================================================
"""The common currency of the validation gates: a metric record and its PASS / WARNING / FAIL classification.

Every analysis (packing, RDF, thickness, hydration, convergence, diffusion, ...) ends in records of this shape so
that the report tables, the stage matrix and the overall verdict can be assembled without knowing the analysis:

    metric(name, stage, value, units, leaflet=..., reference=..., uncertainty=..., n=..., deviation=..., status=..., reason=...)

Statuses: PASS, WARNING, FAIL, INSUFFICIENT SAMPLING (the data cannot decide), REFERENCE NEEDED (no matched control
to judge against: the value is reported, never graded), NOT RUN. Poor sampling is never turned into a PASS or a FAIL.

classify() grades an absolute deviation against a (pass, warning) ceiling pair; classify_percentile() grades a value
against the empirical distribution of a matched control (central 95 % PASS, 95-99 % WARNING, beyond FAIL; one-sided
for a deviation, where only the upper tail warns or fails).
overall_status() reduces a list of records to one of PASS, PASS WITH WARNINGS, FAIL or INSUFFICIENT SAMPLING.
"""
import numpy as np

__all__ = ['STATUSES', 'metric', 'classify', 'classify_percentile', 'overall_status', 'worst', 'records_table']

STATUSES = ("PASS", "WARNING", "FAIL", "INSUFFICIENT SAMPLING", "REFERENCE NEEDED", "NOT RUN")
RANK = {"PASS": 0, "NOT RUN": 0, "REFERENCE NEEDED": 1, "WARNING": 2, "INSUFFICIENT SAMPLING": 3, "FAIL": 4}


# Checks whose PASS / WARNING limits have no published source: hand-set values, or (box, APL, thickness, tilt and depth drifts in an
# equilibration) measured only on 65 class B1 equilibrations at 310 K.
# They are reported and flagged, never a failure: a value beyond the FAIL limit is recorded as a WARNING. Matched by the start of
# the metric name; the convergence names only at the "equilibrated" stage (the same names are other tests at other stages).
PROVISIONAL_METRICS = ("S_CD", "core water", "final core water", "tail interdigitation", "area compressibility K_A", "TM helix tilt",
                       "protein insertion depth", "leaflet tension", "leaflet differential tension", "lateral diffusion")
PROVISIONAL_CONVERGENCE = ("box area", "box volume", "APL", "bilayer thickness")
PROVISIONAL_NOTE = "provisional band, not calibrated"


def is_provisional(name: str, stage: str) -> bool:
    """True for the checks whose limits are provisional (see PROVISIONAL_METRICS)."""
    if name == "bilayer thickness vs reference":  # not one of the eight pairs: keeps its limits
        return False
    return name.startswith(PROVISIONAL_METRICS) or (stage == "equilibrated" and name.startswith(PROVISIONAL_CONVERGENCE))


def metric(name: str, stage: str, value, units: str, leaflet: str | None = None, reference=None, uncertainty=None,
           n: int | None = None, deviation=None, status: str = "NOT RUN", reason: str = "") -> dict:
    """One validation metric with everything a reader needs to judge it."""
    if status not in STATUSES:
        raise ValueError(f"unknown status {status}")
    provisional = is_provisional(name, stage)
    if provisional:
        if status == "FAIL":
            status, reason = "WARNING", f"{reason} [{PROVISIONAL_NOTE}: beyond the FAIL limit, reported as a WARNING, never a failure]"
        else:
            reason = f"{reason} [{PROVISIONAL_NOTE}]"
    clean = lambda v: None if v is None else (float(v) if isinstance(v, (int, float, np.floating, np.integer)) and not isinstance(v, bool) else v)
    return {"metric": name, "stage": stage, "leaflet": leaflet, "value": clean(value), "units": units, "reference": clean(reference),
            "uncertainty": clean(uncertainty), "n": None if n is None else int(n), "deviation": clean(deviation),
            "status": status, "reason": reason, **({"provisional": True} if provisional else {})}


def classify(deviation, pass_max: float, warning_max: float, absolute: bool = True) -> str:
    """PASS when |deviation| <= pass_max, WARNING up to warning_max, FAIL beyond; None is INSUFFICIENT SAMPLING."""
    if deviation is None or (isinstance(deviation, float) and not np.isfinite(deviation)):
        return "INSUFFICIENT SAMPLING"
    d = abs(deviation) if absolute else deviation
    return "PASS" if d <= pass_max else "WARNING" if d <= warning_max else "FAIL"


def classify_percentile(value: float, control: np.ndarray, minimum: int = 20, one_sided: bool = False) -> tuple[str, float | None]:
    """Grade a value against a control distribution: inside its central 95 % PASS, 95-99 % WARNING, beyond FAIL.

    one_sided: the value is a deviation (an RMS difference, a composition distance), where only the upper tail is a
    defect: PASS below the 95th percentile of the control, WARNING below the 99th, FAIL above. A deviation smaller
    than the control's is then never graded down.
    """
    # Returns the status and the empirical percentile of the value: two-sided (0.5 = median, 0 or 1 = extreme) or,
    # one-sided, the fraction of the control below the value.
    control = np.asarray(control, dtype=float)
    control = control[np.isfinite(control)]
    if len(control) < minimum or value is None or not np.isfinite(value):
        return "INSUFFICIENT SAMPLING", None
    below = float((control < value).mean())
    if one_sided:
        return ("PASS" if below <= 0.95 else "WARNING" if below <= 0.99 else "FAIL"), round(below, 4)
    two_sided = 2.0 * min(below, 1.0 - below)  # 1 at the median, 0 beyond the extremes
    return ("PASS" if two_sided > 0.05 else "WARNING" if two_sided > 0.01 else "FAIL"), round(1.0 - two_sided, 4)


def worst(statuses: list[str]) -> str:
    """The most severe of several statuses."""
    return max(statuses, key=lambda s: RANK[s]) if statuses else "NOT RUN"


def overall_status(records: list[dict], required: tuple = ()) -> dict:
    """Reduce metric records to one verdict: PASS, PASS WITH WARNINGS, FAIL or INSUFFICIENT SAMPLING."""
    # `required` names metrics that must be present and graded for a plain PASS (an absent or ungraded required
    # metric gives INSUFFICIENT SAMPLING at best). FAIL anywhere is FAIL; otherwise poor sampling of any graded
    # metric is INSUFFICIENT SAMPLING; otherwise any WARNING or REFERENCE NEEDED is PASS WITH WARNINGS.
    statuses = [r["status"] for r in records]
    present = {r["metric"] for r in records if r["status"] not in ("NOT RUN",)}
    missing = [name for name in required if name not in present]
    if "FAIL" in statuses:
        verdict = "FAIL"
    elif "INSUFFICIENT SAMPLING" in statuses or missing:
        verdict = "INSUFFICIENT SAMPLING"
    elif "WARNING" in statuses or "REFERENCE NEEDED" in statuses:
        verdict = "PASS WITH WARNINGS"
    else:
        verdict = "PASS"
    counts = {s: statuses.count(s) for s in STATUSES if statuses.count(s)}
    where = lambda r: f"{r['metric']} ({r['stage']}{', ' + r['leaflet'] if r['leaflet'] else ''}): {r['reason']}"
    return {"status": verdict, "counts": counts, "missing_required": missing,
            "failures": [where(r) for r in records if r["status"] == "FAIL"],
            "warnings": [where(r) for r in records if r["status"] in ("WARNING", "REFERENCE NEEDED", "INSUFFICIENT SAMPLING")]}


def records_table(records: list[dict]) -> str:
    """Metric records as a Markdown table."""
    cell = lambda v, d=3: "-" if v is None else (f"{v:.{d}g}" if isinstance(v, float) else str(v))
    head = ("| Metric | Stage | Leaflet | Value | Units | Reference | Uncertainty | N | Deviation | Status | Reason |\n"
            "|---|---|---|---:|---|---:|---:|---:|---:|---|---|\n")
    # The tilt of a helix bundle is good to a few degrees, so it is shown to the whole degree; the JSON and the grading keep the full value.
    show = lambda r, key: f"{r[key]:.0f}" if r["metric"] == "TM helix tilt" and isinstance(r[key], float) else cell(r[key], 4)
    rows = [f"| {r['metric']} | {r['stage']} | {r['leaflet'] or '-'} | {show(r, 'value')} | {r['units']} | {show(r, 'reference')} | "
            f"{cell(r['uncertainty'])} | {cell(r['n'])} | {cell(r['deviation'])} | {r['status']} | {r['reason']} |" for r in records]
    note = (f"\nRows marked \"{PROVISIONAL_NOTE}\" have PASS and WARNING limits that are hand-set or measured only on 65 class B1 equilibrations; "
            "a value beyond the FAIL limit is reported as a WARNING and never stops or fails a build.\n"
            if any(r.get("provisional") for r in records) else "")
    return head + "\n".join(rows) + "\n" + note
