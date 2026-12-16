"""Referee round 3, point 1: recompute the 10x10 adaptive comparison on a COMMON output set.

For every run (GEMPACK methods and the Julia solver's settings) the exception counts and largest
gaps are computed on the same variable-element keys: the outputs the solver reports (the variables
of the condensed system), intersected with the outputs SLTOHT extracts from GEMPACK's solutions.
The broader all-output GEMPACK checks are kept in separate full_* columns.

Also corrects the Gragg pass counts to the paper's convention (the shared initial evaluation is
counted once: 2-4-6 -> 13, 8-16-24 -> 49, 80-120-160 -> 361).  Adaptive Runge-Kutta counts stay
at tried steps x passes per step (BoSha32 4, DoPri54 7), the manual's own accounting, in which the
evaluation that starts a step is part of the step.  Julia counts are the solver's own
nonlinear_passes (one coefficient evaluation + one linear solve each, initial evaluations included).

Writes ..\\tables\\exp_adaptive_10x10.csv.  The runs it reads are taken from two folders, which the
environment can name: GTAP10X10_GEMPACK_RUNS (GEMPACK's solutions and consoles, where make_cmfs.py wrote the
command files) and GTAP10X10_JULIA_RUNS (the solver's runs: the runs folder of the work folder in
paths_10x10.example.toml).
"""

import csv
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from harpy import HarFileObj

RUNS = Path(os.environ.get("GTAP10X10_GEMPACK_RUNS", r"C:\temp\gtap10x10\gempack\runs"))
JULIA = Path(os.environ.get("GTAP10X10_JULIA_RUNS", r"C:\temp\gtap10x10\julia\runs"))
TABLES = Path(__file__).resolve().parents[1] / "tables"

MONEY = ("ev", "wev", "del_tbal", "cnt")
RATIO = ("del_tbalry", "del_indtax", "del_tax", "del_ttax")

GEMPACK_METHODS = ["gragg246", "gragg81624", "bosha_e10", "bosha_e01",
                   "dopri_e10", "dopri_e01", "ref"]
JULIA_SETTINGS = [("fast", "Julia fast 4x2"), ("acc", "Julia accurate 4x3"),
                  ("ref", "Julia reference 8x6")]
SHOCKS = ["m10", "m60", "m90"]
RK_PASSES = {"bosha": 4, "dopri": 7}


def floor_of(variable):
    if variable.startswith(RATIO):
        return 1e-6
    return 1.0 if variable.startswith(MONEY) else 0.01


def kind_of(variable):
    if variable.startswith(RATIO):
        return "ratio"
    return "money" if variable.startswith(MONEY) else "percentage"


def gempack_solution(path):
    har = HarFileObj(str(path))
    found = {}
    for key in har.getHeaderArrayNames():
        if not key.strip().isdigit():
            continue
        obj = har[key]
        variable = obj.long_name.split("#")[0].strip().lower()
        array = np.asarray(obj.array, dtype=float)
        axes = ([[str(s).strip().lower() for s in dim.dim_desc] for dim in obj.sets.dims]
                if array.ndim else [])
        if axes and any(len(a) != n for a, n in zip(axes, array.shape)):
            continue
        labels = ["|".join(t) for t in pd.MultiIndex.from_product(axes)] if axes else [""]
        found[variable] = pd.Series(array.ravel(), index=labels)
    return found


def solver_solution(folder):
    frame = pd.read_csv(folder / "julia_integrated_solution.csv",
                        dtype={"dim1": str, "dim2": str, "dim3": str, "dim4": str},
                        usecols=["variable", "dim1", "dim2", "dim3", "dim4", "value"])
    frame["variable"] = frame.variable.str.lower()
    dims = frame[["dim1", "dim2", "dim3", "dim4"]].fillna("")
    label = dims.dim1.str.lower()
    for column in ("dim2", "dim3", "dim4"):
        part = dims[column].str.lower()
        label = np.where(part.eq(""), label, label + "|" + part)
    frame["label"] = label
    return {variable: part.set_index("label").value.astype(float)
            for variable, part in frame.groupby("variable")}


def restrict(solution, keys):
    """The solution cut down to the given {variable: set of labels}."""
    out = {}
    for variable, labels in keys.items():
        if variable in solution:
            series = solution[variable]
            out[variable] = series[series.index.isin(labels)]
    return out


def agreement(left, right):
    """compared, outside, largest gap and its cell for percentage and money kinds."""
    compared = outside = 0
    largest = {"percentage": 0.0, "money": 0.0, "ratio": 0.0}
    worst = {}
    for variable in sorted(set(left) & set(right)):
        a, b = left[variable], right[variable]
        if not a.index.is_unique or not b.index.is_unique:
            continue
        both = pd.concat([a.rename("first"), b.rename("second")], axis=1, join="inner")
        if both.empty:
            continue
        x, y = both["first"].to_numpy(), both["second"].to_numpy()
        gap, size = np.abs(x - y), np.maximum(np.abs(x), np.abs(y))
        flag = (gap > floor_of(variable)) & (gap > 0.02 * size)
        compared += len(both)
        outside += int(flag.sum())
        kind = kind_of(variable)
        if gap.max() > largest[kind]:
            largest[kind] = float(gap.max())
            worst[kind] = f"{variable}({both.index[int(np.argmax(gap))]})"
    return compared, outside, largest, worst


def gemsim_steps(console):
    text = console.read_text(errors="replace")
    rows = re.findall(r"RK \|\s+[\d.]+\s+\|\s+[\d.]+\s+\|\s+(PASS|FAIL)", text)
    if rows:
        accepted = sum(1 for r in rows if r == "PASS")
        return f"{accepted} accepted / {len(rows)} tried"
    m = re.search(r"^\s*(?:S|s)teps\s*=\s*([\d ]+);", text, re.M)
    return m.group(1).strip() if m else ""


def passes_of(method, steps, shock):
    if method.startswith("gragg") or method == "ref":
        return sum(int(s) for s in steps.split()) + 1       # shared initial evaluation counted once
    tried = int(re.search(r"/ (\d+) tried", steps).group(1))
    return tried * RK_PASSES["bosha" if "bosha" in method else "dopri"]


def julia_passes(shock, setting):
    with open(JULIA / f"{shock}_{setting}" / "results" / "summary.csv", newline="") as f:
        return int(next(csv.DictReader(f))["nonlinear_passes"])


def stats(solution, reference, prefix):
    compared, outside, largest, worst = agreement(solution, reference)
    return {f"{prefix}_cells": compared, f"{prefix}_outside": outside,
            f"{prefix}_largest_pp": f"{largest['percentage']:.6g}",
            f"{prefix}_worst_pp": worst.get("percentage", ""),
            f"{prefix}_largest_money": f"{largest['money']:.6g}",
            f"{prefix}_worst_money": worst.get("money", "")}


def main():
    timings = {}
    for line in (RUNS / "timings_wall.csv").read_text().splitlines():
        name, code, seconds = line.split(",")
        timings[name] = (int(code), float(seconds))

    # the common key set: what the solver reports, confirmed identical across its runs
    julia_solutions = {(shock, setting): solver_solution(JULIA / f"{shock}_{setting}" / "results")
                       for shock in SHOCKS for setting, _ in JULIA_SETTINGS}
    key_sets = [{v: frozenset(s.index) for v, s in sol.items()} for sol in julia_solutions.values()]
    assert all(k == key_sets[0] for k in key_sets[1:]), "solver runs report different keys"
    julia_keys = {v: set(s) for v, s in key_sets[0].items()}
    julia_total = sum(len(s) for s in julia_keys.values())

    rows = []
    for shock in SHOCKS:
        reference_full = gempack_solution(RUNS / f"ref_{shock}.sol")
        common_keys = {v: julia_keys[v] & set(reference_full[v].index)
                       for v in julia_keys if v in reference_full}
        common_total = sum(len(s) for s in common_keys.values())
        reference_common = restrict(reference_full, common_keys)
        print(f"{shock}: solver reports {julia_total} outputs, common with GEMPACK {common_total}")

        for method in GEMPACK_METHODS:
            name = f"{method}_{shock}"
            solution = gempack_solution(RUNS / f"{name}.sol")
            steps = gemsim_steps(RUNS / f"{name}.console.txt")
            row = {"shock": shock, "run": f"GEMPACK {method}", "exit": timings[name][0],
                   "passes": passes_of(method, steps, shock), "steps": steps}
            row.update(stats(restrict(solution, common_keys), reference_common, "matched"))
            row.update(stats(solution, reference_full, "full"))
            rows.append(row)
        for setting, label in JULIA_SETTINGS:
            solution = julia_solutions[(shock, setting)]
            row = {"shock": shock, "run": label, "exit": 0,
                   "passes": julia_passes(shock, setting), "steps": ""}
            row.update(stats(restrict(solution, common_keys), reference_common, "matched"))
            rows.append(row)
        print(f"  done {shock}")

    fields = ["shock", "run", "exit", "passes", "steps",
              "matched_cells", "matched_outside", "matched_largest_pp", "matched_worst_pp",
              "matched_largest_money", "matched_worst_money",
              "full_cells", "full_outside", "full_largest_pp", "full_worst_pp",
              "full_largest_money", "full_worst_money"]
    target = TABLES / "exp_adaptive_10x10.csv"
    with open(target, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})
    print("wrote", target)


if __name__ == "__main__":
    main()
