"""The 58 cells of eu_tha_k200 in which the solver (geometric path, reference setting) and GEMPACK
(Gragg 8-16-24, four subintervals, level path) differed: three-way comparison once the solver has run
on the level path.

    python analyze_level.py <level_run_results_folder> [<geometric_run_results_folder>]

Yardstick: outside when |a-b| > max(floor, 0.02*max(|a|,|b|)); floor 0.01 for percentage changes
(pmw, pm_cr), 1.0 for US$ million (cnt*)."""
import csv, sys
from pathlib import Path

ARCHIVE = Path(r"G:\My Drive\_RAK_\analytics\CGE\results_archive\2026_12_03_002_controlled_benchmark_stress_test")
OUT = Path(r"G:\My Drive\_RAK_\analytics\_results\2026_12_08_006_level_path_rerun")
COMPARISON = "eu_tha_k200: solver, reference against GEMPACK, Gragg 8-16-24, 4 subintervals"


def load_solution(folder):
    values = {}
    with open(Path(folder) / "julia_integrated_solution.csv", newline="") as stream:
        for row in csv.DictReader(stream):
            element = "|".join(part for part in (row["dim1"], row["dim2"], row["dim3"], row["dim4"]) if part)
            values[(row["variable"], element)] = float(row["value"])
    return values


def outside(a, b, floor):
    gap = abs(a - b)
    return gap > floor and gap > 0.02 * max(abs(a), abs(b))


def main():
    level = load_solution(sys.argv[1])
    geometric = load_solution(sys.argv[2]) if len(sys.argv) > 2 else None
    cells = [row for row in csv.DictReader(open(ARCHIVE / "outputs" / "stress_cells_outside.csv", newline=""))
             if row["comparison"] == COMPARISON]
    assert len(cells) == 58, len(cells)
    rows = [["variable", "element", "solver_geometric_archived", "solver_geometric_rerun", "solver_level",
             "gempack_level", "gap_geometric_vs_gempack", "gap_level_vs_gempack", "outside_before", "outside_after"]]
    still_out, resolved = [], 0
    reproduced = []
    for cell in cells:
        key = (cell["variable"], cell["element"])
        floor = 1.0 if cell["variable"].startswith("cnt") else 0.01
        archived, gempack = float(cell["first"]), float(cell["second"])
        now = level[key]
        rerun = geometric[key] if geometric else None
        if rerun is not None:
            reproduced.append(abs(rerun - archived))
        out_after = outside(now, gempack, floor)
        if out_after:
            still_out.append((abs(now - gempack), key))
        else:
            resolved += 1
        rows.append([key[0], key[1], f"{archived:.6f}", "" if rerun is None else f"{rerun:.6f}", f"{now:.6f}",
                     f"{gempack:.6f}", f"{abs(archived - gempack):.5f}", f"{abs(now - gempack):.5f}",
                     "yes", "yes" if out_after else "no"])
    with open(OUT / "level_path_58_cells.csv", "w", newline="") as stream:
        csv.writer(stream).writerows(rows)
    print(f"58 cells; on the level path {resolved} inside the yardstick against GEMPACK, {len(still_out)} still outside")
    if geometric:
        print(f"geometric rerun vs archived values over the 58 cells: largest difference {max(reproduced):.2e}")
    if still_out:
        still_out.sort(reverse=True)
        for gap, key in still_out[:10]:
            print(f"  still outside: {key[0]}({key[1]}) gap {gap:.4f}")
    by_kind = {}
    for cell in cells:
        kind = cell["variable"]
        key = (cell["variable"], cell["element"])
        floor = 1.0 if kind.startswith("cnt") else 0.01
        by_kind.setdefault(kind, [0, 0])
        by_kind[kind][0] += 1
        if not outside(level[key], float(cell["second"]), floor):
            by_kind[kind][1] += 1
    for kind, (total, ok) in sorted(by_kind.items()):
        print(f"  {kind}: {ok} of {total} inside on the level path")


if __name__ == "__main__":
    main()
