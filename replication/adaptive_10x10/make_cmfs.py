"""Generate GEMSIM CMF files for the 10x10 GEMPACK 12.2 benchmark.

Run matrix: shocks tms("GrainsCrops","SEAsia","WestEurope") in {-10, -60, -90}
x methods {gragg246, gragg81624, bosha_e10, bosha_e01, dopri_e10, dopri_e01, ref
(Gragg 80 120 160)}.

LU options pinned to the same configuration as the full-database benchmark
(LU decompose transpose = yes; Markowitz pivots in MA48 = no; MA48 compress = no).
Writes CMFs into the folder named by GTAP10X10_GEMPACK_RUNS in the environment
(default C:/temp/gtap10x10/gempack/runs).
"""

import os

RUNS_DIR = os.environ.get("GTAP10X10_GEMPACK_RUNS", r"C:\temp\gtap10x10\gempack\runs")

CLOSURE = """! Standard fixed-endowment closure for gtapv7
Exogenous
pop
         psaveslack pfactwld
         profitslack incomeslack endwslack
         cgdslack
         tradslack
         ams atm atf ats atd
         aosec aoreg avasec avareg
         aintsec aintreg aintall
         afcom afsec afreg afecom afesec afereg
         aoall afall afeall
         au dppriv dpgov dpsave
         to tinc
         tpreg tm tms tx txs
         qe
         qesf;
Rest endogenous;
"""

METHODS = {
    "gragg246":   "Method = Gragg;\nSteps = 2 4 6;\n",
    "gragg81624": "Method = Gragg;\nSteps = 8 16 24;\n",
    "bosha_e10":  "Method = RungeKutta;\nRK flavor = BoSha32;\nsteps = 2;\n"
                  "adaptive step size = yes;\nepsTolerance = 0.1;\n",
    "bosha_e01":  "Method = RungeKutta;\nRK flavor = BoSha32;\nsteps = 2;\n"
                  "adaptive step size = yes;\nepsTolerance = 0.01;\n",
    "dopri_e10":  "Method = RungeKutta;\nRK flavor = DoPri54;\nsteps = 2;\n"
                  "adaptive step size = yes;\nepsTolerance = 0.1;\n",
    "dopri_e01":  "Method = RungeKutta;\nRK flavor = DoPri54;\nsteps = 2;\n"
                  "adaptive step size = yes;\nepsTolerance = 0.01;\n",
    "ref":        "Method = Gragg;\nSteps = 80 120 160;\n",
}

SHOCKS = {"m10": -10, "m60": -60, "m90": -90}

TEMPLATE = """auxiliary files = ..\\gtapv7;
file GTAPSETS = ..\\sets.har;
file GTAPDATA = ..\\basedata.har;
file GTAPPARM = ..\\default.prm;
updated file GTAPDATA = {name}_updated.har;
file GTAPVOL = {name}_volume.har;
file WELVIEW = {name}_welfare.har;
file GTAPSUM = {name}_summary.har;
solution file = {name};
log file = {name}.log;
cpu = yes;
NDS = yes;
check-on-read elements = warn;
LU decompose transpose = yes;
Markowitz pivots in MA48 = no;
MA48 compress = no;
verbal description = 10x10 benchmark {name};
{method}{closure}
Shock tms("GrainsCrops","SEAsia","WestEurope") = {shock};
"""


def main():
    os.makedirs(RUNS_DIR, exist_ok=True)
    names = []
    for sname, sval in SHOCKS.items():
        for mname, mtext in METHODS.items():
            name = f"{mname}_{sname}"
            cmf = TEMPLATE.format(name=name, method=mtext,
                                  closure=CLOSURE, shock=sval)
            with open(os.path.join(RUNS_DIR, name + ".cmf"), "w") as f:
                f.write(cmf)
            names.append(name)
    with open(os.path.join(RUNS_DIR, "run_list.txt"), "w") as f:
        f.write("\n".join(names) + "\n")
    print(f"wrote {len(names)} CMFs to {RUNS_DIR}")


if __name__ == "__main__":
    main()
