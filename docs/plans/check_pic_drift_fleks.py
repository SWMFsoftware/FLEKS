"""Heating of a plasma that drifts across B in FLEKS, with PIC or moment fluids.

Writes the input decks of the table in Section 2.8 of the PIC-fluid plan, runs a
2D FLEKS executable on them, and prints the energy gain of the electrons. PIC is
used as it is. The last two cases replace the particles by moment fluids.

    python3 check_pic_drift_fleks.py path/to/2D/FLEKS.exe work_dir [case ...]
"""

import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ELECTRON_MASS = 0.01  # the ion mass is 1


def comoving(smooth):
    return f"#COMOVING\nT\tsolveFieldInCoMov\n{smooth}\tnSmoothBackGroundU\n"


UPWIND_B = "\n#UPWINDB\nT\tuseUpwindB\n1.0\tlimiterThetaB\n0.0\tfixedUpwindVel\n"
STABLE = (
    comoving(5)
    + "\n#UPWINDE\nT\tuseUpwindE\n1.0\tlimiterThetaE\n"
    + UPWIND_B
    + "\n#SMOOTHJ\nT\tdoSmoothJ\n1\tnSmoothJ\n0.5\tcoefSmoothJ\n"
)


def fluid(moments):
    return (
        "#MOMENTFLUID\nT\tuseMomentFluid\n6\tnPass\n0.0\tclosureK0\n"
        f"T\tuseDissipation\n{moments}\tnMoment\n"
    )


# drift * h / dx, theta, Gauss's law correction, omega_pe * h, extra commands
CASES = {
    "rest": (0.0, 0.5, "F", 10, ""),
    "drift": (0.3, 0.5, "F", 10, ""),
    "drift_GL": (0.3, 0.5, "T", 10, ""),
    "drift_GL51": (0.3, 0.51, "T", 10, ""),
    "drift_wp1": (0.3, 0.51, "T", 1, ""),
    "slow": (0.03, 0.51, "T", 10, ""),
    "comoving": (0.3, 0.51, "T", 10, comoving(0)),
    "upwind_b": (0.3, 0.51, "T", 10, UPWIND_B),
    "comoving_b": (0.3, 0.51, "T", 10, comoving(5) + UPWIND_B),
    "stabilized": (0.3, 0.51, "T", 10, STABLE),
    "fluid5": (0.3, 0.5, "F", 10, fluid(5)),
    "fluid10": (0.3, 0.5, "F", 10, fluid(10)),
}


def deck(drift, theta, correct, wp, extra, thermal=0.077):
    """h = 10, dx = 1, c = 1 in code units, |Omega_e| = 0.2 omega_pe."""
    drift, wp, thermal = drift / 10, wp / 10, thermal / 10
    number = wp**2 * ELECTRON_MASS / (4 * math.pi)
    b = 0.2 * wp * ELECTRON_MASS
    species = (
        f"{number * 65.15939:.10e}\trho\n0.0\tux\n{drift * 100:.8e}\tuy\n0.0\tuz\n"
        f"{ELECTRON_MASS * thermal**2 * 1.21146e6:.8e}\tT\n"
    )
    blocks = [
        "#INITFROMSWMF\nF\tinitFromSWMF\n",
        "#GEOMETRY\n-16\txMin\n16\txMax\n-2\tyMin\n2\tyMax\n-0.5\tzMin\n0.5\tzMax\n",
        "#NCELL\n32\tnCellX\n4\tnCellY\n1\tnCellZ\n",
        "#MAXBLOCKSIZE\n16\tx\n4\ty\n1\tz\n",
        "#PERIODICITY\nT\tx\nT\ty\nT\tz\n",
        "#SOLVEEM\nT\tsolveEM\n",
        f"#DISCRETIZATION\n{theta}\ttheta\n0.0\tratioDivC2C\n",
        f"#DIVE\n{correct}\tdoCorrectDivE\n"
        + ("3\tnDivECorrection\n" if correct == "T" else ""),
        f"#PLASMA\n2\tnSpecies\n{ELECTRON_MASS}\tmass\n-1.0\tcharge\n1.0\tmass\n"
        "1.0\tcharge\n",
        f"#UNIFORMSTATE\n{species}{species}0.0\tbx\n0.0\tby\n{b * 1.0439e-8:.10e}\tbz\n"
        f"{-drift * b * 1.0439e-3:.10e}\tex\n0.0\tey\n0.0\tez\n",
        "#TIMESTEPPING\nT\tuseFixedDt\n10.0\tdt\n",
        "#NORMALIZATION\n1.0e5\tlNormSI\n1.0e5\tuNormSI\n",
        "#PARTICLES\n8\tx\n8\ty\n1\tz\n",
        "#RESAMPLING\nF\tdoReSampling\n",
        "#EFIELDSOLVER\n1e-8\ttol\n400\titer\n",
        "#SAVELOG\n25\tdnSavePic\n25\tdnSavePT\n",
        extra,
        "#STOP\n1000\tMaxIter\n-1\tTimeMax\n",
    ]
    text = "\n".join(block for block in blocks if block)
    # A single space after a number would be read as a unit.
    return text.replace("\t", " " * 12), number * ELECTRON_MASS * thermal**2


def run(name, exe, work):
    folder = work / name
    for part in ("PC/plots", "PC/restartOUT"):
        (folder / part).mkdir(parents=True, exist_ok=True)
    for old in folder.glob("PC/plots/log_pic*"):
        old.unlink()
    text, pressure = deck(*CASES[name])
    (folder / "PARAM.in").write_text(text)
    with open(folder / "out.txt", "w") as out:
        code = subprocess.run([exe], cwd=folder, stdout=out, stderr=out).returncode
    if code:
        return f"{name:11} stopped, see {folder / 'out.txt'}"
    lines = next(folder.glob("PC/plots/log_pic*")).read_text().splitlines()
    column = lines[0].split().index("Epart0")
    energy = {int(r.split()[1]): float(r.split()[column]) for r in lines[1:]}
    start = energy[0]
    # 128 cells of unit volume.
    gain = {s: (e - start) / (1.5 * pressure * 128) for s, e in energy.items()}
    peak = max((gain[s] for s in (25, 100, 250, 500, 975) if s in gain), key=abs)
    last = max(gain)
    return f"{name:11} peak {peak:10.3g}   step {last}: {gain[last]:10.3g}"


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    exe, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    print("Gain of the electron energy / initial thermal energy")
    with ThreadPoolExecutor(4) as pool:
        for line in pool.map(lambda n: run(n, exe, work), sys.argv[3:] or CASES):
            print(line, flush=True)
