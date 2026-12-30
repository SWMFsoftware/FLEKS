#!/usr/bin/env python3
"""Validator for the moment fluids (#MOMENTFLUID, tests/basic/moment_fluid)."""

import glob
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np

RUN_DIR = "run_test"

# Limits of the relative change of the total energy. The solver tolerance is
# 1e-8 (1e-6 for the current sheet).
ENERGY_TOL = {
    "full": 1e-11,
    "stiff5": 1e-11,
    "wave5": 1e-10,
    "wave6": 1e-10,
    "aniso10": 1e-10,
    "drift5": 1e-10,
    "cross5": 1e-10,
    "pair": 1e-10,
    "alfven6": 1e-10,
    "mirror6": 1e-10,
    "firehose6": 1e-10,
    "stream5": 1e-10,
    "sheet6": 1e-7,
    "sheet10": 1e-7,
    "region_edge": 1e-10,
    "region_trigger": 1e-9,
    # The upwind diffusion and the comoving frame do not conserve the total energy.
    "mixed_upwind": 1e-3,
    "region_upwind": 1e-3,
}

# Decks with particles: number of particles after the last step of each session.
# 10 x 10 in each of 32 x 32 cells.
N_PART = 102400
PARTICLES = {
    "convert": {
        50: (N_PART, N_PART),
        100: (0, 0),
        150: (N_PART, N_PART),
        200: (0, N_PART),
        250: (N_PART, 0),
    },
    "convert10": {10: (N_PART, N_PART), 20: (0, 0), 30: (N_PART, N_PART), 40: (0, 0)},
}


# Ghost cells of the fluids in the restart files.
N_GHOST = 2

# Decks with a PIC region.
REGIONS = ("region", "region_upwind", "region_move", "region3d")


class CheckError(Exception):
    """A check failed. The message is the reason."""


def _check_finite(rows, what):
    """max() and min() can ignore NaN, so every check needs finite values."""
    if not all(np.isfinite(value).all() for row in rows for value in row.values()):
        raise CheckError(f"{what} contains NaN or Inf")


def _deck():
    with open(os.path.join(RUN_DIR, "PARAM.in")) as f:
        return f.read()


def _deck_values(name):
    """Values of a parameter in all sessions."""
    return [int(v) for v in re.findall(rf"^(\S+)\s+{name}\b", _deck(), flags=re.M)]


def set_run_dir(run_dir):
    """Point the validator at the current run directory."""
    global RUN_DIR
    RUN_DIR = run_dir


def _read_plots():
    """Fields {name: values} of all real8 plots, in the order of the steps."""
    plots = []
    for path in sorted(glob.glob(os.path.join(RUN_DIR, "PC", "plots", "z=0*.out"))):
        records = []
        with open(path, "rb") as f:
            while head := f.read(4):
                n_byte = int.from_bytes(head, "little")
                records.append(f.read(n_byte))
                f.read(4)
        # Header, sizes, grid, parameters, names, coordinates, one per variable.
        n_dim = len(records[2]) // 4
        n_var = int(np.frombuffer(records[1][-4:], "<i4")[0])
        names = records[-n_var - 2].decode().lower().split()[n_dim:]
        fields = [np.frombuffer(r, "<f8") for r in records[-n_var:]]
        plots.append(dict(zip(names, fields)))
        coords = np.frombuffer(records[-n_var - 1], "<f8").reshape(n_dim, -1)
        plots[-1]["x"], plots[-1]["y"] = coords[0], coords[1]
    n_plot = max(_deck_values("MaxIter")) // max(_deck_values("dn")) + 1
    if len(plots) != n_plot:
        raise CheckError(f"{len(plots)} plots instead of {n_plot}")
    _check_finite(plots, "A plot")
    return plots


def _stdout():
    with open(os.path.join(RUN_DIR, "fleks_stdout.log"), errors="replace") as f:
        return f.read()


def _swap_species(deck):
    """The same deck with the two species in the opposite order."""
    lines = deck.splitlines()
    for command, n_line in (("#PLASMA", 2), ("#UNIFORMSTATE", 5)):
        i = lines.index(command) + (2 if command == "#PLASMA" else 1)
        j, k = i + n_line, i + 2 * n_line
        lines[i:k] = lines[j:k] + lines[i:j]
    return "\n".join(lines) + "\n"


def _rerun(
    changes, n_proc=None, must_stop=False, edit=None, read=None, restart=None, args=()
):
    """Run the deck again with other parameter values {name: value}.

    The function edit can change the text of the deck further.

    Returns the output and the rows of the log. The run must finish, or stop
    with an error if must_stop is set. read(folder) can read the plots before the
    folder is deleted. The run starts from the restart files in the folder restart.
    args are arguments of the program.
    """
    if n_proc is None:
        n_proc = _n_proc()
    path = os.path.join(RUN_DIR, "rerun")
    shutil.rmtree(path, ignore_errors=True)
    for folder in ("plots", "restartOUT"):
        os.makedirs(os.path.join(path, "PC", folder))
    if restart:
        shutil.copytree(restart, os.path.join(path, "PC", "restartIN"))
    with open(os.path.join(RUN_DIR, "PARAM.in")) as f:
        deck = f.read()
    for name, value in changes.items():
        deck, n = re.subn(rf"^\S+(\s+{name}\b)", rf"{value}\1", deck, flags=re.M)
        if n != 1:
            raise ValueError(f"{name} occurs {n} times in the deck")
    if edit:
        deck = edit(deck)
    if restart:
        deck = "#INCLUDE\nPC/restartIN/FLEKS1_restart.H\n\n" + deck
    with open(os.path.join(path, "PARAM.in"), "w") as f:
        f.write(deck)
    cmd = [os.path.realpath(os.path.join(RUN_DIR, "FLEKS.exe")), *args]
    if must_stop:
        # The backtrace of AMReX takes several seconds.
        cmd.append("amrex.signal_handling=0")
    if n_proc > 1:
        cmd = ["mpirun", "-n", str(n_proc)] + cmd
    try:
        run = subprocess.run(
            cmd, cwd=path, capture_output=True, text=True, errors="replace", timeout=120
        )
        rows = []
        for log in glob.glob(os.path.join(path, "PC", "plots", "log_pic*.log")):
            with open(log) as f:
                names = f.readline().split()
                rows = [dict(zip(names, map(float, line.split()))) for line in f]
        if (run.returncode != 0) != must_stop:
            raise CheckError(f"The run with {changes} has exit code {run.returncode}")
        # A run that stops because of its input has no log.
        if not rows and not must_stop:
            raise CheckError(f"The run with {changes} has no log")
        _check_finite(rows, f"The log of the run with {changes}")
        if read:
            read(os.path.join(path, "PC", "plots"))
        return run.stdout + run.stderr, rows
    finally:
        shutil.rmtree(path, ignore_errors=True)


def _n_proc():
    match = re.search(r"MPI initialized with\s+(\d+)\s+MPI", _stdout())
    return int(match.group(1)) if match else 1


def _count(text, name):
    """Sum of a counter over all reports."""
    return sum(int(n) for n in re.findall(rf"{name} (\d+)", text))


def _energy_change(rows):
    return max(abs(row["Etot"] / rows[0]["Etot"] - 1.0) for row in rows)


def _check_failed_solver(text):
    """The code must stop if the field solver does not converge."""
    out, _ = _rerun({"EFieldIter": 2}, must_stop=True)
    if "the E solver did not converge" not in out:
        return False, "A run without a converged E solver did not stop"
    return True, text + ", stops without a converged E solver"


def _check_large_step(text):
    """A step above the limit of the transport needs passes that converge."""
    out, rows = _rerun({"dt": 0.12, "MaxIter": 10, "dnReport": 1, "dnSavePic": 1})
    if "is above 1" not in out:
        return False, "The code did not report a large time step"
    change = _energy_change(rows)
    if not (len(rows) == 11 and change < 1e-7):
        return False, f"Total energy changes by {change:.1e} with a large time step"
    for changes, message in (
        ({"dt": 0.12, "nPass": 2}, "passes do not converge"),
        ({"dt": 0.3}, "must not exceed"),
    ):
        out, _ = _rerun(changes, must_stop=True)
        if message not in out:
            return False, f"The run with {changes} did not stop for its time step"
    return True, text + ", stops only if a large step does not converge"


def _fluid_boxes(folder, species, edit=None):
    """Cells of a fluid in the restart files, one entry per box.

    An entry holds the index arrays of the directions and the values (rho, u,
    pressure), without ghost cells. edit(index, values) can change the values of
    all cells, ghost cells included, in the files.

    The plots are on the nodes, where a wave that alternates from cell to cell
    does not appear.
    """
    boxes = []
    for path in glob.glob(os.path.join(folder, f"*_fluid{species}_lev_0_D_*")):
        with open(path, "r+b") as f:
            while head := f.readline().decode():
                # FAB ((8, (bits ...)), ...)((low) (high) (type)) number of components
                real = f"<f{int(re.match(r'FAB ..8, .(\d+) ', head)[1]) // 8}"
                low, high = re.search(
                    r"\(\((\S+)\) \((\S+)\) \(\S+\)\) \d+$", head
                ).groups()
                low, high = (np.array(v.split(","), dtype=int) for v in (low, high))
                size, n_var = tuple(high - low + 1), int(head.split()[-1])
                start = f.tell()
                n_byte = np.dtype(real).itemsize * n_var * int(np.prod(size))
                values = np.frombuffer(f.read(n_byte), real)
                values = values.reshape(size + (n_var,), order="F").copy()
                if not (
                    np.isfinite(values).all() and (values[..., [0, 4]] > 0.0).all()
                ):
                    raise CheckError(
                        f"Bad values in the restart files of fluid {species}"
                    )
                index = np.indices(size) + low.reshape(-1, *[1] * len(size))
                if edit:
                    edit(index, values)
                    f.seek(start)
                    f.write(values.tobytes(order="F"))
                inside = (slice(N_GHOST, -N_GHOST),) * len(size)
                boxes.append((index[(slice(None), *inside)], values[inside]))
    if not boxes:
        raise CheckError(f"No restart file of fluid {species}")
    return boxes


def _five_moments(deck):
    """Five moments for both species of the pair plasma: their currents cancel."""
    return re.sub(r"(?m)^10( +nMoment)", r"5\1", deck)


def _restart_out(plots):
    return os.path.join(os.path.dirname(plots), "restartOUT")


def _save_restart(deck, n_step):
    save = f"#SAVERESTART\nT\t\tdoSave\n{n_step}\t\tdn\n-1\t\tdt\n\n"
    return deck.replace("#STOP", save + "#STOP")


# Sound speed, cell size, and small square and cube domains of PARAM.in.pair.
PAIR_SOUND, PAIR_DX = math.sqrt(5.0 / 3.0 * 5e-4), 0.5
SQUARE = {"nCellX": 16, "xMin": -4.0, "xMax": 4.0, "maxBlockSizeX": 8}
SQUARE.update({"nCellY": 16, "yMin": -4.0, "yMax": 4.0, "maxBlockSizeY": 8})
# In a 2D program the third direction has no effect.
CUBE = {**SQUARE, "nCellX": 8, "xMin": -2.0, "xMax": 2.0}
CUBE.update({"nCellY": 8, "yMin": -2.0, "yMax": 2.0})
CUBE.update({"nCellZ": 8, "zMin": -2.0, "zMax": 2.0, "maxBlockSizeZ": 8})


def _wave_amplitude(number, n_step, pert, changes, phase=None):
    """Pressure and velocity of a wave after some steps, relative to pert.

    number is the cells that the sound crosses per step, and phase the change of
    the phase from cell to cell for a wave that is not along x. Returns also the
    number of dimensions of the program.
    """

    def edit(deck):
        if phase:
            k = np.array(phase) / PAIR_DX
            size = np.linalg.norm(k)
            wave = "T\t\toblique\n"
            wave += "".join(f"{v:.17g}\t\tdir\n" for v in k / size)
            wave += f"{2.0 * math.pi / size:.17g}\t\twaveLength\n"
            deck = re.sub(r"(?m)^(\S+ +waveMode.*\n)", r"\1" + wave, deck)
        return _save_restart(_five_moments(deck), n_step)

    found = []

    def read(folder):
        for species in (0, 1):
            boxes = _fluid_boxes(_restart_out(folder), species)
            cells = np.concatenate([v.reshape(-1, 5) for _, v in boxes])
            rho, *u, p = cells.T
            wave = (0.6 * (p / p.mean() - 1.0)) ** 2 + sum(
                v * v for v in u
            ) / PAIR_SOUND**2
            found.append((math.sqrt(wave.mean()) / (0.6 * pert), len(boxes[0][0])))

    changes = {**changes, "pert": pert, "dt": number * PAIR_DX / PAIR_SOUND}
    changes["MaxIter"] = n_step
    _, rows = _rerun(changes, edit=edit, read=read)
    if rows[-1]["nStep"] != n_step:
        raise CheckError(f"The run with {changes} ended early")
    return max(found)


def _check_neutral_waves(text):
    """Waves without a current: the field equation does not show if they grow."""
    line = {"nCellY": 1, "maxBlockSizeY": 1, "waveMode": 8}
    pi = math.pi
    # The passes damp these waves, and the dissipation the steep ones. The short
    # wave grows above two cells per step. In the steep waves the diffusion would
    # grow without its limit: in one direction above one cell per step, and in more
    # directions already below, because their diffusion adds up.
    for name, number, n_step, *run in (
        ("short 1D", 1.95, 200, 0.005, line),
        ("steep 1D", 1.5, 40, 0.3, {**line, "waveMode": 7}),
        ("steep 2D", 0.9, 40, 0.3, SQUARE, (pi, pi / 2, 0.0)),
        ("fast 2D", 1.9, 40, 0.1, SQUARE, (pi, pi / 2, 0.0)),
        ("steep 3D", 0.75, 20, 0.11, CUBE, (pi, pi, pi)),
    ):
        # One tiny step shows the wave at the start.
        start, n_dim = _wave_amplitude(1e-6, 1, *run)
        if name.endswith("3D") and n_dim < 3:
            continue
        if not 0.5 < start < 1.5:
            return False, f"The {name} wave starts with the amplitude {start:.3f}"
        left = _wave_amplitude(number, n_step, *run)[0] / start
        text += f", {name} wave {left:.3f}"
        if not left < 0.5:
            return False, text

    for number, n_pass, limit in ((2.05, 6, 2), (1.05, 4, 1), (1.05, 10, 1)):
        changes = {**line, "dt": number * PAIR_DX / PAIR_SOUND, "nPass": n_pass}
        out, _ = _rerun(changes, must_stop=True, edit=_five_moments)
        if f"must not exceed {limit} with nPass" not in out:
            return False, f"The run with {changes} did not stop for its time step"
    return True, text + ", neutral waves limit the time step"


def _check_density_contrast(text):
    """The viscosity must not make the velocity of light cells grow next to dense
    ones. Density and pressure alternate from cell to cell by 9:1, and a small
    velocity uz too."""
    contrast, small = 0.8, 1e-6 * PAIR_SOUND
    saved = os.path.join(RUN_DIR, "rerun_restart")

    def sign(index):
        return 1.0 - 2.0 * (index.sum(axis=0) % 2)

    def alternate(index, values):
        values[..., [0, 4]] *= 1.0 + contrast * sign(index)[..., np.newaxis]
        values[..., 3] = small * sign(index)

    def save(folder):
        shutil.copytree(_restart_out(folder), saved)

    found = []

    def read(folder):
        for species in (0, 1):
            boxes = _fluid_boxes(_restart_out(folder), species)
            wave = [np.mean(v[..., 3] * sign(index)) for index, v in boxes]
            found.append(abs(np.mean(wave)) / small)

    def edit(deck):
        return _save_restart(_five_moments(deck), 1)

    changes = {**CUBE, "pert": 0.0, "dt": 0.55 * PAIR_DX / PAIR_SOUND}
    shutil.rmtree(saved, ignore_errors=True)
    try:
        _rerun({**changes, "MaxIter": 1}, edit=edit, read=save)
        for species in (0, 1):
            _fluid_boxes(saved, species, alternate)
        _rerun({**changes, "MaxIter": 2}, edit=edit, read=read, restart=saved)
    finally:
        shutil.rmtree(saved, ignore_errors=True)
    text += f", velocity in a density contrast {max(found):.3f}"
    # Without the wave in the restart files the velocity would be zero.
    return bool(min(found) > 0.1 and max(found) < 1.0), text


def _check_cold_axis(text):
    """Ten moments can have a pressure along x that is negative by roundoff. The square
    root of it must not stop a run with floating point traps, also where cells collide."""
    saved = os.path.join(RUN_DIR, "rerun_restart")

    def cool(index, values):
        values[..., 1] = 0.1 * PAIR_SOUND * (1.0 - 2.0 * (index[0] // 4 % 2))
        values[..., 4] = np.where(index[1] % 2, -1e-18, 0.0)

    def edit(deck):
        return _save_restart(deck, 1)

    changes = {**SQUARE, "pert": 0.0}
    traps = [f"amrex.fpe_trap_{kind}=1" for kind in ("invalid", "zero", "overflow")]
    shutil.rmtree(saved, ignore_errors=True)
    try:
        _rerun(
            {**changes, "MaxIter": 1},
            edit=edit,
            read=lambda folder: shutil.copytree(_restart_out(folder), saved),
        )
        _fluid_boxes(saved, 1, cool)
        _, rows = _rerun({**changes, "MaxIter": 5}, edit=edit, restart=saved, args=traps)
    finally:
        shutil.rmtree(saved, ignore_errors=True)
    change = _energy_change(rows)
    text += f", energy change {change:.0e} without a pressure along x"
    return bool(rows[-1]["nStep"] == 5 and change < 1e-10), text


def _check_charge_two(text):
    """Fluids can have any charge, but particles cannot take it over."""

    def edit(deck):
        deck = re.sub(r"(?m)^(-?)1\.0( +charge)", r"\g<1>2.0\2", deck)
        return deck + "\n#RUN\n\n#MOMENTFLUID\nF\t\tuseMomentFluid\n\n#STOP\n9\t\tMaxIter\n-1\t\tTimeMax\n"

    out, rows = _rerun({"MaxIter": 5}, must_stop=True, edit=edit)
    if "whose charge is not 1 or -1" not in out or rows[-1]["nStep"] != 5:
        return False, "Fluids with charge 2 changed to particles"
    return True, text + ", no particles with charge 2"


def _check_stream_reruns(pic_diags, text):
    """No dependence on the processors, and the runs without dissipation."""
    n_proc = 1 if _n_proc() > 1 else 2
    _, rows = _rerun({"maxBlockSizeX": 8}, n_proc)
    if len(rows) != len(pic_diags):
        return False, "The run with other boxes has another number of steps"
    error = max(
        abs(row[key] - diag[key]) / pic_diags[-1][key]
        for row, diag in zip(rows, pic_diags)
        for key in ("time", "Etot", "Epart0", "Epart1")
    )
    text += f", other boxes and processors {error:.0e}"
    if not error < 1e-6:
        return False, text

    # The order of the species must not matter. The neutral mass exchange couples
    # their densities.
    _, rows = _rerun({}, edit=_swap_species)
    if len(rows) != len(pic_diags):
        return False, "The run with swapped species has another number of steps"
    error = max(
        abs(row[key] - diag[other]) / pic_diags[-1][other]
        for row, diag in zip(rows, pic_diags)
        for key, other in (("Epart0", "Epart1"), ("Epart1", "Epart0"))
    )
    text += f", swapped species {error:.0e}"
    if not error < 1e-6:
        return False, text

    # Several adjacent cells need energy here, more than their neighbors have.
    out, rows = _rerun({"pert": 0.03})
    n_repair = _count(out, "energy repairs")
    text += f", {n_repair} repairs of wide gaps"
    if n_repair == 0 or len(rows) != len(pic_diags):
        return False, "No repair or an early end: " + text
    if not _energy_change(rows) < ENERGY_TOL["stream5"]:
        return False, "The repairs change the total energy: " + text

    # Nothing to retry without dissipation: repair the energy or stop. With 32
    # cells the energy of step 24 can be repaired.
    changes = {"useDissipation": "F", "dnReport": 1}
    out, rows = _rerun({**changes, "nCellX": 32, "MaxIter": 28})
    n_repair = _count(out, "energy repairs")
    text += f", {n_repair} repairs without dissipation"
    if n_repair == 0 or _count(out, "retries") > 0 or rows[-1]["nStep"] != 28:
        return False, "Unexpected repairs or retries: " + text
    change = _energy_change(rows)
    out, rows = _rerun(changes, must_stop=True)
    if "Set useDissipation to T" not in out or _count(out, "retries") > 0:
        return False, "The run without dissipation did not stop as expected"
    change = max(change, _energy_change(rows))
    return bool(change < ENERGY_TOL["stream5"]), text + " and a stop"


def _check_drift_reruns(pic_diags, text):
    """The comoving frame of the particles does not affect the fluid, and the
    warnings about the passes and about Gauss's law appear only when needed."""
    passes, gauss = "the passes did not converge", "div(E) and the net charge"
    if passes in _stdout() or gauss in _stdout():
        return False, "Unexpected warning"

    comoving = "#COMOVING\nT\t\tsolveFieldInCoMov\n5\t\tnSmoothBackGroundU\n\n#STOP"
    _, rows = _rerun({}, edit=lambda deck: deck.replace("#STOP", comoving))
    keys = ("time", "Etot", "Ee", "Eb", "Epart0", "Epart1")
    if [[r[k] for k in keys] for r in rows] != [[d[k] for k in keys] for d in pic_diags]:
        return False, "The comoving frame changes the result"

    out, _ = _rerun({"nPass": 1, "MaxIter": 10, "dnReport": 5})
    if passes not in out:
        return False, "No warning about a single pass"

    def add_charge(deck):
        """1% more mass and charge of the first species."""
        return re.sub(
            r"(#UNIFORMSTATE\n)(\S+)", lambda m: f"{m[1]}{1.01 * float(m[2])}", deck
        )

    out, _ = _rerun({"MaxIter": 2}, edit=add_charge)
    if gauss not in out:
        return False, "No warning about a charged initial state"
    return True, text + ", comoving frame without effect, both warnings"


def _check_convergence(pic_diags, omega, text):
    """Second order of the frequency in the cell size."""

    def error(rows):
        return _frequency(rows, "Ee", omega) / omega - 1.0

    errors = [error(_rerun({"nCellX": n})[1]) for n in (8, 16)] + [error(pic_diags)]
    orders = [math.log2(a / b) for a, b in zip(errors, errors[1:])]
    text += ", order in space " + ", ".join(f"{order:.2f}" for order in orders)
    return min(orders) > 1.8, text


def _check_stream(plots, text):
    """Retries and repairs happened, dt was limited, and Gauss's law holds."""
    out = _stdout()
    n_retry = _count(out, "retries")
    text += f", {n_retry} retries"
    if n_retry == 0 or "fluid transport" not in out:
        return False, "No retry or no step limited by the transport: " + text
    scale = max(np.abs(p["divec"]).max() for p in plots)
    error = max(np.abs(p["divec"] - 4.0 * math.pi * p["qc"]).max() for p in plots)
    error /= scale
    text += f", Gauss error {error:.0e}"
    return bool(error < 1e-10), text


def _check_cross(plots, text):
    """The short wave does not grow. Ex is the field of the drift.

    The wave beats, and the ratio is 0.83 for any number of processors. A growth of
    0.02% per step exceeds the limit.
    """
    waves = [p["ey"].std() / abs(plots[0]["ex"].mean()) for p in plots]
    half = len(waves) // 2
    growth = max(waves[half:]) / max(waves[:half])
    text += f", Ey fluctuation {max(waves):.1e}, ratio of the halves {growth:.2f}"
    if not growth < 0.95:
        return False, text

    # #UPWINDE must not change div(E) in a fluid. Otherwise the wave would grow by a few
    # percent per step. Gauss's law still holds and the field energy of the drift stays.
    upwind = "#UPWINDE\nT\t\tuseUpwindE\n0.0\t\tlimiterThetaE\n\n#STOP\n"
    _, rows = _rerun({}, edit=lambda deck: deck.replace("#STOP\n", upwind))
    change = max(abs(r["Ee"] / rows[0]["Ee"] - 1.0) for r in rows)
    text += f", field energy with #UPWINDE within {change:.0e}"
    return change < 1e-5, text


def _heating(rows):
    """Largest relative change of the electron energy."""
    return max(abs(r["Epart0"] / rows[0]["Epart0"] - 1.0) for r in rows)


def _gauss_error(rows):
    """Largest error of Gauss's law after the start, and the net charge of the first plot,
    relative to the electron charge."""
    volume = np.prod([n * dx for n, _, dx in _grid(_deck())[:2]])
    first, *plots = _read_plots()
    error = max(np.abs(p["divec"] / (4 * math.pi) - p["qc"]).max() for p in plots)
    unit = rows[0]["Mpart1"] / volume
    return error / unit, abs(first["qc"].mean()) / unit


def _check_mixed_upwind(rows, text):
    """Particles that drift across B in the same cells as a fluid do not heat up."""
    error, net = _gauss_error(rows)
    text += f", electron energy within {_heating(rows):.3f}, Gauss error {error:.0e}"
    if not (_heating(rows) < 0.05 and error < 0.01):
        return False, text
    # The first plot must count the particles and the fluids in the same way.
    if not net < 1e-5:
        return False, f"The first plot has a net charge of {net:.0e}"

    def ions(deck):
        """The ions as particles and the electrons as the fluid."""
        return re.sub(r"(?m)^(0 +nMoment\n)(5 +nMoment\n)", r"\2\1", deck)

    for name, edit in (
        ("ions as particles", ions),
        ("the curl type", lambda deck: deck.replace("scalar", "curl")),
    ):
        _, again = _rerun({}, edit=edit)
        text += f", {_heating(again):.3f} with {name}"
        if not _heating(again) < 0.05:
            return False, text
    return True, text


def _check_region_upwind(rows, text):
    """The particles in the region do not heat up, and the options are those of full PIC."""
    text += f", electron energy within {_heating(rows):.3f}"
    if not _heating(rows) < 0.05:
        return False, text

    def scalar(deck):
        return deck.replace("curl ", "scalar ")

    # All blocks with at least one cell in the box, which moves by 0.2 cells per step.
    dynamic = "#DYNAMICREGION\nT\t\tuse\n4\t\tnCellBlock\n5\t\tdnCheck\n"
    dynamic += (
        5 * "0\t\tno buffer, no hold time and no triggers\n"
        + "0\t\tux\n{}\t\tuy\n0\t\tuz\n\n"
    )

    def move(deck):
        return deck.replace("#STOP\n", dynamic.format(2) + "#STOP\n")

    for name, edit in (("the scalar type", scalar), ("a moving region", move)):
        _, again = _rerun({}, edit=edit)
        text += f", {_heating(again):.3f} with {name}"
        if not _heating(again) < 0.05:
            return False, text

    # If all cells are PIC, the run is full PIC with the limiter of the last step.
    def lagged(deck):
        return scalar(deck).replace(
            "#STOP\n", "#LAGGEDLIMITER\nT\t\tuseLagged\n\n#STOP\n"
        )

    def everywhere(deck):
        deck = re.sub(r"(?m)^(-?)8.0( +[xy]M)", r"\g<1>16.0\2", lagged(deck))
        return deck.replace("#STOP\n", dynamic.format(0) + "#STOP\n")

    def full(deck):
        for name in ("MOMENTFLUID", "REGION", "PICREGION"):
            deck = re.sub(rf"(?ms)^#{name}\n.*?\n\n", "", deck)
        return lagged(deck)

    short = {"MaxIter": 10, "EFieldTol": 1e-9}
    (_, a), (_, b) = (_rerun(short, edit=e) for e in (everywhere, full))
    keys = ("Ee", "Eb", "Epart0", "Epart1")
    change = max(abs(x[k] - y[k]) / y["Epart"] for x, y in zip(a, b) for k in keys)
    text += f", {change:.0e} from full PIC if all cells are PIC"
    return len(a) == len(b) == 11 and change < 1e-10, text


def _check_mirror(plots, text):
    """Distance to the mirror threshold, where the ratio is 1."""

    def ratio(p):
        b2 = p["bx"] ** 2 + p["by"] ** 2 + p["bz"] ** 2
        drive = 0.0
        for s in "01":
            # B is along x up to 1%.
            perp = 0.5 * (p["pyys" + s] + p["pzzs" + s])
            drive = drive + perp * (perp / p["pxxs" + s] - 1.0)
        return drive / (b2 / (8.0 * math.pi))

    first, last = ratio(plots[0]).max(), ratio(plots[-1]).max()
    text += f", mirror drive {first:.2f} -> {last:.4f}"
    return bool(first > 2.0 and abs(last - 1.0) < 0.01), text


def _check_firehose(plots, text):
    """Distance to the firehose threshold, where the ratio is 1."""

    def ratio(p):
        b2 = p["bx"] ** 2 + p["by"] ** 2 + p["bz"] ** 2
        # B is along x up to 1%.
        drive = sum(p["pxxs" + s] - 0.5 * (p["pyys" + s] + p["pzzs" + s]) for s in "01")
        return drive / (b2 / (4.0 * math.pi))

    first, last = ratio(plots[0]).max(), ratio(plots[-1]).max()
    text += f", firehose drive {first:.2f} -> {last:.4f}"
    return bool(first > 2.0 and abs(last - 1.0) < 0.01), text


def _check_mixed_limiter(text):
    """The ions set the rate of the limiter also if they are particles. The distance
    of the electrons to the threshold then falls by exp(-Omega_i dt) per step."""
    n_step, b_field = 10, 1.0e-9 / 1.0439e-8
    changes = {"MaxIter": n_step, "dn": n_step, "frac": 0.0}
    changes["varName"] = "pXXS0 pYYS0 pZZS0"
    excess = []

    def edit(deck):
        deck = re.sub(r"(?m)^6( +nMoment\n)", r"6\g<1>0\1", deck)
        return re.sub(r"(?m)^1( +nParticle per cell in [XY])", r"10\1", deck)

    def read(folder):
        # One record per node: dx, position, variables.
        kind = [("n", "<i4"), ("v", "<f8", 7), ("m", "<i4")]
        for step in (0, n_step):
            files = glob.glob(os.path.join(folder, f"z=0*_n{step:08d}_pe*.idl"))
            nodes = np.concatenate([np.fromfile(f, dtype=kind)["v"] for f in files])
            xx, yy, zz = nodes[:, 4:].mean(axis=0)
            excess.append(4.0 * math.pi * (xx - 0.5 * (yy + zz)) / b_field**2 - 1.0)

    _rerun(changes, edit=edit, read=read)
    rate = -math.log(max(excess[1] / excess[0], 1e-300)) / (n_step * b_field)
    # 0.994 with 100 particles per cell and 0.959 with 25.
    text += f", limiter rate {rate:.3f} Omega_i with particle ions"
    return bool(excess[0] > 1.0 and abs(rate - 1.0) < 0.05), text


def _check_changes(out, n_change):
    """Exact totals and charge when species change between particles and fluid."""
    number = r"([-+0-9.e]+)"
    pattern = f"change of mass {number}, momentum {number}, energy {number}"
    changes = re.findall(pattern, out)
    errors = re.findall(f"density after the change: {number}", out)
    if len(changes) != n_change or not errors:
        raise CheckError(f"{len(changes)} species changed instead of {n_change}")
    change = max(abs(float(x)) for row in changes for x in row)
    error = max(float(x) for x in errors)
    # The negated comparison also catches NaN.
    if not (change < 1e-11 and error < 1e-9):
        raise CheckError(f"A change of species is not exact: {change:.0e}, {error:.0e}")
    return max(change, error)


def _check_adaptive_change(text):
    """Hot electrons become a fluid after a time step that only suits particles. The fluid
    must limit the next one, and the ions must move back to its half step. Later they
    must take the steps that they were pushed for. Without #DIVE only the change itself
    sets the net charge."""
    u = 0.05

    def edit(deck):
        first, second = deck.split("#RUN")[:2]
        first = first.replace("605.73 ", "6057.3 ").replace("1.0439e-8 ", "1.0439e-11 ")
        first = re.sub(r"(?m)^0.0( +ux )", rf"{u * 100}\1", first)
        first = re.sub(r"(?m)^10( +dnReport)", r"1\1\nF\t\tdoCompact", first)
        first = re.sub(r"qc divEc( +varName)", r"qc divEc rhoS1\1", first)
        first = re.sub(
            r"#TIMESTEPPING\n.*\n.*\n",
            "#TIMESTEPPING\nF\t\tuseFixedDt\n2.0\t\tcfl\nlegacy\t\tdtMode\n",
            first,
        )
        first = re.sub(r"(?m)^50( +(?:MaxIter|dn\n))", r"3\1", first)
        first = first.replace("#STOP\n", "#DIVE\nF\t\tdoCorrectDivE\n\n#STOP\n")
        second = re.sub(r"(10 +nMoment\n)10( +nMoment)", r"\g<1>0\2", second)
        return first + "#RUN" + re.sub(r"(?m)^100( +MaxIter)", r"15\1", second)

    k = 2.0 * math.pi / 16.0
    charge, position = [], []

    def read(folder):
        # One record per node: dx, position, qc, divEc and the ion density.
        kind = [("n", "<i4"), ("v", "<f8", 7), ("m", "<i4")]
        for step in (3, 6):
            files = glob.glob(os.path.join(folder, f"z=0*_n{step:08d}_pe*.idl"))
            nodes = np.concatenate([np.fromfile(f, dtype=kind)["v"] for f in files])
            charge.append(abs(nodes[:, 4].mean()))
            wave = nodes[:, 6] * np.exp(-1j * k * nodes[:, 1])
            position.append(wave.sum())

    out, rows = _rerun({}, edit=edit, read=read)
    steps = np.diff([r["time"] for r in rows])
    charge = charge[1] * 16.0**2 / rows[0]["Mpart1"]
    # The step and the next one that every report shows.
    number = r"([-+0-9.e]+)"
    pushed = np.array(re.findall(rf"dt = {number} dtNext = {number}", out), dtype=float)
    late = np.abs(pushed[4:, 0] / pushed[3:-1, 1] - 1.0).max()
    # The ions are ahead of the time of the plot by half of the coming step.
    moved = -np.angle(position[1] / position[0]) / (k * u)
    back = 0.5 * (pushed[2, 1] - steps[6])
    error = abs(moved - steps[3:6].sum() + back) / back
    text += (
        f", adaptive steps {steps[2]:.2f} before and {steps[3]:.2f} after a change, "
        f"net charge {charge:.0e}, error of the shift {error:.2f}, "
        f"later steps differ by {late:.0e}"
    )
    is_good = len(steps) == 15 and steps[3] < 0.3 * steps[2] and charge < 1e-5
    return bool(is_good and error < 0.2 and late < 2e-4), text


def _check_convert10(plots, text):
    """Position and pressure tensor of the species when they change."""
    # The particles start at time 0 with the positions of the first half step, so
    # the plasma is half a step behind. Only the fluid shows this, because its
    # density is at the time of the plot.
    u, dt, k = 0.5, 0.25, 2.0 * math.pi / 16.0
    half = 0.5 * k * u * dt

    def wave(p, s, time):
        # The last nodes repeat the first ones.
        inside = p["x"] < 8.0 - 1e-6
        wave = np.exp(-1j * k * (p["x"] - u * time))
        return (p[f"rhos{s}"] * wave)[inside].sum()

    def shape(p, s):
        """Parallel pressure and norm of the tensor. Gyration changes neither."""
        xx, yy, zz, xy, xz, yz = (
            p[f"p{c}s{s}"].mean() for c in ("xx", "yy", "zz", "xy", "xz", "yz")
        )
        trace = xx + yy + zz
        norm = xx**2 + yy**2 + zz**2 + 2.0 * (xy**2 + xz**2 + yz**2)
        return np.array([1.5 * (xx + yy + 2.0 * xy) / trace, 3.0 * norm / trace**2])

    shift = tensor = 0.0
    for i, p in enumerate(plots):
        is_fluid = i in (2, 4)
        for s in (0, 1):
            phase = np.angle(wave(p, s, 10 * i * dt) / wave(plots[0], s, 0.0))
            shift = max(shift, abs(phase - (half if is_fluid else 0.0)) / half)
            change = np.abs(shape(p, s) / shape(plots[0], s) - 1.0)
            # Six moments keep only the parallel pressure.
            tensor = max(tensor, change[0] if s == 1 else change.max())
    text += f", position error {shift:.2f} half steps, change of pressure {tensor:.3f}"
    return bool(shift < 0.5 and tensor < 0.03), text


def _check_particles(case, rows, text):
    """Runs with particles: energy, Gauss's law and changes of species."""
    # Relative to the thermal energy, because the magnetic energy is much larger.
    thermal = rows[0]["Epart0"] + rows[0]["Epart1"]
    change = max(abs(r["Etot"] - rows[0]["Etot"]) for r in rows) / thermal
    text += f", {change:.1e} of the thermal energy"
    if not change < 1e-9:
        return False, text
    counts = {r["cycle"]: (r["nPart0"], r["nPart1"]) for r in rows}
    for step, expected in PARTICLES[case].items():
        # No particles of a fluid. FLEKS splits particles in a cell that has lost
        # more than 20% of them, so their number can grow a little.
        found = counts.get(step, (-1, -1))
        if any(not n <= m <= 1.01 * n for m, n in zip(found, expected)):
            return False, f"{found} particles at step {step}"
    # The correction of the particle positions reduces the error of Gauss's law
    # every step, but not to zero. Without the charge of the fluid it would be
    # one.
    charge = rows[0]["Mpart1"] / 16.0**2
    error = max(
        np.abs(p["divec"] / (4.0 * math.pi) - p["qc"]).max() for p in _read_plots()[1:]
    )
    text += f", Gauss error {error / charge:.0e}"
    if not error < 0.01 * charge:
        return False, text
    if case == "convert":
        exact = _check_changes(_stdout(), 7)

        def edit(deck):
            """A fluid without a time step between two changes, and fewer particles
            after it. Without resampling the code checks the number of particles."""
            deck = re.sub(r"(?m)^100( +MaxIter)", r"50\1", deck)
            sessions = deck.split("#RUN\n")
            sessions[2] = "\n#PARTICLES\n8\tnX\n8\tnY\n1\tnZ\n" + sessions[2]
            deck = "#RUN\n".join(sessions)
            return deck.replace("#STOP\n", "#RESAMPLING\nF\t\tdoReSampling\n\n#STOP\n", 1)

        out, rows = _rerun({}, edit=edit)
        text += f", changes exact to {max(exact, _check_changes(out, 7)):.0e}"
        found = {r["nStep"]: (r["nPart0"], r["nPart1"]) for r in rows}[150]
        if found != (8 * 8 * 32**2,) * 2:
            return False, f"{found} particles after a change of #PARTICLES"
        return _check_adaptive_change(text)
    text += f", changes exact to {_check_changes(_stdout(), 6):.0e}"
    return _check_convert10(_read_plots(), text)


def _in_region(deck, *point):
    """True for the points inside the boxes of the deck."""
    inside = False
    for box in re.findall(r"^#REGION\n\S+.*\nbox.*\n((?:\S+ .*\n){6})", deck, re.M):
        edge = [float(line.split()[0]) for line in box.splitlines()]
        inside |= np.logical_and.reduce(
            [(edge[2 * d] < v) & (v < edge[2 * d + 1]) for d, v in enumerate(point)]
        )
    return inside


def _grid(deck):
    """Number of cells, low corner and cell size in every direction."""
    grid = []
    for d in "XYZ":
        n = int(re.search(rf"^(\d+)\s+nCell{d}", deck, re.M)[1])
        low, high = (
            float(re.search(rf"^(\S+)\s+{d.lower()}{end}", deck, re.M)[1])
            for end in ("Min", "Max")
        )
        grid.append((n, low, (high - low) / n))
    return grid


def _pic_cells(deck, step=0):
    """True for the cells with particles after a step. Indices x, y, z."""
    grid = _grid(deck)
    move = re.search(r"^#DYNAMICREGION\nT.*\n" + r"(\S+).*\n" * 10, deck, re.M)
    time, speed = 0.0, [0.0] * 3
    if move:
        # The region changes at the start of a step, when a multiple of dn steps is done.
        n_block, dn = int(move[1]), int(move[2])
        dt = float(re.search(r"^(\S+)\s+dt\n", deck, re.M)[1])
        time = max(step - 1, 0) // dn * dn * dt
        # From km/s to the unit of 100 km/s.
        speed = [float(v) / 100.0 for v in move.groups()[7:]]
    axes = []
    for (n, low, dx), v in zip(grid, speed):
        x = low + (dx * (np.arange(n) + 0.5) - v * time) % (n * dx)
        axes.append(x if n > 1 else np.zeros(1))
    cells = _in_region(deck, *np.meshgrid(*axes, indexing="ij"))
    if move:
        # Whole blocks with at least one cell in the boxes.
        for axis, (n, _, _) in enumerate(grid):
            if n > 1:
                parts = np.split(cells, n // n_block, axis)
                parts = [p.any(axis, keepdims=True) for p in parts]
                cells = np.concatenate(parts, axis).repeat(n_block, axis)
    return cells


def _check_region(rows, text, limit=1e-9):
    """PIC region: conservation, Gauss's law and the state of the plasma. The total
    energy may change by limit times the energy of the plasma."""
    with open(os.path.join(RUN_DIR, "PARAM.in")) as f:
        deck = f.read()
    first, last = rows[0], rows[-1]
    change = max(abs(r["Etot"] - first["Etot"]) for r in rows) / first["Epart"]
    text += f", {change:.1e} of the plasma energy"
    if not change < limit:
        return False, text

    # Particles fill the region at the start and stay there. New ones have the
    # weight of the old ones.
    grid = _grid(deck)
    flat = grid[2][0] == 1
    n_start, n_end = (
        100 * int(_pic_cells(deck, int(r["cycle"])).sum()) for r in (first, last)
    )
    counts = [(r["nPart0"], r["nPart1"]) for r in (first, last)]
    if counts[0] != (n_start, n_start) or any(
        not 0.98 < n / n_end < 1.1 for n in counts[1]
    ):
        return False, f"{counts} particles, not {n_start} and {n_end} per species"

    # The cells around the nodes of a plot, which has the plane z = 0.
    plots = _read_plots()
    index = [
        np.rint((plots[0][name] - low) / dx).astype(int)
        for name, (_, low, dx) in zip("xy", grid)
    ]

    def around(step, shifts):
        """PIC cells next to the nodes. Shift 0 is the cell above the node."""
        cells = _pic_cells(deck, step)[:, :, grid[2][0] // 2]
        return [
            cells[(index[0] + i) % grid[0][0], (index[1] + j) % grid[1][0]]
            for i in shifts
            for j in shifts
        ]

    # Gauss's law. A particle has its charge in up to one cell around it. The
    # fluid conserves the charge beyond to roundoff.
    volume = np.prod([n * dx for n, _, dx in grid[: 2 if flat else 3]])
    charge = first["Mpart1"] / volume
    dn = _deck_values("dn")[0]
    in_pic = in_fluid = 0.0
    for i, p in enumerate(plots[1:], 1):
        near = np.any(around(i * dn, (-1, 0, 1)), axis=0)
        error = np.abs(p["divec"] / (4.0 * math.pi) - p["qc"]) / charge
        in_pic = max(in_pic, error[near].max())
        in_fluid = max(in_fluid, error[~near].max())
    text += f", Gauss error {in_pic:.0e} (PIC) {in_fluid:.0e} (fluid)"
    if not (in_pic < 0.01 and in_fluid < 1e-9):
        return False, text

    # The uniform plasma keeps its state on both sides.
    inside = np.all(around(int(last["cycle"]), (-1, 0)), axis=0)
    for name in ("rhos0", "rhos1", "uxs0", "uxs1", "ps0", "ps1"):
        start = plots[0][name].mean()
        ratio = [plots[-1][name][s].mean() / start for s in (inside, ~inside)]
        text += f", {name} {ratio[0]:.3f} {ratio[1]:.3f}"
        limit = 0.1 if name[0] == "p" else 0.05
        if not max(abs(r - 1.0) for r in ratio) < limit:
            return False, text

    # The result does not depend on the number of processes. The load balancing
    # needs two processes, and moves more of the small blocks.
    balance = "#LOADBALANCE\nparticle    strategy\n1           dn\n-1.0        dt\n\n"
    small = {f"maxBlockSize{d}": 8 if flat else 4 for d in "XY"}
    n_proc = 1 if _n_proc() > 1 else 2
    for name, changes, n, extra in (
        (f"{n_proc} processes", {}, n_proc, ""),
        ("load balancing", small, 2, balance),
    ):
        _, again = _rerun(
            changes, n, edit=lambda deck: deck.replace("#STOP\n", extra + "#STOP\n")
        )
        change = max(
            abs(a[k] - b[k]) / first["Epart"]
            for a, b in zip(rows, again)
            for k in ("Ee", "Epart0", "Epart1")
        )
        text += f", {change:.0e} with {name}"
        if not (len(rows) == len(again) and change < 1e-10):
            return False, text
    return True, text


def _region_rows(text):
    """One row per report: the cells that entered and left the region, and the largest
    relative change of the electron density and error of the charge of a part."""
    found = re.findall(
        r"(\d+) cells entered and (\d+) left, largest change of the electron "
        r"density (\S+), charge error (\S+)",
        text,
    )
    if not found:
        raise CheckError("No report of a dynamic region")
    return np.array(found, float)


def _region_reports(text):
    """The sums of the first two columns of _region_rows() and the maxima of the others."""
    entered, left, density, charge = _region_rows(text).T
    return entered.sum(), left.sum(), density.max(), charge.max()


def _trigger_reports(text):
    """Rows of the number of blocks that fire each of the three triggers, and how
    often this happened in a fluid block."""
    found = re.findall(
        r"PIC triggers: (\d+) blocks with a drift, (\d+) with an anisotropy, (\d+) with "
        r"hot electrons, (\d+) times in a fluid block",
        text,
    )
    if not found:
        raise CheckError("No report of the triggers")
    return np.array(found, float)


def _check_region_trigger(rows, text):
    """The triggers find the current sheets, and the region follows them."""
    out = _stdout()
    entered, left, _, charge = _region_reports(out)
    errors = _region_rows(out)[:, 3]
    share = np.array(re.findall(r"PIC region: (\S+)% of the cells", out), float)
    fired = _trigger_reports(out)
    text += (
        f", {entered:.0f} cells entered and {left:.0f} left, PIC share "
        f"{share.min():.0f} to {share.max():.0f}%"
    )
    # Two or three of the 16 rows of blocks fire per sheet. One row on both sides and the
    # rows that the sheet has just left are also in the region.
    if not (entered > 1500 and left > 1000 and 40 < share.min() <= share.max() < 85):
        return False, text
    if not (fired[:, 0].min() > 50 and fired[:, 3].max() == 0):
        return False, text + ", but a trigger fired outside the region or not at all"
    # The random positions of the first particles give a sheet a small net charge. The
    # conversions keep it and must not add to it.
    first = errors[errors > 0.0][0]
    text += f", charge error of a part {first:.1e} at first and up to {charge:.1e}"
    if not charge < min(1e-4, 1.1 * first):
        return False, text
    n_part = [share[-1] * 4096, rows[-1]["nPart0"], rows[-1]["nPart1"]]
    if not max(n_part) < 1.2 * min(n_part):
        return False, f"{n_part[1:]} particles in {share[-1]}% of the cells"

    # The replay of the plots selects about the same cells.
    root = os.path.dirname(os.path.abspath(__file__))
    tool = os.path.join(root, "..", "..", "..", "tools", "replay_pic_region.py")
    plots = glob.glob(os.path.join(RUN_DIR, "PC", "plots", "z=0*.out"))
    run = subprocess.run(
        [sys.executable, tool, *plots, "--nHold", "20"], capture_output=True, text=True
    )
    found = re.search(r"Mean share of the region: (\S+)%", run.stdout)
    if not found:
        raise CheckError(f"The replay failed: {run.stderr[-300:]}")
    text += f" (replay {found[1]}%)"
    if not abs(float(found[1]) - share.mean()) < 12.0:
        return False, text

    # The first cells of the region start with the particles of the initial condition. A
    # fixed region with the same cells is the same run until the triggers are checked again,
    # which is after 5 steps.
    def fixed(deck):
        shapes = "".join(
            f"#REGION\n{name}\t\tname\nbox\t\tshape\n-9\t\tx1\n9\t\tx2\n"
            f"{y1}\t\ty1\n{y2}\t\ty2\n-9\t\tz1\n9\t\tz2\n\n"
            for name, y1, y2 in (("low", -1.354, -0.4513), ("high", 0.4513, 1.354))
        )
        return shapes + re.sub(r"(?m)^none(\s+regionStr)", r"+low +high\1", deck)

    _, start = _rerun({"MaxIter": 5, "useDynamicRegion": "F"}, edit=fixed)
    keys = ("Ee", "Eb", "Epart0", "Epart1", "nPart0", "nPart1")
    change = max(abs(a[k] / b[k] - 1.0) for a, b in zip(start, rows) for k in keys)
    text += f", {change:.0e} from a fixed region at the start"
    if not (len(start) == 6 and change < 1e-10):
        return False, text

    # The first report has the way of the electrons, also with an adaptive time step, which
    # is not known when the first cells are chosen.
    def adaptive(deck):
        step = "#TIMESTEPPING\nF\t\tuseFixedDt\n0.2\t\tcfl\n"
        return re.sub(r"#TIMESTEPPING\n.*\n.*\n", step, deck)

    first, _ = _rerun({"MaxIter": 1}, edit=adaptive)
    way = float(re.search(r"electrons move (\S+) cells between two checks", first)[1])
    text += f", electrons move {way:.1f} cells before the first check"
    if not 0.1 < way < 10.0:
        return False, text

    # The first check uses the initial condition, which the first plot also shows. The
    # third row of blocks at a sheet has a drift of 0.28, so the replay only finds the same
    # blocks if it calculates curl(B) at the same places.
    n_first = _trigger_reports(first)[0, 0]
    n_replay = re.search(r"(?m)^ +0 +0 .* (\d+) +\d+ +\d+ +\S+%$", run.stdout)
    if not (n_replay and int(n_replay[1]) == n_first == 64):
        return False, f"{n_first:.0f} blocks fire at first, not as in\n{run.stdout}"

    # A restart between two checks still knows how fast the electrons are.
    saved = os.path.join(RUN_DIR, "saved")
    shutil.rmtree(saved, ignore_errors=True)
    try:
        out, _ = _rerun(
            {"MaxIter": 7, "dnReport": 1},
            edit=lambda deck: _save_restart(deck, 7),
            read=lambda folder: shutil.copytree(_restart_out(folder), saved),
        )
        again, _ = _rerun({"MaxIter": 8, "dnReport": 1}, restart=saved)
    finally:
        shutil.rmtree(saved, ignore_errors=True)
    before, after = (re.findall(r"electrons move (\S+) cells", o) for o in (out, again))
    text += f", {before[-1]} cells before and {after[0]} after a restart"
    if not (len(before) == 7 and before[-1] == after[0] != "0"):
        return False, text
    # The reports between two checks show the blocks of the last one.
    if not _trigger_reports(out)[:, 0].min() > 50:
        return False, "A report between two checks has no triggers"

    # Another number of processes gives the same energies.
    n_proc = 1 if _n_proc() > 1 else 2
    _, other = _rerun({"MaxIter": 30}, n_proc=n_proc)
    change = max(
        abs(a[k] - b[k]) / b["Epart"]
        for a, b in zip(other, rows)
        for k in ("Ee", "Eb", "Epart0", "Epart1")
    )
    text += f", {change:.0e} from the run with {n_proc} processes"
    if not (len(other) == 31 and change < 1e-10):
        return False, text

    # All electrons are hotter than 8000 K.
    _, hot = _rerun({"MaxIter": 10, "maxDrift": 0, "maxTe": 8000})
    if hot[-1]["nPart0"] != 409600:
        return False, "Hot electrons do not start PIC"

    for changes, message in (
        ({"nCellBlock": 32}, "grid box must be a multiple of nCellBlock"),
        ({"nHold": -1}, "must not be negative"),
        ({"maxDrift": -0.3}, "must not be negative"),
        ({"useDynamicRegion": "F"}, "must contain some but not all cells"),
        ({"uyFlow": "0.1  uzFlow"}, "flow must be perpendicular to the current"),
    ):
        out, _ = _rerun(changes, must_stop=True)
        if message not in " ".join(out.split()):
            return False, f"Bad input did not stop with '{message}'"
    return True, text + ", bad input stops"


def _check_region_schedule(text):
    """The region changes when 5 and 10 steps are done, which is in the steps 6 and 11. A
    block leaves it when it was not needed for 10 steps. A restart from the files that were
    written right before the first change gives the same run."""
    saved = os.path.join(RUN_DIR, "saved")
    changes = dict(dnReport=1, uxRegion=100, uyRegion=0, nHold=10, MaxIter=12)
    out, rows = _rerun(changes)
    shutil.rmtree(saved, ignore_errors=True)
    try:
        _rerun(
            {**changes, "MaxIter": 5},
            edit=lambda deck: _save_restart(deck, 5),
            read=lambda folder: shutil.copytree(_restart_out(folder), saved),
        )
        again, last = _rerun(changes, restart=saved)
        _, empty = _rerun(
            {**changes, "MaxIter": 20},
            restart=saved,
            edit=lambda deck: deck.replace("+low +high", "none"),
        )
    finally:
        shutil.rmtree(saved, ignore_errors=True)
    found = [
        [(first + np.flatnonzero(c)).tolist() for c in _region_rows(o)[:, :2].T]
        for o, first in ((out, 1), (again, 6))
    ]
    text += f", cells enter in the steps {found[0][0]} and leave in {found[0][1]}"
    if found != 2 * [[[6, 11], [11]]]:
        return False, text + f", after a restart in {found[1]}"
    change = max(
        abs(a[k] - b[k]) / b["Epart"]
        for a, b in zip(last, rows[5:])
        for k in ("Ee", "Eb", "Epart0", "Epart1")
    )
    text += f", {change:.0e} after a restart"
    if not (len(rows) == 13 and len(last) == 8 and change < 1e-10):
        return False, text
    # Without the shapes, all particles return to the fluid after 10 steps.
    if not (empty[0]["nParticles"] > 0 and empty[-1]["nParticles"] == 0):
        return False, f"{empty[-1]['nParticles']} particles in a region that vanishes"
    return bool(_energy_change(empty) < 1e-10), text


def _check_region_move(text):
    """Conversion of cells, the limits of the region, and input that must stop."""
    entered, left, density, charge = _region_reports(_stdout())
    text += (
        f", {entered:.0f} cells entered and {left:.0f} left, electrons changed by up to "
        f"{density:.2f}, charge error of a part {charge:.0e}"
    )
    if not (entered > 500 and left > 500 and density < 0.3 and charge < 1e-12):
        return False, text

    def boxes(edges):
        """A deck with two equal boxes."""
        lines = "".join(f"{e}\t\t{n}\n" for e, n in zip(edges, "abcdef"))
        return lambda deck: re.sub(
            r"(?m)^(#REGION\n.*\nbox.*\n)(?:\S+ .*\n){6}", rf"\g<1>{lines}", deck
        )

    # No cell has particles, and all have.
    short = {"MaxIter": 10}
    _, rows = _rerun(short, edit=boxes((50, 51, 50, 51, -9, 9)))
    if rows[-1]["nParticles"] != 0:
        return False, "Particles outside an empty region"
    _, region = _rerun(short, edit=boxes((-9, 9, -9, 9, -9, 9)))

    # A quiet plasma fires no trigger in the fluid or in the PIC blocks.
    quiet = dict(uxRegion=0, uyRegion=0, nBuffer=1, nHold=10)
    limits = dict(maxDrift=0.3, maxAnisotropy=0.3, maxTe=900)
    out, _ = _rerun({**quiet, **limits})
    fired = np.sum(_trigger_reports(out)[:, :3])
    if any(_region_reports(out)[:2]) or fired:
        return False, f"{fired:.0f} triggers fired in a quiet plasma"

    # The anisotropy is 0.471 for p_perp = 4 p_par. It starts PIC everywhere. The special
    # direction is x and B is along z. A fluid of five moments has no anisotropy and one of
    # six has only the part around B, 0.236, so there it only fires in the PIC blocks.
    def anisotropic(deck):
        wave = "#TESTCASE\nConvectionWave\n0.0\t\tfrac\n4.0\t\tanisoTPerpOverTPar\n\n"
        return deck.replace("#STOP\n", wave + "#STOP\n")

    # A narrow region crosses the boxes of two processes. Without #LOADBALANCE, the code
    # must move the boxes right after the changes of the region. The particles are spread
    # unevenly in 9% of the steps, in 29% if it reacts one change later, and in 51% if it
    # does nothing.
    def narrow(deck):
        deck = boxes((-9, 9, -4, 0, -9, 9))(deck).replace("+low +high", "+low")
        return deck.replace("dnReport\n", "dnReport\n1\t\tdnReportLB\n")

    small = dict(maxBlockSizeX=4, maxBlockSizeY=4, uxRegion=0, uyRegion=60)
    out, _ = _rerun({**small, "MaxIter": 80}, 2, edit=narrow)
    rows = [r.split("|") for r in re.findall(r"\|Parts  # of all levs\|(.*)", out)]
    uneven = np.mean([float(r[0]) < 0.7 * float(r[2]) for r in rows])
    text += f", particles spread unevenly in {100 * uneven:.0f}% of the steps"
    if not (len(rows) >= 80 and uneven < 0.18):
        return False, text

    n_all = 102400
    for limit, n_moment, is_all in (
        (0.46, 10, True),
        (0.48, 10, False),
        (0.35, 6, False),
        (0.3, 5, False),
    ):
        out, rows = _rerun(
            {**quiet, "maxAnisotropy": limit, "MaxIter": 11},
            edit=lambda d: anisotropic(
                re.sub(r"(?m)^10( +nMoment)", rf"{n_moment}\1", d)
            ),
        )
        fired = _trigger_reports(out)
        n_part = rows[-1]["nPart0"]
        if (n_part == n_all) != is_all or fired[:, 3].any() or (
            n_moment < 10 and not fired[-1, 1]
        ):
            return False, f"maxAnisotropy = {limit} gives {n_part:.0f} electrons"

    # Some cells with a mean of six particles have only one, whose pressure is roundoff. No
    # pressure tensor has an anisotropy above sqrt(2), so this trigger must never fire.
    sparse = {"nParticle per cell in X": 2, "nParticle per cell in Y": 3, "MaxIter": 40}
    sparse.update(quiet, nCellBlock=1, dnCheck=1, dnReport=1, maxAnisotropy=1.5)
    for n_moment in (6, 10):
        out, _ = _rerun(
            sparse,
            edit=lambda d: boxes((-9, 9, -9, 9, -9, 9))(
                re.sub(r"(?m)^10( +nMoment)", rf"{n_moment}\1", d)
            ),
        )
        fired = _trigger_reports(out)[:, 1]
        if len(fired) != 40 or fired.any():
            return False, f"{fired.sum():.0f} cells with an impossible anisotropy"

    # Next to a fluid, a cell that has lost all its particles must not disturb the field.
    # This happens after 23 steps. A few steps later a cell at the edge has too few of them,
    # which stops the code.
    _, rows = _rerun({**sparse, "nCellBlock": 4, "MaxIter": 28})
    field = max(r["Ee"] for r in rows) / rows[0]["Ee"]
    text += f", field energy up to {field:.2f} of the first value with empty cells"
    if not (len(rows) == 29 and field < 1.5 and _energy_change(rows) < 1e-10):
        return False, text

    def full(deck):
        for name in ("MOMENTFLUID", "PICREGION", "DYNAMICREGION"):
            deck = re.sub(rf"(?ms)^#{name}\n.*?\n\n", "", deck)
        return deck

    _, rows = _rerun(short, edit=full)
    change = max(
        abs(a[k] - b[k]) / b["Epart"]
        for a, b in zip(region, rows)
        for k in ("Ee", "Eb", "Epart0", "Epart1")
    )
    text += f", {change:.0e} from full PIC if all cells are PIC"
    if not (len(rows) == len(region) == 11 and change < 1e-10):
        return False, text

    for changes, edit, message in (
        ({"nCellBlock": 5}, None, "must be a multiple of nCellBlock"),
        ({"nParticle per cell in X": 5, "nParticle per cell in Y": 5}, None, "even number"),
        ({}, lambda d: re.sub(r"#PICREGION\n.*\n", "", d), "needs #PICREGION"),
        ({}, lambda d: d.replace("+low +high", "+low +hihg"), "'+hihg' is not"),
        ({}, lambda d: d.replace("+low +high", "+low -hihg"), "'-hihg' is not"),
        ({}, lambda d: d.replace("+low +high", "+low high"), "'high' is not"),
    ):
        out, _ = _rerun(changes, must_stop=True, edit=edit)
        if message not in out:
            return False, f"Bad input did not stop with '{message}'"
    return True, text + ", bad input stops"


def _check_region_move_3d(text):
    """The region moves by 0.3 cells per step in all directions."""
    move = "#DYNAMICREGION\nT\t\tuse\n3\t\tnCellBlock\n5\t\tdnCheck\n"
    move += 5 * "0\t\tno buffer, no hold time and no triggers\n" + 3 * "30.0\t\tu\n"
    out, rows = _rerun({}, edit=lambda deck: deck.replace("#STOP\n", move + "\n#STOP\n"))
    entered, left, _, charge = _region_reports(out)
    change = max(
        max(abs(r["Etot"] - rows[0]["Etot"]) / rows[0]["Epart"] for r in rows),
        max(abs(rows[-1][f"Mpart{s}"] / rows[0][f"Mpart{s}"] - 1.0) for s in (0, 1)),
        charge,
    )
    text += f", {entered:.0f} cells entered a moving region, errors up to {change:.0e}"
    if not (entered > 500 and left > 500 and change < 1e-9):
        return False, text

    # The same with the comoving frame and the upwind diffusion, which take some energy.
    options = "#COMOVING\nT\t\tuse\n5\t\tnSmooth\n\n#UPWINDE\nT\t\tuse\n1.0\t\ttheta\n\n"
    options += "#UPWINDB\nT\t\tuse\n1.0\t\ttheta\n0.0\t\tspeed\ncurl\t\ttype\n\n"
    out, rows = _rerun(
        {}, edit=lambda deck: deck.replace("#STOP\n", options + move + "\n#STOP\n")
    )
    loss = 1.0 - rows[-1]["Etot"] / rows[0]["Etot"]
    change = max(
        max(abs(rows[-1][f"Mpart{s}"] / rows[0][f"Mpart{s}"] - 1.0) for s in (0, 1)),
        _region_reports(out)[3],
    )
    text += f", {loss:.0e} of the energy lost with upwind diffusion"
    if not (0.0 < loss < 1e-3 and change < 1e-9):
        return False, text

    # The way of the electrons between two checks does not count a direction with one cell,
    # however thin it is. The temperature trigger fires in all blocks.
    hot = "#DYNAMICREGION\nT\t\tuse\n3\t\tnCellBlock\n5\t\tdnCheck\n1\t\tnBuffer\n9\t\tnHold\n"
    hot += "0\t\tmaxDrift\n0\t\tmaxAnisotropy\n1\t\tmaxTe\n" + 3 * "0\t\tu\n"

    def flat(half):
        return lambda deck: re.sub(
            r"(?m)^(-?)3\.0( +zM)", rf"\g<1>{half}\2", deck
        ).replace("#STOP\n", hot + "\n#STOP\n")

    ways = []
    for half in (0.25, 0.01):
        out, _ = _rerun({"nCellZ": 1, "maxBlockSizeZ": 1, "MaxIter": 1}, edit=flat(half))
        ways += re.findall(r"electrons move (\S+) cells between two checks", out)
    text += f", electrons move {ways[0]} cells between two checks"
    return len(ways) == 2 and ways[0] == ways[1] != "0", text


def _check_region_split(text):
    """Two processes share the cells and the particles of a region in the lower half of
    the domain. A split of the cells alone gives all particles to one of them."""

    def edit(deck):
        # Without the upper box, and with a report of the load in every step.
        deck = deck.replace("+low +high", "+low")
        return deck.replace("dnReport\n", "dnReport\n1\t\tdnReportLB\n")

    changes = {"maxBlockSizeX": 8, "maxBlockSizeY": 8, "MaxIter": 1}
    out, _ = _rerun(changes, 2, edit=edit)
    even = []
    for name in ("Cells", "Parts"):
        # Minimum, average and maximum.
        row = re.search(rf"\|{name}  # of all levs\|(.*)", out)[1].split("|")
        even.append(float(row[0]) / float(row[2]))
    text += f", least/most cells {even[0]:.2f} and particles {even[1]:.2f} of a process"
    return min(even) > 0.7, text


def _check_region_six(text):
    """Six moments with p_perp = 4 p_par and B along x keep this ratio in the output
    next to the region. It fell where the cells of the region had no velocity."""

    def edit(deck):
        deck = re.sub(r"(?m)^(5|10)( +nMoment)", r"6\2", deck)
        deck = re.sub(r"(?m)^\S+( +limiterRate)", r"0.0\1", deck)
        deck = re.sub(r"(?ms)^#SAVEPLOT\n.*?(?=^#)", "", deck)
        wave = "#TESTCASE\nConvectionWave\n0.0\t\tfrac\n4.0\t\tanisoTPerpOverTPar\n\n"
        plot = "#SAVEPLOT\n1\t\tnPlot\nz=0 var real8 pic\t\tplotString\n1\t\tdn\n-1\t\tdt\n1\t\tdx\n"
        return deck.replace(
            "#STOP\n", wave + plot + "pXXS1 pYYS1 pZZS1\t\tvarName\n\n#STOP\n"
        )

    error = []

    def read(folder):
        # One record per node: dx, position, variables.
        kind = [("n", "<i4"), ("v", "<f8", 7), ("m", "<i4")]
        files = glob.glob(os.path.join(folder, "z=0*_n00000000_pe*.idl"))
        nodes = np.concatenate([np.fromfile(f, dtype=kind)["v"] for f in files])
        with open(os.path.join(RUN_DIR, "PARAM.in")) as f:
            deck = f.read()
        # The nodes on the edges get a part of their pressure from the particles.
        near = [
            _in_region(deck, nodes[:, 1] + i, nodes[:, 2] + j, 0.0 * nodes[:, 1])
            for i in (-0.1, 0.1)
            for j in (-0.1, 0.1)
        ]
        out = nodes[~np.any(near, axis=0)]
        error.append(np.abs((out[:, 5] + out[:, 6]) / (8.0 * out[:, 4]) - 1.0).max())

    _rerun({"MaxIter": 1}, edit=edit, read=read)
    text += f", six-moment pressure at the edge {error[0]:.0e}"
    return bool(error[0] < 1e-6), text


def _check_region_edge(plots, text):
    """The noise of the particles must not empty the cells at the edges."""
    with open(os.path.join(RUN_DIR, "PARAM.in")) as f:
        deck = f.read()
    edges = [float(v) for v in re.findall(r"^(\S+)\s+yM(?:in|ax)", deck, re.M)][2:]
    y = plots[0]["y"]
    dx = np.min(np.diff(np.unique(y)))
    distance = np.min([np.abs(y - e) for e in edges], axis=0)
    at_edge, near = distance < 0.5 * dx, np.abs(distance - 3 * dx) < 0.5 * dx
    late = plots[-5:]
    for name in ("rhos0", "rhos1"):
        ratio = np.mean([p[name][at_edge].mean() / p[name][near].mean() for p in late])
        text += f", {name} at the edges {ratio:.3f}"
        # 0.927 +- 0.006 for the electrons in six runs. Without the thermal speed
        # in the diffusion of mass it is 0.839 +- 0.008.
        if not abs(ratio - 1.0) < 0.11:
            return False, text
    return True, text


PLOT_CHECKS = {
    "region_edge": _check_region_edge,
    "stream5": _check_stream,
    "cross5": _check_cross,
    "mirror6": _check_mirror,
    "firehose6": _check_firehose,
}


def _fit_frequency(times, values, guess):
    """Frequency near guess that explains most of the variance of values."""

    def residual(omega):
        # Least squares of a + b cos + c sin with 3x3 normal equations.
        rows = [(1.0, math.cos(omega * t), math.sin(omega * t)) for t in times]
        mat = [[sum(r[i] * r[j] for r in rows) for j in range(3)] for i in range(3)]
        vec = [sum(r[i] * v for r, v in zip(rows, values)) for i in range(3)]
        rhs = vec[:]
        for i in range(3):
            for j in range(i + 1, 3):
                f = mat[j][i] / mat[i][i]
                mat[j] = [x - f * y for x, y in zip(mat[j], mat[i])]
                rhs[j] -= f * rhs[i]
        sol = [0.0] * 3
        for i in reversed(range(3)):
            sol[i] = (rhs[i] - sum(mat[i][j] * sol[j] for j in range(i + 1, 3))) / mat[
                i
            ][i]
        return -sum(s * v for s, v in zip(sol, vec))

    trials = [guess * (0.8 + 0.002 * i) for i in range(201)]
    best = min(trials, key=residual)
    return min((best + guess * 2e-5 * i for i in range(-100, 101)), key=residual)


def _frequency(rows, key, omega):
    """Half the frequency of the energy key, which is close to omega."""
    return 0.5 * _fit_frequency(
        [r["time"] for r in rows], [r[key] for r in rows], 2 * omega
    )


def _check_frequency(pic_diags, key, omega, text):
    """Compare half the frequency of the energy key with omega."""
    return _check_error(_frequency(pic_diags, key, omega) / omega - 1.0, text)


def _check_error(error, text):
    text += f", frequency error {100 * error:+.1f}%"
    if not abs(error) < 0.02:
        return False, text
    return True, text


def validate_log(pic_diags=None, test_name=None):
    """Conservation of energy and mass, and the checks of each deck."""
    try:
        return _validate(pic_diags, test_name)
    except CheckError as error:
        return False, str(error)


def _validate(pic_diags, test_name):
    if not pic_diags or len(pic_diags) < 3:
        return False, "No PIC log"
    case = (test_name or "").lower().split("moment_fluid_")[-1]
    if case == "moment_fluid":  # PARAM.in has no suffix.
        case = "full"
    if case not in ENERGY_TOL and case not in PARTICLES and case not in REGIONS:
        return False, f"validate.py has no checks for the case {case}"
    first, last = pic_diags[0], pic_diags[-1]

    _check_finite(pic_diags, "The log")

    change = _energy_change(pic_diags)
    if not change < ENERGY_TOL.get(case, 1e-10):
        return False, f"Total energy changes by {change:.1e}"
    for key in ("Mpart0", "Mpart1"):
        if key in first and not abs(last[key] / first[key] - 1.0) < 1e-12:
            return False, f"{key} is not conserved"
    text = f"energy change {change:.1e}"
    if case in PARTICLES:
        return _check_particles(case, pic_diags, text)
    if case == "mixed_upwind":
        return _check_mixed_upwind(pic_diags, text)
    if case == "region_trigger":
        return _check_region_trigger(pic_diags, text)
    if case in REGIONS:
        limit = 1e-3 if case == "region_upwind" else 1e-9
        is_good, text = _check_region(pic_diags, text, limit)
        if is_good and case == "region":
            is_good, text = _check_region_six(text)
            if is_good:
                is_good, text = _check_region_split(text)
        elif is_good and case == "region_upwind":
            is_good, text = _check_region_upwind(pic_diags, text)
        elif is_good and case == "region_move":
            is_good, text = _check_region_schedule(text)
            if is_good:
                is_good, text = _check_region_move(text)
        elif is_good and case == "region3d":
            is_good, text = _check_region_move_3d(text)
        return is_good, text
    if case != "region_edge" and last.get("nParticles", 0) != 0:
        return False, "Particles were created"

    if case in ("full", "stiff5"):
        # No numerical heating of the electrons.
        heat = max(abs(d["Epart0"] / first["Epart0"] - 1.0) for d in pic_diags)
        if not heat < 1e-9:
            return False, f"Electron energy changes by {heat:.1e}"
    elif case in ("wave5", "wave6", "aniso10", "drift5"):
        # The energy of the ambipolar field varies with twice the frequency.
        g = 5.0 / 3.0 if case.endswith("5") else 3.0
        temperature, k = 5e-4, 2.0 * math.pi / 16.0
        omega = k * math.sqrt(g * 2.0 * temperature / 1.04)
        is_good, text = _check_frequency(pic_diags, "Ee", omega, text)
        if is_good and case == "wave5":
            is_good, text = _check_convergence(pic_diags, omega, text)
        elif is_good and case == "aniso10":
            # The code takes 80% of the largest step, dx = dy = 0.5. The parallel
            # pressure of the electrons sets the fastest wave.
            limit = 0.8 / math.sqrt(2 / 0.5**2 * 3.0 * temperature / 0.04)
            step = pic_diags[1]["time"] - pic_diags[0]["time"]
            text += f", dt {step / limit:.3f} of the expected value"
            is_good = 0.95 < step / limit < 1.001
        elif is_good and case == "drift5":
            # The start also excites a plasma oscillation. The mean over a wave
            # period is constant, the maximum is not.
            period = math.pi / omega
            means = []
            for start in (0.0, 3.0 * period):
                window = [d["Ee"] for d in pic_diags if 0 <= d["time"] - start < period]
                means.append(sum(window) / len(window))
            text += f", mean field energy ratio {means[1] / means[0]:.3f}"
            is_good = abs(means[1] / means[0] - 1.0) < 0.03
            if is_good:
                is_good, text = _check_drift_reruns(pic_diags, text)
        if not is_good:
            return False, text
    elif case == "alfven6":
        # The field starts as the sum of the left- and right-hand waves. Its
        # energy varies with the sum of their frequencies.
        speed, d_i, k = 0.05, 0.1, 2.0 * math.pi / 16.0
        stiffening = 0.232
        omega = k * speed * math.sqrt(1.0 + stiffening + (k * d_i / 2.0) ** 2)
        is_good, text = _check_frequency(pic_diags, "Eb", omega, text)
        if is_good:
            is_good, text = _check_failed_solver(text)
        if not is_good:
            return False, text
    elif case == "pair":
        # The start is isothermal, so the field varies as 1 - cos(omega t).
        k = 2.0 * math.pi / 16.0
        omega = k * math.sqrt((5.0 / 3.0 + 3.0) * 5e-4 / 2.0)
        fit = _fit_frequency(
            [d["time"] for d in pic_diags],
            [math.sqrt(d["Ee"]) for d in pic_diags],
            omega,
        )
        is_good, text = _check_error(fit / omega - 1.0, text)
        for check in (
            _check_neutral_waves,
            _check_density_contrast,
            _check_cold_axis,
            _check_charge_two,
        ):
            if is_good:
                is_good, text = check(text)
        if not is_good:
            return False, text
    elif case in PLOT_CHECKS:
        is_good, text = PLOT_CHECKS[case](_read_plots(), text)
        if is_good and case == "stream5":
            is_good, text = _check_stream_reruns(pic_diags, text)
        elif is_good and case == "firehose6":
            is_good, text = _check_mixed_limiter(text)
        if not is_good:
            return False, text
    elif case.startswith("sheet"):
        # The tearing sheets turn magnetic into plasma energy.
        ratio = last["Eb"] / first["Eb"]
        text += f", magnetic energy ratio {ratio:.3f}"
        if not 0.8 < ratio < 1.0:
            return False, text
        if case == "sheet10":
            is_good, text = _check_large_step(text)
            if not is_good:
                return False, text
    return True, "Passed (" + text + ")"
