"""Integration tests guaranteeing that the last diagnostic log row is the final state."""
import glob
import os
import re
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
from tests.scripts import build as build_mod  # noqa: E402

FLEKS_EXE = os.path.join(REPO_ROOT, "bin", "FLEKS.exe")
IS_3D_BUILD = build_mod.configured_amrex_dim() == 3


def _find_deck(family, suffix=""):
    fname = "PARAM.in" + (f".{suffix}" if suffix else "")
    for cand in (
        os.path.join(REPO_ROOT, "tests", family, fname),
        *glob.glob(os.path.join(REPO_ROOT, "tests", "*", family, fname)),
    ):
        if os.path.isfile(cand):
            return cand
    raise FileNotFoundError(f"Deck not found: {family}/{fname}")


def _read_deck(family, suffix=""):
    with open(_find_deck(family, suffix), "r") as f:
        return f.read()


def _patch_deck(text, max_iter=None, time_max=None, dn_pic=None, dn_pt=None,
                strip_plots=True):
    """Patch #STOP and #SAVELOG (and optionally strip #SAVEPLOT/#SAVERESTART)."""
    lines = text.splitlines()
    blocks = []
    cur_cmd = None
    cur_lines = []
    for ln in lines:
        s = ln.strip()
        if s.startswith("#") and not s.startswith("##"):
            if cur_cmd is not None or cur_lines:
                blocks.append((cur_cmd, cur_lines))
            cur_cmd = s.split()[0].upper()
            cur_lines = [ln]
        else:
            cur_lines.append(ln)
    if cur_cmd is not None or cur_lines:
        blocks.append((cur_cmd, cur_lines))

    out = []
    for cmd, bl in blocks:
        if strip_plots and cmd in ("#SAVEPLOT", "#SAVEIDL", "#SAVERESTART"):
            continue
        if cmd == "#STOP" and (max_iter is not None or time_max is not None):
            continue
        if cmd == "#SAVELOG" and (dn_pic is not None or dn_pt is not None):
            continue
        out.append("\n".join(bl))

    if dn_pic is not None or dn_pt is not None:
        dp = dn_pic if dn_pic is not None else 10
        dt = dn_pt if dn_pt is not None else 10
        out.append(f"#SAVELOG\n{dp}                       dnSavePic\n{dt}                       dnSavePT")

    if max_iter is not None or time_max is not None:
        mi = max_iter if max_iter is not None else -1
        tm = time_max if time_max is not None else -1.0
        out.append(f"#STOP\n{mi}                       MaxIter\n{tm}                    TimeMax")

    return "\n\n".join(out) + "\n"


def _run_fleks(param_text, nprocs=2):
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, "PARAM.in"), "w") as f:
            f.write(param_text)
        cmd = (
            ["mpirun", "-n", str(nprocs), FLEKS_EXE]
            if nprocs > 1
            else [FLEKS_EXE]
        )
        res = subprocess.run(
            cmd, cwd=tmp, capture_output=True, text=True, timeout=120
        )
        if res.returncode != 0:
            raise AssertionError(
                f"FLEKS.exe failed (rc={res.returncode}):\n"
                f"{res.stdout[-1500:]}\n{res.stderr[-1500:]}"
            )
        plots = os.path.join(tmp, "PC", "plots")
        pic_logs = sorted(glob.glob(os.path.join(plots, "log_pic_n*.log")))
        pt_logs = sorted(glob.glob(os.path.join(plots, "log_pt_n*.log")))

        def _parse_rows(paths):
            if not paths:
                return []
            with open(paths[-1], "r") as lf:
                raw_lines = [ln.strip() for ln in lf if ln.strip()]
            if len(raw_lines) < 2:
                return []
            rows = []
            for ln in raw_lines[1:]:
                toks = ln.split()
                rows.append((float(toks[0]), int(toks[1])))
            return rows

        return res.stdout, _parse_rows(pic_logs), _parse_rows(pt_logs)


def _parse_final_state(stdout):
    m = re.search(
        r"FLEKS_FINAL_STATE\s+cycle=(\d+)\s+time_si=([0-9eE+\-.]+)", stdout
    )
    if not m:
        return None
    return int(m.group(1)), float(m.group(2))


@unittest.skipUnless(os.path.isfile(FLEKS_EXE), "bin/FLEKS.exe not built")
class TestFinalOutput(unittest.TestCase):
    def test_pic_off_cadence_cycle_7(self):
        base = _read_deck("singlecell")
        param = _patch_deck(base, max_iter=7, time_max=-1.0, dn_pic=5, dn_pt=5)
        stdout, pic_rows, _ = _run_fleks(param, nprocs=2)
        cycles = [c for _, c in pic_rows]
        self.assertEqual(cycles[-1], 7, f"Expected final cycle 7, got {cycles}")
        self.assertEqual(cycles.count(7), 1, f"Duplicate cycle 7 in {cycles}")
        fs = _parse_final_state(stdout)
        self.assertIsNotNone(fs, "Missing FLEKS_FINAL_STATE line")
        self.assertEqual(fs[0], 7)
        self.assertAlmostEqual(pic_rows[-1][0], fs[1], places=12)

    def test_pic_on_cadence_cycle_10_no_duplicate(self):
        base = _read_deck("singlecell")
        param = _patch_deck(base, max_iter=10, time_max=-1.0, dn_pic=5, dn_pt=5)
        stdout, pic_rows, _ = _run_fleks(param, nprocs=2)
        cycles = [c for _, c in pic_rows]
        self.assertEqual(cycles[-1], 10)
        self.assertEqual(cycles.count(10), 1, f"Duplicate cycle 10 in {cycles}")
        fs = _parse_final_state(stdout)
        self.assertIsNotNone(fs)
        self.assertEqual(fs[0], 10)

    @unittest.skipUnless(IS_3D_BUILD, "particle_tracker requires 3D AMReX build")
    def test_pt_only_off_cadence_cycle_7(self):
        base = _read_deck("particle_tracker", "vay")
        param = _patch_deck(base, max_iter=7, time_max=-1.0, dn_pic=5, dn_pt=5)
        stdout, pic_rows, pt_rows = _run_fleks(param, nprocs=2)
        self.assertEqual(pic_rows, [], "PT-only run should not write PIC log rows")
        cycles = [c for _, c in pt_rows]
        self.assertEqual(cycles[-1], 7, f"Expected PT final cycle 7, got {cycles}")
        self.assertEqual(cycles.count(7), 1, f"Duplicate PT cycle 7 in {cycles}")
        fs = _parse_final_state(stdout)
        self.assertIsNotNone(fs)
        self.assertEqual(fs[0], 7)

    def test_combined_pic_and_pt_off_cadence(self):
        base = _read_deck("beam", "hybrid")
        param = _patch_deck(base, max_iter=7, time_max=-1.0, dn_pic=5, dn_pt=5)
        stdout, pic_rows, pt_rows = _run_fleks(param, nprocs=2)
        pic_cycles = [c for _, c in pic_rows]
        pt_cycles = [c for _, c in pt_rows]
        self.assertEqual(pic_cycles[-1], 7)
        self.assertEqual(pic_cycles.count(7), 1)
        self.assertEqual(pt_cycles[-1], 7)
        self.assertEqual(pt_cycles.count(7), 1)
        fs = _parse_final_state(stdout)
        self.assertIsNotNone(fs)
        self.assertEqual(fs[0], 7)

    def test_zero_step_run_no_duplicate(self):
        base = _read_deck("singlecell")
        param = _patch_deck(base, max_iter=0, time_max=-1.0, dn_pic=5, dn_pt=5)
        stdout, pic_rows, _ = _run_fleks(param, nprocs=1)
        cycles = [c for _, c in pic_rows]
        self.assertEqual(cycles, [0])
        fs = _parse_final_state(stdout)
        self.assertIsNotNone(fs)
        self.assertEqual(fs[0], 0)

    def test_time_based_stop_and_multi_session(self):
        base = _read_deck("singlecell")
        # Time-based stop that lands off-cadence (dt=0.1 -> TimeMax=0.73 -> cycle 8)
        param_t = _patch_deck(base, max_iter=-1, time_max=0.73, dn_pic=5, dn_pt=5)
        stdout, pic_rows, _ = _run_fleks(param_t, nprocs=1)
        fs = _parse_final_state(stdout)
        self.assertIsNotNone(fs)
        self.assertEqual(pic_rows[-1][1], fs[0])
        self.assertEqual([c for _, c in pic_rows].count(fs[0]), 1)
        self.assertAlmostEqual(pic_rows[-1][0], fs[1], places=12)

        # Multi-session (#RUN): session 1 to cycle 3, session 2 to cycle 7
        s1 = _patch_deck(base, max_iter=3, time_max=-1.0, dn_pic=5, dn_pt=5)
        multi = s1 + "\n#RUN\n\n#STOP\n7 MaxIter\n-1.0 TimeMax\n"
        stdout2, pic_rows2, _ = _run_fleks(multi, nprocs=1)
        fs2 = _parse_final_state(stdout2)
        self.assertIsNotNone(fs2)
        self.assertEqual(fs2[0], 7)
        cycles2 = [c for _, c in pic_rows2]
        self.assertEqual(cycles2[-1], 7)
        self.assertEqual(cycles2.count(7), 1)

    def test_disabled_log_stays_disabled(self):
        base = _read_deck("singlecell")
        param = _patch_deck(base, max_iter=7, time_max=-1.0, dn_pic=-1, dn_pt=-1)
        stdout, pic_rows, _ = _run_fleks(param, nprocs=1)
        self.assertEqual(pic_rows, [], f"Disabled log should stay empty, got {pic_rows}")
        fs = _parse_final_state(stdout)
        self.assertIsNotNone(fs)
        self.assertEqual(fs[0], 7)


if __name__ == "__main__":
    unittest.main()
