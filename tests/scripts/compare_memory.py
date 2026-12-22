#!/usr/bin/env python3
"""Memory regression, step 2 of 2: compare two memory profiles.

Run ``tests/scripts/capture_memory.py`` (step 1 of 2) first; it produces the JSON this
script takes as input::

    python3 tests/scripts/capture_memory.py --out mine.json    # where you are now
    python3 tests/scripts/capture_memory.py --out base.json --ref master   # reference
    python3 tests/scripts/compare_memory.py base.json mine.json

It prints a markdown report and exits non-zero if memory regressed.  In CI
``.github/workflows/memory_test.yml`` runs both for you on the same runner.

Two families are compared, both from the same profile document:

* **Arena allocations**, per ``BL_PROFILE`` region: the allocation count, the
  peak bytes held and anything left allocated at finalize.  These are exact
  integers for a fixed problem, rank count and RNG seed, so any increase is a
  real regression (``capture_memory.py --verify`` checks that they are
  bit-identical across runs).
* **RSS** from the FLEKS load-balance report: covers the whole process,
  including the ``std::vector`` / ``operator new`` traffic the arena tables
  cannot attribute, but it moves by a few tenths of a MB between runs of the
  same binary. Increases above ``--rss-tol`` (default 2.0 MB) are treated as
  warnings unless accompanied by arena allocation growth or exceeding a wider
  failure margin (``--rss-fail-tol``, default 10.0 MB).

Usage::

    python3 tests/scripts/compare_memory.py master.json pr.json
    python3 tests/scripts/compare_memory.py master.json pr.json --out diff.md
    python3 tests/scripts/compare_memory.py master.json pr.json --rss-tol 2 --rss-fail-tol 10
"""
import argparse
import json
import sys

FAIL = "FAIL"
WARN = "WARN"
INFO = "INFO"

REPORT_TITLE = "🔬 Memory regression report"


def _fmt_bytes(value):
    if value is None:
        return "-"
    scaled = abs(float(value))
    sign = "-" if value < 0 else ""
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if scaled < 1024 or unit == "TiB":
            return f"{sign}{scaled:,.4g} {unit}"
        scaled /= 1024.0
    return f"{sign}{scaled:,.4g} TiB"


def _cell(row, value):
    """Render one numeric cell according to the metric's kind."""
    if value is None:
        return "-"
    if row["kind"] == "bytes":
        return _fmt_bytes(value)
    if row["kind"] == "mb":
        return f"{value:,.1f} MB"
    if row["kind"] == "ratio":
        return f"{value:,.4g}"
    if row["kind"] == "number":
        return f"{value:,.0f}"
    return f"{value:,}"


def _change_percent(row):
    """Return the relative change for a numeric comparison, if meaningful."""
    base, delta = row["base"], row["delta"]
    if base in (None, 0) or delta is None:
        return "-"
    return f"{100.0 * delta / abs(base):+,.2f}%"


class Findings:
    """Ordered collection of comparison results."""

    def __init__(self):
        self.items = []

    def add(self, severity, test, region, metric, base, cand, note="",
            arena="", kind="count"):
        delta = None
        if base is not None and cand is not None:
            delta = cand - base
        self.items.append({
            "severity": severity, "test": test, "arena": arena,
            "region": region, "metric": metric, "base": base, "cand": cand,
            "delta": delta, "note": note, "kind": kind,
        })

    def by_severity(self, severity):
        return [i for i in self.items if i["severity"] == severity]

    def failures(self):
        return self.by_severity(FAIL)

    def warnings(self):
        return self.by_severity(WARN)


def _ncalls(document, region):
    """Call count of a region; the only thing read from the timing table."""
    return (document.get("timing") or {}).get(region, {}).get("ncalls")


def _compare_arena(base, cand, key, findings, ratio_tol=0.01):
    """Compare the per-region arena tables.  Strict: the values are exact."""
    bm = base.get("memory") or {}
    cm = cand.get("memory") or {}
    for arena in sorted(set(bm) | set(cm)):
        rb_a, rc_a = bm.get(arena, {}), cm.get(arena, {})
        for region in sorted(set(rb_a) | set(rc_a)):
            rb, rc = rb_a.get(region), rc_a.get(region)
            if rb is None:
                findings.add(INFO, key, region, "nalloc", None, None,
                             "region added", arena=arena)
                continue
            if rc is None:
                findings.add(INFO, key, region, "nalloc", None, None,
                             "region removed", arena=arena)
                continue

            nb, nc = _ncalls(base, region), _ncalls(cand, region)
            vb, vc = rb.get("nalloc"), rc.get("nalloc")
            if vb is None or vc is None:
                continue
            if nb and nc and nb != nc:
                # More calls legitimately means more allocations; normalise so
                # that "the refactor allocated something extra per call" is what
                # gets flagged.  The raw counts are reported as well: dividing
                # by an unrelated call count can otherwise hide a real change in
                # the number of allocations (a step-count change in an
                # adaptive-dt run moves the denominator, not the allocations).
                findings.add(INFO, key, region, "ncalls", nb, nc,
                             "call count changed; allocations per call",
                             arena=arena, kind="number")
                findings.add(INFO, key, region, "nalloc", vb, vc,
                             "raw allocation count (normalized to nalloc/call "
                             "above because the call count changed)",
                             arena=arena)
                vb, vc = vb / nb, vc / nc
                metric = "nalloc/call"
                kind = "ratio"
            else:
                metric = "nalloc"
                kind = "count"

            if kind == "ratio":
                if vc > vb * (1.0 + ratio_tol) and (vc - vb) > ratio_tol:
                    findings.add(FAIL, key, region, metric, vb, vc,
                                 f"more allocations per call (exceeds ratio tol {ratio_tol:.1%})",
                                 arena=arena, kind=kind)
                elif vc < vb * (1.0 - ratio_tol) and (vb - vc) > ratio_tol:
                    findings.add(INFO, key, region, metric, vb, vc,
                                 f"fewer allocations per call (tol: {ratio_tol:.1%})",
                                 arena=arena, kind=kind)
            else:
                if vc > vb:
                    findings.add(FAIL, key, region, metric, vb, vc,
                                 "more allocations (exact count, tol: 0)",
                                 arena=arena, kind=kind)
                elif vc < vb:
                    findings.add(INFO, key, region, metric, vb, vc,
                                 "fewer allocations", arena=arena, kind=kind)

            vb, vc = rb.get("maxmem_max"), rc.get("maxmem_max")
            if vb is not None and vc is not None:
                if vc > vb:
                    findings.add(FAIL, key, region, "maxmem_max", vb, vc,
                                 "peak bytes grew (exact bytes, tol: 0)",
                                 arena=arena, kind="bytes")
                elif vc < vb:
                    findings.add(INFO, key, region, "maxmem_max", vb, vc,
                                 "peak bytes shrank", arena=arena, kind="bytes")

            # A missing column means "nothing was left allocated", so default
            # to 0: otherwise a leak newly introduced by the PR would be
            # skipped precisely because the baseline has no column for it.
            vb, vc = rb.get("curmem_max", 0), rc.get("curmem_max", 0)
            if vc > vb:
                findings.add(FAIL, key, region, "curmem_max", vb, vc,
                             "memory not freed at finalize (leak, tol: 0)",
                             arena=arena, kind="bytes")


def _compare_rss(base, cand, key, cfg, findings):
    """Compare the RSS reports recorded in the test records.

    RSS is gated with an absolute tolerance in MB (``--rss-tol``) rather than an
    equality check: it is not bit-identical between runs (page granularity and
    allocator behaviour).  Measure the spread with ``capture_memory.py --verify``
    and keep the tolerance comfortably above it.

    Increases above ``--rss-tol`` are treated as WARN unless:
    - Accompanied by arena allocation growth in the same test (treated as FAIL), or
    - The RSS growth exceeds ``--rss-fail-tol`` (treated as FAIL).
    Only the per-rank maximum is gated for failures/warnings; min/avg are reported as context.
    """
    bl_b = base.get("load_balance") or {}
    bl_c = cand.get("load_balance") or {}
    if not bl_b and not bl_c:
        return

    if bl_b.get("n_tables") != bl_c.get("n_tables"):
        findings.add(INFO, key, "reports", "n_tables", bl_b.get("n_tables"),
                     bl_c.get("n_tables"), "number of RSS reports changed",
                     arena="RSS")

    rss_tol = getattr(cfg, "rss_tol", 2.0) if cfg else 2.0
    rss_fail_tol = getattr(cfg, "rss_fail_tol", 10.0) if cfg else 10.0

    # Check if this test had any arena allocation regressions (nalloc, peak bytes, leaks)
    has_arena_growth = any(
        item["test"] == key and item["severity"] == FAIL and item["arena"] != "RSS"
        for item in findings.items
    )

    for name in ("first", "last"):
        tb, tc = bl_b.get(name), bl_c.get(name)
        if not isinstance(tb, dict) or not isinstance(tc, dict):
            continue

        rss_b, rss_c = tb.get("Memory(MB)") or {}, tc.get("Memory(MB)") or {}
        for column in ("min", "avg", "max"):
            vb, vc = rss_b.get(column), rss_c.get(column)
            if vb is None or vc is None:
                continue

            delta = vc - vb
            if delta > rss_tol:
                if column == "max":
                    if has_arena_growth:
                        severity = FAIL
                        note = (f"RSS grew by {delta:+.1f} MB (>{rss_tol:,.1f} MB tol; "
                                f"confirmed by arena growth)")
                    elif delta > rss_fail_tol:
                        severity = FAIL
                        note = (f"RSS grew by {delta:+.1f} MB (exceeds fail threshold "
                                f">{rss_fail_tol:,.1f} MB)")
                    else:
                        severity = WARN
                        note = (f"RSS grew by {delta:+.1f} MB (>{rss_tol:,.1f} MB tol; "
                                f"unconfirmed by arena memory)")
                else:
                    severity = INFO
                    note = f"RSS grew by {delta:+.1f} MB (>{rss_tol:,.1f} MB tol)"

                findings.add(severity, key, f"Memory(MB) [{name}]",
                             f"rss_{column}", vb, vc, note, arena="RSS",
                             kind="mb")
            elif delta < -rss_tol:
                note = f"RSS shrank by {abs(delta):.1f} MB (>{rss_tol:,.1f} MB tol)"
                findings.add(INFO, key, f"Memory(MB) [{name}]", f"rss_{column}",
                             vb, vc, note, arena="RSS", kind="mb")

        # Problem size, as context: a grid/particle change explains an RSS move
        # and means the two runs are not measuring the same thing.
        for label in ("Cells # of all levs", "Parts # of all levs"):
            vb = (tb.get(label) or {}).get("max")
            vc = (tc.get(label) or {}).get("max")
            if vb is not None and vc is not None and vb != vc:
                findings.add(INFO, key, label, "problem size", vb, vc,
                             "problem size changed", arena="RSS", kind="number")


def compare(baseline, candidate, cfg):
    """Compare two profile documents and return a Findings collection."""
    findings = Findings()
    bmeta, cmeta = baseline.get("meta", {}), candidate.get("meta", {})
    btests, ctests = baseline.get("tests", {}), candidate.get("tests", {})

    if bmeta.get("amrex_dim") != cmeta.get("amrex_dim"):
        findings.add(FAIL, "-", "-", "amrex_dim", bmeta.get("amrex_dim"),
                     cmeta.get("amrex_dim"), "profiles are not comparable")

    for key in sorted(set(btests) | set(ctests)):
        rb, rc = btests.get(key), ctests.get(key)
        if rb is None:
            findings.add(INFO, key, "-", "test", None, None, "test added")
            continue
        if rc is None:
            findings.add(INFO, key, "-", "test", None, None, "test not run")
            continue
        if "error" in rb or "error" in rc:
            findings.add(INFO, key, "-", "test", None, None,
                         "one side produced no profile")
            continue
        if rb.get("nprocs") != rc.get("nprocs"):
            findings.add(INFO, key, "-", "nprocs", rb.get("nprocs"),
                         rc.get("nprocs"), "rank counts differ")
            continue

        if rb.get("param_sha256") != rc.get("param_sha256"):
            # Expected whenever a PR edits a deck: the reference capture runs
            # the base tree's decks (see memory_test.yml).  Recorded so a memory
            # delta can be attributed to the deck rather than to the code.
            findings.add(INFO, key, "deck", "sha256", None, None,
                         f"the two sides ran different decks "
                         f"(base {rb.get('param_sha256')} vs "
                         f"PR {rc.get('param_sha256')}); this comparison "
                         f"includes the deck change",
                         arena="deck")

        ratio_tol = getattr(cfg, "ratio_tol", 0.01) if cfg else 0.01
        _compare_arena(rb["profile"], rc["profile"], key, findings, ratio_tol)
        _compare_rss(rb, rc, key, cfg, findings)

    return findings


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------
def _table(rows, show_arena=False):
    header = ["| Test", "Region", "Metric", "Baseline", "Candidate",
              "Change", "Change %", "Note |"]
    if show_arena:
        header.insert(1, "Arena")
    separator = ("| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |"
                 if show_arena
                 else "| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |")
    lines = [" | ".join(header), separator]

    for row in rows:
        cells = [f"| `{row['test']}`"]
        if show_arena:
            cells.append(f"`{row['arena']}`" if row["arena"] else "")
        cells.append(f"`{row['region']}`")
        cells.append(f"`{row['metric']}`")

        if row["base"] is None and row["cand"] is None:
            cells += ["-", "-", "-", "-"]
        else:
            delta = row["delta"]
            if delta is not None and row["kind"] in ("mb", "bytes", "ratio"):
                delta = round(delta, 3)
            cells.append(_cell(row, row["base"]))
            cells.append(_cell(row, row["cand"]))
            cells.append("-" if delta is None else _cell(row, delta))
            cells.append(_change_percent(row))
        cells.append(f"{row['note']} |")
        lines.append(" | ".join(cells))

    return "\n".join(lines)


def format_markdown(baseline, candidate, findings, cfg=None):
    bmeta, cmeta = baseline.get("meta", {}), candidate.get("meta", {})
    rss_tol = getattr(cfg, "rss_tol", 2.0) if cfg else 2.0
    rss_fail_tol = getattr(cfg, "rss_fail_tol", 10.0) if cfg else 10.0

    out = [f"### {REPORT_TITLE}", ""]
    out.append(f"* Baseline (`{bmeta.get('ref', '?')}`): "
               f"`{str(bmeta.get('commit', '?'))[:12]}` "
               f"— {bmeta.get('commit_subject', '')}")
    out.append(f"* Candidate (`{cmeta.get('ref', '?')}`): "
               f"`{str(cmeta.get('commit', '?'))[:12]}` "
               f"— {cmeta.get('commit_subject', '')}")
    out.append("")

    if bmeta.get("commit") and bmeta.get("commit") == cmeta.get("commit"):
        out += [
            "⚠️ **Baseline and candidate are the same commit.** "
            "This comparison does not measure a source change; differences "
            "may be build or runtime noise.",
            "",
        ]

    out += [
        "<details>",
        "<summary>ℹ️ <b>Memory types & thresholds explanation</b></summary>",
        "",
        "* **Arena memory (AMReX)**: Allocations (`nalloc`), peak bytes (`maxmem_max`), and unreleased bytes at finalize (`curmem_max`) tracked inside AMReX memory pools per region. Bit-identical across runs for fixed setups; any increase indicates a deterministic regression or leak (**threshold: 0 tolerance**).",
        f"* **RSS (Resident Set Size)**: Total process physical memory mapped by the OS from FLEKS load-balance tables (`Memory(MB)`). RSS fluctuates naturally between runs due to OS page mapping and allocator fragmentation:",
        f"  * **Warning threshold (`±{rss_tol:,.1f} MB`)**: Flagged as 🟡 Warning if RSS increases without corresponding arena allocation growth.",
        f"  * **Failure threshold (`+{rss_fail_tol:,.1f} MB`)**: Flagged as 🔴 Failure if RSS growth is confirmed by arena growth, or if RSS growth exceeds the wide margin threshold alone (`+{rss_fail_tol:,.1f} MB`).",
        "",
        "</details>",
        "",
    ]

    failures = findings.failures()
    warnings = findings.warnings()
    others = findings.by_severity(INFO)

    if not failures and not warnings:
        out.append("✅ **No memory regressions.**")
    elif not failures and warnings:
        n_warn_tests = len(set(i["test"] for i in warnings))
        out.append(f"✅ **No hard memory regressions** ({len(warnings)} warning(s) across {n_warn_tests} test(s)).")
    else:
        n_fail_tests = len(set(i["test"] for i in failures))
        summary_str = f"**{len(failures)} memory regression(s)** across {n_fail_tests} test(s)"
        if warnings:
            summary_str += f" and {len(warnings)} warning(s)"
        out.append(summary_str + ".")

    if failures:
        out += ["", "#### 🔴 Regressions (allocations, peak bytes, RSS > failure margin)", "",
                _table(failures, show_arena=True)]
    if warnings:
        out += ["", "#### 🟡 Warnings (unconfirmed RSS growth)", "",
                _table(warnings, show_arena=True)]
    if others:
        out += ["", "#### ⚪ Other changes", "",
                _table(sorted(others, key=lambda r: (r["test"], r["region"]))[:40],
                       show_arena=True)]
    out.append("")
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(
        description="Memory regression step 2 of 2: compare two captures from capture_memory.py.")
    parser.add_argument("baseline", help="reference profile JSON (master)")
    parser.add_argument("candidate", help="candidate profile JSON (PR)")
    parser.add_argument("--out", help="write the markdown report to this file")
    parser.add_argument("--rss-tol", type=float, default=2.0,
                        help="allowed RSS growth in MB before warning (default 2.0); "
                             "re-tune with 'capture_memory.py --verify'")
    parser.add_argument("--rss-fail-tol", type=float, default=10.0,
                        help="RSS growth in MB that triggers a hard failure even without "
                             "arena allocation growth (default 10.0)")
    parser.add_argument("--ratio-tol", type=float, default=0.01,
                        help="allowed relative growth for nalloc/call ratio (default 0.01); "
                             "avoids false positives from call-count granularity")
    args = parser.parse_args()

    with open(args.baseline) as handle:
        baseline = json.load(handle)
    with open(args.candidate) as handle:
        candidate = json.load(handle)

    findings = compare(baseline, candidate, args)
    report = format_markdown(baseline, candidate, findings, args)

    if args.out:
        with open(args.out, "w") as handle:
            handle.write(report)
        print(f"wrote {args.out}")
    else:
        print(report)

    return 1 if findings.failures() else 0


if __name__ == "__main__":
    sys.exit(main())
