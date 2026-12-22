"""Console and Markdown reporting for standalone FLEKS tests."""
import logging
import sys

logger = logging.getLogger("fleks.validate")


def summarize_outcome(results, strict=False):
    """Evaluate overall pass/fail status, distinguishing expected build exclusions.

    Returns ``(all_passed, n_executed, unexpected_skips)``.
    In strict mode (--strict / --require-log-ref / --update-log-ref), any
    failed test, any unexpected skip (anything not tagged 'build_exclusion'),
    or zero executed tests causes ``all_passed`` to be False.
    """
    n_failed = sum(1 for item in results if item[1] == "FAILED")
    n_executed = sum(1 for item in results if item[1] in ("PASSED", "CAPPED"))
    unexpected_skips = [
        item
        for item in results
        if item[1] == "SKIPPED"
        and not (len(item) > 5 and item[5] == "build_exclusion")
    ]
    all_passed = n_failed == 0
    if strict:
        if unexpected_skips or n_executed == 0:
            all_passed = False
    return all_passed, n_executed, unexpected_skips


def print_summary(results, shard_info="", verbose=False, grouped=False,
                  group_map=None, strict=False):
    """Print test results summary table. Return True if all tests passed."""
    all_passed, n_executed, unexpected_skips = summarize_outcome(results, strict=strict)

    if grouped and group_map is not None:
        _print_grouped_summary(results, shard_info=shard_info,
                               verbose=verbose, group_map=group_map)
        if strict and unexpected_skips:
            logger.error(
                "\nUNEXPECTED SKIPS IN STRICT MODE (%d):", len(unexpected_skips)
            )
            for item in unexpected_skips:
                logger.error("  - %s: %s", item[0], item[2])
        if strict and n_executed == 0:
            logger.error("\nSTRICT MODE ERROR: 0 tests were executed.")
        return all_passed

    logger.info("")
    logger.info("=" * 80)
    logger.info(" " * 32 + f"TEST SUMMARY{shard_info}")
    logger.info("=" * 80)
    logger.info(" %-28s | %-8s | %-8s | %s",
                "Test Name", "Status", "Time", "Failure Reason / Details")
    logger.info("-" * 80)

    for item in results:
        name_str, status, reason = item[0], item[1], item[2]
        dt = item[3] if len(item) > 3 else 0.0
        time_display = f"{dt:.2f}s" if dt > 0 else "-"
        if status in ("PASSED", "CAPPED"):
            status_display = f"\033[92;1m{status}\033[0m" if sys.stdout.isatty() else status
        elif status == "SKIPPED":
            status_display = "\033[93;1mSKIPPED\033[0m" if sys.stdout.isatty() else "SKIPPED"
        else:
            status_display = "\033[91;1mFAILED\033[0m" if sys.stdout.isatty() else "FAILED"
        reason_display = reason if status != "PASSED" else ""
        logger.info(" %-28s | %-8s | %-8s | %s",
                    name_str, status_display, time_display, reason_display)

    logger.info("=" * 80)
    return all_passed


def _print_grouped_summary(results, shard_info="", verbose=False, group_map=None):
    """Compact one-line-per-group summary with immediate failure details."""
    from collections import OrderedDict

    groups = OrderedDict()
    for item in results:
        name_str, status, reason = item[0], item[1], item[2]
        dt = item[3] if len(item) > 3 else 0.0
        grp = (item[4] if len(item) > 4 and item[4]
               else (group_map.get(name_str, "other") if group_map else "other"))
        row = groups.setdefault(
            grp, {"full": 0, "capped": 0, "failed": 0, "skipped": 0, "time": 0.0}
        )
        if status == "PASSED":
            row["full"] += 1
        elif status == "CAPPED":
            row["capped"] += 1
        elif status == "SKIPPED":
            row["skipped"] += 1
        else:
            row["failed"] += 1
        row["time"] += dt

    logger.info("")
    logger.info("=" * 76)
    logger.info(" %-18s | %5s | %6s | %6s | %7s | %8s",
                f"Group{shard_info}", "Full", "Capped", "Failed", "Skipped", "Time")
    logger.info("-" * 76)
    tot = {"full": 0, "capped": 0, "failed": 0, "skipped": 0, "time": 0.0}
    for grp, row in groups.items():
        for k in tot:
            tot[k] += row[k]
        logger.info(" %-18s | %5d | %6d | %6d | %7d | %7.2fs",
                    grp, row["full"], row["capped"], row["failed"],
                    row["skipped"], row["time"])
    logger.info("-" * 76)
    logger.info(" %-18s | %5d | %6d | %6d | %7d | %7.2fs",
                "TOTAL", tot["full"], tot["capped"], tot["failed"],
                tot["skipped"], tot["time"])
    logger.info("=" * 76)

    failed = [item for item in results if item[1] == "FAILED"]
    if failed:
        logger.error("\nFAILED TESTS (%d):", len(failed))
        for item in failed:
            dt = item[3] if len(item) > 3 else 0.0
            logger.error("  - %s (%.2fs): %s", item[0], dt, item[2])

    if verbose:
        logger.info("\nPer-case details:")
        for item in results:
            dt = item[3] if len(item) > 3 else 0.0
            reason_display = item[2] if item[1] != "PASSED" else ""
            logger.info("  %-32s | %-8s | %7.2fs | %s",
                        item[0], item[1], dt, reason_display)


def write_markdown_summary(results, summary_file, summary_title, shard_info="",
                           group_map=None, strict=False):
    """Write Markdown summary file for CI / PR integration."""
    try:
        with open(summary_file, "w") as f:
            header_prefix = (
                summary_title if summary_title.startswith("#")
                else f"### 🧪 {summary_title}"
            )
            f.write(f"{header_prefix}{shard_info}\n\n")

            all_passed, n_executed, unexpected_skips = summarize_outcome(
                results, strict=strict
            )
            n_passed = sum(1 for item in results if item[1] == "PASSED")
            n_capped = sum(1 for item in results if item[1] == "CAPPED")
            n_failed = sum(1 for item in results if item[1] == "FAILED")
            n_skipped = sum(1 for item in results if item[1] == "SKIPPED")
            total_time = sum(item[3] if len(item) > 3 else 0.0 for item in results)

            counts_parts = [f"**{n_passed}** full"] if n_capped else [f"**{n_passed}** passed"]
            if n_capped:
                counts_parts.append(f"**{n_capped}** capped")
            if n_failed:
                counts_parts.append(f"**{n_failed}** failed")
            if n_skipped:
                counts_parts.append(f"**{n_skipped}** skipped")
            counts_str = ", ".join(counts_parts)

            if all_passed:
                f.write(f"✅ **All tests passed!** ({counts_str} in {total_time:.1f}s)\n\n")
            elif n_failed == 0 and strict and n_executed == 0:
                f.write(f"❌ **No tests were executed in strict mode** ({counts_str})\n\n")
            elif n_failed == 0 and strict and unexpected_skips:
                f.write(
                    f"❌ **{len(unexpected_skips)} unexpected skip(s) in strict mode** "
                    f"({counts_str} in {total_time:.1f}s)\n\n"
                )
            else:
                f.write(f"❌ **{n_failed} test(s) failed** ({counts_str} in {total_time:.1f}s)\n\n")
                f.write("#### 🔴 Failed Tests\n\n")
                f.write("| Test Name | Status | Time | Failure Reason / Details |\n")
                f.write("| :--- | :--- | :--- | :--- |\n")
                for item in results:
                    if item[1] == "FAILED":
                        name_str, _, reason = item[0], item[1], item[2]
                        dt = item[3] if len(item) > 3 else 0.0
                        time_md = f"{dt:.2f}s" if dt > 0 else "-"
                        reason_esc = str(reason).replace("\n", " ").replace("|", "\\|")
                        f.write(f"| {name_str} | 🔴 **FAILED** | {time_md} | {reason_esc} |\n")
                f.write("\n")

            # Compact group summary table when groups are present
            has_groups = any(len(item) > 4 and item[4] for item in results) or bool(group_map)
            if has_groups:
                from collections import OrderedDict
                groups = OrderedDict()
                for item in results:
                    grp = (item[4] if len(item) > 4 and item[4]
                           else (group_map.get(item[0], "other") if group_map else "other"))
                    row = groups.setdefault(
                        grp, {"full": 0, "capped": 0, "failed": 0, "skipped": 0, "time": 0.0}
                    )
                    st = item[1]
                    if st == "PASSED":
                        row["full"] += 1
                    elif st == "CAPPED":
                        row["capped"] += 1
                    elif st == "SKIPPED":
                        row["skipped"] += 1
                    else:
                        row["failed"] += 1
                    row["time"] += item[3] if len(item) > 3 else 0.0
                f.write("| Group | Full | Capped | Failed | Skipped | Time |\n")
                f.write("| :--- | ---: | ---: | ---: | ---: | ---: |\n")
                for grp, row in groups.items():
                    f.write(
                        f"| {grp} | {row['full']} | {row['capped']} | "
                        f"{row['failed']} | {row['skipped']} | {row['time']:.1f}s |\n"
                    )
                f.write("\n")

            f.write("<details>\n")
            f.write(f"<summary>📋 <b>Full Test Results ({len(results)} tests)</b></summary>\n\n")
            f.write("| Test Name | Status | Time | Failure Reason / Details |\n")
            f.write("| :--- | :--- | :--- | :--- |\n")
            for item in results:
                name_str, status, reason = item[0], item[1], item[2]
                dt = item[3] if len(item) > 3 else 0.0
                time_md = f"{dt:.2f}s" if dt > 0 else "-"
                if status == "PASSED":
                    status_md = "🟢 **PASSED**"
                elif status == "CAPPED":
                    status_md = "🟢 **CAPPED**"
                elif status == "SKIPPED":
                    status_md = "🟡 **SKIPPED**"
                else:
                    status_md = "🔴 **FAILED**"
                reason_md = str(reason).replace("\n", " ").replace("|", "\\|") if status != "PASSED" else ""
                f.write(f"| {name_str} | {status_md} | {time_md} | {reason_md} |\n")
            f.write("\n</details>\n")
    except Exception as e:
        logger.warning("Warning: Could not write summary file %s: %s", summary_file, e)
