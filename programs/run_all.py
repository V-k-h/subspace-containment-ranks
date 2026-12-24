"""Run the checks for the paper 'The 2-rank of subspace containment matrices'.

Usage: python3 programs/run_all.py [--full] [--no-sage]
--full extends two_rows.py to support 11 and incidence_ranks.py to n=8.
--no-sage explicitly skips incidence_ranks.py and other_fields.py.
Set CC for the C compiler and SAGE for the Sage executable. On Linux, GNU
/usr/bin/time is used when available to report each command's peak RSS.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
# program, needs Sage, accepts --full
PROGRAMS = (("two_rows.py", False, True),
            ("three_rows.py", False, False),
            ("f_symmetry.py", False, False),
            ("support8.py", False, False),
            ("incidence_ranks.py", True, True),
            ("other_fields.py", True, False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--no-sage", action="store_true")
    args = parser.parse_args()
    sage = os.environ.get("SAGE") or shutil.which("sage")
    gnu_time = Path("/usr/bin/time") if sys.platform.startswith("linux") else None
    if gnu_time is not None and not gnu_time.is_file():
        gnu_time = None
    results = []
    start = time.monotonic()
    print("Checks for the paper: " + ("full" if args.full else "default"), flush=True)
    with tempfile.TemporaryDirectory(prefix="ranks-run-") as tmp:
        for prog, needs_sage, has_full in PROGRAMS:
            if needs_sage and args.no_sage:
                results.append((prog, "SKIPPED (--no-sage)", 0.0, None))
                continue
            if needs_sage and not sage:
                results.append((prog, "MISSING Sage (set SAGE)", 0.0, None))
                continue
            cmd = ([sage, "-python"] if needs_sage else [sys.executable]) + [prog]
            if args.full and has_full:
                cmd.append("--full")
            print(f"=== {' '.join(cmd)}", flush=True)
            measured = cmd
            rss_file = Path(tmp) / (prog + ".rss")
            if gnu_time:
                measured = [str(gnu_time), "-f", "%M", "-o", str(rss_file)] + cmd
            t0 = time.monotonic()
            try:
                rc = subprocess.run(measured, cwd=HERE).returncode
                status = "passed" if rc == 0 else f"FAILED (exit code {rc})"
            except OSError as exc:
                print(f"Cannot start {prog}: {exc}", flush=True)
                status = "FAILED (could not start)"
            elapsed = time.monotonic() - t0
            rss = None
            if rss_file.is_file():
                lines = rss_file.read_text().splitlines()
                if lines and lines[-1].isdigit():
                    rss = int(lines[-1]) / 1024
            results.append((prog, status, elapsed, rss))
    print("\n=== summary")
    for prog, status, elapsed, rss in results:
        memory = f"{rss:.1f} MiB" if rss is not None else "not measured"
        print(f"{prog:20s} {status:24s} {elapsed:9.2f} s  peak RSS {memory}")
    print(f"Total wall time: {time.monotonic() - start:.2f} s")
    skipped = sum(status.startswith("SKIPPED") for _, status, _, _ in results)
    failed = any(status != "passed" and not status.startswith("SKIPPED") for _, status, _, _ in results)
    print("SOME CHECKS FAILED OR UNAVAILABLE" if failed else
          "REQUESTED CHECKS PASSED (Sage checks skipped)" if skipped else "ALL CHECKS PASSED")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
