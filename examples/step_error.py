#!/usr/bin/env python3
"""Error of the time step of an example.

Runs the example with the rounds of its run file and with twice as many, and
compares the two surfaces at the end:

  python3 examples/step_error.py 12 [41 ...] [--stdsa build/STDSA] [--jobs 4]

height   root mean square and greatest difference of the final surface, m
volume   difference of the deposited volume, % of it
profile  root mean square difference of the profiles averaged along strike, m

Where rivers or gullies choose their own course, two runs differ at single
nodes whatever the step; there the volume and the mean profile count.
The runs are made in a temporary folder and leave nothing behind.
"""
import argparse
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_examples  # noqa: E402


def rounds_of(text):
    found = re.search(r"(?m)^rounds\s*=\s*(\d+)", text)
    return int(found.group(1)) if found else 1


def run(program, folder, rounds):
    with tempfile.TemporaryDirectory() as tmp:
        result = Path(tmp) / "result.gridb"
        done = subprocess.run(
            [str(program), str(folder / "run.toml"),
             "--set", f"time.rounds={rounds}", "--set", f'output="{result}"'],
            cwd=HERE.parent, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError((done.stdout + done.stderr)[-500:])
        return check_examples.Result(str(result))


def compare(program, folder):
    n = rounds_of((folder / "run.toml").read_text())
    a, b = run(program, folder, n), run(program, folder, 2 * n)
    dz = b.abs_top[-1] - a.abs_top[-1]
    va, vb = (float(r.thickness().sum()) for r in (a, b))
    rise = b.abs_top[-1] - b.abs_top[0]
    profile = np.sqrt((dz.mean(axis=1) ** 2).mean())
    return (f"{folder.name:34s} {n:3d} {np.sqrt((dz**2).mean()):9.4f} "
            f"{np.abs(dz).max():9.3f} {np.sqrt((rise**2).mean()):9.2f} "
            f"{100 * (vb - va) / va if va else 0:9.3f} {profile:9.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("examples", nargs="+", help="numbers or names")
    parser.add_argument("--stdsa", default=str(HERE.parent / "build/STDSA"))
    parser.add_argument("--jobs", type=int, default=2)
    options = parser.parse_args()
    folders = []
    for name in options.examples:
        hits = sorted(p for p in HERE.iterdir() if (p / "run.toml").exists()
                      and (p.name == name or p.name.startswith(name + "_")))
        if not hits:
            parser.error(f"no example {name}")
        folders += hits
    program = Path(options.stdsa).resolve()
    print(f"{'example':34s} {'n':>3s} {'rms m':>9s} {'max m':>9s} "
          f"{'change m':>9s} {'volume %':>9s} {'profile m':>9s}")
    bad = 0
    with ThreadPoolExecutor(options.jobs) as pool:
        for folder, job in [(f, pool.submit(compare, program, f))
                            for f in folders]:
            try:
                print(job.result(), flush=True)
            except Exception as error:  # one bad run must not hide the others
                bad += 1
                print(f"{folder.name}: FAILED: {error}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
