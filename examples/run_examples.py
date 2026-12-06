"""Run the examples with STDSA, several at a time.

    python examples/run_examples.py                 # all, 4 at a time
    python examples/run_examples.py -j 2 04_birdsfoot_lobes 13_basin_floor_lobes

The program is build/STDSA (build/Release/STDSA.exe on Windows), or the one
named by the environment variable STDSA. Each run's log goes to
examples/<name>/output/run.log. An example with an ensemble.toml runs its
ensemble (STDSA --ensemble).
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def find_program():
    if os.environ.get('STDSA'):
        return os.environ['STDSA']
    for p in ('build/STDSA', 'build/Release/STDSA.exe', 'build/STDSA.exe'):
        if os.path.isfile(os.path.join(ROOT, p)):
            return os.path.join(ROOT, p)
    raise SystemExit('STDSA not found: build it (see README.md) or set STDSA')


PROGRAM = None


def run(name):
    out = os.path.join(HERE, name, 'output')
    os.makedirs(out, exist_ok=True)
    t0 = time.monotonic()
    with open(os.path.join(out, 'run.log'), 'w') as log:
        ens = os.path.join(HERE, name, 'ensemble.toml')
        args = ['--ensemble', f'examples/{name}/ensemble.toml'] \
            if os.path.exists(ens) else [f'examples/{name}/run.toml']
        rc = subprocess.call([PROGRAM] + args, cwd=ROOT,
                             stdout=log, stderr=subprocess.STDOUT)
    status = 'ok' if rc == 0 else f'FAILED ({rc})'
    print(f'{name:28s} {status}  {time.monotonic() - t0:6.0f} s', flush=True)
    return rc


def main(argv):
    global PROGRAM
    PROGRAM = find_program()
    jobs = 4
    if argv[:1] == ['-j']:
        jobs, argv = int(argv[1]), argv[2:]
    names = argv or sorted(n for n in os.listdir(HERE) if n[:2].isdigit())
    with ThreadPoolExecutor(jobs) as ex:
        rcs = list(ex.map(run, names))
    return 0 if not any(rcs) else 1


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
