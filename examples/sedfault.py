"""Fault growth of a result: throw along each fault, its rate through time,
and the growth strata on both sides.

    python examples/sedfault.py 26_relay_ramp_rift
    python examples/sedfault.py <result.gridb> --traces <run.toml | traces.txt>

The fault traces come from the [[fault]] tables of a run file (default: the
example's run.toml) or from a text file of x y rows (m, model coordinates),
one fault per block of rows, blocks separated by blank lines. The throw is
the displacement of the up side less that of the down side, at --offset m
on each side of the trace (default two cells), from FAULT_THROW (or
TECTONICS with --tectonics, or when the result has no FAULT_THROW). Writes
<prefix>.png, <prefix>_profiles.csv (each step and trace point: throw, throw
rate, layer thickness on the down and up side, expansion index) and
<prefix>_summary.csv (each fault and step). The default prefix is
output/sedfault in the example folder, or the result file name less its
extension followed by _sedfault.
"""
from __future__ import annotations

import os
import sys

import strat_analysis as sa
from _strat_common import load, locate


def main(argv):
    args, traces, out, offset, tect = [], None, None, None, False
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == '--traces':
            traces = argv[i + 1]; i += 2
        elif a == '--out':
            out = argv[i + 1]; i += 2
        elif a == '--offset':
            offset = float(argv[i + 1]); i += 2
        elif a == '--tectonics':
            tect = True; i += 1
        else:
            args.append(a); i += 1
    if len(args) != 1:
        sys.exit(__doc__)
    path, folder = locate(args[0])
    if traces is None:
        if not folder:
            sys.exit('sedfault: give the fault traces with --traces')
        traces = os.path.join(folder, 'run.toml')
    if out is None:
        out = os.path.join(folder, 'output', 'sedfault') if folder else \
            os.path.splitext(path)[0] + '_sedfault'
    tr = sa.read_traces(traces)
    if not tr:
        sys.exit(f'sedfault: no fault traces in {traces}')
    m = load(path)
    profiles = [sa.fault_profiles(m, t, offset, tect) for t in tr]
    sa.write_faults(m, profiles, out)
    name = os.path.basename(folder) if folder else os.path.basename(path)
    sa.plot_faults(m, profiles, f'{name}: fault growth', out + '.png')
    for j, p in enumerate(profiles):
        th = p['throw'][-1]
        print(f'{name} fault {j + 1}: length {p["s"][-1] / 1000:.2f} km, '
              f'final throw max {sa.num(float(max(th[th == th])), 1)} m, '
              f'mean {sa.num(float(th[th == th].mean()), 1)} m')
    print(f'  wrote {out}.png, {out}_profiles.csv, {out}_summary.csv')


if __name__ == '__main__':
    main(sys.argv[1:])
