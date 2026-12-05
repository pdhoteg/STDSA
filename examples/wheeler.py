"""Wheeler diagram and systems tracts of a result along a section.

    python examples/wheeler.py 20_cyclothem_stack
    python examples/wheeler.py <result.gridb> --section x0 y0 x1 y1 --out <prefix>

The section is a straight line in model coordinates (m; default: west to
east through the middle of the grid); its landward end is the higher end of
the initial surface. Writes <prefix>.png (section coloured by systems tract,
Wheeler diagram, sea level), <prefix>_tracts.csv (one row per step: shoreline,
its move, relative sea-level change, tract, key surface) and
<prefix>_cells.csv (one row per step and section point). The default prefix
is output/wheeler in the example folder, or the result file name less its
extension followed by _wheeler.

Options:
    --section x0 y0 x1 y1   section line (m)
    --min-thickness t       thinner changes count as hiatus (m, default 0.01)
    --smooth n              running mean of the shoreline over n steps
                            (default 1: none)
    --out prefix            output files
"""
from __future__ import annotations

import os
import sys

import strat_analysis as sa
from _strat_common import load, locate


def main(argv):
    args, sec, out, thick, smooth = [], None, None, 0.01, 1
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == '--section':
            sec = [float(v) for v in argv[i + 1:i + 5]]
            i += 5
        elif a == '--out':
            out = argv[i + 1]; i += 2
        elif a == '--min-thickness':
            thick = float(argv[i + 1]); i += 2
        elif a == '--smooth':
            smooth = int(argv[i + 1]); i += 2
        else:
            args.append(a); i += 1
    if len(args) != 1:
        sys.exit(__doc__)
    path, folder = locate(args[0])
    if out is None:
        out = os.path.join(folder, 'output', 'wheeler') if folder else \
            os.path.splitext(path)[0] + '_wheeler'
    m = load(path)
    s = sa.Section(m, *sec) if sec else sa.Section(m)
    cls, net, kept, dom = sa.wheeler(m, s, thick)
    st = sa.systems_tracts(m, s, smooth)
    sa.write_wheeler(m, s, cls, net, kept, dom, st, out)
    name = os.path.basename(folder) if folder else os.path.basename(path)
    sa.plot_wheeler(m, s, cls, st, f'{name}: Wheeler diagram and systems '
                    'tracts', out + '.png')
    counts = {t: st['tract'].count(t) for t in sa.TRACTS}
    print(f'{name}: steps per tract ' +
          ', '.join(f'{t} {n}' for t, n in counts.items()))
    keys = [(m.time[k - 1], st['surface'][k]) for k in range(1, m.n)
            if st['surface'][k]]
    print('  key surfaces: ' + (', '.join(f'{v} at {t:g} ka'
                                          for t, v in keys) or 'none'))
    print(f'  wrote {out}.png, {out}_tracts.csv, {out}_cells.csv')


if __name__ == '__main__':
    main(sys.argv[1:])
