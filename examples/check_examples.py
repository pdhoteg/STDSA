"""Measures and figures for the example runs.

    python examples/check_examples.py            # every example with a result
    python examples/check_examples.py 04_birdsfoot_lobes ...

For each example it reads output/result.gridb, prints measures to compare
with the analog named in NOTE.md and writes output/summary.png: initial and
final surface with the shorelines, deposit thickness and composition, and a
west-east and a south-north section coloured by composition. Where the
run wrote synthetic seismic (output/*.sgy) and wells (output/*.las) it also
checks them and draws output/seismic.png; where it tracked provenance
(PROV_ maps) it draws output/provenance.png: the deposit and the sections
coloured by source, and the source logs of the wells. Where the run wrote
checkpoints (output/*.ckpt) it lists them and checks their headers. Where
it exported the reservoir formats (output/model.grdecl, ...) it reads them
back, compares them with the result and draws output/reservoir.png.
"""

from __future__ import annotations

import os
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TYPE_NAMES = {2.0: 'gravel', 0.25: 'sand', 0.02: 'mud', 1.0: 'carbonate',
              0.004: 'clay', 0.03: 'ooze', 0.12: 'fine sand', 0.4: 'ooids'}
RIVER_NAMES = {20.0: 'gravel', 8.0: 'gravel', 0.5: 'sand', 0.03: 'mud'}
TYPE_COLORS = {'gravel': (0.80, 0.45, 0.15), 'sand': (0.98, 0.85, 0.35),
               'mud': (0.45, 0.50, 0.42), 'carbonate': (0.30, 0.65, 0.90),
               'fine sand': (0.93, 0.70, 0.20), 'clay': (0.55, 0.30, 0.25),
               'ooze': (0.85, 0.90, 0.95), 'ooids': (0.45, 0.72, 0.85)}
# Section lines: (west-east row y in km, south-north column x in km) for cells
# of 100 m; section() moves them with the size of the box
SECTIONS = {'01_scree_apron': (5.2, 3.5), '15_halfgraben_lake': (5.0, 8.0),
            '16_thrustfront_wedge': (5.0, 6.0),
            '17_releasing_bend_trough': (5.0, 7.5),
            '10_lagoon_ring': (5.0, 8.0), '12_pinnacle_field': (4.5, 7.5),
            '13_basin_floor_lobes': (5.0, 10.0),
            '14_gullied_slope': (4.5, 5.0),
            '28_offset_fan_belt': (5.0, 5.5),
            '33_detachment_fold_growth': (5.0, 9.0),
            '43_pelagic_drape_ccd': (5.0, 7.0),
            '45_salt_withdrawal_minibasins': (2.0, 12.5),
            '52_synthetic_seismic_margin': (7.0, 11.5),
            '53_rift_provenance_fans': (5.0, 7.5),
            '54_shoreface_facies_cycles': (5.0, 8.5),
            '55_gulf_rift_checkpoints': (5.2, 6.2),
            '57_deltaic_reservoir_export': (7.5, 8.0),
            '58_shelf_sediment_budget': (5.0, 5.0),
            '59_imported_fault_interpretation': (5.0, 5.0),
            '60_shelf_systems_tracts': (5.0, 5.0)}


def section(name, cellside):
    return tuple(v * cellside / 100 for v in SECTIONS.get(name, (5.0, 8.0)))


# ------------------------------------------------------------- reading

def read_gridb(path):
    """Records of a .gridb result as (keyword, value) in file order"""
    with open(path, 'rb') as f:
        data = f.read()
    if data[:8] != b'SEDGRIDB':
        raise ValueError(f'{path} is not a .gridb file')
    # Values of 32 bits in version 1, of 64 bits in version 2
    value = {1: '<f4', 2: '<f8'}[struct.unpack_from('<I', data, 8)[0]]
    size = int(value[-1])
    pos, out = 12, []

    def u32():
        nonlocal pos
        v = struct.unpack_from('<I', data, pos)[0]
        pos += 4
        return v

    def floats(n):
        nonlocal pos
        a = np.frombuffer(data, value, n, pos)
        pos += size * n
        return a

    while pos < len(data):
        kind = data[pos]
        klen = struct.unpack_from('<H', data, pos + 1)[0]
        key = data[pos + 3:pos + 3 + klen].decode()
        pos += 3 + klen
        if kind == 0:
            out.append(('', None))
        elif kind == 1:
            out.append((key, float(floats(1)[0])))
        elif kind == 2:
            out.append((key, floats(u32()).copy()))
        elif kind == 3:
            nx, ny = u32(), u32()
            out.append((key, floats(nx * ny).reshape(ny, nx).T.copy()))
        elif kind == 4:
            pos += 1                                    # as-column flag
            nx, ny, nz = u32(), u32(), u32()
            out.append((key, floats(nx * ny * nz).reshape(nz, ny, nx)
                        .transpose(0, 2, 1).copy()))
        elif kind in (7, 10):
            n = u32()
            out.append((key, data[pos:pos + n].decode()))
            pos += n
        else:
            raise ValueError(f'{path}: record kind {kind} not expected')
    return out


class Result:
    def __init__(self, path):
        recs = read_gridb(path)
        self.diam = []
        self.cellside = 100.0
        steps, cur = [], None
        self.shift = None
        self.dx = self.dy = None
        self.bs_thick = self.bs_subs = None
        self.cement = None
        self.ntg = self.net = self.connected = self.body = None
        for k, v in recs:
            if k == 'SED_DIAMETERS':
                self.diam = [float(d) for d in np.atleast_1d(v)]
            elif k == 'CELLSIDE':
                self.cellside = v
            elif k == 'TIME':
                cur = {'time': v, 'sed': []}
                steps.append(cur)
            elif cur is None:
                continue
            elif k == 'SEALEVEL':
                cur['sea'] = v
            elif k == 'BATHYMETRY' or k.startswith('SURFACE_'):
                cur['top'] = v
            elif k.startswith('SED') and k[3:].isdigit():
                cur['sed'].append(v)
            elif k.startswith('PROV_'):
                cur.setdefault('prov', {})[k[5:].lower()] = v
            elif k == 'FACIES':
                cur['facies'] = v
            elif k == 'NET_TO_GROSS':
                self.ntg = v
            elif k == 'NET_THICKNESS':
                self.net = v
            elif k == 'CONNECTED_FRACTION':
                self.connected = v
            elif k == 'NET_BODY':
                self.body = v                      # (n-1, nx, ny)
            elif k == 'TECTONICS':
                cur['tect'] = v
            elif k == 'FAULT_THROW':
                cur['throw'] = v
            elif k == 'FLEX_DEFLECTION':
                cur['flex'] = v
            elif k == 'THERMAL_SUBS':
                cur['thermal'] = v
            elif k == 'TOC_MAP':
                cur['toc'] = v
            elif k == 'BEDROCK_UNIT_MAP':
                cur['unit'] = v
            elif k == 'HORIZON_SHIFT':
                self.shift = v                     # (n, nx, ny)
            elif k == 'HORIZON_DX':
                self.dx = v                        # (n, nx, ny), m
            elif k == 'HORIZON_DY':
                self.dy = v
            elif k == 'BACKSTRIP_THICKNESS':
                self.bs_thick = v                  # (n-1, nx, ny), m
            elif k == 'BACKSTRIP_SUBSIDENCE':
                self.bs_subs = v                   # (n-1, nx, ny), m
            elif k == 'CEMENT_FRACTION':
                self.cement = v                    # (n-1, nx, ny), 0-1
        self.steps = steps
        # Surface at the start of the run: above the loose start layers, if any
        self.start = 0
        names = RIVER_NAMES if max(self.diam) in (8, 20) else TYPE_NAMES
        self.names = [names.get(round(d, 3), f'{d:g} mm')
                      for d in self.diam]
        nx, ny = steps[0]['top'].shape
        self.nx, self.ny = nx, ny
        zero = np.zeros((nx, ny))
        # TECTONICS is the uplift summed since the start. Surfaces are
        # written without it (the uplift is added after writing), so all
        # surfaces share one frame; the surface at the end of step k sat at
        # top + cum[k], and today it sits at top + cum[-1].
        cum = [s.get('tect', zero) for s in steps]
        n = len(steps)
        self.abs_top = [steps[k]['top'] + cum[k] for k in range(n)]
        surf = [None] * n
        # Lowering of each surface by the compaction after it was written
        # (with lateral motion of faults: the surface written less the
        # horizon moved to the node since)
        shift = self.shift if self.shift is not None and \
            len(self.shift) == n else np.zeros((n, nx, ny))
        self.shift = shift
        for k in range(n):
            # Surfaces moved to their final position ...
            surf[k] = steps[k]['top'] + cum[-1] - shift[k]
        # ... and cut by later erosion
        for k in range(n - 2, -1, -1):
            surf[k] = np.minimum(surf[k], surf[k + 1])
        self.surf = np.array(surf)                 # (n, nx, ny)
        self.cum = cum
        self.frac = np.array([np.array(s['sed']) if s['sed'] else
                              np.zeros((len(self.diam), nx, ny))
                              for s in steps])     # (n, nsed, nx, ny)
        # Lateral motion: layer k at a node was written at the node it
        # came from
        self.lateral = self.dx is not None and self.dy is not None and \
            len(self.dx) == n and len(self.dy) == n
        if self.lateral:
            ix, iy = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
            for k in range(n):
                sx = np.clip(ix - np.floor(self.dx[k] / self.cellside + 0.5)
                             .astype(int), 0, nx - 1)
                sy = np.clip(iy - np.floor(self.dy[k] / self.cellside + 0.5)
                             .astype(int), 0, ny - 1)
                self.frac[k] = self.frac[k][:, sx, sy]
        # Provenance: part of each layer from each source (as frac)
        self.sources = list(steps[-1].get('prov', {}))
        self.prov = None
        if self.sources and all('prov' in s for s in steps[1:]):
            self.prov = np.array([[s['prov'][t] for t in self.sources]
                                  if 'prov' in s else
                                  np.zeros((len(self.sources), nx, ny))
                                  for s in steps])  # (n, nsrc, nx, ny)
            if self.lateral:
                for k in range(n):
                    sx = np.clip(ix - np.floor(self.dx[k] / self.cellside +
                                               0.5).astype(int), 0, nx - 1)
                    sy = np.clip(iy - np.floor(self.dy[k] / self.cellside +
                                               0.5).astype(int), 0, ny - 1)
                    self.prov[k] = self.prov[k][:, sx, sy]
        # Facies class of the deposit of each step (as frac)
        self.facies = None
        if all('facies' in s for s in steps[1:]) and len(steps) > 1:
            self.facies = np.array([s['facies'] if 'facies' in s else
                                    np.zeros((nx, ny)) for s in steps])
            if self.lateral:
                for k in range(n):
                    sx = np.clip(ix - np.floor(self.dx[k] / self.cellside +
                                               0.5).astype(int), 0, nx - 1)
                    sy = np.clip(iy - np.floor(self.dy[k] / self.cellside +
                                               0.5).astype(int), 0, ny - 1)
                    self.facies[k] = self.facies[k][sx, sy]
        self.sea = np.round([s.get('sea', 0.0) for s in steps], 6) + 0.0
        self.toc = np.array([s['toc'] for s in steps]) \
            if all('toc' in s for s in steps) else None  # (n, nx, ny)
        self.time = np.array([s['time'] for s in steps])
        self.unit = np.array([s['unit'] for s in steps[1:]]) \
            if all('unit' in s for s in steps[1:]) and len(steps) > 1 \
            else None                              # (n-1, nx, ny)

    def thickness(self):
        return np.diff(self.surf, axis=0)          # (n-1, nx, ny)


# ------------------------------------------------------------- measures

def shoreline_x(top, sea, cellside):
    """Mean x (km) of the first node below sea level along each row"""
    xs = []
    for iy in range(top.shape[1]):
        wet = np.nonzero(top[:, iy] < sea)[0]
        if wet.size:
            xs.append(wet[0] * cellside / 1000)
    return np.mean(xs) if xs else np.nan


def measures(r):
    k0 = r.start
    th = r.thickness()[k0:]
    tot = th.sum(axis=0)
    cs = r.cellside
    vol = th.clip(0).sum() * cs * cs
    comp = []
    for i, name in enumerate(r.names):
        v = (th.clip(0) * r.frac[k0 + 1:, i]).sum() * cs * cs
        comp.append((name, v / vol if vol else 0))
    eroded = np.minimum(r.steps[-1]['top'] - r.steps[k0]['top'],
                        0).sum() * cs * cs
    m = {
        'time span (ka)': f'{r.time[k0]:g} to {r.time[-1]:g}',
        'sea level (m)': f'{r.sea[k0]:g} to {r.sea[-1]:g}',
        'deposit volume (km3)': f'{vol / 1e9:.3f}',
        'net erosion volume (km3)': f'{-eroded / 1e9:.3f}',
        'area with > 1 m deposit (km2)':
            f'{(tot > 1).sum() * cs * cs / 1e6:.1f}',
        'max deposit thickness (m)': f'{tot.max():.1f}',
        'composition': ', '.join(f'{n} {p * 100:.0f} %' for n, p in comp),
    }
    if r.prov is not None:
        part = [(t, (th.clip(0) * r.prov[k0 + 1:, i]).sum() * cs * cs)
                for i, t in enumerate(r.sources)]
        m['provenance (km3, part)'] = ', '.join(
            f'{t} {v / 1e9:.3f} ({v / vol * 100:.0f} %)' if vol else t
            for t, v in part)
        s = r.prov[k0 + 1:].sum(axis=1)
        dep = th > 0.01
        m['provenance parts sum to 1'] = \
            f'within {np.abs(s[dep] - 1).max():.1e}' if dep.any() else 'n/a'
    s0 = shoreline_x(r.abs_top[k0], r.sea[k0], cs)
    s1 = shoreline_x(r.abs_top[-1], r.sea[-1], cs)
    if np.isfinite(s0) and np.isfinite(s1):
        m['mean shoreline x (km)'] = f'{s0:.2f} to {s1:.2f} ' \
            f'({"advance" if s1 > s0 else "retreat"} {abs(s1 - s0):.2f} km)'
    top = r.abs_top[-1]
    gy, gx = np.gradient(top, cs)[1], np.gradient(top, cs)[0]
    slope = np.hypot(gx, gy)
    dep = tot > 1
    if dep.any():
        m['median slope on the deposit (%)'] = \
            f'{np.median(slope[dep]) * 100:.2f}'
    throws = [(s['time'], s['throw']) for s in r.steps[1:] if 'throw' in s]
    if throws and any(t.any() for _, t in throws):
        dt = (r.time[-1] - r.time[0]) / max(len(r.steps) - 1, 1)

        def rate(t):
            sub = -t / dt
            return (f'max {sub.max():.2f} m/ka, '
                    f'{(sub > 0.1).sum() * cs * cs / 1e6:.0f} km2 > 0.1 m/ka')
        m['fault subsidence first step'] = rate(throws[0][1])
        m['fault subsidence last step'] = rate(throws[-1][1])
    last = r.steps[-1]
    if 'flex' in last:
        w = last['flex']
        m['flexural deflection at the end (m)'] = \
            f'{w.min():.2f} to {w.max():.2f} (mean {w.mean():.2f}; ' \
            'positive down)'
    if 'thermal' in last:
        t = last['thermal']
        m['thermal subsidence at the end (m)'] = \
            f'{t.min():.2f} to {t.max():.2f} (mean {t.mean():.2f})'
    if r.bs_subs is not None and len(r.bs_subs):
        y, d = r.bs_subs[-1], r.bs_thick[-1]
        k = len(r.bs_subs) // 2
        m['backstripped tectonic subsidence at the end (m)'] = \
            f'{y.min():.2f} to {y.max():.2f} (mean {y.mean():.2f}; ' \
            'water-loaded, positive down)'
        m['decompacted thickness (m)'] = \
            f'{r.time[k + 1]:g} ka: max {r.bs_thick[k].max():.2f}; end: ' \
            f'max {d.max():.2f}'
    if r.cement is not None and len(r.cement):
        th = np.clip(r.thickness(), 0, None)
        cem = (r.cement * th).sum(0)
        m['cemented part of the deposit at the end'] = \
            f'{cem.sum() / max(th.sum(), 1e-9) * 100:.0f} % ' \
            f'({cem.sum() * cs * cs / 1e9:.3f} km3)'
    if r.unit is not None:
        u = r.unit[-1]
        m['bedrock outcrop at the end (km2 per unit, 0: below all)'] = \
            ', '.join(f'{j}: {(u == j).sum() * cs * cs / 1e6:.1f}'
                      for j in range(int(u.max()) + 1))
    if r.lateral:
        for k, t in ((0, 'base'), (len(r.steps) // 2, 'mid-run layer')):
            m[f'lateral offset of the {t} (km)'] = \
                f'x {r.dx[k].min() / 1000:.2f} to {r.dx[k].max() / 1000:.2f}' \
                f', y {r.dy[k].min() / 1000:.2f} to ' \
                f'{r.dy[k].max() / 1000:.2f}'
    elif r.shift.any():
        k = len(r.steps) // 2
        thick = tot > 10
        m['horizon lowering by compaction'] = \
            f'max {r.shift.max():.2f} m' + (
                f'; {r.time[k]:g} ka horizon {r.shift[k][thick].mean():.2f} m '
                'where the deposit is > 10 m' if thick.any() else '')
    return m


# ------------------------------------------------------------- figure

def colours(r, k_from=1):
    """RGB of each deposit layer from its composition"""
    cols = np.array([TYPE_COLORS.get(n, (0.6, 0.6, 0.6)) for n in r.names])
    f = r.frac[k_from:]                              # (n, nsed, nx, ny)
    s = f.sum(axis=1, keepdims=True)
    f = np.where(s > 0, f / np.where(s > 0, s, 1), 0)
    return np.einsum('kixy,ic->kxyc', f, cols)


def figure(r, name, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    cs = r.cellside / 1000
    ext = [0, r.nx * cs, 0, r.ny * cs]
    xk = np.arange(r.nx) * cs
    yk = np.arange(r.ny) * cs
    k0 = r.start
    th = r.thickness()[k0:]
    tot = th.sum(axis=0)
    rgb = colours(r)
    w = np.clip(th, 0, None)
    mean_rgb = (rgb[k0:] * w[..., None]).sum(0) / np.maximum(w.sum(0), 1e-6)[..., None]
    mean_rgb[tot < 0.2] = 1.0
    ysec, xsec = section(name, r.cellside)
    iy = min(int(round(ysec / cs)), r.ny - 1)
    ix = min(int(round(xsec / cs)), r.nx - 1)

    fig = plt.figure(figsize=(14, 9.5))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.1])
    ax = [fig.add_subplot(gs[0, i]) for i in range(3)]
    for a, k, t in ((ax[0], k0, 'Initial surface'),
                    (ax[1], -1, 'Final surface')):
        z = r.abs_top[k].T
        im = a.imshow(z, origin='lower', extent=ext, cmap='terrain',
                      vmin=min(z.min(), -50), vmax=max(z.max(), 50),
                      aspect='equal')
        a.contour(xk, yk, z, [r.sea[k]], colors='k', linewidths=1.2)
        a.set_title(f'{t} (t = {r.time[k]:g} ka, sea {r.sea[k]:g} m)')
        fig.colorbar(im, ax=a, shrink=0.8, label='m')
    im = ax[2].imshow(tot.T, origin='lower', extent=ext, cmap='viridis',
                      aspect='equal')
    ax[2].contour(xk, yk, tot.T, [-1], colors='r', linewidths=0.8)
    ax[2].set_title('Net deposit thickness (red: >1 m net erosion)')
    fig.colorbar(im, ax=ax[2], shrink=0.8, label='m')
    for a in ax:
        a.axhline(ysec, color='w', lw=0.8, ls='--')
        a.axvline(xsec, color='w', lw=0.8, ls='--')

    a = fig.add_subplot(gs[1, 0])
    if r.toc is not None:  # Organic matter: TOC instead of composition
        toc = (r.toc[k0 + 1:] * w).sum(0) / np.maximum(w.sum(0), 1e-6)
        toc = np.ma.masked_where(tot < 0.2, toc)
        im = a.imshow(toc.T, origin='lower', extent=ext, cmap='YlOrBr',
                      vmin=0, vmax=max(float(np.percentile(
                          toc.compressed(), 99)), 1.0) if toc.count()
                      else 1.0, aspect='equal')
        a.set_title('Deposit TOC (thickness-weighted)')
        fig.colorbar(im, ax=a, shrink=0.8, label='wt %')
    elif r.bs_subs is not None and len(r.bs_subs):  # Backstripping
        im = a.imshow(r.bs_subs[-1].T, origin='lower', extent=ext,
                      cmap='magma_r', aspect='equal')
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='c',
                  linewidths=1.0)
        a.set_title('Backstripped tectonic subsidence (water-loaded)')
        fig.colorbar(im, ax=a, shrink=0.8, label='m, positive down')
    elif r.cement is not None and len(r.cement):  # Cementation
        th = np.clip(r.thickness(), 0, None)
        cf = (r.cement * th).sum(0) / np.maximum(th.sum(0), 1e-6)
        cf = np.ma.masked_where(th.sum(0) < 0.2, cf)
        im = a.imshow(cf.T, origin='lower', extent=ext, cmap='copper_r',
                      vmin=0, vmax=1, aspect='equal')
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='c',
                  linewidths=1.0)
        a.set_title('Cemented part of the deposit at the end')
        fig.colorbar(im, ax=a, shrink=0.8, label='0-1')
    elif r.unit is not None:  # Bedrock units: the geological map
        u = r.unit[-1]
        n = int(r.unit.max()) + 1
        im = a.imshow(u.T, origin='lower', extent=ext, aspect='equal',
                      cmap=plt.get_cmap('tab10', n), vmin=-0.5,
                      vmax=n - 0.5)
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='k',
                  linewidths=1.0)
        a.set_title('Bedrock unit at the end (0: below all)')
        fig.colorbar(im, ax=a, shrink=0.8, ticks=range(n), label='unit')
    else:
        a.imshow(np.transpose(mean_rgb, (1, 0, 2)), origin='lower',
                 extent=ext, aspect='equal')
        a.set_title('Deposit composition (thickness-weighted)')
        a.legend(handles=[Patch(color=TYPE_COLORS.get(n, (0.6, 0.6, 0.6)),
                                label=n) for n in r.names],
                 loc='upper right', fontsize=7)
    a = fig.add_subplot(gs[1, 1:])
    _section(a, r, rgb, xk, r.surf[:, :, iy], rgb[:, :, iy],
             f'West-east section at y = {ysec:g} km')
    a = fig.add_subplot(gs[2, :])
    _section(a, r, rgb, yk, r.surf[:, ix, :], rgb[:, ix, :],
             f'South-north section at x = {xsec:g} km')
    title = open(os.path.join(HERE, name, 'run.toml')).readline()[2:].strip()
    fig.suptitle(f'{name}: {title}', fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _section(a, r, rgb, d, surf, col, title):
    from matplotlib.collections import PolyCollection
    n = surf.shape[0]
    # All pieces in one collection: added one by one, each would make the
    # figure work out its limits again
    quads, colours = [], []
    for k in range(n - 1):
        lo, hi = surf[k], surf[k + 1]
        thin = hi - lo < 0.01
        for j in np.nonzero(~(thin[:-1] & thin[1:]))[0]:
            quads.append([(d[j], lo[j]), (d[j + 1], lo[j + 1]),
                          (d[j + 1], hi[j + 1]), (d[j], hi[j])])
            colours.append(np.clip(col[k, j], 0, 1))
    if quads:
        a.add_collection(PolyCollection(quads, facecolors=colours,
                                        linewidths=0, zorder=1))
    a.fill_between(d, surf[0], surf[0].min() - 10, color='0.85', lw=0)
    for k in range(0, n, 5):
        a.plot(d, surf[k], color='k', lw=0.3)
    a.plot(d, surf[-1], color='k', lw=1)
    lo, hi = surf[0].min() - 10, surf.max()
    if lo - 0.2 * (hi - lo) < r.sea[-1] < hi + 0.2 * (hi - lo):
        a.axhline(r.sea[-1], color='b', lw=0.8, ls='--')
        title += ' (blue: final sea level)'
    a.set_ylim(lo, hi + 0.05 * (hi - lo))
    a.set_xlim(d[0], d[-1])
    a.set_xlabel('km')
    a.set_ylabel('m')
    a.set_title(title + ' (time lines every 5 steps)')


# ------------------------------------------------------------- provenance

SOURCE_COLORS = [(0.55, 0.55, 0.55), (0.15, 0.45, 0.85), (0.85, 0.35, 0.15),
                 (0.20, 0.65, 0.30), (0.75, 0.25, 0.70), (0.95, 0.75, 0.15),
                 (0.40, 0.80, 0.85), (0.50, 0.30, 0.10)]


def source_colours(r, k_from=1):
    """RGB of each deposit layer from the parts of its sources"""
    cols = np.array([SOURCE_COLORS[i % len(SOURCE_COLORS)]
                     for i in range(len(r.sources))])
    f = r.prov[k_from:]
    s = f.sum(axis=1, keepdims=True)
    f = np.where(s > 0, f / np.where(s > 0, s, 1), 0)
    return np.einsum('kixy,ic->kxyc', f, cols)


def provenance_report(r, name, folder, path):
    """Sources of the deposit: map and sections coloured by source, and
    the source logs of the synthetic wells"""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    cs = r.cellside / 1000
    ext = [0, r.nx * cs, 0, r.ny * cs]
    xk, yk = np.arange(r.nx) * cs, np.arange(r.ny) * cs
    th = np.clip(r.thickness(), 0, None)
    tot = th.sum(0)
    rgb = source_colours(r)
    mean = (rgb * th[..., None]).sum(0) / np.maximum(tot, 1e-6)[..., None]
    mean[tot < 0.2] = 1.0
    wells = [read_las(p) for p in sorted(glob.glob(os.path.join(folder,
                                                                '*.las')))]
    print('  provenance (thickness-weighted parts of the deposit)')
    for i, t in enumerate(r.sources):
        part = (th * r.prov[1:, i]).sum(0) / np.maximum(tot, 1e-6)
        big = tot > 1
        main = (part > 0.5) & big
        print(f'    {t:12s} main source over {main.sum() * cs * cs:.1f} km2'
              + (f', max part {part[big].max():.2f}' if big.any() else ''))
    for well, x, y, c in wells:
        keys = [k for k in c if isinstance(c[k], np.ndarray) and
                k.startswith('PROV_')]
        ok = np.isfinite(c['VP'])
        if not keys or not ok.any():
            continue
        s = sum(c[k][ok] for k in keys)
        print(f'    well {well}: {c["BASE"]:.1f} m; ' + ', '.join(
            f'{k[5:].lower()} {np.mean(c[k][ok]) * 100:.0f} %'
            for k in keys) + f' (curves sum to 1 within '
            f'{np.abs(s - 1).max():.1e})')

    ysec, xsec = section(name, r.cellside)
    iy = min(int(round(ysec / cs)), r.ny - 1)
    ix = min(int(round(xsec / cs)), r.nx - 1)
    fig = plt.figure(figsize=(14, 9.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1])
    a = fig.add_subplot(gs[0, 0])
    a.imshow(np.transpose(mean, (1, 0, 2)), origin='lower', extent=ext,
             aspect='equal')
    a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='k',
              linewidths=1.0)
    a.axhline(ysec, color='k', lw=0.8, ls='--')
    a.axvline(xsec, color='k', lw=0.8, ls='--')
    for well, x, y, c in wells:
        a.plot(x / 1000, y / 1000, 'm^', ms=7)
        a.text(x / 1000, y / 1000, ' ' + well, color='m', fontsize=7)
    a.set_title('Source of the deposit (thickness-weighted)')
    a.legend(handles=[Patch(color=SOURCE_COLORS[i % len(SOURCE_COLORS)],
                            label=t) for i, t in enumerate(r.sources)],
             loc='upper right', fontsize=7)
    a = fig.add_subplot(gs[0, 1:])
    _section(a, r, rgb, xk, r.surf[:, :, iy], rgb[:, :, iy],
             f'West-east section at y = {ysec:g} km, coloured by source')
    a = fig.add_subplot(gs[1, :2])
    _section(a, r, rgb, yk, r.surf[:, ix, :], rgb[:, ix, :],
             f'South-north section at x = {xsec:g} km, coloured by source')
    a = fig.add_subplot(gs[1, 2])
    for j, (well, x, y, c) in enumerate(wells):
        keys = [k for k in c if isinstance(c[k], np.ndarray) and
                k.startswith('PROV_')]
        ok = np.isfinite(c['VP'])
        left = np.full(ok.sum(), float(j))
        for k in keys:
            i = r.sources.index(k[5:].lower()) if k[5:].lower() in \
                r.sources else 0
            a.fill_betweenx(c['DEPT'][ok], left, left + c[k][ok] * 0.9,
                            color=SOURCE_COLORS[i % len(SOURCE_COLORS)],
                            step='mid', lw=0)
            left = left + c[k][ok] * 0.9
        a.text(j + 0.45, 0, well, ha='center', va='bottom', fontsize=8)
    a.invert_yaxis()
    a.set_xticks([])
    a.set_ylabel('depth below the final surface (m)')
    a.set_title('Source logs of the wells (PROV_ curves)')
    title = open(os.path.join(HERE, name, 'run.toml')).readline()[2:].strip()
    fig.suptitle(f'{name}: {title}', fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------- facies

FACIES_COLORS = [(0.95, 0.75, 0.10), (0.55, 0.75, 0.35), (0.95, 0.50, 0.15),
                 (0.70, 0.60, 0.45), (0.85, 0.25, 0.20), (0.45, 0.50, 0.60),
                 (0.40, 0.75, 0.85), (0.60, 0.35, 0.70), (0.30, 0.55, 0.30),
                 (0.80, 0.80, 0.80)]


def facies_classes(name):
    """[[facies]] tables of the run file of an example"""
    import tomllib
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        t = tomllib.load(f).get('facies', [])
    return [t] if isinstance(t, dict) else t


def facies_class(classes, frac, depth, thick):
    """Class (from 1; 0: none) of deposits with the parts frac (nsed, ...)
    of the grain classes, water depth and thickness"""
    out = np.zeros(depth.shape, int)
    for i, c in reversed(list(enumerate(classes))):
        ok = np.ones(depth.shape, bool)
        if 'water_depth' in c:
            ok &= (depth >= c['water_depth'][0]) & \
                (depth <= c['water_depth'][1])
        if 'thickness' in c:
            ok &= (thick >= c['thickness'][0]) & (thick <= c['thickness'][1])
        if 'fraction' in c:
            f = sum(frac[k - 1] for k in c['sediments'])
            ok &= (f >= c['fraction'][0]) & (f <= c['fraction'][1])
        out[ok] = i + 1
    return out


def net_bodies(surf, net):
    """Join net layers (net (n-1, nx, ny); layer k between surf[k] and
    surf[k + 1]) as STDSA does: up a column across empty layers, and
    across neighbouring columns where they overlap in elevation. Return
    the volume per node of each body (m), largest first, and the body
    (rank from 1; 0: not net) of every layer"""
    lo, hi = surf[:-1], surf[1:]
    full = hi - lo > 1e-4
    net = net & full
    nk, nx, ny = net.shape
    parent = list(range(nk * nx * ny))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def unite(a, b):
        a, b = find(a), find(b)
        if a != b:
            parent[max(a, b)] = min(a, b)

    # Net layers of every column: (cell, base, top), lists being much
    # faster to walk than arrays
    columns = []
    for x in range(nx):
        for y in range(ny):
            ks = np.nonzero(full[:, x, y])[0]
            cells = (ks * nx + x) * ny + y
            on = net[ks, x, y]
            for i in np.nonzero(on[:-1] & on[1:])[0].tolist():
                unite(int(cells[i]), int(cells[i + 1]))
            ks = ks[on]
            columns.append((cells[on].tolist(), lo[ks, x, y].tolist(),
                            hi[ks, x, y].tolist()))
    for x in range(nx):
        for y in range(ny):
            ca, la, ha = columns[x * ny + y]
            for x2, y2 in ((x + 1, y), (x, y + 1)):
                if x2 >= nx or y2 >= ny:
                    continue
                cb, lb, hb = columns[x2 * ny + y2]
                i = j = 0
                while i < len(ca) and j < len(cb):
                    if min(ha[i], hb[j]) > max(la[i], lb[j]):
                        unite(ca[i], cb[j])
                    if ha[i] < hb[j]:
                        i += 1
                    else:
                        j += 1
    cells = np.nonzero(net.ravel())[0]
    roots = np.array([find(c) for c in cells])
    th = (hi - lo).ravel()[cells]
    ids, inv = np.unique(roots, return_inverse=True)
    vol = np.bincount(inv, th)
    order = np.argsort(-vol, kind='stable')
    rank = np.empty(len(ids), int)
    rank[order] = np.arange(1, len(ids) + 1)
    body = np.zeros(nk * nx * ny, int)
    body[cells] = rank[inv]
    return vol[order], body.reshape(nk, nx, ny)


def facies_report(r, name, folder, path):
    """Facies of the deposit: the classes checked from the grain fractions
    and water depths, net-to-gross and the net bodies checked by a second
    count, maps, sections by facies and by body, and the facies logs of
    the synthetic wells"""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    classes = facies_classes(name)
    names = [c['name'] for c in classes]
    isnet = np.array([False] + [bool(c.get('net', False)) for c in classes])
    cs = r.cellside / 1000
    area = r.cellside ** 2
    ext = [0, r.nx * cs, 0, r.ny * cs]
    xk, yk = np.arange(r.nx) * cs, np.arange(r.ny) * cs
    th = np.clip(r.thickness(), 0, None)
    fac = r.facies[1:].round().astype(int)            # (n-1, nx, ny)

    # Classes again from the SED maps, water depth and the rise of the
    # surface in the step (the thickness of the step's deposit)
    same = total = 0
    for k in range(1, len(r.steps)):
        dep = fac[k - 1] > 0
        if not dep.any():
            continue
        depth = r.sea[k] - r.abs_top[k]
        rise = r.steps[k]['top'] - r.steps[k - 1]['top']
        c = facies_class(classes, r.frac[k], depth, rise)
        same += (c[dep] == fac[k - 1][dep]).sum()
        total += dep.sum()
    gross = th.sum()
    vols = [(th * (fac == i)).sum() for i in range(len(classes) + 1)]
    netv = sum(v for i, v in enumerate(vols) if isnet[i])
    print('  facies (thickness-weighted, from the FACIES maps of each step)')
    for i, v in enumerate(vols):
        if i == 0 and v <= 0:
            continue
        print(f'    {"(none)" if i == 0 else names[i - 1]:20s} '
              f'{v * area / 1e9:.4f} km3  {v / max(gross, 1e-9):.3f}'
              + ('  net' if isnet[i] else ''))
    print(f'    classes again from the SED maps and water depth: '
          f'{same / max(total, 1) * 100:.1f} % of {total} deposits agree '
          '(SED is the top layer of the step, the class is of all the '
          'layers it added)')
    netmap = (th * isnet[fac]).sum(0)
    print(f'    net from the FACIES maps {netv * area / 1e9:.4f} km3, '
          f'net-to-gross {netv / max(gross, 1e-9):.3f}; NET_THICKNESS '
          f'{r.net.sum() * area / 1e9:.4f} km3: within '
          f'{abs(netv - r.net.sum()) / max(r.net.sum(), 1e-9) * 100:.1f} % '
          '(nodes cut and filled within a step differ)')
    vol, body = net_bodies(r.surf, isnet[fac])
    if len(vol):
        print(f'    net bodies counted again: {len(vol)}, the largest '
              f'{vol[0] * area / 1e9:.4f} km3 ({vol[0] / vol.sum():.3f} of '
              'the net)')
    if r.body is not None:
        same_body = ((body == 1) == (r.body == 1))[th > 1e-4].mean()
        print(f'    largest body: same layers as NET_BODY at '
              f'{same_body * 100:.1f} % of the layers')
    wells = [read_las(p) for p in sorted(glob.glob(os.path.join(folder,
                                                                '*.las')))]
    for well, x, y, c in wells:
        if 'FACIES' not in c:
            continue
        ok = np.isfinite(c['VP'])
        f = c['FACIES'][ok].round().astype(int)
        parts = [(names[i - 1], (f == i).mean()) for i in range(1,
                                                                 len(names) + 1)]
        print(f'    well {well}: {c["BASE"]:.1f} m; ' + ', '.join(
            f'{n} {p * 100:.0f} %' for n, p in parts if p > 0))

    colours = np.array([(1.0, 1.0, 1.0)] + [FACIES_COLORS[i % len(
        FACIES_COLORS)] for i in range(len(names))])
    ysec, xsec = section(name, r.cellside)
    iy = min(int(round(ysec / cs)), r.ny - 1)
    fig = plt.figure(figsize=(14, 12))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 0.8, 0.8])
    for j, (m, t, cmap) in enumerate((
            (r.ntg, 'Net-to-gross (NET_TO_GROSS)', 'YlOrBr'),
            (r.connected, 'Part of the net in the largest body '
             '(CONNECTED_FRACTION)', 'viridis'))):
        a = fig.add_subplot(gs[0, j])
        im = a.imshow(np.where(th.sum(0) > 0.2, m, np.nan).T, origin='lower',
                      extent=ext, aspect='equal', cmap=cmap, vmin=0, vmax=1)
        fig.colorbar(im, ax=a, shrink=0.8)
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='b',
                  linewidths=1.0)
        a.axhline(ysec, color='k', lw=0.8, ls='--')
        for well, x, y, c in wells:
            a.plot(x / 1000, y / 1000, 'm^', ms=7)
            a.text(x / 1000, y / 1000, ' ' + well, color='m', fontsize=7)
        a.set_title(t, fontsize=10)
    a = fig.add_subplot(gs[0, 2])
    for j, (well, x, y, c) in enumerate(wells):
        if 'FACIES' not in c:
            continue
        ok = np.isfinite(c['VP'])
        f = c['FACIES'][ok].round().astype(int)
        d = c['DEPT'][ok]
        for i in range(1, len(names) + 1):
            a.fill_betweenx(d, j, j + 0.8, where=f == i, color=colours[i],
                            step='mid', lw=0)
        a.text(j + 0.4, 0, well, ha='center', va='bottom', fontsize=8)
    a.invert_yaxis()
    a.set_xticks([])
    a.set_ylabel('depth below the final surface (m)')
    a.set_title('Facies logs of the wells (FACIES curves)', fontsize=10)
    a = fig.add_subplot(gs[1, :])
    col = colours[fac]
    _section(a, r, None, xk, r.surf[:, :, iy], col[:, :, iy],
             f'West-east section at y = {ysec:g} km, coloured by facies')
    a.legend(handles=[Patch(color=colours[i + 1], label=n + (' (net)' if
                                                            isnet[i + 1]
                                                            else ''))
                      for i, n in enumerate(names)], loc='lower left',
             fontsize=7, ncol=3)
    a = fig.add_subplot(gs[2, :])
    b = r.body if r.body is not None else body
    bc = np.where((b == 1)[..., None], np.array([0.85, 0.15, 0.15]),
                  np.where((b > 1)[..., None], np.array([0.95, 0.70, 0.30]),
                           np.array([0.85, 0.85, 0.85])))
    _section(a, r, None, xk, r.surf[:, :, iy], bc[:, :, iy],
             f'West-east section at y = {ysec:g} km: the largest net body '
             '(red), other net bodies (orange)')
    title = open(os.path.join(HERE, name, 'run.toml')).readline()[2:].strip()
    fig.suptitle(f'{name}: {title}', fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------- synthetics

def read_segy(path):
    """Traces (n, ns), sample interval (ms), and per trace (inline,
    crossline, cdp x, cdp y, elevation) of a SEG-Y file written by STDSA"""
    with open(path, 'rb') as f:
        b = f.read()
    dt = struct.unpack('>H', b[3216:3218])[0] / 1000.0
    ns = struct.unpack('>H', b[3220:3222])[0]
    size = 240 + 4 * ns
    n = (len(b) - 3600) // size
    tr = np.zeros((n, ns), np.float32)
    head = []
    for k in range(n):
        o = 3600 + k * size
        h = b[o:o + 240]
        il, xl = struct.unpack('>ii', h[188:196])
        x, y = struct.unpack('>ii', h[180:188])
        elev = struct.unpack('>i', h[44:48])[0]
        head.append((il, xl, x / 100, y / 100, elev / 100))
        tr[k] = np.frombuffer(b, '>f4', ns, o + 240)
    return tr, dt, np.array(head)


def read_las(path):
    """Well name, x, y and the curves (name -> array; null as NaN) with
    the other values of the ~Well section (name -> number)"""
    well, x, y, names, rows = '', 0.0, 0.0, [], []
    params = {}
    section = ''
    with open(path) as f:
        for line in f:
            if line.startswith('~'):
                section = line[1].upper()
                continue
            if section == 'W':
                key = line.split('.')[0].strip()
                val = line[line.index('.') + 1:line.rindex(':')].split(
                    None, 1)[-1].strip()
                if key == 'WELL':
                    well = val
                elif key == 'X':
                    x = float(val)
                elif key == 'Y':
                    y = float(val)
                elif key not in ('STRT', 'STOP', 'STEP', 'NULL'):
                    params[key] = float(val)
            elif section == 'C':
                names.append(line.split('.')[0].strip())
            elif section == 'A' and line.strip():
                rows.append([float(v) for v in line.split()])
    a = np.array(rows).reshape(-1, len(names))
    a[a == -999.25] = np.nan
    curves = {n: a[:, i] for i, n in enumerate(names)}
    curves.update(params)                          # BASE, TBASE, DATUM, SEA
    return well, x, y, curves


def ricker(t, f):
    a = (np.pi * f * t) ** 2
    return np.where(a > 40, 0.0, (1 - 2 * a) * np.exp(-a))


def rock(phi, vm, rhom, vf=1500.0, rhof=1030.0):
    """Velocity of the synthetics (Raymer-Hunt-Gardner, Wood, slowness
    interpolated between porosities 0.37 and 0.47)"""
    def raymer(p):
        return (1 - p) ** 2 * vm + p * vf

    def wood(p):
        rho = p * rhof + (1 - p) * rhom
        comp = p / (rhof * vf * vf) + (1 - p) / (rhom * vm * vm)
        return np.sqrt(1 / (rho * comp))
    if phi <= 0.37:
        return raymer(phi)
    if phi >= 0.47:
        return wood(phi)
    a = (phi - 0.37) / 0.10
    return 1 / ((1 - a) / raymer(0.37) + a / wood(0.47))


def check_well(c, run, trace, dt):
    """Check a synthetic well against the rock physics and the trace:
    velocity and density made again from its porosity and fractions
    (largest relative difference), and the trace made again from its
    impedance blocks (correlation with the SEG-Y trace)"""
    import tomllib
    sy = tomllib.loads(run)['synthetic']
    seds = sorted(k for k in c if k.startswith('SED') and k[3:].isdigit())
    n = len(seds)

    def per(key, d):
        v = sy.get(key, d)
        return np.array(v if isinstance(v, list) else [v] * n, float)
    vm, rhom = per('matrix_velocity', 0), per('grain_density', 2650)
    vf, rhof = sy.get('fluid_velocity', 1500), sy.get('fluid_density', 1030)
    ib = sy.get('basement_velocity', 4500) * sy.get('basement_density', 2600)
    f = sy['frequency']
    ok = np.isfinite(c['VP'])
    if not ok.any():
        return np.nan, np.nan
    fr = np.array([c[k][ok] for k in seds])
    fr = fr / fr.sum(0)
    phi = c['PHI'][ok]
    vmat = 1 / (fr / vm[:, None]).sum(0)
    rm = (fr * rhom[:, None]).sum(0)
    v = np.array([rock(p, a, b, vf, rhof) for p, a, b in zip(phi, vmat, rm)])
    rho = phi * rhof + (1 - phi) * rm
    err = max(np.max(np.abs(v / c['VP'][ok] - 1)),
              np.max(np.abs(rho / c['RHOB'][ok] - 1)))
    # Impedance blocks: an interface half a step above the first sample
    # of a new value; the sea above, the basement below
    ai = c['AI'][ok] * 1e3
    tw = c['TWT'][ok] * 1e-3
    above = rhof * vf if c['SEA'] > c['ELEV'][0] else ai[0]
    st, sr = [], []
    for i in range(len(ai)):
        if ai[i] != above:
            t = tw[i] if i == 0 else 0.5 * (tw[i - 1] + tw[i])
            st.append(t)
            sr.append((ai[i] - above) / (ai[i] + above))
            above = ai[i]
    st.append(c['TBASE'] * 1e-3)
    sr.append((ib - above) / (ib + above))
    st, sr = np.array(st), np.array(sr)
    tt = np.arange(trace.size) * dt * 1e-3
    win = (tt > tw[0] - 0.01) & (tt < c['TBASE'] * 1e-3 + 0.01)
    own = (sr[None, :] * ricker(tt[win, None] - st[None, :], f)).sum(1)
    return err, float(np.corrcoef(own, trace[win])[0, 1])


def seismic_report(r, name, folder, path):
    """Check the synthetic seismic and wells of a run and draw them"""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    run = open(os.path.join(HERE, name, 'run.toml')).read()
    freq = float(run.split('frequency =')[1].split()[0])
    lines = {os.path.basename(p)[:-4]: read_segy(p)
             for p in sorted(glob.glob(os.path.join(folder, '*.sgy')))
             if not p[:-4].endswith(MIGRATION_SUFFIXES)}
    wells = [read_las(p) for p in sorted(glob.glob(os.path.join(folder,
                                                                '*.las')))]
    cs = r.cellside
    print('  synthetic seismic (Ricker {:g} Hz)'.format(freq))
    for k, (tr, dt, hd) in lines.items():
        print(f'    {k:18s} {tr.shape[0]} traces x {tr.shape[1]} samples '
              f'of {dt:g} ms, peak amplitude {np.abs(tr).max():.3f}')
    dip = lines[next((k for k in lines if 'dip' in k), next(iter(lines)))]
    for well, x, y, c in wells:
        ok = np.isfinite(c['VP'])
        h, t0, t1 = c['BASE'], c['TWT'][0], c['TBASE']
        vint = 2 * h / ((t1 - t0) * 1e-3) if t1 > t0 else np.nan
        sand = np.nanmean(c['SED2'][ok]) if ok.any() else np.nan
        # Same trace in the SEG-Y line (by its coordinates)
        tr, dt, hd = dip
        j = np.argmin(np.hypot(hd[:, 2] - x, hd[:, 3] - y))
        trace = tr[j]
        tt = np.arange(trace.size) * dt
        seis = np.interp(c['TWT'], tt, trace)
        tie = np.corrcoef(seis, c['SYN'])[0, 1]
        rock_err, rec = check_well(c, run, trace, dt)
        print(f'    well {well}: {h:.1f} m of deposit in {t1 - t0:.1f} ms '
              f'(mean velocity {vint:.0f} m/s), porosity '
              f'{np.nanmax(c["PHI"]):.2f} to {np.nanmin(c["PHI"]):.2f}, '
              f'sand {sand * 100:.0f} %, top Vp {c["VP"][0]:.0f} m/s; '
              f'tie SEG-Y/LAS r = {tie:.4f}; from the logs: velocity and '
              f'density within {rock_err * 100:.4f} %, trace r = {rec:.3f}')

    fig = plt.figure(figsize=(15, 11))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.15])
    ysec = section(name, r.cellside)[0]
    iy = min(int(round(ysec * 1000 / cs)), r.ny - 1)
    xk = np.arange(r.nx) * cs / 1000
    a = fig.add_subplot(gs[0, :])
    _section(a, r, colours(r), xk, r.surf[:, :, iy], colours(r)[:, :, iy],
             f'Geological dip section at y = {ysec:g} km')
    for well, x, y, c in wells:
        a.axvline(x / 1000, color='m', lw=1)
        a.text(x / 1000, a.get_ylim()[0], ' ' + well, color='m',
               fontsize=8, ha='left', va='bottom')
    flat = {k: v for k, v in lines.items()
            if min(np.unique(v[2][:, 0]).size, np.unique(v[2][:, 1]).size)
            == 1}  # 2-D lines only
    for row, (k, (tr, dt, hd)) in zip((1, 2), flat.items()):
        if row == 2:
            a = fig.add_subplot(gs[2, :2])
        else:
            a = fig.add_subplot(gs[1, :])
        along = hd[:, 2] if np.ptp(hd[:, 2]) > np.ptp(hd[:, 3]) else hd[:, 3]
        along = along / 1000
        v = np.percentile(np.abs(tr), 99.5)
        busy = np.nonzero(np.abs(tr).max(0) > 0.02 * v)[0]
        t0 = max(busy[0] - 10, 0) * dt
        t1 = min(busy[-1] + 10, tr.shape[1] - 1) * dt
        a.imshow(tr.T, aspect='auto', cmap='seismic', vmin=-v, vmax=v,
                 extent=[along[0], along[-1], tr.shape[1] * dt, 0])
        a.set_ylim(t1, t0)
        a.set_ylabel('two-way time (ms)')
        a.set_xlabel('km')
        a.set_title(f'Synthetic seismic: {k} (Ricker {freq:g} Hz; red: '
                    'impedance increase)')
        if row == 1:
            for well, x, y, c in wells:
                a.axvline(x / 1000, color='m', lw=0.8)
    # Logs of the deepest well against the trace
    well, x, y, c = max(wells, key=lambda w: np.nanmax(w[3]['DEPT']))
    tr, dt, hd = dip
    j = np.argmin(np.hypot(hd[:, 2] - x, hd[:, 3] - y))
    tt = np.arange(tr.shape[1]) * dt
    ok = np.isfinite(c['VP'])
    a = fig.add_subplot(gs[2, 2])
    a.plot(c['VP'][ok], c['TWT'][ok], 'k', lw=1, label='Vp (m/s)')
    a.plot(c['RHOB'][ok], c['TWT'][ok], 'g', lw=1, label='density (kg/m3)')
    a.set_ylim(c['TWT'][ok][-1] + 5, c['TWT'][0] - 5)
    a.set_ylabel('two-way time (ms)')
    a.legend(fontsize=7, loc='lower left')
    a.set_title(f'{well}: logs')
    b = fig.add_subplot(gs[2, 3], sharey=a)
    sand = c['SED2'][ok] + c['SED1'][ok]
    b.fill_betweenx(c['TWT'][ok], 0, sand, color=TYPE_COLORS['sand'],
                    step='mid', label='sand + gravel fraction')
    b.plot(tr[j] / max(np.abs(tr[j]).max(), 1e-9) * 0.5 + 0.5, tt, 'b',
           lw=1, label='trace (SEG-Y)')
    b.plot(c['SYN'] / max(np.abs(tr[j]).max(), 1e-9) * 0.5 + 0.5,
           c['TWT'], 'r:', lw=1.5, label='SYN (LAS)')
    b.set_xlim(0, 1)
    b.legend(fontsize=7, loc='lower left')
    b.set_title(f'{well}: lithology and synthetic')
    title = open(os.path.join(HERE, name, 'run.toml')).readline()[2:].strip()
    fig.suptitle(f'{name}: {title}', fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    if any(k.endswith('_depth') for k in
           (os.path.basename(p)[:-4] for p in
            glob.glob(os.path.join(folder, '*.sgy')))):
        migration_report(name, folder, run,
                         os.path.join(folder, 'depth_imaging.png'))


MIGRATION_SUFFIXES = ('_zero_offset', '_depth', '_velocity')


def migration_report(name, folder, run, path):
    """Check the zero-offset sections and PSPI depth migrations
    ([[seismic]] depth_migration) and draw the 2-D lines: time
    (convolution), zero-offset time, depth image over the true top of the
    basement, and the velocities in depth"""
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    sy = tomllib.loads(run)['synthetic']
    vb = sy.get('basement_velocity', 4500)
    f = sy['frequency']
    stems = sorted(p[:-10] for p in os.listdir(folder)
                   if p.endswith('_depth.sgy'))
    print('  depth migration (PSPI)')
    panels = []
    for stem in stems:
        conv, dt, hd = read_segy(os.path.join(folder, stem + '.sgy'))
        zo, _, _ = read_segy(os.path.join(folder, stem + '_zero_offset.sgy'))
        im, dz, _ = read_segy(os.path.join(folder, stem + '_depth.sgy'))
        vel, _, _ = read_segy(os.path.join(folder, stem + '_velocity.sgy'))
        live = conv.std(1) > 0
        r = [np.corrcoef(a, b)[0, 1] for a, b in zip(conv[live], zo[live])]
        # True top of the basement and its two-way time, from the
        # velocities; the sea floor: below the last sample of water
        base = np.array([np.argmax(np.abs(v - vb) < 0.5) for v in vel])
        tbase = np.array([2 * dz * np.sum(1 / v[:k]) * 1e3
                          for v, k in zip(vel, base)])
        water = sy.get('fluid_velocity', 1500)
        floor = np.array([len(v) - np.argmax(np.abs(v[::-1] - water) < 0.5)
                          if (np.abs(v - water) < 0.5).any() else 0
                          for v in vel])
        thick = (base - floor) * dz
        # Pick of the basement in the image within two samples of its depth
        err = []
        for t, k, h in zip(im, base, thick):
            if h < 0.25 * 2000 / f:
                continue  # thinner than a quarter wavelength: interferes
            w = slice(max(k - 2, 0), k + 3)
            err.append(abs(np.argmax(np.abs(t[w])) + w.start - k) * dz)
        thick_i = np.argmax(thick)
        thin = thick < 0.1 * thick.max()
        print(f'    {stem:12s} {conv.shape[0]} traces, {im.shape[1]} depth '
              f'samples of {dz:g} m; zero-offset vs convolution trace r = '
              f'{np.median(r):.4f} (median), {np.min(r):.3f} (least)')
        if err:
            print(f'      basement picked in the depth image within '
                  f'{np.mean(err):.2f} m on average (most {np.max(err):.2f} '
                  f'm) where the deposit is thicker than a quarter '
                  f'wavelength ({len(err)} traces)')
        if thin.any():
            print(f'      velocity pull-up: under the thickest deposit '
                  f'({thick[thick_i]:.1f} m) the top of the basement comes '
                  f'{np.mean(tbase[thin]) - tbase[thick_i]:.1f} ms earlier '
                  f'than under the thin deposit, though its depth differs by '
                  f'only {(base[thick_i] - np.mean(base[thin])) * dz:+.1f} m')
        if min(np.unique(hd[:, 0]).size, np.unique(hd[:, 1]).size) == 1:
            panels.append((stem, conv, zo, im, vel, dt, dz, base, hd))
        else:  # A cube: its middle inline
            il = hd[:, 0]
            mid = np.unique(il)[len(np.unique(il)) // 2]
            k = il == mid
            panels.append((f'{stem} inline {int(mid)}', conv[k], zo[k],
                           im[k], vel[k], dt, dz, base[k], hd[k]))
    panels.sort(key=lambda q: ' inline ' in q[0])  # lines, then cubes
    fig, ax = plt.subplots(4, len(panels), figsize=(7 * len(panels), 13),
                           squeeze=False)
    for col, (stem, conv, zo, im, vel, dt, dz, base, hd) in enumerate(panels):
        along = hd[:, 2] if np.ptp(hd[:, 2]) > np.ptp(hd[:, 3]) else hd[:, 3]
        along = along / 1000
        for row, (data, step, what) in enumerate(
                [(conv, dt, 'time: convolution (vertical rays)'),
                 (zo, dt, 'time: zero-offset (exploding reflector)'),
                 (im, dz, 'depth: PSPI migration (line: top of the '
                  'basement)'),
                 (vel, dz, 'depth: interval velocity (m/s)')]):
            a = ax[row, col]
            ext = [along[0], along[-1], data.shape[1] * step, 0]
            if row < 3:
                v = np.percentile(np.abs(data), 99.5)
                a.imshow(data.T, aspect='auto', cmap='seismic', vmin=-v,
                         vmax=v, extent=ext)
            else:
                m = a.imshow(data.T, aspect='auto', cmap='viridis', extent=ext)
                fig.colorbar(m, ax=a, fraction=0.03)
            if row == 2:
                a.plot(along, base * dz, 'k:', lw=1)
            a.set_ylabel('two-way time (ms)' if row < 2 else 'depth below '
                         'the datum (m)')
            a.set_title(f'{stem}: {what}', fontsize=9)
        ax[3, col].set_xlabel('km')
    fig.suptitle(f'{name}: zero-offset modelling and PSPI depth migration '
                 f'(Ricker {f:g} Hz)', fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


# ------------------------------------------------------------- ensembles

# Short names of ensemble parameters for the figures
PARAM_LABELS = {
    'channel[1].sources[1][5]': 'sand supply (m3/s)',
    'tectonics[1].factor': 'subsidence factor (m/ka)',
    'time.sealevel_curve[2][2]': 'sea level at the end (m)',
    'dispersion[1].diffusivity[3]': 'mud diffusivity (m2/ka)',
}


def read_csv(path):
    with open(path) as f:
        rows = [line.rstrip('\n').split(',') for line in f if line.strip()]
    return rows[0], rows[1:]


def ensemble_report(name, folder, path):
    """Print the sensitivity ranking of an ensemble and draw its figure:
    mu* (or the rank correlation) of every measure and parameter, and each
    of the first two measures against its most influential parameter"""
    head, rows = read_csv(os.path.join(folder, 'members.csv'))
    shead, srows = read_csv(os.path.join(folder, 'sensitivity.csv'))
    ok = [r for r in rows if r[1] == 'ok']
    params = [h for h in head[2:] if any(h == s[1] for s in srows)]
    meas = [h for h in head[2 + len(params):]]
    morris = shead[2] == 'mu_star'
    val = {(s[0], s[1]): float(s[2]) for s in srows}
    print(f'  members: {len(rows)} ({len(rows) - len(ok)} failed), '
          f'{"Morris mu* per whole range" if morris else "Spearman rho"}')
    top = {}
    for m in meas:
        order = sorted(params, key=lambda p: -abs(val[(m, p)]))
        top[m] = order
        print(f'  {m:20s} ' + ', '.join(
            f'{PARAM_LABELS.get(p, p)} {val[(m, p)]:.3g}' for p in order))
    col = {h: i for i, h in enumerate(head)}

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 5.2),
                           gridspec_kw={'width_ratios': [1.3, 1, 1]})
    a = ax[0]
    grid = np.array([[abs(val[(m, p)]) for p in params] for m in meas])
    norm = grid / np.maximum(grid.max(axis=1, keepdims=True), 1e-12)
    a.imshow(norm, cmap='Blues', vmin=0, vmax=1, aspect='auto')
    for i in range(len(meas)):
        for j in range(len(params)):
            a.text(j, i, f'{grid[i, j]:.3g}', ha='center', va='center',
                   color='w' if norm[i, j] > 0.6 else 'k', fontsize=9)
    a.set_xticks(range(len(params)))
    a.set_xticklabels([PARAM_LABELS.get(p, p) for p in params],
                      rotation=25, ha='right', fontsize=8)
    a.set_yticks(range(len(meas)))
    a.set_yticklabels(meas, fontsize=8)
    a.set_title(('Morris mu* (measure units per whole range)' if morris else
                 '|Spearman rank correlation|') + '\nshaded per measure')
    for a, m in zip(ax[1:], meas[:2]):
        p, q = top[m][0], top[m][1]
        x = [float(r[col[p]]) for r in ok]
        y = [float(r[col[m]]) for r in ok]
        c = [float(r[col[q]]) for r in ok]
        sc = a.scatter(x, y, c=c, cmap='viridis', s=30, edgecolors='k',
                       linewidths=0.4)
        fig.colorbar(sc, ax=a, label=PARAM_LABELS.get(q, q))
        a.set_xlabel(PARAM_LABELS.get(p, p))
        a.set_ylabel(m)
        a.set_title(f'{m}: most influential parameter')
        a.grid(alpha=0.3)
    fig.suptitle(f'{name}: {len(rows)} members')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def calibration_report(name, folder, path):
    """Print the best member of a calibration and draw its figure: the
    misfit of the members in order, the members in the plane of two
    parameters, and the fit of the best member to each target"""
    head, rows = read_csv(os.path.join(folder, 'members.csv'))
    _, best = read_csv(os.path.join(folder, 'best.csv'))
    col = {h: i for i, h in enumerate(head)}
    member = next(r[1] for r in best if r[0] == 'member')
    misfit = next(r[2] for r in best if r[0] == 'misfit')
    value = {r[1]: float(r[2]) for r in best if r[0] == 'parameter'}
    params = list(value)
    targets = [r[1:] for r in best if r[0] == 'measure' and r[3] != '']
    print(f'  members: {len(rows)}, best {member}, misfit {misfit}')
    for p in params:
        print(f'  {PARAM_LABELS.get(p, p):34s} {value[p]:g}')
    for r in targets:
        print(f'  {r[0]:34s} {r[1]} (observed {r[2]} +- {r[3]})')
    truth = {}
    try:                      # A twin experiment: the values of the truth
        from make_examples import TRUTH_51
        if name.endswith('delta_calibration'):
            truth = {k: float(v) for k, v in
                     (t.split('=') for t in TRUTH_51)}
    except ImportError:
        pass

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 5.2))
    f = np.array([float(r[col['misfit']]) for r in rows])
    a = ax[0]
    a.semilogy(np.arange(1, len(f) + 1), f, 'o', ms=4, color='0.6',
               label='member')
    a.semilogy(np.arange(1, len(f) + 1), np.minimum.accumulate(f), '-',
               color='C3', label='best so far')
    a.set_xlabel('member (run order)')
    a.set_ylabel('misfit (mean of squared residual / sigma)')
    a.set_title('Nelder-Mead search')
    a.legend()
    a.grid(alpha=0.3)
    a = ax[1]
    px, py = params[0], params[-1]
    x = [float(r[col[px]]) for r in rows]
    y = [float(r[col[py]]) for r in rows]
    sc = a.scatter(x, y, c=np.log10(f), cmap='viridis_r', s=30,
                   edgecolors='k', linewidths=0.4)
    a.plot(x, y, '-', color='0.8', lw=0.5, zorder=0)
    fig.colorbar(sc, ax=a, label='log10 misfit')
    a.plot(value[px], value[py], '*', ms=16, color='C3',
           mec='k', label='best')
    if px in truth and py in truth:
        a.plot(truth[px], truth[py], 'P', ms=13, color='w', mec='k',
               label='truth')
    a.set_xlabel(PARAM_LABELS.get(px, px))
    a.set_ylabel(PARAM_LABELS.get(py, py))
    a.set_title('members')
    a.legend()
    a.grid(alpha=0.3)
    a = ax[2]
    res = [(float(r[1]) - float(r[2])) / float(r[3]) for r in targets]
    a.barh(range(len(res)), res, color=['C0' if abs(v) <= 1 else 'C3'
                                        for v in res])
    a.axvline(0, color='k', lw=0.8)
    for v in (-1, 1):
        a.axvline(v, color='0.5', ls='--', lw=0.8)
    a.set_yticks(range(len(res)))
    a.set_yticklabels([r[0] for r in targets], fontsize=8)
    lim = max(1.5, 1.1 * max(abs(v) for v in res))
    a.set_xlim(-lim, lim)
    a.set_xlabel('(model - observed) / sigma')
    a.set_title('fit of the best member')
    a.grid(alpha=0.3, axis='x')
    lines = [f'{PARAM_LABELS.get(p, p)}: {value[p]:.3g}' +
             (f' (truth {truth[p]:g})' if p in truth else '')
             for p in params]
    fig.suptitle(f'{name}: {len(rows)} members; best ' + '; '.join(lines),
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def checkpoint_report(name, folder):
    """List the checkpoints of a run (output/*.ckpt): step, time, the part
    of the result file written up to them and the size of the state;
    checks the header (FILE_FORMATS.md, checkpoint file)"""
    files = sorted((f for f in os.listdir(folder) if f.endswith('.ckpt')),
                   key=lambda f: int(f.rsplit('_', 1)[1].split('.')[0]))
    result = os.path.getsize(os.path.join(folder, 'result.gridb'))
    print(f'  checkpoints: {len(files)}')
    prev = None
    for f in files:
        path = os.path.join(folder, f)
        with open(path, 'rb') as h:
            head = h.read(64)
        magic, version, fp, step, time, rsize, rhash, ssize, shash = \
            struct.unpack('<8sIQidQQQQ', head)
        ok = (magic == b'STDSACKP' and version == 8 and
              os.path.getsize(path) == 64 + ssize and rsize <= result)
        grow = '' if prev is None else f', +{(rsize - prev) / 1048576:.2f} MB'
        prev = rsize
        print(f'    {f:16s} step {step:3d} ({time:g} ka): result written '
              f'{rsize / 1048576:.2f} MB ({rsize / result:.0%}{grow}), '
              f'state {ssize / 1048576:.1f} MB, header '
              f'{"ok" if ok else "BAD"}')


# ------------------------------------------------------- reservoir export

def read_grdecl(path):
    """Keywords of an Eclipse grid file: {name: numpy array} (n*v runs
    expanded; comments and MAPUNITS/GRIDUNIT skipped)"""
    out, name, vals = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.split('--')[0].strip()
            if not line:
                continue
            for tok in line.split():
                if name is None:
                    name, vals = tok, []
                elif tok == '/':
                    if name not in ('MAPUNITS', 'GRIDUNIT'):
                        out[name] = np.array(vals, dtype=float)
                    name = None
                elif name in ('MAPUNITS', 'GRIDUNIT'):
                    continue
                elif '*' in tok:
                    n, v = tok.split('*')
                    vals += [float(v)] * int(n)
                else:
                    try:
                        vals.append(float(tok))
                    except ValueError:             # SPECGRID F
                        pass
    return out


def read_zmap(path):
    """A ZMAP+ grid: (x0, x1, y0, y1, z (nx, ny))"""
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith('!')]
    head = [ln.strip() for ln in lines[:5]]
    null = float(head[1].split(',')[1])
    nr, nc, x0, x1, y0, y1 = [float(v) for v in head[2].split(',')]
    nr, nc = int(nr), int(nc)
    v = np.array(' '.join(lines[5:]).split(), dtype=float)
    z = v.reshape(nc, nr)[:, ::-1]                 # columns from the north
    z[z == null] = np.nan
    return x0, x1, y0, y1, z


def read_cps(path):
    """A CPS-3 grid: (limits, z (nx, ny))"""
    with open(path) as f:
        lines = f.readlines()
    lim = [float(v) for v in lines[2].split()[1:]]
    nr, nc = [int(v) for v in lines[3].split()[1:]]
    v = np.array(' '.join(lines[6:]).split(), dtype=float)
    z = v.reshape(nr, nc)[::-1].T                  # rows from the north
    return lim, z


def export_report(r, name, folder, path):
    """Reservoir export: reads the corner-point grid, the ZMAP+, CPS-3,
    XYZ and CSV files back and compares them with the result: corner
    depths, active cells, porosity (Athy law again from the grain
    fractions and depths), facies, net and sources; draws a section of
    the grid by porosity and by net, and the top horizon of the ZMAP+"""
    import csv
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        run = tomllib.load(f)
    g = read_grdecl(os.path.join(folder, 'model.grdecl'))
    nx, ny, nz = [int(v) for v in g['SPECGRID'][:3]]
    n = len(r.steps) - 1
    area = r.cellside ** 2
    print(f'  corner-point grid: {nx} x {ny} x {nz} cells '
          f'({nx * ny * nz} cells; result {r.nx} x {r.ny}, {n} steps)')
    surf = r.surf                                  # (n+1, nx, ny)

    # Corner depths: the mean of the horizon at the nodes around a corner
    pad = np.pad(surf, ((0, 0), (1, 1), (1, 1)), mode='edge')
    cnt = np.pad(np.ones((r.nx, r.ny)), 1)
    s4 = (pad[:, :-1, :-1] * cnt[:-1, :-1] + pad[:, 1:, :-1] * cnt[1:, :-1] +
          pad[:, :-1, 1:] * cnt[:-1, 1:] + pad[:, 1:, 1:] * cnt[1:, 1:])
    c4 = cnt[:-1, :-1] + cnt[1:, :-1] + cnt[:-1, 1:] + cnt[1:, 1:]
    corner = -s4 / c4                              # (n+1, nx+1, ny+1)
    zc = g['ZCORN'].reshape(nz, 2, ny, 2, nx, 2)   # K, face, J, side, I, e
    worst = 0.0
    neg = 0
    for K in range(nz):
        L = nz - K
        for face, h in ((0, L), (1, L - 1)):
            for side in (0, 1):
                for e in (0, 1):
                    want = corner[h][e:e + nx, side:side + ny].T  # (J, I)
                    worst = max(worst, np.abs(zc[K, face, :, side, :, e] -
                                              want).max())
        neg += int((zc[K, 1] < zc[K, 0] - 1e-3).sum())
    print(f'  ZCORN: corner depths within {worst:.4f} m of the mean of the '
          f'horizons around them; {neg} corners with the base above the top')

    th = np.diff(surf, axis=0)                     # (n, nx, ny)
    def cells(key):                                # (n, nx, ny), layer order
        a = g[key].reshape(nz, ny, nx)[::-1]
        return np.transpose(a, (0, 2, 1))
    act = cells('ACTNUM') > 0
    want = th >= 0.01
    vol = (th * act).sum() * area / 1e9
    print(f'  ACTNUM: {act.sum()} active cells, {(act == want).mean():.2%} '
          f'as layers of 1 cm or more; their volume {vol:.4f} km3 of '
          f'{np.clip(th, 0, None).sum() * area / 1e9:.4f} km3 deposited')
    # Bulk volume of the corner-point cells (corner thicknesses)
    cth = (zc[:, 1] - zc[:, 0]).mean(axis=(2, 4))  # (K, J, I)
    print(f'  corner-point bulk volume {cth.sum() * area / 1e9:.4f} km3')

    # Porosity: Athy law of [compaction] over the layer, from the grain
    # fractions of the step's deposit and its depth below the top
    comp = run['compaction']
    phi0 = np.array(comp['porosity'], float)
    c = np.array(comp['decay_length'], float)
    top = surf[-1]
    phi = np.zeros((n, r.nx, r.ny))
    for L in range(1, n + 1):
        a = np.maximum(top - surf[L], 0)
        b = np.maximum(top - surf[L - 1], 0)
        f = r.frac[L]                              # (nsed, nx, ny)
        num = np.zeros((r.nx, r.ny))
        for i in range(len(phi0)):
            d = np.where(b - a > 1e-6, b - a, 1.0)
            p = np.where(b - a > 1e-6, phi0[i] * c[i] / d *
                         (np.exp(-a / c[i]) - np.exp(-b / c[i])),
                         phi0[i] * np.exp(-a / c[i]))
            num += f[i] * p
        tot = f.sum(axis=0)
        phi[L - 1] = np.where(tot > 0, num / np.where(tot > 0, tot, 1), 0)
    poro = cells('PORO')
    dp = np.abs(poro - phi)[act].max()
    pv = (poro * th * act).sum() * area / 1e9
    print(f'  PORO: within {dp:.5f} of the Athy law again; '
          f'{poro[act].min():.3f} to {poro[act].max():.3f}, pore volume '
          f'{pv:.4f} km3 (mean {pv / vol:.3f})')

    # Facies, net and sources against the result
    fac = cells('FACIES')
    same = (fac[act] == r.facies[1:][act].round()).mean()
    ntg = cells('NTG')
    net = (ntg * th * act).sum() * area / 1e9
    body = cells('NETBODY')
    bsame = (body[act] == np.asarray(r.body)[act]).mean()
    print(f'  FACIES as in the result in {same:.2%} of the active cells; '
          f'NTG: net {net:.4f} km3, net-to-gross {net / vol:.3f}; NETBODY '
          f'as NET_BODY in {bsame:.2%}')
    if r.prov is not None:
        dprov = max(np.abs(cells(f'PROV{t + 1}') - r.prov[1:, t])[act].max()
                    for t in range(len(r.sources)))
        print(f'  PROV1..{len(r.sources)} ({", ".join(r.sources)}) within '
              f'{dprov:.5f} of the PROV_ maps')

    # Horizons: ZMAP+, CPS-3 and XYZ
    stem = os.path.join(folder, 'model')
    dz = dc = 0.0
    for k in range(n + 1):
        _, _, _, _, z = read_zmap(os.path.join(
            stem + '_zmap', f'model_{k:04d}.zmap'))
        dz = max(dz, np.abs(z - surf[k]).max())
        _, z = read_cps(os.path.join(stem + '_cps', f'model_{k:04d}.cps'))
        dc = max(dc, np.abs(z - surf[k]).max())
    x0, x1, y0, y1, ztop = read_zmap(stem + '.zmap')
    xyz = np.loadtxt(stem + '.xyz')
    dx = np.abs(xyz[:, 2] - surf[xyz[:, 3].astype(int),
                                 np.rint(xyz[:, 0] / r.cellside).astype(int),
                                 np.rint(xyz[:, 1] / r.cellside).astype(int)]
                ).max()
    print(f'  horizons ({n + 1}): ZMAP+ within {dz:.5f} m, CPS-3 within '
          f'{dc:.5f} m, XYZ within {dx:.5f} m; model.zmap the top '
          f'({np.abs(ztop - surf[-1]).max():.5f} m), extent {x0:g}-{x1:g} '
          f'x {y0:g}-{y1:g} m')
    with open(stem + '.csv') as f:
        rows = list(csv.DictReader(f))
    tcsv = np.zeros((n, r.nx, r.ny))
    pcsv = np.zeros((n, r.nx, r.ny))
    for row in rows:
        L, ix, iy = int(row['layer']), int(row['ix']), int(row['iy'])
        tcsv[L - 1, ix, iy] = float(row['thickness'])
        pcsv[L - 1, ix, iy] = float(row['porosity'])
    print(f'  CSV: {len(rows)} rows, thickness within '
          f'{np.abs(tcsv - th).max():.5f} m, porosity as PORO within '
          f'{np.abs(pcsv - poro)[act].max():.5f}')

    # Figure: section along the sandy river by porosity and by net, top
    sec_y = section(name, r.cellside)[0]
    jy = int(round(sec_y * 1000 / r.cellside))
    cs = r.cellside / 1000
    xk = np.arange(r.nx + 1) * cs - cs / 2
    fig, axes = plt.subplots(3, 1, figsize=(11, 11))
    for ax, val, title, cmap, lim in (
            (axes[0], poro, 'PORO (Athy porosity at the final depth)',
             'viridis', (0.2, 0.7)),
            (axes[1], ntg + 0.0, 'NTG (net facies: channel and delta-front '
             'sand)', 'YlOrBr', (0, 1))):
        for L in range(n):
            ztop_c = -zc[nz - 1 - L, 0, jy, 0, :, :].reshape(-1)
            zbot_c = -zc[nz - 1 - L, 1, jy, 0, :, :].reshape(-1)
            xs = np.repeat(xk, 2)[1:-1]
            for I in range(r.nx):
                if not act[L, I, jy]:
                    continue
                xx = [xs[2 * I], xs[2 * I + 1], xs[2 * I + 1], xs[2 * I]]
                yy = [ztop_c[2 * I], ztop_c[2 * I + 1], zbot_c[2 * I + 1],
                      zbot_c[2 * I]]
                v = (val[L, I, jy] - lim[0]) / (lim[1] - lim[0])
                ax.fill(xx, yy, color=plt.get_cmap(cmap)(np.clip(v, 0, 1)),
                        lw=0)
        ax.plot(np.arange(r.nx) * cs, surf[0][:, jy], 'k', lw=0.8)
        ax.plot(np.arange(r.nx) * cs, surf[-1][:, jy], 'k', lw=0.8)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(*lim))
        fig.colorbar(sm, ax=ax, shrink=0.8)
        ax.set_title(f'{title}, corner-point cells at y = {sec_y:g} km')
        ax.set_xlabel('x (km)')
        ax.set_ylabel('elevation (m)')
        ax.set_xlim(0.04 * r.cellside, 0.16 * r.cellside)
    im = axes[2].imshow(ztop.T, origin='lower', extent=[x0 / 1000,
                        x1 / 1000, y0 / 1000, y1 / 1000], cmap='terrain')
    axes[2].contour(np.arange(r.nx) * cs, np.arange(r.ny) * cs, ztop.T,
                    [0], colors='k', linewidths=0.8)
    axes[2].axhline(sec_y, color='r', lw=0.8)
    fig.colorbar(im, ax=axes[2], shrink=0.8, label='m')
    axes[2].set_title('model.zmap: top horizon (ZMAP+), shoreline 0 m')
    axes[2].set_xlabel('x (km)')
    axes[2].set_ylabel('y (km)')
    fig.suptitle(f'{name}: reservoir export read back')
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)



def budget_report(r, name, folder, path):
    """Grain-class budget ([budget]): reads budget.csv, checks each row
    (the all column is the sum of the classes), the run totals against the
    table at the end of the log and the sum of the processes against the
    volume of each class in the final layers worked out again from the
    result (layer thicknesses times grain fractions); draws the change of
    every process in each step and the cumulative change of each class"""
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    with open(os.path.join(folder, 'budget.csv')) as f:
        rows = list(csv.reader(f))
    head, rows = rows[0], rows[1:]
    nc = len(head) - 4
    procs = list(dict.fromkeys(row[2] for row in rows))
    nstep = max(int(row[0]) for row in rows)
    d = {p: np.zeros((nstep, nc)) for p in procs}
    worst = 0.0
    for row in rows:
        v = np.array([float(x) for x in row[3:3 + nc]])
        d[row[2]][int(row[0]) - 1] = v
        worst = max(worst, abs(v.sum() - float(row[-1])))
    print(f'  budget.csv: {len(rows)} rows, {nstep} steps, '
          f'{len(procs)} processes ({", ".join(procs)}), {nc} classes; '
          f'all = sum of the classes within {worst:.3f} m3')
    tot = {p: d[p].sum(axis=0) for p in procs}
    # The table at the end of the log
    log = {}
    with open(os.path.join(folder, 'run.log')) as f:
        lines = f.read().splitlines()
    i0 = next(i for i, ln in enumerate(lines)
              if ln.startswith('Budget of the grain classes'))
    for ln in lines[i0 + 1:]:
        if not ln.startswith('  '):
            break
        parts = ln.split()
        log[' '.join(parts[:-nc - 1]).strip('"')] = np.array(
            [float(x) for x in parts[-nc - 1:]])
    diff = max(np.abs(tot[p] * 1e-9 - log[p][:nc]).max() for p in procs)
    print(f'  run totals of budget.csv = the log table within {diff:.1e} '
          f'km3')
    names = (r.names + [f'class {k + 1}' for k in range(nc)])[:nc]
    for p in procs:
        print(f'    {p:20s}' + ''.join(f'{v * 1e-9:9.4f}' for v in tot[p]) +
              f'  ({tot[p].sum() * 1e-9:.4f} km3)')
    allsum = sum(tot.values())
    # Final layers from the result: thickness times grain fractions
    th = np.clip(r.thickness(), 0, None)           # (n-1, nx, ny)
    frac = r.frac[1:]                              # (n-1, nsed, nx, ny)
    g = frac.shape[1] // nc
    fr = frac.reshape(frac.shape[0], nc, g, r.nx, r.ny).sum(axis=2)
    fs = fr.sum(axis=1, keepdims=True)
    fr = np.where(fs > 0, fr / np.where(fs > 0, fs, 1), 0)
    vol = (th[:, None] * fr).sum(axis=(0, 2, 3)) * r.cellside ** 2
    print('  sum of the processes against the final layers of the result '
          '(km3):')
    for k in range(nc):
        print(f'    {names[k]:12s} budget {allsum[k] * 1e-9:8.4f}   layers '
              f'{vol[k] * 1e-9:8.4f}   ({(allsum[k] - vol[k]) * 1e-9:+.4f})')
    print(f'    {"all":12s} budget {allsum.sum() * 1e-9:8.4f}   layers '
          f'{vol.sum() * 1e-9:8.4f}   '
          f'({(allsum.sum() - vol.sum()) / vol.sum() * 100:+.2f} %)')
    # Steps where a process took sediment away
    for p in procs:
        neg = np.nonzero(d[p].sum(axis=1) < -1)[0]
        if neg.size:
            print(f'  {p} took sediment away in {neg.size} step(s): '
                  + ', '.join(str(k + 1) for k in neg[:12]))

    t = r.time[1:]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    for p in procs:
        if np.abs(d[p]).max() > 0:
            ax[0].plot(t, d[p].sum(axis=1) * 1e-6, marker='.', label=p)
    ax[0].axhline(0, color='0.6', lw=0.6)
    ax[0].set_xlabel('time (ka)')
    ax[0].set_ylabel('change in the step (million m$^3$)')
    ax[0].set_title('every grain class, by process')
    ax[0].legend(fontsize=8)
    cum = np.cumsum(sum(d.values()), axis=0) * 1e-9
    for k in range(nc):
        ax[1].plot(t, cum[:, k], label=names[k])
    ax[1].plot(t, cum.sum(axis=1), color='k', lw=1.5, label='all')
    ax2 = ax[1].twinx()
    ax2.plot(r.time, r.sea, color='tab:blue', ls=':', lw=1)
    ax2.set_ylabel('sea level (m, dotted)')
    ax[1].set_xlabel('time (ka)')
    ax[1].set_ylabel('volume above the basement (km$^3$)')
    ax[1].set_title('cumulative change of each class')
    ax[1].legend(fontsize=8, loc='upper left')
    fig.suptitle(f'{name}: grain-class budget')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f'  wrote {os.path.relpath(path, HERE)}')


def read_lines_file(path):
    """Lines of an interpretation file as STDSA reads them: a CSV with a
    header naming x, y and the line, or X Y [Z] rows separated by blank
    lines, > lines or 999 999 rows; returns [(name, [(x, y), ...])]"""
    lines, cur, header = [], None, None
    xs = ('x', 'easting', 'east', 'x_utm', 'xcoord', 'x_coord')
    ys = ('y', 'northing', 'north', 'y_utm', 'ycoord', 'y_coord')
    ns = ('name', 'fault', 'fault_name', 'id', 'line', 'polyline',
          'segment', 'stick')
    first = True
    for raw in open(path):
        t = raw.strip()
        if not t:
            cur = None
            continue
        if t[0] in '#!':
            continue
        if t[0] == '>':
            cur = [t[1:].strip(), []]
            lines.append(cur)
            continue
        f = [v.strip() for v in (t.replace(';', ',').replace('\t', ',')
                                 .split(',') if any(c in t for c in ',;\t')
                                 else t.split())]
        if first:
            first = False
            try:
                float(f[0])
            except ValueError:
                h = [v.lower().strip('"') for v in f]
                header = (next(i for i, v in enumerate(h) if v in xs),
                          next(i for i, v in enumerate(h) if v in ys),
                          next((i for i, v in enumerate(h) if v in ns), -1))
                continue
        if header:
            x, y = float(f[header[0]]), float(f[header[1]])
            n = f[header[2]].strip('"') if header[2] >= 0 else ''
            if cur is None or (header[2] >= 0 and n != cur[0]):
                cur = [n, []]
                lines.append(cur)
        else:
            x, y = float(f[0]), float(f[1])
            if x == 999.0 and y == 999.0:
                cur = None
                continue
            if cur is None:
                cur = ['', []]
                lines.append(cur)
        if not cur[1] or cur[1][-1] != (x, y):
            cur[1].append((x, y))
    lines = [ln for ln in lines if ln[1]]
    for i, ln in enumerate(lines):
        if not ln[0]:
            ln[0] = str(i + 1)
    return lines


def sequence_report(r, name, folder, path):
    """Shoreline trajectory and systems tracts ([sequence]): reads
    sequence.csv, checks the tract of each step against its relative
    sea-level change and shoreline move (the rules of strat_analysis.py),
    works out the land area of every step again from the result (sea:
    water joined to the grid edge) and the tract maps of the result, and
    compares the tracts with those strat_analysis.py picks from the
    shoreline along a dip section; draws the trajectory and the tracts"""
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from scipy import ndimage
    import strat_analysis as sa

    with open(os.path.join(folder, 'sequence.csv')) as f:
        rows = list(csv.DictReader(f))
    n = len(rows)
    tr = [row['tract'] for row in rows]
    drsl = np.array([float(row['rel_sea_level_change_m'] or 'nan')
                     for row in rows])
    move = np.array([float(row['shoreline_move_m'] or 'nan') for row in rows])
    land = np.array([float(row['land_area_km2']) for row in rows])
    still = 0.5 * r.cellside
    # The rules, step by step
    prev = last = None
    bad = 0
    for k in range(n):
        if not np.isfinite(drsl[k]):
            t = '-'
        elif drsl[k] < 0:
            t = 'FSST'
        elif move[k] < -still:
            t = 'TST'
        elif move[k] > still:
            t = 'LST' if last == 'FSST' else 'HST'
        else:
            t = prev or 'HST'
        if t in ('FSST', 'TST'):
            last = t
        if t != '-':
            prev = t
        bad += t != tr[k]
    print(f'  sequence.csv: {n} steps; tracts follow the rules from the '
          f'relative sea-level change and the shoreline move in '
          f'{n - bad} of {n}')
    # Land area again from the result
    worst = 0.0
    for k in range(1, len(r.steps)):
        z = r.abs_top[k]
        # Nodes filled to sea level are land or sea by the last digit: the
        # table must lie between the two
        a = []
        for level in (r.sea[k] + 1e-5, r.sea[k] - 1e-5):
            wet = z < level
            lab, _ = ndimage.label(wet)
            edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0],
                                             lab[:, -1]]))
            edge = edge[edge > 0]
            sea = np.isin(lab, edge) if edge.size else wet
            a.append((~sea).sum() * r.cellside ** 2 * 1e-6)
        worst = max(worst, a[0] - land[k - 1], land[k - 1] - a[1])
    print(f'  land area of every step = the result (sea joined to the grid '
          f'edge) within {worst:.4f} km2')
    # Maps of the result
    maps = {'SYSTEMS_TRACT': [], 'ACCOMMODATION': [], 'A_TO_S': []}
    for k, v in read_gridb(os.path.join(folder, 'result.gridb')):
        if k in maps:
            maps[k].append(np.asarray(v))
    # The start of the run has maps of zeros
    maps = {k: v[len(v) - n:] for k, v in maps.items()}
    code = {'FSST': 1, 'LST': 2, 'TST': 3, 'HST': 4}
    ok = sum(set(np.unique(m[m > 0]).tolist()) <= {code.get(tr[k], 0)}
             for k, m in enumerate(maps['SYSTEMS_TRACT']))
    th = np.diff(r.surf, axis=0)                   # layers left at the end
    print(f'  SYSTEMS_TRACT maps: {len(maps["SYSTEMS_TRACT"])}, the tract '
          f'of the step wherever it left 1 cm or more in {ok}')
    # strat_analysis.py along the dip section through the middle river
    m = sa.Model(r.cellside, r.time, r.sea, np.array([s['top'] for s in
                                                      r.steps]),
                 tect=np.array(r.cum))
    sec = sa.Section(m)
    st = sa.systems_tracts(m, sec)
    py = st['tract'][1:]
    same = sum(a == b for a, b in zip(py, tr))
    print(f'  strat_analysis.py, shoreline along the dip section through '
          f'the middle: the same tract in {same} of {n} steps')
    vol = {t: 0.0 for t in code}
    for k in range(n):
        if tr[k] in vol:
            vol[tr[k]] += np.clip(th[k], 0, None).sum() * r.cellside ** 2
    print('  deposit left at the end of each tract (km3): ' +
          ', '.join(f'{t} {v * 1e-9:.4f}' for t, v in vol.items()))
    step = float(rows[0]['time_ka']) - r.time[0]
    surf = [(float(row['time_ka']) - step, row['key_surface'])
            for row in rows if row['key_surface']]
    print('  key surfaces (at the base of the step): ' +
          '; '.join(f'{s} at {t:g} ka' for t, s in surf))

    col = {'FSST': sa.TRACT_COLOURS['FSST'], 'LST': sa.TRACT_COLOURS['LST'],
           'TST': sa.TRACT_COLOURS['TST'], 'HST': sa.TRACT_COLOURS['HST']}
    t = np.array([float(row['time_ka']) for row in rows])
    dt = t[0] - r.time[0]
    fig, ax = plt.subplots(3, 1, figsize=(10, 10),
                           gridspec_kw=dict(height_ratios=[1, 1, 1.6]))
    a = ax[0]
    for k in range(n):
        if tr[k] in col:
            a.axvspan(t[k] - dt, t[k], color=col[tr[k]], alpha=0.35, lw=0)
    a.plot(r.time, r.sea, 'b-', label='sea level')
    a.set_ylabel('sea level (m)')
    b = a.twinx()
    b.plot(t, np.cumsum(np.nan_to_num(move)) * 1e-3, 'k-',
           label='shoreline (cumulative move)')
    b.set_ylabel('shoreline, + basinward (km)')
    a.legend(loc='upper left', fontsize=8)
    b.legend(loc='upper right', fontsize=8)
    a.set_title(f'{name}: shoreline trajectory and systems tracts')
    a = ax[1]
    a.bar(t - dt / 2, move, width=dt * 0.9,
          color=[col.get(x, (0.6, 0.6, 0.6)) for x in tr])
    a.axhline(still, color='k', lw=0.5, ls=':')
    a.axhline(-still, color='k', lw=0.5, ls=':')
    a.set_ylabel('shoreline move in the step (m)')
    a.set_xlabel('time (ka)')
    a.legend(handles=[Patch(color=c, label=x) for x, c in col.items()],
             fontsize=8, ncol=4)
    a = ax[2]
    d = sec.from_land() * 1e-3
    o = np.argsort(d)
    sv = sec.values(r.surf)                        # (n+1, npts)
    for k in range(n):
        if tr[k] in col:
            a.fill_between(d[o], sv[k][o], sv[k + 1][o], color=col[tr[k]],
                           lw=0)
    for k in range(0, n + 1, 5):
        a.plot(d[o], sv[k][o], 'k-', lw=0.3)
    a.plot(d[o], sv[0][o], 'k-', lw=1)
    a.set_xlabel('distance from the landward end (km)')
    a.set_ylabel('elevation (m)')
    a.set_title('dip section through the middle: layers by systems tract',
                fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def import_report(r, name, folder, path):
    """Imported interpretation: reads the fault traces and horizons the run
    file takes from interpretation files (world coordinates), places them
    on the model grid as STDSA does, and checks that the faults moved the
    ground along the traces (the steepest step of the uplift across each
    trace) and that the rock unit at the surface is the one the imported
    base puts there"""
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.interpolate import griddata

    root = os.path.dirname(HERE)
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        run = tomllib.load(f)
    g = run.get('grid', {})
    cs = g.get('cellside', 100.0)
    x0, y0 = g.get('xorigin', 0.0), g.get('yorigin', 0.0)
    rot = np.radians(g.get('rotation', 0.0))

    def to_model(x, y):
        dx, dy = np.asarray(x) - x0, np.asarray(y) - y0
        return (dx * np.cos(rot) - dy * np.sin(rot),
                dx * np.sin(rot) + dy * np.cos(rot))

    nodes_x = np.arange(r.nx) * cs
    nodes_y = np.arange(r.ny) * cs
    wx = x0 + nodes_x[:, None] * np.cos(rot) + nodes_y[None, :] * np.sin(rot)
    wy = y0 - nodes_x[:, None] * np.sin(rot) + nodes_y[None, :] * np.cos(rot)
    print(f'  grid placed at ({x0:.0f}, {y0:.0f}), turned '
          f'{np.degrees(rot):g} degrees clockwise')
    uplift = r.cum[-1]                              # (nx, ny), m

    def at(mx, my):                                 # bilinear in the grid
        fx = np.clip(mx / cs, 0, r.nx - 1.001)
        fy = np.clip(my / cs, 0, r.ny - 1.001)
        i, j = fx.astype(int), fy.astype(int)
        a, b = fx - i, fy - j
        return (uplift[i, j] * (1 - a) * (1 - b) + uplift[i + 1, j] * a *
                (1 - b) + uplift[i, j + 1] * (1 - a) * b +
                uplift[i + 1, j + 1] * a * b)

    traces = []
    for k, fl in enumerate(run.get('fault', [])):
        t = fl.get('trace')
        if not isinstance(t, dict):
            continue
        lines = read_lines_file(os.path.join(root, t['file']))
        want = str(t.get('name', ''))
        ln = next((v for v in lines if v[0] == want), None) if want else \
            lines[0]
        if ln is None and want.isdigit():
            ln = lines[int(want) - 1]
        pts = np.array(ln[1])
        mx, my = to_model(pts[:, 0], pts[:, 1])
        side = fl.get('hw_side', 1)
        offs, steps = [], np.arange(-800, 801, 10.0)
        for i in range(len(mx) - 1):
            seg = np.hypot(mx[i + 1] - mx[i], my[i + 1] - my[i])
            ux, uy = (mx[i + 1] - mx[i]) / seg, (my[i + 1] - my[i]) / seg
            nx_, ny_ = uy * side, -ux * side        # towards the hanging wall
            for f in np.linspace(0.1, 0.9, 9):
                px, py = mx[i] + f * seg * ux, my[i] + f * seg * uy
                qx, qy = px + steps * nx_, py + steps * ny_
                ok = (qx > cs) & (qx < (r.nx - 2) * cs) & (qy > cs) & \
                    (qy < (r.ny - 2) * cs)
                if not ok.all():
                    continue
                d = np.diff(at(qx, qy))
                offs.append(0.5 * (steps[np.argmin(d)] +
                                   steps[np.argmin(d) + 1]))
        offs = np.abs(np.array(offs))
        traces.append((fl.get('factor', 0), mx, my))
        km = np.hypot(np.diff(mx), np.diff(my)).sum() / 1000
        fname = t['file'].split('/')[-1]
        print(f'  fault {k + 1}: trace "{ln[0]}" of {fname}'
              f' ({len(mx)} points, {km:.2f} km): the uplift steps down '
              f'across the trace '
              f'within {offs.mean():.0f} m on average, at most '
              f'{offs.max():.0f} m ({len(offs)} profiles)')
    for k, u in enumerate(run.get('bedrock_unit', [])):
        b = u.get('base')
        if not isinstance(b, (str, dict)) or (isinstance(b, str) and
                                              b.endswith('.grid')):
            continue
        file = b['file'] if isinstance(b, dict) else b
        zf = b.get('z_factor', 1.0) if isinstance(b, dict) else 1.0
        p = np.array([[float(v) for v in ln.split()[:3]] for ln in
                      open(os.path.join(root, file))
                      if ln.strip() and ln.strip()[0] not in '#!'])
        base = griddata(p[:, :2], p[:, 2] * zf, (wx, wy), method='linear')
        top = r.steps[0]['top']
        unit = r.unit[0]
        above = top > base
        agree = ((unit == k + 1) == above).mean()
        print(f'  bedrock unit {k + 1}: base from {file.split("/")[-1]} '
              f'({len(p)} points, z x {zf:g}): {base.min():.1f} to '
              f'{base.max():.1f} m on the grid; the unit is at the surface '
              f'after the first step where the ground was above it at '
              f'{agree * 100:.2f} % of the nodes '
              f'({(unit == k + 1).mean() * 100:.0f} % of the area)')

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    ext = [-cs / 2000, (r.nx - 0.5) * cs / 1000, -cs / 2000,
           (r.ny - 0.5) * cs / 1000]
    im = ax[0].imshow(uplift.T, origin='lower', extent=ext, cmap='RdBu',
                      vmin=-np.abs(uplift).max(), vmax=np.abs(uplift).max())
    for _, mx, my in traces:
        ax[0].plot(mx / 1000, my / 1000, 'k-o', ms=3, lw=1.2)
    fig.colorbar(im, ax=ax[0], label='uplift since the start (m)')
    ax[0].set_title('fault motion and the imported traces')
    im = ax[1].imshow(r.unit[-1].T, origin='lower', extent=ext,
                      cmap='Pastel1', vmin=0, vmax=8)
    th = r.thickness().sum(axis=0)
    ax[1].contour(nodes_x / 1000, nodes_y / 1000, th.T, [1, 5, 10, 20],
                  colors='k', linewidths=0.6)
    for _, mx, my in traces:
        ax[1].plot(mx / 1000, my / 1000, 'k-', lw=1)
    ax[1].set_title('top of the rock at the end (blue: unit 1, pink: '
                    'below all units); deposit 1, 5, 10, 20 m', fontsize=10)
    for a in ax:
        a.set_xlabel('x (km, model)')
        a.set_ylabel('y (km, model)')
        a.set_aspect('equal')
    fig.suptitle(f'{name}: imported interpretation')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f'  wrote {os.path.relpath(path, HERE)}')


def main(argv):
    names = argv or sorted(n for n in os.listdir(HERE)
                           if n[:2].isdigit() and os.path.isdir(
                               os.path.join(HERE, n)))
    for name in names:
        ens = os.path.join(HERE, name, 'output', 'ensemble')
        if os.path.exists(os.path.join(HERE, name, 'ensemble.toml')):
            if not os.path.exists(os.path.join(ens, 'members.csv')):
                print(f'{name}: no ensemble yet')
                continue
            print(f'\n{name}')
            report = calibration_report if os.path.exists(
                os.path.join(ens, 'best.csv')) else ensemble_report
            report(name, ens, os.path.join(HERE, name, 'output',
                                           'summary.png'))
            continue
        res = os.path.join(HERE, name, 'output', 'result.gridb')
        if not os.path.exists(res):
            print(f'{name}: no result yet')
            continue
        r = Result(res)
        with open(os.path.join(HERE, name, 'run.toml')) as f:
            r.start = sum(ln.startswith('[[start_layer]]') for ln in f)
        print(f'\n{name}')
        for k, v in measures(r).items():
            print(f'  {k:34s} {v}')
        figure(r, name, os.path.join(HERE, name, 'output', 'summary.png'))
        out = os.path.join(HERE, name, 'output')
        if any(f.endswith('.sgy') for f in os.listdir(out)):
            seismic_report(r, name, out, os.path.join(out, 'seismic.png'))
        if r.prov is not None:
            provenance_report(r, name, out,
                              os.path.join(out, 'provenance.png'))
        if r.facies is not None:
            facies_report(r, name, out, os.path.join(out, 'facies.png'))
        if any(f.endswith('.ckpt') for f in os.listdir(out)):
            checkpoint_report(name, out)
        if os.path.exists(os.path.join(out, 'model.grdecl')):
            export_report(r, name, out, os.path.join(out, 'reservoir.png'))
        if os.path.exists(os.path.join(out, 'budget.csv')):
            budget_report(r, name, out, os.path.join(out, 'budget.png'))
        if os.path.isdir(os.path.join(HERE, name, 'interpretation')):
            import_report(r, name, out, os.path.join(out, 'imported.png'))
        if os.path.exists(os.path.join(out, 'sequence.csv')):
            sequence_report(r, name, out, os.path.join(out, 'sequence.png'))


if __name__ == '__main__':
    main(sys.argv[1:])
