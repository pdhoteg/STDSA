"""Build the example runs in examples/<name>/.

    python examples/make_examples.py            # all examples
    python examples/make_examples.py name ...   # selected examples
    python examples/make_examples.py --truth build/STDSA
        # observations of delta_calibration (a run with known values)

Each example folder gets run.toml, maps/*.grid, curves/*.toml and NOTE.md.
All examples use the same grid: 160 x 100 nodes, 100 m cells (16 x 10 km;
larger cells where RIVERS says so; 63: 200 x 80 nodes, 50 m cells; 64:
200 m cells), x west to
east, y south to north. Unless stated, land is in the west and the basin in
the east. Run from the repository folder:

    build/STDSA examples/<name>/run.toml
"""

from __future__ import annotations

import os
import re
import sys
import textwrap

import numpy as np

NX, NY, CS = 160, 100, 100.0
HERE = os.path.dirname(os.path.abspath(__file__))
X = (np.arange(NX) * CS)[:, None] * np.ones((1, NY))   # (nx, ny), m
Y = np.ones((NX, 1)) * (np.arange(NY) * CS)[None, :]
XK, YK = X / 1000.0, Y / 1000.0                          # km

CLASTIC = [2.0, 0.25, 0.02]          # gravel, sand, mud (mm)
GRAVELLY = [20.0, 0.5, 0.03]         # gravel plain: gravel, sand, silt (mm)
MIXED = [2.0, 0.25, 0.02, 1.0]       # + carbonate grains grown in place
OOID = [2.0, 0.25, 0.02, 0.4]        # + ooids
PELAGIC = [0.25, 0.004, 0.03]        # sand, clay, carbonate ooze (forams)

# Dispersion multiplier vs elevation above sea level: strongest in the
# surf zone, weak on land and in deep water
DISP_LEVEL = [[-200, 0.5], [-60, 1.0], [-30, 2.0], [-15, 4.0], [-5, 8.0],
              [0, 10.0], [5, 2.0], [20, 1.0], [100, 1.5], [400, 3.0]]
# Carbonate factory: photic zone, best in the top 10 m, nothing above sea
CARB_LEVEL = [[-80, 0.0], [-50, 0.05], [-30, 0.2], [-15, 0.6], [-8, 1.0],
              [-2, 1.0], [0, 0.0]]
# The light law and the water motion of the reef examples: clear water, full
# growth above 200 of 2000 light units, growth fading over the last metre
# below the sea; 0.05 of the growth in still water, the rest with the exchange
# of water at a bed of roughness 0.16 m (the friction of reef flats)
LIGHT = ("light = { extinction = 0.08, surface = 2000, saturation = 200, "
         "tidal_depth = 1 }\n")
REEF_ROUGHNESS = 0.16
REEF = [0, 0, 0, REEF_ROUGHNESS]     # bed roughness of MIXED (m)
WATER_MOTION = ("water_motion = { full_transfer = 25, still_water = 0.05, "
                f"roughness = {REEF_ROUGHNESS:g} }}\n")


# ---------------------------------------------------------------- helpers

def smooth(a, passes):
    for _ in range(passes):
        p = np.pad(a, 1, mode='edge')
        a = (p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:]
             + 4 * p[1:-1, 1:-1]) / 8.0
    return a


def noise(amp, seed, passes=8, shape=(NX, NY)):
    """Smooth random relief, standard deviation amp (m)"""
    r = smooth(np.random.default_rng(seed).standard_normal(shape), passes)
    return r / r.std() * amp


def profile(xs_km, zs, along=None):
    """Elevation interpolated along x (or another coordinate in km)"""
    return np.interp(XK if along is None else along, xs_km, zs)


def natural_shelf(seed, coast=4.0, slope=50 / 30000, land=None):
    """Land 40 m high in the west, a beach profile of 0.25 mm sand from the
    coast (km) to 10 m of water (Dean 1987: depth = A y^(2/3), with A =
    0.067 w^0.44 and the settling speed w in cm/s), then a plane shelf. The
    default slope is that of the Sao Francisco shelf, 50 m in 30 km (Rangel
    and Dominguez 2015). Relief of 0.3 m on land and on the outer shelf.
    `coast` may be a map; `land` is the rise of the land (m per km), else
    it is 40 m high at the west edge"""
    rise = 40 / coast if land is None else land
    a = 0.067 * 2.874 ** 0.44
    y = np.maximum(XK - coast, 0) * 1e3                 # m from the coast
    beach = a * y ** (2 / 3)
    y10 = (10 / a) ** 1.5
    z = np.where(XK < coast, rise * (coast - XK),
                 -np.where(beach < 10, beach, 10 + (y - y10) * slope))
    n = noise(0.3, seed, 6)
    return (z + n * np.clip(1 - y / 300, 0, 1)
            + n * np.clip((y - y10) / 2000, 0, 1))


def gauss(x0, y0, r, amp=1.0):
    return amp * np.exp(-(((XK - x0) ** 2 + (YK - y0) ** 2) / (r * r)))


def valley(y0, depth, width, x0=-1.0, x1=99.0, taper=1.0):
    """Channel-shaped low along x between x0 and x1 (km)"""
    w = np.exp(-((YK - y0) / width) ** 2)
    on = np.clip(np.minimum(XK - x0, x1 - XK) / taper, 0, 1)
    return -depth * w * on


def write_grid(path, name, z, cell=CS):
    z = np.asarray(z, float)
    nx, ny = z.shape
    with open(path, 'w') as f:
        f.write(f'NX = {nx}\nNY = {ny}\nCELLSIDE = {cell:g}\n{name} =\n')
        for iy in range(ny):
            f.write(' '.join(f'{v:.2f}' for v in z[:, iy]) + '\n')


def fmt_rows(rows, indent='  '):
    out = []
    for r in rows:
        out.append(indent + '[' + ', '.join(f'{v:g}' for v in r) + '],')
    return '\n'.join(out)


def write_curve(path, rows, comment):
    with open(path, 'w') as f:
        f.write(f'# {comment}\ncurve = [\n{fmt_rows(rows)}\n]\n')


def sine_sealevel(t_end, dt, base, amp, period, trend=0.0, phase=0.0):
    t = np.arange(0, t_end + dt / 2, dt)
    z = base + trend * t + amp * np.sin(2 * np.pi * (t / period) + phase)
    return [[float(a), round(float(b), 2)] for a, b in zip(t, z)]


# ---------------------------------------------------------------- examples
#
# Each function returns a dict:
#   title, analog, check (what to compare with the analog), process (short
#   line), maps {file: (NAME, array)}, curves {file: (rows, comment)},
#   toml (body after the [grid] table; paths written as {D}/...)

EX = {}


def example(fn):
    EX[fn.__name__] = fn
    return fn


# Slope diffusivity (m2/ka) of each grain diameter (mm) for a strength of
# 1: that of the earlier scheme, measured from the decay of a cosine
# surface, so that the examples keep their strength
# (20 mm: extended from 2 and 8 mm)
DIFFUSIVITY = {10000: 625.0, 20: 4059.0, 8: 5348.0, 2: 8118.0, 1: 10002.0,
               0.5: 12323.2, 0.4: 13174.0, 0.25: 15183.4, 0.03: 28752.7,
               0.02: 32487.7, 0.01: 40031.6, 0.004: 52759.8}


def _diffusivities(body):
    """Writes the strength of each [[dispersion]] group as one diffusivity
    per grain class (m2/ka)"""
    m = re.search(r'^diameters = \[([^\]]*)\]', body, re.M)
    dia = [float(v) for v in m.group(1).split(',')] if m else []

    def one(mm):
        s = float(mm.group(1))
        vals = []
        for d in dia:
            v = f'{s * DIFFUSIVITY[d]:.4g}'
            vals.append(v if 'e' not in v else str(round(s * DIFFUSIVITY[d])))
        return ('[[dispersion]]\ndiffusivity = [' + ', '.join(vals) +
                ']  # m2/ka, one per grain class\n')
    return re.sub(r'\[\[dispersion\]\]\nstrength = ([0-9.eE+-]+)\n', one,
                  body)


def _disp(factor, curve='disp_level'):
    return (f'[[dispersion]]\nstrength = {factor:g}\n'
            f'level_curve = {{ include = "{{D}}/curves/{curve}.toml" }}\n')


def _time(dt, n, sea, curve=None):
    s = (f'[time]\nstart = 0\nstep_duration = {dt:g}  # ka\n'
         f'step_count = {n}  # {dt * n:g} ka in all\nsealevel = {sea:g}  # m\n')
    if curve:
        s += f'sealevel_curve = {{ include = "{{D}}/curves/{curve}.toml" }}\n'
    else:
        s += f'sealevel_curve = [[0, {sea:g}]]  # constant\n'
    return s


def _sed(d, base, roughness=None):
    s = (f'[sediments]\ndiameters = [{", ".join(f"{v:g}" for v in d)}]'
         f'  # mm\nbase_fractions = [{", ".join(f"{v:g}" for v in base)}]\n')
    if roughness:
        s += (f'roughness = [{", ".join(f"{v:g}" for v in roughness)}]'
              '  # m, of the reef; 0: from the grains\n')
    return s


def _rounds(n, why='waves and growth meet more often within a step'):
    """Follows _time, in its table."""
    return f'rounds = {n}  # {why}\n'


def _channel(sources, factor=1, rework=0.1, comment=''):
    s = f'[[channel]]{"  # " + comment if comment else ""}\n'
    s += f'factor = {factor:g}\nrework_factor = {rework:g}\n'
    s += ('sources = [  # x (m), y (m), water (m3/s), sediment of each type '
          '(m3/s)\n' + fmt_rows(sources) + '\n]\n')
    return s


def _turbidity(sources, period, duration, comment=''):
    return (f'[[turbidity_current]]{"  # " + comment if comment else ""}\n'
            f'event_period = {period:g}  # ka\n'
            f'event_duration = {duration:g}  # hours\n'
            'sources = [  # x (m), y (m), width (m), water (m3/s), sediment '
            'of each type (m3/s)\n' + fmt_rows(sources) + '\n]\n')


def _wave(az, height, period, factor=1.0, sed=None):
    # One condition per azimuth; several share the time equally. `sed` None:
    # the waves move no sediment (they feed growth only)
    assert factor == 1.0
    azs = az if isinstance(az, list) else [az]
    s = '[[wave]]\n'
    if sed is None:
        s += 'move_sediment = false  # the waves feed growth only\n'
    if len(azs) > 1:
        rows = [[a, height, period, 1 / len(azs)] for a in azs]
        s += ('sources = [  # azimuth (deg, from), height Hs (m), period (s), '
              'share of the time\n' + fmt_rows(rows) + '\n]\n')
    else:
        rows = [[a, height, period] for a in azs]
        s += ('sources = [  # azimuth (deg, from), height Hs (m), period (s)'
              '\n' + fmt_rows(rows) + '\n]\n')
    return s


# Sand along the coast, to the depth that follows from the waves
DRIFT = '[longshore_drift]\n'
# Mud rests only where the mean waves let it (examples 05 and 07)
MUD = ('[wave_mud]  # mud rests where the mean waves let it\n'
       'height = 1.0  # m, mean waves (assumed)\n'
       'period = 7  # s\n')


def _wave_climate(rows):
    # Conditions with their own shares of the time; the rest is calm
    return ('[[wave]]\nsources = [  # azimuth (deg, from), height Hs (m), '
            'period (s), share of the time (the rest is calm)\n' +
            fmt_rows(rows) + '\n]\n')


def _growth(factor, sed_id, light=False, motion=False, gmap=None):
    # `light`: the light law, else the depth curve; `motion`: more growth
    # where the waves renew the water
    s = f'[[growth]]\nfactor = {factor:g}  # m/ka\nsed_id = {sed_id}\n'
    s += LIGHT if light else ('level_curve = { include = '
                              '"{D}/curves/carb_level.toml" }\n')
    if motion:
        s += WATER_MOTION
    if gmap:
        s += f'map = "{{D}}/maps/{gmap}.grid"\n'
    return s


def _curves(*names):
    lib = {'disp_level': (DISP_LEVEL, 'dispersion multiplier vs elevation '
                          'above sea level (m)'),
           'carb_level': (CARB_LEVEL, 'carbonate growth multiplier vs '
                          'elevation above sea level (m)')}
    return {n: lib[n] for n in names}


# 1 -------------------------------------------------------------- alluvial
@example
def scree_apron():
    z = profile([0, 2.0, 2.4, 16], [420, 170, 150, 90]) + noise(1.5, 1)
    for yc in (2.5, 5.2, 7.8):                       # three range-front canyons
        z += valley(yc, 25, 0.25, -1, 2.3, 0.4)
    src = [[100, 2500, 150, 2e-4, 1.5e-4, 0.5e-4],
           [100, 5200, 200, 2.5e-4, 2e-4, 0.5e-4],
           [100, 7800, 150, 2e-4, 1.5e-4, 0.5e-4]]
    return dict(
        title='Scree apron: coalescing alluvial fans at a range front',
        process='ephemeral floods from three canyons, no sea',
        analog='Death Valley range-front fans (e.g. Hanaupah, Badwater), '
               'California',
        check='The mountain front of 60 to 80 km2 catchments drops debris '
              'where the rivers leave their canyons: fans up to 25 m thick at '
              'x = 1.5-3 km, at the foot of the front (0.38 km3 in all), '
              'gravel 0.45 of the deposit at the canyon mouths, 0.40 at the '
              'toe. The volume left behind depends on the paths the channels '
              'happen to take: 0.24 to 0.40 km3 with start beds moved by a '
              'millionth of a metre. The large Hanaupah fan of the west side '
              'has a catchment of 67 km2, is 9 km long and slopes 9 % at its '
              'head and 6 % at its foot (Denny 1965); the small fans of the '
              'east side slope 10-44 % (Staley et al. 2006). Here the fans '
              'are much shorter, 2 km as a rule and 3 km at most; the ground '
              'slopes 9 % at their head, 3 % at x = 2-3 km and under 1 % '
              'farther on. Much of the sediment passes on in thin channel '
              'belts, because the rivers have no debris flows, which '
              'build the steep upper parts of such fans. With twice the '
              'rounds of a step ([time] rounds) the deposit is 6 % smaller.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.3, 0.4, 0.3]) + _time(2, 50, -500) +
        _disp(0.05) + _channel(src, rework=0.4, comment='flash floods'))


@example
def braided_gravel_sheet():
    z = profile([0, 16], [70, 6]) + noise(0.6, 2, 4)   # 0.4 % slope
    src = [[100, 3500, 500, 0.006, 0.006, 0.002],
           [100, 6500, 400, 0.005, 0.005, 0.002]]
    return dict(
        title='Braided gravel sheet: high-load rivers on a steep plain',
        process='two bedload rivers, strong lateral reworking',
        analog='Canterbury Plains (Waimakariri and Rakaia rivers), '
               'New Zealand',
        check='Two fans merge into one sheet of gravel and sand (2.8 km3), 53 '
              'm thick at the apexes and 2 m at the east edge; gravel 66 %, '
              'sand 30 %, mud 4 %. The rivers leave their beds often and '
              'cover the whole width. The slope grows from 0.4 % to about 0.7 '
              '% (0.5 % on the Canterbury Plains, approximate). Gravel over '
              'gravel and sand falls from 0.71 at 1-2 km to 0.66 beyond 10 '
              'km.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(GRAVELLY, [0.2, 0.5, 0.3]) + _time(2, 50, -100) +
        _disp(0.03) + _channel(src, rework=0.8, comment='braided rivers'))


@example
def sinuous_floodbelt():
    z = profile([0, 16], [12, 2]) + noise(0.25, 3, 6)  # 0.06 % slope
    z += valley(5.0, 1.5, 1.2)                          # broad valley axis
    src = [[100, 5000, 300, 0.0002, 0.004, 0.012]]
    return dict(
        title='Sinuous floodbelt: a suspended-load river on a low plain',
        process='one mud-rich river, weak reworking, slow subsidence',
        analog='Lower Mississippi alluvial valley, USA',
        check='One to three belts of the river, 30 to 50 km wide together '
              '(where more than 1 m thick), up to 9 m thick near the inflow '
              'and 1-5 m on average farther on, 50 % mud (the river brings up '
              'to one part of mud for each part of sand to the land; the rest '
              'leaves the plain); the river moved from one belt to the next '
              'by three avulsions. The plain is 160 km long: single meanders '
              'are far smaller than a cell of 1 km. With twice the rounds of '
              'a step ([time] rounds) the final surface differs by 0.15 m rms '
              'and the deposit by 3.6 %.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('TECTONICS', np.ones_like(z))},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) + _time(2, 50, -100) +
        _disp(0.02) + _channel(src, rework=0.05, comment='meandering river')
        + '[[tectonics]]\nfactor = -0.1  # m/ka, slow subsidence stacks the '
        'belts\nmap = "{D}/maps/subsidence.grid"\n')


# 2 ---------------------------------------------------------------- coasts
def _shelf(seed, depth=6.0, upland=40.0, coast_km=4.0):
    """Eroding upland in the west (the rivers' sediment source), coast at
    coast_km, shallow shelf deepening to `depth` m at the east edge; sea
    level 0"""
    return profile([0, coast_km, 16], [upland, 0, -depth]) + \
        noise(0.3, seed, 6)


# River source: water (m3/s) and sediment (m3/s) of gravel, sand, mud; most
# of the load is picked up by erosion of the upland on the way
def _river(y, water=300, gravel=0.002, sand=0.006, mud=0.009, x=100):
    return [x, y, water, gravel, sand, mud]


@example
def birdsfoot_lobes():
    z = _shelf(4)
    src = [_river(5000)]
    return dict(
        title="Bird's-foot lobes: river-dominated delta into calm water",
        process='one mud-rich river into a shallow bay, no waves',
        analog='Wax Lake and Atchafalaya deltas, Louisiana (shoal-water '
               'lobes of the Mississippi delta plain)',
        check='The delta builds 3.6 km into the bay in 45 years (mean '
              'shoreline from x = 4.2 to 7.9 km), 0.22 km3, 2-3 m thick on '
              'average, with an uneven, lobed front; sandy near the river '
              '(mud 0.3-0.45), mud 0.7 and more beyond x = 7 km.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(2, 50, 0) +
        _disp(0.02) + _channel(src, rework=0.05, comment='trunk river'))


@example
def cuspate_wavefront():
    z = natural_shelf(5)
    src = [_river(5000)]
    return dict(
        title='Cuspate wavefront: wave-dominated delta',
        process='river on a sandy coast with waves from the open sea, 1 ka '
                'of constant sea level. The model east is the south-east of '
                'the analog. The waves that move most of the sand: 2 m from '
                'the front for 4 % of the time and 1.5 m from either side '
                'for 2 % each (assumed), periods of 7 s; they carry sand '
                'along the coast. The shelf slope is that of the analog; the '
                'beach profile above 10 m of water is an assumption',
        analog='Sao Francisco delta, Brazil',
        check='A smooth, pointed delta: the shoreline builds out 0.8 km on '
              'average in 1 ka, 1.5 km at the river mouth (y = 5.9 km) and '
              '0.1 to 0.3 km near the edges; 7.6 km2 of new land. Most of '
              'it forms in the first 200 years. Then the waves carry nearly '
              'all the river sand away to both sides, up to 130 000 m3 a '
              'year (DRIFT_MAP), and over the edges of the grid. The delta '
              '(0.07 km3 above 12 m of water) is 90 % sand and up to 13 m '
              'thick. The waves keep new mud off the open floor down to '
              'about 25 m of water (wave_mud, mean waves of 1 m and 7 s, '
              'assumed); beyond it lies mud. The river and the waves take '
              'turns 8 times in a step of 50 years ([time] rounds). With 16 '
              'rounds the new land differs by 2 %. With one round the river '
              'builds too far before the waves can move the sand: the coast '
              'becomes ragged, with lagoons, and twice as much land forms.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(0.05, 20, 0) +
        _rounds(8, 'the river and the waves take turns more often') +
        _disp(0.04) + _channel(src, rework=0.05, comment='trunk river') +
        _wave_climate([[120, 1.5, 7, 0.02], [90, 2.0, 7, 0.04],
                       [60, 1.5, 7, 0.02]]) + DRIFT + MUD)


@example
def tidal_funnel():
    # Low plain, shore at x = 20 km of the box, and from 60 km the shelf the
    # Fly delta builds over, 40 to 45 m deep (Harris et al. 1993)
    z = profile([0, 2, 6, 15.9], [4, -1, -40, -45]) + noise(0.4, 6, 4)
    src = [_river(5000, 400, 0.001, 0.006, 0.012)]
    lvl = [[-200, 0.5], [-40, 1.0], [-15, 3.0], [-5, 12.0], [0, 15.0],
           [3, 12.0], [6, 2.0], [20, 1.0], [100, 1.5]]
    curves = _curves()
    curves['disp_level'] = (lvl, 'dispersion multiplier vs elevation: '
                            'strong in the intertidal band (tidal currents)')
    return dict(
        title='Tidal funnel: tide-influenced delta mouth',
        process='a large river builds a muddy delta over a shelf 40 to 45 m '
                'deep; strong intertidal dispersion stands for tidal '
                'currents. The sea floor follows the depth that the Fly '
                'delta builds over (35 to 45 m, Harris et al. 1993)',
        analog='Fly River delta, Gulf of Papua',
        check='The Fly delta in 1 ka: 47 km3, 80 % mud, up to 41 m thick '
              '(about 50 m measured) over 4600 km2 (2200 km2 of delta front '
              'and prodelta measured). The shoreline builds out 22 km on '
              'average, 18 m a year in the second half; the Fly advances '
              'about 6 m a year (Harris et al. 1993). The example is faster: '
              'the real delta has currents that spread the mud along the '
              'shelf and keep its front under water, and here only '
              'dispersion does.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=curves,
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(2, 50, 0) +
        _disp(0.06) + _channel(src, rework=0.3,
                               comment='river with many distributaries'))


@example
def strandplain_drift():
    z = natural_shelf(7)
    # The mouth lies away from the edge: a delta that reaches the edge
    # draws sand in over it
    src = [_river(4000, 300, 0.001, 0.009, 0.005)]
    return dict(
        title='Strandplain drift: sandy coast with a small river and '
              'oblique waves',
        process='small river, swell mostly from the south-east, 3 ka of '
                'constant sea level. Waves of 1.5 m from five directions '
                'for 16 % of the time carry sand along the coast. The waves '
                'and the shelf are assumptions: no measurements of the '
                'analog were found',
        analog='Nayarit strandplain, Pacific coast of Mexico',
        check='The coast builds out 6.1 km on average in 3 ka and stays '
              'nearly straight: 5.5 km in the south, 6.7 km in the north. '
              'That is 2 m a year, 3 m a year in the first 600 years; the '
              'dated ridges of the analog advanced 1.8 to 6 m a year. This '
              'is no test: the sand from outside (sand_balance, 20 m3 per m '
              'of coast and year) was chosen to give such an advance, as no '
              'measured amount was found. It stands for the sand that the '
              'real coast gets from its neighbours and from the shelf. '
              'Without the river the same supply gives 4.5 km. The deposit '
              '(1.09 km3) is 87 % sand and up to 20 m thick; the waves keep '
              'mud off the open floor (wave_mud, mean waves of 1 m and 7 s, '
              'assumed). Single ridges are narrower than a cell and do not '
              'show. The river and the waves take turns 8 times in a step '
              'of 100 years ([time] rounds); with 16 or 32 rounds the new '
              'land differs by about 1 %, with one round it is 10 % more.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(0.1, 30, 0) +
        _rounds(8, 'the river and the waves take turns more often') +
        _disp(0.05) + _channel(src, rework=0.05, comment='feeder river') +
        _wave_climate([[150, 1.5, 9, 0.02], [135, 1.5, 9, 0.05],
                       [110, 1.5, 9, 0.05], [90, 1.5, 9, 0.03],
                       [60, 1.5, 9, 0.01]]) + DRIFT +
        'sand_balance = 20  # m3 per m of coast and year, a gain; fitted\n' +
        MUD)


# 3 ------------------------------------------------------------- carbonates
@example
def ooid_ramp():
    # 0.5 m/km over 80 km
    z = profile([0, 4, 16], [10, 0, -30]) + noise(0.15, 8, 6)
    sl = [[0, -10], [4, 1], [10, 0]]    # rise to a highstand of 1 m, a fall
    return dict(
        title='Ooid ramp: carbonate ramp without a rim',
        process='ooids grow under the light law on a gentle ramp (0.5 m/km), '
                '10 ka of the last sea-level rise to a highstand of 1 m at 4 '
                'ka and a fall of 1 m; low waves for 40 % of the time move '
                'the grains',
        analog='Trucial Coast ramp, Abu Dhabi (Persian Gulf)',
        check='A ramp without a rim: the slope stays near 0.5 m/km. The sea '
              'floods the ramp by 22 km until the highstand (4 ka), then the '
              'coast builds out 9 km in 6 ka, about 2 km of it by the fall of '
              'the sea. Seaward of 40 km the deposit is 2.3 to 2.9 m thick, '
              'below 0.3 m/ka as measured near Abu Dhabi (0.13 to 0.39 m/ka); '
              'the growth rate was chosen within that range, so the thickness '
              'is no test. The growth of the coast is one: 1.5 m a year here, '
              'against 0.75 m a year measured (Lokier and Steuber 2008), '
              'twice too fast. In 2 to 10 m of water the waves keep the sea '
              'floor even: heights differ from those of the next cells along '
              'the coast by less than 0.1 m on average.',
        cell=500,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(OOID, [0.0, 0.3, 0.7, 0.0]) +
        _time(0.2, 50, -10, 'sealevel') + _disp(0.05) +
        _wave_climate([[90, 1.0, 5, 0.4]]) + _growth(0.3, 4, light=True))


@example
def windward_rim():
    z = profile([0, 8.5, 9.2, 10.5, 16], [-16, -20, -14, -300, -600]) + \
        noise(0.4, 9, 6)
    sl = [[0, 0], [100, 15]]                     # slow rise: aggradation
    return dict(
        title='Windward rim: rimmed carbonate shelf with a reef margin',
        process='growth under the light law, faster where the waves renew the '
                'water at the bed, a rough reef that takes power from the '
                'waves, slow sea-level rise',
        analog='Belize barrier reef / Great Bahama Bank margin',
        check='A reef rim at the shelf edge (x = 8.7 km) keeps up with the '
              'rise to 0.5 m below the sea; behind it the lagoon lies 3 to 10 '
              'm deep (7 m on average), as the reef takes the power of the '
              'waves and growth in still water is slow; in front the steep '
              'foreslope falls to 250 m within 1.5 km. The waves and the '
              'growth run twice forward and twice backward in each step '
              '([time] rounds = 2).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.0, 0.2, 0.8, 0.0], REEF) +
        _time(2, 50, 0, 'sealevel') + _rounds(2) + _disp(0.05) +
        _wave(90, 2.0, 10) + _growth(0.6, 4, light=True, motion=True))


@example
def lagoon_ring():
    r = np.hypot(XK - 8, YK - 5)
    # summit platform at -18 m ringed by a shallow rim
    z = np.interp(r, [0, 2.6, 3.1, 3.5, 4.2, 7, 12],
                  [-18, -16, -6, -6, -60, -600, -1500])
    z += noise(0.3, 10, 6)
    tect = np.interp(r, [0, 12], [1.0, 0.6])     # subsiding volcano
    sl = [[0, 0], [100, 10]]
    return dict(
        title='Lagoon ring: atoll on a subsiding volcanic cone',
        process='thermal subsidence, carbonate growth under the light law, '
                'faster where the waves renew the water at the bed, swell '
                'from all sides',
        analog='Enewetak / Bikini atolls, Marshall Islands',
        check='A round reef rim about 0.6 m below the sea and 400 to 500 m '
              'wide (shallower than 3 m), a lagoon 40 m deep in the middle '
              'and steep outer flanks. The waves come evenly from 12 '
              'directions, so the rim is the same all round. The waves and '
              'the growth run twice forward and twice backward in each step '
              '([time] rounds = 2); the inner slope of the rim depends on '
              'that number. With four rounds the final surface differs by '
              '0.28 m rms.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              tect)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.0, 0.2, 0.8, 0.0], REEF) +
        _time(2, 50, 0, 'sealevel') + _rounds(2) + _disp(0.03) +
        _wave(list(range(0, 360, 30)), 1.5, 10) +
        _growth(1.0, 4, light=True, motion=True) +
        '[[tectonics]]\nfactor = -0.3  # m/ka, subsidence\n'
        'map = "{D}/maps/subsidence.grid"\n')


@example
def reef_versus_river():
    z = profile([0, 4, 13, 14, 16], [40, 0, -30, -150, -300]) + \
        noise(0.3, 11, 6)
    gmap = 1.0 - 0.95 * np.exp(-((YK - 3.0) / 2.0) ** 2) * \
        np.clip((10 - XK) / 6, 0, 1)                  # turbid water near river
    src = [_river(3000) + [0.0]]  # no carbonate from the river
    return dict(
        title='Reef versus river: mixed carbonate-siliciclastic shelf',
        process='river in the south, reef growth suppressed in its turbid '
                'plume (growth map)',
        analog='Central Great Barrier Reef shelf (Burdekin River), Australia',
        check='The delta in the south (y < 20 km) builds out 18 km on average '
              'over the shelf in 10 ka, with 0.38 of carbonate in the '
              'deposit; well north of it (y > 30 km), in clear water, 0.99 of '
              'the deposit is carbonate, up to 4.2 m thick and thickest on '
              'the middle and outer shelf. The inner shelf there stays under '
              'a few metres of water: growth is slow where the waves are '
              'weak. The two interfinger along the edge of the delta. River '
              'channels switch with small changes, so single heights near the '
              'delta vary by many metres from run to run.',
        maps={'bathymetry': ('BATHYMETRY', z), 'clarity': ('GROWTH', gmap)},
        curves=_curves('disp_level'),
        toml=_sed(MIXED, [0.0, 0.4, 0.6, 0.0], REEF) + _time(2, 50, 0) +
        _disp(0.03) + _channel(src, rework=0.05, comment='river') +
        _wave(90, 1.5, 9) +
        _growth(0.5, 4, light=True, motion=True, gmap='clarity'))


@example
def pinnacle_field():
    z = profile([0, 16], [-10, -35]) + noise(0.5, 12, 6)
    seeds = [(3, 2.5), (5, 7.5), (7.5, 4.5), (10, 1.8), (10.5, 7.8),
             (13, 5.2), (4.2, 5.0), (8.5, 8.8)]
    hill = sum(gauss(x, y, 0.45) for x, y in seeds)
    z += 6 * hill                                     # knolls on the ramp
    gmap = np.clip(hill * 1.2, 0.05, 1.0)             # reef seeds
    sl = [[0, 0], [100, 30]]
    return dict(
        title='Pinnacle field: isolated reefs on a drowning ramp',
        process='fast relative rise, growth only where reef seeds exist',
        analog='Silurian pinnacle reefs of the Michigan Basin; modern '
               'pinnacles of the South China Sea',
        check='Steep-sided isolated build-ups that keep up with sea level '
              'while the ramp between them drowns and gets only thin mud.',
        maps={'bathymetry': ('BATHYMETRY', z), 'reef_seeds': ('GROWTH', gmap)},
        curves={**_curves('disp_level', 'carb_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.0, 0.3, 0.7, 0.0]) + _time(2, 50, 0, 'sealevel')
        + _disp(0.02) + _growth(2.0, 4, gmap='reef_seeds'))


# 4 -------------------------------------------------------------- deepwater
def _slope(seed, brk=4.0, shelf=0.002, slope=0.05, rise=0.008):
    zb = -10 - shelf * 1000 * brk
    zt = zb - slope * 1000 * 3.0
    z = profile([0, brk, brk + 3.0, 16],
                [-10, zb, zt, zt - rise * 1000 * (16 - brk - 3.0)])
    return z + noise(0.5, seed, 6)


# What the two runs of turbidity currents show
NOTE_13 = ('The canyon keeps its form and its floor is lowered by less than 1 '
           'm, at its mouth by 2 m. The shelf edge beside it, a sharp break '
           'at the start, is rounded by slope dispersion: 7 to 10 m lower '
           'along the whole coast at x = 4 km. Beyond its mouth the currents '
           'pass for about 1.5 km without leaving a deposit, then lay down '
           'one lobe: thicker than 5 m over about 5 x 5 km, up to 18 m, 70 % '
           'sand in the middle and mud from x = 13 km on. The head of the '
           'canyon above the source fills by up to 18 m, because the currents '
           'start below it. Source and supply never change, so there is one '
           'lobe and no stack of lobes that switch, and no branching channel. '
           'With twice the rounds of a step ([time] rounds) the final surface '
           'differs by 0.32 m rms.')
NOTE_14 = ('Four straight gullies, 9 to 10 m deep with floors 0.5 to 1 km '
           'wide, form on an even slope. The currents keep the floors clean '
           'and wear them by 1 to 2 m, while 5 to 9 m of mostly mud settle '
           'between them: the gullies are more built up than cut. At the foot '
           'of the slope four aprons have grown together, up to 42 m thick. '
           'The gullies lie where the four sources are; the run does not '
           'explain their spacing. With twice the rounds of a step ([time] '
           'rounds) the final surface differs by 0.84 m rms.')

# Coarse sand falls out at the source of a turbidity current, so these two
# examples have fine sand in place of gravel
TURBIDITE = [0.25, 0.12, 0.02]       # medium sand, fine sand, mud (mm)


def _turbidite_bed(diffusivity):
    return (_sed(TURBIDITE, [0.0, 0.3, 0.7]) +
            'active_layer = 0.1  # m\n' + _time(5, 20, 0) +
            '[[dispersion]]\ndiffusivity = [' +
            ', '.join(f'{v:g}' for v in diffusivity) +
            ']  # m2/ka, one per grain class\n'
            'level_curve = { include = "{D}/curves/disp_level.toml" }\n')


@example
def basin_floor_lobes():
    z = _slope(13)
    z += valley(5.0, 30, 0.4, 2.0, 7.2, 1.0)            # feeder canyon
    src = [[3500, 5000, 400, 12000, 0, 60, 60]]
    return dict(
        title='Basin-floor lobe: sand carried through a canyon',
        process='turbidity currents through a canyon in the slope, one event '
                'of 6 hours per ka. Water, sediment and events are assumed',
        analog='Navy Fan, California Borderland (small, sand-rich), as a '
               'similar setting; no measured value is compared',
        check=NOTE_13,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_turbidite_bed([162.4, 303.7, 649.8]) +
        _turbidity(src, 1, 6, 'half fine sand, half mud (assumed)'))


@example
def gullied_slope():
    z = _slope(14, brk=3.0, slope=0.07)
    src = [[4000, y, 200, 4000, 0, 33.3333, 33.3333]
           for y in (2000, 4500, 7000, 9000)]
    return dict(
        title='Gullied slope: open gullies, muddy drape and aprons',
        process='four turbidity currents on the slope, one event of 12 hours '
                'per ka, and mud settling from the sea. Water, sediment and '
                'events are assumed',
        analog='Niger Delta and US Atlantic (New Jersey) continental slopes, '
               'as similar settings; no measured value is compared',
        check=NOTE_14,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_turbidite_bed([243.5, 455.5, 974.6]) +
        _turbidity(src, 1, 12, 'half fine sand, half mud (assumed)') +
        '[pelagic]  # mud from above\nrate = 0.05  # m/ka\n'
        'composition = [0, 0, 1]\n')


# 5 -------------------------------------------------------------- tectonics
@example
def halfgraben_lake():
    z = profile([0, 16], [80, 40]) + noise(0.5, 15, 6)
    lake = [[0, 20], [20, 35], [40, 25], [60, 45], [80, 35], [100, 50]]
    trace = [[6000, 0], [6200, 5000], [6000, 10000]]
    src = [[13000, 9800, 300, 0.00002, 0.00008, 0.0001],  # axial river
           [5500, 3000, 100, 0.00004, 0.00003, 0.00001],   # footwall fans
           [5500, 7000, 100, 0.00004, 0.00003, 0.00001]]
    return dict(
        title='Half-graben lake: rift basin with a fluctuating lake',
        process='normal border fault, lake level swings, axial river and '
                'footwall fans',
        analog='Lake Tanganyika and Lake Malawi half-grabens, East African '
               'Rift',
        check='A wedge up to 57 m thick against the border fault (x = 6-8 '
              'km), thinning to 8-9 m in the middle of the lake (1.2 km3 in '
              'all): two coarse fans at the footwall (gravel 0.45 of the '
              'deposit) and the finer axial delta from the north (gravel '
              '0.12-0.2, half mud). The lake level swings between 20 and 50 m '
              'and floods and bares the floor.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level'),
                'lake_level': (lake, 'lake level (time ka, level m)')},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 20, 'lake_level')
        + _disp(0.03) +
        _channel(src, rework=0.1, comment='axial river and footwall fans') +
        '[[fault]]\nfactor = 1.0  # m/ka\ntype = "normal"\ndip = 60\n'
        'hw_side = 1  # hanging wall east of the trace\nhw_decay = 4000\n'
        'fw_decay = 1500\nfw_ratio = 0.2\ntaper = "elliptical"\n'
        'trace = [\n' + fmt_rows(trace) + '\n]\n')


@example
def thrustfront_wedge():
    z = profile([0, 16], [40, -20]) + noise(0.5, 16, 6)
    flex = np.interp(XK, [0, 5, 16], [0.0, -1.0, -0.1])  # flexural moat
    trace = [[3000, 10000], [3300, 5000], [3000, 0]]
    src = [[300, 2500, 300, 0.004, 0.005, 0.004],
           [300, 7500, 300, 0.004, 0.005, 0.004]]
    return dict(
        title='Thrust-front wedge: foreland basin in front of a thrust',
        process='reverse fault uplift, flexural subsidence, transverse '
                'rivers',
        analog='South-Pyrenean foreland (Tremp-Graus basin), Spain',
        check='Coarse fans along the thrust front merge into a sheet up to 37 '
              'm thick (3.4 km3), thickest at x = 4-6 km and 24 m thick at '
              'the east edge. Gravel is 0.39-0.45 of the deposit out to x = '
              '11 km and vanishes at the east edge, where two thirds are mud. '
              'The coast moves 5.1 km east: the rivers fill the basin faster '
              'than it sinks.',
        maps={'bathymetry': ('BATHYMETRY', z), 'flexure': ('TECTONICS',
                                                           flex)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, rework=0.2, comment='transverse rivers') +
        '[[tectonics]]\nfactor = 0.4  # m/ka x map: flexural subsidence\n'
        'map = "{D}/maps/flexure.grid"\n'
        '[[fault]]\nfactor = 1.0  # m/ka\ntype = "reverse"\ndip = 30\n'
        'hw_side = 1  # hanging wall west of the trace (trace runs south)\n'
        'hw_decay = 3000\nfw_ratio = -1  # foreland not uplifted\n'
        'taper = "none"\ntrace = [\n' + fmt_rows(trace) + '\n]\n')


@example
def releasing_bend_trough():
    z = profile([0, 16], [30, 10]) + noise(0.5, 17, 6)
    trace = [[-2000, 7000], [6000, 7000], [9000, 3000], [18000, 3000]]
    src = [[100, 6000, 300, 0.00003, 0.0001, 0.00012],
           [8000, 9800, 150, 0.00004, 0.00005, 0.00003]]
    return dict(
        title='Releasing-bend trough: pull-apart basin on a strike-slip '
              'fault',
        process='dextral fault stepping to the right (releasing bend), rivers',
        analog='Dead Sea basin (Dead Sea Transform); Ridge Basin, '
               'California',
        check='A rhomb-shaped trough at the bend, up to 91 m of fill against '
              '0-2 m outside (1.0 km3), with steep margins; the river from '
              'the west fills its near end with gravel (0.5) and the far end '
              'with sand and mud (gravel 0.1). A lake 5 km long is left at '
              'the far end after 100 ka.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.03) + _channel(src, rework=0.1, comment='rivers') +
        '[[fault]]\nfactor = 1.0  # m/ka\ntype = "dextral"\ndip = 70\n'
        'strike = 90  # main strands run east\nhw_decay = 1500\n'
        'fw_decay = 1500\ntaper = "none"  # strands continue off the grid\n'
        'trace = [\n' + fmt_rows(trace) + '\n]\n')


# 6 ------------------------------------------------ sequence stratigraphy
def _delta_run(seed, sealevel_rows, sl0, comment, water=300,
               sed=(0.002, 0.006, 0.009), waves=True):
    z = profile([0, 4, 11, 13, 16], [40, 0, -10, -60, -90]) + \
        noise(0.3, seed, 6)                               # shelf edge 11 km
    src = [_river(5000, water, *sed)]
    toml = (_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(2, 50, sl0, 'sealevel') +
            _disp(0.04) + _channel(src, rework=0.08, comment='trunk river'))
    if waves:
        toml += _wave(90, 1.0, 8, 1.0, 0.5)
    return z, toml, {**_curves('disp_level'),
                     'sealevel': (sealevel_rows, comment)}


@example
def falling_stage_wedge():
    sl = [[0, 0], [100, -70]]
    z, toml, curves = _delta_run(18, sl, 0, 'sea level (time ka, m): steady '
                                 'fall')
    return dict(
        title='Falling-stage wedge: forced regression',
        process='sea level falls 70 m in 100 ka',
        analog='Late Pleistocene forced-regressive wedges, Rhone shelf '
               '(Gulf of Lions)',
        check='Sea level falls 70 m in 100 ka and the shoreline moves 51 km '
              'out, first fast over the flat shelf (28 km in 10 ka), then '
              'slowly down the slope. The shelf keeps a thin sheet (2-6 m) '
              'cut by the river; the falling-stage wedges lie at the shelf '
              'edge and slope, 17-25 m thick on average and up to 39 m, 63 % '
              'mud (29 km3 in all).',
        maps={'bathymetry': ('BATHYMETRY', z)}, curves=curves, toml=toml)


@example
def drowning_shoreline():
    sl = [[0, -60], [20, -40], [60, -10], [100, 0]]
    z, toml, curves = _delta_run(19, sl, -60, 'sea level (time ka, m): fast '
                                 'then slowing rise', water=200)
    return dict(
        title='Drowning shoreline: transgression',
        process='60 m rise, fast at first, with modest supply',
        analog='Holocene transgression of the US mid-Atlantic shelf',
        check='Sea level rises 60 m in 20 ka and the shoreline goes back 36 '
              'km. The river first builds a lowstand delta up to 40 m thick '
              'at x = 55-72 km, which drowns; then it backsteps and leaves '
              '2-4 m of sand and mud on the shelf and a valley fill along its '
              'course. In the last 6 ka a new delta keeps the coast near the '
              'river in advance of the coast beside it (14 km3 in all).',
        maps={'bathymetry': ('BATHYMETRY', z)}, curves=curves, toml=toml)


@example
def cyclothem_stack():
    sl = sine_sealevel(100, 2, -30, 30, 50, trend=0.1, phase=np.pi / 2)
    z, toml, curves = _delta_run(20, sl, sl[0][1], 'sea level (time ka, m): '
                                 '50 ka cycles of 60 m on a slow rise')
    return dict(
        title='Cyclothem stack: highstand and lowstand cycles',
        process='two full 60 m sea-level cycles on a slow rise',
        analog='Late Pleistocene shelf-margin deltas of the Gulf of Mexico '
               '(Lagniappe delta)',
        check='Two falls of sea level, to -57 and -52 m, send the shoreline '
              '48 to 51 km out to the shelf edge and two rises bring it back. '
              'The shelf keeps highstand and transgressive layers, 10 m thick '
              'near the coast and 3 m in its middle; the lowstand deltas '
              'stack at the shelf edge, up to 46 m thick (36 km3 in all, 60 % '
              'mud).',
        maps={'bathymetry': ('BATHYMETRY', z)}, curves=curves, toml=toml)


@example
def incised_valley_fill():
    # Low land and an even shelf, 65 m deep 50 km from the coast, where the
    # valley off the Gironde ends (Lericolais et al. 2001); the sea of the
    # last ice age, simplified. No waves
    sl = [[0, 0], [20, -120], [25, -120], [37, 0], [44, 0]]
    z = profile([0, 4, 14, 16], [12, 0, -65, -75]) + noise(0.3, 21, 6)
    src = [_river(5000)]
    return dict(
        title='Incised valley fill: cut at lowstand, filled at rise',
        process='a river on low land and an even shelf; the sea falls 120 m '
                'in 20 ka, stays low for 5 ka, rises back in 12 ka and '
                'stays for 7 ka',
        analog='Gironde estuary incised valley, France',
        check='The river cuts a valley across the coast and the bare shelf '
              'while the sea falls: 29 m deep at the first coast, 19 m 10 km '
              'and 2 m 30 km further out, and nothing beyond 34 km. Off the '
              'Gironde the valley is 25 to 30 m deep near the mouth and ends '
              '50 km offshore (Lericolais et al. 2001). None of the fill is '
              'older than the rise; 85 % comes with the rising sea (half '
              'sand), the rest with the highstand (a third sand). Two things '
              'differ from the analog: the valley is only one river wide (one '
              'cell), as the river does not wander, and a delta grows 12 km '
              'out from the first coast at the highstand, where the real '
              'coast retreats.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): fall, lowstand, '
                             'rise, highstand')},
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(1, 44, 0, 'sealevel') +
        _disp(0.04) + _channel(src, comment='trunk river'))


# 7 --------------------------------------------------------- wave currents
def _wave_currents(mixing=0.5):
    return (f'[wave_currents]\nmixing = {mixing:g}  # M of the mixing by '
            f'breaking (Battjes 1975)\n')


@example
def longshore_spit():
    # Straight coast in the south; north of y = 6 km the coast steps back
    # west into a bay. Beach profile of its sand, so that the coast stays;
    # land rises 1 in 100
    bay = 1 / (1 + np.exp(-(YK - 6.2) / 0.4))              # 0 south, 1 bay
    z = natural_shelf(22, coast=5.0 - 3.5 * bay, land=10)
    return dict(
        title='Longshore spit at a coastal corner',
        process='swell mostly from the east-south-east carries sand to the '
                'north along a sandy coast; the coast steps back west into a '
                'bay north of y = 6 km; no river, 0.6 ka. Waves of 1.5 m '
                'from four directions for 5 % of the time. The waves, the '
                'slope of the land and the time are assumed',
        analog='Sandy Hook, New Jersey',
        check='A free spit grows from the corner to the north, on the line of '
              'the southern coast: 2.8 km long after 0.6 ka, about 4.7 m a '
              'year (Sandy Hook: 27 m a year, with much sand added by '
              'people). It is up to 14.5 m thick, 95 % sand, 200 to 300 m '
              'wide, and closes off a bay in its lee. Its top is flat, at '
              'the sea level: nothing is built above it, and parts that lie '
              'a few millimetres to decimetres lower are drawn as water. '
              'About 55 000 m3 of sand a year pass along the southern coast '
              '(DRIFT_MAP), which stays within 0.1 km of its start because '
              'sand comes in over the south edge as fast. After 0.8 ka the '
              'spit would reach the edge of the grid. The current of the '
              'waves is in the maps WAVE_CUR_VX_MAP and WAVE_CUR_VY_MAP.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.8, 0.2]) + _time(0.05, 12, 0) +
        _disp(0.02) +
        _wave_climate([[150, 1.5, 9, 0.01], [120, 1.5, 9, 0.025],
                       [90, 1.5, 9, 0.01], [60, 1.5, 9, 0.005]]) +
        _wave_currents() + DRIFT)


def _sheet_flow(factor, sed, plume, smap, comment=''):
    return (f'[[sheet_flow]]{"  # " + comment if comment else ""}\n'
            f'factor = {factor:g}  # water (m3/s) per unit of the source map\n'
            f'sed_factor = {sed:g}  # sediment (m3) per m3/s of water, '
            f'unit slope and ka\n'
            f'plume_length = {plume:g}  # m, plume length of the finest '
            f'sediment\n'
            f'map = "{{D}}/maps/{smap}.grid"\n')


@example
def sheetflood_fan_delta():
    # Steep range in the west, a gravelly piedmont and a narrow coastal plain,
    # then a steep coast into deep water; rain over a catchment in the range
    # runs off as sheet flow, which builds a fan delta into the sea
    z = np.interp(XK, [0, 2.0, 4.3, 4.5, 5.0, 7.0, 16],
                  [500, 150, 3, 0, -20, -300, -500])
    z = smooth(z, 2) + noise(1.0, 23, 6)
    catch = np.exp(-((YK - 5.0) / 1.2) ** 2) * (XK < 1.8)
    return dict(
        title='Sheetflood fan delta: unconfined floods building a fan into '
              'the sea',
        process='a steep range in the west with a 3 km wide catchment, a '
                'gravelly piedmont and a narrow coastal plain, then a steep '
                'coast into deep water; rain over the catchment runs off as '
                'sheet flow (30 m3/s on average), eroding the range and '
                'spreading over the piedmont to the sea, where its load '
                'settles: coarse grains next to the coast, mud in a plume',
        analog='Dahab and Nuweiba fan deltas, Gulf of Aqaba',
        check='The catchment lowered by sheet flow (40 m on average in 100 '
              'ka, up to 93 m); a gravel fan up to about 25 m thick spreading '
              'from the range front, sandier down the fan (three quarters '
              'gravel at its head, nine tenths sand at the coast); at the '
              'coast a sandy fan delta up to 34 m thick building about 0.4 km '
              'out into the sea opposite the catchment, while the coast on '
              'either side, without supply, retreats a little; mud carried '
              'offshore in the plume, up to about 5 m thick at the foot of '
              'the delta slope (x = 7 km) and gone 4 km farther out. The flow '
              'is spread thin over the fan (a few cm deep for the long-term '
              'mean discharge, listed as SFLOW_DEPTH_MAP).',
        maps={'bathymetry': ('BATHYMETRY', z),
              'catchment': ('SOURCES', catch)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.3, 0.5, 0.2]) + _time(2, 50, 0) +
        _disp(0.02) + _sheet_flow(0.07, 2e6, 2000, 'catchment',
                                  'rain over the catchment'))


# Carbonate growth multiplier vs turbidity (rate, m/ka, at which sediment
# that is not grown builds up nearby): reefs need clear water
CARB_CLARITY = [[0, 1.0], [0.003, 1.0], [0.01, 0.3], [0.02, 0.0]]


@example
def reef_gap_fans():
    # Arid coast as in sheetflood_fan_delta, with a shallow reef platform
    # along the shore; two catchments in the range feed two fan deltas
    z = np.interp(XK, [0, 2.0, 4.3, 4.5, 5.2, 5.5, 7.0, 16],
                  [500, 150, 3, 0, -8, -40, -300, -500])
    z = smooth(z, 2) + noise(1.0, 24, 6)
    catch = (np.exp(-((YK - 2.5) / 0.8) ** 2) +
             np.exp(-((YK - 7.5) / 0.8) ** 2)) * (XK < 1.8)
    return dict(
        title='Reef gap fans: fringing reef cut by fan deltas',
        process='arid coast with a steep range, a gravelly piedmont and a '
                'shallow reef platform along the shore; two catchments in '
                'the range shed sheet floods that build fan deltas at y = 2.5 '
                'and 7.5 km; carbonate grows on the platform where the water '
                'is clear, less where the fans bring in sediment',
        analog='Fringing reefs of the Gulf of Aqaba between Eilat and '
               'Nuweiba, with gaps at the wadi fan deltas',
        check='Fan deltas building out at y = 2.5 and 7.5 km, with turbid '
              'water off them (TURBIDITY_MAP about 0.13 m/ka, against 0.03 '
              'm/ka off the rest of the coast); a belt of carbonate, up to '
              '7.5 m thick at the outer edge of the platform, between and '
              'beyond the fans, and a gap about 4 km wide opposite each fan, '
              'where fan-delta sand and gravel lie instead. In the first step '
              'the reworking of the initial shore makes the water turbid all '
              'along the coast, so the reef starts after about 6 ka. How '
              'thick the reef gets depends on the sediment of the fans, which '
              'is not measured: with half the sed_factor it reaches 22 m. '
              'With twice the rounds of a step ([time] rounds) the final '
              'surface differs by 0.10 m rms.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'catchments': ('SOURCES', catch)},
        curves={**_curves('disp_level', 'carb_level'),
                'carb_clarity': (CARB_CLARITY, 'carbonate growth multiplier '
                                 'vs turbidity (m/ka)')},
        toml=_sed(MIXED, [0.3, 0.5, 0.2, 0.0]) + _time(2, 50, 0) +
        _disp(0.02) + _sheet_flow(0.07, 2e6, 2000, 'catchments',
                                  'rain over the catchments') +
        _growth(1.0, 4) +
        'clarity_curve = { include = "{D}/curves/carb_clarity.toml" }\n')


# Porosity of young sediment falling with burial (Athy's law); muds start
# loose and compact fastest
def _compaction(porosity, decay):
    return ('[compaction]\n'
            f'porosity = [{", ".join(f"{v:g}" for v in porosity)}]'
            '  # at the surface, per sediment\n'
            f'decay_length = [{", ".join(f"{v:g}" for v in decay)}]'
            '  # m, depth where the porosity falls to 1/e\n')


@example
def compacting_mud_delta():
    z = _shelf(25)
    sub = np.clip((XK - 3.0) / 5.0, 0, 1)               # basinward ramp
    src = [_river(5000, 400, 0.1, 0.8, 3.0)]  # high supply: thick muds
    return dict(
        title='Compacting mud delta: a muddy delta sinking under its own '
              'weight',
        process='mud-rich river delta on a slowly subsiding shelf, its '
                'muds compacting as they are buried',
        analog='Mississippi River delta plain, Louisiana (subsidence by '
               'compaction of Holocene muds)',
        check='A mud-rich delta (83 % mud, 36 km3 in 1 ka) spreads over the '
              'shelf, 3-4 m thick on average and up to 9.1 m, and builds the '
              'coast 24 km out. The sand (17 %) stays along the river belts; '
              'beyond x = 50 km 88 % is mud. Horizons sink after they form '
              'where mud thickens over them, by up to 0.08 m (summary: '
              'horizon lowering by compaction): the deposit is thin and only '
              '1 ka old. The volume balance of the run shows compaction '
              'taking 0.29 km3, 0.8 % of the deposit.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) + _time(2, 50, 0) +
        _disp(0.03) + _channel(src, rework=0.05, comment='muddy trunk river')
        + '[[tectonics]]\nfactor = -0.3  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _compaction([0.35, 0.45, 0.75], [2000, 1500, 300]))


def _fault(factor, trace, comment='', **kw):
    s = f'[[fault]]{"  # " + comment if comment else ""}\n'
    s += f'factor = {factor:g}  # m/ka\n'
    for k, v in kw.items():
        s += f'{k} = {v}\n'
    return s + 'trace = [\n' + fmt_rows(trace) + '\n]\n'


@example
def relay_ramp_rift():
    z = profile([0, 4, 16], [60, 8, -25]) + noise(0.5, 26, 6)
    f1 = [[5000, 500], [5000, 6500]]     # western fault, south
    f2 = [[7000, 4000], [7000, 9500]]    # eastern fault, north
    src = [_river(5250, 300, 0.01, 0.03, 0.03),  # through the relay ramp
           _river(2000, 100, 0.004, 0.006, 0.002)]  # over the footwall
    common = dict(type='"normal"', dip=60, hw_side='1  # hanging wall east',
                  hw_decay=3000, fw_decay=1500, fw_ratio=0.2,
                  taper='"elliptical"')
    return dict(
        title='Relay ramp rift: two overlapping normal faults that link',
        process='two en-echelon normal faults overlapping across a relay '
                'ramp; a river enters the rift through the ramp; the faults '
                'hard-link through the ramp half way through the run; the '
                'faults move at the start of each step, in two sub-steps',
        analog='relay ramps of the Gulf of Suez rift, Egypt, and of the '
               'Gulf of Corinth rift, Greece',
        check='Before linkage (40 ka) two hanging-wall depocentres, about 28 '
              'm of subsidence each, are separated by the relay ramp (about '
              '13 m at x = 6.2, y = 5.2 km), which carries the river into the '
              'rift; the log reports the link. After it a diagonal breaching '
              'fault cuts the ramp and the joined fault subsides along its '
              'whole length: at the ramp from 0.33 to about 0.97 m/ka, and '
              'its fill thickens from 24 m at the link to 86 m at the end. '
              'The summary shows the faulted area growing (fault subsidence '
              'first step: max 0.89 m/ka over 53 km2; last step: max 1.05 '
              'm/ka over 60 km2) and wedges thickening into the faults (max '
              '102 m). The rivers fill the rift (3.4 km3) and build the coast '
              '6.8 km out. With [time] rounds = 2 the error of the step can '
              'be seen (examples/step_error.py).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.03) +
        _channel(src, rework=0.1, comment='relay river and footwall stream')
        + _fault(1.0, f1, 'western fault: links to the eastern one',
                 **common, link_to=2,
                 link_threshold='40  # m of slip: links at 40 ka',
                 time_curve='[[0, 1], [40, 1], [40.5, 1.6], [100, 1.6]]'
                 '  # faster once linked: 1.6 x longer')
        + _fault(1.0, f2, 'eastern fault', **common))


# Regional subsidence: the plate bends under the deposit and the water
# (flexure), and the lithosphere stretched by an older rift cools and sinks
# (thermal subsidence)
@example
def flexural_sag_delta():
    z = profile([0, 2, 9, 12, 16], [60, 0, -20, -70, -90]) + \
        noise(0.3, 27, 6)                               # shelf edge 10 km
    beta = 1.2 + 0.8 * np.clip((XK - 2.0) / 12.0, 0, 1) + \
        0.3 * gauss(12.0, 5.0, 3.0)                     # stretched eastward
    src = [_river(5000, 400, 0.01, 0.04, 0.06)]
    return dict(
        title='Flexural sag delta: a shelf-edge delta loading a cooling '
              'rift margin',
        process='river delta building over a passive margin 2 Myr after '
                'rifting: the stretched lithosphere cools and sinks '
                '(stretching factor 1.2 in the west to 2.2 in the east), '
                'and a thin elastic plate (Te 1 km) bends under the '
                'deposit and the water filling the space',
        analog='post-rift deltas of the Nile and Niger margins, whose '
               'thick deltaic wedges are carried by flexural and thermal '
               'subsidence',
        check='Thermal subsidence grows eastward with the stretching, from '
              'about 1.3 m in the west to about 4.7 m over the most stretched '
              'area in 200 ka (summary: thermal subsidence at the end). The '
              'delta is large (378 km3, 3 Mt a year for 200 ka) and builds '
              'the coast 62 km out. Its load bends the plate down by up to 57 '
              'm under the thickest deposit (85 m, near the old coast) over a '
              'band wider than the delta, and up by about 1 m beyond it '
              '(summary: flexural deflection at the end, positive down): most '
              'of the room for the deposit is made by its own weight.',
        maps={'bathymetry': ('BATHYMETRY', z), 'beta': ('THERMAL_BETA',
                                                        beta)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(5, 40, 0) +
        _disp(0.02) + _channel(src, rework=0.08, comment='trunk river') +
        '[flexure]\nelastic_thickness = 1000  # m: flexural parameter '
        'about 5 km\nmantle_density = 3300  # kg/m3\n'
        'sediment_density = 2300  # deposits\nwater_density = 1030\n' +
        '[thermal]\nbeta = "{D}/maps/beta.grid"  # stretching factor\n'
        'rift_end = -2000  # ka: stretching ended 2 Myr before the start\n'
        'time_constant = 62800  # ka\n')


# Lateral motion: the sediment columns move with the fault blocks
@example
def offset_fan_belt():
    z = profile([0, 4, 5, 11, 16], [70, 14, 10, 0, -30]) + \
        noise(0.5, 28, 6)                       # mountain front at 4.5 km
    trace = [[4500, -1000], [4500, 11000]]               # runs north
    src = [_river(3500, 200, 0.01, 0.04, 0.03),
           _river(7000, 200, 0.01, 0.04, 0.03)]
    return dict(
        title='Offset fan belt: river fans carried along a strike-slip '
              'fault',
        process='two rivers cross a dextral strike-slip fault at the foot '
                'of an upland; the eastern block, with the fans built on '
                'it, moves south past the western block (20 m/ka, 2 km in '
                '100 ka); the sediment columns move with the blocks',
        analog='alluvial fans offset along the Dead Sea Transform '
               '(Arava valley) and streams offset by the San Andreas '
               'fault (Carrizo Plain)',
        check='No vertical motion on the straight fault (fault subsidence 0): '
              'the blocks only slide, and the log budget shows the lateral '
              'motion. Each block carries its columns 1 km, the eastern one '
              'south and the western one north: the base is offset by -1 to 1 '
              'km in y and none in x, the mid-run layer by half that '
              '(summary: lateral offset). The rivers leave the upland at the '
              'fault; their fans are dragged south with the eastern block '
              'while new fans build at the river exits, so the deposit (0.76 '
              'km3) forms a belt along the fault, about 11 m thick at x = 4-6 '
              'km, with a seam at the fault; a second belt of 12-18 m lies at '
              'the coast, which moves 2.5 km out. Where a block moves in over '
              'the grid edge (south-west, north-east) the edge columns are '
              'copied in.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.03) + _channel(src, rework=0.1, comment='upland rivers') +
        _fault(20.0, trace, 'dextral fault: the columns move', type='"dextral"',
               dip=80, hw_side='1  # eastern block (right of the trace)',
               hw_decay=2000, taper='"none"  # continues off the grid',
               lateral='true',
               lateral_decay='0  # rigid blocks'))


@example
def listric_rollover_delta():
    z = profile([0, 3, 6, 16], [15, 2, -20, -60]) + noise(0.5, 29, 6)
    trace = [[6000, -1000], [6000, 11000]]               # runs north
    src = [_river(3000, 300, 0.002, 0.008, 0.012),
           _river(7000, 300, 0.002, 0.008, 0.012)]
    return dict(
        title='Listric rollover delta: growth fault with inclined shear',
        process='a listric normal fault (dip 60 at the surface, flattening '
                'into a detachment at 3 km) cuts a delta shelf; the hanging '
                'wall collapses by antithetic inclined shear (60 degrees), '
                'so it subsides most at the fault and rolls over toward it; '
                'two rivers feed the delta across the fault',
        analog='syn-depositional growth faults of the Niger Delta and the '
               'Texas Gulf Coast (Frio Formation)',
        check='Fault subsidence per step is the same at the start and the end '
              '(constant slip, about 1.16 m/ka at the fault). After 150 m of '
              'slip the hanging wall has sunk about 115 m next to the fault, '
              'two thirds of that 2 km away and a seventh 6 km away '
              '(detachment depth / tan(dip), widened by the shear angle): a '
              'rollover basin dipping back toward the fault. The two delta '
              'branches keep pace with it: a growth wedge up to 141 m thick '
              'against the fault (3.8 km3, 58 % mud) thins to nothing within '
              '4 km, and the shoreline moves 5.0 km out, to 2 km beyond the '
              'fault; the deep basin farther east stays empty.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, rework=0.1, comment='delta rivers') +
        _fault(1.5, trace, 'listric growth fault', type='"normal"', dip=60,
               hw_side='1  # hanging wall east of the trace',
               fw_ratio=0.1, taper='"none"  # continues off the grid',
               profile='"inclined_shear"', detachment_depth=3000,
               shear_angle='60  # antithetic shear, from horizontal'))


@example
def blind_thrust_fold():
    z = profile([0, 4, 16], [60, 25, -5]) + noise(0.5, 30, 6)
    trace = [[9000, 10500], [9000, -500]]       # runs south: hanging wall west
    src = [_river(2500, 300, 0.004, 0.006, 0.006),
           _river(7500, 300, 0.004, 0.006, 0.006)]
    return dict(
        title='Blind thrust fold: fault-propagation fold with growth strata',
        process='a blind thrust (dip 30, tip 1.2 km deep) folds the plain '
                'above it by trishear (apex 60 degrees); the tip propagates '
                'upward twice as fast as the slip (P/S 2); two rivers from '
                'the upland cross the growing fold',
        analog='Wheeler Ridge fault-propagation fold (San Joaquin Valley, '
               'California) and the growth strata of Sant Llorenc de '
               'Morunys (south Pyrenees)',
        check='No surface break: the log gives at most 0.35 m of uplift per m '
              'of slip. After 200 m of slip the fold crest at x = 7.5 km '
              'stands about 70 m higher, the backlimb falls off westward and '
              'a forelimb about 2.5 km wide drops to the foreland (west-east '
              'section at y = 5 km); the tip rises from 1.2 to 1.0 km, which '
              'steepens the forelimb. The fold plunges to the north and south '
              '(elliptical taper, south-north section at x = 8 km). The '
              'rivers leave a backlimb basin with 5-6 m on average of gravel, '
              'sand and mud at x = 2-5 km, cross the fold in a few gaps and '
              'spread 7-9 m over the foreland; the crest keeps almost nothing '
              '(0.8 km3 in all).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, rework=0.2, comment='upland rivers') +
        _fault(2.0, trace, 'blind thrust', type='"reverse"', dip=30,
               hw_side='1  # hanging wall west of the trace (trace runs '
                       'south)',
               fw_ratio='-1  # foreland not uplifted',
               taper='"elliptical"  # fold plunges at both ends',
               profile='"trishear"',
               tip_depth='1200  # m below the surface',
               trishear_angle=60, propagation=2))


@example
def footwall_uplift_gulf():
    z = profile([0, 5, 6.5, 9, 16], [120, 30, 0, -80, -200]) + \
        noise(0.5, 31, 6)
    trace = [[6500, 0], [6700, 5000], [6500, 10000]]     # runs north
    src = [_river(3000, 300, 0.006, 0.006, 0.004),
           _river(7000, 300, 0.006, 0.006, 0.004)]
    return dict(
        title='Footwall uplift gulf: elastic dislocation on a rift margin',
        process='a normal fault (dip 50, from the surface to 10 km depth) '
                'moves an elastic crust: the hanging wall subsides and the '
                'footwall rises, both fading over several km (Okada '
                'solution, slip tapered toward the fault tips); rivers '
                'cross the rising footwall into the deepening gulf',
        analog='southern margin of the Gulf of Corinth (Greece): uplifted '
               'footwall terraces and Gilbert-type fan deltas',
        check='The log gives the response: at most 0.65 m of hanging-wall '
              'subsidence and 0.14 m of footwall uplift per m of slip, at the '
              'fault centre (step about sin(50) = 0.77 of the slip), less '
              'toward the tips. After 150 m of slip the footwall next to the '
              'fault has risen about 17 m, still about 9 m 2.5 km away, and '
              'the hanging wall has sunk about 85 m, still 20 m 8 km away: '
              'broad, smooth flanks, unlike the decay profile. The rivers cut '
              'into the rising upland and build fan deltas that merge into '
              'one body along the fault, 110 m thick at the fault and up to '
              '177 m at its front, 5.7 km out in the deep gulf (7.9 km3, one '
              'third gravel).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, rework=0.2, comment='footwall rivers') +
        _fault(1.5, trace, 'rift border fault', type='"normal"', dip=50,
               hw_side='1  # hanging wall east of the trace',
               taper='"elliptical"', profile='"elastic"',
               bottom_depth='10000  # m: lower edge of the fault'))


@example
def fault_bend_piggyback():
    z = profile([0, 5, 8, 16], [80, 30, 2, -25]) + noise(0.5, 32, 6)
    trace = [[6000, 10500], [6000, -500]]       # runs south: hanging wall west
    src = [_river(3000, 300, 0.006, 0.008, 0.008),
           _river(7000, 300, 0.006, 0.008, 0.008)]
    return dict(
        title='Fault-bend piggy-back basin: a thrust sheet over a ramp',
        process='a thrust sheet slides east (8 m/ka) from a lower flat at '
                '2 km depth up a 25 degree ramp onto an upper flat at '
                '400 m depth that runs on under the foreland; the ground '
                'passing over the ramp rises (fault-bend fold) and the sheet '
                'carries it, with the basin on its back, toward the '
                'foreland; two rivers from the hinterland cross the fold',
        analog='piggy-back (thrust-top) basins of the south-central '
               'Pyrenees (Ager and Tremp basins on the Montsec sheet) and '
               'the Pine Mountain thrust sheet, Appalachians',
        check='The log gives 0.42 m of uplift per m of slip (sin 25) between '
              'the surface ends of the two axial surfaces, 0.9 to 4.7 km west '
              'of the trace (x = 1.3 to 5.1 km), none elsewhere. The sheet '
              'moves 800 m east in 100 ka (lateral offset of the base 0.8 km, '
              'up to 1 km where a column is stretched at the front of the '
              'ramp): the ground lifted over the ramp is carried off it, so a '
              'flat-crested anticline about 340 m high forms between a back '
              'limb at x = 1.3-2 km and a forelimb pushed east to x = 5-6 km '
              '(west-east section at y = 5 km). The forelimb sheds a strip up '
              'to 97 m thick at its foot, and sediment is caught at the back '
              'limb; the rivers cut through the fold and spread 25 m of '
              'gravel, sand and mud over the plain in front of it (2.8 km3 in '
              'all).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, rework=0.2, comment='hinterland rivers') +
        _fault(8.0, trace, 'flat-ramp-flat thrust', type='"reverse"', dip=25,
               hw_side='1  # hanging wall west of the trace (trace runs '
                       'south)',
               taper='"none"  # continues off the grid',
               profile='"fault_bend"',
               detachment_depth='2000  # m: lower flat',
               flat_depth='400  # m: upper flat under the foreland',
               lateral='true  # the sheet carries its columns',
               lateral_decay=0))


@example
def detachment_fold_growth():
    z = profile([0, 3, 16], [10, -30, -60]) + noise(0.5, 33, 6)
    trace = [[9000, 10500], [9000, -500]]                # fold axis
    src = [_river(3000, 300, 0.002, 0.008, 0.012),
           _river(7000, 300, 0.002, 0.008, 0.012)]
    return dict(
        title='Detachment fold growth strata: a fold rising in a delta '
              'front',
        process='shortening of 1 m/ka over a detachment at 1.5 km depth '
                'folds the shelf into an anticline 6 km wide that plunges '
                'to the north and south; two deltas build out from the '
                'west toward and over the growing fold',
        analog='growth strata over detachment folds of the Niger Delta '
               'toe and of the Zagros (Dezful embayment)',
        check='The log gives 0.5 m of crest uplift per m of shortening (1.5 '
              'km depth / 3 km half-width) at the fold centre, less toward '
              'its ends. The crest rises about 50 m in 100 ka at the centre. '
              'The deltas fill the syncline west of it with about 40 m (x = '
              '2-7 km), whose layers thin and onlap onto the rising limb '
              '(growth strata, west-east section at y = 5 km); the coast '
              'reaches the fold after about 90 ka and stands behind its crest '
              'at the end, 9 km out. East of the fold the sea floor keeps '
              'almost no deposit (2.6 km3 in all, 62 % mud).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, rework=0.1, comment='delta rivers') +
        _fault(1.0, trace, 'shortening taken up by the fold',
               type='"reverse"', hw_side=1, taper='"elliptical"',
               profile='"detachment_fold"',
               detachment_depth='1500  # m',
               fold_width='3000  # m: half-width'))


def _stream_power(k, runoff, transport, plume=2000, comment=''):
    return (f'[stream_power]{"  # " + comment if comment else ""}\n'
            f'erodibility = {k:g}  # m/ka per (m3/s)^m at unit slope\n'
            f'm = 0.5  # discharge exponent\nn = 1  # slope exponent\n'
            f'runoff = {runoff:g}  # m/a of rain running off the land\n'
            f'transport = {transport:g}  # m3 per m3/s, unit slope and ka\n'
            f'sediment_erodibility = 2  # deposits erode twice as fast\n'
            f'plume_length = {plume:g}  # m\n')


@example
def thrust_range_foreland():
    z = profile([0, 6, 9, 16], [120, 20, 0, -40]) + noise(3.0, 34, 4)
    trace = [[6500, 8500], [6500, 1500]]        # runs south: hanging wall west
    return dict(
        title='Thrust range and foreland: a rising range cut by rivers',
        process='a thrust ramp (dip 30, 1 m/ka of slip) under a coastal '
                'plain lifts a block 4 km wide and 7 km long, plunging at '
                'its ends, at 0.5 m/ka into a range over 500 ka; rain '
                '(1 m/a of runoff) drains down the land along the steepest '
                'paths, through hollows and lakes, to the sea and cuts the '
                'range by stream power (detachment-limited incision); the '
                'debris builds fans at the foot of the range, fills the '
                'trough behind it and pushes the coast out',
        analog='young ranges at thrust fronts with transverse rivers, '
               'such as the Siwalik front of the Himalaya and the '
               'foothills of western Taiwan',
        check='The log gives 0.5 m of uplift per m of slip (sin 30) over the '
              'range (x = 2.5-6.5 km, y = 1.5-8.5 km, less toward its ends): '
              '250 m in 500 ka at the centre. Stream power lowers it by about '
              '1.7 km3 (a third of the 5.6 km3 of uplift): the crest only by '
              'about 20 m, the steep front and back by about 130 m at most, '
              'cut into valleys about 20-30 m deep that reach back into the '
              'range (south-north profile at x = 6 km). The debris builds '
              'gravelly fans up to about 90 m thick at the foot of the front '
              '(x = 6.6-7.5 km) and up to about 80 m thick in the trough '
              'behind the range (x = 1-2.4 km), sand over the coastal plain, '
              'and moves the coast about 2.9 km out (mean shoreline x = 8.8 '
              'to 11.7 km), with mud spread offshore. About 0.52 km3 reaches '
              'the sea and 0.14 km3 is carried off the grid, mostly mud in '
              'the plume.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': ([[-200, 0.5], [-60, 1], [-30, 2], [-15, 4],
                                [-5, 8], [0, 10], [5, 0.2], [400, 0.2]],
                               'dispersion multiplier vs elevation above '
                               'sea level (m): weak on land, where the '
                               'rivers shape the range')},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        _fault(1.0, trace, 'thrust ramp under the range', type='"reverse"',
               dip=30, hw_side='1  # hanging wall west of the trace',
               taper='"elliptical"  # the range plunges at its ends',
               profile='"fault_bend"', detachment_depth='2000  # m') +
        _stream_power(100, 1.0, 1e8, comment='rivers cutting the range'))


@example
def thrust_load_foredeep():
    z = profile([0, 5, 9, 16], [100, 30, 0, -30]) + noise(3.0, 35, 4)
    trace = [[5000, 10500], [5000, -500]]       # runs south: hanging wall west
    return dict(
        title='Thrust-load foredeep: a flexural foreland basin',
        process='a thrust ramp (dip 30, 2 m/ka of slip) lifts a sheet 4 km '
                'wide at 1 m/ka into a range over 500 ka; the thickened '
                'crust is a load (2600 kg/m3) on a thin elastic plate '
                '(Te 500 m), which bends down under and in front of the '
                'range; rivers cut the range by stream power and fill the '
                'foredeep, and the sea floods it',
        analog='flexural foreland basins in front of growing thrust '
               'belts: the Ebro basin (Pyrenees), the Swiss Molasse '
               '(Alps) and the Ganges foredeep (Himalaya), at a small '
               'scale',
        check='The log gives 0.5 m of uplift per m of slip over the sheet (x '
              '= 1-5 km) and lists the structural uplift density 2600 kg/m3 '
              'for the flexure. The plate bends down by up to about 200 m '
              'under the range (x = 3 km, y = 5 km), about 140 m in front of '
              'the thrust (x = 6 km), fading eastward to nothing at x = 13 km '
              'with a slight bulge (about 3 m up) beyond (summary: flexural '
              'deflection at the end, positive down; less toward the north '
              'and south ends of the grid, where the load stops). The range '
              'still rises to about 440 m. The foredeep in front of it sinks '
              'below sea level, the shoreline steps back about 2.3 km towards '
              'the thrust front (mean x = 8.9 to 6.6 km), and the debris of '
              'the range (about 4.1 km3 eroded) fills it with a wedge that '
              'thickens toward the front: about 200 m of gravel and sand at '
              'its foot, thinning to about 16 m, mostly mud, 4 km out '
              '(west-east section at y = 5 km); a river keeps a gap through '
              'the range near y = 4 km, and the hinterland trough behind the '
              'range fills with 30 to 60 m, and up to 270 m against the back '
              'of the thrust sheet.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': ([[-200, 0.5], [-60, 1], [-30, 2], [-15, 4],
                                [-5, 8], [0, 10], [5, 0.2], [400, 0.2]],
                               'dispersion multiplier vs elevation above '
                               'sea level (m): weak on land, where the '
                               'rivers shape the range')},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        _fault(2.0, trace, 'thrust ramp under the range', type='"reverse"',
               dip=30, hw_side='1  # hanging wall west of the trace',
               taper='"none"  # continues off the grid',
               profile='"fault_bend"', detachment_depth='2000  # m') +
        _stream_power(100, 1.0, 1e8, comment='rivers cutting the range') +
        '[flexure]\nelastic_thickness = 500  # m: flexural parameter about 3 km\n'
        'mantle_density = 3300  # kg/m3\n'
        'sediment_density = 2300  # deposits\nwater_density = 1030\n'
        'tectonic_density = 2600  # the thrust sheet loads the plate\n')


_RANGE_DISP = ([[-200, 0.5], [-60, 1], [-30, 2], [-15, 4], [-5, 8], [0, 10],
                [5, 0.2], [400, 0.2]],
               'dispersion multiplier vs elevation above sea level (m): '
               'weak on land, where rivers and hillslopes shape the range')


def _hillslope(k, sc=0, comment=''):
    s = (f'[hillslope]{"  # " + comment if comment else ""}\n'
         f'diffusivity = {k:g}  # m2/ka: soil creep on land\n')
    if sc:
        s += f'critical_slope = {sc:g}  # non-linear creep near this slope\n'
    return s


@example
def orographic_range_rain():
    z = profile([0, 6, 9, 16], [120, 20, 0, -40]) + noise(3.0, 36, 4)
    trace = [[6500, 8500], [6500, 1500]]        # runs south: hanging wall west
    return dict(
        title='Orographic range: rain on the windward front, hillslope creep',
        process='the thrust range of example 34 (dip 30, 1 m/ka of slip, '
                'fault-bend fold) rises in a wind from the sea in the east; '
                'the rain (0.6 m/a of runoff at sea level) doubles every km '
                'of height and grows on slopes facing the wind, so the '
                'eastern front is wetter than the western back slope; '
                'rivers cut it by stream power and soil creep (hillslope '
                'diffusion, non-linear near a slope of 0.6) rounds the '
                'valley sides; the erosion and exhumation of each step are '
                'written as maps',
        analog='ranges with a windward-lee rainfall contrast, such as the '
               'Southern Alps of New Zealand and the Olympic Mountains '
               '(Washington), at a small scale',
        check='The log lists the orographic rain (gradient 1 per km, wind '
              'from 90 degrees, windward factor 20) and the hillslope '
              'diffusivity. Over 500 ka the EXHUMATION map (eroded thickness '
              'summed since the start; structure_analysis.py gives its mean '
              'along y = 5 km per km) is about three times as large on the '
              'eastern, windward front of the range (x = 5-6.5 km, mean about '
              '95 m) as on its western back slope (x = 2.5-4 km, about 32 m); '
              'without the orographic rain the two are close (about 52 and 44 '
              'm). Hillslope creep moves about 0.3 km3 of ground into the '
              'valleys and onto the plains at the foot of the range. The fans '
              'at the foot of the eastern front are up to about 85 m thick, '
              'the fill of the trough behind the range up to about 105 m.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': _RANGE_DISP},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        _fault(1.0, trace, 'thrust ramp under the range', type='"reverse"',
               dip=30, hw_side='1  # hanging wall west of the trace',
               taper='"elliptical"  # the range plunges at its ends',
               profile='"fault_bend"', detachment_depth='2000  # m') +
        _stream_power(100, 0.6, 1e8, comment='rivers cutting the range') +
        'rain_gradient = 1  # rain doubles every km of height\n'
        'wind_azimuth = 90  # wind from the east (the sea)\n'
        'windward_factor = 20  # more rain on slopes facing the wind\n' +
        _hillslope(20, 0.6, 'soil creep on the slopes') +
        '[maps]\nerosion = true  # EROSION and EXHUMATION of every step\n')


@example
def critical_taper_wedge():
    z = profile([0, 9, 12, 16], [100, 10, 0, -30]) + noise(2.0, 37, 4)
    traces = [[[3500, 10500], [3500, -500]], [[6000, 10500], [6000, -500]],
              [[8500, 10500], [8500, -500]]]
    kw = dict(type='"reverse"', dip=30, hw_side=1,
              taper='"none"  # continues off the grid',
              profile='"fault_bend"', detachment_depth='1500  # m')
    return dict(
        title='Critical-taper wedge: thrusts that break forward in turn',
        process='three thrusts 2.5 km apart over a detachment at 1.5 km '
                'depth (dip 30, 2 m/ka of slip each when active) take the '
                'shortening one at a time: a new thrust starts in front of '
                'the wedge when its surface slopes at the critical taper '
                '(3 degrees) from its highest crest to the next thrust, an '
                'inner thrust slips out of sequence when the wedge is below '
                'it; rivers erode the wedge and fill the foreland',
        analog='forward-breaking thrust wedges with out-of-sequence '
               'thrusting, such as the Taiwan foothills and the sub-Andean '
               'belt of Bolivia, at a small scale',
        check='The log reports when each thrust starts (in sequence, from '
              'west to east: the middle one at 150 ka and the eastern one at '
              '360 ka, each once the wedge reaches the critical taper of 3 '
              'degrees) and when an inner one slips out of sequence to build '
              'the wedge back up (the western one from 160 ka, the middle one '
              'from 370 ka). The crests rise in turn, the middle one highest '
              '(about 330, 440 and 290 m at the end, at x = 1.5, 3.3 and 5.5 '
              'km); the surface of the wedge falls by about 4.5 degrees from '
              'the highest crest to the foreland at the end. The FAULT_THROW '
              'of each step shows which thrust slipped (structure_analysis.py '
              'lists where the largest throw is through time). The rivers cut '
              'the crests (EXHUMATION up to about 350 m) and the debris fills '
              'the lows between the sheets and the foreland in front of the '
              'active thrust.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': _RANGE_DISP},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 60, 0) +
        _disp(0.04) +
        ''.join(_fault(2.0, t, f'thrust {i + 1}', **kw)
                for i, t in enumerate(traces)) +
        '[thrust_sequence]  # one thrust at a time\n'
        'faults = [1, 2, 3]  # hinterland to foreland\n'
        'rule = "taper"\n'
        'critical_taper = 3  # degrees\n' +
        _stream_power(50, 0.5, 1e8, comment='rivers cutting the wedge') +
        _hillslope(10, comment='soil creep on the slopes') +
        '[maps]\nerosion = true  # EROSION and EXHUMATION of every step\n')


@example
def trishear_folded_layers():
    z = profile([0, 16], [-3, -12]) + noise(0.5, 38, 6)
    trace = [[9000, 10500], [9000, -500]]       # hanging wall west
    sl = [[0, 0], [150, 150], [250, 180]]
    return dict(
        title='Trishear folded layers: a blind thrust folds a carbonate '
              'platform',
        process='a carbonate platform keeps up with a fast sea-level rise '
                'for 150 ka (pre-growth beds, about 150 m); then a blind '
                'thrust (dip 30, 2 m/ka, upper tip 400 m deep, apex 60 '
                'degrees, P/S 1) folds it by trishear for 100 ka while the '
                'platform keeps growing over the fold; the buried layers '
                'move with the displacement at their own depth '
                '(fold_layers), so the older beds, nearer the tip, fold '
                'more tightly than the surface and the growth strata',
        analog='fault-propagation folds with growth strata such as the '
               'Sant Llorenc de Morunys fold (south Pyrenees) and the '
               'folded carbonate platforms of the Zagros',
        check='The log reports the folding of buried layers. The platform '
              'keeps up with the sea-level rise: about 150 m of pre-growth '
              'beds (0-150 ka). In the west-east section at y = 5 km the '
              'horizons are folded over the tip, and the older the horizon '
              'the steeper and narrower its forelimb: about 23.5 degrees '
              'over 100 m for the oldest, 15 degrees over 200 m in the '
              'middle of the pre-growth beds, about 10 degrees in the '
              'growth strata and 8.4 degrees at the surface (structure_'
              'analysis.py with --x 6 12). With fold_layers = false all '
              'pre-growth horizons keep one forelimb (14 degrees over 200 '
              'm). The growth strata (150-250 ka) thin from about 30 m off '
              'the fold to 0-2 m over the crest, which grows up to sea '
              'level. HORIZON_SHIFT holds how far each horizon moved apart '
              'from the surface: up to about 40 m on the forelimb.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('carb_level'),
                'sea_level': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.1, 0.4, 0.4, 0.1]) +
        _time(2.5, 100, 0, 'sea_level') +
        '[[dispersion]]\nstrength = 0.02\n' +
        _growth(1.2, 4) +
        _fault(2.0, trace, 'blind thrust', type='"reverse"', dip=30,
               hw_side='1  # hanging wall west of the trace',
               fw_ratio='-1  # foreland not uplifted',
               taper='"elliptical"  # the fold plunges at both ends',
               profile='"trishear"',
               tip_depth='400  # m below the surface',
               trishear_angle=60, propagation=1,
               time_curve='[[0, 0], [150, 0], [150.5, 1], [250, 1]]  '
                          '# starts at 150 ka') +
        '[structure]\nfold_layers = true  # buried layers fold at their '
        'own depth\nfold_depth_step = 10  # m\n')


@example
def thrust_stack_repeat():
    z = profile([0, 4, 7, 16], [40, 5, -15, -30]) + noise(0.5, 39, 6)
    traces = [[[6000, 10500], [6000, -500]], [[9000, 10500], [9000, -500]]]
    src = [_river(3000, 300, 0.01, 0.03, 0.03),
           _river(7000, 300, 0.01, 0.03, 0.03)]
    kw = dict(type='"reverse"', dip=30, hw_side=1,
              taper='"none"  # continues off the grid',
              profile='"fault_bend"', detachment_depth='1500  # m',
              lateral='true  # the sheet carries its columns',
              lateral_decay=0)
    return dict(
        title='Thrust stack: imbricates carry their hanging wall over the '
              'basin fill',
        process='deltas fill a basin for 100 ka; then two emergent thrusts '
                '(dip 30, 10 m/ka) break forward one after the other '
                '(thrust sequence by slip: 600 m on the western one, then '
                'the eastern one); each carries its hanging wall east over '
                'the footwall (stack_thrusts), so the basin fill in front '
                'of it is overridden and buried under the sheet: a repeated '
                'section, summed in FAULT_BURIED',
        analog='imbricate thrust stacks with repeated sections, such as '
               'the foothills of the Canadian Rockies and the Moine thrust '
               'belt (Scotland), at a small scale',
        check='The log lists the thrust sequence and reports when the eastern '
              'thrust takes the slip (after 600 m on the western one, at 160 '
              'ka). Each sheet moves east over its footwall by its heave: '
              'FAULT_BURIED shows a strip east of each trace where the basin '
              'fill of the footwall now lies under the sheet, about 0.5 km '
              'wide and 23-47 m thick (thicker towards the basin) at x = 6 '
              'km, about 0.3 km wide and 29-40 m thick at x = 9 km, about '
              '0.29 km3 in all (structure_analysis.py). Without stack_thrusts '
              'the sheet stops at the trace and the overridden columns are '
              'lost. With twice the rounds of a step ([time] rounds) the '
              'deposit is 5 % smaller.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 100, 0) +
        _disp(0.04) + _channel(src, rework=0.2, comment='delta rivers') +
        ''.join(_fault(10.0, t, f'thrust {i + 1}',
                       time_curve='[[0, 0], [100, 0], [100.5, 1], [200, 1]]'
                                  '  # starts at 100 ka', **kw)
                for i, t in enumerate(traces)) +
        '[thrust_sequence]  # forward-breaking\n'
        'faults = [1, 2]\nrule = "slip"\nslip = 600  # m on each before the '
        'next\n' +
        '[structure]\nstack_thrusts = true  # hanging wall over the '
        'footwall\n')


def _slope_failure(angles, runout, fine=0, turb=0.5, comment=''):
    s = (f'[slope_failure]{"  # " + comment if comment else ""}\n'
         f'critical_angle = [{", ".join(f"{a:g}" for a in angles)}]'
         '  # degrees, per sediment: steeper ground fails\n'
         f'runout_angle = {runout:g}  # degrees: debris flows stop on '
         'gentler ground\n')
    if fine:
        s += (f'fine_diameter = {fine:g}  # mm: finer grains run on as '
              'turbidity currents\n'
              f'turbidite_angle = {turb:g}  # degrees: where they stop\n')
    return s


@example
def fan_delta_collapse():
    # As sheetflood_fan_delta, but the coast drops at 20 degrees into a deep
    # basin with a flat floor (fronts in the western Gulf of Corinth: 15 to 35
    # degrees); the fan-delta front steepens until it fails
    z = np.interp(XK, [0, 2.0, 4.3, 4.5, 5.32, 6.32, 16],
                  [500, 150, 3, 0, -300, -320, -330])
    z = smooth(z, 2) + noise(1.0, 40, 6)
    catch = np.exp(-((YK - 5.0) / 1.2) ** 2) * (XK < 1.8)
    return dict(
        title='Fan-delta collapse: slumps, debris lobes and turbidites',
        process='sheet floods from a steep range build a fan delta over a '
                'coast that drops at 20 degrees into a basin 300 m deep; the '
                'front fails where it is steeper than its critical angle (30 '
                'degrees for gravel, 20 for sand, 8 for mud); the failed mass '
                'runs out as debris flows that stop on ground gentler than 2 '
                'degrees, and the mud runs on as turbidity currents down to '
                '0.3 degrees',
        analog='Fan deltas of the Gulf of Corinth (Greece), whose fronts '
               'fail in slumps that feed debris lobes and turbidites on '
               'the basin floor',
        check='The front of the fan delta fails in every step: 0.054 km3 in '
              '100 ka (SLOPE_FAILURE_MAP and the line "Slope failure" of the '
              'log), 71 % of it opposite the fan (y = 4-6 km). It fails near '
              'the top of the front (x = 4.6-4.8 km), at most 5 m at a node '
              'in a step, and settles as a lobe up to 25 m thick at its foot '
              '(x = 5.4-6.8 km). Without [slope_failure] the sediment stays '
              'on the front: up to 79 m thick there against 33 m, and slopes '
              'of up to 33 degrees against 23. The coast holds its place at '
              'the fan and goes back 0.3 km to the north and south, where no '
              'sediment arrives. Little mud (0.002 km3) runs on as turbidity '
              'currents, as the deposit is mostly sand and gravel, coarser '
              'than the fronts of the analog. The volume that fails depends '
              'strongly on the slope of the bed at the start, so it is no '
              'test against nature; a step of 2 ka holds the sum of many '
              'failures, not single events. With twice the rounds of a step '
              '([time] rounds) the final surface differs by 0.26 m rms.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'catchment': ('SOURCES', catch)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.3, 0.5, 0.2]) + _time(2, 50, 0) +
        _disp(0.02) + _sheet_flow(0.07, 2e6, 2000, 'catchment',
                                  'rain over the catchment') +
        _slope_failure([30, 20, 8], 2, 0.05, 0.3, 'delta-front collapse'))


def _karst(rate, soluble, cover, comment=''):
    return (f'[karst]{"  # " + comment if comment else ""}\n'
            f'rate = {rate:g}  # m of soluble sediment dissolved per ka '
            'above the sea\n'
            f'soluble = [{", ".join(str(i) for i in soluble)}]  # sediments '
            'that dissolve\n'
            f'cover = {cover:g}  # m of insoluble sediment that seals the '
            'surface\n')


@example
def karst_cycle_platform():
    # Flat-topped carbonate platform with a margin at x = 10 km; sea level
    # swings 20 m in 40 ka cycles while rising slowly, so every lowstand
    # exposes the platform top
    z = profile([0, 10.0, 11.0, 16], [-4, -6, -40, -300]) + \
        noise(0.4, 41, 6)
    sl = sine_sealevel(200, 2, 0, 10, 40, trend=0.05)
    return dict(
        title='Karst cycle platform: exposure surfaces on a carbonate '
              'platform',
        process='carbonate growth on a flat-topped platform under glacial '
                'sea-level cycles (20 m swings every 40 ka, rising 10 m in '
                '200 ka); each lowstand exposes the platform top, where '
                'rain dissolves the carbonate at 0.1 m/ka (0.5 m of '
                'insoluble cover would seal it, but the grown carbonate is '
                'pure and leaves no residue)',
        analog='Pleistocene of the Bahamas and Florida Keys (stacked '
               'highstand units separated by karstified exposure surfaces '
               'and terra rossa)',
                check='Five exposure periods of about 30 ka (EXPOSURE_MAP), '
                      'one per lowstand, from 14-44 ka to 172-200 ka; the '
                      'slope (x > 11.3 km) stays under water. Each period '
                      'dissolves about 3 m of the platform top (KARST_MAP), '
                      '15 m in all, 1.6 km3 against 4.4 km3 grown (volume '
                      'balance, row "karst"). Most of it is grown again in '
                      'the next highstand, so the platform ends only about 3 '
                      'm thinner (20 m of carbonate against 23 m without '
                      '[karst]); in the section each highstand unit is cut by '
                      'an exposure surface where its top was dissolved, with '
                      'no layers from the exposed steps.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level', 'carb_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.0, 0.3, 0.7, 0.0]) +
        _time(2, 100, sl[0][1], 'sealevel') + _disp(0.02) +
        _growth(1.0, 4) + _karst(0.1, [4], 0.5, 'dissolution when exposed'))


def _tide(rng, factor, uc, comment=''):
    return (f'[tide]{"  # " + comment if comment else ""}\n'
            f'range = {rng:g}  # m, tidal range\n'
            f'factor = {factor:g}  # m/ka, erosion rate scale\n'
            f'critical_velocity = [{", ".join(f"{u:g}" for u in uc)}]'
            '  # m/s, per sediment\n')


@example
def macrotidal_estuary():
    # Coastal plain 2.5-3.5 m above sea level (above high water) cut by a
    # funnel-shaped embayment
    # 0.6 km wide at its head (x = 3 km) and 6 km wide at its mouth
    # (x = 11 km), a few m deep; open shelf beyond
    z = profile([0, 3.0, 11.0, 13.0, 16], [3.5, 3.0, 2.5, -12, -25])
    half = np.clip(0.3 + 2.7 * (XK - 3.0) / 8.0, 0.3, 3.0)
    inside = np.exp(-((YK - 5.0) / half) ** 4) * (XK > 2.6)
    z = z - inside * (z - profile([0, 3.0, 11.0, 13.0, 16],
                                  [-1.0, -1.5, -6.0, -12, -25]))
    z += noise(0.3, 42, 6)
    src = [_river(5000, 300, 0.0, 0.004, 0.012, x=100)]
    return dict(
        title='Macrotidal estuary: mud flats and tidal channels',
        process='a river brings sand and mud to the head of a funnel-shaped '
                'estuary with a 4 m tidal range; the tidal prism drains '
                'through the estuary, its currents scour the channels where '
                'they are faster than the critical velocity of the grains '
                '(sand 0.35 m/s, mud 0.2 m/s) and the load settles where '
                'the water is quiet',
        analog='Severn estuary and Bristol Channel (UK); Cobequid Bay - '
               'Salmon River estuary, Bay of Fundy (Canada)',
        check='Peak tidal currents (TIDE_VELOCITY_MAP) stay between 1.4 and '
              '2.5 m/s at the fastest node, and the fastest twentieth of the '
              'nodes runs above 0.9 to 1.4 m/s; measured spring tides in the '
              'Severn reach 1 to 2 m/s, and up to 2.5 m/s in some channels. '
              'The estuary fills by 4.5 m on average, three quarters mud, and '
              'the coast moves 11 km out. The tides keep channels open at the '
              'mouth: 5 m deep at x = 52.5 km, 6 m at 55 km and 8 m at 57.5 '
              'km. Further in they fill, where the Severn keeps its channels. '
              'A few channels one cell wide run straight along the grid. '
              'Without [tide] the estuary fills to sea level, with no channel '
              'west of x = 57 km, and the coast moves 14 km out. The tides '
              'need up to 16000 passes a call, so [stability] raises their '
              'cap; with the default cap they would stop early, with a '
              'warning.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(2, 50, 0) +
        '[stability]\ncap_factor = 50  # the tides need up to 16000 passes a call\n'
        + _disp(0.02) + _channel(src, rework=0.1, comment='river') +
        _tide(4, 0.02, [1.0, 0.35, 0.2], 'semidiurnal tide'))


def _pelagic(rate, comp, hemi, hcomp, shore, mind, fulld, carb, lyso, ccd,
             comment=''):
    return (f'[pelagic]{"  # " + comment if comment else ""}\n'
            f'rate = {rate:g}  # m/ka, pelagic rain\n'
            f'composition = [{", ".join(f"{v:g}" for v in comp)}]'
            '  # parts per sediment\n'
            f'hemipelagic = {hemi:g}  # m/ka at the shore\n'
            'hemipelagic_composition = '
            f'[{", ".join(f"{v:g}" for v in hcomp)}]\n'
            f'shore_length = {shore:g}  # m, decay away from the shore\n'
            f'min_depth = {mind:g}  # m, no rain in shallower water\n'
            f'full_depth = {fulld:g}  # m, full rain below\n' +
            (f'carbonate = [{", ".join(str(c) for c in carb)}]'
             '  # dissolves below the lysocline\n'
             f'lysocline = {lyso:g}  # m\n'
             f'ccd = {ccd:g}  # m, carbonate compensation depth\n'
             if ccd else ''))


@example
def pelagic_drape_ccd():
    # Coastal plain, shelf to x = 5 km, slope to a basin floor 1.4-1.8 km
    # deep; no river: the shelf, slope and basin get only the rain, moved
    # on by slope dispersion
    z = profile([0, 2.0, 5.0, 9.0, 16], [40, 0, -60, -1400, -1800]) + \
        noise(0.5, 43, 6)
    return dict(
        title='Pelagic drape and CCD: hemipelagic mud, carbonate ooze and '
              'a condensed basin floor',
        process='a sediment-starved margin where only rain arrives: '
                'hemipelagic mud, 0.3 '
                'm/ka at the shore falling off over 2.5 km, and pelagic '
                'carbonate ooze (80 % carbonate, 20 % clay) at 0.03 m/ka; '
                'the carbonate dissolves below the lysocline (900 m) and '
                'none reaches the floor below the CCD (1400 m)',
        analog='Pleistocene hemipelagic drape of the northern Gulf of '
               'Mexico slope; carbonate ooze above the CCD and red clay '
               'below it on the flanks of the Ontong Java Plateau',
        check='The rain (PELAGIC_MAP, row "pelagic" of the volume balance, '
              '2.0 km3) drapes the whole margin below 20 m of water: up to 53 '
              'm on the upper slope (x = 5-6 km, 0.11 m/ka), 24 m at 1 km '
              'depth and only 4-7 m on the basin floor in 500 ka, a condensed '
              'section of 8-14 m/Ma; the inner shelf gets little (the rain '
              'ramps up from 20 to 100 m of water). The ooze in the top layer '
              'rises offshore as the hemipelagic clay thins, from 13 % on the '
              'outer shelf to 35-40 % at 0.7-1.2 km depth, and vanishes below '
              'the CCD (x > 9 km, deeper than 1.4 km), where only clay is '
              'laid down (the composition map shows the carbonate belt on the '
              'slope). Without [pelagic] the slope and basin get nothing. '
              'With twice the rounds of a step ([time] rounds) the final '
              'surface differs by 0.12 m rms.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(PELAGIC, [0.4, 0.6, 0.0]) + _time(10, 50, 0) +
        _disp(0.005) +
        _pelagic(0.03, [0, 0.2, 0.8], 0.3, [0, 1, 0], 2500, 20, 100,
                 [3], 900, 1400, 'rain from the water column'))


def _organic(prod, stagnant=0, omz=None, comment=''):
    s = (f'[organic]{"  # " + comment if comment else ""}\n'
         f'productivity = {prod:g}  # gC/m2/a, primary production\n')
    if stagnant:
        s += (f'stagnant_depth = {stagnant:g}  # m of water trapped below '
              'the sill: anoxic\n')
    if omz:
        s += (f'omz_top = {omz[0]:g}  # m, oxygen-minimum zone\n'
              f'omz_bottom = {omz[1]:g}  # m\n')
    return s


@example
def silled_basin_source_rock():
    # Shelf deepening gently to 150 m at the east edge, with an enclosed
    # basin 600 m deep behind sills 100-150 m deep; only rain reaches it
    zb = profile([0, 1.5, 4.0, 16], [20, 0, -80, -150])
    bowl = np.clip(1 - ((XK - 9.0) / 4.0) ** 2 - ((YK - 5.0) / 3.5) ** 2,
                   0, None)
    z = zb - 470 * np.sqrt(bowl) + noise(0.5, 44, 6)
    return dict(
        title='Silled basin source rock: organic-rich mud under stagnant '
              'water',
        process='hemipelagic clay and pelagic ooze rain on a shelf and '
                'into an enclosed basin; the '
                'water below its sills is stagnant and anoxic, so more of '
                'the organic carbon of the surface production (250 '
                'gC/m2/a) is buried there than on the oxic shelf',
        analog='Cariaco Basin (Venezuela) and the Black Sea (laminated '
               'organic-rich muds); Kimmeridge Clay of the North Sea',
        check='The water below the sills (more than 100 m of it in the basin) '
              'holds no oxygen (OXYGEN_MAP 0 from x = 5 to 12 km) all through '
              'the run, while the shelf and the open water beyond the eastern '
              'sill stay oxic (1). The basin floor aggrades 16-22 m of clay '
              'and ooze in 500 ka (3-4 cm/ka) and its TOC (TOC_MAP) is 7-8 %, '
              'rising to 17 % and more high on its flanks, where less mud '
              'dilutes the carbon; the oxic shelf has 1-2 % and the water '
              'outside the sill 0.6 %. The run buries about 147 Mt of organic '
              'carbon; with stagnant_depth = 0 (no stagnation) the same basin '
              'gets 0.3-0.4 % TOC and the run buries about 36 Mt. A few nodes '
              'on starved sills reach 20-28 % (0.1 % of the deposits). With '
              'twice the rounds of a step ([time] rounds) the final surface '
              'differs by 0.20 m rms.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(PELAGIC, [0.4, 0.6, 0.0]) + _time(10, 50, 0) +
        _disp(0.005) +
        _pelagic(0.02, [0, 0.3, 0.7], 0.1, [0, 1, 0], 3000, 20, 100, [3],
                 0, 0, 'rain from the water column') +
        _organic(250, 100, comment='organic carbon (TOC)'))



def _salt(viscosity, comment=''):
    s = f'[salt]{"  # " + comment if comment else ""}\n'
    s += ('thickness = "{D}/maps/salt.grid"  # m\n'
          'roof = "{D}/maps/roof.grid"  # m of overburden at the start\n')
    return s + (f'viscosity = {viscosity:.0e}  # Pa s\n'
                'load_spread = 500  # m: the overburden spreads the load\n'
                'salt_density = 2200  # kg/m3\n'
                'overburden_density = 2300  # kg/m3\n')


@example
def salt_withdrawal_minibasins():
    # Delta shelf over a salt layer 600 m thick east of x = 6 km
    # (pinching out at x = 4 km) under 400 m of overburden, thinned to
    # about 50 m over three spots (seeds of diapirs)
    z = profile([0, 2, 5, 16], [40, 0, -15, -35]) + noise(0.3, 45, 6)
    salt = 600 * np.clip((XK - 4.0) / 2.0, 0, 1)
    roof = 400 - 350 * np.maximum.reduce([gauss(10.0, 2.0, 0.6),
                                          gauss(12.5, 7.5, 0.6),
                                          gauss(14.5, 3.5, 0.6)])
    src = [_river(5000, 400, 0.05, 0.2, 0.3)]
    return dict(
        title='Salt withdrawal minibasins: a delta sinking into salt',
        process='two rivers build a delta over a salt layer 600 m thick; '
                'the load of the delta drives the salt away from under it '
                '(withdrawal minibasins) toward three spots with a thin '
                'roof, which rise as diapirs',
        analog='northern Gulf of Mexico salt basin (Pliocene-Pleistocene '
               'minibasins); Lower Congo Basin, Angola',
        check='The delta crosses the whole salt basin in 200 ka (3.3 km3, the '
              'shoreline 11 km out), and its weight drives the salt '
              '(SALT_THICKNESS) from under it toward the three thin-roofed '
              'spots, which rise as diapirs by up to 90 m (TECTONICS), while '
              'the ground elsewhere sinks by up to 52 m. The delta cannot '
              'cover the domes: they stay as round gaps in the deposit, '
              'ringed by rim synclines. The fill is thickest over the salt '
              'edge (x = 5-6 km), up to 74 m; between x = 5 and 9 km it is 39 '
              'm on average, against 26 m (and at most 29 m) without the '
              'salt.',
        maps={'bathymetry': ('BATHYMETRY', z), 'salt': ('SALT', salt),
              'roof': ('ROOF', roof)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(5, 40, 0) +
        _disp(0.02) + _channel(src, rework=0.08, comment='trunk river') +
        _salt(1e17, 'salt layer under the delta'))


# Backstripping: the deposits of each step taken back to the surface
# (decompacted) and replaced by water, to recover the tectonic subsidence
@example
def backstripped_shelf_margin():
    z = profile([0, 3, 12, 16], [40, 0, -30, -45]) + noise(0.3, 46, 6)
    sub = np.clip((XK - 2.0) / 12.0, 0, 1)              # basinward ramp
    src = [_river(5000, 400, 0.1, 1.0, 3.0)]
    sl = sine_sealevel(200, 5, 0, 15, 100)
    return dict(
        title='Backstripped shelf margin: tectonic subsidence recovered '
              'from the deposits',
        process='muddy delta on a margin that sinks basinward (0 to 0.2 '
                'm/ka) and sinks further under its own load (local '
                'isostasy), its muds compacting, with two 30 m sea-level '
                'cycles; after the run the deposits are backstripped',
        analog='backstripping of passive-margin wells, US Atlantic margin '
               '(COST B-2) and North Sea',
        check='The margin sinks 0 to 40 m in 200 ka (0.2 m/ka x the '
              'subsidence map); backstripping gives it as the water-loaded '
              'subsidence, rho_m / (rho_m - rho_w) = 1.45 times more: 0 to 58 '
              'm. Over the 1230 km2 under the sea all run long '
              'BACKSTRIP_SUBSIDENCE is within 0.05 to 0.2 m RMS of that at '
              '50, 100, 150 and 200 ka (95 % within 0.3 m; at the end max '
              '58.5 against 58.1 m). On the land, where the river builds its '
              'plain above the sea and cuts into the upland, the deposits do '
              'not record the depth of water and the backstrip is up to 20 m '
              'off. The deposit (118 km3, up to 89 m, 59 % mud) bends the '
              'margin down by up to 41 m under its own weight '
              '(FLEX_DEFLECTION) and compacts: horizons sink by up to 10 m, '
              'the 100 ka horizon by 0.8 m on average where the deposit is '
              'thicker than 10 m.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): two 100 ka '
                             'cycles of 30 m')},
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) + _time(5, 40, 0, 'sealevel') +
        _disp(0.03) + _channel(src, rework=0.08, comment='trunk river') +
        '[[tectonics]]\nfactor = -0.2  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        '[flexure]\nelastic_thickness = 0  # local (Airy) isostasy\n'
        'mantle_density = 3300  # kg/m3\n'
        'sediment_density = 1600  # young, loose deposits\nwater_density = 1030\n' +
        _compaction([0.45, 0.55, 0.75], [2000, 1000, 300]) +
        '[backstrip]  # after the run: decompaction and tectonic subsidence\n'
        'grain_density = 2650  # kg/m3, every sediment\n'
        'mantle_density = 3300  # kg/m3\nwater_density = 1030  # kg/m3\n')


# Bedrock units: layered rock of different erodibility under the land
def _bedrock_unit(base, k, fractions=None, comment=''):
    s = f'[[bedrock_unit]]{"  # " + comment if comment else ""}\n'
    s += f'base = {base}\n'
    s += f'erodibility = {k:g}  # x [stream_power] erodibility\n'
    if fractions:
        s += (f'fractions = [{", ".join(f"{v:g}" for v in fractions)}]'
              '  # what it sheds\n')
    return s


@example
def cuesta_scarp_retreat():
    # Coastal upland worn across east-dipping layered rock (5 % dip, the
    # land 1.5 %): two weak shales and two hard sandstones over the basement,
    # each cropping out in a belt from the start
    z = profile([0, 10, 12, 16], [150, 5, -5, -25]) + noise(2.0, 47, 4)
    dip = 50.0                                        # m down per km east
    bases = {}                                        # each base crops out
    for name, x in (('shale_top', 8), ('sand_upper', 6), ('shale_mid', 4),
                    ('sand_lower', 2)):               # at x km
        bases[name] = 150 - 14.5 * x + dip * (x - XK)
    up = np.clip(1.0 - XK / 10.0, 0, 1)              # uplift in the west
    return dict(
        title='Cuesta scarp retreat: rivers cutting layered rock',
        process='a coastal upland rises in the west (0.2 m/ka at the west '
                'edge, nothing from x = 10 km) over 500 ka while rain (1 m/a '
                'of runoff) cuts it by stream power; the rock under it is '
                'four layers dipping 5 % east, two weak shales (4 x the '
                'erodibility, shedding mud) and two hard sandstones (0.15 x, '
                'shedding sand), set by [[bedrock_unit]] base maps; the '
                'layers stay fixed in the rising rock, so the rivers strip '
                'the weak rock off the hard and cut valleys through the '
                'layers',
        analog='cuestas and retreating escarpments of gently dipping '
               'layered rock, such as the Book Cliffs and the Grand '
               'Staircase of the Colorado Plateau (Utah) and the Cotswold '
               'and Chiltern escarpments of southern England',
        check='BEDROCK_UNIT_MAP shows five belts of rock from the start, and '
              'all of them stay to the end. After 500 ka the rock below the '
              'units crops out over 32 km2, the lower sandstone over 28, the '
              'middle shale over 10 (14 at 100 ka) and the upper sandstone '
              'over 17. Rivers have worn the middle shale down to a plain at '
              '33 m on average; the upper sandstone stands above it as a '
              'ridge with its scarp to the west and its long slope to the '
              'east, a cuesta. The hard rock holds the upland up: the crest '
              'is 201 m high at the end against 165 m in a run without the '
              'units (the same input with no [[bedrock_unit]]). The thickness '
              'of the layers (71 m each) is a choice, not taken from an '
              'analog. With [time] rounds = 2 the surface differs by 7 m rms '
              'and the belts by 1 km2 at most.',
        maps={'bathymetry': ('BATHYMETRY', z), 'uplift': ('TECTONICS', up),
              **{k: ('BASE', v) for k, v in bases.items()}},
        curves={'disp_level': _RANGE_DISP},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        '[[tectonics]]\nfactor = 0.2  # m/ka x map: the west rises\n'
        'map = "{D}/maps/uplift.grid"\n' +
        _stream_power(100, 1.0, 1e10, comment='rivers cutting the upland') +
        _bedrock_unit('"{D}/maps/shale_top.grid"  # m, dips 5 % east', 4.0,
                      [0, 0.1, 0.9], 'upper shale: weak') +
        _bedrock_unit('"{D}/maps/sand_upper.grid"', 0.15, [0.1, 0.8, 0.1],
                      'upper sandstone: hard') +
        _bedrock_unit('"{D}/maps/shale_mid.grid"', 4.0, [0, 0.1, 0.9],
                      'middle shale: weak') +
        _bedrock_unit('"{D}/maps/sand_lower.grid"', 0.15, [0.1, 0.8, 0.1],
                      'lower sandstone: hard'))

def _factory(factor, sed_id, name, gmap=None, comment=''):
    s = (f'[[growth]]{"  # " + comment if comment else ""}\n'
         f'factor = {factor:g}  # m/ka\nsed_id = {sed_id}\n'
         f'factory = "{name}"  # preset depth and clarity curves\n')
    if gmap:
        s += f'map = "{{D}}/maps/{gmap}.grid"\n'
    return s


# Clastic grains plus three carbonate grains, one per factory
FACTORIES = [2.0, 0.25, 0.02, 1.0, 0.5, 0.01]


@example
def carbonate_factory_ramp():
    # Ramp from a low coast (x = 0) to 300 m of water at the east edge;
    # mud mounds nucleate on scattered patches of the outer ramp
    z = profile([0, 1.0, 6.0, 12.0, 16], [1, -5, -40, -150, -300]) + \
        noise(0.4, 48, 6)
    patches = np.clip((noise(1.0, 148, 3) - 0.8) * 2.0, 0, 1)
    return dict(
        title='Carbonate factory ramp: tropical shoal, cool-water ramp '
              'and mud mounds',
        process='three carbonate factories grow on a ramp from the coast to '
                '300 m of water over 100 ka at constant sea level, each a '
                '[[growth]] group with a factory preset for its depth and '
                'water-clarity curves: tropical (photozoan, 1 m/ka, light '
                'saturation in the top 20 m), cool-water (heterozoan, 0.2 '
                'm/ka, light-independent across the shelf to about 200 m) '
                'and mud mounds (microbial micrite, 0.4 m/ka below the '
                'agitated water, 20-300 m, on scattered patches given by a '
                'growth map)',
        analog='Lower Carboniferous (Mississippian) ramps of Ireland, '
               'Belgium and New Mexico: oolitic and skeletal shoals on the '
               'inner ramp, crinoidal skeletal sands on the mid ramp and '
               'Waulsortian mud mounds on the outer ramp',
        check='The factories sort themselves by depth. The tropical one fills '
              'the inner ramp to sea level and builds a flat-topped platform '
              'that progrades as its margin catches up from deeper water: the '
              'platform edge (first node deeper than 5 m at y = 5 km) moves '
              'from x = 4.4 km at 20 ka to 6.5 km at 50 ka and 7.5 km at 100 '
              'ka, with the margin falling to -59 m within 1 km; its grains '
              'are 22-45 m thick at x = 4-7.5 km (1.72 km3). Cool-water '
              'skeletal sand peaks below it, 17-20 m (x = 7.5-10 km; 1.14 '
              'km3), thinning to nothing by 280 m. Mud mounds grow on their '
              'patches, up to 28 m high, their tops at 80 m of water (x = '
              '10-11 km), more than 5 m thick on 25 km2 (0.28 km3, and 0.13 '
              'km3 of thinner mud), and none in the shallow water. With twice '
              'the rounds of a step ([time] rounds) the final surface differs '
              'by 0.10 m rms.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'mound_patches': ('GROWTH', patches)},
        curves=_curves('disp_level'),
        toml=_sed(FACTORIES, [0.0, 0.3, 0.7, 0.0, 0.0, 0.0]) +
        _time(2, 50, 0) + _disp(0.02) +
        _factory(1.0, 4, 'tropical', comment='photozoan shoal grains') +
        _factory(0.2, 5, 'cool_water', comment='heterozoan skeletal sand') +
        _factory(0.4, 6, 'mud_mound', 'mound_patches',
                 comment='microbial micrite on patches'))


def _cementation(frm, to, marine, meteoric, comment=''):
    return (f'[cementation]{"  # " + comment if comment else ""}\n'
            f'from = [{", ".join(str(v) for v in frm)}]  # sediments cemented'
            f'\nto = [{", ".join(str(v) for v in to)}]  # their cemented '
            'sediment\n'
            f'marine_rate = {marine:g}  # part cemented per ka on the sea '
            'floor\n'
            'marine_depth = 1  # m below the sea floor\n'
            'marine_max_depth = 20  # m of water at most\n'
            f'meteoric_rate = {meteoric:g}  # part cemented per ka above the '
            'sea\n'
            'meteoric_depth = 10  # m below the surface\n')


@example
def cemented_platform_top():
    # The karst_cycle_platform setting: a flat-topped platform with a margin
    # at x = 10 km, exposed at every lowstand, and swell from the east
    z = profile([0, 10.0, 11.0, 16], [-4, -6, -40, -300]) + \
        noise(0.4, 49, 6)
    sl = sine_sealevel(200, 2, 0, 10, 40, trend=0.05)
    return dict(
        title='Cemented platform top: hardgrounds and meteoric cement',
        process='carbonate grows on a flat-topped platform under glacial '
                'sea-level cycles (20 m swings every 40 ka, rising 10 m in '
                '200 ka), with swell from the east and dispersion shedding '
                'the platform sand down its slope; [cementation] turns the '
                'carbonate grains (SED4) into cemented grains (SED5, given a '
                'diameter of 10 m so that they hardly move): meteoric '
                'cement at 0.05 per ka in the top 10 m while the platform '
                'is exposed, marine cement at 0.02 per ka in the top 1 m '
                'under at most 20 m of water',
        analog='Pleistocene of the Bahamas and Florida (meteoric '
               'cementation of exposed grainstones, aragonite to calcite '
               'below exposure surfaces) and the hardgrounds of shallow '
               'Persian Gulf and Bahamian platforms',
        check='CEMENT_MAP gives the thickness cemented in each step: most of '
              'it at the lowstands, when the platform top is exposed. '
              'CEMENT_FRACTION (written after the last step) gives the '
              'cemented part of the deposit of each step at the end: 72 % of '
              'the platform deposit (x < 10 km), 25 % at the margin (x = '
              '10-11 km) and under 1 % on the slope (x > 11 km), which stays '
              'under water. 2.0 km3 is cemented in all (the line '
              '"Cementation" of the log). Run it without [cementation] to see '
              'what the cement holds back. With twice the rounds of a step '
              '([time] rounds) the final surface differs by 0.96 m rms.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level', 'carb_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED + [1.0e4], [0.0, 0.3, 0.7, 0.0, 0.0]) +
        _time(2, 100, sl[0][1], 'sealevel') + _disp(0.2) +
        _wave(90, 1.5, 8, sed=1.0) + _growth(1.0, 4) +
        _cementation([4], [5], 0.02, 0.05,
                     'grains of SED4 become cemented SED5'))


# ---------------------------------------------------------------- writing

# Synthetic seismic and wells: the result seen as a geophysicist would
def _synthetic(vm, rho, freq, dt, comment=''):
    return ('[synthetic]' + (f'  # {comment}' if comment else '') + '\n'
            f'matrix_velocity = [{", ".join(f"{v:g}" for v in vm)}]'
            '  # m/s, per sediment\n'
            f'grain_density = [{", ".join(f"{v:g}" for v in rho)}]'
            '  # kg/m3\n'
            'fluid_velocity = 1500  # m/s, pore water and sea\n'
            'fluid_density = 1030  # kg/m3\n'
            'basement_velocity = 2400  # m/s, older shelf deposits\n'
            'basement_density = 2100  # kg/m3\n'
            f'frequency = {freq:g}  # Hz, Ricker peak\n'
            f'sample_interval = {dt:g}  # ms\n'
            'well_step = 0.1  # m\n')


@example
def synthetic_seismic_margin():
    z = profile([0, 4, 11, 13, 16], [40, 0, -10, -60, -90]) + \
        noise(0.3, 52, 6)                                # shelf edge 11 km
    sub = np.clip((XK - 4.0) / 10.0, 0, 1)              # basinward ramp
    src = [_river(5000, 600, 0.2, 3.0, 6.0)]
    sl = sine_sealevel(200, 5, -10, 30, 100)
    return dict(
        title='Synthetic seismic margin: a shelf-margin delta seen in '
              'seismic and wells',
        process='sandy-muddy delta building out over a shelf edge into '
                '90 m of water, on a margin sinking basinward (0 to 0.6 '
                'm/ka), through two '
                '60 m sea-level cycles; after the run the deposits are '
                'turned into velocity and density, a high-resolution '
                'seismic dip line and strike line (SEG-Y) and three wells '
                '(LAS)',
        analog='high-resolution seismic of the Late Quaternary '
               'shelf-margin wedges of the Gulf of Lions (Rhone shelf)',
        check='The river builds the margin out through both sea-level cycles: '
              '124 km3 of deposit, up to 110 m, 36 % sand and 60 % mud, about '
              '40 m on the shelf and thickest at the shelf edge and on the '
              'slope (x = 55-70 km), where the lowstands left two lobes, one '
              'in the south, up to 110 m thick, and a lower one in the north, '
              'with a low between them near y = 24 km. Where the lobes lie is '
              'chance: a start bed moved by a millionth of a metre can change '
              'it. The shoreline swings between about x = 18 and 56 km. In '
              'seismic.png the dip line shows the sea floor, clinoforms '
              'dipping basinward and downlapping onto the basement '
              'reflection, and the strike line the two lobes. Rock physics: '
              'sediment with much mud and water is about as slow as the water '
              '(mean velocities 1478 to 1510 m/s, against 1500 m/s), sandier '
              'beds are faster. The wells log 46.8 m of deposit on the shelf '
              '(W1_shelf, 43 % sand, in 61.9 ms), 48.2 m at the shelf edge '
              '(W2_shelf_edge, 29 % sand, in 64.0 ms) and 75.5 m on the slope '
              '(W3_slope, 17 % sand, in 102.2 ms); the last two stand in the '
              'northern lobe. The SEG-Y trace at each well matches the SYN '
              'log (r = 0.9999); velocity and density made again from the '
              'logged porosity and fractions agree within 0.005 %. With the '
              '250 Hz wavelet (about 6 m wavelength in the sediment) beds '
              'thinner than a quarter wavelength (about 1.5 m) merge into one '
              'loop.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): two 100 ka '
                             'cycles of 60 m around -10 m')},
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) + _time(5, 40, -10, 'sealevel') +
        _disp(0.04) + _channel(src, rework=0.08, comment='trunk river') +
        _wave(90, 1.0, 8, 1.0, 0.5) +
        '[[tectonics]]\nfactor = -0.6  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 250, 0.25,
                   'after the run: synthetic seismic and wells') +
        '[[seismic]]  # dip line through the delta\n'
        'file = "dip_line.sgy"\ny = 7000  # m: the row nearest to it\n'
        '[[seismic]]  # strike line across the shelf edge\n'
        'file = "strike_line.sgy"\nx = 11500\n'
        '[[well]]\nname = "W1_shelf"\nx = 7000\ny = 7000\n'
        '[[well]]\nname = "W2_shelf_edge"\nx = 11500\ny = 7000\n'
        '[[well]]\nname = "W3_slope"\nx = 12800\ny = 7000\n')



# Provenance: every sediment entry point is a named source; the result maps
# the part of the deposit that came from each
@example
def rift_provenance_fans():
    z = profile([0, 5.8, 6.3, 12, 16], [70, 45, -25, -6, 12]) + \
        noise(0.4, 53, 6)                     # footwall west, dip slope east
    trace = [[6000, 0], [6200, 5000], [6000, 10000]]
    src = [[11000, 9800, 300, 0.00004, 0.0002, 0.0003],   # axial river
           [5500, 3000, 100, 0.0001, 0.00006, 0.00002],   # footwall fans
           [5500, 7000, 100, 0.0001, 0.00006, 0.00002],
           [14500, 5000, 200, 0.0, 0.0003, 0.0003]]       # dip-slope stream
    return dict(
        title='Rift provenance fans: footwall, axial and dip-slope supply',
        process='a marine half-graben on a normal border fault fed from '
                'three sides: gravelly fans off the footwall, an axial '
                'river from the north and a small stream down the '
                'hanging-wall dip slope; the eroded footwall bedrock is a '
                'fourth source. [provenance] names the sources and the '
                'result maps the part of the deposit from each; two '
                'synthetic wells log the sources with depth',
        analog='footwall fan deltas and axial deltas of the Gulf of Corinth '
               'rift (Greece) and the Gulf of Suez rift (Egypt), where '
               'clast and heavy-mineral provenance separates footwall from '
               'axial supply',
        check='The border fault drops the hanging wall by up to 72 m and the '
              'rivers fill the trough with a wedge of up to 111 m (3.8 km3 of '
              'deposit, 22 % gravel, 41 % mud); after about 80 ka the basin '
              'is filled above sea level. The log gives the source of the '
              'deposit; from the PROV_ maps check_examples.py finds the axial '
              'river 1.72 km3 (45 %), the footwall fans 1.60 (42 %), the '
              'dip-slope stream 0.40 (11 %) and bedrock 0.10 (3 %: the '
              'footwall scarp and the dip slope eroded and reworked), and '
              'that the parts sum to 1 (within 2e-7). In provenance.png the '
              'footwall fans hold the ground along the fault (main source '
              'over 19 km2) and interfinger with axial sediment, which '
              'spreads south from the north end and is the main source over '
              '51 km2; the dip-slope stream feeds the far side (17 km2). The '
              'wells log the sources with depth (PROV_ curves): W1_fault, '
              '97.7 m, nearly all footwall (97 %); W2_axial, 65.9 m, axial 72 '
              '% and footwall 28 %. Run without [provenance] the model is the '
              'same to roundoff (channel paths, sensitive to roundoff, move a '
              'little); a [[measure]] with sources = "axial" gives the volume '
              'of the log.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.3, 0.4, 0.3]) + _time(2, 50, 0) +
        _disp(0.03) +
        _channel(src, rework=0.1,
                 comment='axial river, footwall fans, dip-slope stream') +
        _fault(1.0, trace, 'border fault', type='"normal"', dip=60,
               hw_side='1  # hanging wall east of the trace',
               hw_decay=4000, fw_decay=1500, fw_ratio=0.2,
               taper='"elliptical"') +
        '[provenance]  # names of the sources (same name: one source)\n'
        'basement = "bedrock"  # the basement and what is eroded from it\n'
        'channel = ["axial", "footwall", "footwall", "dipslope"]  # in the '
        'order of the channel sources\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 120, 0.5,
                   'after the run: wells logging the sources') +
        '[[well]]  # hanging wall next to the fault\nname = "W1_fault"\n'
        'x = 6800\ny = 5000\n'
        '[[well]]  # axial delta\nname = "W2_axial"\nx = 7800\n'
        'y = 8500\n')

def _facies(name, comment='', depth=None, sediments=None, fraction=None,
            thickness=None, net=False):
    s = f'[[facies]]{"  # " + comment if comment else ""}\nname = "{name}"\n'
    if depth is not None:
        s += f'water_depth = [{depth[0]:g}, {depth[1]:g}]  # m below sea level\n'
    if sediments is not None:
        s += (f'sediments = [{", ".join(str(k) for k in sediments)}]\n'
              f'fraction = [{fraction[0]:g}, {fraction[1]:g}]  # part of the '
              'deposit made of them\n')
    if thickness is not None:
        s += (f'thickness = [{thickness[0]:g}, {thickness[1]:g}]  # m, deposit '
              'of the step\n')
    if net:
        s += 'net = true  # reservoir facies\n'
    return s


@example
def shoreface_facies_cycles():
    sl = sine_sealevel(100, 2, -5, 10, 50, phase=np.pi / 2)
    z = profile([0, 4, 16], [40, 0, -40]) + noise(0.3, 54, 6)
    sub = np.clip((XK - 2.0) / 10.0, 0, 1)              # basinward ramp
    src = [_river(5000, 600, 0.05, 0.8, 1.0)]
    toml = (_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(2, 50, sl[0][1],
                                                   'sealevel') +
            _disp(0.04) + _channel(src, rework=0.08, comment='trunk river') +
            _wave(90, 1.0, 8, 1.0, 0.5))
    curves = {**_curves('disp_level'),
              'sealevel': (sl, 'sea level (time ka, m): two 20 m cycles')}
    return dict(
        title='Shoreface facies cycles: facies, net-to-gross and sand bodies',
        process='a wave-influenced delta on a shelf through two 20 m '
                'sea-level cycles; [[facies]] rules (grain fractions, water '
                'depth at deposition, bed thickness) class every step\'s '
                'deposit as fluvial channel, floodplain, shoreface, offshore '
                'transition, shelf sand or offshore mud; channel, shoreface '
                'and shelf sands are net. The result maps net-to-gross and '
                'the part of the net in the largest connected sand body; '
                'three synthetic wells log the facies',
        analog='regressive-transgressive shoreface cycles of the Upper '
               'Cretaceous Book Cliffs (Utah, USA) and the Late Quaternary '
               'Rhone shelf, where shoreface sands of each cycle are cut off '
               'from the next by transgressive mud',
        check='53 km3 of deposit, up to 41 m, as sea level falls to -15 m and '
              'rises to +5 m twice; the shoreline swings between about x = 28 '
              'and 50 km. The log gives the volume of each facies: floodplain '
              '21.8 km3 (41 %), fluvial channel 13.4 (25 %), offshore mud 7.3 '
              '(14 %), shoreface 6.9 (13 %), offshore transition 3.8 (7 %) '
              'and shelf sand 0.02; net 20.2 km3, net-to-gross 0.38. The '
              'largest of the 1861 net bodies, 19.3 km3 (95 % of the net), '
              'joins the channel sands and the shorefaces. check_examples.py '
              'classes the deposits again from the SED maps and water depth '
              '(over 99 % agree), finds the net of the step maps within 0.3 % '
              'of NET_THICKNESS (beds that are laid down and cut again within '
              'a step differ), joins the bodies again and finds the same '
              'largest body as NET_BODY in 98.8 % of the layers.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('TECTONICS', sub)}, curves=curves,
        toml=toml +
        '[[tectonics]]\nfactor = -0.2  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _facies('fluvial_channel', 'above sea level, sandy', (-1000, 0),
                [1, 2], (0.6, 1), net=True) +
        _facies('floodplain', 'above sea level, the rest', (-1000, 0)) +
        _facies('shoreface', 'shallow marine sand', (0, 10), [1, 2],
                (0.5, 1), net=True) +
        _facies('offshore_transition', 'heterolithic', (0, 25), [1, 2],
                (0.2, 1)) +
        _facies('shelf_sand', 'deeper sand beds of 5 cm or more', None,
                [1, 2], (0.5, 1), (0.05, 1000), net=True) +
        _facies('offshore_mud', 'everything else') +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 120, 0.5,
                   'after the run: wells logging the facies') +
        '[[well]]  # inner wedge\nname = "W1_inner"\nx = 8000\ny = 5000\n'
        '[[well]]  # mid wedge\nname = "W2_mid"\nx = 10000\ny = 5000\n'
        '[[well]]  # outer wedge\nname = "W3_outer"\nx = 12000\ny = 5000\n')


# Restart: the full state written at chosen steps; a run continues from it
@example
def gulf_rift_checkpoints():
    z = profile([0, 4, 16], [60, 8, -30]) + noise(0.5, 55, 6)
    f1 = [[5000, 500], [5000, 6500]]     # western fault, south
    f2 = [[7000, 4000], [7000, 9500]]    # eastern fault, north
    src = [_river(5250, 300, 0.01, 0.03, 0.03),  # through the relay ramp
           _river(2000, 100, 0.004, 0.006, 0.002)]  # over the footwall
    common = dict(type='"normal"', dip=60, hw_side='1  # hanging wall east',
                  hw_decay=3000, fw_decay=1500, fw_ratio=0.2,
                  taper='"elliptical"')
    return dict(
        title='Gulf rift checkpoints: a long rift run written in four '
              'restartable parts',
        process='two en-echelon normal faults that hard-link half way '
                'through the run, a river through the relay ramp and a '
                'footwall stream, waves from the east, compaction, flexure '
                'of the plate under the fill and water, facies and a '
                'synthetic well; [checkpoint] writes the full state every '
                '15 steps (keep = "all"), and STDSA --restart continues '
                'the run from any of them',
        analog='the linked border faults and fan deltas of the Gulf of '
               'Corinth rift (Greece), simulated as long runs that are '
               'stopped and continued',
        check='The run writes four checkpoints, result_15.ckpt to '
              'result_60.ckpt next to the result: the log names each with its '
              'size (16, 30, 43 and 56 MB: the state grows with the layers of '
              'every column). The model itself is a linked rift: the faults '
              'link at 50 ka (joined length 9.7 km) and speed up; 4.0 km3 of '
              'deposit, up to 122 m in the hanging walls, builds the coast '
              '6.1 km out, and the plate is bent down 1.9 to 3.1 m under it; '
              'facies: fan-delta top 64 % and front 12 % (net), prodelta 10 '
              '%, alluvial mud 12 %, basin mud 2 %, net-to-gross 0.76, nearly '
              'all the sand in one body. Restarting with STDSA --restart '
              'examples/55_gulf_rift_checkpoints/output/result_30.ckpt '
              'examples/55_gulf_rift_checkpoints/run.toml cuts the result '
              'back to step 30 (check_examples.py lists each checkpoint, its '
              'step and the part of the result written up to it) and runs '
              'steps 31 to 60 again: result and well log are the same bytes '
              'as the full run, from any of the four, in less time (ctest '
              'restarts from each). With --set time.step_count=70 the step-60 '
              'checkpoint continues the run to 140 ka, the same bytes as a '
              '70-step run. A restart is refused, with a message, when a '
              'parameter differs (e.g. --set flexure.elastic_thickness=4000), '
              'when the result file is not the one written up to the '
              'checkpoint, when the run is shorter than the checkpoint, when '
              'the checkpoint is damaged, and when a file the run reads has '
              'changed (the initial state differs). The same restart, from '
              'the middle of the run, gives the same bytes for every other '
              'example (50 and 51 run ensembles).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 60, 0) +
        '[checkpoint]  # full state for a restart\n'
        'every = 15  # steps: after steps 15, 30, 45 and 60\n'
        'keep = "all"  # keep every checkpoint ("last": only the newest)\n' +
        _disp(0.03) +
        _channel(src, rework=0.1, comment='relay river and footwall stream')
        + _wave(90, 1.0, 6, 1.0, 0.3)
        + _fault(1.0, f1, 'western fault: links to the eastern one',
                 **common, link_to=2,
                 link_threshold='50  # m of slip: links at 50 ka',
                 time_curve='[[0, 1], [50, 1], [50.5, 1.6], [200, 1.6]]'
                 '  # faster once linked')
        + _fault(1.0, f2, 'eastern fault', **common) +
        '[flexure]\nelastic_thickness = 3000  # m\n'
        'mantle_density = 3300  # kg/m3\n'
        'sediment_density = 2300  # deposits\nwater_density = 1030\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _facies('fan_delta_top', 'above sea level, coarse', (-1000, 0),
                [1, 2], (0.6, 1), net=True) +
        _facies('alluvial_mud', 'above sea level, the rest', (-1000, 0)) +
        _facies('fan_delta_front', 'shallow marine gravel and sand',
                (0, 15), [1, 2], (0.5, 1), net=True) +
        _facies('prodelta', 'heterolithic', (0, 40), [1, 2], (0.2, 1)) +
        _facies('basin_mud', 'everything else') +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 120, 0.5,
                   'after the run: a well in the relay depocentre') +
        '[[well]]  # hanging wall at the relay ramp\nname = "W1_relay"\n'
        'x = 6200\ny = 5200\n')


@example
def ria_stability_control():
    # Plateau 40 m above sea level cut by a drowned river valley (a ria):
    # steep walls, 0.8 km wide at its head (x = 3 km) and 2.4 km at its
    # mouth (x = 12 km), floor -2 to -14 m; open shelf beyond
    z = profile([0, 3.0, 12.0, 13.0, 16], [45, 42, 38, -15, -25])
    half = np.clip(0.4 + 0.8 * (XK - 3.0) / 9.0, 0.4, 1.2)
    inside = np.exp(-((YK - 5.0) / half) ** 6) * (XK > 2.6)
    z = z - inside * (z - profile([0, 3.0, 12.0, 13.0, 16],
                                  [2.0, -2.0, -14.0, -15, -25]))
    z += noise(0.5, 56, 4)
    src = [_river(5000, 200, 0.002, 0.006, 0.010, x=100)]
    return dict(
        title='Ria stability control: steep valley walls and a tide, '
              'with the increments that keep the schemes stable',
        process='a drowned river valley with steep walls fills with river '
                'sand and mud, slope dispersion, soil creep and a 6 m '
                'tide that keeps the mud moving (critical velocity 0.07 '
                'm/s); '
                '[stability] height_tolerance = 0.005 m halves the '
                'estimated height error of an increment of slope '
                'dispersion (default 0.01 m), diffusion_number = 0.2 '
                'takes the increments that keep soil creep at a number '
                'of 0.2 (the default keeps the explicit limit 0.25; below '
                '0.2 a pit or a peak does not turn round), and '
                'cap_factor = 15 raises the cap of tidal passes from 2000 '
                'to 30000; the log ends with a table of what every scheme '
                'needed and used',
        analog='the rias of Galicia (NW Spain) and the drowned valleys of '
               'south-west England (Fal, Dart)',
        check='The run (a few seconds) fills the ria in 8 ka: all of the '
              'valley floor that starts below sea level is land at the end, '
              'under 16 m of fill on average (up to 23 m), and a small delta '
              'builds 1 km out at its mouth. The log ends with the stability '
              'table: slope dispersion took at most 7 increments a call, '
              'tried 66 again with a shorter one, and kept the estimated '
              'error at 0.005 m; the tides needed up to 1920 passes; there is '
              'no warning. Delete the [stability] table and dispersion takes '
              '5 increments a call at most, with an error of 0.01 m; the '
              'surface differs by 0.09 m on average. To see a cap reached, '
              'let the tide carry the mud twice as far: with --set '
              'tide.excursion=4000 --set stability.cap_factor=1 the tides '
              'stop at 2000 passes in four calls, with mud still moving, and '
              'the log warns. Add --set stability.on_limit=\'"stop"\' and the '
              'run stops in step 1 with a message naming the scheme, the step '
              'and the cap, and STDSA ends with an error (the steps written '
              'stay in the result).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(2, 40, 0) +
        '[stability]  # increments and caps of the schemes\n'
        'height_tolerance = 0.005  # m: estimated height error of an '
        'increment of slope dispersion\n'
        'diffusion_number = 0.2  # at most per increment of soil creep '
        '(limit 0.25)\n'
        'cap_factor = 15  # on every cap of increments and passes\n'
        'on_limit = "warn"  # "stop": stop the run when a cap is reached\n' +
        _disp(0.05) + _channel(src, rework=0.1, comment='river') +
        _hillslope(40, comment='soil creep on the plateau and walls') +
        _tide(6, 0.02, [1.0, 0.3, 0.07], 'semidiurnal tide; slow mud'))


@example
def delta_supply_ensemble():
    z = _shelf(50, depth=30.0)
    sub = np.clip((XK - 3.0) / 5.0, 0, 1)               # basinward ramp
    src = [_river(5000, 400, 0.1, 0.5, 2.0)]
    return dict(
        title='Delta supply ensemble: what moves the shoreline',
        process='a river delta on a subsiding shelf (the base run) run 40 '
                'times by an ensemble file (Morris method, 8 trajectories): '
                'sand supply, subsidence rate, sea level at the end and '
                'dispersion vary; measures: shoreline position, delta '
                'volume, sand fraction, net-to-gross at a well on the delta '
                'front and offshore mud',
        analog='Supply versus accommodation in shelf deltas (the '
               'shoreline-trajectory controls of the Holocene Rhone and Ebro '
               'deltas); sensitivity studies of forward models',
        check='members.csv holds the four values and five measures of each '
              'member, sensitivity.csv the Morris mu* (mean of the absolute '
              'elementary effects, in measure units per whole range), mu and '
              'sigma. Sea level controls the shoreline: mu* 30 km over the 20 '
              'm range (mu negative: a fall moves it out), from 17-39 km at '
              '+10 m to 42-71 km at -10 m; then subsidence and sand supply '
              '(15 km each) and dispersion (5.1 km). Sand supply controls the '
              'sand fraction (mu* 0.26: 0.16 at 0.015 m3/s, 0.41 at 0.07 '
              'm3/s; the others below 0.002), the delta volume (12 km3: 29 to '
              '41 km3) and the net-to-gross at the well (0.33; the others '
              '0.07-0.13, with sigma near or above mu*: they interact there). '
              'Sea level (7.7 m) and subsidence (5.0 m) control the offshore '
              'mud. 40 members, 4 at a time, take about a minute.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) +
        '[time]\nstart = 0\nstep_duration = 2  # ka\nstep_count = 50  # '
        '100 ka in all\nsealevel = 0  # m\nsealevel_curve = [[0, 0], [100, '
        '0]]  # m; the ensemble changes the level at the end\n' +
        _disp(0.03) + _channel(src, rework=0.05, comment='trunk river') +
        '[[tectonics]]\nfactor = -1  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n',
        ensemble=ENSEMBLE_50)


ENSEMBLE_50 = """# Ensemble of {D}/run.toml: which parameter moves the shoreline?
# Run from the repository folder:
#   build/STDSA --ensemble {D}/ensemble.toml

run = "{D}/run.toml"
output = "{D}/output/ensemble"
method = "morris"  # elementary effects
trajectories = 8  # 8 x (4 + 1) = 40 members
levels = 4
seed = 50
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply of the river (m3/s)
min = 0.015
max = 0.07

[[parameter]]
key = "tectonics[1].factor"  # subsidence (m/ka x map; negative: down)
min = -3
max = -0.3

[[parameter]]
key = "time.sealevel_curve[2][2]"  # sea level at 7 ka (m)
min = -10
max = 10

[[parameter]]
key = "dispersion[1].diffusivity[3]"  # of the mud (m2/ka)
min = 325
max = 3250
scale = "log"

[[measure]]
name = "shoreline_km"  # mean distance of the shoreline from the west edge
kind = "shoreline"

[[measure]]
name = "delta_volume_km3"
kind = "volume"

[[measure]]
name = "sand_fraction"  # gravel and sand in the whole deposit
kind = "fraction"
sediments = [1, 2]

[[measure]]
name = "well_net_to_gross"  # layers with at least half gravel and sand
kind = "net_to_gross"
sediments = [1, 2]
cutoff = 0.5
x = [25000, 35000]
y = [20000, 30000]

[[measure]]
name = "offshore_mud_m"  # mean mud thickness beyond 50 km
kind = "thickness"
sediments = [3]
x = [50000, 80000]
"""


@example
def delta_calibration():
    e = dict(EX['delta_supply_ensemble']())    # the same base run
    e.update(
        title='Delta calibration: recovering supply, subsidence and sea '
              'level',
        process='a twin experiment on the base run of example 50: the run '
                'with sand supply 0.05 m3/s, subsidence factor -1.5 and sea '
                'level -3 m at 7 ka (the truth, made by make_examples.py '
                '--truth) gives the observations: the sand fraction of the '
                'deposit, the shoreline, an isopach map, the map of the top '
                'surface (a seismic horizon) and its mean height; an ensemble '
                'file with method calibrate (Nelder-Mead simplex) starts from '
                '0.02 m3/s, -0.5 and +5 m and searches the three values that '
                'fit them best',
        analog='Calibration of stratigraphic forward models to wells and '
               'seismic horizons (inversion of supply, accommodation and '
               'sea level); twin experiments test that the values can be '
               'recovered',
        check=CHECK_51,
        ensemble=_observed(ENSEMBLE_51, OBSERVED_51))
    return e


def _observed(text, values):
    for k, v in values.items():
        text = text.replace(f'@{k}@', f'{v:g}')
    return text


TRUTH_51 = ['channel[1].sources[1][5]=0.05', 'tectonics[1].factor=-1.5',
            'time.sealevel_curve[2][2]=-3']

CHECK_51 = ('members.csv holds the values, measures and misfit of each run in '
            'the order run (stage: start, reflect, expand, contract_out, '
            'contract_in, shrink), best.csv the best member. From 0.02 m3/s, '
            '-0.5 and +5 m (misfit 1124) the search stops after 111 runs at '
            'sand supply 0.0500 m3/s, subsidence -1.51 and sea level -3.15 m '
            '(truth 0.05, -1.5 and -3), misfit 0.28: the sand fraction '
            '(0.3354 against 0.3358), the mean height of the top (-3.88 '
            'against -3.86 m) and the shoreline (51.1 against 50.8 km) fit '
            'within their sigma, the maps to 3.6 m RMS. The maps cannot fit '
            'closer: the lobes of the delta move with any change of the '
            'values, so runs with almost the true values differ from the '
            'truth by 3 to 5 m in the maps and by up to 4 km in the '
            'shoreline. That sets the sigma of these targets, and it limits '
            'what can be found: the shoreline moves about 2 km per metre of '
            'sea level, so sea level is known to about 1 m. Sand fraction '
            'pins the supply, the mean height of the top the subsidence, the '
            'shoreline then the sea level. Measures at a single well jump '
            'from run to run for the same reason and are not used as targets. '
            'About half a minute with 4 runs at a time.')

# The measures of the truth run (make_examples.py --truth build/STDSA)
OBSERVED_51 = {'sand_fraction': 0.33584, 'shoreline_km': 50.805,
               'mean_top_m': -3.85539}

ENSEMBLE_51 = """# Calibration of {D}/run.toml to observations made by a run with known
# values (a twin experiment): can the values be found again?
# Run from the repository folder:
#   build/STDSA --ensemble {D}/ensemble.toml

run = "{D}/run.toml"
output = "{D}/output/ensemble"
method = "calibrate"  # Nelder-Mead simplex
max_runs = 120
tolerance = 0.02  # of each range: stop when the simplex is this small
initial_step = 0.25
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply of the river (m3/s)
min = 0.015
max = 0.07
start = 0.02

[[parameter]]
key = "tectonics[1].factor"  # subsidence (m/ka x map; negative: down)
min = -3
max = -0.3
start = -0.5

[[parameter]]
key = "time.sealevel_curve[2][2]"  # sea level at 7 ka (m)
min = -10
max = 10
start = 5

[[measure]]
name = "sand_fraction"  # gravel and sand in the whole deposit
kind = "fraction"
sediments = [1, 2]

[[measure]]
name = "shoreline_km"  # mean distance of the shoreline from the west edge
kind = "shoreline"

[[measure]]
name = "isopach_rms_m"  # against the observed isopach
kind = "thickness_misfit"
map = "{D}/maps/observed_isopach.grid"

[[measure]]
name = "top_rms_m"  # against the observed top surface (a seismic horizon)
kind = "surface_misfit"
map = "{D}/maps/observed_top.grid"

[[measure]]
name = "mean_top_m"  # mean height of the top surface
kind = "elevation"

[[measure]]
name = "delta_volume_km3"  # reported, not fitted
kind = "volume"

# Observations (from the truth run) and their uncertainty. The lobes of the
# delta move with any change of the values: runs near the truth differ by
# about 2 km in the shoreline and 4.5 m in the maps, but by little in the
# mean height of the top and in the sand of the whole deposit
[[target]]
measure = "sand_fraction"
value = @sand_fraction@
sigma = 0.002

[[target]]
measure = "mean_top_m"
value = @mean_top_m@
sigma = 0.2

[[target]]
measure = "shoreline_km"
value = @shoreline_km@
sigma = 2

[[target]]
measure = "isopach_rms_m"
value = 0
sigma = 4.5

[[target]]
measure = "top_rms_m"
value = 0
sigma = 4.5
"""


# Reservoir export: the final layers as a corner-point grid, horizons as
# grids and points, the layers as a table
@example
def deltaic_reservoir_export():
    z = profile([0, 5, 16], [30, 0, -45]) + noise(0.3, 57, 6)
    sl = [[0, 0], [10, -3], [20, -8], [30, -12], [40, -9], [50, -3],
          [60, 2]]
    src = [_river(7500, 500, 0.02, 0.6, 0.5),   # sandy river, north
           _river(2500, 400, 0.0, 0.15, 0.9)]   # muddy river, south
    return dict(
        title='Deltaic reservoir export: corner-point grid, horizon grids '
              'and layer table',
        process='two rivers build a wave-influenced delta on a shelf '
                'through a 12 m fall and rise of sea level, with '
                'compaction, facies (channel and delta-front sands '
                'net) and the source of the deposit; after the run '
                'the final layers are exported as an Eclipse corner-point '
                'grid (model.grdecl: geometry, ACTNUM, PORO, grain '
                'fractions, facies, NTG, sources), the horizons as ZMAP+ '
                'and CPS-3 grids and as points, and the layers as a table',
        analog='the forced-regressive and transgressive deltaic wedges of '
               'the Late Pleistocene Rhone and Ebro shelves, built into '
               'reservoir grids for flow simulation and geomodelling',
        check='The two rivers build one delta plain 24 km out over the shelf: '
              '46 km3 of deposit, up to 36 m, 60 % from the northern river, '
              '38 % from the southern and 2 % from the shelf, reworked by the '
              'waves. The log gives the facies (floodplain 53 %, channel sand '
              '23 %, shelf mud 16 %, prodelta 4 %, delta front 4 %) and the '
              'net, and lists the five exported files. model.grdecl is a '
              'corner-point grid of 160 x 100 x 12 cells (one per node and '
              'step, K = 1 the top): check_examples.py reads it back and '
              'finds the corner depths within 0.5 mm of the mean of the '
              'horizons around each corner, no corner with its base above its '
              'top, about 103000 active cells (every layer of 1 cm or more) '
              'holding 46.43 of the 46.45 km3, PORO within 5e-5 of the Athy '
              'law of [compaction] worked out again from the grain fractions '
              'and depths (0.43 to 0.70, pore volume 26.8 km3), FACIES and '
              'NETBODY as in the result in every active cell, NTG giving 12.7 '
              'km3 of net (net-to-gross 0.27, 87 % of it in one body: the '
              'connected channel sands) and PROV1-3 within 5e-5 of the PROV_ '
              'maps. The 13 horizons of model_zmap/ (ZMAP+), model_cps/ '
              '(CPS-3) and model.xyz, the top in model.zmap and model.cps, '
              'and the thickness and porosity of the 192000 rows of model.csv '
              'all match the result within 5e-5 m. reservoir.png shows the '
              'cells along the sandy river by porosity and by net, and the '
              'top horizon read from model.zmap.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): 12 m fall and '
                             'rise')},
        top='export = [  # after the run: reservoir and mapping formats\n'
            '  "{D}/output/model.grdecl",\n  "{D}/output/model.zmap",\n'
            '  "{D}/output/model.cps",\n  "{D}/output/model.csv",\n'
            '  "{D}/output/model.xyz",\n]\n',
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) +
        _time(5, 12, 0, 'sealevel') + _disp(0.04) +
        _channel(src, rework=0.08, comment='sandy north, muddy south') +
        _wave(90, 1.0, 8, 1.0, 0.5) +
        _facies('channel_sand', 'above sea level, sandy', (-1000, 0),
                [1, 2], (0.6, 1), net=True) +
        _facies('floodplain', 'above sea level, the rest', (-1000, 0)) +
        _facies('delta_front', 'shallow marine sand', (0, 12), [1, 2],
                (0.5, 1), net=True) +
        _facies('prodelta', 'heterolithic', (0, 30), [1, 2], (0.2, 1)) +
        _facies('shelf_mud', 'everything else') +
        '[provenance]  # names of the sources\n'
        'basement = "shelf"  # the older shelf and what is eroded from it\n'
        'channel = ["north", "south"]  # in the order of the channel '
        'sources\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]))


@example
def shelf_sediment_budget():
    z = profile([0, 4, 16], [25, 0, -40]) + noise(0.3, 58, 6)
    sub = np.clip((XK - 4.0) / 8.0, 0, 1)               # basinward ramp
    sl = [[0, 0], [20, -10], [30, -15], [40, -10], [60, 0]]
    src = [_river(5000, 500, 0.03, 0.3, 0.5)]
    return dict(
        title='Shelf sediment budget: volume of each grain class by '
              'process and step',
        process='a river and waves build a shelf through a 15 m fall and '
                'rise of sea level on a basinward-subsiding margin, with '
                'compaction; [budget] measures in every step how much of '
                'each grain class every process added to or took from the '
                'layers above the basement, and writes the table to '
                'budget.csv',
        analog='sediment budgets of late Quaternary shelves through a '
               'sea-level cycle, such as the Gulf of Lions and the Adriatic '
               'shelf, where supply, shoreface erosion and compaction are '
               'weighed against each other',
        check='31.3 km3 of sediment added above the basement: the river 30.1 '
              'km3 (96 %), the waves 1.5 and dispersion 0.06 (both take it '
              'from the old shelf), compaction -0.41; gravel 1.9, sand 11.9, '
              'mud 17.5 km3. The coast moves 18 km out. The log ends with '
              'this table per process and class, and the sum of the processes '
              'equals the change of the grid between start and end. '
              'budget.csv has one row per step and process. check_examples.py '
              'checks every row (all = the sum of the classes), the run '
              'totals against the log table (within the 4 decimals) and the '
              'classes against the final layers read from the result '
              '(thickness times grain fractions): these hold 30.8 km3, 2 % '
              'less, as sediment that is laid down or sorted below the last '
              'surface within one step is not shown by the surfaces written '
              'at the step ends. budget.png shows the change of each process '
              'per step and the cumulative change of each class with sea '
              'level.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): 15 m fall and '
                             'rise')},
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) +
        _time(2, 30, 0, 'sealevel') + _disp(0.03) +
        _channel(src, rework=0.08, comment='trunk river') +
        _wave(90, 1.0, 8, 1.0, 0.5) +
        '[[tectonics]]\nfactor = -0.2  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        '[budget]  # per step, per process and grain class\n'
        'file = "{D}/output/budget.csv"\n')


# World placement of example 59: UTM origin of node (0, 0) and the grid
# turned 20 degrees clockwise
W59 = dict(x0=612000.0, y0=4210000.0, rot=20.0)


def to_world(mx, my, w=W59):
    """Model coordinates (m) to world coordinates (as STDSA's grid)"""
    r = np.radians(w['rot'])
    mx, my = np.asarray(mx, float), np.asarray(my, float)
    return (w['x0'] + mx * np.cos(r) + my * np.sin(r),
            w['y0'] - mx * np.sin(r) + my * np.cos(r))


F59 = {'F1': [[5200, 300], [4900, 2500], [4700, 5000], [4900, 7500],
              [5300, 9700]],                 # border fault, hanging wall E
       'F2': [[11500, 8500], [11300, 5500], [11600, 2500]],  # antithetic
       'F3': [[8200, 1500], [8000, 4500]]}   # intra-basin, from the .xyz
# Base of the soft pre-rift cover: a plane in world coordinates (depth
# below sea level positive down, as interpreted in depth)
P59 = dict(d0=-35.0, gx=0.004, gy=0.0015)    # m, and m/m east and north


def cover_base_depth(x, y, w=W59, p=P59):
    return p['d0'] + p['gx'] * (x - w['x0']) + p['gy'] * (y - w['y0'])


@example
def imported_fault_interpretation():
    z = profile([0, 4.8, 5.2, 16], [70, 45, -10, -25]) + noise(1.0, 59, 6)
    src = [_river(9800, 300, 0.01, 0.1, 0.2, x=8000)]  # axial, from N
    # Faults from a Petrel-style CSV (F1, F2) with depth column
    csv = ['Fault,X,Y,Z']
    for name in ('F1', 'F2'):
        tx, ty = to_world(*np.array(F59[name]).T)
        csv += [f'{name},{x:.2f},{y:.2f},0.00' for x, y in zip(tx, ty)]
    # F3 and a stray stick in an XYZ file with 999 separators
    tx, ty = to_world(*np.array(F59['F3']).T)
    xyz = ['# fault sticks, X Y Z; lines end with 999 999 999']
    xyz += [f'{x:.2f} {y:.2f} -120.0' for x, y in zip(tx, ty)]
    xyz += ['999.000000 999.000000 999.000000']
    sx, sy = to_world([14000, 14300], [9000, 9500])
    xyz += [f'{x:.2f} {y:.2f} -80.0' for x, y in zip(sx, sy)]
    xyz += ['999.000000 999.000000 999.000000']
    # Cover base: depths on a 250 m north-up lattice over the grid
    cx, cy = to_world([0, 15900, 0, 15900], [0, 0, 9900, 9900])
    gx = np.arange(np.floor(cx.min() / 250) * 250, cx.max() + 500, 250)
    gy = np.arange(np.floor(cy.min() / 250) * 250, cy.max() + 500, 250)
    pts = ['# base of the pre-rift cover, depth (m below sea level)',
           '# X Y DEPTH']
    for y in gy:
        for x in gx:
            pts.append(f'{x:.1f} {y:.1f} {cover_base_depth(x, y):.3f}')
    D = '{D}'
    return dict(
        title='Imported fault interpretation: a half-graben from '
              'interpreted traces and horizons',
        process='a half-graben on a grid placed in UTM coordinates and '
                'turned 20 degrees; its three normal faults are read from '
                'interpretation exports (a Petrel-style CSV of fault '
                'traces, an X Y Z file of fault sticks separated by 999 '
                'rows) and the base of the soft pre-rift cover from a '
                'depth horizon of scattered points; the footwall is cut by '
                'stream power, faster in the cover than in the rock under '
                'it, and an axial river fills the basin',
        analog='half-graben basins built from seismic interpretation, as '
               'the Viking Graben tilted fault blocks (North Sea) and the '
               'Gulf of Corinth rift',
        check='The log lists what was imported: the cover base (4712 points, '
              'resampled on the turned grid), F1 and F2 from faults.csv (5 '
              'and 3 points) and line 1 of fault_sticks.xyz (2 points; the '
              'second stick is not used). The border fault lowers its hanging '
              'wall by up to 45 m and lifts the footwall by 6 m; the '
              'half-graben fills with up to 56 m of deposit (3.1 km3, 53 % '
              'mud) and the coast moves 8.3 km out, while stream power cuts '
              'the footwall, through the soft cover first: the cover is the '
              'rock at the top on 88 km2 after the first step and 82 km2 at '
              'the end. check_examples.py reads the interpretation files '
              'again, places them on the grid as STDSA does (origin 612000, '
              '4210000, turned 20 degrees) and finds the uplift stepping down '
              'across each imported trace within 41 m of it on average (at '
              'most 85 m, under one cell; 63 profiles), and the cover at the '
              'surface at the start exactly where the ground is above the '
              'base resampled from the depth points (99.3 % of the nodes; on '
              'the others the cover was cut away in the first step). '
              'imported.png shows the fault motion with the traces and the '
              'rock under the deposit at the end.',
        grid='xorigin = 612000  # m (UTM) of node (0, 0)\n'
             'yorigin = 4210000\n'
             'rotation = 20  # degrees clockwise\n',
        files={'interpretation/faults.csv': '\n'.join(csv) + '\n',
               'interpretation/fault_sticks.xyz': '\n'.join(xyz) + '\n',
               'interpretation/cover_base_depth.xyz': '\n'.join(pts) + '\n'},
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.1, 0.4, 0.5]) + _time(2.5, 40, 0) +
        _disp(0.03) +
        _channel(src, rework=0.1, comment='axial river') +
        _stream_power(60, 1.0, 1e10, comment='rivers cutting the footwall') +
        _bedrock_unit('{ file = "' + D + '/interpretation/cover_base_depth.'
                      'xyz", z_factor = -1 }  # depths: positive down', 4.0,
                      [0, 0.2, 0.8], 'soft pre-rift cover') +
        _fault(0.6, [], 'border fault', type='"normal"', dip=60,
               hw_side=1, hw_decay=4000, fw_decay=2000, fw_ratio=0.15,
               taper='"elliptical"').replace(
            'trace = [\n\n]\n', 'trace = { file = "' + D +
            '/interpretation/faults.csv", name = "F1" }\n') +
        _fault(0.25, [], 'antithetic fault', type='"normal"', dip=60,
               hw_side=1, hw_decay=2000, fw_decay=1000, fw_ratio=0.1,
               taper='"elliptical"').replace(
            'trace = [\n\n]\n', 'trace = { file = "' + D +
            '/interpretation/faults.csv", name = "F2" }\n') +
        _fault(0.15, [], 'intra-basin fault: the first line of the sticks',
               type='"normal"', dip=60, hw_side=1, hw_decay=1500,
               fw_decay=800, fw_ratio=0.1, taper='"elliptical"').replace(
            'trace = [\n\n]\n', 'trace = { file = "' + D +
            '/interpretation/fault_sticks.xyz", name = 1 }\n'))


@example
def shelf_systems_tracts():
    z = _shelf(4)
    sub = np.clip((XK - 4.0) / 8.0, 0, 1)               # basinward ramp
    sl = [[0, 0], [24, 0], [40, -2], [56, -2], [64, 0], [110, 0]]
    src = [_river(5000)]
    return dict(
        title='Shelf systems tracts: shoreline trajectory through a '
              'sea-level cycle',
        process='a mud-rich river builds a delta into a shallow bay through '
                'a stillstand, a 2 m fall, a lowstand, a rise and a second '
                'stillstand, on a slowly basinward-subsiding margin; '
                '[sequence] measures the shoreline of the whole grid in '
                'every step, names the systems tract of the step from the '
                'relative sea-level change at the shoreline and the move of '
                'the shoreline, and maps the accommodation, A/S and the '
                'tract of each layer',
        analog='the shoreline-trajectory classes (Helland-Hansen and '
               'Martinsen 1996) and systems tracts (Catuneanu 2006) of late '
               'Quaternary shelf deltas built through a sea-level cycle, '
               'such as the forced-regressive wedges and lowstand deltas '
               'of the Rhone and Po shelves',
        check='The log ends with the tracts: HST 35 steps (7.1 km3 '
              'deposited), FSST 8 (1.6), LST 8 (1.6) and TST 4 (0.8), and the '
              'key surfaces in the order of the cycle: BSFR at 24 ka (sea '
              'level starts to fall), SB at 40 ka (the fall ends), MRS at 56 '
              'ka (the rise starts) and MFS at 64 ka (the shoreline moves '
              'basinward again). The delta builds out during the fall and the '
              'lowstand, and the shoreline turns landward as soon as sea '
              'level rises. The shoreline moves 21 km out in all. '
              'sequence.csv has a row a step; check_examples.py checks that '
              'every tract follows the rules from its relative sea-level '
              'change and shoreline move (55 of 55), works out the land area '
              'of every step again from the result and checks the '
              'SYSTEMS_TRACT maps (55 of 55); strat_analysis.py, from the '
              'shoreline along the dip section through the river only, picks '
              'the same tract in 38 of 55 steps. sequence.png shows sea '
              'level, the shoreline and its move in each step coloured by '
              'tract, and the dip section with the layers by tract.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): stillstand, 2 m '
                             'fall, lowstand, rise, stillstand')},
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) +
        _time(2, 55, 0, 'sealevel') + _disp(0.02) +
        _channel(src, rework=0.05, comment='trunk river') +
        '[[tectonics]]\nfactor = -0.02  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        '[sequence]  # shoreline trajectory and systems tracts\n'
        'file = "{D}/output/sequence.csv"\n')

@example
def pinnacle_depth_imaging():
    z = profile([0, 16], [-10, -35]) + noise(0.5, 61, 6)
    seeds = [(3, 5), (7.5, 5), (12, 5), (5, 2), (10, 8), (13.5, 2.5),
             (2.5, 8)]
    hill = sum(gauss(x, y, 0.45) for x, y in seeds)
    z += 6 * hill                                     # knolls on the ramp
    gmap = np.clip(hill * 1.2, 0.05, 1.0)             # reef seeds
    sl = [[0, 0], [120, 60]]
    return dict(
        title='Pinnacle depth imaging: reefs seen in time and in depth',
        process='isolated reefs keep up with a 60 m rise on a drowning ramp; '
                'after the run a dip line through three of them and a '
                'cube around one are modelled as zero-offset seismic '
                '(exploding reflector) and migrated to depth with PSPI',
        analog='seismic imaging of Silurian pinnacle reefs (Michigan Basin) '
               'and Miocene build-ups (Central Luconia, Sarawak), where '
               'fast carbonate over slow mud pulls up the reflections '
               'below',
        check='Reefs grow on the seeded knolls up to 81 m high and keep up '
              'with the rise (99 % carbonate); the ramp between them drowns '
              'under 70-95 m of water with a thin drape of mud (1.5 m at '
              'W2_ramp). W1_pinnacle: 75.5 m of reef in 43.9 ms (3441 m/s). '
              'In depth_imaging.png the time sections show the velocity '
              'pull-up: the top of the basement comes 59 ms earlier under the '
              'thickest reef than under the ramp, though its depth differs by '
              'less than 1 m. The zero-offset section (exploding reflector, '
              'with diffractions from the steep flanks) matches the '
              'convolution trace where the layers are flat (median r = '
              '1.0000, least 0.997 on the flanks). The PSPI depth image puts '
              'the top of the basement flat again, at its true depth within '
              '2.8 m on average (one depth sample is 3.9 m) where the deposit '
              'is thicker than a quarter wavelength; the cube (31 x 31 traces '
              'around the middle pinnacle, migrated in 3D) within 3.1 m. Try '
              'velocity_scale = 0.9: the time sections stay the same and the '
              'image comes out 10 % too shallow.',
        maps={'bathymetry': ('BATHYMETRY', z), 'reef_seeds': ('GROWTH', gmap)},
        curves={**_curves('disp_level', 'carb_level'),
                'sealevel': (sl, 'sea level (time ka, level m): 60 m rise')},
        toml=_sed(MIXED, [0.0, 0.3, 0.7, 0.0]) + _time(2, 60, 0, 'sealevel')
        + _disp(0.02) + _growth(2.0, 4, gmap='reef_seeds') +
        _compaction([0.40, 0.45, 0.70, 0.30], [2000, 1500, 500, 1500]) +
        _synthetic([5500, 5500, 3500, 6000], [2650, 2650, 2700, 2710], 30, 1,
                   'after the run: synthetic seismic') +
        '[depth_migration]  # PSPI: depth step and the rest by default\n'
        'velocity_scale = 1  # migration velocity / true velocity\n'
        '[[seismic]]  # dip line through three pinnacles\n'
        'file = "dip_line.sgy"\ny = 5000  # m: the row nearest to it\n'
        'depth_migration = true  # also _zero_offset, _depth, _velocity\n'
        '[[seismic]]  # cube around the middle pinnacle\n'
        'file = "cube.sgy"\nx = [6000, 9000]\ny = [3500, 6500]\n'
        'depth_migration = true\n'
        '[[well]]\nname = "W1_pinnacle"\nx = 7500\ny = 5000\n'
        '[[well]]\nname = "W2_ramp"\nx = 9500\ny = 5000\n')


@example
def barrier_retreat():
    # A bar 200 m wide and 1 m high at x = 7 km; seaward the beach profile
    # to 6.5 m of water, then the plane of the ground, which falls 1.65 m per
    # km; behind the bar the ground rises landward at the same slope. The box
    # is longer than the others across the coast: the bar moves far
    cell, shore, slope, shape = 50, 7000, 1.65e-3, (200, 80)
    x = (np.arange(shape[0]) * cell - shore)[:, None] * np.ones(shape)
    a = 0.067 * 2.874 ** 0.44                          # as in natural_shelf
    y = np.maximum(x, 0)                               # m, seaward
    toe = (6.5 / a) ** 1.5
    sea = -np.where(y < toe, a * y ** (2 / 3), 6.5 + (y - toe) * slope)
    back = -0.6 + slope * (-200 - x) + noise(0.03, 63, 4, shape)
    z = np.where(x >= 0, sea, np.where(x > -200, 1.0, back))
    return dict(
        title='Barrier coast in a rising sea',
        process='a thin sandy bar with a lagoon behind it, 10 km across and '
                '4 km along the coast in cells of 50 m; the sea rises '
                '1.44 mm a year for 4.6 ka, 6.6 m in all, as peat below the '
                'lagoon of the analog shows. Storm waves wash sand over the '
                'bar. The slope of the ground (1.65 m per km) and the depth '
                'of the shoreface (6.5 m) are those of the analog; waves of '
                '0.72 m give this depth. The period, the directions and the '
                'share of the time of the waves (10 %) are assumed. Two loose '
                'layers lie under the start surface: 6 m of mud with 20 % sand '
                'over 20 m with 75 % sand (assumed). The coast loses 0.5 m3 of '
                'sand per metre and year to its neighbours. This loss is '
                'fitted to the analog, not measured. Mud settles in the '
                'lagoon, at most 1.6 mm a year',
        analog='Metompkin Island, Virginia, USA (Brenner, thesis, Virginia '
               'Coast Reserve)',
        check='The bar stands along the whole coast to the end, about 105 m'
              ' wide and 1.9 m high, and moves 3.3 km landward in 4.6 ka '
              '(0.72 m a year). The analog is taken to have moved about 4 '
              'km in the same time, and at least 2 km (Brenner). **The loss'
              ' of sand is fitted to this coast**, so the run shows that '
              'the model can reproduce such a bar; it does not confirm the '
              'speed. Trial runs: 1.6 km without a loss, 2.6 km with a loss'
              ' of 0.25; with 0.75 the bar breaks up, as it does without '
              'the table [overwash]. Steps half as long or twice the '
              'overwash rate change the way by 2 %. Not as in the analog: '
              'the lagoon is 0.9 m deep behind the bar (analog: 0.4 m), and'
              ' there are no tidal inlets. Up to 4.5 m of sediment stays on'
              ' the shelf seaward of the first shore. OVERWASH_MAP shows '
              'the sand washed over in each step. The sea rises 0.07 m in a'
              ' step; above 0.2 m the log warns.',
        cell=cell,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'sealevel': ([[0, 0], [4.6, 6.624]],
                             'sea level (time ka, m): 1.44 mm a year')},
        toml=_sed([0.25, 0.02], [0.2, 0.8]) +
        '[[start_layer]]  # loose ground, the upper layer first\n'
        'thickness = 6  # m\nfractions = [0.2, 0.8]\n'
        '[[start_layer]]\nthickness = 20  # m\nfractions = [0.75, 0.25]\n' +
        _time(0.05, 92, 0, 'sealevel') +
        _wave_climate([[70, 0.72, 9, 0.05], [110, 0.72, 9, 0.05]]) + DRIFT +
        'sand_balance = -0.5  # m3 per m of coast and year, a loss; fitted\n'
        '[overwash]  # width 200 m, crest 2 m, at most 5 m3 per m and year\n'
        '[pelagic]  # mud that settles in the lagoon\n'
        'rate = 0\ncomposition = [0, 1]\n'
        'hemipelagic = 1.6  # m/ka at the shore\n'
        'hemipelagic_composition = [0, 1]\n'
        'shore_length = 1000  # m\n'
        'min_depth = 0.4  # m, the depth of the lagoon of the analog\n'
        'full_depth = 0.8  # m\n')


@example
def shelf_mud_boundary():
    # Land in the east, as at the analog. The depths off the coast are read
    # from the map of Goff et al. (1996): 50 m of water 8 km from the coast,
    # 90 m at 15.5 km, 150 m at 20 km, 200 m at 21.5 km; near the coast the
    # beach profile of the sand (Dean 1987, as in natural_shelf) to 20 m
    d = 26 - XK * 2                                    # km, cells of 200 m
    beach = 0.067 * 1.6 ** 0.44 * (np.maximum(d, 0) * 1e3) ** (2 / 3)
    far = np.interp(d, [3.5, 8, 15.5, 20, 21.5, 26],
                    [20, 50, 90, 150, 200, 350])
    z = np.where(d < 0, -10 * d,
                 -np.where(beach < 20, beach, np.maximum(far, 20)))
    z = z + noise(0.1, 64, 4) * np.clip(d / 4, 0, 1)
    return dict(
        title='Sand and mud on a shelf with high waves',
        process='an open shelf and the upper slope, 32 km across and 20 km '
                'along the coast in cells of 200 m, land in the east. '
                'Depths are read from a published map of the analog. The '
                'waves are the mean ones of the analog, 2.4 m and 11.1 s, '
                'half the time from 20° to either side of straight onto the '
                'coast (directions assumed). The run lasts 100 years, as the '
                'measured rates of the analog do, at a constant sea level. '
                'The river mud comes as a rain along the whole coast, 187 m3 '
                'per metre of coast and year, because currents that carry it '
                'along the shelf are not in the model: 14 Mt a year '
                '(Sommerfield and Nittrouer 1999), halved after Warrick '
                '(2014), over the 30 km of the flood deposit of 1995 '
                '(Wheatcroft et al. 1996). The distance over which the rain '
                'falls off (5 km) and the start bed, 10 m of sand of 0.15 mm '
                'with 5 % mud, are assumed',
        analog='the shelf off the Eel River, northern California, USA '
               '(George and Hill 2008; Sommerfield and Nittrouer 1999)',
        check='**Where sand turns to mud:** at 71 m of water in the run. '
              'Measured: 55 m (George and Hill 2008), 50 to 60 m (Wiberg '
              '2000). **The run is about 16 m too deep.** Nothing is fitted: '
              'the limit of 0.08 Pa and the mean waves are published values. '
              'With a limit of 0.1 Pa the boundary lies at 63 m. Without the '
              'table [wave_mud] the floor is mud from 10 m of water outward. '
              'The depth stays within 0.2 m with half the cells, half the '
              'steps, less than half the mud, ten times the time, storms of '
              '6 and 12 m, or waves from 40° to the side. '
              '**Not as in the analog:** the shelf keeps 86 % of the mud; '
              'measured are about 20 % (Sommerfield and Nittrouer 1999) to '
              '50 % (Warrick 2014). So mud piles up too fast just below the '
              'boundary: 5 cm a year, measured 0.5 to 1.4; at the edge of '
              'the shelf 0.4 cm a year, measured 0.2 to 0.3. Currents along '
              'the shelf and dense mud that flows down the slope, which '
              'spread the mud in nature, are not in the model.',
        cell=200,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed([0.15, 0.02], [0.95, 0.05]) +
        '[[start_layer]]  # loose ground\n'
        'thickness = 10  # m\nfractions = [0.95, 0.05]\n' +
        _time(0.005, 20, 0) +
        _wave_climate([[250, 2.4, 11.1, 0.5], [290, 2.4, 11.1, 0.5]]) +
        '[wave_mud]  # mud rests where the mean waves press with less than '
        '0.08 Pa\n'
        '[pelagic]  # the mud of the river, spread along the coast\n'
        'rate = 0\ncomposition = [0, 1]\n'
        'hemipelagic = 38.4  # m/ka at the shore: 187 m3 per m and year\n'
        'hemipelagic_composition = [0, 1]\n'
        'shore_length = 5000  # m\nfull_depth = 1  # m\n')


ORDER = ['scree_apron', 'braided_gravel_sheet', 'sinuous_floodbelt',
         'birdsfoot_lobes', 'cuspate_wavefront', 'tidal_funnel',
         'strandplain_drift', 'ooid_ramp', 'windward_rim', 'lagoon_ring',
         'reef_versus_river', 'pinnacle_field', 'basin_floor_lobes',
         'gullied_slope', 'halfgraben_lake', 'thrustfront_wedge',
         'releasing_bend_trough', 'falling_stage_wedge',
         'drowning_shoreline', 'cyclothem_stack', 'incised_valley_fill',
         'longshore_spit', 'sheetflood_fan_delta',
         'reef_gap_fans', 'compacting_mud_delta',
         'relay_ramp_rift', 'flexural_sag_delta', 'offset_fan_belt',
         'listric_rollover_delta', 'blind_thrust_fold',
         'footwall_uplift_gulf', 'fault_bend_piggyback',
         'detachment_fold_growth', 'thrust_range_foreland',
         'thrust_load_foredeep', 'orographic_range_rain',
         'critical_taper_wedge', 'trishear_folded_layers',
         'thrust_stack_repeat', 'fan_delta_collapse',
         'karst_cycle_platform', 'macrotidal_estuary',
         'pelagic_drape_ccd', 'silled_basin_source_rock',
         'salt_withdrawal_minibasins', 'backstripped_shelf_margin',
         'cuesta_scarp_retreat', 'carbonate_factory_ramp',
         'cemented_platform_top', 'delta_supply_ensemble',
         'delta_calibration', 'synthetic_seismic_margin',
         'rift_provenance_fans', 'shoreface_facies_cycles',
         'gulf_rift_checkpoints', 'ria_stability_control',
         'deltaic_reservoir_export', 'shelf_sediment_budget',
         'imported_fault_interpretation', 'shelf_systems_tracts',
         'pinnacle_depth_imaging', 'barrier_retreat',
         'shelf_mud_boundary']


def folder(i, name):
    # The inputs of 62 are kept as they are, not made here
    return f'{i + 1 + (i >= 61):02d}_{name}'


# ------------------------------------------------- rivers, box and time
#
# The rivers of the examples with a size of box and a length of time that
# fit them: a river fills its box in the time that nature takes. cell (m),
# time of the whole run (ka), flood_share, one row for each river: water in
# flood (m3/s) and sediment of each type (m3/s, with pores), and where the
# values come from. flood_share is the part of the time in flood in which the
# river, on its slope in flood, carries its whole supply (02: on the slope of
# the plain). The body of an example is written for cells of 100 m;
# positions are moved with the size of the box.
RIVERS = {
    'scree_apron': dict(
        cell=100, time=100, flood_share=0.00015,
        rivers=[[190, 3.8e-05, 1.9e-05, 6.34e-06],
                [253, 5.07e-05, 2.53e-05, 8.45e-06],
                [190, 3.8e-05, 1.9e-05, 6.34e-06]],
        basis='three catchments of 60 to 80 km2 (assumed), erosion 0.02 '
              'mm/a, just below the published range for small Death '
              'Valley fans (0.03 to 0.18); runoff of 0.1 m/a (assumed) is '
              'high for a desert; in flood 1000 times the mean water '
              '(assumed)'),
    'braided_gravel_sheet': dict(
        cell=100, time=5, flood_share=0.0035, mud_with_sand=0.05,
        rivers=[[1500, 0.008, 0.004, 0.002],
                [2500, 0.013, 0.0065, 0.0033]],
        basis='Waimakariri: 120 m3/s mean, 1520 m3/s mean flood, about '
              '250 000 m3/a of gravel; second river (Rakaia): 200 m3/s '
              'mean, flood and load in proportion (assumed); gravel of 20 '
              'mm; flood share for a bed of 0.5 %'),
    'sinuous_floodbelt': dict(
        cell=1000, time=5, flood_share=0.31,
        rivers=[[35000, 0.05, 1.6, 6.4]],
        basis='lower Mississippi before the dams: 14 000 m3/s, about 400 '
              'Mt/a (approximate); in flood 35000 m3/s, 2.5 times the '
              'mean (assumed)'),
    'birdsfoot_lobes': dict(
        cell=100, time=0.045, flood_share=0.022,
        rivers=[[4800, 0, 0.035, 0.085]],
        basis='Wax Lake outlet: 40 % of the Atchafalaya, land gain 1.2 '
              'km2/a, sand 18 to 38 %; load set to the mud and sand that '
              'stay; in flood 4800 m3/s, 2 times the mean (assumed)'),
    'cuspate_wavefront': dict(
        cell=100, time=1, flood_share=0.011,
        rivers=[[400, 0, 0.0075, 0.0075]],
        basis='local river (assumed); the whole Sao Francisco would fill '
              'this window in less than 1 ka; in flood 400 m3/s, 4 times '
              'the mean (assumed)'),
    'tidal_funnel': dict(
        cell=1000, time=1, flood_share=0.15,
        rivers=[[8500, 0, 0.30, 1.19]],
        basis='Fly River: 6 500 m3/s, 85 Mt/a, of which 47 Mt/a (29 to 65) '
              'stay in the delta, counted there as 1 m3 of deposit a tonne '
              '(Harris et al. 1993); the river brings that part; in flood '
              '8500 m3/s, 1.3 times the mean (assumed)'),
    'strandplain_drift': dict(
        cell=100, time=3, flood_share=0.015,
        rivers=[[160, 0, 0.003, 0.003]],
        basis='local river (assumed); the Rio Grande de Santiago has '
              'about 220 m3/s; in flood 160 m3/s, 4 times the mean '
              '(assumed)'),
    'reef_versus_river': dict(
        cell=500, time=10, flood_share=0.0016,
        rivers=[[9670, 0.001, 0.004, 0.012, 0]],
        basis='Burdekin: 291 m3/s, today about 4 Mt/a, 5 to 10 times the '
              'natural load; used here: about 0.8 Mt/a; in flood 9670 '
              'm3/s, 33 times the mean (assumed)'),
    'halfgraben_lake': dict(
        cell=100, time=100, flood_share=0.00082,
        rivers=[[143, 7.13e-05, 0.000166, 0.000238],
                [19, 3.7e-05, 3.7e-05, 3.17e-05],
                [19, 3.7e-05, 3.7e-05, 3.17e-05]],
        basis='axial catchment 300 km2, two scarp streams of 40 km2; '
              'erosion 0.03 to 0.05 mm/a (assumed); in flood 50 times the '
              'mean water (assumed)'),
    'thrustfront_wedge': dict(
        cell=100, time=100, flood_share=0.0017,
        rivers=[[79.2, 0.000185, 0.000185, 0.000158],
                [79.2, 0.000185, 0.000185, 0.000158]],
        basis='two catchments of 100 km2, erosion 0.1 mm/a (assumed); in '
              'flood 50 times the mean water (assumed)'),
    'releasing_bend_trough': dict(
        cell=100, time=100, flood_share=0.00067,
        rivers=[[63.4, 7.39e-05, 7.39e-05, 6.34e-05],
                [31.7, 3.7e-05, 3.7e-05, 3.17e-05]],
        basis='dry catchments of 200 and 100 km2, erosion 0.02 mm/a '
              '(assumed); in flood 100 times the mean water (assumed)'),
    'falling_stage_wedge': dict(
        cell=500, time=100, flood_share=0.0065,
        rivers=[[450, 0.0005, 0.0025, 0.005]],
        basis='small coastal river of the Gulf of Lions; all coastal '
              'rivers there bring about 5 % of the total; used here: 0.4 '
              'Mt/a; in flood 450 m3/s, 10 times the mean (assumed)'),
    'drowning_shoreline': dict(
        cell=500, time=20, flood_share=0.0096,
        rivers=[[1300, 0.001, 0.007, 0.012]],
        basis='river of Delaware size, 330 m3/s and 1 Mt/a (approximate); '
              'sea-level curve shortened from 100 to 20 ka, the length of '
              'the real rise; in flood 1300 m3/s, 3.9 times the mean '
              '(assumed)'),
    'cyclothem_stack': dict(
        cell=500, time=100, flood_share=0.0064,
        rivers=[[800, 0.0005, 0.0035, 0.006]],
        basis='river of 200 m3/s, 0.5 Mt/a (assumed; no volume of the '
              'Lagniappe delta found); in flood 800 m3/s, 4 times the '
              'mean (assumed)'),
    'incised_valley_fill': dict(
        cell=500, time=44, flood_share=0.003,
        rivers=[[4500, 0.0005, 0.0045, 0.032]],
        basis='Garonne, Dordogne and Isle together: 1.87 Mt/a of suspended '
              'load today, about 14 % of it sand; the load along the bed is '
              'small; in flood 4500 m3/s (assumed; the Garonne alone has '
              '3400 m3/s every second year)'),
    'compacting_mud_delta': dict(
        cell=1000, time=1, flood_share=0.059,
        rivers=[[15000, 0, 0.2, 1]],
        basis='Atchafalaya size: 6 000 m3/s, about 60 Mt/a (approximate); '
              'in flood 15000 m3/s, 2.5 times the mean (assumed)'),
    'relay_ramp_rift': dict(
        cell=100, time=100, flood_share=0.0018,
        rivers=[[95, 0.000277, 0.000277, 0.000238],
                [31.7, 9.24e-05, 9.24e-05, 7.92e-05]],
        basis='catchments of 150 and 50 km2, erosion 0.1 mm/a; the Gulf '
              'of Corinth has 0.18 to 0.55 mm/a; in flood 50 times the '
              'mean water (assumed)'),
    'flexural_sag_delta': dict(
        cell=1000, time=200, flood_share=0.029,
        rivers=[[1600, 0.006, 0.024, 0.03]],
        basis='one branch of a large delta: 400 m3/s, 3 Mt/a (assumed); '
              'in flood 1600 m3/s, 4 times the mean (assumed)'),
    'offset_fan_belt': dict(
        cell=100, time=100, flood_share=0.00058,
        rivers=[[31.7, 3.7e-05, 3.7e-05, 3.17e-05],
                [31.7, 3.7e-05, 3.7e-05, 3.17e-05]],
        basis='two dry catchments of 100 km2, erosion 0.02 mm/a '
              '(assumed); in flood 100 times the mean water (assumed)'),
    'listric_rollover_delta': dict(
        cell=100, time=100, flood_share=0.0028,
        rivers=[[40, 0, 0.00025, 0.00035],
                [40, 0, 0.00025, 0.00035]],
        basis='two small delta branches of 10 m3/s (assumed); in flood 4 '
              'times the mean water (assumed)'),
    'blind_thrust_fold': dict(
        cell=100, time=100, flood_share=0.00091,
        rivers=[[47.5, 7.39e-05, 7.39e-05, 6.34e-05],
                [47.5, 7.39e-05, 7.39e-05, 6.34e-05]],
        basis='two catchments of 100 km2, erosion 0.04 mm/a (assumed); in '
              'flood 50 times the mean water (assumed)'),
    'footwall_uplift_gulf': dict(
        cell=100, time=100, flood_share=0.0029,
        rivers=[[119, 0.000416, 0.000416, 0.000356],
                [119, 0.000416, 0.000416, 0.000356]],
        basis='two catchments of 150 km2, erosion 0.15 mm/a; Corinth 0.18 '
              'to 0.55 mm/a; in flood 50 times the mean water (assumed)'),
    'fault_bend_piggyback': dict(
        cell=100, time=100, flood_share=0.0012,
        rivers=[[95, 0.000148, 0.000148, 0.000127],
                [95, 0.000148, 0.000148, 0.000127]],
        basis='two catchments of 100 km2, erosion 0.08 mm/a (assumed); in '
              'flood 50 times the mean water (assumed)'),
    'detachment_fold_growth': dict(
        cell=100, time=100, flood_share=0.0017,
        rivers=[[40, 0, 0.00015, 0.00025],
                [40, 0, 0.00015, 0.00025]],
        basis='two small delta branches of 10 m3/s (assumed); in flood 4 '
              'times the mean water (assumed)'),
    'thrust_stack_repeat': dict(
        cell=100, time=200, flood_share=0.0006,
        rivers=[[95, 7.39e-05, 7.39e-05, 6.34e-05],
                [95, 7.39e-05, 7.39e-05, 6.34e-05]],
        basis='two catchments of 100 km2, erosion 0.04 mm/a (assumed); in '
              'flood 50 times the mean water (assumed)'),
    'macrotidal_estuary': dict(
        cell=500, time=10, flood_share=0.0073,
        rivers=[[1200, 0, 0.005, 0.015]],
        basis='Severn: about 300 to 500 m3/s, river sediment small; used '
              'here: 1 Mt/a (assumed); in flood 1200 m3/s, 4 times the '
              'mean (assumed)'),
    'salt_withdrawal_minibasins': dict(
        cell=100, time=200, flood_share=0.0023,
        rivers=[[40, 0, 0.0002, 0.0003]],
        basis='small delta branch of 10 m3/s (assumed); in flood 40 m3/s, '
              '4 times the mean (assumed)'),
    'backstripped_shelf_margin': dict(
        cell=500, time=200, flood_share=0.0096,
        rivers=[[800, 0.001, 0.007, 0.012]],
        basis='margin river of 200 m3/s, 1 Mt/a (assumed); in flood 800 '
              'm3/s, 4 times the mean (assumed)'),
    'delta_supply_ensemble': dict(
        cell=500, time=7, flood_share=0.046,
        rivers=[[4500, 0.005, 0.035, 0.11]],
        basis='Rhone: about 1700 m3/s and 7.4 Mt/a; in flood 4500 m3/s, '
              '2.6 times the mean (assumed)'),
    'delta_calibration': dict(
        cell=500, time=7, flood_share=0.046,
        rivers=[[4500, 0.005, 0.035, 0.11]],
        basis='Rhone: about 1700 m3/s and 7.4 Mt/a; in flood 4500 m3/s, '
              '2.6 times the mean (assumed)'),
    'synthetic_seismic_margin': dict(
        cell=500, time=200, flood_share=0.012,
        rivers=[[800, 0.001, 0.007, 0.012]],
        basis='Rhone-shelf river of 200 m3/s, 1 Mt/a (assumed); in flood '
              '800 m3/s, 4 times the mean (assumed)'),
    'rift_provenance_fans': dict(
        cell=100, time=100, flood_share=0.0012,
        rivers=[[190, 0.000119, 0.000277, 0.000396],
                [31.7, 9.24e-05, 9.24e-05, 7.92e-05],
                [31.7, 9.24e-05, 9.24e-05, 7.92e-05],
                [63.3, 0, 0.000132, 0.000132]],
        basis='axial catchment 300 km2, footwall streams 50 km2, a third '
              'river 100 km2; erosion 0.05 to 0.1 mm/a (assumed); in '
              'flood 50 times the mean water (assumed)'),
    'shoreface_facies_cycles': dict(
        cell=500, time=100, flood_share=0.014,
        rivers=[[800, 0.0005, 0.008, 0.008]],
        basis='river of 200 m3/s, 0.8 Mt/a (assumed); in flood 800 m3/s, '
              '4 times the mean (assumed)'),
    'gulf_rift_checkpoints': dict(
        cell=100, time=120, flood_share=0.0017,
        rivers=[[95, 0.000277, 0.000277, 0.000238],
                [31.7, 9.24e-05, 9.24e-05, 7.92e-05]],
        basis='catchments of 150 and 50 km2, erosion 0.1 mm/a; the Gulf '
              'of Corinth has 0.18 to 0.55 mm/a; in flood 50 times the '
              'mean water (assumed)'),
    'ria_stability_control': dict(
        cell=100, time=8, flood_share=0.0022,
        rivers=[[80, 0.0001, 0.0003, 0.0004]],
        basis='small river of 20 m3/s, 0.04 Mt/a (assumed); 8 ka instead '
              'of 80, the time since the sea rose; in flood 80 m3/s, 4 '
              'times the mean (assumed)'),
    'deltaic_reservoir_export': dict(
        cell=500, time=60, flood_share=0.0093,
        rivers=[[800, 0.001, 0.008, 0.006],
                [400, 0, 0.002, 0.008]],
        basis='two rivers of 200 and 100 m3/s, 1.3 Mt/a in all (assumed); '
              'in flood 4 times the mean water (assumed)'),
    'shelf_sediment_budget': dict(
        cell=500, time=60, flood_share=0.01,
        rivers=[[800, 0.001, 0.006, 0.009]],
        basis='river of 200 m3/s, 0.8 Mt/a (assumed); in flood 800 m3/s, '
              '4 times the mean (assumed)'),
    'imported_fault_interpretation': dict(
        cell=100, time=100, flood_share=0.0012,
        rivers=[[190, 0.000119, 0.000277, 0.000396]],
        basis='axial catchment of 300 km2, erosion 0.05 mm/a (assumed); '
              'in flood 190 m3/s, 50 times the mean (assumed)'),
    'shelf_systems_tracts': dict(
        cell=500, time=110, flood_share=0.0058,
        rivers=[[160, 0.0003, 0.0012, 0.0015]],
        basis='river of 40 m3/s, 0.15 Mt/a (assumed); in flood 160 m3/s, '
              '4 times the mean (assumed)'),
}


def _fit(body, r):
    """Puts the box, the time and the rivers of a row of RIVERS into the
    body of a run file"""
    s = r['cell'] / 100
    m = re.search(r'step_duration = ([\d.]+)  # ka\nstep_count = (\d+)  # '
                  r'[\d.]+ ka in all', body)
    n = int(m.group(2))
    f = r['time'] / (float(m.group(1)) * n)
    body = body.replace(m.group(0), f'step_duration = {r["time"] / n:g}  # '
                        f'ka\nstep_count = {n}  # {r["time"]:g} ka in all')
    if f != 1:                                 # a curve given in the file
        body = re.sub(r'(?m)^sealevel_curve = \[\[.*$', lambda c: re.sub(
            r'\[(-?[\d.]+), ', lambda q: f'[{float(q.group(1)) * f:g}, ',
            c.group(0)), body)
    parts = re.split(r'(?m)^(?=\[)', body)
    rivers = list(r['rivers'])
    for i, p in enumerate(parts):
        if p.startswith('[[channel]]'):
            rows = [[float(v) for v in q.split(',')] for q in
                    re.findall(r'(?m)^  \[(.*)\],$', p)]
            new = [[a[0] * s, a[1] * s] + rivers.pop(0) for a in rows]
            head = p.split('\n')[0]
            basis = '\n'.join('# ' + q for q in textwrap.wrap(
                r['basis'][0].upper() + r['basis'][1:], 74))
            parts[i] = (f'{head}\n{basis}\nflood_share = '
                        f'{r["flood_share"]:g}  # part of the time in flood\n'
                        + (f'mud_with_sand = {r["mud_with_sand"]:g}  # gravel '
                           'bars hold little mud (assumed)\n'
                           if 'mud_with_sand' in r else '') +
                        'sources = [  # x (m), y (m), water in flood '
                        '(m3/s), sediment of each type (m3/s)\n' + fmt_rows(new) + '\n]\n' +
                        p.split('\n]\n', 1)[1])
        elif p.startswith(('[[well]]', '[[seismic]]')) and s != 1:
            parts[i] = re.sub(r'(?m)^([xy]) = ([\d.]+)', lambda q:
                              f'{q.group(1)} = {float(q.group(2)) * s:g}', p)
    assert not rivers
    return ''.join(parts)


def _box_note(r):
    c = r['cell'] / 1000
    return (f'**Box, time and river.** {NX * c:g} x {NY * c:g} km in cells of '
            f'{r["cell"]} m, {r["time"]:g} ka. {r["basis"][0].upper()}'
            f'{r["basis"][1:]}.\n\n')


def build(i, name):
    e = EX[name]()
    river = RIVERS.get(name)
    cell = river['cell'] if river else e.get('cell', CS)
    fname = folder(i, name)
    d = os.path.join(HERE, fname)
    os.makedirs(os.path.join(d, 'maps'), exist_ok=True)
    os.makedirs(os.path.join(d, 'curves'), exist_ok=True)
    for f, (key, arr) in e['maps'].items():
        write_grid(os.path.join(d, 'maps', f + '.grid'), key, arr, cell)
    for f, (rows, comment) in e['curves'].items():
        if river and f == 'sealevel':          # over the time of the run
            k = river['time'] / rows[-1][0]
            rows = [[a * k, b] for a, b in rows]
        write_curve(os.path.join(d, 'curves', f + '.toml'), rows, comment)
    for f, text in e.get('files', {}).items():  # e.g. interpretation files
        os.makedirs(os.path.dirname(os.path.join(d, f)), exist_ok=True)
        with open(os.path.join(d, f), 'w') as out:
            out.write(text)
    D = f'examples/{fname}'
    body = _diffusivities(e['toml'].replace('{D}', D))
    if river:
        body = _fit(body, river)
    head = (f'# {e["title"]}\n# Analog: {e["analog"]}\n'
            f'# Run from the repository folder:\n'
            f'#   build/STDSA {D}/run.toml\n\n'
            f'title = "{e["title"]}"\n'
            f'output = "{D}/output/result.gridb"\n'
            + e.get('top', '').replace('{D}', D) + '\n' +
            f'[grid]\ncellside = {cell:g}  # m\n' + e.get('grid', '') + '\n'
            f'[bathymetry]\nfile = "{D}/maps/bathymetry.grid"\n\n')
    body = body.replace('\n[', '\n\n[')
    with open(os.path.join(d, 'run.toml'), 'w') as f:
        f.write(head + body)
    run = f'build/STDSA {D}/run.toml'
    if 'ensemble' in e:
        with open(os.path.join(d, 'ensemble.toml'), 'w') as f:
            f.write(e['ensemble'].replace('{D}', D))
        run = f'build/STDSA --ensemble {D}/ensemble.toml'
    with open(os.path.join(d, 'NOTE.md'), 'w') as f:
        f.write(f'# {e["title"]}\n\n'
                f'**Setting.** {e["process"][0].upper()}{e["process"][1:]}.'
                '\n\n' + (_box_note(river) if river else '') +
                f'**Nearest analog.** {e["analog"]}.\n\n'
                f'**What to check.** {e["check"]}\n\n'
                f'Run (from the repository folder):\n\n'
                f'```bash\n{run}\n```\n\n'
                + (f'The members are written to `{D}/output/ensemble/` '
                   '(`members.csv`, `sensitivity.csv`). '
                   if 'ensemble' in e else
                   f'The result is written to `{D}/output/result.gridb`. ') +
                '`python examples/check_examples.py '
                f'{fname}` prints the measures to compare with the analog '
                f'and draws `{D}/output/summary.png`.\n')
    return fname


def truth(program):
    """Twin experiment of delta_calibration: run the truth (TRUTH_51) and
    write the observed maps (maps/observed_isopach.grid, the deposit
    thickness, and maps/observed_top.grid, the surface at the end) and
    the observed measures (put into the targets of ensemble.toml)"""
    import subprocess
    import tempfile
    from check_examples import Result
    name = 'delta_calibration'
    fname = folder(ORDER.index(name), name)
    d = os.path.join(HERE, fname)
    maps = {'observed_isopach': 'ISOPACH', 'observed_top': 'HORIZON'}
    cell = RIVERS[name]['cell']
    for f, key in maps.items():                # Placeholders first
        path = os.path.join(d, 'maps', f + '.grid')
        if not os.path.exists(path):
            write_grid(path, key, np.zeros((NX, NY)), cell)
    root = os.path.dirname(HERE)
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, 'truth.gridb')
        args = [program, f'examples/{fname}/run.toml']
        for s in TRUTH_51 + [f"output='{out}'"]:
            args += ['--set', s]
        mfile = os.path.join(tmp, 'measures.toml')
        with open(mfile, 'w') as f:                # The [[measure]] tables
            f.write(ENSEMBLE_51.split('# Observations')[0].replace(
                '{D}', f'examples/{fname}'))
        args += ['--measures', mfile]
        subprocess.run(args, cwd=root, check=True, capture_output=True)
        r = Result(out)
        write_grid(os.path.join(d, 'maps', 'observed_isopach.grid'),
                   'ISOPACH', r.surf[-1] - r.surf[0], cell)
        write_grid(os.path.join(d, 'maps', 'observed_top.grid'), 'HORIZON',
                   r.abs_top[-1], cell)
        with open(os.path.join(tmp, 'measures.csv')) as f:
            print(f.read(), end='')


def main(argv):
    if argv[:1] == ['--truth']:
        truth(argv[1] if len(argv) > 1 else 'build/STDSA')
        return
    names = argv or ORDER
    for n in names:
        if n not in EX:
            sys.exit(f'unknown example {n}; choose from {", ".join(ORDER)}')
        print(build(ORDER.index(n), n))


if __name__ == '__main__':
    main(sys.argv[1:])
