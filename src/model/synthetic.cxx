/*---------------------------------------------------------------------------*\
   S  yn                |
   T  ectonic           |  STDSA: Syn-Tectonic Deformation and
   D  eformation        |         Sedimentation Architecture
   S  edimentation      |  Diffusion, channel, wave, growth and fault
   A  rchitecture       |  driven forward modelling of sedimentary basins
-------------------------------------------------------------------------------
Copyright (C) 2026 Prashant Dhote
-------------------------------------------------------------------------------
License
    This file is part of STDSA.

    STDSA is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License as published by the Free
    Software Foundation, either version 3 of the License, or (at your
    option) any later version. It is distributed WITHOUT ANY WARRANTY; see
    <https://www.gnu.org/licenses/> for details.

Description
    Synthetic wells and synthetic seismic
\*---------------------------------------------------------------------------*/

#include "synthetic.h"
#include "../core/detmath.h"
#include "../io/seismic_files.h"
#include "facies.h"
#include "pspi.h"
#include "provenance.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <ostream>

namespace stdsa {

namespace {

const double kPi = 3.14159265358979323846;
const double kRaymerTop = 0.37; // Raymer-Hunt-Gardner up to this porosity
const double kWoodBase = 0.47; // Wood's suspension from this porosity
const double kWaveletCut = 40; // Wavelet taken as 0 where (pi f s)^2 > this

/// One layer of a column, from the top down
struct Layer {
  int index = 0; // In the column
  double z = 0; // Depth of its top below the final surface (m)
  double h = 0; // Thickness (m)
  double phi = 0, v = 0, rho = 0;
  double t = 0; // Two-way time of its top (s)
};

/// Interface: two-way time (s), reflection coefficient and depth below
/// the datum (m)
struct Spike {
  double t, r, d;
};

double raymer(double phi, double vm, double vf) {
  return (1 - phi) * (1 - phi) * vm + phi * vf;
}

double wood(double phi, double vm, double rhom, double vf, double rhof) {
  double rho = phi * rhof + (1 - phi) * rhom;
  double comp = phi / (rhof * vf * vf) + (1 - phi) / (rhom * vm * vm);
  return std::sqrt(1.0 / (rho * comp));
}

double velocity(double phi, double vm, double rhom, double vf,
    double rhof) {
  if (phi <= kRaymerTop)
    return raymer(phi, vm, vf);
  if (phi >= kWoodBase)
    return wood(phi, vm, rhom, vf, rhof);
  double a = (phi - kRaymerTop) / (kWoodBase - kRaymerTop);
  double s = (1 - a) / raymer(kRaymerTop, vm, vf) +
    a / wood(kWoodBase, vm, rhom, vf, rhof);
  return 1.0 / s;
}

double ricker(double s, double f) {
  double a = kPi * f * s;
  a *= a;
  if (a > kWaveletCut)
    return 0;
  return (1 - 2 * a) * dm::exp(-a);
}

/// Elastic model of the columns and their traces
struct Model {
  const SyntheticInput& in;
  const SyntheticRun& run;
  int nx, ny, nsed;
  double datum = 0;

  Model(const SyntheticInput& i, const SyntheticRun& r) : in(i), run(r) {
    nx = r.strata->nx();
    ny = r.strata->ny();
    nsed = r.strata->types();
  }

  /// Two-way time (s) from the datum down to elevation z
  double timeTo(double z) const {
    auto a = [&](double e) {
      double sea = run.sealevel;
      return e > sea ? (e - sea) / in.replacement_velocity :
        (e - sea) / in.fluid_velocity;
    };
    return 2 * (a(datum) - a(z));
  }

  /// Layers of column (ix, iy), top down (those with a thickness), and
  /// the time of the basement (s)
  void layers(int ix, int iy, std::vector<Layer>& out, double& tbase) const {
    out.clear();
    const long node = (long)iy * nx + ix;
    std::vector<double> sed(nsed);
    double top = (*run.top)(ix, iy);
    double t = timeTo(top), z = 0;
    double vf = in.fluid_velocity, rhof = in.fluid_density;
    bool decay = !in.decay.empty();
    for (int layer = run.strata->layers(); layer >= 1; layer--) {
      run.strata->volumes(node, layer, sed.data());
      double h = 0, phi0 = 0, c = 0, rhom = 0, slow = 0;
      for (int is = 0; is < nsed; is++) {
        double th = sed[is];
        if (!(th > 0))
          continue;
        h += th;
        phi0 += th * in.porosity[is];
        if (decay)
          c += th * in.decay[is];
        rhom += th * in.grain_density[is];
        slow += th / in.matrix_velocity[is];
      }
      if (!(h > 0))
        continue;
      phi0 /= h;
      c /= h;
      rhom /= h;
      double vm = h / slow;
      double phi = phi0;
      if (decay && c > 0)
        phi = phi0 * c / h * dm::exp(-z / c) * -dm::expm1(-h / c);
      Layer l;
      l.index = layer;
      l.z = z;
      l.h = h;
      l.phi = phi;
      l.rho = phi * rhof + (1 - phi) * rhom;
      l.v = velocity(phi, vm, rhom, vf, rhof);
      l.t = t;
      out.push_back(l);
      t += 2 * h / l.v;
      z += h;
    }
    tbase = t;
  }

  /// Reflection spikes of a column
  void spikes(int ix, int iy, const std::vector<Layer>& ls, double tbase,
      std::vector<Spike>& out) const {
    out.clear();
    double top = (*run.top)(ix, iy);
    double iw = in.fluid_density * in.fluid_velocity;
    double ib = in.basement_density * in.basement_velocity;
    // Above the deposit: the sea, or on land the first layer itself
    double above = top < run.sealevel ? iw :
      (ls.empty() ? ib : ls.front().rho * ls.front().v);
    double d0 = datum - top;
    for (const Layer& l : ls) {
      double i = l.rho * l.v;
      if (i != above)
        out.push_back({l.t, (i - above) / (i + above), d0 + l.z});
      above = i;
    }
    double base = ls.empty() ? 0 : ls.back().z + ls.back().h;
    if (ib != above)
      out.push_back({tbase, (ib - above) / (ib + above), d0 + base});
  }

  double amplitude(const std::vector<Spike>& sp, double t) const {
    double s = 0;
    for (const Spike& x : sp)
      s += x.r * ricker(t - x.t, in.frequency);
    return s;
  }

  /// Samples of a trace (spikes sorted by time)
  void trace(const std::vector<Spike>& sp, int ns, double dt,
      std::vector<float>& out) const {
    out.assign(ns, 0.0);
    std::vector<double> acc(ns, 0.0);
    double half = std::sqrt(kWaveletCut) / (kPi * in.frequency);
    for (const Spike& x : sp) {
      int j0 = std::max(0, (int)std::ceil((x.t - half) / dt));
      int j1 = std::min(ns - 1, (int)std::floor((x.t + half) / dt));
      for (int j = j0; j <= j1; j++)
        acc[j] += x.r * ricker(j * dt - x.t, in.frequency);
    }
    for (int j = 0; j < ns; j++)
      out[j] = (float)acc[j];
  }

  void world(int ix, int iy, double& x, double& y) const {
    double rot = -run.rotation * kPi / 180.0;
    double c = dm::cos(rot), s = dm::sin(rot);
    x = (ix * c - iy * s) * run.cellside + run.xorigin;
    y = (ix * s + iy * c) * run.cellside + run.yorigin;
  }
};

/// Node range of a region side ([[measure]] rules)
void nodeRange(bool has, double a, double b, double cellside, int n, int& i0,
    int& i1) {
  if (!has) {
    i0 = 0;
    i1 = n - 1;
    return;
  }
  if (a == b) {
    int i = (int)std::floor(a / cellside + 0.5);
    i0 = i1 = i < 0 ? 0 : (i > n - 1 ? n - 1 : i);
    return;
  }
  i0 = std::max(0, (int)std::ceil(a / cellside - 1e-4));
  i1 = std::min(n - 1, (int)std::floor(b / cellside + 1e-4));
}

std::string fixed(double v, int prec) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.*f", prec, v);
  return buf;
}

/// Two-way time below the datum of one column: slowness intervals from
/// the datum down (the last, the basement, unbounded)
struct TimeDepth {
  std::vector<double> z, t, s; // Top depth, its time, slowness

  TimeDepth(const Model& m, int ix, int iy, const std::vector<Layer>& ls) {
    const SyntheticInput& in = m.in;
    double top = (*m.run.top)(ix, iy), sea = m.run.sealevel;
    double rep = std::max(0.0, m.datum - std::max(sea, top));
    double flu = std::max(0.0, std::min(m.datum, sea) - top);
    double zz = 0, tt = 0;
    auto add = [&](double h, double sl) {
      z.push_back(zz);
      t.push_back(tt);
      s.push_back(sl);
      zz += h;
      tt += 2 * h * sl;
    };
    if (rep > 0)
      add(rep, 1.0 / in.replacement_velocity);
    if (flu > 0)
      add(flu, 1.0 / in.fluid_velocity);
    for (const Layer& l : ls)
      add(l.h, 1.0 / l.v);
    add(0, 1.0 / in.basement_velocity);
  }

  double at(double d) const {
    size_t i = std::upper_bound(z.begin(), z.end(), d) - z.begin();
    i = i == 0 ? 0 : i - 1;
    return t[i] + 2 * (d - z[i]) * s[i];
  }
};

/// Zero-offset section, PSPI depth migration and velocities in depth of
/// a [[seismic]] region (rows y0-y1, columns x0-x1, every n-th)
bool migrateSection(const Model& m, const SeismicSection& sec, int x0,
    int x1, int y0, int y1, int every, int ns, const std::string& base,
    const std::string& ext, std::ostream& log) {
  const SyntheticInput& in = m.in;
  const DepthMigrationInput& dmi = in.migration;
  const SyntheticRun& run = m.run;
  PspiModel pm;
  pm.nx = (x1 - x0) / every + 1;
  pm.ny = (y1 - y0) / every + 1;
  pm.dx = pm.dy = run.cellside * every;
  int ncol = pm.nx * pm.ny;
  std::vector<TimeDepth> td;
  std::vector<std::vector<Spike>> spikes(ncol);
  std::vector<Layer> ls;
  double tb, vmin = std::numeric_limits<double>::max(), dmax = 0;
  for (int iy = y0, c = 0; iy <= y1; iy += every)
    for (int ix = x0; ix <= x1; ix += every, c++) {
      if ((*run.top)(ix, iy) > m.datum + 1e-3) {
        log << "ERROR: [[seismic]] '" << sec.file << "': depth migration "
          "needs the datum at or above the surface (" << fixed(m.datum, 2) <<
          " m, surface " << fixed((*run.top)(ix, iy), 2) << " m at column " <<
          ix + 1 << ", row " << iy + 1 << ")" << std::endl;
        return false;
      }
      m.layers(ix, iy, ls, tb);
      m.spikes(ix, iy, ls, tb, spikes[c]);
      td.emplace_back(m, ix, iy, ls);
      const TimeDepth& p = td.back();
      for (size_t i = 0; i < p.s.size(); i++)
        if (i + 1 == p.s.size() || p.z[i + 1] > p.z[i])
          vmin = std::min(vmin, 1.0 / p.s[i]);
      dmax = std::max(dmax, p.z.back());
    }
  double fmax = dmi.max_frequency > 0 ? dmi.max_frequency :
    rickerMaxFrequency(in.frequency);
  fmax = std::min(fmax, 500.0 / in.sample_interval);
  double dz = dmi.depth_step;
  if (!(dz > 0)) {
    dz = vmin / (4 * fmax);
    dz = std::max(0.001, std::floor(dz * 1000) / 1000);
  }
  double half = std::sqrt(kWaveletCut) / (kPi * in.frequency);
  double depth = dmi.depth > 0 ? dmi.depth :
    dmax + half * in.basement_velocity / 2;
  int nz = (int)std::ceil(depth / dz - 1e-9) + 1;
  if (nz > 65535) {
    log << "ERROR: [[seismic]] '" << sec.file << "': " << nz << " depth "
      "samples (at most 65535): raise depth_step" << std::endl;
    return false;
  }
  pm.nz = nz;
  pm.dz = dz;
  pm.slowness.resize((size_t)nz * ncol);
  pm.reflectors.resize(ncol);
  int dropped = 0;
  for (int c = 0; c < ncol; c++) {
    const TimeDepth& p = td[c];
    double t0 = 0;
    for (int k = 0; k < nz; k++) {
      double t1 = p.at((k + 1) * dz);
      pm.slowness[(size_t)k * ncol + c] = (t1 - t0) / (2 * dz);
      t0 = t1;
    }
    for (const Spike& x : spikes[c]) {
      int k = (int)std::floor(x.d / dz);
      if (k >= nz) {
        dropped++;
        continue;
      }
      pm.reflectors[c].push_back({k, p.at(x.d) - p.at(k * dz), x.r});
    }
  }
  PspiSettings ps;
  ps.dt = in.sample_interval * 1e-3;
  ps.ns = ns;
  ps.frequency = in.frequency;
  ps.max_frequency = fmax;
  ps.velocity_scale = dmi.velocity_scale;
  ps.reference_spacing = dmi.reference_spacing;
  ps.max_references = (int)dmi.max_references;
  ps.padding = dmi.padding;
  PspiResult r;
  pspiModelAndMigrate(pm, ps, r);

  auto traces = [&](const std::vector<double>& v, int n) {
    std::vector<SegyTrace> out;
    for (int iy = y0, c = 0; iy <= y1; iy += every)
      for (int ix = x0; ix <= x1; ix += every, c++) {
        SegyTrace t;
        t.inline_no = iy + 1;
        t.crossline_no = ix + 1;
        m.world(ix, iy, t.x, t.y);
        t.elevation = (*run.top)(ix, iy);
        t.samples.assign(v.begin() + (size_t)c * n,
          v.begin() + (size_t)(c + 1) * n);
        out.push_back(std::move(t));
      }
    return out;
  };
  std::vector<double> vel((size_t)ncol * nz);
  for (int c = 0; c < ncol; c++)
    for (int k = 0; k < nz; k++)
      vel[(size_t)c * nz + k] =
        (double)(1.0 / pm.slowness[(size_t)k * ncol + c]);
  std::vector<std::string> common = {
    "DATUM ELEVATION " + fixed(m.datum, 2) + " M, SEA LEVEL " +
      fixed(run.sealevel, 2) + " M",
    "INLINE = GRID ROW (BYTES 189-192), CROSSLINE = GRID COLUMN (193-196)",
    "CDP X, Y (BYTES 181-188): WORLD COORDINATES (M), SCALAR -100",
    "SURFACE ELEVATION (BYTES 45-48), SCALAR -100",
    "GRID CELL SIDE " + fixed(run.cellside, 2) + " M, ROTATION " +
      fixed(run.rotation, 2) + " DEG, EVERY " + std::to_string(every),
    "SAMPLES: IEEE FLOAT (FORMAT 5), BIG-ENDIAN",
    "TRACES: " + std::to_string(ncol)};
  auto depthText = [&](const std::string& what) {
    std::vector<std::string> t = {what,
      "DEPTH SAMPLES: " + std::to_string(nz) + " EVERY " + fixed(dz, 3) +
        " M DOWN FROM THE DATUM",
      "SAMPLE INTERVAL FIELD (BYTES 3217-3218, 117-118) IN MM"};
    t.insert(t.end(), common.begin(), common.end());
    return t;
  };
  std::vector<std::string> zoText = {
    "STDSA ZERO-OFFSET SECTION: EXPLODING REFLECTOR, ONE-WAY WAVE",
    "EQUATION (PSPI), NO MULTIPLES, NO TRANSMISSION LOSS",
    "ZERO-PHASE RICKER WAVELET, PEAK FREQUENCY " + fixed(in.frequency, 1) +
      " HZ, UP TO " + fixed(fmax, 1) + " HZ",
    "SAMPLE INTERVAL " + fixed(in.sample_interval, 3) + " MS, " +
      std::to_string(ns) + " SAMPLES, TIME ZERO AT THE DATUM"};
  zoText.insert(zoText.end(), common.begin(), common.end());
  std::vector<std::string> imText = depthText(
    "STDSA PSPI DEPTH MIGRATION OF THE ZERO-OFFSET SECTION");
  imText.insert(imText.begin() + 1, "MIGRATION VELOCITY = TRUE VELOCITY x " +
    fixed(dmi.velocity_scale, 3) + ", " + std::to_string(r.most_references) +
    " REFERENCE VELOCITIES AT MOST");
  std::vector<std::string> vText = depthText(
    "STDSA INTERVAL VELOCITY IN DEPTH (M/S), TRUE (NOT SCALED)");
  struct Out {
    std::string path;
    const std::vector<std::string>* text;
    double si;
    std::vector<SegyTrace> tr;
  };
  Out outs[] = {
    {base + "_zero_offset" + ext, &zoText, in.sample_interval,
      traces(r.zero_offset, ns)},
    {base + "_depth" + ext, &imText, dz, traces(r.image, nz)},
    {base + "_velocity" + ext, &vText, dz, traces(vel, nz)}};
  bool ok = true;
  std::string err;
  for (Out& o : outs) {
    std::vector<std::string> text = *o.text;
    text.resize(39);
    text.push_back("END TEXTUAL HEADER");
    if (!writeSegy(o.path, text, o.si, o.tr, err)) {
      log << "ERROR: " << err << std::endl;
      ok = false;
    }
  }
  log << "  depth migration (PSPI): " << nz << " depth samples of " <<
    fixed(dz, 3) << " m, " << r.frequencies << " frequencies up to " <<
    fixed(fmax, 1) << " Hz, up to " << r.most_references << " reference "
    "velocities, velocity scale " << dmi.velocity_scale << ", " <<
    r.padded_x << " x " << r.padded_y << " padded columns" << std::endl;
  if (dropped)
    log << "  WARNING: " << dropped << " reflector(s) below the depth "
      "of the migration (" << fixed((nz - 1) * dz, 1) << " m) left out" <<
      std::endl;
  for (const Out& o : outs)
    log << "  seismic '" << o.path << "'" << std::endl;
  return ok;
}

} // namespace

bool setupSynthetic(SyntheticInput& in, int nsed, const Vec& comp_porosity,
    const Vec& comp_decay, std::ostream& log) {
  auto perSed = [&](Vec& v, const char* what, double def, bool need) {
    if (v.empty() && !need)
      v = Vec(nsed, arma::fill::value(def));
    else if (v.n_elem == 1 && nsed > 1)
      v = Vec(nsed, arma::fill::value(v(0)));
    if ((int)v.n_elem != nsed) {
      log << "ERROR: [synthetic] " << what << " needs one value, or one per "
        "sediment (" << nsed << ")" << std::endl;
      return false;
    }
    return true;
  };
  if (!perSed(in.matrix_velocity, "matrix_velocity", 0, true) ||
      !perSed(in.grain_density, "grain_density", 2650, false))
    return false;
  if (in.porosity.empty()) {
    if (comp_porosity.empty()) {
      log << "ERROR: [synthetic] needs porosity (and decay_length) when "
        "there is no [compaction]" << std::endl;
      return false;
    }
    in.porosity = comp_porosity;
    if (in.decay.empty())
      in.decay = comp_decay;
  }
  if (!perSed(in.porosity, "porosity", 0, true))
    return false;
  if (!in.decay.empty() && !perSed(in.decay, "decay_length", 0, true))
    return false;
  for (int is = 0; is < nsed; is++) {
    if (!(in.matrix_velocity(is) > in.fluid_velocity) ||
        !(in.grain_density(is) > in.fluid_density) ||
        !(in.porosity(is) >= 0 && in.porosity(is) < 1) ||
        (!in.decay.empty() && !(in.decay(is) > 0))) {
      log << "ERROR: [synthetic] sediment " << is + 1 << ": matrix_velocity "
        "and grain_density above those of the fluid, porosity 0 or more "
        "and below 1, decay_length above 0" << std::endl;
      return false;
    }
  }
  if (!(in.fluid_velocity > 0) || !(in.fluid_density > 0) ||
      !(in.basement_velocity > 0) || !(in.basement_density > 0) ||
      !(in.replacement_velocity > 0)) {
    log << "ERROR: [synthetic] velocities and densities must be above 0" <<
      std::endl;
    return false;
  }
  if (!(in.frequency > 0) || !(in.sample_interval > 0) ||
      in.sample_interval > 65 || in.length < 0 || !(in.well_step > 0)) {
    log << "ERROR: [synthetic] frequency, sample_interval (at most 65 ms) "
      "and well_step must be above 0, length 0 or more" << std::endl;
    return false;
  }
  if (in.frequency * in.sample_interval * 1e-3 > 0.25)
    log << "WARNING: [synthetic] sample_interval " << in.sample_interval <<
      " ms is coarse for a " << in.frequency << " Hz wavelet (aliasing; "
      "at most " << 250 / in.frequency << " ms)" << std::endl;
  for (const SeismicSection& s : in.seismic)
    if (!(s.every >= 1) || s.every != std::floor(s.every)) {
      log << "ERROR: [[seismic]] '" << s.file << "': every must be a whole "
        "number, 1 or more" << std::endl;
      return false;
    }
  const DepthMigrationInput& dm = in.migration;
  if (dm.depth_step < 0 || dm.depth < 0 || !(dm.velocity_scale > 0) ||
      !(dm.reference_spacing > 0) || !(dm.max_references >= 1) ||
      dm.max_references != std::floor(dm.max_references) ||
      dm.max_references > 64 || dm.padding < 0 || dm.padding > 4 ||
      dm.max_frequency < 0) {
    log << "ERROR: [depth_migration] depth_step, depth and max_frequency 0 "
      "or more, velocity_scale and reference_spacing above 0, "
      "max_references a whole number from 1 to 64, padding from 0 to 4" <<
      std::endl;
    return false;
  }
  if (in.seismic.empty() && in.wells.empty())
    log << "WARNING: [synthetic] without [[seismic]] or [[well]]: nothing "
      "is written" << std::endl;
  return true;
}

bool checkSections(const SyntheticInput& in, double cellside, int nx, int ny,
  std::ostream& log) {
  for (const SeismicSection& s : in.seismic) {
    int x0, x1, y0, y1;
    nodeRange(s.has_x, s.x0, s.x1, cellside, nx, x0, x1);
    nodeRange(s.has_y, s.y0, s.y1, cellside, ny, y0, y1);
    if (x1 >= x0 && y1 >= y0)
      continue;
    log << "ERROR: [[seismic]] '" << s.file << "': no node of the grid lies "
      "in its " << (x1 < x0 ? "x" : "y") << " range (nodes every " <<
      cellside << " m from 0 to " << ((x1 < x0 ? nx : ny) - 1) * cellside <<
      " m)" << std::endl;
    return false;
  }
  return true;
}

bool writeSynthetics(const SyntheticInput& in, const SyntheticRun& run,
    std::ostream& log) {
  Model m(in, run);
  int nx = m.nx, ny = m.ny;
  const Grid& top = *run.top;
  m.datum = in.has_datum ? in.datum :
    std::max((double)run.sealevel, (double)top.max());
  double dt = in.sample_interval * 1e-3;
  double half = std::sqrt(kWaveletCut) / (kPi * in.frequency);

  // Trace length: to the deepest basement plus the wavelet
  std::vector<Layer> ls;
  std::vector<Spike> sp;
  double tmax = 0, tb;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      m.layers(ix, iy, ls, tb);
      tmax = std::max(tmax, tb);
    }
  int ns = in.length > 0 ? (int)std::floor(in.length / in.sample_interval +
    1e-6) + 1 : (int)std::ceil((tmax + half) / dt) + 1;
  if (ns > 65535)
    ns = 65535;

  log << std::endl << "Synthetics: Ricker " << in.frequency << " Hz, " <<
    ns << " samples of " << in.sample_interval << " ms, datum " <<
    fixed(m.datum, 2) << " m" << std::endl;
  if (!checkSections(in, run.cellside, nx, ny, log))
    return false;
  bool ok = true;
  std::string err;
  std::filesystem::path dir(run.folder);

  for (const SeismicSection& s : in.seismic) {
    int x0, x1, y0, y1, every = (int)s.every;
    nodeRange(s.has_x, s.x0, s.x1, run.cellside, nx, x0, x1);
    nodeRange(s.has_y, s.y0, s.y1, run.cellside, ny, y0, y1);
    std::vector<SegyTrace> traces;
    for (int iy = y0; iy <= y1; iy += every)
      for (int ix = x0; ix <= x1; ix += every) {
        m.layers(ix, iy, ls, tb);
        m.spikes(ix, iy, ls, tb, sp);
        SegyTrace t;
        t.inline_no = iy + 1;
        t.crossline_no = ix + 1;
        m.world(ix, iy, t.x, t.y);
        t.elevation = top(ix, iy);
        m.trace(sp, ns, dt, t.samples);
        traces.push_back(std::move(t));
      }
    std::vector<std::string> text = {
      "STDSA SYNTHETIC SEISMIC: NORMAL INCIDENCE, NO MULTIPLES",
      "ZERO-PHASE RICKER WAVELET, PEAK FREQUENCY " +
        fixed(in.frequency, 1) + " HZ",
      "SAMPLE INTERVAL " + fixed(in.sample_interval, 3) + " MS, " +
        std::to_string(ns) + " SAMPLES, TIME ZERO AT THE DATUM",
      "DATUM ELEVATION " + fixed(m.datum, 2) + " M, SEA LEVEL " +
        fixed(run.sealevel, 2) + " M",
      "INLINE = GRID ROW (BYTES 189-192), CROSSLINE = GRID COLUMN (193-196)",
      "CDP X, Y (BYTES 181-188): WORLD COORDINATES (M), SCALAR -100",
      "SURFACE ELEVATION (BYTES 45-48), SCALAR -100",
      "GRID CELL SIDE " + fixed(run.cellside, 2) + " M, ROTATION " +
        fixed(run.rotation, 2) + " DEG",
      "SAMPLES: IEEE FLOAT (FORMAT 5), BIG-ENDIAN",
      "TRACES: " + std::to_string(traces.size())};
    text.resize(39);
    text.push_back("END TEXTUAL HEADER");
    std::string path = (dir / s.file).string();
    if (!writeSegy(path, text, in.sample_interval, traces, err)) {
      log << "ERROR: " << err << std::endl;
      ok = false;
      continue;
    }
    log << "  seismic '" << path << "': " << traces.size() << " trace(s), "
      "rows " << y0 + 1 << "-" << y1 + 1 << ", columns " << x0 + 1 << "-" <<
      x1 + 1 << std::endl;
    if (s.depth_migration) {
      std::filesystem::path p(path);
      std::string ext = p.extension().string();
      std::string base = (p.parent_path() / p.stem()).string();
      if (!migrateSection(m, s, x0, x1, y0, y1, every, ns, base, ext, log))
        ok = false;
    }
  }

  int ngroup = run.strata->sources(), nclass = run.strata->classes();
  std::vector<double> sed(run.strata->types());
  int nsrc = ngroup > 1 ? (int)run.sources.size() : 0;
  for (const SyntheticWell& w : in.wells) {
    int ix, iy, unused;
    nodeRange(true, w.x, w.x, run.cellside, nx, ix, unused);
    nodeRange(true, w.y, w.y, run.cellside, ny, iy, unused);
    m.layers(ix, iy, ls, tb);
    m.spikes(ix, iy, ls, tb, sp);
    // Each step laid one layer down
    int nlay = run.strata->layers() + 1;
    std::vector<double> age(nlay, std::numeric_limits<double>::quiet_NaN());
    for (int k = 1; k < (int)run.times.size(); k++)
      if (run.first_layer + k < nlay)
        age[run.first_layer + k] = run.times[k];
    double total = ls.empty() ? 0 : ls.back().z + ls.back().h;
    int nd = (int)std::floor(total / in.well_step + 1e-6) + 1;
    std::vector<LasCurve> c = {
      {"DEPT", "M", "Depth below the final surface", {}},
      {"ELEV", "M", "Elevation", {}},
      {"TWT", "MS", "Two-way time from the datum", {}},
      {"AGE", "KA", "End of the step that laid the layer down", {}},
      {"PHI", "V/V", "Porosity", {}},
      {"VP", "M/S", "P-wave velocity", {}},
      {"RHOB", "KG/M3", "Bulk density", {}},
      {"AI", "KPA.S/M", "Acoustic impedance (1e3 kg/m2/s)", {}},
      {"SYN", "", "Synthetic trace at TWT", {}}};
    for (int is = 0; is < nclass; is++)
      c.push_back({"SED" + std::to_string(is + 1), "V/V",
        "Fraction of sediment " + std::to_string(is + 1), {}});
    for (int t = 0; t < nsrc; t++)
      c.push_back({sourceKeyword(run.sources[t]), "V/V",
        "Fraction from source " + run.sources[t], {}});
    const std::vector<unsigned char>* fac = run.facies ?
      &run.facies->classes(ix, iy) : nullptr;
    if (fac)
      c.push_back({"FACIES", "", "Facies class (FAC parameters; 0: none)",
        {}});
    size_t li = 0;
    for (int k = 0; k < nd; k++) {
      double d = k * (double)in.well_step;
      while (li + 1 < ls.size() && d >= ls[li].z + ls[li].h)
        li++;
      double nan = std::numeric_limits<double>::quiet_NaN();
      c[0].values.push_back(d);
      c[1].values.push_back(top(ix, iy) - d);
      if (ls.empty()) {
        double t = m.timeTo(top(ix, iy));
        c[2].values.push_back(t * 1e3);
        for (int q = 3; q < 8; q++)
          c[q].values.push_back(nan);
        c[8].values.push_back(m.amplitude(sp, t));
        for (int q = 9; q < (int)c.size(); q++)
          c[q].values.push_back(nan);
        continue;
      }
      const Layer& l = ls[li];
      double t = l.t + 2 * std::min(d - l.z, l.h) / l.v;
      c[2].values.push_back(t * 1e3);
      c[3].values.push_back(age[l.index]);
      c[4].values.push_back(l.phi);
      c[5].values.push_back(l.v);
      c[6].values.push_back(l.rho);
      c[7].values.push_back(l.rho * l.v * 1e-3);
      c[8].values.push_back(m.amplitude(sp, t));
      run.strata->volumes((long)iy * nx + ix, l.index, sed.data());
      for (int is = 0; is < nclass; is++) {
        double v = 0;
        for (int t = 0; t < ngroup; t++)
          v += sed[is * ngroup + t];
        c[9 + is].values.push_back(v / l.h);
      }
      for (int t = 0; t < nsrc; t++) {
        double v = 0;
        for (int is = 0; is < nclass; is++)
          v += sed[is * ngroup + t];
        c[9 + nclass + t].values.push_back(v / l.h);
      }
      if (fac)
        c.back().values.push_back(l.index < (int)fac->size() ?
          (double)(*fac)[l.index] : 0.0);
    }
    double wx, wy;
    m.world(ix, iy, wx, wy);
    std::string file = w.file.empty() ? w.name + ".las" : w.file;
    std::string path = (dir / file).string();
    std::vector<LasParam> params = {
      {"BASE", "M", total, "DEPOSIT THICKNESS (TOP OF THE BASEMENT)"},
      {"TBASE", "MS", tb * 1e3, "TWO-WAY TIME OF THE BASEMENT"},
      {"DATUM", "M", m.datum, "ELEVATION OF TIME ZERO"},
      {"SEA", "M", run.sealevel, "SEA LEVEL AT THE END"}};
    if (fac) {
      std::vector<std::string> names = run.facies->names();
      for (size_t k = 0; k < names.size(); k++)
        params.push_back({"FAC" + std::to_string(k + 1), "", (double)(k + 1),
          names[k]});
    }
    if (!writeLas(path, w.name, wx, wy, in.well_step, params, c, err)) {
      log << "ERROR: " << err << std::endl;
      ok = false;
      continue;
    }
    log << "  well " << w.name << " '" << path << "': column " << ix + 1 <<
      ", row " << iy + 1 << ", " << fixed(total, 2) << " m of deposit, "
      "basement at " << fixed(tb * 1e3, 1) << " ms" << std::endl;
  }
  return ok;
}

} // namespace stdsa
