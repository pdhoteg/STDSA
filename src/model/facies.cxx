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
    Facies classification, net-to-gross and net-body connectivity
\*---------------------------------------------------------------------------*/

#include "facies.h"
#include "model_state.h"
#include "core/loads.h"

#include <algorithm>
#include <iomanip>
#include <ostream>
#include <set>

namespace stdsa {

namespace {

/// Union-find over the layers of all columns (roots: the smallest index)
struct Bodies {
  std::vector<size_t> parent;
  explicit Bodies(size_t n) : parent(n) {
    for (size_t i = 0; i < n; i++)
      parent[i] = i;
  }
  size_t find(size_t i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  }
  void unite(size_t a, size_t b) {
    a = find(a);
    b = find(b);
    if (a < b)
      parent[b] = a;
    else if (b < a)
      parent[a] = b;
  }
};

void range(std::ostream& log, const char* what, double a, double b,
    const char* unit) {
  log << ", " << what << " " << a << " to " << b << unit;
}

} // namespace

bool Facies::setup(const FaciesInput& in, const Strata& strata,
    std::ostream& log) {
  in_ = in;
  int nclass = strata.classes();
  if (in_.classes.size() > 250) {
    log << "ERROR: [[facies]]: at most 250 classes" << std::endl;
    return false;
  }
  std::set<std::string> seen;
  for (const FaciesClass& f : in_.classes) {
    if (!seen.insert(f.name).second) {
      log << "ERROR: [[facies]] name '" << f.name << "' is given twice" <<
        std::endl;
      return false;
    }
    for (int k : f.sediments)
      if (k < 1 || k > nclass) {
        log << "ERROR: [[facies]] '" << f.name << "': sediment " << k <<
          " is not one of the " << nclass << " sediments" << std::endl;
        return false;
      }
  }
  nx_ = strata.nx();
  ny_ = strata.ny();
  nsource_ = strata.sources();
  codes_.assign((size_t)nx_ * ny_,
    std::vector<unsigned char>(strata.layers() + 1, 0));
  return true;
}

void Facies::describe(std::ostream& log) const {
  log << "Facies: " << in_.classes.size() << " class(es), the first that "
    "holds" << std::endl;
  for (size_t c = 0; c < in_.classes.size(); c++) {
    const FaciesClass& f = in_.classes[c];
    log << "  " << c + 1 << " " << f.name;
    if (f.has_depth)
      range(log, "water depth", f.depth_min, f.depth_max, " m");
    if (f.has_fraction) {
      log << ", SED";
      for (size_t i = 0; i < f.sediments.size(); i++)
        log << (i == 0 ? "" : "+") << f.sediments[i];
      log << " fraction " << f.fraction_min << " to " << f.fraction_max;
    }
    if (f.has_thickness)
      range(log, "thickness", f.thickness_min, f.thickness_max, " m");
    if (!f.has_depth && !f.has_fraction && !f.has_thickness)
      log << ", always";
    log << (f.net ? ", net" : "") << std::endl;
  }
}

std::vector<std::string> Facies::names() const {
  std::vector<std::string> n;
  for (const FaciesClass& f : in_.classes)
    n.push_back(f.name);
  return n;
}

unsigned char Facies::classOf(const double* sed, double h, double d) const {
  if (!(h > 0))
    return 0;
  const int ngroup = nsource_;
  for (size_t c = 0; c < in_.classes.size(); c++) {
    const FaciesClass& f = in_.classes[c];
    if (f.has_depth && (d < f.depth_min || d > f.depth_max))
      continue;
    if (f.has_thickness && (h < f.thickness_min || h > f.thickness_max))
      continue;
    if (f.has_fraction) {
      double s = 0;
      for (int k : f.sediments)
        for (int t = 0; t < ngroup; t++)
          s += sed[(k - 1) * ngroup + t];
      double frac = s / h;
      if (frac < f.fraction_min || frac > f.fraction_max)
        continue;
    }
    return (unsigned char)(c + 1);
  }
  return 0;
}

void Facies::afterStep(const Strata& strata, const Grid& top,
    double sealevel, Grid& map) {
  map.zeros(nx_, ny_);
  const int layer = strata.layers(); // The deposit of the step
  std::vector<double> dep(strata.types());
  for (int iy = 0; iy < ny_; iy++)
    for (int ix = 0; ix < nx_; ix++) {
      const size_t node = (size_t)iy * nx_ + ix;
      strata.volumes((long)node, layer, dep.data());
      unsigned char c = classOf(dep.data(), loadSum(dep.data(),
        strata.types()), sealevel - top(ix, iy));
      codes_[node].resize(layer + 1, 0);
      codes_[node][layer] = c;
      map(ix, iy) = c;
    }
}

void Facies::gather(const std::vector<int>& src) {
  std::vector<std::vector<unsigned char>> old = codes_;
  for (size_t i = 0; i < codes_.size() && i < src.size(); i++)
    codes_[i] = old[src[i]];
}

void Facies::finish(const Strata& strata, const Grid& top,
    int first_layer, double cellside, ResultFile& out,
    std::ostream& log) const {
  size_t nn = (size_t)nx_ * ny_, nclass = in_.classes.size();
  std::vector<bool> netclass(nclass + 1, false);
  for (size_t c = 0; c < nclass; c++)
    netclass[c + 1] = in_.classes[c].net;

  // Layers of all columns: elevation of their base and top, thickness
  std::vector<size_t> first(nn + 1, 0);
  const int nlay = strata.layers() + 1; // With the rock
  for (size_t i = 0; i < nn; i++)
    first[i + 1] = first[i] + nlay;
  size_t ncell = first[nn];
  std::vector<double> zbase(ncell, 0), ztop(ncell, 0), thick(ncell, 0);
  std::vector<unsigned char> code(ncell, 0);
  std::vector<bool> isnet(ncell, false);
  Grid gross(nx_, ny_, arma::fill::zeros), net(nx_, ny_, arma::fill::zeros);
  std::vector<double> classvol(nclass + 1, 0);
  for (int iy = 0; iy < ny_; iy++)
    for (int ix = 0; ix < nx_; ix++) {
      size_t i = (size_t)iy * nx_ + ix;
      const std::vector<unsigned char>& codes = codes_[i];
      double z = top(ix, iy), g = 0, s = 0;
      for (int layer = nlay - 1; layer >= 1; layer--) {
        size_t c = first[i] + layer;
        double h = strata.thickness((long)i, layer);
        ztop[c] = z;
        z -= h;
        zbase[c] = z;
        thick[c] = h;
        code[c] = layer < (int)codes.size() ? codes[layer] : 0;
        isnet[c] = h > 0 && netclass[code[c]];
        classvol[code[c]] += h;
        g += h;
        if (isnet[c])
          s += h;
      }
      gross(ix, iy) = (double)g;
      net(ix, iy) = (double)s;
    }

  // Join the net layers: up the columns, then across neighbouring columns
  Bodies b(ncell);
  for (size_t i = 0; i < nn; i++) {
    size_t prev = 0;
    bool have = false;
    for (size_t c = first[i] + 1; c < first[i + 1]; c++) {
      if (!(thick[c] > 0))
        continue;
      if (have && isnet[c] && isnet[prev])
        b.unite(prev, c);
      prev = c;
      have = true;
    }
  }
  auto join = [&](size_t i, size_t j) {
    size_t p = first[i] + 1, q = first[j] + 1;
    while (p < first[i + 1] && q < first[j + 1]) {
      if (!isnet[p]) {
        p++;
        continue;
      }
      if (!isnet[q]) {
        q++;
        continue;
      }
      if (std::min(ztop[p], ztop[q]) > std::max(zbase[p], zbase[q]))
        b.unite(p, q);
      if (ztop[p] < ztop[q])
        p++;
      else
        q++;
    }
  };
  for (int iy = 0; iy < ny_; iy++)
    for (int ix = 0; ix < nx_; ix++) {
      size_t i = (size_t)iy * nx_ + ix;
      if (ix + 1 < nx_)
        join(i, i + 1);
      if (iy + 1 < ny_)
        join(i, i + nx_);
    }

  // Bodies by volume (ties: in the order they are first met)
  std::vector<double> vol(ncell, 0);
  std::vector<size_t> roots;
  std::vector<bool> met(ncell, false);
  for (size_t c = 0; c < ncell; c++) {
    if (!isnet[c])
      continue;
    size_t r = b.find(c);
    if (!met[r]) {
      met[r] = true;
      roots.push_back(r);
    }
    vol[r] += thick[c];
  }
  std::stable_sort(roots.begin(), roots.end(),
    [&](size_t a, size_t c) { return vol[a] > vol[c]; });
  std::vector<unsigned> rank(ncell, 0);
  for (size_t k = 0; k < roots.size(); k++)
    rank[roots[k]] = (unsigned)(k + 1);

  Grid ntg(nx_, ny_, arma::fill::zeros), conn(nx_, ny_, arma::fill::zeros);
  for (int iy = 0; iy < ny_; iy++)
    for (int ix = 0; ix < nx_; ix++) {
      size_t i = (size_t)iy * nx_ + ix;
      double inlargest = 0;
      for (size_t c = first[i] + 1; c < first[i + 1]; c++)
        if (isnet[c] && rank[b.find(c)] == 1)
          inlargest += thick[c];
      if (gross(ix, iy) > 0)
        ntg(ix, iy) = net(ix, iy) / gross(ix, iy);
      if (net(ix, iy) > 0)
        conn(ix, iy) = (double)(inlargest / net(ix, iy));
    }

  // Body of the deposit of each step
  int nsteps = strata.layers() - first_layer;
  Volume body(nx_, ny_, nsteps, arma::fill::zeros);
  for (int k = 0; k < nsteps; k++)
    for (size_t i = 0; i < nn; i++) {
      size_t c = first[i] + first_layer + 1 + k;
      if (isnet[c])
        body.slice(k)[i] = (double)rank[b.find(c)];
    }

  out.put("NET_TO_GROSS", ntg);
  out.put("NET_THICKNESS", net);
  out.put("CONNECTED_FRACTION", conn);
  out.put("NET_BODY", body);

  // Report
  double area = (double)cellside * cellside, all = 0, netvol = 0;
  for (size_t c = 0; c <= nclass; c++) {
    all += classvol[c];
    if (netclass[c])
      netvol += classvol[c];
  }
  std::ios state(nullptr);
  state.copyfmt(log);
  log << std::endl << "Facies of the deposit (km3, part):" << std::endl;
  for (size_t c = 0; c <= nclass; c++) {
    if (c == 0 && classvol[0] <= 0)
      continue;
    log << "  " << std::left << std::setw(24) <<
      (c == 0 ? std::string("(none)") : in_.classes[c - 1].name) <<
      std::right << " " << std::fixed << std::setprecision(4) <<
      classvol[c] * area * 1e-9 << "  " << std::setprecision(3) <<
      (all > 0 ? classvol[c] / all : 0.0) << (netclass[c] ? "  net" : "") <<
      std::endl;
  }
  log.copyfmt(state);
  if (std::none_of(netclass.begin(), netclass.end(), [](bool x) {
      return x; })) {
    log << "No net facies (net = true): no net bodies" << std::endl;
    return;
  }
  double largest = roots.empty() ? 0 : vol[roots[0]];
  size_t big = 0; // Bodies with 1 % of the net or more
  for (size_t r : roots)
    if (vol[r] >= 0.01 * netvol)
      big++;
  log << std::fixed << std::setprecision(4) << "Net: " << netvol * area *
    1e-9 << " km3, net-to-gross " << std::setprecision(3) <<
    (all > 0 ? netvol / all : 0.0) << "; " << roots.size() <<
    " bodies (" << big << " with 1 % of the net or more), the largest " <<
    std::setprecision(4) << largest * area *
    1e-9 << " km3 (" << std::setprecision(3) << (netvol > 0 ? largest /
    netvol : 0.0) << " of the net)" << std::endl;
  log.copyfmt(state);
}

void Facies::save(StateWriter& w) const {
  w.put(codes_);
}

void Facies::load(StateReader& r) {
  r.get(codes_);
  if (r.ok() && codes_.size() != (size_t)nx_ * ny_)
    r.fail("the checkpoint has facies codes of another grid");
}

} // namespace stdsa
