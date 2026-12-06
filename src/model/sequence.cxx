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
    Shoreline trajectory and systems tracts: measures, tracts, maps, log
\*---------------------------------------------------------------------------*/

#include "sequence.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <ostream>
#include <vector>

using namespace std;

namespace stdsa {

namespace {

enum { None = 0, FSST = 1, LST = 2, TST = 3, HST = 4 };

/// Sea nodes: below sea level and joined (4 neighbours) to water at the
/// grid edge; all water if none touches the edge (a closed lake basin)
vector<char> seaNodes(const Grid& z, float sea) {
  int nx = (int)z.n_rows, ny = (int)z.n_cols;
  vector<char> wet((size_t)nx * ny, 0), out((size_t)nx * ny, 0);
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++)
      wet[(size_t)iy * nx + ix] = z(ix, iy) < sea ? 1 : 0;
  vector<int> stack;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      size_t i = (size_t)iy * nx + ix;
      if ((ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1) && wet[i] &&
          !out[i]) {
        out[i] = 1;
        stack.push_back((int)i);
      }
    }
  if (stack.empty())
    return wet;
  while (!stack.empty()) {
    int i = stack.back();
    stack.pop_back();
    int ix = i % nx, iy = i / nx;
    const int dx[4] = {1, -1, 0, 0}, dy[4] = {0, 0, 1, -1};
    for (int k = 0; k < 4; k++) {
      int jx = ix + dx[k], jy = iy + dy[k];
      if (jx < 0 || jy < 0 || jx >= nx || jy >= ny)
        continue;
      size_t j = (size_t)jy * nx + jx;
      if (wet[j] && !out[j]) {
        out[j] = 1;
        stack.push_back((int)j);
      }
    }
  }
  return out;
}

/// Length (in cells) of the contour between the sea and the land
/// (marching squares; lakes count as land)
double shoreLength(const Grid& z, float sea, const vector<char>& seamask) {
  int nx = (int)z.n_rows, ny = (int)z.n_cols;
  auto v = [&](int ix, int iy) {
    double d = (double)z(ix, iy) - sea;
    return seamask[(size_t)iy * nx + ix] ? d : std::max(d, 1e-3);
  };
  double len = 0;
  for (int iy = 0; iy + 1 < ny; iy++)
    for (int ix = 0; ix + 1 < nx; ix++) {
      double c[4] = {v(ix, iy), v(ix + 1, iy), v(ix + 1, iy + 1),
        v(ix, iy + 1)};
      const double px[4] = {0, 1, 1, 0}, py[4] = {0, 0, 1, 1};
      double cx[4], cy[4];
      int n = 0;
      for (int e = 0; e < 4; e++) { // Edges in turn round the cell
        double a = c[e], b = c[(e + 1) % 4];
        if ((a < 0) != (b < 0)) {
          double t = a / (a - b);
          cx[n] = px[e] + t * (px[(e + 1) % 4] - px[e]);
          cy[n] = py[e] + t * (py[(e + 1) % 4] - py[e]);
          n++;
        }
      }
      for (int k = 0; k + 1 < n; k += 2)
        len += std::hypot(cx[k + 1] - cx[k], cy[k + 1] - cy[k]);
    }
  return len;
}

double landCells(const vector<char>& seamask) {
  double n = 0;
  for (char c : seamask)
    n += c ? 0 : 1;
  return n;
}

} // namespace

const char* Sequence::tractName(int t) {
  static const char* names[5] = {"-", "FSST", "LST", "TST", "HST"};
  return t >= 0 && t < 5 ? names[t] : "-";
}

void Sequence::setup(const SequenceInput& in, float cellside) {
  in_ = in;
  cellside_ = cellside;
  if (in_.still_move < 0)
    in_.still_move = 0.5F * cellside;
}

void Sequence::describe(ostream& log) const {
  if (!in_.on)
    return;
  log << "Sequence: shoreline trajectory and systems tracts, a shoreline "
    "move under " << in_.still_move << " m counts as still";
  if (!in_.file.empty())
    log << "; per step in '" << in_.file << "'";
  log << endl;
}

bool Sequence::openFile(int first, ostream& log) {
  if (!in_.on || in_.file.empty())
    return true;
  vector<string> keep;
  if (first > 0) {
    ifstream f(in_.file);
    string line;
    bool head = true;
    while (getline(f, line)) {
      if (head) {
        head = false;
        continue;
      }
      if (atoi(line.c_str()) <= first)
        keep.push_back(line);
    }
  }
  filesystem::path p(in_.file);
  error_code ec;
  if (p.has_parent_path())
    filesystem::create_directories(p.parent_path(), ec);
  csv_.open(in_.file, ios::binary | ios::trunc);
  if (!csv_) {
    log << "ERROR: [sequence] cannot write '" << in_.file << "'" << endl;
    return false;
  }
  csv_ << "step,time_ka,sea_level_m,rel_sea_level_change_m,land_area_km2,"
    "shoreline_length_km,shoreline_move_m,tract,key_surface\n";
  for (const string& l : keep)
    csv_ << l << "\n";
  return true;
}

void Sequence::beginStep(const Grid& top, const Grid& uplift,
  const ColumnGrid& columns, float sealevel, double time) {
  time0_ = time;
  int nx = columns.numCols(), ny = columns.numRows();
  nlayers0_.resize((size_t)nx * ny);
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++)
      nlayers0_[(size_t)iy * nx + ix] = columns(ix, iy).nLayers();
  top0_ = top;
  uplift0_ = uplift;
  sea0_ = sealevel;
}

void Sequence::endStep(int istep, double time, const Grid& top,
  const Grid& uplift, const ColumnGrid& columns, float sealevel,
  Grid& accommodation, Grid& a_to_s, Grid& tract) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols;
  double area = (double)cellside_ * cellside_;
  // Uplift of the step
  Grid up(nx, ny, arma::fill::zeros);
  if (!uplift.empty())
    up = uplift;
  if (!uplift0_.empty())
    up -= uplift0_;
  float dsea = sealevel - sea0_;
  accommodation = dsea - up;

  // Shoreline at the start and at the end
  vector<char> s0 = seaNodes(top0_, sea0_), s1 = seaNodes(top, sealevel);
  double len0 = shoreLength(top0_, sea0_, s0) * cellside_;
  double len1 = shoreLength(top, sealevel, s1) * cellside_;
  double land0 = landCells(s0) * area, land1 = landCells(s1) * area;
  double sum = 0;
  long n = 0;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      if (!s0[(size_t)iy * nx + ix])
        continue;
      bool shore = false;
      const int dx[4] = {1, -1, 0, 0}, dy[4] = {0, 0, 1, -1};
      for (int k = 0; k < 4 && !shore; k++) {
        int jx = ix + dx[k], jy = iy + dy[k];
        if (jx >= 0 && jy >= 0 && jx < nx && jy < ny &&
            !s0[(size_t)jy * nx + jx])
          shore = true;
      }
      if (shore) {
        sum += up(ix, iy);
        n++;
      }
    }
  double meanlen = 0.5 * (len0 + len1);
  bool have = n > 0 && meanlen > 0;
  double drsl = have ? dsea - sum / n : 0;
  double move = have ? (land1 - land0) / meanlen : 0;

  int t = None;
  string surface;
  if (have) {
    if (drsl < 0)
      t = FSST;
    else if (move < -in_.still_move)
      t = TST;
    else if (move > in_.still_move)
      t = last_ == FSST ? LST : HST;
    else
      t = prev_ != None ? prev_ : HST;
    if (t == FSST || t == TST)
      last_ = t;
    if (prev_ != None && t != prev_) {
      if (t == FSST)
        surface = "BSFR";
      else if (prev_ == FSST)
        surface = t == TST ? "SB, MRS" : "SB";
      else if (t == TST)
        surface = "MRS";
      else if (prev_ == TST)
        surface = "MFS";
    }
    prev_ = t;
  }

  // Deposit of the step, A/S and the tract where it is 1 cm or more
  a_to_s.zeros(nx, ny);
  tract.zeros(nx, ny);
  double vol = 0;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      const SedColumn& c = columns(ix, iy);
      double th = 0;
      for (size_t l = nlayers0_[(size_t)iy * nx + ix]; l < c.nLayers(); l++)
        th += c.thickAt((int)l);
      vol += th * area;
      if (th >= 0.01) {
        a_to_s(ix, iy) = (float)(accommodation(ix, iy) / th);
        tract(ix, iy) = (float)t;
      }
    }
  steps_[t]++;
  volume_[t] += vol;
  if (!surface.empty()) {
    char buf[96];
    snprintf(buf, sizeof buf, "%s%s at %g ka (base of step %d)",
      surfaces_.empty() ? "" : "; ", surface.c_str(), time0_, istep + 1);
    surfaces_ += buf;
  }

  if (csv_.is_open()) {
    char buf[256];
    string q = surface.find(',') != string::npos ? "\"" : "";
    if (have)
      snprintf(buf, sizeof buf, "%d,%g,%.3f,%.3f,%.4f,%.3f,%.1f,%s,%s\n",
        istep + 1, time, sealevel, drsl, land1 * 1e-6, len1 * 1e-3, move,
        tractName(t), (q + surface + q).c_str());
    else
      snprintf(buf, sizeof buf, "%d,%g,%.3f,,%.4f,%.3f,,-,\n", istep + 1,
        time, sealevel, land1 * 1e-6, len1 * 1e-3);
    csv_ << buf;
    csv_.flush();
  }
}

void Sequence::report(ostream& log) const {
  if (!in_.on)
    return;
  ios state(nullptr);
  state.copyfmt(log);
  log << "Systems tracts (from the shoreline trajectory and the relative "
    "sea-level change at the shoreline in each step):" << endl;
  log << "  tract    steps   deposit (km3)" << endl;
  for (int t = 1; t <= 4; t++)
    log << "  " << left << setw(6) << tractName(t) << right << setw(8) <<
      steps_[t] << fixed << setprecision(4) << setw(16) << volume_[t] * 1e-9
      << endl;
  if (steps_[0] > 0)
    log << "  no shoreline in " << steps_[0] << " step(s)" << endl;
  log.copyfmt(state);
  log << "  key surfaces: " << (surfaces_.empty() ? "none" : surfaces_) <<
    endl;
}

void Sequence::save(StateWriter& w) const {
  w.tag("sequence");
  w.put(prev_);
  w.put(last_);
  for (int s : steps_)
    w.put(s);
  for (double v : volume_)
    w.put(v);
  w.put(surfaces_);
}

void Sequence::load(StateReader& r) {
  r.tag("sequence");
  r.get(prev_);
  r.get(last_);
  for (int& s : steps_)
    r.get(s);
  for (double& v : volume_)
    r.get(v);
  r.get(surfaces_);
}

} // namespace stdsa
