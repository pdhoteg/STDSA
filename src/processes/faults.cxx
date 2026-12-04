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
    Kinematic faults
\*---------------------------------------------------------------------------*/

#include "faults.h"
#include "../core/grid_ops.h"
#include "../core/detmath.h"

#include <algorithm>
#include <cmath>
#include <string>

using namespace std;

namespace stdsa {

namespace {

const double PI = 3.14159265358979323846;

struct V2 { // 2-D vector in double precision
  double x, y;
};

V2 operator+(V2 a, V2 b) { return { a.x + b.x, a.y + b.y }; }
V2 operator-(V2 a, V2 b) { return { a.x - b.x, a.y - b.y }; }
V2 operator*(double f, V2 a) { return { f * a.x, f * a.y }; }
double dot(V2 a, V2 b) { return a.x * b.x + a.y * b.y; }
double cross(V2 a, V2 b) { return a.x * b.y - a.y * b.x; } // > 0: b left of a
double norm(V2 a) { return std::sqrt(dot(a, a)); }
V2 unit(V2 a) { double n = norm(a); return n > 0 ? (1.0 / n) * a : a; }

/// Normal to direction r pointing to the hanging-wall side
/// (hwside 1: right of r, -1: left of r)
V2 hwNormal(V2 r, int hwside) { return { hwside * r.y, -hwside * r.x }; }

/// n rotated 90 degrees clockwise
V2 rotCW(V2 n) { return { n.y, -n.x }; }

/// Value of a Vec at i, or 0 if missing
float at(const Vec& vec, size_t i) {
  return i < vec.n_elem ? vec(i) : 0.0F;
}

const char* typeName(FaultType t) {
  switch (t) {
    case FaultType::Normal: return "normal";
    case FaultType::Reverse: return "reverse";
    case FaultType::Dextral: return "dextral strike-slip";
    case FaultType::Sinistral: return "sinistral strike-slip";
    default: return "oblique (rake)";
  }
}

const char* taperName(FaultTaper t) {
  switch (t) {
    case FaultTaper::Elliptical: return "elliptical";
    case FaultTaper::Bell: return "bell";
    default: return "none";
  }
}

} // namespace

/// Compute the vertical displacement per m of slip of one fault
bool faultResponse(Fault& fault, int nx, int ny, float cellside) {
  int npts = (int)fault.trace.size();
  if (npts < 2 || nx <= 0 || ny <= 0 || cellside <= 0)
    return false;

  // Segments
  int nseg = npts - 1;
  vector<V2> pts(npts);
  for (int i = 0; i < npts; i++)
    pts[i] = { (double)fault.trace[i].x, (double)fault.trace[i].y };
  vector<double> len(nseg), cum(nseg), mid(nseg), thr(nseg), sag(nseg);
  vector<V2> dir(nseg);
  double total = 0;
  for (int k = 0; k < nseg; k++) {
    V2 d = pts[k + 1] - pts[k];
    len[k] = norm(d);
    if (len[k] <= 0)
      return false; // Repeated point
    dir[k] = (1.0 / len[k]) * d;
    cum[k] = total;
    mid[k] = total + len[k] / 2.0;
    total += len[k];
  }
  fault.length = (float)total;

  // Horizontal motion of the hanging-wall side per m of slip, from the rake,
  // relative to the reference strike: FAULT_STRIKE (azimuth, degrees
  // clockwise from north) or else the overall trace direction (first to
  // last point)
  V2 rref = unit(pts[npts - 1] - pts[0]);
  if (fault.strike != 0) {
    double az = fault.strike * PI / 180.0;
    rref = { dm::sin(az), dm::cos(az) };
  }
  if (norm(rref) == 0)
    rref = dir[0];
  V2 nref = hwNormal(rref, fault.hwside);
  double rake = fault.rake * PI / 180.0;
  double dip = fault.dip * PI / 180.0;
  double opening = -dm::sin(rake) * dm::cos(dip); // > 0: extension
  double strikeslip = -dm::cos(rake); // > 0: dextral
  V2 dipmotion = opening * nref;
  V2 ssmotion = strikeslip * rotCW(nref);
  double tandip = dm::sin(dip) / dm::cos(dip);

  // Per m of slip at each segment:
  //   thr: throw of the dip-slip part (> 0: hanging wall down), shared
  //     between hanging wall and footwall
  //   sag: subsidence of both sides from the strike-slip part at bends
  //     (> 0: releasing bend, pull-apart; < 0: restraining bend, push-up),
  //     as for a graben opened by the normal component: (opening / 2) tan(dip)
  for (int k = 0; k < nseg; k++) {
    V2 nk = hwNormal(dir[k], fault.hwside);
    thr[k] = dot(dipmotion, nk) * tandip;
    sag[k] = dot(ssmotion, nk) * tandip / 2.0;
  }

  double ratio = fault.fwratio > 0 ? fault.fwratio : 0.0;
  double hwshare = 1.0 / (1.0 + ratio);
  double fwshare = ratio / (1.0 + ratio);

  fault.response.set_size(nx, ny);
  for (int j = 0; j < ny; j++) {
    for (int i = 0; i < nx; i++) {
      V2 p = { i * (double)cellside, j * (double)cellside };

      // Closest point of the trace
      int kbest = 0;
      double tbest = 0, traw = 0, d2best = -1;
      for (int k = 0; k < nseg; k++) {
        double t = dot(p - pts[k], dir[k]) / len[k];
        double tc = t < 0 ? 0 : (t > 1 ? 1 : t);
        V2 q = pts[k] + (tc * len[k]) * dir[k];
        double d2 = dot(p - q, p - q);
        if (d2best < 0 || d2 < d2best) {
          d2best = d2;
          kbest = k;
          tbest = tc;
          traw = t;
        }
      }
      V2 q = pts[kbest] + (tbest * len[kbest]) * dir[kbest];
      double s = cum[kbest] + tbest * len[kbest]; // Arc length
      double dist = std::sqrt(d2best);

      // Side: at an inner vertex use the mean direction of both segments
      V2 r = dir[kbest];
      if (tbest == 0 && kbest > 0)
        r = unit(dir[kbest - 1] + dir[kbest]);
      else if (tbest == 1 && kbest < nseg - 1)
        r = unit(dir[kbest] + dir[kbest + 1]);
      if (norm(r) == 0)
        r = dir[kbest];
      double side = cross(r, p - q); // > 0: left of trace
      bool hangingwall = fault.hwside == 1 ? side < 0 : side > 0;

      // Throw and sag per m of slip at s: linear between segment mid points
      double throwunit = thr[0];
      double sagunit = sag[0];
      if (nseg > 1) {
        if (s >= mid[nseg - 1]) {
          throwunit = thr[nseg - 1];
          sagunit = sag[nseg - 1];
        }
        else if (s > mid[0]) {
          int k = 0;
          while (k < nseg - 2 && s > mid[k + 1])
            k++;
          double f = (s - mid[k]) / (mid[k + 1] - mid[k]);
          throwunit = thr[k] + f * (thr[k + 1] - thr[k]);
          sagunit = sag[k] + f * (sag[k + 1] - sag[k]);
        }
      }

      // Along-strike taper (zero at and beyond the tips, except None)
      double decay = hangingwall ? fault.hwdecay : fault.fwdecay;
      double taper = 1;
      if (fault.taper == FaultTaper::None) {
        double beyond = 0;
        if (kbest == 0 && traw < 0)
          beyond = -traw * len[0];
        else if (kbest == nseg - 1 && traw > 1)
          beyond = (traw - 1) * len[nseg - 1];
        if (beyond > 0)
          taper = dm::exp(-beyond / decay);
      }
      else {
        double u = 2.0 * s / total - 1.0; // -1 to 1
        double e = 1.0 - u * u;
        if (e < 0)
          e = 0;
        taper = fault.taper == FaultTaper::Bell ? e * e : std::sqrt(e);
      }

      // Across the fault: share of the throw and the sag, decaying with
      // distance
      double expdecay = dm::exp(-dist / decay);
      double dz = hangingwall ? -throwunit * hwshare : throwunit * fwshare;
      dz -= sagunit;
      fault.response(i, j) = (float)(dz * expdecay * taper);
    }
  }
  return true;
}

/// Build all faults from the variables read
bool FaultSet::build(const FaultInput& in, float cellside, int nx, int ny,
  std::ostream& ostr) {
  faults_.clear();
  size_t nf = in.factor.n_elem;
  if (nf == 0)
    return true;

  if (in.trace.size() < nf) {
    ostr << "ERROR: FAULT_TRACE missing: " << in.trace.size() <<
      " traces for " << nf << " FAULT_FACTOR groups" << endl;
    return false;
  }

  for (size_t i = 0; i < nf; i++) {
    Fault f;
    string id = "Fault " + to_string(i + 1) + ": ";
    f.factor = in.factor(i);
    f.trace = in.trace[i];
    if (f.trace.size() < 2) {
      ostr << "ERROR: " << id << "FAULT_TRACE needs at least 2 points (x y)"
        << endl;
      return false;
    }

    int type = (int)at(in.type, i);
    if (type == 0)
      type = 1;
    if (type < 1 || type > 5) {
      ostr << "ERROR: " << id << "FAULT_TYPE must be 1 to 5" << endl;
      return false;
    }
    f.type = (FaultType)type;
    bool strikeslip = false;
    switch (f.type) {
      case FaultType::Normal:    f.rake = -90; break;
      case FaultType::Reverse:   f.rake = 90; break;
      case FaultType::Dextral:   f.rake = 180; strikeslip = true; break;
      case FaultType::Sinistral: f.rake = 0; strikeslip = true; break;
      default:                   f.rake = at(in.rake, i);
    }

    float dip = at(in.dip, i);
    if (dip == 0)
      dip = strikeslip ? 70.0F : (f.type == FaultType::Reverse ? 45.0F : 60.0F);
    if (dip <= 0 || dip >= 90) {
      ostr << "ERROR: " << id << "FAULT_DIP must be between 0 and 90 degrees"
        << endl;
      return false;
    }
    f.dip = dip;

    f.hwside = at(in.hw_side, i) < 0 ? -1 : 1;
    f.strike = at(in.strike, i);

    float hwdecay = at(in.hw_decay, i);
    f.hwdecay = hwdecay > 0 ? hwdecay : 4000.0F;
    float fwdecay = at(in.fw_decay, i);
    f.fwdecay = fwdecay > 0 ? fwdecay :
      (strikeslip ? f.hwdecay : f.hwdecay / 2.0F);

    float ratio = at(in.fw_ratio, i);
    if (ratio == 0)
      ratio = 0.25F;
    f.fwratio = ratio < 0 ? 0.0F : ratio; // Negative: no footwall motion

    int taper = (int)at(in.taper, i);
    if (taper == 0)
      taper = 1;
    if (taper < 1 || taper > 3) {
      ostr << "ERROR: " << id << "FAULT_TAPER must be 1 to 3" << endl;
      return false;
    }
    f.taper = (FaultTaper)taper;

    if (i < in.time_curve.size())
      f.time_curve = in.time_curve[i];

    if (!faultResponse(f, nx, ny, cellside)) {
      ostr << "ERROR: " << id << "invalid FAULT_TRACE (repeated point?)"
        << endl;
      return false;
    }
    faults_.push_back(f);
  }
  return true;
}

/// Whether any fault has a non-zero slip rate
bool FaultSet::active() const {
  for (const Fault& f : faults_)
    if (f.factor != 0)
      return true;
  return false;
}

/// Add the vertical displacement of all faults to tectonics
bool FaultSet::addDisplacement(Grid& tectonics, float timebeg,
  float timeend, Grid& throwinc) const {
  throwinc.set_size(tectonics.n_rows, tectonics.n_cols);
  throwinc.fill(0.0F);
  float time = (timebeg + timeend) / 2.0F;
  float timeinc = timeend - timebeg;
  for (const Fault& f : faults_) {
    if (f.response.n_rows != tectonics.n_rows ||
      f.response.n_cols != tectonics.n_cols)
      return false;
    float slip = f.factor * timeinc *
      interpolateValue(f.time_curve, time, 1.0F);
    if (slip == 0)
      continue;
    for (size_t j = 0; j < throwinc.n_cols; j++)
      for (size_t i = 0; i < throwinc.n_rows; i++)
        throwinc(i, j) += slip * f.response(i, j);
  }
  tectonics += throwinc;
  return true;
}

/// Print a summary of each fault
void FaultSet::print(std::ostream& ostr) const {
  for (size_t i = 0; i < faults_.size(); i++) {
    const Fault& f = faults_[i];
    ostr << "  Fault " << i + 1 << ": " << typeName(f.type) <<
      ", rake = " << f.rake << ", dip = " << f.dip << endl;
    ostr << "    Slip rate = " << f.factor << " m/ka, trace points = " <<
      f.trace.size() << ", length = " << f.length << " m" << endl;
    if (f.strike != 0)
      ostr << "    Reference strike = " << f.strike << " degrees" << endl;
    ostr << "    Hanging wall on the " << (f.hwside == 1 ? "right" : "left") <<
      " of the trace, decay HW/FW = " << f.hwdecay << "/" << f.fwdecay <<
      " m, footwall ratio = " << f.fwratio << ", taper = " <<
      taperName(f.taper) << endl;
    if (!f.time_curve.empty())
      ostr << "    Time fault curve entries = " << f.time_curve.size() << endl;
    if (!f.response.empty())
      ostr << "    Per m of slip: max subsidence = " << -f.response.min() <<
        " m, max uplift = " << f.response.max() << " m" << endl;
  }
}

} // namespace stdsa
