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
double at(const Vec& vec, size_t i) {
  return i < vec.n_elem ? vec(i) : 0.0;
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


const char* profileName(FaultProfile p) {
  switch (p) {
    case FaultProfile::InclinedShear: return "inclined shear";
    case FaultProfile::Trishear: return "trishear";
    case FaultProfile::Elastic: return "elastic dislocation";
    case FaultProfile::FaultBend: return "fault-bend fold";
    case FaultProfile::DetachmentFold: return "detachment fold";
    default: return "decay";
  }
}

/// Inclined shear: hanging-wall subsidence at distance x (m) from the
/// trace, relative to that at the trace, for a listric fault of surface
/// dip tan(dip) = tand flattening at depth d, with shear lines at tans =
/// tan(shear angle from the vertical) leaning towards the fault
double inclinedShearShape(double x, double tand, double d, double tans) {
  if (x <= 0)
    return 1.0;
  double k = tand / d;
  // Where the shear line through x meets the fault: xi + depth(xi) tans = x
  double lo = 0, hi = x;
  for (int it = 0; it < 60; it++) {
    double mid = 0.5 * (lo + hi);
    double f = mid + d * (1.0 - dm::exp(-k * mid)) * tans - x;
    if (f > 0)
      hi = mid;
    else
      lo = mid;
  }
  // The wall moves along the fault at the foot of the line, and all lines
  // carry the same motion across themselves (simple shear along them): the
  // subsidence is slope / (1 + slope tans), relative to that at the trace
  const double r = dm::exp(-k * 0.5 * (lo + hi)); // Slope / that at the trace
  return r * (1.0 + tand * tans) / (1.0 + r * tand * tans);
}

/// Trishear: vertical surface velocity at signed distance x (m; > 0 on the
/// hanging-wall side) per unit of reverse slip, relative to that of the
/// rigid hanging wall (sin(dip)); upper tip at depth tip, apex half-angle
/// tangent m (linear velocity field, Zehnder and Allmendinger 2000)
double trishearShape(double x, double sind, double cosd, double tip,
  double m) {
  double tx = tip * cosd / sind; // Tip below x = tx
  double px = x - tx, pz = tip; // Point relative to the tip (z up)
  double lx = -px * cosd + pz * sind; // Up-dip
  double ly = px * sind + pz * cosd; // Towards the hanging wall
  double vx, vy;
  if (lx <= 0 || ly >= lx * m) {
    vx = ly > 0 ? 1.0 : 0.0;
    vy = 0;
  }
  else if (ly <= -lx * m) {
    vx = 0;
    vy = 0;
  }
  else {
    double r = ly / (lx * m);
    vx = 0.5 * (r + 1.0);
    vy = 0.25 * m * (r * r - 1.0);
  }
  return (vx * sind + vy * cosd) / sind;
}

// Okada (1985) surface displacement of a rectangular dislocation in an
// elastic half-space (Poisson's ratio nu)
struct OkadaTerms {
  double sd, cd, nu;
};

double okI5(const OkadaTerms& o, double xi, double eta, double q, double r,
  double db) {
  if (o.cd > 1e-12) {
    if (xi == 0)
      return 0.0;
    double x = std::sqrt(xi * xi + q * q);
    return (1 - 2 * o.nu) * 2.0 / o.cd * std::atan((eta * (x + q * o.cd) +
      x * (r + x) * o.sd) / (xi * (r + x) * o.cd));
  }
  return -(1 - 2 * o.nu) * xi * o.sd / (r + db);
}

double okI4(const OkadaTerms& o, double eta, double q, double r, double db) {
  (void)q;
  if (o.cd > 1e-12)
    return (1 - 2 * o.nu) / o.cd * (std::log(std::max(r + db, 1e-12)) -
      o.sd * std::log(std::max(r + eta, 1e-12)));
  return -(1 - 2 * o.nu) * q / (r + db);
}

double okI1(const OkadaTerms& o, double xi, double eta, double q, double r) {
  double db = eta * o.sd - q * o.cd;
  if (o.cd > 1e-12)
    return (1 - 2 * o.nu) * (-xi / (o.cd * (r + db))) - o.sd / o.cd *
      okI5(o, xi, eta, q, r, db);
  return -(1 - 2 * o.nu) / 2 * xi * q / ((r + db) * (r + db));
}

double okI3(const OkadaTerms& o, double eta, double q, double r) {
  double yb = eta * o.cd + q * o.sd;
  double db = eta * o.sd - q * o.cd;
  double le = std::log(std::max(r + eta, 1e-12));
  if (o.cd > 1e-12)
    return (1 - 2 * o.nu) * (yb / (o.cd * (r + db)) - le) + o.sd / o.cd *
      okI4(o, eta, q, r, db);
  return (1 - 2 * o.nu) / 2 * (eta / (r + db) + yb * q / ((r + db) *
    (r + db)) - le);
}

double okI2(const OkadaTerms& o, double eta, double q, double r) {
  return (1 - 2 * o.nu) * (-std::log(std::max(r + eta, 1e-12))) -
    okI3(o, eta, q, r);
}

/// Displacement (along strike, across it away from the dip direction, up)
/// at one corner term (xi, eta) for strike slip u1 and dip slip u2
void okadaCorner(const OkadaTerms& o, double xi, double eta, double q,
  double u1, double u2, double u[3]) {
  double r = std::sqrt(xi * xi + eta * eta + q * q);
  double re = std::max(r + eta, 1e-12), rx = std::max(r + xi, 1e-12);
  double db = eta * o.sd - q * o.cd;
  double at = q != 0 ? std::atan(xi * eta / (q * r)) : 0.0;
  double i1 = okI1(o, xi, eta, q, r);
  // Strike slip
  double xs = xi * q / (r * re) + at + i1 * o.sd;
  double ys = (eta * o.cd + q * o.sd) * q / (r * re) + q * o.cd / re +
    okI2(o, eta, q, r) * o.sd;
  double zs = db * q / (r * re) + q * o.sd / re +
    okI4(o, eta, q, r, db) * o.sd;
  // Dip slip
  double xd = q / r - okI3(o, eta, q, r) * o.sd * o.cd;
  double yd = (eta * o.cd + q * o.sd) * q / (r * rx) + o.cd * at -
    i1 * o.sd * o.cd;
  double zd = db * q / (r * rx) + o.sd * at -
    okI5(o, xi, eta, q, r, db) * o.sd * o.cd;
  double c = -1.0 / (2.0 * PI);
  u[0] = c * (u1 * xs + u2 * xd);
  u[1] = c * (u1 * ys + u2 * yd);
  u[2] = c * (u1 * zs + u2 * zd);
}

/// Surface displacement at (x, y) of a fault whose lower edge runs from
/// (0, 0) to (len, 0) at depth d, width w up-dip (towards + y)
void okadaSurface(const OkadaTerms& o, double x, double y, double d,
  double len, double w, double u1, double u2, double u[3]) {
  double p = y * o.cd + d * o.sd;
  double q = y * o.sd - d * o.cd;
  double a[3], b[3], c[3], e[3];
  okadaCorner(o, x, p, q, u1, u2, a);
  okadaCorner(o, x, p - w, q, u1, u2, b);
  okadaCorner(o, x - len, p, q, u1, u2, c);
  okadaCorner(o, x - len, p - w, q, u1, u2, e);
  for (int i = 0; i < 3; i++)
    u[i] = a[i] - b[i] - c[i] + e[i];
}

} // namespace

/// Elastic dislocation: response (and lateral motion) of a fault from the
/// Okada solution, the trace cut into patches with the slip tapered
void elasticResponse(Fault& fault, int nx, int ny, double cellside,
  const vector<V2>& pts, const vector<V2>& dir, const vector<double>& len,
  const vector<double>& cum, double total, V2 hmotion) {
  OkadaTerms o;
  double dip = fault.dip * PI / 180.0;
  o.sd = dm::sin(dip);
  o.cd = dm::cos(dip);
  o.nu = 0.25;
  double cotd = o.cd / o.sd;
  double top = std::max((double)fault.tip, 0.1 * cellside);
  double bottom = std::max((double)fault.bottom, top + cellside);
  double width = (bottom - top) / o.sd;
  fault.response.zeros(nx, ny);
  if (fault.lateral) {
    fault.ux.zeros(nx, ny);
    fault.uy.zeros(nx, ny);
  }
  double plen = total / 40.0; // Patch length with a taper
  for (size_t k = 0; k < dir.size(); k++) {
    int nsub = fault.taper == FaultTaper::None ? 1 :
      std::max(1, (int)std::ceil(len[k] / plen - 1e-9));
    double sl = len[k] / nsub;
    V2 nk = hwNormal(dir[k], fault.hwside); // Dip direction
    V2 sv = { -nk.y, nk.x }; // Strike: dips to its right
    V2 away = { -nk.x, -nk.y };
    double u1 = dot(hmotion, sv); // Left-lateral > 0
    double u2 = -dot(hmotion, nk) / o.cd; // Reverse > 0
    for (int m = 0; m < nsub; m++) {
      double s0 = m * sl;
      double smid = cum[k] + s0 + sl / 2.0;
      double taper = 1;
      if (fault.taper != FaultTaper::None) {
        double u = 2.0 * smid / total - 1.0;
        double e = std::max(0.0, 1.0 - u * u);
        taper = fault.taper == FaultTaper::Bell ? e * e : std::sqrt(e);
      }
      if (taper <= 0)
        continue;
      // Patch start along the strike vector, lower edge below it
      V2 a = pts[k] + (fault.hwside > 0 ? s0 : s0 + sl) * dir[k];
      V2 b0 = a + (bottom * cotd) * nk;
      for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
          V2 p = { i * (double)cellside, j * (double)cellside };
          V2 r = p - b0;
          double u[3];
          okadaSurface(o, dot(r, sv), dot(r, away), bottom, sl, width,
            u1 * taper, u2 * taper, u);
          fault.response(i, j) += (double)u[2];
          if (fault.lateral) {
            fault.ux(i, j) += (double)(u[0] * sv.x + u[1] * away.x);
            fault.uy(i, j) += (double)(u[0] * sv.y + u[1] * away.y);
          }
        }
    }
  }
}

/// Compute the vertical displacement per m of slip of one fault
bool faultResponse(Fault& fault, int nx, int ny, double cellside) {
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
  fault.length = (double)total;

  // Horizontal motion of the hanging-wall side per m of slip, from the rake,
  // relative to the reference strike: strike (azimuth, degrees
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
  V2 hmotion = dipmotion + ssmotion; // Hanging wall relative to footwall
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
  double sind = dm::sin(dip), cosd = dm::cos(dip);
  double shear = fault.shearangle * PI / 180.0;
  double tanshear = dm::cos(shear) / dm::sin(shear); // From the vertical
  double halfapex = fault.triangle * PI / 360.0;
  double tanapex = dm::sin(halfapex) / dm::cos(halfapex);
  // Fault bend: surface ends of the axial surfaces of the upper and lower
  // bends (distance from the trace on the hanging-wall side)
  double kink = cosd / sind + sind / (1.0 + cosd); // cot(dip) + tan(dip/2)
  double band0 = fault.flat * kink, band1 = fault.detach * kink;
  bool sheet = fault.profile == FaultProfile::FaultBend && fault.flat > 0;

  fault.response.set_size(nx, ny);
  if (fault.lateral) {
    fault.ux.set_size(nx, ny);
    fault.uy.set_size(nx, ny);
    fault.side.set_size(nx, ny);
  }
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
      double xs = hangingwall ? dist : -dist;
      bool band = xs >= band0 && xs < band1;
      if (fault.profile == FaultProfile::FaultBend) {
        double dz = band ? -throwunit : 0.0;
        dz -= sagunit * expdecay;
        fault.response(i, j) = (double)(dz * taper);
      }
      else if (fault.profile == FaultProfile::DetachmentFold) {
        double w = fault.foldwidth;
        double shape = dist < w ? 0.5 * (1.0 + dm::cos(PI * dist / w)) : 0.0;
        double dz = -throwunit / sind * fault.detach / w * shape;
        dz -= sagunit * expdecay;
        fault.response(i, j) = (double)(dz * taper);
      }
      else if (fault.profile == FaultProfile::InclinedShear ||
          fault.profile == FaultProfile::Trishear) {
        double dz;
        if (fault.profile == FaultProfile::InclinedShear)
          dz = hangingwall ? -throwunit * hwshare * inclinedShearShape(dist,
            tandip, fault.detach, tanshear) : throwunit * fwshare * expdecay;
        else {
          double g = trishearShape(hangingwall ? dist : -dist, sind, cosd,
            fault.tip, tanapex);
          dz = -throwunit * hwshare * g * (hangingwall ? expdecay : 1.0);
          if (!hangingwall)
            dz += throwunit * fwshare * expdecay;
        }
        dz -= sagunit * expdecay;
        fault.response(i, j) = (double)(dz * taper);
      }
      else {
        double dz = hangingwall ? -throwunit * hwshare : throwunit * fwshare;
        dz -= sagunit;
        fault.response(i, j) = (double)(dz * expdecay * taper);
      }

      // Lateral motion: half of it on each side, the other way
      if (fault.lateral) {
        bool beyond = (kbest == 0 && traw < 0) ||
          (kbest == nseg - 1 && traw > 1);
        fault.side(i, j) = beyond ? 0 : (hangingwall || sheet ? 1 : -1);
        double f = (hangingwall ? 0.5 : -0.5) * taper;
        if (fault.profile == FaultProfile::FaultBend) // Sheet over footwall
          f = hangingwall || sheet ? (band ? 1.0 : 1.0 / cosd) * taper : 0.0;
        else if (fault.profile == FaultProfile::DetachmentFold)
          f /= cosd; // Shortening: 1 per m of slip
        if (fault.latdecay > 0)
          f *= dm::exp(-dist / fault.latdecay);
        fault.ux(i, j) = (double)(f * hmotion.x);
        fault.uy(i, j) = (double)(f * hmotion.y);
      }
    }
  }
  if (fault.profile == FaultProfile::Elastic)
    elasticResponse(fault, nx, ny, cellside, pts, dir, len, cum, total,
      hmotion);
  return true;
}

/// Build all faults from the variables read
bool FaultSet::build(const FaultInput& in, const ThrustSequenceInput& seq,
  double cellside, int nx, int ny, std::ostream& ostr) {
  faults_.clear();
  slip_.clear();
  linked_.clear();
  absorbed_.clear();
  seq_.clear();
  seq_rule_ = 0;
  nx_ = nx;
  ny_ = ny;
  cellside_ = cellside;
  size_t nf = in.factor.n_elem;
  if (nf == 0)
    return true;

  if (in.trace.size() < nf) {
    ostr << "ERROR: [[fault]]: " << in.trace.size() <<
      " traces for " << nf << " faults" << endl;
    return false;
  }

  for (size_t i = 0; i < nf; i++) {
    Fault f;
    string id = "[[fault]] " + to_string(i + 1) + ": ";
    f.factor = in.factor(i);
    f.trace = in.trace[i];
    if (f.trace.size() < 2) {
      ostr << "ERROR: " << id << "trace needs at least 2 points (x y)"
        << endl;
      return false;
    }

    int type = (int)at(in.type, i);
    if (type == 0)
      type = 1;
    if (type < 1 || type > 5) {
      ostr << "ERROR: " << id << "unknown type" << endl;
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

    double dip = at(in.dip, i);
    if (dip == 0)
      dip = strikeslip ? 70.0 : (f.type == FaultType::Reverse ? 45.0 : 60.0);
    if (dip <= 0 || dip >= 90) {
      ostr << "ERROR: " << id << "dip must be between 0 and 90 degrees"
        << endl;
      return false;
    }
    f.dip = dip;

    f.hwside = at(in.hw_side, i) < 0 ? -1 : 1;
    f.strike = at(in.strike, i);

    double hwdecay = at(in.hw_decay, i);
    f.hwdecay = hwdecay > 0 ? hwdecay : 4000.0;
    double fwdecay = at(in.fw_decay, i);
    f.fwdecay = fwdecay > 0 ? fwdecay :
      (strikeslip ? f.hwdecay : f.hwdecay / 2.0);

    double ratio = at(in.fw_ratio, i);
    if (ratio == 0)
      ratio = 0.25;
    f.fwratio = ratio < 0 ? 0.0 : ratio; // Negative: no footwall motion

    int taper = (int)at(in.taper, i);
    if (taper == 0)
      taper = 1;
    if (taper < 1 || taper > 3) {
      ostr << "ERROR: " << id << "unknown taper" << endl;
      return false;
    }
    f.taper = (FaultTaper)taper;

    if (i < in.time_curve.size())
      f.time_curve = in.time_curve[i];

    f.lateral = at(in.lateral, i) != 0;
    f.latdecay = at(in.lateral_decay, i);
    if (f.latdecay < 0) {
      ostr << "ERROR: " << id << "lateral_decay must be 0 (rigid "
        "blocks) or more (m)" << endl;
      return false;
    }

    int profile = (int)at(in.profile, i);
    if (profile == 0)
      profile = 1;
    if (profile < 1 || profile > 6) {
      ostr << "ERROR: " << id << "unknown profile" << endl;
      return false;
    }
    f.profile = (FaultProfile)profile;
    double detach = at(in.detach_depth, i);
    f.detach = detach == 0 ? 6000.0 : detach;
    double shear = at(in.shear_angle, i);
    f.shearangle = shear == 0 ? 60.0 : shear;
    f.tip0 = at(in.tip_depth, i);
    f.tip = f.tip0;
    double apex = at(in.trishear_angle, i);
    f.triangle = apex == 0 ? 60.0 : apex;
    f.propagation = at(in.propagation, i);
    double bottom = at(in.bottom_depth, i);
    f.bottom = bottom == 0 ? 10000.0 : bottom;
    f.flat = at(in.flat_depth, i);
    double width = at(in.fold_width, i);
    f.foldwidth = width == 0 ? 2.0 * f.detach : width;
    if (!(f.flat >= 0) || !(f.foldwidth > 0) ||
        (f.profile == FaultProfile::FaultBend && !(f.flat < f.detach))) {
      ostr << "ERROR: " << id << "flat_depth must be 0 or more and "
        "above detachment_depth, fold_width above 0" << endl;
      return false;
    }
    if (!(f.detach > 0) || !(f.shearangle > 0) || !(f.shearangle <= 90) ||
        !(f.tip0 >= 0) || !(f.triangle > 0) || !(f.triangle < 180) ||
        !(f.propagation >= 0) || !(f.bottom > f.tip0)) {
      ostr << "ERROR: " << id << "detachment_depth must be above 0, "
        "shear_angle above 0 and up to 90 degrees, tip_depth 0 "
        "or more, trishear_angle between 0 and 180 degrees, "
        "propagation 0 or more and bottom_depth below the tip"
        << endl;
      return false;
    }

    if (!faultResponse(f, nx, ny, cellside)) {
      ostr << "ERROR: " << id << "invalid trace (repeated point?)"
        << endl;
      return false;
    }
    int link = (int)at(in.link, i);
    if (link != 0) {
      if (link < 1 || link > (int)nf || link == (int)i + 1) {
        ostr << "ERROR: " << id << "link_to must be the number of another "
          "fault (1 to " << nf << ")" << endl;
        return false;
      }
      f.link = link - 1;
      f.link_threshold = at(in.link_threshold, i);
      if (f.link_threshold < 0) {
        ostr << "ERROR: " << id << "link_threshold must be 0 or more "
          "(m of slip)" << endl;
        return false;
      }
    }
    faults_.push_back(f);
  }

  // Check that linked traces can be joined, with the hanging wall on the
  // same side
  for (size_t i = 0; i < nf; i++) {
    const Fault& f = faults_[i];
    if (f.link < 0)
      continue;
    const Fault& g = faults_[f.link];
    string id = "[[fault]] " + to_string(i + 1) + ": ";
    Curve joined;
    bool reversed = false;
    if (!joinTraces(f.trace, g.trace, joined, reversed)) {
      ostr << "ERROR: " << id << "trace cannot be joined to that of fault " <<
        f.link + 1 << " (one lies inside the other along strike)" << endl;
      return false;
    }
    if ((reversed ? -g.hwside : g.hwside) != f.hwside) {
      ostr << "ERROR: " << id << "hanging wall of fault " << f.link + 1 <<
        " is on the other side: they cannot be linked" << endl;
      return false;
    }
  }
  slip_.assign(nf, 0.0);
  linked_.assign(nf, false);
  absorbed_.assign(nf, false);
  last_slip_.assign(nf, 0.0);
  depth_resp_.assign(nf, std::vector<Grid>());
  last_levels_.assign(nf, LastLevels());

  // Thrust sequence
  in_seq_.assign(nf, false);
  seq_back_.assign(nf, false);
  if (seq.rule != 0) {
    const char* id = "ERROR: [thrust_sequence]: ";
    size_t m = seq.faults.n_elem;
    if (m < 2) {
      ostr << id << "faults needs two faults or more" << endl;
      return false;
    }
    for (size_t k = 0; k < m; k++) {
      double x = seq.faults(k);
      if (x != std::floor(x) || x < 1 || x > nf) {
        ostr << id << "fault " << x << " is not a fault (1 to " << nf << ")"
          << endl;
        return false;
      }
      int f = (int)x - 1;
      if (faults_[f].link >= 0) {
        ostr << id << "fault " << f + 1 << " has link_to; a fault of the "
          "sequence cannot link" << endl;
        return false;
      }
      if (seq.rule == 2 && in_seq_[f]) {
        ostr << id << "with rule = \"taper\" each fault comes once" << endl;
        return false;
      }
      in_seq_[f] = true;
      seq_.push_back(f);
    }
    if (seq.rule == 1) {
      size_t ns = seq.slip.n_elem;
      if (ns != 1 && ns != m) {
        ostr << id << "slip needs one value or one per fault listed" << endl;
        return false;
      }
      for (size_t k = 0; k < m; k++) {
        double v = seq.slip(ns == 1 ? 0 : k);
        if (!(v > 0)) {
          ostr << id << "slip must be above 0" << endl;
          return false;
        }
        seq_slip_.push_back(v);
      }
    }
    else if (!(seq.critical_taper > 0 && seq.critical_taper < 90)) {
      ostr << id << "rule = \"taper\" needs critical_taper (degrees, above "
        "0 and below 90)" << endl;
      return false;
    }
    seq_rule_ = (int)seq.rule;
    seq_taper_ = seq.critical_taper;
    seq_pos_ = 0;
    seq_acc_ = 0;
    seq_active_ = seq_[0];
  }
  rx_.reset();
  ry_.reset();
  if (lateral()) {
    rx_.zeros(nx, ny);
    ry_.zeros(nx, ny);
  }
  return true;
}

/// Join two fault traces into one
bool joinTraces(const Curve& a, const Curve& b, Curve& joined,
  bool& reversed) {
  joined.clear();
  reversed = false;
  if (a.size() < 2 || b.size() < 2)
    return false;
  V2 r = unit({ (double)a.back().x - a.front().x,
    (double)a.back().y - a.front().y });
  auto u = [&](const Point& p) { return (double)p.x * r.x + (double)p.y * r.y; };
  Curve bb = b;
  if (u(bb.back()) < u(bb.front())) {
    std::reverse(bb.begin(), bb.end());
    reversed = true;
  }
  // Order along strike
  bool aFirst = u(a.front()) + u(a.back()) <= u(bb.front()) + u(bb.back());
  const Curve& p = aFirst ? a : bb; // First
  const Curve& q = aFirst ? bb : a; // Second
  double ua = u(q.front()); // Cut of the first trace
  double ub = u(p.back()); // Cut of the second trace
  auto push = [&](Point pt) {
    if (joined.empty() || std::hypot((double)pt.x - joined.back().x,
        (double)pt.y - joined.back().y) > 1e-3)
      joined.push_back(pt);
  };
  if (ua >= ub) { // No overlap: join the tips
    for (const Point& pt : p) push(pt);
    for (const Point& pt : q) push(pt);
    return joined.size() >= 2;
  }
  if (ua <= u(p.front()) || ub >= u(q.back()))
    return false; // One trace inside the other
  // First trace up to where it passes ua
  size_t k = 1;
  while (k < p.size() && u(p[k]) < ua)
    k++;
  if (k == p.size())
    return false;
  for (size_t m = 0; m < k; m++)
    push(p[m]);
  double t = (ua - u(p[k - 1])) / (u(p[k]) - u(p[k - 1]));
  push({ (double)(p[k - 1].x + t * (p[k].x - p[k - 1].x)),
    (double)(p[k - 1].y + t * (p[k].y - p[k - 1].y)) });
  // Second trace from where it passes ub (last crossing)
  size_t m = q.size() - 1;
  while (m > 0 && u(q[m - 1]) > ub)
    m--;
  if (m == 0)
    return false;
  t = (ub - u(q[m - 1])) / (u(q[m]) - u(q[m - 1]));
  push({ (double)(q[m - 1].x + t * (q[m].x - q[m - 1].x)),
    (double)(q[m - 1].y + t * (q[m].y - q[m - 1].y)) });
  for (size_t n = m; n < q.size(); n++)
    push(q[n]);
  return joined.size() >= 2;
}

/// Hard-link fault i to its link_to fault
bool FaultSet::linkFault(size_t i) {
  Fault f = faults_[i];
  const Fault& g = faults_[f.link];
  bool reversed = false;
  if (!joinTraces(faults_[i].trace, g.trace, f.trace, reversed))
    return false;
  if (!faultResponse(f, nx_, ny_, cellside_))
    return false;
  faults_[i] = f;
  if (i < depth_resp_.size())
    depth_resp_[i].clear();
  if (i < last_levels_.size())
    last_levels_[i] = LastLevels();
  faults_[f.link].factor = 0; // Its slip goes on along the joined fault
  linked_[i] = true;
  absorbed_[f.link] = true;
  return true;
}

/// Whether any fault has a non-zero slip rate
bool FaultSet::active() const {
  for (const Fault& f : faults_)
    if (f.factor != 0)
      return true;
  return false;
}

/// Fault of the thrust sequence that slips from time on
void FaultSet::updateSequence(double time, const Grid& surface,
  std::ostream& log) {
  int m = (int)seq_.size();
  if (seq_rule_ == 1) {
    while (seq_pos_ < m - 1 && seq_acc_ >= seq_slip_[seq_pos_] * (1.0 - 1e-9)) {
      seq_pos_++;
      seq_acc_ = 0;
      log << endl << "  Thrust sequence: fault " << seq_[seq_pos_] + 1 <<
        " takes the slip at " << time << " ka" << endl;
    }
    seq_active_ = seq_[seq_pos_];
    return;
  }

  // Crest of each thrust: height (mean surface) and centre
  vector<double> h(m, 0.0), cx(m, 0.0), cy(m, 0.0);
  for (int k = 0; k < m; k++) {
    const Grid& r = faults_[seq_[k]].response;
    double top = arma::abs(r).max();
    double sum = 0, sx = 0, sy = 0;
    int n = 0;
    for (int j = 0; j < ny_; j++)
      for (int i = 0; i < nx_; i++)
        if (top > 0 && std::fabs((double)r(i, j)) >= 0.5 * top) {
          sum += surface(i, j);
          sx += i * (double)cellside_;
          sy += j * (double)cellside_;
          n++;
        }
    if (n > 0) {
      h[k] = sum / n;
      cx[k] = sx / n;
      cy[k] = sy / n;
    }
  }
  auto slope = [&](int a, int b) { // Degrees, from crest a down to b
    double d = std::hypot(cx[b] - cx[a], cy[b] - cy[a]);
    return d > 0 ? dm::atan2(h[a] - h[b], d) * 180.0 / PI : 0.0;
  };
  int front = seq_pos_;
  int hi = 0;
  for (int k = 1; k <= front; k++)
    if (h[k] > h[hi])
      hi = k;
  if (front < m - 1 && slope(hi, front + 1) >= seq_taper_) {
    seq_pos_ = ++front;
    seq_active_ = seq_[front];
    log << endl << "  Thrust sequence: fault " << seq_active_ + 1 <<
      " starts at " << time << " ka (wedge taper " << slope(hi, front) <<
      " degrees)" << endl;
    return;
  }
  if (front > 0 && (hi == front || slope(hi, front) < seq_taper_)) {
    int low = 0;
    for (int k = 1; k < front; k++)
      if (h[k] < h[low])
        low = k;
    seq_active_ = seq_[low];
    if (!seq_back_[seq_active_]) {
      seq_back_[seq_active_] = true;
      log << endl << "  Thrust sequence: fault " << seq_active_ + 1 <<
        " slips out of sequence from " << time << " ka (wedge below its "
        "critical taper)" << endl;
    }
    return;
  }
  seq_active_ = seq_[front];
}

/// Add the vertical displacement of all faults to tectonics
bool FaultSet::addDisplacement(Grid& tectonics, double timebeg,
  double timeend, Grid& throwinc, const Grid& surface, std::ostream& log) {
  // Hard linkage reached in an earlier interval
  for (size_t i = 0; i < faults_.size(); i++) {
    const Fault& f = faults_[i];
    if (f.link < 0 || linked_[i] || absorbed_[i] || absorbed_[f.link] ||
      slip_[i] < f.link_threshold)
      continue;
    int j = f.link;
    if (!linkFault(i))
      return false;
    log << endl << "  Fault " << i + 1 << " linked to fault " << j + 1 <<
      " at " << timebeg << " ka (accumulated slip = " << slip_[i] <<
      " m), joined length = " << faults_[i].length << " m" << endl;
  }

  if (seq_rule_ != 0)
    updateSequence(timebeg, surface, log);
  std::fill(last_slip_.begin(), last_slip_.end(), 0.0);

  throwinc.set_size(tectonics.n_rows, tectonics.n_cols);
  throwinc.fill(0.0);
  double duration = timeend - timebeg;
  // Slip of the thrust sequence: a thrust that reaches its slip within the
  // interval hands the rest of the interval to the next one
  vector<double> seq_now(faults_.size(), 0.0);
  if (seq_rule_ == 1) {
    double left = duration;
    while (true) {
      const Fault& f = faults_[seq_active_];
      const double rate = f.factor *
        f.time_curve.stepMean(timebeg, timeend, 1.0);
      const double room = seq_slip_[seq_pos_] - seq_acc_;
      const bool last = seq_pos_ >= (int)seq_.size() - 1;
      if (last || std::fabs(rate) * left <= room * (1.0 + 1e-9)) {
        seq_now[seq_active_] += rate * left;
        seq_acc_ += std::fabs(rate) * left;
        break;
      }
      const double part = std::max(0.0, room) / std::fabs(rate);
      seq_now[seq_active_] += rate * part;
      left -= part;
      seq_pos_++;
      seq_acc_ = 0;
      seq_active_ = seq_[seq_pos_];
      log << endl << "  Thrust sequence: fault " << seq_active_ + 1 <<
        " takes the slip at " << timeend - left << " ka" << endl;
    }
  }
  for (size_t ifault = 0; ifault < faults_.size(); ifault++) {
    Fault& f = faults_[ifault];
    if (f.response.n_rows != tectonics.n_rows ||
      f.response.n_cols != tectonics.n_cols)
      return false;
    double slip = f.factor * duration *
      f.time_curve.stepMean(timebeg, timeend, 1.0);
    if (seq_rule_ == 1 && in_seq_[ifault])
      slip = seq_now[ifault];
    else if (seq_rule_ != 0 && in_seq_[ifault] && (int)ifault != seq_active_)
      slip = 0;
    last_slip_[ifault] = slip;
    if (slip == 0)
      continue;
    // Blind fault: the tip rises by propagation x slip along the dip
    // (slip accumulated to the middle of this interval)
    if (f.propagation > 0 && f.tip0 > 0 &&
        (f.profile == FaultProfile::Trishear ||
         f.profile == FaultProfile::Elastic)) {
      double s = slip_[ifault] + 0.5 * std::fabs((double)slip);
      double tip = (double)std::max(0.0, f.tip0 - f.propagation * s *
        dm::sin(f.dip * PI / 180.0));
      if (tip != f.tip) {
        f.tip = tip;
        if (!faultResponse(f, nx_, ny_, cellside_))
          return false;
        if (ifault < depth_resp_.size())
          depth_resp_[ifault].clear();
      }
    }
    slip_[ifault] += std::fabs((double)slip);
    for (size_t j = 0; j < throwinc.n_cols; j++)
      for (size_t i = 0; i < throwinc.n_rows; i++)
        throwinc(i, j) += slip * f.response(i, j);
    if (f.lateral) {
      rx_ += slip * f.ux;
      ry_ += slip * f.uy;
      if (ifault < carried_x_.size() && !carried_x_[ifault].empty()) {
        rx_ += slip * carried_x_[ifault];
        ry_ += slip * carried_y_[ifault];
      }
    }
  }
  tectonics += throwinc;
  return true;
}

double FaultSet::reach(double begin, double end) const {
  // Thrusts of a sequence slip one at a time: the longest way counts
  Grid x(nx_, ny_, arma::fill::zeros), y = x, one = x;
  for (size_t i = 0; i < faults_.size(); i++) {
    const Fault& f = faults_[i];
    if (!f.lateral)
      continue;
    const double slip = std::fabs(f.factor * (end - begin) *
      f.time_curve.stepMean(begin, end, 1.0));
    Grid dx = arma::abs(f.ux), dy = arma::abs(f.uy);
    if (i < carried_x_.size() && !carried_x_[i].empty()) {
      dx += arma::abs(carried_x_[i]);
      dy += arma::abs(carried_y_[i]);
    }
    if (seq_rule_ != 0 && in_seq_[i])
      one = arma::max(one, Grid(slip * arma::max(dx, dy)));
    else {
      x += slip * dx;
      y += slip * dy;
    }
  }
  if (x.empty())
    return 0;
  return Grid(arma::max(x, y) + one).max();
}

bool FaultSet::depthDependent(size_t i) const {
  FaultProfile p = faults_[i].profile;
  return p == FaultProfile::InclinedShear || p == FaultProfile::Trishear ||
    p == FaultProfile::FaultBend || p == FaultProfile::DetachmentFold;
}

/// Displacement per m of slip of fault i at depth level * depth_step_
bool FaultSet::buildDepth(size_t i, int level) {
  Fault g = faults_[i];
  double d = level * depth_step_;
  g.lateral = false;
  Grid& out = depth_resp_[i][level];
  if (g.profile != FaultProfile::Trishear) {
    if (d >= g.detach) { // Below the detachment: does not move
      out.zeros(nx_, ny_);
      return true;
    }
    g.detach = (double)(g.detach - d);
  }
  g.flat = (double)std::max(0.0, (double)g.flat - d);
  g.tip = (double)std::max(0.0, (double)g.tip - d);
  if (g.profile != FaultProfile::DetachmentFold && d > 0) {
    // The trace down the dip, towards the hanging wall
    double dip = g.dip * PI / 180.0;
    double shift = d * dm::cos(dip) / dm::sin(dip);
    size_t np = g.trace.size();
    Curve moved = g.trace;
    for (size_t k = 0; k < np; k++) {
      V2 r = {0, 0};
      if (k > 0)
        r = r + unit(V2{(double)g.trace[k].x - g.trace[k - 1].x,
          (double)g.trace[k].y - g.trace[k - 1].y});
      if (k + 1 < np)
        r = r + unit(V2{(double)g.trace[k + 1].x - g.trace[k].x,
          (double)g.trace[k + 1].y - g.trace[k].y});
      V2 n = hwNormal(unit(r), g.hwside);
      moved[k].x = (double)(g.trace[k].x + shift * n.x);
      moved[k].y = (double)(g.trace[k].y + shift * n.y);
    }
    g.trace = moved;
  }
  if (!faultResponse(g, nx_, ny_, cellside_))
    return false;
  out = g.response;
  return true;
}

bool FaultSet::responseAt(size_t i, int ix, int iy, double depth,
  double& r) {
  const int kMaxLevels = 400;
  std::vector<Grid>& lv = depth_resp_[i];
  if (lv.empty()) {
    lv.resize(1);
    lv[0] = faults_[i].response;
  }
  const Fault& fault = faults_[i];
  if (fault.profile != FaultProfile::Trishear &&
      depth >= fault.detach + depth_step_) { // Below the detachment
    r = 0;
    return true;
  }
  double x = std::max(0.0, depth) / depth_step_;
  if (x > kMaxLevels - 1) // fold_depth_step too small for these deposits
    return false;
  int k = std::min((int)x, kMaxLevels - 2);
  double f = std::min(x - k, 1.0);
  if ((int)lv.size() < k + 2) {
    size_t old = lv.size();
    lv.resize(k + 2);
    for (size_t l = old; l < lv.size(); l++)
      if (!buildDepth(i, (int)l))
        return false;
  }
  if (last_levels_.size() < depth_resp_.size())
    last_levels_.resize(depth_resp_.size());
  LastLevels& last = last_levels_[i];
  if (last.k != k || last.ix != ix || last.iy != iy) {
    last = {ix, iy, k, lv[k](ix, iy), lv[k + 1](ix, iy)};
  }
  r = (1.0 - f) * last.upper + f * last.lower;
  return true;
}

/// Whether any fault moves the columns horizontally
bool FaultSet::lateral() const {
  for (const Fault& f : faults_)
    if (f.lateral)
      return true;
  return false;
}

/// Source node of every node for the lateral motion accumulated so far
bool FaultSet::carried(int q) const {
  for (size_t i = 0; i < carried_x_.size(); i++)
    if (!carried_x_[i].empty() && last_slip_[i] != 0 &&
        (carried_x_[i][q] != 0 || carried_y_[i][q] != 0))
      return true;
  return false;
}

bool FaultSet::lateralSources(std::vector<int>& src) {
  int nx = nx_, ny = ny_;
  int n = nx * ny;
  src.assign(n, -1);
  if (rx_.empty()) {
    for (int k = 0; k < n; k++)
      src[k] = k;
    return false;
  }
  double cs = cellside_;
  // Destination of the column of each node: whole cells of its motion
  // (none: off the grid, or buried under a hanging wall: down)
  vector<int> dst(n, -1), down(n, -1);
  vector<char> over(n, 0); // Hanging wall carried over the footwall
  for (int qy = 0; qy < ny; qy++) {
    for (int qx = 0; qx < nx; qx++) {
      int q = qy * nx + qx;
      if (stack_ && carried(q))
        over[q] = 1; // Part of a sheet on the footwall
      int dx = qx + (int)std::floor((double)rx_(qx, qy) / cs + 0.5);
      int dy = qy + (int)std::floor((double)ry_(qx, qy) / cs + 0.5);
      if (dx < 0 || dx >= nx || dy < 0 || dy >= ny)
        continue;
      // Never to the other side of a lateral fault: back towards the
      // node to the last one on its side. Stacking: a thrust carries its
      // hanging wall over the footwall, and the footwall moving under the
      // hanging wall is buried there
      bool under = false;
      for (size_t i = 0; i < faults_.size(); i++) {
        const Fault& f = faults_[i];
        if (!f.lateral || f.side.empty() || absorbed_[i])
          continue;
        int sq = f.side(qx, qy);
        int sd = f.side(dx, dy);
        if (sq == 0 || sd == 0 || sd == sq)
          continue;
        if (stack_ && dm::sin(f.rake * PI / 180.0) > 0) {
          // A thrust that does not slip now: carried across its trace by
          // another fault
          if (last_slip_[i] == 0)
            continue;
          if (sq == 1) {
            over[q] = 1;
            continue;
          }
          under = true;
          break;
        }
        int m = std::max(std::abs(qx - dx), std::abs(qy - dy));
        int ex = dx, ey = dy;
        for (int t = 1; t <= m; t++) {
          int cx = ex + (int)std::floor((double)(qx - ex) * t / m + 0.5);
          int cy = ey + (int)std::floor((double)(qy - ey) * t / m + 0.5);
          int sc = f.side(cx, cy);
          if (sc == 0 || sc == sq) {
            dx = cx;
            dy = cy;
            break;
          }
        }
      }
      if (under) {
        down[q] = dy * nx + dx;
        continue;
      }
      dst[q] = dy * nx + dx;
    }
  }
  // Each node takes the column arriving closest to it (the others are
  // overridden: converging motion); a node no column reaches keeps a copy
  // of its own (stretched: diverging motion, inflow over the grid edge)
  vector<double> best(n, 0.0);
  for (int q = 0; q < n; q++) {
    int p = dst[q];
    if (p < 0)
      continue;
    double ex = (q % nx - p % nx) * cs + rx_[q];
    double ey = (q / nx - p / nx) * cs + ry_[q];
    double e = ex * ex + ey * ey;
    if (stack_ && src[p] >= 0 && over[q] != over[src[p]]) {
      if (over[q]) { // The hanging wall covers the footwall
        src[p] = q;
        best[p] = e;
      }
      continue;
    }
    if (src[p] < 0 || e < best[p]) {
      src[p] = q;
      best[p] = e;
    }
  }
  // A node no column reaches (its own column left it) is filled by
  // stretching the column behind it, upstream of the motion, on the same
  // side of every lateral fault; that copy then moves with its original.
  // At the grid edge where the motion comes in, the node keeps its own
  const vector<int> arrived = src;
  auto behind = [&](int p) { // Node upstream of p; -1: none on its side
    int px = p % nx, py = p / nx;
    int ddx, ddy;
    if (dst[p] >= 0) {
      ddx = dst[p] % nx - px;
      ddy = dst[p] / nx - py;
    }
    else {
      ddx = (int)std::floor((double)rx_[p] / cs + 0.5);
      ddy = (int)std::floor((double)ry_[p] / cs + 0.5);
    }
    int ux = px - (ddx > 0) + (ddx < 0), uy = py - (ddy > 0) + (ddy < 0);
    if ((ddx == 0 && ddy == 0) || ux < 0 || ux >= nx || uy < 0 || uy >= ny)
      return -1;
    bool same = true;
    for (size_t i = 0; i < faults_.size() && same; i++) {
      const Fault& f = faults_[i];
      if (!f.lateral || f.side.empty() || absorbed_[i])
        continue;
      int a = f.side(px, py), b = f.side(ux, uy);
      same = a == 0 || b == 0 || a == b;
    }
    return same ? uy * nx + ux : -1;
  };
  for (int p = 0; p < n; p++) {
    if (arrived[p] >= 0)
      continue;
    // In a gap of several nodes, back to the last node before it
    int from = behind(p);
    for (int k = 0; k < nx + ny && from >= 0 && arrived[from] < 0; k++) {
      const int next = behind(from);
      if (next < 0)
        break;
      from = next;
    }
    if (from >= 0)
      src[p] = from;
  }
  // Overridden columns covered by a hanging wall: the column that took
  // their node comes from the hanging-wall side of a lateral fault, theirs
  // from its footwall
  buried_.assign(n, -1);
  if (stack_) {
    vector<bool> kept(n, false);
    for (int p = 0; p < n; p++)
      kept[src[p] < 0 ? p : src[p]] = true;
    for (int q = 0; q < n; q++) {
      if (kept[q])
        continue;
      if (down[q] >= 0) {
        buried_[q] = down[q];
        continue;
      }
      int p = dst[q] < 0 ? -1 : dst[q];
      if (p < 0 || src[p] < 0)
        continue;
      int w = src[p];
      for (size_t i = 0; i < faults_.size(); i++) {
        const Fault& f = faults_[i];
        if (!f.lateral || f.side.empty() || absorbed_[i])
          continue;
        if (last_slip_[i] != 0 && (f.side(w % nx, w / nx) == 1 ||
            over[w]) && f.side(q % nx, q / nx) == -1) {
          buried_[q] = p;
          break;
        }
      }
    }
  }
  // The rest of the motion moves with the column
  Grid rx = rx_, ry = ry_;
  bool moved = false;
  double half = cs / 2;
  for (int p = 0; p < n; p++) {
    int q = src[p] < 0 ? p : src[p];
    src[p] = q;
    int d = dst[q] < 0 ? q : dst[q];
    double ex = (q % nx - d % nx) * cs + rx[q];
    double ey = (q / nx - d / nx) * cs + ry[q];
    rx_[p] = (double)std::min(std::max(ex, -half), half);
    ry_[p] = (double)std::min(std::max(ey, -half), half);
    if (q != p)
      moved = true;
  }
  if (stack_ && moved) {
    // A column of the hanging wall of a thrust now on its footwall keeps
    // the motion of the sheet
    carried_x_.resize(faults_.size());
    carried_y_.resize(faults_.size());
    for (size_t i = 0; i < faults_.size(); i++) {
      const Fault& f = faults_[i];
      if (!f.lateral || f.side.empty() || absorbed_[i] ||
          !(dm::sin(f.rake * PI / 180.0) > 0))
        continue;
      Grid cx(nx, ny, arma::fill::zeros), cy(nx, ny, arma::fill::zeros);
      bool any = false;
      const Grid& ox = carried_x_[i];
      const Grid& oy = carried_y_[i];
      for (int p = 0; p < n; p++) {
        int q = src[p];
        if (f.side(p % nx, p / nx) != -1)
          continue;
        int sq = f.side(q % nx, q / nx);
        double vx = 0, vy = 0;
        if (sq == 1) {
          vx = f.ux[q];
          vy = f.uy[q];
        }
        else if (!ox.empty()) {
          vx = ox[q];
          vy = oy[q];
        }
        if (vx != 0 || vy != 0) {
          cx[p] = (double)vx;
          cy[p] = (double)vy;
          any = true;
        }
      }
      if (any) {
        carried_x_[i] = cx;
        carried_y_[i] = cy;
      }
      else {
        carried_x_[i].reset();
        carried_y_[i].reset();
      }
    }
  }
  return moved;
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
      ostr << "    Slip rate changes with a time curve" << endl;
    if (f.lateral)
      ostr << "    Columns move laterally, " << (f.latdecay > 0 ?
        "decay length = " + to_string((int)f.latdecay) + " m" :
        string("rigid blocks")) << endl;
    if (f.profile != FaultProfile::Decay) {
      ostr << "    Profile: " << profileName(f.profile);
      if (f.profile == FaultProfile::InclinedShear)
        ostr << ", detachment depth = " << f.detach << " m, shear angle = " <<
          f.shearangle << " degrees";
      if (f.profile == FaultProfile::Trishear)
        ostr << ", apex angle = " << f.triangle << " degrees";
      if (f.profile == FaultProfile::Trishear ||
          f.profile == FaultProfile::Elastic)
        ostr << ", tip depth = " << f.tip0 << " m, P/S = " << f.propagation;
      if (f.profile == FaultProfile::Elastic)
        ostr << ", lower edge depth = " << f.bottom << " m";
      if (f.profile == FaultProfile::FaultBend)
        ostr << ", lower flat at " << f.detach << " m, upper flat at " <<
          f.flat << " m";
      if (f.profile == FaultProfile::DetachmentFold)
        ostr << ", detachment at " << f.detach << " m, half-width = " <<
          f.foldwidth << " m";
      ostr << endl;
    }
    if (f.link >= 0)
      ostr << "    Hard-links to fault " << f.link + 1 << " after " <<
        f.link_threshold << " m of slip" << endl;
    if (!f.response.empty())
      ostr << "    Per m of slip: max subsidence = " << -f.response.min() <<
        " m, max uplift = " << f.response.max() << " m" << endl;
  }
  if (seq_rule_ != 0) {
    ostr << "  Thrust sequence (" << (seq_rule_ == 1 ? "slip" : "taper") <<
      "): faults";
    for (int f : seq_)
      ostr << " " << f + 1;
    if (seq_rule_ == 1) {
      ostr << ", slip (m)";
      for (double v : seq_slip_)
        ostr << " " << v;
    }
    else
      ostr << ", critical taper " << seq_taper_ << " degrees";
    ostr << endl;
  }
}

////////////////////////////////////////////////////////////////////////////////
// CHECKPOINT

void FaultSet::save(StateWriter& w) const {
  // What changes as the faults slip: linked traces and their response, the
  // tip of blind faults, the rates of absorbed faults
  w.put((uint64_t)faults_.size());
  for (const Fault& f : faults_) {
    w.put(f.trace);
    w.put(f.factor);
    w.put(f.length);
    w.put(f.response);
    w.put(f.ux);
    w.put(f.uy);
    w.put(f.side);
    w.put(f.tip);
  }
  w.put(slip_);
  w.put(linked_);
  w.put(absorbed_);
  w.put(rx_);
  w.put(ry_);
  w.put(last_slip_);
  w.put(buried_);
  w.put(carried_x_);
  w.put(carried_y_);
  w.put(seq_);
  w.put(seq_slip_);
  w.put(in_seq_);
  w.put(seq_pos_);
  w.put(seq_acc_);
  w.put(seq_active_);
  w.put(seq_back_);
}

void FaultSet::load(StateReader& r) {
  uint64_t n = 0;
  r.get(n);
  if (r.ok() && n != faults_.size()) {
    r.fail("the checkpoint has " + std::to_string(n) + " faults, the run " +
      std::to_string(faults_.size()));
    return;
  }
  for (Fault& f : faults_) {
    r.get(f.trace);
    r.get(f.factor);
    r.get(f.length);
    r.get(f.response);
    r.get(f.ux);
    r.get(f.uy);
    r.get(f.side);
    r.get(f.tip);
  }
  r.get(slip_);
  r.get(linked_);
  r.get(absorbed_);
  r.get(rx_);
  r.get(ry_);
  r.get(last_slip_);
  r.get(buried_);
  r.get(carried_x_);
  r.get(carried_y_);
  r.get(seq_);
  r.get(seq_slip_);
  r.get(in_seq_);
  r.get(seq_pos_);
  r.get(seq_acc_);
  r.get(seq_active_);
  r.get(seq_back_);
  // Displacement below the surface: made again as needed
  for (std::vector<Grid>& lv : depth_resp_)
    lv.clear();
}

} // namespace stdsa
