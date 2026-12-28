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
    Delaunay triangulation of scattered points and
    linear interpolation on it
\*---------------------------------------------------------------------------*/

#include "triangulation.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace stdsa {

namespace {

// Lattice size: data in [0, kM]; helper vertices at -kM and 5 kM, so all
// coordinate differences are below 2^29 and the in-circle determinant
// (products of 4 differences) fits in 128 bits
const int64_t kM = int64_t(1) << 26;

/// Signed 128-bit integer (two's complement), enough for the exact tests
struct Wide {
  uint64_t hi, lo;
};

Wide wneg(Wide a) {
  Wide r;
  r.lo = ~a.lo + 1;
  r.hi = ~a.hi + (r.lo == 0 ? 1 : 0);
  return r;
}

Wide wadd(Wide a, Wide b) {
  Wide r;
  r.lo = a.lo + b.lo;
  r.hi = a.hi + b.hi + (r.lo < a.lo ? 1 : 0);
  return r;
}

Wide wmul(int64_t a, int64_t b) {
  bool neg = (a < 0) != (b < 0);
  uint64_t ua = a < 0 ? 0 - (uint64_t)a : (uint64_t)a;
  uint64_t ub = b < 0 ? 0 - (uint64_t)b : (uint64_t)b;
  uint64_t a0 = ua & 0xffffffffULL, a1 = ua >> 32;
  uint64_t b0 = ub & 0xffffffffULL, b1 = ub >> 32;
  uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
  uint64_t mid = (p00 >> 32) + (p01 & 0xffffffffULL) + (p10 & 0xffffffffULL);
  Wide r;
  r.lo = (p00 & 0xffffffffULL) | (mid << 32);
  r.hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
  return neg ? wneg(r) : r;
}

int wsign(Wide a) {
  if ((int64_t)a.hi < 0)
    return -1;
  return (a.hi == 0 && a.lo == 0) ? 0 : 1;
}

/// Hilbert-curve index of (x, y) in [0, 2^16) (insertion order: points
/// close on the curve are close in space, so the searches stay short)
uint64_t hilbert(uint32_t x, uint32_t y) {
  const uint32_t n = 1u << 16;
  uint64_t d = 0;
  for (uint32_t s = n / 2; s > 0; s /= 2) {
    uint32_t rx = (x & s) > 0;
    uint32_t ry = (y & s) > 0;
    d += (uint64_t)s * s * ((3 * rx) ^ ry);
    if (ry == 0) {
      if (rx == 1) {
        x = n - 1 - x;
        y = n - 1 - y;
      }
      std::swap(x, y);
    }
  }
  return d;
}

} // namespace

int64_t Triangulation::snapX(double x) const {
  return (int64_t)std::llround((x - x0_) / step_);
}

int64_t Triangulation::snapY(double y) const {
  return (int64_t)std::llround((y - y0_) / step_);
}

/// Sign of the turn a -> b -> p: 1 left (counterclockwise), 0 on the line
int Triangulation::orient(int a, int b, int64_t px, int64_t py) const {
  int64_t ax = ix_[a], ay = iy_[a];
  return wsign(wadd(wmul(ix_[b] - ax, py - ay),
    wneg(wmul(iy_[b] - ay, px - ax))));
}

/// Whether p is strictly inside the circumcircle of t
bool Triangulation::inCircle(const Tri& t, int64_t px, int64_t py) const {
  int64_t adx = ix_[t.v[0]] - px, ady = iy_[t.v[0]] - py;
  int64_t bdx = ix_[t.v[1]] - px, bdy = iy_[t.v[1]] - py;
  int64_t cdx = ix_[t.v[2]] - px, cdy = iy_[t.v[2]] - py;
  int64_t alift = adx * adx + ady * ady;
  int64_t blift = bdx * bdx + bdy * bdy;
  int64_t clift = cdx * cdx + cdy * cdy;
  Wide det = wadd(wadd(wmul(alift, bdx * cdy - cdx * bdy),
    wmul(blift, cdx * ady - adx * cdy)),
    wmul(clift, adx * bdy - bdx * ady));
  return wsign(det) > 0;
}

/// Triangle containing p (on its boundary or inside), -1 if none
int Triangulation::locate(int64_t px, int64_t py, int start) const {
  int t = start;
  size_t maxsteps = tris_.size() + 16;
  for (size_t step = 0; step < maxsteps; step++) {
    const Tri& tri = tris_[t];
    int next = -2; // -2: inside
    for (int j = 0; j < 3; j++) {
      int k = (j + (int)step) % 3; // Varying start edge avoids cycles
      if (orient(tri.v[(k + 1) % 3], tri.v[(k + 2) % 3], px, py) < 0) {
        next = tri.n[k];
        break;
      }
    }
    if (next == -2)
      return t;
    if (next == -1)
      return -1; // Outside the helper triangle
    t = next;
  }
  // Safety net (should not happen): check all triangles
  for (size_t it = 0; it < tris_.size(); it++) {
    const Tri& tri = tris_[it];
    if (orient(tri.v[0], tri.v[1], px, py) >= 0 &&
      orient(tri.v[1], tri.v[2], px, py) >= 0 &&
      orient(tri.v[2], tri.v[0], px, py) >= 0)
      return (int)it;
  }
  return -1;
}

/// Insert data point ip (Bowyer-Watson)
void Triangulation::insert(int ip, std::vector<int>& mark, int& stamp) {
  int64_t px = ix_[ip], py = iy_[ip];
  int t = locate(px, py, hint_);
  if (t < 0)
    return;
  const Tri& tc = tris_[t];
  for (int k = 0; k < 3; k++) // Same position as a vertex: skip
    if (ix_[tc.v[k]] == px && iy_[tc.v[k]] == py)
      return;

  // Cavity: triangles whose circumcircle contains p (connected, star-shaped
  // from p because the tests are exact)
  struct Edge {
    int a, b, outer;
  };
  static thread_local std::vector<int> cavity, stack;
  static thread_local std::vector<Edge> boundary;
  cavity.clear();
  stack.clear();
  boundary.clear();
  stamp++;
  if (mark.size() < tris_.size() + 8)
    mark.resize(2 * tris_.size() + 8, 0);
  mark[t] = stamp;
  stack.push_back(t);
  while (!stack.empty()) {
    int c = stack.back();
    stack.pop_back();
    cavity.push_back(c);
    for (int k = 0; k < 3; k++) {
      int nb = tris_[c].n[k];
      if (nb >= 0 && mark[nb] == stamp)
        continue; // Already in the cavity
      if (nb >= 0 && inCircle(tris_[nb], px, py)) {
        mark[nb] = stamp;
        stack.push_back(nb);
      }
      else
        boundary.push_back({ tris_[c].v[(k + 1) % 3], tris_[c].v[(k + 2) % 3], nb });
    }
  }

  // New triangles (a, b, p), one per boundary edge, in the cavity slots
  // first (there are always 2 more boundary edges than cavity triangles)
  size_t m = boundary.size();
  std::vector<int> slots(m);
  for (size_t i = 0; i < m; i++) {
    if (i < cavity.size())
      slots[i] = cavity[i];
    else {
      slots[i] = (int)tris_.size();
      tris_.push_back(Tri());
    }
  }
  for (size_t i = 0; i < m; i++) {
    const Edge& e = boundary[i];
    Tri& nt = tris_[slots[i]];
    nt.v[0] = e.a;
    nt.v[1] = e.b;
    nt.v[2] = ip;
    nt.n[2] = e.outer;
    nt.n[0] = nt.n[1] = -1;
    if (e.outer >= 0) { // Point the outer triangle back to the new one
      Tri& ot = tris_[e.outer];
      for (int k = 0; k < 3; k++)
        if (ot.v[(k + 1) % 3] == e.b && ot.v[(k + 2) % 3] == e.a)
          ot.n[k] = slots[i];
    }
  }
  for (size_t i = 0; i < m; i++) {
    Tri& nt = tris_[slots[i]];
    for (size_t j = 0; j < m; j++) {
      if (boundary[j].a == boundary[i].b)
        nt.n[0] = slots[j]; // Across edge (b, p)
      if (boundary[j].b == boundary[i].a)
        nt.n[1] = slots[j]; // Across edge (p, a)
    }
  }
  hint_ = slots[0];
}

size_t Triangulation::build(const std::vector<double>& x,
  const std::vector<double>& y, const std::vector<double>& z) {
  tris_.clear();
  ix_.clear();
  iy_.clear();
  z_.clear();
  npts_ = 0;
  hint_ = 0;
  size_t n = std::min(x.size(), std::min(y.size(), z.size()));
  if (n == 0)
    return 0;

  // Lattice
  double xmin = x[0], xmax = x[0], ymin = y[0], ymax = y[0];
  for (size_t i = 1; i < n; i++) {
    xmin = std::min(xmin, x[i]);
    xmax = std::max(xmax, x[i]);
    ymin = std::min(ymin, y[i]);
    ymax = std::max(ymax, y[i]);
  }
  x0_ = xmin;
  y0_ = ymin;
  double extent = std::max(xmax - xmin, ymax - ymin);
  step_ = extent > 0.0 ? extent / (double)kM : 1.0;

  // Insertion order along a Hilbert curve
  std::vector<int64_t> sx(n), sy(n);
  std::vector<uint64_t> key(n);
  for (size_t i = 0; i < n; i++) {
    sx[i] = std::min(std::max(snapX(x[i]), (int64_t)0), kM);
    sy[i] = std::min(std::max(snapY(y[i]), (int64_t)0), kM);
    key[i] = hilbert((uint32_t)std::min<int64_t>(sx[i] >> 10, 65535),
      (uint32_t)std::min<int64_t>(sy[i] >> 10, 65535));
  }
  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(),
    [&key](size_t a, size_t b) { return key[a] < key[b]; });

  // Vertices: data points in insertion order, then the 3 helpers
  ix_.resize(n + 3);
  iy_.resize(n + 3);
  z_.resize(n);
  for (size_t i = 0; i < n; i++) {
    ix_[i] = sx[order[i]];
    iy_[i] = sy[order[i]];
    z_[i] = z[order[i]];
  }
  npts_ = (int)n; // Helpers are n, n+1, n+2
  ix_[n] = -kM;     iy_[n] = -kM;
  ix_[n + 1] = 5 * kM; iy_[n + 1] = -kM;
  ix_[n + 2] = -kM; iy_[n + 2] = 5 * kM;
  tris_.push_back({ { (int)n, (int)n + 1, (int)n + 2 }, { -1, -1, -1 } });

  std::vector<int> mark;
  int stamp = 0;
  std::vector<char> used(n, 0);
  for (size_t i = 0; i < n; i++) {
    size_t ntri = tris_.size();
    insert((int)i, mark, stamp);
    used[i] = tris_.size() != ntri; // Inserted points add 2 triangles
  }

  // k-d tree of the used points for the nearest-point search
  kd_.clear();
  for (size_t i = 0; i < n; i++)
    if (used[i])
      kd_.push_back((int)i);
  size_t nused = kd_.size();
  buildKd(0, (int)nused, 0);

  // Of points at the same position the first in the input is kept: equal
  // positions have equal keys, and the stable sort keeps input order
  hint_ = 0;
  return nused;
}

bool Triangulation::interpolate(double px, double py, double& val) const {
  if (npts_ == 0)
    return false;
  double qx = (px - x0_) / step_;
  double qy = (py - y0_) / step_;
  // Outside the data rectangle (with a margin for rounding): outside
  if (qx < -1.0 || qy < -1.0 || qx > kM + 1.0 || qy > kM + 1.0)
    return false;
  int64_t sx = std::llround(qx), sy = std::llround(qy);
  int t = locate(sx, sy, hint_);
  if (t < 0)
    return false;
  hint_ = t;
  const Tri& tri = tris_[t];
  int nhelp = isHelper(tri.v[0]) + isHelper(tri.v[1]) + isHelper(tri.v[2]);
  if (nhelp == 0) {
    double ax = (double)ix_[tri.v[0]], ay = (double)iy_[tri.v[0]];
    double bx = (double)ix_[tri.v[1]], by = (double)iy_[tri.v[1]];
    double cx = (double)ix_[tri.v[2]], cy = (double)iy_[tri.v[2]];
    double det = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    double la = ((bx - qx) * (cy - qy) - (by - qy) * (cx - qx)) / det;
    double lb = ((cx - qx) * (ay - qy) - (cy - qy) * (ax - qx)) / det;
    double lc = 1.0 - la - lb;
    val = la * z_[tri.v[0]] + lb * z_[tri.v[1]] + lc * z_[tri.v[2]];
    return true;
  }
  if (nhelp == 1) { // On the hull edge between the two data vertices?
    int k = isHelper(tri.v[0]) ? 0 : (isHelper(tri.v[1]) ? 1 : 2);
    int a = tri.v[(k + 1) % 3], b = tri.v[(k + 2) % 3];
    if (orient(a, b, sx, sy) != 0)
      return false;
    double ax = (double)ix_[a], ay = (double)iy_[a];
    double ex = (double)ix_[b] - ax, ey = (double)iy_[b] - ay;
    double s = ((qx - ax) * ex + (qy - ay) * ey) / (ex * ex + ey * ey);
    s = std::min(1.0, std::max(0.0, s));
    val = (1.0 - s) * z_[a] + s * z_[b];
    return true;
  }
  return false;
}

void Triangulation::buildKd(int lo, int hi, int depth) {
  if (hi - lo <= 1)
    return;
  int mid = (lo + hi) / 2;
  bool byx = depth % 2 == 0;
  std::nth_element(kd_.begin() + lo, kd_.begin() + mid, kd_.begin() + hi,
    [this, byx](int a, int b) {
      int64_t ka = byx ? ix_[a] : iy_[a], kb = byx ? ix_[b] : iy_[b];
      return ka != kb ? ka < kb : a < b;
    });
  buildKd(lo, mid, depth + 1);
  buildKd(mid + 1, hi, depth + 1);
}

void Triangulation::nearestKd(int lo, int hi, int depth, double qx,
  double qy, double& best, int& ibest) const {
  if (hi <= lo)
    return;
  int mid = (lo + hi) / 2;
  int i = kd_[mid];
  double dx = (double)ix_[i] - qx, dy = (double)iy_[i] - qy;
  double d = dx * dx + dy * dy;
  if (d < best || (d == best && i < ibest)) { // Ties: first vertex
    best = d;
    ibest = i;
  }
  double diff = depth % 2 == 0 ? qx - (double)ix_[i] : qy - (double)iy_[i];
  // Near side first, far side only if it can hold a closer point
  if (diff < 0.0) {
    nearestKd(lo, mid, depth + 1, qx, qy, best, ibest);
    if (diff * diff <= best)
      nearestKd(mid + 1, hi, depth + 1, qx, qy, best, ibest);
  }
  else {
    nearestKd(mid + 1, hi, depth + 1, qx, qy, best, ibest);
    if (diff * diff <= best)
      nearestKd(lo, mid, depth + 1, qx, qy, best, ibest);
  }
}

double Triangulation::nearest(double px, double py) const {
  if (kd_.empty())
    return std::numeric_limits<double>::quiet_NaN();
  double qx = (px - x0_) / step_;
  double qy = (py - y0_) / step_;
  double best = std::numeric_limits<double>::infinity();
  int ibest = -1;
  nearestKd(0, (int)kd_.size(), 0, qx, qy, best, ibest);
  return z_[ibest];
}

} // namespace stdsa
