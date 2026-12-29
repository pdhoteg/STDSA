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
    Wave field of one wave condition

    The march: the lines of the march are the grid lines across the main
    axis, in the order the waves meet them. Each node of a line is reached
    from a point of the previous line; F and the depth there are linear
    between the two nearest nodes. Along the increment of length ds the
    depth goes linearly to that of the node, and dF/ds = -(D_b + D_f) is
    integrated by the embedded Runge-Kutta pair of Dormand and Prince
    (1980). Then the node is limited to the largest height H_m.

    Budget: the loss of a node times its area is (F_start - F_node) |d_main|
    dx. The fluxes over the edges are summed in the same measure, so that
    the losses of all nodes equal what came in minus what left. Energy whose
    refracted direction has no part toward the shore, cos(alpha) <= 0,
    leaves the field there (counted as going out, not as
    lost). Snell's law gives |alpha| < 90 degrees wherever c < c0, so
    this happens only in deep water at alpha0 = 90 degrees.

    Threads: the nodes of one line are independent and each is computed by
    the same operations whatever the thread. Sums are formed after each
    line, in the order of the nodes.

    Direction toward the shore: it belongs to the whole shoreface, not to a
    bump of one cell. The bed is smoothed over a part of the distance to the
    shore as the bed itself shows it, depth over slope. The slope depends on
    the smoothing, so the bed is smoothed step by step, and each node takes
    its gradient where the two agree.
\*---------------------------------------------------------------------------*/

#include "processes/wave_field.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "core/detmath.h"
#include "processes/wave_physics.h"
#include "processes/wave_transport.h"

namespace stdsa {

using namespace wave;

namespace {

// Depth (m) below which a cell counts as dry: below about 1e-15 m the wave
// has no finite numbers any more
const double kLeastDepth = 1.0e-12;

// Newton's method for k stops when the relative change of kh is below
// this
const double kNewtonTolerance = 1.0e-14;

// More Newton steps than this mean no convergence; from the start value of
// Soulsby's eq. 52 (1 % accurate) it takes 3 to 5
const int kNewtonSteps = 100;

// Soulsby (1997), eq. 52: kh = xi^½ (1 + xi / 5) for xi <= 1 and
// kh = xi (1 + 0.2 exp(2 - 2 xi)) for xi > 1, xi = omega² h / g
const double kSoulsbyShallow = 0.2;
const double kSoulsbyDeep = 0.2;

// Below this slope of the bed the angle against the contours is blended
// toward the deep-water angle: 1 m per km. A choice
const double kFlatSlope = 1.0e-3;

// The bed is smoothed over this part of the distance to the shore. A
// choice: in trials on four coasts 0.1 and 0.3 left bumps of about the same
// height
const double kShorePart = 0.2;

// Least smoothing length, in cells. A choice: with 2 cells the bumps along
// the coast stayed larger in every trial
const double kLeastCells = 3.0;

// Least depth (m) in the distance to the shore: the same as in the
// equilibrium slope of the shoreface, which has no end at depth 0
const double kLeastShoreDepth = 0.25;

// Nodes lie in one line if their spread across it is below this part of
// the spread along it (squares of lengths). Rounding leaves about 1e-16
// times the number of nodes; one node beside a line of 160 has 3e-6
const double kLineSpread = 1.0e-12;

// Longest smoothing length, as a part of the longer side of the grid:
// beyond it the edges decide more than the bed. A choice
const double kLongestPart = 0.25;

// Local error of one step of the Runge-Kutta pair, as a part of the
// deep-water flux F0
const double kStepTolerance = 1.0e-10;

// Bounds of the change of the step: the step grows at most 5 times and
// shrinks at most 5 times; 0.9 is the usual margin on the estimate (Hairer,
// Norsett and Wanner, section II.4)
const double kGrowLimit = 5.0;
const double kShrinkLimit = 0.2;
const double kSafety = 0.9;

// The error of a pair of order 5(4) shrinks as the fifth power of the step
const double kErrorExponent = 0.2;

// Steps of one increment beyond which the integration is given up
const int kMaxSteps = 1000000;

// Lines with fewer nodes run on one thread
const int kParallelNodes = 64;

// Bisection steps of Q_b before Newton's method; they bring the bracket of
// ln Q_b to 1/256 of its width, inside the region where Newton converges
const int kBisections = 8;

// Newton's method for Q_b stops when the change of ln Q_b, the relative
// change of Q_b, is below this
const double kBrokenTolerance = 1.0e-14;
const int kBrokenSteps = 100;

const double kDegree = kPi / 180.0;

// Dormand and Prince (1980), RK5(4)7M: nodes, coefficients, the weights of
// the fifth-order solution and the weights of the error estimate (fifth
// minus fourth order)
const double kC2 = 1.0 / 5.0, kC3 = 3.0 / 10.0, kC4 = 4.0 / 5.0,
             kC5 = 8.0 / 9.0;
const double kA21 = 1.0 / 5.0;
const double kA31 = 3.0 / 40.0, kA32 = 9.0 / 40.0;
const double kA41 = 44.0 / 45.0, kA42 = -56.0 / 15.0, kA43 = 32.0 / 9.0;
const double kA51 = 19372.0 / 6561.0, kA52 = -25360.0 / 2187.0,
             kA53 = 64448.0 / 6561.0, kA54 = -212.0 / 729.0;
const double kA61 = 9017.0 / 3168.0, kA62 = -355.0 / 33.0,
             kA63 = 46732.0 / 5247.0, kA64 = 49.0 / 176.0,
             kA65 = -5103.0 / 18656.0;
const double kB1 = 35.0 / 384.0, kB3 = 500.0 / 1113.0, kB4 = 125.0 / 192.0,
             kB5 = -2187.0 / 6784.0, kB6 = 11.0 / 84.0;
const double kE1 = 71.0 / 57600.0, kE3 = -71.0 / 16695.0,
             kE4 = 71.0 / 1920.0, kE5 = -17253.0 / 339200.0,
             kE6 = 22.0 / 525.0, kE7 = -1.0 / 40.0;

// Intervals of the piecewise polynomials of the depth and of Q_b. With 128
// the largest relative errors are 3e-14 and 1.1e-13 (with 96 they were
// 2.4e-13 and 4e-13)
const int kDepthIntervals = 128;
const int kBrokenIntervals = 128;

// Swart's f_w is at most 0.3 (kSwartRough), so D_f <= 1/4 rho 0.3 u_b³. If
// all of it over an increment is below this part of the flux it cannot
// change the flux: half the last bit of a double is 1.1e-16 of it
const double kNoLoss = 1.0e-17;

/// kh from xi = omega² h / g by Newton's method on x tanh x = xi, from x
double solveKh(double xi, double x) {
  if (xi > kDeepKh) return xi;  // deep water: tanh = 1
  for (int i = 0; i < kNewtonSteps; ++i) {
    const double t = dm::tanh(x);
    const double f = x * t - xi;
    const double slope = t + x * (1.0 - t * t);
    const double next = x - f / slope;
    const double change = std::fabs(next - x);
    x = next;
    if (change <= kNewtonTolerance * x) break;
  }
  return x;
}

/// Start value of Soulsby (1997), eq. 52
double startKh(double xi) {
  if (xi <= 1.0) return std::sqrt(xi) * (1.0 + kSoulsbyShallow * xi);
  return xi * (1.0 + kSoulsbyDeep * dm::exp(2.0 - 2.0 * xi));
}

/// Sum that carries the rounding error of each addition along (Neumaier)
class Sum {
public:
  void add(double v) {
    const double next = total_ + v;
    lost_ += std::fabs(total_) >= std::fabs(v) ? (total_ - next) + v
                                               : (v - next) + total_;
    total_ = next;
  }
  double value() const { return total_ + lost_; }

private:
  double total_ = 0.0;
  double lost_ = 0.0;
};

/// Q_b by the solution of its equation, see brokenFraction
double solveBroken(double ratio) {
  if (ratio >= 1.0) return 1.0;
  const double b2 = ratio * ratio;
  double lo = -1.0 / b2, hi = dm::log(b2);
  const auto g = [b2](double q) { return 1.0 - dm::exp(q) + b2 * q; };
  for (int i = 0; i < kBisections; ++i) {
    const double mid = 0.5 * (lo + hi);  // middle of the bracket
    if (g(mid) < 0.0) lo = mid; else hi = mid;
  }
  double q = 0.5 * (lo + hi);  // middle of the bracket
  for (int i = 0; i < kBrokenSteps; ++i) {
    const double e = dm::exp(q);
    const double value = 1.0 - e + b2 * q;
    if (value < 0.0) lo = q; else hi = q;
    double next = q - value / (b2 - e);
    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);  // bisect
    const double change = std::fabs(next - q);
    q = next;
    if (change <= kBrokenTolerance) break;
  }
  return dm::exp(q);
}

/// Q_b against H_m / Hrms, 1 to 1 / kLeastBreakingRatio. Against b² or
/// 1 / b² a singularity at 0 would be nearer to the range
const Piecewise<1>& brokenTable() {
  static const Piecewise<1> table(
      1.0, 1.0 / kLeastBreakingRatio, kBrokenIntervals,
      [](double x, double* out) { out[0] = solveBroken(1.0 / x); });
  return table;
}

/// Everything the increment of one node needs
struct Increment {
  const DepthTable& table;
  const Piecewise<1>& broken;
  double period;
  double cos0, cosa;       // cos alpha0, cos alpha used
  double ks;               // roughness, m
  bool friction;
  double h0, h1, ds;       // depths at the start and at the node, length
  WaveAtDepth end;         // the wave at the node

  /// Hrms² per flux and per 1 / c_g: E = F cos0 / (c_g cosa) = rho g H² / 8
  double squarePerFlux() const {
    return 8.0 * cos0 / (cosa * kRho * kGravity);
  }

  /// True if the flux passes the increment unchanged: no wave breaks and the
  /// bed takes less than the last bit of the flux. With depth H_m rises and
  /// u_b / Hrms falls, and 1 / c_g has no maximum between two depths, so the
  /// ends bound all that lies between
  bool passes(double flux) const {
    const WaveAtDepth start = table.at(h0);
    const double least = std::min(start.largest, end.largest);
    const double square =
        flux * squarePerFlux() * std::max(start.per_cg, end.per_cg);
    if (square > kLeastBreakingRatio * kLeastBreakingRatio * least * least)
      return false;
    if (!friction) return true;
    const double ub = 0.5 * table.omega() * std::sqrt(square) *
                      std::max(start.per_sinh, end.per_sinh);
    return 0.25 * kRho * kSwartRough * ub * ub * ub * ds <= kNoLoss * flux;
  }

  WaveAtDepth wave(double s) const {
    return table.at(h0 + (h1 - h0) * (s / ds));
  }

  /// D_b and D_f for flux F where the wave is `w`
  void rates(const WaveAtDepth& w, double flux, double& db,
             double& df) const {
    const double hrms =
        std::sqrt(std::max(flux, 0.0) * squarePerFlux() * w.per_cg);
    const double hm = w.largest;
    db = df = 0.0;
    if (hrms > kLeastBreakingRatio * hm) {
      double q = 1.0;
      if (hrms < hm) broken.values(hm / hrms, &q);
      // D_b = (alpha_B / 4) Q_b f rho g H_m² (BJ78, eq. 19)
      db = kAlphaB / 4.0 * q * (1.0 / period) * kRho * kGravity * hm * hm;
    }
    if (friction) {
      // Heights above H_m are broken: they do not exist at the bed
      const double ub =
          0.5 * table.omega() * std::min(hrms, hm) * w.per_sinh;
      const double fw = swartFriction(ub, period, ks);
      df = 0.25 * kRho * fw * ub * ub * ub;  // 1/4 rho f_w u_b³ (Lowe 2005)
    }
  }

  /// Derivative of (F, breaking loss) where the wave is `w`
  void derivative(const WaveAtDepth& w, const double* y, double* dy) const {
    double db, df;
    rates(w, y[0], db, df);
    dy[0] = -(db + df);
    dy[1] = db;
  }

  /// Integrates over ds from flux `start`; `lost`: what breaking took. It is
  /// summed itself, not found as the rest that friction leaves: where next
  /// to nothing breaks that rest is rounding, and the mixing of the current
  /// goes with its cube root. Returns false if the step control does not
  /// finish.
  bool integrate(double start, double tolerance, double& flux,
                 double& lost) const {
    double y[2] = {start, 0.0};
    double k1[2], k2[2], k3[2], k4[2], k5[2], k6[2], k7[2], t[2], y5[2];
    derivative(table.at(h0), y, k1);
    double s = 0.0;
    double h = ds;
    for (int steps = 0; steps < kMaxSteps; ++steps) {
      const bool last = s + h >= ds;
      if (last) h = ds - s;
      for (int i = 0; i < 2; ++i) t[i] = y[i] + h * (kA21 * k1[i]);
      derivative(wave(s + kC2 * h), t, k2);
      for (int i = 0; i < 2; ++i)
        t[i] = y[i] + h * (kA31 * k1[i] + kA32 * k2[i]);
      derivative(wave(s + kC3 * h), t, k3);
      for (int i = 0; i < 2; ++i)
        t[i] = y[i] + h * (kA41 * k1[i] + kA42 * k2[i] + kA43 * k3[i]);
      derivative(wave(s + kC4 * h), t, k4);
      for (int i = 0; i < 2; ++i)
        t[i] = y[i] + h * (kA51 * k1[i] + kA52 * k2[i] + kA53 * k3[i] +
                           kA54 * k4[i]);
      derivative(wave(s + kC5 * h), t, k5);
      for (int i = 0; i < 2; ++i)
        t[i] = y[i] + h * (kA61 * k1[i] + kA62 * k2[i] + kA63 * k3[i] +
                           kA64 * k4[i] + kA65 * k5[i]);
      const WaveAtDepth there = last ? end : wave(s + h);
      derivative(there, t, k6);
      for (int i = 0; i < 2; ++i)
        y5[i] = y[i] + h * (kB1 * k1[i] + kB3 * k3[i] + kB4 * k4[i] +
                            kB5 * k5[i] + kB6 * k6[i]);
      derivative(there, y5, k7);
      double e[2];
      for (int i = 0; i < 2; ++i)
        e[i] = h * (kE1 * k1[i] + kE3 * k3[i] + kE4 * k4[i] + kE5 * k5[i] +
                    kE6 * k6[i] + kE7 * k7[i]);
      // The errors of the flux and of the friction loss, -(e0 + e1)
      const double error = std::max(std::fabs(e[0]), std::fabs(e[0] + e[1]));
      const bool accept = error <= tolerance;
      if (accept && last) {
        flux = std::max(y5[0], 0.0);
        lost = y5[1];
        return true;
      }
      double factor = kGrowLimit;
      if (error > 0.0) {
        factor = std::min(kGrowLimit,
                          std::max(kShrinkLimit,
                                   kSafety * dm::pow(tolerance / error,
                                                     kErrorExponent)));
      }
      if (accept) {
        y[0] = y5[0];
        y[1] = y5[1];
        s += h;
        k1[0] = k7[0];
        k1[1] = k7[1];
        h *= factor;
      } else {
        h *= std::min(factor, 1.0);
      }
    }
    return false;
  }
};

/// `passes` of the filter (1/4, 1/2, 1/4) on a line of n values; the end
/// value stands in for the missing neighbour, as if the bed were mirrored
/// there. Written as 0.5 (b + 0.5 (a + c)) so that a constant stays exactly
/// the same. `v` is room to work in.
void smoothLine(std::vector<double>& u, std::vector<double>& v, long passes) {
  const int n = static_cast<int>(u.size());
  if (n < 2) return;  // one value: both neighbours are itself
  for (long p = 0; p < passes; ++p) {
    const double* a = u.data();
    double* b = v.data();
    b[0] = 0.5 * (a[0] + 0.5 * (a[0] + a[1]));
    for (int i = 1; i < n - 1; ++i)
      b[i] = 0.5 * (a[i] + 0.5 * (a[i - 1] + a[i + 1]));
    b[n - 1] = 0.5 * (a[n - 1] + 0.5 * (a[n - 2] + a[n - 1]));
    u.swap(v);
  }
}

/// Smooths the bed by `passes` of the filter along x, then along y
void smoothBed(Grid& bed, long passes) {
  const int nx = static_cast<int>(bed.n_rows);
  const int ny = static_cast<int>(bed.n_cols);
  if (passes <= 0) return;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (ny >= kParallelNodes)
#endif
  for (int iy = 0; iy < ny; ++iy) {
    std::vector<double> u(bed.colptr(iy), bed.colptr(iy) + nx), v(nx);
    smoothLine(u, v, passes);
    std::copy(u.begin(), u.end(), bed.colptr(iy));
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (nx >= kParallelNodes)
#endif
  for (int ix = 0; ix < nx; ++ix) {
    std::vector<double> u(ny), v(ny);
    for (int iy = 0; iy < ny; ++iy) u[iy] = bed(ix, iy);
    smoothLine(u, v, passes);
    for (int iy = 0; iy < ny; ++iy) bed(ix, iy) = u[iy];
  }
}

/// Passes of the filter that smooth over `sigma`: one pass has the
/// variance dx² / 2, so 2 sigma² / dx² to the nearest integer
double passesOf(double sigma, double cellside) {
  return std::floor(2.0 * sigma * sigma / (cellside * cellside) + 0.5);
}

/// Gradient of the smoothed bed at a node: central differences, one-sided
/// at the edges, 0 along an axis with one node
void gradient(const Grid& s, int ix, int iy, double cellside, double& gx,
              double& gy) {
  const int nx = static_cast<int>(s.n_rows);
  const int ny = static_cast<int>(s.n_cols);
  const int w = ix > 0 ? ix - 1 : ix, e = ix + 1 < nx ? ix + 1 : ix;
  const int so = iy > 0 ? iy - 1 : iy, no = iy + 1 < ny ? iy + 1 : iy;
  gx = e > w ? (s(e, iy) - s(w, iy)) / ((e - w) * cellside) : 0.0;
  gy = no > so ? (s(ix, no) - s(ix, so)) / ((no - so) * cellside) : 0.0;
}

/// Slope of a plane, dz/dx and dz/dy
struct Slope {
  double x = 0, y = 0;
};

/// Slope of the plane fitted by least squares to the nodes under 0 to
/// `deepest` m of water. The weight of a node is 4 t (1 - t), t = depth /
/// deepest: 1 at half of `deepest` and 0 at both limits, so that a node
/// that crosses a limit, as one filled to the sea does, does not make the
/// plane jump. If the nodes lie in one line the slope along that line is
/// taken, and 0 across it; fewer than 2 nodes have no slope. The sums run
/// over the differences from the means, so that little is lost to rounding,
/// on one thread and in the order of the nodes.
Slope planeSlope(const Grid& bed, double sea, double deepest,
                 double cellside) {
  const int nx = static_cast<int>(bed.n_rows);
  const int ny = static_cast<int>(bed.n_cols);
  const auto weight = [&](int ix, int iy) {
    const double depth = sea - bed(ix, iy);
    if (!(depth > 0.0 && depth < deepest)) return 0.0;
    const double t = depth / deepest;
    return 4.0 * t * (1.0 - t);  // 4: the largest weight is 1
  };
  double total = 0.0, mx = 0.0, my = 0.0, mz = 0.0;
  long count = 0;
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const double w = weight(ix, iy);
      if (!(w > 0.0)) continue;
      total += w;
      mx += w * ix;
      my += w * iy;
      mz += w * bed(ix, iy);
      ++count;
    }
  }
  if (count < 2) return Slope();
  mx /= total;
  my /= total;
  mz /= total;
  double xx = 0.0, xy = 0.0, yy = 0.0, xz = 0.0, yz = 0.0;
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const double w = weight(ix, iy);
      if (!(w > 0.0)) continue;
      const double x = ix - mx, y = iy - my, z = bed(ix, iy) - mz;
      xx += w * x * x;
      xy += w * x * y;
      yy += w * y * y;
      xz += w * x * z;
      yz += w * y * z;
    }
  }
  // Spread along the line that fits the nodes best, and det / along = the
  // spread across it: the two eigenvalues of the matrix of the spreads
  const double along = 0.5 * (xx + yy + std::hypot(xx - yy, 2.0 * xy));
  const double det = xx * yy - xy * xy;
  Slope s;
  if (!(along > 0.0)) return s;
  if (det <= kLineSpread * along * along) {
    s.x = xz / ((xx + yy) * cellside);
    s.y = yz / ((xx + yy) * cellside);
    return s;
  }
  s.x = (xz * yy - yz * xy) / (det * cellside);
  s.y = (yz * xx - xz * xy) / (det * cellside);
  return s;
}

bool validGrid(const Grid& g) { return g.is_finite(); }

/// Cosine and sine of an angle in [-90, 90] degrees from t = tan(a / 2):
/// cos = (1 - t²) / (1 + t²), sin = 2 t / (1 + t²). One function of the
/// library is called, so no compiler can join a sin and a cos into one
/// call that rounds otherwise.
void turn(double angle, double& c, double& s) {
  const double t = std::tan(0.5 * angle);  // half the angle
  const double t2 = t * t;
  c = (1.0 - t2) / (1.0 + t2);
  s = 2.0 * t / (1.0 + t2);
}

}  // namespace

// Public helpers ------------------------------------------------------------

double waveNumber(double period, double depth) {
  if (!(period > 0.0) || !(depth > 0.0) || !std::isfinite(depth)) return 0.0;
  const double omega = 2.0 * kPi / period;
  const double xi = omega * omega * depth / kGravity;
  return solveKh(xi, startKh(xi)) / depth;
}

DepthTable::DepthTable(double period, double gamma)
    : omega_(2.0 * kPi / period), gamma_(gamma) {
  // Deep water from xi = omega² h / g = kDeepKh on
  deep_ = kDeepKh * kGravity / (omega_ * omega_);
  parts_ = Piecewise<4>(
      0.0, std::sqrt(kDeepKh), kDepthIntervals, [gamma](double s, double* v) {
        const double x = solveKh(s * s, startKh(s * s));
        // n = 1/2 (1 + 2kh / sinh 2kh), c_g = n c
        const double n = 0.5 * (1.0 + 2.0 * x / std::sinh(2.0 * x));
        v[0] = x / s;
        v[1] = x / (n * s);
        v[2] = stdsa::largestHeight(x, 1.0, gamma);  // H_m / h, k h = x
        v[3] = s / std::sinh(x);
      });
}

WaveAtDepth DepthTable::at(double depth) const {
  WaveAtDepth w;
  if (depth >= deep_) {
    const double k = omega_ * omega_ / kGravity;
    w.kh = k * depth;
    w.per_cg = 2.0 * k / omega_;
    w.largest = stdsa::largestHeight(k, depth, gamma_);
    w.per_sinh = 1.0 / std::sinh(w.kh);
    return w;
  }
  const double s = omega_ * std::sqrt(depth / kGravity);
  double v[4];
  parts_.values(s, v);
  w.kh = v[0] * s;
  w.per_cg = v[1] * s / (omega_ * depth);  // 1 / c_g = k / (omega n)
  w.largest = v[2] * depth;
  w.per_sinh = v[3] / s;
  return w;
}

double DepthTable::kh(double depth) const {
  return depth > 0.0 ? at(depth).kh : 0.0;
}

double DepthTable::orbital(double hrms, double depth) const {
  // u_b = omega Hrms / (2 sinh kh), Soulsby (1997), eq. 53
  return 0.5 * omega_ * hrms * at(depth).per_sinh;
}

double DepthTable::largestHeight(double depth) const {
  return at(depth).largest;
}

double breakerIndex(double height, double period) {
  const double l0 = kGravity * period * period / (2.0 * kPi);
  const double s0 = height / std::sqrt(2.0) / l0;
  return kGammaBase + kGammaRange * dm::tanh(kGammaSteepness * s0);
}

double largestHeight(double k, double depth, double gamma) {
  return kBreakerDepthFactor / k *
         dm::tanh(gamma * k * depth / kBreakerDepthFactor);
}

/// (1 - Q) / ln Q = -b² written for q = ln Q: G(q) = 1 - e^q + b² q = 0.
/// G is increasing on (-1/b², ln b²), negative at the lower end and
/// positive at the upper; the root there is the Q_b in (0, b²). Bisection
/// narrows the bracket, then Newton's method, kept inside it, converges.
/// It is solved once at the points of a piecewise polynomial.
double brokenFraction(double ratio) {
  if (!(ratio > kLeastBreakingRatio)) return 0.0;
  if (ratio >= 1.0) return 1.0;
  double q;
  brokenTable().values(1.0 / ratio, &q);
  return q;
}

void waveDirection(double azimuth, double& dx, double& dy) {
  // Reduce to a quadrant (90 degrees) of the full turn (360 degrees) and an
  // angle r in [0, 90); for r above the half quadrant (45) the sine and
  // cosine come from 90 - r, so that A and 90 - A give the same numbers;
  // at 45 both are sqrt(1/2)
  double a = std::fmod(azimuth, 360.0);
  if (a < 0.0) a += 360.0;
  int quadrant = static_cast<int>(std::floor(a / 90.0));
  if (quadrant > 3) quadrant = 3;
  const double r = a - 90.0 * quadrant;
  double s, c;
  if (r == 45.0) {
    s = c = std::sqrt(0.5);
  } else if (r < 45.0) {
    turn(r * kDegree, c, s);
  } else {
    turn((90.0 - r) * kDegree, s, c);
  }
  // sin and cos of the azimuth, turned by whole quadrants
  double sa = s, ca = c;
  switch (quadrant) {
    case 1: sa = c; ca = -s; break;
    case 2: sa = -s; ca = -c; break;
    case 3: sa = -c; ca = s; break;
    default: break;
  }
  dx = -sa;
  dy = -ca;
}

// Wave field -------------------------------------------------------------

bool shoreGradient(const Grid& bed,
                   const std::vector<WaveCondition>& conditions,
                   const WaveFieldSettings& settings, BedGradient& toShore,
                   std::string& error) {
  const int nx = static_cast<int>(bed.n_rows);
  const int ny = static_cast<int>(bed.n_cols);
  if (nx < 1 || ny < 1 || !validGrid(bed)) {
    error = "the direction toward the shore needs a grid with nodes, all of "
            "them numbers";
    return false;
  }
  if (!(settings.cellside > 0.0) || !std::isfinite(settings.cellside) ||
      !std::isfinite(settings.sea_level)) {
    error = "the direction toward the shore needs a cell side above 0 and a "
            "sea level";
    return false;
  }
  // Longest deep-water wave length of the conditions that have waves
  double longest = 0.0;
  for (const WaveCondition& c : conditions) {
    if (!(c.period > 0.0) || !std::isfinite(c.period)) {
      error = "a wave condition needs a period above 0";
      return false;
    }
    if (c.height > 0.0) {
      longest = std::max(longest,
                         kGravity * c.period * c.period / (2.0 * kPi));
    }
  }
  const double dx = settings.cellside;
  const double least = std::max(kLeastCells * dx, longest / 2.0);
  const double most = kLongestPart * std::max(nx, ny) * dx;
  if (!(passesOf(std::max(least, most), dx) <
        static_cast<double>(std::numeric_limits<long>::max()))) {
    error = "the cells are too small for the smoothing of the contours";
    return false;
  }

  toShore.x.zeros(nx, ny);
  toShore.y.zeros(nx, ny);
  // r = ln(sigma |grad z| / (part h)) at the level before: below 0 the bed
  // is smoothed over less than the part of the distance to the shore
  Grid before(nx, ny);
  std::vector<char> open(static_cast<std::size_t>(nx) * ny, 1);
  // At the edges of the grid the filter works as a mirror, which would
  // flatten a coast at an angle to them. So the slope of the whole
  // shoreface is taken out of the bed before it is smoothed, and added to
  // the gradient of every level
  const Slope mean =
      planeSlope(bed, settings.sea_level, longest / 2.0, dx);
  Grid smooth(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      smooth(ix, iy) = bed(ix, iy) - (mean.x * ix + mean.y * iy) * dx;
  long done = 0;  // passes made so far
  for (int level = 0;; ++level) {
    // sigma = least 2^(level / 2)
    const double sigma =
        std::ldexp(level % 2 == 0 ? least : least * std::sqrt(2.0), level / 2);
    if (level > 0 && sigma > most) break;
    const long passes = static_cast<long>(passesOf(sigma, dx));
    smoothBed(smooth, passes - done);
    done = passes;
    long left = 0;  // nodes that need a longer sigma
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : left) \
    if (ny >= kParallelNodes)
#endif
    for (int iy = 0; iy < ny; ++iy) {
      for (int ix = 0; ix < nx; ++ix) {
        const std::size_t i = ix + static_cast<std::size_t>(iy) * nx;
        if (!open[i]) continue;
        double gx, gy;
        gradient(smooth, ix, iy, dx, gx, gy);
        gx += mean.x;
        gy += mean.y;
        const double depth = settings.sea_level - bed[i];
        // Land, and water too deep for the waves to feel the bed
        const bool still = depth < kLeastDepth || depth > longest / 2.0;
        const double g = std::hypot(gx, gy);
        const double r =
            g > 0.0 ? dm::log(sigma * g / (kShorePart *
                                           std::max(depth, kLeastShoreDepth)))
                    : -std::numeric_limits<double>::infinity();
        if (still || r >= 0.0) {
          open[i] = 0;
          if (level > 0 && std::isfinite(before[i])) {
            // Between the two levels, where r would be 0
            const double w = before[i] / (before[i] - r);
            gx = (1.0 - w) * toShore.x[i] + w * gx;
            gy = (1.0 - w) * toShore.y[i] + w * gy;
          }
        } else {
          before[i] = r;
          ++left;
        }
        toShore.x[i] = gx;
        toShore.y[i] = gy;
      }
    }
    if (left == 0) break;
  }
  return true;
}

bool waveField(const Grid& bed, const Grid& roughness,
               const WaveCondition& condition,
               const WaveFieldSettings& settings, WaveFieldResult& result,
               std::string& error) {
  BedGradient toShore;
  return shoreGradient(bed, {condition}, settings, toShore, error) &&
         waveField(bed, roughness, condition, settings, toShore, result,
                   error);
}

bool waveField(const Grid& bed, const Grid& roughness,
               const WaveCondition& condition,
               const WaveFieldSettings& settings, const BedGradient& toShore,
               WaveFieldResult& result, std::string& error) {
  const int nx = static_cast<int>(bed.n_rows);
  const int ny = static_cast<int>(bed.n_cols);
  if (nx < 1 || ny < 1) {
    error = "the wave field needs a grid with nodes";
    return false;
  }
  if (roughness.n_rows != bed.n_rows || roughness.n_cols != bed.n_cols) {
    error = "the grid of the roughness differs from that of the bed";
    return false;
  }
  if (toShore.x.n_rows != bed.n_rows || toShore.x.n_cols != bed.n_cols ||
      toShore.y.n_rows != bed.n_rows || toShore.y.n_cols != bed.n_cols ||
      !validGrid(toShore.x) || !validGrid(toShore.y)) {
    error = "the gradient of the bed has another size than the bed, or holds "
            "a value that is not a number";
    return false;
  }
  if (!validGrid(bed) || !validGrid(roughness)) {
    error = "the bed or the roughness holds a value that is not a number";
    return false;
  }
  if (!(settings.cellside > 0.0) || !std::isfinite(settings.cellside) ||
      !std::isfinite(settings.sea_level)) {
    error = "the wave field needs a cell side above 0 and a sea level";
    return false;
  }
  if (!(condition.period > 0.0) || !std::isfinite(condition.period) ||
      !(condition.height >= 0.0) || !std::isfinite(condition.height) ||
      !std::isfinite(condition.azimuth)) {
    error = "a wave condition needs a period above 0, a height of at "
            "least 0 and an azimuth";
    return false;
  }

  const double dxs = settings.cellside;
  const double T = condition.period;
  const double omega = 2.0 * kPi / T;
  const double c0 = kGravity * T / (2.0 * kPi);
  const double hrms0 = condition.height / std::sqrt(2.0);
  // F0 = rho g Hrms0² c0 / 16: E0 c_g0 with c_g0 = c0 / 2
  const double f0 = kRho * kGravity * hrms0 * hrms0 * c0 / 16.0;
  const double gamma = breakerIndex(condition.height, T);
  const double tolerance = kStepTolerance * f0;
  const DepthTable table(T, gamma);
  const Piecewise<1>& broken = brokenTable();
  double dx, dy;
  waveDirection(condition.azimuth, dx, dy);

  result.energy.zeros(nx, ny);
  result.hrms.zeros(nx, ny);
  result.orbital.zeros(nx, ny);
  result.friction.zeros(nx, ny);
  result.breaking.zeros(nx, ny);
  result.bed_loss.zeros(nx, ny);
  result.dir_x.zeros(nx, ny);
  result.dir_y.zeros(nx, ny);
  result.celerity.zeros(nx, ny);
  result.normal_x.zeros(nx, ny);
  result.normal_y.zeros(nx, ny);
  result.contours.zeros(nx, ny);
  result.flux_in = result.flux_out = 0.0;

  // Contour normals, turned to the side the waves travel to
  Grid slope(nx, ny);
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const double gx = toShore.x(ix, iy), gy = toShore.y(ix, iy);
      const double g = std::hypot(gx, gy);
      double nxv = dx, nyv = dy;  // no gradient: the waves' own direction
      if (g > 0.0) {
        nxv = gx / g;
        nyv = gy / g;
        if (nxv * dx + nyv * dy < 0.0) {
          nxv = -nxv;
          nyv = -nyv;
        }
      }
      result.normal_x(ix, iy) = nxv;
      result.normal_y(ix, iy) = nyv;
      slope(ix, iy) = g;
      result.contours(ix, iy) = std::min(1.0, g / kFlatSlope);
    }
  }

  // Lines of the march
  const bool mainX = std::fabs(dx) >= std::fabs(dy);
  const int lines = mainX ? nx : ny;
  const int along = mainX ? ny : nx;
  const double dMain = mainX ? dx : dy;
  const double dAcross = mainX ? dy : dx;
  const double ds = dxs / std::fabs(dMain);
  const double width = std::fabs(dMain) * dxs;  // F * width = power per node
  // The node at position p is reached from position p + shift of the
  // previous line
  const double shift = -dAcross / std::fabs(dMain);
  const double shiftFloor = std::floor(shift);
  const long shiftCells = static_cast<long>(shiftFloor);
  const double weight = shift - shiftFloor;
  const auto nodeOf = [&](int line, int p) -> long {
    if (mainX) {
      const int ix = dx > 0.0 ? line : nx - 1 - line;
      return ix + static_cast<long>(p) * nx;
    }
    const int iy = dy > 0.0 ? line : ny - 1 - line;
    return p + static_cast<long>(iy) * nx;
  };

  std::vector<double> prevF(along, 0.0), prevH(along, 0.0);
  std::vector<char> prevDry(along, 0);
  std::vector<double> curF(along), curH(along), startF(along), goneF(along);
  std::vector<char> curDry(along), failed(along);
  Sum fluxIn, fluxOut;

  for (int line = 0; line < lines; ++line) {
    const bool first = line == 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (along >= kParallelNodes)
#endif
    for (int p = 0; p < along; ++p) {
      const long i = nodeOf(line, p);
      double h = settings.sea_level - bed[i];
      if (h < kLeastDepth) h = 0.0;  // a film: waves cannot enter it
      failed[p] = 0;
      goneF[p] = 0.0;

      // Flux and depth where the node is reached from
      double fStart = f0, hStart = h;
      if (!first) {
        const long q = p + shiftCells;
        const long a = std::min<long>(std::max<long>(q, 0), along - 1);
        const long b = std::min<long>(std::max<long>(q + 1, 0), along - 1);
        const double ha = prevDry[a] ? h : prevH[a];
        const double hb = prevDry[b] ? h : prevH[b];
        if (a == b || weight == 0.0) {
          fStart = prevF[a];
          hStart = ha;
        } else {
          fStart = (1.0 - weight) * prevF[a] + weight * prevF[b];
          hStart = (1.0 - weight) * ha + weight * hb;
        }
      }
      startF[p] = fStart;
      curH[p] = h;

      if (!(h > 0.0)) {
        // Land takes all that reaches it
        curDry[p] = 1;
        curF[p] = 0.0;
        result.breaking[i] = fStart / ds;
        result.dir_x[i] = dx;
        result.dir_y[i] = dy;
        continue;
      }
      curDry[p] = 0;

      // Angles against the contours
      const WaveAtDepth w = table.at(h);
      const double celerity = omega * h / w.kh;
      const double nxv = result.normal_x[i], nyv = result.normal_y[i];
      const double cosDot = nxv * dx + nyv * dy;
      const double sinCross = nxv * dy - nyv * dx;
      const double alpha0 = dm::atan2(sinCross, cosDot);
      const double blend = std::min(1.0, slope[i] / kFlatSlope);
      double cos0, sin0;
      turn(alpha0, cos0, sin0);
      const double alpha = std::asin(
          std::min(1.0, std::max(-1.0, sin0 * celerity / c0)));
      const double used =
          blend >= 1.0 ? alpha : alpha0 + blend * (alpha - alpha0);
      double cosUsed, sinUsed;
      turn(used, cosUsed, sinUsed);
      result.dir_x[i] = nxv * cosUsed - nyv * sinUsed;
      result.dir_y[i] = nxv * sinUsed + nyv * cosUsed;
      result.celerity[i] = celerity;

      if (!(cosUsed > 0.0)) {
        // No part toward the shore: the energy leaves the field here
        curF[p] = 0.0;
        goneF[p] = fStart;
        result.friction[i] = swartFriction(0.0, T, roughness[i]);
        continue;
      }

      // Losses along the increment
      double fNode = fStart, lostBreaking = 0.0;
      if (!first && fStart > 0.0) {
        const Increment inc{table, broken, T, cos0, cosUsed, roughness[i],
                            settings.bed_friction, hStart, h, ds, w};
        if (!inc.passes(fStart) &&
            !inc.integrate(fStart, tolerance, fNode, lostBreaking)) {
          failed[p] = 1;
          continue;
        }
      }

      // Limit to H_m at the node
      double energy = fNode * cos0 * w.per_cg / cosUsed;
      double hrms = std::sqrt(8.0 * energy / (kRho * kGravity));  // E = rho g H² / 8
      const double hm = w.largest;
      if (hrms > hm) {
        hrms = hm;
        energy = kRho * kGravity * hm * hm / 8.0;  // E = rho g H² / 8
        const double most = energy * cosUsed / (w.per_cg * cos0);
        lostBreaking += std::max(0.0, fNode - most);
        fNode = std::min(fNode, most);
      }
      curF[p] = fNode;

      const double total = (fStart - fNode) / ds;
      const double db = std::max(0.0, lostBreaking / ds);
      const double df =
          settings.bed_friction ? std::max(0.0, total - db) : 0.0;
      const double ub = 0.5 * omega * hrms * w.per_sinh;
      result.energy[i] = energy;
      result.hrms[i] = hrms;
      result.orbital[i] = ub;
      result.friction[i] = swartFriction(ub, T, roughness[i]);
      result.breaking[i] = db;
      result.bed_loss[i] = df;
    }

    for (int p = 0; p < along; ++p) {
      if (failed[p]) {
        const long i = nodeOf(line, p);
        error = "the losses of the waves could not be integrated at node (" +
                std::to_string(i % nx) + ", " + std::to_string(i / nx) + ")";
        return false;
      }
    }

    // Fluxes over the edges, in the order of the nodes
    if (first) {
      for (int p = 0; p < along; ++p) fluxIn.add(startF[p] * width);
    } else {
      Sum previous, start;
      for (int p = 0; p < along; ++p) {
        previous.add(prevF[p]);
        start.add(startF[p]);
      }
      const double side = start.value() - previous.value();
      if (side > 0.0) fluxIn.add(side * width); else fluxOut.add(-side * width);
    }
    for (int p = 0; p < along; ++p) {
      if (goneF[p] > 0.0) fluxOut.add(goneF[p] * width);
    }
    prevF.swap(curF);
    prevH.swap(curH);
    prevDry.swap(curDry);
  }
  for (int p = 0; p < along; ++p) fluxOut.add(prevF[p] * width);
  result.flux_in = fluxIn.value();
  result.flux_out = fluxOut.value();
  return true;
}

// Maps -------------------------------------------------------------------

void waveMaps(const std::vector<WaveCondition>& conditions,
              const std::vector<WaveFieldResult>& fields, WaveMaps& maps) {
  if (fields.empty()) return;
  const arma::uword nx = fields[0].hrms.n_rows, ny = fields[0].hrms.n_cols;
  maps.energy.zeros(nx, ny);
  maps.energy_x.zeros(nx, ny);
  maps.energy_y.zeros(nx, ny);
  maps.height.zeros(nx, ny);
  maps.orbital.zeros(nx, ny);
  const std::size_t count = std::min(conditions.size(), fields.size());
  for (std::size_t c = 0; c < count; ++c) {
    const double tau = conditions[c].share;
    const WaveFieldResult& f = fields[c];
    for (arma::uword i = 0; i < nx * ny; ++i) {
      const double loss = f.breaking[i] + f.bed_loss[i];
      const double hs2 = 2.0 * f.hrms[i] * f.hrms[i];  // Hs = √2 Hrms
      maps.energy[i] += tau * loss;
      maps.energy_x[i] += tau * loss * f.dir_x[i];
      maps.energy_y[i] += tau * loss * f.dir_y[i];
      maps.height[i] += tau * hs2;
      maps.orbital[i] += tau * f.orbital[i] * f.orbital[i];
    }
  }
  maps.height = arma::sqrt(maps.height);
  maps.orbital = arma::sqrt(maps.orbital);
}

}  // namespace stdsa
