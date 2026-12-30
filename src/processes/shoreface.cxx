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
    The balanced shoreface.

    Faces. Between nodes i and j, at distance dx along the unit vector
    n_ij, the drive of class k is

        G = (z_i - z_j) / dx + s_k(h_f) e_f . n_ij,

    with h_f = sea - (z_i + z_j) / 2 and e_f the mean of the directions of
    the two nodes (of one alone if the other has none). If G > 0 the class
    leaves i, else it leaves j; it carries tau K_k G p_k over the face from
    the node it leaves (tau = dt / dx: a flux per width over a time, spread
    over the cell), K_k and p_k = a_k / L of that node. Nothing is carried
    onto a node that is at the sea level or above it.

    Nodes. With dz = z - z0 the change of the height, in_k and out_k the
    sums over the faces, and the active layer always full,

        dz = sum_k (in_k - out_k),
        a_k = a0_k + in_k - out_k - a_k dz / L   (dz > 0: buried)
                                 + B_k(-dz)      (dz < 0: taken from below),

    B_k(e) the volume of the class in the top e metres under the active
    layer, layer by layer and then the rock, as Strata::exchange takes them
    (the active layer): out_k = c_k F'_k with F' the fractions at the end. The
    shares then sum to 1 by themselves.

    Bare rock counts with the shares of its grains (p_k is a share of the
    surface), so rock that the active layer reaches is broken to loose
    grains before the exchange: the classes that the waves do not take stay
    as a lag.

    K_k is taken at the start of the increment, s_k, h and p_k at its end.
    K does not need to be implicit for stability: it multiplies G, which is
    0 at the balance. With K at the end the equations have several roots
    where K rises fast with depth (ponds of 0.1 to 1 m), and Newton did
    not find one of them. What it adds to the error is of first order in
    dt, as the rest is, and the control of the increments sees it.

    A wet node cannot rise above the sea: it takes the part lambda of its
    inflows, and its feeders keep the rest (what is left goes
    back to where it came from). z <= sea, lambda <= 1, and one of the two
    holds as an equality; that is one equation, phi(sea - z, 1 - lambda)
    = 0 with phi(a, b) = a + b - sqrt(a^2 + b^2) (Fischer 1992). A node
    without inflow still has an equation for lambda then. Nodes at the sea
    or above it at the start do not change.

    Unknowns of a node: z, lambda, and a_k of each class that occurs in the
    bed but one, which fills the active layer up. The equation of z and
    lambda has no neighbours, so one of the two is taken out before the
    linear system is solved: its blocks have one row per class.

    Newton's method with the exact Jacobian; phi has a kink at (0, 0), where
    one element of its generalised derivative is used (a semismooth Newton
    method, Qi and Sun 1993). It works only where balances are open: after
    the first iteration that is a small part of the bed (an active set).
    The open nodes and a margin around them make patches that do not touch.
    Each patch is a linear system of its own, with the nodes around it held,
    and its step is halved while its equations get worse. The balances of
    the patches and of the nodes next to them are then found again, until no
    balance of the bed is open; the margin grows if that goes slowly. So the
    end is the same as if all nodes were solved together: every node balances
    to the same limit.

    The linear systems are solved by BiCGSTAB (van der Vorst 1992) to a
    relative residual of 1e-3 (an inexact Newton step), with the block
    ILU(0) of the five-point matrix as the preconditioner (Saad 2003,
    section 10.3), within strips of rows where a patch is large; on one row
    of nodes that factorisation is exact. The preconditioner is put on both
    sides, which by Eisenstat's (1981) trick costs about as much as the
    matrix alone.

    Newton begins at the state that the rates of the solves before lead to:
    the whole increment by a straight line in time through the rates of the
    last two halves, the first half at the mean of the rate at its start and
    that of the whole increment, the second half at that of the whole one.
    After a rejected attempt its two solves from the same start give the
    rates of the next, shorter one.

    Sources. When a class has several sources, the share of each in the
    active layer is found from the same balance with the converged faces. A
    node needs only the shares of the nodes that give to it, so the nodes
    are taken in the order of the flow; what lies in a ring of the flow, or
    behind one, is a linear system. The class volumes are then split by the
    shares.

    Commit. The balances leave an error of up to 1e-7 m, and a node may be
    asked for a little more of a scarce type than its column has. It then
    gives what it has, and the nodes that it gives to get less. The rock
    that the active layer reaches is broken to loose grains. Then the
    planned inflow of every type is given to Strata::exchangeTo with the
    planned change of height; where the outflow that the exchange gave
    differs from the planned one, the difference is settled on the node or
    taken from it. Every volume that leaves a node so reaches another one.

    Increments: one increment against two halves from the
    same state, accepted if heights and shares differ by at most their
    tolerances; the halves are kept.

    Threads: every value of a node or a face comes from the same operations
    in the same order whatever the thread, and the loops over nodes run in
    parallel where there are many. The preconditioner runs strip by strip;
    the strips have a fixed number of rows. The sums over nodes, the choice
    of the patches and the commit run on one thread.
\*---------------------------------------------------------------------------*/

#include "processes/shoreface.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace stdsa {

namespace {



// Dean's A = 0.067 W^0.44, W in cm/s (Dean 1987, as given by Bosboom and
// Stive, Coastal Dynamics, section 7.2)
const double kDeanCoefficient = 0.067;
const double kDeanExponent = 0.44;
const double kCentimetresPerMetre = 100.0;

// Below this depth the slope at this depth is used
const double kDeanShallowest = 0.25;

// Slope of Dean's profile: d/dy (A y^(2/3)) = (2/3) A^(3/2) h^(-1/2)
const double kDeanSlopeFactor = 2.0 / 3.0;
const double kDeanSlopePower = 1.5;

// Newton iterations of one solve before the increment is made shorter
const int kMaxNewton = 30;

// BiCGSTAB ends at this residual relative to its right-hand side: an
// inexact Newton step (Dembo, Eisenstat and Steihaug 1982). It only sets the
// speed: Newton ends on the balances themselves. Measured on the beds 20, 22
// and 57: 1e-4 to 1e-2 cost the same within 10 %
const double kLinearTolerance = 1.0e-3;

// It also ends, at the latest, at this part of an open balance relative to
// the worst balance of the patch: what is left is then closed. Never
// earlier than at a tenth of the right-hand side, since a step that solves
// less hardly closes anything. Measured on the beds 20 and 49: 0.1 and 0.3
// cost the same, a quarter to a third fewer iterations than without
const double kLinearPart = 0.1;
const double kLoosest = 0.1;

// BiCGSTAB of the shares of the sources ends at this residual relative to
// its right-hand side: the split is linear and is given to the layers as
// it is, so it is solved to rounding
const double kSourceTolerance = 1.0e-13;

// Weight of the balances of the height and of the sea against those of the
// classes: the limit of the heights is 0.1 m, that of the shares 0.1, which
// is 0.01 m of the active layer of 0.1 m
const double kHeightPart = 0.1;

// A balance is open above this error, m: 1e-6 of the active layer of 0.1 m,
// and with kHeightPart 1e-6 m of height (heights and shares to 1e-6). With
// 1e-6 m a beach turned by 180 degrees differs by more than 1e-6 m
const double kOpen = 1.0e-7;

// The same for the whole increment, which only serves the error of the
// halves: a thousandth of the limits of 0.1 m of height (1e-4 m with
// kHeightPart) and 0.1 of a share (0.01 m). With 1e-4 m what is left open
// changes the lengths of the increments: the heights then depend on the
// direction of the beach (2e-5 m) and on the number of sources (4e-3 m)
const double kOpenWhole = 1.0e-5;

// A type of which a node keeps less than this is checked against what its
// column has, m: well above the error of a balance (kOpen)
const double kScarce = 1.0e-5;

// With an open node go the nodes next to it whose error is above this part
// of the limit, and those next to them, and so on, and then this many more
// around them. Without them Newton moves small errors from patch to patch:
// with one ring only the beds 57 and 22 took 1.2 and 1.5 times the
// iterations
const double kNearlyOpen = 0.1;
const long kMargin = 2;

// Below this error the equations are close to straight, m: Newton steps are
// not cut there, since cut steps only creep (measured on the beds 22 and 57:
// 1e-5 to 1e-3 cost the same). It must be above kOpenWhole, or it has no
// effect in the solve of the whole increment
const double kNear = 1.0e-4;

// Below kNear a full step leaves next to nothing in a patch, so an error
// that falls by less than this factor comes from the held nodes around it:
// in long increments a balance depends on nodes far away, and small patches
// hand the error to each other. The margin is then doubled, in the end up to
// the whole bed (0.25 and 0.5 cost the same)
const double kSlow = 0.5;

// Most by which the guess of an increment looks ahead, in units of the time
// between the two rates that it goes by: a straight line does not hold
// further (without a limit a sixth more iterations on bed 57)
const double kFarthest = 2.0;

// Checks per node of the scarce types before a plan is taken as it is
const std::size_t kMostChecks = 100;

// Smallest part of a Newton step that is taken: the step still gets on
// where the equations are worst, at the sea and where a class turns round
const double kLeastPart = 0.125;

// Least size of the derivative of the Fischer-Burmeister equation by
// lambda, m: it is 0 for a node held at the sea, and lambda then has no
// equation at all when nothing flows in (a zero pivot). It changes the
// matrix only, not the solution, and must be small against the inflows
// that matter, which are above kSeaReach
const double kLeastByLambda = 1.0e-9;

// A node this close below the sea at the start of an increment is full, m:
// Newton does not know heights better (kHeightPart)
const double kSeaReach = 1.0e-6;

// A Newton step makes a node deeper by at most this part of its depth and
// this much more, m: no solution of an increment is near the depths that
// single iterates reached without it (-455 m in a pond of 0.2 m, measured
// on example 05)
const double kDeepening = 0.5;
const double kDeepeningMore = 0.1;

// Iterations of BiCGSTAB before the increment is shortened; the solves of
// the real beds that converge take about 10
const int kMaxLinear = 200;

// Factors of the next increment: dt min(2, max(0.2, 0.8 tol / e)). The
// first two are those of the slope dispersion. 0.8 rejects fewer attempts
// than the 0.9 used there (about a tenth less work on the beds 22 and 57).
// The error is taken to grow as dt and not as dt^2: near the limits it
// does (measured on example 05: 0.0096 of a share at 3e-4 ka, 0.034 at
// 1e-3 and 0.097 at 3e-3)
const double kGrowth = 2.0;
const double kShrink = 0.2;
const double kSafety = 0.8;

// Attempts of one call before it gives up (as slope dispersion)
const int kMaxAttempts = 100000;

// A rest of the span shorter than this part of it joins the increment
// before it
const double kSliver = 1.0e-9;

// A node held at the sea is set to the sea if the commit leaves it this
// close to it (m): rounding of the column, which would otherwise make it
// wet in the next increment
const double kSeaSnap = 1.0e-9;

// Smallest number of nodes worth a parallel loop: below it the threads
// cost more than they save (measured: a strip of 4 x 160 nodes ran 20
// times slower on 18 threads than on one)
const long kParallelNodes = 4096;

// Rows of one strip of the preconditioner: its factorisation is within
// strips, which are then independent and are worked on in parallel; a
// fixed size, so that the result does not depend on the threads. Fewer
// rows lose more of the coupling across rows, more leave fewer strips than
// cores (measured on 160 x 100: 4, 10 and 25 rows cost within 5 %)
const int kStripRows = 25;

// Largest block (unknowns of a node) the preconditioner holds on the stack
const int kMostBlock = 16;

// Kinds of node: at the sea or above it at the start, or below it
enum Kind : char { kLand = 0, kWet = 1 };

// How a solve ended
enum Outcome { kSolved = 0, kPivot, kNewton, kLinear };

/// Inverse of a dense b × b matrix by Gauss-Jordan with partial pivoting;
/// false if singular. Blocks are stored by columns, as all blocks here: the
/// element of row r and column c is m[c * b + r]
inline bool invert(int b, const double* m, double* inv, double* work) {
  std::copy(m, m + b * b, work);
  for (int c = 0; c < b; ++c)
    for (int r = 0; r < b; ++r) inv[c * b + r] = r == c ? 1.0 : 0.0;
  for (int c = 0; c < b; ++c) {
    int p = c;
    for (int r = c + 1; r < b; ++r)
      if (std::fabs(work[c * b + r]) > std::fabs(work[c * b + p])) p = r;
    if (!(std::fabs(work[c * b + p]) > 0.0)) return false;
    if (p != c) {
      for (int k = 0; k < b; ++k) {
        std::swap(work[k * b + c], work[k * b + p]);
        std::swap(inv[k * b + c], inv[k * b + p]);
      }
    }
    const double d = work[c * b + c];
    for (int k = 0; k < b; ++k) {
      work[k * b + c] /= d;
      inv[k * b + c] /= d;
    }
    for (int r = 0; r < b; ++r) {
      if (r == c) continue;
      const double f = work[c * b + r];
      if (f == 0.0) continue;
      for (int k = 0; k < b; ++k) {
        work[k * b + r] -= f * work[k * b + c];
        inv[k * b + r] -= f * inv[k * b + c];
      }
    }
  }
  return true;
}

/// y += M x for a b × b block
inline void blockAdd(int b, const double* m, const double* x, double* y) {
  for (int c = 0; c < b; ++c)
    for (int r = 0; r < b; ++r) y[r] += m[c * b + r] * x[c];
}

/// y -= M x for a b × b block
inline void blockSubtract(int b, const double* m, const double* x,
                          double* y) {
  for (int c = 0; c < b; ++c)
    for (int r = 0; r < b; ++r) y[r] -= m[c * b + r] * x[c];
}

/// A linear system of b x b blocks on a patch: some nodes of the grid, each
/// coupled to those of its four neighbours that are in the patch. Solved by
/// BiCGSTAB with the block ILU(0) of the patch, both within strips of rows
class PatchSystem {
public:
  /// The patch of `nodes` (ascending). place[i] has to be the index of
  /// node i in `nodes`, and -1 for all nodes outside
  void take(const long* nodes, long count, int nx, int ny,
            const std::vector<int>& place, int b) {
    b_ = b;
    m_ = count;
    const long bb = static_cast<long>(b) * b;
    blocks_.assign(5 * bb * m_, 0.0);
    rhs_.assign(m_ * b, 0.0);
    next_.resize(4 * m_);
    strips_.clear();
    int strip = -1;
    for (long l = 0; l < m_; ++l) {
      const long i = nodes[l];
      const int ix = static_cast<int>(i % nx), iy = static_cast<int>(i / nx);
      next_[4 * l] = ix > 0 ? place[i - 1] : -1;
      next_[4 * l + 1] = ix + 1 < nx ? place[i + 1] : -1;
      next_[4 * l + 2] = iy > 0 ? place[i - nx] : -1;
      next_[4 * l + 3] = iy + 1 < ny ? place[i + nx] : -1;
      // Only a patch that is worth several threads is cut into strips
      const int s = m_ >= kParallelNodes ? iy / kStripRows : 0;
      if (s != strip) strips_.push_back(l);
      strip = s;
    }
    strips_.push_back(m_);
  }

  long count() const { return m_; }

  /// Blocks of the row of node l, by columns: its own, then west, east,
  /// south, north
  double* row(long l) { return &blocks_[5 * l * b_ * b_]; }
  double* rhs(long l) { return &rhs_[l * b_]; }

  /// Solves to a residual of `tolerance` of the right-hand side, both with
  /// the preconditioner applied. The blocks and the right-hand side are
  /// lost. Returns the iterations, -1 if BiCGSTAB fails, or -2 if a pivot
  /// is singular
  int solve(std::vector<double>& x, double tolerance) {
    switch (b_) {
      case 1: return solveFor<1>(x, tolerance);
      case 2: return solveFor<2>(x, tolerance);
      case 3: return solveFor<3>(x, tolerance);
      case 4: return solveFor<4>(x, tolerance);
      case 5: return solveFor<5>(x, tolerance);
      default: return solveFor<0>(x, tolerance);
    }
  }

private:
  /// Each strip of the patch, on several threads if the patch is large
  template <class F>
  void forStrips(F&& f) {
    const int strips = static_cast<int>(strips_.size()) - 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if (strips > 1)
#endif
    for (int s = 0; s < strips; ++s) f(strips_[s], strips_[s + 1]);
  }

  /// Sum of a_q c_q in four parts, the same with any compiler
  static double dot(const std::vector<double>& a,
                    const std::vector<double>& c) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    const std::size_t n = a.size();
    std::size_t q = 0;
    for (; q + 4 <= n; q += 4) {
      s0 += a[q] * c[q];
      s1 += a[q + 1] * c[q + 1];
      s2 += a[q + 2] * c[q + 2];
      s3 += a[q + 3] * c[q + 3];
    }
    for (; q < n; ++q) s0 += a[q] * c[q];
    return (s0 + s1) + (s2 + s3);
  }

  /// The ILU(0): on five points only the diagonal blocks change,
  /// D'_i = D_i - W_i D'_w^-1 E_w - S_i D'_s^-1 N_s, within the strips. The
  /// rows and the right-hand side are multiplied by D'^-1
  template <int B>
  bool factor() {
    const int b = B > 0 ? B : b_;
    const long bb = static_cast<long>(b) * b;
    std::vector<char> good(strips_.size(), 1);
    forStrips([&](long first, long last) {
      double d[kMostBlock * kMostBlock], inverse[kMostBlock * kMostBlock],
          t[kMostBlock * kMostBlock];
      for (long l = first; l < last; ++l) {
        double* a = &blocks_[5 * l * bb];
        std::copy(a, a + bb, d);
        const int w = next_[4 * l], s = next_[4 * l + 2];
        if (w >= 0) subtractProduct(b, a + bb, &blocks_[(5L * w + 2) * bb], d);
        if (s >= first)
          subtractProduct(b, a + 3 * bb, &blocks_[(5L * s + 4) * bb], d);
        if (!invert(b, d, inverse, t)) {
          good[std::upper_bound(strips_.begin(), strips_.end(), l) -
               strips_.begin() - 1] = 0;
          return;
        }
        for (int side = 0; side < 5; ++side) {
          double* m = a + side * bb;
          std::copy(m, m + bb, t);
          for (int q = 0; q < bb; ++q) m[q] = 0.0;
          for (int c = 0; c < b; ++c)
            blockAdd(b, inverse, t + c * b, m + c * b);
        }
        // The own block is used as D'^-1 D - 2 only (see apply)
        for (int r = 0; r < b; ++r) a[r * b + r] -= 2.0;
        double* h = &rhs_[l * b];
        std::copy(h, h + b, t);
        for (int c = 0; c < b; ++c) h[c] = 0.0;
        blockAdd(b, inverse, t, h);
      }
    });
    for (char g : good)
      if (!g) return false;
    return true;
  }

  /// d -= A C
  static void subtractProduct(int b, const double* a, const double* c,
                              double* d) {
    for (int k = 0; k < b; ++k) blockSubtract(b, a, c + k * b, d + k * b);
  }

  /// y = (1 + U)^-1 y, U the east and north blocks within the strips
  template <int B>
  void back(std::vector<double>& y) {
    const int b = B > 0 ? B : b_;
    const long bb = static_cast<long>(b) * b;
    forStrips([&](long first, long last) {
      for (long l = last - 1; l >= first; --l) {
        const double* a = &blocks_[5 * l * bb];
        const int e = next_[4 * l + 1], n = next_[4 * l + 3];
        double t[kMostBlock];
        for (int c = 0; c < b; ++c) t[c] = y[l * b + c];
        if (e >= 0)
          blockSubtract(b, a + 2 * bb, &y[e * static_cast<long>(b)], t);
        if (n >= 0 && n < last)
          blockSubtract(b, a + 4 * bb, &y[n * static_cast<long>(b)], t);
        for (int c = 0; c < b; ++c) y[l * b + c] = t[c];
      }
    });
  }

  /// y = (1 + L)^-1 y, L the west and south blocks within the strips
  template <int B>
  void forward(std::vector<double>& y) {
    const int b = B > 0 ? B : b_;
    const long bb = static_cast<long>(b) * b;
    forStrips([&](long first, long last) {
      for (long l = first; l < last; ++l) {
        const double* a = &blocks_[5 * l * bb];
        const int w = next_[4 * l], s = next_[4 * l + 2];
        double t[kMostBlock];
        for (int c = 0; c < b; ++c) t[c] = y[l * b + c];
        if (w >= 0) blockSubtract(b, a + bb, &y[w * static_cast<long>(b)], t);
        if (s >= first)
          blockSubtract(b, a + 3 * bb, &y[s * static_cast<long>(b)], t);
        for (int c = 0; c < b; ++c) y[l * b + c] = t[c];
      }
    });
  }

  /// y = (1 + L)^-1 A (1 + U)^-1 v by Eisenstat's (1981) trick: with
  /// t = (1 + U)^-1 v and A = (1 + L) + (1 + U) + (D - 2) + R, where R are
  /// the blocks between strips, y = t + (1 + L)^-1 (v + (D - 2) t + R t)
  template <int B>
  void apply(const std::vector<double>& v, std::vector<double>& y) {
    const int b = B > 0 ? B : b_;
    const long bb = static_cast<long>(b) * b;
    back_ = v;
    back<B>(back_);
    forStrips([&](long first, long last) {
      for (long l = first; l < last; ++l) {
        const double* a = &blocks_[5 * l * bb];
        const int w = next_[4 * l], s = next_[4 * l + 2], n = next_[4 * l + 3];
        double t[kMostBlock];
        for (int c = 0; c < b; ++c) t[c] = v[l * b + c];
        blockAdd(b, a, &back_[l * b], t);
        if (n >= last)
          blockAdd(b, a + 4 * bb, &back_[n * static_cast<long>(b)], t);
        // The row of 1 + L; the south block of another strip belongs to R
        if (w >= 0) blockSubtract(b, a + bb, &y[w * static_cast<long>(b)], t);
        if (s >= first)
          blockSubtract(b, a + 3 * bb, &y[s * static_cast<long>(b)], t);
        else if (s >= 0)
          blockAdd(b, a + 3 * bb, &back_[s * static_cast<long>(b)], t);
        for (int c = 0; c < b; ++c) y[l * b + c] = t[c];
      }
    });
    for (std::size_t q = 0; q < y.size(); ++q) y[q] += back_[q];
  }

  template <int B>
  int solveFor(std::vector<double>& x, double tolerance) {
    const std::size_t size = rhs_.size();
    x.assign(size, 0.0);
    if (!factor<B>()) return -2;
    forward<B>(rhs_);
    const double norm = std::sqrt(dot(rhs_, rhs_));
    if (!(norm > 0.0)) return 0;
    r_ = rhs_;
    p_.assign(size, 0.0);
    v_.assign(size, 0.0);
    t_.assign(size, 0.0);
    double rho = 1.0, alpha = 1.0, omega = 1.0;
    for (int it = 1; it <= kMaxLinear; ++it) {
      const double rhoNew = dot(rhs_, r_);
      if (!(std::fabs(rhoNew) > 0.0)) return -1;
      const double beta = (rhoNew / rho) * (alpha / omega);
      rho = rhoNew;
      for (std::size_t q = 0; q < size; ++q)
        p_[q] = r_[q] + beta * (p_[q] - omega * v_[q]);
      apply<B>(p_, v_);
      const double rv = dot(rhs_, v_);
      if (!(std::fabs(rv) > 0.0)) return -1;
      alpha = rho / rv;
      for (std::size_t q = 0; q < size; ++q) r_[q] -= alpha * v_[q];
      if (std::sqrt(dot(r_, r_)) <= tolerance * norm) {
        for (std::size_t q = 0; q < size; ++q) x[q] += alpha * p_[q];
        back<B>(x);
        return it;
      }
      apply<B>(r_, t_);
      const double tt = dot(t_, t_);
      if (!(tt > 0.0)) return -1;
      omega = dot(t_, r_) / tt;
      for (std::size_t q = 0; q < size; ++q) {
        x[q] += alpha * p_[q] + omega * r_[q];
        r_[q] -= omega * t_[q];
      }
      const double rn = std::sqrt(dot(r_, r_));
      if (!std::isfinite(rn)) return -1;
      if (rn <= tolerance * norm) {
        back<B>(x);
        return it;
      }
      if (!(std::fabs(omega) > 0.0)) return -1;
    }
    return -1;
  }

  int b_ = 1;
  long m_ = 0;
  std::vector<double> blocks_, rhs_;
  std::vector<int> next_;     // west, east, south, north in the patch, or -1
  std::vector<long> strips_;  // first node of each strip, and the end
  std::vector<double> r_, p_, v_, t_, back_;
};

/// The arrays of a Strata, in the order Strata::visit gives them: rock
/// fractions, rock lost, the active layer, then per layer its volumes below
/// the active layer and its shares
struct Arrays {
  const double* rock = nullptr;
  const double* active = nullptr;
  std::vector<const double*> layers;  // volumes, the lowest first
  std::vector<const double*> shares;  // of each layer

  explicit Arrays(const Strata& strata) {
    int count = 0;
    strata.visit([&](const void* data, size_t) {
      const double* p = static_cast<const double*>(data);
      if (count == 0) rock = p;
      else if (count == 2) active = p;
      else if (count > 2) (count % 2 == 1 ? layers : shares).push_back(p);
      ++count;
    });
  }
};

/// The layers of each node that can have grains under the active layer while
/// the shoreface works: those that have some, those that the active layer
/// reaches into, and the newest, as nothing else is added to or mixed. Found
/// once, since a bed of many steps has many layers, most of them empty
struct Columns {
  std::vector<long> first;  // layers of node i: first[i] to first[i + 1] - 1
  std::vector<int> layer;   // place in Arrays::layers, the highest first

  explicit Columns(const Strata& strata) {
    const long n = static_cast<long>(strata.nx()) * strata.ny();
    const int types = strata.types();
    const Arrays arrays(strata);
    const int newest = static_cast<int>(arrays.layers.size()) - 1;
    for (long i = 0; i < n; ++i) {
      first.push_back(static_cast<long>(layer.size()));
      for (int q = newest; q >= 0; --q) {
        const double* v = arrays.layers[q] + i * types;
        if (q == newest || arrays.shares[q][i] > 0.0 ||
            std::any_of(v, v + types, [](double x) { return x > 0.0; }))
          layer.push_back(q);
      }
    }
    first.push_back(static_cast<long>(layer.size()));
  }
};

/// The state of the active layers at the start of a solve, read from Strata
struct Start {
  std::vector<double> z;       // heights
  std::vector<double> active;  // types per node, m (surface fractions × L)
  std::vector<double> a;       // the same per class that occurs
  std::vector<char> kind;      // kLand or kWet
  std::vector<long> wet;       // the nodes below the sea, ascending
  // The layers under the active layer of node i, from the top down, that
  // have grains: segments first[i] to first[i + 1] - 1, each with its
  // thickness and its fractions per type. Below them lies the rock.
  std::vector<long> first;
  std::vector<double> thickness, fractions;
  std::vector<int> layer;  // its place in Arrays::layers
  // K of each class that occurs, 0 on dry ground
  std::vector<double> diffusivity, all;  // all: room for K of all classes
  const Strata* strata = nullptr;

  /// Volume of type t in the top e metres under the active layer; and in
  /// `at` the fraction of the type at depth e
  double taken(long i, double e, int t, int types, double& at) const {
    double total = 0.0;
    for (long q = first[i]; q < first[i + 1]; ++q) {
      const double f = fractions[q * types + t];
      at = f;
      if (e <= thickness[q]) return total + f * e;
      total += f * thickness[q];
      e -= thickness[q];
    }
    at = strata->rock(i)[t];
    return total + at * e;
  }
};

/// Reads the state of the bed at `time`, for the solves that begin at it.
/// `present`: the classes that occur
void readStart(const Grid& top, const Strata& strata, const Columns& columns,
               const std::vector<int>& present, double sea, double time,
               const DiffusivityAt& diffusivity, Start& s) {
  const long n = static_cast<long>(top.n_elem);
  const int types = strata.types();
  const double depth = strata.activeDepth();
  const Arrays arrays(strata);
  s.z.assign(top.begin(), top.end());
  s.active.assign(n * types, 0.0);
  s.first.assign(n + 1, 0);
  s.thickness.clear();
  s.fractions.clear();
  s.layer.clear();
  s.strata = &strata;
  s.kind.assign(n, kWet);
  const int classes = strata.classes(), sources = strata.sources();
  const long b = static_cast<long>(present.size());
  s.a.assign(n * b, 0.0);
  s.wet.clear();
  for (long i = 0; i < n; ++i) {
    if (!(top[i] < sea - kSeaReach)) s.kind[i] = kLand;
    else s.wet.push_back(i);
    // Active layer: its grains, and bare rock for what it lacks of L
    const double* active = arrays.active + i * types;
    const double* rock = strata.rock(i);
    double height = 0.0;
    for (int t = 0; t < types; ++t) height += active[t];
    const double bare = std::max(0.0, depth - height);
    for (int t = 0; t < types; ++t)
      s.active[i * types + t] = active[t] + rock[t] * bare;
    for (long m = 0; m < b; ++m)
      for (int t = present[m] * sources; t < (present[m] + 1) * sources; ++t)
        s.a[i * b + m] += s.active[i * types + t];
    // Below: the layers with grains under the active layer, the highest
    // first, as Strata::exchange takes them
    s.first[i] = static_cast<long>(s.thickness.size());
    for (long q = columns.first[i]; q < columns.first[i + 1]; ++q) {
      const int layer = columns.layer[q];
      const double* v = arrays.layers[layer] + i * types;
      double sum = 0.0;
      for (int t = 0; t < types; ++t) sum += v[t];
      if (!(sum > 0.0)) continue;
      s.thickness.push_back(sum);
      s.layer.push_back(layer);
      for (int t = 0; t < types; ++t) s.fractions.push_back(v[t] / sum);
    }
  }
  s.first[n] = static_cast<long>(s.thickness.size());
  s.all.resize(n * classes);
  diffusivity(time, top, s.all.data());
  s.diffusivity.assign(n * b, 0.0);
  for (long i : s.wet)
    for (long m = 0; m < b; ++m)
      s.diffusivity[i * b + m] = s.all[i * classes + present[m]];
}

/// Heights, lambdas and class volumes of the active layer of all nodes
struct State {
  std::vector<double> z, lambda, a;  // a: classes that occur per node
};

/// What stays the same in one call of the shoreface
struct Law {
  int nx = 0, ny = 0;
  long n = 0;
  int classes = 0, sources = 0, types = 0;
  double dx = 0.0, sea = 0.0, depth = 0.0;
  std::vector<int> present;  // the classes that occur in the bed
  std::vector<int> place;    // of each class in `present`
  // Per node and class that occurs: s_k (at a depth of 1 m) times e_f . n on
  // the face to the east (first) and to the north (second) neighbour
  std::vector<double> drive[2];
};

/// Mean direction of two nodes along one axis, or that of the only one
/// that has a direction
double faceDirection(const ShoreDirection& d, bool alongX, std::size_t p,
                     std::size_t q) {
  const std::vector<double>& v = alongX ? d.x : d.y;
  const bool hasP = d.x[p] != 0.0 || d.y[p] != 0.0;
  const bool hasQ = d.x[q] != 0.0 || d.y[q] != 0.0;
  if (hasP && hasQ) return 0.5 * (v[p] + v[q]);
  return hasP ? v[p] : hasQ ? v[q] : 0.0;
}

/// One implicit increment of the classes: Newton on (z, lambda, a_k)
class Increment {
public:
  explicit Increment(const Law& law)
      : law_(law), b_(static_cast<int>(law.present.size())),
        perCell_(1.0 / law.dx), perDepth_(1.0 / law.depth) {
    const long n = law.n;
    res_.assign(n * b_, 0.0);
    for (auto* v : {&bound_, &zy_, &zc_, &ly_, &lc_, &size_, &before_, &part_})
      v->assign(n, 0.0);
    face_.assign(2 * n * b_, 0.0);
    root_.assign(2 * n, 0.0);
    phi_.assign(2 * n * b_, 0.0);
    place_.assign(n, -1);
    seen_.assign(n, 0);
    found_.assign(n, 0);
  }

  /// Solves from `start` over dt with the K of `start`, Newton beginning at
  /// `guess`
  Outcome solve(const Start& start, double dt, const State& guess,
                double open, ShorefaceReport& report) {
    open_ = open;
    start_ = &start;
    tau_ = dt / law_.dx;
    u_ = guess;
    for (long i = 0; i < law_.n; ++i) {
      if (!land(i)) {
        u_.z[i] = std::min(law_.sea, u_.z[i]);
        u_.lambda[i] = std::min(1.0, std::max(0.0, u_.lambda[i]));
        fillLayer(i);
        continue;
      }
      u_.z[i] = start.z[i];
      u_.lambda[i] = 0.0;
      for (int m = 0; m < b_; ++m) {
        u_.a[i * b_ + m] = start.a[i * b_ + m];
        // Nothing leaves a dry node (K = 0) or reaches it (lambda = 0)
        for (long side : {0L, law_.n})
          face_[(side + i) * b_ + m] = phi_[(side + i) * b_ + m] = 0.0;
      }
    }
    std::fill(part_.begin(), part_.end(), 1.0);
    look_ = start.wet;
    balance(look_);
    before_ = size_;
    margin_ = kMargin;
    double before = 0.0;  // largest error of the last iteration
    for (int it = 0; it < kMaxNewton; ++it) {
      double worst = 0.0;
      for (long i : look_) worst = std::max(worst, size_[i]);
      if (it > 0 && worst <= kNear && worst > kSlow * before)
        margin_ = std::min(2 * margin_, law_.n);
      before = worst;
      choose();
      if (patch_.empty()) return kSolved;
      ++report.newton;
      report.work += static_cast<long>(patch_.size());
      for (std::size_t c = 0; c + 1 < parts_.size(); ++c) {
        const Outcome o = improve(&patch_[parts_[c]], parts_[c + 1] - parts_[c],
                                  report.linear);
        if (o != kSolved) return o;
      }
      // The balances that the patches have changed: theirs and those of
      // their neighbours
      look_.clear();
      for (long i : patch_) {
        add(i, look_);
        eachNeighbour(i, [&](long j) { add(j, look_); });
      }
      for (long i : look_) seen_[i] = 0;
      ascending(look_);
      balance(look_);
    }
    return kNewton;
  }

  const State& state() const { return u_; }
  double height(long i) const { return u_.z[i]; }
  /// Here and below, m is the place of the class among those that occur
  double classVolume(long i, int m) const { return u_.a[i * b_ + m]; }

  /// Signed flux of a class over the east (0) or north (1) face of node i
  /// (m over the cell), positive from i to its neighbour; and phi, the
  /// flux for p = 1 of the giver
  double flux(int side, long i, int m) const {
    return face_[(side * law_.n + i) * b_ + m];
  }
  double coefficient(int side, long i, int m) const {
    return phi_[(side * law_.n + i) * b_ + m];
  }
  bool land(long i) const { return start_->kind[i] == kLand; }
  double depthChange(long i) const { return u_.z[i] - start_->z[i]; }

private:
  /// Adds a wet node to a list once
  void add(long i, std::vector<long>& list) {
    if (seen_[i] || land(i)) return;
    seen_[i] = 1;
    list.push_back(i);
  }

  template <class F>
  void eachNeighbour(long i, F&& f) const {
    const int ix = static_cast<int>(i % law_.nx);
    const int iy = static_cast<int>(i / law_.nx);
    if (ix > 0) f(i - 1);
    if (ix + 1 < law_.nx) f(i + 1);
    if (iy > 0) f(i - law_.nx);
    if (iy + 1 < law_.ny) f(i + law_.nx);
  }

  /// The nodes of `look_` whose balance is open, with their neighbours, as
  /// patches that do not touch: patch_ from parts_[c] to parts_[c + 1], the
  /// nodes of each in ascending order
  void choose() {
    chosen_.clear();
    for (long i : look_)
      if (size_[i] > open_) add(i, chosen_);
    for (std::size_t q = 0; q < chosen_.size(); ++q)
      eachNeighbour(chosen_[q], [&](long j) {
        if (size_[j] > kNearlyOpen * open_) add(j, chosen_);
      });
    std::size_t from = 0;
    for (long r = 0; r < margin_ && from < chosen_.size(); ++r) {
      const std::size_t to = chosen_.size();
      for (std::size_t q = from; q < to; ++q)
        eachNeighbour(chosen_[q], [&](long j) { add(j, chosen_); });
      from = to;
    }
    ascending(chosen_);
    patch_.clear();
    parts_.assign(1, 0);
    // seen_ is 1 for the chosen nodes that no patch has yet
    for (long first : chosen_) {
      if (!seen_[first]) continue;
      const std::size_t begin = patch_.size();
      seen_[first] = 0;
      patch_.push_back(first);
      for (std::size_t q = begin; q < patch_.size(); ++q)
        eachNeighbour(patch_[q], [&](long j) {
          if (!seen_[j]) return;
          seen_[j] = 0;
          patch_.push_back(j);
        });
      // One patch of all chosen nodes needs no sorting
      if (patch_.size() - begin == chosen_.size()) patch_ = chosen_;
      else std::sort(patch_.begin() + begin, patch_.end());
      parts_.push_back(patch_.size());
    }
  }

  /// Sorts a list of nodes: a long one, by looking for them all
  void ascending(std::vector<long>& list) {
    if (static_cast<long>(list.size()) * 16 < law_.n) {
      std::sort(list.begin(), list.end());
      return;
    }
    for (long i : list) found_[i] = 1;
    list.clear();
    for (long i = 0; i < law_.n; ++i)
      if (found_[i]) {
        found_[i] = 0;
        list.push_back(i);
      }
  }

  /// One Newton step on a patch, the nodes around it held
  Outcome improve(const long* nodes, long count, long& linear) {
    // The part of the step taken: halved when the last one made the
    // balances of the patch worse, doubled up to the full step when it did
    // not. That ends the cycles in which a few shallow nodes go back and
    // forth
    double now = 0.0, last = 0.0, worst = 0.0, part = 1.0;
    for (long l = 0; l < count; ++l) {
      const long i = nodes[l];
      now += size_[i] * size_[i];
      last += before_[i] * before_[i];
      worst = std::max(worst, size_[i]);
      part = std::min(part, part_[i]);
    }
    part = now > last && worst > kNear ? std::max(kLeastPart, 0.5 * part)
                                       : std::min(1.0, 2.0 * part);
    for (long l = 0; l < count; ++l) {
      const long i = nodes[l];
      part_[i] = part;
      before_[i] = size_[i];
      place_[i] = static_cast<int>(l);
      tie(i);
    }
    system_.take(nodes, count, law_.nx, law_.ny, place_, b_);
    switch (b_) {
      case 1: rows<1>(nodes, count); break;
      case 2: rows<2>(nodes, count); break;
      case 3: rows<3>(nodes, count); break;
      case 4: rows<4>(nodes, count); break;
      case 5: rows<5>(nodes, count); break;
      default: rows<0>(nodes, count);
    }
    for (long l = 0; l < count; ++l) place_[nodes[l]] = -1;
    // No further than the balances have to go
    const double enough = kLinearPart * open_ / worst;
    const int iterations = system_.solve(
        delta_, std::min(kLoosest, std::max(kLinearTolerance, enough)));
    if (iterations == -2) return kPivot;
    if (iterations < 0) return kLinear;
    linear += iterations;
    for (double d : delta_)
      if (!std::isfinite(d)) return kLinear;
    for (long l = 0; l < count; ++l) step(nodes[l], part, &delta_[l * b_]);
    return kSolved;
  }

  /// Moves the unknowns of a node by `part` of its Newton step, within
  /// their bounds
  void step(long i, double part, const double* d) {
    double& z = u_.z[i];
    double& lambda = u_.lambda[i];
    // No higher than the sea, and not too much deeper than it was
    const double deepest =
        z - kDeepening * (law_.sea - z) - kDeepeningMore;
    z += part * (zy_[i] * d[0] + zc_[i]);
    z = std::min(law_.sea, std::max(deepest, z));
    lambda += part * (ly_[i] * d[0] + lc_[i]);
    lambda = std::min(1.0, std::max(0.0, lambda));
    for (int m = 0; m + 1 < b_; ++m)
      u_.a[i * b_ + m] += part * d[1 + m];
    fillLayer(i);
  }

  /// Puts the class volumes of a node within their bounds: none below 0,
  /// and their sum the active layer, which the last class fills up
  void fillLayer(long i) {
    double* a = &u_.a[i * b_];
    double sum = 0.0;
    for (int m = 0; m + 1 < b_; ++m) {
      a[m] = std::max(0.0, a[m]);
      sum += a[m];
    }
    if (sum > law_.depth)
      for (int m = 0; m + 1 < b_; ++m) a[m] *= law_.depth / sum;
    a[b_ - 1] = std::max(0.0, law_.depth - sum);
  }

  template <class F>
  static void forCount(long count, F&& f) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count >= kParallelNodes)
#endif
    for (long l = 0; l < count; ++l) f(l);
  }

  /// Balances of the nodes of a list, the fluxes over their faces, and the
  /// largest error in the equations of each node
  void balance(const std::vector<long>& list) {
    switch (b_) {
      case 1: return balances<1>(list);
      case 2: return balances<2>(list);
      case 3: return balances<3>(list);
      case 4: return balances<4>(list);
      case 5: return balances<5>(list);
      default: return balances<0>(list);
    }
  }

  /// The same for B classes that occur, 0: any number
  template <int B>
  void balances(const std::vector<long>& list) {
    const int b = B > 0 ? B : b_;
    const long count = static_cast<long>(list.size());
    for (long i : list) found_[i] = 1;
    // Each face once: its west or south node does it, or the other one if
    // that is not in the list
    forCount(count, [&](long l) {
      const long i = list[l];
      const long nx = law_.nx;
      const int ix = static_cast<int>(i % nx), iy = static_cast<int>(i / nx);
      if (ix > 0 && !found_[i - 1]) face<B>(0, i - 1, i);
      if (ix + 1 < nx) face<B>(0, i, i + 1);
      if (iy > 0 && !found_[i - nx]) face<B>(1, i - nx, i);
      if (iy + 1 < law_.ny) face<B>(1, i, i + nx);
    });
    for (long i : list) found_[i] = 0;
    forCount(count, [&](long l) {
      const long i = list[l];
      const long nx = law_.nx;
      double* r = &res_[i * b];
      local<B, false>(i, r, nullptr, nullptr);
      const int ix = static_cast<int>(i % nx), iy = static_cast<int>(i / nx);
      if (ix > 0) addFace<B>(0, i - 1, -1.0, r);
      if (ix + 1 < nx) addFace<B>(0, i, 1.0, r);
      if (iy > 0) addFace<B>(1, i - nx, -1.0, r);
      if (iy + 1 < law_.ny) addFace<B>(1, i, 1.0, r);
      // Fischer-Burmeister: phi(p, q) = p + q - sqrt(p^2 + q^2) is 0 just
      // where p >= 0, q >= 0 and p q = 0; p = sea - z (m), q = 1 - lambda
      const double p = law_.sea - u_.z[i], q = 1.0 - u_.lambda[i];
      const double root = std::sqrt(p * p + q * q);
      bound_[i] = p + q > 0.0 ? 2.0 * p * q / (p + q + root) : p + q - root;
      double most =
          kHeightPart * std::max(std::fabs(bound_[i]), std::fabs(r[0]));
      for (int c = 1; c < b; ++c) most = std::max(most, std::fabs(r[c]));
      size_[i] = most;
    });
  }

  /// Fluxes over the face from node i to j, its east (0) or north (1) one
  template <int B>
  void face(int side, long i, long j) {
    const int b = B > 0 ? B : b_;
    const std::size_t at = side * law_.n + i;
    double* flux = &face_[at * b];
    double* phi = &phi_[at * b];
    if (land(i) || land(j)) {
      for (int m = 0; m < b; ++m) flux[m] = phi[m] = 0.0;
      return;
    }
    const double* drive = &law_.drive[side][i * b];
    const double zi = u_.z[i], zj = u_.z[j];
    const double li = u_.lambda[i], lj = u_.lambda[j];
    const double fall = (zi - zj) * perCell_;
    // s_k by its value at a depth of 1 m
    const double h = law_.sea - 0.5 * (zi + zj);
    const double root = 1.0 / std::sqrt(std::max(h, kDeanShallowest));
    root_[at] = root;
    for (int m = 0; m < b; ++m) {
      const double g = fall + drive[m] * root;
      const long giver = (g > 0.0 ? i : j) * b + m;
      const double c =
          tau_ * start_->diffusivity[giver] * g * (g > 0.0 ? lj : li);
      phi[m] = std::fabs(c);
      flux[m] = c * u_.a[giver] * perDepth_;
    }
  }

  template <int B>
  void addFace(int side, long owner, double sign, double* r) const {
    const int b = B > 0 ? B : b_;
    const double* flux = &face_[(side * law_.n + owner) * b];
    for (int m = 0; m < b; ++m) {
      const double f = sign * flux[m];
      r[0] += f;
      if (m + 1 < b) r[1 + m] += f;
    }
  }

  /// The step of z and lambda of a node by the unknown y that is kept
  void tie(long i) {
    const double a = law_.sea - u_.z[i], b = 1.0 - u_.lambda[i];
    const double root = std::sqrt(a * a + b * b);
    // At a = b = 0 one element of the generalised derivative
    const double pz = root > 0.0 ? a / root - 1.0 : std::sqrt(0.5) - 1.0;
    const double pl = std::min(
        -kLeastByLambda, root > 0.0 ? b / root - 1.0 : std::sqrt(0.5) - 1.0);
    // The linear form pz dz + pl dlambda = -phi gives the smaller of the
    // two by the other (one of |pz|, |pl| is at least 1 - sqrt(1/2)):
    // dz = zy y + zc, dlambda = ly y + lc
    zy_[i] = ly_[i] = 1.0;
    zc_[i] = lc_[i] = 0.0;
    if (std::fabs(pl) >= std::fabs(pz)) {
      ly_[i] = -pz / pl;
      lc_[i] = -bound_[i] / pl;
    } else {
      zy_[i] = -pl / pz;
      zc_[i] = -bound_[i] / pz;
    }
  }

  /// The rows of a patch in the system of a Newton step
  template <int B>
  void rows(const long* nodes, long count) {
    forCount(count, [&](long l) {
      row<B>(nodes[l], system_.rhs(l), system_.row(l));
    });
  }

  /// The row of node i: `blocks` gets its five blocks by the unknowns
  /// (y, a_k) of the nodes in the patch, `r` the right-hand side, minus the
  /// balances and the constants of the step
  template <int B>
  void row(long i, double* r, double* blocks) const {
    const int b = B > 0 ? B : b_;
    const long bb = static_cast<long>(b) * b;
    const long nx = law_.nx;
    double c0[kMostBlock] = {};
    local<B, true>(i, r, blocks, c0);
    const int ix = static_cast<int>(i % nx), iy = static_cast<int>(i / nx);
    // Faces: west, east, south, north
    const long other[4] = {i - 1, i + 1, i - nx, i + nx};
    const bool exists[4] = {ix > 0, ix + 1 < nx, iy > 0, iy + 1 < law_.ny};
    const double zi = u_.z[i], li = u_.lambda[i];
    const double zyi = zy_[i], zci = zc_[i], lyi = ly_[i], lci = lc_[i];
    const double perCell = perCell_, perDepth = perDepth_, tau = tau_;
    const double* volumes = u_.a.data();
    const double* diffusivity = start_->diffusivity.data();
    for (int f = 0; f < 4; ++f) {
      if (!exists[f]) continue;
      const long j = other[f];
      if (land(j)) continue;
      const long owner = f % 2 == 0 ? j : i;
      const double* drive = &law_.drive[f / 2][owner * b];
      const double zj = u_.z[j], lj = u_.lambda[j];
      const double fall = (zi - zj) * perCell;
      // s_k goes with root = h^(-1/2), so ds_k/dh = -s_k / (2 h)
      const double root = root_[f / 2 * law_.n + owner];
      const double signedRoot = f % 2 == 0 ? -root : root;
      const double byDepth = law_.sea - 0.5 * (zi + zj) > kDeanShallowest
                                 ? -0.5 * root * root
                                 : 0.0;
      // A node outside the patch is held: no constant of its step
      const bool within = place_[j] >= 0;
      const double zyj = zy_[j], lyj = ly_[j];
      const double zcj = within ? zc_[j] : 0.0, lcj = within ? lc_[j] : 0.0;
      double* J = blocks + (f + 1) * bb;
      for (int m = 0; m < b; ++m) {
        const double s = drive[m] * signedRoot;  // s_k e_f . n
        const double g = fall + s;
        const bool fromI = g > 0.0;
        const long giver = (fromI ? i : j) * b + m;
        const double lam = fromI ? lj : li;
        const double kg = tau * diffusivity[giver];
        const double kp = kg * volumes[giver] * perDepth;
        const double by = kp * lam;
        const double byShape = 0.5 * s * byDepth;
        const double byZi = by * (perCell - byShape);
        const double byZj = by * (-perCell - byShape);
        const double byLambda = kp * g;
        const double byContent = kg * g * lam * perDepth;
        double own = byZi * zyi, next = byZj * zyj;
        double shift = byZi * zci + byZj * zcj;
        if (fromI) {
          next += byLambda * lyj;
          shift += byLambda * lcj;
        } else {
          own += byLambda * lyi;
          shift += byLambda * lci;
        }
        double* G = fromI ? blocks : J;
        blocks[0] += own;
        J[0] += next;
        c0[0] += shift;
        if (m + 1 == b) {
          // The class without an unknown: a = L - (the others)
          for (int q = 1; q < b; ++q) G[q * b] -= byContent;
          continue;
        }
        blocks[1 + m] += own;
        J[1 + m] += next;
        c0[1 + m] += shift;
        G[(1 + m) * b] += byContent;
        G[(1 + m) * b + 1 + m] += byContent;
      }
    }
    for (int c = 0; c < b; ++c) r[c] = -(res_[i * b + c] + c0[c]);
  }

  /// The terms of node i without its faces
  template <int B, bool jacobian>
  void local(long i, double* r, double* D, double* c0) const {
    const int b = B > 0 ? B : b_;
    const double dz = u_.z[i] - start_->z[i];
    r[0] = dz;
    if (jacobian) {
      D[0] = zy_[i];
      c0[0] = zc_[i];
    }
    for (int m = 0; m + 1 < b; ++m) {
      const double a = u_.a[i * b + m];
      double rk = a - start_->a[i * b + m];
      double byA = 1.0, byZ = 0.0;
      if (dz > 0.0) {
        rk += a * dz * perDepth_;
        byA += dz * perDepth_;
        byZ = a * perDepth_;
      } else if (dz < 0.0) {
        // Volume of the class in the top -dz metres under the active layer
        const int first = law_.present[m] * law_.sources;
        for (int t = first; t < first + law_.sources; ++t) {
          double at = 0.0;
          rk -= start_->taken(i, -dz, t, law_.types, at);
          byZ += at;
        }
      }
      r[1 + m] = rk;
      if (!jacobian) continue;
      D[(1 + m) * b + 1 + m] = byA;
      D[1 + m] = byZ * zy_[i];
      c0[1 + m] = byZ * zc_[i];
    }
  }

  double open_ = 0.0;
  long margin_ = 0;  // rings of nodes around the open ones
  const Law& law_;
  int b_;  // classes that occur, and unknowns per node: y, and a_k of all of
           // these classes but the last
  double perCell_, perDepth_;  // 1 / dx, 1 / L
  const Start* start_ = nullptr;
  double tau_ = 0.0;
  State u_;
  PatchSystem system_;
  std::vector<double> delta_;
  std::vector<double> res_, bound_;           // balances, and phi
  std::vector<double> size_, before_, part_;  // error now, before; step part
  std::vector<double> zy_, zc_, ly_, lc_;     // step of z and lambda by y
  std::vector<double> face_, phi_;
  std::vector<double> root_;  // (depth of the face)^(-1/2)
  // Nodes to look at, chosen, and in patches; the first of each patch
  std::vector<long> look_, chosen_, patch_;
  std::vector<std::size_t> parts_;
  std::vector<int> place_;
  std::vector<char> seen_, found_;
};

/// Shares of the sources in each class: a linear balance per class with
/// the faces of the solve
class Sources {
public:
  explicit Sources(const Law& law) : law_(law) {
    place_.assign(law.n, -1);
    waits_.assign(law.n, 0);
  }

  /// Volumes of each type in the active layer after the increment. The
  /// share of a source at a node follows from those of the nodes that give
  /// to it, so the nodes are taken in the order of the flow; nodes in or
  /// behind a ring of the flow are left for BiCGSTAB
  bool solve(const Increment& inc, const Start& start,
             std::vector<double>& active, long& linear) {
    const int types = law_.types;
    active.assign(law_.n * types, 0.0);
    std::vector<double> diag(law_.n, 0.0), x;
    for (std::size_t place = 0; place < law_.present.size(); ++place) {
      const int m = static_cast<int>(place), k = law_.present[place];
      order_.clear();
      for (long i : start.wet) {
        diag[i] = 1.0 + std::max(inc.depthChange(i), 0.0) / law_.depth;
        int givers = 0;
        eachFace(inc, i, m, [&](long, double out) {
          if (out > 0.0) diag[i] += out;
          else ++givers;
        });
        waits_[i] = givers;
        if (givers == 0) order_.push_back(i);
      }
      for (std::size_t q = 0; q < order_.size(); ++q)
        eachFace(inc, order_[q], m, [&](long j, double out) {
          if (out > 0.0 && --waits_[j] == 0) order_.push_back(j);
        });
      ring_.clear();
      if (order_.size() < start.wet.size())
        for (long i : start.wet)
          if (waits_[i] > 0) ring_.push_back(i);
      for (int s = 0; s < law_.sources; ++s) {
        const int t = k * law_.sources + s;
        // What the node had, took from below and got from known nodes
        const auto known = [&](long i) {
          const double dz = inc.depthChange(i);
          double at = 0.0;
          double sum = start.active[i * types + t];
          if (dz < 0.0) sum += start.taken(i, -dz, t, types, at);
          eachFace(inc, i, m, [&](long j, double out) {
            if (out < 0.0 && waits_[j] == 0) sum -= out * active[j * types + t];
          });
          return sum;
        };
        for (long i : order_)
          active[i * types + t] = std::max(0.0, known(i) / diag[i]);
        if (ring_.empty()) continue;
        for (std::size_t l = 0; l < ring_.size(); ++l)
          place_[ring_[l]] = static_cast<int>(l);
        system_.take(ring_.data(), static_cast<long>(ring_.size()), law_.nx,
                     law_.ny, place_, 1);
        for (std::size_t l = 0; l < ring_.size(); ++l) {
          const long i = ring_[l];
          double* row = system_.row(static_cast<long>(l));
          row[0] = diag[i];
          eachFace(inc, i, m, [&](long j, double out) {
            const int side = j == i - 1 ? 1 : j == i + 1 ? 2 : j < i ? 3 : 4;
            if (out < 0.0 && waits_[j] > 0) row[side] = out;
          });
          system_.rhs(static_cast<long>(l))[0] = known(i);
        }
        for (long i : ring_) place_[i] = -1;
        const int it = system_.solve(x, kSourceTolerance);
        if (it < 0) return false;
        linear += it;
        for (std::size_t l = 0; l < ring_.size(); ++l)
          active[ring_[l] * types + t] = std::max(0.0, x[l]);
      }
    }
    return true;
  }

private:
  /// Calls f(j, out) for the faces of node i that carry class m: out > 0 is
  /// the part of the class volume of i that goes to j, out < 0 minus the
  /// part of that of j that comes to i
  template <class F>
  void eachFace(const Increment& inc, long i, int m, F&& f) const {
    const int ix = static_cast<int>(i % law_.nx);
    const int iy = static_cast<int>(i / law_.nx);
    const auto face = [&](int side, long owner, long j, double sign) {
      const double flux = sign * inc.flux(side, owner, m);
      const double phi = inc.coefficient(side, owner, m) / law_.depth;
      if (flux > 0.0) f(j, phi);
      if (flux < 0.0) f(j, -phi);
    };
    if (ix > 0) face(0, i - 1, i - 1, -1.0);
    if (ix + 1 < law_.nx) face(0, i, i + 1, 1.0);
    if (iy > 0) face(1, i - law_.nx, i - law_.nx, -1.0);
    if (iy + 1 < law_.ny) face(1, i, i + law_.nx, 1.0);
  }

  const Law& law_;
  PatchSystem system_;
  std::vector<int> place_, waits_;
  std::vector<long> order_, ring_;
};

/// Breaks the rock that the active layer of a node reaches into, or will
/// when the bed falls by `fall`, to loose grains that stay where they are.
/// The law takes each class by its share of the surface, bare rock
/// included, and lets the others lie. Strata's exchange wears bare rock as
/// a whole, so the grains have to be loose before it
void loosen(Strata& strata, const Columns& columns, long i, double fall,
            std::vector<double>& grains) {
  const double reach = strata.activeDepth() + fall;
  double cover = 0.0;
  // Strata counts the rock as layer 0
  for (long q = columns.first[i]; q < columns.first[i + 1] && cover < reach;
       ++q)
    cover += strata.thickness(i, columns.layer[q] + 1);
  if (cover >= reach) return;
  std::fill(grains.begin(), grains.end(), 0.0);
  strata.cut(i, reach, true, grains.data());
  strata.layDown(i, grains.data());
}

/// Applies a solved increment to the bed through Strata
class Commit {
public:
  Commit(const Law& law, const Columns& columns)
      : law_(law), columns_(columns) {
    const std::size_t n = law.n;
    in_.assign(n * law.types, 0.0);
    out_.assign(n * law.types, 0.0);
    keep_.assign(n * law.types, 1.0);
    share_.assign(law.sources > 1 ? n * law.types : 0, 1.0);
    capacity_.assign(n * law.classes, 0.0);
    load_.resize(law.types);
    mobility_.resize(law.types);
    extra_.resize(law.types);
  }

  /// `active`: volumes of each type in the active layers at the end of the
  /// solve; null with one source, where the classes are the types
  void apply(const Increment& inc, const Start& start,
             const std::vector<double>* active, Grid& top, Strata& strata,
             ShorefaceReport& report) {
    const int types = law_.types;
    const double area = law_.dx * law_.dx;
    inc_ = &inc;
    if (active != nullptr) findShares(start, *active);
    for (long i : start.wet) plan(i);
    limit(start, active, strata);
    for (long i : start.wet) {
      for (int t = 0; t < types; ++t)
        report.moved[t] += out_[i * types + t] * area;
      top[i] += exchange(i, strata, report);
      if (std::fabs(top[i] - law_.sea) <= kSeaSnap) top[i] = law_.sea;
    }
  }

private:
  /// Share of each type in its class at each node, for the fluxes
  void findShares(const Start& start, const std::vector<double>& active) {
    for (long i : start.wet)
      for (int k = 0; k < law_.classes; ++k) {
        const std::size_t at = (i * law_.classes + k) * law_.sources;
        double sum = 0.0;
        for (int s = 0; s < law_.sources; ++s) sum += active[at + s];
        for (int s = 0; s < law_.sources; ++s)
          share_[at + s] = sum > 0.0 ? active[at + s] / sum
                                     : 1.0 / law_.sources;
      }
  }

  /// Calls f(side, owner, j, sign) for the faces of node i to wet nodes j:
  /// that to the east (side 0) or north (1) of node `owner`
  template <class F>
  void eachFace(long i, F&& f) const {
    const int ix = static_cast<int>(i % law_.nx);
    const int iy = static_cast<int>(i / law_.nx);
    if (ix > 0 && !inc_->land(i - 1)) f(0, i - 1, i - 1, -1.0);
    if (ix + 1 < law_.nx && !inc_->land(i + 1)) f(0, i, i + 1, 1.0);
    if (iy > 0 && !inc_->land(i - law_.nx))
      f(1, i - law_.nx, i - law_.nx, -1.0);
    if (iy + 1 < law_.ny && !inc_->land(i + law_.nx))
      f(1, i, i + law_.nx, 1.0);
  }

  /// Planned in- and outflow of each type at node i (m), and per class the
  /// outflow for p = 1
  void plan(long i) {
    const int types = law_.types, classes = law_.classes;
    const int sources = law_.sources;
    double* in = &in_[i * types];
    double* out = &out_[i * types];
    double* capacity = &capacity_[i * classes];
    std::fill(in, in + types, 0.0);
    std::fill(out, out + types, 0.0);
    std::fill(capacity, capacity + classes, 0.0);
    eachFace(i, [&](int side, long owner, long j, double sign) {
      for (std::size_t m = 0; m < law_.present.size(); ++m) {
        const int k = law_.present[m], at = static_cast<int>(m);
        const double f = sign * inc_->flux(side, owner, at);
        if (f == 0.0) continue;
        const std::size_t from = (f > 0.0 ? i : j) * types;
        if (f > 0.0) capacity[k] += inc_->coefficient(side, owner, at);
        for (int t = k * sources; t < (k + 1) * sources; ++t) {
          double v = std::fabs(f) * keep_[from + t];
          if (sources > 1) v *= share_[from + t];
          (f > 0.0 ? out : in)[t] += v;
        }
      }
    });
  }

  /// The balances are solved to kOpen, so a plan may take a little more of
  /// a scarce type than there is. The node then gives less, and the nodes
  /// that it gives to get less
  void limit(const Start& start, const std::vector<double>* active,
             const Strata& strata) {
    const int types = law_.types;
    const Arrays arrays(strata);
    queue_ = start.wet;
    changed_.clear();
    // Each round leaves less to correct; the end only guards against a
    // ring of nodes that would go on for ever
    const std::size_t most = kMostChecks * start.wet.size();
    for (std::size_t q = 0; q < queue_.size() && q < most; ++q) {
      const long i = queue_[q];
      bool less = false;
      for (int t = 0; t < types; ++t) {
        const std::size_t at = i * types + t;
        if (!(out_[at] > 0.0)) continue;
        const double left = active == nullptr
                                ? inc_->classVolume(i, law_.place[t])
                                : (*active)[at];
        if (left > kScarce) continue;
        const double there = in_[at] + stock(i, t, start, arrays);
        if (out_[at] <= there) continue;
        keep_[at] *= there / out_[at];
        less = true;
      }
      if (!less) continue;
      changed_.push_back(i);
      plan(i);
      eachFace(i, [&](int, long, long j, double) {
        plan(j);
        queue_.push_back(j);
      });
      // With less outflow it also breaks less rock
      queue_.push_back(i);
    }
    for (long i : changed_)
      std::fill(&keep_[i * types], &keep_[i * types] + types, 1.0);
  }

  /// All that the column of node i has of type t, with that of the rock
  /// that will be broken (see loosen)
  double stock(long i, int t, const Start& start,
               const Arrays& arrays) const {
    const int types = law_.types;
    double fall = 0.0, cover = 0.0;
    double sum = arrays.active[i * types + t];
    for (int q = 0; q < types; ++q) {
      fall += out_[i * types + q] - in_[i * types + q];
      cover += arrays.active[i * types + q];
    }
    // The layers with grains, the lowest first
    for (long s = start.first[i + 1] - 1; s >= start.first[i]; --s) {
      const double* v = arrays.layers[start.layer[s]] + i * types;
      sum += v[t];
      for (int q = 0; q < types; ++q) cover += v[q];
    }
    const double reach = law_.depth + std::max(0.0, fall);
    return sum + std::max(0.0, reach - cover) * arrays.rock[i * types + t];
  }

  /// Gives node i its planned in- and outflow; returns the change of its
  /// height
  double exchange(long i, Strata& strata, ShorefaceReport& report) {
    const int types = law_.types;
    const double* planned = &out_[i * types];
    double inflow = 0.0, outflow = 0.0;
    for (int t = 0; t < types; ++t) {
      load_[t] = in_[i * types + t];
      inflow += load_[t];
      outflow += planned[t];
    }
    if (!(inflow > 0.0) && !(outflow > 0.0)) return 0.0;
    loosen(strata, columns_, i, std::max(0.0, outflow - inflow), extra_);
    if (!(outflow > 0.0)) return strata.settle(i, load_.data());
    const double* capacity = &capacity_[i * law_.classes];
    const double fastest =
        *std::max_element(capacity, capacity + law_.classes);
    for (int t = 0; t < types; ++t)
      mobility_[t] = capacity[t / law_.sources] / fastest;
    double rise = strata.exchangeTo(i, load_.data(), inflow - outflow,
                                    mobility_.data(), true).dz;
    // load_ now holds what left; make it what was planned
    bool any = false;
    for (int t = 0; t < types; ++t) {
      const double more = load_[t] - planned[t];
      report.mismatch = std::max(report.mismatch, std::fabs(more));
      extra_[t] = std::max(0.0, more);
      any = any || more > 0.0;
    }
    if (any) rise += strata.settle(i, extra_.data());
    for (int t = 0; t < types; ++t) {
      double missing = planned[t] - load_[t];
      // The layers share the active layer, and one that has given may get
      // a part of the type there when others give: go on until none gives
      for (double before = 0.0; missing > 0.0 && missing != before;) {
        before = missing;
        for (int layer = strata.layers(); layer >= 1 && missing > 0.0;
             --layer) {
          const double taken = strata.remove(i, layer, t, missing);
          missing -= taken;
          rise -= taken;
        }
      }
    }
    return rise;
  }

  const Law& law_;
  const Columns& columns_;
  const Increment* inc_ = nullptr;
  std::vector<double> in_, out_;    // per node and type, m
  std::vector<double> keep_;        // part of the planned outflow given
  std::vector<double> share_;       // of a type in its class
  std::vector<double> capacity_;    // per node and class
  std::vector<double> load_, mobility_, extra_;
  std::vector<long> queue_, changed_;
};

/// Newton's first guess: the state of `from` and `length` times the rates
/// w0 r0 + w1 r1 more; lambda with the same weights
void lead(const Start& from, int classes, double length, const State& r0,
          double w0, const State& r1, double w1, State& guess) {
  const long n = static_cast<long>(from.z.size());
  if (guess.z.empty()) {
    guess.z.assign(n, 0.0);
    guess.a.assign(n * classes, 0.0);
    guess.lambda.assign(n, 1.0);
  }
  for (long i = 0; i < n; ++i) {
    guess.z[i] = from.z[i];
    guess.lambda[i] = 1.0;
    for (long q = i * classes; q < (i + 1) * classes; ++q)
      guess.a[q] = from.a[q];
  }
  if (r0.z.empty()) return;
  for (long i : from.wet) {
    guess.z[i] += length * (w0 * r0.z[i] + w1 * r1.z[i]);
    guess.lambda[i] = w0 * r0.lambda[i] + w1 * r1.lambda[i];
    for (long q = i * classes; q < (i + 1) * classes; ++q)
      guess.a[q] += length * (w0 * r0.a[q] + w1 * r1.a[q]);
  }
}

/// Rates of a solution from its start, with its lambda
void rates(const State& u, const Start& from, int classes, double length,
           State& r) {
  const long n = static_cast<long>(from.z.size());
  if (r.z.empty()) {
    r.z.assign(n, 0.0);
    r.a.assign(n * classes, 0.0);
    r.lambda.assign(n, 1.0);
  }
  for (long i : from.wet) {
    r.z[i] = (u.z[i] - from.z[i]) / length;
    r.lambda[i] = u.lambda[i];
    for (long q = i * classes; q < (i + 1) * classes; ++q)
      r.a[q] = (u.a[q] - from.a[q]) / length;
  }
}

/// The rates of an attempt that was rejected: over its first half and over
/// all of its length `span`, both from the start that the next attempt has.
/// The rate of an implicit increment changes smoothly with its length
struct Tried {
  State half, whole;
  double span = 0.0;  // 0: none

  /// Guess for the end of an increment of `length`, by a straight line
  /// through the two rates
  void at(const Start& from, int classes, double length, State& guess) const {
    const double w = (length - 0.5 * span) / (0.5 * span);
    lead(from, classes, length, half, 1.0 - w, whole, w, guess);
  }
};

/// The rates of the two halves of an increment and its length, from which
/// the next one is guessed
struct Course {
  State first, last;
  double span = 0.0;

  /// Guess for the end of an increment of `dt` at the rate of its end, by a
  /// straight line in time through the rates of the last two halves
  void ahead(const Start& from, int classes, double dt, State& guess) const {
    const double w = span > 0.0 ? std::min(kFarthest, dt / (0.5 * span)) : 0.0;
    lead(from, classes, dt, last, 1.0 + w, first, -w, guess);
  }
};

}  // namespace

double deanFactor(double settling) {
  return kDeanCoefficient *
         std::pow(settling * kCentimetresPerMetre, kDeanExponent);
}

double deanSlope(double factor, double depth) {
  const double h = std::max(depth, kDeanShallowest);
  return kDeanSlopeFactor * std::pow(factor, kDeanSlopePower) / std::sqrt(h);
}

bool shoreface(Grid& top, Strata& strata, double begin, double end,
               const DiffusivityAt& diffusivity,
               const ShoreDirection& direction,
               const ShorefaceSettings& settings, ShorefaceReport& report,
               std::string& error) {
  report = ShorefaceReport();
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const long n = static_cast<long>(nx) * ny;
  const int classes = strata.classes();
  const int sources = strata.sources();
  const int types = strata.types();
  report.moved.assign(types, 0.0);
  if (strata.nx() != nx || strata.ny() != ny) {
    error = "the heights and the layers have different sizes";
    return false;
  }
  if (static_cast<int>(settings.settling.size()) != classes) {
    error = "one settling speed per grain class is needed";
    return false;
  }
  if (direction.x.size() != static_cast<std::size_t>(n * classes) ||
      direction.y.size() != static_cast<std::size_t>(n * classes)) {
    error = "the direction toward the shore has the wrong size";
    return false;
  }
  if (!(settings.cellside > 0.0) || !(settings.height_tolerance > 0.0) ||
      !(settings.share_tolerance > 0.0)) {
    error = "cell side and tolerances must be above 0";
    return false;
  }
  if (classes + 1 > kMostBlock) {
    error = "the shoreface takes at most 15 grain classes";
    return false;
  }
  if (!(end > begin)) return true;
  if (strata.layers() < 1) strata.beginLayer();
  std::vector<double> slope(classes);  // (2/3) A^(3/2) of Dean's slope
  for (int k = 0; k < classes; ++k) {
    if (!(settings.settling[k] > 0.0)) {
      error = "settling speeds must be above 0";
      return false;
    }
    slope[k] = kDeanSlopeFactor *
               std::pow(deanFactor(settings.settling[k]), kDeanSlopePower);
  }
  const double depth = strata.activeDepth();
  const double sea = settings.sea_level;
  // Classes that occur anywhere: the others have no unknowns
  std::vector<char> present(classes, 0);
  {
    const std::vector<double> laid = strata.totals();
    for (int t = 0; t < types; ++t)
      if (laid[t] > 0.0) present[t / sources] = 1;
    for (long i = 0; i < n; ++i)
      for (int t = 0; t < types; ++t)
        if (strata.rock(i)[t] > 0.0) present[t / sources] = 1;
  }
  Law law;
  law.nx = nx;
  law.ny = ny;
  law.n = n;
  law.classes = classes;
  law.sources = sources;
  law.types = types;
  law.dx = settings.cellside;
  law.sea = sea;
  law.depth = depth;
  law.place.assign(classes, -1);
  for (int k = 0; k < classes; ++k)
    if (present[k]) {
      law.place[k] = static_cast<int>(law.present.size());
      law.present.push_back(k);
    }
  const int b = static_cast<int>(law.present.size());
  if (b == 0) return true;  // no grains, nothing to move
  for (int side = 0; side < 2; ++side) {
    law.drive[side].assign(n * b, 0.0);
    for (long i = 0; i < n; ++i) {
      if (side == 0 ? i % nx + 1 >= nx : i / nx + 1 >= ny) continue;
      const long j = side == 0 ? i + 1 : i + nx;
      for (int m = 0; m < b; ++m) {
        const int k = law.present[m];
        law.drive[side][i * b + m] =
            slope[k] * faceDirection(direction, side == 0, i * classes + k,
                                     j * classes + k);
      }
    }
  }
  const Columns columns(strata);
  Increment whole(law), half(law);
  Sources split(law);
  Commit commit(law, columns);
  std::vector<double> typeActive;
  const std::vector<double>* const active = sources > 1 ? &typeActive : nullptr;
  Start start, middle;
  Course course;
  Tried tried;
  State guess, wholeRate, firstRate;
  Grid topCopy;
  Strata strataCopy;

  const double span = end - begin;
  double t = begin;
  double dt = settings.first_increment > 0.0
                  ? std::min(span, settings.first_increment)
                  : span;
  int attempts = 0;
  bool fresh = true;  // the bed has changed since `start` was read
  while (t < end) {
    if (++attempts > kMaxAttempts) {
      error = "the shoreface needs more than 100000 attempts";
      return false;
    }
    // The last increment ends the span; the length that was due is what
    // the next call may begin with
    const double due = dt;
    if (dt >= end - t || end - t - dt <= kSliver * span) dt = end - t;
    if (fresh)
      readStart(top, strata, columns, law.present, sea, t, diffusivity, start);
    // Counts a failed solve by its cause
    const auto solved = [&](Outcome o) {
      if (o == kPivot) ++report.failed_pivot;
      if (o == kNewton) ++report.failed_newton;
      if (o == kLinear) ++report.failed_linear;
      return o == kSolved;
    };
    if (tried.span > 0.0) tried.at(start, b, dt, guess);
    else course.ahead(start, b, dt, guess);
    bool ok = solved(whole.solve(start, dt, guess, kOpenWhole, report));
    fresh = false;
    // Two halves on copies
    ShorefaceReport partial;
    partial.moved.assign(types, 0.0);
    if (ok) {
      rates(whole.state(), start, b, dt, wholeRate);
      // At the middle: between the rates at the start and at the end
      if (tried.span > 0.0)
        tried.at(start, b, 0.5 * dt, guess);
      else if (course.span > 0.0)
        lead(start, b, 0.5 * dt, course.last, 0.5, wholeRate, 0.5, guess);
      else
        lead(start, b, 0.5 * dt, wholeRate, 1.0, wholeRate, 0.0, guess);
      ok = solved(half.solve(start, 0.5 * dt, guess, kOpen, report));
    }
    if (ok && sources > 1)
      ok = split.solve(half, start, typeActive, report.linear);
    if (ok) {
      rates(half.state(), start, b, 0.5 * dt, firstRate);
      topCopy = top;
      strataCopy = strata;
      commit.apply(half, start, active, topCopy, strataCopy, partial);
      readStart(topCopy, strataCopy, columns, law.present, sea, t + 0.5 * dt,
                diffusivity, middle);
      lead(middle, b, 0.5 * dt, wholeRate, 1.0, wholeRate, 0.0, guess);
      ok = solved(half.solve(middle, 0.5 * dt, guess, kOpen, report));
      if (ok && sources > 1)
        ok = split.solve(half, middle, typeActive, report.linear);
    }
    if (!ok) {
      ++report.rejected;
      dt *= kShrink;
      continue;
    }
    // Differences of the whole increment against the halves
    double eh = 0.0, ep = 0.0;
    for (long i : start.wet) {
      eh = std::max(eh, std::fabs(whole.height(i) - half.height(i)));
      for (int m = 0; m < b; ++m)
        ep = std::max(ep, std::fabs(whole.classVolume(i, m) -
                                    half.classVolume(i, m)) / depth);
    }
    // Error as a part of its tolerance, the larger of the two
    const double err = std::max(eh / settings.height_tolerance,
                                ep / settings.share_tolerance);
    const double factor =
        err > 0.0 ? std::min(kGrowth, std::max(kShrink, kSafety / err))
                  : kGrowth;
    if (eh <= settings.height_tolerance && ep <= settings.share_tolerance) {
      commit.apply(half, middle, active, topCopy, strataCopy, partial);
      std::swap(top, topCopy);
      std::swap(strata, strataCopy);
      for (int q = 0; q < types; ++q) report.moved[q] += partial.moved[q];
      report.mismatch = std::max(report.mismatch, partial.mismatch);
      report.largest_height = std::max(report.largest_height, eh);
      report.largest_share = std::max(report.largest_share, ep);
      ++report.increments;
      std::swap(course.first, firstRate);
      rates(half.state(), middle, b, 0.5 * dt, course.last);
      course.span = dt;
      tried.span = 0.0;
      t = end - t - dt <= 0.0 ? end : t + dt;
      report.next_increment = std::max(due, dt * factor);
      fresh = true;
    } else {
      ++report.rejected;
      std::swap(tried.half, firstRate);
      std::swap(tried.whole, wholeRate);
      tried.span = dt;
    }
    dt *= factor;
  }
  return true;
}

}  // namespace stdsa
