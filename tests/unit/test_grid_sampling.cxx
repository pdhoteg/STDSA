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
    Tests of height and slope between the nodes
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <random>

#include "check.h"
#include "core/grid_sampling.h"

using stdsa::Gradient;
using stdsa::sampleGradient;
using stdsa::sampleHeight;

namespace {

void testPlane() {
  const double h = 33.3;                              // cell side in metres
  arma::Mat<double> z(160, 100);
  for (arma::uword iy = 0; iy < z.n_cols; ++iy) {
    for (arma::uword ix = 0; ix < z.n_rows; ++ix) {
      z(ix, iy) = 5 + 0.02 * (ix * h) - 0.01 * (iy * h);
    }
  }
  const double highest = arma::abs(z).max();
  std::mt19937_64 random(1);
  std::uniform_real_distribution<double> px(0, 159), py(0, 99);
  double value = 0, slope = 0;
  for (int i = 0; i < 10000; ++i) {
    const double x = px(random), y = py(random);
    const double plane = 5 + 0.02 * (x * h) - 0.01 * (y * h);
    value = std::max(value, std::abs(sampleHeight(z, x, y) - plane));
    const Gradient g = sampleGradient(z, x, y, h);
    slope = std::max({slope, std::abs(g.x - 0.02), std::abs(g.y + 0.01)});
  }
  test::atMost("plane, error of the value / largest height", value / highest,
               1e-12);
  test::atMost("plane, error of the gradient", slope, 1e-10);
}

void testProduct() {
  arma::Mat<double> z(12, 9);
  for (arma::uword iy = 0; iy < z.n_cols; ++iy) {
    for (arma::uword ix = 0; ix < z.n_rows; ++ix) {
      z(ix, iy) = static_cast<double>(ix * iy);
    }
  }
  std::mt19937_64 random(2);
  std::uniform_real_distribution<double> part(0, 1);
  double worst = 0;
  for (int cy = 0; cy < 8; ++cy) {
    for (int cx = 0; cx < 11; ++cx) {
      for (int i = 0; i < 20; ++i) {
        const double x = cx + part(random), y = cy + part(random);
        worst = std::max(worst, std::abs(sampleHeight(z, x, y) - x * y));
      }
    }
  }
  test::atMost("z = xy, error / largest height", worst / z.max(), 1e-12);
}

template <class T>
void testNodesAndEdges() {
  arma::Mat<T> z(7, 5);
  std::mt19937_64 random(3);
  std::uniform_real_distribution<double> height(-3000, 3000);
  for (T& v : z) v = static_cast<T>(height(random));
  bool exact = true;
  for (arma::uword iy = 0; iy < z.n_cols; ++iy) {
    for (arma::uword ix = 0; ix < z.n_rows; ++ix) {
      exact &= sampleHeight(z, ix, iy) == static_cast<double>(z(ix, iy));
    }
  }
  CHECK_THAT(exact, "value at every node is exact");

  // West, east, south, north, and the four corners
  CHECK(sampleHeight(z, -3, 1.5) == sampleHeight(z, 0, 1.5));
  CHECK(sampleHeight(z, 11, 1.5) == sampleHeight(z, 6, 1.5));
  CHECK(sampleHeight(z, 2.25, -1e9) == sampleHeight(z, 2.25, 0));
  CHECK(sampleHeight(z, 2.25, 1e30) == sampleHeight(z, 2.25, 4));
  CHECK(sampleHeight(z, -1, -1) == static_cast<double>(z(0, 0)));
  CHECK(sampleHeight(z, 7, -1) == static_cast<double>(z(6, 0)));
  CHECK(sampleHeight(z, -1, 5) == static_cast<double>(z(0, 4)));
  CHECK(sampleHeight(z, 7, 5) == static_cast<double>(z(6, 4)));

  // A border belongs to the cell to the east or north, except the last one
  const auto dx = [&](int ix) {
    return static_cast<double>(z(ix + 1, 2)) - static_cast<double>(z(ix, 2));
  };
  const auto dy = [&](int iy) {
    return static_cast<double>(z(2, iy + 1)) - static_cast<double>(z(2, iy));
  };
  CHECK(sampleGradient(z, 3, 2, 1).x == dx(3));
  CHECK(sampleGradient(z, 6, 2, 1).x == dx(5));
  CHECK(sampleGradient(z, 2, 3, 1).y == dy(3));
  CHECK(sampleGradient(z, 2, 4, 1).y == dy(3));
  CHECK(sampleGradient(z, 3, 2, 50).x == dx(3) / 50);
}

/// Largest errors on z = sin(2 pi x / L) cos(2 pi y / L), L = 1, n cells per L
struct Errors {
  double value = 0, centre = 0, elsewhere = 0;
};

Errors waveErrors(int n) {
  const double k = 2 * std::acos(-1.0), h = 1.0 / n;
  arma::Mat<double> z(n + 1, n + 1);
  for (int iy = 0; iy <= n; ++iy) {
    for (int ix = 0; ix <= n; ++ix) {
      z(ix, iy) = std::sin(k * ix * h) * std::cos(k * iy * h);
    }
  }
  const auto slopeError = [&](double x, double y) {
    const Gradient g = sampleGradient(z, x, y, h);
    const double gx = k * std::cos(k * x * h) * std::cos(k * y * h);
    const double gy = -k * std::sin(k * x * h) * std::sin(k * y * h);
    return std::max(std::abs(g.x - gx), std::abs(g.y - gy));
  };
  Errors e;
  const int parts = 8;                    // positions per cell and direction
  for (int iy = 0; iy < n; ++iy) {
    for (int ix = 0; ix < n; ++ix) {
      e.centre = std::max(e.centre, slopeError(ix + 0.5, iy + 0.5));
      for (int j = 0; j < parts; ++j) {
        for (int i = 0; i < parts; ++i) {
          const double x = ix + double(i) / parts, y = iy + double(j) / parts;
          const double wave = std::sin(k * x * h) * std::cos(k * y * h);
          e.value = std::max(e.value, std::abs(sampleHeight(z, x, y) - wave));
          e.elsewhere = std::max(e.elsewhere, slopeError(x, y));
        }
      }
    }
  }
  return e;
}

void testOrder() {
  const Errors e[3] = {waveErrors(20), waveErrors(40), waveErrors(80)};
  for (int i = 0; i < 2; ++i) {
    const std::string cells = i == 0 ? "L/20 to L/40" : "L/40 to L/80";
    test::near("order of the value, " + cells,
               std::log2(e[i].value / e[i + 1].value), 2, 0.1);
    test::near("order of the gradient at cell centres, " + cells,
               std::log2(e[i].centre / e[i + 1].centre), 2, 0.1);
    test::near("order of the gradient elsewhere, " + cells,
               std::log2(e[i].elsewhere / e[i + 1].elsewhere), 1, 0.15);
  }
}

void testNarrowGrids() {
  // Under the address sanitizer a read outside the grid ends the program
  const arma::Mat<double> one(1, 1, arma::fill::value(4.5));
  arma::Mat<double> row(6, 1), column(1, 6);
  for (int i = 0; i < 6; ++i) row(i, 0) = column(0, i) = i * i;
  for (const double p : {-2.0, 0.0, 0.5, 2.5, 5.0, 9.0}) {
    for (const double q : {-2.0, 0.0, 0.5, 9.0}) {
      CHECK(sampleHeight(one, p, q) == 4.5);
      const Gradient flat = sampleGradient(one, p, q, 10);
      CHECK(flat.x == 0 && flat.y == 0);
      const double at = std::min(std::max(p, 0.0), 5.0);
      const double low = std::min(std::floor(at), 4.0);
      const double height = low * low + (at - low) * (2 * low + 1);
      CHECK(sampleHeight(row, p, q) == height);
      CHECK(sampleHeight(column, q, p) == height);
      const Gradient along = sampleGradient(row, p, q, 10);
      CHECK(along.x == (2 * low + 1) / 10 && along.y == 0);
      const Gradient up = sampleGradient(column, q, p, 10);
      CHECK(up.y == (2 * low + 1) / 10 && up.x == 0);
    }
  }
}

} // namespace

int main() {
  testPlane();
  testProduct();
  testNodesAndEdges<double>();
  testOrder();
  testNarrowGrids();
  return test::result();
}
