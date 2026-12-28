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
    Tests of the curves
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <limits>
#include <random>

#include "check.h"
#include "core/piecewise_curve.h"

using stdsa::PiecewiseCurve;
using Points = std::vector<std::pair<double, double>>;

namespace {

PiecewiseCurve curveOf(const Points& points) {
  PiecewiseCurve curve;
  std::string error;
  CHECK_THAT(PiecewiseCurve::make(points, curve, error), error);
  return curve;
}

void testValues() {
  std::mt19937_64 random(1);
  std::uniform_real_distribution<double> step(0.001, 3), y(-500, 500);
  Points points;
  double x = -40;
  for (int i = 0; i < 1000; ++i) points.emplace_back(x += step(random),
                                                     y(random));
  const PiecewiseCurve curve = curveOf(points);
  bool exact = true;
  for (const auto& p : points) exact &= curve.value(p.first) == p.second;
  CHECK_THAT(exact, "value at every point is exact");

  CHECK(curve.value(points.front().first - 1) == points.front().second);
  CHECK(curve.value(-1e300) == points.front().second);
  CHECK(curve.value(points.back().first + 1) == points.back().second);
  CHECK(curve.value(1e300) == points.back().second);
  CHECK(curve.mean(-300, -200) == points.front().second);
  CHECK(curve.mean(1e6, 1e7) == points.back().second);
  CHECK(std::isnan(curve.value(std::nan(""))));

  // Between two points the value stays between them
  bool inside = true;
  for (std::size_t i = 0; i + 1 < points.size(); ++i) {
    const auto [low, high] = std::minmax(points[i].second,
                                         points[i + 1].second);
    const double at = std::nextafter(points[i + 1].first, -1e9);
    const double v = curve.value(at);
    inside &= v >= low && v <= high;
  }
  CHECK(inside);
}

void testStraightLine() {
  std::mt19937_64 random(2);
  std::uniform_real_distribution<double> position(0, 100);
  std::vector<double> xs = {0, 100};
  while (xs.size() < 52) xs.push_back(position(random));   // 50 cuts, 2 ends
  std::sort(xs.begin(), xs.end());
  Points points;
  for (const double x : xs) points.emplace_back(x, 2 + 3 * x);
  const PiecewiseCurve curve = curveOf(points);
  double worst = 0;
  for (int i = 0; i < 10000; ++i) {
    const double x = position(random);
    const double line = 2 + 3 * x;
    worst = std::max(worst, std::abs(curve.value(x) - line) / line);
  }
  test::atMost("straight line, relative error", worst, 2e-15);
}

void testSteps() {
  const PiecewiseCurve curve = curveOf({{0, 1}, {5, 1}, {5, 9}, {10, 9}});
  CHECK(curve.value(std::nextafter(5.0, 0.0)) == 1);
  CHECK(curve.value(5) == 9);
  CHECK(curve.mean(4, 6) == 5);
  CHECK(curve.mean(6, 4) == 5);
  CHECK(curve.mean(5, 5) == 9);
  CHECK(curve.mean(3, 5) == 1);
  CHECK(curve.mean(5, 7) == 9);
  // Steps at both ends, and three points at one x
  const PiecewiseCurve ends = curveOf({{0, 1}, {0, 2}, {1, 2}, {1, 7}, {1, 4}});
  CHECK(ends.value(-0.5) == 1);
  CHECK(ends.value(0) == 2);
  CHECK(ends.value(1) == 4);
  CHECK(ends.mean(-1, 2) == (1 + 2 + 4) / 3.0);   // 3 pieces of length 1
}

void testMeans() {
  CHECK(curveOf({{0, 0}, {10, 10}}).mean(2, 6) == 4);
  const PiecewiseCurve peak = curveOf({{0, 0}, {1, 1}, {2, 0}});
  CHECK(peak.mean(0, 2) == 0.5);
  CHECK(peak.mean(-2, 2) == 0.25);
  CHECK(peak.mean(1, 1) == 1);

  std::mt19937_64 random(3);
  std::uniform_real_distribution<double> value(1, 100), step(0, 2),
      position(-20, 120);
  Points points;
  double x = 0;
  for (int i = 0; i < 100; ++i) points.emplace_back(x += step(random),
                                                    value(random));
  const PiecewiseCurve curve = curveOf(points);
  double worst = 0;
  for (int i = 0; i < 1000; ++i) {
    double p[3] = {position(random), position(random), position(random)};
    std::sort(p, p + 3);
    const double parts = (p[1] - p[0]) * curve.mean(p[0], p[1]) +
                         (p[2] - p[1]) * curve.mean(p[1], p[2]);
    const double whole = (p[2] - p[0]) * curve.mean(p[0], p[2]);
    worst = std::max(worst, std::abs(parts - whole) / std::abs(whole));
  }
  test::atMost("additivity of the mean, relative error", worst, 1e-13);

  // A constant curve has exactly its constant as mean
  Points flat;
  for (const auto& p : points) flat.emplace_back(p.first, 0.1);
  CHECK(curveOf(flat).mean(-3.3, 77.7) == 0.1);
}

void testFewPoints() {
  const PiecewiseCurve one = curveOf({{3, 7}});
  CHECK(!one.empty() && one.value(-1) == 7 && one.value(3) == 7 &&
        one.value(4) == 7 && one.mean(0, 9) == 7 && one.mean(3, 3) == 7);
  const PiecewiseCurve none = curveOf({});
  CHECK(none.empty() && none.value(1) == 0 && none.value(1, 5) == 5 &&
        none.mean(1, 2) == 0 && none.mean(1, 2, 5) == 5);
}

void testRefusals() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  PiecewiseCurve curve = curveOf({{0, 1}, {1, 2}});
  const auto refused = [&](const Points& points, const std::string& number,
                           const std::string& values) {
    std::string error;
    CHECK(!PiecewiseCurve::make(points, curve, error));
    CHECK_THAT(error.find("point " + number) != std::string::npos, error);
    CHECK_THAT(error.find(values) != std::string::npos, error);
    CHECK_THAT(curve.value(0.5) == 1.5, "the curve is left unchanged");
    std::printf("  message: %s\n", error.c_str());
  };
  refused({{0, 1}, {2.5, 1}, {1.25, 1}}, "3", "2.5");
  refused({{0, 1}, {2.5, 1}, {1.25, 1}}, "3", "1.25");
  refused({{0, 1}, {1, nan}}, "2", "nan");
  refused({{nan, 1}, {1, 1}}, "1", "nan");
  refused({{0, 1}, {1, 1}, {2, -inf}}, "3", "-inf");
  refused({{0, 1}, {inf, 1}}, "2", "inf");

  // The same with the points of types.h
  std::string error;
  PiecewiseCurve single;
  const stdsa::Curve good = {{0, 1}, {0.5, 3}};
  CHECK(PiecewiseCurve::make(good, single, error) && single.value(0.25) == 2);
  const stdsa::Curve bad = {{0, 1}, {-1, 3}};
  CHECK(!PiecewiseCurve::make(bad, single, error));
  CHECK_THAT(error.find("point 2") != std::string::npos, error);
}

void testSpeed() {
  std::mt19937_64 random(4);
  std::uniform_real_distribution<double> part(0, 1);
  double seconds[2] = {};
  const int sizes[2] = {100, 100000};
  double sum = 0;
  for (int k = 0; k < 2; ++k) {
    Points points;
    for (int i = 0; i < sizes[k]; ++i) points.emplace_back(i, part(random));
    const PiecewiseCurve curve = curveOf(points);
    std::vector<double> at(1000000);
    for (double& x : at) x = part(random) * sizes[k];
    seconds[k] = 1e9;
    for (int repeat = 0; repeat < 7; ++repeat) {     // the shortest of 7
      const test::Timer timer;
      for (const double x : at) sum += curve.value(x);
      seconds[k] = std::min(seconds[k], timer.seconds());
    }
    std::printf("1 million values of a curve of %d points: %.4f s\n",
                sizes[k], seconds[k]);
  }
  CHECK(std::isfinite(sum));
  test::atMost("time for 100,000 points / time for 100 points",
               seconds[1] / seconds[0], 5);
}

} // namespace

int main() {
  testValues();
  testStraightLine();
  testSteps();
  testMeans();
  testFewPoints();
  testRefusals();
  testSpeed();
  return test::result();
}
