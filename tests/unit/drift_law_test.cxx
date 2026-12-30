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
    Tests of the transport law: the worked example of its paper, the balance
    at the breaker line, the tables against the direct solution
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "drift_cases.h"
#include "processes/drift_law.h"
#include "processes/wave_physics.h"

using namespace stdsa;

namespace {

const double kDegree = wave::kPi / 180.0;
const double kDean = 0.107;  // m^(1/3), about that of 0.25 mm

/// Transport for a unit grain factor by the direct solution, m³/ka
double direct(double height, double period, double angle) {
  const Breaker b = breakerLine(height, period, angle);
  // The mass of grains of 1 m has a grain factor of 1
  return driftMass(b.height, 1.0, beachSlope(kDean, b.depth), b.angle) /
         wave::kRhoGrain * wave::kSecondsPerKa;
}

void workedExample() {
  const double mass =
      driftMass(2.79, 0.3e-3, 0.02, 0.5 * std::asin(0.52));
  test::near("transport of the example, kg/s", mass, 507.0, 0.02 * 507.0);
}

void breaking() {
  double depth = 0.0, snell = 0.0, flux = 0.0;
  for (double height : {0.3, 1.5, 4.0, 8.0}) {
    for (double period : {8.0, 9.0, 14.0}) {
      const double c0 = wave::kGravity * period / (2.0 * wave::kPi);
      for (double degrees : {0.0, 10.0, 41.0, 70.0, 89.0}) {
        const double a = degrees * kDegree;
        const Breaker b = breakerLine(height, period, a);
        CHECK(b.depth > 0.0 && b.celerity <= c0);
        const double c = std::sqrt(wave::kGravity * b.depth);
        depth = std::max(depth, std::fabs(b.height / (0.6 * b.depth) - 1.0));
        snell = std::max(snell,
                         std::fabs(std::sin(b.angle) - std::sin(a) * c / c0));
        const double before = height * height * 0.5 * c0 * std::cos(a);
        const double after = b.height * b.height * c * std::cos(b.angle);
        flux = std::max(flux, std::fabs(after / before - 1.0));
      }
    }
  }
  test::atMost("height over depth, relative error", depth, 1e-10);
  test::atMost("Snell's law, error of the sine", snell, 1e-10);
  test::atMost("energy flux, relative error", flux, 1e-10);
}

void table() {
  std::string error;
  double value = 0.0, slope = 0.0;
  for (double height : {0.5, 1.5, 4.0, 8.0}) {
    for (double period : {9.0, 14.0}) {
      DriftLaw law;
      CHECK(DriftLaw::make(height, period, 1.0, kDean, law, error));
      for (double loss : {1.0, 0.83, 0.4}) {
        std::vector<double> q, dq, exact, dexact;
        for (int i = 0; i < 1777; ++i) {
          const double a = (i + 0.37) / 1777.0 * 0.5 * wave::kPi;
          const DriftRate r = law.at(a, loss);
          q.push_back(r.value);
          exact.push_back(direct(height * loss, period, a));
          // Fourth-order difference, not where the slope of the beach meets
          // an end of its range
          const double h = 2e-4 * std::min(1.0, 0.5 * wave::kPi - a);
          const auto inside = [&](double x) {
            const double s = beachSlope(
                kDean, breakerLine(height * loss, period, x).depth);
            return s > 0.01 && s < 0.1;
          };
          if (inside(a - 2 * h) != inside(a + 2 * h)) continue;
          const auto f = [&](double x) {
            return direct(height * loss, period, x);
          };
          dq.push_back(r.slope);
          dexact.push_back((8.0 * (f(a + h) - f(a - h)) -
                            (f(a + 2 * h) - f(a - 2 * h))) / (12.0 * h));
        }
        const double most = *std::max_element(exact.begin(), exact.end());
        for (std::size_t i = 0; i < q.size(); ++i)
          value = std::max(value, std::fabs(q[i] - exact[i]) / most);
        const double steep = std::fabs(dexact[0]);
        for (std::size_t i = 0; i < dq.size(); ++i)
          slope = std::max(slope, std::fabs(dq[i] - dexact[i]) / steep);
      }
    }
  }
  test::atMost("transport against the direct solution", value, 1e-6);
  test::atMost("derivative against the direct solution", slope, 1e-6);
}

void steepest() {
  std::string error;
  DriftLaw law;
  CHECK(DriftLaw::make(1.5, 9.0, 1.0, kDean, law, error));
  double best = 0.0, most = 0.0;
  for (int i = 1; i < 9000; ++i) {
    const double q = direct(1.5, 9.0, 0.01 * i * kDegree);
    if (q > most) {
      most = q;
      best = 0.01 * i;
    }
  }
  test::near("greatest transport, degrees, by a scan", best, 41.0, 1.0);
  test::near("the same from the law", law.steepest(1.0) / kDegree, best, 0.02);
}

void refused() {
  std::string error;
  DriftLaw law;
  CHECK(!DriftLaw::make(20.0, 9.0, 1.0, kDean, law, error) && !error.empty());
  CHECK(!DriftLaw::make(1.0, 0.0, 1.0, kDean, law, error));
  CHECK(!DriftLaw::make(1.0, 9.0, 1.0, 0.0, law, error));
  CHECK(DriftLaw::make(0.0, 9.0, 1.0, kDean, law, error));
  CHECK(law.at(0.5, 1.0).value == 0.0);
  CHECK(DriftLaw::make(1.0, 9.0, 1.0, kDean, law, error));
  CHECK(law.at(0.5, 0.0).value == 0.0);
  CHECK(law.at(0.5 * wave::kPi + 0.1, 1.0).value == 0.0);
  CHECK(law.at(0.0, 1.0).value == 0.0);
}

const test::Case kCases[] = {{"worked_example", workedExample},
                             {"breaking", breaking},
                             {"table", table},
                             {"steepest", steepest},
                             {"refused", refused}};

}  // namespace

int main(int argc, char** argv) {
  return test::runCases(kCases, argc, argv);
}
