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
    Tests of the laws of turbidity currents
\*---------------------------------------------------------------------------*/

#include "turbidity_check.h"
#include "processes/turbidity_laws.h"

using namespace stdsa;

namespace {

// Numbers of the published equations, worked out by hand; 0.5 % is the
// rounding of their last digit
const double kDigits = 0.005;

void erosionAndSettling() {
  const double diameter[] = {0.10e-3, 0.12e-3, 0.25e-3};
  const double settling[] = {0.00789, 0.01109, 0.03578};
  const double lifted[] = {0.0670, 0.0320, 0.00276};
  const double ratio[] = {3.13, 4.49, 20.3};
  const double shear = 0.05;
  for (int k = 0; k < 3; ++k) {
    const std::string size = std::to_string(diameter[k] * 1000.0) + " mm";
    check::near("e, " + size,
                looseErosion(shear, diameter[k], settling[k], diameter[k], 0),
                lifted[k], kDigits);
    check::near("r, " + size, floorRatio(shear, settling[k]), ratio[k],
                kDigits);
    check::near("settling speed, " + size, settlingSpeed(diameter[k]),
                settling[k], kDigits);
  }
}

void mixing() {
  check::near("Ri = 0", mixingRate(0.0), 0.0750, kDigits);
  check::near("Ri = 0.25", mixingRate(0.25), 0.00566, kDigits);
  check::near("Ri = 1", mixingRate(1.0), 0.00150, kDigits);

  // The exact increment against many small explicit ones
  const double discharge = 3.0, grains = 0.02, dt = 200.0;
  double h = 1.5;
  const int steps = 200000;
  for (int i = 0; i < steps; ++i) {
    const double u = discharge / h;
    h += dt / steps * u * mixingRate(kGrainWeight * grains / (u * u));
  }
  check::near("one increment of 200 s against 200 000 small ones",
              mixedThickness(1.5, discharge, kGrainWeight * grains, dt), h,
              1.0e-5);
  check::that("still water does not mix",
              mixedThickness(2.0, 0.0, 0.1, 100.0) == 2.0);
}

void source() {
  const double fall[] = {0.02, 0.05, 0.1};
  const double speed[] = {2.274, 2.802, 3.251};
  const double richardson[] = {0.413, 0.221, 0.141};
  for (int i = 0; i < 3; ++i) {
    const SourceState state = sourceState(0.01, 30.0, fall[i], 0.004);
    const std::string name = "slope " + std::to_string(fall[i]);
    check::near(name + ", speed", state.speed, speed[i], kDigits);
    check::near(name + ", Ri", state.richardson, richardson[i], kDigits);
    check::near(name + ", discharge", state.speed * state.thickness, 30.0,
                1.0e-12);
  }
  check::near("no slope, Ri", sourceState(0.01, 30.0, 0.0, 0.004).richardson,
              1.0, 0.0);
}

/// The prepared laws for mixtures give the same as the single ones
void mixtures() {
  MixtureLaws::Setup setup{0.004, 1.0, 1.0e-7,
                           {0.25e-3, 0.12e-3, 0.02e-3},
                           {0.03578, 0.01109, 3.0e-4},
                           {0.35, 0.45, 0.6}};
  const MixtureLaws laws(setup);
  const double h = 10.0, speed = 2.5, c = 0.01;
  const double shear = std::sqrt(0.004) * speed;
  double erosion[3], fall[3];

  const double loose[] = {0.3, 0.5, 0.2};
  double mean = 0.0, square = 0.0;
  for (int k = 0; k < 3; ++k) {
    const double phi = -std::log2(setup.diameter[k] * 1000.0);
    mean += loose[k] * phi;
    square += loose[k] * phi * phi;
  }
  const double median = std::pow(2.0, -mean) / 1000.0;
  const double sigma = std::sqrt(square - mean * mean);
  const double grains = std::sqrt(grainDrag(h, median, 0.004)) * speed;
  laws.rates(loose, h, speed, c, 0.0, erosion, fall);
  double sand[2];
  for (int k = 0; k < 2; ++k) {
    const double e = looseErosion(grains, setup.diameter[k],
                                  setup.settling[k], median, sigma);
    sand[k] = 0.9 * setup.settling[k] * e;
    check::near("loose bed, erosion", erosion[k], sand[k], 1.0e-10);
  }
  check::near("loose bed, mud leaves with the sand", erosion[2],
              0.4 * (loose[0] * sand[0] + loose[1] * sand[1]) /
                (0.65 * loose[0] + 0.55 * loose[1]), 1.0e-10);
  for (int k = 0; k < 3; ++k) {
    check::near("settling", fall[k],
                setup.settling[k] * floorRatio(shear, setup.settling[k]),
                1.0e-10);
  }

  const double firm[] = {0.2, 0.4, 0.4};
  laws.rates(firm, h, speed, c, 0.0, erosion, fall);
  check::above("firm bed, erosion", erosion[0], 1.0e-9);
  check::that("firm bed, all classes together",
              erosion[0] == erosion[1] && erosion[1] == erosion[2]);
  laws.rates(loose, h, speed, 0.12, 0.0, erosion, fall);
  check::that("no erosion by a dense current", erosion[1] == 0.0);

  // A film of 1 mm under a fast current for 100 s
  laws.rates(loose, 0.001, 5.0, 0.0, 100.0, erosion, fall);
  double lifted = 0.0;
  for (int k = 0; k < 3; ++k) lifted += loose[k] * erosion[k] * 100.0;
  check::below("concentration of a film", lifted / 0.001, kDenseLimit);

  // 10 m on fine sand
  check::near("drag on the grains", grainDrag(10.0, 0.12e-3, 0.004), 0.00098,
              0.02);
  check::near("firm bed at twice its strength",
              firmErosion(std::sqrt(0.002), 1.0, 1.0e-7), 1.0e-7, 1.0e-10);
}

} // namespace

int main(int count, char** arguments) {
  return check::run({{"erosion_and_settling", erosionAndSettling},
                     {"mixing", mixing},
                     {"source", source},
                     {"mixtures", mixtures}},
                    count, arguments);
}
