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
    Tests of mud in a loose bed: it leaves with the sand in which it lies, so
    a current that washes the bed out does not make it firm
\*---------------------------------------------------------------------------*/

#include "turbidity_check.h"
#include "processes/turbidity_currents.h"

#include <algorithm>
#include <cstdint>
#include <cstring>

using namespace stdsa;

namespace {

/// Two sands and two muds with their settling speeds (m/s)
const std::vector<double> kDiameter = {0.25e-3, 0.12e-3, 0.03e-3, 0.02e-3};
const std::vector<double> kSettling = {0.03578, 0.01109, 6.8e-4, 3.0e-4};

/// Pores of these four, the same in all and different in each
const std::vector<double> kSamePores = {0.4, 0.4, 0.4, 0.4};
const std::vector<double> kPores = {0.35, 0.45, 0.6, 0.3};

void goesWithSand() {
  const MixtureLaws laws({0.004, 1.0, 1.0e-7, kDiameter, kSettling,
                          kSamePores});
  const MixtureLaws unequal({0.004, 1.0, 1.0e-7, kDiameter, kSettling,
                             kPores});
  double worst = 0.0, worstUnequal = 0.0, least = 1.0e9;
  for (const double mud : {0.001, 0.1, 0.2, 0.299}) {
    for (const double coarse : {0.0, 0.3, 0.9, 1.0}) {
      for (const double speed : {0.5, 2.0, 6.0}) {
        const double share[] = {coarse * (1.0 - mud),
                                (1.0 - coarse) * (1.0 - mud), 0.4 * mud,
                                0.6 * mud};
        double erosion[4], fall[4];
        laws.rates(share, 10.0, speed, 0.01, 10.0, erosion, fall);
        const double sand =
          (share[0] * erosion[0] + share[1] * erosion[1]) / (1.0 - mud);
        least = std::min(least, sand);
        for (int k = 2; k < 4; ++k) {
          worst = std::max(worst, std::fabs(erosion[k] / sand - 1.0));
        }
        // Volumes of grains that leave, over those that lie in the bed
        unequal.rates(share, 10.0, speed, 0.01, 10.0, erosion, fall);
        const double part =
          (share[0] * erosion[0] + share[1] * erosion[1]) /
          (share[0] * (1.0 - kPores[0]) + share[1] * (1.0 - kPores[1]));
        for (int k = 2; k < 4; ++k) {
          worstUnequal = std::max(
            worstUnequal,
            std::fabs(erosion[k] / (part * (1.0 - kPores[k])) - 1.0));
        }
      }
    }
  }
  check::above("the sand moves in all cases (m/s)", least, 1.0e-12);
  check::below("rate of both muds against the sand", worst, 1.0e-12);
  check::below("the same with other pores in each", worstUnequal, 1.0e-12);

  // Just above the limit the bed is firm, and all leave together
  const double firm[] = {0.3, 0.399, 0.15, 0.151};
  double erosion[4], fall[4];
  laws.rates(firm, 10.0, 2.0, 0.01, 10.0, erosion, fall);
  check::that("firm bed: one rate", erosion[0] == erosion[1] &&
              erosion[1] == erosion[2] && erosion[2] == erosion[3]);
}

/// Beds of sand alone have the bytes that they had when mud in a loose bed
/// still had a rate of its own
void sandAlone() {
  const MixtureLaws laws({0.004, 1.0, 1.0e-7, kDiameter, kSettling,
                          kPores});
  std::uint64_t digest = 14695981039346656037ull;  // FNV-1a
  for (int i = 0; i <= 20; ++i) {
    for (int j = 1; j <= 40; ++j) {
      const double share[] = {i / 20.0, 1.0 - i / 20.0, 0.0, 0.0};
      double values[8];
      laws.rates(share, 0.5 * j, 0.2 * j, 0.002 * j, 5.0, values,
                 values + 4);
      values[2] = values[3] = 0.0;  // there is no mud to take
      unsigned char bytes[sizeof values];
      std::memcpy(bytes, values, sizeof values);
      for (const unsigned char byte : bytes) {
        digest = (digest ^ byte) * 1099511628211ull;
      }
    }
  }
  std::printf("      %016llx\n", static_cast<unsigned long long>(digest));
  check::that("the bytes of before", digest == 0xb516c8e9078e96abull);
}

/// Largest change of the share of mud in the active layer while a current
/// without sediment cuts `depth` metres into a bed with 20 % mud.
/// `coarse` is the part of the sand that is coarse, `pores` those of the
/// coarse sand, the fine sand and the mud.
double changeOfMud(double coarse, const std::vector<double>& pores,
                   double depth) {
  TurbiditySettings settings;
  settings.cellside = 100.0;
  settings.diameter = {0.25e-3, 0.12e-3, 0.02e-3};
  settings.settling = {0.03578, 0.01109, 3.0e-4};
  settings.porosity = pores;
  Strata strata;
  std::string error;
  Strata::make(1, 1, 3, 1, 0.1, strata, error);
  strata.beginLayer();
  const double thick = 5.0, mud = 0.2;
  const double bed[] = {thick * (1.0 - mud) * coarse,
                        thick * (1.0 - mud) * (1.0 - coarse), thick * mud};
  strata.layDown(0, bed);
  strata.beginLayer();
  Grid top(1, 1);
  top(0, 0) = -100.0;
  TurbidityFlow flow(1, 1, 3, 100.0, settings.drag);
  flow.setFloor(top, 0.0);
  TurbidityExchange exchange(flow, strata, settings, 0.0, nullptr);
  flow.touch(0, 0);
  flow.thickness(0, 0) = 5.0;
  flow.momentumX(0, 0) = 15.0;
  double worst = 0.0;
  for (int i = 0; i < 100000 && flow.floor(0, 0) > -100.0 - depth; ++i) {
    // New clear water: nothing can settle
    for (int k = 0; k < 3; ++k) flow.grains(0, 0, k) = 0.0;
    exchange.run(1.0, 1.0);
    double share[3];
    strata.surface(0, share);
    worst = std::max(worst, std::fabs(share[2] - mud));
  }
  check::above("cut (m)", -100.0 - flow.floor(0, 0), depth);
  return worst;
}

void keepsItsMud() {
  check::below("fine sand: change of the share of mud",
               changeOfMud(0.0, {0.4, 0.4, 0.4}, 2.0), 1.0e-9);
  check::below("coarse sand: change of the share of mud",
               changeOfMud(1.0, {0.4, 0.4, 0.4}, 2.0), 1.0e-9);
  // Pores must not matter: the share is one of volumes with pores
  for (const double coarse : {0.0, 1.0}) {
    const std::string name = coarse > 0.0 ? "coarse sand" : "fine sand";
    check::below(name + ", pores 40 %, mud 60 %: change of the share of mud",
                 changeOfMud(coarse, {0.4, 0.4, 0.6}, 2.0), 1.0e-3);
    check::below(name + ", pores 45 %, mud 30 %: change of the share of mud",
                 changeOfMud(coarse, {0.45, 0.45, 0.3}, 2.0), 1.0e-3);
  }
  // Two sands do not leave at the same speed, so the mix of them changes
  check::tell("two sands: change of the share of mud",
              changeOfMud(0.5, {0.4, 0.4, 0.4}, 2.0));
  check::tell("two sands, pores 40 %, mud 60 %: change of the share of mud",
              changeOfMud(0.5, {0.4, 0.4, 0.6}, 2.0));
  check::tell("two sands, pores 35 and 45 %, mud 60 %: the same",
              changeOfMud(0.5, {0.35, 0.45, 0.6}, 2.0));
}

/// The current and the deposits on the start floor
struct Setting {
  double water, sand, mud;  // supply (m3/s, grains with pores)
  double bed;               // thickness of the deposits (m)
  double loose;             // their share of sand
};

/// A gully 20 m deep in a slope of 0.15, 3 km long, above a flat basin
struct Gully {
  static constexpr double kSide = 100.0;    // cells (m)
  static constexpr double kFoot = 3000.0;   // end of the slope (m)
  static constexpr double kAxis = 1200.0;   // of the gully, a row of nodes
  static constexpr double kSource = 200.0;  // from the upper edge (m)
  static constexpr int kNx = 68, kNy = 26;  // 6.7 km by 2.5 km
  Grid before, top;
  double highest = -1.0e9, lowest = 1.0e9;  // change of the gully floor
  double worn = 0.0;                        // most rock lost at a node (m)
  TurbidityReport report;

  Gully(bool full, const Setting& c) : top(kNx, kNy) {
    for (int iy = 0; iy < kNy; ++iy) {
      for (int ix = 0; ix < kNx; ++ix) {
        const double x = ix * kSide;
        const double part = (iy * kSide - kAxis) / 200.0;
        // It ends within the last 500 m of the slope, so that its floor
        // falls all the way and has no pit
        const double deep =
          20.0 * std::max(0.0, std::min(1.0, (kFoot - x) / 500.0));
        top(ix, iy) = -200.0 - 0.15 * std::min(x, kFoot) -
                      0.008 * std::max(0.0, x - kFoot) -
                      deep * std::exp(-part * part);
      }
    }
    before = top;
    Strata strata;
    std::string error;
    Strata::make(kNx, kNy, 3, 1, 0.1, strata, error);
    strata.beginLayer();
    const double rock[] = {0.0, 0.3, 0.7};
    const double drape[] = {0.0, c.loose * c.bed, (1.0 - c.loose) * c.bed};
    for (long node = 0; node < static_cast<long>(kNx) * kNy; ++node) {
      strata.setRock(node, rock, error);
      strata.layDown(node, drape);
    }
    strata.beginLayer();
    TurbiditySettings settings;
    settings.cellside = kSide;
    settings.period = 1.0;
    settings.duration = 60.0 * 3600.0;
    settings.diameter = {0.25e-3, 0.12e-3, 0.02e-3};
    settings.settling = {0.03578, 0.01109, 3.0e-4};
    settings.porosity = {0.4, 0.4, 0.4};
    settings.full_duration = full;
    const std::vector<TurbiditySource> sources = {
      {kSource, kAxis, 200.0, c.water, {0.0, c.sand, c.mud}}};
    Grid speed, thickness;
    const std::string name = full ? "in full" : "shortened";
    check::that(name + ": runs",
                runTurbidity(top, strata, 0.0, 1.0, 0.0, 0.0, sources,
                             settings, speed, thickness, report, error));
    for (long node = 0; node < static_cast<long>(kNx) * kNy; ++node) {
      worn = std::max(worn, strata.rockLost(node));
    }
    double worst = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double moved = report.in[k] + report.laid[k] + report.taken[k];
      if (!(moved > 0.0)) continue;
      worst = std::max(worst, std::fabs(report.in[k] - report.laid[k] +
                                        report.taken[k] - report.out[k]) /
                                moved);
    }
    check::below(name + ": volumes of each type", worst, 1.0e-11);
    const int row = static_cast<int>(kAxis / kSide + 0.5);
    for (int ix = 0; ix < kNx; ++ix) {
      const double x = ix * kSide;
      if (x < kSource + 200.0 || x > kFoot) continue;
      const double change = top(ix, row) - before(ix, row);
      highest = std::max(highest, change);
      lowest = std::min(lowest, change);
    }
    check::tell(name + ": increments", report.increments);
    check::tell(name + ": lowest change of the gully floor (m)", lowest);
    check::below(name + ": highest rise of the gully floor (m)", highest,
                 0.5);
  }
};

/// One long event, computed in full and shortened
void twoGullies(const Setting& setting, bool above_rock = false,
                bool required = true) {
  const Gully full(true, setting), brief(false, setting);
  if (above_rock) {
    // Two floors that lie on the rock would agree in any case
    check::that("no rock is lost", full.worn == 0.0 && brief.worn == 0.0);
  }
  const int row = static_cast<int>(Gully::kAxis / Gully::kSide + 0.5);
  double worst = 0.0;
  for (int ix = 0; ix < Gully::kNx; ++ix) {
    const double x = ix * Gully::kSide;
    if (x < Gully::kSource + 200.0 || x > Gully::kFoot) continue;
    worst = std::max(worst, std::fabs(full.top(ix, row) - brief.top(ix, row)));
  }
  const std::string name = "largest distance of the two gully floors (m)";
  if (required) check::below(name, worst, 0.5);
  else check::tell(name, worst);
  check::tell("largest distance of the two floors anywhere (m)",
              arma::abs(full.top - brief.top).max());
}

/// Rock under a drape of mud, with as much sand as mud in the current
void gully() { twoGullies({4000.0, 33.3, 33.3, 0.25, 0.0}); }

/// Twice as much mud as sand in the current. If the mud stayed behind in the
/// loose bed, the floor of the gully would rise by more than a metre in the
/// long event and not at all in the short one.
void gullyMuddyCurrent() { twoGullies({4000.0, 50.0, 100.0, 0.25, 0.0}); }

/// Thick loose deposits with 25 % mud, down to the rock. If the mud stayed
/// behind, the bed would soon turn firm, at another depth in each of the two.
void gullyLooseDeposits() {
  twoGullies({4000.0, 33.3, 33.3, 20.0, 0.75});
}

/// The same loose deposits, thicker, under weak currents that do not reach
/// the rock. With ever shorter increments the deeper of the two gullies
/// tends to a depth of 75 m; a third of that is left below it.
void gullyAboveRock() {
  std::printf("150 m3/s\n");
  twoGullies({150.0, 1.25, 1.25, 100.0, 0.75}, true);
  // This one cuts by about 75 m in one event. A shortened event multiplies
  // each change of the bed, which is too coarse for so much: the distance
  // falls with the time that is computed. So it is only told.
  std::printf("200 m3/s\n");
  twoGullies({200.0, 1.67, 1.67, 100.0, 0.75}, true, false);
}

} // namespace

int main(int count, char** arguments) {
  return check::run({{"goes_with_sand", goesWithSand},
                     {"sand_alone", sandAlone},
                     {"keeps_its_mud", keepsItsMud},
                     {"gully", gully},
                     {"gully_muddy_current", gullyMuddyCurrent},
                     {"gully_loose_deposits", gullyLooseDeposits},
                     {"gully_above_rock", gullyAboveRock}},
                    count, arguments);
}
