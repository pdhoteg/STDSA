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
    Tests of a bed with deposits on a part of the rock: each part is loose or
    firm by its own grains, and the rock wears with a speed of its own
\*---------------------------------------------------------------------------*/

#include "turbidity_check.h"
#include "processes/turbidity_currents.h"

#include <cstdint>
#include <limits>
#include <random>

using namespace stdsa;

namespace {

const double kInfinity = std::numeric_limits<double>::infinity();

/// Even random numbers from 0 to 1, the same with each compiler
struct Dice {
  std::mt19937 random{11};
  double operator()() { return random() / 4294967296.0; }
  /// 10 to a power between `low` and `high`
  double power(double low, double high) {
    return std::pow(10.0, low + (high - low) * (*this)());
  }
};

/// Fractions that sum to 1, some of them 0
std::vector<double> fractions(Dice& dice, int n) {
  std::vector<double> f(n);
  double sum = 0.0;
  for (double& x : f) sum += x = dice() < 0.3 ? 0.0 : dice();
  if (sum == 0.0) sum = f[0] = 1.0;
  for (double& x : f) x /= sum;
  return f;
}

/// Without a speed for the rock nothing has changed: many exchanges of all
/// kinds give the bytes of the code that did not know such a speed
void sameWithoutSpeed() {
  // Only + - * / and exact constants go into the input, so that it is the
  // same on each computer
  std::uint64_t digest = 14695981039346656037ull;  // FNV-1a
  const auto add = [&](const void* data, std::size_t size) {
    const unsigned char* bytes = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < size; ++i) {
      digest = (digest ^ bytes[i]) * 1099511628211ull;
    }
  };
  Dice dice;
  const int n = 4, nodes = 60;
  Strata strata;
  std::string error;
  Strata::make(nodes, 1, n, 1, 0.3, strata, error);
  for (long node = 0; node < nodes; ++node) {
    strata.setRock(node, fractions(dice, n).data(), error);
  }
  const double sizes[] = {1.0e-6, 1.0e-3, 0.1, 1.0, 10.0};
  for (int step = 0; step < 400; ++step) {
    if (step % 20 == 0) strata.beginLayer();
    for (long node = 0; node < nodes; ++node) {
      std::vector<double> load(n), mobility(n);
      const double much = sizes[dice.random() % 4];
      const bool even = dice() < 0.3;  // the same mobility for all
      const double same = dice();
      for (int k = 0; k < n; ++k) {
        load[k] = dice() < 0.3 ? 0.0 : much * dice();
        mobility[k] = even ? same : dice() < 0.2 ? 0.0 : dice();
      }
      const double capacity = sizes[dice.random() % 5] * dice();
      const bool rock = dice() < 0.8;
      BedChange change;
      if (dice() < 0.7) {
        const double rise = dice() < 0.5 ? kInfinity : 0.05 * dice();
        const double fall = dice() < 0.3 ? kInfinity : 0.3 * dice();
        change = strata.exchange(node, load.data(), capacity,
                                 mobility.data(), {rise, fall, rock});
      } else {
        change = strata.exchangeTo(node, load.data(), dice() - 0.6,
                                   mobility.data(), rock);
      }
      add(&change.dz, sizeof(double));
      add(&change.rock, sizeof(double));
      add(load.data(), n * sizeof(double));
    }
  }
  strata.visit(add);
  std::printf("      %016llx\n", static_cast<unsigned long long>(digest));
  // Printed by this case with the files as they were before
  check::that("the bytes of before", digest == 0x80d249e714bb070aull);
}

/// One cell with sand of 0.12 mm and mud under a current
struct Cell {
  TurbiditySettings settings;
  Strata strata;
  Grid top;
  TurbidityFlow flow;
  double height = 5.0, speed = 3.0;   // of the current
  static constexpr double kDepth = 0.1;  // active layer (m)

  /// `rock` and `bed` are the shares of sand in the rock and in the
  /// deposits, `thickness` that of the deposits
  Cell(double rock, double bed, double thickness)
    : top(1, 1), flow(1, 1, 2, 100.0, 0.004) {
    settings.cellside = 100.0;
    settings.diameter = {0.12e-3, 0.02e-3};
    settings.settling = {0.01109, 3.0e-4};
    settings.porosity = {0.4, 0.6};
    std::string error;
    Strata::make(1, 1, 2, 1, kDepth, strata, error);
    const double sheds[] = {rock, 1.0 - rock};
    strata.setRock(0, sheds, error);
    strata.beginLayer();
    const double laid[] = {bed * thickness, (1.0 - bed) * thickness};
    strata.layDown(0, laid);
    top(0, 0) = -100.0;
    flow.setFloor(top, 0.0);
    flow.touch(0, 0);
    flow.thickness(0, 0) = height;
    flow.momentumX(0, 0) = height * speed;
    flow.grains(0, 0, 0) = flow.grains(0, 0, 1) = 0.0;
  }

  /// Speed (m/s, with pores) at which a bed of this share of sand loses a
  /// class if it has nothing else, from the laws one by one
  double rate(double sand, int k) const {
    const double middle = std::exp(sand * std::log(settings.diameter[0]) +
                                   (1.0 - sand) *
                                     std::log(settings.diameter[1]));
    const double shear =
      std::sqrt(grainDrag(height, middle, settings.drag)) * speed;
    const double pores = 1.0 - settings.porosity[k];
    if (1.0 - sand > 0.3) {
      return firmErosion(shear, settings.mud_strength,
                         settings.mud_erosion) / pores;
    }
    const double sigma =
      std::sqrt(sand * (1.0 - sand)) *
      std::log2(settings.diameter[0] / settings.diameter[1]);
    // The mud goes with the only sand, volume with pores for volume
    return settings.settling[0] *
           looseErosion(shear, settings.diameter[0], settings.settling[0],
                        middle, sigma) / (1.0 - settings.porosity[0]);
  }

  /// Speed at which rock of this share of sand wears
  double wear(double sand) const {
    return 1.0 / (sand / rate(sand, 0) + (1.0 - sand) / rate(sand, 1));
  }

  void exchange(double dt, const Grid* lowest = nullptr) {
    TurbidityExchange(flow, strata, settings, 0.0, lowest).run(dt, 1.0);
  }
};

/// Where there is only one part, the rates of the whole surface are right
void bareOrCovered() {
  for (const double thickness : {0.0, 5.0}) {
    for (const double sand : {0.3, 0.9}) {
      for (const double dt : {0.01, 10.0}) {
        Cell cell(sand, thickness > 0.0 ? 1.0 - sand / 2.0 : 0.5, thickness);
        cell.flow.grains(0, 0, 0) = 0.01;
        cell.flow.grains(0, 0, 1) = 0.02;
        // The same by hand, with the rates of the surface as a whole
        Strata strata = cell.strata;
        const MixtureLaws laws(
          {cell.settings.drag, cell.settings.mud_strength,
           cell.settings.mud_erosion, cell.settings.diameter,
           cell.settings.settling, cell.settings.porosity});
        double share[2], erosion[2], fall[2], load[2];
        strata.surface(0, share);
        laws.rates(share, cell.height, cell.speed, 0.03 / cell.height, dt,
                   erosion, fall);
        for (int k = 0; k < 2; ++k) {
          const double pores = 1.0 - cell.settings.porosity[k];
          const double loss = dt * fall[k] / cell.height;
          load[k] =
            cell.flow.grains(0, 0, k) * (loss / (1.0 + loss)) / pores;
          erosion[k] /= pores;
        }
        const BedChange change = strata.exchange(
          0, load, dt, erosion, {kInfinity, kInfinity, true});
        cell.exchange(dt);
        const double scale = std::fabs(change.dz) + change.rock;
        const std::string name =
          std::string(thickness > 0.0 ? "covered" : "bare") + ", sand " +
          (sand < 0.5 ? "0.3" : "0.9") + (dt < 1.0 ? ", short" : ", long");
        check::above(name + ": change (m)", scale, 1.0e-10);
        check::below(name + ": rock lost, difference",
                     std::fabs(cell.strata.rockLost(0) - change.rock) /
                       scale, 1.0e-12);
        double worst = 0.0;
        for (int k = 0; k < 2; ++k) {
          worst = std::max(worst, std::fabs(cell.strata.totals()[k] -
                                            strata.totals()[k]));
        }
        // The totals of a thick bed are rounded to 1e-16 of themselves
        check::below(name + ": deposits, difference",
                     std::max(0.0, worst - 1.0e-15 * thickness) / scale,
                     1.0e-12);
      }
    }
  }
}

/// Deposits on half of the rock lose their grains at their own rate, and the
/// other half of the rock at its own
void halfCovered(double rock, double bed) {
  const double dt = 1.0e-4;  // short: the cover stays the same
  Cell cell(rock, bed, 0.5 * Cell::kDepth);
  const std::vector<double> before = cell.strata.totals();
  cell.exchange(dt);
  const double wear = cell.wear(rock);
  check::tell("speed of the rock (m/s)", wear);
  check::near("rock lost (m)", cell.strata.rockLost(0), 0.5 * wear * dt,
              1.0e-3);
  const double share[] = {bed, 1.0 - bed};
  for (int k = 0; k < 2; ++k) {
    if (!(share[k] > 0.0)) continue;
    check::tell("speed of the class (m/s)", cell.rate(bed, k));
    check::near("deposit lost (m)", before[k] - cell.strata.totals()[k],
                0.5 * share[k] * cell.rate(bed, k) * dt, 1.0e-3);
  }
}

void sandOnFirmRock() {
  halfCovered(0.3, 1.0);
  Cell cell(0.3, 1.0, 0.05);
  check::above("sand moves faster than the rock wears, times",
               cell.rate(1.0, 0) / cell.wear(0.3), 10.0);
}

void mudOnLooseRock() {
  halfCovered(0.9, 0.3);
  Cell cell(0.9, 0.3, 0.05);
  check::above("the rock wears faster than the mud moves, times",
               cell.wear(0.9) / cell.rate(0.3, 0), 10.0);
}

/// One of the two parts cannot move at all
void onePartMoves() {
  // Mud too strong for the current does not wear
  Cell sand(0.3, 1.0, 0.05);
  sand.settings.mud_strength = 1.0e6;
  sand.exchange(1.0);
  check::that("firm rock stays", sand.strata.rockLost(0) == 0.0);
  check::below("the sand on it moves (m)", sand.strata.deposits(0), 0.0499);

  Cell mud(0.9, 0.3, 0.05);
  mud.settings.mud_strength = 1.0e6;
  const double start = mud.flow.floor(0, 0);
  mud.exchange(1.0);
  check::near("the mud stays (m)", mud.strata.deposits(0), 0.05,
              1.0e-12);
  check::above("the loose rock beside it wears (m)", mud.strata.rockLost(0),
               1.0e-4);
  check::near("fall of the floor (m)", start - mud.flow.floor(0, 0),
              mud.strata.rockLost(0), 1.0e-10);

  // Down to a limit, in one long increment: only the rock gives
  Grid lowest(1, 1);
  lowest(0, 0) = -100.1;
  Cell held(0.9, 0.3, 0.05);
  held.settings.mud_strength = 1.0e6;
  held.exchange(1.0e5, &lowest);
  check::below("rock beside mud: distance to the limit (m)",
               std::fabs(held.flow.floor(0, 0) - lowest(0, 0)), 1.0e-9);
  check::below("rock beside mud: rock lost, less 0.1 (m)",
               std::fabs(held.strata.rockLost(0) - 0.1), 1.0e-9);
  check::near("the mud is still there (m)", held.strata.deposits(0), 0.05,
              1.0e-12);

  // In many increments the mud that the rock sheds comes to rest on it
  Cell slow(0.9, 0.3, 0.05);
  slow.settings.mud_strength = 1.0e6;
  double least = 0.0;
  for (int i = 0; i < 2000; ++i) {
    slow.exchange(1.0, &lowest);
    least = std::min(least, slow.flow.floor(0, 0) - lowest(0, 0));
  }
  check::above("never below the limit (m)", least, -1.0e-9);
  check::above("the mud covers more of the rock", slow.strata.cover(0), 0.5);

  // Only the sand gives
  lowest(0, 0) = -100.01;
  Cell loose(0.3, 1.0, 0.05);
  loose.settings.mud_strength = 1.0e6;
  loose.exchange(1.0e3, &lowest);
  check::below("sand on firm rock: distance to the limit (m)",
               std::fabs(loose.flow.floor(0, 0) - lowest(0, 0)), 1.0e-9);
  check::that("sand on firm rock: no rock is lost",
              loose.strata.rockLost(0) == 0.0);
}

/// No layers below the active layer
struct Nothing final : LayersBelow {
  const double* next() override { return nullptr; }
  void restart() override {}
};

/// Random beds with a limit of the fall or the rise
void limits() {
  Dice dice;
  const int n = 3;
  const double depth = 0.5;
  double worst = 0.0, worstClose = 0.0, worstSame = 0.0, lowest = 0.0;
  long limited = 0, rises = 0, still = 0, onlyGrains = 0;
  long above = 0;
  bool finite = true;
  for (int i = 0; i < 200000; ++i) {
    std::vector<double> active(n), load(n), mobility(n);
    const std::vector<double> rock = fractions(dice, n);
    const double cover = dice() < 0.1 ? 0.0 : dice.power(-6.0, 0.0);
    const std::vector<double> bed = fractions(dice, n);
    const double much = dice.power(-6.0, 0.0);
    const bool fixed = dice() < 0.2;  // no grain can move
    bool moves = false;
    for (int k = 0; k < n; ++k) {
      active[k] = bed[k] * cover * depth;
      load[k] = dice() < 0.3 ? 0.0 : much * dice();
      mobility[k] = fixed || dice() < 0.3 ? 0.0 : dice.power(-6.0, 0.0);
      moves = moves || mobility[k] > 0.0;
    }
    Bed place{n, depth, active.data(), rock.data()};
    place.rockSpeed = dice() < 0.2 ? 0.0 : dice.power(-6.0, 0.0);
    still += !moves && place.rockSpeed > 0.0;
    onlyGrains += moves && place.rockSpeed == 0.0;
    std::vector<double> a(n), down(n), out(n), gross(n), carry(n);
    const BedArrays arrays{a.data(), down.data(), out.data(), gross.data(),
                           carry.data()};
    Nothing below;
    BedResult result = exchangeBed(place, below, load.data(),
                                   dice.power(-3.0, 3.0), mobility.data(),
                                   arrays);
    const double part = dice();  // of the change that would be made
    const double limit = result.dz * part;
    const bool wear = result.dz < 0.0;
    limited += wear;
    rises += !wear;
    result = exchangeBedTo(place, below, load.data(), limit, mobility.data(),
                           arrays);
    // If all that can move has left, or nothing can, the bed ends higher
    const bool reached =
      std::isfinite(result.capacity) && (moves || place.rockSpeed > 0.0);
    above += !reached;
    const double end = reached ? limit : result.dz;
    lowest = std::min(lowest, reached ? 0.0 : result.dz - limit + 1.0e-15);
    worst = std::max(worst, std::fabs(result.dz - end));
    double height = 0.0, sank = 0.0;
    for (int k = 0; k < n; ++k) {
      const double from = active[k] + load[k] + rock[k] * result.rock;
      const double to = a[k] + down[k] + out[k];
      finite = finite && std::isfinite(to);
      if (from > 0.0) {
        worstClose = std::max(worstClose, std::fabs(to / from - 1.0));
      }
      lowest = std::min({lowest, a[k], down[k], out[k], result.rock});
      height += a[k] - active[k];
      sank += down[k];
    }
    worst = std::max(worst, std::fabs(height + sank - result.rock - end));
    // The capacity found gives the same change without a limit
    if (reached) {
      const BedResult again = exchangeBed(place, below, load.data(),
                                          result.capacity, mobility.data(),
                                          arrays);
      worstSame = std::max({worstSame, std::fabs(again.dz - limit),
                            std::fabs(again.rock - result.rock)});
    }
  }
  check::above("limits of the fall", limited, 1000);
  check::above("limits of the rise", rises, 1000);
  check::above("only the rock can move", still, 1000);
  check::above("only the grains can move", onlyGrains, 1000);
  check::tell("limits out of reach, because too little can move", above);
  check::that("all values are finite", finite);
  check::that("no value below 0", lowest == 0.0);
  check::below("height against its limit (m)", worst, 1.0e-9);
  check::below("each type closes", worstClose, 1.0e-11);
  check::below("the same with the capacity found (m)", worstSame, 1.0e-9);
}

} // namespace

int main(int count, char** arguments) {
  return check::run({{"same_without_speed", sameWithoutSpeed},
                     {"bare_or_covered", bareOrCovered},
                     {"sand_on_firm_rock", sandOnFirmRock},
                     {"mud_on_loose_rock", mudOnLooseRock},
                     {"one_part_moves", onePartMoves},
                     {"limits", limits}},
                    count, arguments);
}
