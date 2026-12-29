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
    Laws of turbidity currents
\*---------------------------------------------------------------------------*/

#include "processes/turbidity_laws.h"
#include "core/detmath.h"
#include "core/row_loop.h"

#include <algorithm>
#include <cmath>

namespace stdsa {

namespace {

// Concentration at the floor: Parker et al. (1986), eq. 20
const double kFloorFactor = 31.5;
const double kFloorPower = 1.46;
// Least ratio of shear velocity to settling speed. The law has no limit for
// still water; this only keeps the numbers finite.
const double kLeastShearRatio = 1.0e-3;

// Erosion of loose grains: Garcia and Parker (1993), eqs. 26 to 30
const double kErosion = 1.3e-7;
const double kMostErosion = 0.3;
const double kReynoldsLimit = 2.336;  // where the two branches meet
const double kCoarseFactor = 1.0, kCoarsePower = 0.6;
const double kFineFactor = 0.586, kFinePower = 1.23;
// Mixtures: Garcia and Parker (1991)
const double kSorting = 0.288;
const double kHiding = 0.2;
// Least factor for poor sorting. The law was made for sorted sands and would
// give no erosion at all from a standard deviation of 3.5 phi on.
const double kLeastSorting = 0.2;

// Log law of the velocity: von Karman's constant, the factor 11 for the mean
// over the thickness, and a roughness of 2.5 median diameters
const double kKarman = 0.4;
const double kMeanDepth = 11.0;
const double kRoughness = 2.5;
// Least logarithm: the law means nothing for a film as thin as the grains
const double kLeastLog = 3.0;

// Share of mud above which the bed is bound (van Ledden et al. 2004)
const double kCriticalMud = 0.3;

const double kWaterDensity = 1000.0;  // kg/m3
const double kViscosity = 1.0e-6;     // of water at 20 degrees C (m2/s)

// Settling speed: Soulsby (1997)
const double kSettlingA = 10.36;
const double kSettlingB = 1.049;

const double kGrainEffect = kErosion / kMostErosion;

/// Factor for the size of the grain, f in Z
double sizeFactor(double diameter) {
  const double reynolds =
    std::sqrt(kGrainWeight * diameter) * diameter / kViscosity;
  return reynolds >= kReynoldsLimit
           ? kCoarseFactor * dm::pow(reynolds, kCoarsePower)
           : kFineFactor * dm::pow(reynolds, kFinePower);
}

double fifthPower(double x) {
  const double square = x * x;
  return square * square * x;
}

double sortingFactor(double sigma) {
  return std::max(kLeastSorting, 1.0 - kSorting * sigma);
}

/// e from Z^5
double lifted(double z5) {
  return kErosion * z5 / (1.0 + kGrainEffect * z5);
}

} // namespace

double mixingRate(double richardson) {
  return kMixing / (kMixingShift + richardson);
}

double grainDrag(double thickness, double median, double drag) {
  const double size = std::max(median, kMudDiameter);
  const double logarithm = std::max(
    kLeastLog, dm::log(kMeanDepth * thickness / (kRoughness * size)));
  const double root = kKarman / logarithm;
  return std::min(drag, root * root);
}

double floorRatio(double shear_velocity, double settling) {
  const double ratio = std::max(kLeastShearRatio, shear_velocity / settling);
  return 1.0 + kFloorFactor * dm::pow(ratio, -kFloorPower);
}

double looseErosion(double grain_shear_velocity, double diameter,
                    double settling, double median, double sigma) {
  const double z = sortingFactor(sigma) * (grain_shear_velocity / settling) *
                   sizeFactor(diameter) *
                   dm::pow(diameter / std::max(median, kMudDiameter), kHiding);
  return lifted(fifthPower(z));
}

double firmErosion(double grain_shear_velocity, double strength,
                   double erosion) {
  const double shear =
    kWaterDensity * grain_shear_velocity * grain_shear_velocity;
  return erosion * std::max(0.0, shear / strength - 1.0);
}

double settlingSpeed(double diameter) {
  // Cube of the dimensionless diameter
  const double cube =
    kGrainWeight * diameter * diameter * diameter / (kViscosity * kViscosity);
  return kViscosity / diameter *
         (std::sqrt(kSettlingA * kSettlingA + kSettlingB * cube) -
          kSettlingA);
}

SourceState sourceState(double concentration, double discharge, double fall,
                        double drag) {
  // Weight along the slope less drag and mixing, over speed squared. It
  // rises with the Richardson number.
  const auto excess = [&](double ri) {
    return ri * fall - drag - mixingRate(ri) * (1.0 + ri / 2.0);
  };
  SourceState state;
  state.concentration = concentration;
  double low = 0.0;
  double high = 1.0;  // faster than its waves, or just as fast
  if (excess(high) > 0.0) {
    // 60 halvings bring the interval below the spacing of 64 bit numbers
    for (int i = 0; i < 60; ++i) {
      const double middle = (low + high) / 2.0;
      (excess(middle) > 0.0 ? high : low) = middle;
    }
  }
  state.richardson = high;
  // From Ri = g' h / U^2 and q = U h
  state.speed =
    std::cbrt(kGrainWeight * concentration * discharge / high);
  state.thickness = discharge / state.speed;
  return state;
}

MixtureLaws::MixtureLaws(const Setup& setup)
  : setup_(setup), root_(std::sqrt(setup.drag)) {
  for (std::size_t k = 0; k < setup.diameter.size(); ++k) {
    Type type;
    type.settling = setup.settling[k];
    type.logDiameter = dm::log(setup.diameter[k]);
    type.mud = setup.diameter[k] < kMudDiameter;
    // Z^5 has (d / D50)^(5 * 0.2) = d / D50, so no power is needed later
    type.lift = fifthPower(sizeFactor(setup.diameter[k]) / type.settling) *
                setup.diameter[k];
    type.carried = dm::pow(type.settling, kFloorPower);
    type.lowest = kLeastShearRatio * type.settling;
    type.solid = 1.0 - setup.porosity[k];
    type.still = floorRatio(0.0, type.settling);
    types_.push_back(type);
  }
}

void MixtureLaws::rates(const double* share, double thickness, double speed,
                        double concentration, double dt, double* erosion,
                        double* fall) const {
  double work[kRowWork];
  rates({1, &thickness, &speed, &concentration}, share, dt, erosion, fall,
        work);
}

// Each loop does one thing for all cells, without branches. So the compiler
// can work on several cells at once, and the processor need not wait for one
// cell to end before it begins the next.
void MixtureLaws::rates(const Row& row, const double* share, double dt,
                        double* erosion, double* fall, double* work) const {
  const int n = static_cast<int>(types_.size());
  const long cells = row.cells;
  const double* thickness = row.thickness;
  const double* concentration = row.concentration;
  double* mud = work;               // share of mud
  double* mean = work + cells;      // of ln d
  double* square = work + 2 * cells;
  double* total = work + 3 * cells;
  double* median = work + 4 * cells;
  double* grains = work + 5 * cells;  // shear velocity of the grains
  double* common = work + 6 * cells;  // factor of Z^5 for all types
  double* sand = work + 7 * cells;    // grains of sand per volume of the bed

  std::fill(work, work + 4 * cells, 0.0);
  for (int k = 0; k < n; ++k) {
    const double* f = share + k * cells;
    const double x = types_[k].logDiameter;
    ROW_LOOP
    for (long i = 0; i < cells; ++i) {
      total[i] += f[i];
      mean[i] += f[i] * x;
      square[i] += f[i] * x * x;
    }
    if (!types_[k].mud) continue;
    for (long i = 0; i < cells; ++i) mud[i] += f[i];
  }
  ROW_LOOP
  for (long i = 0; i < cells; ++i) {
    const double divisor = total[i] > 0.0 ? total[i] : 1.0;
    mean[i] /= divisor;
    square[i] /= divisor;
    mud[i] /= divisor;
  }
  for (long i = 0; i < cells; ++i) {
    median[i] = std::max(kMudDiameter, dm::exp(mean[i]));
  }
  for (long i = 0; i < cells; ++i) {
    grains[i] =
      std::sqrt(grainDrag(thickness[i], median[i], setup_.drag)) *
      row.speed[i];
  }

  // The rates of a loose bed. `total` is now what leaves of the sand per
  // area and time.
  double* leaves = total;
  // ln 2 turns the natural logarithm into the phi scale
  const double phi = dm::log(2.0);
  ROW_LOOP
  for (long i = 0; i < cells; ++i) {
    const double variance = square[i] - mean[i] * mean[i];
    const double sigma = std::sqrt(variance > 0.0 ? variance : 0.0) / phi;
    common[i] = fifthPower(sortingFactor(sigma) * grains[i]) / median[i];
    sand[i] = 0.0;
    leaves[i] = 0.0;
  }
  for (int k = 0; k < n; ++k) {
    const Type& type = types_[k];
    if (type.mud) continue;
    const double* f = share + k * cells;
    double* rate = erosion + k * cells;
    ROW_LOOP
    for (long i = 0; i < cells; ++i) {
      rate[i] = type.settling * lifted(common[i] * type.lift);
      sand[i] += f[i] * type.solid;
      leaves[i] += f[i] * rate[i];
    }
  }
  // The mud goes with the sand. Only a bed without any grains has no sand
  // here, because more mud makes it firm.
  double* together = common;
  ROW_LOOP
  for (long i = 0; i < cells; ++i) {
    const bool any = sand[i] > 0.0;
    together[i] = any ? leaves[i] / (any ? sand[i] : 1.0) : 0.0;
  }

  // A firm bed takes the place of a loose one where there is much mud.
  // Then `total` becomes what leaves of all types.
  double* firm = sand;
  double* all = total;
  for (long i = 0; i < cells; ++i) {
    firm[i] = firmErosion(grains[i], setup_.mud_strength, setup_.mud_erosion);
    all[i] = 0.0;
  }
  for (int k = 0; k < n; ++k) {
    const Type& type = types_[k];
    const double* f = share + k * cells;
    double* rate = erosion + k * cells;
    ROW_LOOP
    for (long i = 0; i < cells; ++i) {
      const double loose = type.mud ? together[i] * type.solid : rate[i];
      rate[i] = mud[i] > kCriticalMud ? firm[i] : loose;
      all[i] += f[i] * rate[i];
    }
  }
  // dS/dt = E (1 - S / full) with one implicit step for S
  double* dilute = all;
  ROW_LOOP
  for (long i = 0; i < cells; ++i) {
    const double full = kDenseLimit * thickness[i];
    const double rest = 1.0 - concentration[i] / kDenseLimit;
    dilute[i] = (rest > 0.0 ? rest : 0.0) / (1.0 + dt * all[i] / full);
  }
  for (int k = 0; k < n; ++k) {
    double* rate = erosion + k * cells;
    ROW_LOOP
    for (long i = 0; i < cells; ++i) rate[i] *= dilute[i];
  }

  if (!fall) return;
  // floorRatio with the power of the settling speed taken out
  double* power = work;
  double* shear = work + cells;
  for (long i = 0; i < cells; ++i) {
    shear[i] = root_ * row.speed[i];
    power[i] = shear[i] > 0.0 ? dm::pow(shear[i], -kFloorPower) : 0.0;
  }
  for (int k = 0; k < n; ++k) {
    const Type& type = types_[k];
    double* out = fall + k * cells;
    ROW_LOOP
    for (long i = 0; i < cells; ++i) {
      const double ratio = 1.0 + kFloorFactor * type.carried * power[i];
      out[i] = type.settling * (shear[i] > type.lowest ? ratio : type.still);
    }
  }
}

} // namespace stdsa
