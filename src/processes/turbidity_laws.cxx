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

MixtureLaws::MixtureLaws(const Setup& setup) : setup_(setup) {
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
    types_.push_back(type);
  }
}

void MixtureLaws::rates(const double* share, double thickness, double speed,
                        double concentration, double dt, double* erosion,
                        double* fall) const {
  const std::size_t n = types_.size();
  double mud = 0.0;
  double mean = 0.0;    // of ln d
  double square = 0.0;
  double total = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    const double x = types_[k].logDiameter;
    total += share[k];
    mean += share[k] * x;
    square += share[k] * x * x;
    if (types_[k].mud) mud += share[k];
  }
  if (total > 0.0) {
    mean /= total;
    square /= total;
    mud /= total;
  }
  const double shear = std::sqrt(setup_.drag) * speed;
  const double median = std::max(kMudDiameter, dm::exp(mean));
  const double grains =
    std::sqrt(grainDrag(thickness, median, setup_.drag)) * speed;
  if (mud > kCriticalMud) {
    const double rate =
      firmErosion(grains, setup_.mud_strength, setup_.mud_erosion);
    std::fill(erosion, erosion + n, rate);
  } else {
    // ln 2 turns the natural logarithm into the phi scale
    const double sigma =
      std::sqrt(std::max(0.0, square - mean * mean)) / dm::log(2.0);
    const double common =
      fifthPower(sortingFactor(sigma) * grains) / median;
    double sand = 0.0;    // grains of sand per volume of the bed
    double leaves = 0.0;  // the same per area and time
    for (std::size_t k = 0; k < n; ++k) {
      if (types_[k].mud) continue;
      erosion[k] = types_[k].settling * lifted(common * types_[k].lift);
      sand += share[k] * types_[k].solid;
      leaves += share[k] * erosion[k];
    }
    // The mud goes with the sand. Only a bed without any grains has no sand
    // here, because more mud makes it firm.
    const double together = sand > 0.0 ? leaves / sand : 0.0;
    for (std::size_t k = 0; k < n; ++k) {
      if (types_[k].mud) erosion[k] = together * types_[k].solid;
    }
  }
  // dS/dt = E (1 - S / full) with one implicit step for S
  double all = 0.0;
  for (std::size_t k = 0; k < n; ++k) all += share[k] * erosion[k];
  const double full = kDenseLimit * thickness;
  const double dilute = std::max(0.0, 1.0 - concentration / kDenseLimit) /
                        (1.0 + dt * all / full);
  for (std::size_t k = 0; k < n; ++k) erosion[k] *= dilute;

  if (!fall) return;
  // floorRatio with the power of the settling speed taken out
  const double power = shear > 0.0 ? dm::pow(shear, -kFloorPower) : 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    const Type& type = types_[k];
    fall[k] = type.settling *
              (shear > type.lowest
                 ? 1.0 + kFloorFactor * type.carried * power
                 : floorRatio(shear, type.settling));
  }
}

} // namespace stdsa
