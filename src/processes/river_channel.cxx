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
    Size and transport of a river

    With the resistance law U/u* = a (H/D)^m the depth on a slope S is
    H = [Q / (B a (g S)^½ D^-m)]^(1/(1.5+m)), a power of S. The transport of
    sand is then a power of S too, and that of gravel a function of
    theta = H S / (R D) alone.
\*---------------------------------------------------------------------------*/

#include "processes/river_channel.h"

#include <cmath>

#include "core/detmath.h"

namespace stdsa {

namespace {

const double kGravity = 9.81;      // m/s²
const double kSubmerged = 1.65;    // R: quartz grains in fresh water
const double kViscosity = 1.0e-6;  // m²/s, water at 20 °C

// Boundary of sand and gravel, m (Wentworth)
const double kGravel = 2.0e-3;

// Least diameter for the formulas, m: near the finest sand (0.094 mm) of the
// rivers behind them
const double kFinest = 1.0e-4;

// Sand rivers: width and load in flood, Wilkerson and Parker (2011), eqs.
// 21a and 42
const double kSandWidth = 0.00398;
const double kSandWidthQ = 0.269;        // power of the discharge number
const double kSandWidthR = 0.494;        // power of the grain number
const double kSandLoad = 80.5;
const double kSandLoadViscosity = 0.633;
const double kSandLoadDiameter = 0.0455;
const double kSandLoadDischarge = 0.602;
const double kSandLoadGravity = -0.118;
const double kSandLoadDensity = -0.317;

// Resistance of sand rivers, U/u* = a (H/D)^m, a = 0.144 (grain number)^0.197
const double kSandResistance = 0.144;
const double kSandResistanceR = 0.197;
const double kSandResistancePower = 0.413;

// Engelund and Hansen (1967): 0.05 / C_f theta^2.5
const double kEngelundHansen = 0.05;
const double kEngelundHansenPower = 2.5;

// Gravel rivers, Parker et al. (2007): width, resistance, transport, stress
// at which the grains begin to move, and load in flood
const double kGravelWidth = 4.63;
const double kGravelWidthQ = 0.0667;
const double kGravelResistance = 3.71;
const double kGravelResistancePower = 0.263;
const double kGravelTransport = 11.2;
const double kGravelPower = 1.5;
const double kGravelExcessPower = 4.5;
const double kGravelCritical = 0.0143;
const double kGravelCriticalQ = 0.0561;
const double kGravelLoad = 0.00330;
const double kGravelLoadQ = 0.551;

// Both kinds: width goes with Q^0.4 g^-0.2 times a function of the numbers
const double kWidthDischarge = 0.4;
const double kWidthGravity = -0.2;

// Power of H in Q = U B H without the resistance law: H^½ from u*, H from
// the area
const double kDepthPower = 1.5;

// Bound of the search for the slope of gravel rivers. Halving an interval
// in 64 bits needs about 60 steps; this is a guard against a dead loop.
const int kMaxSteps = 200;

/// theta^1.5 (1 - critical/theta)^4.5 and its derivative
double gravelLaw(double theta, double critical, double& derivative) {
  if (!(theta > critical)) {
    derivative = 0.0;
    return 0.0;
  }
  const double ratio = critical / theta;
  const double excess = 1.0 - ratio;
  const double value = dm::pow(theta, kGravelPower) *
                       dm::pow(excess, kGravelExcessPower);
  derivative =
    value / theta * (kGravelPower + kGravelExcessPower * ratio / excess);
  return value;
}

/// theta at which the law of gravel has the given value, above 0
double solveGravel(double value, double critical) {
  // Without the critical stress theta would be value^(1/1.5), below the root
  double low = std::fmax(critical, dm::pow(value, 1.0 / kGravelPower));
  double high = low * 2.0 + critical;
  double derivative = 0.0;
  for (int i = 0; i < kMaxSteps && gravelLaw(high, critical, derivative) < value;
       ++i) {
    low = high;
    high *= 2.0;
  }
  double theta = high;
  for (int i = 0; i < kMaxSteps; ++i) {
    const double error = gravelLaw(theta, critical, derivative) - value;
    if (error > 0.0) high = theta; else low = theta;
    double next = derivative > 0.0 ? theta - error / derivative : low;
    if (!(next > low && next < high)) next = low + (high - low) / 2.0;
    if (next == theta || !(next > low && next < high)) break;
    theta = next;
  }
  return theta;
}

} // namespace

bool RiverChannel::make(double discharge, double diameter, RiverChannel& out,
                        std::string& error) {
  if (!std::isfinite(discharge) || !(discharge > 0.0)) {
    error = "the water of a river must be above 0 m3/s";
    return false;
  }
  if (!std::isfinite(diameter) || !(diameter > 0.0)) {
    error = "the grain diameter of a river must be above 0";
    return false;
  }
  const double grain = std::fmax(diameter, kFinest);
  const double grainSpeed = std::sqrt(kSubmerged * kGravity * grain);
  const double grainNumber = grainSpeed * grain / kViscosity;
  const double flowNumber =
    discharge / (std::sqrt(kGravity * grain) * grain * grain);
  const double widthScale = dm::pow(discharge, kWidthDischarge) *
                            dm::pow(kGravity, kWidthGravity);

  RiverChannel made;
  made.gravel_ = grain >= kGravel;
  double resistance;  // a and m of U/u* = a (H/D)^m
  double power;
  if (made.gravel_) {
    made.width_ =
      kGravelWidth * dm::pow(flowNumber, kGravelWidthQ) * widthScale;
    resistance = kGravelResistance;
    power = kGravelResistancePower;
    made.floodLoad_ = kGravelLoad * dm::pow(flowNumber, kGravelLoadQ) *
                      std::sqrt(kGravity * grain) * grain * grain;
  } else {
    made.width_ = kSandWidth * dm::pow(flowNumber, kSandWidthQ) *
                  dm::pow(grainNumber, kSandWidthR) * widthScale;
    resistance = kSandResistance * dm::pow(grainNumber, kSandResistanceR);
    power = kSandResistancePower;
    made.floodLoad_ = kSandLoad * dm::pow(kViscosity, kSandLoadViscosity) *
                      dm::pow(grain, kSandLoadDiameter) *
                      dm::pow(discharge, kSandLoadDischarge) *
                      dm::pow(kGravity, kSandLoadGravity) *
                      dm::pow(kSubmerged, kSandLoadDensity);
  }

  // H = depthFactor S^-depthPower
  const double root = 1.0 / (kDepthPower + power);
  made.depthPower_ = 0.5 * root;  // 0.5: u* goes with S^½
  made.depthFactor_ =
    dm::pow(discharge / (made.width_ * resistance * std::sqrt(kGravity) *
                         dm::pow(grain, -power)), root);
  made.stressPower_ = 1.0 - made.depthPower_;
  made.stressFactor_ = made.depthFactor_ / (kSubmerged * grain);

  if (made.gravel_) {
    made.critical_ = kGravelCritical * dm::pow(flowNumber, kGravelCriticalQ);
    made.factor_ = made.width_ * kGravelTransport * grainSpeed * grain;
    const double theta =
      solveGravel(made.floodLoad_ / made.factor_, made.critical_);
    made.slope_ = dm::pow(theta / made.stressFactor_, 1.0 / made.stressPower_);
  } else {
    // 1/C_f = (U/u*)² = a² (H/D)^2m, also a power of S
    made.power_ = kEngelundHansenPower * made.stressPower_ -
                  2.0 * power * made.depthPower_;
    made.factor_ =
      made.width_ * kEngelundHansen * resistance * resistance *
      dm::pow(made.depthFactor_ / grain, 2.0 * power) *
      dm::pow(made.stressFactor_, kEngelundHansenPower) * grainSpeed * grain;
    made.slope_ = dm::pow(made.floodLoad_ / made.factor_, 1.0 / made.power_);
  }
  made.depth_ = made.depthAt(made.slope_);
  if (!std::isfinite(made.depth_) || !std::isfinite(made.factor_) ||
      !(made.depth_ > 0.0) || !(made.slope_ > 0.0)) {
    error = "the size of the river is out of the range of numbers";
    return false;
  }
  out = made;
  return true;
}

double RiverChannel::depthAt(double slope) const {
  return depthFactor_ * dm::pow(slope, -depthPower_);
}

double RiverChannel::transport(double slope, double& derivative) const {
  derivative = 0.0;
  if (!(slope > 0.0)) return 0.0;
  if (!gravel_) {
    const double load = factor_ * dm::pow(slope, power_);
    derivative = power_ * load / slope;
    return load;
  }
  const double theta = stressFactor_ * dm::pow(slope, stressPower_);
  const double load = factor_ * gravelLaw(theta, critical_, derivative);
  derivative *= factor_ * stressPower_ * theta / slope;
  return load;
}

} // namespace stdsa
