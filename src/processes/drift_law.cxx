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
    Sand and gravel carried along a coast by the waves of one condition

    With x = c_b / c0 and s = sin of the deep-water angle, Snell's law, the
    energy flux and H_b = gamma h_b become one equation,

        x^5 sqrt(1 - x² s²) = P,   P = (H g / c0²)² cos(angle) / (2 gamma²).

    Only roots with x <= 1 are waves that come from deep water: there the
    left side crosses P once, at the greatest depth where such waves break.
    (For x > 1 the shallow-water celerity would exceed that of deep water,
    and there is a second root without a meaning.)

    With W = x² s² = sin² of the breaker angle and Z = P^0.4 s² the equation
    is W = Z (1 - W)^-0.2. So everything follows from one smooth function of
    one number, r(Z) = (1 - W)^-0.2. It is tabulated over the values of Z
    that the condition reaches between 0 and 90 degrees and for any loss,
    and the derivative with respect to the angle follows by the chain rule.
\*---------------------------------------------------------------------------*/

#include "processes/drift_law.h"

#include <algorithm>
#include <cmath>

#include "core/detmath.h"
#include "processes/wave_physics.h"

namespace stdsa {

using namespace wave;

namespace {

// Van Rijn (2014), eq. 6:
// Q = 0.00018 rho_s g^0.5 tan(beta)^0.4 d^-0.6 H_b^3.1 sin(2 alpha_b)
const double kLawFactor = 0.00018;
const double kSlopePower = 0.4;
const double kGrainPower = -0.6;
const double kHeightPower = 3.1;

// Range of the slopes of the law
const double kLeastSlope = 0.01;
const double kLargestSlope = 0.1;

// tan(beta) = A^1.5 h^-0.5: power of h in tan(beta)^0.4
const double kDeanPower = 1.5;
const double kDepthPower = -0.5 * kSlopePower;

// cos^0.4 sin² of an angle is largest at cos² = 1/6
const double kTurnCosine2 = 1.0 / 6.0;

// Intervals of the tables
const int kIntervals = 1024;

// Halvings of an interval that leave only rounding: 53 bits, and some more
// for a root near 0
const int kHalvings = 80;

// Halvings for the angle of the greatest transport: 90 degrees / 2^40
const int kAngleHalvings = 40;

// Newton's method for W: from Z it needs at most 6 steps over the range
const int kNewtonSteps = 50;
const double kNewtonTolerance = 1.0e-16;

double deepCelerity(double period) {
  return kGravity * period / (2.0 * kPi);
}

/// W = Z (1 - W)^-0.2, the smaller root. Newton's method for the concave
/// function W (1 - W)^0.2 - Z, which rises below the root, from the left
double solveTurn(double z) {
  double w = z;
  for (int i = 0; i < kNewtonSteps; ++i) {
    const double rest = 1.0 - w;
    const double power = dm::pow(rest, 0.2);
    const double slope = power * (1.0 - 0.2 * w / rest);
    const double next = w - (w * power - z) / slope;
    const double change = std::fabs(next - w);
    w = next;
    if (change <= kNewtonTolerance) break;
  }
  return w;
}

}  // namespace

double steepestHeight(double period) {
  const double c0 = deepCelerity(period);
  return std::sqrt(2.0) * kBreakerRatio * c0 * c0 / kGravity;
}

Breaker breakerLine(double height, double period, double angle) {
  Breaker b;
  const double cosine = dm::cos(angle);
  if (!(height > 0.0) || !(cosine > 0.0)) return b;
  const double sine = dm::sin(angle);
  const double c0 = deepCelerity(period);
  const double unit = c0 * c0 / kGravity;
  const double steep = height / (unit * kBreakerRatio);
  const double p = 0.5 * steep * steep * cosine;
  // The left side is below P between 0 and the root and above it up to 1
  double low = 0.0, high = 1.0;
  for (int i = 0; i < kHalvings; ++i) {
    const double x = 0.5 * (low + high);
    const double x2 = x * x;
    const double left =
        x2 * x2 * x * std::sqrt(std::max(0.0, 1.0 - x2 * sine * sine));
    if (left < p) low = x; else high = x;
  }
  const double x = 0.5 * (low + high);
  b.celerity = c0 * x;
  b.depth = x * x * unit;
  b.height = kBreakerRatio * b.depth;
  b.angle = std::asin(std::max(-1.0, std::min(1.0, x * sine)));
  return b;
}

double beachSlope(double dean_factor, double depth) {
  if (!(depth > 0.0)) return kLargestSlope;
  const double slope = dm::pow(dean_factor, kDeanPower) / std::sqrt(depth);
  return std::min(kLargestSlope, std::max(kLeastSlope, slope));
}

double driftMass(double breaker_height, double diameter, double slope,
                 double breaker_angle) {
  return kLawFactor * kRhoGrain * std::sqrt(kGravity) *
         dm::pow(slope, kSlopePower) * dm::pow(diameter, kGrainPower) *
         dm::pow(breaker_height, kHeightPower) *
         dm::sin(2.0 * breaker_angle);
}

double grainFactor(double diameter, double porosity) {
  return dm::pow(diameter, kGrainPower) / (1.0 - porosity);
}

bool DriftLaw::make(double height, double period, double share,
                    double dean_factor, DriftLaw& law, std::string& error) {
  if (!(height >= 0.0) || !std::isfinite(height) || !(period > 0.0) ||
      !std::isfinite(period) || !(share >= 0.0) || !(share <= 1.0)) {
    error = "a wave condition needs a height of at least 0, a period above 0 "
            "and a share of the time from 0 to 1";
    return false;
  }
  if (!(dean_factor > 0.0) || !std::isfinite(dean_factor)) {
    error = "the factor of Dean's profile must be above 0";
    return false;
  }
  if (!(height < steepestHeight(period))) {
    error = "a wave condition is too steep: its waves would break in deep "
            "water";
    return false;
  }
  const double c0 = deepCelerity(period);
  law.depthUnit_ = c0 * c0 / kGravity;
  const double steep = height / (law.depthUnit_ * kBreakerRatio);
  law.strength_ = 0.5 * steep * steep;
  law.dean_ = dm::pow(dean_factor, kDeanPower);
  law.factor_ = share * kLawFactor * std::sqrt(kGravity) * kSecondsPerKa *
                dm::pow(kBreakerRatio, kHeightPower);
  law.range_ = dm::pow(kTurnCosine2, 0.2) * (1.0 - kTurnCosine2) *
               dm::pow(law.strength_, 0.4);
  law.bend_.assign(kIntervals + 1, 1.0);
  law.bendSlope_.assign(kIntervals + 1, 0.0);
  law.steepest_.assign(kIntervals + 1, 0.0);
  if (!(height > 0.0)) {
    law.range_ = law.perStep_ = 0.0;
    return true;
  }
  const double step = law.range_ / kIntervals;
  law.perStep_ = kIntervals / law.range_;
  for (int i = 0; i <= kIntervals; ++i) {
    const double w = solveTurn(step * i);
    const double r = dm::pow(1.0 - w, -0.2);
    const double turn = r / (1.0 - 0.2 * w / (1.0 - w));  // dW / dZ
    law.bend_[i] = r;
    law.bendSlope_[i] = 0.2 * r / (1.0 - w) * turn * step;
  }
  for (int i = 1; i <= kIntervals; ++i)
    law.steepest_[i] =
        law.findSteepest(static_cast<double>(i) / kIntervals);
  law.steepest_[0] = law.steepest_[1];
  return true;
}

DriftRate DriftLaw::at(double angle, double loss) const {
  DriftRate rate;
  const double cosine = dm::cos(angle);
  if (!(range_ > 0.0) || !(loss > 0.0) || !(cosine > 0.0)) return rate;
  const double sine = dm::sin(angle);
  const double p = strength_ * loss * loss * cosine;
  const double p5 = dm::pow(p, 0.2);  // x for waves that do not turn
  const double p4 = p5 * p5;          // P^0.4
  const double z = p4 * sine * sine;

  // r(Z), cubic between the ends of the interval
  const double place = std::min(z * perStep_, double(kIntervals));
  const int i = std::min(static_cast<int>(place), kIntervals - 1);
  const double t = place - i;
  const double rise = bend_[i + 1] - bend_[i];
  const double a = bendSlope_[i] - rise;
  const double b = rise - bendSlope_[i + 1];
  const double r = bend_[i] + t * rise + t * (1.0 - t) * (a * (1.0 - t) + b * t);

  const double w = z * r;
  const double rest = 1.0 - w;
  const double turn = r / (1.0 - 0.2 * w / rest);    // dW / dZ
  const double x = p5 * std::sqrt(r);
  const double depth = x * x * depthUnit_;
  const double root = std::sqrt(rest);               // cos of breaker angle
  // tan(beta)^0.4 h^3.1, and its power of h
  const double beach = dean_ / std::sqrt(depth);
  double power = kHeightPower;
  double amount;
  if (beach > kLeastSlope && beach < kLargestSlope) {
    power += kDepthPower;
    amount = dm::pow(dean_, kSlopePower) * dm::pow(depth, power);
  } else {
    amount = dm::pow(beach <= kLeastSlope ? kLeastSlope : kLargestSlope,
                     kSlopePower) * dm::pow(depth, power);
  }
  const double scale = 2.0 * factor_ * amount;
  const double y = x * sine;                         // sin of breaker angle
  rate.value = scale * y * root;

  const double dlnP = -sine / cosine;
  const double dz = 0.4 * z * dlnP + 2.0 * p4 * sine * cosine;
  const double dw = turn * dz;
  const double dlnx = 0.2 * dlnP + 0.1 * dw / rest;
  const double dy = y * dlnx + x * cosine;
  rate.slope =
      scale * (2.0 * power * dlnx * y * root + dy * root - 0.5 * y * dw / root);
  return rate;
}

/// The transport rises up to this angle and falls beyond it
double DriftLaw::findSteepest(double loss) const {
  double low = 0.0, high = 0.5 * kPi;
  for (int i = 0; i < kAngleHalvings; ++i) {
    const double angle = 0.5 * (low + high);
    if (at(angle, loss).slope > 0.0) low = angle; else high = angle;
  }
  return 0.5 * (low + high);
}

double DriftLaw::steepest(double loss) const {
  const double place =
      std::min(1.0, std::max(0.0, loss)) * kIntervals;
  const int i = std::min(static_cast<int>(place), kIntervals - 1);
  const double t = place - i;
  return steepest_[i] * (1.0 - t) + steepest_[i + 1] * t;
}

}  // namespace stdsa
