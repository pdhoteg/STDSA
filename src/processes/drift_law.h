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

    The waves come from deep water over straight, parallel contours and lose
    nothing before they break. At the breaker line the water is shallow,
    c = sqrt(g h), and the significant height is a fixed part of the depth.
    The transport there is that of van Rijn (2014, eq. 6) for sand, gravel
    and shingle of 0.1 to 100 mm. It is given as a volume with its pores.

    Angles are in radians, between the waves and the normal of the coast.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

namespace stdsa {

// Significant height over depth at the breaker line (van Rijn 2014: 0.6 to
// 0.8)
constexpr double kBreakerRatio = 0.6;

// Finest grain of the transport law, m
constexpr double kFinestDrift = 1.0e-4;

/// The waves at the breaker line
struct Breaker {
  double depth = 0;     // m
  double height = 0;    // significant height, m
  double celerity = 0;  // m/s
  double angle = 0;     // rad
};

/// Solves for the breaker line to the rounding of 64 bits. `height` and
/// `angle` are those of deep water. All values are 0 without waves toward
/// the coast. The height must be below `steepestHeight`.
Breaker breakerLine(double height, double period, double angle);

/// Deep-water height at which waves straight toward the coast would break
/// before they feel the bed, m
double steepestHeight(double period);

/// Mean slope of Dean's profile from the shore to the given depth, kept
/// within the range of the law, 0.01 to 0.1
double beachSlope(double dean_factor, double depth);

/// Transport of grains of diameter d (m) as dry mass, kg/s
double driftMass(double breaker_height, double diameter, double slope,
                 double breaker_angle);

/// The part of the law that belongs to one grain class: the volume of the
/// class is its share times this times `DriftLaw::at`
double grainFactor(double diameter, double porosity);

/// A transport and its derivative with respect to the deep-water angle
struct DriftRate {
  double value = 0;
  double slope = 0;
};

/// The law of one wave condition, from tables
class DriftLaw {
public:
  /// Makes the tables. `share` is the share of the time of the condition,
  /// `dean_factor` the factor A of Dean's profile, m^(1/3)
  static bool make(double height, double period, double share,
                   double dean_factor, DriftLaw& law, std::string& error);

  /// Transport for a unit grain factor, m³/ka, for a deep-water angle from
  /// 0 to 90 degrees. `loss` is the part of the wave height, 0 to 1, that
  /// is left after the losses before the coast.
  DriftRate at(double angle, double loss) const;

  /// Angle of the greatest transport
  double steepest(double loss) const;

private:
  double findSteepest(double loss) const;

  double strength_ = 0;   // (H g / c0²)² / (2 gamma²)
  double depthUnit_ = 0;  // c0² / g, m
  double factor_ = 0;     // all constant factors of the transport
  double dean_ = 0;       // A^1.5
  double range_ = 0;      // end of the table of `bend_`
  double perStep_ = 0;    // 1 / width of its intervals
  // r = (cos of the breaker angle)^-0.4 and its derivative times the width
  // of an interval, at the ends of the intervals
  std::vector<double> bend_, bendSlope_;
  std::vector<double> steepest_;  // against the loss factor
};

}  // namespace stdsa
