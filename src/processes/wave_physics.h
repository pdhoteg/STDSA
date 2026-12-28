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
    Constants of the wave processes
    and of the laws that use them. Compile-time constants only.
\*---------------------------------------------------------------------------*/

#pragma once

namespace stdsa {
namespace wave {

// Density of sea water at 10 °C and 35 ppt, kg/m³ (Soulsby 1997, table 1)
constexpr double kRho = 1027.0;

// Density of the grains, kg/m³ (quartz)
constexpr double kRhoGrain = 2650.0;

// Kinematic viscosity of sea water at 10 °C and 35 ppt, m²/s (Soulsby
// 1997, table 1)
constexpr double kViscosity = 1.36e-6;

// Acceleration of gravity, m/s²
constexpr double kGravity = 9.81;

// Seconds in one ka, 1000 years of 365.25 days of 86400 s
constexpr double kSecondsPerKa = 3.15576e10;

constexpr double kPi = 3.14159265358979323846;

// Above this kh the deep-water values are used: tanh(20)
// differs from 1 by 8e-18, below the rounding of 64 bit numbers
constexpr double kDeepKh = 20.0;

// Battjes and Janssen (1978), eq. 12: H_m = (0.88 / k) tanh(gamma k h / 0.88)
constexpr double kBreakerDepthFactor = 0.88;

// Breaker index gamma = 0.5 + 0.4 tanh(33 s0) (Battjes and Stive 1985, as
// given by Soulsby 1997, eq. 67)
constexpr double kGammaBase = 0.5;
constexpr double kGammaRange = 0.4;
constexpr double kGammaSteepness = 33.0;

// Below this Hrms / H_m the fraction of broken waves is set to 0: there it
// is below 1e-11
constexpr double kLeastBreakingRatio = 0.2;

// alpha_B of Battjes and Janssen (1978), eq. 19, and the value they found
constexpr double kAlphaB = 1.0;

// Swart (1974), eq. 6.73 with its original coefficients and the limit 0.30
// below it: f_w = exp(5.213 r^-0.194 - 5.977) for r > 1.57
constexpr double kSwartLimit = 1.57;       // r at which the two laws meet
constexpr double kSwartRough = 0.3;        // f_w for r <= 1.57
constexpr double kSwartExpFactor = 5.213;  // factor of r^-0.194 in the exponent
constexpr double kSwartExponent = -0.194;  // power of r
constexpr double kSwartOffset = 5.977;     // subtracted in the exponent

// Roughness of a class without its own: k_s = 30 z0, z0 = d / 12 (Soulsby
// 1997, section 3.3), so k_s = 2.5 d
constexpr double kRoughnessPerDiameter = 2.5;

// Bailard (1981): efficiencies of bed load and suspended load and the
// tangent of the angle of internal friction, the values he uses
constexpr double kEpsilonB = 0.21;
constexpr double kEpsilonS = 0.025;
constexpr double kTanPhi = 0.63;

// Porosity of a class without a [compaction] porosity
constexpr double kDefaultPorosity = 0.4;

// Soulsby (1997), eq. 102: W = (nu / d) [(10.36² + 1.049 D*³)^½ − 10.36]
constexpr double kSoulsbyA = 10.36;
constexpr double kSoulsbyB = 1.049;

// Finest grain for the settling law: 0.0625 mm, the limit of sand and silt.
// Finer classes settle in flocs; they use this speed
constexpr double kFinestSand = 6.25e-5;

// Least u_* of the linear friction of the current, m/s: keeps the system
// solvable where the waves do not reach the bed. A choice
constexpr double kLeastFrictionSpeed = 0.01;

}  // namespace wave
}  // namespace stdsa
