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
    Laws and settings for sediment that grows in place

    The rate at which organisms make sediment is the greatest rate of their
    group times factors between 0 and 1: for light, for the motion of the
    water, for suspended sediment, and free curves of the user.

    Light: Bosscher, H., Schlager, W., 1992, Sedimentology 39, 503-512.
    Transfer of dissolved matter to a reef under waves: Falter, J. L. et al.,
    2004, Limnology and Oceanography 49, 1820-1831, in the form of Gruber,
    R. K. et al., 2019, Biogeosciences 16, 1921-1935. Friction under waves:
    Swart, D. H., 1974. Names of the factories: Schlager, W., 2003, Int. J.
    Earth Sciences 92, 445-464. That growth follows the transfer in a
    straight line is an assumption, and so are all curves of the factories
    except the light law.
\*---------------------------------------------------------------------------*/

#pragma once

#include <optional>
#include <string>
#include <vector>

#include "core/piecewise_curve.h"
#include "core/types.h"

namespace stdsa {

/// Light in the water and the need of the organisms
struct LightSettings {
  double extinction = 0.08;   // loss of light in the water, 1/m
  double surface = 2000;      // light at the surface, uE/m2/s
  double saturation = 200;    // light at which growth is nearly greatest
  double tidal_depth = 1;     // growth fades to 0 over these last metres, m
};

/// Need of the organisms for water in motion
struct WaterMotionSettings {
  double full_transfer = 25;  // transfer speed that gives full growth, m/day
  double still_water = 0.05;  // factor in still water
  double roughness = 0.16;    // roughness of the growing surface, m
};

/// Factor for the light at a depth in metres; 0 at and above the sea
double lightFactor(double depth, const LightSettings& s);

/// The light law as a curve against the height relative to the sea, nowhere
/// further than 1e-4 from the law. False with a message if a setting is
/// outside its limits.
bool lightCurve(const LightSettings& s, PiecewiseCurve& depth,
                std::string& error);

/// Friction factor of waves over a rough bed
double waveFriction(double orbital, double period, double roughness);

/// Speed at which dissolved matter reaches the bed under waves, m/day
double transferSpeed(double orbital, double period, double roughness);

/// Factor for the motion of the water, from `still_water` to 1
double waterMotionFactor(double orbital, double period,
                         const WaterMotionSettings& s);

/// Settings of one [[growth]] group as the user gives them. An empty curve
/// or map means that the key is not given.
struct GrowthSettings {
  double factor = 0;                               // m/ka
  std::string factory;
  std::optional<LightSettings> light;
  std::optional<WaterMotionSettings> water_motion;
  std::optional<double> clarity_distance;          // m
  PiecewiseCurve level_curve, time_curve, clarity_curve, energy_curve,
    orbital_curve;
  Grid map;
};

/// The factors of one group after the checks. Empty curves and maps count
/// as 1, but `depth` is never empty.
struct GrowthFactors {
  double rate = 0;                                 // m/ka
  PiecewiseCurve depth;                            // against height - sea
  PiecewiseCurve time, clarity, energy, orbital;
  std::optional<WaterMotionSettings> water_motion;
  Grid map;
};

/// Checks the settings of a group and fills in what its factory gives. The
/// settings of the group itself win. Remarks for the log are added to
/// `notes`.
bool completeGrowth(const GrowthSettings& settings, bool has_waves,
                    GrowthFactors& factors, std::vector<std::string>& notes,
                    std::string& error);

/// The distance over which suspended sediment spreads, one for the run
bool clarityDistance(const std::vector<GrowthSettings>& groups,
                     double& distance, std::string& error);

/// False with a message if a value of a curve of growth is negative
bool checkGrowthCurve(const std::string& name, const PiecewiseCurve& curve,
                      std::string& error);

/// Depth curve of a group without one: 1 under water, 0 from the sea upward
PiecewiseCurve underWaterCurve();

/// Whether a depth curve gives growth at or above the sea
bool growsAboveSea(const PiecewiseCurve& depth);

/// Limit of a curve at x from smaller x. It differs from the value at x only
/// where the curve jumps.
double valueBefore(const PiecewiseCurve& curve, double x,
                   double if_empty = 0);

} // namespace stdsa
