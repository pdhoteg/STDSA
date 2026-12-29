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
    Wave field of one wave condition on the grid

    Linear waves march their energy flux F = E c_g cos(alpha) / cos(alpha0)
    across the grid along their direction, line by line. They turn by
    Snell's law against the local depth contours, lose energy to breaking
    (Battjes and Janssen 1978) and to bed friction (Swart 1974), and give
    all that is left to the first dry node.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/types.h"
#include "processes/piecewise.h"

namespace stdsa {

struct WaveCondition {
  double azimuth = 0;  // degrees clockwise from north, where the waves come from
  double height = 0;   // significant height Hs in deep water, m, >= 0
  double period = 0;   // peak period, s, > 0
  double share = 1;    // share of the time, (0, 1]
};

struct WaveFieldSettings {
  double cellside = 0;   // m
  double sea_level = 0;  // m
  bool bed_friction = true;  // false: no loss to the bed (for tests only)
};

/// Result of one condition at each node
struct WaveFieldResult {
  Grid energy;        // E, J/m²
  Grid hrms;          // m
  Grid orbital;       // u_b, m/s
  Grid friction;      // f_w
  Grid breaking;      // D_b, W/m²
  Grid bed_loss;      // D_f, W/m²
  Grid dir_x, dir_y;  // e
  Grid celerity;      // c, m/s
  Grid normal_x, normal_y;  // n, unit normal of the contours used
  Grid contours;      // w = min(1, |grad z| / 1e-3), the flat-bed blend
  double flux_in = 0, flux_out = 0;  // W, over the edges
};

/// Gradient of the smoothed bed at each node, dz/dx and dz/dy
struct BedGradient {
  Grid x, y;
};

/// The gradient that points toward the shore: that of the bed smoothed over
/// sigma = max(3 cells, L0 / 2, 0.2 h / |grad z|), with h the depth of the
/// node, grad z the gradient found, so that h / |grad z| is the distance to
/// the shore on a plane bed, and L0 the longest deep-water wave length of
/// the conditions with a height above 0. It depends on the bed and on L0
/// only: make it once per step and give it to `waveField` for every
/// condition. Dry nodes, and nodes deeper than L0 / 2, use the least sigma.
bool shoreGradient(const Grid& bed,
                   const std::vector<WaveCondition>& conditions,
                   const WaveFieldSettings& settings, BedGradient& toShore,
                   std::string& error);

/// Wave field of one condition. `roughness` is k_s at each node (m),
/// `toShore` what shoreGradient gives for the step.
bool waveField(const Grid& bed, const Grid& roughness,
               const WaveCondition& condition,
               const WaveFieldSettings& settings, const BedGradient& toShore,
               WaveFieldResult& result, std::string& error);

/// The same for a step with this condition alone
bool waveField(const Grid& bed, const Grid& roughness,
               const WaveCondition& condition,
               const WaveFieldSettings& settings, WaveFieldResult& result,
               std::string& error);

/// Wave number for period T and depth h; 0 for h <= 0
double waveNumber(double period, double depth);

/// Breaker index gamma of a condition
double breakerIndex(double height, double period);

/// Largest height H_m that depth h allows, for wave number k
double largestHeight(double k, double depth, double gamma);

/// Fraction of broken waves Q_b for Hrms / H_m
double brokenFraction(double ratio);

/// The linear wave of one condition at one depth h
struct WaveAtDepth {
  double kh = 0;        // k h
  double per_cg = 0;    // 1 / c_g, s/m
  double largest = 0;   // H_m, m
  double per_sinh = 0;  // 1 / sinh(k h)
};

/// Linear waves of one condition against depth. The parts of them that
/// depend on sqrt(omega² h / g) alone are smooth and near 1 in shallow
/// water: they come from piecewise polynomials, with a relative error below
/// 1e-12 (test "tables"). Beyond the deep-water depth, k h = 20, the values
/// are found directly.
class DepthTable {
public:
  DepthTable() = default;
  DepthTable(double period, double gamma);

  /// The wave at depth h > 0
  WaveAtDepth at(double depth) const;

  /// kh at depth h; 0 for h <= 0
  double kh(double depth) const;
  /// u_b of waves of height Hrms at depth h > 0, m/s
  double orbital(double hrms, double depth) const;
  /// H_m at depth h > 0, m
  double largestHeight(double depth) const;

  double omega() const { return omega_; }

private:
  double omega_ = 0, gamma_ = 0;
  double deep_ = 0;  // depth from which on the water is deep, m
  // kh, 1 / c_g, H_m and 1 / sinh kh by their shapes in shallow water
  Piecewise<4> parts_;
};

/// Unit vector (east, north) the waves of azimuth A travel in, computed so
/// that turning A by a multiple of 90 degrees or mirroring it gives the
/// same numbers turned or mirrored
void waveDirection(double azimuth, double& dx, double& dy);

/// Maps of a step, the conditions weighted by their shares
struct WaveMaps {
  Grid energy;           // WAVE_ERG_MAP, W/m²
  Grid energy_x;         // WAVE_ERGVX_MAP, W/m²
  Grid energy_y;         // WAVE_ERGVY_MAP, W/m²
  Grid height;           // WAVE_HEIGHT_MAP, m
  Grid orbital;          // WAVE_ORBITAL_MAP, m/s
};

void waveMaps(const std::vector<WaveCondition>& conditions,
              const std::vector<WaveFieldResult>& fields, WaveMaps& maps);

}  // namespace stdsa
