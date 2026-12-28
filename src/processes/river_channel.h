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

    A river of one thread is described by its discharge in flood and the
    diameter of its sand or gravel. From these follow its width, its depth and
    slope in flood, and the grains that it carries on a given slope. Volumes
    are volumes of grains, without pores.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>

namespace stdsa {

/// Size and transport of a river with discharge Q (m³/s, in flood) and grain
/// diameter D (m). Below 2 mm it is a sand river, else a gravel river. A
/// diameter below 0.1 mm is taken as 0.1 mm.
class RiverChannel {
public:
  static bool make(double discharge, double diameter, RiverChannel& out,
                   std::string& error);

  double width() const { return width_; }          // B, m
  double depth() const { return depth_; }          // H0, m
  double slope() const { return slope_; }          // S0
  double floodLoad() const { return floodLoad_; }  // Q_T,bf, m³/s of grains

  /// Depth of the flood on a slope above 0, m
  double depthAt(double slope) const;

  /// Q_T(S) in m³/s of grains, and its derivative
  double transport(double slope, double& derivative) const;

private:
  bool gravel_ = false;
  double width_ = 0.0;
  double depth_ = 0.0;
  double slope_ = 0.0;
  double floodLoad_ = 0.0;
  double depthFactor_ = 0.0;     // depth = depthFactor S^-depthPower
  double depthPower_ = 0.0;
  double factor_ = 0.0;          // sand: Q_T = factor S^power
  double power_ = 0.0;           // gravel: Q_T = factor f(theta)
  double stressFactor_ = 0.0;    // theta = stressFactor S^stressPower
  double stressPower_ = 0.0;
  double critical_ = 0.0;        // theta at which gravel begins to move
};

} // namespace stdsa
