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
    Early cementation ([cementation]): grains of the sediments listed in
    from turn into the cemented sediments listed in to (one each), in the
    layers near the surface.

    Marine cementation works on the layers within marine_depth m of the
    sea floor while the water over them is at most marine_max_depth m
    deep (warm shallow sea; where deposition is slow a layer stays longer
    in the zone and becomes a hardground). Meteoric cementation works on
    the layers within meteoric_depth m of the surface while it is above
    the sea. The time a node spends in each setting is measured on the
    sea-level curve (kSamples levels through the step). Over a time t at
    a rate r (1/ka) the part 1 - exp(-r t) of the uncemented grains in the
    zone is cemented; a layer partly in the zone is cemented in proportion.
    Thickness and the surface do not change: the cemented grains keep their
    volume and take the properties of their new sediment (its diameter for
    transport, its porosity for compaction, whether it is soluble).
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/column_grid.h"

#include <vector>

namespace stdsa {

struct CementationInput {
  Vec from; // from: sediments that are cemented (1 = SED1, ...)
  Vec to; // to: the cemented sediment of each (1 = SED1, ...)
  float marine_rate = 0; // marine_rate: part cemented per ka (1/ka)
  float marine_depth = 1; // marine_depth: zone below the sea floor (m)
  float marine_max_depth = 30; // marine_max_depth: deepest water (m)
  float meteoric_rate = 0; // meteoric_rate: part cemented per ka (1/ka)
  float meteoric_depth = 10; // meteoric_depth: zone below the surface (m)
  Curve time_curve; // time_curve: factor of both rates vs time
};

inline bool cementationOn(const CementationInput& in) {
  return in.marine_rate > 0 || in.meteoric_rate > 0;
}

/// Cement the layers near the surface from begin to end (ka); cemented
/// gets the thickness (m) cemented at each node added to; returns the
/// volume cemented (m3).
double cementColumns(const Grid& top, ColumnGrid& columns, float cellside,
  float begin, float end, const Curve& sealevel_curve,
  const CementationInput& in, Grid& cemented);

/// Cemented part (0 to 1) of the deposit of each step at the end of the
/// run: layers[k] holds the number of layers of each column at the end of
/// step k (k = 0: the start); the deposit of step k is the layers between
/// the fewest the column had from step k - 1 on and the fewest from step k
/// on (erosion takes whole layers off the top). frac gets one slice per
/// step (0 where nothing of the step is left).
void cementedFractions(const ColumnGrid& columns,
  const std::vector<Grid>& layers, const CementationInput& in,
  Volume& frac);

} // namespace stdsa
