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
    Mechanical compaction of the sediment columns under their own burial

    Porosity falls with burial depth z (m) by phi(z) = phi0 * exp(-z / c)
    (Athy's law), with phi0 and c for each sediment type; a layer takes the
    thickness-weighted mean of its sediments. The solid in a layer is kept:
    a layer whose top goes deeper thins until it holds the same solid at
    its new depth. Layers do not swell when erosion unloads them.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

#include "../core/column_grid.h"

namespace stdsa {

struct CompactionInput {
  Vec porosity; // porosity: surface porosity per sediment (0..1)
  Vec decay; // decay_length: depth at which the porosity falls to 1/e
             // of its surface value, per sediment (m)
};

/// Whether compaction is asked for (any surface porosity above 0)
bool compactionOn(const CompactionInput& in);

/// Thickness a layer of thickness h with its top at depth z1 has when its
/// top is at depth z2 >= z1 (phi0, c: porosity law of the layer)
double compactedThickness(double h, double z1, double z2, double phi0,
  double c);

/// Compact every column. top_start is the surface at the start of the
/// step: what lies within (top - top_start) of the top was laid down in
/// this step and starts at the surface porosity; older sediment had its
/// present depth less that. top is lowered by the thickness lost.
/// surfaces: the surfaces written so far; surface k now lies at
/// surfaces[k] + offset - shifts[k] (offset: empty for none). Where the
/// sediment below surface k thins, shifts[k] grows by as much. Where
/// surface k lies above top_min (the lowest top of the step), erosion cut
/// it: cut[k] is set there and it no longer moves (the later surfaces
/// mark the horizon there).
void compactColumns(Grid& top, ColumnGrid& columns, const Grid& top_start,
  const Grid& top_min, const CompactionInput& in,
  const std::vector<Grid>& surfaces, const Grid& offset,
  std::vector<Grid>& shifts, std::vector<ByteGrid>& cut);

} // namespace stdsa
