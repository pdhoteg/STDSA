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
    Sediment moved by waves: friction
    factor after Swart (1974), settling speed after Soulsby (1997, eq. 102)
    and the down-slope diffusivity of each grain class from Bailard's
    (1981) energetics total load.

    Diameters, roughness and speeds are in SI units: m and m/s.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "processes/shoreface.h"
#include "processes/wave_field.h"

namespace stdsa {

/// Wave friction factor f_w for orbital velocity u_b (m/s), period T (s)
/// and roughness k_s (m), Swart (1974), eq. 6.73
double swartFriction(double orbital, double period, double roughness);

/// Settling speed (m/s) of grains of the given diameter (m); own_speed <=
/// 0: eq. 102, with 0.0625 mm for finer grains
double settlingSpeed(double diameter, double own_speed);

/// Bailard diffusivity of one class for one condition (m²/ka),
/// without the share of the time
double bailardDiffusivity(double orbital, double friction, double settling,
                          double porosity);

/// Bailard's longshore coefficient of one class for one condition (section
/// 7.2): Q_k / |V| in m/ka, without the share of the time
double bailardLongshore(double orbital, double friction, double settling,
                        double porosity);

/// Roughness of a node from its active layer. `diameter` and
/// `class_roughness` have one value per class; a roughness <= 0 means 2.5 d
void bedRoughness(const Strata& strata, const std::vector<double>& diameter,
                  const std::vector<double>& class_roughness, Grid& ks);

/// The depth tables of the conditions
std::vector<DepthTable> depthTables(
    const std::vector<WaveCondition>& conditions);

/// Fills `d` as DiffusivityAt requires, with u_b and H_m at
/// the current depth from the tables of the conditions
void waveDiffusivity(const std::vector<WaveCondition>& conditions,
                     const std::vector<DepthTable>& tables,
                     const std::vector<WaveFieldResult>& fields,
                     const std::vector<double>& settling,
                     const std::vector<double>& porosity, const Grid& ks,
                     double sea_level, const Grid& top, int classes, double* d);

/// The same, with the tables made for this call
void waveDiffusivity(const std::vector<WaveCondition>& conditions,
                     const std::vector<WaveFieldResult>& fields,
                     const std::vector<double>& settling,
                     const std::vector<double>& porosity, const Grid& ks,
                     double sea_level, const Grid& top, int classes, double* d);

/// Direction toward the shore of each class: for
/// each condition the contour normal n where the bed slopes by 1e-3 or
/// more, below that blended with the wave direction by a weight w
/// that falls to 0 on a flat bed, and normalised; the conditions are then weighted by their
/// K_k at the heights `top`, as q_k = sum over the conditions of
/// K_k,c (-grad z + s_k e_c) requires. Dry nodes and nodes without waves
/// get (0, 0).
void shoreDirection(const std::vector<WaveCondition>& conditions,
                    const std::vector<DepthTable>& tables,
                    const std::vector<WaveFieldResult>& fields,
                    const std::vector<double>& settling,
                    const std::vector<double>& porosity, const Grid& ks,
                    double sea_level, const Grid& top, int classes,
                    ShoreDirection& direction);

}  // namespace stdsa
