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
    Multi-class diffusion of the deposits over a time span

    The bed height follows dh/dt = div(D grad h), D = sum P[k] D[k], with
    closed edges. Each increment holds the face diffusivities fixed and
    integrates the linear system exactly with the function phi1, as a
    Chebyshev series. A predictor and a corrector take care of a D that
    depends on the height, and their difference sets the length of the
    increments. The grains then move from node to node through the active
    layers of `Strata`, from the highest node down.
\*---------------------------------------------------------------------------*/

#pragma once

#include <functional>
#include <string>

#include "core/strata.h"
#include "core/types.h"

namespace stdsa {

/// Diffusivity of each class at each node (m²/ka), for the given time and
/// heights. `d` has nodes × classes values, the classes of a node next to
/// each other, nodes in the order ix + iy · nx.
using DiffusivityAt =
    std::function<void(double time, const Grid& top, double* d)>;

struct DiffusionSettings {
  double cellside = 0;            // m
  double height_tolerance = 0.01; // m, largest height error of an increment
  /// Length of the first attempt, ka; 0: the whole span. A guess is enough:
  /// the error test shortens it and it doubles where the error allows.
  double first_increment = 0;
};

/// What one call of `diffuse` did. `diffuse` sets it anew.
struct DiffusionReport {
  int increments = 0;        // accepted
  int rejected = 0;          // attempts done again
  double largest_beta = 0;
  double largest_error = 0;  // largest accepted e, m
  /// Length that the next call may begin with (`first_increment`), ka. The
  /// end of the span does not shorten it. 0 if the call failed.
  double next_increment = 0;
};

/// Moves the deposits by diffusion from time `begin` to `end` (ka).
/// `top` is the height of the bed surface and is changed. Returns false and
/// sets `error` if it cannot finish.
bool diffuse(Grid& top, Strata& strata, double begin, double end,
             const DiffusivityAt& diffusivity,
             const DiffusionSettings& settings, DiffusionReport& report,
             std::string& error);

} // namespace stdsa
