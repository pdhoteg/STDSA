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
    The balanced shoreface. Each grain class k moves on its own,

        q_k = p_k K_k (-grad z + s_k(h) e),

    with K_k the wave diffusivity (wave_transport.h), p_k the share of the
    class in the active layer of the node it leaves, s_k(h) the slope of
    Dean's equilibrium profile at depth h and e the direction toward the
    shore. In each increment the heights and the contents of the active
    layers are solved together, implicitly, by Newton's method; the layers
    change through Strata.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/bed_diffusion.h"
#include "core/strata.h"
#include "core/types.h"

namespace stdsa {

struct ShorefaceSettings {
  double cellside = 0;            // m
  double sea_level = 0;           // m
  double height_tolerance = 0.1;  // m, `wave_height_tolerance`
  double share_tolerance = 0.1;   // of a share
  // Length of the first increment tried, ka; 0: the whole span. The
  // `next_increment` of the last step saves the attempts that find it
  double first_increment = 0;
  // One value per grain class: the settling speed W_k (m/s) that also
  // goes into K_k, from which Dean's A_k = 0.067 W_k^0.44 (W in cm/s)
  std::vector<double> settling;
};

/// Direction toward the shore of each class at each node, for the step:
/// x and y have nodes × classes values, the classes of a node next to each
/// other. A node where the class does not move has (0, 0).
struct ShoreDirection {
  std::vector<double> x, y;
};

/// What `shoreface` did. `shoreface` sets it anew.
struct ShorefaceReport {
  int increments = 0;         // accepted, each made of two halves
  int rejected = 0;           // attempts done again
  // Solves that failed, by cause (each shortens the increment): a block of
  // the preconditioner that cannot be inverted, Newton that does not
  // converge, BiCGSTAB that does not converge
  int failed_pivot = 0;
  int failed_newton = 0;
  int failed_linear = 0;
  long newton = 0;            // Newton iterations of all solves
  long work = 0;              // nodes they worked on, summed over them
  long linear = 0;            // iterations of the linear solver
  double largest_height = 0;  // largest accepted difference of the heights
                              // against the two halves, m
  double largest_share = 0;   // the same of the shares
  double next_increment = 0;  // the length due after the last one, ka
  // Volume (m³) that crossed faces, per type, pores included
  std::vector<double> moved;
  // Largest difference per node between the planned outflow of a type and
  // what Strata's exchange gave, m; it is put back or taken from the
  // node, so that the volumes still close
  double mismatch = 0;
};

/// Dean's A (m^(1/3)) for a settling speed W (m/s): 0.067 W^0.44, W in cm/s
double deanFactor(double settling);

/// Slope of Dean's profile h = A y^(2/3) at depth h: (2/3) A^(3/2) h^(-1/2),
/// with the value at 0.25 m for shallower depths
double deanSlope(double factor, double depth);

/// Moves the deposits from `begin` to `end` (ka). `diffusivity` gives K_k
/// at the heights it is called with (as for `diffuse`); `direction` is
/// held over the call. Faces at the edges of the grid carry nothing.
bool shoreface(Grid& top, Strata& strata, double begin, double end,
               const DiffusivityAt& diffusivity,
               const ShoreDirection& direction,
               const ShorefaceSettings& settings, ShorefaceReport& report,
               std::string& error);

}  // namespace stdsa
