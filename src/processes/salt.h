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
    Salt ([salt]): a layer of salt under the model that flows as a viscous
    fluid, a subsidence field for salt-withdrawal minibasins and passive
    diapirs.

    The salt, thickness m thick (a number or a map), lies under roof m of
    overburden (a number or a map; 0: the salt is at the surface). The
    overburden is the roof plus the net deposit since the start of the run
    (b, SALT_ROOF; never below 0). The salt flows along the gradient of its
    head (m of salt)
        phi = z - b + (rho_o b + rho_w w) / rho_s,
    z the surface, w the water depth, rho_o, rho_s, rho_w the densities of
    the overburden, the salt and the water: where sediment loads the
    overburden the head rises and the salt flows away; under a thin roof
    it is low and the salt flows in. The overburden resists bending over
    short distances: the head at the start of each call is smoothed over
    load_spread m (a Gaussian of that standard deviation, repeated 1-2-1
    passes, mirrored at the grid edges), so the salt does not gather in
    bumps narrower than that; the change of the head by the salt moving
    within the call is added unsmoothed. The flux is that of a thin viscous
    layer between fixed walls (Poiseuille flow),
        q = -(rho_s g h^3 / (12 mu)) grad(phi),
    h the salt thickness and mu its viscosity, so the salt thins under the
    depocentres (they subside as minibasins) and thickens under the thin
    roofs (they rise: diapirs, salt walls). Salt does not cross the grid
    edges: its volume is kept. The change of h moves the surface and the
    layers above it (TECTONICS). Explicit time stepping: each (sub-)step
    is cut into sub-steps short enough for the thickest salt (at most
    kMaxSubsteps); a node gives at most the salt it holds (welds).
    SALT_THICKNESS holds h.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>

#include "../core/types.h"
#include "../model/checkpoint.h"

namespace stdsa {

class Stability; // stability.h

struct SaltInput {
  double thickness = 0; // thickness: salt thickness (m), or ...
  Grid thickness_map; // ... a map of it
  double roof = 0; // roof: overburden on the salt at the start (m), or ...
  Grid roof_map; // ... a map of it
  double viscosity = 1.0E19; // viscosity (Pa s)
  double load_spread = 500; // load_spread (m)
  double salt_density = 2200; // salt_density (kg/m3)
  double overburden_density = 2300; // overburden_density (kg/m3)
  double water_density = 1030; // water_density (kg/m3)
};

inline bool saltOn(const SaltInput& in) {
  return in.thickness > 0 || !in.thickness_map.empty();
}

class SaltFlow {
public:
  /// Check the input and set up for a model grid of nx x ny nodes; h and
  /// roof: the salt thickness and overburden of the result continued from
  /// (empty: from the input)
  bool setup(const SaltInput& in, double cellside, int nx, int ny,
    const Grid& h, const Grid& roof, std::ostream& log);

  /// Flow over duration (ka). deposit: net deposit since the start of the
  /// run (m); surface: the surface (m); sealevel (m). dz: change of the
  /// salt thickness (m, + up). On error write to log and return false.
  bool step(const Grid& deposit, const Grid& surface, double sealevel,
    double duration, Grid& dz, std::ostream& log, Stability* st = nullptr,
    const Grid* more = nullptr);

  const Grid& thickness() const { return h_; }
  /// Overburden on the salt (m) for a net deposit since the start
  Grid overburden(const Grid& deposit) const;

  /// State kept from step to step, for a checkpoint (checkpoint.h)
  void save(StateWriter& w) const;
  void load(StateReader& r);

private:
  SaltInput in_;
  double cs_ = 0;
  Grid h_; // Salt thickness (m)
  Grid roof_; // Overburden at the start of the run (m)
};

} // namespace stdsa
