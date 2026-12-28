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
    Regional subsidence: flexural isostasy and thermal subsidence

    Flexure: a thin elastic plate of effective elastic thickness Te over a
    fluid mantle carries the change of load since the start of the run,
    q = g (rho_s dh + rho_w dD + rho_t dT), with dh the net deposit
    (written surface less the initial one; erosion below it unloads), dD
    the change of the water depth and dT the structural uplift (tectonics
    and faults; rho_t = 0 by default: the uplift is not a load). With
    rho_t > 0 thrust sheets and folds load the plate, which bends down
    under and beside them (a flexural foreland basin), and normal faults
    that thin the crust unload it.
    Its deflection w (positive down) solves
        D lap(lap(w)) + rho_m g w = q,   D = E Te^3 / (12 (1 - nu^2)),
    with no load change beyond the grid. The plate is solved on its own
    grid: the model grid and a margin of four flexural parameters
    alpha = (4 D / (rho_m g))^(1/4) on each side, with cells of at least
    alpha / 16 (13-point finite differences, w = 0 beyond the margin,
    banded Cholesky factorised once). Te = 0 gives local (Airy) isostasy,
    w = q / (rho_m g). The water load uses the surface of the step before,
    so a basin that deepens fills with water over the next steps.

    Thermal subsidence (McKenzie uniform stretching): after rifting with
    stretching factor beta ended at time t0,
        S(t) = E0 r(beta) (1 - exp(-(t - t0) / tau)),
        r(beta) = (beta / pi) sin(pi / beta),
    with tau about 62.8 Myr and E0 about 3200 m under water; with flexure,
    E0 is that of a plate without water load (scaled by
    (rho_m - rho_w) / rho_m), as flexure adds the water and sediment.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>
#include <vector>

#include "../core/types.h"

namespace stdsa {

struct FlexureInput {
  double te = -1; // elastic_thickness: effective elastic thickness (m); < 0: off
  double mantle_density = 3300; // mantle_density (kg/m3)
  double sed_density = 2300; // sediment_density: bulk deposit density
  double water_density = 1030; // water_density
  double tect_density = 0; // tectonic_density: load of the structural
                          // uplift (crust density); 0: no load
  double young = 7e10; // youngs_modulus: Young's modulus (Pa)
  double poisson = 0.25; // poisson_ratio: Poisson's ratio
};

struct ThermalInput {
  Grid beta; // beta: stretching factor (>= 1) of each node
  double rift_end = 0; // rift_end: time stretching ended (ka)
  double tau = 62800; // time_constant: thermal time constant (ka)
  double e0 = -1; // e0 (m); < 0: default (see above)
};

inline bool flexureOn(const FlexureInput& in) { return in.te >= 0; }
inline bool thermalOn(const ThermalInput& in) { return !in.beta.empty(); }

class Flexure {
public:
  /// Check the input and set up (and factorise) the plate for a model
  /// grid of nx x ny nodes; false, with a message, on bad input
  bool setup(const FlexureInput& in, double cellside, int nx, int ny,
    std::ostream& log);

  /// Deflection w (m, positive down) for the load change q (Pa)
  void solve(const Grid& q, Grid& w) const;

  /// Load change (Pa): net deposit dh (m) and water-depth change dd (m);
  /// dt: structural uplift (m); dm: more mass (kg/m2)
  Grid load(const Grid& dh, const Grid& dd, const Grid* dt = nullptr,
    const Grid* dm = nullptr) const;

private:
  FlexureInput in_;
  double cellside_ = 0;
  int nx_ = 0, ny_ = 0; // Model grid
  double rigidity_ = 0; // D (N m)
  double alpha_ = 0; // Flexural parameter (m)
  double h_ = 0; // Plate cell side (m)
  int pad_ = 0; // Plate nodes before the model grid on each side
  int pnx_ = 0, pny_ = 0; // Plate grid
  int band_ = 0; // Half-bandwidth of the plate matrix
  std::vector<double> chol_; // Banded Cholesky factor, row by row
  void print(std::ostream& log) const;
};

class ThermalSubsidence {
public:
  /// Check the input and set up for a model grid of nx x ny nodes
  bool setup(const ThermalInput& in, bool flexure, double mantle_density,
    double water_density, int nx, int ny, std::ostream& log);

  /// Subsidence (m, positive down) from timebeg to timeend (ka)
  void step(double timebeg, double timeend, Grid& dz) const;

private:
  ThermalInput in_;
  double e0_ = 0;
  Grid r_; // E0 r(beta) of each node (m)
  double curve(double t) const; // 1 - exp(-(t - t0) / tau), 0 before t0
};

} // namespace stdsa
