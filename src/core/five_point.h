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
    Symmetric systems with five points: each node of a grid coupled with its
    four neighbours. Solved by conjugate gradients with an incomplete
    Cholesky factor without fill, in the order of the nodes, on one thread.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

namespace stdsa {

/// The matrix: diag[i], and the couplings -east[i] with node i + 1 and
/// -north[i] with node i + nx (couplings of at least 0). Fill it, call
/// factor, then solve for any number of right-hand sides.
struct FivePoint {
  FivePoint(int nx, int ny);

  /// `dropped` is the part, 0 to 1, of the fill left out of the factor that
  /// is taken off the pivots (modified incomplete Cholesky). Near 1 large
  /// grids need far fewer iterations; at 1 the last pivot of a system that
  /// is nearly singular can be 0
  void factor(double dropped = 0.0);
  /// Solves for x from b, to 1e-12 of the size of b; false if it does not
  /// get there
  bool solve(const std::vector<double>& b, std::vector<double>& x) const;

  int nx, ny;
  std::vector<double> diag, east, north;

private:
  void multiply(const std::vector<double>& p, std::vector<double>& q) const;
  void precondition(const std::vector<double>& r,
                    std::vector<double>& z) const;

  std::vector<double> pivot_;  // D of the factor (D + L) D^-1 (D + L^T)
};

}  // namespace stdsa
