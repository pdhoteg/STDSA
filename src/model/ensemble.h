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
    Ensembles and sensitivity (STDSA --ensemble ensemble.toml): a base run
    file is run many times, each member with some of its values changed
    (applySetting); the measures of each member (measures.h) are
    collected in members.csv, and their sensitivity to the parameters in
    sensitivity.csv (or, calibrating, the best fit in best.csv). The
    members run as separate STDSA processes, several at a time.
    Methods:
      latin_hypercube  members runs; each parameter's range cut into
                       members equal parts, one value in each, the parts
                       paired at random (seed); sensitivity: Spearman
                       rank correlation of each measure with each
                       parameter
      grid             every combination of levels values per parameter
                       (from min to max); sensitivity as above
      morris           trajectories x (parameters + 1) runs: Morris
                       elementary effects on a grid of levels values,
                       each step of a trajectory changing one parameter by
                       levels / (2 (levels - 1)) of its range;
                       sensitivity: mu* (mean of |effect|), mu and sigma,
                       effects in measure units per whole range
      list             values given per parameter, one member each
      calibrate        a Nelder-Mead simplex search (in each parameter's
                       range scaled to [0, 1], from start, first steps of
                       initial_step) for the values with the least misfit
                       to the [[target]] tables: the mean of ((measure -
                       value) / sigma)^2; stops when the simplex is
                       smaller than tolerance or after max_runs members;
                       best.csv holds the best member
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>

namespace stdsa {

/// Run the ensemble described by file with the STDSA program program.
/// Returns false on an input error or when a member failed.
bool runEnsemble(const std::string& file, const std::string& program);

} // namespace stdsa
