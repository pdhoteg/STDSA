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
    Bedrock units: the rock under the deposits, in units of their own
    erodibility and composition

    Each [[bedrock_unit]] has a base: an elevation (m, a number or a map)
    in the frame of the rock, which moves with the tectonics (the surface
    less TECTONICS). The rock at elevation z belongs to the unit with the
    highest base at or below z (the first listed if two are equal); rock
    below every base is the basement of the run (unit 0). A unit has its
    stream-power erodibility (times that of [stream_power]) and,
    optionally, the fractions of the sediment it gives when eroded. The
    unit at the top of the rock (the surface less the deposits) of each
    node is found at the start of each step's transport: it sets the
    erodibility of the bare rock there and the composition of the
    basement layer, so every process that erodes the rock takes the
    unit's sediment.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>
#include <vector>

#include "../core/strata.h"
#include "../core/types.h"

namespace stdsa {

struct BedrockUnitInput {
  std::vector<double> base; // base: elevation of the base (m), or
  std::vector<Grid> base_map; // a map of it
  Vec erodibility; // erodibility: times the [stream_power] erodibility
  std::vector<Vec> fractions; // fractions: per sediment (empty: those of
                              // the basement)
  size_t size() const { return erodibility.n_elem; }
};

inline bool bedrockUnitsOn(const BedrockUnitInput& in) {
  return in.size() > 0;
}

class BedrockUnits {
public:
  /// Check the units and keep the basement fractions of every column
  bool setup(const BedrockUnitInput& in, const Strata& strata,
    std::ostream& log);

  /// Unit at the top of the rock of every node (1 .. units by listing
  /// order, 0 below every base) into unit, erodibility factor of the bare
  /// rock into erodibility, and basement fractions of the unit into the
  /// columns. top: the surface (with the tectonics); tectonics: the
  /// tectonics in it (empty: none); fold_growth: what the deposits gained
  /// by folding (empty: none)
  void update(const Grid& top, const Grid& tectonics,
    const Grid& fold_growth, Strata& strata,
    Grid& unit, Grid& erodibility) const;

private:
  BedrockUnitInput in_;
  std::vector<Grid> base_; // Base of each unit at every node
  std::vector<std::vector<double>> start_; // Basement fractions of each
                                          // column at the start
};

} // namespace stdsa
