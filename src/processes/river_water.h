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
    Load that settles where a river comes into the sea or a lake
\*---------------------------------------------------------------------------*/

#pragma once

#include <cmath>
#include <vector>

#include "core/strata.h"
#include "core/types.h"

namespace stdsa {

/// Sum that carries the rounding error of each addition along
class CarefulSum {
public:
  void add(double value) {
    const double next = total_ + value;
    const bool larger = std::fabs(total_) >= std::fabs(value);
    lost_ += larger ? (total_ - next) + value : (value - next) + total_;
    total_ = next;
  }
  double value() const { return total_ + lost_; }

private:
  double total_ = 0.0;
  double lost_ = 0.0;
};

/// Volumes laid and taken, per type, in metres over one cell
struct RiverLedger {
  std::vector<CarefulSum> laid, taken;

  /// Books the change of a load that passed a node
  void book(int type, double before, double after) {
    if (before > after) laid[type].add(before - after);
    if (after > before) taken[type].add(after - before);
  }
};

/// Water of the sea or of a lake
struct StandingWater {
  double level = 0.0;
  const std::vector<char>* inside = nullptr;   // null: the sea

  bool holds(long node) const { return !inside || (*inside)[node]; }
};

/// Whether a node lies under this water
bool isUnder(const Grid& top, const StandingWater& water, long node);

/// Nodes under water within a distance (in cells, squared) of the mouth, by
/// node number
std::vector<long> nodesNear(const Grid& top, const StandingWater& water,
                            long mouth, double reach2);

/// The bar: those of these nodes that the river can fill, because water or
/// the filled part of the bar links them with the mouth
std::vector<long> barNodes(const Grid& top, const StandingWater& water,
                           long mouth, double reach2);

/// Room over nodes up to the water level, in metres over one cell
double roomOver(const Grid& top, const StandingWater& water,
                const std::vector<long>& nodes);

/// Spreads loads over standing water
class MouthWater {
public:
  /// `diameter` per type; the coarser ones are laid first
  MouthWater(long nodes, const std::vector<double>& diameter);

  /// Lays a load from the mouth outwards, in the order of the distance
  /// through the water. `share` is the part of each type that comes to rest
  /// at a node with enough room. `load` keeps what is left. Without
  /// `strata` nothing changes but `load`.
  void spread(Grid& top, Strata* strata, const StandingWater& water,
              long mouth, double reach2, const std::vector<double>& share,
              std::vector<double>& load, RiverLedger* ledger);

  /// Whether water links the mouth with a neighbour of the sill
  bool linked(const Grid& top, const StandingWater& water, long mouth,
              double reach2, long sill);

private:

  std::vector<std::vector<int>> groups_;   // types of one diameter
  std::vector<double> way_;
  std::vector<int> stamp_;                 // way_ is valid if this is now_
  std::vector<int> done_;
  int now_ = 0;
};

} // namespace stdsa
