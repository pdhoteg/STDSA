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
    Exchange of grains between the flow and the bed at one node

    The bed is an active layer that is always mixed, layers below it, and
    rock below all layers. In one increment the flow brings a load, takes
    grains of type k at the rate capacity * mobility[k] * F'[k], and leaves
    with a new load. F' are the fractions of the active layer at the end of
    the increment, so nothing can become negative.

    The functions work on plain arrays with one value per type. They change
    nothing but the output arrays and allocate no memory. The caller writes
    the result into its columns. All volumes are per unit area, in metres.
\*---------------------------------------------------------------------------*/

#pragma once

namespace stdsa {

/// The layers below the active layer, given one by one from the top down
class LayersBelow {
public:
  /// Volumes of the next layer that is not empty, or null if none is left
  virtual const double* next() = 0;

  /// Begin again at the top
  virtual void restart() = 0;

protected:
  ~LayersBelow() = default;
};

/// Stands for a speed of the rock that follows from the mobilities of the
/// grains, see `rockMobility`
constexpr double kRockByMobility = -1.0;

/// The bed of one node before the exchange
struct Bed {
  int types;              // number of grain types
  double depth;           // full thickness of the active layer, L
  const double* active;   // volumes in the active layer
  const double* rock;     // fractions shed by the rock, null if protected
  // Speed at which bare rock wears, relative to the capacity, if the laws
  // for it are not those for the deposits beside it
  double rockSpeed = kRockByMobility;
};

/// Arrays that receive the result, and two arrays for work
struct BedArrays {
  double* active;         // volumes in the active layer
  double* down;           // volumes that go to the layers below
  double* load;           // load that leaves; not the array of the load in
  double* gross;          // work: active layer + load + taken from below
  double* carry;          // work: capacity * mobility
};

/// Totals of one exchange
struct BedResult {
  double dz = 0.0;        // change of the bed height
  double rock = 0.0;      // thickness of rock lost
  double down = 0.0;      // thickness that goes to the layers below
  double capacity = 0.0;  // capacity used; infinite if all that can move left
  int layers = 0;         // number of layers taken as a whole
  double part = 0.0;      // part taken of the layer after those, 0 to 1
  bool full = false;      // the active layer has its full thickness
};

/// Speed at which the bare rock wears, relative to the capacity:
/// 1 / sum(rock / mobility), or 0 if it sheds a type that cannot move
double rockMobility(int types, const double* rock, const double* mobility);

/// Exchange with a given capacity of the flow
BedResult exchangeBed(const Bed& bed, LayersBelow& below, const double* load,
                      double capacity, const double* mobility,
                      const BedArrays& out);

/// Exchange with a given change of the bed height. If the flow cannot reach
/// dz, the nearest change that it can reach is made and returned.
BedResult exchangeBedTo(const Bed& bed, LayersBelow& below,
                        const double* load, double dz,
                        const double* mobility, const BedArrays& out);

/// Grains that settle on a full active layer. `active` is changed in place,
/// `down` receives what goes to the layers below. `amount` is the sum of
/// `load`, above 0.
void settleOnFull(int types, double depth, double* active,
                  const double* load, double amount, double* down);

} // namespace stdsa
