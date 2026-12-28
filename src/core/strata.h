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
    Sediment layers of all nodes, with an active layer at the top

    Every node has a column of deposits on rock. One layer is the deposit of
    one time step. The top `activeDepth()` metres of a column, or the whole
    column if it is thinner, are the active layer. It is always mixed, and
    only it exchanges grains with the flow. It can reach into several layers.
    Each layer keeps its share of the active layer, so mixing does not move
    the boundaries between layers.

    A type is a grain class from one source: type = class * sources + source.
    All volumes are per unit area of the cell, in metres, pores included.

    Functions for one node may run at the same time on different nodes. All
    others need the object for themselves.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "core/bed_exchange.h"
#include "core/zeroed_vector.h"

namespace stdsa {

/// Change of one bed: its height, and the thickness of rock lost
struct BedChange { double dz; double rock; };

class Strata {
public:
  /// Sets up nx * ny columns of bare rock without layers. On an error the
  /// text says why, and `strata` is unchanged.
  static bool make(int nx, int ny, int classes, int sources,
                   double active_depth, Strata& strata, std::string& error);

  int nx() const { return nx_; }
  int ny() const { return ny_; }
  int classes() const { return classes_; }
  int sources() const { return sources_; }
  int types() const { return types_; }
  int layers() const { return static_cast<int>(layers_.size()); }
  double activeDepth() const { return depth_; }

  // Rock ---------------------------------------------------------------

  /// Fractions shed by the rock, one per type. Refused if negative or not
  /// summing to 1.
  bool setRock(long node, const double* fractions, std::string& error);
  const double* rock(long node) const;

  /// Thickness of rock lost so far
  double rockLost(long node) const;

  /// Adds a new, empty layer at the top. The functions below that can add
  /// grains need at least one layer.
  void beginLayer();

  // Reading. Layer 0 is the rock: its thickness and volumes read as 0. ---

  double thickness(long node, int layer) const;
  void volumes(long node, int layer, double* out) const;

  /// Thickness of all layers
  double deposits(long node) const;

  /// Part of the bed that deposits cover, 0 (bare rock) to 1
  double cover(long node) const;

  /// Fractions of the bed surface: active layer and bare rock
  void surface(long node, double* fractions) const;

  /// Fractions of the deposits in the active layer, without the bare rock
  /// beside them; 0 if there are none. Returns the part that they cover.
  double coverFractions(long node, double* fractions) const;

  /// True if the deposits are at least `thickness` metres thick
  bool holds(long node, double thickness) const;

  // Exchange with the flow. `load` holds the load that arrives, and then
  // the load that leaves. `rock` is true if rock may be lost, and false if
  // it is protected. -----------------------------------------------------

  /// Largest rise and largest fall of the bed in one exchange, both >= 0
  /// and possibly infinite. `rockSpeed` is the speed at which bare rock wears
  /// relative to the capacity, if it does not follow from the mobilities.
  struct Limits {
    double rise, fall;
    bool rock;
    double rockSpeed = kRockByMobility;
  };

  /// Exchange with a flow of the given capacity
  BedChange exchange(long node, double* load, double capacity,
                     const double* mobility, const Limits& limits);

  /// Exchange that changes the bed height by dz, or as near as possible
  BedChange exchangeTo(long node, double* load, double dz,
                       const double* mobility, bool rock);

  /// All of the load comes to rest. Returns the rise of the bed.
  double settle(long node, const double* load);

  /// Takes the top `thickness` metres as they lie, and adds them to `load`
  BedChange cut(long node, double thickness, bool rock, double* load);

  // Changes inside the column ------------------------------------------

  /// Takes grains out of a layer. Returns the amount taken.
  double remove(long node, int layer, int type, double amount);

  /// Turns grains of one type into another. Returns the amount turned.
  double convert(long node, int layer, int from, int to, double amount);

  /// Multiplies the volumes of the layers: factor[0] is for layer 1,
  /// factor[layers() - 1] for the newest layer
  void stretch(long node, const double* factor);

  /// Puts grains on top as they are, in the newest layer
  void layDown(long node, const double* volume);

  /// Gives node i the column and the rock that node source[i] had
  void moveColumns(const std::vector<int>& source);

  // Totals and storage --------------------------------------------------

  /// Volume of each type in all deposits, summed over all nodes
  std::vector<double> totals() const;

  /// Gives all arrays, in this order: rock fractions, rock lost, volumes in
  /// the active layer, then for each layer from 1 its volumes below the
  /// active layer and its shares. All values are doubles. Types lie next to
  /// each other, then ix, then iy.
  void visit(const std::function<void(const void*, size_t)>& out) const;

  /// Takes the arrays in the same order. `in` returns false if it has no
  /// data. The object must be made with the same sizes and active layer. On
  /// an error it is unchanged.
  bool restore(int layers, const std::function<bool(void*, size_t)>& in,
               std::string& error);

private:
  /// One layer of all nodes
  struct Layer {
    ZeroedVector volume;   // below the active layer, types * nodes
    ZeroedVector share;    // thickness of the active layer in it, nodes
  };

  /// Where the active layer of one node lies. All of this follows from the
  /// arrays above and saves searching through empty layers. 0: no layer.
  struct Place {
    double share = 0.0;    // sum of the shares
    int top = 0;           // highest layer with a share
    int below = 0;         // layers between this one and `top` are empty
    int low = 0;           // lowest layer with a share
    int filled = 0;        // no layer above this one has volumes below the
                           // active layer
  };

  class Walk;

  long nodes() const { return static_cast<long>(nx_) * ny_; }
  bool validNode(long node) const { return node >= 0 && node < nodes(); }
  bool validLayer(int layer) const { return layer >= 1 && layer <= layers(); }
  double* activeOf(long node) { return &active_[node * types_]; }
  const double* activeOf(long node) const { return &active_[node * types_]; }
  double* volumeOf(long node, int layer) {
    return &layers_[layer - 1].volume[node * types_];
  }
  const double* volumeOf(long node, int layer) const {
    return &layers_[layer - 1].volume[node * types_];
  }
  double& shareOf(long node, int layer) {
    return layers_[layer - 1].share[node];
  }
  double shareOf(long node, int layer) const {
    return layers_[layer - 1].share[node];
  }
  double sum(const double* v) const;
  double toStep(double thickness) const;

  int nextLower(const Place& place, int layer) const;
  int nextWithShare(long node, int layer) const;
  int findFilled(const Place& place, long node, int layer) const;

  void growShare(long node, int layer, double thickness);
  void cutShares(long node, double target);
  void setShares(long node, double target, bool rises);
  void moveDown(long node, double target, double thickness, double* volume);
  void takeShare(long node, int layer, double thickness);
  void refill(long node);
  void commit(long node, const BedResult& result, const BedArrays& arrays,
              double* load);
  bool checkNode(long node, std::string& error) const;
  void locate(long node);

  int nx_ = 0;
  int ny_ = 0;
  int classes_ = 0;
  int sources_ = 0;
  int types_ = 0;
  double depth_ = 0.0;     // full thickness of the active layer
  double step_ = 0.0;      // shares are whole multiples of this
  ZeroedVector rock_;      // types * nodes
  ZeroedVector rockLost_;  // nodes
  ZeroedVector active_;    // types * nodes
  std::vector<Place> places_;
  std::vector<Layer> layers_;
};

} // namespace stdsa
