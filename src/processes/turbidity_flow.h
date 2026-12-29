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
    A turbidity current over a given floor

    The current is one layer with a thickness, a mean velocity and a volume
    of grains of each type, all per cell. One increment moves it over the
    floor. Half before and half after that, it adds what the sources give,
    mixes clear water in, and slows the current by drag. The exchange of
    grains with the floor is left to the caller, who may change the grains
    and the floor of any cell between increments.

    The scheme is an explicit finite-volume scheme of second order in space
    and time. Cells are the nodes of the grid. Only rows and columns that
    the current has reached are visited: each row keeps the span of cells
    that are not empty.

    The results do not depend on the number of threads: threads share the
    rows, and sums are made for each row first.
\*---------------------------------------------------------------------------*/

#pragma once

#include <memory>
#include <vector>

#include "core/types.h"

namespace stdsa {

/// What a source gives to its cells, for each cell and second
struct FlowSource {
  std::vector<Node> cells;
  double water = 0.0;               // rise of the thickness (m/s)
  std::vector<double> sediment;     // grains of each type (m/s)
  double u = 0.0, v = 0.0;          // velocity of what comes in (m/s)
  double wave = 0.0;                // speed of its waves (m/s)
};

class TurbidityFlow {
public:
  /// Below this thickness (m) a cell is dry: it has no velocity and gives
  /// nothing to its neighbours. It is far thinner than any grain, and far
  /// above the rounding of the height of the floor (about 1e-13 m).
  static constexpr double kDry = 1.0e-6;

  /// A type is class * origins + origin, as in `Strata`. The current depends
  /// only on the classes, to rounding, not on how each is split into origins.
  TurbidityFlow(int nx, int ny, int types, double cellside, double drag,
                int origins = 1);

  TurbidityFlow(const TurbidityFlow&) = delete;
  TurbidityFlow& operator=(const TurbidityFlow&) = delete;

  /// Switches the mixing with clear water on or off
  void setMixing(bool on) { mixing_ = on; }

  /// Takes the floor and the level of the sea. Nodes at or above the sea
  /// are walls until the next call. The current is taken away.
  void setFloor(const Grid& top, double sea_level);

  /// Moves the current by one increment, at most `longest` seconds.
  /// Returns the increment in seconds, or a value that is not above 0 if
  /// the current has no finite speed any more.
  double advance(double longest, const std::vector<FlowSource>& sources);

  int nx() const { return nx_; }
  int ny() const { return ny_; }
  int types() const { return types_; }

  // One cell. Changes must be told with `touch` if the cell was empty. ---
  double& thickness(int ix, int iy) { return now_.h[at(ix, iy)]; }
  double& momentumX(int ix, int iy) { return now_.mx[at(ix, iy)]; }
  double& momentumY(int ix, int iy) { return now_.my[at(ix, iy)]; }
  double& grains(int ix, int iy, int type) {
    return now_.s[at(ix, iy) + type * size_];
  }
  double thickness(int ix, int iy) const { return now_.h[at(ix, iy)]; }
  double grains(int ix, int iy, int type) const {
    return now_.s[at(ix, iy) + type * size_];
  }
  double floor(int ix, int iy) const { return floor_[at(ix, iy)]; }
  void raiseFloor(int ix, int iy, double dz) { floor_[at(ix, iy)] += dz; }
  bool wall(int ix, int iy) const { return wall_[at(ix, iy)] != 0; }
  void touch(int ix, int iy);
  double speed(int ix, int iy) const;

  /// First and last column of row iy that may hold something; the first is
  /// above the last in an empty row
  Node span(int iy) const {
    return Node(now_.first[iy + 1] - 1, now_.last[iy + 1] - 1);
  }
  /// Cells in all spans, a measure of the work
  long activeCells() const;

  /// Grains of all types in the current, in metres summed over the cells
  double grainsInFlow() const;

  /// Grains of a type that left over the edges, in metres summed over cells
  double left(int type) const;

  /// Largest concentration so far
  double densest() const { return densest_; }

  /// From now on `advance` raises the values of these grids to those of the
  /// current. Null ends this.
  void recordMaxima(Grid* speed, Grid* thickness) {
    fastest_ = speed;
    thickest_ = thickness;
  }

private:
  /// The conserved quantities, with one ring of cells around the grid
  struct State {
    std::vector<double> h, mx, my, s;
    std::vector<int> first, last;  // span of each row, ring included
  };
  struct Work;

  int at(int ix, int iy) const { return (iy + 1) * stride_ + ix + 1; }
  long cellsIn(const std::vector<int>& first,
               const std::vector<int>& last) const;
  template <class Task>
  void shareRows(const std::vector<int>& first, const std::vector<int>& last,
                 const Task& task);
  void widen(State& state, int row, int first, int last) const;
  void trim(State& state, int row) const;
  void clearOutside(State& state, int row, int first, int last) const;
  double findVelocities(State& state);
  void velocitiesOfRow(const State& state, int row, Work& work,
                       double& fastest, double& densest, bool& broken);
  void fillRing(State& state);
  void copyToRing(State& state, int to, int from, int beyond);
  bool stage(const State& from, const State* base, State& to, double dt);
  void rebuild(const State& from, int row, int direction, int first,
               int last, Work& work, int slot) const;
  void facesAlongX(const State& from, int row, int first, int last,
                   Work& work) const;
  void facesAlongY(int row, int first, int last, Work& work) const;
  void moveRow(const State& from, const State* base, State& to, int row,
               int first, int last, double ratio, Work& work);
  void feedRow(State& state, int row, double dt,
               const std::vector<FlowSource>& sources) const;
  void mixRow(State& state, int row, double dt);
  void slowRow(State& state, int row, double dt) const;
  void recordRow(const State& state, int row);
  void beginIncrement(double dt, const std::vector<FlowSource>& sources);
  void endIncrement(double dt, const std::vector<FlowSource>& sources);

  int nx_, ny_, types_, origins_;
  int stride_;        // cells in a row, ring included
  long size_;         // cells of one array, ring included
  double cellside_, drag_;
  bool mixing_ = true;
  double sea_ = 0.0;
  Grid* fastest_ = nullptr;
  Grid* thickest_ = nullptr;
  double densest_ = 0.0;
  std::vector<double> floor_;
  std::vector<unsigned char> wall_, rowHasWall_;
  State now_;
  State start_, middle_, next_;  // within an increment
  std::vector<double> u_, v_, c_;        // velocity and concentrations
  std::vector<double> leftRow_, leftNow_; // grains over the edges, per row
  std::vector<int> goalFirst_, goalLast_; // cells that a stage computes
  std::vector<std::shared_ptr<Work>> work_;  // one per thread
};

} // namespace stdsa
