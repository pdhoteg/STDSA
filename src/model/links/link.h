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
    What the time loop knows of a process

    A link turns the settings of a run into the settings of one process,
    calls it for one pass, and tells the volumes it moved. It holds no
    physics. Links do not know of each other, and they do not write to the
    result: they name their maps, and the run writes them.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "model/checkpoint.h"
#include "model/model_state.h"
#include "model/volume_balance.h"

namespace stdsa {

/// Places of the processes in a forward pass: from the source of the
/// sediment to its sink
namespace place {
constexpr int stream_power = 1;
constexpr int hillslope = 2;
constexpr int sheet_flow = 3;
constexpr int rivers = 4;
constexpr int tides = 5;
constexpr int waves = 6;
constexpr int turbidity_currents = 7;
constexpr int slope_dispersion = 8;
constexpr int pelagic_rain = 9;
constexpr int growth = 10;
constexpr int slope_failure = 11;
constexpr int karst = 12;
constexpr int cementation = 13;
/// From here on: once, at the end of the layer step
constexpr int closing = 14;
constexpr int organic = 14;
} // namespace place

/// How the maps of the passes make the map that is written with a layer
enum class MapKind {
  last,   // of the last pass in which it was made
  sum,    // the process adds to it; it begins each layer step with zeros
  peak    // the process keeps the greatest value; also from zeros
};

/// A map that belongs to a process
struct ProcessMap {
  std::string name;            // in the result
  Grid ModelState::*grid;
  MapKind kind = MapKind::last;
  double before = 0;           // value in the start of the run

  /// Whether the map tells of the column and moves with it, or of the place
  bool of_column = false;
};

class Link {
public:
  virtual ~Link() = default;

  /// Name in the messages, in the balance and in the file of [budget]
  virtual const std::string& name() const = 0;
  virtual int place() const = 0;

  /// Settings, for the log at the start
  virtual void describe(std::string& text) const = 0;

  /// The maps that the process makes
  virtual std::vector<ProcessMap> maps() const { return {}; }

  /// Before the first process of a pass runs. False with a message on an
  /// error
  virtual bool beginPass(const Pass&, ModelState&, std::string&) {
    return true;
  }

  /// Runs the process over the pass. `volumes` comes with zeros for each
  /// type. False with a message on an error
  virtual bool run(const Pass& pass, ModelState& state, Volumes& volumes,
                   std::string& error) = 0;

  /// Node i now holds the column of node source[i]
  virtual void columnsMoved(const std::vector<int>& /*source*/) {}

  /// Remarks that came up since the last call, for the log
  virtual void remarks(std::string& /*text*/) {}

  /// Totals, for the log at the end
  virtual void report(std::string& /*text*/) const {}

  virtual void save(StateWriter&) const {}
  virtual void load(StateReader&) {}
};

} // namespace stdsa
