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
    Channel flow: erosion, deposition, rework of channel paths
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>
#include "channel_paths.h"
#include "../core/column_grid.h"

namespace stdsa {

/// Near-path nodes of the channels of one group (per source and channel)
using GroupPaths = std::vector<std::vector<std::vector<NodeDist>>>;

/// Channel keywords as read (one entry per CHANNEL_FACTOR group)
struct ChannelInput {
  Vec factor; // CHANNEL_FACTOR: intensity of the channel process
  Vec rework_factor; // CHANNEL_REWORK_FACTOR: rework intensity
  Vec event_period; // CHANNEL_EVENT_PERIOD: ka between events (0: steady)
  Vec event_duration; // CHANNEL_EVENT_DURATION: s per event (0: steady)
  TableList sources; // CHANNEL_SOURCES: 3 + nsed rows (x, y, water,
                     // sed1..) per source
  CurveList time_curve; // TIME_CHANNEL_CURVE: factor vs time
};

/// State of the channel process kept from step to step in one run
struct ChannelState {
  std::vector<GroupPaths> paths; // Near-path nodes of each group
  std::vector<std::vector<SedColumn>> load_held; // Load held at each path
                                                 // node of each group
  int shift_calls = 0; // Calls of shiftPath so far (initial perturbation)

  bool started() const { return !paths.empty() && !load_held.empty(); }
  void start(size_t numgroups) {
    paths.resize(numgroups);
    load_held.resize(numgroups);
  }
};

/// Channel-based flow and sedimentation (better than grid-based)
bool simulateChannels(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const ChannelInput& in, // channel keywords
  const std::vector<int>& mult, // events in this step of each group
  ChannelState& state); // paths (overwritten), load held, shift calls (updated)

/// Process one channel group
bool channelGroup(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timeinc, // duration in ka
  float sealev_start, float sealev_end, // sea level at start and end
  float channel_factor, // factor
  float channel_event_period,
  float channel_event_duration,
  int mult, // channel multiplicity (number of channels recorded per source)
  const Grid& sources, // sources (3+nsed_-col: x, y, water, sedn)
  GroupPaths& near_paths, // paths and distances, overwritten (result)
  int& shift_calls); // calls of shiftPath so far in this run (updated)

/// Erode channels and hold load
void reworkChannels(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  float sealev_start, float sealev_end, // sea level at start and end
  const ChannelInput& in, // channel keywords
  const std::vector<int>& mult, // events in this step of each group
  ChannelState& state); // paths; load held after erosion
/// Erode channel group and hold load
void reworkChannelGroup(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timeinc, // duration in ka
  float time_factor, // factor due to time curve
  float sealev_start, float sealev_end, // sea level at start and end
  float channel_factor, // dimensionless intensity of channel process
  float channel_rework_factor, // rework intensity
  float channel_event_period,
  float channel_event_duration,
  int mult, // channel multiplicity (number of channels recorded per source
  const Grid& channel_sources, // sources (3+nsed_-col: x, y, water, sedn)
  const GroupPaths& near_paths, // path
  std::vector<SedColumn>& load); // load of each point in path after erosion (result)
/// Deposit channels from load
void refillChannels(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  float sealev_start, float sealev_end, // sea level at start and end
  const ChannelInput& in, // channel keywords
  const std::vector<int>& mult, // events in this step of each group
  ChannelState& state); // paths; IO: load held (deposited)
/// Deposit channel group from load
void refillChannelGroup(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timeinc, // duration in ka
  float time_factor, // factor due to time curve
  float sealev_start, float sealev_end, // sea level at start and end
  float channel_rework_factor, // rework intensity
  float channel_event_period,
  float channel_event_duration,
  int mult, // channel multiplicity (number of channels recorded per source
  const Grid& channel_sources, // sources (3+nsed_-col: x, y, water, sedn)
  const GroupPaths& near_paths, // path
  std::vector<SedColumn>& load); // load of each point in path after erosion
/// Calculate channel section at squared offset x2 from width and depth
float sectionDepth(float width, float depth, float x2);
/// Estimate channel width from flow
float sectionWidth(float flow);
/// Estimate channel equivalent depth from width
float sectionDepthEquiv(float width);
/// Advance channel
void advanceChannel(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const std::vector<Point>& path,
  const std::vector<std::vector<NodeDist>>& near_paths,
  float sealevel,
  //float manning, // manning's roughness coefficient
  float cellside,
  float channel_factor, // dimensionless factor
  float timeinc, // time increment [ka]
  float flowin, // flow input [m3/s]
  float* sed_inflow, // sed input [m3/s], nsed_ elements
  bool issrcabovesl, // Whether source is above SL
  bool issrcsteady); // Whether source is steady

/// Expand true values to adjacent nodes
void expandMask(ByteGrid &blayer);

} // namespace stdsa
