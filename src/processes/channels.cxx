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

#include "channels.h"
#include "channel_paths.h"
#include "basins.h"
#include "dispersion.h"
#include "../core/grid_ops.h"
#include "../core/detmath.h"

#include <cassert>
#include <algorithm>
#include <cmath>
#include <iostream>

using namespace std;

namespace stdsa {

/// Channel-based flow and sedimentation
bool
simulateChannels(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const ChannelInput& in, // channel settings
  const vector<int>& mult, // events in this step of each group
  ChannelState& state) { // paths (overwritten), load held, shift calls (updated)

  // Check
  size_t numgroups = in.factor.size();
  // Forgive missing rework factor
  if (in.sources.size() != numgroups ||
    in.rework_factor.n_rows != numgroups ||
    in.time_curve.size() != numgroups ||
    in.event_period.n_rows != numgroups ||
    in.event_duration.n_rows != numgroups) {
    cerr << "ERROR: channels: settings do not match the number of groups" << endl;
    return false;
  }

  float dt = timeend - timebeg;
  float timeavg = (timebeg + timeend) * 0.5F;
  float sealevel_start = interpolateValue(time_sealevel_curve, timebeg, 0.0F);
  float sealevel_end = interpolateValue(time_sealevel_curve, timeend, 0.0F);

  int ny = top.n_cols;
  int nx = top.n_rows;

  int nrep = 1; // TRY: Number of repetitions
  for (int irep = 0; irep < nrep; irep++) {
    for (int igroup = 0; igroup < numgroups; igroup++) {
      float time_factor = 1.0F;
      if (igroup < in.time_curve.size()) {
        time_factor =
          interpolateValue(in.time_curve[igroup], timebeg, 1.0F);
      }
      bool ok = channelGroup(top, // top (updated)
        columns, // sediments (updated)
        cellside, // cell side in m
        dt, // duration in ka
        sealevel_start, sealevel_end, // sea level at start and end
        in.factor[igroup] * time_factor, // Channel process intensity
        in.event_period[igroup],
        in.event_duration[igroup],
        mult[igroup],
        in.sources[igroup], // sources (3+nsed_-col: x, y, water, sedn)
        state.paths[igroup], // near path points and distances (result)
        state.shift_calls);
      if (!ok) {
        cerr << "ERROR: channels failed in group " << igroup + 1 << endl;
        return false;
      }
    } // for (int igroup = 0; igroup < numgroups; igroup++)
  } // for (int irep = 0; irep < nrep; irep++)
  return true;
}

/// Process one channel group
bool
channelGroup(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float dt, // duration in ka
  float sealevel_start, float sealevel_end, // sea level at start and end
  float channel_factor, // Dimensionless channel process intensity
  float channel_event_period,
  float channel_event_duration,
  int mult, // channel multiplicity (number of channels recorded per source)
  const Grid& sources, // sources (3+nsed_-col: x, y, water, sedn)
  GroupPaths& near_paths, // near path points and distances (result)
  int& shift_calls) { // calls of shiftPath so far in this run (updated)

  if (mult <= 0)
    return true;

  float sealevavg = (sealevel_start + sealevel_end) * 0.5F;
  Grid topused = top; // Make copy of last top

  int ny = top.n_cols;
  int nx = top.n_rows;

  int numsources = (int)sources.n_cols;
  if (numsources <= 0) {
    cerr << "ERROR: channels: a group has no sources" << endl;
  }

  // Number of times shifting channel is recorded
  int niter = std::min(100, max(1, (int)(dt / 5.0F)));

  // Source file contains 5+ columns:
  // 1: x position (in units of cell side, cell size in m is in deltxy)
  // 2: y position
  // 3: Water inflow in m3/s (cubic meter per second)
  // 4: Sediment 0 inflow in m3/s OLD: ml/s (milliliters of sediment per second)
  // 5+: Sediment ... inflow in m3/s OLD: ml/s
  vector<Point> sourcepos(numsources);
  vector<float> flowin(numsources, 0.0F);
  SedColumn sed_inflow; // Sediment input at each source
  sed_inflow.resize(numsources);
  for (int isrc = 0; isrc < numsources; isrc++) {
    if (sources(0, isrc) / cellside < 0.0F ||
      sources(0, isrc) / cellside > float(nx) ||
      sources(1, isrc) / cellside < 0.0F ||
      sources(1, isrc) / cellside > float(ny)) {
      cerr << "ERROR: channels: source " << isrc + 1 << " is outside the grid" << endl;
      return false;
    }
    sourcepos[isrc] = Point(sources(0, isrc) / cellside,
      sources(1, isrc) / cellside);
    flowin[isrc] = sources(2, isrc);
    for (int is = 0; is < (int)SedColumn::numSediments(); is++) {
      if (sources.n_rows > is + 3)
        sed_inflow[isrc][is] = sources(is + 3, isrc) / niter; // / mult;
      else
        sed_inflow[isrc][is] = 0;
    }
  }

  int numchans = numsources * mult; // Number of channels for this group

  float flowtime_sec = channel_event_duration; // Flow time in seconds
  float flowfact = 1.0F; // Factor to multiply flow rate
  if (flowtime_sec <= 0)
    flowtime_sec = dt / mult * 3.1E10F;
  if (flowtime_sec < 1E4F) { // Spike event (less than about 3 hours)
    flowfact = flowtime_sec / 1E4F;
    flowtime_sec = 1E4F;
  }
  float flowtime = flowtime_sec / 3.1E10F; // Convert to ka

  for (int iter = 0; iter < niter; iter++) { // TRY

    vector<vector<Point>> path(numchans); // Channel paths
    // Channel data, carried from one cycle to next
    near_paths.clear(); // Paths with distances
    near_paths.resize(numchans);

    vector<SedColumn> cload(numchans); // Load of each point in path after erosion

    // Process each source
    for (int isrc = 0; isrc < (int)sourcepos.size(); isrc++) {

      float flow = flowin[isrc] * flowfact * channel_factor;

      // Modify for source above or below SL and steady or unsteady
      topused = top;
      float sealevused = -1E30F;
      bool issrcabovesl = false;
      if (interpolateGrid(top, sourcepos[isrc].x, sourcepos[isrc].y) >
        sealevavg)
        issrcabovesl = true;
      bool issrcsteady = channel_event_period == 0.0F && channel_event_duration == 0;
      if (issrcsteady)
        limitBottom(topused, sealevavg, 0.1F); // Flow feels 0.1 of the bottom
      if (issrcabovesl || issrcsteady)
        sealevused = sealevavg; // Real sea level instead of -Inf
      
      float width = sectionWidth(flow);

      /// Analyze a surface and return subbasins relative to an initial node
      SubBasins subbas;
      findSubBasins(top, sourcepos[isrc], subbas);
      
      float duration_std = 0.01F;
      float filltime = flowtime - duration_std;
      if (filltime < 0)
        filltime= 0;
      fillSubBasins(top, columns, subbas, cellside, filltime,
        sed_inflow[isrc]);

      // Process each channel
      for (int imult = 0; imult < mult; imult++) { // Channel number within source

        int ichan = isrc * mult + imult; // Channel number within group

        bool endedatlow; // whether ended at local minimum (vs. to boundary) (result)
        bool ok = downSlope(topused, sourcepos[isrc], sealevused,
          path[ichan], endedatlow); // Create the initial path
        roundPath(path[ichan]);
        smoothPath(path[ichan]);
        ok = resamplePath(path[ichan], 1.0F, ny, nx, false);

        // Decay factor (0 to 1), example: 0.8
        float dfact = 1.0F - 1.0F / (1.0F + width / cellside);
        float afact = 1.0F; // Amplitude factor (0 to 1), recommended: 1
        float sfact = 0.1F; // Slope factor
        if (!issrcabovesl)
          sfact = 0.01F;

        float factnshift = dfact < 0.5F ? 1.0F : 0.5F / (1.0F - dfact); // 1 to 25
        int numshift = (int)(factnshift * (int)(path[ichan].size()));

        for (int ishift = 0; ishift < numshift; ishift++) {
          bool keeplast = endedatlow;
          shiftPath(path[ichan], shift_calls, topused, cellside, sealevavg,
            dfact, afact, sfact, endedatlow);
          avulsePath(path[ichan], width / cellside);
          ok = resamplePath(path[ichan], 1.0F, ny, nx, false);
        }

        /// Find node points that are nearest each path point
        float dist2max = 100.0F; // Maximum search distance squared, in cells
        nodesNearestPath(path[ichan], ny, nx, dist2max, near_paths[ichan]);

        // Erode and deposit
        advanceChannel(top, // top (updated)
          columns, // sediments (updated)
          path[ichan],
          near_paths[ichan],
          sealevused, // sea level
          cellside,
          channel_factor, // dimensionless factor
          flowtime, // time that flow is active [ka]
          flow, // flow input [m3/s]
          sed_inflow[isrc],
          issrcabovesl,
          issrcsteady
          ); // sediment input

      } // for (int imult = 0; imult < mult; imult++)
    } // for (int isrc=0; isrc=sources.size(); isrc++)

  } // for (int iter = 0; iter < niter; iter++) { // TRY

  return true;
}

/// Erode channels and hold load
void reworkChannels(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  float sealevel_start, float sealevel_end, // sea level at start and end
  const ChannelInput& in, // channel settings
  const vector<int>& mult, // events in this step of each group
  ChannelState& state) { // paths; load held after erosion

  float dt = timeend - timebeg;
  float timeavg = (timebeg + timeend) * 0.5F;

  size_t numgroups = in.factor.size();
  for (int igroup = 0; igroup < numgroups; igroup++) {
    float time_factor = 1.0F;
    if (igroup < in.time_curve.size()) {
      time_factor =
        interpolateValue(in.time_curve[igroup], timebeg, 1.0F);
    }
    reworkChannelGroup(top, // top (updated)
      columns, // sediments (updated)
      cellside, // cell side in m
      dt, // duration in ka
      time_factor,
      sealevel_start, sealevel_end, // sea level at start and end
      in.factor(igroup), // Dimensionless channel process intensity
      in.rework_factor(igroup), // Rework intensity
      in.event_period(igroup),
      in.event_duration(igroup),
      mult[igroup],
      in.sources[igroup], // sources (3+nsed_-col: x, y, water, sedn)
      state.paths[igroup], // path
      state.load_held[igroup]);
  }
}

/// Erode channel and hold load
void reworkChannelGroup(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float dt, // duration in ka
  float time_factor, // factor due to time curve
  float sealevel_start, float sealevel_end, // sea level at start and end
  float channel_factor, // dimensionless intensity of channel process
  float channel_rework_factor, // rework intensity
  float channel_event_period,
  float channel_event_duration,
  int mult,
  const Grid& channel_sources, // sources (3+nsed_-col: x, y, water, sedn)
  const vector<vector<vector<NodeDist>>>& near_paths, // path
  vector<SedColumn>& load) { // load of each point in path after erosion (result)

  if (mult <= 0)
    return;
  if (channel_rework_factor <= 0)
    return;
  channel_rework_factor *= time_factor;

  float sealevel = (sealevel_start + sealevel_end) * 0.5F;

  int ny = top.n_cols;
  int nx = top.n_rows;
  int numsources = (int)channel_sources.n_cols; // size();
  int numchans = numsources * mult; // Number of channels for this group

  float flowtime_sec = channel_event_duration; // Flow time in seconds
  float flowfact = 1.0F; // Factor to nultiply flow rate
  if (flowtime_sec <= 0)
    flowtime_sec = dt / mult * 3.1E10F;
  if (flowtime_sec < 1E4F) { // Spike event (less than about 3 hours)
    flowfact = flowtime_sec / 1E4F;
  }

  if (load.size() < numchans)
    load.resize(numchans);

  for (int isrc = 0; isrc < numsources; isrc++) { // Loop per each channel
    float flowin = flowfact * channel_sources(2, isrc); // x, y, flow, sed1, ...
    float width = sectionWidth(flowin);
    float depequiv = sectionDepthEquiv(width); // Equivalent depth to erode

    float sealevelused = -1E30F;
    if (interpolateGrid(top, channel_sources(0, isrc)/cellside,
      channel_sources(1, isrc)/cellside) > sealevel)
      sealevelused = sealevel;

    // Process each channel
    for (int imult = 0; imult < mult; imult++) {
      int ichan = isrc * mult + imult; // Channel number within group
      load[ichan].assign(near_paths[ichan].size(), 0);
      int i = 0;

      // Loop per point in channel axis
      for (const vector<NodeDist>& idots : near_paths[ichan]) {
        if (idots.empty()) {
          // Advance the counter, so the load stays with its point
          i++;
          continue;
        }

        for (const NodeDist& id2 : idots) {
          float seadepth = sealevelused - top(id2.iCol(), id2.iRow());
          if (seadepth > depequiv)
            continue;
          // Find equivalent eroded at each node
          float equiv = -sectionDepth(width / cellside,
            depequiv, id2.d2) / 100.0F * channel_rework_factor;
          if (seadepth > 0)
            equiv *= (depequiv - seadepth) / depequiv;

          float transferred = columns(id2.iCol(), id2.iRow()).
            erode(load[ichan][i], -equiv, false);
          top(id2.iCol(), id2.iRow()) += transferred;
        } // for (const NodeDist &id2 : idots)
        i++;

      } // for (const vector<NodeDist> &idots : near_paths)

    } // for (int imult = 0; imult < mult; imult++)

  } // for (int isrc = 0; isrc < numsources; isrc++)

  return;
}

/// Deposit channels from load
void refillChannels(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  float sealevel_start, float sealevel_end, // sea level at start and end
  const ChannelInput& in, // channel settings
  const vector<int>& mult, // events in this step of each group
  ChannelState& state) { // paths; IO: load held (deposited)

  float dt = timeend - timebeg;
  float timeavg = (timebeg + timeend) * 0.5F;

  size_t numgroups = state.paths.size();
  for (int igroup = 0; igroup < numgroups; igroup++) {
    float time_factor = 1.0F;
    if (igroup < in.time_curve.size()) {
      time_factor =
        interpolateValue(in.time_curve[igroup], timebeg, 1.0F);
    }
    refillChannelGroup(top, // top (updated)
      columns, // sediments (updated)
      cellside, // cell side in m
      dt, // duration in ka
      time_factor,
      sealevel_start, sealevel_end, // sea level at start and end
      in.rework_factor(igroup), // Rework intensity
      in.event_period(igroup),
      in.event_duration(igroup),
      mult[igroup],
      in.sources[igroup], // sources (3+nsed_-col: x, y, water, sedn)
      state.paths[igroup], // path
      state.load_held[igroup]);
  }
}

/// Deposit channel from load NEW
void refillChannelGroup(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float dt, // duration in ka
  float time_factor, // factor due to time curve
  float sealevel_start, float sealevel_end, // sea level at start and end
  float channel_rework_factor, // rework intensity
  float channel_event_period,
  float channel_event_duration,
  int mult,
  const Grid& channel_sources, // sources (3+nsed_-col: x, y, water, sedn)
  const vector<vector<vector<NodeDist>>>& near_paths, // path
  vector<SedColumn>& load) { // load of each point in path after erosion

  if (mult <= 0)
    return;
  if (channel_rework_factor <= 0)
    return;

  channel_rework_factor *= time_factor;

  float sealevel = (sealevel_start + sealevel_end) / 2.0F;

  int ny = top.n_cols;
  int nx = top.n_rows;  
  int numsources = (int)channel_sources.n_cols;
  int numchans = numsources * mult; // Number of channels for this group

  float flowtime_sec = channel_event_duration; // Flow time in seconds
  float flowfact = 1.0F; // Factor to nultiply flow rate
  if (flowtime_sec <= 0)
    flowtime_sec = dt / mult * 3.1E10F;
  if (flowtime_sec < 1E4F) { // Spike event (less than about 3 hours)
    flowfact = flowtime_sec / 1E4F;
  }

  for (int isrc = 0; isrc < numsources; isrc++) {
    float flowin = flowfact * channel_sources(2, isrc); // x, y, flow, sed1, ...
    float width = sectionWidth(flowin);
    float depequiv = sectionDepthEquiv(width); // Equivalent depth to erode

    float sealevelused = -1E30F;
    if (interpolateGrid(top, channel_sources(0, isrc)/cellside,
      channel_sources(1, isrc)/cellside) > sealevel)
      sealevelused = sealevel;

    // Process each channel
    for (int imult = 0; imult < mult; imult++) {
      int ichan = isrc * mult + imult; // Channel number within group

      assert(load[ichan].nLayers() > 0); // Size

      int i = 0; // Dot within this path
      for (const vector<NodeDist>& idots : near_paths[ichan]) { // Loop per point in channel axis
        for (const NodeDist& id2 : idots) {
          float seadepth = sealevelused - top(id2.iCol(), id2.iRow()); // [id2.iy] [id2.ix] ;
          if (seadepth > depequiv)
            continue;
          // Find relative amount deposited at each node
          float equiv = sectionDepth(width / cellside,
            depequiv, id2.d2) / 100.0F * channel_rework_factor;
          if (seadepth > 0)
            equiv *= (depequiv - seadepth) / depequiv;
          if (equiv == 0.0F)
            continue; // Away from channel

          // Calculate the deposited thickness
          float transferred = columns(id2.iCol(), id2.iRow()).deposit(load[ichan][i], equiv);
          top(id2.iCol(), id2.iRow()) += transferred;
        } // for (const NodeDist &id2 : idots)
        i++;
      } // for (const vector<NodeDist> &idots : near_paths)

    } // for (int imult = 0; imult < mult; imult++)

  } // isrc

  return;
}

/// Calculate channel section, return depth at given x2
/// width = channel width
/// depth = channel depth at center
/// x2 = square of distance from channel center
/// Depth and returned value negative down
float sectionDepth(float width, float depth, float x2) {
  float pi = 3.1415926F;
  float x = sqrt(x2); // x2 must be >= 0
  return abs(x / width) < 1.0F ? depth * ( dm::cos(pi * x / width) + 1.0F) / 2.0F : 0;
}

/// Estimate channel width from flow
float sectionWidth(float flow) {
  return sqrt(flow) * 10.0F;
}

/// Estimate channel equivalent depth from width
float sectionDepthEquiv(float width) {
  return width / 30.0F;
}

/// Advance channel
void advanceChannel(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const vector<Point>& path,
  const vector<vector<NodeDist>>& near_paths,
  float sealevel,
  float cellside,
  float channel_factor, // dimensionless factor
  float dt, // time increment [ka]
  float flowin, // flow input [m3/s] times the channel factor
  float* sed_inflow, // sed input [m3/s], nsed_ elements
  bool issrcabovesl, // Whether source is above SL
  bool issrcsteady) { // Whether source is steady

  float cellarea = cellside * cellside;
  // Note: distance between consecutive profile points is 1 cellside

  // Find linear coefficient = pow(q[m3/s], 1.2) * 0.5
  // When mutliplied by slope gives transport capacity [m3/s
  // For large rivers this is similar to actual load.
  // For small steep rivers it is often less than the actual load due to the
  // lack of fine material available, but if we consider actual load over a long
  // time (a century or more) it may be similar, due to coarse material
  // transported during rare flood events.
  float coefflinsec = dm::pow(flowin, 1.2) * 0.5;
  // Convert to m2/ka
  // Convert to m3/ka
  float coefflin = coefflinsec * 3.1E10;
  // Convert to m2/ka
  float coeff = coefflin / cellside;

  // Swap trans_ (restored at the end)
  // This brings overall transportabiity close to 1
  float factor = 0.01F; // 0.0001F;
  SedColumn::scaleTrans(factor);

  float width = sectionWidth(flowin); // Channel width in m

  float duration_std = 0.01F; // Standard time increment for channels (10 a)
  // Number of iterations
  // Find maximum delta t from diff coeff and cell side
  float deltat = 0.5 * cellarea / coeff;
  int niter = duration_std / deltat;
  if (niter < 1)
    niter = 1;

  // Initial loads of each sediment type
  vector<float> load = SedColumn::emptyLoad();
  float loadtotal = 0;
  for (int is = 0; is < (int)SedColumn::numSediments(); is++) {
    load[is] = sed_inflow[is] * 3.1E10F; // Convert from m^3/s to m3/ka
    load[is] *= duration_std / cellarea; // Convert to m height per ka
    
    loadtotal += load[is]; // Accumulate total height per ka
  }

  int ny = top.n_cols;
  int nx = top.n_rows;

  std::vector<Node> nodepath;
  pathToNodePath(path, nodepath);
  Vec profile(nodepath.size()); // Vertical profile
  vector<float> ytie(nodepath.size()); // Flux through each tie

  buildProfile(top, nodepath, sealevel, profile);

  float fact_joint = (duration_std / niter) * coeff * 0.5 / cellarea;

  for (int iter = 0; iter < niter; iter++) {
    float inflow_equiv = SedColumn::equivOf(load.data());
    bool openbeg = false;
    bool openend = true;
    if (floor(path.back().x) > 0.0F &&
      ceil(path.back().x) < (float)(nx - 1) &&
      floor(path.back().y) > 0.0F &&
      ceil(path.back().y) < (float)ny - 1)
      openend = false;

    assert(!profile.empty());
    
    // Each tie takes the levels before this iteration: the flux of every
    // tie first, then the new levels (same operations, in the same order
    // for each node, as tie by tie)
    float* p = profile.memptr();
    int np = (int)profile.n_elem;
    float* y = ytie.data();
    double half = fact_joint * 0.5;
    for (int i = 0; i < np - 1; i++)
      y[i] = half * (p[i] - p[i + 1]);
    // First node: the inflow, then its tie
    p[0] += loadtotal * duration_std / niter;
    if (np > 1)
      p[0] -= y[0];
    for (int i = 1; i < np - 1; i++)
      p[i] = (p[i] + y[i - 1]) - y[i];
    if (np > 1)
      p[np - 1] += y[np - 2];

  } // for (int iter...)

  // Find total net deposit (+ or -) per iteration
  float totalnetit = 0.0F;
  for (int i = 0; i < nodepath.size(); i++) {
    Node &node = nodepath[i];
    int ix = node.x;
    int iy = node.y;
    float hdiff = profile(i) - top(ix, iy);
    totalnetit += hdiff;
  }

  // Progressively transfer load
  vector<float> loaditer = load;
  float totalload = SedColumn::sum(load.data());
  if (totalload > 0) {
    SedColumn::mult(loaditer.data(), totalnetit / totalload);
  }

  for (int i = 0; i < nodepath.size(); i++) {
    Node &node = nodepath[i];
    int ix = node.x;
    int iy = node.y;
    float hdiff = profile(i) - top(ix, iy);
    if (hdiff < 0) { // Erosion
      columns(ix, iy).erodeThickness(loaditer.data(), -hdiff);
    }
    else { // Deposition
      columns(ix, iy).depositThickness(loaditer.data(), hdiff);
    }
    top(node.x, node.y) = profile(i);
  }


  // Disperse channel erosion and deposition
  // Semiempirical coefficients:
  float scoeff = 10000.0F; // Standard for fluvial dispersion
  float timediff = duration_std * 100.0F; // Time through which diffusion acts

  // Number of increments to stay within stability range
  int nsteps = (int)(8 * timediff * scoeff * SedColumn::maxTrans()
    / (cellside * cellside)) + 1;

  // Coefficient for each iteration
  coeff = timediff * scoeff / (cellside * cellside * nsteps);

  Grid topnew; // New top

  Grid coeffs_map;
  // Build coeffs_map
  coeffs_map.set_size(size(top));
  float widthdif = width * 5.0F / cellside; // Width of diffusion area
  coeffs_map.zeros();
  // only nodes nearer than widthdif matter, so each path node updates the
  // nodes in a square of half side widthdif around it
  Grid distmin2_map(size(top));
  distmin2_map.fill(1.0E30F);
  int reach = widthdif < (float)(nx + ny) ? (int)ceil(widthdif) : nx + ny;
  for (const Node& node : nodepath) {
    int idx = node.x;
    int idy = node.y;
    int ixmin = max(0, idx - reach), ixmax = min(nx - 1, idx + reach);
    int iymin = max(0, idy - reach), iymax = min(ny - 1, idy + reach);
    for (int iy = iymin; iy <= iymax; iy++) {
      for (int ix = ixmin; ix <= ixmax; ix++) {
        float difx = idx - ix;
        float dify = idy - iy;
        float dist2 = difx * difx + dify * dify;
        if (dist2 < distmin2_map(ix, iy))
          distmin2_map(ix, iy) = dist2;
      }
    }
  }
  for (int ix = 0; ix < nx; ix++) {
    for (int iy = 0; iy < ny; iy++) {
      float distmin2 = distmin2_map(ix, iy);
      if (distmin2 < widthdif * widthdif) {
        float distmin = sqrt(distmin2);
        float distminang = distmin * 3.1415926F / widthdif;
        coeffs_map(ix, iy) = (dm::cos(distminang) + 1.0F) / 2.0F;
        assert(coeffs_map(ix, iy) >= 0 && coeffs_map(ix, iy) <= 1.0F);
      }
    }
  }

  // Perform dispersion
  topnew = top;
  for (int inct = 0; inct < nsteps; inct++) { // nsteps * 100
    bool ok = dispersionIncrement(topnew, //topused, // top (updated)
      columns, // sediments (updated)
      coeffs_map, // map of areally varying voefficients
      coeff, false); // Do not merge down

  } // for (int inct = 0; inct < nsteps; inct++)
  top = topnew;

  // Restore trans_
  SedColumn::scaleTrans(1.0F/factor);

  return;
}

/// Expand true values to adjacent nodes
void expandMask(ByteGrid &blayer) {
  unsigned char bool4[4];
  ByteGrid newblayer = blayer;
  for (int iy = 0; iy < blayer.n_cols; iy++) {
    for (int ix = 0; ix < blayer.n_rows; ix++) {
      if (newblayer(ix, iy))
        continue;
      getAdjacent4(blayer, ix, iy, bool4);
      for (int j = 0; j < 4; j++) {
        if (bool4[j]) {
          newblayer(ix, iy) = true;
          continue;
        }
      }
    }
  }
  blayer = newblayer;
}

} // namespace stdsa
