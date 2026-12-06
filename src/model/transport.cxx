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
    Transport processes
\*---------------------------------------------------------------------------*/

#include "transport.h"
#include "../core/grid_ops.h"

#include <algorithm>

using namespace std;

namespace stdsa {

float meanSeaLevel(const Curve& sealevel, float begin, float end) {
  return (interpolateValue(sealevel, begin, 0.0F) +
    interpolateValue(sealevel, end, 0.0F)) / 2.0F;
}

namespace {

/// Number of groups with a non-zero factor
int countActive(const Vec& factor) {
  return (int)count_if(factor.begin(), factor.end(),
    [](float f) { return f != 0; });
}

/// Message for a map that is not a number after a process
bool notNumber(ostream& log, const string& process, const string& what,
  const StepTime& t, int ix, int iy) {
  log << endl << "ERROR: " << process << ": " << what << " not a number in "
    "step " << t.step + 1 << " at node (ix, iy) = (" << ix << ", " << iy <<
    ")" << endl;
  return false;
}

bool failed(ostream& log, const string& process, const StepTime& t) {
  log << endl << "ERROR: " << process << " failed in step " << t.step + 1 <<
    endl;
  return false;
}

////////////////////////////////////////////////////////////////////////////////
// CHANNELS

/// What the two channel processes (refill and flow) share
struct ChannelRun {
  ChannelState state; // Paths, load held, path shifts
  vector<int> mult; // Events in the step of each group
  vector<float> event_time; // Time since the first event of each group
};

class ChannelRefill : public Process {
public:
  ChannelRefill(const ModelInput& in, shared_ptr<ChannelRun> run)
    : Process("channels"), in_(in), run_(std::move(run)) {}

  void describe(ostream& log) const override {}

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    ChannelRun& r = *run_;
    if (!r.state.started()) { // First step: nothing held yet
      r.state.start(in_.channel.factor.size());
      return true;
    }
    float sealevel_begin = interpolateValue(in_.sealevel_curve, t.begin);
    float sealevel_end = interpolateValue(in_.sealevel_curve, t.limit);
    refillChannels(s.top, s.columns, in_.cellside, t.begin, t.limit,
      sealevel_begin, sealevel_end, in_.channel, r.mult, r.state);
    return true;
  }

private:
  const ModelInput& in_;
  shared_ptr<ChannelRun> run_;
};

class ChannelFlow : public Process {
public:
  ChannelFlow(const ModelInput& in, shared_ptr<ChannelRun> run)
    : Process("channels"), in_(in), run_(std::move(run)) {}

  void describe(ostream& log) const override {
    const ChannelInput& c = in_.channel;
    log << "Channels: " << c.factor.n_rows << " group(s)" << endl;
    for (int i = 0; i < (int)c.factor.n_rows; i++)
      log << "  group " << i + 1 << ": factor " << c.factor(i) <<
        ", rework factor " << c.rework_factor(i) << ", event period " <<
        c.event_period(i) << " ka, event duration " << c.event_duration(i) <<
        " s, " << c.sources[i].n_cols << " source(s)" << endl;
    bool rework = c.rework_factor.n_elem > 0 && !isAllZero(c.rework_factor);
    if (!rework)
      log << "  no rework" << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    const ChannelInput& c = in_.channel;
    ChannelRun& r = *run_;
    // Events in this step of the unsteady groups
    for (int ig = 0; ig < (int)c.factor.size(); ig++) {
      if (c.event_period[ig] <= 0 || c.event_duration[ig] <= 0)
        continue;
      int num0 = (int)(r.event_time[ig] / c.event_period[ig]);
      r.event_time[ig] += t.duration;
      int num1 = (int)(r.event_time[ig] / c.event_period[ig]);
      r.mult[ig] = num1 - num0;
    }
    if (!simulateChannels(s.top, s.columns, in_.cellside, t.begin, t.end,
        in_.sealevel_curve, c, r.mult, r.state))
      return failed(log, name(), t);
    // Rework: the load is held until the next step
    float sealevel_begin = interpolateValue(in_.sealevel_curve, t.begin);
    float sealevel_end = interpolateValue(in_.sealevel_curve, t.limit);
    reworkChannels(s.top, s.columns, in_.cellside, t.begin, t.limit,
      sealevel_begin, sealevel_end, c, r.mult, r.state);
    return true;
  }

  void save(StateWriter& w) const override {
    const ChannelRun& r = *run_;
    w.put((uint64_t)r.state.paths.size());
    for (const GroupPaths& g : r.state.paths) {
      w.put((uint64_t)g.size());
      for (const auto& src : g) {
        w.put((uint64_t)src.size());
        for (const auto& path : src) {
          w.put((uint64_t)path.size());
          for (const NodeDist& n : path) {
            w.put((int32_t)n.node.x);
            w.put((int32_t)n.node.y);
            w.put(n.d2);
          }
        }
      }
    }
    w.put((uint64_t)r.state.load_held.size());
    for (const auto& g : r.state.load_held) {
      w.put((uint64_t)g.size());
      for (const SedColumn& c : g)
        w.put(c);
    }
    w.put(r.state.shift_calls);
    w.put(r.mult);
    w.put(r.event_time);
  }
  void load(StateReader& rd) override {
    ChannelRun& r = *run_;
    uint64_t n = 0;
    rd.get(n);
    r.state.paths.assign(rd.ok() ? (size_t)n : 0, GroupPaths());
    for (GroupPaths& g : r.state.paths) {
      rd.get(n);
      g.assign(rd.ok() ? (size_t)n : 0, {});
      for (auto& src : g) {
        rd.get(n);
        src.assign(rd.ok() ? (size_t)n : 0, {});
        for (auto& path : src) {
          rd.get(n);
          path.assign(rd.ok() ? (size_t)n : 0, NodeDist());
          for (NodeDist& nd : path) {
            int32_t x = 0, y = 0;
            float d2 = 0;
            rd.get(x);
            rd.get(y);
            rd.get(d2);
            nd = NodeDist(x, y, d2);
          }
        }
      }
    }
    rd.get(n);
    r.state.load_held.assign(rd.ok() ? (size_t)n : 0, {});
    for (auto& g : r.state.load_held) {
      rd.get(n);
      g.assign(rd.ok() ? (size_t)n : 0, SedColumn());
      for (SedColumn& c : g)
        rd.get(c);
    }
    rd.get(r.state.shift_calls);
    rd.get(r.mult);
    rd.get(r.event_time);
  }

private:
  const ModelInput& in_;
  shared_ptr<ChannelRun> run_;
};

/// Check the channel groups: events and sources
bool checkChannels(const ModelInput& in, int nx, int ny, ostream& log) {
  const ChannelInput& c = in.channel;
  int nsed = (int)in.sed_diameters.n_rows;
  for (int ig = 0; ig < (int)c.factor.n_rows; ig++) {
    const Grid& src = c.sources[ig];
    if (src.n_cols > 0 && (int)src.n_rows != 3 + nsed) {
      log << "ERROR: [[channel]] group " << ig + 1 << ": a source has " <<
        src.n_rows << " values; it needs x, y, water discharge and one "
        "value per sediment (" << 3 + nsed << ")" << endl;
      return false;
    }
    if ((c.event_period[ig] <= 0) != (c.event_duration[ig] <= 0)) {
      log << "ERROR: [[channel]] group " << ig + 1 << ": event_period and "
        "event_duration must both be above 0 (unsteady flow) or both 0 "
        "(steady flow)" << endl;
      return false;
    }
    for (int is = 0; is < (int)src.n_cols; is++) {
      float x = src(0, is);
      float y = src(1, is);
      if (x < 0 || y < 0 || x / in.cellside >= nx - 1 ||
          y / in.cellside >= ny - 1) {
        log << "ERROR: [[channel]] group " << ig + 1 << ": source " <<
          is + 1 << " (" << x << ", " << y << ") is outside the grid" << endl;
        return false;
      }
    }
  }
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// WAVES

class Waves : public Process {
public:
  explicit Waves(const ModelInput& in) : Process("waves"), in_(in) {}

  void describe(ostream& log) const override {
    const WaveInput& w = in_.wave;
    log << "Waves: " << w.factor.n_rows << " group(s), sediment factor " <<
      w.sed_factor << endl;
    for (int i = 0; i < (int)w.factor.n_rows; i++)
      log << "  group " << i + 1 << ": factor " << w.factor(i) << ", " <<
        w.sources[i].n_cols << " source(s)" << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    // The maps are made in the first step (and written with the initial
    // state, unless carried from the result continued from), then reset
    if (s.wave_energy.empty()) {
      s.wave_energy.zeros(size(s.top));
      if (in_.carried.wave_energy.empty())
        out.put("WAVE_ERG_MAP", s.wave_energy);
    }
    else
      s.wave_energy.fill(0.0F);
    if (s.wave_energy_x.empty() || s.wave_energy_y.empty()) {
      s.wave_energy_x.zeros(size(s.top));
      s.wave_energy_y.zeros(size(s.top));
      if (in_.carried.wave_energy_x.empty())
        out.put("WAVE_ERGVX_MAP", s.wave_energy_x);
      if (in_.carried.wave_energy_y.empty())
        out.put("WAVE_ERGVY_MAP", s.wave_energy_y);
    }
    else {
      s.wave_energy_x.fill(0.0F);
      s.wave_energy_y.fill(0.0F);
    }
    if (!simulateWaves(s.top, s.columns, in_.cellside, t.begin, t.end,
        in_.sealevel_curve, in_.wave, s.wave_energy, s.wave_energy_x,
        s.wave_energy_y))
      return failed(log, name(), t);
    // Dispersion of sediment by the waves
    Grid disp = s.wave_energy * 0.01F;
    if (!disperseByWaves(s.top, s.columns, in_.cellside, t.begin, t.end,
        in_.wave.sed_factor, disp, s.stability))
      return failed(log, "wave dispersion", t);
    return true;
  }

private:
  const ModelInput& in_;
};

class WaveCurrents : public Process {
public:
  explicit WaveCurrents(const ModelInput& in)
    : Process("wave currents"), in_(in) {}

  void describe(ostream& log) const override {
    const WaveCurrentInput& c = in_.wave_currents;
    log << "Wave currents: factor " << c.factor << ", sediment factor " <<
      c.sed_factor << ", surf zone depth " << c.max_depth << " m" << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    const WaveCurrentInput& c = in_.wave_currents;
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    if (s.current_x.empty()) { // First step: written like the wave maps
      s.current_x.zeros(size(s.top));
      s.current_y.zeros(size(s.top));
      if (in_.carried.current_x.empty())
        out.put("WAVE_CUR_VX_MAP", s.current_x);
      if (in_.carried.current_y.empty())
        out.put("WAVE_CUR_VY_MAP", s.current_y);
    }
    Grid drivex, drivey;
    waveCurrentDrive(s.top, sea_level, c.factor, s.wave_energy_x,
      s.wave_energy_y, drivex, drivey);
    int iy = 0, ix = 0;
    if (hasInf(drivex, iy, ix) || hasInf(drivey, iy, ix))
      return notNumber(log, name(), "current", t, ix, iy);
    // Map of the current at the start of the step (written with the step)
    waveCurrentMap(s.top, sea_level, c.max_depth, drivex, drivey, s.current_x,
      s.current_y);
    moveByWaveCurrents(s.top, s.columns, in_.cellside, t.begin, t.end,
      sea_level, c.max_depth, c.sed_factor, drivex, drivey, lost_, gained_);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  wave currents carried " << lost_ * 1e-9 << " km3 out over the "
      "grid edges and brought " << gained_ * 1e-9 << " km3 in" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(lost_);
    w.put(gained_);
  }
  void load(StateReader& r) override {
    r.get(lost_);
    r.get(gained_);
  }

private:
  const ModelInput& in_;
  double lost_ = 0; // Volume carried out over the grid edges (m3)
  double gained_ = 0; // Volume brought in over the grid edges (m3)
};

////////////////////////////////////////////////////////////////////////////////
// DISPERSION

class Dispersion : public Process {
public:
  explicit Dispersion(const ModelInput& in) : Process("dispersion"), in_(in) {}

  void describe(ostream& log) const override {
    const DispersionInput& d = in_.disp;
    log << "Dispersion: " << d.factor.n_rows << " group(s)" << endl;
    for (int i = 0; i < (int)d.factor.n_rows; i++)
      log << "  group " << i + 1 << ": factor " << d.factor(i) << ", " <<
        d.level_curve[i].size() << " level curve point(s)" << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    if (!disperseSediment(s.top, s.columns, in_.cellside, t.begin, t.end,
        in_.sealevel_curve, in_.disp, s.stability))
      return failed(log, name(), t);
    return true;
  }

private:
  const ModelInput& in_;
};

////////////////////////////////////////////////////////////////////////////////
// SHEET FLOW AND STREAM POWER

class SheetFlow : public Process {
public:
  explicit SheetFlow(const ModelInput& in) : Process("sheet flow"), in_(in) {}

  void describe(ostream& log) const override {
    const SheetFlowInput& f = in_.sflow;
    log << "Sheet flow: " << f.factor.n_rows << " group(s), sediment "
      "factor " << f.sed_factor << ", plume length " << f.plume_length <<
      " m" << endl;
    for (int i = 0; i < (int)f.factor.n_rows; i++)
      log << "  group " << i + 1 << ": factor " << f.factor(i) << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    if (s.sheet_discharge.empty()) { // First step: written as initial state
      s.sheet_discharge.zeros(size(s.top));
      s.sheet_depth.zeros(size(s.top));
      if (in_.carried.sheet_discharge.empty())
        out.put("SFLOW_DISCHARGE_MAP", s.sheet_discharge);
      if (in_.carried.sheet_depth.empty())
        out.put("SFLOW_DEPTH_MAP", s.sheet_depth);
    }
    moveBySheetFlow(s.top, s.columns, in_.cellside, t.begin, t.end, sea_level,
      in_.sed_diameters, in_.sflow, s.sheet_discharge, s.sheet_depth, lost_,
      to_sea_, s.stability);
    int iy = 0, ix = 0;
    if (hasInf(s.sheet_discharge, iy, ix) || hasInf(s.sheet_depth, iy, ix))
      return notNumber(log, name(), "flow", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  sheet flow brought " << to_sea_ * 1e-9 << " km3 to the sea "
      "and carried " << lost_ * 1e-9 << " km3 out over the grid edges" <<
      endl;
  }

  void save(StateWriter& w) const override {
    w.put(lost_);
    w.put(to_sea_);
  }
  void load(StateReader& r) override {
    r.get(lost_);
    r.get(to_sea_);
  }

private:
  const ModelInput& in_;
  double lost_ = 0; // Volume carried out over the grid edges (m3)
  double to_sea_ = 0; // Volume brought to the sea (m3)
};

class StreamPower : public Process {
public:
  explicit StreamPower(const ModelInput& in)
    : Process("stream power"), in_(in) {}

  void describe(ostream& log) const override {
    const StreamPowerInput& p = in_.stream;
    log << "Stream power: erodibility " << p.k << " m/ka, m = " << p.m <<
      ", n = " << p.n << ", runoff " << p.runoff << " m/a, transport " <<
      p.transport << ", sediment erodibility x " << p.sed_k <<
      ", plume length " << p.plume_length << " m" << endl;
    if (p.rain_gradient != 0 || p.windward != 0)
      log << "  orographic rain: gradient " << p.rain_gradient << " per "
        "km, wind from " << p.wind_azimuth << " degrees, windward factor " <<
        p.windward << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    erodeByStreamPower(s.top, s.columns, in_.cellside, t.begin, t.end,
      sea_level, in_.sed_diameters, in_.stream, discharge_, lost_, to_sea_,
      s.rock_erodibility.empty() ? nullptr : &s.rock_erodibility,
      s.stability);
    int iy = 0, ix = 0;
    if (hasInf(discharge_, iy, ix))
      return notNumber(log, name(), "discharge", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  stream power brought " << to_sea_ * 1e-9 << " km3 to the sea "
      "and carried " << lost_ * 1e-9 << " km3 out over the grid edges" <<
      endl;
  }

  void save(StateWriter& w) const override {
    w.put(discharge_);
    w.put(lost_);
    w.put(to_sea_);
  }
  void load(StateReader& r) override {
    r.get(discharge_);
    r.get(lost_);
    r.get(to_sea_);
  }

private:
  const ModelInput& in_;
  Grid discharge_; // m3/s
  double lost_ = 0; // Volume carried out over the grid edges (m3)
  double to_sea_ = 0; // Volume brought to the sea (m3)
};

class Hillslope : public Process {
public:
  explicit Hillslope(const ModelInput& in) : Process("hillslope"), in_(in) {}

  void describe(ostream& log) const override {
    const HillslopeInput& h = in_.hillslope;
    log << "Hillslope: diffusivity " << h.diffusivity << " m2/ka";
    if (h.critical_slope > 0)
      log << ", critical slope " << h.critical_slope;
    log << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    diffuseHillslopes(s.top, s.columns, in_.cellside, t.duration, sea_level,
      in_.hillslope, moved_, to_sea_, s.stability);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  hillslope moved " << moved_ * 1e-9 << " km3, " << to_sea_ *
      1e-9 << " km3 of it into the sea" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(moved_);
    w.put(to_sea_);
  }
  void load(StateReader& r) override {
    r.get(moved_);
    r.get(to_sea_);
  }

private:
  const ModelInput& in_;
  double moved_ = 0; // Volume moved (m3)
  double to_sea_ = 0; // Volume moved into the sea (m3)
};

class SlopeFailure : public Process {
public:
  explicit SlopeFailure(const ModelInput& in)
    : Process("slope failure"), in_(in) {}

  void describe(ostream& log) const override {
    const SlopeFailureInput& f = in_.slope_failure;
    log << "Slope failure: critical angle";
    for (float a : f.critical_angle)
      log << " " << a;
    log << " degrees, runout angle " << f.runout_angle << " degrees";
    if (f.fine_diameter > 0)
      log << ", grains finer than " << f.fine_diameter << " mm run on to " <<
        f.turbidite_angle << " degrees";
    if (f.bedrock)
      log << ", the basement fails too";
    if (f.submarine_only)
      log << ", under the sea only";
    log << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    if (s.slope_failure.empty()) { // First step: written as initial state
      s.slope_failure.zeros(size(s.top));
      out.put("SLOPE_FAILURE_MAP", s.slope_failure);
    }
    if (t.step != step_) { // The map holds the whole step (all sub-steps)
      s.slope_failure.zeros(size(s.top));
      step_ = t.step;
    }
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    failSlopes(s.top, s.columns, in_.cellside, sea_level, in_.sed_diameters,
      in_.slope_failure, s.slope_failure, totals_, s.stability);
    int iy = 0, ix = 0;
    if (hasInf(s.slope_failure, iy, ix))
      return notNumber(log, name(), "failure", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  slope failure moved " << totals_.failed * 1e-9 << " km3 in " <<
      (long long)totals_.events << " node failures, " << totals_.turbidite *
      1e-9 << " km3 of it carried on by turbidity currents" << endl;
    if (totals_.unsettled > 0)
      log << "  slope failure: " << totals_.unsettled << " (sub-)step(s) "
        "ended with slopes still failing (carried to the next)" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(step_);
    w.put(totals_.failed);
    w.put(totals_.turbidite);
    w.put(totals_.events);
    w.put(totals_.unsettled);
  }
  void load(StateReader& r) override {
    r.get(step_);
    r.get(totals_.failed);
    r.get(totals_.turbidite);
    r.get(totals_.events);
    r.get(totals_.unsettled);
  }

private:
  const ModelInput& in_;
  int step_ = -1; // Step of the map
  SlopeFailureTotals totals_;
};

class Tides : public Process {
public:
  explicit Tides(const ModelInput& in) : Process("tides"), in_(in) {}

  void describe(ostream& log) const override {
    const TideInput& d = in_.tide;
    log << "Tides: range " << d.range << " m, period " << d.period <<
      " h, erosion factor " << d.factor << " m/ka, critical velocity";
    for (float u : d.critical_velocity)
      log << " " << u;
    log << " m/s, open sea below " << d.open_depth << " m, excursion " <<
      d.excursion << " m";
    if (!d.time_curve.empty())
      log << ", range times the time curve";
    log << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    bool first = s.tide_velocity.empty();
    moveByTides(s.top, s.columns, in_.cellside, t.begin, t.end, sea_level,
      in_.sed_diameters, in_.tide, s.tide_velocity, totals_, s.stability);
    if (first) // First step: written as initial state too
      out.put("TIDE_VELOCITY_MAP", s.tide_velocity);
    int iy = 0, ix = 0;
    if (hasInf(s.top, iy, ix))
      return notNumber(log, name(), "surface", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  tides took up " << totals_.eroded * 1e-9 << " km3 and laid "
      "it down where the water is quiet" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(totals_.eroded);
  }
  void load(StateReader& r) override {
    r.get(totals_.eroded);
  }

private:
  const ModelInput& in_;
  TideTotals totals_;
};

bool checkTides(const ModelInput& in, ostream& log) {
  const TideInput& d = in.tide;
  bool ok = d.critical_velocity.n_elem == in.sed_diameters.n_elem &&
    d.factor >= 0 && d.period > 0 && d.open_depth >= 0 && d.excursion > 0;
  for (float u : d.critical_velocity)
    ok = ok && u > 0;
  if (!ok)
    log << "ERROR: [tide]: critical_velocity needs one value above 0 per "
      "sediment (" << in.sed_diameters.n_elem << "); factor and open_depth "
      "must be 0 or more, period and excursion above 0" << endl;
  return ok;
}

class Pelagic : public Process {
public:
  explicit Pelagic(const ModelInput& in) : Process("pelagic"), in_(in) {}

  void describe(ostream& log) const override {
    const PelagicInput& p = in_.pelagic;
    log << "Pelagic rain: " << p.rate << " m/ka, hemipelagic " <<
      p.hemipelagic << " m/ka at the shore over " << p.shore_length <<
      " m; from " << p.min_depth << " m, full below " << p.full_depth <<
      " m";
    if (p.ccd > 0)
      log << "; carbonate dissolved below " <<
        (p.lysocline > 0 ? p.lysocline : p.ccd) << " m, none below " <<
        p.ccd << " m";
    if (!p.time_curve.empty())
      log << ", rates times the time curve";
    log << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    if (s.pelagic.empty()) { // First step: written as initial state
      s.pelagic.zeros(size(s.top));
      out.put("PELAGIC_MAP", s.pelagic);
    }
    if (t.step != step_) { // The map holds the whole step (all sub-steps)
      s.pelagic.zeros(size(s.top));
      step_ = t.step;
    }
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    rained_ += rainPelagic(s.top, s.columns, in_.cellside,
      0.5F * (t.begin + t.end), t.end - t.begin, sea_level, in_.pelagic,
      s.pelagic);
    int iy = 0, ix = 0;
    if (hasInf(s.pelagic, iy, ix))
      return notNumber(log, name(), "rain", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  pelagic rain laid down " << rained_ * 1e-9 << " km3" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(step_);
    w.put(rained_);
  }
  void load(StateReader& r) override {
    r.get(step_);
    r.get(rained_);
  }

private:
  const ModelInput& in_;
  int step_ = -1; // Step of the map
  double rained_ = 0; // Volume laid down (m3)
};

bool checkPelagic(const ModelInput& in, ostream& log) {
  const PelagicInput& p = in.pelagic;
  int nsed = (int)in.sed_diameters.n_elem;
  bool ok = p.rate >= 0 && p.hemipelagic >= 0 && p.shore_length > 0 &&
    p.min_depth >= 0 && p.full_depth >= p.min_depth && p.ccd >= 0 &&
    p.lysocline >= 0 && (int)p.composition.n_elem == nsed &&
    (p.hemipelagic_composition.empty() ||
     (int)p.hemipelagic_composition.n_elem == nsed);
  for (float id : p.carbonate)
    ok = ok && id == (float)(int)id && id >= 1 && id <= nsed;
  if (!ok)
    log << "ERROR: [pelagic]: composition (and hemipelagic_composition) "
      "need one value per sediment (" << nsed << "), carbonate sediment "
      "numbers 1 to " << nsed << "; rate, hemipelagic, min_depth, "
      "lysocline and ccd must be 0 or more, shore_length above 0, "
      "full_depth at least min_depth" << endl;
  return ok;
}

class Organic : public Process {
public:
  explicit Organic(const ModelInput& in) : Process("organic"), in_(in) {}

  void describe(ostream& log) const override {
    const OrganicInput& o = in_.organic;
    log << "Organic matter: productivity " << o.productivity << " gC/m2/a" <<
      (o.productivity_map.empty() ? "" : " times the map") <<
      (o.time_curve.empty() ? "" : " times the time curve") <<
      "; oxic burial " << o.burial_max << " S2/(S2 + " << o.burial_rate <<
      "2) (S cm/ka), anoxic at least " << o.anoxic_efficiency;
    if (o.omz_bottom > o.omz_top)
      log << "; oxygen minimum zone " << o.omz_top << "-" << o.omz_bottom <<
        " m";
    if (o.stagnant_depth > 0)
      log << "; anoxic below " << o.stagnant_depth << " m of trapped water";
    log << "; dry density " << o.dry_density << " kg/m3" << endl;
  }

  void prepare(const StepTime& t, ModelState& s) override {
    before_ = s.top; // The deposit of the (sub-)step is measured from here
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    if (s.toc.empty()) { // First step: written as initial state
      s.toc.zeros(size(s.top));
      s.oxygen.ones(size(s.top));
      out.put("TOC_MAP", s.toc);
      out.put("OXYGEN_MAP", s.oxygen);
    }
    if (t.step != step_) { // The maps hold the whole step (all sub-steps)
      carbon_.zeros(size(s.top));
      deposit_.zeros(size(s.top));
      step_ = t.step;
    }
    float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
    bottomOxygen(s.top, sea_level, in_.organic, s.oxygen);
    Grid dz = s.top - before_;
    dz.transform([](float v) { return v > 0 ? v : 0.0F; });
    double before = arma::accu(arma::conv_to<arma::mat>::from(carbon_));
    buriedCarbon(s.top, dz, s.oxygen, 0.5F * (t.begin + t.end),
      t.end - t.begin, sea_level, in_.organic, carbon_);
    buried_ += (arma::accu(arma::conv_to<arma::mat>::from(carbon_)) -
      before) * in_.cellside * in_.cellside;
    deposit_ += dz;
    double dry = (double)in_.organic.dry_density * 1000.0; // g/m3
    s.toc.zeros(size(s.top));
    for (arma::uword i = 0; i < s.toc.n_elem; i++) {
      double c = carbon_[i], m = dry * deposit_[i];
      if (m > 0)
        s.toc[i] = (float)(100.0 * c / (m + c));
    }
    int iy = 0, ix = 0;
    if (hasInf(s.toc, iy, ix))
      return notNumber(log, name(), "organic carbon", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  organic carbon buried " << buried_ * 1e-12 << " Mt" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(step_);
    w.put(before_);
    w.put(carbon_);
    w.put(deposit_);
    w.put(buried_);
  }
  void load(StateReader& r) override {
    r.get(step_);
    r.get(before_);
    r.get(carbon_);
    r.get(deposit_);
    r.get(buried_);
  }

private:
  const ModelInput& in_;
  int step_ = -1; // Step of the maps
  Grid before_; // Surface at the start of the (sub-)step
  Grid carbon_; // Carbon buried in the step (g/m2)
  Grid deposit_; // Deposit of the step (m)
  double buried_ = 0; // Organic carbon buried (g)
};

bool checkOrganic(const OrganicInput& o, ostream& log) {
  bool ok = o.productivity >= 0 && o.burial_max >= 0 &&
    o.burial_max <= 1 && o.burial_rate > 0 && o.anoxic_efficiency >= 0 &&
    o.anoxic_efficiency <= 1 && o.omz_top >= 0 && o.omz_bottom >= 0 &&
    o.stagnant_depth >= 0 && o.dry_density > 0;
  if (!ok)
    log << "ERROR: [organic]: productivity, omz_top, omz_bottom and "
      "stagnant_depth must be 0 or more, burial_max and anoxic_efficiency "
      "0 to 1, burial_rate and dry_density above 0" << endl;
  return ok;
}

class Karst : public Process {
public:
  explicit Karst(const ModelInput& in) : Process("karst"), in_(in) {}

  void describe(ostream& log) const override {
    const KarstInput& k = in_.karst;
    log << "Karst: soluble sediment";
    for (float id : k.soluble)
      log << " " << (int)id;
    log << " dissolved at " << k.rate << " m/ka above the sea, sealed by " <<
      k.cover << " m of insoluble cover";
    if (!k.time_curve.empty())
      log << ", rate times the time curve";
    log << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    if (s.karst.empty()) { // First step: written as initial state
      s.exposure.zeros(size(s.top));
      s.karst.zeros(size(s.top));
      out.put("EXPOSURE_MAP", s.exposure);
      out.put("KARST_MAP", s.karst);
    }
    if (t.step != step_) { // The maps hold the whole step (all sub-steps)
      s.exposure.zeros(size(s.top));
      s.karst.zeros(size(s.top));
      step_ = t.step;
    }
    dissolved_ += dissolveExposed(s.top, s.columns, in_.cellside, t.begin,
      t.end, in_.sealevel_curve, in_.karst, s.exposure, s.karst);
    int iy = 0, ix = 0;
    if (hasInf(s.karst, iy, ix))
      return notNumber(log, name(), "dissolution", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  karst dissolved " << dissolved_ * 1e-9 << " km3 (lost in "
      "solution)" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(step_);
    w.put(dissolved_);
  }
  void load(StateReader& r) override {
    r.get(step_);
    r.get(dissolved_);
  }

private:
  const ModelInput& in_;
  int step_ = -1; // Step of the maps
  double dissolved_ = 0; // Volume dissolved (m3)
};

class Cementation : public Process {
public:
  explicit Cementation(const ModelInput& in)
    : Process("cementation"), in_(in) {}

  void describe(ostream& log) const override {
    const CementationInput& c = in_.cementation;
    log << "Cementation: sediment";
    for (size_t k = 0; k < c.from.n_elem; k++)
      log << " " << (int)c.from(k) << " -> " << (int)c.to(k);
    log << "; marine " << c.marine_rate << " /ka in the top " <<
      c.marine_depth << " m under at most " << c.marine_max_depth <<
      " m of water, meteoric " << c.meteoric_rate << " /ka in the top " <<
      c.meteoric_depth << " m above the sea";
    if (!c.time_curve.empty())
      log << ", rates times the time curve";
    log << endl;
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    if (s.cement.empty()) { // First step: written as initial state
      s.cement.zeros(size(s.top));
      out.put("CEMENT_MAP", s.cement);
    }
    if (t.step != step_) { // The map holds the whole step (all sub-steps)
      s.cement.zeros(size(s.top));
      step_ = t.step;
    }
    cemented_ += cementColumns(s.top, s.columns, in_.cellside, t.begin,
      t.end, in_.sealevel_curve, in_.cementation, s.cement);
    int iy = 0, ix = 0;
    if (hasInf(s.cement, iy, ix))
      return notNumber(log, name(), "cementation", t, ix, iy);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  cementation turned " << cemented_ * 1e-9 << " km3 of "
      "sediment into cemented sediment" << endl;
  }

  void save(StateWriter& w) const override {
    w.put(step_);
    w.put(cemented_);
  }
  void load(StateReader& r) override {
    r.get(step_);
    r.get(cemented_);
  }

private:
  const ModelInput& in_;
  int step_ = -1; // Step of the map
  double cemented_ = 0; // Volume cemented (m3)
};

bool checkCementation(const ModelInput& in, ostream& log) {
  const CementationInput& c = in.cementation;
  int nsed = (int)in.sed_diameters.n_elem;
  bool ok = !c.from.empty() && c.from.n_elem == c.to.n_elem;
  for (size_t k = 0; ok && k < c.from.n_elem; k++) {
    float a = c.from(k), b = c.to(k);
    ok = a == (float)(int)a && b == (float)(int)b && a >= 1 && a <= nsed &&
      b >= 1 && b <= nsed && a != b;
    for (size_t j = 0; ok && j < c.from.n_elem; j++)
      ok = c.from(j) != b && (j == k || c.from(j) != a);
  }
  if (!ok) {
    log << "ERROR: [cementation]: from and to must list as many sediment "
      "numbers 1 to " << nsed << ", each from once, no to also in from" <<
      endl;
    return false;
  }
  if (!(c.marine_rate >= 0 && c.meteoric_rate >= 0 && c.marine_depth >= 0 &&
      c.marine_max_depth >= 0 && c.meteoric_depth >= 0)) {
    log << "ERROR: [cementation]: rates and depths must be 0 or more" <<
      endl;
    return false;
  }
  return true;
}

bool checkKarst(const ModelInput& in, ostream& log) {
  const KarstInput& k = in.karst;
  int nsed = (int)in.sed_diameters.n_elem;
  bool ok = !k.soluble.empty() && k.cover >= 0;
  for (float id : k.soluble)
    ok = ok && id == (float)(int)id && id >= 1 && id <= nsed;
  if (!ok)
    log << "ERROR: [karst]: soluble must list sediment numbers 1 to " <<
      nsed << ", cover must be 0 or more" << endl;
  return ok;
}

bool checkSlopeFailure(const ModelInput& in, ostream& log) {
  const SlopeFailureInput& f = in.slope_failure;
  if (f.critical_angle.n_elem != in.sed_diameters.n_elem) {
    log << "ERROR: [slope_failure]: critical_angle needs one value per "
      "sediment (" << in.sed_diameters.n_elem << ")" << endl;
    return false;
  }
  for (float a : f.critical_angle)
    if (!(a > 0 && a < 90)) {
      log << "ERROR: [slope_failure]: critical_angle must be above 0 and "
        "below 90 degrees" << endl;
      return false;
    }
  if (!(f.runout_angle > 0 && f.runout_angle < 90) ||
      !(f.turbidite_angle > 0 && f.turbidite_angle < 90) ||
      f.fine_diameter < 0) {
    log << "ERROR: [slope_failure]: runout_angle and turbidite_angle must "
      "be above 0 and below 90 degrees, fine_diameter 0 or more" << endl;
    return false;
  }
  return true;
}

bool checkStreamPower(const StreamPowerInput& p, ostream& log) {
  if (p.m < 0 || p.n <= 0 || p.runoff <= 0 || p.transport < 0 ||
      p.sed_k <= 0 || p.plume_length <= 0) {
    log << "ERROR: [stream_power]: m and transport must be 0 or more; n, "
      "runoff, sediment_erodibility and plume_length above 0" << endl;
    return false;
  }
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// GROWTH

class Growth : public Process {
public:
  explicit Growth(const ModelInput& in)
    : Process("growth"), in_(in), clarity_(growthUsesClarity(in.growth)) {}

  void describe(ostream& log) const override {
    const GrowthInput& g = in_.growth;
    log << "Growth: " << g.factor.n_rows << " group(s)" <<
      (clarity_ ? ", with water clarity" : "") << endl;
    for (int i = 0; i < (int)g.factor.n_rows; i++)
      log << "  group " << i + 1 << ": factor " << g.factor(i) <<
        ", sediment " << g.sed_id(i) <<
        (i < (int)g.factory.size() && !g.factory[i].empty() ?
          ", factory " + g.factory[i] : std::string()) << "; curve points: time " <<
        g.time_curve[i].size() << ", level " << g.level_curve[i].size() <<
        ", energy " << g.energy_curve[i].size() << ", clarity " <<
        g.clarity_curve[i].size() << endl;
  }

  void prepare(const StepTime& t, ModelState& s) override {
    if (clarity_) // Sediment not grown at the start of the (sub-)step
      clasticThickness(s.columns, in_.growth, clastic_before_);
  }

  bool run(const StepTime& t, ModelState& s, ResultFile& out,
    ostream& log) override {
    if (clarity_) {
      if (s.turbidity.empty() && in_.carried.turbidity.empty()) {
        // Written as initial state
        Grid zero(size(s.top), arma::fill::zeros);
        out.put("TURBIDITY_MAP", zero);
      }
      float sea_level = meanSeaLevel(in_.sealevel_curve, t.begin, t.end);
      turbidityMap(s.columns, in_.growth, s.top, sea_level, clastic_before_,
        t.duration, s.turbidity);
    }
    if (!growSediment(s.top, s.columns, t.begin, t.end, in_.sealevel_curve,
        in_.growth, s.wave_energy, s.turbidity, s.stability))
      return failed(log, name(), t);
    return true;
  }

  void save(StateWriter& w) const override {
    w.put(clastic_before_);
  }
  void load(StateReader& r) override {
    r.get(clastic_before_);
  }

private:
  const ModelInput& in_;
  bool clarity_; // Growth depends on water clarity (turbidity)
  Grid clastic_before_; // Sediment not grown at the start of the step (m)
};

bool checkGrowth(const ModelInput& in, ostream& log) {
  const GrowthInput& g = in.growth;
  for (int i = 0; i < (int)g.factor.n_rows; i++) {
    if ((int)(g.sed_id(i) + 0.5F) < 1 || g.sed_id(i) > in.sed_diameters.size()) {
      log << "ERROR: [[growth]] group " << i + 1 << ": sed_id (" <<
        g.sed_id(i) << ") must be a sediment, 1 to " <<
        in.sed_diameters.n_rows << endl;
      return false;
    }
  }
  return true;
}

} // namespace

bool makeTransport(const ModelInput& in, int nx, int ny,
  vector<unique_ptr<Process>>& list, ostream& log) {
  list.clear();
  if (!checkGrowth(in, log) || !checkChannels(in, nx, ny, log))
    return false;
  if (streamPowerOn(in.stream) && !checkStreamPower(in.stream, log))
    return false;
  if (slopeFailureOn(in.slope_failure) && !checkSlopeFailure(in, log))
    return false;
  if (in.karst.rate < 0) {
    log << "ERROR: [karst]: rate must be 0 or more" << endl;
    return false;
  }
  if (karstOn(in.karst) && !checkKarst(in, log))
    return false;
  if ((in.cementation.marine_rate < 0 || in.cementation.meteoric_rate < 0 ||
       cementationOn(in.cementation)) && !checkCementation(in, log))
    return false;
  if (in.tide.range < 0) {
    log << "ERROR: [tide]: range must be 0 or more" << endl;
    return false;
  }
  if (tidesOn(in.tide) && !checkTides(in, log))
    return false;
  if ((in.organic.productivity < 0 || organicOn(in.organic)) &&
      !checkOrganic(in.organic, log))
    return false;
  if ((in.pelagic.rate < 0 || in.pelagic.hemipelagic < 0 ||
       pelagicOn(in.pelagic)) && !checkPelagic(in, log))
    return false;
  if (in.hillslope.diffusivity < 0 || in.hillslope.critical_slope < 0) {
    log << "ERROR: [hillslope]: diffusivity and critical_slope must be 0 "
      "or more" << endl;
    return false;
  }

  bool channels = countActive(in.channel.factor) > 0;
  bool waves = in.wave.factor.n_elem > 0; // Also with zero factors
  shared_ptr<ChannelRun> run;
  if (channels) {
    run = make_shared<ChannelRun>();
    run->mult.assign(in.channel.factor.size(), 1);
    run->event_time.assign(in.channel.factor.size(), 0);
    list.push_back(make_unique<ChannelRefill>(in, run));
  }
  if (waves)
    list.push_back(make_unique<Waves>(in));
  if (in.wave_currents.factor != 0) {
    if (waves)
      list.push_back(make_unique<WaveCurrents>(in));
    else
      log << "WARNING: [wave_currents] needs waves ([[wave]]): ignored" <<
        endl;
  }
  if (countActive(in.disp.factor) > 0)
    list.push_back(make_unique<Dispersion>(in));
  if (channels)
    list.push_back(make_unique<ChannelFlow>(in, run));
  if (countActive(in.sflow.factor) > 0)
    list.push_back(make_unique<SheetFlow>(in));
  if (tidesOn(in.tide))
    list.push_back(make_unique<Tides>(in));
  if (hillslopeOn(in.hillslope))
    list.push_back(make_unique<Hillslope>(in));
  if (streamPowerOn(in.stream))
    list.push_back(make_unique<StreamPower>(in));
  if (countActive(in.growth.factor) > 0)
    list.push_back(make_unique<Growth>(in));
  if (pelagicOn(in.pelagic))
    list.push_back(make_unique<Pelagic>(in));
  if (slopeFailureOn(in.slope_failure))
    list.push_back(make_unique<SlopeFailure>(in));
  if (karstOn(in.karst))
    list.push_back(make_unique<Karst>(in));
  if (cementationOn(in.cementation))
    list.push_back(make_unique<Cementation>(in));
  if (organicOn(in.organic))
    list.push_back(make_unique<Organic>(in));
  return true;
}

} // namespace stdsa
