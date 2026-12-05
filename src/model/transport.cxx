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
        in_.wave.sed_factor, disp))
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
        in_.sealevel_curve, in_.disp))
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
      to_sea_);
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
      sea_level, in_.sed_diameters, in_.stream, discharge_, lost_, to_sea_);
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
      in_.hillslope, moved_, to_sea_);
    return true;
  }

  void reportTotals(ostream& log) const override {
    log << "  hillslope moved " << moved_ * 1e-9 << " km3, " << to_sea_ *
      1e-9 << " km3 of it into the sea" << endl;
  }

private:
  const ModelInput& in_;
  double moved_ = 0; // Volume moved (m3)
  double to_sea_ = 0; // Volume moved into the sea (m3)
};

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
        ", sediment " << g.sed_id(i) << "; curve points: time " <<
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
        in_.growth, s.wave_energy, s.turbidity))
      return failed(log, name(), t);
    return true;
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
  if (hillslopeOn(in.hillslope))
    list.push_back(make_unique<Hillslope>(in));
  if (streamPowerOn(in.stream))
    list.push_back(make_unique<StreamPower>(in));
  if (countActive(in.growth.factor) > 0)
    list.push_back(make_unique<Growth>(in));
  return true;
}

} // namespace stdsa
