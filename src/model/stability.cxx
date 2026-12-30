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
    Stability of the explicit schemes: records, report and settings
\*---------------------------------------------------------------------------*/

#include "stability.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <ostream>
#include <sstream>

using namespace std;

namespace stdsa {

namespace {

const char* kNames[] = {"slope dispersion", "wave dispersion", "hillslope",
  "salt", "sheet flow", "stream power", "growth", "tides",
  "slope failure", "rivers", "longshore drift"};

// What each scheme counts and the setting that changes it
const char* kUnits[] = {"increments", "increments", "sub-steps",
  "sub-steps", "increments", "increments", "increments", "passes",
  "passes", "increments", "increments"};

} // namespace

int Stability::cap(int cap) const {
  if (in_.cap_factor == 1)
    return cap;
  double c = std::ceil((double)cap * in_.cap_factor);
  return c > 2.0e9 ? 2000000000 : std::max(1, (int)c);
}

void Stability::capHit(Scheme s, double needed, int used) {
  Totals& t = t_[(size_t)s];
  t.capped++;
  if (t.first_capped < 0)
    t.first_capped = step_;
  t.most_needed = std::max(t.most_needed, needed);
  if (in_.stop && !must_stop_) {
    must_stop_ = true;
    ostringstream m;
    m << kNames[(int)s] << " in step " << step_ + 1 << " needed ";
    if (needed > used)
      m << (long long)std::ceil(needed) << " " << kUnits[(int)s] <<
        ", more than its cap of " << used;
    else
      m << "more than its cap of " << used << " " << kUnits[(int)s];
    m << " ([stability] on_limit = \"stop\"; raise cap_factor or shorten "
      "the step)";
    stop_message_ = m.str();
  }
}

void Stability::record(Scheme s, int used, double number, double limit,
  double needed) {
  Totals& t = t_[(size_t)s];
  t.calls++;
  t.most = std::max(t.most, used);
  t.number = std::max(t.number, number);
  if (limit > 0)
    t.limit = limit;
  if (needed > used)
    capHit(s, needed, used);
}

void Stability::passes(Scheme s, int used, bool capped) {
  Totals& t = t_[(size_t)s];
  t.calls++;
  t.most = std::max(t.most, used);
  if (capped)
    capHit(s, 0, used);
}

void Stability::solved(Scheme s, int increments, long long rejected,
  double beta, double error) {
  Totals& t = t_[(size_t)s];
  t.calls++;
  t.most = std::max(t.most, increments);
  t.number = std::max(t.number, beta);
  t.rejected += rejected;
  t.error = std::max(t.error, error);
  t.solver = true;
}

void Stability::limited(Scheme s, long long nodes) {
  t_[(size_t)s].limited += nodes;
}

void Stability::describe(ostream& log) const {
  if (in_.diffusion_number == 0 && in_.cap_factor == 1 && !in_.stop)
    return;
  log << "Stability: ";
  if (in_.diffusion_number > 0)
    log << "diffusion number at most " << in_.diffusion_number << " per "
      "increment (hillslope)";
  else
    log << "each scheme's own increments";
  log << ", caps x " << in_.cap_factor << ", " << (in_.stop ? "stop" :
    "warn") << " when a cap is reached" << endl;
}

void Stability::report(ostream& log) const {
  bool any = false;
  for (const Totals& t : t_)
    any = any || t.calls > 0;
  if (!any)
    return;
  ios state(nullptr);
  state.copyfmt(log);
  log << "Stability of the explicit schemes (most increments of a call; "
    "diffusion number D dt / dx2 of the fastest sediment and its explicit "
    "limit; calls cut short by the cap):" << endl;
  log << "  " << left << setw(18) << "scheme" << right << setw(8) <<
    "calls" << setw(12) << "most" << setw(9) << "number" << setw(8) <<
    "limit" << setw(8) << "capped" << endl;
  for (int k = 0; k < (int)Scheme::Count; k++) {
    const Totals& t = t_[k];
    if (t.calls == 0)
      continue;
    log << "  " << left << setw(18) << kNames[k] << right << setw(8) <<
      t.calls << setw(12) << t.most;
    if (t.solver)
      log << setw(9) << "-" << setw(8) << "-";
    else if (t.limit > 0)
      log << fixed << setprecision(3) << setw(9) << t.number << setw(8) <<
        t.limit;
    else
      log << setw(9) << "-" << setw(8) << "-";
    log << setw(8) << t.capped << endl;
    log.copyfmt(state);
  }
  for (int k = 0; k < (int)Scheme::Count; k++) {
    const Totals& t = t_[k];
    if (!t.solver)
      continue;
    log << "  " << kNames[k] << ": ";
    if (k == (int)Scheme::WaveDispersion)
      log << "shoreface solver, ";
    else
      log << "diffusion solver, largest beta " << setprecision(4) <<
        t.number << " (at most 2000), ";
    log << t.rejected <<
      " increment(s) tried again, largest estimated error " <<
      setprecision(3) << t.error << " m (" <<
      (k == (int)Scheme::WaveDispersion ? "wave_height_tolerance " :
        "height_tolerance ") <<
      (k == (int)Scheme::WaveDispersion ? in_.wave_height_tolerance :
        in_.height_tolerance) << " m)" << endl;
    log.copyfmt(state);
  }
  const Totals& hs = t_[(int)Scheme::Hillslope];
  if (hs.limited > 0)
    log << "  hillslope: the flux limiter cut the flux at " << hs.limited <<
      " node sub-steps" << endl;

  // Warnings
  for (int k = 0; k < (int)Scheme::Count; k++) {
    const Totals& t = t_[k];
    if (t.limit > 0 && t.number > t.limit * 1.0000001)
      log << "WARNING: " << kNames[k] << ": the diffusion number reached " <<
        setprecision(3) << t.number << ", above the explicit limit " <<
        t.limit << ": pits and peaks can overshoot; [stability] "
        "diffusion_number = 0.2 takes more increments" << endl;
    if (t.capped > 0) {
      log << "WARNING: " << kNames[k] << ": " << t.capped << " call(s) "
        "cut short by the cap of " << kUnits[k] << " (first in step " <<
        t.first_capped + 1;
      if (t.most_needed > 0)
        log << ", up to " << (long long)std::ceil(t.most_needed) <<
          " needed";
      log << "); [stability] cap_factor raises the cap, or shorten the "
        "step" << endl;
    }
    log.copyfmt(state);
  }
}

void Stability::save(StateWriter& w) const {
  w.tag("stability");
  for (const Totals& t : t_) {
    w.put(t.calls);
    w.put(t.most);
    w.put(t.number);
    w.put(t.limit);
    w.put(t.capped);
    w.put(t.first_capped);
    w.put(t.most_needed);
    w.put(t.limited);
    w.put(t.rejected);
    w.put(t.error);
    w.put((int)t.solver);
  }
}

void Stability::load(StateReader& r) {
  r.tag("stability");
  for (Totals& t : t_) {
    r.get(t.calls);
    r.get(t.most);
    r.get(t.number);
    r.get(t.limit);
    r.get(t.capped);
    r.get(t.first_capped);
    r.get(t.most_needed);
    r.get(t.limited);
    r.get(t.rejected);
    r.get(t.error);
    int solver = 0;
    r.get(solver);
    t.solver = solver != 0;
  }
}

} // namespace stdsa
