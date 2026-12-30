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
    Stability of the explicit schemes ([stability]): what each scheme
    needed and used, and the settings that change it

    The explicit schemes split a step into increments (sub-steps or
    passes). Each call tells the monitor how many it used, the diffusion
    number reached (D dt / dx^2 for the fastest sediment, where the scheme
    is a diffusion) against its explicit limit, and whether its cap on
    increments cut the call short. Slope dispersion also counts the ties
    between neighbours that one increment turned the other way round by
    more than 1 cm (an overshoot of a pit or a peak). Recording reads the
    run only: the results are those of the run without the monitor.

    [stability] changes the increments:
      diffusion_number  largest diffusion number of an increment of slope
                        and wave dispersion and hillslope diffusion; the
                        increments are those that keep it (without it:
                        dispersion takes 4 x its number rounded up, at
                        least 5, and hillslope as many: both keep 0.25)
      cap_factor        factor on every cap of increments and passes
      on_limit          "warn" (default) or "stop": stop the run when a
                        cap cut a call short
    The log ends with a table: per scheme the most increments of a step,
    the highest number reached and its limit, the calls cut short by the
    cap, and the overshoots; warnings say what to change.
\*---------------------------------------------------------------------------*/

#pragma once

#include <array>
#include <iosfwd>
#include <string>

#include "checkpoint.h"

namespace stdsa {

struct StabilityInput {
  double diffusion_number = 0; // 0: each scheme's own count
  double height_tolerance = 0.01; // m, estimated error of an increment of
                                  // slope dispersion
  double wave_height_tolerance = 0.1; // m, the same for the waves
  double cap_factor = 1; // On every cap of increments and passes
  bool stop = false; // on_limit = "stop"
};

/// The explicit schemes that report to the monitor
enum class Scheme {
  Dispersion, WaveDispersion, Hillslope, Salt, SheetFlow, StreamPower,
  Growth, Tides, SlopeFailure, Rivers,
  LongshoreDrift, Count
};

class Stability {
public:
  explicit Stability(const StabilityInput& in = StabilityInput())
    : in_(in) {}

  /// Largest diffusion number of an increment (0: the scheme's own count)
  double diffusionNumber() const { return in_.diffusion_number; }
  /// Cap of increments or passes of a scheme whose own cap is cap
  int cap(int cap) const;

  /// Step under way (from 0), for the messages
  void setStep(int step) { step_ = step; }

  /// One call of a scheme: increments used, the number reached and its
  /// limit (0: not a diffusion), and the increments needed (more than
  /// used: the cap cut the call short)
  void record(Scheme s, int used, double number, double limit,
    double needed);
  /// One call that ran passes until it settled: capped when it had not
  void passes(Scheme s, int used, bool capped);
  /// One call of the diffusion solver (slope and wave dispersion):
  /// increments accepted and rejected, the largest beta = dt max 2 sum
  /// D_f / dx2 of an increment and the largest estimated error (m)
  void solved(Scheme s, int increments, long long rejected, double beta,
    double error);
  /// Nodes where a flux limiter cut the flux (hillslope)
  void limited(Scheme s, long long nodes);

  /// A cap cut a call short with on_limit = "stop"
  bool mustStop() const { return must_stop_; }
  const std::string& stopMessage() const { return stop_message_; }

  /// Settings, for the log (nothing when [stability] is not given)
  void describe(std::ostream& log) const;
  /// Table and warnings after the run
  void report(std::ostream& log) const;

  /// Totals so far, for a checkpoint
  void save(StateWriter& w) const;
  void load(StateReader& r);

private:
  struct Totals {
    long long calls = 0;
    int most = 0; // Most increments of a call
    double number = 0; // Highest number reached
    double limit = 0;
    long long capped = 0; // Calls cut short by the cap
    int first_capped = -1; // Step of the first
    double most_needed = 0;
    long long limited = 0; // Flux-limited nodes
    long long rejected = 0; // Increments of the solver tried again
    double error = 0; // Largest estimated error of the solver (m)
    bool solver = false; // Reported by solved
  };
  void capHit(Scheme s, double needed, int used);

  StabilityInput in_;
  int step_ = 0;
  std::array<Totals, (size_t)Scheme::Count> t_{};
  bool must_stop_ = false;
  std::string stop_message_;
};

} // namespace stdsa
