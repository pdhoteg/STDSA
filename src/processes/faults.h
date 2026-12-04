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
    Kinematic faults (normal, reverse, strike-slip, oblique)

    Each fault is a surface trace (polyline, model coordinates in m, the same
    frame as CHANNEL_SOURCES), a dip, a rake (or a type) and a slip rate
    (m/ka) with an optional time curve (multiplier).

    The horizontal motion of the hanging-wall side relative to the other side
    is built from the rake: a dip-slip part (opening or closing normal to the
    reference strike: FAULT_STRIKE, or the direction from the first to the
    last trace point) and a strike-slip part (parallel to it). At each trace
    segment, the component of that motion normal to the segment (opening > 0)
    gives the vertical motion:
      dip-slip part: throw = opening * tan(dip), shared between the hanging
        wall (1 / (1 + r)) and the footwall (r / (1 + r)), r = footwall ratio
        (normal fault: hanging wall down, footwall up; reverse: the opposite)
        at bends both sides subside by (opening / 2) * tan(dip) (releasing
        bend, pull-apart) or rise (restraining bend, push-up)
      oblique slip: both
    The motion decays exponentially away from the trace and tapers to zero at
    the fault tips.

    The vertical displacement is added to TECTONICS, so all outputs treat
    it like vertical tectonics.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iostream>
#include <vector>
#include "../core/types.h"

namespace stdsa {

/// Fault keywords as read (one entry per FAULT_FACTOR group; 0 or a
/// missing entry means the default)
struct FaultInput {
  Vec factor; // FAULT_FACTOR: slip rate (m/ka)
  CurveList trace; // FAULT_TRACE: surface trace (x, y in m)
  Vec type; // FAULT_TYPE: 1 normal, 2 reverse, 3 dextral, 4 sinistral, 5 rake
  Vec rake; // FAULT_RAKE: degrees (FAULT_TYPE 5)
  Vec dip; // FAULT_DIP: degrees
  Vec hw_side; // FAULT_HW_SIDE: 1 right of trace direction, -1 left
  Vec strike; // FAULT_STRIKE: reference strike azimuth (degrees, 0: trace ends)
  Vec hw_decay; // FAULT_HW_DECAY: hanging-wall decay length (m)
  Vec fw_decay; // FAULT_FW_DECAY: footwall decay length (m)
  Vec fw_ratio; // FAULT_FW_RATIO: footwall uplift / hanging-wall subsidence
  Vec taper; // FAULT_TAPER: 1 elliptical, 2 bell, 3 none
  CurveList time_curve; // TIME_FAULT_CURVE: slip-rate multiplier through time
};

/// Fault types (FAULT_TYPE)
enum class FaultType { Normal = 1, Reverse = 2, Dextral = 3, Sinistral = 4,
  Rake = 5 };

/// Along-strike taper (FAULT_TAPER)
enum class FaultTaper { Elliptical = 1, Bell = 2, None = 3 };

/// One fault with its parameters (defaults applied) and its displacement
/// per m of slip at every grid node
struct Fault {
  Curve trace; // Surface trace (x, y in m)
  float factor = 0; // Slip rate (m/ka)
  FaultType type = FaultType::Normal;
  float rake = -90; // Degrees
  float dip = 60; // Degrees
  int hwside = 1; // 1: hanging wall right of trace direction, -1: left
  float strike = 0; // Reference strike azimuth (degrees; 0: first to last point)
  float hwdecay = 4000; // Hanging-wall decay length (m)
  float fwdecay = 2000; // Footwall decay length (m)
  float fwratio = 0.25F; // Footwall uplift / hanging-wall subsidence
  FaultTaper taper = FaultTaper::Elliptical;
  float length = 0; // Trace length (m)
  Curve time_curve; // Slip-rate multiplier through time
  Grid response; // Vertical displacement per m of slip (m/m)
};

/// All faults of a model
class FaultSet {
public:
  /// Build from the keywords read; checks input, applies defaults and
  /// computes the displacement per m of slip on a grid of nx * ny nodes
  /// with spacing cellside
  bool build(const FaultInput& in, float cellside, int nx, int ny,
    std::ostream& ostr);

  /// Number of faults
  size_t size() const { return faults_.size(); }

  /// Whether any fault has a non-zero slip rate
  bool active() const;

  /// Add the vertical displacement of all faults between timebeg and
  /// timeend (ka) to tectonics, and set throw to that increment
  bool addDisplacement(Grid& tectonics, float timebeg, float timeend,
    Grid& throwinc) const;

  /// Print a summary of each fault
  void print(std::ostream& ostr) const;

  const Fault& operator[](size_t i) const { return faults_[i]; }

private:
  std::vector<Fault> faults_;
};

/// Compute the vertical displacement per m of slip of one fault on a grid
/// of nx * ny nodes with spacing cellside (node (i, j) at x = i * cellside,
/// y = j * cellside)
bool faultResponse(Fault& fault, int nx, int ny, float cellside);

} // namespace stdsa
