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
    Mud under waves. Waves keep mud moving where their stress on the bed is
    above a limit, and let it rest in deeper or sheltered water. Mud that
    cannot rest is taken up, spreads through the water, and is laid down
    where it can rest.

    Stress: orbital speed of linear waves, with the larger of the smooth
    friction factor of Soulsby (1997) and the rough one of Swart (1974).
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "processes/wave_field.h"

namespace stdsa {

struct WaveMudSettings {
  double cellside = 0, sea_level = 0;  // m
  double critical_stress = 0.08;       // Pa, up to which mud can rest
  double mud_strength = 1;             // Pa, of firm mud
  double mixing = 100;                 // m²/s, of the water
  double floc_settling = 0.001;        // m/s
  // Mean waves of the coast, significant height (m) in deep water and
  // period (s). Both 0: the means of the conditions
  double height = 0, period = 0;
  int fresh_from = 1;                  // first layer that counts as fresh
  std::vector<double> diameter;        // m, one per class
};

/// What `restMud` did, in m³ per type, pores included. For each type
/// taken + waiting before = settled + left + waiting
struct WaveMudReport {
  std::vector<double> taken;    // from the bed
  std::vector<double> settled;  // on the bed
  std::vector<double> left;     // over the open edges of the grid
  std::vector<double> waiting;  // still in the water after the call
  int rounds = 0;               // of spreading
};

/// Takes up the mud that the waves do not let rest and lays it down where
/// it can. `fields` are the wave fields of `conditions`, of which only the
/// heights are used. `waiting` is the mud that found no place (m, the types
/// of a node next to each other); empty: none. The layers need a newest
/// layer that takes the deposits. On an error nothing is changed. If a
/// linear system is not solved, which is not expected, its mud waits, the
/// call is good and `error` holds a note; else `error` is empty.
bool restMud(Grid& top, Strata& strata,
             const std::vector<WaveCondition>& conditions,
             const std::vector<WaveFieldResult>& fields,
             const WaveMudSettings& settings, std::vector<double>& waiting,
             WaveMudReport& report, std::string& error);

/// Greatest stress (Pa) on a muddy bed under waves of orbital speed u (m/s)
double mudBedStress(double orbital, double period);

/// The same at depth h (m) for waves of height Hrms (m), which is at most
/// the largest that this depth allows
double mudBedStress(const DepthTable& table, double period, double hrms,
                    double depth);

/// The depths in which waves of one period stress the bed by more than a
/// limit. For waves of one height these are all depths of one range: in
/// deeper water the waves do not reach the bed, and in a film of water they
/// are too low.
class StirredDepth {
public:
  /// `gamma` is the breaker index of the waves, `stress` the limit in Pa
  StirredDepth(double period, double gamma, double stress);

  /// The range of depths (m) for the height Hrms; false if there is none
  bool range(double hrms, double& least, double& greatest) const;

private:
  double depth(double kh) const;

  double omega_;            // 1/s
  double speed_;            // orbital speed that gives the limit, m/s
  bool any_ = false;        // the highest waves pass the limit somewhere
  double shallow_ = 0;      // kh between which the highest waves that
  double deep_ = 0;         // the depth allows pass the limit
  double least_ = 0;        // the shallower one as a depth, m
};

}  // namespace stdsa
