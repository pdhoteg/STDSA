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
    One step of all rivers (for the river code and its tests only)

    A river is a chain of segments. A segment ends at the sea, a lake, another
    river or the open edge; from the sill of a lake the next segment begins. For
    the solution the segments are cut into reaches where other rivers join them,
    so that all of a reach has one size of river.
\*---------------------------------------------------------------------------*/

#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "processes/river_bed.h"
#include "processes/river_channel.h"
#include "processes/river_water.h"
#include "processes/rivers.h"

namespace stdsa {

/// Limits of one increment, in river depths. Both are choices: small enough
/// that the results do not depend on them.
struct RiverLimits {
  double rise = 0.25;   // of a node of the bed
  double sea = 0.05;    // movement of the sea
};

/// What the tests want to know beyond the report
struct RiverTrace {
  std::vector<Point> steps;     // from the old mouth to the new one, in cells
  long plans = 0;               // increments tried
  long solves = 0;              // steps of Newton's method
  long drainages = 0;           // filled surfaces made
  double sandOverSills = 0.0;   // that left lakes, m³ with pores
  double sandIntoLakes = 0.0;   // that came to lakes, m³ with pores
};

class RiverRun {
public:
  RiverRun(Grid& top, Strata& strata, const std::vector<RiverSource>& sources,
           const RiverSettings& settings, const RiverLimits& limits,
           RiverTrace* trace);

  bool run(double duration_ka, double sea_begin, double sea_end,
           RiverState& state, RiverReport& report, std::string& error);

private:
  struct LakeWater {
    Lake lake;
    double found = 0.0;      // level when its nodes were found
    double checked = 0.0;    // level when its link to the sill was checked
  };
  struct Segment {
    std::vector<long> nodes;
    long sill = -1;                      // of the lake at its end, or -1
    std::shared_ptr<LakeWater> water;
  };
  using Course = std::vector<Segment>;

  /// Size of the river for a set of sources, and what follows from it
  struct Size {
    RiverChannel channel;
    double water = 0.0;                // m³/s
    double ridge = 0.0;                // W, m
    double reach2 = 0.0;               // (W/2)² in cells
    std::vector<double> mobility;      // per type, 0 for mud
    std::vector<double> all;           // the same with mud
    std::vector<double> share;         // that settles at a node, per type
  };

  enum class End { sea, lake, river, edge };

  struct Reach {
    int river = 0;
    int segment = 0;
    int first = 0;                     // place of its first node there
    std::vector<long> nodes;           // without the one it ends at
    End end = End::sea;
    long endNode = -1;
    long sill = -1;                    // of the lake at its end
    std::shared_ptr<LakeWater> water;
    int next = -1;                     // reach that gets what leaves
    std::vector<int> sources;
    Size size;
    std::vector<std::vector<long>> ridge;   // nodes that rise with each node
    std::vector<std::vector<long>> sides;   // nodes that fall with it
    // One increment
    std::vector<std::vector<long>> rising;  // ridge without the bar
    std::vector<std::vector<long>> falling;
    std::vector<double> surface;            // fractions, types per node
    std::vector<double> rate;               // greatest fall, m/ka
    std::vector<double> loose;              // deposits, m
    ReachProblem problem;
    ReachResult result;
    std::vector<double> load;               // that arrives, m over a cell
  };

  /// What comes of a trial of an increment
  struct Trial {
    enum Kind { good, tooHigh, tooMuch, unsolved } kind = good;
    double part = 1.0;                 // of its length to try next
    long node = -1;
    std::string text;
  };

  // Set up
  bool check(double duration, double sea_begin, double sea_end,
             const RiverState& state, std::string& error) const;
  bool makeSize(const std::vector<int>& sources, Size& size, bool& limited,
                std::string& error) const;
  void writeNotes(RiverReport& report) const;
  void readState(const RiverState& state);
  void writeState(RiverState& state) const;

  // Courses
  void newDrainage();
  bool isSea(long node) const;
  bool isOutlet(long node) const;
  bool isRiverBefore(int river, long node) const;
  void followWater(int river, Course rest);
  void straightTo(int river, long target);
  Course courseBelow(int river, long node) const;
  bool cutCourse(int river);
  void markCourse(int river);
  bool findLake(int river, int segment);
  bool leaveMouth(int river, int segment);
  bool stepForward(const Reach& reach);
  bool checkMouth(const Reach& reach);
  bool atSea(long node) const;
  bool prepare(std::string& error);
  bool buildReaches(std::string& error);
  void shareGround();
  StandingWater waterAt(const Reach& reach) const;

  // One increment
  void readBed();
  double levelBelow(const Reach& reach) const;
  Trial plan(double time);
  Trial planReach(Reach& reach, double time);
  void passBed(const Reach& reach, std::vector<double>& load,
               std::vector<double>* factor) const;
  void commit(double time);
  void commitReach(Reach& reach);
  void layGrains(long node, double sand, double mud);
  double exchange(long node, double dz, const Size& size);
  void moveOn();
  bool findBreakout(const Reach& reach, int& place, long& low) const;

  std::string place(long node) const;

  Grid& top_;
  Strata& strata_;
  const std::vector<RiverSource>& sources_;
  const RiverSettings& settings_;
  const RiverLimits limits_;
  RiverTrace* trace_;
  const long nx_, ny_;
  const int types_;
  const double area_;                  // of a cell, m²

  double sea_ = 0.0;
  Edge edge_ = Edge::lowest;           // open edge of this step
  std::vector<char> sand_;             // per type
  double finest_ = 0.0;                // sand class of the run, m
  std::vector<double> ownDepth_;       // H0 of each source alone
  std::vector<Course> courses_;
  std::vector<Course> before_;         // the same after the last check
  std::vector<Reach> reaches_;         // in the order of the solution
  bool changed_ = true;                // courses differ from the reaches
  bool seaThere_ = false;              // whether any node is under the sea
  std::vector<long> joins_;            // node where each river joins, or -1

  DrainageUpdate flood_;
  const Drainage& drainage_ = flood_.result();
  bool drained_ = false;               // drainage_ fits the surface

  struct Mark { int river = -1; long place = 0; };
  std::vector<Mark> marks_;            // rivers on the nodes
  std::vector<long> marked_;
  struct Owner { int reach = -1; int place = 0; double d2 = 0.0; long node = 0; };
  std::vector<Owner> owners_;          // course node of each ridge node
  std::vector<long> owned_;
  std::vector<long> bar_;              // increment in which a node is bar
  long increment_ = 0;

  MouthWater mouths_;
  std::map<long, double> came_;        // sand that came to each mouth since
                                       // the river is there, m over a cell
  RiverLedger ledger_;
  std::vector<CarefulSum> in_, out_;
  std::vector<double> sandLoad_, mudLoad_, work_;   // of the reach in work
  long stepsForward_ = 0;
  long breakouts_ = 0;
};

} // namespace stdsa
