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
    Facies classification ([[facies]]), net-to-gross and the connectivity
    of the net (sand) bodies

    Each [[facies]] table is a class with rules; the deposit of a step
    (the layers added in the step) is given, at every node at the end of
    the step, the first class (in file order) whose rules it meets:
      water_depth  [min, max]: sea level less the surface (m; negative
                   above sea level)
      sediments, fraction  [min, max]: part of the deposit made of the
                   grain classes listed (1 = SED1, ...)
      thickness    [min, max]: thickness of the deposit of the step (m)
    A rule not given always holds. A deposit that meets no class, and an
    empty one, has class 0. The class stays with the layer for the rest of
    the run (moving with the columns), even if the layer is later partly
    eroded; layers of a continued run are class 0.

    Classes with net = true are the net (reservoir) facies. After the last
    step the net layers are joined into bodies: two net layers touch when
    they follow each other in a column (empty layers between them do not
    separate them) or when they are in neighbouring columns (west-east,
    south-north) and overlap in elevation. Written:
      FACIES              with every step: the class of the deposit of the
                          step (0: none)
      NET_TO_GROSS        net thickness / deposit thickness (0: no deposit)
      NET_THICKNESS       net thickness (m)
      CONNECTED_FRACTION  part of the net thickness in the largest body
      NET_BODY            per step: rank of the body of the deposit of the
                          step (1 = the largest; 0: not net)
    and in the log the volume of each class, the net-to-gross, the number
    of bodies (and of those with 1 % of the net or more) and the part of
    the net in the largest.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "../core/column_grid.h"
#include "../core/types.h"
#include "checkpoint.h"

namespace stdsa {

class ResultFile;

struct FaciesClass {
  std::string name;
  bool has_depth = false;
  float depth_min = 0, depth_max = 0; // water_depth (m)
  std::vector<int> sediments; // Grain classes, from 1
  bool has_fraction = false;
  float fraction_min = 0, fraction_max = 1; // fraction
  bool has_thickness = false;
  float thickness_min = 0, thickness_max = 0; // thickness (m)
  bool net = false;
};

struct FaciesInput {
  std::vector<FaciesClass> classes; // [[facies]] tables, in file order
  bool on() const { return !classes.empty(); }
};

/// Facies of the layers of every column
class Facies {
public:
  /// Check the classes against the grain classes and start with the
  /// layers of columns (class 0); false and a message on log on an error
  bool setup(const FaciesInput& in, const ColumnGrid& columns,
    std::ostream& log);

  /// Settings, for the log
  void describe(std::ostream& log) const;

  /// After a step: class the layers added since the last call (water
  /// depth sealevel - top) and drop those removed; map: the class of the
  /// deposit of the step at every node
  void afterStep(const ColumnGrid& columns, const Grid& top, float sealevel,
    Grid& map);

  /// Every node takes the layers of node src[iy * nx + ix]
  void gather(const std::vector<int>& src);

  /// Class of each layer of node (ix, iy)
  const std::vector<unsigned char>& classes(int ix, int iy) const {
    return codes_[(size_t)iy * nx_ + ix];
  }
  /// Names of the classes (class i + 1 is names()[i])
  std::vector<std::string> names() const;

  /// After the last step: the net-to-gross and body maps (to out) and the
  /// report (to log). layers: layer counts at the start and at the end of
  /// each step (as for [cementation])
  void finish(const ColumnGrid& columns, const Grid& top,
    const std::vector<Grid>& layers, float cellside, ResultFile& out,
    std::ostream& log) const;

  /// State kept from step to step, for a checkpoint (checkpoint.h)
  void save(StateWriter& w) const;
  void load(StateReader& r);

private:
  /// Class of a deposit sed (thickness h) at water depth d
  unsigned char classOf(const float* sed, float h, float d) const;

  FaciesInput in_;
  int nx_ = 0, ny_ = 0;
  std::vector<std::vector<unsigned char>> codes_; // Per node, per layer
};

} // namespace stdsa
