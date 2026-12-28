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
    Horizons: the surfaces written so far, followed while compaction
    lowers them, the faults move the columns sideways and the fault
    profiles fold the buried layers ([structure] fold_layers)

    After the last step the result gets HORIZON_SHIFT (the lowering of
    every written surface since it was written) and, with lateral motion,
    HORIZON_DX and HORIZON_DY (how far each layer has moved).
\*---------------------------------------------------------------------------*/

#pragma once

#include <functional>
#include <vector>

#include "model_state.h"
#include "../processes/compaction.h"

namespace stdsa {

class Horizons {
public:
  /// Start from the surfaces of the initial layers (written), for a run
  /// with compaction, lateral motion and/or folding of buried layers
  void start(const std::vector<Grid>& written, bool compaction,
    bool lateral, bool fold, const Grid& top, const Strata& strata);

  /// Whether horizons are followed at all
  bool on() const { return compaction_ || lateral_ || fold_; }

  /// Folding: lower each horizon (not cut by erosion) by down(ix, iy,
  /// depth), depth its depth below top (both without the tectonics)
  void fold(const Grid& top,
    const std::function<double(int, int, double)>& down);

  /// Folding: the layers of a node are about to be stretched (factor as in
  /// Strata::stretch); they stay as compacted as they are
  void stretched(long node, const double* factor, const Strata& strata);

  /// Thickness (m) and mass (kg/m2) of the deposits (depositMass)
  void deposits(const Strata& strata, const CompactionInput& in,
    double water_density, Grid& thickness, Grid& mass) const {
    depositMass(strata, reached_, in, water_density, thickness, mass);
  }

  /// How far each layer is compacted (compactColumns)
  const std::vector<Grid>& reached() const { return reached_; }

  /// Start of a step at surface top
  void beginStep(const Grid& top);

  /// After a process: keep the lowest surface of the step
  void afterProcess(const Grid& top);

  /// The structure moved the surface by dz
  void raise(const Grid& dz);

  /// Compaction of the columns over the step (top lowered)
  void compact(Grid& top, Strata& strata, const CompactionInput& in,
    const Grid& tectonics);

  /// The columns moved: node i now holds the column of node src[i]; told
  /// is the tectonics before the move (moved columns keep their elevation)
  void move(const std::vector<int>& src, const Grid& told, double cellside,
    int nx);

  /// A surface was written
  void add(const Grid& surface);

  /// HORIZON_SHIFT (and HORIZON_DX, HORIZON_DY) after the last step
  void write(ResultFile& out) const;

  /// State kept from step to step, for a checkpoint (checkpoint.h)
  void save(StateWriter& w) const;
  void load(StateReader& r);

private:
  bool compaction_ = false;
  bool lateral_ = false;
  bool fold_ = false;
  std::vector<Grid> reached_; // How far each layer is compacted
                              // (compactColumns)
  Grid lowest_; // Lowest surface of the step so far
  std::vector<Grid> surfaces_; // Surfaces written; with lateral motion
                               // moved with the columns
  std::vector<Grid> shifts_; // Their lowering by compaction since then
  std::vector<ByteGrid> cut_; // Where erosion cut them (they stay put)
  std::vector<Grid> written_; // Surfaces as written (lateral motion)
  std::vector<Grid> offx_, offy_; // Lateral motion of each layer since it
                                  // was written (m; layer k under surface k)
};

/// Move grid g with the columns: node i takes the value of node src[i].
/// For an elevation in the frame without the tectonics (frame = true) the
/// change of the tectonics told between the two nodes is added.
void moveWithColumns(Grid& g, const std::vector<int>& src, const Grid& told,
  bool frame);

} // namespace stdsa
