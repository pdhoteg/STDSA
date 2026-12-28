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

\*---------------------------------------------------------------------------*/

#include "model/crust_motion.h"

#include <cmath>
#include <sstream>

#include "core/number_text.h"

namespace stdsa {

CrustMotion::CrustMotion(Structure& structure, Horizons& horizons,
                         ResultFile& out, double cellside)
    : structure_(structure), horizons_(horizons), out_(out),
      cellside_(cellside) {
  const std::vector<std::string> names = structure.names();
  for (const std::string& name : names)
    name_ += (name_.empty() ? "" : ", ") + name;
  if (name_.empty()) name_ = "structure";
  other_ = names.size() > (structure.vertical().movements() > 0 ? 1u : 0u);
}

bool CrustMotion::move(const Pass& span, ModelState& state,
                       const ColumnsMoved& moved, Volumes& volumes,
                       std::string& log, std::string& error) {
  const int parts = structure_.parts(span.begin, span.end);
  if (parts > 1)
    log += name_ + ", step " + std::to_string(span.step + 1) + " (" +
           numberText(span.begin) + " to " + numberText(span.end) +
           " ka): the columns move in " + std::to_string(parts) + " parts\n";

  const long nodes = static_cast<long>(state.top.n_elem);
  const bool folds = structure_.foldLayers();
  const bool lateral = structure_.lateral();
  WideSum folded, carried;                  // m over the cells
  const Grid at_start = state.tectonics;

  for (int i = 0; i < parts; ++i) {
    Pass part = span;
    const double length = span.end - span.begin;
    if (i > 0) part.begin = span.begin + length * i / parts;
    if (i + 1 < parts) part.end = span.begin + length * (i + 1) / parts;
    part.last = span.last && i + 1 == parts;
    const Grid before = state.tectonics;
    const Grid fold_before = state.fold_growth;

    const auto noteFold = [&] {
      if (!folds || state.fold_growth.is_empty()) return;
      for (long n = 0; n < nodes; ++n) {
        folded.add(state.fold_growth[n]);
        if (!fold_before.is_empty()) folded.add(-fold_before[n]);
      }
    };
    bool noted = false;
    const auto onMove = [&](const std::vector<int>& source,
                            const Grid& told) {
      noteFold();
      noted = true;
      if (source.empty()) return;
      for (long n = 0; n < nodes; ++n) {
        if (source[n] == n) continue;
        carried.add(state.strata.deposits(source[n]));
        carried.add(-state.strata.deposits(n));
      }
      state.strata.moveColumns(source);
      moveWithColumns(state.top, source, told, true);
      if (!state.fold_growth.is_empty())
        moveWithColumns(state.fold_growth, source, told, false);
      horizons_.move(source, told, cellside_,
                     static_cast<int>(state.top.n_rows));
      if (moved) moved(source, told);
    };

    std::ostringstream messages;
    const bool good =
        structure_.run(part, state, out_, messages, onMove, horizons_);
    if (!good) {
      error = messages.str();
      while (!error.empty() && error.back() == '\n') error.pop_back();
      if (error.empty()) error = "the motion could not be computed";
      return false;
    }
    log += messages.str();
    if (!noted) noteFold();
    state.top += state.tectonics;
    horizons_.raise(state.tectonics - before);
  }

  if (other_) {
    const double length = span.end - span.begin;
    state.other_motion = (state.tectonics - at_start) / length;
    if (structure_.vertical().movements() > 0)
      state.other_motion -=
          structure_.vertical().moved(span.begin, span.end) / length;
  }

  // The crust lifts and lowers the surface without moving sediment. Volumes
  // change only by folding, and where columns go sideways
  volumes.by_type = false;
  volumes.surface = false;
  volumes.missing = "folding and lateral motion are known as thickness only; "
                    "the surface moves with the rock";
  if (folds) volumes.changed[0] += folded.value() * cellside_ * cellside_;
  if (lateral) {
    const double sum = carried.value() * cellside_ * cellside_;
    (sum > 0 ? volumes.brought[0] : volumes.left[0]) += std::fabs(sum);
  }
  return true;
}

} // namespace stdsa
