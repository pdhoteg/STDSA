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

#include "model/run_loop.h"

#include <algorithm>
#include <cmath>

#include "core/grid_checks.h"
#include "core/number_text.h"

namespace stdsa {

namespace {

std::string placeInTime(const std::string& process, const Pass& pass) {
  return process + ", step " + std::to_string(pass.step + 1) + " (" +
         numberText(pass.begin) + " to " + numberText(pass.end) + " ka)";
}

} // namespace

RunLoop::RunLoop(const StepPlan& plan,
                 std::vector<std::unique_ptr<Link>> links,
                 const LoopParts& parts)
    : plan_(plan), links_(std::move(links)), parts_(parts) {
  std::stable_sort(links_.begin(), links_.end(),
                   [](const auto& a, const auto& b) {
                     return a->place() < b->place();
                   });
  for (const auto& link : links_)
    for (const ProcessMap& map : link->maps()) maps_.push_back(map);
}

bool RunLoop::step(int step, ModelState& state, std::string& log,
                   std::string& error) {
  const auto nx = state.top.n_rows, ny = state.top.n_cols;
  state.time = plan_.limit(step);
  state.motion_done = false;
  state.strata.beginLayer();
  net_.zeros(nx, ny);
  for (const ProcessMap& map : maps_)
    if (map.kind != MapKind::last) (state.*map.grid).zeros(nx, ny);
  if (state.stability) state.stability->setStep(step);
  if (parts_.horizons) parts_.horizons->beginStep(state.top);
  if (parts_.crust) parts_.crust->beginStep();
  if (parts_.balance) parts_.balance->beginStep();

  for (const Stage& stage : plan_.stages(step)) {
    switch (stage.kind) {
    case Stage::Kind::pass:
      state.motion_done = stage.span.backward;
      if (!pass(stage.span, state, log, error)) return false;
      break;
    case Stage::Kind::crust:
      if (!moveCrust(stage.span, state, log, error)) return false;
      break;
    case Stage::Kind::closing:
      for (const auto& link : links_)
        if (link->place() >= place::closing &&
            !runLink(*link, stage.span, state, log, error))
          return false;
      if (!compact(stage.span, state, log, error)) return false;
      break;
    }
  }
  return true;
}

bool RunLoop::pass(const Pass& pass, ModelState& state, std::string& log,
                   std::string& error) {
  if (parts_.bedrock)
    parts_.bedrock->update(state.top, state.tectonics, state.fold_growth,
                           state.strata, state.bedrock_unit,
                           state.rock_erodibility);
  std::vector<Link*> order;
  for (const auto& link : links_)
    if (link->place() < place::closing) order.push_back(link.get());
  if (pass.backward) std::reverse(order.begin(), order.end());

  for (Link* link : order)
    if (!link->beginPass(pass, state, error)) {
      error = placeInTime(link->name(), pass) + ": " + error;
      return false;
    }
  for (Link* link : order)
    if (!runLink(*link, pass, state, log, error)) return false;
  return true;
}

bool RunLoop::runLink(Link& link, const Pass& pass, ModelState& state,
                      std::string& log, std::string& error) {
  const Grid before = state.top;
  Volumes volumes(state.strata.types());
  if (!link.run(pass, state, volumes, error)) {
    error = placeInTime(link.name(), pass) + ": " + error;
    return false;
  }
  ColumnSums sums = columnSums(state.strata);
  if (!finite(link.name(), pass, state, sums, error)) return false;
  net_ += state.top - before;
  if (parts_.balance)
    parts_.balance->book(link.name(), pass, state, std::move(sums), volumes,
                         log);
  if (parts_.horizons) parts_.horizons->afterProcess(state.top);
  link.remarks(log);
  return true;
}

bool RunLoop::finite(const std::string& process, const Pass& pass,
                     const ModelState& state, const ColumnSums& sums,
                     std::string& error) const {
  Node where;
  std::string what;
  if (firstNonFinite(state.top, where)) {
    what = "the height of the surface";
  }
  else if (!sums.finite()) {
    const Strata& strata = state.strata;
    what = "the volume of the sediment";
    const long nodes = static_cast<long>(state.top.n_elem);
    for (long n = 0; n < nodes; ++n) {
      if (std::isfinite(strata.deposits(n) + sums.rock_lost[n])) continue;
      where = Node(static_cast<int>(n % strata.nx()),
                   static_cast<int>(n / strata.nx()));
      break;
    }
  }
  if (what.empty()) return true;
  error = placeInTime(process, pass) + ": " + what + " at node (" +
          std::to_string(where.x) + ", " + std::to_string(where.y) +
          ") is not a finite number";
  return false;
}

bool RunLoop::moveCrust(const Pass& span, ModelState& state, std::string& log,
                        std::string& error) {
  if (!parts_.crust) return true;
  Volumes volumes(state.strata.types());
  const std::string& name = parts_.crust->name();
  const bool good = parts_.crust->move(
      span, state,
      [&](const std::vector<int>& source, const Grid& told) {
        columnsMoved(state, source, told);
      },
      volumes, log, error);
  if (!good) {
    error = placeInTime(name, span) + ": " + error;
    return false;
  }
  ColumnSums sums = columnSums(state.strata);
  if (!finite(name, span, state, sums, error)) return false;
  if (parts_.balance)
    parts_.balance->book(name, span, state, std::move(sums), volumes, log);
  return true;
}

void RunLoop::columnsMoved(ModelState& state, const std::vector<int>& source,
                           const Grid& told) {
  if (source.empty()) return;
  moveWithColumns(net_, source, told, false);
  for (const ProcessMap& map : maps_)
    if (map.of_column && !(state.*map.grid).is_empty())
      moveWithColumns(state.*map.grid, source, told, false);
  for (const auto& link : links_) link->columnsMoved(source);
  if (parts_.moved) parts_.moved(source, told);
}

bool RunLoop::compact(const Pass& span, ModelState& state, std::string& log,
                      std::string& error) {
  if (!parts_.compaction || !parts_.horizons ||
      !compactionOn(*parts_.compaction))
    return true;
  const std::string name = "compaction";
  const ColumnSums before = columnSums(state.strata);
  parts_.horizons->compact(state.top, state.strata, *parts_.compaction,
                           state.tectonics);
  ColumnSums after = columnSums(state.strata);
  if (!finite(name, span, state, after, error)) return false;
  if (!parts_.balance) return true;
  // The volume that the pores lost is not reported. It is read from the
  // columns, so the balance compares the surface with the columns
  Volumes volumes(state.strata.types());
  for (int k = 0; k < state.strata.types(); ++k)
    volumes.changed[k] =
        difference(after.types[k], before.types[k]) * parts_.cell_area;
  parts_.balance->book(name, span, state, std::move(after), volumes, log);
  return true;
}

void RunLoop::save(StateWriter& writer) const {
  for (const auto& link : links_) {
    writer.tag(link->name());
    link->save(writer);
  }
}

void RunLoop::load(StateReader& reader) {
  for (const auto& link : links_) {
    reader.tag(link->name());
    link->load(reader);
  }
}

} // namespace stdsa
