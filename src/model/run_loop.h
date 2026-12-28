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
    Time loop: takes the processes and the crust through one layer step

    The loop knows the processes only as links, sorted by their place. In a
    forward pass they run in that order and in a backward pass in the
    opposite one. After each process the loop refuses values that are not
    finite, books the volumes, and tells the horizons that the surface
    changed. Nothing is written to the screen or to a file here.
\*---------------------------------------------------------------------------*/

#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "model/horizons.h"
#include "model/links/link.h"
#include "model/model_state.h"
#include "model/step_plan.h"
#include "model/volume_balance.h"
#include "processes/bedrock.h"

namespace stdsa {

/// Node i now holds the column of node source[i]. `told` is the motion of
/// the crust that the surface had before
using ColumnsMoved =
    std::function<void(const std::vector<int>& source, const Grid& told)>;

/// The motion of the crust, as the loop sees it
class Crust {
public:
  virtual ~Crust() = default;
  virtual const std::string& name() const = 0;
  virtual void beginStep() {}

  /// Moves the crust over the span: `state.tectonics` and with it the
  /// surface, and the columns where they go sideways. Whenever columns
  /// moved, `moved` is called for the maps that this class does not know.
  /// Sets `state.other_motion` to the mean rate of all that is not
  /// [[tectonics]]. Remarks go to `log`
  virtual bool move(const Pass& span, ModelState& state,
                    const ColumnsMoved& moved, Volumes& volumes,
                    std::string& log, std::string& error) = 0;
};

/// The parts of a run that the loop needs. All but the balance may be null
struct LoopParts {
  Crust* crust = nullptr;
  Horizons* horizons = nullptr;
  const BedrockUnits* bedrock = nullptr;
  const CompactionInput* compaction = nullptr;
  VolumeBalance* balance = nullptr;
  double cell_area = 0;      // m2
  ColumnsMoved moved;        // for what neither the loop nor the crust knows
};

class RunLoop {
public:
  RunLoop(const StepPlan& plan, std::vector<std::unique_ptr<Link>> links,
          const LoopParts& parts);

  /// Takes the state through a layer step, up to the compacted layer. On an
  /// error the text names the process and the step
  bool step(int step, ModelState& state, std::string& log,
            std::string& error);

  const std::vector<std::unique_ptr<Link>>& links() const { return links_; }

  /// Thickness that the processes added (+) or took (-) in the step, m
  const Grid& netChange() const { return net_; }

  void save(StateWriter& writer) const;
  void load(StateReader& reader);

private:
  bool pass(const Pass& pass, ModelState& state, std::string& log,
            std::string& error);
  bool runLink(Link& link, const Pass& pass, ModelState& state,
               std::string& log, std::string& error);
  bool moveCrust(const Pass& span, ModelState& state, std::string& log,
                 std::string& error);
  bool compact(const Pass& span, ModelState& state, std::string& log,
               std::string& error);
  bool finite(const std::string& process, const Pass& pass,
              const ModelState& state, const ColumnSums& sums,
              std::string& error) const;
  void columnsMoved(ModelState& state, const std::vector<int>& source,
                    const Grid& told);

  const StepPlan plan_;
  std::vector<std::unique_ptr<Link>> links_;
  std::vector<ProcessMap> maps_;        // of all links
  LoopParts parts_;
  Grid net_;
};

} // namespace stdsa
