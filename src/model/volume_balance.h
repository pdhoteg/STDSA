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
    Volume balance: what each process brings and takes, against what the
    surface and the sediment columns show

    Before and after each process the volume of each sediment type in the
    columns, the rock lost and the surface are read. The process tells what
    it brought into the grid, what left it, what it made, dissolved and
    changed in place. For the surface
      sum(dz) * A = brought + made - left - dissolved + changed,
    and for each type in the columns the same plus what was taken from the
    rock. What does not add up is the difference.

    The sums carry their rounding errors along, so that these do not grow
    with the number of nodes and layers. The numbers themselves are heights
    and volumes in 64 bits. Their own rounding cannot be avoided: one part
    in 2^52 of the height, or of the deposits, of every node is allowed for
    on top of the limit.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "model/checkpoint.h"
#include "model/model_state.h"

namespace stdsa {

/// Volumes of one process in one pass, m3 with pores for each sediment type
struct Volumes {
  std::vector<double> brought, made, left, dissolved, changed;

  /// False: the process does not report all of them. `missing` then says
  /// which, and the balance is shown as not checked
  bool complete = true;

  /// False: they are known only as sums over all types. The sums then stand
  /// in the entries of type 0
  bool by_type = true;

  /// False: the surface does not follow the volumes, as where the columns
  /// move sideways and take their rock along
  bool surface = true;

  std::string missing;

  Volumes() = default;
  explicit Volumes(int types);

  /// brought + made - left - dissolved + changed of a type
  double net(int type) const {
    return brought[type] + made[type] - left[type] - dissolved[type] +
           changed[type];
  }
  void add(const Volumes& other);
};

/// A sum in two parts: the rounded sum and what the rounding took from it
struct WideSum {
  double sum = 0;
  double rest = 0;

  void add(double value) {
    const double next = sum + value;
    const double part = next - sum;
    rest += (sum - (next - part)) + (value - part);
    sum = next;
  }
  double value() const { return sum + rest; }
};

/// a - b
inline double difference(const WideSum& a, const WideSum& b) {
  return (a.sum - b.sum) + (a.rest - b.rest);
}

/// What the columns hold
struct ColumnSums {
  std::vector<WideSum> types;       // volume of each type in all layers above
                                    // the rock, as thickness summed over the
                                    // nodes, m
  std::vector<double> rock_lost;    // thickness of rock lost at each node, m

  /// Whether every volume is a finite number
  bool finite() const;
};
ColumnSums columnSums(const Strata& strata);

class VolumeBalance {
public:
  /// Limit for one process in one pass, as part of the volume moved. A
  /// process may take hundreds of increments in a pass, and each of them
  /// rounds the height and the volumes of every node. These errors can have
  /// one sign: tides reach a few 1e-10 where they need thousands of passes
  /// and move little
  static constexpr double process_limit = 1e-9;
  /// Limit for the whole run, as part of the volume moved
  static constexpr double run_limit = 1e-9;
  /// Least volume moved that a difference is compared with, as a thickness
  /// over the grid, m
  static constexpr double least_motion = 1e-6;

  /// `cell_area` in m2. `stop`: the run ends at the first difference above
  /// the limit
  void start(double cell_area, bool stop, const ModelState& state);

  /// Takes the state as the one before the next process. Needed only if the
  /// state has changed since start() or the last book()
  void read(const ModelState& state);

  /// Compares the state after a process with the one before and with what the
  /// process reports, and takes it as the state before the next one. `sums`
  /// are those of the columns of the state. A message for the log is added to
  /// `warning` if they differ by more than the limit.
  void book(const std::string& process, const Pass& pass,
            const ModelState& state, ColumnSums sums, const Volumes& volumes,
            std::string& warning);

  /// What the last book() found, as shares of the volume moved
  struct Finding {
    bool checked = false;
    double moved = 0;          // m3
    double surface = 0;        // difference of the surface, m3
    double columns = 0;        // greatest difference of a type, m3
    double rounding = 0;       // what storing the numbers may give, m3
    double relative = 0;       // the greater of both / moved
  };
  const Finding& finding() const { return finding_; }

  /// True once a difference was above the limit and the run is to stop
  bool mustStop() const { return stop_ && above_ > 0; }
  const std::string& stopMessage() const { return stop_message_; }

  /// Change of the columns by each process since beginStep(), for the file of
  /// [budget]: one entry per type, m3
  struct StepRow {
    std::string process;
    std::vector<double> change;
  };
  void beginStep() { rows_.clear(); }
  const std::vector<StepRow>& stepRows() const { return rows_; }

  /// A process that ran in the step and has nothing in the columns
  void idleRow(const std::string& process) { row(process); }

  /// The same since the start of the run
  const std::vector<StepRow>& runRows() const { return run_rows_; }

  /// Volume of each type in the columns as last read, m3
  std::vector<double> volumes() const;
  std::vector<double> volumesAtStart() const;

  /// Difference of the run: of the surface, and the greatest of a type,
  /// over all processes that were checked; m3 and as shares
  struct RunFinding {
    double moved = 0, surface = 0, columns = 0, relative = 0;
    int not_checked = 0;       // processes with passes that were not checked
  };
  RunFinding runFinding() const;

  /// Table at the end of the log
  std::string report() const;

  void save(StateWriter& writer) const;
  void load(StateReader& reader);

private:
  struct Totals {
    std::string process;
    Volumes volumes;
    double moved = 0;
    WideSum surface;                    // signed differences, m3
    std::vector<WideSum> columns;
    WideSum column_sum;                 // of all types, where only these are
                                        // known
    double worst = 0;                   // greatest relative difference
    long passes = 0, checked = 0, warnings = 0;
    std::string missing;
  };

  Totals& totalsOf(const std::string& process);
  StepRow& row(const std::string& process);
  void takeState(const ModelState& state);

  double area_ = 0;
  bool stop_ = false;
  int types_ = 0;

  // The state before the next process
  Grid top_;
  ColumnSums sums_;
  std::vector<double> start_volumes_;

  Finding finding_;
  std::vector<Totals> totals_;
  std::vector<StepRow> rows_, run_rows_;
  long above_ = 0;
  std::string stop_message_;
};

} // namespace stdsa
