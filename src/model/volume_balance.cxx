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

#include "model/volume_balance.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

#include "core/number_text.h"

namespace stdsa {

namespace {

std::string volumeText(double cubic_metres) {
  char text[40];
  std::snprintf(text, sizeof text, "%.6g", cubic_metres);
  return text;
}

double sumOf(const std::vector<double>& values) {
  WideSum sum;
  for (const double v : values) sum.add(v);
  return sum.value();
}

/// Greatest magnitude; a value that is no number counts as infinite
double magnitude(double value) {
  return std::isfinite(value) ? std::fabs(value)
                              : std::numeric_limits<double>::infinity();
}

} // namespace

Volumes::Volumes(int types)
    : brought(types, 0.0), made(types, 0.0), left(types, 0.0),
      dissolved(types, 0.0), changed(types, 0.0) {}

void Volumes::add(const Volumes& other) {
  const auto sum = [](std::vector<double>& to, const std::vector<double>& v) {
    if (to.size() < v.size()) to.resize(v.size(), 0.0);
    for (std::size_t k = 0; k < v.size(); ++k) to[k] += v[k];
  };
  sum(brought, other.brought);
  sum(made, other.made);
  sum(left, other.left);
  sum(dissolved, other.dissolved);
  sum(changed, other.changed);
  complete = complete && other.complete;
  by_type = by_type && other.by_type;
  surface = surface && other.surface;
  if (missing.empty()) missing = other.missing;
}

/// Adds `count` values to as many sums: WideSum::add for each of them, in a
/// form that the compiler can do several at a time
static void addToEach(const double* values, std::size_t count, double* sum,
                      double* rest) {
  for (std::size_t i = 0; i < count; ++i) {
    const double value = values[i], before = sum[i];
    const double next = before + value;
    const double part = next - before;
    rest[i] += (before - (next - part)) + (value - part);
    sum[i] = next;
  }
}

bool ColumnSums::finite() const {
  double all = 0;
  for (const WideSum& sum : types) all += sum.sum;
  for (const double lost : rock_lost) all += lost;
  return std::isfinite(all);
}

ColumnSums columnSums(const Strata& strata) {
  const std::size_t types = strata.types();
  const std::size_t values =
      static_cast<std::size_t>(strata.nx()) * strata.ny() * types;
  // Every type is summed in this many lanes, which are added at the end
  constexpr std::size_t lanes = 16;
  const std::size_t width = lanes * types;
  std::vector<double> sum(width, 0.0), rest(width, 0.0), some(width);
  // The arrays come as rock fractions, rock lost, active layer, and then the
  // volumes and the shares of each layer in turn
  ColumnSums made;
  int place = 0;
  strata.visit([&](const void* data, std::size_t) {
    const int at = place++;
    const double* const v = static_cast<const double*>(data);
    if (at == 1) made.rock_lost.assign(v, v + values / types);
    if (at < 2 || (at > 2 && at % 2 == 0)) return;
    // A few values of a lane are added plainly, and their sum with care.
    // What has not changed gives the same sum bit for bit
    const std::size_t block = width * 8;
    std::size_t i = 0;
    for (; i + block <= values; i += block) {
      std::copy_n(v + i, width, some.data());
      for (std::size_t j = width; j < block; j += width)
        for (std::size_t l = 0; l < width; ++l) some[l] += v[i + j + l];
      addToEach(some.data(), width, sum.data(), rest.data());
    }
    for (; i < values; i += width)
      addToEach(v + i, std::min(width, values - i), sum.data(), rest.data());
  });
  made.types.resize(types);
  for (std::size_t i = 0; i < width; ++i) {
    made.types[i % types].add(sum[i]);
    made.types[i % types].add(rest[i]);
  }
  return made;
}

void VolumeBalance::start(double cell_area, bool stop,
                          const ModelState& state) {
  *this = VolumeBalance();
  area_ = cell_area;
  stop_ = stop;
  types_ = state.strata.types();
  takeState(state);
  start_volumes_ = volumes();
}

void VolumeBalance::takeState(const ModelState& state) {
  top_ = state.top;
  sums_ = columnSums(state.strata);
}

void VolumeBalance::read(const ModelState& state) { takeState(state); }

VolumeBalance::Totals& VolumeBalance::totalsOf(const std::string& process) {
  for (Totals& t : totals_)
    if (t.process == process) return t;
  totals_.emplace_back();
  Totals& t = totals_.back();
  t.process = process;
  t.volumes = Volumes(types_);
  t.columns.resize(types_);
  return t;
}

VolumeBalance::StepRow& VolumeBalance::row(const std::string& process) {
  for (StepRow& r : rows_)
    if (r.process == process) return r;
  rows_.push_back({process, std::vector<double>(types_, 0.0)});
  return rows_.back();
}

void VolumeBalance::book(const std::string& process, const Pass& pass,
                         const ModelState& state, ColumnSums sums,
                         const Volumes& volumes, std::string& warning) {
  const long nodes = static_cast<long>(state.top.n_elem);

  // Surface
  WideSum risen;
  double moved = 0, heights = 0;
  for (long n = 0; n < nodes; ++n) {
    const double dz = state.top[n] - top_[n];
    risen.add(dz);
    moved += std::fabs(dz);
    heights += std::max(std::fabs(state.top[n]), std::fabs(top_[n]));
  }

  // Columns, and what they took from the rock. Columns that move sideways
  // take along what they know of their rock, so nothing is taken then
  std::vector<WideSum> from_rock(types_);
  for (long n = 0; volumes.surface && n < nodes; ++n) {
    const double lost = sums.rock_lost[n] - sums_.rock_lost[n];
    if (lost == 0) continue;
    const double* rock = state.strata.rock(n);
    for (int k = 0; k < types_; ++k) from_rock[k].add(lost * rock[k]);
  }

  finding_ = Finding();
  finding_.checked = volumes.complete;
  double reported = 0;
  for (const auto* list : {&volumes.brought, &volumes.made, &volumes.left,
                           &volumes.dissolved, &volumes.changed})
    for (const double v : *list) reported += std::fabs(v);
  finding_.moved = std::max({moved * area_, reported,
                             least_motion * nodes * area_});

  std::vector<double> gain(types_);        // of the columns, m3
  std::vector<double> off(types_);         // less what is known, m3
  WideSum known, all_off;
  for (int k = 0; k < types_; ++k) {
    const double change = difference(sums.types[k], sums_.types[k]);
    gain[k] = change * area_;
    off[k] = (change - from_rock[k].value()) * area_ - volumes.net(k);
    known.add(volumes.net(k));
    all_off.add(off[k]);
  }
  if (volumes.surface) finding_.surface = risen.value() * area_ - known.value();
  if (volumes.by_type) {
    for (const double v : off)
      finding_.columns = std::max(finding_.columns, magnitude(v));
  }
  else {
    finding_.columns = magnitude(all_off.value());
  }
  finding_.relative =
      std::max(magnitude(finding_.surface), finding_.columns) /
      finding_.moved;

  // Every height and thickness is rounded once when it is stored
  double deposits = 0;
  for (const WideSum& sum : sums.types) deposits += sum.sum;
  constexpr double bit = std::numeric_limits<double>::epsilon();
  heights *= bit * area_;
  deposits *= bit * area_;
  finding_.rounding = std::max(heights, deposits);
  const double allowed = process_limit * finding_.moved;
  const bool good = magnitude(finding_.surface) <= allowed + heights &&
                    finding_.columns <= allowed + deposits;

  // Books
  Totals& t = totalsOf(process);
  ++t.passes;
  const bool by_type = t.volumes.by_type && volumes.by_type;
  t.volumes.add(volumes);
  t.volumes.by_type = by_type;
  t.moved += finding_.moved;
  if (volumes.complete) {
    ++t.checked;
    t.worst = std::max(t.worst, finding_.relative);
    t.surface.add(finding_.surface);
    t.column_sum.add(all_off.value());
    if (volumes.by_type)
      for (int k = 0; k < types_; ++k) t.columns[k].add(off[k]);
    if (!good) {
      ++above_;
      ++t.warnings;
      const double most =
          std::max(magnitude(finding_.surface), finding_.columns);
      const std::string text =
          "volume balance: " + process + ", step " +
          std::to_string(pass.step + 1) + " (" + numberText(pass.begin) +
          " to " + numberText(pass.end) + " ka): " + volumeText(most) +
          " m3 do not add up, " + volumeText(finding_.relative) +
          " of the volume moved";
      if (stop_message_.empty()) stop_message_ = text;
      warning += "WARNING: " + text + "\n";
    }
  }
  else if (t.missing.empty()) {
    t.missing = volumes.missing;
  }

  StepRow& r = row(process);
  for (int k = 0; k < types_; ++k) r.change[k] += gain[k];
  auto run = std::find_if(run_rows_.begin(), run_rows_.end(),
                          [&](const StepRow& x) {
                            return x.process == process;
                          });
  if (run == run_rows_.end()) {
    run_rows_.push_back({process, std::vector<double>(types_, 0.0)});
    run = run_rows_.end() - 1;
  }
  for (int k = 0; k < types_; ++k) run->change[k] += gain[k];

  top_ = state.top;
  sums_ = std::move(sums);
}

std::vector<double> VolumeBalance::volumes() const {
  std::vector<double> v(types_);
  for (int k = 0; k < types_; ++k) v[k] = sums_.types[k].value() * area_;
  return v;
}

std::vector<double> VolumeBalance::volumesAtStart() const {
  return start_volumes_;
}

VolumeBalance::RunFinding VolumeBalance::runFinding() const {
  RunFinding found;
  WideSum surface, all;
  std::vector<WideSum> columns(types_);
  bool by_type = true;
  for (const Totals& t : totals_) {
    if (t.checked < t.passes) ++found.not_checked;
    if (t.checked == 0) continue;
    found.moved += t.moved;
    surface.add(t.surface.value());
    all.add(t.column_sum.value());
    by_type = by_type && t.volumes.by_type;
    for (int k = 0; k < types_; ++k) columns[k].add(t.columns[k].value());
  }
  found.surface = surface.value();
  found.columns = magnitude(all.value());
  // Types whose process gave only sums have no place in the sums by type;
  // the entries of the others still count
  for (int k = 0; k < types_; ++k)
    found.columns = std::max(found.columns, magnitude(columns[k].value()));
  if (found.moved > 0)
    found.relative =
        std::max(magnitude(found.surface), found.columns) / found.moved;
  return found;
}

std::string VolumeBalance::report() const {
  const auto line = [](const std::string& name,
                       const std::vector<std::string>& cells) {
    std::string text = "  " + name;
    if (text.size() > 27) text += "\n";       // a long name has its own line
    text += std::string(28 - (text.size() > 27 ? 0 : text.size()), ' ');
    for (const std::string& cell : cells) {
      const std::size_t pad = cell.size() < 13 ? 13 - cell.size() : 1;
      text += std::string(pad, ' ') + cell;
    }
    return text + "\n";
  };
  std::string text = "Volume balance (m3, pores included; difference: the "
                     "greatest of the surface and of the columns):\n";
  text += line("process", {"brought", "made", "left", "dissolved", "changed",
                           "difference", "of moved"});
  std::vector<double> sums(5, 0.0);
  const auto cells = [](const std::vector<double>& v) {
    std::vector<std::string> out;
    for (const double x : v) out.push_back(volumeText(x));
    return out;
  };
  for (const Totals& t : totals_) {
    const std::vector<double> v = {
        sumOf(t.volumes.brought), sumOf(t.volumes.made), sumOf(t.volumes.left),
        sumOf(t.volumes.dissolved), sumOf(t.volumes.changed)};
    for (std::size_t i = 0; i < v.size(); ++i) sums[i] += v[i];
    std::vector<std::string> row = cells(v);
    if (t.checked == 0) {
      text += line(t.process, row);
      text += "    not checked: " + t.missing + "\n";
      continue;
    }
    double most = std::max(magnitude(t.surface.value()),
                           magnitude(t.column_sum.value()));
    for (const WideSum& c : t.columns)
      most = std::max(most, magnitude(c.value()));
    row.push_back(volumeText(most));
    row.push_back(volumeText(t.moved > 0 ? most / t.moved : 0.0));
    text += line(t.process, row);
    if (t.checked < t.passes)
      text += "    not checked in " + std::to_string(t.passes - t.checked) +
              " of " + std::to_string(t.passes) + " passes: " + t.missing +
              "\n";
    else if (!t.volumes.by_type)
      text += "    checked as the sum of all sediment types: " +
              t.volumes.missing + "\n";
    if (t.warnings > 0)
      text += "    above the limit in " + std::to_string(t.warnings) +
              " of " + std::to_string(t.checked) +
              " passes, at most " + volumeText(t.worst) + " of the volume "
              "moved\n";
  }
  const RunFinding run = runFinding();
  std::vector<std::string> row = cells(sums);
  row.push_back(volumeText(
      std::max(magnitude(run.surface), run.columns)));
  row.push_back(volumeText(run.relative));
  text += line("run", row);
  if (run.not_checked > 0)
    text += "    without what is not checked in " +
            std::to_string(run.not_checked) + " process(es)\n";
  if (!(run.relative <= run_limit))
    text += "WARNING: the volumes of the run do not add up: " +
            volumeText(run.relative) + " of the volume moved (at most " +
            volumeText(run_limit) + ")\n";
  return text;
}

namespace {

void put(StateWriter& w, const std::vector<WideSum>& sums) {
  w.put(static_cast<std::uint64_t>(sums.size()));
  for (const WideSum& s : sums) {
    w.put(s.sum);
    w.put(s.rest);
  }
}
void get(StateReader& r, std::vector<WideSum>& sums) {
  std::uint64_t n = 0;
  r.get(n);
  if (!r.ok()) return;
  sums.assign(static_cast<std::size_t>(n), WideSum());
  for (WideSum& s : sums) {
    r.get(s.sum);
    r.get(s.rest);
  }
}
void put(StateWriter& w, const Volumes& v) {
  for (const auto* list :
       {&v.brought, &v.made, &v.left, &v.dissolved, &v.changed})
    w.put(*list);
  w.put(v.complete);
  w.put(v.by_type);
  w.put(v.surface);
  w.put(v.missing);
}
void get(StateReader& r, Volumes& v) {
  for (auto* list : {&v.brought, &v.made, &v.left, &v.dissolved, &v.changed})
    r.get(*list);
  r.get(v.complete);
  r.get(v.by_type);
  r.get(v.surface);
  r.get(v.missing);
}

} // namespace

void VolumeBalance::save(StateWriter& w) const {
  w.tag("volume balance");
  w.put(start_volumes_);
  w.put(static_cast<std::uint64_t>(totals_.size()));
  for (const Totals& t : totals_) {
    w.put(t.process);
    put(w, t.volumes);
    w.put(t.moved);
    put(w, {t.surface, t.column_sum});
    put(w, t.columns);
    w.put(t.worst);
    w.put(t.passes);
    w.put(t.checked);
    w.put(t.warnings);
    w.put(t.missing);
  }
  w.put(static_cast<std::uint64_t>(run_rows_.size()));
  for (const StepRow& row : run_rows_) {
    w.put(row.process);
    w.put(row.change);
  }
  w.put(above_);
  w.put(stop_message_);
}

void VolumeBalance::load(StateReader& r) {
  r.tag("volume balance");
  r.get(start_volumes_);
  std::uint64_t n = 0;
  r.get(n);
  totals_.clear();
  for (std::uint64_t i = 0; i < n && r.ok(); ++i) {
    Totals t;
    r.get(t.process);
    get(r, t.volumes);
    r.get(t.moved);
    std::vector<WideSum> two;
    get(r, two);
    if (two.size() == 2) {
      t.surface = two[0];
      t.column_sum = two[1];
    }
    get(r, t.columns);
    r.get(t.worst);
    r.get(t.passes);
    r.get(t.checked);
    r.get(t.warnings);
    r.get(t.missing);
    totals_.push_back(t);
  }
  n = 0;
  r.get(n);
  run_rows_.clear();
  for (std::uint64_t i = 0; i < n && r.ok(); ++i) {
    StepRow row;
    r.get(row.process);
    r.get(row.change);
    run_rows_.push_back(row);
  }
  r.get(above_);
  r.get(stop_message_);
}

} // namespace stdsa
