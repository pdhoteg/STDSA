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

#include "model/budget_file.h"

#include <cstdio>
#include <filesystem>

#include "core/number_text.h"

namespace stdsa {

std::vector<double> classSums(const std::vector<double>& types, int sources) {
  std::vector<double> classes(types.size() / sources, 0.0);
  for (std::size_t t = 0; t < types.size(); ++t)
    classes[t / sources] += types[t];
  return classes;
}

bool BudgetFile::create(const std::string& path, int classes, int sources,
                        std::string& error) {
  classes_ = classes;
  sources_ = sources;
  size_ = 0;
  hash_ = hashBytes(nullptr, 0);
  const std::filesystem::path folder =
      std::filesystem::path(path).parent_path();
  std::error_code code;
  if (!folder.empty()) std::filesystem::create_directories(folder, code);
  file_.open(path, std::ios::binary | std::ios::trunc);
  std::string head = "step,time_ka,process";
  for (int k = 1; k <= classes; ++k) head += ",SED" + std::to_string(k);
  if (file_ && put(head + ",all\n")) return true;
  error = path + ": cannot write the file of [budget]";
  return false;
}

bool BudgetFile::matches(const std::string& path, std::string& error) const {
  std::uint64_t hash = 0;
  if (hashFile(path, size_, hash) && hash == hash_) return true;
  error = path + ": the file of [budget] does not begin with the rows that "
          "were there at the checkpoint";
  return false;
}

bool BudgetFile::goOn(const std::string& path, int classes, int sources,
                      std::string& error) {
  classes_ = classes;
  sources_ = sources;
  if (!matches(path, error)) return false;
  std::error_code code;
  std::filesystem::resize_file(path, size_, code);
  if (!code) file_.open(path, std::ios::binary | std::ios::app);
  if (!code && file_) return true;
  error = path + ": cannot go on with the file of [budget]";
  return false;
}

bool BudgetFile::write(int step, double time,
                       const std::vector<VolumeBalance::StepRow>& rows) {
  std::string text;
  const auto number = [&](double v) {
    char cell[340];
    // Without a sign where nothing is left after rounding
    if (v > -0.0005 && v < 0.0005) v = 0;
    std::snprintf(cell, sizeof cell, ",%.3f", v);
    text += cell;
  };
  for (const VolumeBalance::StepRow& row : rows) {
    text += std::to_string(step + 1) + "," + numberText(time) + ",\"" +
            row.process + "\"";
    double all = 0;
    for (const double v : classSums(row.change, sources_)) {
      number(v);
      all += v;
    }
    number(all);
    text += "\n";
  }
  return put(text);
}

bool BudgetFile::put(const std::string& text) {
  file_ << text;
  file_.flush();
  size_ += text.size();
  hash_ = hashBytes(text.data(), text.size(), hash_);
  return static_cast<bool>(file_);
}

void BudgetFile::save(StateWriter& w) const {
  w.tag("budget file");
  w.put(size_);
  w.put(hash_);
}

void BudgetFile::load(StateReader& r) {
  r.tag("budget file");
  r.get(size_);
  r.get(hash_);
}

} // namespace stdsa
