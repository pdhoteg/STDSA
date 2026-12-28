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
    The result file of a run
\*---------------------------------------------------------------------------*/

#include "model/result_file.h"
#include "core/loads.h"

namespace stdsa {

namespace {

#ifdef _WIN32
const char* const kStandardOutput = "CON";
#else
const char* const kStandardOutput = "/dev/stdout";
#endif

/// Below this thickness (m) the layer of the step says nothing about the
/// bed: less than the size of a clay grain
const double kThinLayer = 1e-6;

} // namespace

void newestFractions(const Strata& strata, long node, double* out) {
  const int types = strata.types(), layer = strata.layers();
  if (layer > 0) {
    strata.volumes(node, layer, out);
    const double all = loadSum(out, types);
    if (all >= kThinLayer) {
      for (int k = 0; k < types; k++)
        out[k] /= all;
      return;
    }
  }
  strata.surface(node, out);
}

bool ResultFile::create(const std::string& path, ValueSize size) {
  path_ = path;
  std::string error; // Kept by the writer too
  return writer_.create(path.empty() ? kStandardOutput : path, error,
    size);
}

bool ResultFile::append(const std::string& path, ValueSize size) {
  path_ = path;
  std::string error;
  return writer_.append(path, error, size);
}

void ResultFile::close() {
  writer_ = GridFileWriter();
}

bool ResultFile::put(const std::string& name, double value) {
  return writer_.putNumber(name, value);
}

bool ResultFile::put(const std::string& name, const std::string& text) {
  return writer_.putText(name, text);
}

bool ResultFile::put(const std::string& name, const Vec& list) {
  return writer_.putList(name, std::vector<double>(list.begin(), list.end()));
}

bool ResultFile::put(const std::string& name, const Grid& grid) {
  return writer_.putGrid(name, grid);
}

bool ResultFile::put(const std::string& name, const Volume& stack) {
  return writer_.putStack(name, stack);
}

bool ResultFile::put(const std::string& name, const Strata& strata) {
  const int nx = strata.nx(), ny = strata.ny(), sources = strata.sources();
  std::vector<Grid> fraction(strata.classes(),
    Grid(nx, ny, arma::fill::zeros));
  std::vector<double> part(strata.types());
  for (long node = 0; node < (long)nx * ny; node++) {
    newestFractions(strata, node, part.data());
    for (int k = 0; k < strata.types(); k++) // The sources of a class added
      fraction[k / sources][node] += part[k];
  }
  for (int k = 0; k < strata.classes(); k++)
    if (!put(name + std::to_string(k + 1), fraction[k]))
      return false;
  return true;
}

} // namespace stdsa
