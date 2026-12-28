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
    Small grid files for the tests, and a copy of a whole result
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "check.h"
#include "io/grid_file.h"

namespace test {

/// Write the header of a small result
inline void putHeader(stdsa::GridFileWriter& writer) {
  writer.putText("TITLE", "A \"small\" result \\ test!");
  writer.putList("SED_DIAMETERS", {2, 0.25});
  writer.putNumber("CELLSIDE", 100);
}

/// Write time step `step` of a small result with grids of 3 x 2 nodes. Some
/// names occur only with `with_maps`, and a stack in the last step
inline void putStep(stdsa::GridFileWriter& writer, int step,
                    bool with_maps = false, bool last = false) {
  arma::Mat<float> grid(3, 2);
  for (arma::uword i = 0; i < grid.n_elem; ++i) {
    grid(i) = static_cast<float>(step * 10) - 12.3F * static_cast<float>(i);
  }
  const std::string time = std::to_string(20 * step);     // steps of 20 ka
  writer.startStep();
  writer.putNumber("TIME", 20 * step);
  writer.putNumber("SEALEVEL", -50.5 + step);
  writer.putGrid(step == 0 ? "BATHYMETRY" : "SURFACE_P" + time, grid);
  for (const char* name : {"SED1", "SED2"}) {
    grid.fill(0.5F);
    writer.putGrid(name, grid);
  }
  if (with_maps && step > 0) writer.putGrid("WAVE_ERG_MAP", grid);
  if (with_maps) writer.putGrid("TECTONICS", grid);
  if (with_maps && last) {
    writer.putStack("HORIZON_SHIFT",
                    arma::Cube<float>(3, 2, step + 1, arma::fill::value(1.5)));
  }
}

/// Read a whole result and write it again, one record after the other
inline bool copyResult(const std::string& from, const std::string& to,
                       std::string& error,
                       stdsa::ValueSize size = stdsa::ValueSize::bits32) {
  using Next = stdsa::GridFileReader::Next;
  stdsa::GridFileReader reader;
  stdsa::GridFileWriter writer;
  if (!reader.open(from, error) || !writer.create(to, error, size)) return false;
  stdsa::GridRecord record;
  arma::Cube<double> stack;
  std::vector<double> list;
  std::string text;
  Next next = Next::end;
  while ((next = reader.next(record, error)) == Next::record) {
    const std::string name = record.name();
    double v = 0;
    if (name == "TIME") writer.startStep();
    if (record.isText()) {
      if (!record.text(text, error)) return false;
      writer.putText(name, text);
    } else if (name == "SED_DIAMETERS") {
      if (!record.list(list, error)) return false;
      writer.putList(name, list);
    } else if (record.number(v, error)) {
      writer.putNumber(name, v);
    } else {
      if (!record.stack(stack, error)) return false;
      if (stack.n_slices == 1) {
        writer.putGrid(name, stack.slice(0));
      } else {
        writer.putStack(name, stack);
      }
    }
  }
  writer.flush();
  error += writer.error();
  return next == Next::end && writer.ok();
}

} // namespace test
