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
    Binary grid files (.gridb)

    A .gridb file holds the same keywords and values as a text .grid result
    file, with the values as 32-bit floats, so nothing is rounded and the
    file is smaller. Layout (all numbers little-endian):
      header: 8 bytes "SEDGRIDB", uint32 version (1)
      records, each: uint8 kind, uint16 keyword length, keyword bytes, then
        kind 0 blank line (separates time steps): nothing
        kind 1 number: float32
        kind 2 vector: uint32 n, n float32
        kind 3 grid: uint32 nx, ny, then ny rows of nx float32
                  (south row first, west to east, as the text rows)
        kind 4 grids: uint8 ascolumn, uint32 nx, ny, nz, then nz grids
        kind 5 raw keyword data: uint32 nw, then nw times (nx, ny, nz and
                  nz grids)
        kind 6 curve: uint32 n, n pairs (x, y) float32
        kind 7 string: uint32 length, bytes
        kind 8 strings: uint8 ascolumn, uint32 count, then count times
                  (uint32 length, bytes)
        kind 9 rows of numbers: uint32 nlines, then nlines times (uint32 n,
                  n float32); written "KEYWORD =" (if any keyword) and
                  the lines
        kind 10 text line: uint32 length, bytes (the line as it is)
    Kinds 9 and 10 hold text keyword files turned into .gridb
    (gridbFromText), e.g. when a tool copies a text result into a .gridb.
    Writing: the write(filename, ...) functions of grid_writer.h write a
    record when the file name ends in .gridb. Reading: gridbToText() turns a
    .gridb file into the keyword text a .grid file holds, with every value
    written with 9 significant digits (enough to give back the same float),
    and GridReader reads that text.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>
#include "../core/types.h"

namespace stdsa {

/// Whether a file name ends in .gridb (any case)
bool isGridbPath(const std::string& path);

/// Start an empty .gridb file (header only)
bool gridbClear(const std::string& path);

/// Append a record to a .gridb file (header written first if the file is
/// empty). An empty keyword with an empty string is a blank line.
bool gridbWrite(const std::string& path, const std::string& keyword,
  float val);
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Vec& vec);
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Grid& lay);
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Volume& vol, bool ascolumn);
bool gridbWrite(const std::string& path, const std::string& keyword,
  const GridData& mod);
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Curve& cur);
bool gridbWrite(const std::string& path, const std::string& keyword,
  const std::string& str);
bool gridbWrite(const std::string& path, const std::string& keyword,
  const std::vector<std::string>& strs, bool ascolumn);

/// Read a .gridb file and give its contents as keyword text.
/// On error return false and set err.
bool gridbToText(const std::string& path, std::string& text,
  std::string& err);

/// Write keyword text (as in a .grid file) to a new .gridb file. Lines of
/// numbers keep their values (read as the grid reader reads them); other
/// lines are kept as text. On error return false and set err.
bool gridbFromText(const std::string& text, const std::string& path,
  std::string& err);

/// Copy a grid file, converting between .grid and .gridb as the names
/// say. On error return false and set err.
bool copyGridFile(const std::string& from, const std::string& to,
  std::string& err);

} // namespace stdsa
