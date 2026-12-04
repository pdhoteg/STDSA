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
    TOML run files, .grid files

    STDSA runs are given in TOML files. Each file is checked (unknown
    keys, wrong types, grid sizes) and turned into the keyword text the grid
    reader reads (KEYWORD = value lines), so the values reach the program exactly as they did from the old keyword input files.

    A .grid file holds one grid: an optional header (NX, NY, CELLSIDE,
    XORIGIN, YORIGIN, ROTATION), then "NAME =" and NY rows of NX values,
    south row first, values west to east. Header values must agree with
    the grid data and with the [grid] table of the run. A map may also be
    a binary .gridb file holding one grid (see gridb.h).
\*---------------------------------------------------------------------------*/

#pragma once

#include <map>
#include <string>
#include <vector>

namespace stdsa {

/// Contents of a .grid file
struct GridFile {
  std::string path;
  std::string name; // Keyword before the values (informative)
  std::vector<std::string> rows; // Value rows as written, south first
  int nx = 0;
  int ny = 0;
  std::map<std::string, std::string> header; // NX, NY, CELLSIDE, ...
};

/// Read a .grid file. On error return false and set err.
bool readGridFile(const std::string& path, GridFile& grid, std::string& err);

/// Turn a STDSA run file (.toml) into keyword text.
/// parentstr: folder relative paths start from ("" = current folder).
bool tomlRunToKeywords(const std::string& path, const std::string& parentstr,
  std::string& text, std::string& err);

/// Whether a path has the extension ext (".toml", ".grid"), any case
bool hasExtension(const std::string& path, const std::string& ext);
/// Whether a path is a grid file: .grid (text) or .gridb (binary)
bool isGridPath(const std::string& path);

} // namespace stdsa
