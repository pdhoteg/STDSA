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
    Run files (.toml) and map files (.grid, .gridb)

    A run file is read straight into the settings of the run (ModelInput).
    Every table and key is checked: unknown keys, wrong kinds of values,
    missing keys, and maps whose size or geometry differs from the model
    grid. Relative paths are taken from the current folder, or from the
    folder of the run file when STDSA_RUN_RELATIVE is set.

    A .grid file holds one map: an optional header (NX, NY, CELLSIDE,
    XORIGIN, YORIGIN, ROTATION), then "NAME =" and NY rows of NX values,
    south row first, values west to east. Header values must agree with
    the map and with the [grid] table of the run. A .gridb file holds the
    same in binary form (see gridb.h).
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstdint>
#include <map>
#include <string>

#include <vector>
#include "../core/types.h"
#include "toml.h"

namespace stdsa {

struct ModelInput;

/// Contents of a map file
struct MapFile {
  std::string path;
  std::string name; // Keyword before the values (informative)
  Grid values; // (ix, iy): west to east, south to north
  std::map<std::string, std::string> header; // NX, NY, CELLSIDE, ... (text)
};

/// Read a map file (.grid or .gridb). On error return false and set err.
bool readMapFile(const std::string& path, MapFile& map, std::string& err);

/// Read a run file into the settings of a run. On error return false and
/// set err. Each of settings ("key=value", see applySetting) changes the
/// run file as read, before it is checked.
bool readRunFile(const std::string& path, ModelInput& in, std::string& err,
  const std::vector<std::string>& settings = {});
/// Change one value of a TOML table: setting is "path=value", the path a
/// key with its tables and array elements, e.g. "output",
/// "tide.range", "dispersion[1].factor", "time.sealevel_curve[2][2]"
/// (elements counted from 1), the value TOML ("0.5", "'out/r.gridb'",
/// "[1, 2]"). The key may be new in an existing table; the tables and
/// elements on the way must exist.
bool applySetting(toml::Value& root, const std::string& setting,
  std::string& err);

/// Hash of the run file at path as changed by settings, without [time]
/// step_count, [checkpoint] and output (what a restart may change; the
/// result file is checked by its bytes)
bool runFingerprint(const std::string& path,
  const std::vector<std::string>& settings, uint64_t& hash,
  std::string& err);

/// Folder relative paths of a run file are taken from: the folder of the
/// file when STDSA_RUN_RELATIVE is set, else "" (the current folder)
std::string runFolder(const std::string& runfile);

/// Path p as used by a run with run folder dir ("" = current folder)
std::string runPath(const std::string& p, const std::string& dir);

/// Whether a path has the extension ext (".toml", ".grid"), any case
bool hasExtension(const std::string& path, const std::string& ext);
/// Whether a path is a map file: .grid (text) or .gridb (binary)
bool isGridPath(const std::string& path);

} // namespace stdsa
