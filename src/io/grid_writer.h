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
    Writing grid (keyword = value) files
\*---------------------------------------------------------------------------*/

#pragma once

#include <ostream>
#include <string>
#include <vector>
#include "../core/column_grid.h"
#include "../core/types.h"

namespace stdsa {

/// Write to stream ///
/// Write (append) a parameter keyword and value to a stream
bool write(std::ostream& ostrm, const std::string& keyword, const float&  val);
bool write(std::ostream& ostrm, const std::string& keyword, const Vec&    vec);
bool write(std::ostream& ostrm, const std::string& keyword, const Grid&  lay);
bool write(std::ostream& ostrm, const std::string& keyword, const IntGrid& ilay);
bool write(std::ostream& ostrm, const std::string& keyword, const ByteGrid& blay);
bool write(std::ostream& ostrm, const std::string& keyword, const Volume& vol,
  bool ascolumn = false);
bool write(std::ostream& ostrm, const std::string& keyword, const GridData&  mod);
bool write(std::ostream& ostrm, const std::string& keyword, const Curve&  cur);
bool write(std::ostream& ostrm, const std::string& keyword, const std::string&
  str);
bool write(std::ostream& ostrm, const std::string& keyword,
  const std::vector<std::string>& strs, bool ascolumn = false);

/// Write to file ///
/// Clear an output file
bool clearFile(const std::string& filename);
/// Write (append) a parameter keyword and value to a file
bool write(const std::string& filename, const std::string& keyword,
  const float& val);
bool write(const std::string& filename, const std::string& keyword,
  const Vec& vec);
bool write(const std::string& filename, const std::string& keyword,
  const Grid& lay);
bool write(const std::string& filename, const std::string& keyword,
  const Volume& vol, bool ascolumkn = false);
bool write(const std::string& filename, const std::string& keyword,
  const GridData& mod);
bool write(const std::string& filename, const std::string& keyword,
  const Curve&  cur);
bool write(const std::string& filename, const std::string& keyword,
  const std::string& str);
bool write(const std::string& filename, const std::string& keyword,
  const std::vector<std::string>& strs, bool ascolumn = false);

/// Sediment fractions of the top layers ///
/// Write the fraction of sediment ised in the topmost layer with thickness
/// of every node (one grid row per line) after "keyword =" to os
void writeTopFractions(std::ostream& os, const std::string& keyword,
  const ColumnGrid& columns, int ised);

/// Write the top fractions of all sediments as keyword1, keyword2, ...
/// (appended to filename, or to stdout if filename is empty)
bool write(const std::string& filename, const std::string& keyword,
  const ColumnGrid& columns);

} // namespace stdsa
