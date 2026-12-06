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
    Writing grid (keyword = value) files, text (.grid)
    or binary (.gridb, see gridb.h)
\*---------------------------------------------------------------------------*/

#include "grid_writer.h"
#include "grid_data.h"
#include "gridb.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

using namespace std;

namespace stdsa {

/// Output stream write ///
/// Write (append) a parameter keyword and value to a stream
bool write(std::ostream &ostrm, const std::string& keyword, const float& val) {
  if (!keyword.empty()) {
    // Large values (e.g. UTM XORIGIN, YORIGIN) in full: 9 digits keep a
    // float exactly; smaller values with 6 significant digits
    if (std::fabs(val) >= 1.0e6F && std::isfinite(val)) {
      std::streamsize prec = ostrm.precision(9);
      ostrm << keyword << " = " << val << std::endl;
      ostrm.precision(prec);
    }
    else
      ostrm << keyword << " = " << val << std::endl;
  }
  return true;
}
bool write(std::ostream &ostrm, const std::string& keyword, const Vec& vec) {
  if (!keyword.empty()) {
    ostrm << keyword << " = ";
    for (int ix = 0; ix < vec.n_rows; ix++) {
      ostrm << " " << vec[ix];
    }
    ostrm << std::endl;
  }
  return true;
}
bool write(std::ostream &ostrm, const std::string& keyword, const Grid& lay) {
  if (!keyword.empty()) {
    ostrm << keyword << " =" << std::endl << lay.t(); // << std::endl;
  }
  return true;
}
bool write(std::ostream& ostrm, const std::string& keyword, const IntGrid& ilay) {
  if (!keyword.empty()) {
    ostrm << keyword << " =" << std::endl << ilay.t(); // << std::endl;
  }
  return true;
}
bool write(std::ostream &ostrm, const std::string& keyword, const ByteGrid& blay) {
  if (!keyword.empty()) {
    ostrm << keyword << " =" << std::endl << blay.t(); // << std::endl;
  }
  return true;
}
bool write(std::ostream &ostrm, const std::string& keyword, const Volume& vol,
  bool ascolumn) {
  if (!keyword.empty()) {
    ostrm << keyword << " =" << std::endl;
  }
  if (!ascolumn) {
    int nz = (int)vol.n_slices;
    for (int iz = 0; iz != nz; ++iz) {
      ostrm << vol.slice(iz).t() << std::endl;
    }
  }
  else {
    for (int iz = 0; iz < vol.n_slices; iz++) {
      for (int iy = 0; iy < vol.n_cols; iy++) {
        for (int ix = 0; ix < vol.n_rows; ix++) {
	  ostrm << vol(ix, iy, iz) << std::endl;
	}
      }
    }
  }
  
  return true;
}
bool write(std::ostream &ostrm, const std::string& keyword, const GridData& mod) {
  int nx, ny, nz, nw;
  if (!keyword.empty()) {
    ostrm << keyword << " = ";
  }
  int nr = rankUsed(mod, nx, ny, nz, nw);
  if (nr > 1) {
    ostrm << std::endl;
  }
  for (int iw = 0; iw != nw; ++iw) {
    for (int iz = 0; iz != nz; ++iz) {
      ostrm << mod[iw].slice(iz).t() << std::endl;
    }
    if (iw != nw - 1)
      ostrm << std::endl;
  }
  return true;
}
bool write(std::ostream& ostrm, const std::string& keyword, const Curve&  cur) {
  int nx = (int)cur.size();
  if (!keyword.empty()) {
    ostrm << keyword << " = ";
    if (nx > 1) 
      ostrm << std::endl;
  }
  for (int ix = 0; ix < nx; ix++)
    ostrm << cur[ix].x << " " << cur[ix].y << std::endl;
  ostrm << std::endl;
  return true;
}
bool write(std::ostream& ostrm, const std::string& keyword, const std::string& str) {
  if (!keyword.empty())
    ostrm << keyword << " = ";
  if (!str.empty())
    ostrm << "\"" << str << "\"";
  ostrm << std::endl;
  return true;
}
bool write(std::ostream& ostrm, const std::string& keyword,
  const std::vector<std::string>& strs, bool ascolumn) {
  if (!keyword.empty())
    ostrm << keyword << " = ";
  for (const std::string& str : strs) {
    ostrm << "\"" << str << "\"";
    if (ascolumn)
      ostrm << std::endl;
    else
      ostrm << " ";
  }
  ostrm << std::endl;
  if (!ascolumn)
    ostrm << std::endl;
  return true;
}

/// File write ///
/// Erase an existing file
bool clearFile(const string& filename) {
  if (filename.empty())
    return false;
  if (isGridbPath(filename)) // Binary file: header only
    return gridbClear(filename);
  // Open file and close it again
  ofstream ofs;
  ofs.open(filename.c_str(), ofstream::out | ofstream::trunc);
  if (!ofs.good())
    return false;
  ofs.close();
  return true;
}
/// Write (append) a parameter keyword and value to a file
bool write(const std::string& filename, const std::string& keyword,
  const float& val) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, val);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, val);
  streamfile.close();
  return ok;
}
bool write(const std::string& filename, const std::string& keyword,
  const Vec& vec) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, vec);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, vec);
  streamfile.close();
  return ok;
}
bool write(const std::string& filename, const std::string& keyword,
  const Grid& lay) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, lay);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, lay);
  streamfile.close();
  return ok;
}
bool write(const std::string& filename, const std::string& keyword,
	   const Volume& vol, bool ascolumn) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, vol, ascolumn);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, vol, ascolumn);
  streamfile.close();
  return ok;
}
bool write(const std::string& filename, const std::string& keyword,
  const GridData& mod) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, mod);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, mod);
  streamfile.close();
  return ok;
}
bool write(const std::string& filename, const std::string& keyword,
  const Curve&  cur) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, cur);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, cur);
  streamfile.close();
  return ok;
}
bool write(const std::string& filename, const std::string& keyword,
  const std::string& str) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, str);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, str);
  streamfile.close();
  return ok;
}
bool write(const std::string& filename, const std::string& keyword,
  const std::vector<std::string>& strs, bool ascolumn) {
  if (isGridbPath(filename)) // Binary file
    return gridbWrite(filename, keyword, strs, ascolumn);
  // Open file
  ofstream streamfile;
  ostream& ofs = filename.empty() ? cout : streamfile;
  if (!filename.empty())
    streamfile.open(filename.c_str(), ofstream::out | ofstream::app);
  if (!ofs.good())
    return false;
  // Write
  bool ok = write(ofs, keyword, strs, ascolumn);
  streamfile.close();
  return ok;
}

/// Fraction of grain class k in the top layer (with provenance: summed
/// over the copies of the class)
static float classTopFrac(const SedColumn& col, int k) {
  int g = SedColumn::groupSize();
  if (g == 1)
    return col.significantTopFrac(k);
  float f = 0;
  for (int t = 0; t < g; t++)
    f += col.significantTopFrac(k * g + t);
  return f;
}

/// Sediment fractions of the top layers ///
void writeTopFractions(ostream& os, const string& keyword,
  const ColumnGrid& columns, int ised) {
  if (!keyword.empty())
    os << keyword << " = " << '\n';
  ios_base::fmtflags flags = os.flags();
  streamsize precision = os.precision();
  os << fixed << setprecision(3);
  for (int iy = 0; iy < columns.numRows(); iy++) {
    for (int ix = 0; ix < columns.numCols(); ix++)
      os << " " << setw(5) << classTopFrac(columns(ix, iy), ised);
    os << '\n';
  }
  os.flags(flags);
  os.precision(precision);
}

bool write(const string& filename, const string& keyword,
  const ColumnGrid& columns) {
  if (isGridbPath(filename)) { // Binary file: full-precision fractions
    for (int is = 0; is < SedColumn::numClasses(); is++) {
      Grid frac(columns.numCols(), columns.numRows());
      for (int iy = 0; iy < columns.numRows(); iy++)
        for (int ix = 0; ix < columns.numCols(); ix++)
          frac(ix, iy) = classTopFrac(columns(ix, iy), is);
      if (!gridbWrite(filename, keyword + to_string(is + 1), frac))
        return false;
    }
    return true;
  }
  ofstream file;
  if (!filename.empty())
    file.open(filename, ofstream::out | ofstream::app);
  ostream& os = filename.empty() ? cout : file;
  if (!os.good())
    return false;
  for (int is = 0; is < SedColumn::numClasses(); is++)
    writeTopFractions(os, keyword + to_string(is + 1), columns, is);
  os.flush();
  return os.good();
}

} // namespace stdsa
