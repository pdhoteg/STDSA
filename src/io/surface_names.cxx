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
    Names of the surface (elevation) grids in grid files
\*---------------------------------------------------------------------------*/

#include "surface_names.h"

#include <cctype>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace stdsa {

const std::string kSurfaceKeyword = "SURFACE";
const std::string kSurfaceStdvKeyword = "SURFACE_STDV";
const std::string kBathymetryName = "BATHYMETRY";

/// Time in ka as a name part: N45955, 0, P100, P12p5
static std::string timeTag(float time) {
  if (time == 0.0F || std::isnan(time))
    return "0";
  std::ostringstream os;
  // 7 significant digits, as many as a float holds; fixed notation so that
  // large times (e.g. -4500000 ka) are written in full
  double mag = std::fabs((double)time);
  int intdigits = mag >= 1.0 ? (int)std::floor(std::log10(mag)) + 1 : 1;
  int decimals = intdigits >= 7 ? 0 : 7 - intdigits;
  os << std::fixed << std::setprecision(decimals) << mag;
  std::string s = os.str();
  if (s.find('.') != std::string::npos) {
    s.erase(s.find_last_not_of('0') + 1); // Trailing zeros
    if (s.back() == '.')
      s.pop_back();
  }
  for (char& c : s)
    if (c == '.')
      c = 'p';
  if (s == "0")
    return "0";
  return (time < 0.0F ? "N" : "P") + s;
}

std::string surfaceName(float time) {
  return kSurfaceKeyword + "_" + timeTag(time);
}

std::string layerSurfaceName(int ilay, float time) {
  return ilay == 0 ? kBathymetryName : surfaceName(time);
}

std::string layerSurfaceStdvName(int ilay, float time) {
  return layerSurfaceName(ilay, time) + "_STDV";
}

/// Whether s (after "SURFACE_") is a time tag: 0, or N/P, digits, optional
/// p and digits
static bool isTimeTag(const std::string& s) {
  if (s == "0")
    return true;
  if (s.size() < 2 || (s[0] != 'N' && s[0] != 'P'))
    return false;
  bool point = false;
  bool digit = false;
  for (size_t i = 1; i < s.size(); i++) {
    if (std::isdigit((unsigned char)s[i]))
      digit = true;
    else if (s[i] == 'p' && !point && digit && i + 1 < s.size())
      point = true;
    else
      return false;
  }
  return digit;
}

bool isSurfaceName(const std::string& keyword) {
  if (keyword == kBathymetryName ||
    keyword == kSurfaceKeyword)
    return true;
  const std::string prefix = kSurfaceKeyword + "_";
  return keyword.compare(0, prefix.size(), prefix) == 0 &&
    isTimeTag(keyword.substr(prefix.size()));
}

std::string canonicalKeyword(const std::string& keyword) {
  if (isSurfaceName(keyword))
    return kSurfaceKeyword;
  const std::string stdv = "_STDV";
  if (keyword.size() > stdv.size() &&
    keyword.compare(keyword.size() - stdv.size(), stdv.size(), stdv) == 0 &&
    isSurfaceName(keyword.substr(0, keyword.size() - stdv.size())))
    return kSurfaceStdvKeyword;
  return keyword;
}

} // namespace stdsa
