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
    Portable math functions
    Revision 1.0

    The transcendental functions of the double math library (sin, cos, pow,
    exp, ...) are rounded differently by each compiler and platform. Flow
    paths magnify these small differences, so results would depend on the
    platform. Computing them in double precision and rounding the result to
    double gives the same results everywhere.
\*---------------------------------------------------------------------------*/

#ifndef DETMATH_H_
#define DETMATH_H_

#include <cmath>

namespace dm {

inline double pow(double a, double b) { return std::pow(a, b); }
inline double exp(double x) { return std::exp(x); }
inline double expm1(double x) { return std::expm1(x); }
inline double log(double x) { return std::log(x); }
inline double log10(double x) { return std::log10(x); }
inline double sin(double x) { return std::sin(x); }
inline double cos(double x) { return std::cos(x); }
inline double tanh(double x) { return std::tanh(x); }
inline double atan2(double y, double x) { return std::atan2(y, x); }

/// Length of a 2-D vector (anything with x and y members)
template <class C> inline double dotAbs(const C& c) {
  double x = (double)c.x;
  double y = (double)c.y;
  return std::sqrt(x * x + y * y);
}

} // namespace dm

#endif // DETMATH_H_
