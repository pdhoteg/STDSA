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
    Numbers of text files: conversion between decimal text and 64-bit
    numbers, exact to the last bit and independent of the language setting
\*---------------------------------------------------------------------------*/

#pragma once

namespace stdsa::gridfile {

// Longest text of a number: sign, 17 digits, point and an exponent such as
// e-308, 24 characters. 32 leave room to spare
constexpr int longest_number = 32;

/// Write v with 9 significant digits, as "%.9g" does, and return the end of
/// the text. Negative zero becomes 0
char* writeNumber(double v, char* to);

/// Write v with as many digits as are needed to read the same 64-bit number
/// again, at most 17. Negative zero becomes 0
char* writeFullNumber(double v, char* to);

enum class NumberResult { number, none, too_large };

/// Read a decimal number as written in C, converted to the nearest 64-bit
/// number. `end` is then the first character after it. The text must be
/// followed by a character that cannot belong to a number, such as '\0'
NumberResult readNumber(const char* from, const char*& end, double& v);

} // namespace stdsa::gridfile
