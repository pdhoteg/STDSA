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
    SEG-Y and LAS files (synthetic seismic and synthetic wells)

    SEG-Y (revision 1): a 3200-byte textual header of 40 lines of 80
    characters in EBCDIC, a 400-byte binary header, then each trace as a
    240-byte trace header and its samples; all numbers big-endian, the
    samples IEEE floats (format code 5), no extended headers. Trace
    header bytes used (from 1): 1-4 and 5-8 trace sequence, 9-12 inline,
    13-16 crossline, 21-24 CDP number, 29-30 trace identification (1,
    seismic), 35-36 data use (1, production), 41-44 and 45-48 surface
    elevation, 69-70 elevation scalar (-100),
    71-72 coordinate scalar (-100), 73-80 source X/Y, 81-88 group X/Y,
    89-90 coordinate units (1, length), 115-116 samples, 117-118 sample
    interval (microseconds), 181-188 CDP X/Y, 189-192 inline, 193-196
    crossline.

    LAS 2.0: ~Version, ~Well (STRT, STOP, STEP, NULL, WELL, X, Y and the
    values given), ~Curve and ~ASCII sections, the first curve the depth
    index.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

namespace stdsa {

struct SegyTrace {
  int inline_no = 1, crossline_no = 1;
  double x = 0, y = 0; // World coordinates (m)
  double elevation = 0; // Surface elevation (m)
  std::vector<float> samples;
};

/// Write a SEG-Y file; text: up to 40 lines of the textual header (each
/// cut to 76 characters, upper case); dt in ms. All traces must have the
/// same number of samples (at most 65535; dt at most 65 ms).
bool writeSegy(const std::string& path, const std::vector<std::string>& text,
  double dt, const std::vector<SegyTrace>& traces, std::string& err);

struct LasCurve {
  std::string mnemonic, unit, description;
  std::vector<double> values; // NaN: the null value
};

/// A value of the ~Well section after the standard ones
struct LasParam {
  std::string mnemonic, unit;
  double value;
  std::string description;
};

/// Write a LAS 2.0 file; curves[0] is the depth index (equal steps of
/// step metres)
bool writeLas(const std::string& path, const std::string& well, double x,
  double y, double step, const std::vector<LasParam>& params,
  const std::vector<LasCurve>& curves, std::string& err);

} // namespace stdsa
