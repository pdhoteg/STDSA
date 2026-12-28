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
    SEG-Y and LAS files
\*---------------------------------------------------------------------------*/

#include "seismic_files.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>

namespace stdsa {

namespace {

/// EBCDIC (code page 037) of an ASCII character; others: a space
unsigned char ebcdic(char c) {
  if (c >= '0' && c <= '9')
    return (unsigned char)(0xF0 + (c - '0'));
  if (c >= 'A' && c <= 'I')
    return (unsigned char)(0xC1 + (c - 'A'));
  if (c >= 'J' && c <= 'R')
    return (unsigned char)(0xD1 + (c - 'J'));
  if (c >= 'S' && c <= 'Z')
    return (unsigned char)(0xE2 + (c - 'S'));
  switch (c) {
  case '.': return 0x4B;
  case '<': return 0x4C;
  case '(': return 0x4D;
  case '+': return 0x4E;
  case '&': return 0x50;
  case '*': return 0x5C;
  case ')': return 0x5D;
  case ';': return 0x5E;
  case '-': return 0x60;
  case '/': return 0x61;
  case ',': return 0x6B;
  case '%': return 0x6C;
  case '_': return 0x6D;
  case '>': return 0x6E;
  case '?': return 0x6F;
  case ':': return 0x7A;
  case '#': return 0x7B;
  case '@': return 0x7C;
  case '\'': return 0x7D;
  case '=': return 0x7E;
  case '"': return 0x7F;
  default: return 0x40;
  }
}

void put16(unsigned char* p, int v) {
  uint16_t u = (uint16_t)(int16_t)v;
  p[0] = (unsigned char)(u >> 8);
  p[1] = (unsigned char)(u & 0xFF);
}

void put32(unsigned char* p, int32_t v) {
  uint32_t u = (uint32_t)v;
  p[0] = (unsigned char)(u >> 24);
  p[1] = (unsigned char)((u >> 16) & 0xFF);
  p[2] = (unsigned char)((u >> 8) & 0xFF);
  p[3] = (unsigned char)(u & 0xFF);
}

void putFloat(unsigned char* p, float f) {
  uint32_t u;
  std::memcpy(&u, &f, 4);
  put32(p, (int32_t)u);
}

/// Value times 100, rounded, as an int32 (coordinates with scalar -100)
int32_t centi(double v) {
  double c = std::floor(v * 100.0 + 0.5);
  if (c > 2147483647.0)
    c = 2147483647.0;
  if (c < -2147483648.0)
    c = -2147483648.0;
  return (int32_t)c;
}

} // namespace

bool writeSegy(const std::string& path, const std::vector<std::string>& text,
    double dt, const std::vector<SegyTrace>& traces, std::string& err) {
  size_t ns = traces.empty() ? 0 : traces.front().samples.size();
  int dtus = (int)std::lround(dt * 1000.0);
  if (ns > 65535 || dtus < 1 || dtus > 65535) {
    err = "'" + path + "': SEG-Y holds at most 65535 samples of at most "
      "65 ms";
    return false;
  }
  for (const SegyTrace& t : traces)
    if (t.samples.size() != ns) {
      err = "'" + path + "': traces of different lengths";
      return false;
    }
  std::ofstream f(path, std::ios::binary);
  if (!f) {
    err = "cannot write '" + path + "'";
    return false;
  }
  // Textual header: 40 lines of 80 characters
  std::vector<unsigned char> head(3200, 0x40);
  for (int line = 0; line < 40; line++) {
    char buf[96];
    std::snprintf(buf, sizeof(buf), "C%2d ", line + 1);
    std::string s = buf;
    if (line < (int)text.size())
      s += text[line].substr(0, 76);
    for (size_t i = 0; i < s.size() && i < 80; i++) {
      char c = s[i];
      if (c >= 'a' && c <= 'z')
        c = (char)(c - 'a' + 'A');
      head[line * 80 + i] = ebcdic(c);
    }
  }
  f.write((const char*)head.data(), head.size());
  // Binary header
  unsigned char bin[400];
  std::memset(bin, 0, sizeof(bin));
  put32(bin + 4, 1); // Line number
  put32(bin + 8, 1); // Reel number
  put16(bin + 12, 1); // Traces per ensemble
  put16(bin + 16, dtus);
  put16(bin + 18, dtus);
  put16(bin + 20, (int)ns);
  put16(bin + 22, (int)ns);
  put16(bin + 24, 5); // IEEE float
  put16(bin + 26, 1); // Ensemble fold
  put16(bin + 28, 4); // Horizontally stacked
  put16(bin + 54, 1); // Metres
  put16(bin + 300, 0x0100); // Revision 1.0
  put16(bin + 302, 1); // Fixed trace length
  put16(bin + 304, 0); // No extended textual headers
  f.write((const char*)bin, sizeof(bin));
  // Traces
  std::vector<unsigned char> buf(240 + 4 * ns);
  for (size_t k = 0; k < traces.size(); k++) {
    const SegyTrace& t = traces[k];
    std::fill(buf.begin(), buf.end(), 0);
    unsigned char* h = buf.data();
    put32(h + 0, (int32_t)(k + 1));
    put32(h + 4, (int32_t)(k + 1));
    put32(h + 8, t.inline_no);
    put32(h + 12, t.crossline_no);
    put32(h + 20, (int32_t)(k + 1));
    put32(h + 24, 1);
    put16(h + 28, 1);
    put16(h + 34, 1);
    put32(h + 40, centi(t.elevation));
    put32(h + 44, centi(t.elevation));
    put16(h + 68, -100);
    put16(h + 70, -100);
    put32(h + 72, centi(t.x));
    put32(h + 76, centi(t.y));
    put32(h + 80, centi(t.x));
    put32(h + 84, centi(t.y));
    put16(h + 88, 1);
    put16(h + 114, (int)ns);
    put16(h + 116, dtus);
    put32(h + 180, centi(t.x));
    put32(h + 184, centi(t.y));
    put32(h + 188, t.inline_no);
    put32(h + 192, t.crossline_no);
    for (size_t j = 0; j < ns; j++)
      putFloat(h + 240 + 4 * j, t.samples[j]);
    f.write((const char*)buf.data(), buf.size());
  }
  f.close(); // A full disk may show only now
  if (!f) {
    err = "cannot write '" + path + "'";
    return false;
  }
  return true;
}

bool writeLas(const std::string& path, const std::string& well, double x,
    double y, double step, const std::vector<LasParam>& params,
    const std::vector<LasCurve>& curves, std::string& err) {
  std::ofstream f(path);
  if (!f || curves.empty()) {
    err = "cannot write '" + path + "'";
    return false;
  }
  const std::vector<double>& depth = curves.front().values;
  size_t n = depth.size();
  char buf[256];
  auto line = [&](const char* fmt, auto... a) {
    std::snprintf(buf, sizeof(buf), fmt, a...);
    f << buf << "\n";
  };
  f << "~VERSION INFORMATION\n";
  line(" %-5s.%-9s %-24s: %s", "VERS", "", "2.0", "CWLS LOG ASCII STANDARD "
    "- VERSION 2.0");
  line(" %-5s.%-9s %-24s: %s", "WRAP", "", "NO", "ONE LINE PER DEPTH STEP");
  f << "~WELL INFORMATION\n";
  line(" %-5s.%-9s %-24.4f: %s", "STRT", "M", n ? depth.front() : 0.0,
    "START DEPTH");
  line(" %-5s.%-9s %-24.4f: %s", "STOP", "M", n ? depth.back() : 0.0,
    "STOP DEPTH");
  line(" %-5s.%-9s %-24.4f: %s", "STEP", "M", step, "STEP");
  line(" %-5s.%-9s %-24s: %s", "NULL", "", "-999.25", "NULL VALUE");
  line(" %-5s.%-9s %-24s: %s", "WELL", "", well.c_str(), "WELL");
  line(" %-5s.%-9s %-24.2f: %s", "X", "M", x, "X (WORLD)");
  line(" %-5s.%-9s %-24.2f: %s", "Y", "M", y, "Y (WORLD)");
  for (const LasParam& p : params)
    line(" %-5s.%-9s %-24.4f: %s", p.mnemonic.c_str(), p.unit.c_str(),
      p.value, p.description.c_str());
  f << "~CURVE INFORMATION\n";
  for (const LasCurve& c : curves)
    line(" %-8s.%-9s %-21s: %s", c.mnemonic.c_str(), c.unit.c_str(), "",
      c.description.c_str());
  f << "~ASCII\n";
  for (size_t i = 0; i < n; i++) {
    std::string row;
    for (const LasCurve& c : curves) {
      double v = i < c.values.size() ? c.values[i] : NAN;
      if (!std::isfinite(v))
        v = -999.25;
      std::snprintf(buf, sizeof(buf), " %14.4f", v);
      row += buf;
    }
    f << row << "\n";
  }
  f.close(); // A full disk may show only now
  if (!f) {
    err = "cannot write '" + path + "'";
    return false;
  }
  return true;
}

} // namespace stdsa
