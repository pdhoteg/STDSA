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
    Binary grid files (see gridb.h)
\*---------------------------------------------------------------------------*/

#include "gridb.h"
#include "grid_data.h"

#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>

namespace stdsa {

namespace {

const char kMagic[8] = {'S', 'E', 'D', 'G', 'R', 'I', 'D', 'B'};
const uint32_t kVersion = 1;

enum Kind : uint8_t {
  kBlank = 0, kNumber = 1, kVector = 2, kGrid = 3, kGrids = 4, kData = 5,
  kCurve = 6, kString = 7, kStrings = 8, kRows = 9, kText = 10
};

// Little-endian encoding, whatever the machine
void putU8(std::string& b, uint8_t v) { b += (char)v; }
void putU16(std::string& b, uint16_t v) {
  b += (char)(v & 0xff);
  b += (char)(v >> 8);
}
void putU32(std::string& b, uint32_t v) {
  for (int i = 0; i < 4; i++)
    b += (char)((v >> (8 * i)) & 0xff);
}
void putF32(std::string& b, float f) {
  uint32_t v;
  std::memcpy(&v, &f, 4);
  putU32(b, v);
}
void putStr(std::string& b, const std::string& s) {
  putU32(b, (uint32_t)s.size());
  b += s;
}
void putFloats(std::string& b, const float* p, size_t n) {
  for (size_t i = 0; i < n; i++)
    putF32(b, p[i]);
}
// A matrix in text order: rows of the text are the matrix columns (iy),
// values in a row the matrix rows (ix), i.e. Armadillo memory order
void putMat(std::string& b, const Grid& m) {
  putU32(b, (uint32_t)m.n_rows);
  putU32(b, (uint32_t)m.n_cols);
  putFloats(b, m.memptr(), m.n_elem);
}
void putCube(std::string& b, const Volume& v) {
  putU32(b, (uint32_t)v.n_rows);
  putU32(b, (uint32_t)v.n_cols);
  putU32(b, (uint32_t)v.n_slices);
  putFloats(b, v.memptr(), v.n_elem);
}

std::string recordStart(Kind kind, const std::string& keyword) {
  std::string b;
  putU8(b, kind);
  putU16(b, (uint16_t)keyword.size());
  b += keyword;
  return b;
}

bool appendRecord(const std::string& path, const std::string& rec) {
  bool empty;
  {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    empty = !in.good() || in.tellg() <= 0;
  }
  std::ofstream out(path, std::ios::binary | std::ios::app);
  if (!out.good())
    return false;
  if (empty) {
    out.write(kMagic, 8);
    std::string h;
    putU32(h, kVersion);
    out.write(h.data(), (std::streamsize)h.size());
  }
  out.write(rec.data(), (std::streamsize)rec.size());
  return out.good();
}

// Reading
class Buf {
public:
  Buf(const std::string& data) : d_(data) {}
  bool atEnd() const { return pos_ >= d_.size(); }
  bool u8(uint8_t& v) {
    if (!need(1)) return false;
    v = (uint8_t)d_[pos_++];
    return true;
  }
  bool u16(uint16_t& v) {
    if (!need(2)) return false;
    v = (uint16_t)((uint8_t)d_[pos_] | ((uint8_t)d_[pos_ + 1] << 8));
    pos_ += 2;
    return true;
  }
  bool u32(uint32_t& v) {
    if (!need(4)) return false;
    v = 0;
    for (int i = 0; i < 4; i++)
      v |= (uint32_t)(uint8_t)d_[pos_ + i] << (8 * i);
    pos_ += 4;
    return true;
  }
  bool f32(float& f) {
    uint32_t v;
    if (!u32(v)) return false;
    std::memcpy(&f, &v, 4);
    return true;
  }
  bool bytes(size_t n, std::string& s) {
    if (!need(n)) return false;
    s = d_.substr(pos_, n);
    pos_ += n;
    return true;
  }
  bool str(std::string& s) {
    uint32_t n;
    return u32(n) && bytes(n, s);
  }
  bool floats(size_t n, float* p) {
    if (n > (d_.size() - pos_) / 4) return false;
    for (size_t i = 0; i < n; i++)
      if (!f32(p[i])) return false;
    return true;
  }
  bool mat(Grid& m) {
    uint32_t nr, nc;
    if (!u32(nr) || !u32(nc)) return false;
    if ((uint64_t)nr * nc > (d_.size() - pos_) / 4) return false;
    m.set_size(nr, nc);
    return floats(m.n_elem, m.memptr());
  }
  bool cube(Volume& v) {
    uint32_t nr, nc, ns;
    if (!u32(nr) || !u32(nc) || !u32(ns)) return false;
    if ((uint64_t)nr * nc * ns > (d_.size() - pos_) / 4) return false;
    v.set_size(nr, nc, ns);
    return floats(v.n_elem, v.memptr());
  }
  size_t pos() const { return pos_; }
private:
  const std::string& d_;
  size_t pos_ = 0;
  bool need(size_t n) const { return n <= d_.size() - pos_; }
};

// A value with 9 significant digits (gives back the same float); nan and
// inf as the text writer writes them
void putNum(std::ostream& os, float f) {
  if (std::isnan(f))
    os << "nan";
  else if (std::isinf(f))
    os << (f < 0 ? "-inf" : "inf");
  else {
    char s[32];
    std::snprintf(s, sizeof(s), "%.9g", (double)f);
    os << s;
  }
}
// Matrix as the text writer writes m.t(): one line per matrix column
void putRows(std::ostream& os, const float* p, size_t nr, size_t nc) {
  for (size_t c = 0; c < nc; c++) {
    for (size_t r = 0; r < nr; r++) {
      os << ' ';
      putNum(os, p[c * nr + r]);
    }
    os << '\n';
  }
}

} // namespace

bool isGridbPath(const std::string& path) {
  if (path.size() < 6)
    return false;
  std::string e = path.substr(path.size() - 6);
  for (auto& c : e)
    c = (char)std::tolower((unsigned char)c);
  return e == ".gridb";
}

bool gridbClear(const std::string& path) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out.good())
    return false;
  out.write(kMagic, 8);
  std::string h;
  putU32(h, kVersion);
  out.write(h.data(), (std::streamsize)h.size());
  return out.good();
}

bool gridbWrite(const std::string& path, const std::string& keyword,
  float val) {
  std::string b = recordStart(kNumber, keyword);
  putF32(b, val);
  return appendRecord(path, b);
}
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Vec& vec) {
  std::string b = recordStart(kVector, keyword);
  putU32(b, (uint32_t)vec.n_elem);
  putFloats(b, vec.memptr(), vec.n_elem);
  return appendRecord(path, b);
}
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Grid& lay) {
  std::string b = recordStart(kGrid, keyword);
  putMat(b, lay);
  return appendRecord(path, b);
}
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Volume& vol, bool ascolumn) {
  std::string b = recordStart(kGrids, keyword);
  putU8(b, ascolumn ? 1 : 0);
  putCube(b, vol);
  return appendRecord(path, b);
}
bool gridbWrite(const std::string& path, const std::string& keyword,
  const GridData& mod) {
  std::string b = recordStart(kData, keyword);
  putU32(b, (uint32_t)mod.size());
  for (const auto& v : mod)
    putCube(b, v);
  return appendRecord(path, b);
}
bool gridbWrite(const std::string& path, const std::string& keyword,
  const Curve& cur) {
  std::string b = recordStart(kCurve, keyword);
  putU32(b, (uint32_t)cur.size());
  for (size_t i = 0; i < cur.size(); i++) {
    putF32(b, cur[i].x);
    putF32(b, cur[i].y);
  }
  return appendRecord(path, b);
}
bool gridbWrite(const std::string& path, const std::string& keyword,
  const std::string& str) {
  std::string b = recordStart(keyword.empty() && str.empty() ? kBlank :
    kString, keyword);
  if (!(keyword.empty() && str.empty()))
    putStr(b, str);
  return appendRecord(path, b);
}
bool gridbWrite(const std::string& path, const std::string& keyword,
  const std::vector<std::string>& strs, bool ascolumn) {
  std::string b = recordStart(kStrings, keyword);
  putU8(b, ascolumn ? 1 : 0);
  putU32(b, (uint32_t)strs.size());
  for (const auto& s : strs)
    putStr(b, s);
  return appendRecord(path, b);
}

// The text written for each record is laid out as the text writer
// (grid_writer.cxx) lays out the same value, so it is read the same way
bool gridbToText(const std::string& path, std::string& text,
  std::string& err) {
  std::ifstream in(path, std::ios::binary);
  if (!in.good()) {
    err = "unable to open '" + path + "'";
    return false;
  }
  std::stringstream ss;
  ss << in.rdbuf();
  std::string data = ss.str();
  Buf b(data);
  std::string magic;
  uint32_t version;
  if (!b.bytes(8, magic) || magic != std::string(kMagic, 8) ||
      !b.u32(version)) {
    err = "'" + path + "' is not a .gridb file";
    return false;
  }
  if (version != kVersion) {
    err = "'" + path + "': .gridb version " + std::to_string(version) +
      " is not supported (this program reads version " +
      std::to_string(kVersion) + ")";
    return false;
  }
  std::ostringstream os;
  while (!b.atEnd()) {
    size_t start = b.pos();
    uint8_t kind;
    uint16_t klen;
    std::string key;
    bool ok = b.u8(kind) && b.u16(klen) && b.bytes(klen, key);
    const std::string lhs = key.empty() ? "" : key + " = ";
    if (ok) {
      switch (kind) {
      case kBlank:
        os << '\n';
        break;
      case kNumber: {
        float f;
        ok = b.f32(f);
        if (ok && !key.empty()) {
          os << lhs;
          putNum(os, f);
          os << '\n';
        }
        break;
      }
      case kVector: {
        uint32_t n;
        std::vector<float> v;
        ok = b.u32(n) && n <= data.size();
        if (ok) {
          v.resize(n);
          ok = b.floats(n, v.data());
        }
        if (ok && !key.empty()) {
          os << lhs;
          for (float f : v) {
            os << ' ';
            putNum(os, f);
          }
          os << '\n';
        }
        break;
      }
      case kGrid: {
        Grid m;
        ok = b.mat(m);
        if (ok && !key.empty()) {
          os << key << " =\n";
          putRows(os, m.memptr(), m.n_rows, m.n_cols);
        }
        break;
      }
      case kGrids: {
        uint8_t ascol;
        Volume v;
        ok = b.u8(ascol) && b.cube(v);
        if (ok) {
          if (!key.empty())
            os << key << " =\n";
          for (size_t s = 0; s < v.n_slices; s++) {
            if (ascol) {
              for (size_t i = 0; i < v.n_rows * v.n_cols; i++) {
                putNum(os, v.slice(s).memptr()[i]);
                os << '\n';
              }
            }
            else {
              putRows(os, v.slice(s).memptr(), v.n_rows, v.n_cols);
              os << '\n';
            }
          }
        }
        break;
      }
      case kData: {
        uint32_t nwr;
        GridData mod;
        ok = b.u32(nwr) && nwr <= data.size();
        for (uint32_t i = 0; ok && i < nwr; i++) {
          Volume v;
          ok = b.cube(v);
          mod.push_back(v);
        }
        if (ok) {
          os << lhs;
          int nx, ny, nz, nw;
          int nr = rankUsed(mod, nx, ny, nz, nw);
          if (nr > 1)
            os << '\n';
          for (int iw = 0; iw < nw; iw++) {
            for (int iz = 0; iz < nz; iz++) {
              const Volume& v = mod[iw];
              putRows(os, v.slice(iz).memptr(), v.n_rows, v.n_cols);
              os << '\n';
            }
            if (iw != nw - 1)
              os << '\n';
          }
        }
        break;
      }
      case kCurve: {
        uint32_t n;
        ok = b.u32(n) && n <= data.size();
        std::vector<float> xy;
        if (ok) {
          xy.resize(2 * (size_t)n);
          ok = b.floats(xy.size(), xy.data());
        }
        if (ok) {
          if (!key.empty()) {
            os << lhs;
            if (n > 1)
              os << '\n';
          }
          for (uint32_t i = 0; i < n; i++) {
            putNum(os, xy[2 * i]);
            os << ' ';
            putNum(os, xy[2 * i + 1]);
            os << '\n';
          }
          os << '\n';
        }
        break;
      }
      case kString: {
        std::string s;
        ok = b.str(s);
        if (ok) {
          os << lhs;
          if (!s.empty())
            os << '"' << s << '"';
          os << '\n';
        }
        break;
      }
      case kStrings: {
        uint8_t ascol;
        uint32_t n;
        ok = b.u8(ascol) && b.u32(n) && n <= data.size();
        std::vector<std::string> strs;
        for (uint32_t i = 0; ok && i < n; i++) {
          std::string s;
          ok = b.str(s);
          strs.push_back(s);
        }
        if (ok) {
          os << lhs;
          for (const auto& s : strs) {
            os << '"' << s << '"';
            os << (ascol ? '\n' : ' ');
          }
          os << '\n';
          if (!ascol)
            os << '\n';
        }
        break;
      }
      case kRows: {
        uint32_t nl;
        ok = b.u32(nl) && nl <= data.size();
        if (ok && !key.empty())
          os << key << " =\n";
        std::vector<float> v;
        for (uint32_t i = 0; ok && i < nl; i++) {
          uint32_t n;
          ok = b.u32(n) && n <= data.size();
          if (ok) {
            v.resize(n);
            ok = b.floats(n, v.data());
          }
          if (ok) {
            for (float f : v) {
              os << ' ';
              putNum(os, f);
            }
            os << '\n';
          }
        }
        break;
      }
      case kText: {
        std::string s;
        ok = b.str(s);
        if (ok)
          os << s << '\n';
        break;
      }
      default:
        ok = false;
      }
    }
    if (!ok) {
      err = "'" + path + "': damaged .gridb record at byte " +
        std::to_string(start);
      return false;
    }
  }
  text = os.str();
  return true;
}

namespace {

// Numbers of a line, read as the grid reader reads them (strtod, then
// float). False if a word is not a number or there is none.
bool lineNumbers(const std::string& line, std::vector<float>& vals) {
  vals.clear();
  std::istringstream in(line);
  std::string w;
  while (in >> w) {
    char* end;
    double d = std::strtod(w.c_str(), &end);
    if (end == w.c_str() || *end != '\0')
      return false;
    vals.push_back((float)d);
  }
  return !vals.empty();
}

} // namespace

bool gridbFromText(const std::string& text, const std::string& path,
  std::string& err) {
  if (!gridbClear(path)) {
    err = "unable to write '" + path + "'";
    return false;
  }
  std::string out; // Records
  std::string rowsKey; // Rows record being gathered
  std::vector<std::vector<float>> rows;
  bool inRows = false;
  auto flush = [&]() {
    if (!inRows)
      return;
    out += recordStart(kRows, rowsKey);
    putU32(out, (uint32_t)rows.size());
    for (const auto& r : rows) {
      putU32(out, (uint32_t)r.size());
      putFloats(out, r.data(), r.size());
    }
    rows.clear();
    rowsKey.clear();
    inRows = false;
  };
  std::istringstream in(text);
  std::string line;
  std::vector<float> vals;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    if (line.find_first_not_of(" \t") == std::string::npos) {
      flush();
      out += recordStart(kBlank, "");
      continue;
    }
    if (lineNumbers(line, vals)) {
      inRows = true;
      rows.push_back(vals);
      continue;
    }
    flush();
    // KEYWORD = [value]
    size_t k0 = line.find_first_not_of(" \t");
    size_t eq = line.find('=');
    std::string key;
    if (eq != std::string::npos) {
      key = line.substr(k0, eq - k0);
      while (!key.empty() && (key.back() == ' ' || key.back() == '\t'))
        key.pop_back();
      bool word = !key.empty() && key.size() < 65536 &&
        (std::isalpha((unsigned char)key[0]) || key[0] == '_');
      for (char c : key)
        if (!(std::isalnum((unsigned char)c) || c == '_' || c == '#'))
          word = false;
      if (!word)
        key.clear();
    }
    if (!key.empty()) {
      std::string rest = line.substr(eq + 1);
      if (rest.find_first_not_of(" \t") == std::string::npos) {
        inRows = true; // Values on the next lines
        rowsKey = key;
        continue;
      }
      if (lineNumbers(rest, vals)) {
        if (vals.size() == 1) {
          out += recordStart(kNumber, key);
          putF32(out, vals[0]);
        }
        else {
          out += recordStart(kVector, key);
          putU32(out, (uint32_t)vals.size());
          putFloats(out, vals.data(), vals.size());
        }
        continue;
      }
    }
    out += recordStart(kText, "");
    putStr(out, line);
  }
  flush();
  std::ofstream f(path, std::ios::binary | std::ios::app);
  f.write(out.data(), (std::streamsize)out.size());
  if (!f.good()) {
    err = "unable to write '" + path + "'";
    return false;
  }
  return true;
}

bool copyGridFile(const std::string& from, const std::string& to,
  std::string& err) {
  bool binIn = isGridbPath(from), binOut = isGridbPath(to);
  std::string text;
  if (binIn) {
    if (!gridbToText(from, text, err))
      return false;
  }
  else {
    std::ifstream in(from, std::ios::binary);
    if (!in.good()) {
      err = "unable to open '" + from + "'";
      return false;
    }
    std::stringstream ss;
    ss << in.rdbuf();
    text = ss.str();
  }
  if (binIn == binOut) { // Same kind: copy the bytes
    std::ifstream in(from, std::ios::binary);
    std::ofstream out(to, std::ios::binary | std::ios::trunc);
    out << in.rdbuf();
    if (!out.good()) {
      err = "unable to write '" + to + "'";
      return false;
    }
    return true;
  }
  if (binOut)
    return gridbFromText(text, to, err);
  // .gridb to text: in text mode, as the text writer writes
  std::ofstream out(to, std::ios::out | std::ios::trunc);
  out << text;
  if (!out.good()) {
    err = "unable to write '" + to + "'";
    return false;
  }
  return true;
}

} // namespace stdsa
