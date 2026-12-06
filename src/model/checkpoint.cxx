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
    Checkpoint files and the state writer and reader
\*---------------------------------------------------------------------------*/

#include "checkpoint.h"

#include <cstring>
#include <filesystem>
#include <fstream>

using namespace std;

namespace stdsa {

namespace {

const char kMagic[8] = {'S', 'T', 'D', 'S', 'A', 'C', 'K', 'P'};
const uint32_t kVersion = 1;

} // namespace

uint64_t hashBytes(const void* data, size_t n, uint64_t h) {
  const unsigned char* p = static_cast<const unsigned char*>(data);
  for (size_t i = 0; i < n; i++) {
    h ^= p[i];
    h *= 1099511628211ULL;
  }
  return h;
}

bool hashFile(const string& path, uint64_t n, uint64_t& hash) {
  ifstream in(path, ios::binary);
  if (!in.good())
    return false;
  vector<char> buf(1 << 20);
  uint64_t h = hashBytes(nullptr, 0), left = n;
  while (left > 0) {
    size_t k = (size_t)min<uint64_t>(left, buf.size());
    in.read(buf.data(), (streamsize)k);
    if ((size_t)in.gcount() != k)
      return false;
    h = hashBytes(buf.data(), k, h);
    left -= k;
  }
  hash = h;
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// WRITER

void StateWriter::put(const string& s) {
  put((uint64_t)s.size());
  buf_ += s;
}

void StateWriter::put(const vector<bool>& v) {
  put((uint64_t)v.size());
  for (bool b : v)
    put((uint8_t)(b ? 1 : 0));
}

void StateWriter::put(const SedColumn& c) {
  size_t n = c.nLayers() * (size_t)SedColumn::numSediments();
  put((uint64_t)c.nLayers());
  if (n > 0)
    buf_.append(reinterpret_cast<const char*>(c[0]), n * sizeof(float));
}

void StateWriter::put(const ColumnGrid& g) {
  put((int32_t)g.numCols());
  put((int32_t)g.numRows());
  put((int32_t)SedColumn::numSediments());
  for (int iy = 0; iy < g.numRows(); iy++)
    for (int ix = 0; ix < g.numCols(); ix++)
      put(g(ix, iy));
}

////////////////////////////////////////////////////////////////////////////////
// READER

void StateReader::take(void* to, size_t n) {
  if (!ok() || n == 0) {
    if (!ok() && n > 0)
      memset(to, 0, n);
    return;
  }
  if (buf_.size() - pos_ < n) {
    fail("the checkpoint ends inside '" + part_ + "'");
    memset(to, 0, n);
    return;
  }
  memcpy(to, buf_.data() + pos_, n);
  pos_ += n;
}

bool StateReader::sized(uint64_t n, size_t each) {
  if (!ok())
    return false;
  if (n > (buf_.size() - pos_) / max<size_t>(each, 1)) {
    fail("the checkpoint ends inside '" + part_ + "'");
    return false;
  }
  return true;
}

void StateReader::tag(const string& name) {
  string got;
  get(got);
  if (ok() && got != name)
    fail("the checkpoint holds '" + got + "' where the run has '" + name +
      "' (" + (part_.empty() ? string("start") : "after '" + part_ + "'") +
      "): the run is not set up as the one that wrote it");
  part_ = name;
}

void StateReader::get(string& s) {
  uint64_t n = 0;
  get(n);
  if (!sized(n, 1)) {
    s.clear();
    return;
  }
  s.assign(buf_, pos_, (size_t)n);
  pos_ += (size_t)n;
}

void StateReader::get(vector<bool>& v) {
  uint64_t n = 0;
  get(n);
  if (!sized(n, 1))
    return;
  v.assign((size_t)n, false);
  for (size_t i = 0; i < v.size(); i++) {
    uint8_t b = 0;
    get(b);
    v[i] = b != 0;
  }
}

void StateReader::get(SedColumn& c) {
  uint64_t nl = 0;
  get(nl);
  size_t nsed = (size_t)SedColumn::numSediments();
  if (!sized(nl * nsed, sizeof(float)))
    return;
  c.assign((size_t)nl);
  if (nl > 0)
    take(c[0], (size_t)nl * nsed * sizeof(float));
}

void StateReader::get(ColumnGrid& g) {
  int32_t nx = 0, ny = 0, nsed = 0;
  get(nx);
  get(ny);
  get(nsed);
  if (!ok())
    return;
  if (nx != g.numCols() || ny != g.numRows() ||
      nsed != SedColumn::numSediments()) {
    fail("the checkpoint has " + to_string(nx) + " x " + to_string(ny) +
      " columns of " + to_string(nsed) + " sediments, the run " +
      to_string(g.numCols()) + " x " + to_string(g.numRows()) + " of " +
      to_string(SedColumn::numSediments()));
    return;
  }
  for (int iy = 0; iy < ny && ok(); iy++)
    for (int ix = 0; ix < nx && ok(); ix++)
      get(g(ix, iy));
}

////////////////////////////////////////////////////////////////////////////////
// FILES

bool writeCheckpoint(const string& path, const CheckpointHeader& h,
  const StateWriter& state, string& err) {
  StateWriter head;
  head.put(kVersion);
  head.put(h.fingerprint);
  head.put(h.step);
  head.put(h.time);
  head.put(h.result_size);
  head.put(h.result_hash);
  head.put((uint64_t)state.data().size());
  head.put(hashBytes(state.data().data(), state.data().size()));
  string tmp = path + ".tmp";
  {
    ofstream out(tmp, ios::binary | ios::trunc);
    out.write(kMagic, sizeof(kMagic));
    out.write(head.data().data(), (streamsize)head.data().size());
    out.write(state.data().data(), (streamsize)state.data().size());
    if (!out.good()) {
      err = "cannot write '" + tmp + "'";
      return false;
    }
  }
  error_code ec;
  filesystem::rename(tmp, path, ec);
  if (ec) {
    err = "cannot rename '" + tmp + "' to '" + path + "': " + ec.message();
    return false;
  }
  return true;
}

bool readCheckpoint(const string& path, CheckpointHeader& h, string& state,
  string& err) {
  ifstream in(path, ios::binary);
  if (!in.good()) {
    err = "checkpoint '" + path + "' not found";
    return false;
  }
  string all((istreambuf_iterator<char>(in)), istreambuf_iterator<char>());
  if (all.size() < sizeof(kMagic) || memcmp(all.data(), kMagic,
      sizeof(kMagic)) != 0) {
    err = "'" + path + "' is not a STDSA checkpoint";
    return false;
  }
  StateReader r(all.substr(sizeof(kMagic)));
  uint32_t version = 0;
  uint64_t size = 0, hash = 0;
  r.get(version);
  if (r.ok() && version != kVersion) {
    err = "checkpoint '" + path + "' is of version " + to_string(version) +
      "; this program reads version " + to_string(kVersion);
    return false;
  }
  r.get(h.fingerprint);
  r.get(h.step);
  r.get(h.time);
  r.get(h.result_size);
  r.get(h.result_hash);
  r.get(size);
  r.get(hash);
  size_t head = sizeof(kMagic) + sizeof(uint32_t) + 3 * sizeof(uint64_t) +
    sizeof(int32_t) + sizeof(float) + 2 * sizeof(uint64_t);
  if (!r.ok() || all.size() - head != size ||
      hashBytes(all.data() + head, (size_t)size) != hash) {
    err = "checkpoint '" + path + "' is damaged (incomplete or changed)";
    return false;
  }
  state = all.substr(head);
  return true;
}

} // namespace stdsa
