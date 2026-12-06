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
    Checkpoints ([checkpoint]) and restarts (STDSA --restart file.ckpt)

    A checkpoint holds the full state of a run at the end of a step: the
    sediment columns, the surface, the maps, the state of every process
    (channel paths and held loads, fault slip and linked traces, salt
    thickness, horizons, facies codes, budgets), with the length and a
    hash of the result file as written so far. A restart reads the run
    file again, builds the set-up as before, checks that the run file is
    the one that wrote the checkpoint (only [time] step_count,
    [checkpoint] and output may change) and that the result file still
    starts with the bytes the checkpoint saw, cuts the result file back to
    them and runs on from the next step. The result is the same, byte for
    byte, as that of the run without a stop.

    The state is written by StateWriter and read by StateReader in the
    same order; tag() marks each part, so that a mismatch is found where
    it starts.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

#include "../core/column_grid.h"
#include "../core/types.h"

namespace stdsa {

struct CheckpointInput {
  int every = 0; // Every so many steps (0: not by count)
  std::vector<float> times; // At the ends of the steps at these times (ka)
  bool keep_all = false; // keep = "all": keep every checkpoint written
  bool on() const { return every > 0 || !times.empty(); }
};

/// FNV-1a 64-bit hash of n bytes, continued from h
uint64_t hashBytes(const void* data, size_t n,
  uint64_t h = 14695981039346656037ULL);

/// Hash of the first n bytes of file path; false if it is shorter
bool hashFile(const std::string& path, uint64_t n, uint64_t& hash);

class StateWriter {
public:
  /// Name of the part that follows
  void tag(const std::string& name) { put(name); }

  template <class T>
  void put(const T& v) {
    static_assert(std::is_arithmetic<T>::value, "plain values only");
    buf_.append(reinterpret_cast<const char*>(&v), sizeof(T));
  }
  void put(const std::string& s);
  void put(const std::vector<bool>& v);
  void put(const Point& p) {
    put(p.x);
    put(p.y);
  }
  template <class T>
  void put(const std::vector<T>& v) {
    put((uint64_t)v.size());
    for (const T& x : v)
      put(x);
  }
  template <class T>
  void put(const arma::Mat<T>& m) {
    put((uint64_t)m.n_rows);
    put((uint64_t)m.n_cols);
    buf_.append(reinterpret_cast<const char*>(m.memptr()),
      m.n_elem * sizeof(T));
  }
  template <class T>
  void put(const arma::Col<T>& m) {
    put((uint64_t)m.n_elem);
    buf_.append(reinterpret_cast<const char*>(m.memptr()),
      m.n_elem * sizeof(T));
  }
  void put(const SedColumn& c);
  void put(const ColumnGrid& g);

  const std::string& data() const { return buf_; }

private:
  std::string buf_;
};

class StateReader {
public:
  explicit StateReader(std::string data) : buf_(std::move(data)) {}

  /// Check the name of the part that follows
  void tag(const std::string& name);

  template <class T>
  void get(T& v) {
    static_assert(std::is_arithmetic<T>::value, "plain values only");
    take(&v, sizeof(T));
  }
  void get(std::string& s);
  void get(std::vector<bool>& v);
  void get(Point& p) {
    get(p.x);
    get(p.y);
  }
  template <class T>
  void get(std::vector<T>& v) {
    uint64_t n = 0;
    get(n);
    if (!sized(n, 1))
      return;
    v.assign((size_t)n, T());
    for (T& x : v)
      get(x);
  }
  template <class T>
  void get(arma::Mat<T>& m) {
    uint64_t r = 0, c = 0;
    get(r);
    get(c);
    if (!sized(r * c, sizeof(T)))
      return;
    m.set_size((arma::uword)r, (arma::uword)c);
    take(m.memptr(), m.n_elem * sizeof(T));
  }
  template <class T>
  void get(arma::Col<T>& m) {
    uint64_t n = 0;
    get(n);
    if (!sized(n, sizeof(T)))
      return;
    m.set_size((arma::uword)n);
    take(m.memptr(), m.n_elem * sizeof(T));
  }
  /// A column of the same number of sediments
  void get(SedColumn& c);
  /// A grid of columns of the same size as g
  void get(ColumnGrid& g);

  bool ok() const { return err_.empty(); }
  const std::string& error() const { return err_; }
  /// Whether all of the data was read
  bool atEnd() const { return pos_ == buf_.size(); }
  void fail(const std::string& err) {
    if (err_.empty())
      err_ = err;
  }

private:
  void take(void* to, size_t n);
  bool sized(uint64_t n, size_t each);

  std::string buf_;
  size_t pos_ = 0;
  std::string part_; // Last tag
  std::string err_;
};

/// What a checkpoint file holds besides the state
struct CheckpointHeader {
  uint64_t fingerprint = 0; // Hash of the run file (runFingerprint)
  int32_t step = 0; // Steps done
  float time = 0; // Time at the end of step (ka)
  uint64_t result_size = 0; // Bytes of the result file at the checkpoint
  uint64_t result_hash = 0; // Their hash
};

/// Write header and state to path (by way of a temporary file)
bool writeCheckpoint(const std::string& path, const CheckpointHeader& h,
  const StateWriter& state, std::string& err);

/// Read a checkpoint file
bool readCheckpoint(const std::string& path, CheckpointHeader& h,
  std::string& state, std::string& err);

} // namespace stdsa
