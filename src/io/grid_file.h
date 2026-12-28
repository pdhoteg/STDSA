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
    Read and write maps and results, as text (.grid) and binary (.gridb)

    Both forms hold a list of records. A record has a name and one value: a
    number, a list, a grid, a stack of grids or a text. Text files do not say
    which of the first four is meant, so a record keeps the shape as found,
    and the caller asks for what it needs.

    Nothing is written to the screen. A function that fails returns false and
    an error text with the file, the place (line of a text file, byte of a
    binary file, counted from 0) and the name of the record.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "core/types.h"

namespace stdsa {

// Private parts, see io/grid_file_parts.h
namespace gridfile {

class Source;
class Sink;
struct RecordAccess;

/// What a record holds: its place in the file, its shape and its numbers.
/// The numbers are kept once: as they stand in a binary file, in 32 or 64
/// bits, or in 64 bits from a text file, in pieces, so that a long record
/// grows without being copied
struct RecordContents {
  std::string path;
  std::string name;
  bool binary = false;
  std::size_t value_size = 0;    // bytes of a number in a binary file
  std::uint64_t place = 0;       // line or byte where the record starts

  bool is_text = false;
  std::string text;

  std::uint64_t blocks = 0;      // number of grids
  std::uint64_t rows = 0;        // rows of the first grid
  std::uint64_t columns = 0;     // numbers in the first row
  std::uint64_t count = 0;       // numbers in the record
  std::string misfit;            // why the rows form no grid; empty if they do
  std::uint64_t misfit_line = 0;

  std::vector<unsigned char> packed;
  std::vector<std::vector<double>> pieces;
};

} // namespace gridfile

/// One record. A request fails, and leaves its result as it was, if the
/// record does not have the shape that is asked for
class GridRecord {
public:
  const std::string& name() const { return contents_.name; }
  bool isText() const { return contents_.is_text; }

  /// Exactly one number
  bool number(double& v, std::string& error) const;
  /// One row of any length
  bool list(std::vector<double>& v, std::string& error) const;
  /// One grid, all rows of the same length. T is float or double
  template <class T> bool grid(arma::Mat<T>& g, std::string& error) const;
  /// One or more grids of the same size. T is float or double
  template <class T> bool stack(arma::Cube<T>& s, std::string& error) const;
  /// One string
  bool text(std::string& s, std::string& error) const;

private:
  friend struct gridfile::RecordAccess;
  gridfile::RecordContents contents_;
};

/// Reader: works through a file once, record by record. Use the same
/// GridRecord for all of them, so that its memory is used again
class GridFileReader {
public:
  GridFileReader();
  ~GridFileReader();
  GridFileReader(GridFileReader&&) noexcept;
  GridFileReader& operator=(GridFileReader&&) noexcept;

  /// Open a file; one that ends in .gridb is read as binary
  bool open(const std::string& path, std::string& error);

  enum class Next { record, end, failed };
  /// Read the next record. After `failed`, each later call fails with the
  /// same message
  Next next(GridRecord& record, std::string& error);

private:
  std::unique_ptr<gridfile::Source> source_;
};

/// How the values of a file are kept. 32 bits hold about 7 digits; 64 bits
/// keep every number as it was calculated, in twice the space
enum class ValueSize { bits32, bits64 };

/// Writer. The file name chooses the form: .gridb (any case) is binary
class GridFileWriter {
public:
  GridFileWriter();
  /// Closes the file. Call flush() before, to learn of a late error
  ~GridFileWriter();
  GridFileWriter(GridFileWriter&&) noexcept;
  GridFileWriter& operator=(GridFileWriter&&) noexcept;

  /// Start a new file; an existing one is replaced
  bool create(const std::string& path, std::string& error,
              ValueSize size = ValueSize::bits32);
  /// Continue an existing file at its end. A binary file keeps the size of
  /// its values, so `size` counts only for a text file
  bool append(const std::string& path, std::string& error,
              ValueSize size = ValueSize::bits32);

  bool putNumber(const std::string& name, double v);
  bool putList(const std::string& name, const std::vector<double>& v);
  /// Grids and stacks must not be empty. T is float or double
  template <class T> bool putGrid(const std::string& name,
                                  const arma::Mat<T>& g);
  template <class T> bool putStack(const std::string& name,
                                   const arma::Cube<T>& s);
  /// A text with a line break fits only in a binary file
  bool putText(const std::string& name, const std::string& s);
  bool startStep();                 // the separator between time steps
  bool flush();                     // hand everything to the system
  std::uint64_t size() const;       // bytes in the file, after flush()
  /// False once any write has failed, until the next create() or append()
  bool ok() const { return error_.empty(); }
  const std::string& error() const { return error_; }

private:
  bool start(const std::string& path, bool at_end, ValueSize values,
             std::string& error);
  bool ready(const std::string& name);
  bool finish(const std::string& name, const std::string& fault);

  std::unique_ptr<gridfile::Sink> sink_;
  std::string path_;
  std::string error_;
};

/// True if the file name ends in .gridb, in capital or small letters
bool isBinaryGridName(const std::string& path);

/// A map file: optional header numbers and exactly one grid
struct GridMap {
  std::string name;
  std::map<std::string, double> header;   // NX, NY, CELLSIDE, ...
  arma::Mat<double> values;
};

/// Read a map file. `map` is left as it was if the file is refused
bool readGridMap(const std::string& path, GridMap& map, std::string& error);

/// Check that a result file is complete and that its records fit together
bool checkResultFile(const std::string& path, std::string& error);

} // namespace stdsa
