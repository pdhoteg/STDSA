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
    Private parts of the grid files: what the text form and the binary form
    have in common, and the interface between them and the public classes
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>

#include "io/grid_file.h"

namespace stdsa::gridfile {

/// The contents of a record, for the parts that fill and check it
struct RecordAccess {
  static RecordContents& of(GridRecord& record) { return record.contents_; }
};

// Longest name of a record, fixed by the file format
constexpr std::size_t longest_name = 255;

/// The first bytes of a binary file
constexpr char magic[] = "SEDGRIDB";
constexpr std::size_t magic_size = sizeof magic - 1;   // without the end mark

/// Letters and digits of the file format, whatever the language setting
inline bool isLetter(char c) {
  return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z');
}
inline bool isDigit(char c) { return c >= '0' && c <= '9'; }
inline bool isNameCharacter(char c) {
  return isLetter(c) || isDigit(c) || c == '_';
}
bool isValidName(const std::string& name);

/// A piece of a file as it can be shown in a message: in quotes, short, and
/// with every byte that is not a plain character replaced by "?"
std::string shownWord(const std::string& piece);

/// "file: line 12, record SED1: fault"
std::string faultAt(const std::string& path, bool binary, std::uint64_t place,
                    const std::string& name, const std::string& fault);

/// Reason of the last failed call of the system
std::string systemReason();

struct FileCloser {
  void operator()(std::FILE* file) const { std::fclose(file); }
};
using File = std::unique_ptr<std::FILE, FileCloser>;

/// Reader of one form of file
class Source {
public:
  using Next = GridFileReader::Next;

  Source(File file, const std::string& path)
      : file_(std::move(file)), path_(path) {}
  virtual ~Source() = default;
  Source(const Source&) = delete;
  Source& operator=(const Source&) = delete;

  /// Next record. The end of a file without a record is a fault, and every
  /// call after a fault gives the same fault
  Next next(RecordContents& record, std::string& error);

  /// After the end: what shows that a result was cut off, or nothing
  virtual std::string cutOff() const = 0;

protected:
  virtual Next read(RecordContents& record, std::string& error) = 0;

  File file_;
  std::string path_;

private:
  bool any_record_ = false;
  std::string fault_;            // the first fault, empty while there is none
};

std::unique_ptr<Source> openText(File file, const std::string& path);
/// Null, with an error, if the file does not start as a binary file does
std::unique_ptr<Source> openBinary(File file, const std::string& path,
                                   std::uint64_t size, std::string& error);

/// Read the first bytes of a binary file, check them and give the size of
/// its values
bool checkBinaryStart(std::FILE* file, const std::string& path,
                      ValueSize& values, std::string& error);

/// Writer of one form of file. The names are checked before. The functions
/// for records give what is wrong with a value, or an empty string. Faults of
/// the file are kept in writeFault()
class Sink {
public:
  Sink(File file, std::uint64_t size) : file_(std::move(file)), size_(size) {}
  virtual ~Sink() = default;
  Sink(const Sink&) = delete;
  Sink& operator=(const Sink&) = delete;

  virtual std::string number(const std::string& name, double v) = 0;
  virtual std::string list(const std::string& name,
                           const std::vector<double>& v) = 0;
  /// nz grids of ny rows of nx numbers, one after the other
  virtual std::string grids(const std::string& name, const float* v,
                            arma::uword nx, arma::uword ny, arma::uword nz,
                            bool stack) = 0;
  virtual std::string grids(const std::string& name, const double* v,
                            arma::uword nx, arma::uword ny, arma::uword nz,
                            bool stack) = 0;
  virtual std::string text(const std::string& name, const std::string& s) = 0;
  virtual void separator() = 0;

  void flush();
  std::uint64_t size() const { return size_; }
  const std::string& writeFault() const { return write_fault_; }

protected:
  /// After the first failure nothing more is written
  void write(const void* bytes, std::size_t n);

private:
  File file_;
  std::uint64_t size_;
  std::string write_fault_;
};

std::unique_ptr<Sink> makeTextSink(File file, std::uint64_t size,
                                   ValueSize values);
/// `with_start`: write the first bytes of a new file
std::unique_ptr<Sink> makeBinarySink(File file, std::uint64_t size,
                                     bool with_start, ValueSize values);

} // namespace stdsa::gridfile
