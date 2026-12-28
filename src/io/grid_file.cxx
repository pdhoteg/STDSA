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
    Grid files: requests to a record, opening and closing of files, and the
    rules for maps and results
\*---------------------------------------------------------------------------*/

#include "io/grid_file.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <limits>
#include <set>
#include <system_error>

#include "core/grid_checks.h"
#include "core/number_text.h"
#include "io/grid_file_parts.h"

namespace stdsa {

using gridfile::RecordAccess;
using gridfile::RecordContents;

// Common parts of both forms

namespace gridfile {

bool isValidName(const std::string& name) {
  return !name.empty() && name.size() <= longest_name && isLetter(name[0]) &&
         std::all_of(name.begin(), name.end(), isNameCharacter);
}

std::string shownWord(const std::string& piece) {
  const std::size_t longest = 40;    // enough to find the place in the file
  std::string shown = "'";
  for (const char c : piece.substr(0, longest)) {
    shown += c >= ' ' && c <= '~' ? c : '?';   // the plain ASCII characters
  }
  return shown + (piece.size() > longest ? "...'" : "'");
}

std::string faultAt(const std::string& path, bool binary, std::uint64_t place,
                    const std::string& name, const std::string& fault) {
  std::string message = path;
  message += binary ? ": byte " : ": line ";
  message += std::to_string(place);
  if (!name.empty()) message += ", record " + name;
  return message + ": " + fault;
}

std::string systemReason() {
  const int code = errno;
  return code != 0 ? std::generic_category().message(code) : "unknown reason";
}

GridFileReader::Next Source::next(RecordContents& record,
                                  std::string& error) {
  if (fault_.empty()) {
    const Next result = read(record, fault_);
    if (result == Next::record) {
      any_record_ = true;
      return result;
    }
    if (result == Next::end) {
      if (any_record_) return result;
      fault_ = path_ + ": the file holds no record";
    }
  }
  record = RecordContents();    // no numbers of a record that is not complete
  error = fault_;
  return Next::failed;
}

void Sink::write(const void* bytes, std::size_t n) {
  if (!write_fault_.empty()) return;
  errno = 0;
  const std::size_t written = std::fwrite(bytes, 1, n, file_.get());
  size_ += written;
  if (written != n) write_fault_ = systemReason();
}

void Sink::flush() {
  if (!write_fault_.empty()) return;
  errno = 0;
  if (std::fflush(file_.get()) != 0) write_fault_ = systemReason();
}

} // namespace gridfile

// Requests to a record

namespace {

std::string recordFault(const RecordContents& c, const std::string& fault) {
  return gridfile::faultAt(c.path, c.binary, c.place, c.name, fault);
}

std::string counted(std::uint64_t n, const std::string& thing) {
  return std::to_string(n) + " " + thing + (n == 1 ? "" : "s");
}

/// The shape of a record in words
std::string shapeText(const RecordContents& c) {
  if (c.is_text) return "a text";
  if (c.count == 0) return "no number";
  if (c.blocks == 1 && c.rows == 1) return counted(c.count, "number");
  std::string shape = c.blocks == 1 ? "" : counted(c.blocks, "grid") + " of ";
  return shape + counted(c.rows, "row") + " of " +
         counted(c.columns, "number");
}

/// False, with the reason, if the numbers form no grids of one size
bool isRegular(const RecordContents& c, std::string& error) {
  if (c.misfit.empty()) return true;
  error = gridfile::faultAt(c.path, c.binary, c.misfit_line, c.name, c.misfit);
  return false;
}

bool wrongShape(const RecordContents& c, const std::string& wanted,
                std::string& error) {
  if (isRegular(c, error)) {
    error = recordFault(c, "holds " + shapeText(c) + ", but " + wanted +
                               " is expected");
  }
  return false;
}

/// 32-bit number from four bytes, the lowest first, on every computer
float unpack32(const unsigned char* b) {
  const std::uint32_t bits = std::uint32_t{b[0]} | std::uint32_t{b[1]} << 8 |
                             std::uint32_t{b[2]} << 16 |   // shifts of whole
                             std::uint32_t{b[3]} << 24;    // bytes of 8 bits
  float v;
  static_assert(sizeof v == sizeof bits, "float must have 32 bits");
  std::memcpy(&v, &bits, sizeof v);
  return v;
}

/// 64-bit number from eight bytes, the lowest first
double unpack64(const unsigned char* b) {
  std::uint64_t bits = 0;
  for (std::size_t i = sizeof bits; i-- > 0;) bits = bits << 8 | b[i];
  double v;
  static_assert(sizeof v == sizeof bits, "double must have 64 bits");
  std::memcpy(&v, &bits, sizeof v);
  return v;
}

/// True if a finite 64-bit number becomes infinite in the type T
template <class T>
bool tooLargeFor(double v) {
  return std::isfinite(v) && !std::isfinite(static_cast<T>(v));
}

/// False if a number of the record is too large for the type T. The 32-bit
/// numbers of a binary file always fit
template <class T>
bool allFit(const RecordContents& c, std::string& error) {
  if (sizeof(T) == sizeof(double)) return true;
  if (c.binary) {
    if (c.value_size == sizeof(float)) return true;
    for (std::uint64_t i = 0; i < c.count; ++i) {
      const double v = unpack64(c.packed.data() + sizeof v * i);
      if (!tooLargeFor<T>(v)) continue;
      error = recordFault(c, "the number " + numberText(v) +
                                 " is too large for 32 bits");
      return false;
    }
    return true;
  }
  std::uint64_t left = c.count;
  for (const std::vector<double>& piece : c.pieces) {
    const std::uint64_t n = std::min<std::uint64_t>(left, piece.size());
    for (std::uint64_t i = 0; i < n; ++i) {
      if (!tooLargeFor<T>(piece[i])) continue;
      error = recordFault(c, "the number " + numberText(piece[i]) +
                                 " is too large for 32 bits");
      return false;
    }
    left -= n;
    if (left == 0) break;
  }
  return true;
}

/// Copy all numbers of the record to `to`
template <class T>
void copyNumbers(const RecordContents& c, T* to) {
  if (c.binary) {
    const unsigned char* from = c.packed.data();
    if (c.value_size == sizeof(double)) {
      for (std::uint64_t i = 0; i < c.count; ++i) {
        to[i] = static_cast<T>(unpack64(from + sizeof(double) * i));
      }
      return;
    }
    for (std::uint64_t i = 0; i < c.count; ++i) {
      to[i] = static_cast<T>(unpack32(from + sizeof(float) * i));
    }
    return;
  }
  std::uint64_t left = c.count;
  for (const std::vector<double>& piece : c.pieces) {
    const std::uint64_t n = std::min<std::uint64_t>(left, piece.size());
    for (std::uint64_t i = 0; i < n; ++i) to[i] = static_cast<T>(piece[i]);
    to += n;
    left -= n;
    if (left == 0) break;
  }
}

} // namespace

bool GridRecord::number(double& v, std::string& error) const {
  if (contents_.is_text || contents_.count != 1) {
    return wrongShape(contents_, "one number", error);
  }
  copyNumbers(contents_, &v);
  return true;
}

bool GridRecord::list(std::vector<double>& v, std::string& error) const {
  // A list without numbers has no row
  const bool one_row = contents_.blocks == 1 && contents_.rows == 1 &&
                       contents_.misfit.empty();
  if (contents_.is_text || !(one_row || contents_.count == 0)) {
    return wrongShape(contents_, "one row of numbers", error);
  }
  v.resize(contents_.count);
  copyNumbers(contents_, v.data());
  return true;
}

template <class T>
bool GridRecord::grid(arma::Mat<T>& g, std::string& error) const {
  if (contents_.is_text || contents_.blocks != 1 ||
      !contents_.misfit.empty()) {
    return wrongShape(contents_, "one grid", error);
  }
  if (!allFit<T>(contents_, error)) return false;
  g.set_size(contents_.columns, contents_.rows);
  copyNumbers(contents_, g.memptr());
  return true;
}

template <class T>
bool GridRecord::stack(arma::Cube<T>& s, std::string& error) const {
  if (contents_.is_text || contents_.blocks == 0 ||
      !contents_.misfit.empty()) {
    return wrongShape(contents_, "a stack of grids", error);
  }
  if (!allFit<T>(contents_, error)) return false;
  s.set_size(contents_.columns, contents_.rows, contents_.blocks);
  copyNumbers(contents_, s.memptr());
  return true;
}

template bool GridRecord::grid(arma::Mat<float>&, std::string&) const;
template bool GridRecord::grid(arma::Mat<double>&, std::string&) const;
template bool GridRecord::stack(arma::Cube<float>&, std::string&) const;
template bool GridRecord::stack(arma::Cube<double>&, std::string&) const;

bool GridRecord::text(std::string& s, std::string& error) const {
  if (!contents_.is_text) return wrongShape(contents_, "a text", error);
  s = contents_.text;
  return true;
}

// Reader

bool isBinaryGridName(const std::string& path) {
  const std::string ending = ".gridb";
  if (path.size() < ending.size()) return false;
  const std::size_t start = path.size() - ending.size();
  for (std::size_t i = 0; i < ending.size(); ++i) {
    char c = path[start + i];
    if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
    if (c != ending[i]) return false;
  }
  return true;
}

namespace {

/// Open an existing file and find its size. Null, with an error, otherwise
gridfile::File openForReading(const std::string& path, std::uint64_t& size,
                              std::string& error) {
  std::error_code code;
  const std::filesystem::file_status status =
      std::filesystem::status(path, code);
  if (std::filesystem::is_directory(status)) {
    error = path + ": cannot be opened: it is a folder, not a file";
    return nullptr;
  }
  // The size of a pipe or a device is not known in advance
  if (std::filesystem::exists(status) &&
      !std::filesystem::is_regular_file(status)) {
    error = path + ": cannot be opened: it is not an ordinary file";
    return nullptr;
  }
  errno = 0;
  gridfile::File file(std::fopen(path.c_str(), "rb"));
  if (!file) {
    error = path + ": cannot be opened: " + gridfile::systemReason();
    return nullptr;
  }
  size = std::filesystem::file_size(path, code);
  if (code) {
    error = path + ": its size cannot be read: " + code.message();
    return nullptr;
  }
  return file;
}

std::unique_ptr<gridfile::Source> openSource(const std::string& path,
                                             std::string& error) {
  std::uint64_t size = 0;
  gridfile::File file = openForReading(path, size, error);
  if (!file) return nullptr;
  if (size == 0) {
    error = path + ": the file is empty";
    return nullptr;
  }
  return isBinaryGridName(path)
             ? gridfile::openBinary(std::move(file), path, size, error)
             : gridfile::openText(std::move(file), path);
}

} // namespace

GridFileReader::GridFileReader() = default;
GridFileReader::~GridFileReader() = default;
GridFileReader::GridFileReader(GridFileReader&&) noexcept = default;
GridFileReader& GridFileReader::operator=(GridFileReader&&) noexcept =
    default;

bool GridFileReader::open(const std::string& path, std::string& error) {
  source_ = openSource(path, error);
  return source_ != nullptr;
}

GridFileReader::Next GridFileReader::next(GridRecord& record,
                                          std::string& error) {
  if (!source_) {
    error = "no grid file is open";
    return Next::failed;
  }
  return source_->next(RecordAccess::of(record), error);
}

// Writer

GridFileWriter::GridFileWriter() = default;
GridFileWriter::~GridFileWriter() = default;
GridFileWriter::GridFileWriter(GridFileWriter&&) noexcept = default;
GridFileWriter& GridFileWriter::operator=(GridFileWriter&&) noexcept =
    default;

bool GridFileWriter::create(const std::string& path, std::string& error,
                            ValueSize size) {
  return start(path, false, size, error);
}

bool GridFileWriter::append(const std::string& path, std::string& error,
                            ValueSize size) {
  return start(path, true, size, error);
}

bool GridFileWriter::start(const std::string& path, bool at_end,
                           ValueSize values, std::string& error) {
  sink_.reset();                     // closes the file written before
  path_ = path;
  error_.clear();
  const bool binary = isBinaryGridName(path);
  const auto refuse = [&](const std::string& fault) {
    error_ = fault;
    error = error_;
    return false;
  };

  std::uint64_t size = 0;
  if (at_end) {
    // The end of the present file must be a place where a record can start
    std::string fault;
    const gridfile::File present = openForReading(path, size, fault);
    if (!present) return refuse(fault);
    if (binary) {
      if (!gridfile::checkBinaryStart(present.get(), path, values, fault)) {
        return refuse(fault);
      }
    } else if (size > 0) {
      std::fseek(present.get(), -1, SEEK_END);     // to the last byte
      if (std::fgetc(present.get()) != '\n') {
        return refuse(path + ": cannot be continued: the last line has no "
                             "line end");
      }
    }
  } else {
    std::error_code code;
    if (std::filesystem::is_directory(path, code)) {
      return refuse(path + ": cannot be written: it is a folder, not a file");
    }
  }
  errno = 0;
  gridfile::File file(std::fopen(path.c_str(), at_end ? "ab" : "wb"));
  if (!file) {
    return refuse(path + ": cannot be written: " + gridfile::systemReason());
  }
  sink_ = binary ? gridfile::makeBinarySink(std::move(file), size, !at_end,
                                            values)
                 : gridfile::makeTextSink(std::move(file), size, values);
  if (!finish("", "")) return refuse(error_);
  return true;
}

/// True if a record with this name can be written now
bool GridFileWriter::ready(const std::string& name) {
  if (!ok()) return false;
  if (!sink_) {
    error_ = "record " + name + " cannot be written: no file is open";
    return false;
  }
  if (!gridfile::isValidName(name)) {
    error_ = path_ + ": " + gridfile::shownWord(name) +
             " is not a name for a record: a letter first, then letters, "
             "digits and _, at most " +
             std::to_string(gridfile::longest_name);
    return false;
  }
  return true;
}

/// Keep the first fault of a value or of the file
bool GridFileWriter::finish(const std::string& name,
                            const std::string& fault) {
  const std::string at =
      path_ + (name.empty() ? std::string() : ": record " + name);
  if (!fault.empty()) {
    error_ = at + " cannot be written: " + fault;
  } else if (!sink_->writeFault().empty()) {
    error_ = at + " cannot be written: " + sink_->writeFault();
  }
  return ok();
}

bool GridFileWriter::putNumber(const std::string& name, double v) {
  return ready(name) && finish(name, sink_->number(name, v));
}

bool GridFileWriter::putList(const std::string& name,
                             const std::vector<double>& v) {
  return ready(name) && finish(name, sink_->list(name, v));
}

template <class T>
bool GridFileWriter::putGrid(const std::string& name, const arma::Mat<T>& g) {
  if (!ready(name)) return false;
  if (g.is_empty()) return finish(name, "the grid is empty");
  return finish(name, sink_->grids(name, g.memptr(), g.n_rows, g.n_cols, 1,
                                   false));
}

template <class T>
bool GridFileWriter::putStack(const std::string& name,
                              const arma::Cube<T>& s) {
  if (!ready(name)) return false;
  if (s.is_empty()) return finish(name, "the stack of grids is empty");
  return finish(name, sink_->grids(name, s.memptr(), s.n_rows, s.n_cols,
                                   s.n_slices, true));
}

template bool GridFileWriter::putGrid(const std::string&,
                                      const arma::Mat<float>&);
template bool GridFileWriter::putGrid(const std::string&,
                                      const arma::Mat<double>&);
template bool GridFileWriter::putStack(const std::string&,
                                       const arma::Cube<float>&);
template bool GridFileWriter::putStack(const std::string&,
                                       const arma::Cube<double>&);

bool GridFileWriter::putText(const std::string& name, const std::string& s) {
  return ready(name) && finish(name, sink_->text(name, s));
}

bool GridFileWriter::startStep() {
  if (!ready("TIME")) return false;     // the record that comes next
  sink_->separator();
  return finish("", "");
}

bool GridFileWriter::flush() {
  if (!ok()) return false;
  if (!sink_) {
    error_ = "nothing can be written: no file is open";
    return false;
  }
  sink_->flush();
  if (!finish("", "")) return false;
  // The system goes on writing to a file that was removed with its folder,
  // and all of it would be lost at the end of the run
  std::error_code code;
  if (!std::filesystem::exists(path_, code)) {
    return finish("", "the file or its folder no longer exists");
  }
  return true;
}

std::uint64_t GridFileWriter::size() const {
  return sink_ ? sink_->size() : 0;
}

// Maps

namespace {

bool isMapHeader(const std::string& name) {
  for (const char* known :
       {"NX", "NY", "CELLSIDE", "XORIGIN", "YORIGIN", "ROTATION"}) {
    if (name == known) return true;
  }
  return false;
}

/// Compare NX or NY of the header, if it is given, with the grid
bool sizeAgrees(const std::string& path, const GridMap& map,
                const std::string& key, arma::uword n, std::string& error) {
  const auto given = map.header.find(key);
  if (given == map.header.end()) return true;
  const std::string value = key + " = " + numberText(given->second);
  if (given->second != std::floor(given->second)) {
    error = path + ": " + value + " in the header is not a whole number";
    return false;
  }
  if (given->second != static_cast<double>(n)) {
    error = path + ": " + value + " in the header, but the grid " + map.name +
            " has " + std::to_string(n) +
            (key == "NX" ? " numbers in a row" : " rows");
    return false;
  }
  return true;
}

} // namespace

bool readGridMap(const std::string& path, GridMap& map, std::string& error) {
  using Next = GridFileReader::Next;
  GridFileReader reader;
  if (!reader.open(path, error)) return false;

  GridMap found;
  GridRecord record;
  Next next = Next::end;
  while ((next = reader.next(record, error)) == Next::record) {
    const std::string& name = record.name();
    const RecordContents& contents = RecordAccess::of(record);
    if (!found.name.empty()) {
      error = recordFault(contents, "a map file ends after its grid, here " +
                                        found.name);
      return false;
    }
    if (isMapHeader(name)) {
      double v = 0;
      if (!record.number(v, error)) return false;
      if (!std::isfinite(v)) {
        error = recordFault(contents, "is not a finite number");
        return false;
      }
      if (!found.header.emplace(name, v).second) {
        error = recordFault(contents, "occurs twice");
        return false;
      }
      continue;
    }
    if (!record.grid(found.values, error)) return false;
    found.name = name;
    Node bad;
    if (firstNonFinite(found.values, bad)) {
      error = recordFault(
          contents, "the value at node (" + std::to_string(bad.x) + ", " +
                        std::to_string(bad.y) + "), counted from 0, is " +
                        numberText(found.values(bad.x, bad.y)) +
                        ", not a finite number");
      return false;
    }
  }
  if (next == Next::failed) return false;
  if (found.name.empty()) {
    error = path + ": the map file has no grid";
    return false;
  }
  if (!sizeAgrees(path, found, "NX", found.values.n_rows, error) ||
      !sizeAgrees(path, found, "NY", found.values.n_cols, error)) {
    return false;
  }
  map = std::move(found);
  return true;
}

// Results

namespace {

/// The rules for a result file. It is given the records in their order
class ResultCheck {
public:
  /// False, with an error, if the record breaks a rule
  bool add(const GridRecord& record, const RecordContents& contents,
           std::string& error);
  /// The rules that can be tested only when the last part is complete
  bool finish(const std::string& path, std::string& error) const;

private:
  bool endPart(std::string& error) const;
  bool addHeader(const GridRecord& record, const RecordContents& contents,
                 std::string& error);
  bool addTime(const GridRecord& record, const RecordContents& contents,
               std::string& error);
  bool addToPart(const GridRecord& record, const RecordContents& contents,
                 std::string& error);
  bool isSurface(const std::string& name) const {
    return parts_ == 1 ? name == "BATHYMETRY" : isLaterSurface(name);
  }
  static bool isLaterSurface(const std::string& name) {
    return name.rfind("SURFACE_", 0) == 0;
  }
  bool isSediment(const std::string& name) const {
    return sediment_names_.count(name) > 0;
  }

  std::uint64_t parts_ = 0;               // time steps begun
  std::uint64_t taken_over_ = 0;          // parts from an earlier result
  double time_ = 0;                       // of the present part
  std::set<std::string> sediment_names_;  // SED1 to SEDn
  std::set<std::string> names_;           // in the present part
  std::set<std::string> names_before_;    // in the part before it
  bool has_surface_ = false;              // in the present part
  RecordContents time_record_;            // where the part starts, no numbers
  std::uint64_t nx_ = 0, ny_ = 0;         // size of the first grid
};

bool ResultCheck::add(const GridRecord& record,
                      const RecordContents& contents, std::string& error) {
  if (record.name() == "TIME") return addTime(record, contents, error);
  if (!names_.insert(record.name()).second) {
    error = recordFault(contents, "occurs twice in one time step");
    return false;
  }
  return parts_ == 0 ? addHeader(record, contents, error)
                     : addToPart(record, contents, error);
}

bool ResultCheck::addHeader(const GridRecord& record,
                            const RecordContents& contents,
                            std::string& error) {
  if (record.name() == "STEPS_BEFORE") {
    double steps = 0;
    if (!record.number(steps, error)) return false;
    // A result has far fewer than 10^9 steps, and a whole number of that
    // size can be converted without a loss
    if (!(steps >= 0 && steps < 1e9 && steps == std::floor(steps))) {
      error = recordFault(contents, "is not a number of time steps");
      return false;
    }
    taken_over_ = static_cast<std::uint64_t>(steps) + 1;   // initial state
    return true;
  }
  if (record.name() != "SED_DIAMETERS") return isRegular(contents, error);
  std::vector<double> diameters;
  if (!record.list(diameters, error)) return false;
  for (std::size_t i = 1; i <= diameters.size(); ++i) {
    sediment_names_.insert("SED" + std::to_string(i));
  }
  return true;
}

bool ResultCheck::addTime(const GridRecord& record,
                          const RecordContents& contents,
                          std::string& error) {
  double time = 0;
  if (!record.number(time, error)) return false;
  if (!std::isfinite(time)) {
    error = recordFault(contents, "is not a finite number");
    return false;
  }
  if (parts_ == 0) {
    if (sediment_names_.empty()) {
      error = recordFault(contents,
                          "the header before it has no SED_DIAMETERS");
      return false;
    }
  } else {
    if (!endPart(error)) return false;
    if (!(time > time_)) {
      error = recordFault(contents, "the time " + numberText(time) +
                                        " does not come after " +
                                        numberText(time_));
      return false;
    }
  }
  names_before_.swap(names_);
  names_.clear();
  names_.insert(record.name());
  has_surface_ = false;
  time_ = time;
  time_record_.path = contents.path;
  time_record_.name = contents.name;
  time_record_.binary = contents.binary;
  time_record_.place = contents.place;
  ++parts_;
  return true;
}

bool ResultCheck::addToPart(const GridRecord& record,
                            const RecordContents& contents,
                            std::string& error) {
  const std::string& name = record.name();
  if (name == "SEALEVEL") {
    double level = 0;
    return record.number(level, error);
  }
  const bool surface = isSurface(name);
  const bool single_grid = surface || isSediment(name);
  // A text and a single number are no grids, so they have no size to compare
  if (!single_grid && (contents.is_text || contents.count == 1)) return true;
  if (contents.is_text || contents.count == 0 || !contents.misfit.empty() ||
      (single_grid && contents.blocks != 1)) {
    return wrongShape(contents, "one grid", error);
  }
  if (nx_ == 0) {
    nx_ = contents.columns;
    ny_ = contents.rows;
  }
  if (contents.columns != nx_ || contents.rows != ny_) {
    error = recordFault(contents, "holds " + shapeText(contents) +
                                      ", but the first surface has " +
                                      counted(ny_, "row") + " of " +
                                      counted(nx_, "number"));
    return false;
  }
  has_surface_ = has_surface_ || surface;
  return true;
}

bool ResultCheck::endPart(std::string& error) const {
  const auto lacks = [&](const std::string& what) {
    error = recordFault(time_record_, "the time step " + numberText(time_) +
                                          " has no " + what);
    return false;
  };
  if (!has_surface_) return lacks(parts_ == 1 ? "BATHYMETRY" : "SURFACE_...");
  if (names_.count("SEALEVEL") == 0) return lacks("SEALEVEL");
  for (std::size_t i = 1; i <= sediment_names_.size(); ++i) {
    const std::string name = "SED" + std::to_string(i);
    if (names_.count(name) == 0) return lacks(name);
  }
  // The first part is the initial state, and the second may have records
  // that the initial state has not. From the third part on, each part must
  // have at least the records of the one before it. A run that continues an
  // earlier result may have fewer processes, so its first step and the
  // steps taken over are not compared
  if (parts_ <= 2 || parts_ <= taken_over_ + 1) return true;
  for (const std::string& name : names_before_) {
    if (names_.count(name) == 0 && !isLaterSurface(name)) {
      return lacks(name + ", which the step before it has");
    }
  }
  return true;
}

bool ResultCheck::finish(const std::string& path, std::string& error) const {
  if (parts_ == 0) {
    error = path + ": the result has no time step";
    return false;
  }
  return endPart(error);
}

} // namespace

bool checkResultFile(const std::string& path, std::string& error) {
  using Next = GridFileReader::Next;
  const std::unique_ptr<gridfile::Source> source = openSource(path, error);
  if (!source) return false;
  ResultCheck check;
  GridRecord record;
  RecordContents& contents = RecordAccess::of(record);
  Next next = Next::end;
  while ((next = source->next(contents, error)) == Next::record) {
    if (!check.add(record, contents, error)) return false;
  }
  if (next == Next::failed) return false;
  const std::string cut = source->cutOff();
  if (!cut.empty()) {
    error = path + ": the result was cut off after record " +
            record.name() + ": " + cut;
    return false;
  }
  return check.finish(path, error);
}

} // namespace stdsa
