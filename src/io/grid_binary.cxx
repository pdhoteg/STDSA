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
    Grid files in binary form (.gridb)

    All numbers are little-endian on every computer. The version gives the
    size of the values: 32 bits in version 1, 64 bits in version 2. All else
    is the same in both. The file starts with SEDGRIDB and the version (4 bytes). A record is a
    kind (1 byte), the length of its name (2 bytes), the name and the data.
    The kind 0 separates time steps: a record with an empty name and no
    data, so three zero bytes.
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <cstring>
#include <limits>

#include "core/number_text.h"
#include "io/grid_file_parts.h"

namespace stdsa::gridfile {

namespace {

// Kinds of record, from the table in FILE_FORMATS.md, "Binary results"
enum Kind : unsigned char {
  kind_separator = 0,
  kind_number = 1,
  kind_list = 2,
  kind_grid = 3,
  kind_stack = 4,
  kind_text = 7,
};
constexpr unsigned char last_known_kind = 10;   // 5, 6, 8 to 10: not supported

constexpr std::uint32_t version_32 = 1;   // values of 32 bits
constexpr std::uint32_t version_64 = 2;   // values of 64 bits
constexpr std::size_t start_size = magic_size + sizeof(std::uint32_t);

/// Whole number of N bytes, the lowest byte first
template <std::size_t N>
std::uint32_t unpackWhole(const unsigned char* b) {
  std::uint32_t v = 0;
  for (std::size_t i = N; i-- > 0;) v = v << 8 | b[i];   // 8 bits in a byte
  return v;
}

template <std::size_t N>
void packWhole(std::uint64_t v, unsigned char* b) {
  for (std::size_t i = 0; i < N; ++i) {
    b[i] = static_cast<unsigned char>(v >> (8 * i));     // 8 bits in a byte
  }
}

class BinarySource : public Source {
public:
  BinarySource(File file, const std::string& path, std::uint64_t size,
               ValueSize values)
      : Source(std::move(file), path),
        size_(size),
        at_(start_size),
        value_size_(values == ValueSize::bits64 ? sizeof(double)
                                                : sizeof(float)) {}

  std::string cutOff() const override {
    if (!step_started_) return "";
    return "after it a new time step starts, but nothing follows";
  }

protected:
  Next read(RecordContents& record, std::string& error) override;

private:
  /// Read n bytes, if the file still has them
  bool take(void* to, std::uint64_t n);
  template <std::size_t N>
  bool takeWhole(std::uint32_t& v) {
    unsigned char bytes[N];
    if (!take(bytes, N)) return false;
    v = unpackWhole<N>(bytes);
    return true;
  }
  std::string takeName(RecordContents& record);
  std::string takeData(unsigned char kind, RecordContents& record);
  std::string takeNumbers(RecordContents& record, std::uint64_t columns,
                          std::uint64_t rows, std::uint64_t blocks);
  std::string takeSeparator();
  std::string endsInside(const RecordContents& record) const;
  std::string endsInside(const std::string& part) const;

  std::uint64_t size_;             // of the whole file
  std::uint64_t at_;               // next byte to read
  std::size_t value_size_;         // bytes of a value
  bool step_started_ = false;      // a separator follows the last record
};

bool BinarySource::take(void* to, std::uint64_t n) {
  if (n > size_ - at_) return false;
  if (std::fread(to, 1, n, file_.get()) != n) return false;
  at_ += n;
  return true;
}

std::string BinarySource::endsInside(const RecordContents& record) const {
  return endsInside(record.name.empty() ? "the name of a record"
                                        : "record " + record.name);
}

std::string BinarySource::endsInside(const std::string& part) const {
  if (std::ferror(file_.get())) {
    return "the file cannot be read: " + systemReason();
  }
  return "the file ends inside " + part;
}

Source::Next BinarySource::read(RecordContents& record, std::string& error) {
  unsigned char kind = kind_separator;
  std::uint64_t start = at_;
  for (;;) {
    if (at_ == size_) return Next::end;
    start = at_;
    if (!take(&kind, 1)) {
      error = faultAt(path_, true, at_, "", "the file cannot be read");
      return Next::failed;
    }
    if (kind != kind_separator) break;
    const std::string fault = takeSeparator();
    if (!fault.empty()) {
      error = faultAt(path_, true, start, "", fault);
      return Next::failed;
    }
    step_started_ = true;       // several in a row have the effect of one
  }
  step_started_ = false;

  record.path = path_;
  record.name.clear();
  record.binary = true;
  record.value_size = value_size_;
  record.place = start;
  record.is_text = false;
  record.text.clear();
  record.blocks = record.rows = record.columns = record.count = 0;
  record.misfit.clear();

  std::string fault = takeName(record);
  if (fault.empty()) fault = takeData(kind, record);
  if (fault.empty()) return Next::record;
  error = faultAt(path_, true, start, record.name, fault);
  return Next::failed;
}

/// The rest of a separator, after its kind
std::string BinarySource::takeSeparator() {
  std::uint32_t length = 0;
  if (!takeWhole<2>(length)) {                              // uint16
    return endsInside(std::string("a separator"));
  }
  if (length == 0) return "";
  return "a separator (kind 0) has a name of " + std::to_string(length) +
         " characters, but it must have none";
}

std::string BinarySource::takeName(RecordContents& record) {
  std::uint32_t length = 0;
  if (!takeWhole<2>(length)) return endsInside(record);
  if (length == 0 || length > longest_name) {
    return "a name of " + std::to_string(length) +
           " characters is not allowed, 1 to " +
           std::to_string(longest_name) + " are";
  }
  std::string name(length, ' ');
  if (!take(&name[0], length)) return endsInside(record);
  if (!isValidName(name)) return shownWord(name) + " is not a name";
  record.name = name;
  return "";
}

std::string BinarySource::takeData(unsigned char kind,
                                   RecordContents& record) {
  std::uint32_t nx = 1, ny = 1, nz = 1;
  switch (kind) {
    case kind_number:
      return takeNumbers(record, 1, 1, 1);
    case kind_list:
      if (!takeWhole<4>(nx)) return endsInside(record);   // 4 bytes: uint32
      return nx == 0 ? "" : takeNumbers(record, nx, 1, 1);
    case kind_stack: {
      // How the numbers were once laid out in memory. Their order in the
      // file is the same in both cases
      unsigned char as_column = 0;
      if (!take(&as_column, 1)) return endsInside(record);
      if (as_column > 1) {
        return "the as-column byte is " + std::to_string(as_column) +
               ", 0 or 1 is expected";
      }
      [[fallthrough]];
    }
    case kind_grid:
      // 4 bytes: uint32
      if (!takeWhole<4>(nx) || !takeWhole<4>(ny)) return endsInside(record);
      if (kind == kind_stack && !takeWhole<4>(nz)) return endsInside(record);
      if (nx == 0 || ny == 0 || nz == 0) return "a grid has the size 0";
      return takeNumbers(record, nx, ny, nz);
    case kind_text: {
      std::uint32_t length = 0;
      if (!takeWhole<4>(length)) return endsInside(record);   // uint32
      if (length > size_ - at_) return endsInside(record);
      record.is_text = true;
      record.text.resize(length);
      return take(&record.text[0], length) ? "" : endsInside(record);
    }
    default:
      return "the kind " + std::to_string(kind) +
             (kind <= last_known_kind ? " is no longer supported"
                                      : " is not known");
  }
}

std::string BinarySource::takeNumbers(RecordContents& record,
                                      std::uint64_t columns,
                                      std::uint64_t rows,
                                      std::uint64_t blocks) {
  // Compare with the rest of the file before any memory is taken. Dividing
  // the rest, instead of multiplying the sizes, cannot overflow
  const std::uint64_t rest = (size_ - at_) / value_size_;
  if (columns > rest / rows / blocks) {
    return endsInside(record) + ": its size is " + std::to_string(columns) +
           " x " + std::to_string(rows) + " x " + std::to_string(blocks) +
           " numbers, but only " + std::to_string(rest) + " can follow";
  }
  record.count = columns * rows * blocks;
  record.columns = columns;
  record.rows = rows;
  record.blocks = blocks;
  const std::uint64_t bytes = record.count * value_size_;
  if (record.packed.size() < bytes) {
    // Give the old memory back first, so that both do not exist together
    std::vector<unsigned char>().swap(record.packed);
    record.packed.resize(bytes);
  }
  return take(record.packed.data(), bytes) ? "" : endsInside(record);
}

class BinarySink : public Sink {
public:
  BinarySink(File file, std::uint64_t size, bool with_start,
             ValueSize values)
      : Sink(std::move(file), size), full_(values == ValueSize::bits64) {
    if (!with_start) return;
    write(magic, magic_size);
    putWhole<sizeof version_32>(full_ ? version_64 : version_32);
  }

  std::string number(const std::string& name, double v) override {
    if (!fits(v)) return tooLarge(v);
    begin(kind_number, name);
    putValues(&v, 1);
    return "";
  }

  std::string list(const std::string& name,
                   const std::vector<double>& v) override {
    if (v.size() > largest_size) return "the list is too long";
    for (const double value : v) {
      if (!fits(value)) return tooLarge(value);
    }
    begin(kind_list, name);
    putWhole<4>(static_cast<std::uint32_t>(v.size()));      // uint32
    putValues(v.data(), v.size());
    return "";
  }

  std::string grids(const std::string& name, const float* v, arma::uword nx,
                    arma::uword ny, arma::uword nz, bool stack) override {
    return putGrids(name, v, nx, ny, nz, stack);
  }

  std::string grids(const std::string& name, const double* v, arma::uword nx,
                    arma::uword ny, arma::uword nz, bool stack) override {
    // Look at all values first, so that no part of a record is written
    const arma::uword n = full_ ? 0 : nx * ny * nz;     // 64 bits hold all
    for (arma::uword i = 0; i < n; ++i) {
      if (!fits(v[i])) return tooLarge(v[i]);
    }
    return putGrids(name, v, nx, ny, nz, stack);
  }

  std::string text(const std::string& name, const std::string& s) override {
    if (s.size() > largest_size) return "the text is too long";
    begin(kind_text, name);
    putWhole<4>(static_cast<std::uint32_t>(s.size()));      // uint32
    write(s.data(), s.size());
    return "";
  }

  void separator() override {
    begin(kind_separator, "");
  }

private:
  static constexpr std::uint32_t largest_size =
      std::numeric_limits<std::uint32_t>::max();

  bool fits(double v) const {
    return full_ || !std::isfinite(v) || std::isfinite(static_cast<float>(v));
  }
  static std::string tooLarge(double v) {
    return "the number " + numberText(v) + " is too large for 32 bits";
  }

  template <std::size_t N>
  void putWhole(std::uint32_t v) {
    unsigned char bytes[N];
    packWhole<N>(v, bytes);
    write(bytes, N);
  }

  void begin(Kind kind, const std::string& name) {
    write(&kind, 1);
    putWhole<2>(static_cast<std::uint32_t>(name.size()));   // uint16
    write(name.data(), name.size());
  }

  template <class T>
  void putValues(const T* v, std::size_t n) {
    if (full_) {
      putValuesAs<double, std::uint64_t>(v, n);
    } else {
      putValuesAs<float, std::uint32_t>(v, n);
    }
  }

  /// Values stored as the type Stored, whose bits fit in the type Bits
  template <class Stored, class Bits, class T>
  void putValuesAs(const T* v, std::size_t n) {
    constexpr std::size_t bytes = sizeof(Stored);
    static_assert(bytes == sizeof(Bits));
    while (n > 0) {
      const std::size_t part = std::min(n, block_.size() / bytes);
      for (std::size_t i = 0; i < part; ++i) {
        const Stored value = static_cast<Stored>(v[i]);
        Bits bits;
        std::memcpy(&bits, &value, bytes);
        packWhole<bytes>(bits, block_.data() + bytes * i);
      }
      write(block_.data(), part * bytes);
      v += part;
      n -= part;
    }
  }

  template <class T>
  std::string putGrids(const std::string& name, const T* v, arma::uword nx,
                       arma::uword ny, arma::uword nz, bool stack) {
    if (nx > largest_size || ny > largest_size || nz > largest_size) {
      return "a side of the grid has too many nodes";
    }
    begin(stack ? kind_stack : kind_grid, name);
    if (stack) putWhole<1>(0);                              // as-column
    putWhole<4>(static_cast<std::uint32_t>(nx));            // uint32
    putWhole<4>(static_cast<std::uint32_t>(ny));
    if (stack) putWhole<4>(static_cast<std::uint32_t>(nz));
    putValues(v, static_cast<std::size_t>(nx) * ny * nz);
    return "";
  }

  bool full_;                      // values of 64 bits
  // 64 KiB: large enough to make the calls of the system few, small enough
  // to stay in the fast memory of the processor
  std::vector<unsigned char> block_ = std::vector<unsigned char>(65536);
};

} // namespace

bool checkBinaryStart(std::FILE* file, const std::string& path,
                      ValueSize& values, std::string& error) {
  unsigned char start[start_size];
  const std::size_t n = std::fread(start, 1, start_size, file);
  if (std::memcmp(start, magic, std::min(n, magic_size)) != 0) {
    error = path + ": byte 0: the file does not start with " +
            std::string(magic) +
            ", so it is no binary grid file. A text file must have a name "
            "that ends in .grid";
    return false;
  }
  if (n < start_size) {
    error = path + ": byte " + std::to_string(n) +
            ": the file ends inside its first " + std::to_string(start_size) +
            " bytes";
    return false;
  }
  const std::uint32_t found = unpackWhole<4>(start + magic_size);   // uint32
  if (found != version_32 && found != version_64) {
    error = path + ": byte " + std::to_string(magic_size) +
            ": the binary form has version " + std::to_string(found) +
            ", only the versions " + std::to_string(version_32) + " and " +
            std::to_string(version_64) + " can be read";
    return false;
  }
  values = found == version_64 ? ValueSize::bits64 : ValueSize::bits32;
  return true;
}

std::unique_ptr<Source> openBinary(File file, const std::string& path,
                                   std::uint64_t size, std::string& error) {
  ValueSize values = ValueSize::bits32;
  if (!checkBinaryStart(file.get(), path, values, error)) return nullptr;
  return std::make_unique<BinarySource>(std::move(file), path, size, values);
}

std::unique_ptr<Sink> makeBinarySink(File file, std::uint64_t size,
                                     bool with_start, ValueSize values) {
  return std::make_unique<BinarySink>(std::move(file), size, with_start,
                                      values);
}

} // namespace stdsa::gridfile
