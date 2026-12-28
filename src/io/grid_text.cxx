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
    Grid files in text form (.grid)

    The reader looks at the file through a window that moves on, so a file of
    any size needs little memory. It goes from item to item: names, numbers,
    texts, comments and line ends.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cstring>
#include <limits>

#include "io/grid_file_parts.h"
#include "io/number_format.h"

namespace stdsa::gridfile {

namespace {

// First size of the window. It grows only for a single item that is longer.
// 64 KiB hold several rows of a usual grid and keep the calls of the system
// few
constexpr std::size_t window_size = 65536;

// Numbers in one piece of a long record. 8192 numbers of 8 bytes, 64 KiB, are
// a small part of the memory that a record may take
constexpr std::size_t piece_size = 8192;

bool isBlank(char c) { return c == ' ' || c == '\t'; }

/// Is the word from `from` to `to` equal to `wanted`, in any case?
bool sameWord(const char* from, const char* to, const char* wanted) {
  if (static_cast<std::size_t>(to - from) != std::strlen(wanted)) return false;
  for (; from != to; ++from, ++wanted) {
    const char c = *from >= 'A' && *from <= 'Z'
                       ? static_cast<char>(*from - 'A' + 'a')
                       : *from;
    if (c != *wanted) return false;
  }
  return true;
}

class TextSource : public Source {
public:
  TextSource(File file, const std::string& path)
      : Source(std::move(file), path), window_(window_size + 1) {
    at_ = whole_ = end_ = window_.data();
    *end_ = '\0';
  }

  std::string cutOff() const override {
    if (last_byte_ != '\n') return "the last line has no line end";
    if (blank_line_) {
      return "after it a blank line starts a new time step, but nothing "
             "follows";
    }
    return "";
  }

protected:
  Next read(RecordContents& record, std::string& error) override;

private:
  // Every function that reads an item gives the fault, or an empty string.
  // `record` is null before the first name of the file
  std::string readFirstName();
  std::string readRecord(RecordContents& record);
  std::string readItem(RecordContents* record);
  std::string readNumbers(RecordContents* record);
  std::string readWord(RecordContents* record);
  std::string readText(RecordContents* record);
  std::string wrongWord() const;
  std::string addNumber(double v, RecordContents* record);
  void skipComment();
  void endLine(RecordContents* record);

  void startRecord(RecordContents& record);
  void addPiece(RecordContents& record);
  void endRow(RecordContents& record);
  void endBlock(RecordContents& record);

  /// Read more of the file and keep the bytes from at_ on, which may move.
  /// False if the file has no more
  bool readMore();
  /// Is there something to read at at_?
  bool more() { return at_ != whole_ || readMore(); }
  /// Can a number or a text end before p?
  bool isItemEnd(const char* p) const {
    if (isBlank(*p) || *p == '\n' || *p == '!' || p == end_) return true;
    return *p == '\r' && (p + 1 == end_ || p[1] == '\n');
  }

  // The bytes from at_ to whole_ end with a blank, a tab or a line end, or
  // with the end of the file. So a number or a word that starts there is
  // complete. A '\0' stands at end_ and stops every search
  std::vector<char> window_;
  const char* at_;
  const char* whole_;
  char* end_;
  bool started_ = false;
  bool ended_ = false;
  char last_byte_ = '\0';        // last byte of the file read so far

  std::uint64_t line_ = 1;
  bool line_used_ = false;       // the line has an item or a comment
  bool blank_line_ = false;      // a blank line stands after the last item
  std::string next_name_;        // record that starts at at_; empty if none
  std::uint64_t next_line_ = 0;

  // The record that is read now
  std::uint64_t row_length_ = 0;     // numbers so far in the present row
  std::uint64_t block_rows_ = 0;     // complete rows of the present grid
  std::uint64_t last_row_line_ = 0;  // line of the last complete row
  std::size_t pieces_used_ = 0;
  double* free_ = nullptr;           // place for the next number
  double* piece_end_ = nullptr;
};

bool TextSource::readMore() {
  if (ended_) return false;
  const std::size_t known = static_cast<std::size_t>(whole_ - at_);
  std::size_t kept = static_cast<std::size_t>(end_ - at_);
  std::size_t complete = known;
  do {
    const std::size_t room = window_.size() - 1;      // one for the '\0'
    if (kept == room) {
      std::vector<char> larger(2 * room + 1);         // one item fills it
      std::memcpy(larger.data(), at_, kept);
      window_.swap(larger);
    } else {
      std::memmove(window_.data(), at_, kept);
    }
    at_ = window_.data();
    const std::size_t n = std::fread(window_.data() + kept, 1,
                                     window_.size() - 1 - kept, file_.get());
    kept += n;
    end_ = window_.data() + kept;
    *end_ = '\0';
    if (n == 0) {
      ended_ = true;
      complete = kept;
      break;
    }
    last_byte_ = end_[-1];
    complete = kept;
    while (complete > known && !isBlank(at_[complete - 1]) &&
           at_[complete - 1] != '\n') {
      --complete;
    }
  } while (complete == known);
  whole_ = at_ + complete;
  return complete > known;
}

Source::Next TextSource::read(RecordContents& record, std::string& error) {
  std::string fault;
  std::string name;
  if (!started_) {
    started_ = true;
    fault = readFirstName();
  }
  if (fault.empty() && !next_name_.empty()) {
    name.swap(next_name_);
    record.path = path_;
    record.name = name;
    record.place = next_line_;
    fault = readRecord(record);
  }
  if (fault.empty() && std::ferror(file_.get())) {
    fault = "the file cannot be read: " + systemReason();
  }
  if (!fault.empty()) {
    error = faultAt(path_, false, line_, name, fault);
    return Next::failed;
  }
  return name.empty() ? Next::end : Next::record;
}

std::string TextSource::readFirstName() {
  readMore();
  // Some editors put a mark of 3 bytes before a text in UTF-8
  const char mark[] = "\xEF\xBB\xBF";
  if (std::strncmp(at_, mark, 3) == 0) at_ += 3;
  // After the first word of a binary file stands its version, a small number
  if (std::strncmp(at_, magic, magic_size) == 0 && at_ + magic_size != end_ &&
      static_cast<unsigned char>(at_[magic_size]) < '\t') {
    return "the file holds binary data. A binary file must have a name that "
           "ends in .gridb";
  }
  while (next_name_.empty() && more()) {
    std::string fault = readItem(nullptr);
    if (!fault.empty()) return fault;
  }
  return "";
}

std::string TextSource::readRecord(RecordContents& record) {
  startRecord(record);
  while (next_name_.empty() && more()) {
    std::string fault = readItem(&record);
    if (!fault.empty()) return fault;
  }
  // The last line of the file may have no line end, and a name may follow in
  // the same line
  if (row_length_ > 0) endRow(record);
  if (block_rows_ > 0) endBlock(record);
  return "";
}

std::string TextSource::readItem(RecordContents* record) {
  const char c = *at_;
  if (isBlank(c)) {
    ++at_;
    return "";
  }
  if (c == '\n') {
    ++at_;
    endLine(record);
    return "";
  }
  if (c == '\r' && isItemEnd(at_)) {     // first half of a line end
    ++at_;
    return "";
  }
  line_used_ = true;
  if (c == '!') {
    skipComment();
    return "";
  }
  if (isDigit(c) || c == '-' || c == '.' || c == '+') {
    return readNumbers(record);
  }
  if (isLetter(c)) return readWord(record);
  if (c == '"') return readText(record);
  return wrongWord();
}

/// Read numbers as long as one follows the other
std::string TextSource::readNumbers(RecordContents* record) {
  do {
    double v = 0;
    const char* end = at_;
    const NumberResult result = readNumber(at_, end, v);
    if (result == NumberResult::none) {
      while (!isItemEnd(end)) ++end;
      if (!sameWord(at_, end, "-inf")) return wrongWord();
      v = -std::numeric_limits<double>::infinity();
    } else if (!isItemEnd(end)) {
      return wrongWord();
    } else if (result == NumberResult::too_large) {
      return "the number " + shownWord(std::string(at_, end)) +
             " is too large for 64 bits";
    }
    std::string fault = addNumber(v, record);
    if (!fault.empty()) return fault;
    at_ = end;
    while (*at_ == ' ') ++at_;
  } while (at_ < whole_ && (isDigit(*at_) || *at_ == '-' || *at_ == '.'));
  return "";
}

/// Read a name with its "=", or one of the numbers nan and inf
std::string TextSource::readWord(RecordContents* record) {
  const char* end = at_;
  const char* after = at_;
  for (;;) {
    end = at_;
    while (isNameCharacter(*end)) ++end;
    after = end;
    while (isBlank(*after)) ++after;
    // The "=" may stand further on in the file
    if (after < whole_ || !readMore()) break;
  }
  if (*after == '=') {
    std::string name(at_, end);
    if (name.size() > longest_name) {
      return "the name " + shownWord(name) + " has more than " +
             std::to_string(longest_name) + " characters";
    }
    next_name_ = std::move(name);
    next_line_ = line_;
    blank_line_ = false;
    at_ = after + 1;
    return "";
  }
  double v = 0;
  if (isItemEnd(end) && sameWord(at_, end, "nan")) {
    v = std::numeric_limits<double>::quiet_NaN();
  } else if (isItemEnd(end) && sameWord(at_, end, "inf")) {
    v = std::numeric_limits<double>::infinity();
  } else {
    return wrongWord();
  }
  at_ = end;
  return addNumber(v, record);
}

std::string TextSource::readText(RecordContents* record) {
  if (record == nullptr) return "a text stands before the first name";
  if (record->is_text) return "a second text stands in the record";
  if (record->count > 0) return "a text stands among the numbers";
  // Find the closing quote. A backslash keeps the next character from being
  // one. The text may be longer than the window
  std::size_t length = 1;                    // with the opening quote
  for (;; ++length) {
    while (at_ + length >= whole_ && readMore()) {}
    if (at_ + length >= end_ || at_[length] == '\n') {
      return "the closing quote of the text is missing";
    }
    if (at_[length] == '"') break;
    if (at_[length] == '\\' &&
        (at_[length + 1] == '"' || at_[length + 1] == '\\')) {
      ++length;
    }
  }
  const char* close = at_ + length;
  if (!isItemEnd(close + 1)) {
    return "something stands directly after the closing quote";
  }
  for (const char* p = at_ + 1; p != close; ++p) {
    if (*p == '\\' && (p[1] == '"' || p[1] == '\\')) ++p;
    record->text += *p;
  }
  record->is_text = true;
  blank_line_ = false;
  at_ = close + 1;
  return "";
}

/// What is wrong with the word at at_
std::string TextSource::wrongWord() const {
  const char* end = at_;
  bool control = false;
  bool comma = false;
  while (!isItemEnd(end)) {
    // A text from another kind of computer may have a lone '\r'
    control = control ||
              (static_cast<unsigned char>(*end) < ' ' && *end != '\r');
    comma = comma || *end == ',';
    ++end;
  }
  const std::string word = shownWord(std::string(at_, end));
  if (control) {
    return "the file holds binary data: " + word +
           ". A binary file must have a name that ends in .gridb";
  }
  if (comma && !isLetter(*at_)) {
    return word + " is not a number: the decimal sign is a point, not a "
                  "comma, and blanks separate the numbers";
  }
  return word + " is neither a number nor a name followed by \"=\"";
}

inline std::string TextSource::addNumber(double v, RecordContents* record) {
  if (record == nullptr) return "numbers stand before the first name";
  if (record->is_text) return "a number stands after the text";
  if (row_length_ == 0) {
    if (blank_line_ && block_rows_ > 0) endBlock(*record);
    blank_line_ = false;
  }
  if (free_ == piece_end_) addPiece(*record);
  *free_++ = v;
  ++row_length_;
  ++record->count;
  return "";
}

void TextSource::skipComment() {
  for (;;) {
    const void* found =
        std::memchr(at_, '\n', static_cast<std::size_t>(end_ - at_));
    if (found != nullptr) {
      at_ = static_cast<const char*>(found);     // the line end is an item
      if (whole_ < at_ + 1) whole_ = at_ + 1;
      return;
    }
    at_ = whole_ = end_;                         // nothing of it is needed
    if (!readMore()) return;
  }
}

void TextSource::endLine(RecordContents* record) {
  if (row_length_ > 0) endRow(*record);
  if (!line_used_) blank_line_ = true;
  line_used_ = false;
  ++line_;
}

void TextSource::startRecord(RecordContents& record) {
  record.binary = false;
  record.is_text = false;
  record.text.clear();
  record.blocks = record.rows = record.columns = record.count = 0;
  record.misfit.clear();
  row_length_ = block_rows_ = 0;
  pieces_used_ = 0;
  free_ = piece_end_ = nullptr;
}

/// Make room for more numbers. The pieces of the record before are used again
void TextSource::addPiece(RecordContents& record) {
  if (pieces_used_ == record.pieces.size()) {
    record.pieces.emplace_back(piece_size);
  }
  std::vector<double>& piece = record.pieces[pieces_used_++];
  free_ = piece.data();
  piece_end_ = free_ + piece.size();
}

void TextSource::endRow(RecordContents& record) {
  ++block_rows_;
  if (record.columns == 0) {
    record.columns = row_length_;
  } else if (row_length_ != record.columns && record.misfit.empty()) {
    record.misfit =
        "row " + std::to_string(block_rows_) +
        (record.blocks > 0
             ? " of grid " + std::to_string(record.blocks + 1)
             : std::string()) +
        " has the length " + std::to_string(row_length_) +
        ", but the first row has the length " +
        std::to_string(record.columns);
    record.misfit_line = line_;
  }
  row_length_ = 0;
  last_row_line_ = line_;
}

void TextSource::endBlock(RecordContents& record) {
  ++record.blocks;
  if (record.blocks == 1) {
    record.rows = block_rows_;
  } else if (block_rows_ != record.rows && record.misfit.empty()) {
    record.misfit = "grid " + std::to_string(record.blocks) +
                    " ends after row " + std::to_string(block_rows_) +
                    ", but the first grid has " +
                    std::to_string(record.rows) + " rows";
    record.misfit_line = last_row_line_;
  }
  block_rows_ = 0;
}

class TextSink : public Sink {
public:
  TextSink(File file, std::uint64_t size, ValueSize values)
      : Sink(std::move(file), size), full_(values == ValueSize::bits64) {}

  std::string number(const std::string& name, double v) override {
    return list(name, {v});
  }

  std::string list(const std::string& name,
                   const std::vector<double>& v) override {
    putString(name + (v.empty() ? " =" : " = "));
    putRow(v.data(), v.size());
    sendLines();
    return "";
  }

  std::string grids(const std::string& name, const float* v, arma::uword nx,
                    arma::uword ny, arma::uword nz, bool) override {
    return putGrids(name, v, nx, ny, nz);
  }
  std::string grids(const std::string& name, const double* v, arma::uword nx,
                    arma::uword ny, arma::uword nz, bool) override {
    return putGrids(name, v, nx, ny, nz);
  }

  std::string text(const std::string& name, const std::string& s) override {
    // The reader takes a text up to the end of its line
    if (s.find('\n') != std::string::npos) {
      return "a text file cannot hold a text with a line break";
    }
    std::string line = name + " = \"";
    for (const char c : s) {
      if (c == '"' || c == '\\') line += '\\';
      line += c;
    }
    putString(line + "\"\n");
    sendLines();
    return "";
  }

  void separator() override {
    putString("\n");
    sendLines();
  }

private:
  template <class T>
  std::string putGrids(const std::string& name, const T* v, arma::uword nx,
                       arma::uword ny, arma::uword nz) {
    putString(name + " =\n");
    for (arma::uword iz = 0; iz < nz; ++iz) {
      if (iz > 0) putString("\n");
      for (arma::uword iy = 0; iy < ny; ++iy, v += nx) putRow(v, nx);
    }
    sendLines();
    return "";
  }

  void putString(const std::string& s) {
    if (s.size() > static_cast<std::size_t>(lines_.data() + lines_.size() -
                                            free_)) {
      sendLines();
    }
    if (s.size() > lines_.size()) {
      write(s.data(), s.size());
      return;
    }
    std::memcpy(free_, s.data(), s.size());
    free_ += s.size();
  }

  /// Numbers separated by one blank, and a line end
  template <class T>
  void putRow(const T* v, std::size_t n) {
    const char* full = lines_.data() + lines_.size() - longest_number - 1;
    for (std::size_t i = 0; i < n; ++i) {
      if (free_ > full) sendLines();
      if (i > 0) *free_++ = ' ';
      const double value = static_cast<double>(v[i]);
      free_ = full_ ? writeFullNumber(value, free_)
                    : writeNumber(value, free_);
    }
    putString("\n");
  }

  void sendLines() {
    write(lines_.data(), static_cast<std::size_t>(free_ - lines_.data()));
    free_ = lines_.data();
  }

  bool full_;                      // all digits of 64-bit numbers
  // 64 KiB: large enough to make the calls of the system few, small enough
  // to stay in the fast memory of the processor
  std::vector<char> lines_ = std::vector<char>(65536);
  char* free_ = lines_.data();
};

} // namespace

std::unique_ptr<Source> openText(File file, const std::string& path) {
  return std::make_unique<TextSource>(std::move(file), path);
}

std::unique_ptr<Sink> makeTextSink(File file, std::uint64_t size,
                                   ValueSize values) {
  return std::make_unique<TextSink>(std::move(file), size, values);
}

} // namespace stdsa::gridfile
