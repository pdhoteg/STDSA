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
    Reading grid (keyword = value) files
\*---------------------------------------------------------------------------*/

#include "grid_reader.h"
#include "surface_names.h"
#include "grid_data.h"
#include "gridb.h"

#include <cassert>
#include <cstdlib>
#include <iostream>
#include <sstream>

using namespace std;

namespace stdsa {

//////////////////////////////////// File IO ////////////////////////////////
// Constructor
GridReader::GridReader(const std::filesystem::path path, bool &ok) {
  path_ = path;
  linenum_ = 0;
  eof_ = true;
  nexteof_ = true;
  if (isGridbPath(path_.string())) { // Binary file: read as keyword text
    std::string text, err;
    if (!gridbToText(path_.string(), text, err)) {
      std::cerr << "ERROR: " << err << std::endl;
      ok = false;
      return;
    }
    sstrm_.str(text);
    istrm_ = &sstrm_;
    eof_ = readLine(line_);
    if (!eof_)
      nexteof_ = readLine(nextline_);
    ok = true;
    return;
  }
  fstrm_.open (path_.string(), std::ifstream::in);
  istrm_ = &fstrm_;
  if (istrm_->good()) {
    eof_ = readLine(line_);
    if (!eof_)
      nexteof_ = readLine(nextline_);
  }
  else {
    std::cerr << "ERROR: Attempting to open file '" << path_.string() << "'";
    ok = false;
    return;
  }
  ok = true;
}

// Constructor from keyword text
GridReader::GridReader(const std::filesystem::path path, const std::string& text,
  bool &ok) {
  path_ = path;
  linenum_ = 0;
  sstrm_.str(text);
  istrm_ = &sstrm_;
  eof_ = readLine(line_);
  nexteof_ = true;
  if (!eof_)
    nexteof_ = readLine(nextline_);
  ok = true;
}

// Destructor
GridReader::~GridReader() {
   close();
}

/// Reset to beginning of file
void
GridReader::reset() {
  istrm_->clear();
  istrm_->seekg(0);
  linenum_ = 0;
  line_.clear();
  nextline_.clear();
  eof_ = true;
  nexteof_ = true;
  if (istrm_->good()) {
    eof_ = readLine(line_);
    if (!eof_)
      nexteof_ = readLine(nextline_);
  }
}

/// Close the file
void
GridReader::close() {
  linenum_ = 0;
  path_.clear();
  if (istrm_ == &fstrm_)
    fstrm_.close();
  eof_ = true;
  nexteof_ = true;
  line_.clear();
  nextline_.clear();
}

/// Read the next line from the file, comments and white space stripped.
/// Lines holding only a comment are skipped, so a comment line inside a
/// table does not act as a blank line (a blank line separates layers and
/// groups). Return whether no line was read because the end of the file
/// was reached; a last line without a line break is still read
bool
GridReader::readLine(std::string& line) {
  line.clear();
  bool found = false;
  while (std::getline(*istrm_, line)) {
    size_t ipos = line.find_first_not_of(" \t\r");
    if (ipos == std::string::npos || line[ipos] != '!') {
      found = true;
      break; // Blank line or line with content
    }
    line.clear(); // Comment line: skip it
  }
  trimComment(line);
  trimLead(line);
  trimTrail(line);
  return !found;
}

/// Get next line (or remainder thereof) comments stripped
/// and advance nextline_. Return false iff eof
bool
GridReader::getLine(std::string &line) {
  if (eof_ && line_.empty()) {
    line.clear();
    return false;
  }
  line = line_; // Assign result

  // Shift
  line_ = nextline_;
  eof_ = nexteof_;
  
  // Read next
  nexteof_ = readLine(nextline_);

  linenum_++;

  return true;
}

/// Peek to see whether next word (on this or next line) is a number
bool
GridReader::nextIsNumber() const {
  std::stringstream sstrm;
  std::string word;
  // Check current line
  if (!line_.empty()) {
    sstrm = std::stringstream(line_);
  }
  // Check next line
  else if (!nextline_.empty()) {
    sstrm = std::stringstream(nextline_);
  }
  else {
    return false; // Both lines empty
  }
  sstrm >> word;
  return isNumber(word);
}

/// Peek to see whether current line contains "=" not after quote
bool
GridReader::thisHasEqual() const {
  if (eof_)
    return false;
  size_t iposqt = line_.find('"');
  size_t iposeq = line_.find('=');
  if (iposqt != std::string::npos) { // Has a quote
    return (iposqt > iposeq); // Quote is after equal
  }
  else {  // Does not have quote
    return (iposeq != std::string::npos);
  }
}

/// Peek to see whether next line contains "=" not after quote
bool
GridReader::nextHasEqual() const {
  if (eof_ || nexteof_)
    return false;
  size_t iposqt = nextline_.find('"');
  size_t iposeq = nextline_.find('=');
  if (iposqt != std::string::npos) { // Has a quote
    return (iposqt > iposeq); // Quote is after equal
  }
  else {  // Does not have quote
    return (iposeq != std::string::npos);
  }
}

/// Advance to position after equal sign
bool
GridReader::advanceToEqual(std::string& keyword) {
  keyword.clear();
  std::string dum;
  do {
    // Save original line
    std::string line = line_;

    // Find "="
    size_t ipos = line_.find('=');
    if (ipos == std::string::npos)
      continue; // Not found in this line
    
    // Found '='
    //   Erase line_ up to "="
    line_ = line_.substr(ipos + 1);

    //   Get keyword
    line = line.substr(0, ipos); // Trim trailing '='
    trimLead(line);
    trimTrail(line);
    // BATHYMETRY and SURFACE_<time> both become SURFACE
    keyword = canonicalKeyword(line);

    return true;
  } while (this->getLine(dum));
  
  return false; // No "=" found
}

/// Read a raw model
bool
GridReader::readRawData(GridData& mod) {

  std::vector<std::vector<float>> vecs(1); // Layer of 1 line to read
  int nblines = 0; // Number of blank lines
  // Current index:
  int ix = 0; // Column
  int iy = 0; // Row 
  int iz = 0; // Layer
  int iw = 0; // Group
  // Total count:
  int nx = 1; // Column
  int ny = 1; // Row 
  int nz = 1; // Layer
  int nw = 1; // Group
  // Previous count:
  int nxp = 0; // Column
  int nyp = 0; // Row 
  int nzp = 0; // Layer (group not used)

  std::string line;

  bool done = false;
  while (this->getLine(line)) {
    std::stringstream sstrm(line);
    while (!sstrm.eof()) {
      std::string word;
      sstrm >> word;
      if (word.empty()) { // Blank line
        nblines++;
        break;
      }
      char* end1;
      float val = strtod(word.c_str(), &end1);
      if (strlen(end1) > 0) { // Read a non number
        linenum_--;
        done = true;

        nz = iz + 1;
        nw = iw + 1; // Resize mod

        if (nzp > 0 && nzp != nz) {
          std::cerr << "ERROR: (1) Irregular number of layers in a group" << std::endl;
          return false;
        }
        if (nyp > 0 && nyp != ny) {
          std::cerr << "ERROR: (1) Irregular number of rows in a layer" << std::endl;
          return false;
        }

        break; // Out of both loops
      }
      // Succeeded in reading a number
      if (nblines != 0) {
        // First valid element after blank line(s)
        if (nblines > 2) {
          std::cerr << "ERROR: Too many embedded blank lines" << std::endl;
          return false;
        }
        if (nblines == 2) {
          if (iz > 0) {
            iw++;
            if (nzp > 0 && nzp != nz) {
              std::cerr << "ERROR: (2) Irregular number of layers in a group" << std::endl;
              return false;
            }
            nz = iz + 1; // Resize nz
            nzp = nz;
            iz = 0;

            if (nyp > 0 && nyp != ny) {
              std::cerr << "ERROR: (2) Irregular number of rows in a layer" << std::endl;
              return false;
            }
            nyp = ny;
            ny = iy + 1; // Resize ny
            iy = 0;

            // One more group of layers
            vecs.resize(iw + 1);
          }
        }
        else if (nblines == 1) { // Finished reading layer
          if (iy > 0) {
            iz++;
            if (nyp > 0 && nyp != ny) {
              std::cerr << "ERROR: (3) Irregular number of rows in a layer" << std::endl;
              return false;
            }
            nyp = ny;
            ny = iy + 1; // Resize ny
            iy = 0;
          }
        }
        nblines = 0;
      } // if (nblines != 0)
      vecs.back().push_back(val);

      // Finished reading a value (col)
      nx = ix + 1; // Resize nx
      ix++;
    } // while (!sstrm.eof())
    if (done)
      break;
    if (ix > 0) {  // Finished reading a row
      ny = iy + 1;
      iy++;
      if (nxp > 0 && nxp != nx) {
        std::cerr << "ERROR: Irregular number of elements in a row" << std::endl;
        return false;
      }
      nxp = nx;
      ix = 0;
    }

    if ((eof_ && line.empty()) || thisHasEqual())
      break; // No more valid data

  } // while (this->getLine(line))

  // Reached end of file
  if (line.empty()) {
    nz = iz + 1;
    nw = iw + 1; // Resize mod
    if (nzp > 0 && nzp != nz) {
      std::cerr << "ERROR: (0) Irregular number of layers in a group" << std::endl;
      return false;
    }
    if (nyp > 0 && nyp != ny) {
      std::cerr << "ERROR: (0) Irregular number of rows in a layer" << std::endl;
      return false;
    }
  }
  if (nzp > 0 && nzp != nz) {
    std::cerr << "ERROR: (4) Irregular number of layers in a group" << std::endl;
    return false;
  }
  if (nyp > 0 && nyp != ny) {
    std::cerr << "ERROR: (4) Irregular number of rows in a layer" << std::endl;
    return false;
  }

  Volume vol(nx, ny, nz);
  mod.clear();
  for (const std::vector<float>& vec : vecs) {
    if (vec.size() != nx * ny * nz)
      break;
    int k = 0;
    for (int kz = 0; kz < nz; ++kz) {
      for (int ky = 0; ky < ny; ++ky) {
        for (int kx = 0; kx < nx; ++kx) {
          vol(kx, ky, kz) = vec[k];
          k++;
        }
      }
    }
    mod.push_back(vol);
  }

  return true;
}

/// Read raw strings
bool
GridReader::readRawStrings(std::vector<std::string>& strs) {

  strs.clear();
  std::string line;

  while (this->getLine(line)) {

    std::string word;

    while (!line.empty()) {
      // Locate next non blank
      size_t ipos = line.find_first_not_of(" \t");
      if (ipos == std::string::npos) // All blank (should not happen)
        break; // Not found

      if (line[ipos] == '"') { // Found quote
        line = line.substr(ipos + 1);
        // Find next quote
        ipos = line.find('"');
        if (ipos == std::string::npos) { // Closing quote not found
          std::cerr << "ERROR: Unclosed quote" << std::endl;
          return false;
        }
        word = line.substr(0, ipos); // Target string
        line = line.substr(ipos + 1); // Remaining line after removing word
      }
      else { // Character found but is not quote
        line = line.substr(ipos);
        // Find next blank
        ipos = line.find_first_of(" \t");
        word = line.substr(0, ipos);
        if (ipos == std::string::npos) // line does not contain non blanks
          line.clear();
        else
          line = line.substr(ipos);
  
      }
      strs.push_back(word);

    } // while (!line.empty())

    if (eof_ || nexteof_ || thisHasEqual())
      return true; // No more valid data

  } // this->getLine(line)
  return true;
}

/// Get current line number
int
GridReader::lineNum() const {
  return linenum_;
}

/// Get path
const std::filesystem::path&
GridReader::path() const {
  return path_;
}

/// Get file name
const std::string
GridReader::fileName() const {
  return path_.string();
} 

/// Find all keywords from beginning of file and number of times they occur
///   (no INCLUDE handling)
bool
GridReader::findKeywords(std::vector<std::string>& keywords,
  std::vector<int>& numtimes) {
  std::string keyword;

  this->reset();

  keywords.clear();
  numtimes.clear();

  while (advanceToEqual(keyword)) {
    // Record it
    auto iterator = std::find(keywords.begin(), keywords.end(), keyword);
    if (iterator != keywords.end()) { // Found
      // Calculate the index
      int index = std::distance(keywords.begin(), iterator);
      assert(index < numtimes.size());
      numtimes[index]++;
    }
    else { // Not found
      keywords.push_back(keyword);
      numtimes.push_back(1);
    }
  }
  return true;
}

/// Advance an input stream to just past the '=' sign that follows next
/// occurrence of a keyword
bool
GridReader::seekKeyword(const std::string& keyword) {
  std::string word;
  while (advanceToEqual(word)) {
    if (word == keyword)
      return true;
  }
  return false;
}

/// Read next occurrence of any keyword and its value as model or strings
bool
GridReader::readNextKeyVal(std::string& keyword,
  GridData& model, std::vector<std::string>& svals) {
  svals.clear();
  model.clear();
  int linenum;
  bool ok = advanceToEqual(keyword);
  if (!ok)
    return false;
  if (nextIsNumber())
    ok = readRawData(model);
  else
    ok = readRawStrings(svals);
  return ok;
}

/// Functions not for STDSA (to be use by other programs)
/// Find a given keyword from the current position and read its value
///   (no INCLUDE handling)
bool
GridReader::read(const std::string& keyword, float&  val) {
  GridData mod;
  bool ok = seekKeyword(keyword);
  ok = readRawData(mod);
  ok = convert(mod, val);
  return ok;
}

bool
GridReader::read(const std::string& keyword, Vec&    vec, bool repetitions) {
  GridData mod;
  bool ok = read(keyword, mod, repetitions);
  ok = convert(mod, vec);
  return ok;
}

bool
GridReader::read(const std::string& keyword, Grid&  lay, bool repetitions) {
  GridData mod;
  bool ok = read(keyword, mod, repetitions);
  ok = convert(mod, lay);
  return ok;
}

bool
GridReader::read(const std::string& keyword, Volume& vol, bool repetitions) {
  GridData mod;
  bool ok = read(keyword, mod, repetitions);
  ok = convert(mod, vol);
  return ok;
}

bool
GridReader::read(const std::string& keyword, GridData&  mod, bool repetitions) {
  if (!repetitions) {
    bool ok = seekKeyword(keyword);
    if (!ok) {
      std::cerr << "WARNING: Unable to find keyword '" << keyword << "'" <<
        std::endl;
      return false;
    }
    ok = readRawData(mod);
    if (!ok) {
      std::cerr << "WARNING: Unable to read '" << keyword << "'" <<
        std::endl;
      return false;
    }
    return true;
  }
  int ntimes = 0;
  while (seekKeyword(keyword)) {
    GridData modtoapp;
    bool ok = readRawData(modtoapp);
    if (!ok) {
      std::cerr << "WARNING: Unable to read '" << keyword << "'" <<
        std::endl;
      return false;
    }
    ok = appendData(mod, modtoapp);
    if (!ok) {
      std::cerr << "ERROR: Unable to append '" << keyword << "'" <<
        std::endl;
      return false;
    }
    ntimes++;
  }
  if (ntimes == 0) {
    std::cerr << "WARNING: Unable to find keyword '" << keyword << "'" <<
      std::endl;
    return false;
  }
  return true;
}

////////////////////////////////////////////////////////////////////////////////

/// Trim comment from a line
bool trimComment(std::string& line) {
  // Trim comment, if any
  size_t ipos = line.find('!');
  if (ipos == std::string::npos)
    return false; // No comment
  line = line.substr(0, ipos);
  return true;
}

/// Trim leading white space from a line
bool trimLead(std::string& line) {
  // Trim leading white space
  if (line.empty())
    return false;
  // "\r" included so files with Windows (CRLF) line endings read correctly
  // on macOS/Linux
  size_t ipos = line.find_first_not_of(" \t\r");
  if (ipos == std::string::npos) {
    line.clear();
    return true;
  }
  else if (ipos == 0) {
    return false;
  }
  else {
    line = line.substr(ipos);
    return true;
  }
}

/// Trim trailing white space from a line
bool trimTrail(std::string& line) {
  // Trim trailing white space
  if (line.empty())
    return false;
  // "\r" included so files with Windows (CRLF) line endings read correctly
  // on macOS/Linux; one-character lines such as "5" are kept
  size_t ipos = line.find_last_not_of(" \t\r");
  if (ipos == std::string::npos) {
    line.clear();
    return false;
  }
  else {
    line = line.substr(0, ipos + 1);
    return true;
  }
}

///  Check whether a string is a number
bool isNumber(const std::string& s) {
  char* p; // Pointer to last character interpreted or null
  std::strtod(s.c_str(), &p); // Returns the interpreted number
  return *p == 0;
}

} // namespace stdsa
