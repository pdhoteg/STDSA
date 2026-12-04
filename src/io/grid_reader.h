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

#pragma once

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include "../core/types.h"

namespace stdsa {

///////////////////////////////// File IO /////////////////////////////////
class GridReader {
public:
  // Constructor
  GridReader(const std::filesystem::path path, bool &ok);
  /// Constructor reading keyword text made in memory (from a .toml file);
  /// path is the file the text was made from (used in messages)
  GridReader(const std::filesystem::path path, const std::string& text,
    bool &ok);
  // Destructor
  ~GridReader();
  /// Reset to beginning of file
  void reset();
  /// Close the file
  void close();
  /// Get next line (or remainder thereof) comments stripped
  /// and advance nextline_. Return false iff eof
  bool getLine(std::string &line);
  /// Peek to see whether next word (on this or next line) is a number
  bool nextIsNumber() const;
  /// Peek to see whether current line contains "=" not after quote
  bool thisHasEqual() const;
  /// Peek to see whether next line contains "=" not after quote
  bool nextHasEqual() const;
  /// Advance to position after equal sign
  bool advanceToEqual(std::string& keyword);
  /// Read a raw model
  bool readRawData(GridData& mod);
  /// Read raw strings
  bool readRawStrings(std::vector<std::string>& strs);
  /// Get current line number
  int lineNum() const;
  /// Get path
  const std::filesystem::path& path() const;
  /// Get file name
  const std::string fileName() const; 

  /// Find all keywords from beginning of file and number of times they occur
  ///   (no INCLUDE handling)
  bool findKeywords(std::vector<std::string>& keywords,
    std::vector<int>& numtimes);
  /// Advance an input stream to just past the '=' sign that follows next
  /// occurrence of a keyword
  bool seekKeyword(const std::string& keyword);
  /// Read next occurrence of any keyword and its value as model or strings
  bool readNextKeyVal(std::string& keyword,
    GridData& model, std::vector<std::string>& svals);

  /// Functions not for STDSA (to be use by other programs)
  /// Find a given keyword from the current position and read its value
  ///   (no INCLUDE handling)
  bool read(const std::string& keyword, float&  val);
  bool read(const std::string& keyword, Vec&    vec, bool repetitions = true);
  bool read(const std::string& keyword, Grid&  lay, bool repetitions = true);
  bool read(const std::string& keyword, Volume& vol, bool repetitions = true);
  bool read(const std::string& keyword, GridData&  mod, bool repetitions = true);

protected:
  std::filesystem::path path_;
  std::ifstream fstrm_; // Input file stream
  std::istringstream sstrm_; // Or keyword text made in memory
  std::istream* istrm_ = &fstrm_; // The one in use
  std::string line_; // Line of remainder thereof
  bool eof_; // Whether line_ is absent due to end of file
  std::string nextline_; // Next line
  bool nexteof_; // Whether nextline_ is absent due to end of file
  int linenum_; // Last linenumber (of completed getLine())
  /// Read next line, skipping comment-only lines; return whether eof
  bool readLine(std::string& line);
};

/// Auxiliary functions for reading ///
/// Trim comment from a line
bool trimComment(std::string& line);
/// Trim leading white space from a line
bool trimLead(std::string& line);
/// Trim trailing white space from a line
bool trimTrail(std::string& line);

/// Check whether a string is a number
bool isNumber(const std::string& s);

} // namespace stdsa
