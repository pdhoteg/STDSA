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
    A small TOML reader (the part of TOML used by STDSA input)

    Supported: comments (#), bare and quoted keys, strings ("..." with
    escapes, '...' literal), numbers (integer and decimal, with exponent and
    '_' separators), booleans, arrays (also over several lines), inline
    tables {k = v, ...}, tables [name] and arrays of tables [[name]].
    Not supported (an error is reported): dotted keys and table names,
    dates and times, multi-line strings, inf and nan.

    Numbers keep their text (without '_'), so they are converted by the
    same routine as numbers in .grid files and give the same float values.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <utility>
#include <vector>

namespace stdsa {
namespace toml {

struct Value {
  enum class Kind { String, Number, Bool, Array, Table };
  Kind kind = Kind::Table;
  std::string text; // String contents, number text, "true" or "false"
  std::vector<Value> items; // Array elements
  std::vector<std::pair<std::string, Value>> fields; // Table, in file order
  bool tableArray = false; // Array made by [[name]] headers
  std::string file; // File the value was read from
  int line = 0; // Line of the value (of the key for tables)

  bool isString() const { return kind == Kind::String; }
  bool isNumber() const { return kind == Kind::Number; }
  bool isBool() const { return kind == Kind::Bool; }
  bool isArray() const { return kind == Kind::Array; }
  bool isTable() const { return kind == Kind::Table; }
  /// Field of a table, nullptr if absent
  const Value* find(const std::string& key) const;
  Value* find(const std::string& key);
  /// "file:line" for messages
  std::string where() const;
  /// Kind name for messages
  std::string kindName() const;
};

/// Read a TOML file into a table. On error return false and set err.
bool parseFile(const std::string& path, Value& root, std::string& err);
/// Read TOML text (name is used in messages)
bool parseText(const std::string& text, const std::string& name,
  Value& root, std::string& err);

} // namespace toml
} // namespace stdsa
