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
    A small TOML reader (see toml.h)
\*---------------------------------------------------------------------------*/

#include "toml.h"

#include <cctype>
#include <fstream>
#include <sstream>

namespace stdsa {
namespace toml {

const Value* Value::find(const std::string& key) const {
  for (const auto& f : fields)
    if (f.first == key)
      return &f.second;
  return nullptr;
}

Value* Value::find(const std::string& key) {
  for (auto& f : fields)
    if (f.first == key)
      return &f.second;
  return nullptr;
}

std::string Value::where() const {
  return file + ":" + std::to_string(line);
}

std::string Value::kindName() const {
  switch (kind) {
  case Kind::String: return "a string";
  case Kind::Number: return "a number";
  case Kind::Bool: return "true/false";
  case Kind::Array: return "an array";
  case Kind::Table: return "a table";
  }
  return "?";
}

namespace {

class Parser {
public:
  Parser(const std::string& text, const std::string& name)
    : s_(text), name_(name) {}

  bool parse(Value& root, std::string& err) {
    root = Value();
    root.kind = Value::Kind::Table;
    root.file = name_;
    root.line = 1;
    Value* current = &root;
    while (true) {
      skipBlankAndComments();
      if (atEnd())
        break;
      if (peek() == '[') {
        bool isArray = pos_ + 1 < s_.size() && s_[pos_ + 1] == '[';
        pos_ += isArray ? 2 : 1;
        skipSpaces();
        int hline = line_;
        std::string name;
        if (!parseKey(name, err))
          return false;
        skipSpaces();
        if (peek() == '.')
          return fail("dotted table names are not supported", err);
        if (isArray) {
          if (!expect(']', err) || !expect(']', err))
            return false;
        }
        else if (!expect(']', err))
          return false;
        if (!endOfLine(err))
          return false;
        Value* existing = root.find(name);
        if (isArray) {
          if (existing && !(existing->isArray() && existing->tableArray))
            return fail("'" + name + "' defined twice", err);
          if (!existing) {
            Value arr;
            arr.kind = Value::Kind::Array;
            arr.tableArray = true;
            arr.file = name_;
            arr.line = hline;
            root.fields.emplace_back(name, arr);
            existing = &root.fields.back().second;
          }
          Value tab;
          tab.kind = Value::Kind::Table;
          tab.file = name_;
          tab.line = hline;
          existing->items.push_back(tab);
          current = &existing->items.back();
        }
        else {
          if (existing)
            return fail("table [" + name + "] defined twice", err);
          Value tab;
          tab.kind = Value::Kind::Table;
          tab.file = name_;
          tab.line = hline;
          root.fields.emplace_back(name, tab);
          current = &root.fields.back().second;
        }
        continue;
      }
      // key = value
      int kline = line_;
      std::string key;
      if (!parseKey(key, err))
        return false;
      skipSpaces();
      if (peek() == '.')
        return fail("dotted keys are not supported", err);
      if (!expect('=', err))
        return false;
      skipSpaces();
      Value val;
      if (!parseValue(val, err))
        return false;
      if (!endOfLine(err))
        return false;
      if (current->find(key)) {
        line_ = kline;
        return fail("key '" + key + "' defined twice", err);
      }
      current->fields.emplace_back(key, val);
    }
    return true;
  }

private:
  const std::string& s_;
  std::string name_;
  size_t pos_ = 0;
  int line_ = 1;

  bool atEnd() const { return pos_ >= s_.size(); }
  char peek() const { return atEnd() ? '\0' : s_[pos_]; }

  bool fail(const std::string& msg, std::string& err) const {
    err = name_ + ":" + std::to_string(line_) + ": " + msg;
    return false;
  }

  bool expect(char c, std::string& err) {
    if (peek() != c)
      return fail(std::string("expected '") + c + "'", err);
    pos_++;
    return true;
  }

  void skipSpaces() {
    while (!atEnd() && (peek() == ' ' || peek() == '\t'))
      pos_++;
  }

  void skipComment() {
    if (peek() == '#')
      while (!atEnd() && peek() != '\n')
        pos_++;
  }

  // Skip spaces, comments, line ends
  void skipBlankAndComments() {
    while (!atEnd()) {
      char c = peek();
      if (c == ' ' || c == '\t' || c == '\r')
        pos_++;
      else if (c == '\n') {
        pos_++;
        line_++;
      }
      else if (c == '#')
        skipComment();
      else
        break;
    }
  }

  // After a key/value or header: spaces, optional comment, line end
  bool endOfLine(std::string& err) {
    skipSpaces();
    skipComment();
    if (peek() == '\r')
      pos_++;
    if (atEnd())
      return true;
    if (peek() != '\n')
      return fail("unexpected text after value", err);
    pos_++;
    line_++;
    return true;
  }

  bool parseKey(std::string& key, std::string& err) {
    key.clear();
    char c = peek();
    if (c == '"' || c == '\'') {
      Value v;
      if (!parseString(v, err))
        return false;
      key = v.text;
      return true;
    }
    while (!atEnd() && (std::isalnum((unsigned char)peek()) ||
      peek() == '_' || peek() == '-'))
      key += s_[pos_++];
    if (key.empty())
      return fail("key expected", err);
    return true;
  }

  bool parseString(Value& v, std::string& err) {
    v.kind = Value::Kind::String;
    v.file = name_;
    v.line = line_;
    char q = peek();
    pos_++;
    if (pos_ + 1 < s_.size() && s_[pos_] == q && s_[pos_ + 1] == q)
      return fail("multi-line strings are not supported", err);
    std::string out;
    while (true) {
      if (atEnd() || peek() == '\n')
        return fail("string not closed", err);
      char c = s_[pos_++];
      if (c == q)
        break;
      if (c == '\\' && q == '"') {
        if (atEnd())
          return fail("string not closed", err);
        char e = s_[pos_++];
        switch (e) {
        case 'n': out += '\n'; break;
        case 't': out += '\t'; break;
        case 'r': out += '\r'; break;
        case '"': out += '"'; break;
        case '\\': out += '\\'; break;
        default:
          return fail(std::string("unsupported escape '\\") + e + "'", err);
        }
      }
      else
        out += c;
    }
    v.text = out;
    return true;
  }

  bool parseNumber(Value& v, std::string& err) {
    v.kind = Value::Kind::Number;
    v.file = name_;
    v.line = line_;
    std::string t;
    size_t start = pos_;
    if (peek() == '+' || peek() == '-')
      t += s_[pos_++];
    bool digits = false, point = false, exp = false;
    while (!atEnd()) {
      char c = peek();
      if (std::isdigit((unsigned char)c)) {
        digits = true;
        t += c;
      }
      else if (c == '_' && digits)
        ;
      else if (c == '.' && !point && !exp) {
        point = true;
        t += c;
      }
      else if ((c == 'e' || c == 'E') && digits && !exp) {
        exp = true;
        t += c;
        if (pos_ + 1 < s_.size() && (s_[pos_ + 1] == '+' || s_[pos_ + 1] == '-'))
          t += s_[++pos_];
      }
      else
        break;
      pos_++;
    }
    if (!digits) {
      pos_ = start;
      return fail("value expected (number, string, true/false, array "
        "or {table})", err);
    }
    if (!atEnd() && (std::isalpha((unsigned char)peek()) || peek() == ':'))
      return fail("dates, times, inf and nan are not supported", err);
    v.text = t;
    return true;
  }

  bool parseValue(Value& v, std::string& err) {
    char c = peek();
    if (c == '"' || c == '\'')
      return parseString(v, err);
    if (c == '[')
      return parseArray(v, err);
    if (c == '{')
      return parseInlineTable(v, err);
    if (s_.compare(pos_, 4, "true") == 0 || s_.compare(pos_, 5, "false") == 0) {
      v.kind = Value::Kind::Bool;
      v.file = name_;
      v.line = line_;
      v.text = s_.compare(pos_, 4, "true") == 0 ? "true" : "false";
      pos_ += v.text.size();
      return true;
    }
    return parseNumber(v, err);
  }

  bool parseArray(Value& v, std::string& err) {
    v.kind = Value::Kind::Array;
    v.file = name_;
    v.line = line_;
    pos_++; // [
    while (true) {
      skipBlankAndComments();
      if (peek() == ']') {
        pos_++;
        return true;
      }
      if (atEnd())
        return fail("array not closed", err);
      Value item;
      if (!parseValue(item, err))
        return false;
      v.items.push_back(item);
      skipBlankAndComments();
      if (peek() == ',') {
        pos_++;
        continue;
      }
      if (peek() == ']') {
        pos_++;
        return true;
      }
      return fail("',' or ']' expected in array", err);
    }
  }

  bool parseInlineTable(Value& v, std::string& err) {
    v.kind = Value::Kind::Table;
    v.file = name_;
    v.line = line_;
    pos_++; // {
    skipSpaces();
    if (peek() == '}') {
      pos_++;
      return true;
    }
    while (true) {
      skipSpaces();
      std::string key;
      if (!parseKey(key, err))
        return false;
      skipSpaces();
      if (peek() == '.')
        return fail("dotted keys are not supported", err);
      if (!expect('=', err))
        return false;
      skipSpaces();
      Value item;
      if (!parseValue(item, err))
        return false;
      if (v.find(key))
        return fail("key '" + key + "' defined twice", err);
      v.fields.emplace_back(key, item);
      skipSpaces();
      if (peek() == ',') {
        pos_++;
        continue;
      }
      if (peek() == '}') {
        pos_++;
        return true;
      }
      return fail("',' or '}' expected in inline table", err);
    }
  }
};

} // namespace

bool parseText(const std::string& text, const std::string& name,
  Value& root, std::string& err) {
  Parser p(text, name);
  return p.parse(root, err);
}

bool parseFile(const std::string& path, Value& root, std::string& err) {
  std::ifstream in(path, std::ios::binary);
  if (!in.good()) {
    err = "unable to open '" + path + "'";
    return false;
  }
  std::stringstream ss;
  ss << in.rdbuf();
  return parseText(ss.str(), path, root, err);
}

} // namespace toml
} // namespace stdsa
