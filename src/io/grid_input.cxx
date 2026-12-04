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
    Keyword registry: reads grid files (with INCLUDE) into variables
\*---------------------------------------------------------------------------*/

#include "grid_input.h"
#include "toml_input.h"

#include <algorithm>
#include <cassert>
#include <filesystem>
#include <iostream>

using namespace std;

namespace stdsa {

////////////////////////// GridInput /////////////////////////
///  Constructor
GridInput::GridInput(const string& filepath) {
  error_code ec;
  filesystem::path path{ filepath };

  filesystem::path can_path;
  can_path = filesystem::canonical(path, ec);
  if (ec) { // Input file not found
    if (can_path.empty()) {
      cerr << "ERROR: Input file '" << filepath << "' not found" <<
        endl;
      cerr << "       Path must be relative to current path: '" <<
        filesystem::current_path().string() << "'" << endl;
    }
    else {
      cerr << "ERROR: Unable to locate input file '" <<
        can_path.string() << endl;
    }
    cerr << ec.message() << endl;
    exit(-1);
  }
  // Input file found
  // Handle the environment variable STDSA_RUN_RELATIVE
  size_t len;
  char *value = getenv("STDSA_RUN_RELATIVE");
  len = value == nullptr ? 0 : strlen(value);
  
  run_relative_ = len > 0; // STDSA_RUN_RELATIVE is defined
  // Set the parent path string
  parentstr_ = run_relative_ ?
    filesystem::canonical(path.parent_path(), ec).string() : "";
  assert(!ec);
  if (run_relative_) {
    cerr <<
      "  NOTE: STDSA_RUN_RELATIVE is set. Therefore, relative paths of OUTPUT "
      "and INCLUDE files will be relative to \n"
      "        the directory of the input file: '" <<
      parentstr_ << "'" << endl;
  }
  else {
    cerr <<
      "  NOTE: Relative paths of OUTPUT and INCLUDE files "
      "will be relative to \n"
      "        the current working directory: '" <<
      filesystem::current_path().string() << "'" << endl;
  }

  // Run files are TOML files: they are checked and turned into keyword
  // text, which is then read like a .grid file
  if (!hasExtension(filepath, ".toml")) {
    cerr << "ERROR: Input file '" << filepath << "' is not a .toml file.\n"
      "       STDSA run files are TOML files (see FILE_FORMATS.md)" << endl;
    exit(-1);
  }
  string text, err;
  if (!tomlRunToKeywords(filepath, parentstr_, text, err)) {
    cerr << "ERROR: " << err << endl;
    exit(-1);
  }
  bool ok; // Whether file was opened ok
  GridReader *reader = new GridReader(can_path, text, ok);

  if (!ok) {
    exit(-1);
  }
  else {
    readerstack_.push_back(reader);
    cerr << "Opened file " << can_path << endl;
  }
}

/// Register a variable for later reading
bool
GridInput::registerVariable(const string& keyword, ReReadAction action,
  float& val) {

  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;
  
  // Append it to pointers
  size_t ipos = values_.size();
  values_.push_back(&val);

  // Append it to names
  Variable newvar(keyword, DataType::Value, 0, ipos, action);
  regvars_.push_back(newvar);
  
  return true;
}

bool
GridInput::registerVariable(const string& keyword, ReReadAction action,
  Vec& vector) {

  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = vectors_.size();
  vectors_.push_back(&vector);

  // Append it to names
  Variable newvar(keyword, DataType::Vector, 1, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

bool
GridInput::registerVariable(const string& keyword, ReReadAction action,
  Grid& matrix) {

  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = matrices_.size();
  matrices_.push_back(&matrix);

  // Append it to names
  Variable newvar(keyword, DataType::Grid, 2, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

bool
GridInput::registerVariable(const string& keyword, ReReadAction action,
  Volume& volume) {

  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = volumes_.size();
  volumes_.push_back(&volume);

  // Append it to names
  Variable newvar(keyword, DataType::Volume, 3, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

bool
GridInput::registerVariable(const string& keyword, ReReadAction action,
  Curve& cur) {

  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = curves_.size();
  curves_.push_back(&cur);

  // Append it to names
  Variable newvar(keyword, DataType::Curve, 2, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

bool
GridInput::registerVariable(const string& keyword, ReReadAction action,
  CurveList& vcur) {

  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = vcurves_.size();
  vcurves_.push_back(&vcur);

  // Append it to names
  Variable newvar(keyword, DataType::CurveList, 2, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

bool
GridInput::registerVariable(const std::string& keyword, ReReadAction action,
  TableList& vtab) {
  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = vtables_.size();
  vtables_.push_back(&vtab);

  // Append it to names
  Variable newvar(keyword, DataType::TableList, 2, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

bool
GridInput::registerVariable(const string& keyword, ReReadAction action,
  string& str) {

  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = strings_.size();
  strings_.push_back(&str);

  // Append it to names
  Variable newvar(keyword, DataType::String, 0, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

bool
GridInput::registerVariable(const std::string& keyword, ReReadAction action,
  vector<string>& vstr) {
  // Check if it already exists
  size_t isuf; // Numerical suffix of wildcard
  size_t ind = findRegisteredVariable(keyword, isuf);
  if (ind < regvars_.size()) // Found
    return false;

  // Append it to pointers
  size_t ipos = vstrings_.size();
  vstrings_.push_back(&vstr);

  // Append it to names
  Variable newvar(keyword, DataType::VString, 1, ipos, action);
  regvars_.push_back(newvar);

  return true;
}

/// Unregister variable at position ipos
bool
GridInput::unRegisterVariableAt(size_t ipos) {
  if (ipos >= regvars_.size())
    return false;
  regvars_.erase(regvars_.begin() + ipos);
  return true;
}

///  Return the name of a registered variable
string
GridInput::registeredVariableNameAt(size_t ipos) {
  if (ipos >= regvars_.size())
    return "";
  return regvars_[ipos].name;
}

/// Return the number of registered variables
size_t
GridInput::numRegisteredVariables() {
  return regvars_.size();
}

/// Read all registered variables from the file
/// Optionally stop if a registered variable recurs
/// Set more if the file is still open (more data to read)
bool
GridInput::read(size_t &ipos_halting, bool &more, HaltFunctionPointer haltfunc) {
  ipos_halting = (size_t)(-1); // Set to missing
  more = false;

  assert(!readerstack_.empty());
  if (readerstack_.back()->lineNum() != 0)
    cerr << "  Resuming read " << readerstack_.back()->fileName() << endl; //back().string() << endl;
  else
    cerr << "  Starting read " << readerstack_.back()->fileName() << endl; //back().string() << endl;

  size_t numkeys = 0; // Number of keywords found

  bool newinclude = false; // Whether a new INCLUDE directive was found
  do { // while(newinclude)
    GridReader *reader = readerstack_.back();

    std::string keyword;
    std::vector<std::string> strs;
    GridData model;
    bool ok = false;
    newinclude = false;
    while (reader->advanceToEqual(keyword)) {
      // Found new keyword
      // Handle INCLUDE
      newinclude = false;
      if (keyword == "INCLUDE") {
        if (reader->nextIsNumber()) {
          cerr << "ERROR: INCLUDE directive not followed by file name" << endl;
          exit(-1);
        }
        ok = reader->readRawStrings(strs);
        if (strs.empty()) { // Should not happen
          cerr << "ERROR: Unable to read INCLUDE filename" << endl;
          exit(-1);
        }
        if (strs.size() > 1) {
          cerr << "ERROR: Multiple strings for INCLUDE filename"
            " or missing quotes" << endl;
          exit(-1);
        }
        string incname = strs.front();
        bool ok_include = openInclude(incname);
        if (!ok_include) {
          exit(-1);
        }
        newinclude = true;

        more = true;
        break; // Break out of advanceToEqual(...) loop
      } // if (keyword == "INCLUDE")

      numkeys++;
      cerr << "  '" << keyword << "'";
      size_t isuf; // Numerical suffix of wildcard if any (e.g. SEDn, n is isuf)
      iposvar_ = findRegisteredVariable(keyword, isuf);
      ipos_halting = iposvar_; // Assign in case of halting (ignored otherwise)
      if (iposvar_ < regvars_.size()) { // Found registered keyword
        if (regvars_[iposvar_].numoccurr > 0) { // Occurred before
          switch (regvars_[iposvar_].rereadaction) {
          case ReReadAction::Ignore: // Do not read (keep first)
            cerr << " Ignoring recurrence of '" << regvars_[iposvar_].name <<
              "'";
            // Unregister the variable
            ok = unRegisterVariableAt(iposvar_);
            iposvar_ = (size_t)(-1); // iposvar_ no longer valid
            continue; // Break out of the word loop
          case ReReadAction::Overwrite: // Delete and reread (keep last)
            cerr << " Overreading '" << regvars_[iposvar_].name << "'";
            clearDataAt(iposvar_);
            break; // Continue reading
          case ReReadAction::OverHalt: // Halt reading
            cerr << " Overreading and pausing '" << regvars_[iposvar_].name << "'";
            more = true;
            clearDataAt(iposvar_);
            break; // Continue reading
          case ReReadAction::Append: // Increase highest dimension
            cerr << " Appending '" << regvars_[iposvar_].name << "'";
            break; // Continue reading
          case ReReadAction::AppHalt: // Halt reading
            cerr << " Appending and pausing '" << regvars_[iposvar_].name << "'";
            more = true;
            break;
          case ReReadAction::OverLast: // Overwrite last element (below)
            break; // Continue reading
          case ReReadAction::Error: // Error
            cerr << "  ERROR: Variable '" << regvars_[iposvar_].name <<
              "' not allowed to appear more than once in group" << endl;
            return false; // Error
          }
        }  // if (regvars_[iposvar_].numoccurr > 0) // Occurred before
        cerr << " Reading" << endl;

        regvars_[iposvar_].numoccurr++;
      } // if (iposvar_ < regvars_.size()) { // Found registered keyword
      else { // Keyword not registered
        cerr << " Keyword not recognized, skipping" << endl;
        continue;
      }

      // Read the data
      bool append = (regvars_[iposvar_].rereadaction == ReReadAction::Append) ||
                    (regvars_[iposvar_].rereadaction == ReReadAction::AppHalt) ||
                    (regvars_[iposvar_].rereadaction == ReReadAction::OverLast);
      bool halt = (regvars_[iposvar_].rereadaction == ReReadAction::OverHalt) ||
                  (regvars_[iposvar_].rereadaction == ReReadAction::AppHalt);

      bool layerdone = false;
      if (halt && ipos_halting != (size_t)(-1)) {
        ipos_halting = iposvar_;
        ok = haltfunc(*this, ipos_halting, model, layerdone); // haltfunc defined in geolib
      }

      if (reader->nextIsNumber()) {
        ok = reader->readRawData(model);
        size_t iposdim = isuf - 1; // Missing value if isuf == 0
        if (regvars_[iposvar_].rereadaction == ReReadAction::OverLast)
          iposdim = highDimAt(iposvar_) - 1; // Last element of highest dimension
        appendToVariableAt(iposvar_, model, append, iposdim);
      }
      else {
        ok = reader->readRawStrings(strs);
        size_t iposdim = isuf - 1; // Missing value if isuf == 0
        appendToVariableAt(iposvar_, strs, append, iposdim);
      }

      if (layerdone) {
        more = true;
        return true; // Layer done. Return with all files still open.
      }

    } // while (advanceToEqual(istr, keyword, linenum))

    // Reached end of this file or just opened new include
    if (!newinclude) {
      cerr << "Leaving file '" << readerstack_.back()->fileName() << endl; //.back().string() << endl;
      // parentstr_ stays the main input file's folder, so relative
      // INCLUDE, OUTFILE and POSTPROCESS paths do not depend on includes
      delete readerstack_.back();
      readerstack_.pop_back(); //incstack_.pop();
      if (readerstack_.empty())
        return false; // End of all reading
      else
        newinclude = true; // Continue previous file
    }
  } while (newinclude);
  
  more = false; // Indicates there is no more to read
  return true; // No error
}

/// Utilities that work on uncommented lines:

/// Extract next keyword, return whether successful DEPRECATED
bool // static
GridInput::extractNextKeyword(string& line, string& keyword, size_t& numextracted) {
  numextracted = 0;
  keyword.clear();
  size_t iposeq = line.find('='); // First '=' (keywords hold none)
  if (iposeq == string::npos) // Not found "="
    return false;
  keyword = line.substr(0, iposeq); // Get until "="
  // Trim right (blanks after key, if any)
  keyword.erase(keyword.find_last_not_of(" ") + 1);
  // Trim left (blanks before key, if any)
  size_t iposbl = keyword.find_last_of(" ");
  if (iposbl < keyword.size()) // Not found "="
    keyword.erase(0, iposbl+1);
  line.erase(0, iposeq + 1);
  numextracted += iposeq + 1;
  if (keyword.empty())
    return false;
  return true;
}

/// Extract next float, return whether successful
bool // static
GridInput::extractNextFloat(string& line, float& val, size_t& numextracted) {
  numextracted = 0;
  size_t sz;
  try {
    // stof throws an invalid_argument if no conversion performed
    val = stof(line, &sz); // If *sz is '\0' it succeeded
  }
  catch (const invalid_argument&) {
    return false;
  }
  line.erase(0, sz);
  numextracted += sz;
  return true;
}

/// Extract next string in quotes, return whether successful
bool // static
GridInput::extractNextString(string& line, string& str, size_t& numextracted) {
  numextracted = 0;
  str.clear();
  // First quote
  size_t iposqt = line.find('"'); // Position of first quote
  if (iposqt == string::npos) // Not found first "'"
    return false;
  line.erase(0, iposqt+1); // Erase until after first "'"
  numextracted += iposqt + 1;
  // Next quote
  iposqt = line.find('"'); // Position of next quote
  if (iposqt == string::npos) // Not found "'"
    return false; // No closing quote
  str = line.substr(0, iposqt); // Get until before next "'"
  line.erase(0, iposqt + 1); // Erase extracted
  numextracted += iposqt + 1;
  if (str.empty())
    return false;
  return true;
}

/// Convert a file path string to an absolute file path string using
/// the parent path string, if any. Return false if error.
bool // static
GridInput::relPath(string& filestr, const string& parentstr) {
  filesystem::path path(filestr);
  if (path.empty())
    return false; // Error
  if (path.is_absolute())
    return true; // Already absolute
  if (parentstr.empty()) { // No parent string, use current directory
    filestr = filesystem::weakly_canonical(path).string();
    return true;
  }
  else {
    filesystem::path parentpath(parentstr);
    path = parentpath / path;
    filestr = path.string();
  }
  return true;
}

/// Copy variable value from namefm to nameto
/// Both must be in same type group (only Value)
bool
GridInput::copyVariable(const std::string namefm, const std::string nameto) {
  size_t isuf; // Unused
  size_t iposfm = findRegisteredVariable(namefm, isuf);
  size_t iposto = findRegisteredVariable(nameto, isuf);
  assert(regvars_[iposfm].dtype == regvars_[iposfm].dtype);
  size_t iposgpfm = regvars_[iposfm].ipos;
  size_t iposgpto = regvars_[iposto].ipos;
  switch (regvars_[iposfm].dtype) {
    case DataType::Value:
      *(values_[iposgpto]) = *(values_[iposgpfm]);
    break;
    default:
    return false;
  }
  return true;
}

/// Retrieve the parent directory of the currently opne input or include file
const string&
GridInput::parentString() {
  return parentstr_;
}

/// Open include file
bool
GridInput::openInclude(const string& incname) {
  // Fix path if relative
  string fullname = incname;
  relPath(fullname, parentString());

  filesystem::path path{ fullname };
  error_code ec;
  filesystem::path can_path; // Canonical path of the include file
  can_path = filesystem::canonical(path, ec);
  if (ec) {
    if (can_path.empty()) {
      cerr << "ERROR: Include file '" << incname << "' not found" << endl;
      if (run_relative_) {
        cerr << "       Path must be either absolute or relative to\n"
          "       the directory of the input file: '" << parentString() <<
          "'" << endl;
      }
      else {
        cerr << "       Path must be either absolute or relative to\n"
          "       the current path: '" << filesystem::current_path().string()
          << "'" << endl;
      }
    }
    else {
      cerr << "Unable to locate include file '" << can_path.string() << endl;
    }
    cerr << ec.message() << endl;
    return false;
  }
  // Check if already included
  bool found = false;
  for (std::vector<GridReader*>::iterator itr = readerstack_.begin();
       itr < readerstack_.end(); itr++) {
    if ((*itr)->path() == can_path) {
      found = true;
      break;
    }
  }
  if (found) { // Already included
    cerr << "ERROR: Include file '" << can_path.string() <<
      "' produces a circular nested inclusion" << endl;
    return false;
  }
  else { // OK
    cerr << "Reading include file '" << can_path.string() << "'" << endl;
    bool ok;
    GridReader *reader = new GridReader(can_path, ok);
    if (!ok) {
      cerr << "ERROR: Unable to open include file '" << can_path.string() <<
        "'" << endl;
      return false;
    }
    else {
      readerstack_.push_back(reader);
      return true;
    }
  }

  return true;
}

/// Find the position of a registered variable in regvars_ by name
/// And return numerical suffix of wildcard
size_t
GridInput::findRegisteredVariable(const string& name, size_t &isuf) {
  isuf = 0; // Numerical suffix of wildcard
  for (size_t ipos = 0; ipos < regvars_.size(); ipos++) {
    if (regvars_[ipos].iswild) {
      if (matchWild(name, regvars_[ipos].name, isuf))
        return ipos;
      // name might also have a wildcard
      if (name == regvars_[ipos].name)
        return ipos;
    }
    else {
      if (name == regvars_[ipos].name)
        return ipos;
    }
  }
  return regvars_.size();
}

/// Set or append numerical data in model to variable at ipos
/// "Set" means replace all elements
/// "Append" means set (overwrite) last (back) element
bool
GridInput::appendToVariableAt(size_t ipos, const GridData& mod, bool append,
  size_t iposdim) {
  // ipos: position of variable in type group
  // mod: Model to insert or append
  // append: if false, overwrite entire variable; if true, append
  //   (or insert at given iposdim)
  // iposdim: works only if >0 and append is true: insert at given iposdim
  //   value of highest dim
  const Variable& var = regvars_[ipos];
  size_t iposptr = var.ipos; // Position in corresponding list of pointers

  int irank;
  int nx, ny, nz, nw; // Dimensions of read variable
  int iranku;
  int nxu, nyu, nzu, nwu; // Dimensions of existing variable
  float val; // Float, 0
  Vec vec; // Float, 1
  Grid lay; // Float, 2
  Volume vol; // Float , 3
  Curve cur;
  CurveList vcur;
  TableList vtab;
  bool ok = false;

  irank = rankUsed(mod, nx, ny, nz, nw);
  if (irank > var.rank) {
    std::cerr << "ERROR: Attempting to append model of higher rank than"
      " variable" << std::endl;
    return false;
  }

  switch (var.dtype) {
    case DataType::Value:
      // Single value, ignore newlines, always overwrite
      ok = convert(mod, val);
      if (!ok) {
        std::cerr << "ERROR (0): Incompatible dimensions assigning values"
          " to " << var.name << std::endl;
        return false;
      }
      *(values_[iposptr]) = val;
    break;
    case DataType::Vector:
      if (append) { // Append
        ok = convert(mod, val);
        if (!ok) {
          std::cerr << "ERROR (1): Incompatible dimensions appending values"
            " to " << var.name << std::endl;
          return false;
        }
        if (iposdim != (size_t)(-1)) {
          if (iposdim >= highDimAt(ipos))
            resizeHighDimAt(ipos, iposdim + 1);
          (*(vectors_[iposptr]))(iposdim) = val;
        }
        else {
          vectors_[iposptr]->back() = val;
        }
      }
      else { // Overwrite
        ok = convert(mod, vec);
        if (!ok) {
          std::cerr << "ERROR (2): Incompatible dimensions assigning values"
            " to " << var.name << std::endl;
          return false;
        }
        *(vectors_[iposptr]) = vec;
      }
    break;
    case DataType::Grid:
      if (var.numoccurr <= 1)
        matrices_[iposptr]->resize(nx, 0);
      if (append) { // Append
        ok = convert(mod, vec); // Convert input to vector
        if (!ok) {
          std::cerr << "ERROR (3): Incompatible dimensions appending values"
            " to " << var.name << std::endl;
          return false;
        }
        if (iposdim != (size_t)(-1)) {
          if (iposdim >= highDimAt(ipos))
            resizeHighDimAt(ipos, iposdim + 1);
          matrices_[iposptr]->col(iposdim) = vec;
        }
        else {
          incrementHighDim(*matrices_[iposptr]); //*#*#
          matrices_[iposptr]->col(matrices_[iposptr]->n_cols - 1) = vec;
        }
      }
      else {
        ok = convert(mod, lay); // Convert input to layer
        if (!ok) {
          std::cerr << "ERROR (4): Incompatible dimensions assigning values"
            " to " << var.name << std::endl;
          return false;
        }
        *(matrices_[iposptr]) = lay;
      }
    break;
    case DataType::Volume:
      if (var.numoccurr == 1)
        volumes_[iposptr]->resize(nx, ny, 1); //*#*#
      if (append) {
        ok = convert(mod, lay);
        if (!ok) {
          std::cerr << "ERROR (5): Incompatible dimensions appending values"
            " to " << var.name << std::endl;
          return false;
        }
        if (iposdim != (size_t)(-1)) { // Resize
          if (iposdim >= highDimAt(ipos))
            resizeHighDimAt(ipos, iposdim + 1);
          if (size(lay) != size(volumes_[iposptr]->slice(iposdim))) {
            std::cerr << "ERROR (6): Incompatible dimensions assigning values"
              " to " << var.name << std::endl;
            return false;
          }
          volumes_[iposptr]->slice(iposdim) = lay;
        }
        else { // Append
          incrementHighDim(*volumes_[iposptr]); // Increment slices //*#*#
          volumes_[iposptr]->slice(volumes_[iposptr]->n_slices - 1) = lay;
        }
      }
      else { // Replace entire volume
        ok = convert(mod, vol); // Convert input to volume
        if (!ok) {
          std::cerr << "ERROR (7): Incompatible dimensions assigning values"
            " to " << var.name << std::endl;
          return false;
        }
        *(volumes_[iposptr]) = vol;
      }
    break;
    case DataType::Curve:
      if (append) { // Append
        std::cerr << "ERROR: Cannot append curve"
          " to " << var.name << std::endl;
        return false;
      }
      else { // Overwrite
        ok = convert(mod, cur);
        if (!ok) {
          std::cerr << "ERROR (8): Incompatible dimensions assigning values"
            " to " << var.name << std::endl;
          return false;
        }
        *(curves_[iposptr]) = cur;
      }
    break;
    case DataType::CurveList:
      if (append) {
        ok = convert(mod, cur);
        if (!ok) {
          std::cerr << "ERROR (9): Incompatible dimensions appending values"
            " to " << var.name << std::endl;
          return false;
        }
        if (iposdim != (size_t)(-1)) {
          if (iposdim >= highDimAt(ipos))
            resizeHighDimAt(ipos, iposdim + 1);
          (*vcurves_[iposptr])[iposdim] = cur;
        }
        else {
          vcurves_[iposptr]->back() = cur;
        }
      }
      else {
        ok = convert(mod, vcur); // Convert input to VCurve
        if (!ok) {
          std::cerr << "ERROR (10): Incompatible dimensions assigning values"
            " to " << var.name << std::endl;
          return false;
        }
        *(vcurves_[iposptr]) = vcur;
      }
    break;
    case DataType::TableList:
      if (append) {
        ok = convert(mod, lay);
        if (!ok) {
          std::cerr << "ERROR (11): Incompatible dimensions appending values"
            " to " << var.name << std::endl;
          return false;
        }
        if (iposdim != (size_t)(-1)) {
          if (iposdim >= highDimAt(ipos))
            resizeHighDimAt(ipos, iposdim + 1);
          (*vtables_[iposptr])[iposdim] = lay;
        }
        else {
          vtables_[iposptr]->back() = lay;
        }
      }
      else {
        ok = convert(mod, vtab); // Convert input to volume
        if (!ok) {
          std::cerr << "ERROR (12): Incompatible dimensions assigning values"
            " to " << var.name << std::endl;
          return false;
        }
        *(vtables_[iposptr]) = vtab;
      }
    break;
    default:
      // STring, VString:
      std::cerr << "ERROR: Attempting to append string to numerical variable"
      << std::endl;
    return false; // Attempt to append numbers to a string variable

  } // switch (var.dtype)

  return ok;
}

/// Set or append string data in strings to variable at ipos
bool
GridInput::appendToVariableAt(size_t ipos,
  const std::vector<std::string>& strings, bool append, size_t iposdim) {
  // iposdim not used
  const Variable& var = regvars_[ipos];
  size_t iposptr = var.ipos; // Position in corresponding list of pointers
  size_t strsize;
  switch (var.dtype) {
  case DataType::String:
    if (strings.empty())
      return false;
    if (strings.size() > 1) {
      std::cerr << "ERROR: Attempt to read multiple strings into"
        " single-string variable" << std::endl;
      return false;
    }
    // Index in strings_ (not in regvars_)
    *(strings_[iposptr]) = strings.front();
    break;
  case DataType::VString:
      if (strings.empty())
        return false;
      *(vstrings_[iposptr]) = strings;
      break;
  default:
    std::cerr << "ERROR: Attempting to append variable to string"
      << std::endl;
    return false; // Attempt to append numbers to a string variable
  }

  return true;
}

/// Increment the highest dimension of variable at ipos
/// and reset occurrences
bool
GridInput::incrementHighDimAt(size_t ipos) {
  if (ipos >= regvars_.size())
    return false;

  int nx, ny, nz; // Number of elements in each dimension

  switch (regvars_[ipos].dtype) {
    case DataType::Value:
      return false; // Unable to increase
    break;
    case DataType::Vector:
      return false; // Unable to increase
    break;
    case DataType::Grid:
      nx = matrices_[regvars_[ipos].ipos]->n_rows;
      ny = matrices_[regvars_[ipos].ipos]->n_cols;
      matrices_[regvars_[ipos].ipos]->resize(nx, ny + 1);
    break;
    case DataType::Volume:
      nx = volumes_[regvars_[ipos].ipos]->n_rows;
      ny = volumes_[regvars_[ipos].ipos]->n_cols;
      nz = volumes_[regvars_[ipos].ipos]->n_slices;
      volumes_[regvars_[ipos].ipos]->resize(nx, ny, nz + 1);
    break;
    case DataType::Curve:
      return false; // Unable to increase
    break;
    case DataType::CurveList:
      vcurves_[regvars_[ipos].ipos]->resize(vcurves_[regvars_[ipos].ipos]->size() + 1);
    break;
    case DataType::TableList:
      vtables_[regvars_[ipos].ipos]->resize(vtables_[regvars_[ipos].ipos]->size() + 1);
    break;
    default:
      // String, VString
      return false; // Error, invalid data type
  }

  return true;
}

/// Resize the highest dimension of variable at ipos to num
/// and reset occurrences
bool
GridInput::resizeHighDimAt(size_t ipos, size_t num) {
  if (ipos >= regvars_.size())
    return false; // Error, invalid ipos

  int nx, ny; // Number of elements in each dimension

  switch (regvars_[ipos].dtype) {
    case DataType::Value:
      return false; // Unable to resize
    break;
    case DataType::Vector:
      vectors_[regvars_[ipos].ipos]->resize(num);
    break;
    case DataType::Grid:
      nx = matrices_[regvars_[ipos].ipos]->n_rows;
      matrices_[regvars_[ipos].ipos]->resize(nx, num);
    break;
    case DataType::Volume:
      nx = volumes_[regvars_[ipos].ipos]->n_rows;
      ny = volumes_[regvars_[ipos].ipos]->n_cols;
      volumes_[regvars_[ipos].ipos]->resize(nx, ny, num);
    break;
    case DataType::Curve:
      return false; // Unable to resize
    break;
    case DataType::CurveList:
      vcurves_[regvars_[ipos].ipos]->resize(num);
    break;
    case DataType::TableList:
      vtables_[regvars_[ipos].ipos]->resize(num);
    break;
    default:
      // String, VString
      return false; // Error, invalid data type
  }

  return true;
}

/// Increment the highest dimension of variable keyword
/// and reset occurrences
bool
GridInput::incrementHighDimAt(const string& keyword) {
  size_t isuf;
  return incrementHighDimAt(findRegisteredVariable(keyword, isuf));
}

/// Resize the highest dimension of variable keyword to num
/// and reset occurrences
bool
GridInput::resizeHighDimAt(const string& keyword, size_t num) {
  size_t isuf;
  return resizeHighDimAt(findRegisteredVariable(keyword, isuf), num);
}

/// Get highest dimension of a property
size_t
GridInput::highDimAt(size_t ipos) {
  if (ipos >= regvars_.size())
    return (size_t)(-1); // Error

  const Variable& var = regvars_[ipos];
  size_t iposptr = var.ipos; // Position in corresponding list of pointers
  switch (var.dtype) {
    case DataType::Value:
      return 1;
    break;
    case DataType::Vector:
      return vectors_[iposptr]->n_rows;
    break;
    case DataType::Grid:
      return matrices_[iposptr]->n_cols;
    break;
    case DataType::Volume:
      return volumes_[iposptr]->n_slices;
    break;
    case DataType::Curve:
      return 1;
    break;
    case DataType::CurveList:
      return vcurves_[iposptr]->size();
    break;
    case DataType::TableList:
      return vtables_[iposptr]->size();
    break;
    case DataType::String:
      return 1;
    break;
    case DataType::VString:
      return vstrings_[iposptr]->size();
    break;
    default:
      return (size_t)(-1); // Error, invalid data type
  }
  return (size_t)(-1); // Error
}

/// Get highest dimension of a property
size_t
GridInput::highDimAt(const string& keyword) {
  size_t isuf;
  return highDimAt(findRegisteredVariable(keyword, isuf));
}

/// Clear data and number of occurrences of variable at ipos
bool
GridInput::clearDataAt(size_t ipos) {
  if (ipos >= regvars_.size())
    return false;

  switch (regvars_[ipos].dtype) {
    case DataType::Value:
      *(values_[regvars_[ipos].ipos]) = 0;
    break;
    case DataType::Vector:
      vectors_[regvars_[ipos].ipos]->clear();
    break;
    case DataType::Grid:
      matrices_[regvars_[ipos].ipos]->clear();
    break;
    case DataType::Volume:
      volumes_[regvars_[ipos].ipos]->clear();
    break;
    case DataType::Curve:
      curves_[regvars_[ipos].ipos]->clear();
    break;
    case DataType::CurveList:
      vcurves_[regvars_[ipos].ipos]->clear();
    break;
    case DataType::TableList:
      vtables_[regvars_[ipos].ipos]->clear();
    break;
    case DataType::String:
      strings_[regvars_[ipos].ipos]->clear();
    break;
    case DataType::VString:
      vstrings_[regvars_[ipos].ipos]->clear();
    break;
    default:
      return false; // Error, invalid data type
  }

  return true;
}

/// Clear data and number of occurrences of variable keyword
bool
GridInput::clearDataAt(const string& keyword) {
  size_t isuf; // Numerical suffix of wildcard
  return clearDataAt(findRegisteredVariable(keyword, isuf));
}

/// Number of occurrences of a variable
size_t
GridInput::numOccurrAt(size_t ipos) {
  return regvars_[ipos].numoccurr;
}

/// Number of occurrences of a variable
size_t
GridInput::numOccurrAt(const string& keyword) {
  size_t isuf;
  
  return numOccurrAt(findRegisteredVariable(keyword, isuf));
}

/// Clear all data vectors and number of occurrences
bool
GridInput::clearData() {
  /// Regisered variable names and references

  for (float* fp : values_)
    *fp = 0;

  for (Vec* vec : vectors_)
    vec->clear();

  for (Grid* mat : matrices_)
    mat->clear();

  for (Volume* vol : volumes_)
    vol->clear();

  for (string* str : strings_)
    str->clear();

  return true;
}

/// Check whether a string is a valid name
/// (alphanumeric or "_", not starting with digit)
bool // static
GridInput::isValidName(const string& test) {
  if (test.empty())
    return false;
  if (!isalpha(test.front()) && test.front() != '_')
    return false;
  for (const char& c : test) {
    if (!isalnum(c) && c!='_')
      return false;
  }
  return true;
}

/// Check whether a string is a valid wildcard name
/// (alphanumeric or "_", not starting with digit and containing "*" or "#")
bool // static
GridInput::isValidWildName(const string& test) {
  if (test.empty())
    return false; // Empty
  if (!isalpha(test.front()) && test.front() != '_' && test.front() != '*')
    return false; // Invalid first character
  bool has_wild = false; // Whether it has a wildcard
  for (const char& c : test) {
    if (!isalnum(c) && c != '_' && c != '*' && c != '#')
      return false;
    if (c == '*' || c == '#') {
      if (has_wild)
        return false; // Has more than one wild card
      has_wild = true;
    }
  }
  return has_wild;
}

/// Check match between strings, with wildcards
/// (Single occurrence of "*" for any or "#" for digits)
bool // static
GridInput::matchWild(const string& test, const string& wild, size_t &isuf) {
  // test: IN string to test, e.g. "SED2"
  // wild: IN string to check against, e.g. "SED#"
  // isuf: OU numerical suffix if found, e.g. 2; if not found: 0

  size_t ipos_ast = wild.find('*');
  size_t ipos_num = wild.find('#');
  isuf = 0;
  
  if (ipos_ast != string::npos && ipos_num != string::npos)
    return false; // Error: Contains both "*" and "#"
  
  if (ipos_ast == string::npos && ipos_num == string::npos)
    return wild == test; // Contains neither, check directly
  
  if (ipos_ast != string::npos) { // Asterisk only
    bool ends_match = wild.substr(0, ipos_ast) == test.substr(0, ipos_ast) &&
      wild.substr(ipos_ast + 1) ==
      test.substr(test.size() - (wild.size() - ipos_ast + 1));
    return ends_match;
  }

  if (ipos_num != string::npos) { // Num only
    bool ends_match = wild.substr(0, ipos_num) == test.substr(0, ipos_num) &&
      wild.substr(ipos_num + 1) ==
      test.substr(test.size() - (wild.size() - ipos_num) + 1);
    if (!ends_match)
      return false;
    string num =
      test.substr(ipos_num, test.size() - (wild.size() - ipos_num + 1));
    // Must have at least one digit
    if (num.empty())
      return false;
    for (const char& c : num) {
      if (!isdigit(c))
        return false;
    }
    // Read the digits
    if (!num.empty())
      isuf = stoi(num);

    return true;
  }

  return false; // Prevent compiler warning
}

} // namespace stdsa
