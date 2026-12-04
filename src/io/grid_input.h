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

#pragma once

#include <string>
#include <vector>
#include "grid_reader.h"
#include "grid_data.h"

namespace stdsa {

// Data type of elements. Each has a specific type and rank.
// See definition of values_, vectors_, etc. at bottom of this file
enum class DataType { Value, Vector, Grid, Volume,
  Curve, CurveList, TableList, String, VString };
// Action to take when keyword is encountered more than once
enum class ReReadAction {
  Ignore,     // Ignore all new values and continue
  Overwrite,  // Overwrite whole property
  OverHalt,   // Overwrite whole property and halt
  OverLast,   // Overwrite last element of highest dimension
  Append,     // Append element of highest dimension
  AppHalt,    // Append and halt
  Error       // End with error
};

/// A class for input grid files
class GridInput {
public:
  ///  Constructor
  GridInput(const std::string &filepath);
  
  // REGISTERED VARIABLES
  /// Register a variable for later reading
  bool registerVariable(const std::string& keyword, ReReadAction action,
    float &val);
  bool registerVariable(const std::string& keyword, ReReadAction action,
    Vec &vector);
  bool registerVariable(const std::string& keyword, ReReadAction action,
    Grid &matrix);
  bool registerVariable(const std::string& keyword, ReReadAction action,
    Volume &volume);
  // DataType::Model not used
  bool registerVariable(const std::string& keyword, ReReadAction action,
    Curve& cur);
  bool registerVariable(const std::string& keyword, ReReadAction action,
    CurveList& vcur);
  bool registerVariable(const std::string& keyword, ReReadAction action,
    TableList& vtab);
  bool registerVariable(const std::string& keyword, ReReadAction action,
    std::string& str);
  bool registerVariable(const std::string& keyword, ReReadAction action,
    std::vector<std::string>& strs);
  /// Unregister variable at position ipos
  bool unRegisterVariableAt(size_t ipos);
  ///  Return the name of a registered variable
  std::string registeredVariableNameAt(size_t ipos);
  /// Return the number of registered variables
  size_t numRegisteredVariables();

  /// Definition of pointer to callback function to be called when halting read
  /// The main task of this function is to modify dimensions of some variables
  /// when a variable is read more than once
  typedef bool (*HaltFunctionPointer) (GridInput& gridinput, int ipos_halting,
    GridData &mod, bool &layerdone);

  /// Read all registered variables from the file
  /// Optionally stop if a registered variable recurs
  /// Set more if the file is still open (more data to read)
  bool read(size_t &ipos_halting, bool &more, HaltFunctionPointer haltfunc);

  /// Increment the highest dimension of variable at ipos
  /// and reset occurrences
  bool incrementHighDimAt(size_t ipos);
  /// Resize the highest dimension of variable at ipos to num
  /// and reset occurrences
  bool resizeHighDimAt(size_t ipos, size_t num);
  /// Increment the highest dimension of variable keyword
  /// and reset occurrences
  bool incrementHighDimAt(const std::string& keyword);
  /// Resize the highest dimension of variable keyword to num
  /// and reset occurrences
  bool resizeHighDimAt(const std::string& keyword, size_t num);

  /// Get highest dimension of a property
  size_t highDimAt(size_t ipos);
  /// Get highest dimension of a property
  size_t highDimAt(const std::string& keyword);

  /// Clear data and number of occurrences of variable at ipos
  bool clearDataAt(size_t ipos);
  /// Clear data and number of occurrences of variable keyword
  bool clearDataAt(const std::string& keyword);

  /// Number of occurrences of a variable
  size_t numOccurrAt(size_t ipos);
  /// Number of occurrences of a variable
  size_t numOccurrAt(const std::string& keyword);

  /// Clear all data in registered variables and number of occurrences
  bool clearData();

  /// Check whether a string is a valid name
  /// (alphanumeric or "_", not starting with digit)
  static bool isValidName(const std::string& test);

  /// Check whether a string is a valid wildcard name
  /// (alphanumeric or "_", not starting with digit and containing "*" or "#")
  static bool isValidWildName(const std::string& test);

  /// Check match between strings, with wildcards
  /// (Single occurrence of "*" for any or "#" for digits)
  static bool matchWild(const std::string& test, const std::string& wild,
    size_t &isuf);

  /// Convert a file path string to an absolute file path string using
  /// the parent path string, if any. Return false if error.
  static bool relPath(std::string& filestr, const std::string& parentstr);
  /// Retrieve the parent directory of the currently opne input or include file
  const std::string& parentString();

  /// Copy variable value from namefm to nameto
  /// Both must be in same type group, i.e. same dtype (only Value for now)
  bool copyVariable(const std::string namefm, const std::string nameto);

protected:
  /// Structure to keep information on one registered variable
  struct Variable {
    Variable(const std::string &newname, DataType newdtype,
      size_t newrank, size_t newipos, ReReadAction newrereadaction) {
      name = newname;
      iswild = isValidWildName(name);
      dtype = newdtype;
      rank = newrank;
      ipos = newipos;
      rereadaction = newrereadaction;
      numoccurr = 0;
      numwild = 0; 
    }
    std::string name;
    bool iswild; // Redundant; whether name has wildcards
    DataType dtype; // Float or String
    size_t rank; // Rank, usually 0 through 4
    size_t ipos; // Position within its group of type_ rank_ pointers
    ReReadAction rereadaction; // Action to take when rereading
    size_t numoccurr; // Number of previous occurrences in the file
    size_t numwild; // Number of wildcard matches within current numoccur
  };

  /// Utilities that work on uncommented lines and remove until element found
  /// Extract next keyword, return whether successful
  static bool extractNextKeyword(std::string& line, std::string& keyword,
    size_t & numextracted);
  /// Extract next float, return whether successful
  static bool extractNextFloat(std::string &line, float& val,
    size_t& numextracted);
  /// Extract next string in quotes, return whether successful
  static bool extractNextString(std::string& line, std::string &str,
    size_t& numextracted);

  /// Open include file
  bool openInclude(const std::string& incname);

  /// Find the position of a registered variable in regvars_ by name
  /// and return numerical suffix of wildcard
  size_t findRegisteredVariable(const std::string& name, size_t &isuf);

  /// Set or append next model (internally converted to compatible dimensions)
  /// to variable at ipos, reading from ifstream at top of include stack.
  /// If iposdim != (size_t)(-1), append or insert at given high dim
  bool appendToVariableAt(size_t ipos, const GridData &mod, bool append = false,
    size_t iposdim = (size_t)(-1));
  bool appendToVariableAt(size_t ipos, const std::vector<std::string> &strings,
    bool append = false, size_t iposdim = (size_t)(-1));

  std::vector<GridReader*> readerstack_;

  /// Regisered variable names and references
  std::vector<Variable> regvars_;
  // Registered keyword being read (kept when a read pauses and resumes)
  size_t iposvar_ = (size_t)(-1);

  // Pointers to data.
  // Each variable in this GridInput uses only 1 of these vectors
  std::vector<float *> values_; // float, rank 0
  std::vector<Vec *> vectors_; // float, rank 1
  std::vector<Grid *> matrices_; // float, rank 2
  std::vector<Volume *> volumes_; // float , rank 3
  std::vector<Curve *> curves_; // points, rank 1
  std::vector<CurveList *> vcurves_; // points, rank 2
  std::vector<TableList *> vtables_; // float, rank 3
  std::vector<std::string*> strings_; // String, rank 0
  std::vector<std::vector<std::string>*> vstrings_; // Strings, rank 1

  // Parent directory of current file (if empty, will use current directory)
  bool run_relative_; // Relative paths are taken from the directory of
                      // the file in which they appear
  std::string parentstr_; // Directory path of the currently open input file
                          // or blank if run_relative_ is false

};

} // namespace stdsa
