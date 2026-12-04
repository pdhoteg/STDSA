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
    Command-line program: runs one simulation per TOML input file, or with
    --keyword prints the keyword text each file is turned into.

    Usage: STDSA input1.toml [input2.toml ...]
           STDSA --keyword input1.toml [input2.toml ...]
\*---------------------------------------------------------------------------*/

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>

#include "../io/toml_input.h"
#include "../model/simulation.h"
#include "stdsa_config.h"

using namespace std;

namespace {

void printUsage() {
  cerr << "No input file given" << endl;
  cerr << "Usage: STDSA inputfile.toml" << endl;
  cerr << "   OR: STDSA inputfile.toml > outputfile.grid" << endl;
  cerr << "Note: In the second case, "
    "do not give output in your input file." << endl;
  cerr << "   OR: STDSA --keyword inputfile.toml" << endl;
  cerr << "       (print the keywords the file is turned into; "
    "does not run)" << endl;
}

// Print the keyword text of a TOML run file to stdout
bool printKeywords(const string& infile) {
  if (!stdsa::hasExtension(infile, ".toml")) {
    cerr << "ERROR: Input file '" << infile << "' is not a .toml file" << endl;
    return false;
  }
  // Relative paths: as in GridInput (from the run file folder if
  // STDSA_RUN_RELATIVE is set)
  string parentstr;
  if (getenv("STDSA_RUN_RELATIVE") && *getenv("STDSA_RUN_RELATIVE")) {
    error_code ec;
    parentstr = filesystem::canonical(
      filesystem::path(infile).parent_path().empty() ? filesystem::path(".") :
      filesystem::path(infile).parent_path(), ec).string();
  }
  string text, err;
  if (!stdsa::tomlRunToKeywords(infile, parentstr, text, err)) {
    cerr << "ERROR: " << err << endl;
    return false;
  }
  cout << "! Keywords read from " << infile << endl << text;
  return true;
}

} // namespace

int main(int argc, char* argv[]) {
  cerr << "Program STDSA, " << STDSA_VERSION << " - NO WARRANTY" << endl;
  auto begin = chrono::steady_clock::now();

  if (argc <= 1) {
    printUsage();
    return -1;
  }

  bool keywordsOnly = false;
  int nfiles = 0;
  for (int i = 1; i < argc; i++) {
    string a(argv[i]);
    if (a == "--keyword" || a == "--keywords")
      keywordsOnly = true;
    else if (!a.empty() && a[0] != '-')
      nfiles++;
  }
  if (keywordsOnly) {
    if (nfiles == 0) {
      printUsage();
      return -1;
    }
    for (int i = 1; i < argc; i++) {
      string a(argv[i]);
      if (a.empty() || a[0] == '-')
        continue;
      if (!printKeywords(a))
        return -1;
    }
    return 0;
  }

  bool ok = true;
  for (int ifile = 1; ifile < argc; ifile++) {
    string infile(argv[ifile]);
    if (infile.empty())
      continue;
    if (infile[0] == '-') {
      cerr << "WARNING: Ignoring unknown option '" << infile << "'" << endl;
      continue;
    }
    cerr << endl << "=========================================================="
      << endl;
    cerr << "Input file = " << infile << endl;

    stdsa::Simulation sim(infile);
    if (!sim.run())
      return -1;
    ok = sim.ok();
  }

  auto end = chrono::steady_clock::now();
  cerr << endl << "Run completed " << (ok ? "normally." : "with errors.");
  cerr << endl << "Total elapsed time = " <<
    chrono::duration_cast<chrono::microseconds>(end - begin).count() /
    1000000.0 << " sec" << endl;
  return 0;
}
