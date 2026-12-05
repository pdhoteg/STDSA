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
    Command-line program: runs the simulation of each run file given.

    Usage: STDSA run1.toml [run2.toml ...]
\*---------------------------------------------------------------------------*/

#include <chrono>
#include <iostream>
#include <string>

#include "../model/simulation.h"
#include "stdsa_config.h"

using namespace std;

int main(int argc, char* argv[]) {
  cerr << "STDSA " << STDSA_VERSION <<
    ": Syn-Tectonic Deformation and Sedimentation Architecture" << endl;
  if (argc <= 1) {
    cerr << "Usage: STDSA run.toml [run2.toml ...]" << endl <<
      "  Runs the simulation of each run file (see docs/FILE_FORMATS.md)."
      << endl;
    return 1;
  }
  auto begin = chrono::steady_clock::now();

  bool ok = true;
  for (int i = 1; i < argc; i++) {
    string runfile(argv[i]);
    if (runfile.empty())
      continue;
    if (runfile[0] == '-') {
      cerr << "WARNING: unknown option '" << runfile << "' ignored" << endl;
      continue;
    }
    cerr << endl << string(60, '=') << endl << "Run file: " << runfile <<
      endl;
    stdsa::Simulation sim(runfile);
    if (!sim.run())
      return 1;
    ok = ok && sim.ok();
  }

  double secs = chrono::duration_cast<chrono::microseconds>(
    chrono::steady_clock::now() - begin).count() / 1e6;
  cerr << endl << (ok ? "Finished." : "Finished with errors.") <<
    " Time: " << secs << " s" << endl;
  return ok ? 0 : 1;
}
