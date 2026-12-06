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
    Usage: STDSA [options] run1.toml [run2.toml ...]
      --set key=value     change a value of the run files as read (any
                          number of times), e.g. --set dispersion[1].factor=0.05
      --measures file     write the [[measure]] values of file at the end
                          of each run to measures.csv next to its result
      --ensemble file     run the ensemble of file (see ensemble.h)
      --restart file      go on from checkpoint file (one run file; see
                          checkpoint.h)
\*---------------------------------------------------------------------------*/

#include <chrono>
#include <iostream>
#include <string>
#include <vector>

#include "../model/ensemble.h"
#include "../model/simulation.h"
#include "stdsa_config.h"

using namespace std;

int main(int argc, char* argv[]) {
  cerr << "STDSA " << STDSA_VERSION <<
    ": Syn-Tectonic Deformation and Sedimentation Architecture" << endl;
  vector<string> runfiles, settings;
  string measures, ensemble, restart;
  for (int i = 1; i < argc; i++) {
    string arg(argv[i]);
    if (arg.empty())
      continue;
    if (arg == "--set" || arg == "--measures" || arg == "--ensemble" ||
        arg == "--restart") {
      if (i + 1 >= argc) {
        cerr << "ERROR: " << arg << " needs a value" << endl;
        return 1;
      }
      string val(argv[++i]);
      if (arg == "--set")
        settings.push_back(val);
      else if (arg == "--restart")
        restart = val;
      else
        (arg == "--measures" ? measures : ensemble) = val;
      continue;
    }
    if (arg[0] == '-') {
      cerr << "WARNING: unknown option '" << arg << "' ignored" << endl;
      continue;
    }
    runfiles.push_back(arg);
  }
  if (runfiles.empty() && ensemble.empty()) {
    cerr << "Usage: STDSA [--set key=value ...] [--measures file] "
      "run.toml [run2.toml ...]" << endl <<
      "       STDSA [--set key=value ...] --restart file.ckpt run.toml" <<
      endl <<
      "       STDSA --ensemble ensemble.toml" << endl <<
      "  Runs the simulation of each run file, or an ensemble of runs "
      "(see docs/FILE_FORMATS.md)." << endl;
    return 1;
  }
  if (!restart.empty() && (runfiles.size() != 1 || !ensemble.empty())) {
    cerr << "ERROR: --restart needs one run file (the one that wrote the "
      "checkpoint)" << endl;
    return 1;
  }
  auto begin = chrono::steady_clock::now();
  bool ok = true;
  if (!ensemble.empty()) {
    if (!runfiles.empty() || !settings.empty() || !measures.empty())
      cerr << "WARNING: with --ensemble, run files, --set and --measures "
        "are ignored" << endl;
    ok = stdsa::runEnsemble(ensemble, argv[0]);
  }
  else
    for (const string& runfile : runfiles) {
      cerr << endl << string(60, '=') << endl << "Run file: " << runfile <<
        endl;
      stdsa::Simulation sim(runfile);
      sim.setSettings(settings);
      if (!restart.empty())
        sim.setRestart(restart);
      if (!measures.empty())
        sim.setMeasureFile(measures);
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
