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

\*---------------------------------------------------------------------------*/

#include <cstdlib>
#include <thread>

#include "tests/unit/small_run.h"

namespace {

/// Bytes of the result and of the budget of a run
std::string bytesOf(const test::Folder& folder, const std::string& name) {
  return test::readBytes(folder.file(name + ".gridb")) +
         test::readBytes(folder.file(name + "_budget.csv")) +
         test::readBytes(folder.file(name + "_sequence.csv"));
}

} // namespace

int main() {
  test::Folder folder;
  std::ostringstream log;

  // The number of threads that a run may use
  std::string wanted;
  for (const char* threads : {"1", "4", "18"}) {
    setenv("OMP_NUM_THREADS", threads, 1);
    setenv("VECLIB_MAXIMUM_THREADS", threads, 1);
    const test::RunOutput run = test::runText(
        folder, "one", test::everythingAt(folder, "one", 5, 1));
    CHECK_THAT(run.ok, run.log);
    const std::string bytes = bytesOf(folder, "one");
    if (wanted.empty()) wanted = bytes;
    CHECK_THAT(bytes == wanted, std::string("same bytes with ") + threads +
                                    " threads");
    std::printf("%s threads: %zu bytes, %.1f s\n", threads, bytes.size(),
                run.seconds);
  }

  // Several runs at a time in one program share nothing
  std::streambuf* const screen = std::cerr.rdbuf(log.rdbuf());
  std::vector<std::string> files;
  for (int i = 0; i < 4; ++i) {
    const std::string name = "side" + std::to_string(i);
    test::writeBytes(folder.file(name + ".toml"),
                     "title = \"test\"\noutput = \"" +
                         folder.file(name + ".gridb") + "\"\n" +
                         test::everythingAt(folder, name, 5, 1));
    files.push_back(name);
  }
  std::cerr.rdbuf(nullptr);              // they would write over each other
  std::vector<int> good(files.size(), 0);
  std::vector<std::thread> threads;
  for (std::size_t i = 0; i < files.size(); ++i)
    threads.emplace_back([&, i] {
      stdsa::Simulation run(folder.file(files[i] + ".toml"));
      good[i] = run.run() && run.ok();
    });
  for (std::thread& thread : threads) thread.join();
  std::cerr.rdbuf(screen);
  for (std::size_t i = 0; i < files.size(); ++i) {
    CHECK_THAT(good[i], files[i] + " ran beside others");
    CHECK_THAT(good[i] && bytesOf(folder, files[i]) == wanted,
               files[i] + ": same bytes beside others");
  }
  std::printf("4 runs side by side: same bytes\n");
  return test::result();
}
