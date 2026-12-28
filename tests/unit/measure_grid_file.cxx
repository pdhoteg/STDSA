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
    Time and memory for the largest stored result

    Use: measure_grid_file read <file>
         measure_grid_file check <file>
         measure_grid_file write <file> <new file>
    `read` asks for every value: grids and stacks in 64 bits. `write` first
    holds the whole file in memory in 32 bits, and then writes it. The
    program does one thing in each run, as the peak of the memory is that of
    the whole program.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cstdlib>

#include <sys/resource.h>

#include "check.h"
#include "grid_test_files.h"

namespace {

using Next = stdsa::GridFileReader::Next;

/// Largest memory of the program so far, in MB of 10^6 bytes
double peakMemory() {
  rusage usage;
  getrusage(RUSAGE_SELF, &usage);
#if defined(__APPLE__)
  const double unit = 1;            // macOS counts bytes
#else
  const double unit = 1024;         // Linux counts KiB
#endif
  return static_cast<double>(usage.ru_maxrss) * unit / 1e6;
}

int measureReading(const std::string& path) {
  const double before = peakMemory();
  std::string error, text;
  double sum = 0, number = 0;
  std::uint64_t largest = 0;
  const test::Timer timer;
  {
    stdsa::GridFileReader reader;
    stdsa::GridRecord record;
    arma::Cube<double> stack;
    CHECK_THAT(reader.open(path, error), error);
    Next next = Next::end;
    while ((next = reader.next(record, error)) == Next::record) {
      if (record.isText()) {
        record.text(text, error);
      } else if (record.number(number, error)) {
        sum += number;
      } else if (CHECK_THAT(record.stack(stack, error), error)) {
        sum += stack(0);
        largest = std::max<std::uint64_t>(largest, stack.n_elem);
      }
    }
    CHECK_THAT(next == Next::end, error);
  }
  const double seconds = timer.seconds();
  const double limit = 2 * 8 * static_cast<double>(largest) / 1e6 + 1;
  std::printf("read %s\n  %.3f s, extra memory %.1f MB (at most %.1f MB: "
              "twice %llu numbers of 8 bytes, and 1 MB)\n",
              path.c_str(), seconds, peakMemory() - before, limit,
              static_cast<unsigned long long>(largest));
  CHECK(sum == sum);                // the values are used
  return test::result();
}

int measureCheck(const std::string& path) {
  const double before = peakMemory();
  std::string error;
  const test::Timer timer;
  CHECK_THAT(stdsa::checkResultFile(path, error), error);
  std::printf("check %s\n  %.3f s, extra memory %.1f MB\n", path.c_str(),
              timer.seconds(), peakMemory() - before);
  return test::result();
}

int measureWriting(const std::string& from, const std::string& to) {
  std::string error;
  stdsa::GridFileReader reader;
  stdsa::GridRecord record;
  std::vector<std::pair<std::string, arma::Cube<float>>> stacks;
  CHECK_THAT(reader.open(from, error), error);
  while (reader.next(record, error) == Next::record) {
    if (record.isText()) continue;
    stacks.emplace_back(record.name(), arma::Cube<float>());
    CHECK_THAT(record.stack(stacks.back().second, error), error);
  }
  const test::Timer timer;
  stdsa::GridFileWriter writer;
  CHECK_THAT(writer.create(to, error), error);
  for (const auto& [name, stack] : stacks) {
    if (name == "TIME") writer.startStep();
    if (stack.n_elem == 1) {
      writer.putNumber(name, stack(0));
    } else if (stack.n_slices == 1) {
      writer.putGrid(name, stack.slice(0));
    } else {
      writer.putStack(name, stack);
    }
  }
  CHECK_THAT(writer.flush(), writer.error());
  std::printf("write %s\n  %.3f s, %.1f MB\n", to.c_str(), timer.seconds(),
              static_cast<double>(writer.size()) / 1e6);
  return test::result();
}

} // namespace

int main(int argc, char** argv) {
  const std::string what = argc > 2 ? argv[1] : "";
  if (what == "read") return measureReading(argv[2]);
  if (what == "check") return measureCheck(argv[2]);
  if (what == "write" && argc == 4) {                       // 3 arguments
    return measureWriting(argv[2], argv[3]);
  }
  std::printf("wrong arguments\n");
  return 1;
}
