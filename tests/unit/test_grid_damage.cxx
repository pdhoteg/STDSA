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
    Damaged grid files: every cut length and random changes of single bytes
   

    Use: test_grid_damage cuts <ending>
         test_grid_damage random <ending> <number of changes> <seed>
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cstdlib>
#include <random>
#include <set>

#include "check.h"
#include "grid_test_files.h"

using stdsa::GridFileReader;
using stdsa::GridFileWriter;
using stdsa::GridRecord;
using stdsa::ValueSize;
using Next = stdsa::GridFileReader::Next;

namespace {

/// Read all records with every request. False if the reader refuses the file
bool readEverything(const std::string& path) {
  GridFileReader reader;
  GridRecord record;
  std::string error, text;
  double number = 0;
  std::vector<double> list;
  arma::Mat<float> grid;
  arma::Mat<double> wide;
  arma::Cube<float> stack;
  if (!reader.open(path, error)) return false;
  Next next = Next::end;
  while ((next = reader.next(record, error)) == Next::record) {
    record.number(number, error);
    record.list(list, error);
    record.grid(grid, error);
    record.grid(wide, error);
    record.stack(stack, error);
    record.text(text, error);
  }
  return next == Next::end;
}

/// Cut a file at every length and compare the accepted lengths
void cutEverywhere(const test::Folder& folder, const std::string& ending,
                   const std::string& bytes,
                   const std::set<std::uint64_t>& complete,
                   const std::string& what) {
  const std::string path = folder.file("cut" + ending);
  int wrongly_accepted = 0, wrongly_refused = 0;
  for (std::size_t n = 1; n < bytes.size(); ++n) {
    test::writeBytes(path, bytes.substr(0, n));
    std::string error;
    const bool accepted =
        readEverything(path) && stdsa::checkResultFile(path, error);
    const bool may = complete.count(n) > 0;
    if (accepted && !may) {
      ++wrongly_accepted;
      std::printf("  accepted at %zu\n", n);
    }
    if (!accepted && may) {
      ++wrongly_refused;
      std::printf("  refused at %zu: %s\n", n, error.c_str());
    }
  }
  std::printf("%s: %zu cut lengths, %zu accepted\n", what.c_str(),
              bytes.size() - 1, complete.size());
  CHECK(wrongly_accepted == 0 && wrongly_refused == 0);
}

void testCuts(const std::string& ending, ValueSize size) {
  const test::Folder folder;
  const std::string path = folder.file("small" + ending);
  std::string error;
  std::set<std::uint64_t> complete;
  {
    GridFileWriter writer;
    CHECK(writer.create(path, error, size));
    test::putHeader(writer);
    for (int i = 0; i < 4; ++i) {                       // 4 time steps
      test::putStep(writer, i);
      writer.flush();
      if (i < 3) complete.insert(writer.size());        // all but the last
    }
  }
  CHECK_THAT(stdsa::checkResultFile(path, error), error);
  cutEverywhere(folder, ending, test::readBytes(path), complete,
                "result with surfaces and sediments");

  // The limits of the check: which other cuts it cannot see when the steps
  // have more maps. The records of the first two parts are not known in
  // advance, and those of the last step only are not known at all
  complete.clear();
  arma::Mat<float> grid(3, 2, arma::fill::value(0.5));
  {
    GridFileWriter writer;
    CHECK(writer.create(path, error, size));
    test::putHeader(writer);
    for (int i = 0; i < 4; ++i) {
      test::putStep(writer, i);
      writer.flush();
      if (i < 2) complete.insert(writer.size());        // before the maps
      writer.putGrid("WAVE_ERG_MAP", grid);
      writer.flush();
      if (i < 2) complete.insert(writer.size());        // between them
      writer.putGrid("TECTONICS", grid);
      writer.flush();
      complete.insert(writer.size());                   // step without stack
    }
    writer.putStack("HORIZON_SHIFT", arma::Cube<float>(3, 2, 4));
    writer.flush();
  }
  const std::string bytes = test::readBytes(path);
  if (ending == ".grid") {
    // In a text the number of grids of a stack is not written, so a cut
    // after the last row of one of its grids shows nothing
    std::size_t end = bytes.find("HORIZON_SHIFT");
    while ((end = bytes.find("\n\n", end)) != std::string::npos) {
      complete.insert(++end);
    }
  }
  cutEverywhere(folder, ending, bytes, complete, "result with more maps");
}

void testRandomChanges(const std::string& ending, ValueSize size,
                       int changes, unsigned seed) {
  const test::Folder folder;
  const std::string path = folder.file("changed" + ending);
  std::string error;
  {
    GridFileWriter writer;
    CHECK(writer.create(path, error, size));
    test::putHeader(writer);
    for (int i = 0; i < 3; ++i) test::putStep(writer, i, true, i == 2);
    CHECK(writer.flush());
  }
  CHECK_THAT(stdsa::checkResultFile(path, error), error);
  const std::string bytes = test::readBytes(path);
  // A second base file: a map, for the function that reads maps
  const std::string map =
      ending == ".grid"
          ? std::string("NX = 3\nNY = 2\n! c\nMAP =\n1 2 3\n4 nan -5e-3\n")
          : std::string("SEDGRIDB\1\0\0\0\3\1\0M\2\0\0\0\1\0\0\0"
                        "\0\0\x80\x3F\0\0\0\x40", 32);
  std::mt19937 random(seed);
  int refused = 0;
  for (int i = 0; i < changes; ++i) {
    const std::string& base = i % 4 == 0 ? map : bytes;     // one in four
    std::string changed = base;
    changed[random() % changed.size()] = static_cast<char>(random() % 256);
    test::writeBytes(path, changed);
    const bool read = readEverything(path);
    const bool good = stdsa::checkResultFile(path, error);
    stdsa::GridMap found;
    stdsa::readGridMap(path, found, error);
    refused += !read || !good;
    if (!read && good) CHECK_THAT(false, "the two ways to read agree");
  }
  std::printf("%d random changes in %s: %d refused, no crash\n", changes,
              ending.c_str(), refused);
  CHECK(refused > 0);
}

} // namespace

int main(int argc, char** argv) {
  const std::string what = argc > 1 ? argv[1] : "";
  std::string ending = argc > 2 ? argv[2] : "";
  // .gridb64 stands for a file .gridb with values of 64 bits
  const bool full = ending == ".gridb64";
  if (full) ending = ".gridb";
  const ValueSize size = full ? ValueSize::bits64 : ValueSize::bits32;
  if (what == "cuts" && argc == 3) {                        // 2 arguments
    testCuts(ending, size);
  } else if (what == "random" && argc == 5) {               // 4 arguments
    testRandomChanges(ending, size, std::atoi(argv[3]),
                      static_cast<unsigned>(std::atoi(argv[4])));
  } else {
    std::printf("wrong arguments\n");
    return 1;
  }
  return test::result();
}
