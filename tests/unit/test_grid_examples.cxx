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
    The maps and stored results of the examples

    Use: test_grid_examples maps <folder>
         test_grid_examples results <folder> <part> <number of parts>
         test_grid_examples digest <folder>
    `digest` prints a number for the bytes of every file that is written, to
    compare two compilers.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cstdlib>

#include "check.h"
#include "grid_test_files.h"

namespace {

std::vector<std::string> filesIn(const std::string& folder,
                                 const std::string& ending) {
  std::vector<std::string> files;
  for (const auto& entry :
       std::filesystem::recursive_directory_iterator(folder)) {
    if (entry.path().extension() == ending) {
      files.push_back(entry.path().string());
    }
  }
  std::sort(files.begin(), files.end());
  return files;
}

void testMaps(const std::string& folder) {
  const std::vector<std::string> files = filesIn(folder, ".grid");
  int good = 0;
  for (const std::string& path : files) {
    stdsa::GridMap map;
    std::string error;
    if (!CHECK_THAT(stdsa::readGridMap(path, map, error), error)) continue;
    good += map.header.count("NX") == 1 && map.header.count("NY") == 1 &&
            map.header["NX"] == map.values.n_rows &&
            map.header["NY"] == map.values.n_cols;
  }
  std::printf("%d of %zu maps open and agree with their header\n", good,
              files.size());
  CHECK(!files.empty() && good == static_cast<int>(files.size()));
}

/// Numbers that differ only because the text form has no negative zero; -1
/// if anything else differs
int lostNegativeZeros(const std::string& stored, const std::string& copy) {
  if (stored.size() != copy.size()) return -1;
  int lost = 0;
  for (std::size_t i = 0; i < stored.size(); ++i) {
    if (stored[i] == copy[i]) continue;
    // -0 has the bytes 0 0 0 128, and 0 has four zeros
    const bool zero = i >= 3 && stored[i] == '\x80' && copy[i] == 0 &&
                      stored[i - 1] == 0 && stored[i - 2] == 0 &&
                      stored[i - 3] == 0;
    if (!zero) return -1;
    ++lost;
  }
  return lost;
}

void testResults(const std::string& data, std::size_t part,
                 std::size_t parts) {
  const test::Folder folder;
  const std::vector<std::string> files = filesIn(data, ".gridb");
  CHECK(!files.empty());
  for (std::size_t i = part; i < files.size(); i += parts) {
    const std::string name =
        std::filesystem::path(files[i]).stem().string();
    std::string error;
    CHECK_THAT(stdsa::checkResultFile(files[i], error), error);
    const std::string stored = test::readBytes(files[i]);
    const std::string binary = folder.file("copy.gridb");
    const std::string text = folder.file("copy.grid");
    // Version 2 of the binary form holds values of 64 bits
    const stdsa::ValueSize size =
        stored.size() > 8 && stored[8] == 2 ? stdsa::ValueSize::bits64
                                            : stdsa::ValueSize::bits32;

    CHECK_THAT(test::copyResult(files[i], binary, error, size), error);
    const bool same = stored == test::readBytes(binary);
    CHECK_THAT(same, name + ": same bytes when written again");

    CHECK_THAT(test::copyResult(files[i], text, error, size), error);
    CHECK_THAT(stdsa::checkResultFile(text, error), error);
    CHECK_THAT(test::copyResult(text, binary, error, size), error);
    const int lost = lostNegativeZeros(stored, test::readBytes(binary));
    CHECK_THAT(lost >= 0, name + ": same bytes by way of text");
    std::printf("%s: again %s, by way of text %s, negative zeros %d\n",
                name.c_str(), same ? "same" : "DIFFERENT",
                lost >= 0 ? "same" : "DIFFERENT", lost);
  }
}

/// A number that changes with every byte (FNV-1a, with its usual constants)
std::uint64_t digest(const std::string& bytes) {
  std::uint64_t h = 14695981039346656037ULL;
  for (const char c : bytes) {
    h = (h ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
  }
  return h;
}

void printDigests(const std::string& data) {
  const test::Folder folder;
  for (const std::string& file : filesIn(data, ".gridb")) {
    for (const std::string ending : {".grid", ".gridb"}) {
      const std::string copy = folder.file("copy" + ending);
      std::string error;
      CHECK_THAT(test::copyResult(file, copy, error), error);
      std::printf("%016llx %s%s\n",
                  static_cast<unsigned long long>(
                      digest(test::readBytes(copy))),
                  std::filesystem::path(file).stem().string().c_str(),
                  ending.c_str());
    }
  }
}

} // namespace

int main(int argc, char** argv) {
  const std::string what = argc > 2 ? argv[1] : "";
  if (what == "maps") {
    testMaps(argv[2]);
  } else if (what == "digest") {
    printDigests(argv[2]);
  } else if (what == "results" && argc == 5) {              // 4 arguments
    testResults(argv[2], static_cast<std::size_t>(std::atoi(argv[3])),
                static_cast<std::size_t>(std::atoi(argv[4])));
  } else {
    std::printf("wrong arguments\n");
    return 1;
  }
  return test::result();
}
