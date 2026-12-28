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
    Small helpers for the test programs: count the checks that fail, print
    measured numbers, and keep test files in a temporary folder
\*---------------------------------------------------------------------------*/

#pragma once

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#if defined(_WIN32)
#include <process.h>
#define STDSA_PROCESS_ID _getpid()
#else
#include <unistd.h>
#define STDSA_PROCESS_ID getpid()
#endif

namespace test {

inline int failures = 0;
inline int checks = 0;

/// Note a check, and print it if it fails
inline bool check(bool good, const std::string& what, const char* file,
                  int line) {
  ++checks;
  if (good) return true;
  ++failures;
  std::printf("FAILED %s:%d: %s\n", file, line, what.c_str());
  return false;
}

#define CHECK(condition) \
  test::check(static_cast<bool>(condition), #condition, __FILE__, __LINE__)
#define CHECK_THAT(condition, text) \
  test::check(static_cast<bool>(condition), text, __FILE__, __LINE__)

/// Print a measured number with its limit, and check it
inline void atMost(const std::string& what, double measured, double limit) {
  std::printf("%-58s %.3g (at most %.3g)\n", what.c_str(), measured, limit);
  check(measured <= limit, what, "measured", 0);
}
inline void near(const std::string& what, double measured, double wanted,
                 double margin) {
  std::printf("%-58s %.4f (%.4g +- %.4g)\n", what.c_str(), measured, wanted,
              margin);
  check(measured >= wanted - margin && measured <= wanted + margin, what,
        "measured", 0);
}

inline int result() {
  std::printf("%d checks, %d failed\n", checks, failures);
  return failures == 0 ? 0 : 1;
}

/// Folder for the files of one test program; removed at its end
class Folder {
public:
  Folder()
      : path_(std::filesystem::temp_directory_path() /
              ("stdsa_test_" + std::to_string(STDSA_PROCESS_ID))) {
    std::filesystem::create_directories(path_);
  }
  ~Folder() {
    std::error_code code;
    std::filesystem::remove_all(path_, code);
  }
  Folder(const Folder&) = delete;
  Folder& operator=(const Folder&) = delete;
  std::string file(const std::string& name) const {
    return (path_ / name).string();
  }

private:
  std::filesystem::path path_;
};

inline void writeBytes(const std::string& path, const std::string& bytes) {
  std::ofstream file(path, std::ios::binary | std::ios::trunc);
  file.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

inline std::string readBytes(const std::string& path) {
  std::ifstream file(path, std::ios::binary);
  std::string bytes(static_cast<std::size_t>(
                        std::filesystem::file_size(path)), ' ');
  file.read(&bytes[0], static_cast<std::streamsize>(bytes.size()));
  return bytes;
}

/// Seconds since the start of the object
class Timer {
public:
  double seconds() const {
    return std::chrono::duration<double>(Clock::now() - start_).count();
  }

private:
  using Clock = std::chrono::steady_clock;
  Clock::time_point start_ = Clock::now();
};

} // namespace test
