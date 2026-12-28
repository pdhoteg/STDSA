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
    Tests of the conversion between decimal text and numbers. The C library
    in its first language setting gives the numbers to compare with
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>

#include "check.h"
#include "io/number_format.h"

using namespace stdsa::gridfile;

namespace {

int different = 0;

bool sameBits(double a, double b) {
  return std::memcmp(&a, &b, sizeof a) == 0;
}

/// Compare one number, written and read, with the C library
void compare(double v) {
  char text[longest_number + 1];
  *writeNumber(v, text) = '\0';
  char wanted[64];
  std::snprintf(wanted, sizeof wanted, "%.9g", v == 0 ? 0.0 : v);
  bool good = std::strcmp(text, wanted) == 0;
  for (const char* format : {"%.9g", "%.17g", "%.6f", "%.25e"}) {
    char any[512];
    std::snprintf(any, sizeof any, format, v);
    const char* end = nullptr;
    double back = 0;
    good &= readNumber(any, end, back) == NumberResult::number &&
            *end == '\0' && sameBits(back, std::strtod(any, nullptr));
  }
  if (!good && ++different <= 5) {        // show the first 5
    std::printf("  %.17g: %s, wanted %s\n", v, text, wanted);
  }
}

double read(const std::string& text) {
  const char* end = nullptr;
  double v = 0;
  if (readNumber(text.c_str(), end, v) != NumberResult::number ||
      *end != '\0') {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return v;
}

} // namespace

int main() {
  std::mt19937_64 random(1);
  std::uniform_real_distribution<double> power(-7, 11), fraction(1, 10);
  for (int i = 0; i < 300000; ++i) {
    const double v = fraction(random) * std::pow(10, power(random));
    compare(v);                                         // any 64-bit number
    compare(-static_cast<double>(static_cast<float>(v)));   // the short way
    compare(std::round(v * 1000) / 1000);               // few decimals
    compare(static_cast<double>(i) / 1024);             // many exact halves
  }
  for (int i = 0; i < 300000; ++i) {                    // any 32 or 64 bits
    const std::uint64_t bits = random();
    double wide;
    std::memcpy(&wide, &bits, sizeof wide);
    if (std::isfinite(wide)) compare(wide);
    const std::uint32_t half = static_cast<std::uint32_t>(bits);
    float narrow;
    std::memcpy(&narrow, &half, sizeof narrow);
    if (std::isfinite(narrow)) compare(narrow);
  }
  // Around the powers of ten, where the number of digits changes
  for (int p = -8; p <= 12; ++p) {
    for (int sign : {-1, 1}) {
      float v = static_cast<float>(sign * std::pow(10, p));
      for (int i = 0; i < 200; ++i) v = std::nextafter(v, 0.0F);
      for (int i = 0; i < 400; ++i) {
        compare(v);
        v = std::nextafter(v, sign * 1e30F);
      }
    }
  }
  CHECK_THAT(different == 0, "all numbers as the C library gives them");

  using Limits = std::numeric_limits<double>;
  CHECK(read("1.7976931348623157e308") == Limits::max());
  CHECK(read("4.9e-324") == Limits::denorm_min());
  CHECK(read("1e-400") == 0 && !std::signbit(read("1e-400")));
  CHECK(std::signbit(read("-0")) && std::signbit(read("-1e-400")));
  CHECK(read("0e999999999999999999999") == 0);
  CHECK(read(".5") == 0.5 && read("5.") == 5 && read("+2E+1") == 20);
  CHECK(read("9007199254740993") == 9007199254740992.0);   // 2^53 + 1
  CHECK(read("1" + std::string(400, '0') + "e-400") == 1);
  CHECK(read("0." + std::string(400, '0') + "1e401") == 1);
  CHECK(read("123456789012345678901234567890") ==
        123456789012345678901234567890.0);
  const char* end = nullptr;
  double v = 0;
  for (const char* large : {"1e309", "-1e309", "1e999999999999999999999999"}) {
    CHECK(readNumber(large, end, v) == NumberResult::too_large);
  }
  CHECK(readNumber(("9" + std::string(400, '9')).c_str(), end, v) ==
        NumberResult::too_large);
  for (const char* none : {"", "-", ".", "-.", "e5", "nan", "x"}) {
    CHECK(readNumber(none, end, v) == NumberResult::none);
  }
  CHECK(readNumber("5e", end, v) == NumberResult::number && *end == 'e');
  char text[longest_number];
  const auto written = [&](double number) {
    return std::string(text, writeNumber(number, text));
  };
  CHECK(written(-0.0) == "0" && written(std::nan("")) == "nan" &&
        written(-std::nan("")) == "nan" && written(-INFINITY) == "-inf");

  // All digits: the same 64-bit number comes back
  const auto full = [&](double number) {
    return std::string(text, writeFullNumber(number, text));
  };
  CHECK(full(-0.0) == "0" && full(std::nan("")) == "nan" &&
        full(-INFINITY) == "-inf" && full(0.1) == "0.1" &&
        full(1.0 / 3) == "0.3333333333333333");
  int changed = 0;
  std::mt19937_64 pattern(1);
  for (int i = 0; i < 1000000; ++i) {     // any pattern of 64 bits
    const std::uint64_t bits = pattern();
    double number;
    std::memcpy(&number, &bits, sizeof number);
    if (!std::isfinite(number)) continue;
    if (i < 10) number = std::ldexp(number > 0 ? 1.0 : -1.0, -1074 + i);
    const std::string s = full(number);
    changed += s.size() > 24 ||           // 24: see longest_number
               readNumber(s.c_str(), end, v) != NumberResult::number ||
               !sameBits(v, number);
  }
  CHECK(changed == 0);
  return test::result();
}
