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
    Conversion between decimal text and 64-bit numbers

    Most numbers of a grid file take a short way with whole numbers, which is
    exact. All others are given to the standard library.
\*---------------------------------------------------------------------------*/

#include "io/number_format.h"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>

// The library of older macOS versions (before 26) cannot convert text to
// floating-point numbers with from_chars. A stream does the same, slower
#if defined(__APPLE__) && defined(_LIBCPP_VERSION) && \
    __ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__ < 260000
#define STDSA_READ_WITH_STREAM
#include <locale>
#include <sstream>
#endif

namespace stdsa::gridfile {

namespace {

constexpr int digits_written = 9;   // recovers every 32-bit number (IEEE 754)

// Powers of ten as whole numbers, up to 10^12, see writeShort
constexpr std::uint64_t whole_power[] = {
    1ULL,           10ULL,           100ULL,          1000ULL,
    10000ULL,       100000ULL,       1000000ULL,      10000000ULL,
    100000000ULL,   1000000000ULL,   10000000000ULL,  100000000000ULL,
    1000000000000ULL};

/// Write a number from 0.0001 to below 10^9 that has at most 24 significant
/// bits, as every 32-bit number has. Returns null if v is no such number
char* writeShort(double v, char* to) {
  // Below 0.0001 and from 10^9 on, %.9g uses an exponent
  if (!(v >= 1e-4 && v < 1e9)) return nullptr;
  std::uint64_t bits;
  std::memcpy(&bits, &v, sizeof bits);
  // A 64-bit number has 52 stored bits after a leading 1, and the exponent
  // of its binary form is stored with 1023 added (IEEE 754). 29 = 52 - 23
  // of the stored bits must be zero to leave 24 with the leading one
  if ((bits & ((1ULL << 29) - 1)) != 0) return nullptr;
  const std::uint64_t m = (bits >> 29 & ((1ULL << 23) - 1)) | 1ULL << 23;
  const int exponent = static_cast<int>(bits >> 52) - 1023;
  // Now v = m 2^-shift, with m below 2^24. As v < 2^30, shift is above -7
  const int shift = 23 - exponent;

  // Find the power k of ten for which v 10^k has 9 digits before the point.
  // 1233/4096 (4096 = 2^12) is log10(2) to 5 digits, enough for exponents
  // from -14 to 29. The 8 keeps the number positive. As 2^exponent is at most
  // v, the first k is right or one too large
  const int tens = ((exponent * 1233 + 8 * 4096) >> 12) - 8;
  int k = digits_written - 1 - tens;
  if (k > 12) k = 12;         // enough for 0.0001, and m 10^12 is below 2^64
  std::uint64_t whole = 0;    // v 10^k without the part after the point
  std::uint64_t rest = 0;     // that part, in units of 2^-shift
  for (;;) {
    if (k < 0) return nullptr;
    const std::uint64_t scaled = m * whole_power[k];
    if (shift > 0) {
      whole = scaled >> shift;
      rest = scaled & ((1ULL << shift) - 1);
    } else {
      whole = scaled << -shift;
      rest = 0;
    }
    if (whole < whole_power[digits_written]) break;
    --k;
  }
  if (whole < whole_power[digits_written - 1]) return nullptr;
  if (shift > 0) {
    // Round to the nearest, and from the middle to the even digit
    const std::uint64_t half = 1ULL << (shift - 1);
    if (rest > half || (rest == half && whole % 2 == 1)) ++whole;
  }
  if (whole == whole_power[digits_written]) {    // 999999999.6 and the like
    whole = whole_power[digits_written - 1];
    --k;
    if (k < 0) return nullptr;
  }

  char digit[digits_written];
  std::uint32_t left = static_cast<std::uint32_t>(whole);   // below 10^9
  for (int i = digits_written - 1; i >= 0; --i) {
    digit[i] = static_cast<char>('0' + left % 10);          // decimal digits
    left /= 10;
  }
  int used = digits_written;                     // without the zeros at the end
  while (digit[used - 1] == '0') --used;

  const int before_point = digits_written - k;
  if (before_point > 0) {
    for (int i = 0; i < before_point; ++i) *to++ = digit[i];
    if (used > before_point) *to++ = '.';
    for (int i = before_point; i < used; ++i) *to++ = digit[i];
  } else {
    *to++ = '0';
    *to++ = '.';
    for (int i = before_point; i < 0; ++i) *to++ = '0';
    for (int i = 0; i < used; ++i) *to++ = digit[i];
  }
  return to;
}

/// Any number, with the standard library. False if it is too large or too
/// small for 64 bits
bool readWithLibrary(const char* from, const char* end, double& v) {
#ifdef STDSA_READ_WITH_STREAM
  std::istringstream stream(std::string(from, end));
  stream.imbue(std::locale::classic());
  stream >> v;
  // A number close to zero is marked as a fault too, but is given correctly
  return !stream.fail() || (std::abs(v) < 1 && v != 0);
#else
  return std::from_chars(from, end, v).ec == std::errc();
#endif
}

} // namespace

char* writeNumber(double v, char* to) {
  if (v == 0) {
    *to++ = '0';
    return to;
  }
  if (std::isnan(v)) {           // the library may add a sign
    std::memcpy(to, "nan", 3);   // 3 letters
    return to + 3;
  }
  char* start = to;
  if (v < 0) *to++ = '-';
  if (char* end = writeShort(std::abs(v), to)) return end;
  return std::to_chars(start, start + longest_number, v,
                       std::chars_format::general, digits_written)
      .ptr;
}

char* writeFullNumber(double v, char* to) {
  if (v == 0 || std::isnan(v)) return writeNumber(v, to);
  return std::to_chars(to, to + longest_number, v).ptr;
}

NumberResult readNumber(const char* from, const char*& end, double& v) {
  const char* p = from;
  const bool negative = *p == '-';
  if (*p == '-' || *p == '+') ++p;
  const char* unsigned_start = p;

  // The number is digits x 10^exponent. Beyond 18 digits more could overflow
  // 64 bits; such digits are only counted, and the library converts them
  const std::uint64_t full = 1000000000000000000ULL;   // 10^18
  std::uint64_t digits = 0;
  std::int64_t exponent = 0;
  bool all_digits_kept = true;
  const char* first = p;
  for (; *p >= '0' && *p <= '9'; ++p) {
    if (digits < full) {
      digits = digits * 10 + static_cast<std::uint64_t>(*p - '0');
    } else {
      all_digits_kept = false;
      ++exponent;
    }
  }
  std::int64_t count = p - first;
  if (*p == '.') {
    first = ++p;
    for (; *p >= '0' && *p <= '9'; ++p) {
      if (digits < full) {
        digits = digits * 10 + static_cast<std::uint64_t>(*p - '0');
        --exponent;
      } else {
        all_digits_kept = false;
      }
    }
    count += p - first;
  }
  if (count == 0) return NumberResult::none;
  if (*p == 'e' || *p == 'E') {
    const char* e = p + 1;
    const bool down = *e == '-';
    if (*e == '-' || *e == '+') ++e;
    if (*e >= '0' && *e <= '9') {
      std::int64_t written = 0;
      for (; *e >= '0' && *e <= '9'; ++e) {
        // Any exponent above 10^15 has the same effect: a text has fewer
        // digits than that, so they cannot make up for it
        if (written < 1000000000000000LL) written = written * 10 + (*e - '0');
      }
      exponent += down ? -written : written;
      p = e;
    }
  }
  end = p;

  if (digits == 0) {
    v = 0;
  } else if (all_digits_kept && digits <= 1ULL << 53 && exponent >= -22 &&
             exponent <= 22) {
    // Whole numbers up to 2^53 and powers of ten up to 10^22 are exact in 64
    // bits (10^22 = 2^22 5^22, and 5^22 is below 2^53). So there is only one
    // rounding, that of the division or product, to the nearest number
    static constexpr double power[] = {
        1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,
        1e8,  1e9,  1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
        1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
    v = static_cast<double>(digits);
    v = exponent < 0 ? v / power[-exponent] : v * power[exponent];
  } else if (!readWithLibrary(unsigned_start, end, v)) {
    // `digits` is a whole number, so with an exponent above 0 the number is
    // larger than 1: too large, not too small
    if (exponent > 0) return NumberResult::too_large;
    v = 0;                       // the nearest number to one below 2e-324
  }
  if (negative) v = -v;
  return NumberResult::number;
}

} // namespace stdsa::gridfile
