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
    Checks of a whole grid

    The checks look at the bits of the numbers (IEEE 754). With some
    optimisation options a compiler assumes that NaN and infinity do not
    occur, or takes very small numbers as zero, and removes or changes the
    usual comparisons. The bits are not affected by such options.
\*---------------------------------------------------------------------------*/

#include "core/grid_checks.h"

#include <algorithm>
#include <cstdint>
#include <cstring>

namespace stdsa {

namespace {

// Bits 52 to 62 are the exponent. In NaN and infinity, and only there, they
// are all 1
constexpr std::uint64_t exponent_bits = 0x7FF0000000000000U;

// By reference: with the option that assumes no NaN, a compiler may take
// that a number passed by value is not NaN
std::uint64_t bitsOf(const double& value) {
  std::uint64_t bits;
  std::memcpy(&bits, &value, sizeof bits);
  return bits;
}

// Values looked at between two decisions to stop. Within such a block there
// is no jump, so that the compiler can take several values at once. 1024
// values still fit well in the fastest memory of the processor
constexpr arma::uword block_size = 1024;

} // namespace

bool firstNonFinite(const arma::Mat<double>& grid, Node& where) {
  const auto bad = [](const double& value) {
    return (bitsOf(value) & exponent_bits) == exponent_bits;
  };
  const double* values = grid.memptr();
  const arma::uword n = grid.n_elem;
  for (arma::uword start = 0; start < n; start += block_size) {
    const arma::uword end = std::min(n, start + block_size);
    unsigned found = 0;
    for (arma::uword i = start; i < end; ++i) found |= bad(values[i]);
    if (found == 0) continue;
    arma::uword i = start;
    while (!bad(values[i])) ++i;
    where = Node(static_cast<int>(i % grid.n_rows),
                 static_cast<int>(i / grid.n_rows));
    return true;
  }
  return false;
}

bool allZero(const arma::Mat<double>& grid) {
  const double* values = grid.memptr();
  const arma::uword n = grid.n_elem;
  for (arma::uword start = 0; start < n; start += block_size) {
    const arma::uword end = std::min(n, start + block_size);
    std::uint64_t any = 0;
    for (arma::uword i = start; i < end; ++i) any |= bitsOf(values[i]);
    // The shift by one removes the sign, the only bit that is set in -0
    if (static_cast<std::uint64_t>(any << 1) != 0) return false;
  }
  return true;
}


} // namespace stdsa
