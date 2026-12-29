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
    Mark of the loops over a row of values that are independent

    ROW_LOOP in front of a loop tells the compiler that no pass writes a
    value that another pass of the same loop reads. It cannot see that
    itself where many arrays are in use, because they could overlap. Then it
    can work on several values at once; the results are the same.
\*---------------------------------------------------------------------------*/

#pragma once

// Under a sanitizer each access is checked, so no loop can work on several
// values, and clang would warn of every mark.
#if defined(__SANITIZE_ADDRESS__)
#define ROW_LOOP
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define ROW_LOOP
#endif
#endif

#ifndef ROW_LOOP
#if defined(_OPENMP) || defined(STDSA_ROW_LOOPS)
#define ROW_LOOP _Pragma("omp simd")
#else
#define ROW_LOOP
#endif
#endif
