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
    Zero-offset modelling and PSPI depth migration (phase shift plus
    interpolation, Gazdag and Sguazzero 1984) of a section or a volume

    The model is a regular grid of nx x ny columns (spacing dx, dy) and
    nz depth intervals of dz from the datum down; each interval of each
    column has its mean slowness (s/m) and holds the reflectors that lie
    in it (reflection coefficient, and the two-way time from the top of
    the interval down to the reflector).

    Modelling: the exploding reflector. At time zero every reflector
    sends up a pulse of its reflection coefficient times the wavelet; the
    wave field travels up at half the velocity (so that one-way times are
    two-way times) and is recorded at the datum: the zero-offset section,
    with diffractions and the true geometry of dipping and curved
    reflectors. Each frequency is continued up interval by interval from
    the deepest; the reflectors of an interval are added at its top with
    the phase of their delay.

    Migration: the recorded field is continued down again, with the
    slowness divided by velocity_scale (1: the true velocities), and the
    image of each depth is the field at time zero (the sum over the
    frequencies). One step of PSPI over an interval: a thin-lens shift
    exp(-i w 2 s(x) dz) with the slowness of each column, a Fourier
    transform over x (and y), for each reference slowness s_j the phase
    shift exp(-i (kz_j - 2 w s_j) dz), kz_j = sqrt((2 w s_j)^2 - k^2)
    (evanescent waves, k > 2 w s_j, removed), the inverse transform, and
    in each column a linear interpolation in slowness between the two
    references around its own slowness. The references are spaced evenly
    in slowness between the least and the greatest of the interval, at
    most reference_spacing apart in relative velocity and at most
    max_references of them. Modelling uses the same step with the opposite
    phases.

    The columns are padded (zero traces) to a power of two at least
    (1 + padding) times their number; the field is damped in the padding
    at each step so that waves leaving the section are not wrapped back
    in. The time axis is padded to a power of two at least twice the
    trace length. The wavelet is a zero-phase Ricker of peak frequency f,
    its spectrum (2 / sqrt(pi)) f'^2 / f^3 exp(-(f' / f)^2); frequencies
    up to max_frequency are used. A reflector in a flat model gives the
    same trace as the convolution synthetic, and its image the reflection
    coefficient at its depth.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

namespace stdsa {

struct PspiReflector {
  int k; // Depth interval
  double tau; // Two-way time from the top of the interval down to it (s)
  double r; // Reflection coefficient
};

struct PspiModel {
  int nx = 1, ny = 1, nz = 0;
  double dx = 1, dy = 1, dz = 1;
  std::vector<double> slowness; // [k][iy][ix], s/m
  std::vector<std::vector<PspiReflector>> reflectors; // [iy][ix]
};

struct PspiSettings {
  double dt = 0.002; // Time sample interval (s)
  int ns = 0; // Samples of a trace
  double frequency = 30; // Ricker peak frequency (Hz)
  double max_frequency = 0; // Highest frequency used (Hz)
  double velocity_scale = 1; // Migration velocity / true velocity
  double reference_spacing = 0.05; // Relative velocity step of the refs
  int max_references = 8;
  double padding = 0.25;
};

struct PspiResult {
  std::vector<double> zero_offset; // [iy][ix][ns]
  std::vector<double> image; // [iy][ix][nz]
  int frequencies = 0; // Number used
  int time_fft = 0; // Length of the time axis
  int padded_x = 1, padded_y = 1;
  int most_references = 1; // Greatest number used in an interval
};

/// Highest useful frequency of a Ricker wavelet: where its amplitude
/// spectrum falls to 1e-3 of the peak
double rickerMaxFrequency(double f);

/// Model the zero-offset section and migrate it to depth
void pspiModelAndMigrate(const PspiModel& m, const PspiSettings& s,
  PspiResult& out);

} // namespace stdsa
