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
    Synthetic wells and synthetic seismic of the final columns
    ([synthetic], [[seismic]], [[well]]), made after the last step

    Each layer of a column (one per step) gets a porosity, a P-wave
    velocity and a bulk density from its sediments:
      porosity   mean over the layer of phi0 exp(-z / c) (Athy, z the
                 depth below the final surface; phi0 and c the thickness-
                 weighted means of the sediments: [compaction] or the
                 porosity and decay_length of [synthetic]; no decay length:
                 a constant porosity)
      solid      matrix velocity Vm: time average (harmonic mean) of the
                 sediments' matrix_velocity, weighted by their solid;
                 grain density rho_m: their mean
      density    rho = phi rho_f + (1 - phi) rho_m
      velocity   Raymer-Hunt-Gardner V = (1 - phi)^2 Vm + phi Vf up to a
                 porosity of 0.37; Wood's suspension 1/(rho V^2) =
                 phi/(rho_f Vf^2) + (1 - phi)/(rho_m Vm^2) from 0.47;
                 slowness linear in porosity in between
    The impedance I = rho V; the reflection coefficient at the top of a
    layer R = (I_below - I_above) / (I_below + I_above), above the
    deposit the sea (on land no reflection), below it the basement
    (basement_velocity, basement_density). Two-way time t is counted from
    the datum: replacement_velocity above sea level, the fluid below it
    (water column), then the layers. The trace is the sum of the
    reflection coefficients times a zero-phase Ricker wavelet of peak
    frequency f, w(s) = (1 - 2 (pi f s)^2) exp(-(pi f s)^2), at the exact
    time of each interface (normal incidence, no multiples, no
    transmission loss).

    [[seismic]] writes the traces of a region (x, y as in [[measure]]:
    a number for the nearest node line, [min, max], or the whole grid;
    every n-th node) to a SEG-Y file (rev 1, IEEE floats, big-endian,
    inline = row, crossline = column, world coordinates in cm).
    With depth_migration = true it also writes, next to it, the
    zero-offset section of the region (<name>_zero_offset: exploding
    reflector modelling, with diffractions and the true geometry of dips),
    its PSPI depth migration (<name>_depth) and the velocities in depth
    (<name>_velocity), sampled every depth_step metres down from the datum
    ([depth_migration], pspi.h). Each depth interval of each column gets
    its mean slowness, so that vertical times are exact; the reflectors
    are those of the trace, each at its depth.
    [[well]] writes a LAS 2.0 log at the node nearest to x, y: depth
    below the final surface every well_step metres down to the basement,
    with elevation, two-way time, age (end of the step that laid the
    layer down), porosity, velocity, density, impedance, the synthetic
    trace at that time, the fraction of each sediment and, with
    [provenance], the fraction from each source (PROV_<NAME>); its ~Well
    section also gives BASE (deposit thickness), TBASE (two-way time of
    the basement), DATUM and SEA.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "../core/strata.h"
#include "../core/types.h"

namespace stdsa {

/// A [[seismic]] table: traces of a region of the grid to a SEG-Y file
struct SeismicSection {
  std::string file; // Relative to the folder of the result
  bool has_x = false, has_y = false;
  double x0 = 0, x1 = 0, y0 = 0, y1 = 0; // Region (m from the grid origin)
  double every = 1; // Every n-th node in both directions
  bool depth_migration = false; // Also the zero-offset section, its PSPI
                                // depth migration and the velocities in
                                // depth
};

/// The [depth_migration] table (pspi.h)
struct DepthMigrationInput {
  double depth_step = 0; // m; 0: a quarter of the shortest wavelength
  double depth = 0; // m below the datum; 0: the deepest basement plus the
                   // wavelet
  double velocity_scale = 1; // Migration velocity / true velocity
  double reference_spacing = 0.05; // Relative step of the references
  double max_references = 8;
  double padding = 0.25; // Extra columns, a fraction of the section
  double max_frequency = 0; // Hz; 0: where the wavelet spectrum falls to
                           // 1e-3 of its peak
};

/// A [[well]] table: a LAS log at the node nearest to (x, y)
struct SyntheticWell {
  std::string name;
  std::string file; // Relative to the folder of the result; default
                    // <name>.las
  double x = 0, y = 0; // m from the grid origin
};

struct SyntheticInput {
  bool on = false; // A [synthetic] table is given
  Vec matrix_velocity; // Per sediment, or one (m/s)
  Vec grain_density; // Per sediment, or one (kg/m3; default 2650)
  Vec porosity; // Surface porosity per sediment (default: [compaction])
  Vec decay; // decay_length per sediment (m; default: [compaction])
  double fluid_velocity = 1500; // Pore water and sea (m/s)
  double fluid_density = 1030; // kg/m3
  double basement_velocity = 4500; // m/s
  double basement_density = 2600; // kg/m3
  double replacement_velocity = 2000; // Above sea level, to the datum (m/s)
  bool has_datum = false;
  double datum = 0; // Elevation of time zero (m; default: the highest of
                   // the final surface and sea level)
  double frequency = 30; // Peak frequency of the Ricker wavelet (Hz)
  double sample_interval = 2; // ms
  double length = 0; // Trace length (ms; 0: to the deepest basement plus
                    // the wavelet)
  double well_step = 0.5; // Depth step of the well logs (m)
  std::vector<SeismicSection> seismic;
  std::vector<SyntheticWell> wells;
  DepthMigrationInput migration;
};

/// Check the settings and fill the defaults (one value for all sediments,
/// porosity from [compaction]); on error write a message to log
bool setupSynthetic(SyntheticInput& in, int sediments,
  const Vec& compaction_porosity,
  const Vec& compaction_decay, std::ostream& log);

/// What the synthetics need of the run
class Facies;

struct SyntheticRun {
  const Strata* strata = nullptr;
  const Grid* top = nullptr; // Final surface
  double sealevel = 0; // At the end
  double cellside = 100, xorigin = 0, yorigin = 0, rotation = 0;
  // Layer first_layer + k is the deposit of step k (from 1), which ended at
  // times[k] (ka); times[0] is the start
  int first_layer = 0;
  std::vector<double> times;
  std::string folder; // Folder of the result
  std::vector<std::string> sources; // Provenance sources (copies of each
                                    // class); empty: none
  const Facies* facies = nullptr; // [[facies]]: class of every layer
};

/// Check that every section has nodes of a grid of nx x ny; else write a
/// message to log and return false
bool checkSections(const SyntheticInput& in, double cellside, int nx, int ny,
  std::ostream& log);

/// Make the synthetics and write their files; report to log. Returns
/// false if a file cannot be written.
bool writeSynthetics(const SyntheticInput& in, const SyntheticRun& run,
  std::ostream& log);

} // namespace stdsa
