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
    Provenance tracking ([provenance]): sediment tagged by where it came
    from

    Every place sediment enters the model is a source with a name: the
    basement (and what is eroded from it), each channel source, each
    growth group, the pelagic rain and each bedrock unit with its own
    fractions. Sources with the same name are one source. Each grain class
    is carried as one copy per source (types of Strata: type k g + t is
    class k from source t), so a source's sediment keeps its name through
    every process; the copies of a class move together and are split in
    proportion. The result keeps the classes (SED1, ... summed over the
    sources) and adds, with every step, PROV_<NAME>: the part of the top
    layer that came from each source.

    setupProvenance (after the run file is read, before the columns are
    made) names the sources; expandProvenance turns every per-sediment
    setting into per-copy settings (values repeated, sediment numbers to
    all copies, source compositions into their own copy).
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "../core/strata.h"
#include "../core/types.h"

namespace stdsa {

struct ModelInput;
struct Measure;

struct ProvenanceInput {
  bool on = false; // A [provenance] table is given
  std::string basement = "basement"; // basement: the basement and the
                                     // initial deposits
  std::vector<std::string> channel; // channel: one per channel source, all
                                    // groups in file order (or one for
                                    // all; default channel1, channel2, ...)
  std::vector<std::string> turbidity; // turbidity_current: the same for the
                                      // sources of [[turbidity_current]]
                                      // (default turbidity1, turbidity2, ...)
  std::vector<std::string> growth; // growth: one per [[growth]] group (or
                                   // one; default "growth")
  std::string pelagic = "pelagic"; // pelagic: the pelagic rain
  std::vector<std::string> bedrock_unit; // bedrock_unit: one per unit
                                         // (default: basement)

  // Filled by setupProvenance
  std::vector<std::string> sources; // Source names, in order (copy t)
  std::vector<int> channel_source; // Source of each channel source
  std::vector<int> turbidity_source; // Of each turbidity current source
  std::vector<int> growth_source; // Of each growth group
  int pelagic_source = 0;
  std::vector<int> unit_source; // Of each bedrock unit
  int nclass = 0; // Grain classes
  Vec diameters; // Of the grain classes (mm)
};

/// Name the sources (in.provenance.sources) of a run with nclass grain
/// classes; false and a message on log on an error
bool setupProvenance(ModelInput& in, int nclass, std::ostream& log);

/// Spread values per grain class (fractions) over copies: copy t of class
/// k gets fracs(k) for t == source, 0 for other copies
Vec intoSource(const Vec& fracs, int source, int ngroup);

/// Turn the per-sediment settings of a run into per-copy settings (call
/// once, after the result header is written with the class diameters);
/// false and a message on log on an error
bool expandProvenance(ModelInput& in, std::ostream& log);

/// Turn the sediments and sources of measures into copies; false and err
/// on an unknown source
bool expandMeasures(const ProvenanceInput& p, std::vector<Measure>& m,
  std::string& err);

/// Part of the top layer (the topmost with sediment) that came from source
/// t, at every node
void sourceFraction(const Strata& strata, int t, Grid& frac);

/// Volume (m3 per m2 of cell, i.e. thickness summed) of each source in the
/// deposit (above the basement) of every column
std::vector<double> sourceVolumes(const Strata& strata);

/// Keyword of the map of a source: PROV_ and the name in capitals
std::string sourceKeyword(const std::string& name);

} // namespace stdsa
