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
    Provenance tracking
\*---------------------------------------------------------------------------*/

#include "provenance.h"

#include <algorithm>
#include <cctype>
#include <ostream>

#include "measures.h"
#include "model_input.h"

namespace stdsa {

namespace {

bool validName(const std::string& s) {
  if (s.empty() || s.size() > 24)
    return false;
  for (char c : s)
    if (!std::isalnum((unsigned char)c) && c != '_')
      return false;
  return true;
}

/// Names of n things from a list of none (default name, numbered when
/// numbered), one (for all) or n
bool namesOf(const std::vector<std::string>& given, size_t n,
    const std::string& def, bool numbered, const char* what,
    std::vector<std::string>& out, std::ostream& log) {
  out.clear();
  if (given.size() > 1 && given.size() != n) {
    log << "ERROR: [provenance] " << what << " needs one name, or one per "
      << (std::string(what) == "channel" ? "channel source" :
        std::string(what) == "growth" ? "[[growth]] group" :
        "[[bedrock_unit]]") << " (" << n << ")" << std::endl;
    return false;
  }
  for (size_t i = 0; i < n; i++)
    out.push_back(given.empty() ? (numbered ? def + std::to_string(i + 1) :
      def) : given.size() == 1 ? given[0] : given[i]);
  for (const std::string& s : out)
    if (!validName(s)) {
      log << "ERROR: [provenance] " << what << ": '" << s << "' is not a "
        "name (letters, digits and _, at most 24)" << std::endl;
      return false;
    }
  return true;
}

int sourceIndex(std::vector<std::string>& sources, const std::string& s) {
  auto it = std::find(sources.begin(), sources.end(), s);
  if (it != sources.end())
    return (int)(it - sources.begin());
  sources.push_back(s);
  return (int)sources.size() - 1;
}

/// Values per class to values per copy (repeated); empty and one value
/// stay
bool repeat(Vec& v, int nclass, int g, const char* what, std::ostream& log) {
  if (v.n_elem <= 1)
    return true;
  if ((int)v.n_elem != nclass) {
    log << "ERROR: " << what << " needs one value per sediment (" << nclass
      << ")" << std::endl;
    return false;
  }
  Vec out(nclass * g);
  for (int k = 0; k < nclass; k++)
    for (int t = 0; t < g; t++)
      out(k * g + t) = v(k);
  v = out;
  return true;
}

/// Sediment numbers (from 1) to the numbers of all their copies
bool allCopies(Vec& ids, int nclass, int g, const char* what,
    std::ostream& log) {
  Vec out(ids.n_elem * g);
  for (size_t i = 0; i < ids.n_elem; i++) {
    int k = (int)ids(i) - 1;
    if (ids(i) != (float)(int)ids(i) || k < 0 || k >= nclass) {
      log << "ERROR: " << what << " must list sediment numbers 1 to " <<
        nclass << std::endl;
      return false;
    }
    for (int t = 0; t < g; t++)
      out(i * g + t) = (float)(k * g + t + 1);
  }
  ids = out;
  return true;
}

} // namespace

Vec intoSource(const Vec& fracs, int source, int g) {
  Vec out(fracs.n_elem * g, arma::fill::zeros);
  for (size_t k = 0; k < fracs.n_elem; k++)
    out(k * g + source) = fracs(k);
  return out;
}

bool setupProvenance(ModelInput& in, int nclass, std::ostream& log) {
  ProvenanceInput& p = in.provenance;
  p.sources.clear();
  p.nclass = nclass;
  if (!in.continue_from.empty()) {
    log << "ERROR: [provenance] cannot be used with continue_from (the "
      "result keeps no sources)" << std::endl;
    return false;
  }
  if (!validName(p.basement)) {
    log << "ERROR: [provenance] basement: '" << p.basement << "' is not a "
      "name (letters, digits and _, at most 24)" << std::endl;
    return false;
  }
  sourceIndex(p.sources, p.basement);

  size_t nsrc = 0;
  for (const Grid& s : in.channel.sources)
    nsrc += s.n_cols;
  std::vector<std::string> names;
  if (!namesOf(p.channel, nsrc, "channel", true, "channel", names, log))
    return false;
  p.channel_source.clear();
  for (const std::string& s : names)
    p.channel_source.push_back(sourceIndex(p.sources, s));

  if (!namesOf(p.growth, in.growth.factor.n_elem, "growth", false, "growth",
      names, log))
    return false;
  p.growth_source.clear();
  for (const std::string& s : names)
    p.growth_source.push_back(sourceIndex(p.sources, s));

  if (!validName(p.pelagic)) {
    log << "ERROR: [provenance] pelagic: '" << p.pelagic << "' is not a "
      "name (letters, digits and _, at most 24)" << std::endl;
    return false;
  }
  p.pelagic_source = pelagicOn(in.pelagic) ?
    sourceIndex(p.sources, p.pelagic) : 0;

  const BedrockUnitInput& b = in.bedrock;
  if (!namesOf(p.bedrock_unit, b.size(), p.basement, false, "bedrock_unit",
      names, log))
    return false;
  p.unit_source.clear();
  for (size_t u = 0; u < names.size(); u++) {
    bool own = u < b.fractions.size() && !b.fractions[u].empty();
    if (names[u] != p.basement && !own) {
      log << "ERROR: [provenance] bedrock_unit " << u + 1 << " ('" <<
        names[u] << "') needs its own fractions in [[bedrock_unit]]" <<
        std::endl;
      return false;
    }
    p.unit_source.push_back(sourceIndex(p.sources, names[u]));
  }
  for (size_t i = 0; i < p.sources.size(); i++)
    for (size_t j = 0; j < i; j++)
      if (sourceKeyword(p.sources[i]) == sourceKeyword(p.sources[j])) {
        log << "ERROR: [provenance] sources '" << p.sources[j] << "' and '"
          << p.sources[i] << "' differ only in capitals" << std::endl;
        return false;
      }
  log << "Provenance: " << p.sources.size() << " source(s):";
  for (const std::string& s : p.sources)
    log << " " << s;
  log << std::endl;
  if (p.sources.size() < 2)
    log << "WARNING: [provenance] with a single source tells nothing" <<
      std::endl;
  return true;
}

bool expandProvenance(ModelInput& in, std::ostream& log) {
  ProvenanceInput& p = in.provenance;
  int nclass = p.nclass;
  int g = (int)p.sources.size();
  p.diameters = in.sed_diameters.head(nclass);
  in.sed_diameters = p.diameters;
  if (!repeat(in.sed_diameters, nclass, g, "[sediments] diameters", log))
    return false;
  if (nclass == 1) // repeat leaves one value
    in.sed_diameters = Vec(g, arma::fill::value(p.diameters(0)));

  // Channel sources: each source's sediment into its own copy
  size_t isrc = 0;
  for (Grid& tab : in.channel.sources) {
    if (tab.n_cols == 0)
      continue;
    Grid out(3 + nclass * g, tab.n_cols, arma::fill::zeros);
    for (arma::uword j = 0; j < tab.n_cols; j++, isrc++) {
      for (int r = 0; r < 3 && r < (int)tab.n_rows; r++)
        out(r, j) = tab(r, j);
      int t = p.channel_source[isrc];
      for (int k = 0; k < nclass && 3 + k < (int)tab.n_rows; k++)
        out(3 + k * g + t, j) = tab(3 + k, j);
    }
    tab = out;
  }

  // Growth: the copy of its source
  GrowthInput& gr = in.growth;
  for (size_t i = 0; i < gr.sed_id.n_elem; i++) {
    int k = (int)(gr.sed_id(i) + 0.5F) - 1;
    if (k < 0 || k >= nclass) {
      log << "ERROR: [[growth]] group " << i + 1 << ": sed_id (" <<
        gr.sed_id(i) << ") must be a sediment, 1 to " << nclass <<
        std::endl;
      return false;
    }
    gr.sed_id(i) = (float)(k * g + p.growth_source[i] + 1);
  }

  // Pelagic rain: its own copy; the carbonate of every source dissolves
  PelagicInput& pe = in.pelagic;
  for (Vec* v : {&pe.composition, &pe.hemipelagic_composition})
    if (!v->empty()) {
      if ((int)v->n_elem != nclass) {
        log << "ERROR: [pelagic] composition needs one value per sediment ("
          << nclass << ")" << std::endl;
        return false;
      }
      *v = intoSource(*v, p.pelagic_source, g);
    }
  if (!allCopies(pe.carbonate, nclass, g, "[pelagic] carbonate", log) ||
      !allCopies(in.karst.soluble, nclass, g, "[karst] soluble", log))
    return false;

  // Cementation: each copy into the same copy of its cemented class
  CementationInput& ce = in.cementation;
  if (ce.from.n_elem != ce.to.n_elem) {
    log << "ERROR: [cementation] needs one to for each from" << std::endl;
    return false;
  }
  Vec from(ce.from.n_elem * g), to(ce.to.n_elem * g);
  for (size_t i = 0; i < ce.from.n_elem; i++) {
    int a = (int)ce.from(i) - 1, b = (int)ce.to(i) - 1;
    if (a < 0 || a >= nclass || b < 0 || b >= nclass) {
      log << "ERROR: [cementation] from and to must be sediment numbers 1 "
        "to " << nclass << std::endl;
      return false;
    }
    for (int t = 0; t < g; t++) {
      from(i * g + t) = (float)(a * g + t + 1);
      to(i * g + t) = (float)(b * g + t + 1);
    }
  }
  ce.from = from;
  ce.to = to;

  // Values per sediment
  const std::pair<Vec*, const char*> vecs[] = {
    {&in.compaction.porosity, "[compaction] porosity"},
    {&in.compaction.decay, "[compaction] decay_length"},
    {&in.backstrip.grain_density, "[backstrip] grain_density"},
    {&in.synthetic.matrix_velocity, "[synthetic] matrix_velocity"},
    {&in.synthetic.grain_density, "[synthetic] grain_density"},
    {&in.synthetic.porosity, "[synthetic] porosity"},
    {&in.synthetic.decay, "[synthetic] decay_length"},
    {&in.slope_failure.critical_angle, "[slope_failure] critical_angle"},
    {&in.tide.critical_velocity, "[tide] critical_velocity"}};
  for (const auto& v : vecs)
    if (!repeat(*v.first, nclass, g, v.second, log))
      return false;

  // Bedrock units with their own fractions: into the unit's copy
  BedrockUnitInput& bu = in.bedrock;
  for (size_t u = 0; u < bu.fractions.size(); u++) {
    Vec& f = bu.fractions[u];
    if (f.empty())
      continue;
    if ((int)f.n_elem != nclass) {
      log << "ERROR: [[bedrock_unit]] " << u + 1 << ": fractions needs " <<
        nclass << " values" << std::endl;
      return false;
    }
    f = intoSource(f, p.unit_source[u], g);
  }
  return true;
}

bool expandMeasures(const ProvenanceInput& p, std::vector<Measure>& ms,
    std::string& err) {
  int g = (int)p.sources.size();
  for (Measure& m : ms) {
    std::vector<bool> src(g, m.sources.empty());
    for (const std::string& s : m.sources) {
      auto it = std::find(p.sources.begin(), p.sources.end(), s);
      if (it == p.sources.end()) {
        err = "measure '" + m.name + "': '" + s + "' is not a source of "
          "[provenance]";
        return false;
      }
      src[it - p.sources.begin()] = true;
    }
    std::vector<int> ids;
    for (int k = 0; k < p.nclass; k++) {
      bool chosen = m.sediments.empty() ||
        std::find(m.sediments.begin(), m.sediments.end(), k + 1) !=
        m.sediments.end();
      if (!chosen)
        continue;
      for (int t = 0; t < g; t++)
        if (src[t])
          ids.push_back(k * g + t + 1);
    }
    m.sediments = ids;
    if (ids.empty()) // No sediment: a number no sediment has
      m.sediments.push_back(p.nclass * g + 1);
    m.sources.clear();
  }
  return true;
}

void sourceFraction(const ColumnGrid& columns, int t, Grid& frac) {
  int nx = columns.numCols(), ny = columns.numRows();
  int g = SedColumn::groupSize(), nclass = SedColumn::numClasses();
  frac.zeros(nx, ny);
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      const SedColumn& col = columns(ix, iy);
      for (int layer = (int)col.nLayers() - 1; layer >= 0; layer--) {
        float thick = col.thickAt(layer);
        if (!(thick > 0))
          continue;
        const float* sed = col[layer];
        float s = 0;
        for (int k = 0; k < nclass; k++)
          s += sed[k * g + t];
        frac(ix, iy) = s / thick;
        break;
      }
    }
}

std::vector<double> sourceVolumes(const ColumnGrid& columns) {
  int g = SedColumn::groupSize(), nsed = SedColumn::numSediments();
  std::vector<double> v(g, 0.0);
  for (int iy = 0; iy < columns.numRows(); iy++)
    for (int ix = 0; ix < columns.numCols(); ix++) {
      const SedColumn& col = columns(ix, iy);
      for (int layer = 1; layer < (int)col.nLayers(); layer++) {
        const float* sed = col[layer];
        for (int is = 0; is < nsed; is++)
          v[is % g] += sed[is];
      }
    }
  return v;
}

std::string sourceKeyword(const std::string& name) {
  std::string k = "PROV_";
  for (char c : name)
    k += (char)std::toupper((unsigned char)c);
  return k;
}

} // namespace stdsa
