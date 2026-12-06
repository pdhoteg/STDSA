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
    Sediment column: layers of sediment thicknesses

    A column holds, for every layer from the basement (layer 0) up, the
    thickness (m) of each sediment type. All columns of a run share the
    sediment types: their number and transportabilities are class-wide.

    A sediment "load" or layer is passed as a pointer to numSediments()
    thicknesses.

    Equivalent thickness: thickness divided by transportability, summed over
    the sediment types (easily transported sediment counts less).

    Groups (provenance): with a group size g > 1 the sediment types come in
    groups of g copies of one grain class (type k g + t is class k from
    source t). The copies of a class have the same transportability and
    are treated as one: removal, deposition and the mean transportability
    work on the class and split it among the copies in proportion.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

#include "types.h"

namespace stdsa {

class SedColumn {
public:
  /// Column with only a basement layer of thickness totalthick, split by
  /// fractions (equal parts if fractions is empty or adds to 0 or less)
  explicit SedColumn(float totalthick = 0.0F, const Vec& fractions = Vec());

  //////////////////////////// Sediment types ////////////////////////////

  /// Forget the sediment types (before a new run)
  static void resetSediments();

  /// Set the number of sediment types (once per run); transportabilities
  /// default to 100 * 2^(is / group size)
  static void setNumSediments(int nsed);

  /// Copies of each grain class (provenance); set before setNumSediments
  static void setGroupSize(int ngroup);

  /// Copies of each grain class (1 without provenance)
  static int groupSize() { return (int)ngroup_; }

  /// Number of grain classes (numSediments() / groupSize())
  static int numClasses() { return (int)(nsed_ / ngroup_); }

  /// Set transportabilities from grain diameters
  static void setSedTransFromDiam(const Vec& diam);

  /// Number of sediment types
  static int numSediments() { return (int)nsed_; }

  /// A load (one thickness per sediment type), all zero
  static std::vector<float> emptyLoad() { return std::vector<float>(nsed_, 0.0F); }

  /// Transportability of sediment type is
  static float trans(int is) { return trans_[is]; }

  /// Maximum transportability
  static float maxTrans();

  /// Multiply all transportabilities by factor (channels scale them during
  /// a channel advance and scale them back with 1 / factor)
  static void scaleTrans(float factor);

  /// All transportabilities (scaleTrans and back need not give the same
  /// values: a checkpoint keeps them as they are)
  static const std::vector<float>& transportabilities() { return trans_; }
  static void setTransportabilities(const std::vector<float>& t) {
    trans_ = t;
  }

  ////////////////////////////// Layers //////////////////////////////////

  /// Number of layers (including the basement)
  size_t nLayers() const { return thick_.size() / nsed_; }

  /// Thicknesses of the sediment types in a layer
  float* operator[](int layer) { return thick_.data() + (size_t)layer * nsed_; }
  const float* operator[](int layer) const {
    return thick_.data() + (size_t)layer * nsed_;
  }

  /// Thicknesses in a layer (nullptr if there is no such layer)
  float* sedAt(int layer);

  /// Thicknesses in the top layer
  float* sedTop() { return thick_.data() + (thick_.size() - nsed_); }

  /// Total thickness of a layer
  float thickAt(int layer) const;

  /// Total thickness of the top layer
  float thickTop() const { return thickAt((int)nLayers() - 1); }

  /// Equivalent thickness of a layer
  float eqThickAt(int layer) const;

  /// Equivalent thickness of the top layer
  float eqThickTop() const { return eqThickAt((int)nLayers() - 1); }

  /// Fraction of sediment is in the topmost layer with thickness
  /// (1 / numSediments() if all are empty)
  float significantTopFrac(int is) const;

  /// Set the number of layers; new layers have thick split equally
  void resize(size_t num, float thick = 0);

  /// Replace by num layers with thick split equally
  void assign(size_t num, float thick = 0);

  /// Add an empty top layer
  void push_back() { thick_.resize(thick_.size() + nsed_); }

  /// Remove the top layer (the basement stays)
  void remove_back();

  /////////////////////////// Erosion, deposition ////////////////////////

  /// Erode equiv (equivalent thickness) from the top down and add it to
  /// load; the top layer is included only if useextratop. Thickness removed
  /// is limited to erodmax. Return minus the thickness removed.
  float erode(float* load, float equiv, bool useextratop,
    float erodmax = 1.0E30);

  /// Erode thick (m) from the top down, removing emptied layers above the
  /// basement (the basement is never reduced)
  void erodeAll(float thick);

  /// Erode thickness (m) from the top down into load, removing emptied
  /// layers; the basement supplies what is left with its fractions (it is
  /// not reduced). Return the thickness left (0 unless the basement is
  /// empty).
  float erodeThickness(float* load, float thickness);

  /// Remove equiv from the top layer into load, finest (most transportable)
  /// first. equiv decreases. Return minus the thickness removed.
  float remove(float* load, float& equiv);

  /// Deposit equiv from load into the top layer, coarsest first, at most
  /// deposmax (m). load and equiv decrease. Return the thickness deposited.
  float deposit(float* load, float& equiv, float deposmax = 1E30);

  /// Deposit thickness (m) from load into the top layer, coarsest first or
  /// in proportion to load. thickness decreases to what is left. Return
  /// the thickness deposited.
  float depositThickness(float* load, float& thickness,
    bool coarsefirst = true);

  /// Deposit all of load into the top layer and empty load. Return the
  /// thickness deposited.
  float depositAll(float* load) {
    float* sedtop = sedTop();
    float transferred = 0;
    for (unsigned is = 0; is < nsed_; is++) {
      sedtop[is] += load[is];
      transferred += load[is];
      load[is] = 0;
    }
    return transferred;
  }

  /// Add load to the top layer (load is not changed)
  void aggrade(const float* load);

  /// Move the column top from oldtop to top: erode, or deposit with frac
  void newTop(float oldtop, float top, const float* frac);

  /////////////////// Operations on one layer or load ////////////////////

  // (Inline: called for every node in the inner loops)
  static float sum(const float* sed) {
    float total = 0;
    for (unsigned is = 0; is < nsed_; is++)
      total += sed[is];
    return total;
  }
  static float equivOf(const float* sed) {
    float equiv = 0;
    for (unsigned is = 0; is < nsed_; is++)
      equiv += sed[is] / trans_[is];
    return equiv;
  }
  static void fill(float* sed, float val = 0) {
    for (unsigned is = 0; is < nsed_; is++)
      sed[is] = val;
  }
  static void copy(float* sedto, const float* sedfm) {
    for (unsigned is = 0; is < nsed_; is++)
      sedto[is] = sedfm[is];
  }
  static void add(float* sedto, const float* sedadd) {
    for (unsigned is = 0; is < nsed_; is++)
      sedto[is] += sedadd[is];
  }
  static void mult(float* sed, float fact) {
    for (unsigned is = 0; is < nsed_; is++)
      sed[is] *= fact;
  }
  /// sedto += sedadd * fact
  static void addMult(float* sedto, const float* sedadd, float fact) {
    for (unsigned is = 0; is < nsed_; is++)
      sedto[is] += sedadd[is] * fact;
  }
  /// Fractions of sed (copy of sed if it adds to 0 or less)
  static void normalize(float* normfrac, const float* sed);
  /// Weighted harmonic mean of the transportabilities
  static float transMean(const float* sed);

private:
  /// Whether all thicknesses of a layer are 0
  bool isEmptyLayer(int layer) const;

  /// Sort order of the sediment types by increasing transportability
  /// (with groups: of the grain classes)
  static void makeIord();

  // The same with groups of copies of a class (group size above 1)
  float removeGroups(float* load, float& equiv);
  float depositGroups(float* load, float& equiv, float deposmax);
  float depositThicknessGroups(float* load, float& thickness);
  static float transMeanGroups(const float* sed);

  static unsigned int nsed_; // Number of sediment types
  static unsigned int ngroup_; // Copies of each grain class
  static std::vector<float> trans_; // Transportabilities
  static std::vector<int> iord_; // Types by increasing transportability

  std::vector<float> thick_; // nsed_ thicknesses per layer, basement first
};

} // namespace stdsa
