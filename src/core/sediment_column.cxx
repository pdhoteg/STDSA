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
\*---------------------------------------------------------------------------*/

#include "sediment_column.h"
#include "detmath.h"

#include <cassert>

using namespace std;

namespace stdsa {

unsigned int SedColumn::nsed_ = 0;
unsigned int SedColumn::ngroup_ = 1;
vector<float> SedColumn::trans_;
vector<int> SedColumn::iord_;

SedColumn::SedColumn(float totalthick, const Vec& fractions) {
  assert(nsed_ > 0);
  thick_.assign(nsed_, totalthick / nsed_);
  if (!fractions.empty()) {
    assert(fractions.n_elem == nsed_);
    float sum = 0.0F;
    for (float frac : fractions)
      sum += frac;
    if (sum > 0.0F) {
      for (int is = 0; is < (int)nsed_; is++)
        thick_[is] = fractions[is] / sum * totalthick;
    }
  }
}

//////////////////////////// Sediment types ////////////////////////////

void SedColumn::resetSediments() {
  nsed_ = 0;
  ngroup_ = 1;
  trans_.clear();
  iord_.clear();
}

void SedColumn::setNumSediments(int nsed) {
  assert(nsed_ == 0); // Once per run
  assert(nsed > 0);
  nsed_ = nsed;
  trans_.resize(nsed_);
  iord_.resize(nsed_);
  for (int is = 0; is < (int)nsed_; is++) {
    trans_[is] = (float)(100.0 * dm::pow(2.0, is / (int)ngroup_));
    iord_[is] = is;
  }
  if (ngroup_ > 1)
    makeIord();
}

void SedColumn::setGroupSize(int ngroup) {
  assert(nsed_ == 0); // Before setNumSediments
  assert(ngroup > 0);
  ngroup_ = ngroup;
}

void SedColumn::setSedTransFromDiam(const Vec& diam) {
  assert(nsed_ > 0);
  for (int is = 0; is < (int)nsed_; is++) {
    assert(diam(is) > 0);
    trans_[is] = diam(is) <= 10000.0F ?
      100.0F / dm::pow(diam(is), 0.30103) : // 100 * 2^(-log10(diam))
      62500.0F / diam(is); // Negligible for large particles
  }
  makeIord();
}

float SedColumn::maxTrans() {
  assert(nsed_ > 0);
  float max = trans_[0];
  for (int is = 1; is < (int)nsed_; is++) {
    if (max < trans_[is])
      max = trans_[is];
  }
  return max;
}

void SedColumn::scaleTrans(float factor) {
  for (float& t : trans_)
    t *= factor;
}

// Selection sort by increasing transportability
void SedColumn::makeIord() {
  if (ngroup_ > 1) { // Grain classes, by the first copy of each
    int nclass = (int)(nsed_ / ngroup_);
    iord_.resize(nclass);
    for (int i = 0; i < nclass; i++)
      iord_[i] = i;
    for (int i = 0; i < nclass; i++) {
      float tmin = trans_[iord_[i] * ngroup_];
      int imin = i;
      for (int j = i + 1; j < nclass; j++) {
        if (trans_[iord_[j] * ngroup_] < tmin) {
          tmin = trans_[iord_[j] * ngroup_];
          imin = j;
        }
      }
      if (imin != i)
        swap(iord_[i], iord_[imin]);
    }
    return;
  }
  iord_.resize(nsed_);
  for (int i = 0; i < (int)nsed_; i++)
    iord_[i] = i;
  for (int i = 0; i < (int)nsed_; i++) {
    float tmin = trans_[iord_[i]];
    int imin = i;
    for (int j = i + 1; j < (int)nsed_; j++) {
      if (trans_[iord_[j]] < tmin) {
        tmin = trans_[iord_[j]];
        imin = j;
      }
    }
    if (imin != i)
      swap(iord_[i], iord_[imin]);
  }
}

////////////////////////////// Layers //////////////////////////////////

float* SedColumn::sedAt(int layer) {
  if ((size_t)layer * nsed_ >= thick_.size())
    return nullptr;
  return thick_.data() + (size_t)layer * nsed_;
}

float SedColumn::thickAt(int layer) const {
  const float* sed = (*this)[layer];
  float thickness = 0;
  for (int is = 0; is < (int)nsed_; is++)
    thickness += sed[is];
  return thickness;
}

float SedColumn::eqThickAt(int layer) const {
  const float* sed = (*this)[layer];
  float equiv = 0;
  for (int is = 0; is < (int)nsed_; is++)
    equiv += sed[is] / trans_[is];
  return equiv;
}

bool SedColumn::isEmptyLayer(int layer) const {
  const float* sed = (*this)[layer];
  for (int is = 0; is < (int)nsed_; is++) {
    if (sed[is] != 0)
      return false;
  }
  return true;
}

float SedColumn::significantTopFrac(int is) const {
  int layer = (int)nLayers();
  while (layer != 0) {
    layer--;
    float thick = thickAt(layer);
    if (thick <= 0)
      continue;
    return (*this)[layer][is] / thick;
  }
  return 1.0F / nsed_; // All empty: generic fraction
}

void SedColumn::resize(size_t num, float thick) {
  thick_.resize(nsed_ * num, thick / nsed_);
}

void SedColumn::assign(size_t num, float thick) {
  thick_.assign(nsed_ * num, thick / nsed_);
}

void SedColumn::remove_back() {
  if (thick_.size() >= 2 * nsed_)
    thick_.resize(thick_.size() - nsed_);
}

/////////////////////////// Erosion, deposition ////////////////////////

float SedColumn::erode(float* load, float equiv, bool useextratop,
  float erodmax) {
  float transferred = 0;
  int layer = (int)nLayers();
  assert(layer != 0); // At least the basement

  // Top layer
  if (useextratop) {
    layer--;
    transferred = remove(load, equiv);
    if (equiv == 0)
      return transferred;
  }

  // Layers below, down to the basement
  while (layer != 0) {
    layer--;
    // An empty layer above the basement changes nothing (equiv >= 0)
    if (layer > 0 && isEmptyLayer(layer))
      continue;
    float eqthick = eqThickAt(layer);
    float thick = thickAt(layer);
    if (eqthick > equiv) { // Layer supplies all that is left
      if (layer == 0) { // Basement: its fractions, not reduced
        float transmean = transMean((*this)[0]);
        float totalload = equiv * transmean;
        if (-(transferred - totalload) > erodmax)
          totalload = erodmax + transferred; // Limit due to erodmax
        transferred -= totalload;
        vector<float> basefrac(nsed_);
        normalize(basefrac.data(), (*this)[0]);
        addMult(load, basefrac.data(), totalload);
      }
      else { // Part of the layer
        float frac = equiv / eqthick;
        if (-(transferred - thick * frac) > erodmax && thick > 0)
          frac = (erodmax + transferred) / thick; // Limit due to erodmax
        transferred -= thick * frac;
        addMult(load, (*this)[layer], frac);
        mult((*this)[layer], 1.0F - frac);
      }
      break; // Done
    }
    else { // Whole layer (unless limited by erodmax)
      float frac = 1.0F;
      if (-(transferred - thick) > erodmax && thick > 0)
        frac = (erodmax + transferred) / thick; // Limit due to erodmax
      equiv -= eqthick * frac;
      addMult(load, (*this)[layer], frac);
      transferred -= thick * frac;
      mult((*this)[layer], 1.0F - frac);
    }
  }
  return transferred;
}

void SedColumn::erodeAll(float thick) {
  int layer = (int)nLayers();
  assert(layer != 0); // At least the basement
  while (layer > 1) {
    layer--;
    float thicklayer = thickAt(layer);
    if (thicklayer <= 0) { // Empty layer
      remove_back();
    }
    else if (thicklayer <= thick) { // Whole layer
      thick -= thicklayer;
      remove_back();
    }
    else { // Part of the layer
      float frac = thick / thicklayer;
      mult((*this)[layer], 1.0F - frac);
      break;
    }
  }
}

float SedColumn::erodeThickness(float* load, float thickness) {
  int layer = (int)nLayers();
  assert(layer != 0); // At least the basement

  // Layers above the basement
  while (layer > 1 && thickness > 0) {
    layer--;
    float thicklayer = thickAt(layer);
    if (thicklayer <= 0) { // Empty layer
      remove_back();
    }
    else if (thicklayer <= thickness) { // Whole layer
      const float* layerload = (*this)[layer];
      thickness -= thicklayer;
      for (int is = 0; is < (int)nsed_; is++)
        load[is] += layerload[is];
      remove_back();
    }
    else { // Part of the layer
      float frac = thickness / thicklayer;
      const float* layerload = (*this)[layer];
      for (int is = 0; is < (int)nsed_; is++)
        load[is] += layerload[is] * frac;
      mult((*this)[layer], 1.0F - frac);
      thickness = 0;
    }
  }

  // Basement
  if (thickness > 0) {
    const float* layerload = (*this)[0];
    float total = sum(layerload);
    if (total > 0) {
      for (int is = 0; is < (int)nsed_; is++)
        load[is] += layerload[is] / total * thickness;
      thickness = 0;
    }
  }
  return thickness;
}

float SedColumn::remove(float* load, float& equiv) {
  if (ngroup_ > 1)
    return removeGroups(load, equiv);
  float transferred = 0;
  float* sedtop = sedTop();
  int ind = nsed_;
  while (ind != 0 && equiv > 0) {
    ind--;
    int is = iord_[ind];
    if (sedtop[is] / trans_[is] > equiv) { // Part
      sedtop[is] -= equiv * trans_[is];
      load[is] += equiv * trans_[is];
      transferred -= equiv * trans_[is];
      equiv = 0;
      break;
    }
    else { // All
      equiv -= sedtop[is] / trans_[is];
      load[is] += sedtop[is];
      transferred -= sedtop[is];
      sedtop[is] = 0;
    }
  }
  return transferred;
}

float SedColumn::deposit(float* load, float& equiv, float deposmax) {
  if (ngroup_ > 1)
    return depositGroups(load, equiv, deposmax);
  float transferred = 0;
  float* sedtop = sedTop();

  float sumequiv = 0;
  for (int is = 0; is < (int)nsed_; is++)
    sumequiv += load[is] / trans_[is];
  if (sumequiv <= 0)
    return 0; // No load
  if (equiv <= 0)
    return 0; // Nothing to deposit

  float fracdepo = equiv / sumequiv;
  if (fracdepo < 1.0F) { // Part of the load
    for (int is = 0; is < (int)nsed_; is++) {
      if (load[is] / trans_[is] < equiv) { // All of load[is] (times fracdepo)
        float transis = load[is] * fracdepo;
        if (transferred + transis > deposmax)
          transis = deposmax - transferred;
        sedtop[is] += transis;
        transferred += transis;
        load[is] -= transis;
        equiv -= transis / trans_[is];
      }
      else { // Part of load[is] that satisfies equiv
        float transis = equiv * trans_[is];
        if (transferred + transis > deposmax)
          transis = deposmax - transferred;
        sedtop[is] += transis;
        transferred += transis;
        load[is] -= transis;
        equiv -= transis / trans_[is];
        break;
      }
    }
    if (equiv < 0)
      equiv = 0; // Rounding
  }
  else { // All of the load (limited by deposmax)
    float totalload = sum(load);
    float frac = 1.0F;
    if (deposmax < totalload && totalload > 0)
      frac = deposmax / totalload;
    for (int is = 0; is < (int)nsed_; is++) {
      equiv -= load[is] * frac / trans_[is];
      sedtop[is] += load[is] * frac;
      transferred += load[is] * frac;
      load[is] *= 1.0F - frac;
    }
  }
  return transferred;
}

float SedColumn::depositThickness(float* load, float& thickness,
  bool coarsefirst) {
  float transferred = 0;
  if (thickness <= 0)
    return transferred;
  float loadtotal = sum(load);
  if (loadtotal <= 0)
    return transferred;

  float* sedtop = sedTop();
  if (coarsefirst && ngroup_ > 1)
    return depositThicknessGroups(load, thickness);
  if (coarsefirst) {
    for (int is = 0; is < (int)nsed_; is++) {
      if (load[is] <= 0)
        continue;
      if (thickness > load[is]) { // All of this type
        float transis = load[is];
        load[is] = 0;
        sedtop[is] += transis;
        thickness -= transis;
        transferred += transis;
      }
      else { // Part of this type, then done
        float fracdepo = thickness / load[is];
        float transis = load[is] * fracdepo;
        load[is] -= transis;
        sedtop[is] += transis;
        thickness = 0;
        transferred += transis;
        break;
      }
    }
  }
  else {
    float fracdepo = thickness / loadtotal;
    if (fracdepo > 1.0F)
      fracdepo = 1.0F;
    for (int is = 0; is < (int)nsed_; is++) {
      float transis = load[is] * fracdepo;
      load[is] -= transis;
      sedtop[is] += transis;
      thickness -= transis;
      transferred += transis;
    }
  }
  return transferred;
}

void SedColumn::aggrade(const float* load) {
  float* sedtop = sedTop();
  for (int is = 0; is < (int)nsed_; is++)
    sedtop[is] += load[is];
}

void SedColumn::newTop(float oldtop, float top, const float* frac) {
  float delt = top - oldtop;
  if (delt <= 0) {
    erodeAll(-delt);
  }
  else {
    float* sedtop = sedTop();
    for (int is = 0; is < (int)nsed_; is++)
      sedtop[is] += delt * frac[is];
  }
}

/////////////////// Operations on one layer or load ////////////////////

void SedColumn::normalize(float* normfrac, const float* sed) {
  copy(normfrac, sed);
  float total = sum(sed);
  if (total <= 0)
    return;
  mult(normfrac, 1.0F / total);
}

float SedColumn::transMean(const float* sed) {
  if (ngroup_ > 1)
    return transMeanGroups(sed);
  vector<float> normfrac(nsed_);
  normalize(normfrac.data(), sed);
  float fnum = 1.0F; // Product of the transportabilities
  float fdenom = 0;
  for (int is = 0; is < (int)nsed_; is++) {
    fnum *= trans_[is];
    float term = normfrac[is];
    for (int js = 0; js < (int)nsed_; js++) {
      if (js != is)
        term *= trans_[js];
    }
    fdenom += term;
  }
  if (fnum == 0)
    return 0; // A transportability is 0
  if (fdenom <= 0)
    return 0; // All sed are 0
  return fnum / fdenom;
}

/////////////////// Groups of copies of a grain class ///////////////////

namespace {

/// Sum of the copies of class k
inline float classSum(const float* sed, int k, int g) {
  float s = 0;
  for (int t = 0; t < g; t++)
    s += sed[k * g + t];
  return s;
}

/// Move part (0..1) of each copy of class k from sedfm to sedto; return
/// the thickness moved
inline float movePart(float* sedto, float* sedfm, int k, int g, float part) {
  float moved = 0;
  for (int t = 0; t < g; t++) {
    float x = sedfm[k * g + t] * part;
    sedfm[k * g + t] -= x;
    sedto[k * g + t] += x;
    moved += x;
  }
  return moved;
}

/// Move all copies of class k from sedfm to sedto; return the thickness
inline float moveAll(float* sedto, float* sedfm, int k, int g) {
  float moved = 0;
  for (int t = 0; t < g; t++) {
    sedto[k * g + t] += sedfm[k * g + t];
    moved += sedfm[k * g + t];
    sedfm[k * g + t] = 0;
  }
  return moved;
}

} // namespace

float SedColumn::removeGroups(float* load, float& equiv) {
  int g = (int)ngroup_;
  float transferred = 0;
  float* sedtop = sedTop();
  int ind = (int)iord_.size();
  while (ind != 0 && equiv > 0) {
    ind--;
    int k = iord_[ind];
    float tr = trans_[k * g];
    float have = classSum(sedtop, k, g);
    if (have / tr > equiv) { // Part
      transferred -= movePart(load, sedtop, k, g, equiv * tr / have);
      equiv = 0;
      break;
    }
    else { // All
      equiv -= have / tr;
      transferred -= moveAll(load, sedtop, k, g);
    }
  }
  return transferred;
}

float SedColumn::depositGroups(float* load, float& equiv, float deposmax) {
  int g = (int)ngroup_;
  int nclass = (int)(nsed_ / ngroup_);
  float transferred = 0;
  float* sedtop = sedTop();

  float sumequiv = 0;
  for (int k = 0; k < nclass; k++)
    sumequiv += classSum(load, k, g) / trans_[k * g];
  if (sumequiv <= 0)
    return 0; // No load
  if (equiv <= 0)
    return 0; // Nothing to deposit

  float fracdepo = equiv / sumequiv;
  if (fracdepo < 1.0F) { // Part of the load
    for (int k = 0; k < nclass; k++) {
      float tr = trans_[k * g];
      float have = classSum(load, k, g);
      if (!(have > 0))
        continue;
      bool all = have / tr < equiv; // All of the class (times fracdepo)
      float transk = all ? have * fracdepo : equiv * tr;
      if (transferred + transk > deposmax)
        transk = deposmax - transferred;
      float moved = movePart(sedtop, load, k, g, transk / have);
      transferred += moved;
      equiv -= moved / tr;
      if (!all)
        break;
    }
    if (equiv < 0)
      equiv = 0; // Rounding
  }
  else { // All of the load (limited by deposmax)
    float totalload = sum(load);
    float frac = 1.0F;
    if (deposmax < totalload && totalload > 0)
      frac = deposmax / totalload;
    for (int is = 0; is < (int)nsed_; is++) {
      equiv -= load[is] * frac / trans_[is];
      sedtop[is] += load[is] * frac;
      transferred += load[is] * frac;
      load[is] *= 1.0F - frac;
    }
  }
  return transferred;
}

float SedColumn::depositThicknessGroups(float* load, float& thickness) {
  int g = (int)ngroup_;
  int nclass = (int)(nsed_ / ngroup_);
  float transferred = 0;
  float* sedtop = sedTop();
  for (int k = 0; k < nclass; k++) {
    float have = classSum(load, k, g);
    if (have <= 0)
      continue;
    if (thickness > have) { // All of this class
      float moved = moveAll(sedtop, load, k, g);
      thickness -= moved;
      transferred += moved;
    }
    else { // Part of this class, then done
      transferred += movePart(sedtop, load, k, g, thickness / have);
      thickness = 0;
      break;
    }
  }
  return transferred;
}

float SedColumn::transMeanGroups(const float* sed) {
  int g = (int)ngroup_;
  int nclass = (int)(nsed_ / ngroup_);
  float total = sum(sed);
  float fnum = 1.0F; // Product of the transportabilities of the classes
  float fdenom = 0;
  for (int k = 0; k < nclass; k++) {
    fnum *= trans_[k * g];
    float term = total > 0 ? classSum(sed, k, g) / total : classSum(sed, k, g);
    for (int j = 0; j < nclass; j++) {
      if (j != k)
        term *= trans_[j * g];
    }
    fdenom += term;
  }
  if (fnum == 0)
    return 0; // A transportability is 0
  if (fdenom <= 0)
    return 0; // All sed are 0
  return fnum / fdenom;
}

} // namespace stdsa
