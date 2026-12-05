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
    Sub-basins: detection and filling with sediment
\*---------------------------------------------------------------------------*/

#include "basins.h"
#include "channel_paths.h"
#include "../core/grid_ops.h"
#include "../core/geometry.h"

#include <cassert>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>

using namespace std;

namespace stdsa {

/// Largest number of subbasins followed from one source
constexpr size_t kMaxSubBasins = 50;

/// Analyze a surface and return subbasins relative to an initial node
void findSubBasins(const Grid& z, const Point &source, SubBasins& subbas) {

  constexpr float eps = 0.00001F;

  int nx = z.n_rows;
  int ny = z.n_cols;
  subbas.ibasmap.set_size(size(z));
  subbas.ibasmap.fill(-1);
  
  Point dot = source;
  bool onbound = false;
  bool localhole = false;

  // Local minimum has been found

  // Grow up until no more upward ties
  int ibas = 0;
  int first_basin = 0;
  int ix, iy; // Nearest node
  float ceil = std::numeric_limits<float>::max();

  while (true) { // Loop while there are more subbasins
    bool ok = moveDotToLow(dot, z, onbound, localhole);
    if (onbound)
      break; // Dot spills out, no more subbasins

    nearestNode(dot, ix, iy, nx, ny);
    Node idotstart(ix, iy);
    Node sill_node;
    int first_covered = -1;
    spreadUp(idotstart, z, ceil, ibas, first_basin, subbas.ibasmap, sill_node, first_covered);
    float zminbasin = z(idotstart.x, idotstart.y);
    assert(sill_node.x >= 0 && sill_node.y >= 0);
    float zminbound = z(sill_node.x, sill_node.y);

    SubBasin bas; // New basin
    if (first_covered >= 0 && zminbound > subbas.baslist[first_covered].zsill)
      bas.idfm = first_covered;
    else
      bas.idfm = -1;
    bas.isill = sill_node;
    bas.zsill = zminbound;
    bas.sillonboundary = false;
    // If on boundary
    if (sill_node.y == 0 || sill_node.y == ny - 1 ||
      sill_node.x == 0 || sill_node.x == nx - 1) {
      bas.sillonboundary = true;
    }
    
    if (bas.sillonboundary) {
      subbas.baslist.push_back(bas);
      break; // Subbasin spills out on model boundary, no more subbasins
    }

    if (subbas.baslist.size() > kMaxSubBasins)
      break; // Too many subbasins

    // Define new starting dot from sill
    // Move one node down from sill toward no basin label
    //   Find 4 neighbors, no bounds check, but sill_node not on boundary
    std::vector<Node> neighbors;
    getAdjacentNodes4(sill_node, neighbors);
    bool found = false;
    for (const Node& id : neighbors) {
      if (z(id.x, id.y) < zminbound &&
        subbas.ibasmap(id.x, id.y) < 0) {
        found = true; // Found valid spill path
        sill_node = id; // sill_node is now the next spill node
      }
    }
    if (!found) { // Should not happen
      subbas.baslist.push_back(bas);
      break; // No more subbasins
    }

    // Basin has 0 volume?
    if (abs(zminbound - zminbasin) < eps) {
      // Continue with current basin but new start point
      dot = Point((float)(sill_node.x), (float)(sill_node.y));
      ceil = std::numeric_limits<float>::max(); // New ceiling
      continue;
    }

    // Continue to next basin
    dot = Point((float)(sill_node.x), (float)(sill_node.y));
    ceil = std::numeric_limits<float>::max(); // New ceiling
    ibas++;
    first_basin = ibas;
    subbas.baslist.push_back(bas);
    continue;

  }  // while (true) { // Loop while there are more subbasins
}

/// Write subbasins for debugging 
void writeSubBasins(const std::string &filename, const SubBasins& subbas) {
  ofstream of(filename, ios::out);
  ostream &os = of.is_open() ? of : cout;
  os << endl << "!Number of subbasins = " << subbas.baslist.size() << endl;
  os << "! i  sill(ix)  sill(iy)  zsill  onbound " << endl;
  for (int i = 0; i < subbas.baslist.size(); i++) {
    const SubBasin &bas = subbas.baslist[i];
    os << "!" << i << ": " << bas.isill.x << ", " << bas.isill.y <<
     ", " << bas.zsill << ", " << boolalpha << bas.sillonboundary << endl; 
  }
  os << "SUBBASIN_MAP =" << endl;
  os << subbas.ibasmap.t() << endl;
}

/// Move a dot to the next local low
/// Return true if found, false if reached boundary
bool moveDotToLow(Point& dot, const Grid& z,
  bool& onbound, bool& localhole) {
  float eps = 0.00001F;

  int ny = z.n_cols;
  int nx = z.n_rows;

  /// Find downslope local low
  // Find cell and slope at center
  int icell = (int)floor(dot.x);
  int jcell = (int)floor(dot.y);
  float sxlast = 2.0F * eps; // Last slope
  float sylast = 0.0F;
  float sx, sy; // Slopes
  slopeInCell(z, dot.x, dot.y, sx, sy);
  if (sx == 0.0F && sy == 0.0F) {
    sx = sxlast;
    sy = sylast;
  }
  else {
    sxlast = sx;
    sylast = sy;
  }
  // Move to edge (if not already on edge)
  Point dotprev = dot;
  Point dotprevprev = dot;
  bool moved = moveToEdge(dot, sx, sy);

  bool ok = true;

  int maxcount = (ny + nx) * 10;
  int icount = 0;
  while (ok && icount < maxcount) {
    ok = advanceDown(z, dot, onbound, localhole, sxlast, sylast);
    if (dot == dotprev || dot == dotprevprev) {
      localhole = true;
      break;
    }
    dotprevprev = dotprev;
    dotprev = dot;
    icount++;
  }

  if (onbound)
    return false; // No subbasins
  assert(localhole); // Must be local minimum

  return true;
}

/// Spread upward marking nodes until no more up ties,
/// then find lowest node on boundary (sill) unmark higher points
bool spreadUp(Node& idotstart, // Starting node
  const Grid& z, // surface
  float ceil, // ceiling
  const int ibas, // basin number to label
  const int first_basin, // first of previous basins to cover (<0 if none)
  IntGrid& ibasmap, // basin map (updated)
  Node& sill_node, // sill node (result)
  int& first_covered) { // earliest basin covered by this (result)

  int nx = z.n_rows;
  int ny = z.n_cols;

  // Build frontline from basins to cover (if any)
  NodeSet frontline; // Frontline
  addToFrontline(ibasmap, first_basin, ibas, frontline);

  // Add start point to the frontline
  frontline.insert(idotstart);

  NodeSet frontline_new; // Temporary new frontline

  // Spread up until no more up ties
  while (!frontline.empty()) {
    // Visit every idot in the frontline
    int ibastouched = -1; // Prior basin touched by this
    for (Node node : frontline) {
      bool ok = nodeUp(node, z, ceil, ibas, ibasmap, frontline, frontline_new,
        ibastouched);
      // If any point in frontline is adjacent to a previous basin
      // combine frontlines
      if (ibastouched >= 0) {
        assert(ibastouched < ibas);
        if (first_covered < 0 || first_covered > ibastouched) {
          addToFrontline(ibasmap, ibastouched, ibas, frontline_new);
          first_covered = ibastouched;
        }
      }
    }
    frontline = frontline_new;
    frontline_new.clear();
  }

  // Find lowest node with all following conditions:
  // 1. in basin
  // 2. either on model boundary or with lower adjacent out of basin
  float zminbasin = std::numeric_limits<float>::max();
  float zminbound = std::numeric_limits<float>::max();
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      bool isbound = false; // Whether node meets all conditions
      // If on basin boundary
      if (ibasmap(ix, iy) == ibas) { // If in basin
        if (zminbasin > z(ix, iy))
          zminbasin = z(ix, iy);
        if (ix == 0 || ix == nx - 1 ||
          iy == 0 || iy == ny - 1) // If on model boundary
          isbound = true;
        else {
          // If adjacent out of this basin and lower
          if (
            (ibasmap(ix - 1, iy) < 0 && z(ix - 1, iy) < z(ix, iy)) ||
            (ibasmap(ix, iy - 1) < 0 && z(ix, iy - 1) < z(ix, iy)) ||
            (ibasmap(ix + 1, iy) < 0 && z(ix + 1, iy) < z(ix, iy)) ||
            (ibasmap(ix, iy + 1) < 0 && z(ix, iy + 1) < z(ix, iy)) )
            isbound = true; // On basin boundary
        }
      }
      if (!isbound) // Not on model or basin boundary
        continue;
      // Node is on model or basin boundary
      if (zminbound > z(ix, iy)) {
        zminbound = z(ix, iy);
        sill_node = Node(ix, iy);
      }
      else if (zminbound == z(ix, iy)) {
        if (ix > 0 && ix < nx - 1 &&
          iy > 0 && iy < ny - 1) // If in interior of model
          sill_node = Node(ix, iy); // Prefer interior sill
      }
    } // for (ix...)
  } // for (iy...)

  bool ok = unlabelAbove(z, zminbound, ibas, ibasmap);

  return true;
}

/// Spread one node upward and notify if touching previous basin
bool nodeUp(const Node& node, // Node from frontline
  const Grid& z, // surface
  float ceil, // ceiling
  const int ibas, // sub basin number to label
  IntGrid& ibasmap, // sub basin map (updated)
  const NodeSet& frontline, // front line of nodes
  NodeSet& frontline_new, // new line of nodes (updated)
  int& ibastouched) { // Prior adjacent basin detected
  // Mark node as in basin and place allowed surriunding nodes around it

  int ny = z.n_cols;
  int nx = z.n_rows;
  ibastouched = -1;

  // Check if central node at or above ceiling
  assert(node.x >= 0 && node.x < nx &&
    node.y >= 0 && node.y < ny);

  if (z(node.x, node.y) >= ceil)
    return true;

  // Tag central node (assume within bounds)
  if (ibasmap(node.x, node.y) < 0)
    ibasmap(node.x, node.y) = ibas;

  std::vector<Node> neighbors;
  getAdjacentNodes4(node, neighbors);
  for (const Node& id : neighbors) {
    if (id.y < 0 || id.y >= ny ||
      id.x < 0 || id.x >= nx) {
      // Central node idot is on edge
      continue;
    }
    else if (frontline.count(id))
      continue; // Present elsewhere in frontline
    else if (frontline_new.count(id))
      continue; // Present elsewhere in frontline_new
    else if (ibasmap(id.x, id.y) >= 0) {
      if (ibasmap(id.x, id.y) != ibas)
        ibastouched = ibasmap(id.x, id.y);
      continue; // Already assigned
    }
    else if (z(id.x, id.y) > ceil)
      continue; // Above ceiling
    else if (z(id.x, id.y) < z(node.x, node.y)) {
      // Central node idot has down tie
      continue;
    }
    else { // Goes up or level, incorporate into frontline_new
      frontline_new.insert(id);
    }
  }

  return true;
}

/// Unlabel (set to -1) all ibas labeled nodes above a given ceiling value
/// Should be followed by frontline.clear()
bool unlabelAbove(const Grid& z, // surface
  const float ceil, const int ibas,
  IntGrid &ibasmap) {
  int ny = z.n_cols;
  int nx = z.n_rows;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      if (z(ix, iy) > ceil &&
        ibasmap(ix, iy) == ibas)
        ibasmap(ix, iy) = -1;
    }
  }
  return true;
}

/// Add to frontline from labels of one or more sub basins
void addToFrontline(const IntGrid& ibasmap,
  const int first_basin, const int last_basin, NodeSet& frontline) {
  int ny = ibasmap.n_cols;
  int nx = ibasmap.n_rows;
  if (first_basin < 0 || last_basin < 0)
    return;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      if (ibasmap(ix, iy) >= 0)
        continue; // Central node is defined
      std::vector<Node> neighbors;
      Node node(ix, iy);
      getAdjacentNodes4(node, neighbors);
      bool defined = false;
      for (const Node& id : neighbors) {
        if (id.y < 0 || id.y >= ny ||
          id.x < 0 || id.x >= nx)
          continue; // Out of bounds
        if (ibasmap(id.x, id.y) >= first_basin &&
          ibasmap(id.x, id.y) <= last_basin) {
          assert(node.x >= 0 && node.x < nx &&
            node.y >= 0 && node.y < ny);
          frontline.insert(node);
        }
      }
    }
  }
}

/// Move downward, or indicate on edge or local min
/// Return whether moved
bool advanceDown(const Grid& z, Point& dot,
  bool &onbound, bool &localhole, float& sxlast, float& sylast) {

  float eps = 0.00001F;
  int ny = z.n_cols;
  int nx = z.n_rows;

  // Whether on model boundary
  onbound = dot.x < eps || dot.x > (float)(nx - 1) - eps ||
    dot.y < eps || dot.y > (float)(ny - 1) - eps;

  int iwhich;// Which edge or corner
  bool iscorner;
  bool onedge = isOnEdge(dot, iwhich, iscorner);
  assert(onedge); // Must be on edge or corner

  localhole = false;
  if (iscorner) {
    int ix;
    int iy;
    nearestNode(dot, ix, iy, nx, ny);
    localhole = isNodeHole(ix, iy, z, 4);
  }

  float sx, sy; // Slopes
  slopeInCell(z, dot.x, dot.y, sx, sy);
  if (sx == 0.0F && sy == 0.0F) {
    sx = sxlast;
    sy = sylast;
  }
  else {
    sxlast = sx;
    sylast = sy;
  }

  // Advance the dot
  if (iscorner) { // On a cell corner
    int ix, iy; // Nearest node
    nearestNode(dot, ix, iy, nx, ny);
    // Check all 4 adjacent corners to find maximum outward slope
    float smax2 = -1.0F; // Maximum absolute value of outward slope
    Point dotmax;
    for (int i = 0; i < 4; i++) { // Go around and back to original
      bool ok = nextCorner(dot);
      if (!ok)
        assert(ok); // Should be a corner
      if (!(dot.x >= 0.0F && dot.x <= (float)(nx - 1) &&
        dot.y >= 0.0F && dot.y <= (float)(ny - 1))) // Should be inside
        continue;
      float sxtry; // Trial slopes
      float sytry;
      bool in = inwardSlope(dot, z, sxtry, sytry); // Returns slope in cell center
      if (!in)
        continue; // Skip if slope not into cell

      float slope2 = sxtry * sxtry + sytry * sytry;
      if (slope2 > smax2) {
        smax2 = slope2;
        sx = sxtry;
        sy = sytry;
        dotmax = dot;
      }
    }
    if (smax2 >= 0.0F) { // There is a slope into next cell
      if (sx == 0.0F && sy == 0.0F) {
        sx = sxlast;
        sy = sylast;
      }
      else {
        sxlast = sx;
        sylast = sy;
      }
      dot = dotmax;
      bool moved = moveToEdge(dot, sx, sy); // Advance to next edge
      if (!moved) {
        localhole = true;
        return false;
      }
    }
    else { // No outward slope
      // Check all 4 ties to find the one with highest out slope
      float f4[4];
      getAdjacent4(z, ix, iy, f4); // left, bottom, right, top
      float smax = -1.0F;
      int inodenext = ix;
      int jnodenext = iy;
      int imax = -1; // Tie of maximum slope out
      float zcenter = z(ix, iy);
      for (int i = 0; i < 4; i++) { // Go around and back to original
        float s = zcenter - f4[i];
        if (s >= 0.0F && s > smax) {
          smax = s;
          imax = i;
        }
      }
      if (imax >= 0) { // There is a slope out of the node (or horizontal)
        switch (imax) {
        case 0: inodenext--; break;
        case 1: jnodenext--; break;
        case 2: inodenext++; break;
        case 3: jnodenext++; break;
        }
        dot = Point((float)inodenext, (float)jnodenext);
      }
    }
  } // if (iscorner)
  else { // On an edge, check whether slope or valley
    // Change sides
    bool ok = edgeBeside(dot);
    // Flow into other cell?
    bool in = inwardSlope(dot, z, sx, sy);
    if (sx == 0.0F && sy == 0.0F) {
      sx = sxlast;
      sy = sylast;
    }
    else {
      sxlast = sx;
      sylast = sy;
    }
    if (in) { // Slope
      bool moved = moveToEdge(dot, sx, sy);
      if (!moved) {
        localhole = true;
        return false;
      }
      return true;
    }
    else { // Valley
      // It must be on edge; we call isOnEdge to find which edge
      // iwhich: counterclock from 0 (bottom)
      isOnEdge(dot, iwhich, iscorner);
      int icell = std::min(nx - 1, (int)floor(dot.x));
      if (icell < 0)
        icell = 0;
      int jcell = std::min(ny - 1, (int)floor(dot.y));
      if (jcell < 0)
        jcell = 0;
      Point p1, p2;
      sideOfCell(icell, jcell, iwhich, p1, p2);
      int ix, iy; // Nearest node
      nearestNode(p1, ix, iy, nx, ny);
      float z1 = z(ix, iy); // Elevation at p1
      nearestNode(p2, ix, iy, nx, ny);
      float z2 = z(ix, iy); // Elevation at p2
      if (z1 < z2)
        dot = p1;
      else
        dot = p2;
      return true;
    }
  }

  // Check situation
  onbound = dot.x < eps || dot.x > (float)(nx - 1) - eps ||
    dot.y < eps || dot.y > (float)(ny - 1) - eps;
  onedge = isOnEdge(dot, iwhich, iscorner);
  assert(onedge); // Must be on edge or corner
  if (iscorner) {
    int ix, iy; // Nearest node
    nearestNode(dot, ix, iy, nx, ny);
    if (iy < 0)
      iy = 0;
    if (iy > ny - 1)
      iy = ny - 1;
    if (ix < 0)
      ix = 0;
    if (ix > nx - 1)
      ix = nx - 1;
    localhole = isNodeHole(ix, iy, z, 0);
  }

  if (localhole || onbound)
    return false;

  return true;
}

/// Fill subbasins with input sediment
void fillSubBasins(Grid& z,
  ColumnGrid& columns, // sediments (updated)
  const SubBasins& subbas, // subbasins
  const float cellside,
  const float duration, // Time increment
  float* sed_inflow) {

  assert(cellside > 0.0F);

  if (duration <= 0)
    return;

  int nsed = SedColumn::numSediments();

  vector<float> volsedin = SedColumn::emptyLoad();
  for (int is = 0; is < (int)SedColumn::numSediments(); is++) {
    volsedin[is] = sed_inflow[is] * 3.1E10F * duration; // m^3/s to m^3
  }
  float volsedtotal = 0.0F; // Total sediment for thin time increment
  volsedtotal = SedColumn::sum(volsedin.data());

  int ny = z.n_cols;
  int nx = z.n_rows;
  int ibas = 0;
  float volume = 0.0F;
  for (const SubBasin& bas : subbas.baslist) {
    // Find subbasin volume including prior flooded
    findVolume(z, subbas, cellside, ibas, volume);
    if (volume < volsedtotal) { // Fill subbasin
      for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) {
          int ibasmap = subbas.ibasmap(ix, iy);
          if (ibasmap < 0)
            continue;
          if (ibasmap == ibas) {
            float thick_depo = bas.zsill - z(ix, iy);
            if (thick_depo <= 0)
              continue;
            z(ix, iy) += columns(ix, iy).
              depositThickness(volsedin.data(), thick_depo, false);
          }
          else if (ibasmap <= ibas &&
                   subbas.baslist[ibasmap].zsill < bas.zsill) {
            float thick_depo = bas.zsill - z(ix, iy);
            if (thick_depo <= 0)
              continue;
            z(ix, iy) += columns(ix, iy).
              depositThickness(volsedin.data(), thick_depo, false);
          }
        }
      }
      volsedtotal -= volume;
    }
    else {
      Curve vol_elev_curve;
      volCurve(z, subbas, cellside, ibas, vol_elev_curve);
      float elev = interpolateValue(vol_elev_curve, volsedtotal);
      for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) {
          int ibasmap = subbas.ibasmap(ix, iy);
          if (ibasmap < 0)
            continue;
          if (ibasmap == ibas) {
            float thick_depo = elev - z(ix, iy);
            if (thick_depo <= 0)
              continue;
            z(ix, iy) += columns(ix, iy).
              depositThickness(volsedin.data(), thick_depo, false);
          }
          else if (ibasmap <= ibas &&
                   subbas.baslist[ibasmap].zsill < bas.zsill) {
            float thick_depo = elev - z(ix, iy);
            if (thick_depo <= 0)
              continue;
            z(ix, iy) += columns(ix, iy).
              depositThickness(volsedin.data(), thick_depo, false);
          }
        }
      }
      volsedtotal = 0;
      break;
    }

    // Increment sub basin index
    ibas++;
  } // for (const Bas& bas : subbas.baslist)

}

/// Find volume of sub basin ibas
/// Including volume over prior flooded basins
void findVolume(const Grid& z, const SubBasins& subbas,
  const float cellside, const int ibas, float& volume) {
  assert(cellside > 0.0F);
  int ny = z.n_cols;
  int nx = z.n_rows;
  const IntGrid& ibasmap = subbas.ibasmap;
  float zsill = subbas.baslist[ibas].zsill;

  // Find first of prior flooded basins: first_basin
  int first_basin = ibas;
  while (first_basin > 0 && subbas.baslist[first_basin - 1].zsill < zsill)
    first_basin--;
  //float base = first_basin == ibas ? -std::numeric_limits<float>::max() :
  float zsillprev = first_basin == ibas ? -std::numeric_limits<float>::max() :
    subbas.baslist[ibas - 1].zsill;
  // Add depths
  volume = 0;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      int ibaslocal = subbas.ibasmap(ix, iy);
      if(ibaslocal == ibas) { // Original basin
        volume += zsill - z(ix, iy);
      }
      else if(ibaslocal >= first_basin && ibaslocal < ibas) { // Flooded
        volume += zsill - zsillprev;
      }
      // else out of this basin

    }
  }
  volume *= cellside * cellside;
}

/// Find elevation-volume curve for basin ibas
/// taking into account flooded prior basins
/// To consult use: elev = interpolateValue (vol_elev_curve, vol)
void volCurve(const Grid& z, const SubBasins& subbas,
  const float cellside, const int ibas, Curve& vol_elev_curve) {
  assert(cellside > 0.0F);

  int ny = z.n_cols;
  int nx = z.n_rows;
  Point vol_elev_pair(0.0F, 0.0F);
  const IntGrid& ibasmap = subbas.ibasmap;
  float zsill = subbas.baslist[ibas].zsill;
  // Find first of prior flooded basins: first_basin
  int first_basin = ibas;
  // Find earliest basin drowned
  while (first_basin > 0 && subbas.baslist[first_basin - 1].zsill < zsill)
    first_basin--;
  // Find sill of previous basin drowned, if any
  float zsillprev = first_basin == ibas ? -std::numeric_limits<float>::max() :
    subbas.baslist[ibas - 1].zsill;
  // Build vector of depths below basin sill (positive down)
  vector<float> depths; // Positive depths from surface node to sill
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      int ibaslocal = subbas.ibasmap(ix, iy);
      if(ibaslocal == ibas) { // Original basin
        depths.push_back(zsill - z(ix, iy));
      }
      else if(ibaslocal >= first_basin && ibaslocal < ibas) { // Flooded
        depths.push_back(zsill - zsillprev);
      }
      // else out of this basin
    }
  }
  int nelem = (int)(depths.size());
  vol_elev_curve.resize(nelem);

  // Sort it and convert to depths from basin bottom ascending
  std::sort(depths.begin(), depths.end()); // Ascending
  std::reverse(depths.begin(), depths.end()); // Descending
  float depmax = depths.front(); // Positive max depth (deepest node to sill)
  std::for_each(depths.begin(), depths.end(),
    [depmax](float &dep) { dep = depmax - dep; }); // Elevation above deepest point
  // Integrate horizontally and assign result
  float prev_vol = 0.0F;
  float cellarea = cellside * cellside;
  // First point (deepest)
  vol_elev_pair.x = prev_vol; // = 0.0
  vol_elev_pair.y = zsill - depmax; // True elev of deepest point
  vol_elev_curve[0] = vol_elev_pair;
  // All other points
  int icount = 1;
  for (int i = 1; i < depths.size(); i++) {
    float vol = prev_vol + (float)i * (depths[i] - depths[i - 1]) * cellarea;
    vol_elev_pair.x = vol;
    vol_elev_pair.y = zsill - depmax + depths[i];
    prev_vol = vol;
    // Record the point if it is different from previous
    if (vol_elev_pair != vol_elev_curve[icount - 1]) {
      vol_elev_curve[icount] = vol_elev_pair;
      icount++;
    }
  }
  vol_elev_curve.resize(icount);
}

} // namespace stdsa
