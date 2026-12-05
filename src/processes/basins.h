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

#pragma once

#include <set>
#include <string>
#include <vector>
#include "../core/column_grid.h"

namespace stdsa {

typedef std::set<Node, NodeLess> NodeSet;

struct SubBasin { // Information on one subbasin
  int idfm; // Id of first basin drowned by this (if none, negative) UNNECESSARY?
  // The following must hold: idfm <= idto and idto < idthis
  Node isill; // Sill node
  float zsill; // Sill node elevation
  bool sillonboundary; // Whether sill node is on boundary
};
struct SubBasins {
  // What subbasin each node belongs to, negative is none or indetermined
  IntGrid ibasmap; // Sub-basin id of every node
  std::vector<SubBasin> baslist; // List of subbasins
};

/// Analyze a surface and return subbasins relative to an initial node
void findSubBasins(const Grid& z, const Point& source,
  SubBasins& subbas);
/// Write subbasins for debugging 
void writeSubBasins(const std::string &filename, const SubBasins& subbas);
/// Move a dot to the next local low
bool moveDotToLow(Point& dot, const Grid& z,
  bool& onbound, bool& Localhole);
/// Spread upward marking nodes until no more up ties,
/// then find lowest node on boundary (sill) unmark higher points
bool spreadUp(Node& idotstart, // starting node
  const Grid& z, // surface
  float ceil, // ceiling or z of sill candidate
  const int ibas, // basin number to label
  const int first_basin, // first of previous basins to cover (<0 if none)
  IntGrid& ibasmap, // basin map (updated)
  Node& sill_node, // sill node (result)
  int& first_covered); // earliest basin covered by this (result)
///  Spread one node upward
bool nodeUp(const Node& node, // Node from frontline
  const Grid& z, // surface
  float ceil, // ceiling
  const int ibas, // sub basin number to label
  IntGrid& ibasmap, // sub basin map (updated)
  const NodeSet& frontline, // front line of nodes
  NodeSet& frontline_new, // new line of nodes (updated)
  int &ibastouched); // Prior adjacent basin detected
/// Unlabel (set to -1) all ibas labeled nodes above a given ceiling value
bool unlabelAbove(const Grid& z, // surface
  const float ceil, const int ibas,
  IntGrid& ibasmap);
/// Add to frontline from labels of one or more basins
void addToFrontline(const IntGrid& ibasmap,
  const int first_basin, const int last_basin, NodeSet& frontline);
/// Move downward, or indicate on grid boundary or local min
/// sxlast, sylast: last nonzero slope of this path (IN/OUT), used on flat cells
bool advanceDown(const Grid& top, Point& dot,
  bool &onboundary, bool &localmin,
  float& sxlast, float& sylast);
/// Fill subbasins with input sediment
void fillSubBasins(Grid& top,
  ColumnGrid& columns, // sediments (updated)
  const SubBasins& subbas,
  const float cellside,
  const float duration,
  float *volsedin);
/// Find volume of sub basin ibas
/// Including volume over prior flooded basins
void findVolume(const Grid& z, const SubBasins& subbas,
  const float cellside, const int ibas, float &volume);
/// Find elevation-volume curve for basin ibas
/// taking into account flooded prior basins
/// To consult use: elev = interpolateValue (vol_elev_curve, vol)
void volCurve(const Grid& z, const SubBasins& subbas,
  const float cellside, const int ibas, Curve& vol_elev_curve);

} // namespace stdsa
