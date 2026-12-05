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
    Grid, curve and rotation utilities
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>
#include "types.h"

namespace stdsa {

////////////////// Nodes, grids, and curves ////////////////

// Find number of inflow and outflow ties for each node
// Find nodes with no inflows and at least one outflow
// and list them in nodesnext.
// Use this when flow is gradient of top and has no loops
void countNodeTypes(const Grid& top,
  IntGrid& pending_in,
  IntGrid& pending_out,
  std::vector<Node> &nodesnext);
/// Interpolate (or extrapolate) linearly value from an x,y  curve
/// sorted by ascending x. If curve empty, return def.
float interpolateValue(const Curve& curve, float xpos,
  float def = 0.0F);
/// Interpolate (or extrapolate) linearly derivative from a curve
/// If curve empty, return def
float interpolateDeriv(const std::vector<float>& curve, float xpos,
  float def = 0.0F);
/// Interpolate linearly value from a matrix
float interpolateGrid(const Grid& matrix,
  float xpos, float ypos, float def = 0.0F, bool isangle = false);
/// Map (convert) all values in a matrix by interpolation from a curve
void mapMatrixFromCurve(const Curve& curve,
  Grid& matrix);
/// Count number of adjacent positive (>0) differences, no-flow BC OBSOLETE
int numInflows(const Grid& matrix, int ix, int iy,
  bool &hasout);

/// Get adjacent node values (T) with reflection bound. cond.
template <typename T>
void getAdjacent4(const arma::Mat<T>& matrix, int ix, int iy,
  T f4[4]) {
  // left, bottom, right, top
  f4[0] = ix == 0 ? matrix(ix, iy) : matrix(ix - 1, iy);
  f4[1] = iy == 0 ? matrix(ix, iy) : matrix(ix, iy - 1);
  f4[2] = ix == matrix.n_rows - 1 ? matrix(ix, iy) :
    matrix(ix + 1, iy);
  f4[3] = iy == matrix.n_cols - 1 ? matrix(ix, iy) :
    matrix(ix, iy + 1);
  return;
};

/// Get adjacent differences (neighbour - centre) with no-flow (horizontal)
/// bound. cond.: left, bottom, right, top
inline void getAdjacentDelt4(const Grid& matrix, int ix, int iy,
  float f4[4]) {
  const float center = matrix(ix, iy);
  f4[0] = ix == 0 ? 0 : matrix(ix - 1, iy) - center;
  f4[1] = iy == 0 ? 0 : matrix(ix, iy - 1) - center;
  f4[2] = ix == (int)matrix.n_rows - 1 ? 0 :
    matrix(ix + 1, iy) - center;
  f4[3] = iy == (int)matrix.n_cols - 1 ? 0 :
    matrix(ix, iy + 1) - center;
}

/// Count inflows and outflows of a node (equal levels not counted)
inline void numIOFlows(const Grid& matrix, int ix, int iy,
  int &ninflow, int &noutflow) {
  ninflow = 0;
  noutflow = 0;
  float delt4[4];
  getAdjacentDelt4(matrix, ix, iy, delt4);
  for (int i = 0; i < 4; i++) {
    if (delt4[i] < 0)
      noutflow++;
    else if (delt4[i] > 0)
      ninflow++;
  }
}

/// Get adjacent differences with no-flow (horizontal) bound. cond.
/// from tie flows
void getAdjacentDelt4(const Grid& flowx,
  const Grid& flowy, int ix, int iy,
  float f4[4]);
/// Get adjacent node values of difference matrixa - matrixb
void getAdjacentDiff4(const Grid& matrixa,
  const Grid& matrixb,
  int ix, int iy,
  float f4[4]);
/// Get the average of 4 adjacent values
float average4(const Grid& matrix, int ix, int iy);
/// Get adjacent node values (float) with reflection bound. cond.
void getAdjacent8(const Grid& matrix, int ix, int iy,
  float f8[8]);
/// Get indexes of adjacent nodes cclock from W, no bounds checking
void getAdjacentNodes4(const Node& node, std::vector<Node>& neardot);

// Functions operating on quads
/// Set all components to a value
void set4(float f[4], float val = 0);
/// Sum all components of a float[4];
inline float sum4(const float f[4]) {
  return f[0] + f[1] + f[2] + f[3];
}
/// Get minimum of a float[4]
float min4(const float f[4]);
/// Get maximum of a float[4]
float max4(const float f[4]);
/// Add two quads
void add4(const float f1[4], const float f2[4], float result[4]);
/// Multiply quad by a number
void mult4(float f1[4], float factor);
/// Get all 4 ties that surround a node (W, S, E, N), with no-flow boundaries,
/// positive inward convention
void getAdjacentTies4(const Grid& sx,
  const Grid& sy, int ix, int iy, float f4[4]);
float tieInflow(const Grid& sx,
  const Grid& sy, int ix, int iy);
/// Get the cell corners clockwise from SW and residual position in cell
/// (nearest if outside area)
void getCellCorners4(const Grid& matrix, float x, float y,
  float f[4], float& dx, float& dy);
/// Get value iterpolated within a cell (extrapolated if outside area)
float valueInCell(const Grid& matrix, float x, float y);
/// Get slope interpolated within a cell (extrapolated if outside area)
void slopeInCell(const Grid& matrix, float x, float y,
  float& sx, float& sy);
/// Get slope at cell center
void slopeInCellCenter(const Grid& matrix,
  int icellx, int jcelly, float& sx, float& sy);
/// Shift all load from iy, ix to neighbors according to fractions
void shiftToNeighbors(Grid& load, int ix, int iy,
  float fractions[4]);

/// Multiply ties by mean node value at tie's ends
void multiplyTiesByNodes(Grid& xties,
  Grid& yties,
  const Grid& mult);
/// Add a matrix times a factor (matrix += add*mult)
void addMultiply(Grid& matrix,
  const Grid&add, float mult);
/// Set to val where other has 0 or negative
void setWhereOtherZero(Grid& matrix,
  const Grid& other, float val = 0, float eps = 0.001);
/// Add radial vectors (azimuth, value) to cartesian (x, y) vectors
void addRadialToCartesian(Grid& vx, Grid& vy,
  const Grid& az, const Grid& v);

/// Count number of true in a bool matrix
int countTrueIn(ByteGrid& matrix);
/// Count number of zeros in an int matrix
int countZerosIn(IntGrid& matrix);
/// Count number of non zeros in an int matrix
int countNonZerosIn(IntGrid& matrix);
/// Find maximum of a matrix
float maxElement(const Grid& matrix);
/// One pass of a 5-point smoothing filter (edges repeat the edge value)
Grid smooth5(const Grid& a);
/// Accumulate the contents of a vector of float
///   (force first element to 0)
void cumSum(std::vector<float> &vector);
/// Set boundaries to a value
void setBoundaries(Grid& matrix, float val = 0);

/// Find maximum of a 2-col curve
float maxCurveVal(const Curve& curve);
/// Find maximum absolute value of slope of a 2-col curve
float maxCurveRate(const Curve& curve);

/// Limit values of a matrix to be no less than a base value
/// minus a fraction of the depth (depth = base - top)
void limitBottom(Grid& matrix, float base, float frac = 0.0F);
/// Limit values of a matrix to be no greater than a top value
void limitTop(Grid& matrix, float top);
/// Limit values of a matrix to be no greater than a top matrix
void limitTop(Grid& matrix, const Grid& top);
/// Get slopes (negative gradient without dividing by cell side) in x and y
/// Last row of sy and last column of sx are set to 0.0
void slopes(const Grid& matrix, Grid& sx,
  Grid& sy);
/// Tie values to node values
void tieToNode(Grid& matrix, bool isx);
/// Node values to tie values
void nodeToTie(Grid& matrix, bool isx);

/// Find volume of a facies
float volume(const Volume& tops,
  const Volume& frac);

/// Check if array has any nan or inf element and return location of first
bool hasInf(const Volume& volume,
  int& ilay, int& iy, int& ix);
bool hasInf(const Grid& matrix, int& iy, int& ix);
bool hasInf(const Vec& vector, int& ix);

/// Check if array is all 0
bool isAllZero(const Volume& volume);
bool isAllZero(const Grid& matrix);
bool isAllZero(const Vec& vector);

// ANGLES
// az is azimuth in degrees from north
// x and y are East and North respectively
void angDecompose(const Grid& az,
 Grid& vx,Grid& vy);
void angDecompose(const Grid& az,
  const Grid& vxy,
 Grid& vx,Grid& vy);
void angCompose(const Grid& vx,
  const Grid& vy,
 Grid& az);
void angCompose(const Grid& vx,
  const Grid& vy,
 Grid& az,Grid& vxy);
void ang360(Grid& az);

// Transformations
/// Rotate point (x,y) counterclockwise relative to a center
void rotate(float& x, float& y, float xcent, float ycent,
  float sinang, float cosang, float xrcent, float yrcent);
/// Un rotate point (x,y) relative to a center
void unRotate(float& x, float& y, float xcent, float ycent,
  float sinang, float cosang, float xrcent, float yrcent);
/// Find new smallest rotated grid of same cell size that contains original
void rotGridLimits(int& nx, int& ny, float sinang, float cosang);
/// Opposite of rotGridLimits
/// Rotate a 2D grid of data
bool rotateGrid(const Grid& grid, float angdeg,
 Grid& rotgrid);
/// Un rotate a 2D grid of data accumulating contents
bool unRotateGridAccum(Grid& grid, float angdeg,
  const Grid& rotgrid);
/// Un rotate a 2D grid of angles in degrees and add rotation to data
bool unRotateAngleGrid(Grid& grid, float angdeg,
  const Grid& rotgrid);

} // namespace stdsa
