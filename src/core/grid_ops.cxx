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

#include "grid_ops.h"
#include "detmath.h"

#include <algorithm>
#include <cmath>
#include <cfloat>
#include <cassert>
#include <numeric>
#include <vector>

using namespace std;

namespace stdsa {

/// Interpolate (or extrapolate) linearly value from an x,y  curve
/// sorted by ascending x. If curve empty, return def.
float interpolateValue(const Curve& curve, float xpos,
  float def) {
  if (curve.empty())
    return def;
  int i;
  for (i = 0; i < (int)curve.size(); i++) {
    if (curve[i].x > xpos)
      break;
  }
  if (i == 0)
    return curve.front().y;
  if (i == curve.size())
    return curve.back().y;
  // Interpolate between i-1 and i
  return curve[i - 1].y +
    (curve[i].y - curve[i - 1].y) /
    (curve[i].x - curve[i - 1].x) *
    (xpos - curve[i - 1].x);
}

/// Interpolate (or extrapolate) linearly derivative from a curve
float interpolateDeriv(const vector<float>&curve, float xpos,
  float def) {
  if (curve.empty())
    return def;
  int icell = (int)(floor(xpos)); // Segment
  float dx = xpos - icell; // Residual position in segment
  if (icell < 0)
    return 0.0;
  if (icell > (int)curve.size() - 2)
    return 0.0;
  return curve[icell + 1] - curve[icell];
}

/// Interpolate linearly value from a matrix
float interpolateGrid(const Grid& matrix,
  float xpos, float ypos, float def, bool isangle) {

  // Check dimensions
  int nx = matrix.n_rows;
  int ny = matrix.n_cols;
  if (nx <= 0 || ny <= 0)
    return def;

  // Limit
  if (xpos < 0)
    xpos = 0;
  else if (xpos > (float)(nx - 1))
    xpos = (float)(nx - 1);
  if (ypos < 0)
    ypos = 0;
  else if (ypos > (float)(ny - 1))
    ypos = (float)(ny - 1);

  // Discretize
  int ix = (int)floor(xpos);
  if (ix > nx - 1)
    ix = nx - 1;
  float xr = xpos - (float)ix;
  int iy = (int)floor(ypos);
  if (iy > ny - 1)
    iy = ny - 1;
  float yr = ypos - (float)iy;

  // Interpolate
  float val = matrix(ix, iy) * (1.0F - xr) * (1.0F - yr);
  if (ix < nx-1)
    val += matrix(ix + 1, iy) * xr * (1.0F - yr);
  if (iy < ny - 1)
    val += matrix(ix, iy + 1) * (1.0F - xr) * yr;
  if (ix < nx - 1 && iy < ny - 1)
    val += matrix(ix + 1, iy + 1) * xr * yr;

  return val;
}

/// Map (convert) all values in a matrix by interpolation from a curve
void mapMatrixFromCurve(const Curve& curve,
 Grid& matrix) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      float pos = matrix(ix, iy);
      /// Interpolate (or extrapolate) linearly value from an x,y  curve
      /// sorted by ascending x
      float z = interpolateValue(curve, pos, 0);
      matrix(ix, iy) = z;
    }
  }
}

///  Count number of adjacent positive (>0) differences, no-flow BC
int numInflows(const Grid& matrix, int ix, int iy,
  bool &hasout) { // whether node has at least one outflow (result)
  // Count inflows: left, bottom, right, top
  int ninflow = 0;
  if (ix != 0 && matrix(ix - 1, iy) > matrix(ix, iy))
    ninflow++;
  if (iy != 0 && matrix(ix, iy - 1) > matrix(ix, iy))
    ninflow++;
  if (ix != matrix.n_rows - 1 &&
    matrix(ix + 1, iy) > matrix(ix, iy))
    ninflow++;
  if (iy != matrix.n_cols - 1 &&
    matrix(ix, iy + 1) > matrix(ix, iy))
    ninflow++;

  // Check outflows: left, bottom, right, top
  hasout = false;
  if (ix != 0 && matrix(ix - 1, iy) < matrix(ix, iy))
    hasout = true;
  else if (iy != 0 && matrix(ix, iy - 1) < matrix(ix, iy))
    hasout = true;
  else if (ix != matrix.n_rows - 1 &&
    matrix(ix + 1, iy) < matrix(ix, iy))
    hasout = true;
  else if (iy != matrix.n_cols - 1 &&
    matrix(ix, iy) < matrix(ix, iy))
    hasout = true;

  return ninflow;
}

/// Get adjacent differences with no-flow (horizontal) bound. cond.
/// from tie flows
void getAdjacentDelt4(const Grid& flowx,
  const Grid& flowy, int ix, int iy,
  float f4[4]) {
  // left, bottom, right, top
  f4[0] = ix == 0 ? 0 : flowx(ix - 1, iy);
  f4[1] = iy == 0 ? 0 : flowy(ix, iy - 1);
  f4[2] = ix == flowx.n_rows - 1 ? 0 :
    -flowx(ix, iy);
  f4[3] = iy == flowy.n_cols - 1 ? 0 :
    -flowy(ix, iy);
  return;
}

/// Get adjacent node values of difference matrixa - matrixb
void getAdjacentDiff4(const Grid& matrixa,
  const Grid& matrixb,
  int ix, int iy,
  float f4[4]) {
  // left, bottom, right, top
  f4[0] = ix == 0 ? matrixa(ix, iy) - matrixb(ix, iy) :
    matrixa(ix - 1, iy) - matrixb(ix - 1, iy);
  f4[1] = iy == 0 ? matrixa(ix, iy) - matrixb(ix, iy) :
    matrixa(ix, iy - 1) - matrixb(ix, iy - 1);
  f4[2] = ix == matrixa.n_rows - 1 ?
    matrixa(ix, iy) - matrixb(ix, iy) :
    matrixa(ix + 1, iy) - matrixb(ix + 1, iy);
  f4[3] = iy == matrixa.n_cols - 1 ?
    matrixa(ix, iy) - matrixb(ix, iy) :
    matrixa(ix, iy + 1) - matrixb(ix, iy + 1);
  return;
}

/// Get the average 4 of adjacent values
float average4(const Grid& matrix, int ix, int iy) {
  float f4[4];
  getAdjacent4(matrix, ix, iy, f4);
  return (f4[0] + f4[1] + f4[2] + f4[3]) / 4.0f;
}

/// Get adjacent node values (float) with reflection to center bound. cond.
void getAdjacent8(const Grid& matrix, int ix, int iy,
  float f8[8]) {
  // left, bottom, right, top, lowleft, lowright, upright, upleft
  getAdjacent4(matrix, ix, iy, f8);
  f8[4] = iy == 0 || ix == 0 ?
    matrix(ix, iy) : matrix(ix - 1, iy - 1);
  f8[5] = iy == 0 || ix == matrix.n_rows - 1 ?
    matrix(ix, iy) : matrix(ix + 1, iy - 1);
  f8[6] = iy == matrix.n_cols - 1 || ix == matrix.n_rows - 1 ?
    matrix(ix, iy) : matrix(ix + 1, iy + 1);
  f8[7] = iy == matrix.n_cols - 1 || ix == 0 ?
    matrix(ix, iy) : matrix(ix - 1, iy + 1);
}

/// Get indexes of adjacent nodes, cclock from W, no bounds checking
void getAdjacentNodes4(const Node& node, vector<Node>& neardot) {
  neardot.resize(4);
  neardot[0] = node + Node(-1,  0);
  neardot[1] = node + Node( 0, -1);
  neardot[2] = node + Node( 1,  0);
  neardot[3] = node + Node( 0,  1);
}

/// Set all components to a value
void set4(float f[4], float val) {
  for (int i = 0; i < 4; i++)
    f[i] = val;
}

/// Get minimum of a float[4]
float min4(const float f[4]) {
  return min({ f[0], f[1], f[2], f[3] });
}

/// Add two quads
void add4(const float f1[4], const float f2[4], float result[4]) {
  for (int i = 0; i < 4; i++)
    result[i] = f1[i] + f2[i];
}

/// Multiply quad by a number
void mult4(float f1[4], float factor) {
  for (int i = 0; i < 4; i++)
    f1[i] *= factor;
}

/// Get maximum of a float[4]
float max4(const float f[4]) {
  return max({ f[0], f[1], f[2], f[3] });
}

/// Get all 4 ties that surround a node (W, S, E, N), with no-flow boundaries,
/// positive inward convention
/// Notes: 1. sx and sy must have same sizes as nodes
///           but last col of sx and last row of sy are unused
///        2. Actual boundary conditions implemented in function merge(...)
void getAdjacentTies4(const Grid& sx,
  const Grid& sy, int ix, int iy, float f4[4]) {
  // Note: This asssumes that last row and last column of sx and sy are filled
  //       with 0.0
  f4[0] = ix > 0 ? sx(ix - 1, iy) : 0.0F;
  f4[1] = iy > 0 ? sy(ix, iy - 1) : 0.0F;
  f4[2] = ix < (int)sx.n_rows - 1 ? -sx(ix, iy) : 0.0F;
  f4[3] = iy < (int)sy.n_cols - 1 ? -sy(ix, iy) : 0.0F;
}

/// Calculate net inflow into node iy ix from adjacent ties,
/// with no-flow boundaries
float tieInflow(const Grid& sx,
  const Grid& sy, int ix, int iy) {
  float f4[4];
  getAdjacentTies4(sx, sy, ix, iy, f4);
  float sum = 0.0;
  for (int i = 0; i < 4; i++)
    sum += f4[i];
  return sum;
}

/// Get the cell corners clockwise from SW and residual position in cell
///  (nearest if outside area)
void getCellCorners4(const Grid& matrix, float x, float y,
  float f[4], float& dx, float& dy) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;

  // Find cell and position in cell
  int icell = (int)(floor(x)); // Column (x)
  int jcell = (int)(floor(y)); // Row (y)
  dx = x - icell;
  dy = y - jcell;
  // Fix if outside
  if (icell < 0) {
    icell = 0;
    dx = 0.0;
  }
  else if (icell > nx - 2) {
    icell = nx - 2;
    dx = 1.0;
  }
  if (jcell < 0) {
    jcell = 0;
    dy = 0.0;
  }
  else if (jcell > ny - 2) {
    jcell = ny - 2;
    dy = 1.0;
  }

  f[0] = matrix(icell, jcell);
  f[1] = matrix(icell + 1, jcell);
  f[2] = matrix(icell + 1, jcell + 1);
  f[3] = matrix(icell, jcell + 1);
}

/// Get value iterpolated within a cell (extrapolated if outside area)
float valueInCell(const Grid& matrix, float x, float y) {
  float z[4]; // Corner elevations counterclockwise from SW
  float dx, dy; // Residual position in cell
  getCellCorners4(matrix, x, y, z, dx, dy);
  return (z[0] * (1.0F - dx) + z[1] * dx) * (1.0F - dy) +
    (z[3] * (1.0F - dx) + z[2] * dx) * dy;
}

/// Get slope interpolated within a cell (extrapolated if outside area)
void slopeInCell(const Grid& matrix, float x, float y,
  float& sx, float& sy) {
  float z[4]; // Corner elevations counterclockwise from SW
  float dx, dy; // Residual position in cell
  getCellCorners4(matrix, x, y, z, dx, dy);
  sx = ((z[0] - z[1]) * (1.0F - dy) + (z[3] - z[2]) * dy);
  sy = ((z[0] - z[3]) * (1.0F - dx) + (z[1] - z[2]) * dx);
  return;
}

/// Get slope at cell center
void slopeInCellCenter(const Grid& matrix,
  int icell, int jcell, float& sx, float& sy) {
  slopeInCell(matrix, (float)icell + 0.5F, (float)jcell + 0.5F, sx, sy);
}

/// Shift all load from iy, ix to neighbors according to fractions
void shiftToNeighbors(Grid& load, int iy, int ix,
  float fractions[4]) {
  // Note: fractions usually add to 1
  float sumfrac = 0;
  for (int in = 0; in < 4; in++) {
    if (!(fractions[in] > -0.001F && fractions[in] < 1.001))
      assert(false);
    sumfrac += fractions[in];
  }
  assert(sumfrac > 0.999 && sumfrac < 1.001);

  // Load shifted to neighbors beyond edge (if any) disappears
  for (int in = 0; in < 4; in++) {
    switch (in) {
    case 0:
      if (ix > 0)
        load(ix - 1, iy) += load(ix, iy) * fractions[in];
      break;
    case 1:
      if (iy > 0)
        load(ix, iy - 1) += load(ix, iy) * fractions[in];
      break;
    case 2:
      if (ix < (int)load.n_rows - 1)
        load(ix + 1, iy) += load(ix, iy) * fractions[in];
      break;
    case 3:
      if (iy < (int)load.n_cols - 1)
        load(ix, iy + 1) += load(ix, iy) * fractions[in];
      break;
    default:
      break; // Error
    }
  }
  load(ix, iy) = 0; // *= (1.0f - sumfrac);
}

/// Multiply ties by mean node value at tie's ends
void multiplyTiesByNodes(Grid& xties,
  Grid& yties,
  const Grid& mult) {
  // xties
  for (int iy = 0; iy < (int)xties.n_cols; iy++) {
    float prevmult = mult(0, iy);
    for (int ix = 0; ix < (int)xties.n_rows - 1; ix++) {
      xties(ix, iy) *= (prevmult + mult(ix + 1, iy)) / 2.0F;
      prevmult = mult(ix + 1, iy);
    }
  }
  // yties
  for (int ix = 0; ix < (int)yties.n_rows; ix++) {
    float prevmult = mult(ix, 0);
    for (int iy = 0; iy < (int)yties.n_cols - 1; iy++) {
      yties(ix, iy) *= (prevmult + mult(ix, iy + 1)) / 2.0F;
      prevmult = mult(ix, iy + 1);
    }
  }
}

/// Add a matrix times a factor (matrix += add*mult)
void addMultiply(Grid& matrix, const Grid& add,
  float mult) {
  for (int iy = 0; iy < (int)matrix.n_cols; iy++) {
    for (int ix = 0; ix < (int)matrix.n_rows; ix++) {
      matrix(ix, iy) += add(ix, iy) * mult;
    }
  }
}

/// Set to 0 values where other has 0 or negative
void setWhereOtherZero(Grid& matrix,
  const Grid& other, float val, float eps) {
  for (int iy = 0; iy < (int)matrix.n_cols; iy++) {
    for (int ix = 0; ix < (int)matrix.n_rows; ix++) {
      if (other(ix, iy) <= eps)
        matrix(ix, iy) = val;
    }
  }
}

/// Add radial vectors (azimuth, value) to cartesian (x, y) vectors
void addRadialToCartesian(Grid& vx,Grid& vy,
  const Grid& az, const Grid& v) {
  float deg2rad = 3.1415926F / 180.0F;
  for (int iy = 0; iy < (int)vx.n_cols; iy++) {
    for (int ix = 0; ix < (int)vx.n_rows; ix++) {
      vx(ix, iy) += (float)dm::sin(az(ix, iy) * deg2rad) * v(ix, iy);
      vy(ix, iy) += (float)dm::cos(az(ix, iy) * deg2rad) * v(ix, iy);
    }
  }
}

/// Get slopes (negative gradient without dividing by cell side) in x and y
/// Last row of sy and last column of sx are set to 0.0
void slopes(const Grid& matrix,Grid& sx,
 Grid& sy) {
  // Get grid extent and allocate sx and sy
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  sx.set_size(size(matrix));
  sy.set_size(size(matrix));
  // Process
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx - 1; ix++)
      sx(ix, iy) = (matrix(ix, iy) - matrix(ix + 1, iy));
    // Last column (nx-1) remains at 0.0 as initialized
  }
  for (int ix = 0; ix < nx; ix++) {
    for (int iy = 0; iy < ny - 1; iy++)
      sy(ix, iy) = (matrix(ix, iy) - matrix(ix, iy + 1));
    // Last row (ny-1) remains at 0.0 as initialized
  }
  return;
}

/// Tie values to node values
void tieToNode(Grid& matrix, bool isx) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  assert(ny >= 2);
  assert(nx >= 2);
  if (isx) {
    for (int iy = 0; iy < ny; iy++) {
      matrix(nx - 1, iy) = matrix(nx - 2, iy);
      float valprev = matrix(nx - 1, iy);
      for (int ix = nx - 2; ix > 0; ix--) {
        float val = matrix(ix - 1, iy);
        matrix(ix, iy) = (val + valprev) / 2.0F;
        valprev = val;
      }
    }
  }
  else {
    for (int ix = 0; ix < nx; ix++) {
      matrix(ix, ny - 1) = matrix(ix, ny - 2);
      float valprev = matrix(ix, ny - 1);
      for (int iy = ny - 2; iy > 0; iy--) {
        float val = matrix(ix, iy - 1);
        matrix(ix, iy) = (val + valprev) / 2.0F;
        valprev = val;
      }
    }
  }
}

/// Node values to tie values
void nodeToTie(Grid& matrix, bool isx) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  assert(ny >= 2);
  assert(nx >= 2);
  if (isx) {
    for (int iy = 0; iy < ny; iy++) {
      for (int ix = 0; ix < nx - 1; ix++) {
        matrix(ix, iy) = (matrix(ix, iy) - matrix(ix + 1, iy));
      }
      matrix(nx - 1, iy) = 0.0F;
    }
  }
  else {
    for (int ix = 0; ix < nx; ix++) {
      for (int iy = 0; iy < ny - 1; iy++) {
        matrix(ix, iy) = (matrix(ix, iy) - matrix(ix, iy + 1));
      }
      matrix(ix, ny - 1) = 0.0F;
    }
  }
}

/// Count number of true in a bool matrix
int countTrueIn(ByteGrid& matrix) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  int num = 0;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++)
      if (matrix(ix, iy))
        num++;
  }
  return num;
}

/// Count number of zeros in an int matrix
int countZerosIn(IntGrid& matrix) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  int num = 0;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++)
      if (matrix(ix, iy) == 0)
        num++;
  }
  return num;
}

/// Count number of non zeros in an int matrix
int countNonZerosIn(IntGrid& matrix) {
  return matrix.n_elem - countZerosIn(matrix);
}

/// Find maximum of a matrix
float maxElement(const Grid& matrix) {
  float max = -FLT_MAX;
  for (int iy = 0; iy < (int)matrix.n_cols; iy++) {
    for (int ix = 0; ix < (int)matrix.n_rows; ix++) {
      if (matrix(ix, iy) > max)
        max = matrix(ix, iy);
    }
  }
  return max;
}

/// Accumulate the contents of a vector of float
///   (force first element to 0)
void cumSum(vector<float>& vector) {
  if (vector.empty())
    return;
  vector[0] = 0;
  for (int ix = 1; ix < vector.size(); ix++)
    vector[ix] += vector[ix - 1];
}

/// Set boundaries to a value
void setBoundaries(Grid& matrix, float val) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  //  Do first and last row
  for (int iy = 0; iy < ny; iy += ny - 1) {
    for (int ix = 0; ix < nx; ix++) {
      matrix(ix, iy) = val;
    }
  }
  //  Do first and last column (skip corners already done)
  for (int ix = 0; ix < nx; ix += nx - 1) {
    for (int iy = 1; iy < ny - 1; iy++) { // Skip corners
      matrix(ix, iy) = val;
    }
  }
}

/// Find maximum of a 2-col curve
float maxCurveVal(const Curve& curve) {
  float max = -FLT_MAX;
  int npts = (int)curve.size();
  if (npts <= 0)
    return max;
  for (int i = 0; i < npts; i++) {
    if (curve[i].y > max)
      max = curve[i].y;
  }
  return max;
}

/// Find maximum absolute value of slope of a 2-col curve
float maxCurveRate(const Curve& curve) {
  float absratemax = 0;
  int npts = (int)curve.size();
  for (int i = 0; i < npts-1; i++) {
    float denom = curve[i + 1].x - curve[i].x;
    if (denom != 0) {
      float absrate =
        (float)abs((curve[i + 1].y - curve[i].y) / denom);
      if (absrate > absratemax)
        absratemax = absrate;
    }
  }
  return absratemax;
}

/// Limit values of a matrix to be no less than a base value
/// minus a fraction of the depth (depth = base - top)
void limitBottom(Grid& matrix, float base, float frac) {
  // Get grid extent and allocate sx and sy
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  // Process
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++)
      matrix(ix, iy) = max(matrix(ix, iy),
        base - (base - matrix(ix, iy)) * frac);
  }
}

/// Limit values of a matrix to be no greater than a base value
void limitTop(Grid& matrix, float top) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  // Process
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++)
      matrix(ix, iy) = min(matrix(ix, iy), top);
  }
}

/// Limit values of a matrix to be no greater than a top matrix
void limitTop(Grid& matrix, const Grid& top) {
  int ny = (int)matrix.n_cols;
  int nx = (int)matrix.n_rows;
  // Process
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++)
      matrix(ix, iy) = min(matrix(ix, iy), top(ix, iy));
  }
}

/// Find volume of a facies above basement
float volume(const Volume& tops,
  const Volume& frac) {
  int numlays = (int)tops.n_slices;
  if (numlays < 2) // No layers above basement
    return 0.0;
  int ny = (int)tops.n_cols;
  int nx = (int)tops.n_rows;

  float sum = 0.0;
  for (int ilay = 1; ilay < numlays; ilay++) { // Loop per tops above basement
    for (int iy = 0; iy < ny; iy++) {
      for (int ix = 0; ix < nx; ix++) {
        // Find minimum top above this layer
        float topcur = tops(ix, iy, ilay); // Current top
        float topmin = topcur; // Initialize to current top
        for (int klay = ilay + 1; klay < numlays - 1; klay++) {
          if (tops(ix, iy, klay) < topmin)
            topmin = tops(ix, iy, klay);
        }
        float pthick = topcur - topmin; // Preserved thickness
        // (can be positive, 0, or negative)
        if (pthick <= 0.0)
          continue;
        sum += pthick * frac(ix, iy, ilay);
      }
    }
  }
  return sum;
}

/// Check whether an array has any nan element and return location of first
bool hasInf(const Volume& volume,
  int& ilay, int& iy, int& ix) {
  for (int jlay = 0; jlay < (int)volume.n_slices; jlay++) {
    for (int jrow = 0; jrow < (int)volume.n_cols; jrow++) {
      for (int jcol = 0; jcol < (int)volume.n_rows; jcol++) {
        if (!isfinite(volume(jcol, jrow, jlay))) {
          ilay = jlay;
          iy = jrow;
          ix = jcol;
          return true;
        }
      }
    }
  }
  return false;
}

/// Check whether an array has any nan element and return location of first
bool hasInf(const Grid& matrix, int& iy, int& ix) {
  for (int jrow = 0; jrow < (int)matrix.n_cols; jrow++) {
    for (int jcol = 0; jcol < (int)matrix.n_rows; jcol++) {
      if (!isfinite(matrix(jcol, jrow))) {
        iy = jrow;
        ix = jcol;
        return true;
      }
    }
  }
  return false;
}

/// Check whether an array has any nan element and return location of first
bool hasInf(const Vec& vector, int& ix) {
  for (int jcol = 0; jcol < (int)vector.size(); jcol++) {
    if (!isfinite(vector[jcol])) {
      ix = jcol;
      return true;
    }
  }
  return false;
}

/// Check if array is all 0
bool isAllZero(const Volume& volume) {
  for (int jlay = 0; jlay < (int)volume.n_slices; jlay++) {
    for (int jrow = 0; jrow < (int)volume.n_cols; jrow++) {
      for (int jcol = 0; jcol < (int)volume.n_rows; jcol++) {
        if (volume(jcol, jrow, jlay) != 0) {
          return false;
        }
      }
    }
  }
  return true;
}

bool isAllZero(const Grid& matrix) {
  for (int jrow = 0; jrow < (int)matrix.n_cols; jrow++) {
    for (int jcol = 0; jcol < (int)matrix.n_rows; jcol++) {
      if (matrix(jcol, jrow) != 0) {
        return false;
      }
    }
  }
  return true;
}

bool isAllZero(const Vec& vector) {
  for (int jcol = 0; jcol < (int)vector.size(); jcol++) {
    if (vector[jcol] != 0) {
      return false;
    }
  }
  return true;
}

// ANGLES
// az is azimuth in degrees clockwise from north
// x and y are East and North respectively
// Output must  have been previously allocated

///  Find unit vector components from azimuth
void angDecompose(const Grid& az,
 Grid& vx,Grid& vy) {
  float deg2rad = 3.1415926F / 180.0F;
  for (int jrow = 0; jrow < (int)az.n_cols; jrow++) {
    for (int jcol = 0; jcol < (int)az.n_rows; jcol++) {
      float azrad = az(jcol, jrow) * deg2rad;
      vx(jcol, jrow) = (float) dm::sin(azrad);
      vy(jcol, jrow) = (float) dm::cos(azrad);
    }
  }
}

///  Find vector components from azimuth and length
void angDecompose(const Grid& az,
  const Grid& vxy,
 Grid& vx,Grid& vy) {
  float deg2rad = 3.1415926F / 180.0F;
  for (int jrow = 0; jrow < (int)az.n_cols; jrow++) {
    for (int jcol = 0; jcol < (int)az.n_rows; jcol++) {
      float azrad = az(jcol, jrow) * deg2rad;
      vx(jcol, jrow) = (float) dm::sin(azrad) * vxy(jcol, jrow);
      vy(jcol, jrow) = (float) dm::cos(azrad) * vxy(jcol, jrow);
    }
  }
}

///  Find azimuth only from components
void angCompose(const Grid& vx,
  const Grid& vy,
 Grid& az) {
  float deg2rad = 3.1415926F / 180.0F;
  for (int jrow = 0; jrow < (int)vx.n_cols; jrow++) {
    for (int jcol = 0; jcol < (int)vx.n_rows; jcol++) {
      az(jcol, jrow) = (float) dm::atan2(vx(jcol, jrow), vy(jcol, jrow)) / deg2rad;
    }
  }
}

/// Find azimuth and length from components
void angCompose(const Grid& vx,
  const Grid& vy,
 Grid& az,Grid& vxy) {
  float deg2rad = 3.1415926F / 180.0F;
  for (int jrow = 0; jrow < (int)vx.n_cols; jrow++) {
    for (int jcol = 0; jcol < (int)vx.n_rows; jcol++) {
      az(jcol, jrow) = (float) dm::atan2(vx(jcol, jrow), vy(jcol, jrow)) / deg2rad;
      vxy(jcol, jrow) = (float)sqrt(vx(jcol, jrow) * vx(jcol, jrow) +
        vx(jcol, jrow) * vx(jcol, jrow));
    }
  }
}

/// Reset angle to range from 0 to 360 degrees
void ang360(Grid& az) {
  for (int jrow = 0; jrow < (int)az.n_cols; jrow++) {
    for (int jcol = 0; jcol < (int)az.n_rows; jcol++) {
      float val = az(jcol, jrow) / 360.0F;
      az(jcol, jrow) = (val - (float) floor(val)) * 360.0F;
    }
  }
}

// Transformations
/// Rotate counterclockwise relative to center
void rotate(float& x, float& y, float xcent, float ycent,
  float sinang, float cosang, float xrcent, float yrcent) {
  x = x - xcent;
  y = y - ycent;
  float xnew = x * cosang - y * sinang;
  float ynew = x * sinang + y * cosang;
  x = xnew + xrcent;
  y = ynew + yrcent;
}

/// Un rotate relative to center
void unRotate(float& x, float& y, float xcent, float ycent,
  float sinang, float cosang, float xrcent, float yrcent) {
  rotate(x, y, xrcent, yrcent, -sinang, cosang, xcent, ycent);
}

/// Find new smallest rotated grid of same cell size that contains original
void rotGridLimits(int& nx, int& ny, float sinang, float cosang) {
  // Rotate SW corner (origin)
  float x0 = 0;
  float y0 = 0;
  rotate(x0, y0, (float)(nx - 1) / 2.0F, (float)(ny - 1) / 2.0F, sinang, cosang, 0, 0);
  // Rotate SE corner
  float x1 = 0;
  float y1 = (float)(ny - 1);
  rotate(x1, y1, (float)(nx - 1) / 2.0F, (float)(ny - 1) / 2.0F, sinang, cosang, 0, 0);
  // Nodes = span in cells + 1 (60 x 40 for a 60 x 40 grid at 0 degrees)
  nx = (int)(ceil(max(abs(x0), abs(x1)) * 2.0F - 0.001F)) + 1;
  ny = (int)(ceil(max(abs(y0), abs(y1)) * 2.0F - 0.001F)) + 1;
}

/// Rotate a 2D grid of data
bool rotateGrid(const Grid& grid, float angdeg,
 Grid& rotgrid) {

  // Constants
  float deg2rad = 3.1415926F / 180.0F;
  float sinang = dm::sin(angdeg * deg2rad);
  float cosang = dm::cos(angdeg * deg2rad);

  // Check
  int nx = grid.n_rows;
  int ny = grid.n_cols;
  if (nx == 0 || ny == 0)
    return false;
  float xcent = (float)(nx - 1) / 2.0F;
  float ycent = (float)(ny - 1) / 2.0F;

  // Create rotgrid if needed
  int nxr = rotgrid.n_rows;
  int nyr = rotgrid.n_cols;
  if (nxr == 0 || nyr == 0) {
    nxr = nx;
    nyr = ny;
    rotGridLimits(nxr, nyr, sinang, cosang);
    rotgrid.set_size(nxr, nyr);
  }
  // Centres are (n - 1) / 2 in all rotation functions, so that rotating and
  // unrotating does not shift results
  float xrcent = (float)(nxr - 1) / 2.0F;
  float yrcent = (float)(nyr - 1) / 2.0F;

  // Assign: traverse rotated grid
  for (int iyr = 0; iyr < nyr; iyr++) {
    float yr = (float)iyr;
    for (int ixr = 0; ixr < nxr; ixr++) {
      float xr = (float)ixr;
      // Unrotate the point
      float x = xr;
      float y = yr;
      rotate(x, y, xrcent, yrcent, -sinang, cosang, xcent, ycent);
      // Unrotated point is x,y
      rotgrid(ixr, iyr) = interpolateGrid(grid, x, y);
    }
  }

  return true;
}

/// Un rotate a 2D grid of data accumulating contents
bool unRotateGridAccum(Grid& grid, float angdeg,
  const Grid& rotgrid) {

  // Constants
  float deg2rad = 3.1415926F / 180.0F;
  float sinang = dm::sin(angdeg * deg2rad);
  float cosang = dm::cos(angdeg * deg2rad);

  // Check
  int nx = grid.n_rows;
  int ny = grid.n_cols;
  if (nx == 0 || ny == 0)
    return false;
  // Centres (n - 1) / 2, as in rotateGrid
  float xcent = (float)(nx - 1) / 2.0F;
  float ycent = (float)(ny - 1) / 2.0F;
  int nxr = rotgrid.n_rows;
  int nyr = rotgrid.n_cols;
  if (nxr == 0 || nyr == 0)
    return false;
  float xrcent = (float)(nxr - 1) / 2.0F;
  float yrcent = (float)(nyr - 1) / 2.0F;

  // Assign: traverse unrotated grid
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      float x = (float)ix;
      float y = (float)iy;
      // Rotate the point (changes x and y)
      rotate(x, y, xcent, ycent, sinang, cosang, xrcent, yrcent);
      // Rotated point is x,y
      grid(ix, iy) += interpolateGrid(rotgrid, x, y);
    }
  }

  return true;
}

/// Un rotate a 2D grid of angles in degrees and add rotation to data
/// without accumulating
bool unRotateAngleGrid(Grid& grid, float angdeg,
  const Grid& rotgrid) {
  // Constants
  float deg2rad = 3.1415926F / 180.0F;
  float sinang = dm::sin(angdeg * deg2rad);
  float cosang = dm::cos(angdeg * deg2rad);

  // Check
  int nx = grid.n_rows;
  int ny = grid.n_cols;
  if (nx == 0 || ny == 0)
    return false;
  // Centres (n - 1) / 2, as in rotateGrid
  float xcent = (float)(nx - 1) / 2.0F;
  float ycent = (float)(ny - 1) / 2.0F;
  int nxr = rotgrid.n_rows;
  int nyr = rotgrid.n_cols;
  if (nxr == 0 || nyr == 0)
    return false;
  float xrcent = (float)(nxr - 1) / 2.0F;
  float yrcent = (float)(nyr - 1) / 2.0F;

  // Assign: traverse unrotated grid
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      float x = (float)ix;
      // y is set for every cell: rotate() changes it
      float y = (float)iy;
      // Rotate the point (changes x and y)
      rotate(x, y, xcent, ycent, sinang, cosang, xrcent, yrcent);
      // Rotated point is x,y
      grid(ix, iy) = interpolateGrid(rotgrid, x, y, 0.0F, true) + angdeg;
    }
  }

  return true;
}

/// One pass of a 5-point smoothing filter (edges repeat the edge value)
Grid smooth5(const Grid& a) {
  int nx = (int)a.n_rows;
  int ny = (int)a.n_cols;
  Grid b(nx, ny);
  for (int iy = 0; iy < ny; iy++) {
    int iys = iy > 0 ? iy - 1 : iy;
    int iyn = iy < ny - 1 ? iy + 1 : iy;
    for (int ix = 0; ix < nx; ix++) {
      int ixw = ix > 0 ? ix - 1 : ix;
      int ixe = ix < nx - 1 ? ix + 1 : ix;
      b(ix, iy) = (a(ixw, iy) + a(ixe, iy) + a(ix, iys) + a(ix, iyn) +
        4.0F * a(ix, iy)) / 8.0F;
    }
  }
  return b;
}

} // namespace stdsa
