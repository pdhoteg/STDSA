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
    Rank and conversion of raw grid-file values
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/types.h"

namespace stdsa {

/// Conversion ///
/// Find the used rank of a model (ignore highest single-element dimensions)
/// (result 0 to 4) and find elements in each dimension
int rankUsed(const  float   val, int& nx, int& ny, int& nz, int& nw);
int rankUsed(const    Vec&  vec, int& nx, int& ny, int& nz, int& nw);
int rankUsed(const  Grid&  lay, int& nx, int& ny, int& nz, int& nw);
int rankUsed(const Volume&  vol, int& nx, int& ny, int& nz, int& nw);
int rankUsed(const  GridData&  mod, int& nx, int& ny, int& nz, int& nw);
int rankUsed(const  Curve&  cur, int& nx, int& ny, int& nz, int& nw);
int rankUsed(const CurveList& vcur, int& nx, int& ny, int& nz, int& nw);
int rankUsed(const TableList& vtab, int& nx, int& ny, int& nz, int& nw);

/// Convert from a model to other types if dimensions permit.
/// Return false if not
bool convert(const GridData& mod, float&  val);
bool convert(const GridData& mod, Vec&    vec);
bool convert(const GridData& mod, Grid&  lay);
bool convert(const GridData& mod, Volume& vol);
bool convert(const GridData& mod, Curve&  cur);
bool convert(const GridData& mod, CurveList& vcur);
bool convert(const GridData& mod, TableList& vtab);

/// Increment the highest dimension by 1
void incrementHighDim(Vec& vec);
void incrementHighDim(Grid& lay);
void incrementHighDim(Volume& vol);
void incrementHighDim(GridData& mod);
void incrementHighDim(Curve& cur);
void incrementHighDim(CurveList& vcur);
void incrementHighDim(TableList& vtab);

/// Remove an element from a vector, row from a layer
/// or layer from a volume
void removeHighDim(Vec& vec, int ipos);
void removeHighDim(Grid& lay, int ipos);
void removeHighDim(Volume& vol, int ipos);

/// Create a new layer on top of a volume (copy the last layer)
bool newLayer(Volume& volume);

/// Append a model to another (must have same volume dimensions)
bool appendData(GridData& mod, const GridData& modtoapp);

} // namespace stdsa
