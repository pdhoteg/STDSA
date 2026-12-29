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
    Laws of turbidity currents: mixing with the clear water above, erosion
    of the floor, settling, friction of the grains, and the state in which
    a current leaves its canyon

    Units: metres, seconds, volume of grains without pores. Concentrations
    are volumes of grains per volume of current.

    Sources of the laws:
    - Parker, Fukushima, Pantin (1986), J. Fluid Mech. 171: balances of the
      current (eqs. 3 to 5), mixing (eq. 19), concentration at the floor
      (eq. 20), steady current (eqs. 17a to c)
    - Garcia, Parker (1991), J. Hydraul. Eng. 117, and (1993), J. Geophys.
      Res. 98: erosion of loose grains, one size or a mixture
    - Partheniades (1965), J. Hydraul. Div. 91, and van Ledden et al.
      (2004), Cont. Shelf Res. 24: erosion of a bed bound by mud
    - Soulsby (1997), Dynamics of Marine Sands: settling speed of a grain
\*---------------------------------------------------------------------------*/

#pragma once

#include <cmath>
#include <vector>

namespace stdsa {

/// Gravity (m/s2) times the excess density of quartz in water, 1.65: the
/// weight of a unit volume of grains in water per mass of water
constexpr double kGrainWeight = 1.65 * 9.81;

/// Classes finer than this (m) are mud: the limit of silt and sand
constexpr double kMudDiameter = 0.0625e-3;

/// Largest concentration for which the laws hold. Bagnold gives 9 % as the
/// limit up to which turbulence can carry grains without their touching.
constexpr double kDenseLimit = 0.1;

/// Constants of the mixing law, Parker et al. (1986), eq. 19
constexpr double kMixing = 0.00153;
constexpr double kMixingShift = 0.0204;

/// Ratio of the speed at which clear water is mixed in to the speed of the
/// current, for a Richardson number
double mixingRate(double richardson);

/// Thickness after mixing during dt at constant momentum. `discharge` is
/// thickness times speed, `weight` is kGrainWeight times the sediment per
/// area. The equation dh/dt = mixingRate * speed is solved exactly, so a
/// thin fast film cannot swell without bound in one increment.
inline double mixedThickness(double thickness, double discharge,
                             double weight, double dt) {
  // With H = h^2 and Ri = b H, b = weight / discharge^2, the equation is
  // (shift + b H) dH/dt = 2 * mixing * discharge. Its integral is a
  // quadratic equation in H. It is multiplied by discharge^2 here, so that
  // a tiny discharge gives no infinite b.
  const double square = discharge * discharge;
  const double a = kMixingShift * square;
  const double start = thickness * thickness;
  const double right = start * (a + weight * start / 2.0) +
                       2.0 * kMixing * discharge * square * dt;
  const double low = a + std::sqrt(a * a + 2.0 * weight * right);
  const double mixed = std::sqrt(2.0 * right / (low > 0.0 ? low : 1.0));
  // In still water, or to rounding, nothing is mixed in
  return low > 0.0 && mixed > thickness ? mixed : thickness;
}

/// Drag coefficient of the grains alone, at most `drag`
double grainDrag(double thickness, double median, double drag);

/// Ratio of the concentration at the floor to the mean of the current
double floorRatio(double shear_velocity, double settling);

/// Volume share of loose sand that the shear lifts to the floor of the
/// current: e in E = settling * share * e. Mud has no law of its own in a
/// loose bed, see `MixtureLaws::rates`. `diameter` and `settling` are
/// those of the class, `median` and `sigma` (phi scale) those of the bed.
double looseErosion(double grain_shear_velocity, double diameter,
                    double settling, double median, double sigma);

/// Speed at which a bed bound by mud erodes (m/s of grains)
double firmErosion(double grain_shear_velocity, double strength,
                   double erosion);

/// Settling speed of a natural grain in water
double settlingSpeed(double diameter);

/// State of a current at its source
struct SourceState {
  double concentration = 0.0;
  double richardson = 0.0;
  double speed = 0.0;
  double thickness = 0.0;
};

/// The current whose weight balances drag and mixing on the slope `fall`,
/// for a discharge per width above 0 and a concentration above 0
SourceState sourceState(double concentration, double discharge, double fall,
                        double drag);

/// The laws above for a mixture, prepared so that one cell needs few calls
/// of slow functions
class MixtureLaws {
public:
  struct Setup {
    double drag;           // coefficient of the whole drag
    double mud_strength;   // shear that breaks a muddy bed (Pa)
    double mud_erosion;    // erosion of a muddy bed (m/s of grains)
    std::vector<double> diameter, settling, porosity;  // per type
  };
  explicit MixtureLaws(const Setup& setup);

  /// For a bed with the shares `share` under a current: `erosion` gets the
  /// volume of grains taken per area and time from a bed that has only this
  /// type, `fall` the speed at which the mean concentration settles. `fall`
  /// does not depend on the bed; it may be null if it is known.
  ///
  /// The mud of a loose bed leaves with the sand, in the proportion in which
  /// it lies there. The shares are volumes with pores and the rates volumes
  /// of grains, so its rate is that of the sand per volume of sand grains in
  /// the bed, times the part of its own volume that is grains. With the small
  /// settling speed of mud in the law of the sand, a current would wash out
  /// the sand until the mud that is left binds the bed.
  ///
  /// Erosion ends as the concentration nears its limit. For an increment of
  /// dt seconds the concentration at its end counts, so that a thin film
  /// cannot take up more than the limit in one increment.
  void rates(const double* share, double thickness, double speed,
             double concentration, double dt, double* erosion,
             double* fall) const;

  /// The same for a row of cells, each with its bed and its current. The
  /// arrays with one value per type hold all cells of the first type, then
  /// all of the second, and so on. `work` has room for kRowWork values per
  /// cell.
  struct Row {
    int cells;
    const double* thickness;
    const double* speed;
    const double* concentration;
  };
  static const int kRowWork = 8;
  void rates(const Row& row, const double* share, double dt, double* erosion,
             double* fall, double* work) const;

private:
  struct Type {
    double settling;
    double logDiameter;
    double lift;           // all of e that depends only on the type; sand
    double carried;        // settling^1.46, see floorRatio
    double lowest;         // lower limit of the shear velocity
    double solid;          // grains per volume with pores
    double still;          // floorRatio at `lowest` and below
    bool mud;
  };
  Setup setup_;
  double root_;            // of the drag coefficient
  std::vector<Type> types_;
};

} // namespace stdsa
