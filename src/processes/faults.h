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
    Kinematic faults (normal, reverse, strike-slip, oblique)

    Each fault is a surface trace (polyline, model coordinates in m, the same
    frame as the channel sources), a dip, a rake (or a type) and a slip rate
    (m/ka) with an optional time curve (multiplier).

    The horizontal motion of the hanging-wall side relative to the other side
    is built from the rake: a dip-slip part (opening or closing normal to the
    reference strike: strike, or the direction from the first to the
    last trace point) and a strike-slip part (parallel to it). At each trace
    segment, the component of that motion normal to the segment (opening > 0)
    gives the vertical motion:
      dip-slip part: throw = opening * tan(dip), shared between the hanging
        wall (1 / (1 + r)) and the footwall (r / (1 + r)), r = footwall ratio
        (normal fault: hanging wall down, footwall up; reverse: the opposite)
        at bends both sides subside by (opening / 2) * tan(dip) (releasing
        bend, pull-apart) or rise (restraining bend, push-up)
      oblique slip: both
    The motion decays exponentially away from the trace and tapers to zero at
    the fault tips.

    The vertical displacement is added to TECTONICS, so all outputs treat
    it like vertical tectonics.

    Linkage: overlapping fault tips make a relay ramp by themselves (the
    tapers add up). A fault with link_to = j hard-links to fault j once
    its accumulated slip reaches link_threshold: both traces are joined
    by a breaching segment across the relay (from the tip of the trailing
    fault on the leading one to the tip of the leading fault on the trailing
    one), the joined fault takes the slip rate and parameters of the linking
    fault, and fault j stops.

    Lateral motion (lateral): the sediment columns also move
    horizontally. Per m of slip the hanging-wall side moves by half the
    horizontal motion of the rake (heave and strike-slip) and the footwall
    by half of it the other way, with the along-strike taper and, if
    lateral_decay > 0, an exponential decay away from the trace
    (0: rigid blocks). Each column carries the motion it has not made yet
    and moves by whole cells once that reaches them. A node takes the
    column arriving closest to it; where columns converge (thrusts, motion
    decaying away from the fault) the others are overridden and lost (the
    hanging wall is not stacked over the footwall); a node no column
    reaches keeps a copy of its own (stretched: the gap opened by heave at
    the fault, inflow over the grid edge). A column never crosses a
    lateral fault: it stops on its side.

    Profile across the fault (profile):
      decay: the motion decays as exp(-distance / decay) on each side
      inclined shear: the hanging wall of a listric fault (dip at the
        surface, flattening to detachment_depth: depth = D (1 -
        exp(-x tan(dip) / D))) deforms by antithetic shear at
        shear_angle from the horizontal; its subsidence at a
        distance x is that of the fault where the shear line through x
        meets it (rollover); the footwall decays as above
      trishear: the hanging wall moves rigidly above a fault whose upper
        tip lies at tip_depth, with a triangular zone of distributed
        shear (apex angle trishear_angle, linear velocity field) ahead
        of the tip folding the surface above it; the tip rises along the
        fault by propagation times the slip (P/S; also for elastic,
        until it reaches the surface); the hanging-wall motion
        decays over hw_decay far from the fault, the footwall share
        decays as above
      elastic: surface displacement of a dislocation in an elastic
        half-space (Okada 1985; Poisson's ratio 0.25) from tip_depth
        to bottom_depth, the slip tapered along strike in patches;
        it gives the vertical motion of both sides (footwall ratio and
        decay lengths are not used) and, with lateral, the
        horizontal motion
      fault bend: a thrust (or normal fault) with a lower flat at
        detachment_depth, a ramp at the fault dip and an upper flat at
        flat_depth (0: the ramp reaches the surface at the trace);
        fault-parallel flow: the ground between the two axial surfaces
        that bisect the bends rises (falls) by sin(dip) per m of slip,
        the rest of the sheet only moves horizontally (with
        lateral, the whole sheet moves: 1 per m of slip on the
        flats, cos(dip) over the ramp; the footwall stays); the fold
        grows as the sheet carries the uplifted ground off the ramp
      detachment fold: a fold over a detachment at detachment_depth,
        centred on the trace (fold axis), cosine shape of half-width
        fold_width (default twice the depth), growing by limb
        rotation; area balance: crest uplift = shortening x depth /
        half-width; factor is the shortening rate (the dip is not
        used); reverse types fold up (anticline), normal types down
    The 2-D profiles (inclined shear, trishear, fault bend, detachment
    fold) are applied across the
    nearest trace segment and tapered along strike as for decay.

    Thrust sequence ([thrust_sequence]): of the faults it lists, one at a
    time takes its slip (the others rest):
      slip: each in the order listed until it has slipped slip m, then the
        next (list them hinterland to foreland for a forward-breaking
        sequence, foreland to hinterland for break-back; a fault may come
        back later in the list: out of sequence)
      taper: listed hinterland to foreland; the wedge grows by its
        critical taper. The crest of a thrust is where its uplift per m of
        slip is at least half its largest; its height is the mean surface
        there. With crests from the highest one in the wedge to the next
        thrust ahead sloping at critical_taper (degrees) or more, that
        thrust starts (the front moves forward); else, with the slope
        from the highest crest to the front below critical_taper (the
        wedge is subcritical, e.g. eroded), the thrust behind the front
        with the lowest crest takes the slip (out of sequence) and
        thickens the wedge; else the front thrust slips.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iostream>
#include <vector>
#include "../core/piecewise_curve.h"
#include "../core/types.h"
#include "../model/checkpoint.h"

namespace stdsa {

/// Settings of the faults ([[fault]]; one entry per fault; 0 or a
/// missing entry means the default)
struct FaultInput {
  Vec factor; // factor: slip rate (m/ka)
  CurveList trace; // trace: surface trace (x, y in m)
  Vec type; // type: 1 normal, 2 reverse, 3 dextral, 4 sinistral, 5 rake
  Vec rake; // rake: degrees (type 5)
  Vec dip; // dip: degrees
  Vec hw_side; // hw_side: 1 right of trace direction, -1 left
  Vec strike; // strike: reference strike azimuth (degrees, 0: trace ends)
  Vec hw_decay; // hw_decay: hanging-wall decay length (m)
  Vec fw_decay; // fw_decay: footwall decay length (m)
  Vec fw_ratio; // fw_ratio: footwall uplift / hanging-wall subsidence
  Vec taper; // taper: 1 elliptical, 2 bell, 3 none
  std::vector<PiecewiseCurve> time_curve; // time_curve: slip-rate multiplier through time
  Vec link; // link_to: fault number (1-based) to hard-link to, 0 none
  Vec link_threshold; // link_threshold: accumulated slip to link (m)
  Vec lateral; // lateral: 1 the columns move horizontally, 0 not
  Vec lateral_decay; // lateral_decay: decay length (m), 0 rigid blocks
  Vec profile; // profile: 1 decay, 2 inclined shear, 3 trishear, 4 elastic
  Vec detach_depth; // detachment_depth: listric detachment depth (m)
  Vec shear_angle; // shear_angle: inclined shear, degrees from horizontal
  Vec tip_depth; // tip_depth: depth of the upper tip (m), 0 emergent
  Vec trishear_angle; // trishear_angle: trishear apex angle (degrees)
  Vec propagation; // propagation: tip propagation / slip (P/S)
  Vec bottom_depth; // bottom_depth: depth of the lower edge (m)
  Vec flat_depth; // flat_depth: fault-bend fold, upper flat depth (m)
  Vec fold_width; // fold_width: detachment fold half-width (m)
};

/// Order in which the thrusts take their slip ([thrust_sequence])
struct ThrustSequenceInput {
  Vec faults; // faults: fault numbers (from 1) in their order
  double rule = 0; // rule: 1 "slip", 2 "taper"; 0: no sequence
  Vec slip; // slip: slip of each entry before the next (m; one: all)
  double critical_taper = 0; // critical_taper: degrees
};

/// Fault types (type)
enum class FaultType { Normal = 1, Reverse = 2, Dextral = 3, Sinistral = 4,
  Rake = 5 };

/// Along-strike taper (taper)
enum class FaultTaper { Elliptical = 1, Bell = 2, None = 3 };

enum class FaultProfile { Decay = 1, InclinedShear = 2, Trishear = 3,
  Elastic = 4, FaultBend = 5, DetachmentFold = 6 };

/// One fault with its parameters (defaults applied) and its displacement
/// per m of slip at every grid node
struct Fault {
  Curve trace; // Surface trace (x, y in m)
  double factor = 0; // Slip rate (m/ka)
  FaultType type = FaultType::Normal;
  double rake = -90; // Degrees
  double dip = 60; // Degrees
  int hwside = 1; // 1: hanging wall right of trace direction, -1: left
  double strike = 0; // Reference strike azimuth (degrees; 0: first to last point)
  double hwdecay = 4000; // Hanging-wall decay length (m)
  double fwdecay = 2000; // Footwall decay length (m)
  double fwratio = 0.25; // Footwall uplift / hanging-wall subsidence
  FaultTaper taper = FaultTaper::Elliptical;
  double length = 0; // Trace length (m)
  PiecewiseCurve time_curve; // Slip-rate multiplier through time
  int link = -1; // Fault index (0-based) to hard-link to, -1 none
  double link_threshold = 0; // Accumulated slip to link (m)
  Grid response; // Vertical displacement per m of slip (m/m)
  bool lateral = false; // Columns move horizontally
  double latdecay = 0; // Decay length of the lateral motion (m; 0: rigid)
  Grid ux, uy; // Horizontal displacement per m of slip (m/m), if lateral
  IntGrid side; // 1 hanging wall, -1 footwall, 0 beyond the tips
  FaultProfile profile = FaultProfile::Decay;
  double detach = 6000; // Detachment depth (m), inclined shear
  double shearangle = 60; // Shear angle from horizontal (degrees)
  double tip0 = 0; // Initial depth of the upper tip (m)
  double tip = 0; // Current depth of the upper tip (m)
  double triangle = 60; // Trishear apex angle (degrees)
  double propagation = 0; // Tip propagation / slip
  double bottom = 10000; // Depth of the lower edge (m), elastic
  double flat = 0; // Upper flat depth (m), fault-bend fold; 0: emergent ramp
  double foldwidth = 0; // Half-width (m), detachment fold
};

/// All faults of a model
class FaultSet {
public:
  /// Build from the settings read; checks input, applies defaults and
  /// computes the displacement per m of slip on a grid of nx * ny nodes
  /// with spacing cellside
  bool build(const FaultInput& in, const ThrustSequenceInput& seq,
    double cellside, int nx, int ny, std::ostream& ostr);

  /// Number of faults
  size_t size() const { return faults_.size(); }

  /// Whether any fault has a non-zero slip rate
  bool active() const;

  /// Add the vertical displacement of all faults between timebeg and
  /// timeend (ka) to tectonics, and set throw to that increment. Faults
  /// whose accumulated slip has reached their link threshold are linked
  /// first (reported on log). surface: the surface at timebeg (for the
  /// thrust sequence by taper)
  bool addDisplacement(Grid& tectonics, double timebeg, double timeend,
    Grid& throwinc, const Grid& surface, std::ostream& log);

  /// Whether the thrust sequence needs the surface
  bool sequenceByTaper() const { return seq_rule_ == 2; }

  /// Slip of each fault in the last addDisplacement (m)
  const std::vector<double>& lastSlip() const { return last_slip_; }

  /// Whether the profile of fault i moves buried ground differently from
  /// the surface (inclined shear, trishear, fault bend, detachment fold)
  bool depthDependent(size_t i) const;

  /// Spacing (m) of the depths at which the displacement below the surface
  /// is computed
  void setDepthStep(double step) { depth_step_ = step; }

  /// Vertical displacement per m of slip of fault i at node (ix, iy), at
  /// depth (m) below the surface: the profile with its depths less depth
  /// and its trace moved down the dip by depth / tan(dip) (none for a
  /// detachment fold), zero below a detachment; linear between depths
  /// depth_step apart. False if a grid could not be built.
  bool responseAt(size_t i, int ix, int iy, double depth, double& r);

  /// Stacking: thrusts carry their hanging wall over the footwall (the
  /// footwall columns covered are buried, see buried())
  void setStacking(bool on) { stack_ = on; }

  /// Columns overridden by the lateral motion of the last lateralSources
  /// call that a hanging wall (or thrust sheet) now covers: the node each
  /// lies under, -1 for the others
  const std::vector<int>& buried() const { return buried_; }

  /// Whether any fault moves the columns horizontally
  bool lateral() const;

  /// Largest way (m, along x or y) that the faults carry a column
  /// sideways from begin to end
  double reach(double begin, double end) const;

  /// Source node (iy * nx + ix) of every node for the lateral motion
  /// accumulated by addDisplacement: the columns move by whole cells (the
  /// rest moves with them, for later steps). False if no column moves
  bool lateralSources(std::vector<int>& src);

  /// Print a summary of each fault
  void print(std::ostream& ostr) const;

  const Fault& operator[](size_t i) const { return faults_[i]; }

  /// State kept from step to step, for a checkpoint (checkpoint.h)
  void save(StateWriter& w) const;
  void load(StateReader& r);

private:
  /// Hard-link fault i to its link_to fault; false on failure
  bool linkFault(size_t i);

  /// Choose the fault of the thrust sequence that slips from time on
  void updateSequence(double time, const Grid& surface, std::ostream& log);

  std::vector<Fault> faults_;
  std::vector<double> slip_; // Accumulated slip of each fault (m)
  std::vector<bool> linked_; // Has linked to its link_to fault
  std::vector<bool> absorbed_; // Joined into another fault
  int nx_ = 0, ny_ = 0;
  double cellside_ = 0;
  Grid rx_, ry_; // Lateral motion accumulated and not yet moved (m)
  std::vector<double> last_slip_; // Slip of the last interval (m)
  std::vector<int> buried_; // Node an overridden column lies under, or -1
  bool stack_ = false;
  // Stacking: horizontal motion per m of slip of fault i of the footwall
  // nodes that hold columns of its hanging wall (the sheet carried over
  // the footwall moves on with it); empty: none
  std::vector<Grid> carried_x_, carried_y_;
  bool carried(int q) const;

  // Displacement below the surface: grids every depth_step_ m per fault
  double depth_step_ = 100;
  std::vector<std::vector<Grid>> depth_resp_;
  /// The two levels of the last call of responseAt for each fault. The
  /// layers of a node lie mostly within one level, so most calls need no
  /// read of the level grids.
  struct LastLevels {
    int ix = -1, iy = -1, k = -1;
    double upper = 0.0, lower = 0.0;
  };
  std::vector<LastLevels> last_levels_;
  bool buildDepth(size_t i, int level);

  // Thrust sequence
  int seq_rule_ = 0; // 0 none, 1 slip, 2 taper
  std::vector<int> seq_; // Fault indices in their order
  std::vector<double> seq_slip_; // Slip of each entry (rule slip)
  double seq_taper_ = 0; // Critical taper (degrees)
  std::vector<bool> in_seq_; // Fault is in the sequence
  int seq_pos_ = 0; // Entry under way (slip) or front (taper)
  double seq_acc_ = 0; // Slip of the entry under way (m)
  int seq_active_ = -1; // Fault that slips
  std::vector<bool> seq_back_; // Fault has slipped out of sequence
};

/// Join two fault traces into one: b is put after a along the direction
/// of a (first to last point), reversed if it runs the other way. Where
/// the traces overlap along strike, the overlap is cut by a breaching
/// segment from a at the start of b to b at the end of a. Sets reversed
/// if b was reversed; false if the traces cannot be joined (one inside
/// the other along strike)
bool joinTraces(const Curve& a, const Curve& b, Curve& joined,
  bool& reversed);

/// Compute the vertical displacement per m of slip of one fault on a grid
/// of nx * ny nodes with spacing cellside (node (i, j) at x = i * cellside,
/// y = j * cellside)
bool faultResponse(Fault& fault, int nx, int ny, double cellside);

} // namespace stdsa
