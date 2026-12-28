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
    Storing and reading back, and refusing damaged data
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <limits>

#include "sequence.h"

using stdsa::Strata;

namespace {

Strata example() {
  Strata s = test::makeStrata(4, 3, 2, 2, 0.1);
  for (int round = 0; round < 12; ++round) {
    s.beginLayer();
    for (long node = 0; node < 12; ++node) test::work(s, node, round, 20);
  }
  return s;
}

void goesOnTheSame() {
  Strata s = example();
  const test::State stored(s);
  Strata back = test::makeStrata(4, 3, 2, 2, 0.1);
  std::string error;
  test::check("stored data are accepted", stored.putInto(back, error));
  test::check("same bytes after reading", test::State(back) == stored);
  for (Strata* each : {&s, &back}) {
    for (int i = 0; i < 100; ++i) {  // 100 times 10 operations
      if (i % 25 == 0) each->beginLayer();
      test::work(*each, i % 12, 100 + i, 10);
    }
  }
  test::check("same bytes after 1,000 more operations",
              test::State(back) == test::State(s));
  test::check("same totals", back.totals() == s.totals());
}

void damaged() {
  Strata s = example();
  const test::State good(s);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double infinite = std::numeric_limits<double>::infinity();
  // A layer with a share, for the node 5
  test::State look(s);
  int layer = s.layers();
  while (look.share(layer)[5] == 0.0) --layer;

  int refused = 0;
  int tried = 0;
  const auto attempt = [&](const char* name,
                           const std::function<void(test::State&)>& damage) {
    test::State bad = good;
    damage(bad);
    std::string error;
    const bool accepted = bad.putInto(s, error);
    const bool fine =
      !accepted && !error.empty() && test::State(s) == good;
    std::printf("      %s: %s\n", name, error.c_str());
    ++tried;
    if (fine) ++refused;
  };
  using S = test::State;
  attempt("rock not a number", [&](S& b) { b.rock()[7] = nan; });
  attempt("rock negative", [&](S& b) { b.rock()[7] = -0.1; });
  attempt("rock sum", [&](S& b) { b.rock()[7] += 0.5; });
  attempt("rock lost negative", [&](S& b) { b.lost()[3] = -1.0; });
  attempt("active negative", [&](S& b) { b.active()[21] = -1.0e-9; });
  attempt("active infinite", [&](S& b) { b.active()[21] = infinite; });
  attempt("active too thick", [&](S& b) { b.active()[21] += 0.01; });
  attempt("volume negative", [&](S& b) { b.volume(2)[20] = -1.0e-30; });
  attempt("volume not a number", [&](S& b) { b.volume(2)[20] = nan; });
  attempt("volume in a wrong layer", [&](S& b) {
    b.volume(s.layers())[20] = 0.5;
    b.share(s.layers())[5] = 0.0;
  });
  attempt("share negative", [&](S& b) { b.share(layer)[5] = -0.01; });
  attempt("share not a number", [&](S& b) { b.share(layer)[5] = nan; });
  attempt("share too large", [&](S& b) { b.share(layer)[5] = 0.2; });
  attempt("share missing", [&](S& b) { b.share(layer)[5] = 0.0; });
  attempt("data too short", [&](S& b) { b.arrays[8].pop_back(); });
  std::string error;
  ++tried;
  const bool negative =
    s.restore(-1, [](void*, size_t) { return true; }, error);
  if (!negative && !error.empty() && test::State(s) == good) ++refused;
  ++tried;
  int left = 6;  // the data end after 6 arrays, in the second layer
  const bool ended =
    s.restore(100, [&](void*, size_t) { return left-- > 0; }, error);
  if (!ended && !error.empty() && test::State(s) == good) ++refused;
  std::printf("      data end: %s\n", error.c_str());
  test::check("damaged data refused with a message, object unchanged; "
              "missed cases", tried - refused, 0.0);
}

} // namespace

int main() {
  goesOnTheSame();
  damaged();
  return test::finish();
}
