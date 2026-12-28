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

\*---------------------------------------------------------------------------*/

#include "tests/unit/small_run.h"

namespace {

const std::string kHead =
    "[grid]\ncellside = 100\nnx = 10\nny = 5\n"
    "[bathymetry]\nplane = {z0 = 5, slope_x = -0.02, slope_y = 0}\n"
    "[sediments]\ndiameters = [0.5, 0.2, 0.02]\n";
const std::string kTime =
    "[time]\nstep_duration = 1\nstep_count = 2\nsealevel = 0\n";

class Tries {
public:
  /// The run does not start, says all of `words`, and writes nothing
  void refused(const std::string& text, const std::vector<std::string>& words,
               const std::string& head = kHead) {
    const test::RunOutput run = test::runText(folder_, "refused", head + text);
    CHECK_THAT(!run.started && !run.ok, "refused: " + text);
    CHECK_THAT(run.says("ERROR: "), "an error for: " + text);
    for (const std::string& word : words)
      CHECK_THAT(run.says(word), "'" + word + "' in the message of: " + text +
                                     "\n" + run.log);
    CHECK_THAT(!std::filesystem::exists(folder_.file("refused.gridb")),
               "no result of: " + text);
    std::istringstream lines(run.log);
    std::string line;
    while (std::getline(lines, line))
      if (line.compare(0, 6, "ERROR:") == 0) {
        const std::size_t at = line.find("refused.toml");
        std::printf("  %s\n", at == std::string::npos
                                  ? line.c_str()
                                  : line.substr(at).c_str());
      }
  }
  void runs(const std::string& text) {
    const test::RunOutput run = test::runText(folder_, "good", kHead + text);
    CHECK_THAT(run.ok, text + "\n" + run.log);
  }

private:
  test::Folder folder_;
};

} // namespace

int main() {
  Tries t;

  // Rounds
  for (const char* rounds : {"0", "-1", "2.5", "1001"})
    t.refused(kTime + "rounds = " + rounds + "\n", {"rounds", "1 to 1000"});
  t.runs(kTime + "rounds = 1000\n");
  t.runs(kTime);
  // Settings that rounds have replaced
  t.refused(kTime + "[structure]\nsubsteps = 4\n",
            {"substeps", "[time] rounds"});
  t.refused(kTime + "[structure]\norder = \"strang\"\n",
            {"order", "[time] rounds"});

  // Time
  t.refused("[time]\nstep_duration = -1\nstep_count = 2\n", {"step"});
  t.refused("[time]\nstep_duration = 1\nstep_count = 0\n", {"step_count"});

  // Every process, one fault each
  const struct { const char *text, *word; } wrong[] = {
      {"[tide]\nrange = -1\nfactor = 1\ncritical_velocity = [1, 1, 1]\n",
       "[tide] range"},
      {"[tide]\nrange = 1\nfactor = 1\ncritical_velocity = [1, 1]\n",
       "[tide] critical_velocity"},
      {"[pelagic]\nrate = -0.1\ncomposition = [0, 0, 1]\n", "[pelagic] rate"},
      {"[pelagic]\nrate = 0.1\ncomposition = [0, 1]\n",
       "[pelagic] composition"},
      {"[pelagic]\nrate = 0.1\ncomposition = [0, 0, 1]\nmin_depth = 50\n"
       "full_depth = 20\n", "[pelagic] full_depth"},
      {"[pelagic]\nrate = 0.1\ncomposition = [0, 0, 1]\ncarbonate = [4]\n",
       "[pelagic] carbonate"},
      {"[organic]\nproductivity = -5\n", "[organic] productivity"},
      {"[organic]\nproductivity = 5\nburial_max = 2\n",
       "[organic] burial_max"},
      {"[karst]\nrate = -0.1\nsoluble = [1]\n", "[karst] rate"},
      {"[karst]\nrate = 0.1\nsoluble = []\n", "soluble must be"},
      {"[karst]\nrate = 0.1\nsoluble = [7]\n", "[karst] soluble"},
      {"[cementation]\nfrom = [1, 2]\nto = [3]\nmarine_rate = 0.1\n",
       "[cementation] from and to"},
      {"[cementation]\nfrom = [1, 1]\nto = [3, 3]\nmarine_rate = 0.1\n",
       "twice"},
      {"[cementation]\nfrom = [1, 2]\nto = [2, 3]\nmarine_rate = 0.1\n",
       "in from and in to"},
      {"[slope_failure]\ncritical_angle = [30, 20]\n",
       "[slope_failure] critical_angle"},
      {"[slope_failure]\ncritical_angle = [30, 20, 95]\n",
       "[slope_failure] critical_angle"},
      {"[stream_power]\nerodibility = 1\nn = 0\n", "[stream_power] n"},
      {"[stream_power]\nerodibility = -1\n", "[stream_power] needs erodibility"},
      {"[hillslope]\ndiffusivity = -1\n", "[hillslope] diffusivity"},
      {"[compaction]\nporosity = [0.4, 1, 0.4]\ndecay_length = [1, 1, 1]\n",
       "[compaction] porosity"},
      {"[compaction]\nporosity = [0.4, 0.4]\ndecay_length = [1, 1]\n",
       "[compaction] porosity"},
      {"[compaction]\nporosity = [0.4, 0.4, 0.4]\n"
       "decay_length = [1, 0, 1]\n", "[compaction] decay_length"},
      {"[backstrip]\n", "[backstrip]"},
      {"[[growth]]\nfactor = 1\nsed_id = 9\n", "sed_id"},
      {"[[growth]]\nfactor = -1\nsed_id = 1\nlevel_curve = [[0, 1]]\n",
       "[[growth]]"},
      {"[[dispersion]]\ndiffusivity = [1, 1]\n", "diffusivity"},
      {"[[channel]]\nflood_share = 2\nsources = [[0, 100, 20, 0, 0, 0]]\n",
       "flood_share"},
      {"[[wave]]\nsources = [[90, -1, 6, 0.3]]\n", "[[wave]]"},
      {"[[turbidity_current]]\nevent_period = 1\nevent_duration = 2\n"
       "drag = 0\nsources = [[100, 100, 100, 100, 0, 1, 1]]\n", "drag"},
      {"[wave_currents]\n", "[wave_currents]"}};
  for (const auto& w : wrong) t.refused(kTime + w.text, {w.word});

  // All faults are told together
  t.refused(kTime + "[hillslope]\ndiffusivity = -1\n[karst]\nrate = -1\n"
                    "soluble = [9]\n[[dispersion]]\ndiffusivity = [1, 1]\n"
                    "[tide]\nrange = 1\nfactor = 1\nperiod = 0\n"
                    "critical_velocity = [1, 1, 1]\n",
            {"[hillslope] diffusivity", "[karst] rate", "[karst] soluble",
             "[[dispersion]]", "[tide] period"});

  // A process with the rate 0 does not take part, and still its settings
  // must be right
  t.runs(kTime + "[hillslope]\ndiffusivity = 0\n[karst]\nrate = 0\n"
                 "soluble = [1]\n[tide]\nrange = 0\nfactor = 1\n"
                 "critical_velocity = [1, 1, 1]\n");
  return test::result();
}
