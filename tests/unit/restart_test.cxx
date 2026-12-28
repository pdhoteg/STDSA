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

#include "model/checkpoint.h"
#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

constexpr int kSteps = 10;

/// The files that a run writes
const std::vector<std::string> kFiles = {".gridb", "_budget.csv",
                                         "_sequence.csv"};

/// A run in one go, and the same from the checkpoint after a step
void restart(const test::Folder& folder, const std::string& name,
             std::string text, int after) {
  text = test::filledIn(folder, name, text) +
         "[checkpoint]\nevery = 1\nkeep = \"all\"\n";
  const test::RunOutput whole = test::runText(folder, name, text);
  CHECK_THAT(whole.ok, whole.log);
  if (!whole.ok) return;
  std::vector<std::string> wanted;
  for (const std::string& file : kFiles)
    wanted.push_back(test::readBytes(folder.file(name + file)));
  const std::string last = test::readBytes(
      folder.file(name + "_" + std::to_string(kSteps) + ".ckpt"));

  // The run was stopped some time after the checkpoint, in the middle of a
  // step or in the middle of a file
  const std::string checkpoint =
      folder.file(name + "_" + std::to_string(after) + ".ckpt");
  CheckpointHeader header;
  std::string data, error;
  CHECK_THAT(readCheckpoint(checkpoint, header, data, error), error);
  CHECK(header.step == after);
  std::string torn = wanted[0].substr(
      0, header.result_size + (wanted[0].size() - header.result_size) / 3);
  test::writeBytes(folder.file(name + ".gridb"), torn + "torn");

  const test::RunOutput again =
      test::runFile(folder.file(name + ".toml"), {}, checkpoint);
  CHECK_THAT(again.ok, again.log.substr(0, 3000));
  for (std::size_t i = 0; i < kFiles.size(); ++i)
    CHECK_THAT(test::readBytes(folder.file(name + kFiles[i])) == wanted[i],
               name + kFiles[i] + " after a restart at step " +
                   std::to_string(after));
  CHECK_THAT(again.endTables() == whole.endTables(),
             "the tables at the end of the log");
  CHECK_THAT(test::readBytes(folder.file(name + "_" +
                                         std::to_string(kSteps) +
                                         ".ckpt")) == last,
             "the last checkpoint");
  std::printf("%s, restart after step %d of %d: %zu bytes of the result, "
              "%zu of the checkpoint\n", name.c_str(), after, kSteps,
              wanted[0].size(), data.size());
}

/// Checkpoints that must not be used
void refusals(const test::Folder& folder) {
  const std::string text =
      "[grid]\ncellside = 100\nnx = 10\nny = 5\n"
      "[bathymetry]\nplane = {z0 = 5, slope_x = -0.02, slope_y = 0}\n"
      "[time]\nstep_duration = 1\nstep_count = 4\nsealevel = 0\n"
      "[[dispersion]]\ndiffusivity = 50\n[checkpoint]\nevery = 2\n";
  const test::RunOutput run = test::runText(folder, "small", text);
  CHECK_THAT(run.ok, run.log);
  const std::string file = folder.file("small.toml");
  const std::string checkpoint = folder.file("small_4.ckpt");
  const std::string result = folder.file("small.gridb");
  // Only the last one is kept
  CHECK(!std::filesystem::exists(folder.file("small_2.ckpt")));
  const std::string bytes = test::readBytes(result);
  const std::string settings = test::readBytes(file);
  const auto refused = [&](const std::string& what,
                           const std::string& from) {
    const std::string before = test::readBytes(result);
    const test::RunOutput again = test::runFile(file, {}, from);
    CHECK_THAT(!again.started, "refused: " + what);
    CHECK_THAT(again.says("ERROR: "), what);
    CHECK_THAT(test::readBytes(result) == before,
               "the result is as it was: " + what);
    std::printf("%s: %s", what.c_str(),
                again.log.substr(again.log.find("ERROR")).c_str());
  };

  // More steps may be asked for
  test::writeBytes(file, std::regex_replace(settings,
                                            std::regex("step_count = 4"),
                                            "step_count = 6"));
  test::RunOutput more = test::runFile(file, {}, checkpoint);
  CHECK_THAT(more.ok, more.log);
  CHECK(test::resultOf(result).time.size() == 7);
  const std::string longer = test::readBytes(result);
  const test::RunOutput whole = test::runFile(file);
  CHECK(whole.ok && test::readBytes(result) == longer);

  // Another setting
  test::writeBytes(result, bytes);
  test::writeBytes(file, std::regex_replace(settings,
                                            std::regex("diffusivity = 50"),
                                            "diffusivity = 51"));
  test::RunOutput four = test::runText(folder, "small", text);
  CHECK(four.ok);
  CHECK(test::readBytes(result) == bytes);
  test::writeBytes(file, std::regex_replace(settings,
                                            std::regex("diffusivity = 50"),
                                            "diffusivity = 51"));
  refused("another setting", checkpoint);
  test::writeBytes(file, settings);

  // Another result
  std::string other = bytes;
  other[other.size() / 2] ^= 1;
  test::writeBytes(result, other);
  refused("another result", checkpoint);
  test::writeBytes(result, bytes.substr(0, bytes.size() / 2));
  refused("a result that is too short", checkpoint);
  test::writeBytes(result, bytes);

  // A state that this program does not know, as another version writes it
  CheckpointHeader header;
  std::string data, error;
  CHECK(readCheckpoint(checkpoint, header, data, error));
  StateWriter old;
  old.tag("strata");
  old.put(std::vector<double>(100, 1.0));
  const std::string foreign = folder.file("foreign.ckpt");
  CHECK(writeCheckpoint(foreign, header, old, error));
  refused("another version", foreign);
  // One that is cut short, and one that is not there
  const std::string whole_file = test::readBytes(checkpoint);
  test::writeBytes(foreign, whole_file.substr(0, whole_file.size() - 9));
  refused("cut short", foreign);
  refused("no file", folder.file("nothing.ckpt"));

  // And the good one still works
  const test::RunOutput good = test::runFile(file, {}, checkpoint);
  CHECK_THAT(good.ok, good.log);
  CHECK(test::readBytes(result) == bytes);
}

} // namespace

int main(int argc, char* argv[]) {
  test::Folder folder;
  const int part = argc > 1 ? std::stoi(argv[1]) : 0;
  const int after[] = {1, 7, kSteps - 1};
  for (int i = 0; i < 3; ++i) {
    if (part != 0 && part != i + 1) continue;
    restart(folder, "everything", test::everything(kSteps, 2), after[i]);
    restart(folder, "others", test::theOthers(kSteps, 1), after[i]);
  }
  if (part < 2) refusals(folder);
  return test::result();
}
