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
    Ensembles and sensitivity
\*---------------------------------------------------------------------------*/

#include "ensemble.h"
#include "measures.h"
#include "model_input.h"
#include "../core/detmath.h"
#include "../io/run_file.h"
#include "../io/toml.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <sstream>
#include <thread>
#include <vector>

#ifndef _WIN32
#include <cerrno>
#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
extern char** environ;
#endif

namespace stdsa {

namespace {

using toml::Value;
namespace fs = std::filesystem;

struct Parameter {
  std::string key;
  double min = 0, max = 0;
  bool has_range = false;
  bool log = false;
  int levels = 0; // grid (0: the ensemble's)
  std::vector<double> values; // list
  double start = 0; // calibrate: first guess
  bool has_start = false;
};

/// calibrate: an observed value of a measure
struct Target {
  std::string measure;
  int index = -1; // Of the measure
  double value = 0, sigma = 1;
  bool has_value = false;
};

struct Ensemble {
  std::string file, run, output, method = "latin_hypercube";
  int members = 0, levels = 0, trajectories = 10, threads = 0;
  std::uint64_t seed = 1;
  bool keep_results = false;
  int max_runs = 100; // calibrate
  double tolerance = 0.01, initial_step = 0.25; // calibrate (unit range)
  std::vector<Parameter> params;
  std::vector<Measure> measures;
  std::vector<Target> targets;
};

/// Random numbers that are the same on every platform (splitmix64)
class Random {
public:
  explicit Random(std::uint64_t seed) : s_(seed) {}
  std::uint64_t next() {
    std::uint64_t z = (s_ += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  double uniform() { return (double)(next() >> 11) * (1.0 / 9007199254740992.0); }
  int below(int n) { return (int)(next() % (std::uint64_t)n); }
  void shuffle(std::vector<int>& v) {
    for (int i = (int)v.size() - 1; i > 0; i--)
      std::swap(v[i], v[below(i + 1)]);
  }
private:
  std::uint64_t s_;
};

bool getNumber(const Value& v, const std::string& what, double& x,
    std::string& err) {
  if (!v.isNumber()) {
    err = v.where() + ": " + what + " must be a number, not " + v.kindName();
    return false;
  }
  x = std::strtod(v.text.c_str(), nullptr);
  return true;
}

bool getInt(const Value& v, const std::string& what, int lo, int& n,
    std::string& err) {
  double x;
  if (!getNumber(v, what, x, err))
    return false;
  if (x != std::floor(x) || x < lo || x > 1e6) {
    err = v.where() + ": " + what + " must be a whole number of at least " +
      std::to_string(lo);
    return false;
  }
  n = (int)x;
  return true;
}

bool getText(const Value& v, const std::string& what, std::string& s,
    std::string& err) {
  if (!v.isString()) {
    err = v.where() + ": " + what + " must be a string";
    return false;
  }
  s = v.text;
  return true;
}

bool readParameter(const Value& t, Parameter& p, std::string& err) {
  bool has_min = false, has_max = false;
  for (const auto& f : t.fields) {
    const std::string& k = f.first;
    const Value& v = f.second;
    if (k == "key") {
      if (!getText(v, k, p.key, err))
        return false;
    }
    else if (k == "min") {
      if (!getNumber(v, k, p.min, err))
        return false;
      has_min = true;
    }
    else if (k == "max") {
      if (!getNumber(v, k, p.max, err))
        return false;
      has_max = true;
    }
    else if (k == "scale") {
      std::string s;
      if (!getText(v, k, s, err))
        return false;
      if (s != "linear" && s != "log") {
        err = v.where() + ": scale must be \"linear\" or \"log\"";
        return false;
      }
      p.log = s == "log";
    }
    else if (k == "levels") {
      if (!getInt(v, k, 1, p.levels, err))
        return false;
    }
    else if (k == "start") {
      if (!getNumber(v, k, p.start, err))
        return false;
      p.has_start = true;
    }
    else if (k == "values") {
      if (!v.isArray() || v.items.empty()) {
        err = v.where() + ": values must be an array of numbers";
        return false;
      }
      for (const Value& e : v.items) {
        double x;
        if (!getNumber(e, "values", x, err))
          return false;
        p.values.push_back(x);
      }
    }
    else {
      err = v.where() + ": unknown key '" + k + "' in [[parameter]] (key, "
        "min, max, scale, levels, values, start)";
      return false;
    }
  }
  if (p.key.empty() || p.key.find_first_of("=, \t\"") != std::string::npos) {
    err = t.where() + ": a [[parameter]] needs a key (a path in the run "
      "file, e.g. \"dispersion[1].factor\", without spaces or commas)";
    return false;
  }
  if (has_min != has_max) {
    err = t.where() + ": give both min and max";
    return false;
  }
  p.has_range = has_min;
  if (p.has_range && !(p.max > p.min)) {
    err = t.where() + ": max must be above min";
    return false;
  }
  if (p.log && p.has_range && !(p.min > 0)) {
    err = t.where() + ": scale = \"log\" needs min > 0";
    return false;
  }
  if (p.has_start && p.has_range && (p.start < p.min || p.start > p.max)) {
    err = t.where() + ": start must be between min and max";
    return false;
  }
  return true;
}

bool readTarget(const Value& t, Target& g, std::string& err) {
  for (const auto& f : t.fields) {
    const std::string& k = f.first;
    const Value& v = f.second;
    if (k == "measure") {
      if (!getText(v, k, g.measure, err))
        return false;
    }
    else if (k == "value") {
      if (!getNumber(v, k, g.value, err))
        return false;
      g.has_value = true;
    }
    else if (k == "sigma") {
      if (!getNumber(v, k, g.sigma, err))
        return false;
      if (!(g.sigma > 0)) {
        err = v.where() + ": sigma must be above 0";
        return false;
      }
    }
    else {
      err = v.where() + ": unknown key '" + k + "' in [[target]] (measure, "
        "value, sigma)";
      return false;
    }
  }
  if (g.measure.empty() || !g.has_value) {
    err = t.where() + ": a [[target]] needs measure and value";
    return false;
  }
  return true;
}

bool readEnsemble(const std::string& file, Ensemble& e, std::string& err) {
  Value root;
  if (!toml::parseFile(file, root, err))
    return false;
  e.file = file;
  for (const auto& f : root.fields) {
    const std::string& k = f.first;
    const Value& v = f.second;
    if (k == "run" || k == "output" || k == "method") {
      if (!getText(v, k, k == "run" ? e.run : k == "output" ? e.output :
          e.method, err))
        return false;
    }
    else if (k == "members") {
      if (!getInt(v, k, 1, e.members, err))
        return false;
    }
    else if (k == "levels") {
      if (!getInt(v, k, 2, e.levels, err))
        return false;
    }
    else if (k == "trajectories") {
      if (!getInt(v, k, 1, e.trajectories, err))
        return false;
    }
    else if (k == "max_runs") {
      if (!getInt(v, k, 2, e.max_runs, err))
        return false;
    }
    else if (k == "tolerance" || k == "initial_step") {
      double& x = k == "tolerance" ? e.tolerance : e.initial_step;
      if (!getNumber(v, k, x, err))
        return false;
      if (!(x > 0) || x > 1) {
        err = v.where() + ": " + k + " must be above 0 and at most 1 (a "
          "part of each parameter's range)";
        return false;
      }
    }
    else if (k == "target") {
      if (!v.isArray() || !v.tableArray) {
        err = v.where() + ": targets are [[target]] tables";
        return false;
      }
      for (const Value& t : v.items) {
        Target g;
        if (!readTarget(t, g, err))
          return false;
        e.targets.push_back(g);
      }
    }
    else if (k == "threads") {
      if (!getInt(v, k, 0, e.threads, err))
        return false;
    }
    else if (k == "seed") {
      int s;
      if (!getInt(v, k, 0, s, err))
        return false;
      e.seed = (std::uint64_t)s;
    }
    else if (k == "keep_results") {
      if (!v.isBool()) {
        err = v.where() + ": keep_results must be true or false";
        return false;
      }
      e.keep_results = v.text == "true";
    }
    else if (k == "parameter") {
      if (!v.isArray() || !v.tableArray) {
        err = v.where() + ": parameters are [[parameter]] tables";
        return false;
      }
      for (const Value& t : v.items) {
        Parameter p;
        if (!readParameter(t, p, err))
          return false;
        e.params.push_back(p);
      }
    }
    else if (k != "measure") {
      err = v.where() + ": unknown key '" + k + "' in an ensemble file "
        "(run, output, method, members, levels, trajectories, seed, "
        "threads, keep_results, max_runs, tolerance, initial_step, "
        "[[parameter]], [[measure]], [[target]])";
      return false;
    }
  }
  std::string dir = runFolder(file);
  if (!readMeasures(root, e.measures, err, dir))
    return false;
  if (e.run.empty()) {
    err = file + ": run (the base run file) must be given";
    return false;
  }
  if (e.output.empty()) {
    err = file + ": output (the folder of the members) must be given";
    return false;
  }
  if (e.params.empty()) {
    err = file + ": no [[parameter]] tables";
    return false;
  }
  if (e.measures.empty()) {
    err = file + ": no [[measure]] tables";
    return false;
  }
  const std::string& m = e.method;
  if (m != "latin_hypercube" && m != "grid" && m != "morris" &&
      m != "list" && m != "calibrate") {
    err = file + ": method must be \"latin_hypercube\", \"grid\", "
      "\"morris\", \"list\" or \"calibrate\"";
    return false;
  }
  if ((m == "calibrate") == e.targets.empty()) {
    err = file + ": [[target]] tables are " + (m == "calibrate" ?
      "needed by" : "only for") + " method calibrate";
    return false;
  }
  if (m == "calibrate" && e.max_runs < (int)e.params.size() + 1) {
    err = file + ": max_runs must be at least " +
      std::to_string(e.params.size() + 1) + " (the first simplex)";
    return false;
  }
  for (Target& g : e.targets) {
    for (size_t i = 0; i < e.measures.size(); i++)
      if (e.measures[i].name == g.measure)
        g.index = (int)i;
    if (g.index < 0) {
      err = file + ": target measure '" + g.measure + "' is not one of the "
        "[[measure]] tables";
      return false;
    }
  }
  for (const Parameter& p : e.params) {
    if (m == "list" ? p.values.empty() : !p.has_range) {
      err = file + ": parameter '" + p.key + "' needs " + (m == "list" ?
        "values (method list)" : "min and max");
      return false;
    }
    if (m == "list" && p.values.size() != e.params[0].values.size()) {
      err = file + ": every parameter needs as many values (method list)";
      return false;
    }
  }
  if (m == "latin_hypercube" && e.members < 2) {
    err = file + ": method latin_hypercube needs members (at least 2)";
    return false;
  }
  e.run = runPath(e.run, dir);
  e.output = runPath(e.output, dir);
  return true;
}

/// Value of a parameter at u in [0, 1] of its range
double valueAt(const Parameter& p, double u) {
  if (p.log) {
    double a = dm::log10(p.min), b = dm::log10(p.max);
    return dm::pow(10.0, a + u * (b - a));
  }
  return p.min + u * (p.max - p.min);
}

std::string numberText(double v) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%.6g", v);
  return buf;
}

/// The members: one value per parameter each; for morris also the place
/// of each in its trajectory
struct Design {
  std::vector<std::vector<double>> values;
  std::vector<std::vector<double>> unit; // Position in [0, 1] (morris)
  std::vector<int> changed; // morris: parameter changed from the member
                            // before (-1: first of a trajectory)
};

Design makeDesign(const Ensemble& e) {
  Design d;
  int k = (int)e.params.size();
  Random rng(e.seed);
  if (e.method == "list") {
    for (size_t i = 0; i < e.params[0].values.size(); i++) {
      std::vector<double> v;
      for (const Parameter& p : e.params)
        v.push_back(p.values[i]);
      d.values.push_back(v);
    }
  }
  else if (e.method == "latin_hypercube") {
    int n = e.members;
    std::vector<std::vector<double>> cols(k);
    for (int j = 0; j < k; j++) {
      std::vector<int> perm(n);
      for (int i = 0; i < n; i++)
        perm[i] = i;
      rng.shuffle(perm);
      for (int i = 0; i < n; i++)
        cols[j].push_back(valueAt(e.params[j], (perm[i] + rng.uniform()) /
          n));
    }
    for (int i = 0; i < n; i++) {
      std::vector<double> v;
      for (int j = 0; j < k; j++)
        v.push_back(cols[j][i]);
      d.values.push_back(v);
    }
  }
  else if (e.method == "grid") {
    std::vector<int> lev(k), idx(k, 0);
    for (int j = 0; j < k; j++)
      lev[j] = e.params[j].levels > 0 ? e.params[j].levels :
        (e.levels > 0 ? e.levels : 3);
    while (true) {
      std::vector<double> v;
      for (int j = 0; j < k; j++)
        v.push_back(valueAt(e.params[j], lev[j] > 1 ?
          (double)idx[j] / (lev[j] - 1) : 0.5));
      d.values.push_back(v);
      int j = k - 1; // The last parameter changes fastest
      while (j >= 0 && ++idx[j] == lev[j])
        idx[j--] = 0;
      if (j < 0)
        break;
    }
  }
  else { // morris
    int p = e.levels > 0 ? e.levels : 4;
    double delta = p / (2.0 * (p - 1));
    std::vector<double> bases;
    for (int j = 0; j < p; j++)
      if ((double)j / (p - 1) + delta <= 1 + 1e-9)
        bases.push_back((double)j / (p - 1));
    for (int r = 0; r < e.trajectories; r++) {
      std::vector<double> u(k), step(k);
      for (int j = 0; j < k; j++) {
        double b = bases[rng.below((int)bases.size())];
        bool up = rng.below(2) == 0;
        u[j] = up ? b : b + delta;
        step[j] = up ? delta : -delta;
      }
      std::vector<int> order(k);
      for (int j = 0; j < k; j++)
        order[j] = j;
      rng.shuffle(order);
      for (int m = 0; m <= k; m++) {
        if (m > 0)
          u[order[m - 1]] += step[order[m - 1]];
        std::vector<double> v;
        for (int j = 0; j < k; j++)
          v.push_back(valueAt(e.params[j], u[j]));
        d.values.push_back(v);
        d.unit.push_back(u);
        d.changed.push_back(m > 0 ? order[m - 1] : -1);
      }
    }
  }
  // The values as written, so that the runs use exactly what is reported
  for (auto& v : d.values)
    for (double& x : v)
      x = std::strtod(numberText(x).c_str(), nullptr);
  return d;
}

/// Run a program with its arguments (args[0] the program), its output and
/// errors going to the file log; returns whether it ended with code 0.
/// (std::system is not used on macOS and Linux: there calls of it from
/// several threads may wait for each other.)
bool runProgram(const std::vector<std::string>& args, const std::string& log) {
#ifdef _WIN32
  std::string cmd;
  for (const std::string& a : args)
    cmd += (cmd.empty() ? "\"" : " \"") + a + "\"";
  cmd += " > \"" + log + "\" 2>&1";
  return std::system(("\"" + cmd + "\"").c_str()) == 0;
#else
  posix_spawn_file_actions_t fa;
  posix_spawn_file_actions_init(&fa);
  posix_spawn_file_actions_addopen(&fa, 1, log.c_str(),
    O_WRONLY | O_CREAT | O_TRUNC, 0644);
  posix_spawn_file_actions_adddup2(&fa, 1, 2);
  std::vector<char*> argv;
  for (const std::string& a : args)
    argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  pid_t pid;
  int rc = posix_spawnp(&pid, args[0].c_str(), &fa, nullptr, argv.data(),
    environ);
  posix_spawn_file_actions_destroy(&fa);
  if (rc != 0)
    return false;
  int status = 0;
  while (waitpid(pid, &status, 0) < 0)
    if (errno != EINTR)
      return false;
  return WIFEXITED(status) && WEXITSTATUS(status) == 0;
#endif
}

/// TOML literal string of a path
std::string tomlPath(const std::string& s) {
  return "'" + s + "'";
}

std::string memberName(int i, int n) {
  int width = n < 1000 ? 3 : (int)std::to_string(n).size();
  std::ostringstream os;
  os << "member_" << std::setw(width) << std::setfill('0') << i + 1;
  return os.str();
}

std::vector<std::string> memberSettings(const Ensemble& e,
    const std::vector<double>& values) {
  std::vector<std::string> s;
  for (size_t j = 0; j < e.params.size(); j++)
    s.push_back(e.params[j].key + "=" + numberText(values[j]));
  return s;
}

/// Read name,value lines of a member's measures.csv
bool readMemberMeasures(const std::string& path, const Ensemble& e,
    std::vector<double>& values) {
  std::ifstream in(path);
  if (!in)
    return false;
  values.assign(e.measures.size(), std::numeric_limits<double>::quiet_NaN());
  std::string line;
  std::getline(in, line); // Header
  while (std::getline(in, line)) {
    size_t c = line.find(',');
    if (c == std::string::npos)
      continue;
    std::string name = line.substr(0, c), v = line.substr(c + 1);
    for (size_t i = 0; i < e.measures.size(); i++)
      if (e.measures[i].name == name && v != "nan")
        values[i] = std::strtod(v.c_str(), nullptr);
  }
  return true;
}

/// Ranks from 1, ties sharing their mean rank
std::vector<double> ranks(const std::vector<double>& x) {
  int n = (int)x.size();
  std::vector<int> idx(n);
  for (int i = 0; i < n; i++)
    idx[i] = i;
  std::stable_sort(idx.begin(), idx.end(),
    [&](int a, int b) { return x[a] < x[b]; });
  std::vector<double> r(n);
  for (int i = 0; i < n;) {
    int j = i;
    while (j + 1 < n && x[idx[j + 1]] == x[idx[i]])
      j++;
    for (int m = i; m <= j; m++)
      r[idx[m]] = (i + j) / 2.0 + 1;
    i = j + 1;
  }
  return r;
}

double pearson(const std::vector<double>& a, const std::vector<double>& b) {
  int n = (int)a.size();
  if (n < 3)
    return std::numeric_limits<double>::quiet_NaN();
  double ma = 0, mb = 0;
  for (int i = 0; i < n; i++) {
    ma += a[i];
    mb += b[i];
  }
  ma /= n;
  mb /= n;
  double sab = 0, saa = 0, sbb = 0;
  for (int i = 0; i < n; i++) {
    sab += (a[i] - ma) * (b[i] - mb);
    saa += (a[i] - ma) * (a[i] - ma);
    sbb += (b[i] - mb) * (b[i] - mb);
  }
  if (!(saa > 0) || !(sbb > 0))
    return std::numeric_limits<double>::quiet_NaN();
  return sab / std::sqrt(saa * sbb);
}

struct Sensitivity {
  int measure, param;
  double a, b, c; // morris: mu*, mu, sigma; else spearman
};

std::vector<Sensitivity> sensitivity(const Ensemble& e, const Design& d,
    const std::vector<bool>& ok, const std::vector<std::vector<double>>& y) {
  std::vector<Sensitivity> out;
  int k = (int)e.params.size(), nm = (int)e.measures.size();
  int n = (int)d.values.size();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (int im = 0; im < nm; im++)
    for (int j = 0; j < k; j++) {
      Sensitivity s{im, j, nan, nan, nan};
      if (e.method == "morris") {
        std::vector<double> ee;
        for (int i = 1; i < n; i++) {
          if (d.changed[i] != j || !ok[i] || !ok[i - 1])
            continue;
          double y1 = y[i][im], y0 = y[i - 1][im];
          if (std::isnan(y1) || std::isnan(y0))
            continue;
          double du = d.unit[i][j] - d.unit[i - 1][j];
          ee.push_back((y1 - y0) / du);
        }
        if (!ee.empty()) {
          double sa = 0, sm = 0;
          for (double x : ee) {
            sa += std::fabs(x);
            sm += x;
          }
          s.a = sa / ee.size();
          s.b = sm / ee.size();
          if (ee.size() > 1) {
            double v = 0;
            for (double x : ee)
              v += (x - s.b) * (x - s.b);
            s.c = std::sqrt(v / (ee.size() - 1));
          }
        }
      }
      else if (e.method != "list") {
        std::vector<double> px, py;
        for (int i = 0; i < n; i++)
          if (ok[i] && !std::isnan(y[i][im])) {
            px.push_back(d.values[i][j]);
            py.push_back(y[i][im]);
          }
        s.a = pearson(ranks(px), ranks(py));
      }
      out.push_back(s);
    }
  return out;
}

/// Runs members as separate STDSA processes, several at a time
struct Runner {
  const Ensemble& e;
  std::string program, ensfile;
  int width = 0; // Members in all (or at most): sets the width of the names
  int threads = 1;
  int count = 0; // Members started so far
  bool budget = false; // The run has [budget]: one file per member
  bool sequence = false; // [sequence] with a file: one per member
  std::vector<std::string> exports; // [export] files, into the member's
                                    // folder
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();

  /// Run one member per vector of values as the next members; total: the
  /// members in all for the progress lines (0: not known)
  void run(const std::vector<std::vector<double>>& values,
      std::vector<char>& ok, std::vector<std::vector<double>>& y,
      int total = 0) {
    int n = (int)values.size(), first = count;
    ok.assign(n, 0); // One byte each: written by the threads
    y.assign(n, {});
    std::atomic<int> next(0);
    std::mutex mtx;
    auto worker = [&]() {
      while (true) {
        int i = next++;
        if (i >= n)
          return;
        std::string name = memberName(first + i, width);
        fs::path dir = fs::path(e.output) / name;
        std::error_code ec;
        fs::create_directories(dir, ec);
        fs::path result = dir / "result.gridb";
        fs::path csv = dir / "measures.csv";
        fs::remove(csv, ec);
        std::vector<std::string> args = {program, e.run};
        for (const std::string& s : memberSettings(e, values[i])) {
          args.push_back("--set");
          args.push_back(s);
        }
        args.insert(args.end(), {"--set", "output=" +
          tomlPath(result.string()), "--measures", ensfile});
        if (budget)
          args.insert(args.end(), {"--set", "budget.file=" +
            tomlPath((dir / "budget.csv").string())});
        if (sequence)
          args.insert(args.end(), {"--set", "sequence.file=" +
            tomlPath((dir / "sequence.csv").string())});
        if (!exports.empty()) {
          std::string list;
          for (const std::string& f : exports)
            list += (list.empty() ? "[" : ", ") + tomlPath((dir /
              fs::path(f).filename()).string());
          args.insert(args.end(), {"--set", "export=" + list + "]"});
        }
        bool good = runProgram(args, (dir / "run.log").string()) &&
          readMemberMeasures(csv.string(), e, y[i]);
        if (!good)
          y[i].assign(e.measures.size(),
            std::numeric_limits<double>::quiet_NaN());
        if (!e.keep_results)
          fs::remove(result, ec);
        ok[i] = good ? 1 : 0;
        std::lock_guard<std::mutex> lock(mtx);
        double secs = std::chrono::duration<double>(
          std::chrono::steady_clock::now() - t0).count();
        std::cerr << "  " << name << (good ? " done" : " FAILED (see its "
          "run.log)") << " (" << (total > 0 ? std::to_string(++done) +
          " of " + std::to_string(total) + ", " : std::string()) <<
          std::fixed << std::setprecision(0) << secs << " s)" <<
          std::defaultfloat << std::setprecision(6) << std::endl;
      }
    };
    std::vector<std::thread> pool;
    int nt = threads < n ? threads : n;
    for (int t = 0; t < nt; t++)
      pool.emplace_back(worker);
    for (auto& t : pool)
      t.join();
    count += n;
  }

  int done = 0; // Members finished (progress lines)
};

const double kBadMisfit = 1e30; // Misfit of a failed member

/// Misfit of a member: mean of ((measure - observed) / sigma)^2 over the
/// targets
double misfit(const Ensemble& e, const std::vector<double>& y, bool good) {
  if (!good)
    return kBadMisfit;
  double sum = 0;
  for (const Target& g : e.targets) {
    double v = y[g.index];
    if (std::isnan(v))
      return kBadMisfit;
    double r = (v - g.value) / g.sigma;
    sum += r * r;
  }
  return sum / e.targets.size();
}

/// Place in [0, 1] of value v in the range of parameter p
double unitOf(const Parameter& p, double v) {
  if (p.log) {
    double a = dm::log10(p.min), b = dm::log10(p.max);
    return (dm::log10(v) - a) / (b - a);
  }
  return (v - p.min) / (p.max - p.min);
}

/// Calibration: a Nelder-Mead simplex search in the unit cube of the
/// parameters for the least misfit to the targets. The trial points of an
/// iteration (reflection, expansion, outside and inside contraction) are
/// run together, so the search takes the same path at any number of
/// threads; a point already run (same values) is not run again.
bool calibrate(const Ensemble& e, Runner& runner) {
  using std::cerr;
  using std::endl;
  int k = (int)e.params.size();
  struct Member {
    std::string stage;
    std::vector<double> values, y;
    bool ok = false;
    double f = kBadMisfit;
  };
  std::vector<Member> members;
  struct Vertex {
    std::vector<double> u;
    double f;
    int member;
  };
  std::string stop = "max_runs reached";

  // Run the points not run yet (as the next members); false when that
  // would pass max_runs
  auto evaluate = [&](const std::vector<std::vector<double>>& us,
      const std::vector<std::string>& stages, std::vector<Vertex>& out) {
    std::vector<std::vector<double>> todo;
    std::vector<int> which(us.size());
    std::vector<std::string> todo_stage;
    for (size_t i = 0; i < us.size(); i++) {
      std::vector<double> v;
      for (int j = 0; j < k; j++)
        v.push_back(std::strtod(numberText(valueAt(e.params[j],
          us[i][j])).c_str(), nullptr));
      int found = -1;
      for (size_t m = 0; m < members.size() && found < 0; m++)
        if (members[m].values == v)
          found = (int)m;
      for (size_t t = 0; t < todo.size() && found < 0; t++)
        if (todo[t] == v)
          found = (int)(members.size() + t);
      if (found < 0) {
        found = (int)(members.size() + todo.size());
        todo.push_back(v);
        todo_stage.push_back(stages[i]);
      }
      which[i] = found;
    }
    if ((int)(members.size() + todo.size()) > e.max_runs)
      return false;
    std::vector<char> ok;
    std::vector<std::vector<double>> y;
    if (!todo.empty())
      runner.run(todo, ok, y);
    for (size_t t = 0; t < todo.size(); t++) {
      Member m;
      m.stage = todo_stage[t];
      m.values = todo[t];
      m.y = y[t];
      m.ok = ok[t] != 0;
      m.f = misfit(e, m.y, m.ok);
      members.push_back(m);
    }
    out.clear();
    for (size_t i = 0; i < us.size(); i++)
      out.push_back({us[i], members[which[i]].f, which[i]});
    return true;
  };
  auto clamp = [](std::vector<double> u) {
    for (double& x : u)
      x = x < 0 ? 0 : (x > 1 ? 1 : x);
    return u;
  };
  auto along = [&](const std::vector<double>& c, const std::vector<double>& w,
      double t) { // c + t (c - w)
    std::vector<double> u(k);
    for (int j = 0; j < k; j++)
      u[j] = c[j] + t * (c[j] - w[j]);
    return clamp(u);
  };

  // The first simplex: the start and one step along each parameter
  std::vector<double> u0(k);
  for (int j = 0; j < k; j++)
    u0[j] = e.params[j].has_start ? unitOf(e.params[j], e.params[j].start) :
      0.5;
  std::vector<std::vector<double>> us = {u0};
  for (int j = 0; j < k; j++) {
    std::vector<double> u = u0;
    u[j] += u[j] + e.initial_step <= 1 ? e.initial_step : -e.initial_step;
    us.push_back(clamp(u));
  }
  std::vector<Vertex> simplex;
  int iterations = 0;
  if (!evaluate(us, std::vector<std::string>(k + 1, "start"), simplex)) {
    cerr << "ERROR: max_runs is below the " << k + 1 << " runs of the first "
      "simplex" << endl;
    return false;
  }
  auto order = [&]() {
    std::stable_sort(simplex.begin(), simplex.end(),
      [](const Vertex& a, const Vertex& b) {
        return a.f < b.f || (a.f == b.f && a.member < b.member);
      });
  };
  while (true) {
    order();
    double size = 0;
    for (int i = 1; i <= k; i++)
      for (int j = 0; j < k; j++)
        size = std::max(size, std::fabs(simplex[i].u[j] - simplex[0].u[j]));
    cerr << "Iteration " << iterations << ": best misfit " <<
      measureText(simplex[0].f) << ", simplex size " << measureText(size) <<
      endl;
    if (size < e.tolerance) {
      stop = "simplex smaller than tolerance";
      break;
    }
    std::vector<double> c(k, 0.0);
    for (int i = 0; i < k; i++)
      for (int j = 0; j < k; j++)
        c[j] += simplex[i].u[j] / k;
    const std::vector<double>& w = simplex[k].u;
    std::vector<Vertex> t;
    if (!evaluate({along(c, w, 1), along(c, w, 2), along(c, w, 0.5),
        along(c, w, -0.5)}, {"reflect", "expand", "contract_out",
        "contract_in"}, t))
      break;
    iterations++;
    double f1 = simplex[0].f, fs = simplex[k - 1].f, fw = simplex[k].f;
    const Vertex &r = t[0], &x = t[1], &oc = t[2], &ic = t[3];
    bool shrink = false;
    if (r.f < f1)
      simplex[k] = x.f < r.f ? x : r;
    else if (r.f < fs)
      simplex[k] = r;
    else if (r.f < fw) {
      if (oc.f <= r.f)
        simplex[k] = oc;
      else
        shrink = true;
    }
    else if (ic.f < fw)
      simplex[k] = ic;
    else
      shrink = true;
    if (shrink) {
      std::vector<std::vector<double>> s;
      for (int i = 1; i <= k; i++)
        s.push_back(along(simplex[0].u, simplex[i].u, -0.5));
      std::vector<Vertex> sv;
      if (!evaluate(s, std::vector<std::string>(k, "shrink"), sv))
        break;
      for (int i = 1; i <= k; i++)
        simplex[i] = sv[i - 1];
    }
  }

  // members.csv
  int n = (int)members.size();
  int best = 0;
  for (int i = 1; i < n; i++)
    if (members[i].f < members[best].f)
      best = i;
  std::string mpath = (fs::path(e.output) / "members.csv").string();
  int failed = 0;
  {
    std::ofstream out(mpath);
    out << "member,status,stage";
    for (const Parameter& p : e.params)
      out << "," << p.key;
    for (const Measure& m : e.measures)
      out << "," << m.name;
    out << ",misfit\n";
    for (int i = 0; i < n; i++) {
      const Member& m = members[i];
      failed += m.ok ? 0 : 1;
      out << memberName(i, runner.width) << "," << (m.ok ? "ok" : "failed") <<
        "," << m.stage;
      for (double v : m.values)
        out << "," << numberText(v);
      for (double v : m.y)
        out << "," << measureText(v);
      out << "," << measureText(m.f) << "\n";
    }
    out.close(); // A full disk may show only now
    if (!out) {
      cerr << "ERROR: cannot write '" << mpath << "'" << endl;
      return false;
    }
  }
  cerr << endl << "Members: '" << mpath << "'" << (failed ? " (" +
    std::to_string(failed) + " failed)" : std::string()) << endl;

  // best.csv
  const Member& b = members[best];
  std::string bpath = (fs::path(e.output) / "best.csv").string();
  {
    std::ofstream out(bpath);
    out << "kind,name,value,observed,sigma\n" << "member," <<
      memberName(best, runner.width) << ",,,\n" << "misfit,," <<
      measureText(b.f) << ",,\n";
    for (int j = 0; j < k; j++)
      out << "parameter," << e.params[j].key << "," <<
        numberText(b.values[j]) << ",,\n";
    for (size_t i = 0; i < e.measures.size(); i++) {
      out << "measure," << e.measures[i].name << "," << measureText(b.y[i]);
      const Target* target = nullptr;
      for (const Target& g : e.targets)
        if (g.index == (int)i && !target)
          target = &g;
      if (target)
        out << "," << numberText(target->value) << "," <<
          numberText(target->sigma) << "\n";
      else
        out << ",,\n";
    }
    out.close(); // A full disk may show only now
    if (!out) {
      cerr << "ERROR: cannot write '" << bpath << "'" << endl;
      return false;
    }
  }
  cerr << endl << "Calibration: " << n << " run(s), " << iterations <<
    " iteration(s), stopped: " << stop << endl << "Best: " <<
    memberName(best, runner.width) << ", misfit " << measureText(b.f) <<
    endl;
  cerr << "  " << std::left << std::setw(24) << "target" << std::right <<
    std::setw(12) << "observed" << std::setw(12) << "model" <<
    std::setw(12) << "sigma" << endl;
  for (const Target& g : e.targets)
    cerr << "  " << std::left << std::setw(24) << g.measure << std::right <<
      std::setw(12) << numberText(g.value) << std::setw(12) <<
      measureText(b.y[g.index]) << std::setw(12) << numberText(g.sigma) <<
      endl;
  cerr << "To run it:" << endl << "  STDSA " << e.run;
  for (const std::string& s : memberSettings(e, b.values))
    cerr << " --set " << s;
  cerr << endl << "Best: '" << bpath << "'" << endl;
  return failed == 0 || b.f < kBadMisfit;
}

} // namespace

bool runEnsemble(const std::string& file, const std::string& program) {
  using std::cerr;
  using std::endl;
  std::string err;
  Ensemble e;
  if (!readEnsemble(file, e, err)) {
    cerr << "ERROR: " << err << endl;
    return false;
  }
  bool cal = e.method == "calibrate";
  Design d;
  if (!cal)
    d = makeDesign(e);
  int n = (int)d.values.size();
  int k = (int)e.params.size();
  cerr << "Ensemble: " << e.method << ", " << (cal ? "at most " +
    std::to_string(e.max_runs) : std::to_string(n)) << " member(s), " <<
    k << " parameter(s), " << e.measures.size() << " measure(s)" <<
    (cal ? ", " + std::to_string(e.targets.size()) + " target(s)" :
    std::string()) << endl << "Base run file: '" << e.run << "'" << endl <<
    "Members in: '" << e.output << "'" << endl;
  if (!cal && n < 1) {
    cerr << "ERROR: no members" << endl;
    return false;
  }
  // Check the base run file with the settings of the first member
  bool budget = false, sequence = false;
  std::vector<std::string> exports;
  {
    std::vector<double> first;
    if (cal)
      for (const Parameter& p : e.params)
        first.push_back(p.has_start ? p.start : valueAt(p, 0.5));
    ModelInput in;
    if (!readRunFile(e.run, in, err, memberSettings(e, cal ? first :
        d.values[0]))) {
      cerr << "ERROR: " << err << endl;
      return false;
    }
    budget = !in.budget_file.empty();
    sequence = in.sequence.on && !in.sequence.file.empty();
    exports = in.exports;
  }
  std::error_code ec;
  fs::create_directories(e.output, ec);
  if (ec) {
    cerr << "ERROR: cannot make the folder '" << e.output << "'" << endl;
    return false;
  }

  Runner runner{e, program, fs::absolute(fs::path(file)).string(),
    cal ? e.max_runs : n};
  runner.budget = budget;
  runner.sequence = sequence;
  runner.exports = exports;
  int threads = e.threads > 0 ? e.threads :
    (int)std::thread::hardware_concurrency();
  runner.threads = threads < 1 ? 1 : threads;
  if (cal) {
    cerr << "Calibrating, " << runner.threads << " member(s) at a time..." <<
      endl;
    return calibrate(e, runner);
  }
  cerr << "Running " << n << " member(s), " << (runner.threads < n ?
    runner.threads : n) << " at a time..." << endl;
  std::vector<char> ok;
  std::vector<std::vector<double>> y;
  runner.run(d.values, ok, y, n);
  std::vector<bool> okv(n);
  for (int i = 0; i < n; i++)
    okv[i] = ok[i] != 0;
  int failed = (int)std::count(okv.begin(), okv.end(), false);

  // members.csv
  std::string mpath = (fs::path(e.output) / "members.csv").string();
  {
    std::ofstream out(mpath);
    out << "member,status";
    for (const Parameter& p : e.params)
      out << "," << p.key;
    for (const Measure& m : e.measures)
      out << "," << m.name;
    out << "\n";
    for (int i = 0; i < n; i++) {
      out << memberName(i, n) << "," << (okv[i] ? "ok" : "failed");
      for (double v : d.values[i])
        out << "," << numberText(v);
      for (double v : y[i])
        out << "," << measureText(v);
      out << "\n";
    }
    out.close(); // A full disk may show only now
    if (!out) {
      cerr << "ERROR: cannot write '" << mpath << "'" << endl;
      return false;
    }
  }
  cerr << endl << "Members: '" << mpath << "'" << (failed ? " (" +
    std::to_string(failed) + " failed)" : std::string()) << endl;

  // sensitivity.csv
  if (e.method != "list") {
    std::vector<Sensitivity> sens = sensitivity(e, d, okv, y);
    bool morris = e.method == "morris";
    std::string spath = (fs::path(e.output) / "sensitivity.csv").string();
    std::ofstream out(spath);
    out << (morris ? "measure,parameter,mu_star,mu,sigma,rank\n" :
      "measure,parameter,spearman,rank\n");
    cerr << endl << "Sensitivity (" << (morris ? "Morris mu*, per whole "
      "range" : "Spearman rank correlation") << "), most influential "
      "first:" << endl;
    for (int im = 0; im < (int)e.measures.size(); im++) {
      std::vector<Sensitivity> row(sens.begin() + im * k,
        sens.begin() + (im + 1) * k);
      std::vector<int> order(k);
      for (int j = 0; j < k; j++)
        order[j] = j;
      auto key = [&](int j) {
        double v = std::fabs(row[j].a);
        return std::isnan(v) ? -1.0 : v;
      };
      std::stable_sort(order.begin(), order.end(),
        [&](int a, int b) { return key(a) > key(b); });
      std::vector<int> rank(k);
      for (int r = 0; r < k; r++)
        rank[order[r]] = r + 1;
      for (int j = 0; j < k; j++) {
        out << e.measures[im].name << "," << e.params[j].key << "," <<
          measureText(row[j].a);
        if (morris)
          out << "," << measureText(row[j].b) << "," << measureText(row[j].c);
        out << "," << rank[j] << "\n";
      }
      cerr << "  " << e.measures[im].name << ":";
      for (int r = 0; r < k; r++)
        cerr << (r ? "," : "") << " " << e.params[order[r]].key << " " <<
          measureText(row[order[r]].a);
      cerr << endl;
    }
    out.close(); // A full disk may show only now
    if (!out) {
      cerr << "ERROR: cannot write '" << spath << "'" << endl;
      return false;
    }
    cerr << "Sensitivity: '" << spath << "'" << endl;
  }
  return failed == 0;
}

} // namespace stdsa
