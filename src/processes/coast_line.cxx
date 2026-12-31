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
    The coast as lines in the grid

    Marching squares: the contour crosses the side between two neighbouring
    nodes if one is land and the other water. In a square of four nodes the
    crossings are joined two by two, always from a side where the corners go
    from land to water, counterclockwise around the square, to one where
    they go from water to land. Then the land is on the left, and the piece
    in the next square begins where this one ends. So the side of the sea is
    known at every place of a line from the nodes beside it.

    Lee: `away_` tells how many steps a node is from the nearest land, so a
    way over open water is walked in long strides. The places looked at are
    those of a walk in half cells; the strides skip only places that cannot
    be land.
\*---------------------------------------------------------------------------*/

#include "processes/coast_line.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "core/detmath.h"

namespace stdsa {

namespace {

// The second pass of the smoothing uses a slightly wider Gaussian. A choice
const double kSecondWidth = 1.02;

// The Gaussian is cut at this many standard deviations: 1e-8 of its middle
const double kGaussReach = 6.0;

// Least points of a line: an open one needs a middle, a closed one an area
const int kLeastOpen = 3;
const int kLeastClosed = 4;

// Two distances (squared) that differ by less than this part are equal
const double kEqual = 1.0e-12;

// Ways are looked at from here on beyond the point of the coast, in cells
const double kWayStart = 1.5;

// Loops over fewer nodes than this run on one thread
const int kParallelNodes = 4096;

double length(const Point& p) { return dm::dotAbs(p); }

/// Depth to the power 1.5. On Dean's profile h = A s^(2/3) it grows
/// linearly with the distance s from the shore
double straightened(double depth) { return depth * std::sqrt(depth); }

/// Distance of the coast from the wet node beside it toward the land, in
/// cells: from the depth `coast` at the coast, the depth `near` of this node
/// and the depth `far` of the next one beyond, near < far
double landward(double coast, double near, double far) {
  const double from = straightened(near);
  return std::min(1.0, std::max(0.0, (from - straightened(coast)) /
                                         (straightened(far) - from)));
}

/// Point j of a line that goes on beyond its ends: a closed one goes round,
/// an open one is mirrored in its end points
Point beyond(const std::vector<Point>& p, bool closed, long j) {
  const long n = static_cast<long>(p.size());
  if (closed) return p[((j % n) + n) % n];
  Point shift;
  double sign = 1.0;
  const long last = n - 1;
  while (j < 0 || j > last) {
    const Point& end = j < 0 ? p.front() : p.back();
    shift += end * (2.0 * sign);
    sign = -sign;
    j = j < 0 ? -j : 2 * last - j;
  }
  return shift + p[j] * sign;
}

void filter(const std::vector<Point>& in, bool closed,
            const std::vector<double>& w, std::vector<Point>& out) {
  const long n = static_cast<long>(in.size());
  const long reach = static_cast<long>(w.size()) - 1;
  std::vector<Point> row(n + 2 * reach);
  for (long j = 0; j < n + 2 * reach; ++j)
    row[j] = beyond(in, closed, j - reach);
  out.resize(n);
  for (long i = 0; i < n; ++i) {
    const Point* p = &row[i + reach];
    Point sum = p[0] * w[0];
    for (long j = 1; j <= reach; ++j) sum += (p[-j] + p[j]) * w[j];
    out[i] = sum;
  }
}

/// Unit normals toward the sea, on the right of the line
void setNormals(CoastLine& line) {
  const int n = line.size();
  line.normals.assign(n, Point());
  for (int i = 0; i < n; ++i) {
    const int a = line.closed ? (i + n - 1) % n : std::max(i - 1, 0);
    const int b = line.closed ? (i + 1) % n : std::min(i + 1, n - 1);
    const Point along = line.points[b] - line.points[a];
    const double size = length(along);
    if (size > 0.0) line.normals[i] = Point(along.y, -along.x) / size;
  }
}

}  // namespace

double bedAt(const Grid& top, double cellside, const Point& place) {
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const double x = std::min(std::max(place.x / cellside, 0.0), nx - 1.0);
  const double y = std::min(std::max(place.y / cellside, 0.0), ny - 1.0);
  const int ix = std::max(0, std::min(static_cast<int>(x), nx - 2));
  const int iy = std::max(0, std::min(static_cast<int>(y), ny - 2));
  const int jx = std::min(ix + 1, nx - 1), jy = std::min(iy + 1, ny - 1);
  const double u = x - ix, v = y - iy;
  return (1.0 - v) * ((1.0 - u) * top(ix, iy) + u * top(jx, iy)) +
         v * ((1.0 - u) * top(ix, jy) + u * top(jx, jy));
}

std::vector<double> gaussWeights(double sigma, double reach) {
  const int count =
      std::max(1, static_cast<int>(std::ceil(reach * sigma)));
  std::vector<double> w(count + 1);
  double sum = 0.0;
  for (int j = 0; j <= count; ++j) {
    const double u = j / sigma;
    w[j] = dm::exp(-0.5 * u * u);
    sum += j == 0 ? w[j] : 2.0 * w[j];
  }
  for (double& v : w) v /= sum;
  return w;
}

void smoothLine(std::vector<Point>& points, bool closed, double spacing,
                double sigma) {
  if (points.size() < 2 || !(sigma > 0.0) || !(spacing > 0.0)) return;
  const std::vector<Point> ends{points.front(), points.back()};
  std::vector<Point> once, twice;
  filter(points, closed, gaussWeights(sigma / spacing, kGaussReach), once);
  filter(once, closed,
         gaussWeights(kSecondWidth * sigma / spacing, kGaussReach), twice);
  for (std::size_t i = 0; i < points.size(); ++i)
    points[i] = once[i] + (once[i] - twice[i]);
  if (!closed) {  // held but for rounding
    points.front() = ends[0];
    points.back() = ends[1];
  }
}

// Coast ------------------------------------------------------------------

/// Numbers the wet bodies and tells which of them are open sea: the
/// greatest that touches an edge, and all that touch an edge which waves
/// can enter
void CoastFinder::findSea(const Grid& top, const CoastSettings& settings) {
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const double level = settings.level;
  body_.assign(static_cast<std::size_t>(nx) * ny, -1);
  sea_.clear();
  long greatest = 0;
  int greatestBody = -1;
  for (int first = 0; first < nx * ny; ++first) {
    if (body_[first] >= 0 || !(top[first] < level)) continue;
    const int number = static_cast<int>(sea_.size());
    long size = 0;
    bool edge = false, reached = false;
    stack_.assign(1, first);
    body_[first] = number;
    while (!stack_.empty()) {
      const int i = stack_.back();
      stack_.pop_back();
      ++size;
      const int ix = i % nx, iy = i / nx;
      const bool side[4] = {ix == 0, ix == nx - 1, iy == 0, iy == ny - 1};
      for (int s = 0; s < 4; ++s) {
        edge = edge || side[s];
        reached = reached || (side[s] && settings.open_side[s]);
      }
      const auto visit = [&](int j) {
        if (body_[j] < 0 && top[j] < level) {
          body_[j] = number;
          stack_.push_back(j);
        }
      };
      if (!side[0]) visit(i - 1);
      if (!side[1]) visit(i + 1);
      if (!side[2]) visit(i - nx);
      if (!side[3]) visit(i + nx);
      // Across a square whose other two corners are land the water is
      // joined if the mean of the four corners is water
      for (int d = 0; d < 4; ++d) {
        const int sx = d % 2 ? 1 : -1, sy = d / 2 ? 1 : -1;
        if (side[d % 2] || side[2 + d / 2]) continue;
        const int a = i + sx, b = i + sy * nx, c = b + sx;
        if (body_[c] >= 0 || !(top[c] < level) || top[a] < level ||
            top[b] < level)
          continue;
        if ((top[i] + top[c]) + (top[a] + top[b]) < 4.0 * level) visit(c);
      }
    }
    if (edge && size > greatest) {
      greatest = size;
      greatestBody = number;
    }
    sea_.push_back(edge && reached);
  }
  if (greatestBody >= 0) sea_[greatestBody] = 1;
}

void CoastFinder::openSea(const Grid& top, const CoastSettings& settings,
                          std::vector<char>& open) {
  findSea(top, settings);
  open.resize(body_.size());
  for (std::size_t i = 0; i < body_.size(); ++i)
    open[i] = body_[i] >= 0 && sea_[body_[i]];
}

void CoastFinder::find(const Grid& top, const CoastSettings& settings,
                       std::vector<CoastLine>& lines) {
  lines.clear();
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  if (nx < 2 || ny < 2) return;
  const double level = settings.level;
  const std::size_t sides = 2 * static_cast<std::size_t>(nx) * ny;
  if (next_.size() != sides) {
    next_.assign(sides, -1);
    previous_.assign(sides, -1);
    used_.clear();
  }
  for (int side : used_) next_[side] = previous_[side] = -1;
  used_.clear();
  findSea(top, settings);

  // Side 2 i lies between node i and the next one in x, side 2 i + 1
  // between node i and the next one in y
  for (int iy = 0; iy + 1 < ny; ++iy) {
    for (int ix = 0; ix + 1 < nx; ++ix) {
      const int i = ix + iy * nx;
      const int corner[4] = {i, i + 1, i + nx + 1, i + nx};
      bool land[4];
      for (int c = 0; c < 4; ++c) land[c] = body_[corner[c]] < 0;
      if (land[0] == land[1] && land[1] == land[2] && land[2] == land[3])
        continue;
      const int side[4] = {2 * i, 2 * (i + 1) + 1, 2 * (i + nx), 2 * i + 1};
      const bool saddle = land[0] == land[2] && land[1] == land[3];
      const bool joined =
          saddle && !((top[corner[0]] + top[corner[2]]) +
                      (top[corner[1]] + top[corner[3]]) < 4.0 * level);
      for (int c = 0; c < 4; ++c) {
        if (!land[c] || land[(c + 1) % 4]) continue;
        // From here the corners go to water. The piece ends where land
        // begins: ahead around the water if the land of a saddle is
        // joined, else back around the land
        int e = c;
        if (joined) {
          do e = (e + 1) % 4; while (land[e] || !land[(e + 1) % 4]);
        } else {
          do e = (e + 3) % 4; while (land[e] || !land[(e + 1) % 4]);
        }
        next_[side[c]] = side[e];
        previous_[side[e]] = side[c];
        used_.push_back(side[c]);
        used_.push_back(side[e]);
      }
    }
  }
  std::sort(used_.begin(), used_.end());
  used_.erase(std::unique(used_.begin(), used_.end()), used_.end());

  const auto nodes = [&](int side, int& a, int& b) {
    a = side / 2;
    b = side % 2 ? a + nx : a + 1;
  };
  const auto place = [&](int side) {
    int a, b;
    nodes(side, a, b);
    const Point p(a % nx, a / nx), q(b % nx, b / nx);
    // The next node beyond the wet one, away from the land
    const bool wetFirst = body_[a] >= 0;
    const int wet = wetFirst ? a : b;
    const int step = wetFirst ? a - b : b - a;
    const int at = side % 2 ? wet / nx : wet % nx;
    const int count = side % 2 ? ny : nx;
    const double sea = settings.sea_level;
    double t = (top[a] - level) / (top[a] - top[b]);
    if ((step > 0 ? at + 1 < count : at > 0) && top[wet + step] < top[wet]) {
      const double back =
          landward(sea - level, sea - top[wet], sea - top[wet + step]);
      t = wetFirst ? back : 1.0 - back;
    }
    return (p + (q - p) * t) * settings.cellside;
  };
  std::vector<char>& sea = sea_;
  const auto trace = [&](int first, bool closed) {
    int a, b;
    nodes(first, a, b);
    const bool kept = sea[std::max(body_[a], body_[b])];
    std::vector<Point> contour;
    int side = first;
    while (side >= 0) {
      if (kept) contour.push_back(place(side));
      const int after = next_[side];
      next_[side] = -2;  // done
      side = after;
      if (side == first) break;
    }
    if (!kept) return;
    if (closed) contour.push_back(contour.front());
    std::vector<double> at(contour.size(), 0.0);
    for (std::size_t j = 1; j < contour.size(); ++j)
      at[j] = at[j - 1] + length(contour[j] - contour[j - 1]);
    const double whole = at.back();
    if (!(whole > 0.0) || whole < settings.least_length) return;

    // Points at even distances. An open line has one in its middle, so that
    // no node can lie halfway between two points there
    CoastLine line;
    line.closed = closed;
    long pieces;
    if (closed) {
      pieces = std::max<long>(kLeastClosed,
                              std::lround(whole / settings.spacing));
    } else {
      pieces = std::max<long>(kLeastOpen - 1,
                              2 * std::lround(0.5 * whole / settings.spacing));
    }
    line.spacing = whole / pieces;
    const long count = closed ? pieces : pieces + 1;
    line.points.resize(count);
    std::size_t j = 1;
    for (long i = 0; i < count; ++i) {
      const double s = whole * (static_cast<double>(i) / pieces);
      while (j + 1 < at.size() && at[j] < s) ++j;
      const double width = at[j] - at[j - 1];
      const double t =
          width > 0.0 ? std::min(1.0, (s - at[j - 1]) / width) : 0.0;
      line.points[i] = contour[j - 1] + (contour[j] - contour[j - 1]) * t;
    }
    if (!closed) line.points.back() = contour.back();
    smoothLine(line.points, closed, line.spacing, settings.smoothing);
    setNormals(line);
    lines.push_back(std::move(line));
  };
  for (int side : used_)
    if (previous_[side] < 0) trace(side, false);
  for (int side : used_)
    if (next_[side] >= 0) trace(side, true);
}

// Lee --------------------------------------------------------------------

void LeeFinder::set(const Grid& top, double cellside, double level) {
  top_ = &top;
  cellside_ = cellside;
  level_ = level;
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const int far = nx + ny;
  away_.resize(static_cast<std::size_t>(nx) * ny);
  // Two passes: from the nodes before, then from the nodes after
  for (int iy = 0; iy < ny; ++iy) {
    int* row = &away_[static_cast<std::size_t>(iy) * nx];
    const double* bed = top.colptr(iy);
    const int* before = row - nx;
    int left = far;
    for (int ix = 0; ix < nx; ++ix) {
      int least = left;
      if (iy > 0) {
        least = std::min(least, before[ix]);
        if (ix > 0) least = std::min(least, before[ix - 1]);
        if (ix + 1 < nx) least = std::min(least, before[ix + 1]);
      }
      left = bed[ix] > level ? 0 : std::min(far, least + 1);
      row[ix] = left;
    }
  }
  for (int iy = ny - 1; iy >= 0; --iy) {
    int* row = &away_[static_cast<std::size_t>(iy) * nx];
    const int* after = row + nx;
    int right = far;
    for (int ix = nx - 1; ix >= 0; --ix) {
      int least = right;
      if (iy + 1 < ny) {
        least = std::min(least, after[ix]);
        if (ix > 0) least = std::min(least, after[ix - 1]);
        if (ix + 1 < nx) least = std::min(least, after[ix + 1]);
      }
      right = std::min(row[ix], least + 1);
      row[ix] = right;
    }
  }
}

namespace {

/// True if a coordinate that is held within the grid, in cells, does not
/// change on a way in the given direction
bool staysAt(double at, double toward, int count) {
  return toward == 0.0 || (toward < 0.0 && at <= 0.0) ||
         (toward > 0.0 && at >= count - 1.0);
}

/// How an open coast goes on beyond the edges of a grid
class CoastBeyond {
public:
  CoastBeyond(const CoastLine* line, double cellside, int nx, int ny)
      : right_(cellside * (nx - 1.0)), upper_(cellside * (ny - 1.0)) {
    if (!line || line->closed || line->size() < kDirectionPoints + 1) return;
    const int last = line->size() - 1;
    ends_[0] = line->points[0];
    ends_[1] = line->points[last];
    ways_[0] = ends_[0] - line->points[kDirectionPoints];
    ways_[1] = ends_[1] - line->points[last - kDirectionPoints];
    for (Point& way : ways_) {
      const double size = length(way);
      if (size > 0.0) way /= size;
    }
    open_ = true;
  }

  bool open() const { return open_; }
  bool outside(const Point& p) const {
    return p.x < 0.0 || p.y < 0.0 || p.x > right_ || p.y > upper_;
  }

  /// Moves a place outside the grid along the coast of the nearer end, by
  /// the shortest way that brings it into the grid. False if none does
  bool bringIn(Point& p) const {
    const Point a = p - ends_[0], b = p - ends_[1];
    const bool first = a.x * a.x + a.y * a.y <=
                       (b.x * b.x + b.y * b.y) * (1.0 + kEqual);
    const Point& way = ways_[first ? 0 : 1];
    // The part of the way that lies in the grid
    double from = -std::numeric_limits<double>::infinity(), to = -from;
    if (!within(p.x, way.x, right_, from, to) ||
        !within(p.y, way.y, upper_, from, to) || from > to)
      return false;
    p += way * (from > 0.0 ? from : to);
    return true;
  }

private:
  // The direction at an end is that from the point this many points on
  static const int kDirectionPoints = 3;

  /// Narrows the part of a way on which a coordinate lies in the grid
  static bool within(double at, double way, double most, double& from,
                     double& to) {
    if (way == 0.0) return at >= 0.0 && at <= most;
    const double a = (0.0 - at) / way, b = (most - at) / way;
    from = std::max(from, std::min(a, b));
    to = std::min(to, std::max(a, b));
    return true;
  }

  const double right_, upper_;   // edges of the grid, m
  bool open_ = false;
  Point ends_[2], ways_[2];
};

}  // namespace

bool LeeFinder::behindLand(const Point& place, const Point& toward,
                           double nearest, double farthest,
                           const CoastLine* line) const {
  const int nx = static_cast<int>(top_->n_rows);
  const int ny = static_cast<int>(top_->n_cols);
  const CoastBeyond beyond(line, cellside_, nx, ny);
  const double step = 0.5 * cellside_;
  const long last = static_cast<long>(std::floor((farthest - nearest) / step));
  const auto at = [&](long k) {
    return place + toward * (nearest + step * k);
  };
  for (long k = 0; k <= last;) {
    Point p = at(k);
    const bool outside = beyond.open() && beyond.outside(p);
    if (outside && beyond.bringIn(p)) {
      if (bedAt(*top_, cellside_, p) > level_) return true;
      ++k;
      continue;
    }
    // Outside the grid the nearest place on its edge counts. It moves no
    // farther than the place on the way does, so the strides hold there too
    const double x = std::min(std::max(p.x / cellside_, 0.0), nx - 1.0);
    const double y = std::min(std::max(p.y / cellside_, 0.0), ny - 1.0);
    // True if no further step changes the place that counts
    const bool ends = !beyond.open() && staysAt(x, toward.x, nx) &&
                      staysAt(y, toward.y, ny);
    const int ix = std::min(static_cast<int>(x), nx - 1);
    const int iy = std::min(static_cast<int>(y), ny - 1);
    const int away = away_[ix + static_cast<std::size_t>(iy) * nx];
    // The corners around a place r cells on lie less than r + 2 steps from
    // this node, so up to r = away - 2 none of them is land
    if (away > 2) {
      if (ends) return false;
      long stride = 2 * static_cast<long>(away - 2);
      // With an open coast the strides hold only within the grid, where all
      // places between two others lie
      if (outside) stride = 1;
      while (beyond.open() && stride > 1 && beyond.outside(at(k + stride)))
        stride /= 2;
      k += stride;
      continue;
    }
    if (bedAt(*top_, cellside_, p) > level_) return true;
    if (ends) return false;
    ++k;
  }
  return false;
}

// Strips -----------------------------------------------------------------

void StripFinder::find(const Grid& top, const std::vector<CoastLine>& lines,
                       const StripSettings& settings, CoastStrips& strips) {
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const std::size_t nodes = static_cast<std::size_t>(nx) * ny;
  const double dx = settings.cellside;
  if (owner_.size() != nodes) {
    owner_.assign(nodes, -1);
    distance_.assign(nodes, 0.0);
    sea_.assign(nodes, 0.0);
    touched_.clear();
  }
  for (int i : touched_) owner_[i] = -1;
  touched_.clear();

  // The points of all lines one after the other
  std::vector<Point> points, normals;
  std::vector<int> fromMiddle;  // twice the number of points to the middle
  for (const CoastLine& line : lines) {
    const int n = line.size();
    for (int i = 0; i < n; ++i) {
      points.push_back(line.points[i]);
      normals.push_back(line.normals[i]);
      fromMiddle.push_back(line.closed ? 0 : std::abs(2 * i - (n - 1)));
    }
  }
  const int count = static_cast<int>(points.size());
  const double reach2 = settings.reach * settings.reach;
  for (int p = 0; p < count; ++p) {
    const Point& c = points[p];
    const int y0 = std::max(0, static_cast<int>(std::ceil(
                                   (c.y - settings.reach) / dx)));
    const int y1 = std::min(ny - 1, static_cast<int>(std::floor(
                                        (c.y + settings.reach) / dx)));
    for (int iy = y0; iy <= y1; ++iy) {
      const double ry = iy * dx - c.y;
      const double half = std::sqrt(std::max(0.0, reach2 - ry * ry));
      const int x0 =
          std::max(0, static_cast<int>(std::ceil((c.x - half) / dx)));
      const int x1 =
          std::min(nx - 1, static_cast<int>(std::floor((c.x + half) / dx)));
      for (int ix = x0; ix <= x1; ++ix) {
        const int i = ix + iy * nx;
        const double rx = ix * dx - c.x;
        const double d2 = rx * rx + ry * ry;
        const int owner = owner_[i];
        if (owner < 0) {
          touched_.push_back(i);
        } else if (d2 > distance_[i] * (1.0 - kEqual)) {
          // Farther, or as far as the point before. Then the point nearer
          // to the middle of its line has it, so that a mirrored grid gives
          // the mirrored strips; after that the lower number
          if (d2 > distance_[i] * (1.0 + kEqual) ||
              fromMiddle[p] >= fromMiddle[owner])
            continue;
        }
        owner_[i] = p;
        distance_[i] = d2;
      }
    }
  }
  std::sort(touched_.begin(), touched_.end());

  const int found = static_cast<int>(touched_.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (found >= kParallelNodes)
#endif
  for (int t = 0; t < found; ++t) {
    const int i = touched_[t];
    const Point& c = points[owner_[i]];
    const Point& normal = normals[owner_[i]];
    const Point way = Point((i % nx) * dx, (i / nx) * dx) - c;
    const double sea = way.x * normal.x + way.y * normal.y;
    sea_[i] = sea;
    if ((normal.x == 0.0 && normal.y == 0.0) || sea > settings.seaward ||
        (sea < -settings.landward && top[i] >= settings.sea_level)) {
      owner_[i] = -1;
      continue;
    }
    // Another coast on the way: land for a node in the sea, water for a node
    // on land
    const double distance = std::sqrt(distance_[i]);
    for (int k = 0;; ++k) {
      const double at = (kWayStart + k) * dx;
      if (at >= distance) break;
      const bool water =
          bedAt(top, dx, c + way * (at / distance)) < settings.level;
      if (water != (sea > 0.0)) {
        owner_[i] = -1;
        break;
      }
    }
  }

  strips.start.assign(count + 1, 0);
  for (int i : touched_)
    if (owner_[i] >= 0) ++strips.start[owner_[i] + 1];
  for (int p = 0; p < count; ++p) strips.start[p + 1] += strips.start[p];
  strips.node.resize(strips.start[count]);
  strips.sea.resize(strips.start[count]);
  std::vector<int> filled(strips.start.begin(), strips.start.end() - 1);
  for (int i : touched_) {
    if (owner_[i] < 0) continue;
    const int at = filled[owner_[i]]++;
    strips.node[at] = i;
    strips.sea[at] = sea_[i];
  }
}

}  // namespace stdsa
