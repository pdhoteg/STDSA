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
    Tests of the grid files: forms, faults, language setting, restart and a
    full disk
\*---------------------------------------------------------------------------*/

#include <clocale>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <locale>
#include <new>
#include <random>

#include <sys/resource.h>

#include "check.h"
#include "grid_test_files.h"

using stdsa::GridFileReader;
using stdsa::GridFileWriter;
using stdsa::GridMap;
using stdsa::GridRecord;
using Next = stdsa::GridFileReader::Next;

// Largest piece of memory asked for with new, for the test of huge sizes
static std::size_t largest_request = 0;
#if defined(__GNUC__)
// Kept as calls: g++ would see free() next to a call of new, and warn
#define STDSA_KEEP_CALL __attribute__((noinline))
#else
#define STDSA_KEEP_CALL
#endif
STDSA_KEEP_CALL void* operator new(std::size_t n) {
  if (n > largest_request) largest_request = n;
  if (void* p = std::malloc(n > 0 ? n : 1)) return p;
  throw std::bad_alloc();
}
STDSA_KEEP_CALL void operator delete(void* p) noexcept { std::free(p); }
STDSA_KEEP_CALL void operator delete(void* p, std::size_t) noexcept {
  std::free(p);
}

namespace {

bool has(const std::string& text, const std::string& part) {
  return text.find(part) != std::string::npos;
}

/// All records of a file; the error if it is refused
struct Records {
  std::vector<GridRecord> list;
  std::string error;
};

Records readAll(const std::string& path) {
  Records all;
  GridFileReader reader;
  if (!reader.open(path, all.error)) return all;
  GridRecord record;
  Next next = Next::end;
  while ((next = reader.next(record, all.error)) == Next::record) {
    all.list.push_back(record);
  }
  std::string again;
  CHECK(reader.next(record, again) == next);     // the end stays the end
  CHECK(again == (next == Next::end ? "" : all.error));
  return all;
}

Records readText(const test::Folder& folder, const std::string& bytes) {
  const std::string path = folder.file("text.grid");
  test::writeBytes(path, bytes);
  return readAll(path);
}

arma::Mat<double> gridOf(const GridRecord& record) {
  arma::Mat<double> grid;
  std::string error;
  CHECK_THAT(record.grid(grid, error), error);
  return grid;
}

// Bytes of a binary file

std::string whole(std::uint64_t v, int n) {
  std::string bytes;
  for (int i = 0; i < n; ++i, v >>= 8) bytes += static_cast<char>(v & 255);
  return bytes;
}
std::string start() { return "SEDGRIDB" + whole(1, 4); }
std::string head(int kind, const std::string& name) {
  return whole(kind, 1) + whole(name.size(), 2) + name;
}

void testShapes(const test::Folder& folder) {
  const arma::Mat<double> grid = {{1, 2}, {3, 4}, {5, 6}};     // 3 x 2 nodes
  arma::Cube<float> stack(3, 2, 4);
  for (arma::uword i = 0; i < stack.n_elem; ++i) stack(i) = i;
  for (const char* name : {"shapes.grid", "shapes.gridb", "shapes.GridB"}) {
    const std::string path = folder.file(name);
    std::string error;
    GridFileWriter writer;
    CHECK(writer.create(path, error));
    CHECK(writer.putNumber("ONE", 2.5));
    CHECK(writer.putList("LIST", {1, 2, 3}));
    CHECK(writer.putList("NOTHING", {}));
    CHECK(writer.putGrid("GRID", grid));
    CHECK(writer.putStack("STACK", stack));
    CHECK(writer.putText("TEXT", "a \"b\" \\ c! = 5"));
    CHECK(writer.putText("NO_TEXT", ""));
    CHECK(writer.flush() && writer.ok() && writer.error().empty());
    CHECK(writer.size() == std::filesystem::file_size(path));

    const Records all = readAll(path);
    CHECK_THAT(all.error.empty(), all.error);
    if (!CHECK(all.list.size() == 7)) continue;                 // 7 records
    double number = -1;
    std::vector<double> list;
    arma::Mat<float> g;
    arma::Cube<double> s;
    std::string text = "left";
    const GridRecord& one = all.list[0];
    CHECK(one.name() == "ONE" && !one.isText());
    CHECK(one.number(number, error) && number == 2.5);
    CHECK(one.list(list, error) && list == std::vector<double>{2.5});
    CHECK(one.grid(g, error) && g.n_elem == 1);
    CHECK(!one.text(text, error) && text == "left");
    const GridRecord& row = all.list[1];
    number = -1;
    CHECK(!row.number(number, error) && number == -1);
    CHECK_THAT(has(error, "LIST") && has(error, path), error);
    CHECK(row.list(list, error) && list.size() == 3 && list[2] == 3);
    CHECK(row.grid(g, error) && g.n_rows == 3 && g.n_cols == 1);
    const GridRecord& nothing = all.list[2];
    CHECK(nothing.list(list, error) && list.empty());
    CHECK(!nothing.number(number, error) && !nothing.grid(g, error) &&
          !nothing.stack(s, error));
    CHECK(g.n_elem == 3);                     // a refusal leaves it as it was
    const GridRecord& map = all.list[3];
    CHECK(arma::approx_equal(gridOf(map), grid, "absdiff", 0));
    CHECK(map.stack(s, error) && s.n_slices == 1);
    CHECK(!map.list(list, error));
    const GridRecord& grids = all.list[4];
    CHECK(grids.stack(s, error) && s.n_slices == 4 && s(2, 1, 3) == 23);
    CHECK(!grids.grid(g, error));
    std::printf("  message: %s\n", error.c_str());
    CHECK(all.list[5].isText() && all.list[5].text(text, error) &&
          text == "a \"b\" \\ c! = 5");
    CHECK(!all.list[5].number(number, error) && !all.list[5].grid(g, error));
    CHECK(all.list[6].text(text, error) && text.empty());
  }
  CHECK(stdsa::isBinaryGridName("a/b.GRIDB"));
  CHECK(!stdsa::isBinaryGridName("b.gridb.grid"));
  CHECK(!stdsa::isBinaryGridName("gridb"));
}

void testBytesWritten(const test::Folder& folder) {
  std::string error;
  GridFileWriter writer;
  const std::string text = folder.file("bytes.grid");
  CHECK(writer.create(text, error));
  writer.putText("TITLE", "T");
  writer.startStep();
  writer.putNumber("TIME", -0.0);
  writer.putGrid("G", arma::Mat<float>{{0.1F, -2}, {1e10F, 1e-5F}});
  arma::Cube<double> stack(1, 1, 2);
  stack(0) = 1.0 / 3;
  stack(1) = -0.0;
  writer.putStack("S", stack);
  CHECK(writer.flush());
  CHECK(test::readBytes(text) ==
        "TITLE = \"T\"\n\nTIME = 0\nG =\n0.100000001 1e+10\n"
        "-2 9.99999975e-06\nS =\n0.333333333\n\n0\n");

  const std::string binary = folder.file("bytes.gridb");
  CHECK(writer.create(binary, error));
  writer.startStep();
  writer.putNumber("A", 1);
  writer.putList("B", {-0.0});
  writer.putGrid("C", arma::Mat<double>(2, 1, arma::fill::ones));
  writer.putStack("D", arma::Cube<float>(1, 1, 2, arma::fill::ones));
  writer.putText("E", "xy");
  CHECK(writer.flush());
  const std::string f1 = whole(0x3F800000, 4);                 // 1 in 32 bits
  CHECK(test::readBytes(binary) ==
        start() + head(0, "") + head(1, "A") + f1 + head(2, "B") +
            whole(1, 4) + whole(0x80000000, 4) + head(3, "C") + whole(2, 4) +
            whole(1, 4) + f1 + f1 + head(4, "D") + whole(0, 1) + whole(1, 4) +
            whole(1, 4) + whole(2, 4) + f1 + f1 + head(7, "E") + whole(2, 4) +
            "xy");
}

/// Files with values of 64 bits
void testFullValues(const test::Folder& folder) {
  using stdsa::ValueSize;
  const double third = 1.0 / 3, large = 1e39, tiny = 4.9e-324;
  arma::Mat<double> grid(3, 2);
  for (arma::uword i = 0; i < grid.n_elem; ++i) grid(i) = third * (i + 1.0);
  arma::Cube<double> stack(3, 2, 2, arma::fill::value(-third));
  std::string error;
  GridFileWriter writer;
  for (const char* name : {"full.grid", "full.gridb"}) {
    const std::string path = folder.file(name);
    CHECK(writer.create(path, error, ValueSize::bits64));
    writer.putNumber("A", third);
    writer.putList("B", {large, tiny, -third});
    CHECK(writer.flush());
    // Continue: a binary file keeps its size of values without being told
    CHECK(writer.append(path, error, stdsa::isBinaryGridName(path)
                                         ? ValueSize::bits32
                                         : ValueSize::bits64));
    writer.putGrid("C", grid);
    writer.putStack("D", stack);
    writer.putGrid("E", arma::Mat<float>(1, 1, arma::fill::value(0.1F)));
    CHECK_THAT(writer.flush(), writer.error());
    CHECK(writer.size() == std::filesystem::file_size(path));

    const Records all = readAll(path);
    CHECK_THAT(all.error.empty() && all.list.size() == 5, all.error);
    if (all.list.size() != 5) return;                           // 5 records
    double n = 0;
    std::vector<double> list;
    arma::Cube<double> back;
    CHECK(all.list[0].number(n, error) && n == third);
    CHECK(all.list[1].list(list, error) &&
          list == std::vector<double>({large, tiny, -third}));
    CHECK(arma::all(arma::vectorise(gridOf(all.list[2]) == grid)));
    CHECK(all.list[3].stack(back, error) && back.n_slices == 2 &&
          arma::all(arma::vectorise(back == stack)));
    CHECK(gridOf(all.list[4])(0) == static_cast<double>(0.1F));
    arma::Mat<float> narrow;                    // rounded to the nearest
    CHECK(all.list[2].grid(narrow, error) &&
          narrow(0) == static_cast<float>(third));
  }

  const std::string path = folder.file("bytes64.gridb");
  CHECK(writer.create(path, error, ValueSize::bits64));
  writer.putNumber("A", 1);
  writer.putGrid("G", arma::Mat<float>(1, 1, arma::fill::ones));
  CHECK(writer.flush());
  const std::string f1 = whole(0, 4) + whole(0x3FF00000, 4);   // 1 in 64 bits
  const std::string wanted = "SEDGRIDB" + whole(2, 4) + head(1, "A") + f1 +
                             head(3, "G") + whole(1, 4) + whole(1, 4) + f1;
  CHECK(test::readBytes(path) == wanted);
  // Half a value is missing
  test::writeBytes(path, wanted.substr(0, wanted.size() - 4));
  CHECK_THAT(has(readAll(path).error, "ends inside record G"), "half a value");
  // A value that does not fit into a 32-bit grid
  CHECK(writer.create(path, error, ValueSize::bits64) &&
        writer.putGrid("G", arma::Mat<double>(2, 2, arma::fill::value(large))));
  CHECK(writer.flush());
  const Records wide = readAll(path);
  arma::Mat<float> narrow(1, 1, arma::fill::ones);
  CHECK(wide.list.size() == 1 && !wide.list[0].grid(narrow, error) &&
        has(error, "too large for 32 bits") && narrow.n_elem == 1);
}

void testTextForm(const test::Folder& folder) {
  // CR LF, byte-order mark, tabs, comments, "!" and quotes inside a text
  const Records all = readText(
      folder,
      "\xEF\xBB\xBF! first line\r\n\r\nTITLE = \"Hi! \\\"x\\\" \\\\ y\" ! c\r\n"
      "N=5!five\r\nLIST =\t1\t2 \t3\r\n\tGRID = ! rows follow\r\n\r\n"
      " 1 2 3 ! south\r\n! only a comment\r\n\t4 5 -6.5e0\t\r\n\r\n"
      "MIX = 1 2\r\n 3 4\r\nSTACK =\r\n1 2\r\n3 4\r\n\r\n \t\r\n5 6\r\n"
      "7 8\r\n\r\n\r\nODD = NaN INF -Inf 1.\r\n");
  CHECK_THAT(all.error.empty(), all.error);
  if (!CHECK(all.list.size() == 7)) return;                     // 7 records
  std::string text, error;
  double n = 0;
  std::vector<double> list;
  arma::Cube<double> stack;
  CHECK(all.list[0].text(text, error) && text == "Hi! \"x\" \\ y");
  CHECK(all.list[1].number(n, error) && n == 5);
  CHECK(all.list[2].list(list, error) && list.size() == 3 && list[1] == 2);
  const arma::Mat<double> grid = gridOf(all.list[3]);
  CHECK(grid.n_rows == 3 && grid.n_cols == 2 && grid(0, 1) == 4 &&
        grid(2, 1) == -6.5);
  const arma::Mat<double> mix = gridOf(all.list[4]);
  CHECK(mix.n_rows == 2 && mix.n_cols == 2 && mix(1, 1) == 4);
  CHECK(all.list[5].stack(stack, error) && stack.n_slices == 2 &&
        stack(1, 0, 1) == 6);
  CHECK(all.list[6].list(list, error) && list.size() == 4 &&
        std::isnan(list[0]) && list[1] == INFINITY && list[2] == -INFINITY &&
        list[3] == 1);

  // Items on every place around the ends of the reading window (64 KiB)
  std::string row;
  for (int i = 0; i < 100000; ++i) row += std::to_string(i % 1000) + ".25 ";
  const std::string title(300000, 'q');
  for (int shift = 0; shift < 12; ++shift) {
    const std::string bytes = "! " + std::string(shift, 'c') + "\nA = " + row +
                              "\r\nLONG = \"" + title + "\"\r\nB  \t =  " +
                              row + "! " + row + "\n" + row;
    const Records parts = readText(folder, bytes);
    CHECK_THAT(parts.error.empty() && parts.list.size() == 3, parts.error);
    if (parts.list.size() != 3) return;                         // 3 records
    const arma::Mat<double> a = gridOf(parts.list[0]);
    const arma::Mat<double> b = gridOf(parts.list[2]);
    bool good = a.n_elem == 100000 && b.n_cols == 2;
    for (arma::uword i = 0; good && i < a.n_elem; ++i) {
      good = a(i) == double(i % 1000) + 0.25 && a(i) == b(i, 1);
    }
    CHECK_THAT(good, "long rows");
    CHECK(parts.list[1].text(text, error) && text == title);
  }
}

/// A file must be refused, and the message must have all the parts
void refused(const std::string& what, const std::string& path,
             std::vector<std::string> parts) {
  Records all = readAll(path);
  // Faults of the shape show when a value is asked for
  for (const GridRecord& record : all.list) {
    arma::Mat<double> grid(1, 1, arma::fill::value(77));
    if (all.error.empty() && !record.isText()) {
      if (!record.grid(grid, all.error)) {
        CHECK(grid.n_elem == 1 && grid(0) == 77);       // left as it was
      }
    }
  }
  CHECK_THAT(!all.error.empty(), what + " is refused");
  parts.push_back(path);
  for (const std::string& part : parts) {
    CHECK_THAT(has(all.error, part), what + ": \"" + part + "\" in " +
                                         all.error);
  }
  std::string error;
  CHECK_THAT(!stdsa::checkResultFile(path, error) && !error.empty(), what);
  GridMap map;
  map.name = "left";
  CHECK_THAT(!stdsa::readGridMap(path, map, error) && map.name == "left",
             what);
  const std::size_t cut = path.size() + 2;              // ": " after the path
  std::printf("  %s: %s\n", what.c_str(),
              all.error.substr(std::min(cut, all.error.size())).c_str());
}

void testFaults(const test::Folder& folder) {
  refused("missing file", folder.file("none.grid"), {"No such file"});
  refused("missing file, binary", folder.file("none.gridb"), {"No such file"});
  std::filesystem::create_directories(folder.file("folder.gridb"));
  refused("folder", folder.file("folder.gridb"), {"folder"});
  const std::string locked = folder.file("locked.grid");
  test::writeBytes(locked, "A = 1\n");
  std::filesystem::permissions(locked, std::filesystem::perms::none);
  if (geteuid() != 0) refused("no permission", locked, {"ermission"});

  int number = 0;
  const auto text = [&](const std::string& what, const std::string& bytes,
                        const std::vector<std::string>& parts) {
    const std::string path =
        folder.file("fault" + std::to_string(++number) + ".grid");
    test::writeBytes(path, bytes);
    refused(what, path, parts);
  };
  const auto binary = [&](const std::string& what, const std::string& bytes,
                          const std::vector<std::string>& parts) {
    const std::string path =
        folder.file("fault" + std::to_string(++number) + ".gridb");
    test::writeBytes(path, bytes);
    refused(what, path, parts);
  };
  const std::string f1 = whole(0x3F800000, 4);                 // 1 in 32 bits

  text("empty file", "", {"empty"});
  binary("empty file, binary", "", {"empty"});
  text("no record", "\n ! nothing\n\n", {"no record"});
  binary("no record, binary", start(), {"no record"});
  binary("only separators", start() + head(0, "") + head(0, ""),
         {"no record"});

  binary("other first bytes", "SEDGRIDX" + whole(1, 4) + head(1, "A") + f1,
         {"SEDGRIDB", "byte 0", ".grid"});
  binary("other version", "SEDGRIDB" + whole(7, 4) + head(1, "A") + f1,
         {"version 7", "byte 8"});
  binary("ends in the first bytes", "SEDGRIDB" + whole(1, 2),
         {"ends inside", "byte 10"});

  binary("ends inside a number", start() + head(1, "TIME") + whole(0, 2),
         {"ends inside record TIME", "byte 12"});
  binary("ends inside a grid",
         start() + head(1, "TIME") + f1 + head(3, "SED1") + whole(2, 4) +
             whole(2, 4) + f1 + f1,
         {"ends inside record SED1", "byte 23"});
  binary("ends inside a text", start() + head(7, "TITLE") + whole(5, 4) + "ab",
         {"ends inside record TITLE", "byte 12"});
  binary("ends inside a name", start() + whole(1, 1) + whole(9, 2) + "TIM",
         {"ends inside", "byte 12"});

  // A separator is one record of three bytes: kind 0 and a name length of 0
  const std::string time = start() + head(1, "TIME") + f1;     // 23 bytes
  for (const int n : {1, 2}) {
    const std::string zeros = std::to_string(n) + " zero byte(s)";
    binary(zeros + " at the end", time + whole(0, n),
           {"ends inside a separator", "byte 23"});
    binary(zeros + " after a separator", time + head(0, "") + whole(0, n),
           {"ends inside a separator", "byte 26"});
    // The next bytes, 1 4 0, are taken for the length of the name
    binary(zeros + " before a record", time + whole(0, n) + head(1, "NEXT") +
                                           f1,
           {"separator", n == 1 ? "name of 1025" : "name of 256", "byte 23"});
  }
  binary("separator with a name", time + head(0, "STEP") + head(1, "A") + f1,
         {"separator", "name of 4 characters", "byte 23"});
  binary("separator with a name that is cut", time + whole(0, 1) +
                                                  whole(4, 2) + "ST",
         {"separator", "name of 4 characters", "byte 23"});

  text("binary data in .grid", start() + head(1, "TIME") + f1,
       {"line 1", "binary", ".gridb"});
  text("binary data later in .grid", "A = 1\nB = 2 " + whole(1, 4) + "\n",
       {"line 2", "record B", "binary", ".gridb"});
  binary("text in .gridb", "NX = 5\nNY = 4\nMAP =\n", {"byte 0", ".grid"});
  binary("short text in .gridb", "A = 1\n", {"byte 0", ".grid"});

  text("comma in a number", "A = 1\nSED1 =\n1 2\n3 12,5\n",
       {"line 4", "record SED1", "'12,5'", "point"});
  text("word among numbers", "A = 1\nSED1 =\n1 2\n3 12.x 4\n",
       {"line 4", "record SED1", "'12.x'"});
  text("name without =", "A = 1\nSED1\n1 2\n", {"line 2", "'SED1'"});
  text("hexadecimal number", "A = 0x1F\n", {"line 1", "record A", "'0x1F'"});
  text("infinity with a plus sign", "A = +inf\n", {"line 1", "'+inf'"});
  text("two signs", "A = --5\n", {"line 1", "'--5'"});
  text("second =", "A = = 5\n", {"line 1", "record A", "'='"});
  text("CR without LF", "A = 1\rB = 2\n", {"line 1", "record A"});
  text("name of 256 characters", std::string(256, 'N') + " = 1\n",
       {"line 1", "255"});
  text("number too large", "A = 1\nB = 1e999\n",
       {"line 2", "record B", "'1e999'", "64 bits"});
  text("rows of different length", "A = 1\nSED1 =\n1 2 3\n4 5 6\n7 8\n",
       {"line 5", "record SED1", "row 3", "length 2", "length 3"});
  text("grids of different length", "S =\n1 2\n3 4\n\n1 2\n",
       {"line 5", "record S", "grid 2 ends after row 1", "2 rows"});
  text("numbers before the first name", "\n1 2\nA = 1\n",
       {"line 2", "before the first name"});
  text("text before the first name", "\"x\"\n", {"line 1", "before"});
  text("closing quote missing", "A = 1\nTITLE = \"abc\nB = 2\n",
       {"line 2", "record TITLE", "quote"});
  text("closing quote missing at the end", "TITLE = \"abc\\\"",
       {"line 1", "record TITLE", "quote"});
  text("text and numbers", "T = \"abc\" 5\n", {"line 1", "record T"});
  text("numbers and text", "T = 5 \"abc\"\n", {"line 1", "record T"});
  text("two texts", "T = \"abc\"\n\"d\"\n", {"line 2", "record T"});

  for (const int kind : {5, 6, 8, 9, 10}) {            // no longer supported
    binary("kind " + std::to_string(kind),
           start() + head(1, "TIME") + f1 + head(kind, "OLD") + whole(0, 9),
           {"record OLD", "kind " + std::to_string(kind), "byte 23",
            "no longer supported"});
  }
  binary("unknown kind", start() + head(200, "OLD") + f1,
         {"record OLD", "kind 200", "byte 12"});
  binary("name with a blank", start() + head(1, "A B") + f1,
         {"'A B'", "byte 12"});
  binary("name of 256 characters", start() + head(1, std::string(256, 'N')) +
                                       f1, {"256", "byte 12"});
  binary("no name", start() + head(1, "") + f1, {"byte 12"});
  binary("grid of size 0",
         start() + head(3, "G") + whole(0, 4) + whole(4000000000U, 4),
         {"record G", "size 0"});
  binary("as-column byte 2",
         start() + head(4, "S") + whole(2, 1) + whole(1, 4) + whole(1, 4) +
             whole(1, 4) + f1, {"record S", "as-column"});

  // Sizes that are far too large, and products that overflow 64 bits
  const std::string huge = whole(4000000000U, 4), most = whole(~0U, 4);
  const std::string half = whole(1U << 31, 4), quarter = whole(1U << 30, 4);
  largest_request = 0;
  binary("4e9 x 4e9 values", start() + head(3, "SED1") + huge + huge + f1,
         {"ends inside record SED1", "4000000000", "byte 12"});
  binary("4e9 values in a list", start() + head(2, "L") + huge + f1,
         {"ends inside record L"});
  binary("text of 4e9 bytes", start() + head(7, "T") + most + f1,
         {"ends inside record T"});
  binary("stack of 2^92 values",
         start() + head(4, "S") + whole(0, 1) + half + half + quarter + f1,
         {"ends inside record S"});
  binary("stack of 2^64 values",
         start() + head(4, "S") + whole(0, 1) + half + half + whole(4, 4) + f1,
         {"ends inside record S"});
  std::printf("largest piece of memory asked for: %zu bytes\n",
              largest_request);
  CHECK(largest_request < 65536);       // only names, messages and small work

  // The as-column byte 1 is accepted
  const std::string old = folder.file("old.gridb");
  test::writeBytes(old, start() + head(4, "S") + whole(1, 1) + whole(1, 4) +
                            whole(1, 4) + whole(2, 4) + f1 + f1);
  CHECK(readAll(old).error.empty());

  // A 64-bit number that does not fit into a 32-bit grid
  const Records wide = readText(folder, "G = 1 1e39\n");
  arma::Mat<float> narrow(2, 2, arma::fill::ones);
  std::string error;
  CHECK(!wide.list[0].grid(narrow, error) && has(error, "record G") &&
        has(error, "1e+39") && narrow.n_elem == 4);
  CHECK(gridOf(wide.list[0])(1) == 1e39);
}

void testWriteFaults(const test::Folder& folder) {
  std::string error;
  GridFileWriter writer;
  CHECK(!writer.putNumber("A", 1) && !writer.ok());    // no file is open
  CHECK(!writer.create(folder.file("none/a.grid"), error) && !writer.ok());
  CHECK_THAT(has(error, "none/a.grid"), error);
  CHECK(!writer.append(folder.file("none.grid"), error));
  std::filesystem::create_directories(folder.file("dir.grid"));
  CHECK(!writer.create(folder.file("dir.grid"), error));
  CHECK_THAT(has(error, "folder"), error);
  test::writeBytes(folder.file("cut.grid"), "A = 1");
  CHECK(!writer.append(folder.file("cut.grid"), error));
  test::writeBytes(folder.file("cut.gridb"), "SEDGRI");
  CHECK(!writer.append(folder.file("cut.gridb"), error));

  // Values that a file cannot hold. Nothing of the record is written
  const std::string path = folder.file("value.gridb");
  const auto fails = [&](const auto& put, const std::string& what) {
    CHECK(writer.create(path, error) && writer.ok());
    writer.putNumber("GOOD", 1);
    const std::uint64_t size = writer.size();
    CHECK_THAT(!put() && !writer.ok() && has(writer.error(), path), what);
    CHECK_THAT(!writer.putNumber("LATER", 1) && !writer.flush() &&
                   !writer.startStep(), what + ": ok() stays false");
    CHECK_THAT(writer.size() == size, what + ": nothing is written");
    std::printf("  %s\n", writer.error().substr(path.size()).c_str());
  };
  arma::Mat<double> grid(100, 300, arma::fill::ones);
  grid(99, 299) = -1e39;                              // the last value
  fails([&] { return writer.putNumber("A", 3.5e38); }, "large number");
  fails([&] { return writer.putList("A", {1, 1e300}); }, "large in a list");
  fails([&] { return writer.putGrid("A", grid); }, "large in a grid");
  fails([&] { return writer.putGrid("A", arma::Mat<float>()); }, "no grid");
  fails([&] { return writer.putNumber("1A", 1); }, "bad name");
  fails([&] { return writer.putNumber("", 1); }, "empty name");
  fails([&] { return writer.putNumber(std::string(256, 'A'), 1); },
        "long name");
  CHECK(writer.create(path, error) &&
        writer.putNumber("A", INFINITY) &&
        writer.putNumber("B", std::numeric_limits<float>::max()) &&
        writer.putNumber(std::string(255, 'A'), std::nan("")));
  CHECK(writer.create(folder.file("value.grid"), error) &&
        !writer.putText("T", "two\nlines") && !writer.ok());

  // The folder is lost during the run
  const std::string lost = folder.file("lost");
  for (const char* name : {"/a.grid", "/a.gridb"}) {
    std::filesystem::create_directories(lost);
    CHECK(writer.create(lost + name, error) && writer.putNumber("A", 1) &&
          writer.flush());
    std::filesystem::remove_all(lost);
    writer.putNumber("B", 1);
    CHECK(!writer.flush() && !writer.ok());
    CHECK(!writer.flush() && !writer.ok());
  }

  // A full disk. The largest size of a file, set for this program, has the
  // same effect: the system refuses to write more
  rlimit limit;
  getrlimit(RLIMIT_FSIZE, &limit);
  const rlim_t before = limit.rlim_cur;
  std::signal(SIGXFSZ, SIG_IGN);
  limit.rlim_cur = 200000;                            // bytes
  setrlimit(RLIMIT_FSIZE, &limit);
  grid.ones();
  for (const char* name : {"full.grid", "full.gridb"}) {
    CHECK(writer.create(folder.file(name), error));
    int written = 0;
    while (written < 100 && writer.putGrid("G", grid) && writer.flush()) {
      ++written;
    }
    CHECK(written < 100 && !writer.ok() && !writer.flush());
    std::printf("  %s\n", writer.error().c_str());
  }
  limit.rlim_cur = before;
  setrlimit(RLIMIT_FSIZE, &limit);
}

void testMaps(const test::Folder& folder) {
  const std::string path = folder.file("map.grid");
  GridMap map;
  std::string error;
  const auto accepted = [&](const std::string& bytes) {
    test::writeBytes(path, bytes);
    CHECK_THAT(stdsa::readGridMap(path, map, error), error);
  };
  const auto fails = [&](const std::string& bytes, const std::string& part) {
    test::writeBytes(path, bytes);
    map.name = "left";
    CHECK_THAT(!stdsa::readGridMap(path, map, error), bytes);
    CHECK_THAT(has(error, part) && has(error, path), error);
    CHECK(map.name == "left");
  };
  accepted("NX = 3\nNY = 2\nCELLSIDE = 50\nXORIGIN = 1\nYORIGIN = 2\n"
           "ROTATION = 30\nMAP =\n1 2 3\n4 5 6\n");
  CHECK(map.name == "MAP" && map.header.size() == 6 &&
        map.header["ROTATION"] == 30 && map.values(2, 1) == 6);
  accepted("MAP =\n1 2 3\n");
  CHECK(map.header.empty() && map.values.n_rows == 3 && map.values.n_cols == 1);
  fails("A =\n1 2\n3 4\nB =\n1 2\n3 4\n", "record B");
  fails("A =\n1 2\n3 4\nNX = 2\n", "record NX");
  fails("TITLE = \"x\"\nA =\n1 2\n3 4\n", "record TITLE");
  fails("NX = 3\nA =\n1 2\n3 4\n", "NX = 3");
  fails("NY = 1\nA =\n1 2\n3 4\n", "NY = 1");
  fails("NX = 2.5\nA =\n1 2\n3 4\n", "whole number");
  fails("NX = 2\nNX = 2\nA =\n1 2\n3 4\n", "twice");
  fails("NX = 2\n", "no grid");
  fails("A =\n1 2\n3 4\n5 nan\n", "node (1, 2)");
  fails("A =\n1 2\n-inf 4\n", "node (0, 1)");
  fails("A =\n1 2\n3 4\n\n1 2\n3 4\n", "2 grids");
  fails("CELLSIDE = nan\nA =\n1 2\n", "CELLSIDE");

  const std::string binary = folder.file("map.gridb");
  GridFileWriter writer;
  CHECK(writer.create(binary, error) && writer.putNumber("NX", 3) &&
        writer.putGrid("MAP", arma::Mat<double>(3, 2, arma::fill::ones)) &&
        writer.flush());
  CHECK_THAT(stdsa::readGridMap(binary, map, error), error);
  CHECK(map.name == "MAP" && map.values.n_cols == 2 && map.header["NX"] == 3);
}

void testResultRules(const test::Folder& folder) {
  const std::string path = folder.file("result.grid");
  std::string error;
  const std::string header = "SED_DIAMETERS = 2 1\nCELLSIDE = 100\n";
  const std::string g = " =\n1 2\n3 4\n";
  const std::string first =
      "\nTIME = 0\nSEALEVEL = 1\nBATHYMETRY" + g + "SED1" + g + "SED2" + g;
  const auto step = [&](int time, const std::string& more = "") {
    const std::string t = std::to_string(time);
    return "\nTIME = " + t + "\nSEALEVEL = 1\nSURFACE_P" + t + g + "SED1" +
           g + "SED2" + g + more;
  };
  const auto accepted = [&](const std::string& bytes) {
    test::writeBytes(path, bytes);
    CHECK_THAT(stdsa::checkResultFile(path, error), error);
  };
  const auto fails = [&](const std::string& bytes, const std::string& part) {
    test::writeBytes(path, bytes);
    CHECK_THAT(!stdsa::checkResultFile(path, error), bytes);
    CHECK_THAT(has(error, part) && has(error, path), error);
    std::printf("  %s\n", error.substr(path.size()).c_str());
  };
  accepted(header + first);
  accepted(header + first + step(1, "MAP" + g) + step(2, "MAP" + g) +
           step(3, "MAP" + g + "SHIFT" + g + "\n1 2\n3 4\n"));
  fails(header, "no time step");
  fails(first, "SED_DIAMETERS");
  fails(header + "\nTIME = 0\nSEALEVEL = 1\nSED1" + g + "SED2" + g,
        "BATHYMETRY");
  fails(header + first + "\nTIME = 1\nSEALEVEL = 1\nSED1" + g + "SED2" + g,
        "SURFACE_");
  fails(header + first + "\nTIME = 1\nSURFACE_P1" + g + "SED1" + g + "SED2" +
            g, "SEALEVEL");
  fails(header + first + "\nTIME = 1\nSEALEVEL = 1\nSURFACE_P1" + g + "SED1" +
            g, "SED2");
  fails(header + first + step(1, "SED1" + g), "twice");
  fails(header + first + step(1, "MAP =\n1 2\n3 4\n5 6\n"), "record MAP");
  fails(header + first + step(1, "MAP =\n1 2\n"), "record MAP");
  fails(header + first + step(1) + step(1), "does not come after");
  fails(header + first + step(2) + step(1), "does not come after");
  fails(header + first + step(1, "MAP" + g) + step(2), "MAP");
  // The run continues a result of one step, and does not write MAP itself
  const std::string before = "STEPS_BEFORE = 1\n";
  const std::string old = first + step(1, "MAP" + g);
  accepted(header + before + old + step(2));
  accepted(header + before + old + step(2) + step(3));
  accepted(header + before + old + step(2, "NEW" + g) + step(3, "NEW" + g));
  fails(header + before + old + step(2, "NEW" + g) + step(3), "NEW");
  fails(header + "STEPS_BEFORE = 1.5\n" + old, "STEPS_BEFORE");
  fails(header + "STEPS_BEFORE = -1\n" + old, "STEPS_BEFORE");
  std::string open = header + first;
  open.pop_back();
  fails(open, "no line end");
  fails(header + first + "\n", "blank line");
}

/// Separators of a binary result: one, two in a row, and one at the end
void testSeparators(const test::Folder& folder) {
  const std::string path = folder.file("steps.gridb");
  const std::string separator = head(0, "");
  CHECK(separator == std::string(3, '\0'));            // three zero bytes
  const auto write = [&](int separators, bool at_end) {
    std::string error;
    GridFileWriter writer;
    CHECK(writer.create(path, error));
    test::putHeader(writer);
    for (int i = 0; i < 3; ++i) {                      // 3 time steps
      for (int k = 1; k < separators; ++k) writer.startStep();
      test::putStep(writer, i);                        // writes one itself
    }
    if (at_end) writer.startStep();
    CHECK(writer.flush());
    return test::readBytes(path);
  };
  std::string error;
  const std::string once = write(1, false);
  CHECK_THAT(stdsa::checkResultFile(path, error), error);
  const Records wanted = readAll(path);

  // Two in a row are read as one
  const std::string twice = write(2, false);
  CHECK(twice.size() == once.size() + 3 * separator.size());   // 3 steps
  CHECK_THAT(stdsa::checkResultFile(path, error), error);
  const Records found = readAll(path);
  CHECK_THAT(found.error.empty(), found.error);
  bool same = found.list.size() == wanted.list.size();
  for (std::size_t i = 0; same && i < found.list.size(); ++i) {
    same = found.list[i].name() == wanted.list[i].name();
  }
  CHECK_THAT(same, "two separators in a row give the same records");
  const std::string copy = folder.file("copy.gridb");
  CHECK_THAT(test::copyResult(path, copy, error), error);
  CHECK(test::readBytes(copy) == once);

  // At the end the records can be read, but the result is not complete
  CHECK(write(1, true) == once + separator);
  CHECK(readAll(path).error.empty());
  CHECK(!stdsa::checkResultFile(path, error));
  CHECK_THAT(has(error, "nothing follows") && has(error, path), error);
}

/// Random numbers through a text file
void testRandomNumbers(const test::Folder& folder) {
  std::mt19937 random(5);
  arma::Mat<float> grid(1000, 1000);                  // 1 million
  for (float& v : grid) {
    do {
      const std::uint32_t bits = random();
      std::memcpy(&v, &bits, sizeof v);
    } while (!std::isfinite(v));
  }
  const std::string path = folder.file("random.grid");
  std::string error;
  GridFileWriter writer;
  CHECK(writer.create(path, error) && writer.putGrid("G", grid) &&
        writer.flush());
  const Records all = readAll(path);
  arma::Mat<float> back;
  if (!CHECK_THAT(all.list.size() == 1 && all.list[0].grid(back, error),
                  all.error + error)) return;
  int different = 0;
  for (arma::uword i = 0; i < grid.n_elem; ++i) {
    // The text form has no negative zero
    const float wanted = grid(i) == 0 ? 0.0F : grid(i);
    different += std::memcmp(&back(i), &wanted, sizeof wanted) != 0;
  }
  std::printf("1 million random 32-bit numbers through text: %d differ\n",
              different);
  CHECK(different == 0);
}

void testLanguage(const test::Folder& folder) {
  const auto write = [&](const std::string& path) {
    std::string error;
    GridFileWriter writer;
    CHECK(writer.create(path, error));
    test::putHeader(writer);
    test::putStep(writer, 0);
    // The three ways to convert a number: short, by the library, exponent
    writer.putList("LIST", {1234567.5, 0.1, 1.0 / 3, 1e-30, 1e20});
    CHECK(writer.flush());
    return test::readBytes(path);
  };
  const std::string text = write(folder.file("c.grid"));
  const std::string binary = write(folder.file("c.gridb"));
  const char* found = nullptr;
  for (const char* name : {"de_DE.UTF-8", "de_DE", "fr_FR.UTF-8"}) {
    if ((found = std::setlocale(LC_ALL, name)) != nullptr) {
      try {
        std::locale::global(std::locale(name));       // for streams
      } catch (const std::runtime_error&) {
        // This library knows only the first setting; that of C is still set
        std::setlocale(LC_ALL, name);
      }
      break;
    }
  }
  char sample[16];
  std::snprintf(sample, sizeof sample, "%.1f", 0.5);
  std::printf("language setting %s writes 0.5 as %s\n",
              found != nullptr ? found : "(none)", sample);
  CHECK_THAT(std::string(sample) == "0,5", "a setting with a decimal comma");
  CHECK(write(folder.file("d.grid")) == text);
  CHECK(write(folder.file("d.gridb")) == binary);
  // Also numbers that are converted by the library when they are read
  const Records all =
      readText(folder, "A = 0.5 1.25e-30 0.1234567890123456789012\n");
  std::vector<double> list;
  std::string error;
  CHECK(all.list.size() == 1 && all.list[0].list(list, error) &&
        list == std::vector<double>({0.5, 1.25e-30, 0.1234567890123456789012}));
  std::setlocale(LC_ALL, "C");
  std::locale::global(std::locale::classic());
}

void testRestart(const test::Folder& folder) {
  const int steps = 5;
  for (const std::string ending : {".grid", ".gridb"}) {
    std::string error;
    std::vector<std::uint64_t> sizes;
    const std::string whole_run = folder.file("whole" + ending);
    {
      GridFileWriter writer;
      CHECK(writer.create(whole_run, error));
      test::putHeader(writer);
      for (int i = 0; i < steps; ++i) {
        test::putStep(writer, i, true, i == steps - 1);
        CHECK(writer.flush());
        sizes.push_back(writer.size());
      }
    }
    const std::string wanted = test::readBytes(whole_run);
    CHECK(sizes.back() == wanted.size());
    const std::string path = folder.file("part" + ending);
    for (int stop = 0; stop + 1 < steps; ++stop) {
      {
        GridFileWriter writer;                  // the run that is stopped
        CHECK(writer.create(path, error));
        test::putHeader(writer);
        for (int i = 0; i <= stop + 1; ++i) test::putStep(writer, i, true);
        CHECK(writer.flush());
      }
      std::filesystem::resize_file(path, sizes[stop]);
      GridFileWriter writer;
      CHECK_THAT(writer.append(path, error), error);
      CHECK(writer.size() == sizes[stop]);
      for (int i = stop + 1; i < steps; ++i) {
        test::putStep(writer, i, true, i == steps - 1);
        CHECK(writer.flush() && writer.size() == sizes[i]);
      }
      CHECK_THAT(test::readBytes(path) == wanted, "same bytes after a stop");
    }
    CHECK_THAT(stdsa::checkResultFile(path, error), error);
  }
}

} // namespace

int main() {
  const test::Folder folder;
  testShapes(folder);
  testBytesWritten(folder);
  testFullValues(folder);
  testTextForm(folder);
  testFaults(folder);
  testWriteFaults(folder);
  testMaps(folder);
  testResultRules(folder);
  testSeparators(folder);
  testRandomNumbers(folder);
  testLanguage(folder);
  testRestart(folder);
  return test::result();
}
