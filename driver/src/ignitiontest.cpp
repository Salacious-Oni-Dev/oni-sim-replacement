// Combustion -- the offline suite for sim/ignition.h, the auto-ignition candidate scan.
//
// Links the real kernel directly, as
// hydrotest and gastest do, on a synthetic element table (vacuum, granite, methane, oxygen,
// hydrogen), and calls `MaybeStepAutoIgnition` -- the same gate and entry point `simdll.cpp`
// calls once per frame -- against a real `ext::EventStreamRegistry`.
//
// The gate-closed half of the byte-identity proof is the existing suites: diffsim, vftest,
// gastest and every bench golden must hold with this branch, because no offline scenario
// describes a fuel or subscribes the stream. The arms here prove the gate itself: closed, it
// emits nothing and allocates nothing, not even the per-element cache.
//
// Exit code 0 on all PASS and a matching `ignitiontest.checks` in GOLDENS.txt.

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <vector>

#include "goldens.h"

#include "../../abi/sim_abi_ext.h"
#include "../../sim/ext_events.h"
#include "../../sim/ignition.h"
#include "../../sim/world.h"

using namespace oni_sim;

namespace {

int g_fail_count = 0;
long g_check_count = 0;

void Check(bool cond, const char* what) {
  ++g_check_count;
  printf("  %s: %s\n", cond ? "PASS" : "FAIL", what);
  if (!cond) ++g_fail_count;
}

constexpr uint16_t kVacuum = 0;
constexpr uint16_t kGranite = 1;
constexpr uint16_t kMethane = 2;
constexpr uint16_t kOxygen = 3;
constexpr uint16_t kHydrogen = 4;
// Element hashes. Arbitrary but distinct: the attribute registry is keyed by them.
constexpr int32_t kIdOf[5] = {1000, 1001, 1002, 1003, 1004};

constexpr float kMethaneK = 573.15f;  // Stationeers Chemistry.cs, CH4 and H2
constexpr float kMethaneMinKg = 0.01f;

ElementTable MakeTable() {
  std::vector<Element> els(5);
  memset(els.data(), 0, els.size() * sizeof(Element));
  for (size_t i = 0; i < els.size(); ++i) els[i].id = kIdOf[i];
  els[kVacuum].state = kStateVacuum;
  els[kGranite].state = kStateSolid;
  els[kGranite].maxMass = 1840.0f;
  els[kMethane].state = kStateGas;
  els[kMethane].maxMass = 1.0f;
  els[kMethane].molarMass = 0.016f;
  els[kOxygen].state = kStateGas;
  els[kOxygen].maxMass = 1.0f;
  els[kOxygen].molarMass = 0.032f;
  els[kHydrogen].state = kStateGas;
  els[kHydrogen].maxMass = 1.0f;
  els[kHydrogen].molarMass = 0.002f;
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable t;
  if (!t.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic ElementTable failed to load\n");
    ++g_fail_count;
  }
  return t;
}

// What OniFramework pushes after a load: methane and hydrogen are fuels, oxygen is
// the oxidiser. Hydrogen carries no minimum, so any mass qualifies.
void Describe(ElementTable* t) {
  ext::ElementAttributeRegistry& reg = t->MutableAttributes();
  reg.WriteF32(t->AutoIgnitionKAttribute(), kIdOf[kMethane], kMethaneK);
  reg.WriteF32(t->AutoIgnitionMinKgAttribute(), kIdOf[kMethane], kMethaneMinKg);
  reg.WriteF32(t->AutoIgnitionKAttribute(), kIdOf[kHydrogen], 573.15f);
  reg.WriteF32(t->OxidiserAttribute(), kIdOf[kOxygen], 1.0f);
}

// A 9x9 room of vacuum inside the padded grid's sealed border. (4, 4) is the centre.
struct Box {
  World w;
  int W = 9, H = 9;
  Box() {
    w.Allocate(W, H);
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) set(x, y, kVacuum, 0.0f, 0.0f);
    }
  }
  size_t pad(int x, int y) const { return w.Padded(static_cast<size_t>(x + y * W)); }
  void set(int x, int y, uint16_t el, float kg, float t) {
    PhaseEntry& e = w.Phase(pad(x, y));
    e.element = el;
    e.mass = kg;
    e.temperature = t;
  }
  void slot(int x, int y, int s, uint16_t sp, float kg) {
    const size_t p = pad(x, y);
    w.MutableGasSpecies(p, s) = sp;
    w.MutableGasMass(p, s) = kg;
    w.MutableGasOccupiedMask(p) = static_cast<uint8_t>(w.GasOccupiedMask(p) | (1u << s));
  }
};

struct Stream {
  ext::EventStreamRegistry events;
  int32_t idx = -1;
  AutoIgnitionCache cache;
  Stream() {
    std::string error;
    idx = events.Register(ext::kStreamAutoIgnition,
                          static_cast<int32_t>(sizeof(ext::AutoIgnitionCandidate)), &error);
  }
  int32_t step(const Box& b, const ElementTable& t, int substeps = 1) {
    events.ClearFrame();
    return MaybeStepAutoIgnition(substeps, b.w, t, &cache, &events, idx);
  }
  int32_t records() const { return events.Records(idx); }
  ext::AutoIgnitionCandidate at(int32_t i) const {
    ext::AutoIgnitionCandidate r{};
    memcpy(&r, events.Bytes(idx).data() + static_cast<size_t>(i) * sizeof(r), sizeof(r));
    return r;
  }
};

// Methane at (4, 4), oxygen to its right: the spec's emitting case.
void MethaneBesideOxygen(Box* b, float t) {
  b->set(4, 4, kMethane, 0.5f, t);
  b->set(5, 4, kOxygen, 1.0f, 300.0f);
}

void TestGateClosed(const ElementTable& described, const ElementTable& bare) {
  printf("\n=== ignitiontest: the gate -- closed means no work and no allocation ===\n");
  Box b;
  MethaneBesideOxygen(&b, 600.0f);
  {
    Stream s;
    Check(s.idx == 0, "the stream declares");
    Check(s.step(b, described) == -1,
          "UNSUBSCRIBED, with a described table and a qualifying cell: the gate is closed");
    Check(s.records() == 0 && s.events.Bytes(s.idx).capacity() == 0,
          "and nothing was emitted or allocated in the stream");
    Check(s.cache.threshold_k.capacity() == 0 && s.cache.min_kg.capacity() == 0 &&
              s.cache.oxidiser.capacity() == 0,
          "and the per-element cache was never built");
  }
  {
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(!bare.AnyAutoIgnition(), "a table nobody described has no fuel (AnyAutoIgnition)");
    Check(s.step(b, bare) == -1 && s.records() == 0 &&
              s.events.Bytes(s.idx).capacity() == 0 && s.cache.threshold_k.capacity() == 0,
          "SUBSCRIBED but undescribed: closed, nothing emitted, nothing allocated");
  }
  {
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, described, 0) == -1 && s.records() == 0 &&
              s.cache.threshold_k.capacity() == 0,
          "a frame that ran no substep scans nothing");
  }
}

void TestBasic(const ElementTable& t) {
  printf("\n=== ignitiontest: methane beside oxygen ===\n");
  {
    Box b;
    MethaneBesideOxygen(&b, 600.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 1 && s.records() == 1, "methane at 600 K beside oxygen emits one record");
    const ext::AutoIgnitionCandidate r = s.at(0);
    Check(r.cell == 4 + 4 * 9, "naming the GAME cell index of the methane");
    Check(r.fuelElement == kMethane, "the fuel's element table index");
    Check(r.oxidiserNeighbours == ext::kAutoIgnitionDirRight,
          "the oxygen's direction, and only it (kAutoIgnitionDirRight)");
    Check(r.flags == 0, "no flags: single-element fuel, oxidiser in a neighbour");
    Check(r.temperatureK == 600.0f && r.fuelKg == 0.5f, "the cell's temperature and fuel mass");
    Check(s.cache.threshold_k.size() == 5, "the cache is built once the gate opens");
    Check(s.step(b, t) == 1 && s.records() == 1,
          "the next frame emits it again, once: the list is per frame, not accumulated");
  }
  {
    Box b;
    MethaneBesideOxygen(&b, 500.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 0 && s.records() == 0, "methane at 500 K beside oxygen does not");
  }
  {
    Box b;
    MethaneBesideOxygen(&b, kMethaneK);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 0,
          "exactly AT the threshold does not: strict, as IsAutoIgnition's `>`");
  }
  {
    Box b;
    b.set(4, 4, kMethane, 0.5f, 600.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 0, "hot methane with no oxidiser neighbour does not");
    b.set(5, 4, kHydrogen, 1.0f, 300.0f);
    Check(s.step(b, t) == 0, "nor beside a gas that is a fuel but not an oxidiser");
    b.set(5, 4, kOxygen, 0.0f, 300.0f);
    Check(s.step(b, t) == 0, "nor beside an oxygen cell holding no mass");
  }
  {
    Box b;
    MethaneBesideOxygen(&b, 600.0f);
    b.set(4, 4, kMethane, kMethaneMinKg * 0.5f, 600.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 0, "methane under its minimum mass does not");
    b.set(4, 4, kMethane, kMethaneMinKg, 600.0f);
    Check(s.step(b, t) == 1, "and exactly at the minimum does (at least, not over)");
  }
  {
    Box b;
    b.set(4, 4, kHydrogen, 1e-6f, 600.0f);
    b.set(4, 5, kOxygen, 1.0f, 300.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 1 && s.at(0).fuelElement == kHydrogen &&
              s.at(0).oxidiserNeighbours == ext::kAutoIgnitionDirUp,
          "a fuel with no minimum qualifies at any mass > 0; oxygen above is DirUp");
  }
  {
    Box b;
    b.set(4, 4, kGranite, 1000.0f, 900.0f);
    b.set(5, 4, kOxygen, 1.0f, 300.0f);
    ElementTable solid_fuel = t;
    solid_fuel.MutableAttributes().WriteF32(solid_fuel.AutoIgnitionKAttribute(),
                                            kIdOf[kGranite], 400.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, solid_fuel) == 0,
          "a SOLID cell is never a candidate, even if its element carries the attribute");
  }
}

void TestDirections(const ElementTable& t) {
  printf("\n=== ignitiontest: the eight neighbour bits ===\n");
  const int dx[8] = {1, 1, 0, -1, -1, -1, 0, 1};
  const int dy[8] = {0, 1, 1, 1, 0, -1, -1, -1};
  const uint8_t bit[8] = {ext::kAutoIgnitionDirRight, ext::kAutoIgnitionDirUpRight,
                          ext::kAutoIgnitionDirUp,    ext::kAutoIgnitionDirUpLeft,
                          ext::kAutoIgnitionDirLeft,  ext::kAutoIgnitionDirDownLeft,
                          ext::kAutoIgnitionDirDown,  ext::kAutoIgnitionDirDownRight};
  bool each = true;
  for (int k = 0; k < 8; ++k) {
    Box b;
    b.set(4, 4, kMethane, 0.5f, 600.0f);
    b.set(4 + dx[k], 4 + dy[k], kOxygen, 1.0f, 300.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    each = each && s.step(b, t) == 1 && s.at(0).oxidiserNeighbours == bit[k];
  }
  Check(each, "oxygen at each of the eight neighbours sets exactly that one bit (game y up)");
  Box b;
  b.set(4, 4, kMethane, 0.5f, 600.0f);
  for (int k = 0; k < 8; ++k) b.set(4 + dx[k], 4 + dy[k], kOxygen, 1.0f, 300.0f);
  Stream s;
  s.events.Subscribe(s.idx, true);
  Check(s.step(b, t) == 1 && s.at(0).oxidiserNeighbours == 0xFF,
        "surrounded, all eight bits, and still one record");
  // A fuel cell on the grid's edge reads the sealed border as a neighbour: in bounds, never an
  // oxidiser.
  Box e;
  e.set(0, 0, kMethane, 0.5f, 600.0f);
  e.set(1, 0, kOxygen, 1.0f, 300.0f);
  Check(s.step(e, t) == 1 && s.at(0).cell == 0 &&
            s.at(0).oxidiserNeighbours == ext::kAutoIgnitionDirRight,
        "a corner cell reads its border neighbours safely and counts only the real oxygen");
  // Two hot methane cells sharing one oxygen: two records, in game-cell order.
  Box two;
  two.set(3, 4, kMethane, 0.5f, 600.0f);
  two.set(5, 4, kMethane, 0.5f, 650.0f);
  two.set(4, 4, kOxygen, 1.0f, 300.0f);
  Check(s.step(two, t) == 2 && s.at(0).cell == 3 + 4 * 9 && s.at(1).cell == 5 + 4 * 9 &&
            s.at(0).oxidiserNeighbours == ext::kAutoIgnitionDirRight &&
            s.at(1).oxidiserNeighbours == ext::kAutoIgnitionDirLeft,
        "two fuel cells sharing one oxygen: two records in game-cell order");
}

void TestMixture(const ElementTable& t) {
  printf("\n=== ignitiontest: promoted-room mixtures ===\n");
  {
    // Fuel and oxidiser as two slots of one cell, nothing around it.
    Box b;
    b.set(4, 4, kVacuum, 0.0f, 620.0f);
    b.slot(4, 4, 0, kMethane, 0.3f);
    b.slot(4, 4, 1, kOxygen, 0.6f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 1, "a mixture cell holding methane and oxygen slots emits");
    const ext::AutoIgnitionCandidate r = s.at(0);
    Check(r.fuelElement == kMethane && r.fuelKg == 0.3f && r.temperatureK == 620.0f,
          "naming the fuel SPECIES and its slot mass, at the cell's shared temperature");
    Check(r.flags == (ext::kAutoIgnitionMixture | ext::kAutoIgnitionOxidiserInCell) &&
              r.oxidiserNeighbours == 0,
          "flags Mixture | OxidiserInCell, and no neighbour bit");
  }
  {
    Box b;
    b.set(4, 4, kVacuum, 0.0f, 620.0f);
    b.slot(4, 4, 0, kMethane, 0.3f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 0, "a methane slot alone, no oxidiser anywhere: nothing");
    b.slot(4, 3, 0, kOxygen, 0.5f);
    Check(s.step(b, t) == 1 && s.at(0).oxidiserNeighbours == ext::kAutoIgnitionDirDown &&
              s.at(0).flags == ext::kAutoIgnitionMixture,
          "an oxygen SLOT in the neighbour below counts as a neighbour oxidiser");
    b.slot(4, 4, 1, kOxygen, 0.0f);
    Check(s.step(b, t) == 1 && s.at(0).flags == ext::kAutoIgnitionMixture,
          "an in-cell oxygen slot holding no mass is not an in-cell oxidiser");
  }
  {
    // The cell's single element is the fuel; the oxidiser is a slot of the same cell.
    Box b;
    b.set(4, 4, kMethane, 0.5f, 600.0f);
    b.slot(4, 4, 0, kOxygen, 0.4f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 1 && s.at(0).fuelElement == kMethane && s.at(0).fuelKg == 0.5f &&
              s.at(0).flags == ext::kAutoIgnitionOxidiserInCell &&
              s.at(0).oxidiserNeighbours == 0,
          "an element fuel with an oxygen slot in its own cell: OxidiserInCell, not Mixture");
  }
  {
    // The cell's element is the oxidiser and a slot holds the fuel.
    Box b;
    b.set(4, 4, kOxygen, 0.8f, 600.0f);
    b.slot(4, 4, 0, kHydrogen, 0.05f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 1 && s.at(0).fuelElement == kHydrogen &&
              s.at(0).flags == (ext::kAutoIgnitionMixture | ext::kAutoIgnitionOxidiserInCell),
          "an oxygen cell with a hydrogen slot: the slot is the fuel, the element the oxidiser");
  }
  {
    // Two fuels in one cell beside oxygen: one record per qualifying fuel.
    Box b;
    b.set(4, 4, kMethane, 0.5f, 600.0f);
    b.slot(4, 4, 0, kHydrogen, 0.05f);
    b.set(3, 4, kOxygen, 1.0f, 300.0f);
    Stream s;
    s.events.Subscribe(s.idx, true);
    Check(s.step(b, t) == 2 && s.at(0).fuelElement == kMethane &&
              s.at(1).fuelElement == kHydrogen &&
              s.at(0).oxidiserNeighbours == ext::kAutoIgnitionDirLeft &&
              s.at(1).oxidiserNeighbours == ext::kAutoIgnitionDirLeft,
          "an element fuel and a slot fuel in one cell: a record each, element first");
  }
}

void TestCacheRefresh(const ElementTable& base) {
  printf("\n=== ignitiontest: the per-element cache follows the attributes ===\n");
  ElementTable t = base;
  Box b;
  MethaneBesideOxygen(&b, 600.0f);
  Stream s;
  s.events.Subscribe(s.idx, true);
  Check(s.step(b, t) == 1, "emits at the described threshold");
  t.MutableAttributes().WriteF32(t.AutoIgnitionKAttribute(), kIdOf[kMethane], 700.0f);
  Check(s.step(b, t) == 0, "a raised threshold written between frames is seen on the next");
  t.MutableAttributes().Clear(t.OxidiserAttribute(), kIdOf[kOxygen]);
  t.MutableAttributes().WriteF32(t.AutoIgnitionKAttribute(), kIdOf[kMethane], kMethaneK);
  Check(s.step(b, t) == 0, "and a cleared oxidiser is no longer an oxidiser");
  t.MutableAttributes().WriteF32(t.OxidiserAttribute(), kIdOf[kOxygen], 1.0f);
  Check(s.step(b, t) == 1, "written back, it is again");
  s.events.Subscribe(s.idx, false);
  Check(s.step(b, t) == -1 && s.events.Bytes(s.idx).capacity() == 0,
        "unsubscribing closes the gate and releases the stream's buffer");
}

}  // namespace

int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IONBF, 0);
  const char* goldens_path = "GOLDENS.txt";
  bool record_goldens = false;
  const char* noncanonical = nullptr;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--goldens") && i + 1 < argc) {
      goldens_path = argv[++i];
    } else if (!strcmp(argv[i], "--record-goldens")) {
      record_goldens = true;
    } else if (!noncanonical) {
      noncanonical = argv[i];
    }
  }
  const ElementTable bare = MakeTable();
  ElementTable described = MakeTable();
  Describe(&described);
  Check(sizeof(ext::AutoIgnitionCandidate) == 16, "the record is 16 bytes, as the ABI says");
  Check(described.AnyAutoIgnition(), "a described table has a fuel (AnyAutoIgnition)");
  TestGateClosed(described, bare);
  TestBasic(described);
  TestDirections(described);
  TestMixture(described);
  TestCacheRefresh(described);
  printf("\n%s\n", g_fail_count == 0 ? "done: all PASS" : "done: FAILURES PRESENT");
  const bool goldens_ok = goldens::CheckCount(goldens_path, "ignitiontest.checks",
                                              g_check_count, record_goldens, noncanonical);
  return (g_fail_count == 0 && goldens_ok) ? 0 : 1;
}
