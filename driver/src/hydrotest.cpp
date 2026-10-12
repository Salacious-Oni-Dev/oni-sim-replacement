// liquid hydrostatics, phase H1 -- the offline suite for sim/hydrostatic.h.
//
// Links the real kernels directly, as gastest does, on
// a synthetic element table (vacuum, water, oil, granite), and steps the two liquid sweeps plus
// `StepHydrostatic` the way `simdll.cpp` orders them. `StepPostProcess` is not run: it is not
// what H1 changes except for the break pressure, which the last arm checks at the function.
//
// The mode-off half of the proof is the existing suites: diffsim, vftest and gastest must hold
// their goldens byte for byte with this branch, because every changed line is behind
// `HydrostaticsEnabled`. The one mode-off arm here checks the kernel itself returns untouched.
//
// Exit code 0 on all PASS and a matching `hydrotest.checks` in GOLDENS.txt.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <vector>

#include "goldens.h"

#include "../../abi/sim_abi_ext.h"
#include "../../sim/effervescence.h"
#include "../../sim/hydrostatic.h"
#include "../../sim/physics.h"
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
constexpr uint16_t kWater = 1;
constexpr uint16_t kOil = 2;
constexpr uint16_t kGranite = 3;
constexpr uint16_t kOxygen = 4;   // only the rig replica uses it: the live blueprint's air

// Water and oil carry Klei's flow numbers (maxMass, speed-derived viscosity, both minimums).
ElementTable MakeTable() {
  std::vector<Element> els(5);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[kVacuum].id = 0;
  els[kVacuum].state = kStateVacuum;
  els[kWater].id = 1;
  els[kWater].state = kStateLiquid;
  els[kWater].maxMass = 1000.0f;
  els[kWater].viscosity = 125.0f;
  els[kWater].minHorizontalFlow = 0.01f;
  els[kWater].minVerticalFlow = 0.01f;
  els[kWater].specificHeatCapacity = 4.179f;
  els[kWater].molarMass = 0.018f;
  els[kOil].id = 2;
  els[kOil].state = kStateLiquid;
  els[kOil].maxMass = 870.0f;
  els[kOil].viscosity = 50.0f;
  els[kOil].minHorizontalFlow = 0.01f;
  els[kOil].minVerticalFlow = 0.01f;
  els[kOil].specificHeatCapacity = 1.69f;
  els[kOil].molarMass = 0.1f;
  els[kGranite].id = 3;
  els[kGranite].state = kStateSolid;
  els[kGranite].maxMass = 1840.0f;
  els[kGranite].specificHeatCapacity = 0.79f;
  els[kGranite].molarMass = 0.05f;
  els[kOxygen].id = 4;                 // driver.cpp's Oxygen row
  els[kOxygen].state = kStateGas;
  els[kOxygen].maxMass = 1.0f;
  els[kOxygen].specificHeatCapacity = 1.005f;
  els[kOxygen].thermalConductivity = 0.024f;
  els[kOxygen].molarMass = 0.032f;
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

// One disease, index 0, all zero rates: germs here only ride, they neither grow nor die.
DiseaseTable MakeDiseases() {
  std::vector<uint8_t> blob(8192, 0);
  const int32_t disease_count = 1, element_count = 5, name_len = 0, hash = 12345;
  memcpy(blob.data() + 0, &disease_count, 4);
  memcpy(blob.data() + 4, &element_count, 4);
  memcpy(blob.data() + 8, &name_len, 4);
  memcpy(blob.data() + 12, &hash, 4);
  DiseaseTable d;
  if (!d.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic DiseaseTable failed to load\n");
    ++g_fail_count;
  }
  return d;
}

struct Box {
  World w;
  int W = 0, H = 0;
  Box(int width, int height) : W(width), H(height) { w.Allocate(width, height); }
  PhaseEntry& at(int x, int y) { return w.Phase(w.Padded(static_cast<size_t>(x + y * W))); }
  size_t pad(int x, int y) const { return w.Padded(static_cast<size_t>(x + y * W)); }
  void set(int x, int y, uint16_t el, float kg, float t) {
    PhaseEntry& e = at(x, y);
    e.element = el;
    e.mass = kg;
    e.temperature = t;
  }
  // Granite walls on both sides and the floor, vacuum everywhere else.
  void shell() {
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        if (x == 0 || x == W - 1 || y == 0) set(x, y, kGranite, 1840.0f, 300.0f);
        else set(x, y, kVacuum, 0.0f, 0.0f);
      }
    }
  }
  double mass_of(uint16_t el) {
    double m = 0.0;
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        if (at(x, y).element == el) m += at(x, y).mass;
      }
    }
    return m;
  }
  float max_mass_of(uint16_t el) {
    float m = 0.0f;
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        if (at(x, y).element == el) m = std::max(m, at(x, y).mass);
      }
    }
    return m;
  }
  // Surface height of one column in metres above the game floor row: the highest granite row
  // under its water, plus the water's volume.
  double surface(int x) {
    int floor_top = 0;
    while (floor_top + 1 < H && at(x, floor_top + 1).element == kGranite) ++floor_top;
    double v = 0.0;
    for (int y = floor_top + 1; y < H; ++y) {
      if (at(x, y).element == kWater) v += at(x, y).mass / 1000.0;
    }
    return static_cast<double>(floor_top) + v;
  }
  int64_t germs() {
    int64_t n = 0;
    for (size_t i = 0; i < w.GameCount(); ++i) n += w.Disease()[w.Padded(i)].count;
    return n;
  }
};

// One substep of the liquid half of `simdll.cpp`'s region loop: StepFlow, StepLiquidDisplacement,
// then StepHydrostatic (which returns at once with the mode off).
struct Stepper {
  int32_t hdir = 1;
  uint16_t rotation = 0;
  void step(Box* b, const ElementTable& t, const DiseaseTable* d) {
    hdir = -hdir;
    for (size_t ri = 0; ri < b->w.RegionCount(); ++ri) {
      StepFlow(&b->w, t, false, rotation, ri, nullptr, nullptr, nullptr, false, d);
      StepLiquidDisplacement(&b->w, t, hdir, rotation, ri, nullptr, d);
      StepHydrostatic(&b->w, t, ri, nullptr, d);
    }
    // `StepPostProcess`'s first liquid rule, the only one that matters here: a liquid cell under
    // `ThinLiquidKg` becomes vacuum. In the sim it runs later in the same substep; without it a
    // drained cell would stand as a zero-kilogram liquid forever, which the game never shows.
    std::vector<PhaseEntry>& cells = b->w.Phases();
    for (size_t i = 0; i < b->w.GameCount(); ++i) {
      PhaseEntry& e = cells[b->w.Padded(i)];
      if (t.Phase(e.element) == kStateLiquid && e.mass < g_tunables.thin_liquid_kg) {
        e.element = kVacuum;
        e.mass = 0.0f;
        e.temperature = 0.0f;
      }
    }
    b->w.ClearFlow();
  }
};

// The mode, and which face pass runs: `HydroSolver` 1 (H2, implicit, the default) or 0 (H1).
struct ModeGuard {
  Tunables saved = g_tunables;
  explicit ModeGuard(int on, int solver = 1) {
    g_tunables.hydrostatics_enabled = on;
    g_tunables.hydro_solver = solver;
  }
  ~ModeGuard() { g_tunables = saved; }
};

double census(int field) { return Hydro().census[field]; }

// ---------------------------------------------------------------- column
void TestColumn(const ElementTable& t) {
  printf("=== hydrotest: a 30-cell column holds 1000 kg per cell and reads rho g h ===\n");
  const int depth = 30;
  auto build = [&](Box* b) {
    b->shell();
    for (int y = 1; y <= depth; ++y) b->set(1, y, kWater, 1000.0f, 300.0f);
  };
  {
    ModeGuard on(1);
    ResetHydroState();
    Box b(3, depth + 4);
    build(&b);
    Stepper s;
    for (int i = 0; i < 50; ++i) s.step(&b, t, nullptr);
    bool all_full = true;
    for (int y = 1; y <= depth; ++y) all_full = all_full && b.at(1, y).mass == 1000.0f;
    Check(all_full, "every cell of a full column still holds exactly 1000 kg after 50 substeps");
    double worst = 0.0;
    for (int y = 1; y <= depth; ++y) {
      const double want = static_cast<double>(depth - y + 1) * 1000.0 *
                          static_cast<double>(g_tunables.standard_gravity);
      const double got = Hydro().pressure[b.pad(1, y)];
      worst = std::max(worst, std::fabs(got - want) / want);
    }
    printf("  floor pressure %.1f Pa, worst relative error %.2e\n",
           static_cast<double>(Hydro().pressure[b.pad(1, 1)]), worst);
    Check(worst < 1e-6, "each cell's floor pressure is rho g h to float precision");
    Check(census(ext::kHydroCensusSegments) == 1.0 && census(ext::kHydroCensusConfined) == 0.0,
          "the census sees one free segment and nothing confined");
    Check(census(ext::kHydroCensusFluxKg) == 0.0 && census(ext::kHydroCensusPushUpKg) == 0.0,
          "and a settled column moves nothing");
    // H3's probe metadata. The top cell is game row `depth` and full, so the surface stands at
    // game row depth + 1 exactly (its top face), and the cell above is in no segment.
    const HydroState& h = Hydro();
    bool level_ok = true;
    bool free_ok = true;
    for (int y = 1; y <= depth; ++y) {
      level_ok = level_ok && h.surface[b.pad(1, y)] == static_cast<float>(depth + 1);
      free_ok = free_ok && h.confined[b.pad(1, y)] == 0;
    }
    Check(level_ok && free_ok,
          "H3 probe data: every cell of the column reads surface level 31.0, not confined");
    Check(h.surface[b.pad(1, depth + 1)] < 0.0f && h.pressure[b.pad(1, depth + 1)] == 0.0f,
          "H3 probe data: the gas cell above the column is in no segment and reads 0 Pa");
  }
  {
    ModeGuard off(0);
    Box b(3, depth + 4);
    build(&b);
    Stepper s;
    for (int i = 0; i < 200; ++i) s.step(&b, t, nullptr);
    printf("  mode off: floor cell %.2f kg, top cell %.2f kg\n",
           static_cast<double>(b.at(1, 1).mass), static_cast<double>(b.at(1, depth).mass));
    Check(b.at(1, 1).mass > 1001.0f,
          "contrast: vanilla packs the same column (floor cell over 1001 kg in 200 substeps)");
  }
}

// ---------------------------------------------------------------- migration
void TestMigration(const ElementTable& t) {
  printf("=== hydrotest: a vanilla-compressed column lets its stored water out ===\n");
  const int depth = 20;
  auto build = [&](Box* b) {
    b->shell();
    for (int y = 1; y <= depth; ++y) {
      b->set(1, y, kWater, 1000.0f * std::pow(1.01f, static_cast<float>(depth - y)), 300.0f);
    }
  };
  ModeGuard on(1);
  ResetHydroState();
  Box b(3, depth + 12);
  build(&b);
  const double before = b.mass_of(kWater);
  Stepper s;
  for (int i = 0; i < 300; ++i) s.step(&b, t, nullptr);
  const double after = b.mass_of(kWater);
  printf("  water %.3f -> %.3f kg, heaviest cell %.4f kg, surface %.3f m (expect %.3f)\n", before,
         after, static_cast<double>(b.max_mass_of(kWater)), b.surface(1), before / 1000.0);
  Check(std::fabs(after - before) < 0.05, "no water is created or destroyed");
  Check(b.max_mass_of(kWater) <= 1000.01f, "no cell is left holding more than 1000 kg");
  Check(std::fabs(b.surface(1) - before / 1000.0) < 0.01,
        "the surface rose by exactly the stored mass over rho");
  Check(census(ext::kHydroCensusPushUpKg) > 0.0, "and the census books the push-up");
}

// ---------------------------------------------------------------- two pools over a sill
struct SillResult {
  double lo = 0, hi = 0, water0 = 0, water1 = 0, e0 = 0, e1 = 0, residual = 0;
  float heaviest = 0;
  int64_t germs0 = 0, germs1 = 0, right_germs = 0;
};

SillResult RunSill(const ElementTable& t, const DiseaseTable* d, int mode, int substeps,
                   int solver = 1, std::vector<PhaseEntry>* final_grid = nullptr) {
  ModeGuard g(mode, solver);
  ResetHydroState();
  Box b(12, 16);
  b.shell();
  for (int y = 1; y <= 3; ++y) {
    b.set(5, y, kGranite, 1840.0f, 300.0f);
    b.set(6, y, kGranite, 1840.0f, 300.0f);
  }
  for (int x = 1; x <= 4; ++x) {
    for (int y = 1; y <= 8; ++y) b.set(x, y, kWater, 1000.0f, 320.0f);
  }
  for (int x = 7; x <= 10; ++x) {
    for (int y = 1; y <= 4; ++y) b.set(x, y, kWater, 1000.0f, 280.0f);
  }
  if (d != nullptr) {
    for (int x = 1; x <= 4; ++x) {
      for (int y = 1; y <= 8; ++y) {
        const size_t c = b.pad(x, y);
        b.w.MutableDiseaseIdx(c) = 0;
        b.w.MutableDisease(c).count = 100000;
        b.w.MutableDisease(c).diseaseHash = 12345;
      }
    }
    b.w.RefreshDiseaseActive();
  }
  SillResult r;
  r.water0 = b.mass_of(kWater);
  r.e0 = b.w.TotalGridEnergy(t);
  r.germs0 = b.germs();
  Stepper s;
  for (int i = 0; i < substeps; ++i) s.step(&b, t, d);
  r.water1 = b.mass_of(kWater);
  r.e1 = b.w.TotalGridEnergy(t);
  r.germs1 = b.germs();
  for (int x = 7; x <= 10; ++x) {
    for (int y = 1; y < b.H; ++y) r.right_germs += b.w.Disease()[b.pad(x, y)].count;
  }
  r.lo = 1e9;
  r.hi = -1e9;
  for (int x = 1; x <= 10; ++x) {
    r.lo = std::min(r.lo, b.surface(x));
    r.hi = std::max(r.hi, b.surface(x));
  }
  r.heaviest = b.max_mass_of(kWater);
  r.residual = census(ext::kHydroCensusEnergyResidualKJ);
  if (final_grid != nullptr) *final_grid = b.w.Phases();
  return r;
}

void TestSill(const ElementTable& t, const DiseaseTable& d) {
  printf("=== hydrotest: two pools joined over a sill settle to one level ===\n");
  // 32 + 16 cells of water over ten columns, two of them standing on a 3-high sill:
  // 8 L + 2 (L - 3) = 48, so L = 5.4 m.
  const SillResult on = RunSill(t, nullptr, 1, 600);
  printf("  mode on: surfaces %.4f .. %.4f m (expect 5.4), heaviest cell %.4f kg\n", on.lo, on.hi,
         static_cast<double>(on.heaviest));
  Check(on.hi - on.lo < 0.05, "every column's surface is within 5 cm of every other's");
  Check(std::fabs(0.5 * (on.lo + on.hi) - 5.4) < 0.05, "at the level volume conservation predicts");
  Check(on.heaviest <= 1000.01f, "and no cell is packed past 1000 kg on the way");
  Check(std::fabs(on.water1 - on.water0) < 0.05, "no water is created or destroyed");
  // Measured: vanilla drifts -146 kJ on this world in 600 substeps (float rounding in
  // its movers); hydrostatics drifts -41 kJ and books -41.3 kJ of it as its own rounding. The books must
  // close: what the grid lost is what the kernel says its transfers rounded away.
  printf("  energy %.6e -> %.6e kJ (drift %.3f kJ, booked by the kernel %.3f kJ)\n", on.e0,
         on.e1, on.e1 - on.e0, on.residual);
  Check(std::fabs(on.e1 - on.e0) / on.e0 < 1e-6,
        "the grid's energy holds to 1e-6: warm and cold water mix, heat moves with mass");
  Check(std::fabs((on.e1 - on.e0) - on.residual) < 1.0,
        "and the drift there is, is the rounding the kernel booked to the ledger, within 1 kJ");
  Check(census(ext::kHydroCensusFluxKg) > 0.0 && census(ext::kHydroCensusFaceMoves) > 0.0,
        "the census books the face transfers that did it");

  // H1's explicit pass is kept behind `HydroSolver` 0 and must still do what it
  // did before H2.
  const SillResult h1 = RunSill(t, nullptr, 1, 600, 0);
  printf("  solver 0 (H1): surfaces %.4f .. %.4f m, heaviest cell %.4f kg\n", h1.lo, h1.hi,
         static_cast<double>(h1.heaviest));
  Check(h1.hi - h1.lo < 0.05 && std::fabs(0.5 * (h1.lo + h1.hi) - 5.4) < 0.05 &&
            h1.heaviest <= 1000.01f && std::fabs(h1.water1 - h1.water0) < 0.05,
        "H1's explicit pass (solver 0) still levels the same pools to 5.4 m, unpacked, conserved");

  const SillResult off = RunSill(t, nullptr, 0, 600);
  printf("  mode off: surfaces %.4f .. %.4f m, heaviest cell %.4f kg\n", off.lo, off.hi,
         static_cast<double>(off.heaviest));
  Check(off.heaviest > 1010.0f, "contrast: vanilla packs the floor cells past 1010 kg");

  const SillResult germs = RunSill(t, &d, 1, 600);
  printf("  germs %lld -> %lld, %lld of them now in the right-hand pool\n",
         static_cast<long long>(germs.germs0), static_cast<long long>(germs.germs1),
         static_cast<long long>(germs.right_germs));
  Check(germs.right_germs > 0, "germs ride the hydrostatic flow into the pool that had none");
  Check(germs.germs1 == germs.germs0,
        "and not one germ is created or lost: each share leaves one cell and lands in the other");
}

// ---------------------------------------------------------------- oil on water
void TestOilOnWater(const ElementTable& t) {
  printf("=== hydrotest: oil on water -- pressure sums both, no mass crosses ===\n");
  ModeGuard on(1);
  ResetHydroState();
  Box b(3, 10);
  b.shell();
  for (int y = 1; y <= 3; ++y) b.set(1, y, kWater, 1000.0f, 300.0f);
  for (int y = 4; y <= 5; ++y) b.set(1, y, kOil, 870.0f, 300.0f);
  Stepper s;
  for (int i = 0; i < 20; ++i) s.step(&b, t, nullptr);
  const double water = b.mass_of(kWater), oil = b.mass_of(kOil);
  const double want = static_cast<double>(g_tunables.standard_gravity) * (water + oil);
  const double got = Hydro().pressure[b.pad(1, 1)];
  printf("  water %.3f kg, oil %.3f kg, floor %.2f Pa (g * total %.2f)\n", water, oil, got, want);
  Check(std::fabs(water - 3000.0) < 1e-3 && std::fabs(oil - 1740.0) < 1e-3,
        "each liquid keeps its own mass: H1 passes nothing across a two-liquid face");
  Check(std::fabs(got - want) / want < 1e-6, "the floor reads g times both layers' mass");
  Check(census(ext::kHydroCensusOverfillHeldKg) == 0.0, "and nothing is held as overfill");
}

// ---------------------------------------------------------------- a confined body is rigid
void TestConfinedRigid(const ElementTable& t) {
  printf("=== hydrotest: a full body under a ceiling takes no inflow in H1 (solver 0) ===\n");
  // A 1-high channel under granite beside an open 6-deep shaft. H2 solves the channel's pressure
  // (TestUTube); H1, kept behind solver 0, must not pack it, which an unguarded face would do.
  ModeGuard on(1, 0);
  ResetHydroState();
  Box b(6, 10);
  b.shell();
  for (int x = 1; x <= 4; ++x) b.set(x, 2, kGranite, 1840.0f, 300.0f);  // the ceiling
  for (int x = 1; x <= 4; ++x) b.set(x, 1, kWater, 1000.0f, 300.0f);    // the channel
  for (int y = 1; y <= 6; ++y) b.set(4, y, kWater, 1000.0f, 300.0f);    // the shaft
  Stepper s;
  for (int i = 0; i < 50; ++i) s.step(&b, t, nullptr);
  float channel_max = 0.0f;
  for (int x = 1; x <= 3; ++x) channel_max = std::max(channel_max, b.at(x, 1).mass);
  printf("  channel heaviest %.4f kg, confined segments %.0f\n",
         static_cast<double>(channel_max), census(ext::kHydroCensusConfined));
  Check(census(ext::kHydroCensusConfined) >= 3.0, "the census finds the channel cells confined");
  Check(channel_max <= 1000.0f, "and they are not packed past 1000 kg");
  const HydroState& h = Hydro();
  Check(h.confined[b.pad(1, 1)] == 1 && h.confined[b.pad(4, 1)] == 0 &&
            h.confined[b.pad(4, 6)] == 0,
        "H3 probe data: a channel cell reads confined, the open shaft's floor and top do not");
}

// ---------------------------------------------------------------- probe surface, partial top
void TestProbeSurface(const ElementTable& t) {
  printf("=== hydrotest: H3's surface level carries the top cell's fill ===\n");
  // Three full cells under a 400 kg one in a 1-wide well: nowhere to flow, so the top keeps
  // its 0.4 and the surface stands at game row 4 + 0.4. The floor reads 3.4 cells of head.
  ModeGuard on(1);
  ResetHydroState();
  Box b(3, 10);
  b.shell();
  for (int y = 1; y <= 3; ++y) b.set(1, y, kWater, 1000.0f, 300.0f);
  b.set(1, 4, kWater, 400.0f, 300.0f);
  Stepper s;
  for (int i = 0; i < 5; ++i) s.step(&b, t, nullptr);
  const HydroState& h = Hydro();
  const float level = h.surface[b.pad(1, 1)];
  const double floor_pa = h.pressure[b.pad(1, 1)];
  const double want_pa = 3400.0 * static_cast<double>(g_tunables.standard_gravity);
  printf("  surface %.4f rows, floor %.1f Pa (want %.1f)\n", static_cast<double>(level),
         floor_pa, want_pa);
  Check(std::fabs(level - 4.4f) < 1e-5f && h.surface[b.pad(1, 4)] == level,
        "every cell of the segment reads surface level 4.4, the partial top's fill included");
  Check(std::fabs(floor_pa - want_pa) / want_pa < 1e-6, "and the floor reads 3.4 cells of head");
}

// ---------------------------------------------------------------- mode off
void TestModeOffIsInert(const ElementTable& t) {
  printf("=== hydrotest: with the switch at 0 the kernel returns untouched ===\n");
  ModeGuard off(0);
  ResetHydroState();
  Box b(12, 16);
  b.shell();
  for (int x = 1; x <= 4; ++x) {
    for (int y = 1; y <= 8; ++y) b.set(x, y, kWater, 1003.0f, 320.0f);
  }
  const std::vector<PhaseEntry> before = b.w.Phases();
  StepHydrostatic(&b.w, t, 0, nullptr, nullptr);
  const bool same = memcmp(before.data(), b.w.Phases().data(),
                           before.size() * sizeof(PhaseEntry)) == 0;
  Check(same, "an overfull world passes through StepHydrostatic byte-identical");
  Check(census(ext::kHydroCensusPasses) == 0.0 && Hydro().pressure.empty(),
        "and it neither counts a pass nor builds a field");
}

// ---------------------------------------------------------------- break pressure
void TestBreakPressure() {
  printf("=== hydrotest: the break law is handed vanilla's number for the same depth ===\n");
  ResetHydroState();
  HydroState& h = Hydro();
  h.pressure.assign(8, 0.0f);
  const float g = g_tunables.standard_gravity;
  const float ratio = g_tunables.liquid_pressure_ratio;
  h.pressure[1] = 1000.0f * g;         // one full cell
  h.pressure[2] = 30.0f * 1000.0f * g;  // thirty
  h.pressure[3] = 0.4f * 1000.0f * g;   // a shallow surface cell
  const float one = HydroBreakPressure(1, 1000.0f, g, ratio);
  const float thirty = HydroBreakPressure(2, 1000.0f, g, ratio);
  const float want = std::pow(ratio, 29.0f);
  printf("  depth 1 -> %.6f, depth 30 -> %.6f (vanilla floor mass / maxMass %.6f)\n",
         static_cast<double>(one), static_cast<double>(thirty), static_cast<double>(want));
  Check(one == 1.0f && HydroBreakPressure(3, 1000.0f, g, ratio) == 1.0f,
        "one full cell or less never reaches the break law, as in vanilla");
  Check(std::fabs(thirty - want) / want < 1e-5,
        "thirty cells deep hands it ratio^29, what a settled vanilla floor cell holds");
  Check(HydroBreakPressure(99, 1000.0f, g, ratio) == 1.0f,
        "a cell outside the field reads 1 and cannot break a wall");
  h.pressure[4] = 2.2e7f;  // a sealed body at 22 MPa (H2): 2243 cells of head
  Check(HydroBreakPressure(4, 1000.0f, g, ratio) == 1.0e6f,
        "H2: a sealed body's megapascals hand the break law a capped finite number, not inf");
  ResetHydroState();
}

// ================================================================ phase H2: the implicit solve
// Granite everywhere, then `carve` opens the cells a scenario needs (vacuum).
void Solid(Box* b) {
  for (int y = 0; y < b->H; ++y) {
    for (int x = 0; x < b->W; ++x) b->set(x, y, kGranite, 1840.0f, 300.0f);
  }
}
void Carve(Box* b, int x0, int y0, int x1, int y1) {
  for (int y = y0; y <= y1; ++y) {
    for (int x = x0; x <= x1; ++x) b->set(x, y, kVacuum, 0.0f, 0.0f);
  }
}
void Water(Box* b, int x0, int y0, int x1, int y1, float kg = 1000.0f) {
  for (int y = y0; y <= y1; ++y) {
    for (int x = x0; x <= x1; ++x) b->set(x, y, kWater, kg, 300.0f);
  }
}
double Spread(Box* b, int x0, int x1, double* mean) {
  double lo = 1e9, hi = -1e9, sum = 0.0;
  for (int x = x0; x <= x1; ++x) {
    const double s = b->surface(x);
    lo = std::min(lo, s);
    hi = std::max(hi, s);
    sum += s;
  }
  if (mean != nullptr) *mean = sum / static_cast<double>(x1 - x0 + 1);
  return hi - lo;
}

// ---------------------------------------------------------------- the HYDRO basin, timed
// A live test's basin, cell for cell: 8 columns of
// 10 rows on the left, a 3-wide, 3-high sill, 9 columns of 2 rows on the right. 98 cells over
// 17 basin columns and 3 sill columns: 20 h - 9 = 98, so it levels at 5.35 m. Returns the substeps
// until every column is within 5 cm of the others and of 5.35 (the rig's own test), or -1. Mode 0
// (vanilla) drops the 5.35 half: see the loop.
int BasinSubsteps(const ElementTable& t, int mode, int solver, int cap, double* water_drift) {
  ModeGuard g(mode, solver);
  g_tunables.hydro_face_cap = cap;
  ResetHydroState();
  Box b(22, 22);
  b.shell();
  for (int x = 9; x <= 11; ++x) {
    for (int y = 1; y <= 3; ++y) b.set(x, y, kGranite, 1840.0f, 300.0f);
  }
  Water(&b, 1, 1, 8, 10);
  Water(&b, 12, 1, 20, 2);
  const double w0 = b.mass_of(kWater);
  Stepper s;
  int found = -1;
  for (int i = 1; i <= 3000 && found < 0; ++i) {
    s.step(&b, t, nullptr);
    double mean = 0.0;
    // Vanilla packs its floor cells past 1000 kg, so its mean surface settles below 5.35; it is
    // timed on the spread alone, the part of the rig's test it can meet.
    if (Spread(&b, 1, 20, &mean) < 0.05 && (mode == 0 || std::fabs(mean - 5.35) < 0.05)) found = i;
  }
  if (water_drift != nullptr) *water_drift = b.mass_of(kWater) - w0;
  return found;
}

void TestBasinTime(const ElementTable& t) {
  printf("=== hydrotest: H2 levels the HYDRO basin faster than H1 ===\n");
  double d2 = 0.0, d1 = 0.0, dc = 0.0;
  const int h2 = BasinSubsteps(t, 1, 1, 0, &d2);
  const int h1 = BasinSubsteps(t, 1, 0, 0, &d1);
  const int capped = BasinSubsteps(t, 1, 1, 1, &dc);
  const int vanilla = BasinSubsteps(t, 0, 1, 0, nullptr);
  const double dt = static_cast<double>(g_tunables.substep_seconds);
  printf("  level within 5 cm: H2 %d substeps (%.1f s), H1 %d (%.1f s), H2 with Klei's face cap"
         " %d (%.1f s), vanilla %d (%.1f s); water drift H2 %.4f, H1 %.4f, capped %.4f kg\n",
         h2, h2 * dt, h1, h1 * dt, capped, capped * dt, vanilla, vanilla * dt, d2, d1, dc);
  Check(h2 > 0 && h1 > 0 && h2 < h1, "H2 levels the basin, and sooner than H1");
  // Vanilla's spread is still 0.12 rows at 1000 substeps (measured live), so -1 here (not within
  // 5 cm in 3000) is a measurement, not a skip: H2 beat it.
  Check(h2 > 0 && (vanilla < 0 || h2 <= vanilla),
        "and before vanilla's surfaces come within 5 cm (none in 3000 substeps)");
  Check(std::fabs(d2) < 0.05 && std::fabs(dc) < 0.05, "no water is created or destroyed");
}

// ---------------------------------------------------------------- deep pools, no overshoot
void TestDeepPools(const ElementTable& t) {
  printf("=== hydrotest: two deep pools level without overshoot (maximum principle) ===\n");
  // 4 columns of 30 beside 4 of 10, open between: they meet at 20 m. An explicit relay at this
  // depth either crawls (H1's share) or oscillates; backward Euler approaches from each side.
  ModeGuard on(1);
  ResetHydroState();
  Box b(10, 40);
  b.shell();
  Water(&b, 1, 1, 4, 30);
  Water(&b, 5, 1, 8, 10);
  const double w0 = b.mass_of(kWater);
  Stepper s;
  double worst_over = 0.0;  // how far either side ever passed 20 m from its own side
  int found = -1;
  for (int i = 1; i <= 400; ++i) {
    s.step(&b, t, nullptr);
    for (int x = 1; x <= 4; ++x) worst_over = std::max(worst_over, 20.0 - b.surface(x));
    for (int x = 5; x <= 8; ++x) worst_over = std::max(worst_over, b.surface(x) - 20.0);
    double mean = 0.0;
    if (found < 0 && Spread(&b, 1, 8, &mean) < 0.05 && std::fabs(mean - 20.0) < 0.05) found = i;
  }
  printf("  levelled in %d substeps (%.1f s); worst overshoot %.4f m; heaviest %.4f kg; "
         "water %.3f -> %.3f kg\n",
         found, found * static_cast<double>(g_tunables.substep_seconds), worst_over,
         static_cast<double>(b.max_mass_of(kWater)), w0, b.mass_of(kWater));
  Check(found > 0 && found <= 50, "30 m and 10 m pools meet at 20 m within 10 s");
  Check(worst_over < 0.05, "and neither side ever passes the level by more than 5 cm");
  Check(b.max_mass_of(kWater) <= 1000.01f && std::fabs(b.mass_of(kWater) - w0) < 0.05,
        "nothing is packed past 1000 kg; no water is created or destroyed");
}

// ---------------------------------------------------------------- U-tube under a ceiling
// Two 1-wide shafts joined by a 4-long channel under solid rock. 8 + 4 + 2 cells: the shafts
// meet at 5 m, and the channel's top pressure is the 4 m of water above it in either shaft.
void BuildUTube(Box* b) {
  Solid(b);
  Carve(b, 1, 1, 1, 12);
  Carve(b, 2, 1, 5, 1);
  Carve(b, 6, 1, 6, 12);
  Water(b, 1, 1, 1, 8);
  Water(b, 2, 1, 5, 1);
  Water(b, 6, 1, 6, 2);
}

void TestUTube(const ElementTable& t, const World::Effervescence& cfg) {
  printf("=== hydrotest: a U-tube under a ceiling levels; the channel reads its head ===\n");
  const double g = static_cast<double>(g_tunables.standard_gravity);
  {
    ModeGuard on(1, 0);
    ResetHydroState();
    Box b(8, 14);
    BuildUTube(&b);
    Stepper s;
    for (int i = 0; i < 300; ++i) s.step(&b, t, nullptr);
    printf("  solver 0 (H1): shafts %.3f / %.3f m\n", b.surface(1), b.surface(6));
    Check(b.surface(6) < 3.0, "contrast: H1's rigid channel passes nothing, the shafts stay apart");
  }
  ModeGuard on(1);
  ResetHydroState();
  Box b(8, 14);
  BuildUTube(&b);
  const double w0 = b.mass_of(kWater);
  Stepper s;
  for (int i = 0; i < 300; ++i) s.step(&b, t, nullptr);
  const HydroState& h = Hydro();
  const double pc = h.top_pa[b.pad(3, 1)];
  const double want = 4.0 * 1000.0 * g;
  printf("  solver 1: shafts %.4f / %.4f m (expect 5), channel P_c %.1f Pa (want %.1f), "
         "channel heaviest %.4f kg\n",
         b.surface(1), b.surface(6), pc, want, static_cast<double>(b.at(3, 1).mass));
  Check(std::fabs(b.surface(1) - 5.0) < 0.05 && std::fabs(b.surface(6) - 5.0) < 0.05,
        "the shafts meet at 5 m through the confined channel");
  Check(std::fabs(pc - want) / want < 1e-3, "the channel's top pressure is the 4 m head, to 1e-3");
  Check(h.confined[b.pad(3, 1)] == 1 &&
            std::fabs(static_cast<double>(h.pressure[b.pad(3, 1)]) - (pc + 1000.0 * g)) < 1.0,
        "the published field builds the channel down from P_c (what the break law reads, D-H2-5)");
  printf("  water %.4f -> %.4f kg\n", w0, b.mass_of(kWater));
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05, "no water is created or destroyed");

  // D-H2-4: the confined channel's fizz pressure is reference + P_c + half its own cell.
  FizzLocal fl;
  FizzLocalAt(b.w, cfg, t, b.pad(3, 1), nullptr, &fl);
  const double want_fizz = static_cast<double>(g_tunables.hydro_reference_pa) + pc + 500.0 * g;
  printf("  channel fizz pressure %.1f Pa (want %.1f), cap %d\n",
         static_cast<double>(fl.pressure_pa), want_fizz, static_cast<int>(fl.cap));
  Check(fl.cap == kFizzCapConfined && std::fabs(fl.pressure_pa - want_fizz) / want_fizz < 1e-5,
        "D-H2-4: confined liquid reads reference + P_c + its own head, not 'never fizzes'");

  // A source in the confined channel with a path out: the solve raises P_c and passes it on.
  b.at(3, 1).mass += 50.0f;
  s.step(&b, t, nullptr);
  float channel_max = 0.0f;
  for (int x = 2; x <= 5; ++x) channel_max = std::max(channel_max, b.at(x, 1).mass);
  printf("  +50 kg in the channel: channel heaviest %.4f kg one substep later, water %.4f kg"
         " (want %.4f)\n",
         static_cast<double>(channel_max), b.mass_of(kWater), w0 + 50.0);
  Check(channel_max <= 1000.01f && std::fabs(b.mass_of(kWater) - (w0 + 50.0)) < 0.05,
        "50 kg arriving in the full channel leaves it within one substep, and is conserved");
}

// ---------------------------------------------------------------- siphon
// A primed siphon: a 3-wide reservoir 6 deep, a tube that rises to row `crest` under rock and
// comes down into an empty basin. Returns the reservoir's water at the start and end, and the
// siphon breaks the census booked.
struct SiphonResult {
  double reservoir0 = 0, reservoir1 = 0, outlet1 = 0, breaks = 0;
};
SiphonResult RunSiphon(const ElementTable& t, int crest, int substeps) {
  ModeGuard on(1);
  ResetHydroState();
  Box b(12, 22);
  Solid(&b);
  Carve(&b, 1, 1, 3, 20);       // reservoir, open above its water
  Water(&b, 1, 1, 3, 6);
  Carve(&b, 4, 2, 4, 2);        // the tube: in at row 2,
  Carve(&b, 5, 2, 5, crest);    // up,
  Carve(&b, 6, crest, 6, crest);  // over,
  Carve(&b, 7, 1, 7, crest);    // down,
  Water(&b, 4, 2, 4, 2);
  Water(&b, 5, 2, 5, crest);
  Water(&b, 6, crest, 6, crest);
  Water(&b, 7, 1, 7, crest);
  Carve(&b, 8, 1, 8, 1);        // out along the floor,
  Water(&b, 8, 1, 8, 1);
  Carve(&b, 9, 1, 10, 20);      // into an empty basin walled off from the down leg
  auto reservoir = [&]() {
    double m = 0.0;
    for (int x = 1; x <= 3; ++x) {
      for (int y = 1; y < b.H; ++y) {
        if (b.at(x, y).element == kWater) m += b.at(x, y).mass;
      }
    }
    return m;
  };
  SiphonResult r;
  r.reservoir0 = reservoir();
  Stepper s;
  for (int i = 0; i < substeps; ++i) s.step(&b, t, nullptr);
  r.reservoir1 = reservoir();
  for (int x = 9; x <= 10; ++x) {
    for (int y = 1; y < b.H; ++y) {
      if (b.at(x, y).element == kWater) r.outlet1 += b.at(x, y).mass;
    }
  }
  r.breaks = census(ext::kHydroCensusSiphonBreaks);
  return r;
}

void TestSiphon(const ElementTable& t) {
  printf("=== hydrotest: a siphon flows 5 m over its source and breaks past ~10.3 m ===\n");
  const SiphonResult low = RunSiphon(t, 11, 600);
  printf("  crest 5 rows up: reservoir %.1f -> %.1f kg, outlet %.1f kg, breaks %.0f\n",
         low.reservoir0, low.reservoir1, low.outlet1, low.breaks);
  Check(low.reservoir0 - low.reservoir1 > 3000.0 && low.breaks == 0.0,
        "a crest 5 m above the surface siphons the reservoir down, unbroken");
  const SiphonResult high = RunSiphon(t, 18, 600);
  printf("  crest 12 rows up: reservoir %.1f -> %.1f kg, outlet %.1f kg, breaks %.0f\n",
         high.reservoir0, high.reservoir1, high.outlet1, high.breaks);
  Check(high.breaks > 0.0 && high.reservoir1 >= high.reservoir0 - 50.0,
        "a crest 12 m up breaks (census) and the reservoir is not drawn down");
}

// ---------------------------------------------------------------- sealed tank
void TestSealed(const ElementTable& t) {
  printf("=== hydrotest: a sealed full tank reads its overfill through the bulk modulus ===\n");
  const double k = static_cast<double>(g_tunables.hydro_bulk_modulus);
  for (int size : {1, 3}) {
    ModeGuard on(1);
    ResetHydroState();
    Box b(size + 4, size + 4);
    Solid(&b);
    Carve(&b, 2, 2, size + 1, size + 1);
    Water(&b, 2, 2, size + 1, size + 1);
    b.at(2, 2).mass += 1.0f;
    const double w0 = b.mass_of(kWater);
    Stepper s;
    for (int i = 0; i < 5; ++i) s.step(&b, t, nullptr);
    const double want = k * 0.001 / static_cast<double>(size * size);
    const double got = census(ext::kHydroCensusMaxConfinedPa);
    printf("  %dx%d tank +1 kg: P_c %.1f Pa (want K * 0.001 m3 / %d m3 = %.1f), sealed bodies "
           "%.0f, water %.4f -> %.4f kg\n",
           size, size, got, size * size, want, census(ext::kHydroCensusSealedBodies), w0,
           b.mass_of(kWater));
    Check(std::fabs(got - want) / want < 1e-3 && census(ext::kHydroCensusSealedBodies) == 1.0,
          size == 1 ? "1 kg over in a sealed 1 m3 cell reads K / 1000 (2.2 MPa)"
                    : "1 kg over in a sealed 3x3 tank reads K * 0.001 / 9");
    Check(std::fabs(b.mass_of(kWater) - w0) < 1e-3, "and no mass leaves the tank");
  }
}

// ---------------------------------------------------------------- determinism
void TestDeterminism(const ElementTable& t, const DiseaseTable& d) {
  printf("=== hydrotest: the solve is deterministic run to run ===\n");
  std::vector<PhaseEntry> a, b;
  RunSill(t, &d, 1, 200, 1, &a);
  RunSill(t, &d, 1, 200, 1, &b);
  Check(a.size() == b.size() && memcmp(a.data(), b.data(), a.size() * sizeof(PhaseEntry)) == 0,
        "two runs of the same world leave byte-identical grids");
}

// ---------------------------------------------------------------- the live test's world
// cell for cell in game coordinates, oxygen and all:
// the sill basins (x 10..29) beside the siphon (x 33..42). Every other H2 arm runs in vacuum;
// the rig runs under 1.8 kg of oxygen per cell, so a surface rising into air has to displace it.
// This arm is where the rig's caps come from.
void Air(Box* b, int x0, int y0, int x1, int y1) {
  for (int y = y0; y <= y1; ++y) {
    for (int x = x0; x <= x1; ++x) b->set(x, y, kOxygen, 1.8f, 283.15f);
  }
}
void TestRigReplica(const ElementTable& t) {
  printf("=== hydrotest: the live HYDRO blueprint, under oxygen (sets the rig's caps) ===\n");
  ModeGuard on(1);
  ResetHydroState();
  Box b(50, 26);
  Solid(&b);
  Air(&b, 10, 4, 29, 19);       // interior
  Water(&b, 10, 4, 17, 13);     // left
  Water(&b, 21, 4, 29, 5);      // right
  Carve(&b, 18, 4, 20, 6);      // the sill is solid again:
  for (int x = 18; x <= 20; ++x) {
    for (int y = 4; y <= 6; ++y) b.set(x, y, kGranite, 1840.0f, 283.15f);
  }
  Air(&b, 33, 4, 35, 19);       // siphon reservoir, open above its water
  Water(&b, 33, 4, 35, 9);
  Water(&b, 36, 5, 36, 5);      // inlet
  Water(&b, 37, 5, 37, 14);     // up leg
  Water(&b, 38, 14, 38, 14);    // crest, 5 rows over the reservoir's surface (row 10)
  Water(&b, 39, 4, 39, 14);     // down leg
  Water(&b, 40, 4, 40, 4);      // outlet
  Air(&b, 41, 4, 42, 19);       // outlet basin
  auto kg_in = [&](int x0, int x1) {
    double m = 0.0;
    for (int x = x0; x <= x1; ++x) {
      for (int y = 1; y < b.H; ++y) {
        if (b.at(x, y).element == kWater) m += b.at(x, y).mass;
      }
    }
    return m;
  };
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen), r0 = kg_in(33, 35);
  Stepper s;
  int level_at = -1, siphon_at = -1;
  double worst_resv = 0.0;
  for (int i = 1; i <= 1500 && (level_at < 0 || siphon_at < 0); ++i) {
    s.step(&b, t, nullptr);
    double mean = 0.0;
    // surface() counts the 3 granite rows under the floor (game row 4), so 5.35 reads 8.35.
    if (level_at < 0 && Spread(&b, 10, 29, &mean) < 0.05 && std::fabs(mean - 8.35) < 0.05) {
      level_at = i;
    }
    // The siphon is done when the reservoir and the basin stand level: 3h + 2h = 18, h = 3.6.
    const double resv = kg_in(33, 35) / 3000.0, basin = kg_in(41, 42) / 2000.0;
    worst_resv = std::max(worst_resv, resv);
    if (siphon_at < 0 && std::fabs(resv - 3.6) < 0.05 && std::fabs(basin - 3.6) < 0.05) {
      siphon_at = i;
    }
  }
  const double dt = static_cast<double>(g_tunables.substep_seconds);
  printf("  basins level in %d substeps (%.1f s); siphon level in %d (%.1f s), reservoir %.0f -> "
         "%.0f kg, breaks %.0f; water %.3f -> %.3f kg, oxygen %.4f -> %.4f kg\n",
         level_at, level_at * dt, siphon_at, siphon_at * dt, r0, kg_in(33, 35),
         census(ext::kHydroCensusSiphonBreaks), w0, b.mass_of(kWater), o0, b.mass_of(kOxygen));
  Check(level_at > 0 && level_at * dt < 30.0, "under oxygen the sill basins still level within 30 s");
  Check(siphon_at > 0 && census(ext::kHydroCensusSiphonBreaks) == 0.0 && worst_resv <= 6.0 + 1e-3,
        "the siphon draws its reservoir down to the basin's level, unbroken, never refilled");
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05 && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "no water and no oxygen is created or destroyed");
}

}  // namespace

// ---------------------------------------------------------------- the shared local rule
void TestLocalRule(const ElementTable& t) {
  printf("=== hydrotest: FizzLocalAt, the one local-pressure rule the probe and the walk share ===\n");
  // Five full water cells in a 1-wide well, vacuum above: the cap is a vacuum surface, so the
  // centre of the floor cell carries 4.5 cells of water. With no dissolved property (null),
  // every lane is empty. A granite lid makes the same column confined.
  Box b(5, 10);
  b.shell();
  for (int y = 1; y <= 6; ++y) {
    b.set(1, y, kGranite, 1840.0f, 300.0f);
    b.set(3, y, kGranite, 1840.0f, 300.0f);
  }
  for (int y = 1; y <= 5; ++y) b.set(2, y, kWater, 1000.0f, 300.0f);
  World::Effervescence cfg{};
  FizzLocal floor_local;
  const bool got = FizzLocalAt(b.w, cfg, t, b.pad(2, 1), nullptr, &floor_local);
  const double g = static_cast<double>(g_tunables.standard_gravity);
  const double want = 4500.0 * g;
  printf("  floor centre %.1f Pa (want %.1f), cap %d\n",
         static_cast<double>(floor_local.pressure_pa), want, static_cast<int>(floor_local.cap));
  Check(got && std::fabs(floor_local.pressure_pa - want) / want < 1e-6 &&
            floor_local.cap == kFizzCapVacuum && floor_local.surface_pa == 0.0f,
        "the floor centre reads 4.5 cells of water under a vacuum cap");
  FizzLocal top_local;
  FizzLocalAt(b.w, cfg, t, b.pad(2, 5), nullptr, &top_local);
  Check(top_local.pressure_pa ==
            FizzLocalPressure(0.0f, 0.0f, 1000.0f) &&
            std::fabs(top_local.pressure_pa - 500.0 * g) / (500.0 * g) < 1e-6,
        "the top cell's centre is half its own weight, the shared formula exactly");
  FizzLocal none;
  Check(!FizzLocalAt(b.w, cfg, t, b.pad(2, 6), nullptr, &none) &&
            !FizzLocalAt(b.w, cfg, t, b.pad(1, 1), nullptr, &none),
        "a vacuum cell and a granite cell are not liquid and read nothing");
  b.set(2, 6, kGranite, 1840.0f, 300.0f);
  FizzLocal lidded;
  FizzLocalAt(b.w, cfg, t, b.pad(2, 1), nullptr, &lidded);
  Check(lidded.cap == kFizzCapConfined, "under a granite lid the cap reads confined");
}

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
  const ElementTable table = MakeTable();
  const DiseaseTable diseases = MakeDiseases();
  TestModeOffIsInert(table);
  TestColumn(table);
  TestMigration(table);
  TestSill(table, diseases);
  TestOilOnWater(table);
  TestConfinedRigid(table);
  TestProbeSurface(table);
  TestLocalRule(table);
  TestBreakPressure();
  {
    World::Effervescence cfg{};
    TestUTube(table, cfg);
  }
  TestBasinTime(table);
  TestDeepPools(table);
  TestSiphon(table);
  TestRigReplica(table);
  TestSealed(table);
  TestDeterminism(table, diseases);
  printf("\n%s\n", g_fail_count == 0 ? "done: all PASS" : "done: FAILURES PRESENT");
  const bool goldens_ok = goldens::CheckCount(goldens_path, "hydrotest.checks", g_check_count,
                                              record_goldens, noncanonical);
  return (g_fail_count == 0 && goldens_ok) ? 0 : 1;
}
