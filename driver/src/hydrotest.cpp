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
  els[kOxygen].molarMass = 31.9988f;  // g/mol, Klei's unit (`MolecularMassOf`; H4 reads it)
  // Klei's Oxygen `flow` (StreamingAssets/elements/gas.yaml). `StepGasPressure` moves
  // `flow * (mc - mn)` a pair, so the zero left here before kept the H4 arms' gas from ever
  // moving: it gave a vacuum cell the element and no mass, and the big siphon's opened valve
  // stood as a 0 kg oxygen cell the water could not enter.
  els[kOxygen].flow = 0.12f;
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
  // Phase H4's arms also run the gas half, in `simdll.cpp`'s order (StepGasPressure, then
  // StepGasDisplacement, before the liquid sweeps): a gas pocket the liquid compresses must
  // spread its gas the way the game does, or the displaced gas piles into one cell.
  const DiseaseTable* gas = nullptr;
  void step(Box* b, const ElementTable& t, const DiseaseTable* d) {
    hdir = -hdir;
    for (size_t ri = 0; ri < b->w.RegionCount(); ++ri) {
      if (gas != nullptr) {
        StepGasPressure(&b->w, t, *gas, hdir, ri, nullptr);
        StepGasDisplacement(&b->w, t, hdir, ri, nullptr, d);
      }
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
        "the published field builds the channel down from P_c (what the break law reads)");
  printf("  water %.4f -> %.4f kg\n", w0, b.mass_of(kWater));
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05, "no water is created or destroyed");

  // The confined channel's fizz pressure is reference + P_c + half its own cell.
  FizzLocal fl;
  FizzLocalAt(b.w, cfg, t, b.pad(3, 1), nullptr, &fl);
  const double want_fizz = static_cast<double>(g_tunables.hydro_reference_pa) + pc + 500.0 * g;
  printf("  channel fizz pressure %.1f Pa (want %.1f), cap %d\n",
         static_cast<double>(fl.pressure_pa), want_fizz, static_cast<int>(fl.cap));
  Check(fl.cap == kFizzCapConfined && std::fabs(fl.pressure_pa - want_fizz) / want_fizz < 1e-5,
        "confined liquid reads reference + P_c + its own head, not 'never fizzes'");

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
  // Field by field, bit for bit: PhaseEntry is a uint16_t and two floats, 12 bytes with 2 of
  // padding, and a memcmp of the whole array compared that padding too. It holds whatever the
  // heap held, so the check failed whenever an earlier arm left different bytes behind
  // (TestBigSiphon before it: 58 cells "differed", 0 in any field).
  bool same = a.size() == b.size();
  for (size_t i = 0; same && i < a.size(); ++i) {
    same = a[i].element == b[i].element && memcmp(&a[i].mass, &b[i].mass, sizeof(float)) == 0 &&
           memcmp(&a[i].temperature, &b[i].temperature, sizeof(float)) == 0;
  }
  Check(same, "two runs of the same world leave byte-identical grids");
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
// The blueprint itself, shared by the L2 arm and the vanilla contrast below.
void BuildRigReplica(Box* bp) {
  Box& b = *bp;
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
}

// Water in columns x0..x1, every row.
double KgIn(Box* b, int x0, int x1) {
  double m = 0.0;
  for (int x = x0; x <= x1; ++x) {
    for (int y = 1; y < b->H; ++y) {
      if (b->at(x, y).element == kWater) m += b->at(x, y).mass;
    }
  }
  return m;
}

void TestRigReplica(const ElementTable& t) {
  printf("=== hydrotest: the live HYDRO blueprint, under oxygen (sets the rig's caps) ===\n");
  ModeGuard on(1);
  ResetHydroState();
  Box b(50, 26);
  BuildRigReplica(&b);
  auto kg_in = [&](int x0, int x1) { return KgIn(&b, x0, x1); };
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

// Phase H4's arms run the gas half too (Stepper::gas); one disease table for all of them.
const DiseaseTable& H4Diseases() {
  static const DiseaseTable d = MakeDiseases();
  return d;
}

// ---------------------------------------------------------------- the showcase's big siphon
// The Real Water showcase's scenario 3 (the Real Water mod's blueprints/real-water-showcase.yaml,
// "SIPHON", game coordinates): a 10-wide reservoir x 33..42 on a shelf at row 9, 7 rows of water
// (70 t) under oxygen; the tube in at (43,9), up x 44 to the crest (45,16) level with the
// reservoir's surface, down x 46 to the floor row 4; its outlet (47,4) the valve, rock until the rig
// opens it; an empty 14-wide basin x 48..61 on row 4.
// A siphon's crest tension is rho g times the crest's height over the OUTLET'S surface once it
// runs (Bernoulli, frictionless: the velocity head is the drop), not over the reservoir's, so the
// crest's top must stand under ~10.3 m over the basin floor or the column parts at D4: here it
// stands 12 rows over the floor and 11 over the outlet, and the measured tension stays inside the
// floor because the basin's rising surface and the flow's head both take some of it.
// Before the apply drew a run-top face's planned mass from the cells below it
// (sim/hydrostatic.h, StepHydrostatic's H2 apply) the up leg passed at most one cell per substep
// to the crest, the crest emptied in 2 substeps and the tube parted with the reservoir still full.
constexpr int kBsShelf = 9, kBsDepth = 7, kBsResv0 = 33, kBsResv1 = 42, kBsIntake = 43;
constexpr int kBsTop = kBsShelf + kBsDepth;  // the crest row: level with the reservoir's surface
constexpr int kBsUp = 44, kBsCrest = 45, kBsDown = 46, kBsValve = 47, kBsBasin0 = 48, kBsBasin1 = 61;
void BuildBigSiphon(Box* bp) {
  Box& b = *bp;
  Solid(&b);
  Air(&b, kBsResv0, kBsShelf, kBsResv1, 19);
  Water(&b, kBsResv0, kBsShelf, kBsResv1, kBsTop - 1);
  Water(&b, kBsIntake, kBsShelf, kBsIntake, kBsShelf);
  Water(&b, kBsUp, kBsShelf, kBsUp, kBsTop);
  Water(&b, kBsCrest, kBsTop, kBsCrest, kBsTop);
  Water(&b, kBsDown, 4, kBsDown, kBsTop);
  Air(&b, kBsBasin0, 4, kBsBasin1, 19);
}

void DumpBox(Box* b, int y0, int y1, int x0, int x1);
double PocketPa(Box* b, int x0);
double WaterTop(Box* b, int x);
void TestBigSiphon(const ElementTable& t, int mode, int coupling = 0, int gas_step = -1) {
  if (gas_step < 0) gas_step = coupling != 0 ? 1 : 0;
  printf("=== hydrotest: the showcase's big siphon, valve opened at 0 s, mode %d, gas coupling %d, gas step %d ===\n",
         mode, coupling, gas_step);
  ModeGuard g(mode);
  const int32_t saved_coupling = g_tunables.hydro_gas_coupling;
  g_tunables.hydro_gas_coupling = coupling;
  ResetHydroState();
  Box b(kBsBasin1 + 3, 26);
  BuildBigSiphon(&b);
  const double dt = static_cast<double>(g_tunables.substep_seconds);
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen), r0 = KgIn(&b, kBsResv0, kBsResv1);
  const double row_kg = 1000.0 * (kBsResv1 - kBsResv0 + 1);
  b.set(kBsValve, 4, kVacuum, 0.0f, 0.0f);  // the valve opens
  Stepper s;
  if (gas_step != 0) s.gas = &H4Diseases();
  int dry_at = -1, crest_at = -1;
  double min_pc = 0.0, min_resv = r0;
  for (int i = 1; i <= 1500; ++i) {
    s.step(&b, t, nullptr);
    const double resv = KgIn(&b, kBsResv0, kBsResv1);
    min_resv = std::min(min_resv, resv);
    const PhaseEntry& crest = b.at(kBsCrest, kBsTop);
    const double crest_kg = crest.element == kWater ? static_cast<double>(crest.mass) : 0.0;
    if (dry_at < 0 && resv < row_kg * 1.05) dry_at = i;  // drawn down to its last row
    if (crest_at < 0) {
      const HydroState& h = Hydro();
      const size_t pc = b.pad(kBsDown, kBsTop);
      if (pc < h.top_pa.size()) min_pc = std::min(min_pc, static_cast<double>(h.top_pa[pc]));
      if (crest_kg < 1.0) crest_at = i;
    }
    if (i % 25 == 0 && i <= 200) {
      printf("  %4d (%5.1f s): reservoir %7.0f kg, basin %7.0f kg, crest %7.2f kg, breaks %.0f\n", i,
             i * dt, resv, KgIn(&b, kBsBasin0, kBsBasin1), crest_kg, census(ext::kHydroCensusSiphonBreaks));
    }
  }
  const double breaks = census(ext::kHydroCensusSiphonBreaks);
  printf("  reservoir %.0f -> %.0f kg (min %.0f); last row at %d (%.1f s), crest empty at %d (%.1f s); "
         "breaks %.0f; down-leg top min %.0f Pa (floor -%.0f); water %.3f -> %.3f kg, oxygen %.4f -> %.4f kg\n",
         r0, KgIn(&b, kBsResv0, kBsResv1), min_resv, dry_at, dry_at * dt, crest_at, crest_at * dt, breaks,
         min_pc, static_cast<double>(g_tunables.hydro_reference_pa), w0, b.mass_of(kWater), o0,
         b.mass_of(kOxygen));
  if (getenv("H4DUMP")) DumpBox(&b, 3, 10, kBsValve, kBsBasin1 + 1);
  if (coupling != 0) {
    const double pr = PocketPa(&b, (kBsResv0 + kBsResv1) / 2), pb = PocketPa(&b, (kBsBasin0 + kBsBasin1) / 2);
    const double tr = WaterTop(&b, (kBsResv0 + kBsResv1) / 2), tb = WaterTop(&b, (kBsBasin0 + kBsBasin1) / 2);
    printf("  coupling: reservoir pocket %.0f Pa, basin pocket %.0f Pa (dp %.0f Pa = %.3f m of water); "
           "surfaces %.3f m and %.3f m (head %.3f m)\n",
           pr, pb, pb - pr, (pb - pr) / (1000.0 * g_tunables.standard_gravity), tr, tb, tr - tb);
    int vac = 0;
    for (int x = kBsBasin0; x <= kBsBasin1; ++x) {
      for (int y = 4; y <= 19; ++y) vac += b.at(x, y).element == kVacuum ? 1 : 0;
    }
    // (h) siphon against pressure: two sealed rooms, the draining one thinning and the filling
    // one compressing, stop the siphon where their pressure difference holds its head.
    Check(dry_at < 0 && std::fabs((pb - pr) / (1000.0 * g_tunables.standard_gravity) - (tr - tb)) < 0.05,
          "H4: the big siphon between two sealed rooms stops where their pressure difference holds its head");
    Check(breaks == 0.0, "H4: the big siphon's down leg never parts against the sealed rooms (0 breaks)");
    Check(vac == 0, "H4: the sealed basin fills as one pool (no vacuum cell left in it)");
  } else if (mode == 1) {
    Check(dry_at > 0 && dry_at * dt < 60.0, "the big siphon draws its 70 t reservoir to its last row within 60 s");
    Check(crest_at > dry_at, "the big siphon's crest holds water until the reservoir is drawn down");
    Check(breaks == 0.0 && min_pc > -static_cast<double>(g_tunables.hydro_reference_pa),
          "the big siphon's down leg never parts (0 breaks, tension inside the vacuum floor)");
  } else {
    Check(min_resv > r0 - row_kg, "vanilla: the big siphon's reservoir is never drawn down a row");
  }
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05 && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "the big siphon creates and destroys no water and no oxygen");
  g_tunables.hydro_gas_coupling = saved_coupling;
}

// ---------------------------------------------------------------- the showcase canvas under H4
// The Real Water mod's blueprints/real-water-showcase.yaml (BuildRigReplica plus the
// U-tube: shafts x 46 and x 51, y 4..15, 8 rows against 2, channel x 47..50 on row 4), run with
// the gas half stepped and the coupling on. Sealed (as the canvas is): the siphon's reservoir and
// basin, and the U-tube's two shafts, are separate air rooms, and each pair must stop where its
// rooms' pressure difference holds the head between its surfaces. Shared (`shared` 1: the smallest
// galleries that join each pair's air, x 36..40 y 18..19 and x 47..50 y 14..15): one pocket, so
// both level exactly as with coupling off.
// Before a shut-in partial top joined the pocket of the partial top beside it (StepHydrostatic
// 1b, pass 2) the siphon's outlet (40,4) read as its own vacuum the substep StepFlow wet the basin
// cell beside it, drew 2052 kg into itself, and the siphon never ran, sealed or shared.
constexpr float kShowcaseO2Kg = 1.3772f;
void BuildShowcaseCanvas(Box* bp, int shared) {
  Box& b = *bp;
  BuildRigReplica(&b);
  Air(&b, 46, 4, 46, 15);
  Water(&b, 46, 4, 46, 11);
  Air(&b, 51, 4, 51, 15);
  Water(&b, 51, 4, 51, 5);
  Water(&b, 47, 4, 50, 4);
  if (shared) {
    Air(&b, 36, 18, 40, 19);  // over the tube's rock: reservoir and basin air rise to row 19
    Air(&b, 47, 14, 50, 15);  // between the shafts' tops, above where they level (row 9)
  }
  // The canvas's air is one atmosphere (Real Water 0.1.9): 1.3772 kg of oxygen per cell is
  // 101,321 Pa at 283.15 K, the hydrostatic reference, so gas on water adds ~0 to each surface.
  for (int y = 0; y < b.H; ++y) {
    for (int x = 0; x < b.W; ++x) {
      if (b.at(x, y).element == kOxygen) b.at(x, y).mass = kShowcaseO2Kg;
    }
  }
}

void TestShowcaseCoupled(const ElementTable& t, int shared) {
  printf("=== hydrotest: the showcase canvas under H4, %s ===\n",
         shared ? "each pair sharing one air room" : "sealed rooms (the canvas before 0.1.9)");
  ModeGuard g(1);
  const int32_t saved_coupling = g_tunables.hydro_gas_coupling;
  g_tunables.hydro_gas_coupling = 1;
  ResetHydroState();
  Box b(60, 26);
  BuildShowcaseCanvas(&b, shared);
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen);
  Stepper s;
  s.gas = &H4Diseases();
  for (int i = 1; i <= 1500; ++i) s.step(&b, t, nullptr);
  const double rg = 1000.0 * static_cast<double>(g_tunables.standard_gravity);
  double mean = 0.0;
  const double spread = Spread(&b, 10, 29, &mean);
  const double resv = KgIn(&b, 33, 35) / 3000.0, basin = KgIn(&b, 41, 42) / 2000.0;
  const double ul = WaterTop(&b, 46) - 4.0, ur = WaterTop(&b, 51) - 4.0;
  const double sp_dp = (PocketPa(&b, 41) - PocketPa(&b, 34)) / rg;
  const double ut_dp = (PocketPa(&b, 51) - PocketPa(&b, 46)) / rg;
  const double breaks = census(ext::kHydroCensusSiphonBreaks);
  printf("  300 s: sill basins spread %.3f (mean %.3f); siphon reservoir %.3f m, basin %.3f m (head "
         "%.3f m, rooms' dp %.3f m); U-tube %.3f / %.3f m (head %.3f m, dp %.3f m); breaks %.0f; "
         "water %.3f -> %.3f kg, oxygen %.4f -> %.4f kg\n",
         spread, mean, resv, basin, resv - basin, sp_dp, ul, ur, ul - ur, ut_dp, breaks, w0,
         b.mass_of(kWater), o0, b.mass_of(kOxygen));
  Check(spread < 0.05 && std::fabs(mean - 8.35) < 0.05, "H4 showcase: the sill basins level under one room");
  if (shared) {
    Check(std::fabs(resv - 3.6) < 0.05 && std::fabs(basin - 3.6) < 0.05,
          "H4 showcase, shared air: the siphon draws its reservoir down to the basin's level");
    Check(std::fabs(ul - 5.0) < 0.05 && std::fabs(ur - 5.0) < 0.05,
          "H4 showcase, shared air: the U-tube's shafts stand level at 5 m");
  } else {
    Check(basin > 0.5 && std::fabs(sp_dp - (resv - basin)) < 0.05,
          "H4 showcase, sealed: the siphon runs, then stops where its rooms' pressure difference holds its head");
    Check(ul - ur > 0.5 && std::fabs(ut_dp - (ul - ur)) < 0.05,
          "H4 showcase, sealed: the U-tube stops where its shafts' pressure difference holds its head");
  }
  // The rig's R9 and R7 on the same cell, the left basin's floor (11,4): the field reads the
  // column's weight within 1% (the air is the reference, so its gauge term is ~0), and stays
  // under the Liquid Vent's 101,325 Pa rating.
  double column = 0.0;
  for (int y = 4; y < b.H && b.at(11, y).element == kWater; ++y) column += b.at(11, y).mass;
  const double want = column * static_cast<double>(g_tunables.standard_gravity);
  const double floor_pa = static_cast<double>(Hydro().pressure[b.pad(11, 4)]);
  printf("  left basin floor (11,4): field %.0f Pa, column weight %.0f Pa, air pocket %.0f Pa\n", floor_pa,
         want, PocketPa(&b, 11));
  Check(std::fabs(floor_pa - want) <= 0.01 * want && floor_pa < 101325.0,
        "H4 showcase: under one atmosphere the floor reads the column's weight, under the vent's rating (R9, R7)");
  Check(breaks == 0.0, "H4 showcase: the siphon never parts");
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05 && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "H4 showcase: no water and no oxygen is created or destroyed");
  g_tunables.hydro_gas_coupling = saved_coupling;
}

// ================================================================ scenario 3: the 84-wide showcase
// The showcase canvas as the Real Water mod ships it, cell for cell:
//   SILL BASINS  x 10..29, unchanged (BuildRigReplica's).
//   BIG SIPHON   x 33..61, BuildBigSiphon's geometry: reservoir x 33..42 water y 9..15 under air to
//                row 19, intake (43,9), up leg x 44, crest (45,16) level with the reservoir's surface,
//                down leg x 46 y 4..16, valve (47,4) solid until the rig opens it, basin x 48..61.
//                Gallery x 43..47 y 18..19 joins the reservoir's air to the basin's.
//   U-TUBE       shafts x 64 / x 69 (y 4..15), channel x 65..68 at y 4, gallery x 65..68 y 14..15.
//   MANOMETER    channel x 72..75 at y 4, legs x 72 / x 75 water y 5..10; sealed pocket over the
//                left leg (72, 11..14) at kS3PocketO2Kg; the right leg open to one atmosphere up to
//                row 19, with a room x 76..77 y 15..19.
// Every other open cell is oxygen at one atmosphere (kShowcaseO2Kg).
constexpr int kS3W = 84, kS3H = 26;
constexpr int kS3UtL = 64, kS3UtR = 69, kS3MnL = 72, kS3MnR = 75;
// The pocket's fill, pinned here for a 3.0 m gap at rest.
constexpr float kS3PocketO2Kg = 2.61f;
void BuildScenario3Canvas(Box* bp, float pocket_kg) {
  Box& b = *bp;
  BuildBigSiphon(&b);  // Solid, then the big siphon at x 33..61
  Air(&b, 43, 18, 47, 19);
  Air(&b, 10, 4, 29, 19);
  Water(&b, 10, 4, 17, 13);
  Water(&b, 21, 4, 29, 5);
  for (int x = 18; x <= 20; ++x) {
    for (int y = 4; y <= 6; ++y) b.set(x, y, kGranite, 1840.0f, 283.15f);
  }
  Air(&b, kS3UtL, 4, kS3UtL, 15);
  Water(&b, kS3UtL, 4, kS3UtL, 11);
  Air(&b, kS3UtR, 4, kS3UtR, 15);
  Water(&b, kS3UtR, 4, kS3UtR, 5);
  Water(&b, kS3UtL + 1, 4, kS3UtR - 1, 4);
  Air(&b, kS3UtL + 1, 14, kS3UtR - 1, 15);
  Water(&b, kS3MnL, 4, kS3MnR, 4);
  Water(&b, kS3MnL, 5, kS3MnL, 10);
  Water(&b, kS3MnR, 5, kS3MnR, 10);
  Air(&b, kS3MnR, 11, kS3MnR, 19);
  Air(&b, kS3MnR + 1, 15, kS3MnR + 2, 19);
  for (int y = 0; y < b.H; ++y) {
    for (int x = 0; x < b.W; ++x) {
      PhaseEntry& e = b.at(x, y);
      if (e.element == kOxygen) e.mass = kShowcaseO2Kg;
      if (e.element == kWater) e.temperature = 283.15f;
    }
  }
  for (int y = 11; y <= 14; ++y) b.set(kS3MnL, y, kOxygen, pocket_kg, 283.15f);
}

// The rig's schedule on the 84-wide canvas: the marks at 30 s (sill), 60 s (U-tube), 75 s
// (manometer), the valve opened at 75 s and the siphon read at 135 s. mode 1 = L2, mode 0 =
// vanilla; coupling = HydroGasCoupling. These are the numbers the rig's checks are cut from.
void TestScenario3(const ElementTable& t, int mode, int coupling) {
  printf("=== hydrotest: scenario 3, the 84-wide showcase canvas on the rig's schedule, mode %d, gas coupling %d ===\n",
         mode, coupling);
  ModeGuard g(mode);
  const int32_t saved_coupling = g_tunables.hydro_gas_coupling;
  g_tunables.hydro_gas_coupling = coupling;
  ResetHydroState();
  Box b(kS3W, kS3H);
  BuildScenario3Canvas(&b, kS3PocketO2Kg);
  const double dt = static_cast<double>(g_tunables.substep_seconds);
  const double rg = 1000.0 * static_cast<double>(g_tunables.standard_gravity);
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen), r0 = KgIn(&b, kBsResv0, kBsResv1);
  const double row_kg = 1000.0 * (kBsResv1 - kBsResv0 + 1);
  const int open_at = static_cast<int>(75.0 / dt + 0.5), read_at = static_cast<int>(135.0 / dt + 0.5);
  Stepper s;
  if (mode != 0) s.gas = &H4Diseases();
  double spread30 = 0.0, mean30 = 0.0, ul60 = 0.0, ur60 = 0.0, gap75 = 0.0, want75 = 0.0;
  double resv135 = 0.0, basin135 = 0.0, crest135 = 0.0, feet_l = 0.0, feet_r = 0.0;
  float heaviest30 = 0.0f;
  int dry_at = -1, crest_at = -1, gap_at = -1;
  bool top_wet[12] = {};
  int top_flips[12] = {};
  double top_heaviest = 0.0;
  const int end_at = getenv("S3END") ? std::max(read_at, atoi(getenv("S3END"))) : read_at;
  for (int i = 1; i <= end_at; ++i) {
    if (i == open_at) b.set(kBsValve, 4, kVacuum, 0.0f, 0.0f);  // the rig opens the valve
    s.step(&b, t, nullptr);
    if (getenv("S3D0") && i - open_at >= atoi(getenv("S3D0")) && i - open_at <= atoi(getenv("S3D1"))) {
      printf("  -- %d after the valve\n", i - open_at);
      DumpBox(&b, 8, 17, 40, 47);
      const HydroState& hs = Hydro();
      auto sp = [&](int x, int y) {
        const size_t c = b.pad(x, y);
        return c < hs.surf_pa.size() ? static_cast<double>(hs.surf_pa[c]) : -1e9;
      };
      auto pr = [&](int x, int y) {
        const size_t c = b.pad(x, y);
        return c < hs.pressure.size() ? static_cast<double>(hs.pressure[c]) : -1e9;
      };
      printf("     surf_pa cap(44,16) %.0f resv(42,9) %.0f basin(50,9) %.0f; p foot(44,9) %.0f crest(45,16) %.0f cap %.0f; pockets %.0f\n",
             sp(44, 16), sp(42, 9), sp(50, 9), pr(44, 9), pr(45, 16), pr(44, 16), census(ext::kHydroCensusPockets));
    }
    if (getenv("S3CREST") && i >= open_at - 5 && i - open_at <= atoi(getenv("S3CREST"))) {
      printf("  CREST %4d", i - open_at);
      for (int y = 17; y >= 13; --y)
        for (int x = 44; x <= 46; ++x)
          printf(" %d,%d=%s%.1f", x, y, b.at(x, y).element == kWater ? "" : "g", b.at(x, y).mass);
      printf("\n");
    }
    const double gap = WaterTop(&b, kS3MnR) - WaterTop(&b, kS3MnL);
    if (gap_at < 0 && std::fabs(gap - 3.0) < 0.05) gap_at = i;
    if (i == 150) {
      spread30 = Spread(&b, 10, 29, &mean30);
      for (int x = 10; x <= 17; ++x) heaviest30 = std::max(heaviest30, b.at(x, 4).mass);
    }
    if (i == 300) {
      ul60 = WaterTop(&b, kS3UtL) - 4.0;
      ur60 = WaterTop(&b, kS3UtR) - 4.0;
    }
    if (i == open_at - 1) {
      gap75 = gap;
      want75 = (PocketPa(&b, kS3MnL) - PocketPa(&b, kS3MnR)) / rg;
      if (mode != 0) {
        feet_l = static_cast<double>(Hydro().pressure[b.pad(kS3MnL, 4)]);
        feet_r = static_cast<double>(Hydro().pressure[b.pad(kS3MnR, 4)]);
      }
    }
    if (i >= open_at) {
      // The tube's top (legs and crest, rows 13..16): how often each cell turns between water
      // and gas, and the heaviest it gets, over the siphon's 60 s (an oscillation at the
      // top of the siphon is what this watches for).
      for (int y = 13; y <= 16; ++y) {
        for (int x = 44; x <= 46; ++x) {
          const PhaseEntry& e = b.at(x, y);
          if (e.element == kGranite) continue;
          const bool wet = e.element == kWater && e.mass > 0.0f;
          const int k = (y - 13) * 3 + (x - 44);
          if (i > open_at && wet != top_wet[k]) ++top_flips[k];
          top_wet[k] = wet;
          if (wet) top_heaviest = std::max(top_heaviest, static_cast<double>(e.mass));
        }
      }
      const double resv = KgIn(&b, kBsResv0, kBsResv1);
      const PhaseEntry& cr = b.at(kBsCrest, kBsTop);
      const double crest_kg = cr.element == kWater ? static_cast<double>(cr.mass) : 0.0;
      if (dry_at < 0 && resv < row_kg * 1.05) dry_at = i - open_at;
      if (crest_at < 0 && crest_kg < 1.0) crest_at = i - open_at;
      if (i == read_at) {
        resv135 = resv;
        basin135 = KgIn(&b, kBsBasin0, kBsBasin1);
        crest135 = crest_kg;
      }
    }
    if (i % 75 == 0) {
      printf("  %5.1f s: sill spread %.3f; U-tube %.3f / %.3f m; manometer %.3f / %.3f m (gap %.3f); "
             "reservoir %.0f kg, basin %.0f kg\n",
             i * dt, Spread(&b, 10, 29, &mean30), WaterTop(&b, kS3UtL) - 4.0, WaterTop(&b, kS3UtR) - 4.0,
             WaterTop(&b, kS3MnL) - 4.0, WaterTop(&b, kS3MnR) - 4.0, gap, KgIn(&b, kBsResv0, kBsResv1),
             KgIn(&b, kBsBasin0, kBsBasin1));
    }
  }
  Spread(&b, 10, 29, &mean30);
  const double breaks = mode != 0 ? census(ext::kHydroCensusSiphonBreaks) : 0.0;
  printf("  30 s: sill spread %.3f, left floor heaviest %.2f kg; 60 s: U-tube %.3f / %.3f m; 75 s: manometer gap "
         "%.3f m (want %.3f m, at 3 m from %d = %.1f s); valve at 75 s: last row after %d (%.1f s), crest empty "
         "after %d (%.1f s); 135 s: reservoir %.0f -> %.0f kg (row %.3f), basin %.0f kg, crest %.2f kg; breaks %.0f; "
         "water %.3f -> %.3f kg, oxygen %.4f -> %.4f kg\n",
         spread30, static_cast<double>(heaviest30), ul60, ur60, gap75, want75, gap_at, gap_at * dt, dry_at,
         dry_at * dt, crest_at, crest_at * dt, r0, resv135, kBsShelf + resv135 / row_kg, basin135, crest135,
         breaks, w0, b.mass_of(kWater), o0, b.mass_of(kOxygen));
  if (mode != 0) {
    Check(spread30 < 0.05, "scenario 3, L2: the sill basins stand level by 30 s (R1)");
    Check(heaviest30 <= 1000.0f + 0.01f, "scenario 3, L2: no floor cell is packed past maxMass (R2)");
    Check(std::fabs(ul60 - 5.0) < 0.05 && std::fabs(ur60 - 5.0) < 0.05,
          "scenario 3, L2: the U-tube's shafts stand at 5 m by 60 s (R3)");
    printf("  manometer feet (72,4) %.0f Pa, (75,4) %.0f Pa\n", feet_l, feet_r);
    Check(std::fabs(feet_l - feet_r) <= 0.01 * std::fabs(feet_r) + 1.0,
          "scenario 3, L2: the manometer's channel is one pressure at both feet (R4)");
    if (coupling != 0) {
      Check(std::fabs(gap75 - want75) < 0.05 && std::fabs(gap75 - 3.0) < 0.05,
            "scenario 3, H4: the manometer's legs stand 3 m apart, the pocket's pressure over rho g (R4)");
    } else {
      Check(std::fabs(gap75) < 0.05, "scenario 3, gas on water off: the manometer's legs stay level (D1)");
    }
    Check(dry_at >= 0 && crest_at >= dry_at && crest_at * dt * 2.0 <= 60.0,
          "scenario 3, L2: the siphon draws its reservoir to its last row, then the crest empties, "
          "both within half the 60 s window (R5)");
    Check(breaks == 0.0, "scenario 3, L2: the siphon breaks by draining, never by tension (R6)");
    const int most_flips = *std::max_element(top_flips, top_flips + 12);
    printf("  tube top rows 13..16 after the valve: most turns of one cell %d, heaviest %.1f kg\n", most_flips,
           top_heaviest);
    Check(most_flips <= 6 && top_heaviest <= 1001.0,
          "scenario 3, L2: the siphon's top breaks once and settles: no cell turns water/gas over 6 times or "
          "packs past 1001 kg");
  } else {
    Check(spread30 > 1.0, "scenario 3, vanilla: at 30 s the sill basins still stand over 1 m apart (V1)");
    Check(heaviest30 > 1010.0f, "scenario 3, vanilla: at 30 s the floor is packed past 1010 kg (V2)");
    Check(ul60 - ur60 > 2.0, "scenario 3, vanilla: at 60 s the U-tube's shafts still stand over 2 m apart (V3)");
    Check(std::fabs(gap75) < 0.05, "scenario 3, vanilla: the manometer's legs stay level (V4)");
    Check(crest135 < 1.0 && resv135 >= r0 - 50.0,
          "scenario 3, vanilla: the crest empties and the reservoir is not drawn down (V5)");
  }
  Check(std::fabs(b.mass_of(kWater) - w0) < (mode != 0 ? 0.05 : 0.5) && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "scenario 3: no water and no oxygen is created or destroyed");
  g_tunables.hydro_gas_coupling = saved_coupling;
}

// ================================================================ phase H4: gas on liquid surfaces
// `HydroGasCoupling` 1:
// a FREE surface feels the gas in the cell directly above it, gauge against `HydroReferencePa`.
struct CouplingGuard {
  int32_t saved = g_tunables.hydro_gas_coupling;
  explicit CouplingGuard(int on) { g_tunables.hydro_gas_coupling = on; }
  ~CouplingGuard() { g_tunables.hydro_gas_coupling = saved; }
};
// Absolute pressure of one plain gas cell, the kernel's own reading.
double GasPa(Box* b, int x, int y) {
  const PhaseEntry& e = b->at(x, y);
  if (e.element != kOxygen || !(e.mass > 0.0f)) return 0.0;
  return static_cast<double>(gas::PressureFromMoles(e.mass * gas::kGramsPerKilogram / 31.9988f,
                                                     e.temperature, g_tunables.cell_volume_m3,
                                                     g_tunables.gas_constant_r));
}
// The top of the water in column x, in metres over row 0 (its cells' volume stacked on the
// lowest water row).
double WaterTop(Box* b, int x) {
  int y0 = -1;
  double v = 0.0;
  for (int y = 0; y < b->H; ++y) {
    if (b->at(x, y).element == kWater) {
      if (y0 < 0) y0 = y;
      v += b->at(x, y).mass / 1000.0;
    }
  }
  return y0 < 0 ? -1.0 : static_cast<double>(y0) + v;
}
// The absolute pressure of the gas pocket over column x's water, read independently of the
// kernel: flood the gas and vacuum cells connected to the cell over its top water cell, ideal gas
// over all of them plus the empty part of every partial top water cell under the pocket.
double PocketPa(Box* b, int x0) {
  int top = -1;
  for (int y = 0; y < b->H; ++y) {
    if (b->at(x0, y).element == kWater) top = y;
  }
  if (top < 0 || top + 1 >= b->H) return 0.0;
  auto open = [&](int x, int y) {
    const uint16_t el = b->at(x, y).element;
    return el == kOxygen || el == kVacuum;
  };
  if (!open(x0, top + 1)) return 0.0;  // a partial top under the cap: its own vacuum
  std::vector<uint8_t> seen(static_cast<size_t>(b->W * b->H), 0);
  std::vector<std::pair<int, int>> q{{x0, top + 1}};
  seen[static_cast<size_t>(x0 + (top + 1) * b->W)] = 1;
  double pa = 0.0, cells = 0.0;
  for (size_t i = 0; i < q.size(); ++i) {
    const int x = q[i].first, y = q[i].second;
    pa += GasPa(b, x, y);
    cells += 1.0;
    // a partial water cell under this pocket cell adds its empty part
    if (y > 0 && b->at(x, y - 1).element == kWater) cells += std::max(0.0, 1.0 - b->at(x, y - 1).mass / 1000.0);
    const int nb[4][2] = {{x, y + 1}, {x - 1, y}, {x + 1, y}, {x, y - 1}};
    for (const auto& n : nb) {
      if (n[0] < 0 || n[0] >= b->W || n[1] < 0 || n[1] >= b->H) continue;
      uint8_t& sv = seen[static_cast<size_t>(n[0] + n[1] * b->W)];
      if (sv || !open(n[0], n[1])) continue;
      sv = 1;
      q.push_back({n[0], n[1]});
    }
  }
  return cells > 0.0 ? pa / cells : 0.0;
}

// Debug map: one row per game row, top first; w<kg/100>, o<kg*10>, # granite, . vacuum.
void DumpBox(Box* b, int y0, int y1, int x0, int x1) {
  for (int y = y1; y >= y0; --y) {
    printf("   %2d ", y);
    for (int x = x0; x <= x1; ++x) {
      const PhaseEntry& e = b->at(x, y);
      if (e.element == kGranite) printf("   ####");
      else if (e.element == kWater) printf(" w%5.0f", static_cast<double>(e.mass));
      else if (e.element == kOxygen) printf(" o%5.2f", static_cast<double>(e.mass));
      else if (e.element == kVacuum) printf("   ....");
      else printf("  ?%3d ", e.element);
    }
    printf("\n");
  }
}
// (f) BAROMETER. A 20-cell tube x 3, closed at the top and walled from the room, full of water,
// its foot open into a basin x 4..12 holding 3 rows under air (x 5..12). The column cannot hang 20 m: its top goes below the
// D4 floor, breaks, and the water drops until the vacuum over it and the air over the basin
// stand at the column's head, (p_air - 0) / (rho g). Without H4 every free surface reads 0 and
// the column falls to the basin's level.
void TestBarometer(const ElementTable& t, int coupling) {
  printf("=== hydrotest: H4 barometer, coupling %d ===\n", coupling);
  ModeGuard g(1);
  CouplingGuard c(coupling);
  ResetHydroState();
  Box b(15, 26);
  Solid(&b);
  Water(&b, 3, 1, 3, 20);
  Air(&b, 5, 4, 12, 24);  // x 4 stays granite over row 3: the tube's wall
  Water(&b, 4, 1, 12, 3);
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen);
  Stepper s;
  s.gas = &H4Diseases();
  for (int i = 1; i <= 1500; ++i) {
    s.step(&b, t, nullptr);
    if (i % 250 == 0) {
      printf("  %4d: column top %.3f m, basin top %.3f m, breaks %.0f\n", i, WaterTop(&b, 3),
             WaterTop(&b, 8), census(ext::kHydroCensusSiphonBreaks));
    }
  }
  const double col = WaterTop(&b, 3), basin = WaterTop(&b, 8);
  const double pa = PocketPa(&b, 8);
  const double want = pa / (1000.0 * static_cast<double>(g_tunables.standard_gravity));
  if (getenv("H4DUMP")) DumpBox(&b, 0, 22, 2, 13);
  printf("  column %.3f m over basin %.3f m: head %.3f m; air over the basin %.0f Pa, want %.3f m; "
         "water %.3f -> %.3f, oxygen %.4f -> %.4f\n",
         col, basin, col - basin, pa, want, w0, b.mass_of(kWater), o0, b.mass_of(kOxygen));
  if (coupling != 0) {
    Check(std::fabs((col - basin) - want) < 0.05,
          "H4 barometer: the column stands at the air pocket's pressure over rho g, under vacuum");
  } else {
    Check(std::fabs(col - basin) < 0.05, "D1 (coupling off): the barometer's column falls to the basin");
  }
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05 && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "the barometer creates and destroys no water and no oxygen");
}

// (c)+(d) GAS MANOMETER. A U-tube: legs x 3 and x 8 joined along row 1, water to row 10 in both.
// The left leg is capped at row 10 + `pocket` + 1 with `pocket` cells of oxygen at twice the
// right leg's mass; the right leg is open to 12 cells of air. The legs settle where the head
// between them equals the pressure difference between the two gases, each read where it sits.
void TestManometer(const ElementTable& t, int coupling, int pocket) {
  printf("=== hydrotest: H4 gas manometer, coupling %d, %d-cell pocket ===\n", coupling, pocket);
  ModeGuard g(1);
  CouplingGuard c(coupling);
  ResetHydroState();
  Box b(12, 26);
  Solid(&b);
  Water(&b, 3, 1, 8, 1);
  Water(&b, 3, 2, 3, 10);
  Water(&b, 8, 2, 8, 10);
  for (int y = 11; y <= 10 + pocket; ++y) b.set(3, y, kOxygen, 3.6f, 283.15f);
  Air(&b, 8, 11, 8, 24);
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen);
  Stepper s;
  s.gas = &H4Diseases();
  double prev = WaterTop(&b, 3);
  int reversals = 0, last_dir = 0;
  for (int i = 1; i <= 1500; ++i) {
    s.step(&b, t, nullptr);
    const double now = WaterTop(&b, 3);
    const int dir = now > prev + 1e-3 ? 1 : (now < prev - 1e-3 ? -1 : 0);
    if (dir != 0 && last_dir != 0 && dir != last_dir) ++reversals;
    if (dir != 0) last_dir = dir;
    prev = now;
    if (i % 250 == 0) {
      printf("  %4d: left %.3f m (gas %.0f Pa), right %.3f m (gas %.0f Pa)\n", i, now,
             PocketPa(&b, 3), WaterTop(&b, 8), PocketPa(&b, 8));
    }
  }
  const double l = WaterTop(&b, 3), r = WaterTop(&b, 8);
  const double pl = PocketPa(&b, 3), pr = PocketPa(&b, 8);
  const double want = (pl - pr) / (1000.0 * static_cast<double>(g_tunables.standard_gravity));
  if (getenv("H4DUMP")) DumpBox(&b, 0, 25, 2, 9);
  printf("  right - left %.3f m, want (p_left - p_right) / rho g = %.3f m; reversals %d; "
         "water %.3f -> %.3f, oxygen %.4f -> %.4f\n",
         r - l, want, reversals, w0, b.mass_of(kWater), o0, b.mass_of(kOxygen));
  if (coupling != 0) {
    Check(std::fabs((r - l) - want) < 0.05,
          "H4 manometer: the legs stand at the two pockets' pressure difference over rho g");
    Check(reversals == 0, "H4 manometer: the gas spring is implicit, the legs never ring");
  } else {
    Check(std::fabs(r - l) < 0.01, "D1 (coupling off): the manometer's legs stay level");
  }
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05 && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "the manometer creates and destroys no water and no oxygen");
}

// (g) AIRLOCK. A 2-cell-deep U-bend: legs x 3 and x 6, joined along row 1, water to row 3; air over
// the left leg, vacuum over the right. With H4 the air pushes the lock toward the vacuum until it
// reaches the bend; there it bubbles through into the vacuum leg (hydrostatic.h 1b pass 4 + 4c),
// and the lock reseals as a manometer: the legs stand at the two pockets' pressure difference.
// Before the bubble step the air could never cross and the check was "vacuum leg 4 m over".
void TestAirlock(const ElementTable& t, int coupling) {
  printf("=== hydrotest: H4 liquid airlock to vacuum, coupling %d ===\n", coupling);
  ModeGuard g(1);
  CouplingGuard c(coupling);
  ResetHydroState();
  Box b(10, 26);
  Solid(&b);
  Water(&b, 3, 1, 6, 1);
  Water(&b, 3, 2, 3, 3);
  Water(&b, 6, 2, 6, 3);
  Air(&b, 3, 4, 3, 20);
  Carve(&b, 6, 4, 6, 20);
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen);
  Stepper s;
  s.gas = &H4Diseases();
  double al700 = 0.0, vl700 = 0.0;
  for (int i = 1; i <= 750; ++i) {
    s.step(&b, t, nullptr);
    if (i == 700) {
      al700 = WaterTop(&b, 3);
      vl700 = WaterTop(&b, 6);
    }
    if (getenv("ALDBG") && (i % 25 == 0 || i < 40))
      printf("   %4d: air leg %.3f m, vacuum leg %.3f m, gas over the vacuum leg %.3f kg, pockets %.0f Pa / %.0f Pa\n", i,
             WaterTop(&b, 3), WaterTop(&b, 6), [&] { double m = 0.0; for (int y = 1; y < b.H; ++y) if (b.at(6, y).element == kOxygen) m += b.at(6, y).mass; return m; }(), PocketPa(&b, 3), PocketPa(&b, 6));
  }
  const double al = WaterTop(&b, 3), vl = WaterTop(&b, 6);
  printf("  air leg top %.3f m, vacuum leg top %.3f m; water %.3f -> %.3f, oxygen %.4f -> %.4f\n",
         al, vl, w0, b.mass_of(kWater), o0, b.mass_of(kOxygen));
  if (coupling != 0) {
    double o2_right = 0.0;
    for (int y = 1; y < b.H; ++y)
      if (b.at(6, y).element == kOxygen) o2_right += b.at(6, y).mass;
    const double head = (PocketPa(&b, 3) - PocketPa(&b, 6)) /
                        (1000.0 * static_cast<double>(g_tunables.standard_gravity));
    printf("  gas over the vacuum leg %.3f kg; pockets %.0f / %.0f Pa, head %.3f m against legs %.3f m\n",
           o2_right, PocketPa(&b, 3), PocketPa(&b, 6), head, vl - al);
    Check(o2_right > 1.0 && al >= 2.0 && vl > al,
          "H4 airlock: the air pushes the lock to the bend, bubbles through to the vacuum leg, and the lock reseals");
    Check(std::fabs(head - (vl - al)) < 0.05 && std::fabs(al - al700) < 0.01 && std::fabs(vl - vl700) < 0.01,
          "H4 airlock: resealed, the legs stand at the pockets' pressure difference over rho g, at rest");
  } else {
    Check(std::fabs(vl - al) < 0.01, "D1 (coupling off): the airlock's legs stay level");
  }
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05 && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "the airlock creates and destroys no water and no oxygen");
}

// (e) JITTER. A 20-wide, 5-deep pool under one room of air, left 600 s.
void TestPoolUnderAir(const ElementTable& t, int coupling) {
  printf("=== hydrotest: H4 pool at rest under air, coupling %d ===\n", coupling);
  ModeGuard g(1);
  CouplingGuard c(coupling);
  ResetHydroState();
  Box b(24, 16);
  Solid(&b);
  Water(&b, 2, 1, 21, 5);
  Air(&b, 2, 6, 21, 14);
  const double w0 = b.mass_of(kWater), o0 = b.mass_of(kOxygen);
  Stepper s;
  s.gas = &H4Diseases();
  double worst = 0.0;
  for (int i = 1; i <= 3000; ++i) {
    s.step(&b, t, nullptr);
    double lo = 1e9, hi = -1e9;
    for (int x = 2; x <= 21; ++x) {
      lo = std::min(lo, WaterTop(&b, x));
      hi = std::max(hi, WaterTop(&b, x));
    }
    worst = std::max(worst, hi - lo);
  }
  printf("  worst surface spread %.4f m; water %.3f -> %.3f, oxygen %.4f -> %.4f\n", worst, w0,
         b.mass_of(kWater), o0, b.mass_of(kOxygen));
  Check(worst < 0.01, "a pool at rest under one room of air stays flat (no gas jitter)");
  Check(std::fabs(b.mass_of(kWater) - w0) < 0.05 && std::fabs(b.mass_of(kOxygen) - o0) < 1e-3,
        "the pool creates and destroys no water and no oxygen");
}

}  // namespace

// ---------------------------------------------------------------- the same blueprint, vanilla
// The Real Water showcase (the Real Water mod's blueprints/real-water-showcase.yaml = this
// blueprint plus the U-tube above) films the same cells twice, mode off and mode on, side by
// side, and checks each take at fixed world times: 30 s the sill basins, 60 s the U-tube, 75 s
// the siphon. This arm is the vanilla take's prediction at those times, on the same cells with
// `HydrostaticsEnabled` 0, and the L2 U-tube's levelling time (the L2 sill and siphon times are
// TestRigReplica's). The rig's vanilla thresholds are these checks'.
void TestRigReplicaVanilla(const ElementTable& t) {
  printf("=== hydrotest: the live HYDRO blueprint and a U-tube with the mode OFF (vanilla) ===\n");
  const double dt = static_cast<double>(g_tunables.substep_seconds);
  {
    ModeGuard off(0);
    ResetHydroState();
    Box b(50, 26);
    BuildRigReplica(&b);
    const double w0 = b.mass_of(kWater), r0 = KgIn(&b, 33, 35);
    Stepper s;
    double spread30 = 0.0, crest75 = 1e9, reservoir75 = 0.0;
    float heaviest30 = 0.0f;
    for (int i = 1; i <= 1500; ++i) {
      s.step(&b, t, nullptr);
      double mean = 0.0;
      const double spread = Spread(&b, 10, 29, &mean);
      float left_max = 0.0f;
      for (int x = 10; x <= 17; ++x) {
        for (int y = 4; y <= 13; ++y) {
          if (b.at(x, y).element == kWater) left_max = std::max(left_max, b.at(x, y).mass);
        }
      }
      const PhaseEntry& crest = b.at(38, 14);
      const double crest_kg = crest.element == kWater ? static_cast<double>(crest.mass) : 0.0;
      if (i == 150) {
        spread30 = spread;
        heaviest30 = left_max;
      }
      if (i == 375) {
        crest75 = crest_kg;
        reservoir75 = KgIn(&b, 33, 35);
      }
      if (i % 150 == 0) {
        printf("  vanilla %4d substeps (%5.1f s): basins spread %.3f m mean %.3f (L2 8.35), left "
               "heaviest %.2f kg; reservoir %.0f kg (row %.3f), basin %.0f kg (row %.3f); crest "
               "%.2f kg; water %.3f kg\n",
               i, i * dt, spread, mean, static_cast<double>(left_max), KgIn(&b, 33, 35),
               4.0 + KgIn(&b, 33, 35) / 3000.0, KgIn(&b, 41, 42), 4.0 + KgIn(&b, 41, 42) / 2000.0,
               crest_kg, b.mass_of(kWater));
      }
    }
    printf("  vanilla end: reservoir %.0f -> %.0f kg, water %.3f -> %.3f kg\n", r0,
           KgIn(&b, 33, 35), w0, b.mass_of(kWater));
    Check(spread30 > 1.0, "vanilla: at 30 s the sill basins still stand over 1 m apart");
    Check(heaviest30 > 1010.0f, "vanilla: at 30 s the left basin's floor is packed past 1010 kg");
    Check(crest75 < 1.0 && reservoir75 >= r0,
          "vanilla: by 75 s the siphon's crest is empty and its reservoir is not drawn down");
    Check(std::fabs(b.mass_of(kWater) - w0) < 0.5, "vanilla: no water is created or destroyed");
  }
  {
    ModeGuard off(0);
    ResetHydroState();
    Box u(8, 14);
    BuildUTube(&u);
    Stepper su;
    double apart60 = 0.0;
    for (int i = 1; i <= 1500; ++i) {
      su.step(&u, t, nullptr);
      if (i == 300) apart60 = u.surface(1) - u.surface(6);
      if (i % 300 == 0) {
        printf("  vanilla U-tube %4d substeps: shafts %.3f / %.3f m (L2 5 / 5), heaviest %.2f kg\n",
               i, u.surface(1), u.surface(6), static_cast<double>(u.max_mass_of(kWater)));
      }
    }
    Check(apart60 > 2.0, "vanilla: at 60 s the U-tube's shafts still stand over 2 m apart");
  }
  {
    ModeGuard on(1);
    ResetHydroState();
    Box l(8, 14);
    BuildUTube(&l);
    Stepper sl;
    int level_at = -1;
    for (int i = 1; i <= 600 && level_at < 0; ++i) {
      sl.step(&l, t, nullptr);
      if (std::fabs(l.surface(1) - 5.0) < 0.05 && std::fabs(l.surface(6) - 5.0) < 0.05) level_at = i;
    }
    printf("  L2 U-tube level (5 cm) at %d substeps (%.1f s)\n", level_at, level_at * dt);
    Check(level_at > 0 && level_at * dt < 30.0, "L2: the U-tube's shafts level within 30 s");
  }
}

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
  TestRigReplicaVanilla(table);
  TestBigSiphon(table, 1);
  TestBigSiphon(table, 0);
  TestBigSiphon(table, 1, 1);
  TestBigSiphon(table, 1, 0, 1);  // the gas half stepped too, coupling off: the same siphon
  TestShowcaseCoupled(table, 0);
  TestShowcaseCoupled(table, 1);
  TestScenario3(table, 1, 1);
  TestScenario3(table, 1, 0);
  TestScenario3(table, 0, 0);
  for (int c = 0; c <= 1; ++c) {
    TestBarometer(table, c);
    TestManometer(table, c, 4);
    TestManometer(table, c, 1);
    TestAirlock(table, c);
    TestPoolUnderAir(table, c);
  }
  TestSealed(table);
  TestDeterminism(table, diseases);
  printf("\n%s\n", g_fail_count == 0 ? "done: all PASS" : "done: FAILURES PRESENT");
  const bool goldens_ok = goldens::CheckCount(goldens_path, "hydrotest.checks", g_check_count,
                                              record_goldens, noncanonical);
  return (g_fail_count == 0 && goldens_ok) ? 0 : 1;
}
