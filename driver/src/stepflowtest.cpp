// STEPFLOW KEEP-INFLOW -- the offline suite for `FlowKeepInflow` in `StepFlow`'s spawn branch.
//
// The finding (live, a fire-dousing test): Klei's spawn branch hands a liquid
// cell to the game as a falling particle priced at its START mass, then clears the live cell to
// vacuum. Whatever a neighbour poured into that cell earlier in the same sweep is
// in the live cell and in neither the particle nor the grid afterwards: deleted. The ledger
// charges it to `unstable`, so it is booked, but it is still gone.
//
// Links the real kernel on a synthetic table, as hydrotest does, with a NON-headless world and a
// falling list, so the spawn branch really hands the particle over (a headless sim never accepts
// one, which is why diffsim and vftest's headless worlds cannot see this branch at all).
//
// The shape, one row of two waters over a floor:
//
//     G  L  W  .  G        L: water, 900 kg at 350 K, 1000 germs, over B (water, 900 kg). L
//     G  B  .  G  G           spreads right into W before W's turn (the sweep runs left to right),
//     G  G  G  G  G           and because L stands on liquid, not on a solid, Klei's mover writes
//                             that share into W's LIVE cell rather than handing it over as its own
//                             falling particle (`fall_sideways` needs a solid under the source).
//                          W: water, 100 kg at 300 K, 500 germs. Below it is vacuum at the start
//                             of the substep and the cell below-right is granite, so the
//                             permeability probes send it down the spawn branch on its own turn,
//                             after L's inflow landed. That is the live finding's shape: water spreading
//                             over water at the lip of a drop.
//
// Mode 0 must lose L's inflow (the defect, reproduced). Mode 1 must hand over the SAME particle,
// bit for bit, keep the inflow in W at the temperature that closes the energy, keep the germs, and
// book exactly what left. A cell with no inflow must run Klei's branch in both modes.
//
// Exit code 0 on all PASS and a matching `stepflowtest.checks` in GOLDENS.txt.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <vector>

#include "goldens.h"

#include "../../abi/sim_abi_ext.h"
#include "../../sim/physics.h"
#include "../../sim/world.h"

using namespace oni_sim;

namespace {

long g_check_count = 0;
int g_fail_count = 0;

void Check(bool cond, const char* what) {
  ++g_check_count;
  printf("  %s: %s\n", cond ? "PASS" : "FAIL", what);
  if (!cond) ++g_fail_count;
}

constexpr uint16_t kVacuum = 0;
constexpr uint16_t kWater = 1;
constexpr uint16_t kGranite = 2;

// Water carries Klei's flow numbers (hydrotest's row); highTemp/lowTemp put 300-350 K well
// inside the falling-liquid temperature window, or `SpawnFallingLiquid` refuses the particle.
ElementTable MakeTable() {
  std::vector<Element> els(3);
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
  els[kWater].lowTemp = 273.15f;
  els[kWater].highTemp = 372.15f;
  els[kGranite].id = 2;
  els[kGranite].state = kStateSolid;
  els[kGranite].maxMass = 1840.0f;
  els[kGranite].specificHeatCapacity = 0.79f;
  els[kGranite].molarMass = 0.05f;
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

// One disease, index 0, all zero rates: germs here only ride.
DiseaseTable MakeDiseases() {
  std::vector<uint8_t> blob(8192, 0);
  const int32_t disease_count = 1, element_count = 3, name_len = 0, hash = 12345;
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
  Box(int width, int height) : W(width), H(height) {
    w.Allocate(width, height);
    w.SetHeadlessForTest(false);
  }
  PhaseEntry& at(int x, int y) { return w.Phase(w.Padded(static_cast<size_t>(x + y * W))); }
  size_t pad(int x, int y) const { return w.Padded(static_cast<size_t>(x + y * W)); }
  void set(int x, int y, uint16_t el, float kg, float t) {
    PhaseEntry& e = at(x, y);
    e.element = el;
    e.mass = kg;
    e.temperature = t;
  }
  void germs_at(int x, int y, int32_t n) {
    const size_t c = pad(x, y);
    w.MutableDiseaseIdx(c) = 0;
    w.MutableDisease(c).count = n;
    w.MutableDisease(c).diseaseHash = 12345;
  }
  double water_kg() {
    double m = 0.0;
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        if (at(x, y).element == kWater) m += at(x, y).mass;
      }
    }
    return m;
  }
  // Water's energy, kJ: m * c * T. One element, so this is the whole liquid's.
  double water_kj() {
    double e = 0.0;
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        const PhaseEntry& c = at(x, y);
        if (c.element == kWater) e += static_cast<double>(c.mass) * 4.179 * c.temperature;
      }
    }
    return e;
  }
  int64_t germs() {
    int64_t n = 0;
    for (size_t i = 0; i < w.GameCount(); ++i) {
      const size_t c = w.Padded(i);
      if (w.DiseaseIdx(c) != 0xFF) n += w.Disease()[c].count;
    }
    return n;
  }
};

// Granite everywhere, then the two waters and the two open cells of the shape above.
// `with_left`: false leaves L as granite, so W gets no inflow at all.
void Build(Box* b, bool with_left) {
  for (int y = 0; y < b->H; ++y) {
    for (int x = 0; x < b->W; ++x) b->set(x, y, kGranite, 1840.0f, 300.0f);
  }
  if (with_left) {
    b->set(1, 2, kWater, 900.0f, 350.0f);
    b->germs_at(1, 2, 1000);
    b->set(1, 1, kWater, 900.0f, 350.0f);  // B: L stands on liquid
  }
  b->set(2, 2, kWater, 100.0f, 300.0f);
  b->germs_at(2, 2, 500);
  b->set(2, 1, kVacuum, 0.0f, 0.0f);  // below W: open, so W falls
  b->set(3, 2, kVacuum, 0.0f, 0.0f);  // right of W: open, and below it granite
  b->w.RefreshDiseaseActive();
}

struct Outcome {
  std::vector<SpawnFallingLiquidInfo> falling;
  double water_kg = 0.0, water_kj = 0.0;
  int64_t germs = 0;
  double unstable_kg = 0.0, unstable_kj = 0.0;
  PhaseEntry w_cell{};
};

Outcome RunOnce(const ElementTable& t, const DiseaseTable& d, bool with_left, int mode,
                double* start_kg, double* start_kj, int64_t* start_germs) {
  const Tunables saved = g_tunables;
  g_tunables.flow_keep_inflow = mode;
  Box b(5, 4);
  Build(&b, with_left);
  *start_kg = b.water_kg();
  *start_kj = b.water_kj();
  *start_germs = b.germs();
  const double u0 = b.w.Books().unstable;
  const double e0 = b.w.EnergyBooks().unstable;
  Outcome o;
  for (size_t ri = 0; ri < b.w.RegionCount(); ++ri) {
    StepFlow(&b.w, t, false, 0, ri, nullptr, &o.falling, nullptr, true, &d);
  }
  o.water_kg = b.water_kg();
  o.water_kj = b.water_kj();
  o.germs = b.germs();
  o.unstable_kg = b.w.Books().unstable - u0;
  o.unstable_kj = b.w.EnergyBooks().unstable - e0;
  o.w_cell = b.at(2, 2);
  g_tunables = saved;
  return o;
}

double FallingKg(const Outcome& o) {
  double m = 0.0;
  for (const SpawnFallingLiquidInfo& f : o.falling) m += f.mass;
  return m;
}
double FallingKj(const Outcome& o) {
  double e = 0.0;
  for (const SpawnFallingLiquidInfo& f : o.falling) e += static_cast<double>(f.mass) * 4.179 * f.temperature;
  return e;
}
int64_t FallingGerms(const Outcome& o) {
  int64_t n = 0;
  for (const SpawnFallingLiquidInfo& f : o.falling) n += f.diseaseCount;
  return n;
}

bool Near(double a, double b, double rel) {
  return std::fabs(a - b) <= rel * std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
}

void TestDefaultKeepsInflow() {
  printf("\n=== the default table keeps the inflow ===\n");
  Check(Tunables{}.flow_keep_inflow == 1,
        "FlowKeepInflow defaults to 1 (0 selects Klei's branch)");
}

void TestInflow(const ElementTable& t, const DiseaseTable& d) {
  printf("\n=== a spawning cell that took inflow this sweep ===\n");
  double kg0 = 0, kj0 = 0, kg1 = 0, kj1 = 0;
  int64_t g0 = 0, g1 = 0;
  const Outcome k = RunOnce(t, d, true, 0, &kg0, &kj0, &g0);
  const Outcome n = RunOnce(t, d, true, 1, &kg1, &kj1, &g1);
  char msg[300];
  printf("  mode 0: %zu particle(s), W %u %.4f kg %.3f K; mode 1: %zu particle(s), W %u %.4f kg %.3f K\n",
         k.falling.size(), k.w_cell.element, k.w_cell.mass, k.w_cell.temperature, n.falling.size(),
         n.w_cell.element, n.w_cell.mass, n.w_cell.temperature);
  for (const SpawnFallingLiquidInfo& f : k.falling)
    printf("    mode 0 particle: cell %d, %.4f kg, %.2f K, %d germs\n", f.cellIdx, f.mass, f.temperature, f.diseaseCount);

  Check(k.falling.size() == 1 && n.falling.size() == 1,
        "sanity check: both modes hand exactly one particle over (the spawn branch ran)");
  if (k.falling.size() != 1 || n.falling.size() != 1) return;
  const SpawnFallingLiquidInfo& kf = k.falling[0];
  const SpawnFallingLiquidInfo& nf = n.falling[0];
  snprintf(msg, sizeof(msg), "sanity check: the particle is W's start, 100 kg at 300 K, 500 germs "
           "(%.4f kg, %.2f K, %d)", kf.mass, kf.temperature, kf.diseaseCount);
  Check(kf.mass == 100.0f && kf.temperature == 300.0f && kf.diseaseCount == 500, msg);

  const double lost = kg0 - (k.water_kg + FallingKg(k));
  snprintf(msg, sizeof(msg), "mode 0 reproduces the defect: L's inflow is deleted (%.4f kg gone)",
           lost);
  Check(lost > 1.0, msg);
  snprintf(msg, sizeof(msg), "mode 0 books the deletion as unstable: the live mass (%.4f kg) "
           "against %.4f kg handed over", k.unstable_kg, FallingKg(k));
  Check(Near(k.unstable_kg, FallingKg(k) + lost, 1e-6), msg);
  snprintf(msg, sizeof(msg), "mode 0 loses the inflow's germs (%lld of %lld left in grid + "
           "particle)", static_cast<long long>(k.germs + FallingGerms(k)), static_cast<long long>(g0));
  Check(k.germs + FallingGerms(k) < g0, msg);

  Check(memcmp(&kf, &nf, sizeof(SpawnFallingLiquidInfo)) == 0,
        "mode 1 hands over the SAME particle as mode 0, byte for byte");

  snprintf(msg, sizeof(msg), "mode 1 conserves the water: grid %.4f + particle %.4f = %.4f kg "
           "against %.4f", n.water_kg, FallingKg(n), n.water_kg + FallingKg(n), kg1);
  Check(Near(n.water_kg + FallingKg(n), kg1, 1e-6), msg);
  snprintf(msg, sizeof(msg), "mode 1 keeps the inflow in W as water (%.4f kg at %.3f K)",
           n.w_cell.mass, n.w_cell.temperature);
  Check(n.w_cell.element == kWater && n.w_cell.mass > 1.0f, msg);
  snprintf(msg, sizeof(msg), "mode 1 closes the energy: grid %.2f + particle %.2f = %.2f kJ "
           "against %.2f", n.water_kj, FallingKj(n), n.water_kj + FallingKj(n), kj1);
  Check(Near(n.water_kj + FallingKj(n), kj1, 1e-6), msg);
  snprintf(msg, sizeof(msg), "mode 1 W is between the two waters' temperatures (%.3f K): the "
           "inflow is L's 350 K water", n.w_cell.temperature);
  Check(n.w_cell.temperature > 300.0f && n.w_cell.temperature <= 350.0f + 1e-3f, msg);
  snprintf(msg, sizeof(msg), "mode 1 keeps every germ: grid %lld + particle %lld = %lld",
           static_cast<long long>(n.germs), static_cast<long long>(FallingGerms(n)),
           static_cast<long long>(g1));
  Check(n.germs + FallingGerms(n) == g1, msg);
  snprintf(msg, sizeof(msg), "mode 1 books exactly what left: unstable %.4f kg = particle %.4f kg",
           n.unstable_kg, FallingKg(n));
  Check(Near(n.unstable_kg, FallingKg(n), 1e-6), msg);
  snprintf(msg, sizeof(msg), "mode 1 books the particle's energy: unstable %.2f kJ = -%.2f",
           n.unstable_kj, FallingKj(n));
  Check(Near(n.unstable_kj, -FallingKj(n), 1e-6), msg);
}

void TestNoInflow(const ElementTable& t, const DiseaseTable& d) {
  printf("\n=== a spawning cell with no inflow runs Klei's branch in both modes ===\n");
  double kg0 = 0, kj0 = 0, kg1 = 0, kj1 = 0;
  int64_t g0 = 0, g1 = 0;
  const Outcome k = RunOnce(t, d, false, 0, &kg0, &kj0, &g0);
  const Outcome n = RunOnce(t, d, false, 1, &kg1, &kj1, &g1);
  Check(k.falling.size() == 1 && n.falling.size() == 1 &&
            memcmp(&k.falling[0], &n.falling[0], sizeof(SpawnFallingLiquidInfo)) == 0,
        "the same particle in both modes");
  Check(k.w_cell.element == kVacuum && n.w_cell.element == kVacuum &&
            memcmp(&k.w_cell, &n.w_cell, sizeof(PhaseEntry)) == 0,
        "the cell is cleared to vacuum in both modes, bit for bit");
  Check(k.water_kg == 0.0 && n.water_kg == 0.0 && k.germs == 0 && n.germs == 0,
        "nothing is left in the grid in either mode");
  Check(k.unstable_kg == n.unstable_kg && k.unstable_kj == n.unstable_kj,
        "both modes book the same unstable mass and energy");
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
  const ElementTable table = MakeTable();
  const DiseaseTable diseases = MakeDiseases();
  TestDefaultKeepsInflow();
  TestInflow(table, diseases);
  TestNoInflow(table, diseases);
  printf("\n%s\n", g_fail_count == 0 ? "done: all PASS" : "done: FAILURES PRESENT");
  const bool goldens_ok = goldens::CheckCount(goldens_path, "stepflowtest.checks", g_check_count,
                                              record_goldens, noncanonical);
  return (g_fail_count == 0 && goldens_ok) ? 0 : 1;
}
