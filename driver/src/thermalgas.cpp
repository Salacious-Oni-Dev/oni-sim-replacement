// THERMAL GAS -- the offline suite for `GasThermalModel` in `StepGasPressure`.
//
// Links the real kernels, as gastest and hydrotest do, on a synthetic table (vacuum,
// granite, oxygen, carbon dioxide), and steps the two gas sweeps (`StepGasPressure`, then
// `StepGasDisplacement`) the way `simdll.cpp` orders them, alternating `hdir` every substep.
//
// THE FIRST ARM IS THE ONE THE MODEL STANDS ON. Mode 1 prices a same-element pair by the ideal-gas
// pressure difference, m*T, and turns it back into mass at the upwind temperature. Between two
// cells at the same temperature it takes Klei's own expression, so a world at one temperature must
// run BIT-IDENTICALLY in both modes: same element, same mass bits, same temperature bits, every
// cell, every substep. Equal "to within a rounding" would not be enough, because a rounding
// difference in one cell moves the random stream's decisions later and the two worlds drift.
//
// The rest: a hot block pushes into cold gas of its own kind in mode 1 and does not in mode 0;
// a hot cell with LESS mass still pushes a cold cell with more (the case that tells pressure from
// mass); gas into vacuum is unchanged; mass is conserved and energy closes; the cap still binds.
//
// The mode-0 half of the proof is the existing suites: diffsim, vftest and gastest hold their
// goldens byte for byte, because mode 0 is the template instantiation that is the old kernel.
//
// Exit code 0 on all PASS and a matching `thermalgas.checks` in GOLDENS.txt.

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
constexpr uint16_t kGranite = 1;
constexpr uint16_t kOxygen = 2;
constexpr uint16_t kCarbonDioxide = 3;

ElementTable MakeTable() {
  std::vector<Element> els(4);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[kVacuum].id = 0;
  els[kVacuum].state = kStateVacuum;
  els[kGranite].id = 1;
  els[kGranite].state = kStateSolid;
  els[kGranite].maxMass = 1840.0f;
  els[kGranite].specificHeatCapacity = 0.79f;
  // Oxygen's and carbon dioxide's molecular masses, so the displacement sweep has a real density
  // difference to decide on, and a pressure-sweep rate: a gas left at the memset's zero `flow`
  // never moves, which would let every arm below pass with the kernel deleted.
  els[kOxygen].id = 2;
  els[kOxygen].state = kStateGas;
  els[kOxygen].maxMass = 2.0f;
  els[kOxygen].molarMass = 31.9988f;
  els[kOxygen].specificHeatCapacity = 1.005f;
  els[kOxygen].flow = 0.12f;
  els[kCarbonDioxide].id = 3;
  els[kCarbonDioxide].state = kStateGas;
  els[kCarbonDioxide].maxMass = 2.0f;
  els[kCarbonDioxide].molarMass = 44.01f;
  els[kCarbonDioxide].specificHeatCapacity = 0.846f;
  els[kCarbonDioxide].flow = 0.12f;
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

DiseaseTable MakeDiseases() {
  std::vector<uint8_t> blob(8192, 0);
  const int32_t disease_count = 1, element_count = 4, name_len = 0, hash = 12345;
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

// A box of gas inside a one-cell granite shell.
struct Box {
  World w;
  int W = 0, H = 0;
  int32_t hdir = 1;
  Box(int width, int height) : W(width), H(height) {
    w.Allocate(width, height);
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        if (x == 0 || x == W - 1 || y == 0 || y == H - 1) {
          set(x, y, kGranite, 1840.0f, 300.0f);
        } else {
          set(x, y, kVacuum, 0.0f, 0.0f);
        }
      }
    }
  }
  PhaseEntry& at(int x, int y) { return w.Phase(w.Padded(static_cast<size_t>(x + y * W))); }
  void set(int x, int y, uint16_t el, float kg, float t) {
    PhaseEntry& e = at(x, y);
    e.element = el;
    e.mass = kg;
    e.temperature = t;
  }
  // One substep of the gas half, in simdll.cpp's order, under `mode`.
  void Step(const ElementTable& table, const DiseaseTable& diseases, int32_t mode) {
    g_tunables.gas_thermal_model = mode;
    hdir = -hdir;
    for (size_t ri = 0; ri < w.RegionCount(); ++ri) {
      StepGasPressure(&w, table, diseases, hdir, ri);
      StepGasDisplacement(&w, table, hdir, ri);
    }
    g_tunables.gas_thermal_model = 0;
  }
  double TotalMass() {
    double m = 0.0;
    for (int y = 1; y < H - 1; ++y) {
      for (int x = 1; x < W - 1; ++x) m += at(x, y).mass;
    }
    return m;
  }
  double TotalEnergy(const ElementTable& table) {
    double e = 0.0;
    for (int y = 1; y < H - 1; ++y) {
      for (int x = 1; x < W - 1; ++x) {
        const PhaseEntry& p = at(x, y);
        if (p.mass > 0.0f) {
          e += static_cast<double>(p.mass) * table.At(p.element).specificHeatCapacity *
               p.temperature;
        }
      }
    }
    return e;
  }
};

// Every interior cell, element and the exact bits of mass and temperature.
bool SameBits(Box& a, Box& b) {
  for (int y = 0; y < a.H; ++y) {
    for (int x = 0; x < a.W; ++x) {
      const PhaseEntry& p = a.at(x, y);
      const PhaseEntry& q = b.at(x, y);
      if (p.element != q.element) return false;
      if (memcmp(&p.mass, &q.mass, sizeof(float)) != 0) return false;
      if (memcmp(&p.temperature, &q.temperature, sizeof(float)) != 0) return false;
    }
  }
  return true;
}

// Oxygen on the left, carbon dioxide on the right, unequal masses everywhere and two vacuum
// cells, all at temperature `t`: both sweeps have work in every substep.
void FillMixed(Box& b, float t) {
  for (int y = 1; y < b.H - 1; ++y) {
    for (int x = 1; x < b.W - 1; ++x) {
      const uint16_t el = x >= b.W / 2 ? kCarbonDioxide : kOxygen;
      b.set(x, y, el, 0.2f + 0.25f * static_cast<float>((x * 7 + y * 3) % 8), t);
    }
  }
  b.set(3, 2, kVacuum, 0.0f, 0.0f);
  b.set(b.W - 3, b.H - 3, kVacuum, 0.0f, 0.0f);
}

void TestDefaultIsKlei() {
  printf("\n=== the stock table runs Klei's kernel ===\n");
  Check(Tunables{}.gas_thermal_model == 0, "GasThermalModel defaults to 0 (Klei)");
}

void TestIsothermalIdentity(const ElementTable& table, const DiseaseTable& diseases) {
  printf("\n=== isothermal identity: one temperature, both modes, bit for bit ===\n");
  const float temps[3] = {250.0f, 300.0f, 1200.0f};
  for (const float t : temps) {
    Box a(14, 10), b(14, 10);
    FillMixed(a, t);
    FillMixed(b, t);
    const double start_mass = a.TotalMass();
    bool same = true;
    int first_diff = -1;
    for (int s = 0; s < 200; ++s) {
      a.Step(table, diseases, 0);
      b.Step(table, diseases, 1);
      if (!SameBits(a, b)) {
        same = false;
        first_diff = s;
        break;
      }
    }
    // The arm must have had work to do, or identity is vacuous.
    int changed = 0;
    Box fresh(14, 10);
    FillMixed(fresh, t);
    for (int y = 1; y < a.H - 1; ++y) {
      for (int x = 1; x < a.W - 1; ++x) {
        if (a.at(x, y).mass != fresh.at(x, y).mass) ++changed;
      }
    }
    char msg[200];
    snprintf(msg, sizeof(msg), "at %.0f K, 200 substeps: mode 1 is bit-identical to mode 0 "
             "(first difference at substep %d)", t, first_diff);
    Check(same, msg);
    snprintf(msg, sizeof(msg), "at %.0f K the arm had work: %d of %d gas cells changed mass",
             t, changed, (a.W - 2) * (a.H - 2));
    Check(changed > (a.W - 2) * (a.H - 2) / 2, msg);
    snprintf(msg, sizeof(msg), "at %.0f K mass is conserved (%.6f -> %.6f kg)", t, start_mass,
             a.TotalMass());
    Check(std::fabs(a.TotalMass() - start_mass) < 1e-4 * start_mass, msg);
  }
}

// A 600 K oxygen block beside 300 K oxygen, every cell 1 kg: equal masses, unequal pressures.
void FillHotCold(Box& b) {
  for (int y = 1; y < b.H - 1; ++y) {
    for (int x = 1; x < b.W - 1; ++x) {
      b.set(x, y, kOxygen, 1.0f, x < b.W / 2 ? 600.0f : 300.0f);
    }
  }
}

void TestHotPushesCold(const ElementTable& table, const DiseaseTable& diseases) {
  printf("\n=== hot gas expands into cold gas of its own kind ===\n");
  Box off(12, 5), on(12, 5);
  FillHotCold(off);
  FillHotCold(on);
  const double m0 = on.TotalMass();
  const double e0 = on.TotalEnergy(table);
  off.Step(table, diseases, 0);
  on.Step(table, diseases, 1);
  // The interface: x = 5 is the last hot column, x = 6 the first cold one.
  Check(off.at(5, 2).mass == 1.0f && off.at(6, 2).mass == 1.0f,
        "mode 0: equal masses at unequal temperatures do not move (Klei)");
  Check(on.at(5, 2).mass < 1.0f, "mode 1: the hot cell at the interface lost mass");
  Check(on.at(6, 2).mass > 1.0f, "mode 1: the cold cell at the interface gained it");
  for (int s = 1; s < 600; ++s) {
    off.Step(table, diseases, 0);
    on.Step(table, diseases, 1);
  }
  float lo = 1e30f, hi = 0.0f;
  float hot_mass = 0.0f, cold_mass = 0.0f;
  for (int y = 1; y < on.H - 1; ++y) {
    for (int x = 1; x < on.W - 1; ++x) {
      const PhaseEntry& p = on.at(x, y);
      const float mt = p.mass * p.temperature;
      lo = std::min(lo, mt);
      hi = std::max(hi, mt);
    }
  }
  hot_mass = on.at(1, 2).mass;
  cold_mass = on.at(on.W - 2, 2).mass;
  char msg[200];
  snprintf(msg, sizeof(msg), "mode 1, 600 substeps: pressure (m*T) is level to 2 %% "
           "(%.2f .. %.2f)", lo, hi);
  Check(hi <= lo * 1.02f, msg);
  snprintf(msg, sizeof(msg), "mode 1: the hot end holds less gas than the cold end "
           "(%.3f kg vs %.3f kg)", hot_mass, cold_mass);
  Check(hot_mass < cold_mass, msg);
  bool off_still = true;
  for (int y = 1; y < off.H - 1; ++y) {
    for (int x = 1; x < off.W - 1; ++x) {
      if (off.at(x, y).mass != 1.0f) off_still = false;
    }
  }
  Check(off_still, "mode 0, 600 substeps: no cell moved");
  snprintf(msg, sizeof(msg), "mode 1: mass is conserved (%.6f -> %.6f kg)", m0, on.TotalMass());
  Check(std::fabs(on.TotalMass() - m0) < 1e-4 * m0, msg);
  // Heat rides with the mass through Klei's clamped mix, which conserves m*c*T to float rounding.
  snprintf(msg, sizeof(msg), "mode 1: energy closes (%.3f -> %.3f kJ)", e0, on.TotalEnergy(table));
  Check(std::fabs(on.TotalEnergy(table) - e0) < 1e-4 * e0, msg);
}

// The case that tells pressure from mass: a hot cell with LESS mass and MORE pressure.
void TestPressureNotMass(const ElementTable& table, const DiseaseTable& diseases) {
  printf("\n=== a light hot cell pushes a heavy cold one (pressure, not mass) ===\n");
  auto fill = [](Box& b) {
    b.set(1, 1, kOxygen, 1.0f, 600.0f);   // m*T = 600
    b.set(2, 1, kOxygen, 1.5f, 300.0f);   // m*T = 450, but the heavier cell
  };
  Box off(4, 3), on(4, 3);
  fill(off);
  fill(on);
  off.Step(table, diseases, 0);
  on.Step(table, diseases, 1);
  Check(off.at(1, 1).mass > 1.0f, "mode 0: mass flows from the heavier cold cell to the hot one");
  Check(on.at(1, 1).mass < 1.0f, "mode 1: mass flows from the hot cell to the heavier cold one");
}

void TestVacuumUnchanged(const ElementTable& table, const DiseaseTable& diseases) {
  printf("\n=== gas into vacuum is Klei's in both modes ===\n");
  auto fill = [](Box& b) {
    for (int y = 1; y < b.H - 1; ++y) {
      for (int x = 1; x < 4; ++x) b.set(x, y, kOxygen, 1.5f, 900.0f);
    }
  };
  Box off(10, 5), on(10, 5);
  fill(off);
  fill(on);
  bool same = true;
  for (int s = 0; s < 3 && same; ++s) {
    off.Step(table, diseases, 0);
    on.Step(table, diseases, 1);
    same = SameBits(off, on);
  }
  Check(same, "a uniform 900 K block expanding into vacuum: three substeps bit-identical");
}

void TestCapHolds(const ElementTable& table, const DiseaseTable& diseases) {
  printf("\n=== the cap still binds at an extreme pair ===\n");
  Box b(4, 3);
  b.set(1, 1, kOxygen, 1.0f, 2000.0f);
  b.set(2, 1, kOxygen, 1.0f, 50.0f);
  b.Step(table, diseases, 1);
  // One pair, one visit per sweep direction: the most a cell can give is the cap, 0.125 of it.
  const float cap = Tunables{}.gas_pressure_cap;
  char msg[200];
  snprintf(msg, sizeof(msg), "2000 K vs 50 K: the hot cell gave at most the cap (%.4f kg left, "
           "floor %.4f)", b.at(1, 1).mass, 1.0f - cap);
  Check(b.at(1, 1).mass >= 1.0f - cap - 1e-6f, msg);
  Check(std::isfinite(b.at(1, 1).temperature) && std::isfinite(b.at(2, 1).temperature) &&
            b.at(2, 1).mass > 0.0f,
        "no NaN, no negative mass");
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
  TestDefaultIsKlei();
  TestIsothermalIdentity(table, diseases);
  TestHotPushesCold(table, diseases);
  TestPressureNotMass(table, diseases);
  TestVacuumUnchanged(table, diseases);
  TestCapHolds(table, diseases);
  printf("\n%s\n", g_fail_count == 0 ? "done: all PASS" : "done: FAILURES PRESENT");
  const bool goldens_ok = goldens::CheckCount(goldens_path, "thermalgas.checks", g_check_count,
                                              record_goldens, noncanonical);
  return (g_fail_count == 0 && goldens_ok) ? 0 : 1;
}
