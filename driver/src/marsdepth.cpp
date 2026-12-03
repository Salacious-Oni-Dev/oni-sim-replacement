// MARSDEPTH -- an offline PROBE (not a gate): how far down a Martian day reaches into the ground,
// and whether ice buried at a given depth ever melts.
//
// THE QUESTION. Ice placement in Mod 3's worldgen has
// three options: (1) deep stable ice, (2) a shallow band that melts by day, (3) both. Option 2 only
// exists if some depth swings across Ice's melt point (272.5 K + TransitionMargin 3.0 K =
// 275.5 K) every sol while staying frozen at night. The expectation is that the 73 K
// day/night swing lives in the GAS, and that a ground tile, with its thousand-kilogram thermal
// mass, swings by a fraction of a kelvin. This measures it instead of estimating it.
//
// WHAT RUNS. The real SimDLL with Klei's element table out of a shim corpus, as vftest does, and
// Mod 3's planet through `kSetWorldEnvironment` (abi/sim_abi_ext.h "ONII") every frame:
//
//   - solar heating: Mars' 35000 lux full sun, irradiance 35000 / 110 lm/W = 318.18 W/m^2,
//     absorptivity 0.75 (Mod 3's Mars profile; PlanetaryEnvironment.IrradianceFromLux);
//   - the sky boundary: 2.47 kPa of CO2, rate 0.2, at the ambient of the moment;
//   - the radiative sink: the same ambient (PlanetaryEnvironment.ForWorld: SinkKelvin = ambient,
//     BoundaryTemperatureK = SinkKelvin; the reservoir and latent rises are 0 offline).
//
// THE DAY. Klei's sun is sin(pi * t / daytime) while t < daytime and 0 after
// (TimeOfDay.UpdateSunlightIntensity), with daytime 0.875 of a 600 s cycle. The ambient is
// PlanetProfile.Ambient(sunFraction) with Mars' numbers (noon 277.15 + 16, midnight 246.15 - 26,
// TwilightFraction 0.342), so the gas runs 220.15 .. 293.15 K. LIVE Mars keys the ambient on the
// SunPath elevation (PlanetProfile.AmbientAtElevation) rather than on this fraction, so the gas
// curve here is the fraction-axis twin of the live one: the same endpoints, slightly different
// shoulders. MARSICE (live) is the arm that sees the real one.
//
// THE COLUMN. Width 8, height 40, y = 0 at the bottom (a cell is y * width + x):
//
//     y 21..39   CO2 sky, 0.05 kg at the starting temperature (the boundary then holds it)
//     y 20       Regolith, the surface (1000 kg)
//     y  0..19   IgneousRock (1800 kg)
//
// One CONTROL run with no ice, then one run per ice depth d = 0..kMaxDepth: Ice (1000 kg) in
// columns 3..4 at y = 20 - d, so d = 0 is ice AS the surface tile, in the sun, and d = 1 is ice
// under one tile of regolith. Every column is otherwise identical, so nothing flows sideways
// except between the ice and its neighbours. Column 7 is read as the rock profile; column 4 as
// the ice.
//
// THE MASSES ARE ASSUMPTIONS, stated here because the answer scales with them: 1000 kg regolith,
// 1800 kg igneous rock and 1000 kg ice are typical worldgen cell masses, not Mars' own. The
// starting temperature (default 220.15 K, the Martian night) is a flag.
//
// WHAT IT PRINTS, per run: for each depth 0..kReportRows, the last sol's Tmin / Tmax / swing and
// the drift of the sol-mean from the first sol to the last; for an ice run, the hottest the ice
// got and the first frame (sol, time of day) its element was no longer Ice. Plus the sky cell's
// swing, which is where the audit says the 73 K lives.
//
// NO CHECKS, NO GOLDEN. A probe answers a question; it does not hold a line. Exit 0 unless the
// DLL, the corpus or an element is missing.
//
// THE PHASE DATA LIVE MARS HAS. Live, the framework pushes every registered family's vapour curve,
// condensation floor and latent heats to the sim as element attributes
// (MaterialProperties.SendPhaseData). No offline scenario does, and without them CO2 keeps Klei's
// fixed 225 K condensation: the first run of this probe condensed the Martian sky every night and
// pooled liquid CO2 on the ground, which live Mars never does (MARSDAY arm 5, 63/0). So this pushes
// the same records for the two families the column holds, CO2 and water, with the framework's
// numbers (MaterialProperties.SeedStationeersDefaults) and its derivations: curve slot 2 is the
// liquid's Klei lowTemp, slot 3 the curve at the 6 MPa critical pressure, slot 4 the latent heat of
// vaporization per kg; fusion on every member; the floor and can_condense on the gas, can_condense
// last.
//
// Every run re-sends the tables and the world and Starts again in the same process, as vftest's
// arms re-Boot; the environment is re-sent every frame, so no record carries between runs.
//
// Usage: marsdepth --corpus <corpus.bin> [--dll path] [--sols N] [--start-kelvin K]

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "../../abi/sim_abi_ext.h"
#include "simhost.h"

using namespace simhost;
using namespace oni_sim;

namespace {

// Hash.SDBMLower over the element's code name, as harness.h derives it.
constexpr int32_t Sdbm(const char* s) {
  uint32_t h = 0;
  for (const char* p = s; *p; ++p) {
    const char c = (*p >= 'A' && *p <= 'Z') ? static_cast<char>(*p - 'A' + 'a') : *p;
    h = static_cast<uint32_t>(c) + (h << 6) + (h << 16) - h;
  }
  return static_cast<int32_t>(h);
}

constexpr int kWidth = 8;
constexpr int kHeight = 40;
constexpr int kSurfaceY = 20;
constexpr int kMaxDepth = 5;
constexpr int kReportRows = 8;
constexpr int kIceX0 = 3;
constexpr int kIceX1 = 4;
constexpr int kRockX = 7;
constexpr float kDt = 0.2f;
constexpr int kFramesPerSol = 3000;  // 600 s / 0.2 s

// Mars (Mod 3's Mars profile; the framework's PlanetaryEnvironment).
constexpr float kFullSunLux = 35000.0f;
constexpr float kIrradiance = 35000.0f / 110.0f;
constexpr float kAbsorptivity = 0.75f;
constexpr float kPressureKPa = 2.47f;
constexpr float kBoundaryRate = 0.2f;
constexpr float kNoonK = 277.15f, kMidnightK = 246.15f, kDayOffK = 16.0f, kNightOffK = -26.0f;
constexpr float kTwilight = 0.342f;
constexpr float kDaytime = 0.875f;

constexpr float kRegolithKg = 1000.0f;
constexpr float kRockKg = 1800.0f;
constexpr float kIceKg = 1000.0f;
constexpr float kSkyKg = 0.05f;

const float kPi = 3.14159265358979f;

// PlanetProfile.Ambient, line for line.
float Ambient(float s) {
  s = s < 0.0f ? 0.0f : (s > 1.0f ? 1.0f : s);
  const float base = kMidnightK + (kNoonK - kMidnightK) * s;
  float w = s / kTwilight;
  if (w > 1.0f) w = 1.0f;
  w = w < 0.5f ? (1.0f - std::cos(kPi * w * 0.5f)) : std::sin(kPi * w * 0.5f);
  return base + kNightOffK + (kDayOffK - kNightOffK) * w;
}

float SunFraction(int frame) {
  const float t = static_cast<float>(frame % kFramesPerSol) / kFramesPerSol;
  return t < kDaytime ? std::sin(kPi * t / kDaytime) : 0.0f;
}

struct Elements {
  uint16_t vacuum, co2, regolith, igneous, ice, liquid_co2, water;
};

int32_t (*sim_ext_attr_index)(const char*) = nullptr;

void SetAttrF32(int32_t attr, int32_t id_hash, int32_t component, float value) {
  ext::SetElementAttributeMessage m{};
  m.attrIdx = attr;
  m.idHash = id_hash;
  m.component = component;
  memcpy(&m.valueBits, &value, sizeof(value));
  sim_handle_message(ext::kSetElementAttribute, static_cast<int>(sizeof(m)),
                     reinterpret_cast<const uint8_t*>(&m));
}

// Psat = A * T^B with P in kPa (Mars.cs: 517 kPa <-> 217.82 K), inverted.
float CurveTemperatureK(double a, double b, double kpa) {
  return static_cast<float>(std::pow(kpa / a, 1.0 / b));
}

struct Family {
  const char* gas;
  const char* liquid;
  const char* solid;
  double a, b;
  double molar_g;
  double vaporization_j_per_mol, fusion_j_per_mol;
  float min_liquid_pa;
};

// MaterialProperties.SeedStationeersDefaults, the two families this column holds.
const Family kFamilies[] = {
    {"CarbonDioxide", "LiquidCarbonDioxide", "SolidCarbonDioxide", 1.579573e-26, 12.195837931,
     44.01, 15420.0, 9019.0, 517000.0f},
    {"Steam", "Water", "Ice", 3.8782059839e-19, 7.90030107708, 18.01528, 40651.0, 6009.0,
     6300.0f},
};

// Returns false when the SimDLL lacks the attributes (then the run would not be live Mars).
bool PushPhaseData(const Tables& t) {
  const int32_t curve = sim_ext_attr_index(ext::kAttrPhaseCurve);
  const int32_t floor_attr = sim_ext_attr_index(ext::kAttrMinLiquidPressure);
  const int32_t condense = sim_ext_attr_index(ext::kAttrCanCondense);
  const int32_t fusion = sim_ext_attr_index(ext::kAttrLatentFusion);
  if (curve < 0 || floor_attr < 0 || condense < 0 || fusion < 0) {
    printf("SimDLL is missing a phase attribute (curve %d floor %d condense %d fusion %d)\n",
           curve, floor_attr, condense, fusion);
    return false;
  }
  for (const Family& f : kFamilies) {
    const int32_t liquid_index = t.IndexOf(Sdbm(f.liquid));
    if (liquid_index < 0) return false;
    const float freezing_k = t.At(liquid_index)->lowTemp;
    const float critical_k = CurveTemperatureK(f.a, f.b, 6000.0);
    const float vaporization = static_cast<float>(f.vaporization_j_per_mol / f.molar_g * 1000.0);
    const float fusion_j = static_cast<float>(f.fusion_j_per_mol / f.molar_g * 1000.0);
    for (const char* member : {f.gas, f.liquid, f.solid}) {
      const int32_t id = Sdbm(member);
      SetAttrF32(curve, id, 0, static_cast<float>(f.a));
      SetAttrF32(curve, id, 1, static_cast<float>(f.b));
      SetAttrF32(curve, id, 2, freezing_k);
      SetAttrF32(curve, id, 3, critical_k);
      SetAttrF32(curve, id, 4, vaporization);
      SetAttrF32(fusion, id, 0, fusion_j);
    }
    SetAttrF32(floor_attr, Sdbm(f.gas), 0, f.min_liquid_pa);
    SetAttrF32(condense, Sdbm(f.gas), 0, 1.0f);  // written last, as SendPhaseData does
  }
  return true;
}

bool Resolve(const Tables& t, int32_t hash, const char* name, uint16_t* out) {
  const int32_t i = t.IndexOf(hash);
  if (i < 0) {
    printf("element %s (hash %d) is not in the corpus table\n", name, hash);
    return false;
  }
  *out = static_cast<uint16_t>(i);
  return true;
}

void SendWorld(const std::vector<uint16_t>& el, const std::vector<float>& mass,
               const std::vector<float>& temp) {
  Writer b;
  b.Put<int32_t>(kWidth);
  b.Put<int32_t>(kHeight);
  b.Put<uint32_t>(12345u);
  b.PutBool(false);  // radiation
  b.PutBool(true);   // headless, as vftest's solar arms run
  for (size_t i = 0; i < el.size(); ++i) {
    Cell c{};
    c.elementIdx = el[i];
    c.mass = mass[i];
    c.temperature = temp[i];
    c.insulation = 255;
    b.PutRaw(&c, sizeof(Cell));
  }
  for (size_t i = 0; i < el.size(); ++i) {
    DiseaseCell d{};
    d.diseaseIdx = 0xFF;
    b.PutRaw(&d, sizeof(DiseaseCell));
  }
  for (size_t i = 0; i < el.size(); ++i) {
    SimBackwall bw{};
    b.PutRaw(&bw, sizeof(SimBackwall));
  }
  Send(SimMessageHash::SimData_InitializeFromCells, b);
}

// One world over the whole grid. Without it the sunlight texture is zero everywhere and the
// planet sits in permanent shadow (vftest's DefineOneWorld says why).
void DefineOneWorld() {
  Writer offsets;
  offsets.Put<int32_t>(1);
  offsets.Put<int32_t>(0);
  offsets.Put<int32_t>(0);
  offsets.Put<int32_t>(kWidth);
  offsets.Put<int32_t>(kHeight);
  Send(SimMessageHash::DefineWorldOffsets, offsets);
}

void SendEnvironment(float ambient, uint16_t co2_index) {
  ext::SetWorldEnvironmentMessage env{};
  env.worldIndex = 0;
  env.sinkKelvin = ambient;
  env.peakIrradianceWPerM2 = kIrradiance;
  env.fullSunLux = kFullSunLux;
  env.solarAbsorptivity = kAbsorptivity;
  env.surfacePressureKPa = kPressureKPa;
  env.boundaryTemperatureK = ambient;
  env.boundaryRate = kBoundaryRate;
  // An index into the element table, not a SimHashes value (simdll.cpp's kSetWorldEnvironment
  // handler range-checks it against the table's count).
  env.boundaryElement = co2_index;
  sim_handle_message(ext::kSetWorldEnvironment, static_cast<int>(sizeof(env)),
                     reinterpret_cast<const uint8_t*>(&env));
}

const GameDataUpdate* Tick(std::vector<uint8_t>* visible, float lux) {
  NewGameFrame f{};
  f.elapsedSeconds = kDt;
  f.minX = 0;
  f.minY = 0;
  f.maxX = kWidth;
  f.maxY = kHeight - 1;
  f.currentSunlightIntensity = lux;
  sim_handle_message(static_cast<int32_t>(SimMessageHash::SimFrameManager_NewGameFrame),
                     sizeof(NewGameFrame), reinterpret_cast<const uint8_t*>(&f));
  return static_cast<const GameDataUpdate*>(
      sim_handle_message(static_cast<int32_t>(SimMessageHash::PrepareGameData),
                         static_cast<int>(visible->size()), visible->data()));
}

struct RowStats {
  double tmin = 1e9, tmax = -1e9, sum = 0;
  int n = 0;
  void Add(double t) {
    if (t < tmin) tmin = t;
    if (t > tmax) tmax = t;
    sum += t;
    ++n;
  }
  double Mean() const { return n ? sum / n : 0.0; }
};

int Idx(int x, int y) { return y * kWidth + x; }

// depth < 0 is the control run.
void Run(const Tables& t, const Elements& e, int depth, int sols, float start_k) {
  const size_t n = static_cast<size_t>(kWidth) * kHeight;
  std::vector<uint16_t> el(n);
  std::vector<float> mass(n), temp(n, start_k);
  for (int y = 0; y < kHeight; ++y) {
    for (int x = 0; x < kWidth; ++x) {
      const int c = Idx(x, y);
      if (y > kSurfaceY) {
        el[c] = e.co2;
        mass[c] = kSkyKg;
      } else if (y == kSurfaceY) {
        el[c] = e.regolith;
        mass[c] = kRegolithKg;
      } else {
        el[c] = e.igneous;
        mass[c] = kRockKg;
      }
    }
  }
  if (depth >= 0) {
    for (int x = kIceX0; x <= kIceX1; ++x) {
      el[Idx(x, kSurfaceY - depth)] = e.ice;
      mass[Idx(x, kSurfaceY - depth)] = kIceKg;
    }
  }

  SendRaw(SimMessageHash::Elements_CreateTable, t.elements);
  SendRaw(SimMessageHash::Disease_CreateTable, t.diseases);
  PushPhaseData(t);
  SendWorld(el, mass, temp);
  SendEmpty(SimMessageHash::Start);
  DefineOneWorld();
  std::vector<uint8_t> visible;

  // first[] is the first sol's stats, last[] the last's; [kReportRows + 1] is the sky cell.
  RowStats first[kReportRows + 2], last[kReportRows + 2];
  RowStats ice_first, ice_last;
  double ice_peak = -1e9;
  double liquid_co2_peak = 0.0;
  long melt_frame = -1;
  const int sky = Idx(kRockX, kSurfaceY + 1);
  const int ice_cell = depth >= 0 ? Idx(kIceX1, kSurfaceY - depth) : -1;

  const long frames = static_cast<long>(sols) * kFramesPerSol;
  for (long f = 0; f < frames; ++f) {
    const float s = SunFraction(static_cast<int>(f));
    SendEnvironment(Ambient(s), e.co2);
    const GameDataUpdate* u = Tick(&visible, s * kFullSunLux);
    if (!u) continue;
    double liquid_co2 = 0.0;
    for (size_t c = 0; c < n; ++c) {
      if (u->elementIdx[c] == e.liquid_co2) liquid_co2 += u->mass[c];
    }
    if (liquid_co2 > liquid_co2_peak) liquid_co2_peak = liquid_co2;
    const long sol = f / kFramesPerSol;
    RowStats* rows = sol == 0 ? first : (sol == sols - 1 ? last : nullptr);
    if (rows) {
      for (int d = 0; d <= kReportRows; ++d) {
        rows[d].Add(u->temperature[Idx(kRockX, kSurfaceY - d)]);
      }
      rows[kReportRows + 1].Add(u->temperature[sky]);
    }
    if (ice_cell >= 0 && melt_frame < 0) {
      if (u->elementIdx[ice_cell] != e.ice) {
        melt_frame = f;
      } else {
        const double ti = u->temperature[ice_cell];
        if (ti > ice_peak) ice_peak = ti;
        if (sol == 0) ice_first.Add(ti);
        if (sol == sols - 1) ice_last.Add(ti);
      }
    }
  }

  if (depth < 0) {
    printf("\n=== CONTROL: no ice; column %d, %d sols from %.2f K ===\n", kRockX, sols, start_k);
  } else {
    printf("\n=== ICE at depth %d (y=%d, columns %d..%d); %d sols from %.2f K ===\n", depth,
           kSurfaceY - depth, kIceX0, kIceX1, sols, start_k);
  }
  printf("  %-12s %10s %10s %9s %12s\n", "row", "Tmin", "Tmax", "swing", "mean drift");
  printf("  %-12s %10.3f %10.3f %9.3f %12.3f\n", "sky (gas)", last[kReportRows + 1].tmin,
         last[kReportRows + 1].tmax, last[kReportRows + 1].tmax - last[kReportRows + 1].tmin,
         last[kReportRows + 1].Mean() - first[kReportRows + 1].Mean());
  for (int d = 0; d <= kReportRows; ++d) {
    char label[32];
    snprintf(label, sizeof(label), "depth %d%s", d, d == 0 ? " (surf)" : "");
    printf("  %-12s %10.3f %10.3f %9.3f %12.3f\n", label, last[d].tmin, last[d].tmax,
           last[d].tmax - last[d].tmin, last[d].Mean() - first[d].Mean());
  }
  printf("  liquid CO2 anywhere, peak %.6f kg (live Mars: 0; a non-zero here means the phase data "
         "did not land)\n", liquid_co2_peak);
  if (depth >= 0) {
    if (melt_frame >= 0) {
      const long sol = melt_frame / kFramesPerSol;
      const double tod = static_cast<double>(melt_frame % kFramesPerSol) / kFramesPerSol;
      printf("  ICE MELTED: sol %ld, time of day %.3f (sun fraction %.3f); peak before %.3f K\n",
             sol, tod, SunFraction(static_cast<int>(melt_frame)), ice_peak);
    } else {
      printf("  ice did NOT melt in %d sols: peak %.3f K (melt point 275.5 K), last sol "
             "%.3f..%.3f K, sol-mean drift %+.3f K\n",
             sols, ice_peak, ice_last.tmin, ice_last.tmax, ice_last.Mean() - ice_first.Mean());
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
  const char* dll = "../sim/build/SimDLL.dll";
  const char* corpus = nullptr;
  int sols = 20;
  float start_k = 220.15f;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--dll") && i + 1 < argc) dll = argv[++i];
    if (!strcmp(argv[i], "--corpus") && i + 1 < argc) corpus = argv[++i];
    if (!strcmp(argv[i], "--sols") && i + 1 < argc) sols = atoi(argv[++i]);
    if (!strcmp(argv[i], "--start-kelvin") && i + 1 < argc) {
      start_k = static_cast<float>(atof(argv[++i]));
    }
  }
  if (!corpus || sols < 2) {
    printf("usage: marsdepth --corpus <corpus.bin> [--dll path] [--sols N>=2] "
           "[--start-kelvin K]\n");
    return 1;
  }
  if (!Bind(dll)) return 1;
  Tables t;
  if (!LoadTables(corpus, &t)) return 1;
  Elements e{};
  if (!Resolve(t, Sdbm("Vacuum"), "Vacuum", &e.vacuum) ||
      !Resolve(t, Sdbm("CarbonDioxide"), "CarbonDioxide", &e.co2) ||
      !Resolve(t, Sdbm("Regolith"), "Regolith", &e.regolith) ||
      !Resolve(t, Sdbm("IgneousRock"), "IgneousRock", &e.igneous) ||
      !Resolve(t, Sdbm("Ice"), "Ice", &e.ice) ||
      !Resolve(t, Sdbm("LiquidCarbonDioxide"), "LiquidCarbonDioxide", &e.liquid_co2) ||
      !Resolve(t, Sdbm("Water"), "Water", &e.water)) {
    return 1;
  }
  sim_ext_attr_index = reinterpret_cast<int32_t (*)(const char*)>(
      GetProcAddress(g_sim, "SIM_ExtElementAttributeIndex"));
  if (!sim_ext_attr_index) {
    printf("SIM_ExtElementAttributeIndex not exported by %s\n", dll);
    return 1;
  }
  sim_initialize(DefaultMessageHandler);
  if (!PushPhaseData(t)) return 1;
  printf("MARSDEPTH: Mars sun %.0f lux (%.2f W/m^2, absorptivity %.2f), sky %.2f kPa CO2 at "
         "rate %.2f, ambient %.2f..%.2f K\n",
         kFullSunLux, kIrradiance, kAbsorptivity, kPressureKPa, kBoundaryRate, Ambient(0.0f),
         Ambient(1.0f));
  Run(t, e, -1, sols, start_k);
  for (int d = 0; d <= kMaxDepth; ++d) Run(t, e, d, sols, start_k);
  sim_shutdown();
  return 0;
}
