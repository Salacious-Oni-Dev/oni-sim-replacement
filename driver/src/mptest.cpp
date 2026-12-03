// mptest: the functional test for the lockstep surface: kSetRandomState ("ONI<"),
// kSetDeterministicCadence ("ONI\") and SIM_ExtStateDigest, all in abi/sim_abi_ext.h; and
// multiplayer's vanilla lock, kSetVanillaLock ("ONI]").
//
// The first eleven checks cover the vanilla lockstep surface; the ext arms at the end cover the
// extension layer. diffsim proves the build is inert when no
// message is sent. This proves each message does what it claims when it IS sent, and every
// claim has a control that would fail if the harness could not see the effect:
//
//   seed      Two boots with different world seeds diverge (control). With kSetRandomState
//             sent before the first frame, they agree, and agree with a boot that used that
//             seed in the first place.
//   cadence   Schedules run the same sequence of real 200 ms frames and the same messages, but
//             with different numbers of dt-0 frames between them and a different visibility
//             mask on each dt-0 frame -- what two peers at different frame rates send. With the
//             mode off every dt-0 frame hands the game a processed frame (control). With it on,
//             none does, and the state after the run is identical across patterns.
//   switch    Switch-on with a pipelined frame in flight is refused and reported; right after
//             a boot it is accepted; switch-off mid-run is accepted.
//   payload   A bad cadence payload is reported through the callback and changes nothing.
//   ext       The cadence schedules again, with kInjectGasSpecies messages in flight (the
//             first one activates the gas mixture layer, so the mixing pass runs every substep
//             after it): the injections reach the state (control), and with the mode on the
//             result is still independent of the dt-0 frames.
//   digest    A mixture-only change -- an empty kInjectGasSpecies, which activates the layer
//             and claims a slot without adding mass -- leaves vanilla's six published arrays
//             and the RNG unchanged (the premise, hashed here from the published frame, as
//             a vanilla-only digest would) and moves SIM_ExtStateDigest. Without the ext half
//             two peers' mixtures could differ unseen.
//   lock      kSetVanillaLock: the vanilla profile replaces the tunable table and
//             the player's table comes back exactly at unlock; kSetTunable, kInjectGasSpecies and
//             SIM_PromoteRoomWithGas are refused and leave the state untouched (control: the same
//             writes unlocked move it); the seed and the cadence still pass; a save carrying the
//             gas mixture is rejected while locked (control: it loads unlocked), a plain one is not.
//
// Usage: mptest.exe [SimDLL.dll] --corpus <sim_corpus.bin> [--goldens GOLDENS.txt]
//                   [--record-goldens]
//        mptest.exe [SimDLL.dll] --corpus <sim_corpus.bin> --trace TICKS [--every N]
//                   [--set-bits TUNABLE HEX]
//                   (the cross-PC digest trace; see Trace below. Checks nothing, exits 0.)
// The DLL defaults to ../sim/build/SimDLL.dll, as vftest's does. Exit 0 only if every check
// passes and the number of checks that ran equals `mptest.checks` in driver/GOLDENS.txt.

#include <windows.h>

#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <utility>
#include <vector>

#include "../../abi/sim_abi_ext.h"
#include "goldens.h"
#include "harness.h"

using namespace oni_sim;
using oni_bench::SeedWorld;
using oni_bench::Tables;

namespace {

void* (*handle)(int, int, const uint8_t*) = nullptr;
void (*initialize)(int (*)(int, void*)) = nullptr;
void (*shutdown_sim)() = nullptr;
uint64_t (*state_digest)() = nullptr;
uint32_t (*random_state)() = nullptr;
HMODULE g_module = nullptr;

int g_reports = 0;
int OnSimMessage(int id, void*) {
  if (id == 0) ++g_reports;  // ExceptionHandler: what `Report` sends
  return 0;
}

bool Bind(const char* dll) {
  HMODULE m = LoadLibraryA(dll);
  g_module = m;
  if (!m) {
    printf("LoadLibrary failed for %s (err %lu)\n", dll, GetLastError());
    return false;
  }
  handle = reinterpret_cast<void* (*)(int, int, const uint8_t*)>(
      GetProcAddress(m, "SIM_HandleMessage"));
  initialize = reinterpret_cast<void (*)(int (*)(int, void*))>(GetProcAddress(m, "SIM_Initialize"));
  shutdown_sim = reinterpret_cast<void (*)()>(GetProcAddress(m, "SIM_Shutdown"));
  state_digest = reinterpret_cast<uint64_t (*)()>(GetProcAddress(m, "SIM_ExtStateDigest"));
  random_state = reinterpret_cast<uint32_t (*)()>(GetProcAddress(m, "SIM_DebugRandomState"));
  if (!handle || !initialize || !shutdown_sim || !state_digest || !random_state) {
    printf("%s lacks an export mptest needs (is it a build with the lockstep surface?)\n", dll);
    return false;
  }
  return true;
}

void* Send(int32_t id, const void* p, size_t n) {
  return handle(id, static_cast<int>(n), static_cast<const uint8_t*>(p));
}
void* Send(SimMessageHash id, const void* p, size_t n) {
  return Send(static_cast<int32_t>(id), p, n);
}

std::vector<uint8_t> Payload(const SeedWorld& w, uint32_t seed, bool headless = true) {
  std::vector<uint8_t> b = oni_bench::WorldPayload(w, headless);
  memcpy(b.data() + 8, &seed, 4);  // width, height, then the seed (harness.h)
  return b;
}

void Boot(const Tables& t, const std::vector<uint8_t>& payload) {
  shutdown_sim();
  initialize(&OnSimMessage);
  Send(SimMessageHash::Elements_CreateTable, t.elements.data(), t.elements.size());
  Send(SimMessageHash::Disease_CreateTable, t.diseases.data(), t.diseases.size());
  Send(SimMessageHash::SimData_InitializeFromCells, payload.data(), payload.size());
  Send(SimMessageHash::Start, nullptr, 0);
}

void SetCadence(int32_t enabled, int32_t reserved = 0) {
  ext::SetDeterministicCadenceMessage m{enabled, reserved};
  Send(ext::kSetDeterministicCadence, &m, sizeof(m));
}

void SetSeed(uint32_t s) {
  ext::SetRandomStateMessage m{s};
  Send(ext::kSetRandomState, &m, sizeof(m));
}

void Inject(int32_t cell, int32_t species, float kg, float kelvin) {
  ext::InjectGasSpeciesMessage m{cell, species, kg, kelvin};
  Send(ext::kInjectGasSpecies, &m, sizeof(m));
}

// One NewGameFrame + PrepareGameData pair, the shape of `Game.UnsafeSim200ms`.
const GameDataUpdate* Frame(const SeedWorld& w, float dt, std::vector<uint8_t>* visible) {
  NewGameFrame f{};
  f.elapsedSeconds = dt;
  f.maxX = w.width;
  f.maxY = w.height - 1;
  Send(SimMessageHash::SimFrameManager_NewGameFrame, &f, sizeof(f));
  return static_cast<const GameDataUpdate*>(
      Send(SimMessageHash::PrepareGameData, visible->data(), visible->size()));
}

bool EventFree(const GameDataUpdate* u) {
  return u && u->numFramesProcessed == 0 && u->numSubstanceChangeInfo == 0 &&
         u->numSolidInfo == 0 && u->numLiquidChangeInfo == 0 &&
         u->numSolidSubstanceChangeInfo == 0 && u->numCallbackInfo == 0 &&
         u->numSpawnOreInfo == 0 && u->numSpawnFallingLiquidInfo == 0 &&
         u->numMassConsumedCallbacks == 0 && u->numMassEmittedCallbacks == 0 &&
         u->numUnstableCellInfo == 0 && u->numCellMeltedInfos == 0 &&
         u->numWorldDamageInfo == 0 && u->numDigInfo == 0;
}

uint64_t Fnv(uint64_t h, const void* p, size_t n) {
  const uint8_t* b = static_cast<const uint8_t*>(p);
  for (size_t i = 0; i < n; ++i) {
    h ^= b[i];
    h *= 1099511628211ULL;
  }
  return h;
}

// A vanilla-only state digest, recomputed from a published frame: vanilla's six arrays and the RNG,
// nothing of the extension layer.
uint64_t VanillaDigest(const GameDataUpdate* u, size_t n) {
  if (!u || !u->elementIdx || !u->mass || !u->temperature || !u->radiation || !u->diseaseIdx ||
      !u->diseaseCount) {
    return 0;
  }
  uint64_t h = 1469598103934665603ULL;
  h = Fnv(h, u->elementIdx, n * sizeof(u->elementIdx[0]));
  h = Fnv(h, u->mass, n * sizeof(u->mass[0]));
  h = Fnv(h, u->temperature, n * sizeof(u->temperature[0]));
  h = Fnv(h, u->radiation, n * sizeof(u->radiation[0]));
  h = Fnv(h, u->diseaseIdx, n * sizeof(u->diseaseIdx[0]));
  h = Fnv(h, u->diseaseCount, n * sizeof(u->diseaseCount[0]));
  const uint32_t rng = random_state();
  return Fnv(h, &rng, sizeof(rng));
}

struct Schedule {
  bool cadence = false;
  uint32_t idle_seed = 0;    // 0: no dt-0 frames; otherwise xorshift-driven 0..5 per real frame
  int32_t inject_cell = -1;  // >= 0: kInjectGasSpecies into this cell before frames 10, 25, 40
  int32_t inject_species = 0;
};

struct Result {
  uint64_t digest = 0;
  uint32_t rng = 0;
  int idle_frames = 0;
  int idle_not_event_free = 0;
};

// The same real-frame sequence and the same messages, whatever the schedule: a heat pulse into
// one cell before real frame 10 and another before 40. Only the dt-0 frames between real frames,
// and the masks they carry, differ.
Result RunSchedule(const Tables& t, const SeedWorld& w, const Schedule& sc, int real_frames) {
  Boot(t, Payload(w, 12345u));
  std::vector<uint8_t> mask(w.Count(), 1);
  std::vector<uint8_t> junk(w.Count(), 0);
  uint32_t r = sc.idle_seed;
  auto next = [&]() {
    r ^= r << 13;
    r ^= r >> 17;
    r ^= r << 5;
    return r;
  };
  Result out;
  if (sc.cadence) SetCadence(1);
  for (int i = 0; i < real_frames; ++i) {
    if (i == 10 || i == 40) {
      ModifyCellEnergyMessage m{};
      m.cellIdx = static_cast<int32_t>(w.Cell(w.width / 2, w.height / 3));
      m.kilojoules = 5000.0f;
      m.maxTemperature = 2000.0f;
      Send(SimMessageHash::ModifyCellEnergy, &m, sizeof(m));
    }
    if (sc.inject_cell >= 0 && (i == 10 || i == 25 || i == 40)) {
      Inject(sc.inject_cell, sc.inject_species, 0.75f, 330.0f);
    }
    const bool idling = sc.idle_seed != 0;
    // At least one before the first real frame: that is where a vanilla dt-0 frame uses up the
    // post-boot physics skip, the one place it changes the sim state rather than only when the
    // game sees it.
    const int idle = idling ? static_cast<int>(next() % 6) + (i == 0 ? 1 : 0) : 0;
    for (int k = 0; k < idle; ++k) {
      for (size_t c = 0; c < junk.size(); ++c) junk[c] = static_cast<uint8_t>(next() & 1);
      const GameDataUpdate* u = Frame(w, 0.0f, &junk);
      ++out.idle_frames;
      if (!EventFree(u)) ++out.idle_not_event_free;
    }
    Frame(w, 0.2f, &mask);
  }
  out.digest = state_digest();
  out.rng = random_state();
  return out;
}

int g_fail = 0;
long g_checks = 0;
void Check(bool ok, const char* what) {
  printf("  %s  %s\n", ok ? "PASS" : "FAIL", what);
  ++g_checks;
  if (!ok) ++g_fail;
}

// --trace: the cross-PC scenario, and a run with and without the
// worker (sim_nothread.on in the working directory). Not a check: it prints the digest every
// `every` ticks for a comparison made outside, between PCs or between builds. Cadence on
// throughout, with the extension systems a session leans on all running: a flooded cavern's
// room promoted with its air absorbed, steam and carbon dioxide injected into it (the mixture
// condenses by partial pressure and conducts with its walls and pond), hydrostatics switched
// on, FlowKeepInflow at its default 1. The closing census lines prove each system ran.
// `set_name`/`set_bits`: one more tunable row written after HydrostaticsEnabled, as raw bits
// (a changed row must move the digest, the same table must not).
int Trace(const Tables& t, const SeedWorld& w, int ticks, int every, const char* set_name,
          uint64_t set_bits) {
  auto tunable_index = reinterpret_cast<int32_t (*)(const char*)>(
      GetProcAddress(g_module, "SIM_ExtTunableIndex"));
  auto mix_census = reinterpret_cast<int32_t (*)(double*, int32_t)>(
      GetProcAddress(g_module, "SIM_DebugMixturePhaseCensus"));
  auto hydro_census = reinterpret_cast<int32_t (*)(double*, int32_t)>(
      GetProcAddress(g_module, "SIM_DebugHydrostaticCensus"));
  auto room_owned = reinterpret_cast<int32_t (*)(int32_t)>(
      GetProcAddress(g_module, "SIM_DebugRoomOwned"));
  auto version = reinterpret_cast<const char* (*)()>(GetProcAddress(g_module, "SIM_Version"));
  if (!tunable_index || !mix_census || !hydro_census || !room_owned) {
    printf("trace: the DLL lacks a census or tunable export\n");
    return 2;
  }
  const int32_t steam = t.IndexOf(oni_bench::kSteam);
  const int32_t co2 = t.IndexOf(oni_bench::kCarbonDioxide);
  const int32_t water = t.IndexOf(oni_bench::kWater);
  // The first cavern gas cell (below the surface) with standing water within six cells under it.
  const int surface = w.height * 62 / 100;
  int32_t cavern = -1;
  for (int y = 2; y < surface && cavern < 0; ++y) {
    for (int x = 1; x < w.width - 1 && cavern < 0; ++x) {
      const uint16_t e = w.element[static_cast<size_t>(w.Cell(x, y))];
      if (e != t.IndexOf(oni_bench::kOxygen) && e != co2) continue;
      for (int d = 1; d <= 6 && y - d >= 0; ++d) {
        if (w.element[static_cast<size_t>(w.Cell(x, y - d))] == water) {
          cavern = w.Cell(x, y);
          break;
        }
      }
    }
  }
  if (steam < 0 || co2 < 0 || cavern < 0) {
    printf("trace: no steam or carbon dioxide in the table, or no flooded cavern\n");
    return 2;
  }
  FILE* marker = fopen("sim_nothread.on", "rb");
  printf("trace: %s  worker %s  cavern cell %d  ticks %d every %d\n",
         version ? version() : "?", marker ? "OFF (sim_nothread.on)" : "on", cavern, ticks, every);
  if (marker) fclose(marker);

  // Not headless, as the game is: a headless world delivers no condensate (mixture_phase.h).
  Boot(t, Payload(w, 12345u, false));
  SetCadence(1);
  int32_t hydro = tunable_index("HydrostaticsEnabled");
  if (hydro < 0) hydro = tunable_index("hydrostatics_enabled");
  ext::SetTunableMessage tm{hydro, 0u, 1u};
  const int32_t* applied =
      hydro >= 0 ? static_cast<const int32_t*>(Send(ext::kSetTunable, &tm, sizeof(tm))) : nullptr;
  if (!applied || *applied != 0) {
    printf("trace: HydrostaticsEnabled row %d not applied (%d)\n", hydro, applied ? *applied : -1);
    return 2;
  }
  if (set_name) {
    const int32_t row = tunable_index(set_name);
    ext::SetTunableMessage sm{row, 0u, set_bits};
    const int32_t* ok =
        row >= 0 ? static_cast<const int32_t*>(Send(ext::kSetTunable, &sm, sizeof(sm))) : nullptr;
    if (!ok || *ok != 0) {
      printf("trace: tunable %s (row %d) not applied (%d)\n", set_name, row, ok ? *ok : -1);
      return 2;
    }
    printf("trace: tunable %s (row %d) = bits %llx\n", set_name, row,
           (unsigned long long)set_bits);
  }
  std::vector<uint8_t> mask(w.Count(), 1);
  for (int i = 1; i <= ticks; ++i) {
    if (i == 5) {
      ext::PromoteRoomAbsorbMessage pm{cavern};
      Send(ext::kPromoteRoomAbsorb, &pm, sizeof(pm));
    }
    if (i >= 10 && (i - 10) % 200 == 0) Inject(cavern, steam, 2.0f, 360.0f);
    if (i >= 20 && (i - 20) % 300 == 0) Inject(cavern, co2, 1.0f, 350.0f);
    Frame(w, 0.2f, &mask);
    if (i % every == 0) {
      printf("  tick %5d  digest %016llx  rng %08x\n", i, (unsigned long long)state_digest(),
             random_state());
    }
  }
  double mix[ext::kMixturePhaseCensusFields] = {};
  double hyd[17] = {};
  mix_census(mix, ext::kMixturePhaseCensusFields);
  hydro_census(hyd, 17);
  printf("  room promoted %d | condensed %.6g kg in %.0f drops, refused %.6g kg | hydrostatic "
         "passes %.0f, face moves %.0f\n",
         room_owned(cavern), mix[ext::kMixturePhaseCensusCondensedKg],
         mix[ext::kMixturePhaseCensusDrops], mix[ext::kMixturePhaseCensusRefusedKg],
         hyd[ext::kHydroCensusPasses],
         hyd[ext::kHydroCensusFaceMoves]);
  shutdown_sim();
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IONBF, 0);
  const char* dll = "../sim/build/SimDLL.dll";
  const char* corpus = nullptr;
  const char* goldens_path = "GOLDENS.txt";
  bool record_goldens = false;
  int trace_ticks = 0, trace_every = 100;
  const char* set_name = nullptr;
  uint64_t set_bits = 0;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--corpus") && i + 1 < argc) {
      corpus = argv[++i];
    } else if (!strcmp(argv[i], "--trace") && i + 1 < argc) {
      trace_ticks = atoi(argv[++i]);
    } else if (!strcmp(argv[i], "--set-bits") && i + 2 < argc) {
      set_name = argv[++i];
      set_bits = strtoull(argv[++i], nullptr, 16);
    } else if (!strcmp(argv[i], "--every") && i + 1 < argc) {
      trace_every = atoi(argv[++i]);
    } else if (!strcmp(argv[i], "--goldens") && i + 1 < argc) {
      goldens_path = argv[++i];
    } else if (!strcmp(argv[i], "--record-goldens")) {
      record_goldens = true;
    } else if (i == 1 && strncmp(argv[i], "--", 2) != 0) {
      dll = argv[i];
    }
  }
  if (!corpus) {
    printf("usage: mptest.exe [SimDLL.dll] --corpus <sim_corpus.bin> [--goldens GOLDENS.txt] "
           "[--record-goldens] | [--trace TICKS [--every N] [--set-bits TUNABLE HEX]]\n");
    return 2;
  }
  if (!Bind(dll)) return 2;
  Tables t;
  if (!oni_bench::LoadTables(corpus, &t)) return 2;
  // Gas pockets in rock: the shuffle draws on every gas cell every substep.
  const SeedWorld w = oni_bench::Asteroid(t, 128, 96);
  std::vector<uint8_t> mask(w.Count(), 1);
  const int kFrames = 80;
  if (trace_ticks > 0) return Trace(t, w, trace_ticks, trace_every > 0 ? trace_every : 100, set_name,
                                    set_bits);

  // An oxygen cell in the open air above the surface (harness.h Asteroid: columns whose x / 17
  // is even hold oxygen there). Looked up, not assumed: a changed generator fails loudly here.
  const int32_t oxygen = t.IndexOf(oni_bench::kOxygen);
  const int32_t air_cell = w.Cell(8, w.height * 62 / 100 + 2);
  if (oxygen < 0 || w.element[static_cast<size_t>(air_cell)] != oxygen) {
    printf("mptest: no oxygen at the injection cell (harness.h Asteroid changed?)\n");
    return 2;
  }

  printf("seed\n");
  {
    auto run = [&](uint32_t boot_seed, bool set, uint32_t s) {
      Boot(t, Payload(w, boot_seed));
      if (set) SetSeed(s);
      for (int i = 0; i < kFrames; ++i) Frame(w, 0.2f, &mask);
      return Result{state_digest(), random_state(), 0, 0};
    };
    const Result a = run(111u, false, 0), b = run(222u, false, 0);
    const Result as = run(111u, true, 777u), bs = run(222u, true, 777u), cs = run(777u, false, 0);
    printf("    boot 111: %016llx rng %08x | boot 222: %016llx rng %08x\n",
           (unsigned long long)a.digest, a.rng, (unsigned long long)b.digest, b.rng);
    printf("    111+set 777: %016llx | 222+set 777: %016llx | boot 777: %016llx\n",
           (unsigned long long)as.digest, (unsigned long long)bs.digest,
           (unsigned long long)cs.digest);
    Check(a.digest != b.digest, "control: different boot seeds diverge");
    Check(as.digest == bs.digest && as.rng == bs.rng, "kSetRandomState: both boots agree");
    Check(as.digest == cs.digest, "kSetRandomState: equals booting on that seed");
  }

  printf("cadence\n");
  {
    Schedule off_a, off_b, on_a, on_b;
    off_b.idle_seed = 0x1234567u;
    on_a.cadence = on_b.cadence = true;
    on_b.idle_seed = 0x1234567u;
    Schedule on_c = on_b;
    on_c.idle_seed = 0xBEEF01u;
    const Result ra = RunSchedule(t, w, off_a, kFrames), rb = RunSchedule(t, w, off_b, kFrames);
    const Result ca = RunSchedule(t, w, on_a, kFrames), cb = RunSchedule(t, w, on_b, kFrames),
                 cc = RunSchedule(t, w, on_c, kFrames);
    printf("    off: no idle %016llx | %d idle %016llx\n", (unsigned long long)ra.digest,
           rb.idle_frames, (unsigned long long)rb.digest);
    printf("    on:  no idle %016llx | %d idle %016llx | %d idle %016llx\n",
           (unsigned long long)ca.digest, cb.idle_frames, (unsigned long long)cb.digest,
           cc.idle_frames, (unsigned long long)cc.digest);
    // The control is on what the game observes, not on the final state. With the mode off the
    // DIGEST does move with the dt-0 frames here, where a vanilla-only digest does not: the
    // vanilla half (recomputed from the published frame) is
    // identical across the patterns and only the extension half differs, which carries the
    // visibility masks those frames hand over. With it on, the vanilla half reads
    // b82abd7fe06ada58 with the cadence on.
    printf("    off: sim state %s across idle patterns (informational)\n",
           ra.digest == rb.digest ? "identical" : "DIFFERS");
    Check(rb.idle_not_event_free == rb.idle_frames && rb.idle_frames > 0,
          "control: mode off, every dt-0 frame hands the game a processed frame");
    Check(ca.digest == cb.digest && cb.digest == cc.digest && ca.rng == cc.rng,
          "mode on: result independent of dt-0 frames and their masks");
    Check(cb.idle_not_event_free == 0 && cc.idle_not_event_free == 0 && cb.idle_frames > 0,
          "mode on: every dt-0 frame publishes numFramesProcessed 0 and no events");
  }

  printf("switch timing\n");
  {
    // Switch-on after frames have run on the pipelined worker is refused, and the mode stays
    // off; switch-on right after a boot is accepted. (Under sim_nothread.on there is no
    // pipeline and the switch is always accepted; this run uses the worker.)
    Boot(t, Payload(w, 12345u));
    for (int i = 0; i < 5; ++i) Frame(w, 0.2f, &mask);
    const int before = g_reports;
    SetCadence(1);
    const GameDataUpdate* u = Frame(w, 0.0f, &mask);
    Check(g_reports - before == 1 && u && u->numFramesProcessed != 0,
          "switch-on with a frame in flight: reported, mode stays off");
    Boot(t, Payload(w, 12345u));
    const int before2 = g_reports;
    SetCadence(1);
    Frame(w, 0.2f, &mask);
    u = Frame(w, 0.0f, &mask);
    Check(g_reports == before2 && EventFree(u), "switch-on right after boot: accepted");
    SetCadence(0);
    Frame(w, 0.2f, &mask);
    u = Frame(w, 0.0f, &mask);
    Check(g_reports == before2 && u && u->numFramesProcessed != 0,
          "switch-off mid-run: accepted, vanilla dt-0 frames again");
  }

  printf("payload\n");
  {
    Boot(t, Payload(w, 12345u));
    const int before = g_reports;
    SetCadence(2);
    SetCadence(1, 7);
    Send(ext::kSetDeterministicCadence, "\x01\x00", 2);
    Check(g_reports - before == 3, "three bad payloads, three reports");
    // Mode must still be off: a dt-0 frame in vanilla reports numFramesProcessed 1.
    const GameDataUpdate* u = Frame(w, 0.2f, &mask);
    u = Frame(w, 0.0f, &mask);
    Check(u && u->numFramesProcessed != 0, "bad payloads left the mode off");
  }

  printf("ext messages in flight\n");
  {
    Schedule plain, on_a, on_b, on_c;
    plain.cadence = on_a.cadence = on_b.cadence = on_c.cadence = true;
    on_a.inject_cell = on_b.inject_cell = on_c.inject_cell = air_cell;
    on_a.inject_species = on_b.inject_species = on_c.inject_species = oxygen;
    on_b.idle_seed = 0x1234567u;
    on_c.idle_seed = 0xBEEF01u;
    const Result rp = RunSchedule(t, w, plain, kFrames);
    const Result ra = RunSchedule(t, w, on_a, kFrames), rb = RunSchedule(t, w, on_b, kFrames),
                 rc = RunSchedule(t, w, on_c, kFrames);
    printf("    on, no inject: %016llx\n", (unsigned long long)rp.digest);
    printf("    on, inject: no idle %016llx | %d idle %016llx | %d idle %016llx\n",
           (unsigned long long)ra.digest, rb.idle_frames, (unsigned long long)rb.digest,
           rc.idle_frames, (unsigned long long)rc.digest);
    Check(ra.digest != rp.digest, "control: the injections reach the state");
    Check(ra.digest == rb.digest && rb.digest == rc.digest && ra.rng == rc.rng,
          "mode on, ext messages in flight: result independent of dt-0 frames");
    Check(rb.idle_not_event_free == 0 && rc.idle_not_event_free == 0 && rb.idle_frames > 0,
          "mode on, ext messages in flight: every dt-0 frame publishes no events");
  }

  printf("digest covers the extension state\n");
  {
    // Cadence on, so each real frame runs to completion before PrepareGameData returns and the
    // frame it hands back is the state the digest reads.
    struct Snap {
      uint64_t vanilla = 0, ext = 0;
    };
    auto run = [&](bool inject) {
      Boot(t, Payload(w, 12345u));
      SetCadence(1);
      const GameDataUpdate* u = nullptr;
      for (int i = 0; i < 6; ++i) u = Frame(w, 0.2f, &mask);
      // An empty injection: it activates the mixture layer and claims a slot (species and
      // occupied bit) but adds no mass, so the temperature blend is skipped. Any real mass
      // does reach vanilla's arrays a frame later through the mixing pass (measured: a gram at
      // the cell's published temperature moved them), so it could not isolate the ext half.
      if (inject) Inject(air_cell, oxygen, 0.0f, 300.0f);
      // Two frames: a message sent before frame N is applied by frame N + 1 (simdll.cpp's
      // queue/active rotation, the same one frame vanilla's pipeline gives every message).
      Frame(w, 0.2f, &mask);
      u = Frame(w, 0.2f, &mask);
      return Snap{VanillaDigest(u, w.Count()), state_digest()};
    };
    const Snap a = run(false), b = run(true), a2 = run(false);
    printf("    plain: vanilla %016llx ext %016llx | inject: vanilla %016llx ext %016llx\n",
           (unsigned long long)a.vanilla, (unsigned long long)a.ext,
           (unsigned long long)b.vanilla, (unsigned long long)b.ext);
    Check(a.ext == a2.ext && a.vanilla == a2.vanilla && a.ext != 0,
          "control: the same run twice, the same digests");
    Check(a.vanilla == b.vanilla && a.vanilla != 0,
          "premise: the mixture-only change leaves vanilla's arrays and the RNG unchanged");
    Check(a.ext != b.ext, "SIM_ExtStateDigest moves with the mixture-only change");
  }

  printf("vanilla lock\n");
  {
    auto lock_state = reinterpret_cast<int32_t (*)()>(GetProcAddress(g_module, "SIM_ExtVanillaLock"));
    auto tunable_count = reinterpret_cast<int32_t (*)()>(GetProcAddress(g_module, "SIM_ExtTunableCount"));
    auto tunable_index = reinterpret_cast<int32_t (*)(const char*)>(
        GetProcAddress(g_module, "SIM_ExtTunableIndex"));
    auto tunable_get = reinterpret_cast<int32_t (*)(int32_t, uint64_t*)>(
        GetProcAddress(g_module, "SIM_ExtTunableGet"));
    auto begin_save = reinterpret_cast<uint8_t* (*)(int*, int, int)>(
        GetProcAddress(g_module, "SIM_BeginSave"));
    auto promote = reinterpret_cast<int32_t (*)(int32_t, float*)>(
        GetProcAddress(g_module, "SIM_PromoteRoomWithGas"));
    if (!lock_state || !tunable_count || !tunable_index || !tunable_get || !begin_save || !promote) {
      Check(false, "the DLL exports the vanilla lock, the tunable table, BeginSave and promotion");
    } else {
      auto lock = [&](int32_t enabled, int32_t reserved = 0) {
        ext::SetVanillaLockMessage m{enabled, reserved};
        const int32_t* r = static_cast<const int32_t*>(Send(ext::kSetVanillaLock, &m, sizeof(m)));
        return r ? *r : -1;
      };
      auto set_row = [&](const char* name, uint64_t bits) {
        ext::SetTunableMessage m{tunable_index(name), 0u, bits};
        const int32_t* r = static_cast<const int32_t*>(Send(ext::kSetTunable, &m, sizeof(m)));
        return r ? *r : -1;
      };
      auto row = [&](const char* name) {
        uint64_t bits = ~0ull;
        tunable_get(tunable_index(name), &bits);
        return bits;
      };
      auto table = [&]() {
        std::vector<uint64_t> v(static_cast<size_t>(tunable_count()), 0);
        for (int32_t i = 0; i < tunable_count(); ++i) tunable_get(i, &v[static_cast<size_t>(i)]);
        return v;
      };
      auto save = [&]() {
        int n = 0;
        const uint8_t* p = begin_save(&n, 0, 0);
        return p && n > 0 ? std::vector<uint8_t>(p, p + n) : std::vector<uint8_t>();
      };
      auto load = [&](const std::vector<uint8_t>& b) {
        return Send(SimMessageHash::Load, b.data(), b.size()) != nullptr;
      };

      // V1: the profile in, the player's table back out. A changed RoomMixingRate stands for a
      // table a mod or the player set before the session.
      Boot(t, Payload(w, 12345u));
      const int32_t set_ok = set_row("RoomMixingRate", 0x3E800000u);
      const std::vector<uint64_t> before = table();
      const int32_t on = lock(1);
      const int32_t again = lock(1);  // a second lock must not overwrite the saved table
      printf("    lock %d (again %d) state %d | FlowKeepInflow %llu RoomMixingRate %llx "
             "MixtureCondensation %llu\n",
             on, again, lock_state(), (unsigned long long)row("FlowKeepInflow"),
             (unsigned long long)row("RoomMixingRate"),
             (unsigned long long)row("MixtureCondensation"));
      Check(set_ok == 0 && on == 0 && again == 0 && lock_state() == 1 &&
                row("FlowKeepInflow") == 0 && row("MixtureCondensation") == 0 &&
                row("RoomMixingRate") == 0x3E4CCCCDu,
            "lock: the vanilla profile replaces the table (FlowKeepInflow 0, custom passes off, "
            "every row stock)");
      const int32_t refused = set_row("HydrostaticsEnabled", 1u);
      Check(refused == ext::kExtRefusalVanillaLock && row("HydrostaticsEnabled") == 0,
            "lock: kSetTunable is refused with kExtRefusalVanillaLock and the table holds");
      const int32_t bad = lock(2);
      Check(bad == ext::kExtRefusalReservedBits && lock_state() == 1,
            "lock: a bad payload is refused and the lock holds");
      const int32_t off = lock(0);
      Check(off == 0 && lock_state() == 0 && table() == before,
            "unlock: the table from before the lock comes back exactly");
      set_row("RoomMixingRate", 0x3E4CCCCDu);

      // V2: custom writes change nothing. The same run with and without an injection and a
      // promotion, locked and (the control) not.
      auto run = [&](bool locked, bool write, int32_t* promoted) {
        Boot(t, Payload(w, 12345u));
        SetCadence(1);
        if (locked) lock(1);
        for (int i = 0; i < 6; ++i) Frame(w, 0.2f, &mask);
        if (write) {
          Inject(air_cell, oxygen, 0.75f, 330.0f);
          float moved = 0.0f;
          const int32_t r = promote(air_cell, &moved);
          if (promoted) *promoted = r;
        }
        Frame(w, 0.2f, &mask);
        Frame(w, 0.2f, &mask);
        const uint64_t d = state_digest();
        if (locked) lock(0);
        return d;
      };
      int32_t promoted_open = 0, promoted_locked = 0;
      const uint64_t open_plain = run(false, false, nullptr);
      const uint64_t open_write = run(false, true, &promoted_open);
      const uint64_t locked_plain = run(true, false, nullptr);
      const uint64_t locked_write = run(true, true, &promoted_locked);
      printf("    open: plain %016llx write %016llx (promote %d) | locked: plain %016llx write "
             "%016llx (promote %d)\n",
             (unsigned long long)open_plain, (unsigned long long)open_write, promoted_open,
             (unsigned long long)locked_plain, (unsigned long long)locked_write, promoted_locked);
      Check(open_plain != open_write && promoted_open == 1,
            "control: unlocked, the injection and the promotion move the state");
      Check(locked_plain == locked_write,
            "lock: kInjectGasSpecies is refused and the state is untouched");
      Check(promoted_locked == -1, "lock: SIM_PromoteRoomWithGas refuses (-1)");

      // Multiplayer's own messages pass: the seed (two boots agree after it) and the cadence (a
      // dt-0 frame hands back an empty republish).
      auto seeded = [&](uint32_t boot_seed) {
        Boot(t, Payload(w, boot_seed));
        lock(1);
        SetSeed(777u);
        SetCadence(1);
        const bool idle_empty = EventFree(Frame(w, 0.0f, &mask));
        for (int i = 0; i < 20; ++i) Frame(w, 0.2f, &mask);
        const uint64_t d = state_digest();
        lock(0);
        return std::make_pair(d, idle_empty);
      };
      const auto s1 = seeded(111u), s2 = seeded(222u);
      Check(s1.first == s2.first, "lock: kSetRandomState passes (two boots agree after it)");
      Check(s1.second && s2.second, "lock: kSetDeterministicCadence passes (the idle frame is empty)");

      // V3: a save carrying the gas mixture is refused while locked, a plain one is not.
      Boot(t, Payload(w, 12345u));
      Inject(air_cell, oxygen, 0.75f, 330.0f);
      Frame(w, 0.2f, &mask);
      Frame(w, 0.2f, &mask);
      const std::vector<uint8_t> mixed = save();
      Boot(t, Payload(w, 12345u));
      Frame(w, 0.2f, &mask);
      const std::vector<uint8_t> plain = save();
      lock(1);
      const int reports = g_reports;
      const bool plain_locked = load(plain);
      const bool mixed_locked = load(mixed);
      const bool reported = g_reports > reports;
      lock(0);
      const bool mixed_open = load(mixed);
      printf("    blobs: plain %zu bytes, mixed %zu | locked: plain %d mixed %d | open: mixed %d\n",
             plain.size(), mixed.size(), plain_locked, mixed_locked, mixed_open);
      Check(plain_locked, "lock: a save with no custom state loads");
      Check(!mixed_locked && reported, "lock: a save carrying the gas mixture is rejected and reported");
      Check(mixed_open, "control: unlocked, the same save loads");
    }
  }

  shutdown_sim();
  printf("\nmptest: %s (%d failure%s)\n", g_fail ? "FAIL" : "PASS", g_fail, g_fail == 1 ? "" : "s");
  const bool goldens_ok =
      goldens::CheckCount(goldens_path, "mptest.checks", g_checks, record_goldens, nullptr);
  return (g_fail == 0 && goldens_ok) ? 0 : 1;
}
