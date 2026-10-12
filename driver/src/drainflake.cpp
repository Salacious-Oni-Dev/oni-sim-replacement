// drainflake: does a cell drained with ext::kRemoveVanillaMass STAY drained when only that one
// cell of a promoted room is drained?
//
// The live symptom (a Mod 1 breathing test, about one run in ten): the test sends
// kPromoteRoom + kRemoveVanillaMass(1e6) + kInjectGasSpecies for the one cell a duplicant
// stands in. Usually the cell's published vanilla mass reads 0 two frames later. Sometimes it
// reads a NEW non-zero oxygen mass instead, and then never changes again.
//
// The mechanism this tool exists to show, read out of sim/physics.h:
//
//   1. The drain leaves the cell as Oxygen at mass 0 (`ApplyRemoveVanillaMass` touches mass
//      only), and promotes its room.
//   2. `StepPostProcess` reaches the cell in the same frame's first substep. Its gas branch
//      captures the element (Oxygen), `EvaporateWisp` clears the cell to Vacuum, and the turn
//      then CONTINUES with the captured element -- Klei's own fall-through, kept for the
//      random stream -- into `GasShuffle`.
//   3. `GasShuffle` passes its 0.9 gate one time in ten and then swaps the cell with a gas
//      neighbour that wins a 0.5 coin: the neighbour's whole oxygen PhaseEntry lands in the
//      drained cell and the neighbour is left as the vacuum.
//   4. Every vanilla gas MOVER is gated off an owned room (StepGasPressure,
//      StepGasDisplacement), so nothing ever moves that oxygen out again or refills the
//      neighbour. `StepPostProcess` is the one gas kernel with no promotion gate.
//
// Expected rate with both neighbours gas: 0.1 * (1 - 0.5 * 0.5) = 7.5 % of drains, plus the
// rarer third candidate. A room drained WHOLE has no gas neighbour to swap with and cannot
// show it, which is why only a rig that drains one cell at a time ever did.
//
// Arms:
//   single     the rig's shape: one cell of a 5x3 oxygen room, 0.2 s frames
//   jitter     the same with frame lengths drawn from 6..60 ms and a MassConsumption on the
//              cell every frame -- the two things the live failure had that the first offline
//              experiment did not. If the rate matches `single`, frame timing is not the cause.
//   wholeroom  every cell of the room drained in the same batch
//
// Exit code 1 if any `single` or `jitter` trial ends undrained, so this is a regression test
// once the gate exists and a measurement until then.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "../../abi/sim_abi_ext.h"
#include "simhost.h"

using namespace simhost;
using namespace oni_sim;

namespace {

float (*sim_debug_gas_mass)(int32_t, int32_t) = nullptr;
int32_t (*sim_debug_room_owned)(int32_t) = nullptr;

constexpr int kW = 9, kH = 7;
// The room: x 2..6, y 2..4. One ring of granite inside the grid border on every side, the same
// margin vftest's promotion arms keep.
constexpr int kRoomX0 = 2, kRoomX1 = 6, kRoomY0 = 2, kRoomY1 = 4;
constexpr int kTarget = 3 * kW + 4;  // the room's centre cell

struct World {
  std::vector<uint16_t> element;
  std::vector<float> mass;
  std::vector<float> temperature;
};

void SendWorld(const World& w) {
  Writer b;
  b.Put<int32_t>(kW);
  b.Put<int32_t>(kH);
  b.Put<uint32_t>(12345u);
  b.PutBool(false);  // radiation
  b.PutBool(true);   // headless
  for (size_t i = 0; i < w.element.size(); ++i) {
    Cell c{};
    c.elementIdx = w.element[i];
    c.mass = w.mass[i];
    c.temperature = w.temperature[i];
    c.insulation = 255;
    b.PutRaw(&c, sizeof(Cell));
  }
  for (size_t i = 0; i < w.element.size(); ++i) {
    DiseaseCell d{};
    d.diseaseIdx = 0xFF;
    b.PutRaw(&d, sizeof(DiseaseCell));
  }
  for (size_t i = 0; i < w.element.size(); ++i) {
    SimBackwall bw{};
    b.PutRaw(&bw, sizeof(SimBackwall));
  }
  Send(SimMessageHash::SimData_InitializeFromCells, b);
}

const GameDataUpdate* Tick(float elapsed, std::vector<uint8_t>* visible) {
  NewGameFrame f{};
  f.elapsedSeconds = elapsed;
  f.minX = 0;
  f.minY = 0;
  f.maxX = kW;
  f.maxY = kH - 1;
  sim_handle_message(static_cast<int32_t>(SimMessageHash::SimFrameManager_NewGameFrame),
                     sizeof(NewGameFrame), reinterpret_cast<const uint8_t*>(&f));
  return static_cast<const GameDataUpdate*>(
      sim_handle_message(static_cast<int32_t>(SimMessageHash::PrepareGameData),
                         static_cast<int>(visible->size()), visible->data()));
}

template <typename T>
void SendExt(int32_t id, const T& m) {
  sim_handle_message(id, static_cast<int>(sizeof(m)), reinterpret_cast<const uint8_t*>(&m));
}

// The harness's own generator, for frame lengths only. Not the sim's: that one is seeded per
// trial through kSetRandomState so a failing trial can be replayed by number.
uint32_t g_lcg = 1;
float NextUnit() {
  g_lcg = g_lcg * 1664525u + 1013904223u;
  return static_cast<float>((g_lcg >> 8) & 0xFFFFu) / 65536.0f;
}

enum class Arm { kSingle, kJitter, kWholeRoom };

struct Outcome {
  bool undrained = false;        // the target's published vanilla mass ended above zero
  bool neighbour_vacuum = false; // and a neighbour that was oxygen ended as empty vacuum
  bool owned = false;
  float final_mass = 0.0f;
  float mixture_kg = 0.0f;
};

Outcome RunTrial(const Tables& t, Arm arm, uint32_t seed, uint16_t oxygen, uint16_t granite,
                 uint16_t vacuum) {
  sim_shutdown();
  sim_initialize(&DefaultMessageHandler);

  World w;
  const size_t n = static_cast<size_t>(kW) * kH;
  w.element.assign(n, granite);
  w.mass.assign(n, 2000.0f);
  w.temperature.assign(n, 300.0f);
  for (int y = kRoomY0; y <= kRoomY1; ++y) {
    for (int x = kRoomX0; x <= kRoomX1; ++x) {
      const int c = y * kW + x;
      w.element[c] = oxygen;
      // Breathable air at about the live run's 1.78 kg, a little different in every cell so a
      // swapped-in mass is recognisably somebody else's.
      w.mass[c] = 1.70f + 0.01f * static_cast<float>((y - kRoomY0) * 5 + (x - kRoomX0));
    }
  }
  SendRaw(SimMessageHash::Elements_CreateTable, t.elements);
  SendRaw(SimMessageHash::Disease_CreateTable, t.diseases);
  SendWorld(w);
  SendEmpty(SimMessageHash::Start);

  std::vector<uint8_t> visible;
  const bool jitter = arm == Arm::kJitter;
  g_lcg = seed * 2654435761u + 1u;
  auto frame = [&]() { return jitter ? 0.006f + 0.054f * NextUnit() : 0.2f; };
  auto breathe = [&]() {
    if (!jitter) return;
    MassConsumptionMessage m{};
    m.cellIdx = kTarget;
    m.callbackIdx = -1;
    m.mass = 0.0047f;
    m.elementIdx = oxygen;
    m.radius = 1;
    m.height = 0;
    SendExt(static_cast<int32_t>(SimMessageHash::MassConsumption), m);
  };

  // The "first frame does nothing" head start, then a few running frames so the room is in the
  // state a live one is in: flowing a little, every cell still oxygen.
  const GameDataUpdate* g = nullptr;
  for (int i = 0; i < 4; ++i) {
    breathe();
    g = Tick(frame(), &visible);
  }

  // The sim's random stream for this trial. Queued with the batch below and applied in the same
  // drain, before the frame's first substep.
  SendExt(ext::kSetRandomState, ext::SetRandomStateMessage{seed * 747796405u + 2891336453u});

  // The rig's three messages, in the rig's order.
  SendExt(ext::kPromoteRoom, ext::PromoteRoomMessage{kTarget});
  if (arm == Arm::kWholeRoom) {
    for (int y = kRoomY0; y <= kRoomY1; ++y) {
      for (int x = kRoomX0; x <= kRoomX1; ++x) {
        SendExt(ext::kRemoveVanillaMass, ext::RemoveVanillaMassMessage{y * kW + x, 1000000.0f});
      }
    }
  } else {
    SendExt(ext::kRemoveVanillaMass, ext::RemoveVanillaMassMessage{kTarget, 1000000.0f});
  }
  SendExt(ext::kInjectGasSpecies,
          ext::InjectGasSpeciesMessage{kTarget, static_cast<int32_t>(oxygen), 5.0f, 300.0f});

  // Twelve frames: the batch is drained by the first, published by the second, and the rest
  // are there to show the reading does not move afterwards in either outcome.
  float settled = -1.0f;
  bool moved_after_settling = false;
  for (int i = 0; i < 12 && g; ++i) {
    breathe();
    g = Tick(frame(), &visible);
    if (g && i == 3) settled = g->mass[kTarget];
    if (g && i > 3 && g->mass[kTarget] != settled) moved_after_settling = true;
  }

  Outcome o;
  if (!g) return o;
  o.final_mass = g->mass[kTarget];
  o.undrained = o.final_mass > 0.0f || moved_after_settling;
  o.owned = sim_debug_room_owned(kTarget) == 1;
  o.mixture_kg = sim_debug_gas_mass(kTarget, oxygen);
  if (arm != Arm::kWholeRoom) {
    const int neighbours[4] = {kTarget - 1, kTarget + 1, kTarget - kW, kTarget + kW};
    for (const int c : neighbours) {
      if (g->elementIdx[c] == vacuum && g->mass[c] == 0.0f) o.neighbour_vacuum = true;
    }
  }
  return o;
}

int RunArm(const Tables& t, Arm arm, const char* name, int trials, uint16_t oxygen,
           uint16_t granite, uint16_t vacuum, bool verbose) {
  int undrained = 0, with_vacuum_neighbour = 0, not_owned = 0;
  for (int s = 0; s < trials; ++s) {
    const Outcome o = RunTrial(t, arm, static_cast<uint32_t>(s), oxygen, granite, vacuum);
    if (!o.owned) ++not_owned;
    if (!o.undrained) continue;
    ++undrained;
    if (o.neighbour_vacuum) ++with_vacuum_neighbour;
    if (verbose) {
      printf("  %s seed %d: vanilla mass %.6f kg, mixture O2 %.3f kg, neighbour left as "
             "vacuum: %s\n",
             name, s, o.final_mass, o.mixture_kg, o.neighbour_vacuum ? "yes" : "no");
    }
  }
  printf("%-10s %d of %d trials ended with vanilla mass in the drained cell (%.1f %%); "
         "%d of those left a neighbour as empty vacuum; room not owned in %d\n",
         name, undrained, trials, 100.0 * undrained / trials, with_vacuum_neighbour, not_owned);
  return undrained;
}

}  // namespace

int main(int argc, char** argv) {
  const char* dll = "../sim/build/SimDLL.dll";
  const char* corpus = nullptr;
  int trials = 400;
  bool verbose = false;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--dll") && i + 1 < argc) dll = argv[++i];
    if (!strcmp(argv[i], "--corpus") && i + 1 < argc) corpus = argv[++i];
    if (!strcmp(argv[i], "--trials") && i + 1 < argc) trials = atoi(argv[++i]);
    if (!strcmp(argv[i], "--verbose")) verbose = true;
  }
  if (!corpus || trials <= 0) {
    printf("usage: drainflake --corpus <corpus.bin> [--dll path] [--trials N] [--verbose]\n");
    return 1;
  }
  if (!Bind(dll)) return 1;
  sim_debug_gas_mass = reinterpret_cast<float (*)(int32_t, int32_t)>(
      GetProcAddress(g_sim, "SIM_DebugGasMass"));
  sim_debug_room_owned = reinterpret_cast<int32_t (*)(int32_t)>(
      GetProcAddress(g_sim, "SIM_DebugRoomOwned"));
  if (!sim_debug_gas_mass || !sim_debug_room_owned) {
    printf("SIM_DebugGasMass / SIM_DebugRoomOwned not exported by %s\n", dll);
    return 1;
  }
  Tables t;
  if (!LoadTables(corpus, &t)) return 1;
  const int32_t oxygen = t.IndexOf(kOxygen);
  const int32_t granite = t.IndexOf(kGranite);
  const int32_t vacuum = t.IndexOf(kVacuum);
  if (oxygen < 0 || granite < 0 || vacuum < 0) {
    printf("Oxygen, Granite or Vacuum is not in the element table\n");
    return 1;
  }

  sim_initialize(&DefaultMessageHandler);
  const uint16_t o = static_cast<uint16_t>(oxygen);
  const uint16_t gr = static_cast<uint16_t>(granite);
  const uint16_t v = static_cast<uint16_t>(vacuum);
  const int single = RunArm(t, Arm::kSingle, "single", trials, o, gr, v, verbose);
  const int jitter = RunArm(t, Arm::kJitter, "jitter", trials, o, gr, v, verbose);
  const int whole = RunArm(t, Arm::kWholeRoom, "wholeroom", trials, o, gr, v, verbose);
  sim_shutdown();

  const bool ok = single == 0 && jitter == 0 && whole == 0;
  printf("drainflake: %s\n", ok ? "PASS (every drained cell stayed drained)"
                                : "FAIL (a drained cell got vanilla mass back)");
  return ok ? 0 : 1;
}
