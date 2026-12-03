// Input trace for multiplayer desync hunting (diagnostic, off unless asked for).
//
// A multiplayer desync can show as ONE cell's temperature 1 ulp apart with every other digest
// column equal. Two causes are possible and they need different fixes: the two machines handed
// this DLL different inputs (the game side), or the same inputs and got different outputs (this
// DLL on two CPUs). This trace records every input, so pairing the two machines' files says
// which.
//
// ON WHEN `sim_msgtrace/` EXISTS in the working directory (the game root), the same convention as
// `sim_nothread.on`; nothing is written and nothing is checked again otherwise. Records every
// `SIM_HandleMessage` call (`SIM_HandleMessages` arrives here once per element) and every
// ConduitTemperatureManager export, in arrival order, from the game thread.
//
// Files: `sim_msgtrace/l<load>-s<segment>.bin`. `load` counts Load and Start messages, so each
// multiplayer epoch (each reload) gets its own run of files and seq restarts at 0 with it.
// A segment closes at kSegmentBytes and only the newest kKeepSegments of a load are kept, so a
// long run holds the last ~256 MB of traffic before the desync instead of all of it.
//
// Header: u32 'MTRC', u32 version 2, u32 load. Record, little-endian:
//   u32 seq | u32 tick | i32 id | i32 length | u8 full | u64 fnv1a-64 of the payload | payload
// `tick` counts the load's NewGameFrame messages whose first region has elapsedSeconds > 0 (the
// record that opens a tick carries the new number), so two machines' records line up by tick
// even after segments have rotated out at different points, which they do: the per-frame
// records follow each machine's frame rate.
// `full` is 0 for `PrepareGameData` (the visibility mask, one byte per cell, every rendered
// frame) and for any payload over kFullLimit (a Load blob); its hash still says whether the two
// machines sent the same bytes. ConduitTemperatureManager calls use the ids below with their
// arguments as the payload.
#pragma once

#include "win32_compat.h"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

namespace oni_sim {
namespace msgtrace {

constexpr int32_t kCtmInitialize = 0x7E570001;
constexpr int32_t kCtmShutdown = 0x7E570002;
constexpr int32_t kCtmAdd = 0x7E570003;
constexpr int32_t kCtmRemove = 0x7E570004;
constexpr int32_t kCtmSet = 0x7E570005;
constexpr int32_t kCtmClear = 0x7E570006;
constexpr int32_t kCtmUpdate = 0x7E570007;

constexpr uint64_t kSegmentBytes = 64ull * 1024 * 1024;
constexpr int kKeepSegments = 4;
constexpr int32_t kFullLimit = 64 * 1024;
constexpr int32_t kPrepareGameData = 1078620451;
constexpr int32_t kNewGameFrame = -775326397;

struct State {
  int checked = 0;  // 0 not yet, 1 on, -1 off
  FILE* f = nullptr;
  uint32_t load = 0;
  uint32_t segment = 0;
  uint32_t seq = 0;
  uint32_t tick = 0;
  uint64_t bytes = 0;
};

inline State& S() {
  static State s;
  return s;
}

inline bool On() {
  State& s = S();
  if (s.checked == 0) {
    const DWORD a = GetFileAttributesA("sim_msgtrace");
    s.checked = (a != INVALID_FILE_ATTRIBUTES && (a & FILE_ATTRIBUTE_DIRECTORY)) ? 1 : -1;
  }
  return s.checked > 0;
}

inline std::string PathOf(uint32_t load, uint32_t segment) {
  return "sim_msgtrace/l" + std::to_string(load) + "-s" + std::to_string(segment) + ".bin";
}

inline void Open(State& s) {
  s.f = fopen(PathOf(s.load, s.segment).c_str(), "wb");
  s.bytes = 0;
  if (!s.f) return;
  const uint32_t header[3] = {0x4352544Du, 2u, s.load};
  fwrite(header, sizeof(header), 1, s.f);
  if (s.segment >= static_cast<uint32_t>(kKeepSegments))
    remove(PathOf(s.load, s.segment - kKeepSegments).c_str());
}

inline uint64_t Fnv1a(const uint8_t* p, size_t n) {
  uint64_t h = 1469598103934665603ull;
  for (size_t i = 0; i < n; ++i) {
    h ^= p[i];
    h *= 1099511628211ull;
  }
  return h;
}

// A Load or Start begins a new load's files; the record itself is the first one in them.
inline void Record(int32_t id, int32_t length, const void* payload, bool new_load) {
  if (!On()) return;
  State& s = S();
  if (new_load || !s.f) {
    if (s.f) fclose(s.f);
    if (new_load) ++s.load;
    s.segment = 0;
    s.seq = 0;
    s.tick = 0;
    Open(s);
  } else if (s.bytes >= kSegmentBytes) {
    fclose(s.f);
    ++s.segment;
    Open(s);
  }
  if (!s.f) return;
  const size_t n = (payload != nullptr && length > 0) ? static_cast<size_t>(length) : 0;
  const uint8_t* p = static_cast<const uint8_t*>(payload);
  const uint8_t full = (id != kPrepareGameData && length <= kFullLimit) ? 1 : 0;
  const uint64_t h = Fnv1a(p, n);
  if (id == kNewGameFrame && n >= sizeof(float)) {
    float dt;
    memcpy(&dt, p, sizeof(dt));
    if (dt > 0.0f) ++s.tick;
  }
  fwrite(&s.seq, 4, 1, s.f);
  fwrite(&s.tick, 4, 1, s.f);
  fwrite(&id, 4, 1, s.f);
  fwrite(&length, 4, 1, s.f);
  fwrite(&full, 1, 1, s.f);
  fwrite(&h, 8, 1, s.f);
  if (full && n) fwrite(p, 1, n, s.f);
  s.bytes += 25 + (full ? n : 0);
  ++s.seq;
}

// Flushed with every record a crash or a kill would otherwise cost: the watcher kills the game
// within seconds of a desync, and the turns that matter are the last ones written.
inline void Flush() {
  State& s = S();
  if (s.f) fflush(s.f);
}

}  // namespace msgtrace
}  // namespace oni_sim
