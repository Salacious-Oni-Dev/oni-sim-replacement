// ================================================================================================
// COMBUSTION -- THE AUTO-IGNITION CANDIDATE SCAN (`sim.autoignition`).
//
// The record, the neighbour bits and the three element
// attributes are documented at `ext::kStreamAutoIgnition` and `ext::kAttrAutoIgnitionK` in
// abi/sim_abi_ext.h.
//
// WHAT IT ANSWERS. "Which gas cells would Stationeers auto-ignite right now?" -- the half of
// `GasMixture.IsAutoIgnition` that needs the whole grid, plus
// `Atmosphere.TryCombust`'s "an oxidiser is present". It burns nothing and
// writes nothing: the managed side reads the list and burns through `Combustion.BurnAt`. The scan
// exists because the same question asked from C# is a full-grid managed walk every tick.
//
// WHAT IT CANNOT DISTURB. It reads `PhaseEntry`, the mixture slots and three element attributes,
// and writes only stream records. It returns on its first line unless the stream is subscribed
// AND an element carries `sim.autoignition_k` (the caller tests both before calling), so every
// diffsim golden and every world without fuel data is byte-identical, and an unsubscribed world
// allocates nothing -- the per-element cache below is only built once a scan actually runs.
//
// THE OXIDISER IS A NEIGHBOUR. An ONI cell holds one element, so a Stationeers atmosphere's
// "fuel and oxidiser in one mixture" becomes "fuel here, oxidiser in one of the eight cells
// around it". A promoted room's mixture (gas_rooms.h) can hold both in one cell, and that is
// Stationeers' own shape: an oxidiser in the cell itself (its element or a slot species) sets
// `kAutoIgnitionOxidiserInCell` and qualifies on its own. The mixture costs one mask load per
// cell when no room is promoted, so it is in, not deferred.
// ================================================================================================
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "../abi/sim_abi_ext.h"
#include "ext_events.h"
#include "gas_mixture.h"
#include "world.h"

namespace oni_sim {

// The three attributes flattened to per-element arrays, so the per-cell test is an indexed load
// and not a binary search through the registry. Rebuilt when the table reloads or any of the
// three attributes is written or cleared: each input is a monotonic counter, so their sum moves
// on every change (the `ConduitAggregateInputsStamp` argument).
struct AutoIgnitionCache {
  uint64_t stamp = ~uint64_t{0};
  // K; <= 0 means "not a fuel". Indexed by element table index.
  std::vector<float> threshold_k;
  std::vector<float> min_kg;
  // 1 when the element's `sim.oxidiser` weight is > 0.
  std::vector<uint8_t> oxidiser;
};

inline uint64_t AutoIgnitionStamp(const ElementTable& table) {
  const ext::ElementAttributeRegistry& reg = table.Attributes();
  return static_cast<uint64_t>(table.Generation()) +
         reg.Writes(table.AutoIgnitionKAttribute()) +
         reg.Writes(table.AutoIgnitionMinKgAttribute()) + reg.Writes(table.OxidiserAttribute());
}

inline void RefreshAutoIgnitionCache(const ElementTable& table, AutoIgnitionCache* c) {
  const uint64_t stamp = AutoIgnitionStamp(table);
  if (stamp == c->stamp && c->threshold_k.size() == static_cast<size_t>(table.Count())) return;
  const ext::ElementAttributeRegistry& reg = table.Attributes();
  const size_t n = static_cast<size_t>(table.Count());
  c->threshold_k.assign(n, 0.0f);
  c->min_kg.assign(n, 0.0f);
  c->oxidiser.assign(n, 0);
  for (size_t i = 0; i < n; ++i) {
    const int32_t id = table.At(static_cast<uint16_t>(i)).id;
    float v = 0.0f;
    if (reg.ReadF32(table.AutoIgnitionKAttribute(), id, &v) && v > 0.0f) c->threshold_k[i] = v;
    v = 0.0f;
    if (reg.ReadF32(table.AutoIgnitionMinKgAttribute(), id, &v) && v > 0.0f) c->min_kg[i] = v;
    v = 0.0f;
    if (reg.ReadF32(table.OxidiserAttribute(), id, &v) && v > 0.0f) c->oxidiser[i] = 1;
  }
  c->stamp = stamp;
}

// Whether a mixture slot of padded cell `p` other than `skip` holds an oxidiser with mass.
inline bool SlotsHoldOxidiser(const World& w, const AutoIgnitionCache& c, size_t p, uint8_t mask,
                              int skip) {
  for (int s = 0; s < gas::kMaxSpeciesPerCell; ++s) {
    if (s == skip || (mask & (1u << s)) == 0) continue;
    const uint16_t sp = w.GasSpecies(p, s);
    if (sp < c.oxidiser.size() && c.oxidiser[sp] != 0 && w.GasMass(p, s) > 0.0f) return true;
  }
  return false;
}

// Whether padded cell `p` holds an oxidiser with mass: its element, or a mixture slot species.
inline bool CellHoldsOxidiser(const World& w, const AutoIgnitionCache& c, bool mixture,
                              size_t p) {
  const PhaseEntry& ph = w.Phase(p);
  if (ph.mass > 0.0f && ph.element < c.oxidiser.size() && c.oxidiser[ph.element] != 0) {
    return true;
  }
  return mixture && SlotsHoldOxidiser(w, c, p, w.GasOccupiedMask(p), -1);
}

// The eight neighbour bits (`ext::kAutoIgnitionDir*`) of padded cell `p`. Every game cell has
// all eight inside the padded grid -- the border is one cell wide and sealed solid -- so no
// bounds test is needed, and a border cell never carries `sim.oxidiser`.
inline uint8_t OxidiserNeighbours(const World& w, const AutoIgnitionCache& c, bool mixture,
                                  size_t p) {
  const size_t pw = static_cast<size_t>(w.PaddedWidth());
  // Padded rows grow with game rows, and game y + 1 is UP.
  const size_t at[8] = {p + 1,      p + pw + 1, p + pw, p + pw - 1,
                        p - 1,      p - pw - 1, p - pw, p - pw + 1};
  uint8_t bits = 0;
  for (int k = 0; k < 8; ++k) {
    if (CellHoldsOxidiser(w, c, mixture, at[k])) bits = static_cast<uint8_t>(bits | (1u << k));
  }
  return bits;
}

inline bool FuelQualifies(const AutoIgnitionCache& c, uint16_t el, float kg, float t) {
  if (el >= c.threshold_k.size()) return false;
  const float k = c.threshold_k[el];
  // Strict on temperature, as `IsAutoIgnition`'s `>`; the mass must be positive and at least
  // the minimum (an absent minimum reads 0, so any mass qualifies).
  return k > 0.0f && t > k && kg > 0.0f && kg >= c.min_kg[el];
}

// Returns the number of records emitted. The caller has already established that the stream is
// subscribed and that some element carries `sim.autoignition_k`.
inline int32_t StepAutoIgnitionScan(const World& w, const ElementTable& table,
                                    AutoIgnitionCache* cache, ext::EventStreamRegistry* events,
                                    int32_t stream) {
  RefreshAutoIgnitionCache(table, cache);
  const AutoIgnitionCache& c = *cache;
  const bool mixture = w.HasGasMixtureStorage();
  int32_t emitted = 0;
  auto emit = [&](size_t p, uint16_t el, float kg, float t, uint8_t bits, uint8_t flags) {
    ext::AutoIgnitionCandidate r{};
    r.cell = static_cast<int32_t>(w.GameIndex(p));
    r.fuelElement = el;
    r.oxidiserNeighbours = bits;
    r.flags = flags;
    r.temperatureK = t;
    r.fuelKg = kg;
    if (events->Emit(stream, &r, sizeof(r))) ++emitted;
  };
  for (const CellWalk cw : w.GameCells()) {
    const size_t p = cw.padded;
    const PhaseEntry& ph = w.Phase(p);
    const uint8_t mask = mixture ? w.GasOccupiedMask(p) : 0;
    // The per-element threshold first: it is the test that fails for almost every cell.
    const bool own = FuelQualifies(c, ph.element, ph.mass, ph.temperature) &&
                     table.Phase(ph.element) == kStateGas;
    if (!own && mask == 0) continue;
    // The in-cell oxidiser test and the neighbour walk are paid only by a cell that already has
    // a qualifying fuel, which in a living colony is a handful of cells.
    bool neighbours_done = false;
    uint8_t bits = 0;
    auto neighbours = [&]() {
      if (!neighbours_done) {
        bits = OxidiserNeighbours(w, c, mixture, p);
        neighbours_done = true;
      }
      return bits;
    };
    if (own) {
      // The cell's own element is the fuel; an oxidiser in the same cell can only be a slot.
      const bool here = SlotsHoldOxidiser(w, c, p, mask, -1);
      const uint8_t b = neighbours();
      if (b != 0 || here) {
        emit(p, ph.element, ph.mass, ph.temperature, b,
             here ? ext::kAutoIgnitionOxidiserInCell : uint8_t{0});
      }
    }
    if (mask == 0) continue;
    // A promoted room's mixture shares the cell's one temperature (`PhaseEntry.temperature`).
    for (int s = 0; s < gas::kMaxSpeciesPerCell; ++s) {
      if ((mask & (1u << s)) == 0) continue;
      const uint16_t sp = w.GasSpecies(p, s);
      const float kg = w.GasMass(p, s);
      if (!FuelQualifies(c, sp, kg, ph.temperature)) continue;
      // Any OTHER holder of an oxidiser in this cell: the element, or another slot.
      const bool here = (ph.mass > 0.0f && ph.element < c.oxidiser.size() &&
                         c.oxidiser[ph.element] != 0) ||
                        SlotsHoldOxidiser(w, c, p, mask, s);
      const uint8_t b = neighbours();
      if (b != 0 || here) {
        emit(p, sp, kg, ph.temperature, b,
             static_cast<uint8_t>(ext::kAutoIgnitionMixture |
                                  (here ? ext::kAutoIgnitionOxidiserInCell : 0)));
      }
    }
  }
  return emitted;
}

// THE GATE, and the only entry point `simdll.cpp` calls. Kept here rather than inline at the call
// site so ignitiontest exercises the exact test the DLL makes. All three are O(1): a substep count,
// a subscription flag and an attribute's key count. Returns -1 when the gate is closed -- no
// cache built, no record, no allocation -- else the number of records emitted.
inline int32_t MaybeStepAutoIgnition(int substeps, const World& w, const ElementTable& table,
                                     AutoIgnitionCache* cache, ext::EventStreamRegistry* events,
                                     int32_t stream) {
  if (substeps <= 0 || !events->Subscribed(stream) || !table.AnyAutoIgnition()) return -1;
  return StepAutoIgnitionScan(w, table, cache, events, stream);
}

}  // namespace oni_sim
