// ================================================================================================
// LAYER C MIXING -- a liquid-carried amount evens out across the body of liquid holding it.
//
// WHAT THIS CLOSES. `kSetCellPropertyTransport` makes an amount ride the liquid's mass, and that
// is transport and nothing else: the amount goes where its water goes, so a cell whose water
// never moves never gains or loses any. A pond carbonated by a column of bubbles therefore kept
// the carbonation in the columns the bubbles rose through and nowhere else. With vents in columns 12-14 a sensor at column 15 read 0.000 g/kg -- exactly zero,
// structurally, for any pressure and any length of run -- while the pond's own mean understated
// the water a pump beside it drew by more than a factor of two. A player expects a sensor
// anywhere in a carbonated pond to read the carbonation, and this pass is what makes it so.
//
// WHAT IT MODELS. Not molecular diffusion. CO2 in water is about 1e-9 m2/s, which crosses a
// one-metre cell in something like eleven days; a kernel modelling it faithfully would be a
// kernel that does nothing. What actually evens a real vessel out is CONVECTION -- bulk motion of
// the water, driven by a bubble plume where there is one and by density differences where there
// is not -- and an ONI cell has no representation of that, because an ONI cell has one velocity
// and it is zero. A 1 m3 cell is far larger than every eddy inside it, so this is the model every
// engineering text reaches for at that scale: an effective exchange rate between adjacent
// parcels, with the rate standing in for motion the grid cannot resolve. The rate, where it comes
// from and why it is 0.125 are at `ext::kSetPayloadMixing`.
//
// WHAT IT DOES NOT MODEL. Stratification. Carbonated water is denser than plain water -- 0.27% at
// soda strength, by our own `Solubility.SolutionDensityKgPerM3` -- so in reality the rich parcel
// sinks and a settled pond ends up richer at the bottom. This kernel is isotropic: it mixes
// upwards exactly as readily as downwards and leaves a UNIFORM pond. That is a smaller error than
// the one it removes (uniform is wrong by the stratification gradient; columns-only was wrong by
// everything), and it is stated here rather than hidden.
//
// WHAT IT CANNOT DISTURB. Nothing vanilla. This kernel reads `Phase().element` and `Phase().mass`
// and writes only extension-property lanes, so every array Klei's DLL has is untouched and a
// world with no payload skips the whole sweep on `PayloadMixingActive()`. It is not a port of
// anything: `SimBase::UpdateData` has no such pass, which is exactly why row 37 existed.
// ================================================================================================
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "world.h"

#include "census.h"
#include "physics.h"
#include "tunables.h"

namespace oni_sim {

// One neighbour pair. Both halves must be the SAME liquid element with mass on them.
//
// SAME ELEMENT, not merely both liquid. Two different liquids do not share a cell in this grid
// and do not mix across one either -- `StepFlow`'s mover refuses the pair outright and
// `StepLiquidDisplacement` swaps them past each other rather than blending them. A dissolved
// amount that crossed from water into brine would be gas leaving a solvent it is soluble in for
// one it may not be, at a Henry constant nothing here knows, so the conservative gate is the one
// the liquid kernels already hold to.
inline void PayloadMixPairCells(World* w, const ElementTable& elements, size_t a, size_t b) {
  const PhaseEntry& pa = w->Phase(a);
  const PhaseEntry& pb = w->Phase(b);
  if (pa.element != pb.element) return;
  if (elements.Phase(pa.element) != kStateLiquid) return;
  if (!(pa.mass > 0.0f) || !(pb.mass > 0.0f)) return;
  w->PayloadMixPair(a, b, pa.mass, pb.mass);
}

// ================================================================================================
// ODOUR -- the gas half.
//
// A property flagged `ext::kTransportFollowsGasMass` (first-party `sim.odour`) gets three things
// from this file, all inside `StepPayloadMixing` so that no new phase enters the published list:
//
//   * MIXING between neighbouring gas cells, by the liquid rule's arithmetic (one step of
//     `mix_share` towards equal amount per kilogram) with a WIDER gate: any two gases, not the
//     same element. A smell crosses from oxygen into carbon dioxide; it does not cross into water
//     or rock, which is the phase gate `DiseaseUpdatePair` holds to as well.
//   * DECAY, per component, at the half-life `ext::kSetPayloadDecay` set.
//   * THE SCRUB. A cell that no longer carries gas has its amount zeroed -- or, for a CONSERVED
//     property (smoke, `ext::kTransportFollowsGasMassConserved`), moved whole into its settle
//     target, which is also where a conserved carrier SETTLES each substep (`kSetGasPayloadSettle`).
//     The rest of this paragraph is about the unconserved case. This is what makes an
//     unconserved amount safe: gas leaves the grid through a dozen exits (consumers, phase
//     change, `ZeroMasslessCells`, a dig, a replace) and none of them is hooked, so without it a
//     room pumped to vacuum would keep its smell on the vacuum, and a tile of sand fallen into a
//     smelly room would carry it for ever.
//
// WHAT CARRIES GAS. A vanilla gas cell with mass, or a cell of a PROMOTED room (the volume-
// fraction model, `gas_mixture.h`), whose gas lives in its species slots while the vanilla grid
// shows vacuum -- see `GasCarrierMass`. The second clause is load-bearing: rooms are where
// duplicants are, and a scrub that read promoted cells as empty would erase odour exactly where
// it is emitted. Gas inside a promoted room moves by `TickRoomPooledMixing`, which nothing here
// hooks, so odour there spreads by this pass's mixing alone; a pooled room is well mixed by
// construction, so the two converge on the same answer at different speeds.
//
// READS LIVE, for the reason the liquid half gives below, and the decay is applied to a cell when
// the sweep reaches it as `c` -- once per cell per substep, since every cell of the region is `c`
// exactly once. It is not the snapshot-read the design's invariant (a) names; that invariant was
// written for a port that must be bit-exact against Klei, and this pass has no Klei twin.
// ================================================================================================

// The mass of gas a cell holds for the purpose of carrying a gas payload, or 0 when it holds none.
inline float GasCarrierMass(const World& w, const ElementTable& elements, size_t c) {
  const PhaseEntry& e = w.Phase(c);
  if (elements.Phase(e.element) == kStateGas && e.mass > 0.0f) return e.mass;
  const uint8_t mask = w.GasOccupiedMask(c);
  if (mask == 0) return 0.0f;
  float m = 0.0f;
  for (int s = 0; s < oni_sim::gas::kMaxSpeciesPerCell; ++s) {
    if (mask & (1u << s)) m += w.GasMass(c, s);
  }
  return m > 0.0f ? m : 0.0f;
}

// The gas half for ONE property over one region, which is how it is walked: property by
// property with the data pointer and arity in registers, rather than cell by cell over the
// hoisted list. There is one gas property in a world that registers nothing else (`sim.odour`),
// and the list walk, the gate re-asked per pair and three carrier-mass lookups per cell were what
// the first version of this pass spent its time on.
//
// THE CARRIER-MASS CACHE. A cell's carrier mass is needed when it is `c` and again as the right
// or upper neighbour of two other cells, and nothing in this pass changes it -- mixing and decay
// move odour, not gas. So it is computed at most once, on demand, into two rolling rows: `cur` for
// row y and `up` for row y + 1, which becomes `cur` when the sweep climbs. -1 is "not yet asked".
// On demand matters as much as once: a clean cell next to a clean cell never asks at all.
inline void StepGasPayloadProperty(World* w, const ElementTable& elements,
                                   const World::PaddedRect& r, int32_t pw,
                                   const World::PayloadProperty& p, std::vector<float>* rows) {
  const int32_t width = r.x1 - r.x0 + 1;  // +1: the last column's right neighbour
  rows->assign(static_cast<size_t>(2 * width), -1.0f);
  float* cur = rows->data();
  float* up = cur + width;
  const size_t arity = static_cast<size_t>(p.arity);
  // One substep's multiplier per component, hoisted: the exponent is the only transcendental in
  // the pass and it depends on the component alone. kExtMaxArity bounds the arity.
  // The substep length is a tunable row; read once here, per region, never per cell.
  const float substep = g_tunables.substep_seconds;
  float keep[ext::kExtMaxArity];
  for (size_t k = 0; k < arity; ++k) {
    const float h = p.decay_half_life[k];
    keep[k] = h > 0.0f ? std::exp2(-substep / h) : 1.0f;
  }
  // Smoke: a conserved property's settle multipliers, in still air and beside a solid cell,
  // hoisted the same way. `settles` is false with no target or no rate on any component, and then
  // the conserved path below is a scrub that falls out instead of zeroing, and nothing else.
  float stay_open[ext::kExtMaxArity];
  float stay_wall[ext::kExtMaxArity];
  bool settles = false;
  if (p.conserved && p.settle_data != nullptr) {
    for (size_t k = 0; k < arity; ++k) {
      const float h = p.settle_half_life[k];
      stay_open[k] = h > 0.0f ? std::exp2(-substep / h) : 1.0f;
      stay_wall[k] =
          h > 0.0f ? std::exp2(-substep * p.settle_surface_multiplier / h) : 1.0f;
      settles = settles || h > 0.0f;
    }
  }
  const size_t padded_cells = w->Phases().size();
  auto solid = [&](size_t n) {
    return n < padded_cells && elements.Phase(w->Phase(n).element) == kStateSolid;
  };
  const bool mixes = p.mix_share > 0.0f;
  auto any = [arity](const float* x) {
    for (size_t k = 0; k < arity; ++k) {
      if (x[k] != 0.0f) return true;
    }
    return false;
  };
  auto mass = [&](float* row, int32_t x, size_t cell) {
    float& m = row[x - r.x0];
    if (m < 0.0f) m = GasCarrierMass(*w, elements, cell);
    return m;
  };
  for (int32_t y = r.y0; y < r.y1; ++y) {
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t c = static_cast<size_t>(y) * pw + x;
      float* xc = p.data + c * arity;
      const bool has = any(xc);
      if (has && p.conserved) {
        // Smoke: settle a carrier, let anything else fall out -- never zero. One number per
        // component leaves the gas lane and enters the target's, so this conserves exactly as
        // `MixLanes` does. The solid test runs only for a carrier that settles.
        if (!(mass(cur, x, c) > 0.0f)) {
          World::GasPayloadFallOut(p, c);
        } else if (settles) {
          const bool wall = solid(c + 1) || (c >= 1 && solid(c - 1)) ||
                            solid(c + static_cast<size_t>(pw)) ||
                            (c >= static_cast<size_t>(pw) && solid(c - static_cast<size_t>(pw)));
          const float* stay = wall ? stay_wall : stay_open;
          float* tc = p.settle_data + c * arity;
          for (size_t k = 0; k < arity; ++k) {
            if (xc[k] == 0.0f || stay[k] == 1.0f) continue;
            const float m = xc[k] - xc[k] * stay[k];
            xc[k] -= m;
            tc[k] += m;
          }
        }
      } else if (has) {
        // Decay a carrier, scrub anything else -- see the block comment above. A component is
        // written only if it is nonzero, so a clean cell costs its loads and no stores.
        const bool carrier = mass(cur, x, c) > 0.0f;
        for (size_t k = 0; k < arity; ++k) {
          if (xc[k] == 0.0f) continue;
          const float v = carrier ? xc[k] * keep[k] : 0.0f;
          xc[k] = v < p.decay_floor ? 0.0f : v;
        }
      }
      if (!mixes) continue;
      // The clean-pair skip, then both carriers, then one step of the liquid rule's arithmetic.
      const size_t right = c + 1;
      float* xr = p.data + right * arity;
      if (has || any(xr)) {
        const float mc = mass(cur, x, c);
        const float mr = mc > 0.0f ? mass(cur, x + 1, right) : 0.0f;
        if (mr > 0.0f) World::MixLanes(xc, xr, p.arity, mc / (mc + mr), p.mix_share);
      }
      const size_t above = c + static_cast<size_t>(pw);
      float* xa = p.data + above * arity;
      if (any(xc) || any(xa)) {
        const float mc = mass(cur, x, c);
        const float ma = mc > 0.0f ? mass(up, x, above) : 0.0f;
        if (ma > 0.0f) World::MixLanes(xc, xa, p.arity, mc / (mc + ma), p.mix_share);
      }
    }
    std::swap(cur, up);
    std::fill(up, up + width, -1.0f);
  }
}

// The pair sweep, in the shape `StepDiseaseDiffusion` already has: every cell in the region
// against the one to its right and the one above it, so every unordered orthogonal pair inside
// the region is visited exactly once.
//
// READS LIVE, NOT A SNAPSHOT, and unlike the disease sweep that is a choice rather than a
// transcription. There is no vanilla kernel here to be bit-exact against, so the only question is
// whether reading a cell a previous pair already wrote can misbehave -- and it cannot: every
// transfer moves a fraction of a remaining gap towards equality and is clamped to what the giving
// cell holds, so the pass is monotone, cannot overshoot and cannot go negative whatever order it
// visits in. What order DOES change is the rate, slightly: a cell mixed with its left neighbour
// before its right one carries a little of the left one's gas into the right pair in the same
// substep, which spreads a gradient marginally faster than a snapshot pass would. That is
// strictly closer to convection, which does not wait a substep either.
inline void StepPayloadMixing(World* w, const ElementTable& elements, size_t ri) {
  ONI_SWEEP(kPayloadMix);
  const bool liquid = w->PayloadMixingActive();
  // The gas half runs whenever a gas payload holds anything, mixing or not: decay and the scrub
  // are not optional the way a mixing rate is.
  const bool gas = w->GasPayloadActive();
  if (!liquid && !gas) return;
  const World::PaddedRect& r = w->PaddedRegion(ri);
  const int32_t pw = w->PaddedWidth();
  if (gas) {
    // thread_local for the reason every other per-region scratch is: sized once, then reused,
    // so a steady-state substep allocates nothing.
    thread_local std::vector<float> rows;
    for (const World::PayloadProperty& p : w->GasPayloadProperties()) {
      if (!w->ExtCells().At(p.idx)->maybe_nonzero) continue;
      StepGasPayloadProperty(w, elements, r, pw, p, &rows);
    }
  }
  if (!liquid) {
    // The census counts the region once, whichever half walked it.
    for (int32_t y = r.y0; y < r.y1; ++y) ONI_EXAMINED(kPayloadMix, r.x1 - r.x0);
    return;
  }
  for (int32_t y = r.y0; y < r.y1; ++y) {
    ONI_EXAMINED(kPayloadMix, r.x1 - r.x0);
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t c = static_cast<size_t>(y) * pw + x;
      // The cheap gate first and once: a cell that is not liquid pairs with nothing, and on an
      // ordinary map most of the grid is not liquid.
      const PhaseEntry& here = w->Phase(c);
      if (elements.Phase(here.element) != kStateLiquid || !(here.mass > 0.0f)) continue;
      PayloadMixPairCells(w, elements, c, c + 1);
      PayloadMixPairCells(w, elements, c, c + static_cast<size_t>(pw));
    }
  }
}

}  // namespace oni_sim
