// Mixture stirring.
//
// THE GAP. `MixPair` (gas_mixture.h) moves a species only on its partial-pressure difference and
// moves heat only with that mass. Two promoted cells of one composition at equal total pressure
// therefore exchange nothing, and a hot thin cell beside a cold dense one is exactly such a pair
// (p goes as m*T). A campfire test held 5-9 g of gas at 7,900-10,000 K in the fire's 3x3 for its
// whole fed phase beside 45 kg of room air; a sprinkler test stalled its bulb at 576 K because the
// bulb's pocket had no mixture-to-mixture path to the walls. Mixture conduction refuses mixture-mixture pairs on purpose (physics.h, "MixPair moves that
// heat"); at equal pressure MixPair does not, and this is the complement.
//
// THE PORT. Stationeers' `Atmosphere.MixInWorld` takes the
// fraction 1/max(n+1, 2) of every participant's moles into a pool (`CalculateTakeWeights`;
// `TakeAtmospherePortion` carries the energy with the moles) and gives the pool back by
// weight (`GiveAtmospheresMixInWorld`), whatever the pressure difference. At equal
// pressure every give weight is 1 and the pass is a pure stir. `StirPair` is that take-then-give
// reduced to one pair with equal weights (by choice: the pressure-driven
// share stays MixPair's, so it is not counted twice):
//
//   * each side gives the share `s` of EVERY slot species it holds to the other, at its own
//     temperature. The net per species is s*(m_b - m_a) into a; the energy is booked gross, so a
//     species that already matches still carries heat both ways;
//   * at equal pressure (and the same c per mole) the two energies match, so little net energy
//     moves: the hot cell takes mass and cools, the cold one loses mass and warms, and the
//     pressures stay where they were. That is the physics wanted;
//   * a pair whose total-pressure ratio exceeds `RoomStirMaxPressureRatio` (1.2, Stationeers'
//     `PressureRatioPreTake > 1.2`) is flow and left to MixPair;
//   * never into a condensed cell (MixPair's own rule); a species finding no free slot on
//     the other side does not move that way, and the move it would have made is not booked;
//   * a cell's vanilla PhaseEntry mass stays put but shares the new temperature, and the grid
//     side of that write is booked as `emittedenergy`, exactly as MixPair's settle books it.
//   * KNOWN GAP, shared with MixPair: the heat capacity is the gas's (and a phased PhaseEntry's),
//     without conduction's `thermal_bonus` (physics.h, `conduct_mixture`), the capacity a
//     building lends its cell. The stir moves gas, not the building, so the bonus is left out
//     here as MixPair leaves it out; nothing in the flagship sets it on a promoted cell today.
//
// The share is per mixing tick: s = 1 - exp(-k * dt) with k = `RoomStirRate` (0.33/s: Stationeers'
// 2/(n+1)^2 per 0.5 s tick, GameManager.GameTick pacing the mix at GameTickSpeedMs = 500, taken
// as a diffusivity over its 2 m cells (Chemistry.GridVolume 8000 L) and applied on ONI's 1 m
// ones; 0.16 would match the per-cell rule only),
// capped at `kMaxStirShare` so a cell with four
// neighbours can never give away more than half its gas in one sweep. At k = 0 the caller never
// reaches this file.
//
// No "Sparked" signal leaves this file, as in Stationeers: the framework's Ignition already sparks a
// burning cell's four orthogonal neighbours, which in ONI's 2D grid is exactly a MixInWorld
// participant set.
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "../abi/gas_mixture_abi.h"
#include "gas_mixture.h"
#include "tunables.h"
#include "world.h"

namespace oni_sim::gas {

// A cell has at most four interior neighbours; at 0.125 each it gives at most half its gas away
// in one sweep, so a sweep that applies pairs in sequence can never drive a slot negative.
constexpr double kMaxStirShare = 0.125;

// The per-tick share for a rate constant `rate_per_s` over a mixing tick of `tick_seconds`.
// 0 when either is not positive, which is how the caller turns the stir off.
inline float StirShare(float rate_per_s, float tick_seconds) {
  if (!(rate_per_s > 0.0f) || !(tick_seconds > 0.0f)) return 0.0f;
  const double s = 1.0 - std::exp(-static_cast<double>(rate_per_s) * tick_seconds);
  return static_cast<float>(s < kMaxStirShare ? s : kMaxStirShare);
}

// One stir of one pair. True when it wrote anything (both cells are then dirty and awake);
// false when the pair was refused or already settled, and then nothing was touched. The
// room-graph bookkeeping (awake counts) is the caller's, as with MixPair.
inline bool StirPair(World& w, const ElementTable& table, size_t a, size_t b, float share,
                     const Tunables& tun = g_tunables) {
  if (!(share > 0.0f)) return false;
  const uint8_t mask_a = w.GasOccupiedMask(a);
  const uint8_t mask_b = w.GasOccupiedMask(b);
  if (mask_a == 0 || mask_b == 0) return false;
  // Reciprocal exchange is weighted by receiving volume, preserving uniform density.
  const double va = GasVolume(w, table, a, tun), vb = GasVolume(w, table, b, tun);
  if (!(va > 0.0) || !(vb > 0.0)) return false;
  if ((w.Properties()[a] | w.Properties()[b]) & kGasImpermeable) return false;

  const float ta = w.Phase(a).temperature;
  const float tb = w.Phase(b).temperature;
  if (!(ta > 0.0f) || !(tb > 0.0f)) return false;

  const float pa = CellPressure(w, table, a, tun);
  const float pb = CellPressure(w, table, b, tun);
  if (!(pa > 0.0f) || !(pb > 0.0f)) return false;
  const float ratio_limit = tun.room_stir_max_pressure_ratio;
  if (pa > pb * ratio_limit || pb > pa * ratio_limit) return false;

  // Union of species, collected once, as MixPair does.
  uint16_t species_union[kMaxSpeciesPerCell * 2];
  int union_n = 0;
  auto collect = [&](size_t cell, uint8_t mask) {
    for (int s = 0; s < kMaxSpeciesPerCell; ++s) {
      if (!(mask & (1u << s))) continue;
      const uint16_t sp = w.GasSpecies(cell, s);
      bool seen = false;
      for (int i = 0; i < union_n; ++i) {
        if (species_union[i] == sp) { seen = true; break; }
      }
      if (!seen) species_union[union_n++] = sp;
    }
  };
  collect(a, mask_a);
  collect(b, mask_b);

  // The settled floor: a pair this close in temperature whose every species would move less
  // than MinTransferMass writes nothing and marks nothing dirty, so a settled room can sleep.
  const double s = share;
  const double ab = 2.0 * vb / (va + vb), ba = 2.0 * va / (va + vb);
  if (std::fabs(ta - tb) < tun.room_stir_min_delta_k) {
    bool any = false;
    for (int i = 0; i < union_n && !any; ++i) {
      const int sa = FindSlot(w, a, species_union[i]);
      const int sb = FindSlot(w, b, species_union[i]);
      const double ma = sa >= 0 ? w.GasMass(a, sa) : 0.0;
      const double mb = sb >= 0 ? w.GasMass(b, sb) : 0.0;
      any = std::fabs(s * (ba * mb - ab * ma)) > tun.min_transfer_mass;
    }
    if (!any) return false;
  }

  // Heat capacity over both layers, as MixPair's: the cell's one temperature is shared by its
  // vanilla mass and every slot.
  auto heat_capacity = [&](size_t cell, uint8_t mask) {
    const PhaseEntry& c = w.Phase(cell);
    double hc = c.mass > 0.0f
                    ? static_cast<double>(c.mass) * table.At(c.element).specificHeatCapacity
                    : 0.0;
    for (int k = 0; k < kMaxSpeciesPerCell; ++k) {
      if (!(mask & (1u << k))) continue;
      hc += static_cast<double>(w.GasMass(cell, k)) *
            table.At(w.GasSpecies(cell, k)).specificHeatCapacity;
    }
    return hc;
  };
  double hc_a = heat_capacity(a, mask_a);
  double hc_b = heat_capacity(b, mask_b);
  double energy_a = hc_a * ta;
  double energy_b = hc_b * tb;
  bool moved = false;

  for (int i = 0; i < union_n; ++i) {
    const uint16_t sp = species_union[i];
    const double c = table.At(sp).specificHeatCapacity;
    int sa = FindSlot(w, a, sp);
    int sb = FindSlot(w, b, sp);
    const double ma = sa >= 0 ? w.GasMass(a, sa) : 0.0;
    const double mb = sb >= 0 ? w.GasMass(b, sb) : 0.0;
    // Each direction needs a slot on its receiving side; a full side refuses that direction
    // only. A side that holds the species already has its slot.
    double give_ab = s * ab * ma;
    double give_ba = s * ba * mb;
    if (give_ab > 0.0 && sb < 0) {
      sb = FindOrClaimSlot(w, b, sp);
      if (sb < 0) give_ab = 0.0;
    }
    if (give_ba > 0.0 && sa < 0) {
      sa = FindOrClaimSlot(w, a, sp);
      if (sa < 0) give_ba = 0.0;
    }
    if (give_ab <= 0.0 && give_ba <= 0.0) continue;

    // One net number moves the mass, so the species' total is exact up to the two float
    // writes, as in MixPair. The energy is booked gross: each share left at its own side's
    // temperature.
    float to_a = static_cast<float>(give_ba - give_ab);
    const float have_a = w.GasMass(a, sa);
    const float have_b = w.GasMass(b, sb);
    if (to_a < -have_a) to_a = -have_a;
    if (to_a > have_b) to_a = have_b;
    w.MutableGasMass(a, sa) = have_a + to_a;
    w.MutableGasMass(b, sb) = have_b - to_a;
    const double out_a = give_ab * c;
    const double out_b = give_ba * c;
    hc_a += out_b - out_a;
    hc_b += out_a - out_b;
    energy_a += out_b * tb - out_a * ta;
    energy_b += out_a * ta - out_b * tb;
    moved = true;
  }
  if (!moved) return false;

  // A slot claimed above but left empty (its direction refused, or a rounding to zero) is
  // released so it does not occupy one of the eight for nothing.
  auto release_empty = [&](size_t cell) {
    for (int k = 0; k < kMaxSpeciesPerCell; ++k) {
      if (!(w.GasOccupiedMask(cell) & (1u << k))) continue;
      if (w.GasMass(cell, k) > 0.0f) continue;
      w.MutableGasMass(cell, k) = 0.0f;
      w.MutableGasSpecies(cell, k) = kEmptySpecies;
      w.MutableGasOccupiedMask(cell) =
          static_cast<uint8_t>(w.GasOccupiedMask(cell) & ~(1u << k));
    }
  };
  release_empty(a);
  release_empty(b);

  // The payload rides the gas: exchanged by the same share, exact in sum, free
  // when no gas payload is live.
  if (w.GasPayloadActive()) {
    for (const World::PayloadProperty& p : w.GasPayloadProperties()) {
      float* x = p.data + a * static_cast<size_t>(p.arity);
      float* y = p.data + b * static_cast<size_t>(p.arity);
      for (int32_t k = 0; k < p.arity; ++k) {
        const float delta = static_cast<float>(s * (ba * y[k] - ab * x[k]));
        x[k] += delta;
        y[k] -= delta;
      }
    }
  }

  // Same settle and the same ledger boundary as MixPair's: the part of a temperature write
  // that lands on a cell's vanilla mass is heat crossing into the grid, booked as emitted.
  auto settle = [&](size_t cell, double hc, double energy) {
    if (!(hc > 0.0)) return;
    const double grid_before = GridCellEnergy(w, table, cell);
    w.Phase(cell).temperature = static_cast<float>(energy / hc);
    w.NoteEmittedEnergy(GridCellEnergy(w, table, cell) - grid_before);
  };
  settle(a, hc_a, energy_a);
  settle(b, hc_b, energy_b);

  w.MutableGasDirty(a) = 1;
  w.MutableGasDirty(b) = 1;
  w.MutableGasSleeping(a) = 0;
  w.MutableGasSleeping(b) = 0;
  return true;
}

}  // namespace oni_sim::gas
