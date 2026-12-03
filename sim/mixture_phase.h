#pragma once

// THE LIQUID LAYER: a mixture species condenses.
//
// A promoted room keeps its gas in the mixture layer behind a Vacuum `PhaseEntry`, and
// `TransitionCell` (physics.h) returns on `mass <= 0` before any rule runs, so until this kernel
// a mixture species never changed phase: steam in a sealed room stayed steam at any temperature.
//
// THE DESIGN IS A HAND-OFF, NOT LIQUID IN THE MIXTURE. The
// mixture stays gas-only. A species below its dew point leaves the mixture as a falling-liquid
// record -- the same `SpawnFallingLiquidInfo` list the condensation rain fills -- and the
// game lands it as an ordinary ONI liquid, which the frozen-liquid eviction moves the gas out of
// the way of. Each phase keeps one owner.
//
// THE THRESHOLD IS THE SPECIES' OWN DEW POINT, by choice.
// Stationeers hands `StateChange` the TOTAL gas pressure (`Atmosphere`), so in
// Stationeers a trace of steam in 1 atm of air condenses below 100 C. Here the saturation test
// reads the species' PARTIAL pressure, and only the `MinLiquidPressure` floor -- "can this
// liquid exist at all in this ambient" -- reads the total. The cap at the excess over
// saturation follows from that: without it one step could dry the air below its dew
// point.
//
// HOW MUCH is Stationeers' `Mole.StateChangeGas` and its caller's floors: the deficit energy `m c (T_sat - T)`, capped at `m L`, affords
// `deficit / L` of condensate; a tenth of that per 0.5 s Stationeers tick, a half when the
// affordable amount is under 0.1 mol, and all of it for a species at or under 0.1 mol whose
// deficit is below the 1e-5 mol floor. The ratios are per Stationeers tick and are scaled to
// this substep the way combustion's `RatePerStationeersTick` scales its burn rate.
//
// THE LATENT HEAT WARMS THE CELL'S ONE SHARED TEMPERATURE, priced over everything still
// in it. The condensate leaves at the temperature the cell had before it, which is
// Stationeers' split: the leaving mole takes `Energy * (q/Q)` and the rest gains the deficit.
//
// A SPECIES WITH NO RULE uses Klei's fixed `lowTemp - margin` and condenses whole, with no
// latent term -- what that gas does in a vanilla cell today, so a sealed room stops
// being the one place it cannot condense.
//
// DELIVERY uses the falling-liquid gates in Klei's order. A record that would fail one is not sent and the
// species does not condense this substep; the mass it would have moved is counted as refused
// and never deleted. A drop smaller than `MixtureDropMinKg` is raised to it when the excess
// allows and skipped when it does not, so a slow drizzle does not spawn a particle per
// cell per substep.
//
// THE BOOKS. Mixture mass sits outside the vanilla mass and energy ledgers (every mixture entry
// point says "no NoteEmitted"), and the landed drop is booked by the game's own ModifyCell when
// it lands. So nothing here writes the vanilla ledger; the four totals below are this layer's
// own, read by `SIM_MixturePhaseTotals`, so a rig can close the books across both layers.
//
// INERT unless a room is promoted: the caller passes `rooms == nullptr` for every world with
// no mixture layer, which is every diffsim scenario and every vanilla bench arm.

#include <cmath>
#include <cstdint>
#include <vector>

#include "gas_mixture.h"
#include "gas_rooms.h"
#include "physics.h"
#include "world.h"

namespace oni_sim {

// Totals since the last reset (`SIM_Initialize` / a load). Kilograms and kilojoules.
struct MixturePhaseTotals {
  double condensed_kg = 0.0;        // species mass handed to the game as falling liquid
  double condensed_gas_kj = 0.0;    // that mass's m*c*T as gas, which left the mixture
  double condensed_liquid_kj = 0.0; // the records' m*c*T as liquid, which the game will land
  double latent_kj = 0.0;           // latent heat released into the cells' temperature
  double refused_kg = 0.0;          // would have condensed, but a delivery gate refused it
  int64_t drops = 0;                // falling records pushed
};

namespace mixture_phase {

// Stationeers' `Chemistry.MINIMUM_QUANTITY_MOLES` and `MINIMUM_WORLD_VALID_TOTAL_MOLES`
// (`Chemistry`) and `Mole.LowStateChangeQuantityBound`.
constexpr double kMinQuantityMoles = 1e-5;
constexpr double kMinWorldValidMoles = 0.1;
constexpr double kLowStateChangeMoles = 0.1;
// `GameManager.GameTickSpeedSeconds` at its stock 500 ms: the tick Stationeers' ratios are per.
constexpr double kStationeersTickSeconds = 0.5;

// A per-tick ratio over `substep_seconds`. 1.0 is a floor, not a rate, and stays 1.0.
inline double ScaledRatio(double per_tick, double substep_seconds) {
  if (per_tick >= 1.0) return 1.0;
  const double r = per_tick * (substep_seconds / kStationeersTickSeconds);
  return r < 1.0 ? r : 1.0;
}

// m*c over the cell's vanilla PhaseEntry and every mixture slot, kJ/K.
inline double CellHeatCapacityKJ(const World& w, const ElementTable& table, size_t i) {
  const PhaseEntry& c = w.Phases()[i];
  double hc = static_cast<double>(c.mass) * table.At(c.element).specificHeatCapacity;
  const uint8_t mask = w.GasOccupiedMask(i);
  for (int s = 0; s < gas::kMaxSpeciesPerCell; ++s) {
    if (!(mask & (1u << s))) continue;
    hc += static_cast<double>(w.GasMass(i, s)) *
          table.At(w.GasSpecies(i, s)).specificHeatCapacity;
  }
  return hc;
}

}  // namespace mixture_phase

// One substep over region `ri`. `visible` and `debug_editing` are the falling-liquid visibility gate;
// `falling` is the frame's `SpawnFallingLiquidInfo` list.
inline void StepMixtureStateChange(World* w, const ElementTable& table, size_t ri,
                                   gas::RoomGraph* rooms, const uint8_t* visible,
                                   bool debug_editing,
                                   std::vector<SpawnFallingLiquidInfo>* falling,
                                   MixturePhaseTotals* totals) {
  if (rooms == nullptr || falling == nullptr || totals == nullptr) return;
  if (g_tunables.mixture_condensation == 0) return;
  // The first falling-liquid gate, once per region: headless never hands liquid to the game.
  const bool headless = w->Headless();
  const World::PaddedRect& r = w->PaddedRegion(ri);
  const int32_t pw = w->PaddedWidth();
  const float gas_r = g_tunables.gas_constant_r;
  const float margin = g_tunables.transition_margin;
  const double substep = g_tunables.substep_seconds;
  const double drop_min = g_tunables.mixture_drop_min_kg;
  const bool rules_present = table.AnyCondensationRules();
  const uint16_t count = static_cast<uint16_t>(table.Count());

  for (int32_t y = r.y0; y < r.y1; ++y) {
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t i = static_cast<size_t>(y) * pw + x;
      if (!gas::IsMixtureOwnedCell(*w, rooms, i)) continue;
      float t = w->Phases()[i].temperature;
      if (!(t > 0.0f)) continue;

      const float volume = gas::GasVolume(*w, table, i);
      if (!(volume > 0.0f)) continue;
      // The ambient the MinLiquidPressure floor reads: every species' moles together.
      const float total_pa =
          gas::PressureFromMoles(gas::CellMoles(*w, table, i), t, volume, gas_r);

      // The occupied slots, copied first: a condensation that empties a slot frees it.
      uint16_t species[gas::kMaxSpeciesPerCell];
      int n = 0;
      const uint8_t mask = w->GasOccupiedMask(i);
      for (int s = 0; s < gas::kMaxSpeciesPerCell; ++s) {
        if (mask & (1u << s)) species[n++] = w->GasSpecies(i, s);
      }

      for (int k = 0; k < n; ++k) {
        const uint16_t sp = species[k];
        if (sp >= count) continue;
        const Element& ge = table.At(sp);
        const uint16_t liquid = ge.lowTempTransitionIdx;
        if (liquid == kNoElement || liquid >= count) continue;
        if (table.Phase(liquid) != kStateLiquid) continue;  // no deposition
        const int slot = gas::FindSlot(*w, i, sp);
        if (slot < 0) continue;
        const double m = w->GasMass(i, slot);
        if (!(m > 0.0)) continue;

        double take_kg = 0.0;
        double latent_j_per_kg = 0.0;
        // The temperatures a delivered drop may carry. Klei's falling-liquid gate reads the liquid
        // element's own one-atmosphere range; a species with a registered curve exists as a
        // liquid wherever its curve says so -- freezing point to critical point -- and the
        // vanilla grid's `BoilingAllowed` keeps it there once it lands while the pressure holds.
        // Without that, compressed cold CO2 (250 K against
        // liquid CO2's 225 K highTemp) could never rain out of a sealed room.
        float range_lo = 0.0f, range_hi = 0.0f;
        bool curve_range = false;
        CondensationRule rule;
        if (rules_present && CondensationRuleOf(table, sp, liquid, &rule)) {
          // Stationeers' three gates, with the species' own pressures.
          if (!rule.can_condense) continue;
          if (total_pa < rule.min_liquid_pressure_pa) continue;
          if (!(t < rule.curve.critical_k)) continue;
          const double molar = table.MolecularMassOf(sp);
          if (!(molar > 0.0) || !(rule.curve.latent_j_per_kg > 0.0f)) continue;
          const double moles = m * gas::kGramsPerKilogram / molar;
          const double partial_pa = moles * gas_r * t / volume;
          // Saturation pressure at the cell's temperature, the curve read the other way:
          // T = (P_kPa / A)^(1/B)  <=>  P_kPa = A T^B.
          const double sat_pa =
              1000.0 * rule.curve.a * std::pow(static_cast<double>(t), rule.curve.b);
          if (!(partial_pa > sat_pa) && !(t < rule.curve.freezing_k)) continue;
          const float t_sat = EvaporationTemperatureClampedK(rule.curve,
                                                             static_cast<float>(partial_pa));
          if (!(t < t_sat)) continue;
          // Never below saturation in one step.
          const double sat_kg = sat_pa * volume / (gas_r * t) * molar / gas::kGramsPerKilogram;
          const double excess = m - sat_kg;
          if (!(excess > 0.0)) continue;
          // `StateChangeGas` and its caller's floors.
          const double l = rule.curve.latent_j_per_kg;
          double deficit_j = m * ge.specificHeatCapacity * 1000.0 * (t_sat - t);
          if (deficit_j > m * l) deficit_j = m * l;
          const double floor_j = mixture_phase::kMinQuantityMoles * molar /
                                 gas::kGramsPerKilogram * l;
          double ratio;
          if (deficit_j < floor_j) {
            if (moles > mixture_phase::kMinWorldValidMoles) continue;
            ratio = 1.0;
          } else {
            const double q_moles = deficit_j / l * gas::kGramsPerKilogram / molar;
            ratio = q_moles < mixture_phase::kLowStateChangeMoles ? 0.5 : 0.1;
          }
          take_kg = deficit_j / l * mixture_phase::ScaledRatio(ratio, substep);
          if (take_kg > excess) take_kg = excess;
          latent_j_per_kg = l;
          range_lo = rule.curve.freezing_k - margin;
          range_hi = rule.curve.critical_k + margin;
          curve_range = true;
          if (take_kg < drop_min) {
            if (excess < drop_min) continue;
            take_kg = drop_min;
          }
        } else {
          // Klei's fixed threshold, whole, no latent term.
          if (!(t < ge.lowTemp - margin)) continue;
          take_kg = m;
        }
        if (take_kg > m) take_kg = m;
        if (!(take_kg > 0.0)) continue;

        // The remaining falling-liquid gates, in Klei's order.
        const Element& le = table.At(liquid);
        if (!curve_range) {
          range_lo = le.lowTemp - margin;
          range_hi = le.highTemp + margin;
        }
        const int32_t game = (y - 1) * w->GameWidth() + (x - 1);
        const bool delivered =
            !headless &&
            !(w->Properties()[i - static_cast<size_t>(pw)] & kLiquidImpermeable) &&
            game >= 0 && static_cast<size_t>(game) < w->GameCount() &&
            (debug_editing || (visible != nullptr && visible[static_cast<size_t>(game)] != 0)) &&
            range_lo <= t && t <= range_hi;
        if (!delivered) {
          totals->refused_kg += take_kg;
          continue;
        }

        const float removed =
            gas::RemoveSpecies(*w, i, sp, static_cast<float>(take_kg));
        if (!(removed > 0.0f)) continue;
        const double latent_kj = static_cast<double>(removed) * latent_j_per_kg / 1000.0;
        // The temperature the gas left at, before its latent heat lands anywhere.
        const float t_left = t;
        float drop_t = t;
        const double hc_after = mixture_phase::CellHeatCapacityKJ(*w, table, i);
        if (hc_after > 0.0) {
          t = static_cast<float>(t + latent_kj / hc_after);
          w->Phases()[i].temperature = t;
        } else if (latent_kj > 0.0 && le.specificHeatCapacity > 0.0f) {
          // The cell is empty now: the heat leaves with the drop rather than with nothing.
          drop_t = static_cast<float>(drop_t + latent_kj / (removed * le.specificHeatCapacity));
        }

        SpawnFallingLiquidInfo info{};
        info.cellIdx = game;
        info.elemIdx = liquid;
        info.diseaseIdx = 0xFF;
        info.mass = removed;
        info.temperature = drop_t;
        info.diseaseCount = 0;
        falling->push_back(info);

        totals->condensed_kg += removed;
        totals->condensed_gas_kj += static_cast<double>(removed) * ge.specificHeatCapacity * t_left;
        totals->condensed_liquid_kj +=
            static_cast<double>(removed) * le.specificHeatCapacity * drop_t;
        totals->latent_kj += latent_kj;
        totals->drops += 1;

        if (w->GasSleeping(i)) {
          w->MutableGasSleeping(i) = 0;
          gas::RoomOnCellWoke(*rooms, i);
        }
      }
    }
  }
}

}  // namespace oni_sim
