// Standalone tests of the sim's kernels, starting with sim/gas_mixture.h, plus a perf pass
// measuring dirty/sleep mixing against a naive baseline on a 40k-tile grid. Mirrors bench.cpp's
// pattern: links the real kernels directly (no DLL load, no sim_initialize). A synthetic
// ElementTable stands in for the real game's element blob so this runs with zero dependency
// on a live install or a captured corpus.
//
// `--perf` runs the benchmark instead of the correctness scenarios (kept
// separate: the correctness scenarios are a handful of ticks on 2-3 cells and finish
// instantly, the perf run is thousands of ticks on 40,000 cells and is meant to be timed,
// not mixed into the same pass).
//
// Exit code 0 on all PASS (correctness mode) or always 0 (perf mode, prints numbers only —
// there is no pass/fail threshold for a timing: measure first, decide targets after).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

#include "disease_blob.h"
#include "goldens.h"

#include "../../abi/sim_abi_ext.h"
#include "../../sim/effervescence.h"
#include "../../sim/gas_mixture.h"
#include "../../sim/gas_rooms.h"
#include "../../sim/mixture_phase.h"
#include "../../sim/cellmod.h"
#include "../../sim/emitters.h"
#include "../../sim/physics.h"
#include "../../sim/projection.h"
#include "../../sim/fields.h"
#include "../../sim/payload_mix.h"
#include "../../sim/radiation.h"
#include "../../sim/raycast.h"
#include "../../sim/textures.h"
#include "../../sim/world.h"

using namespace oni_sim;
using namespace oni_sim::gas;

namespace {

int g_fail_count = 0;
// Arms that RAN -- see goldens.h. Asserted against `gastest.checks`.
long g_check_count = 0;

void Check(bool cond, const char* what) {
  ++g_check_count;
  if (cond) {
    printf("  PASS: %s\n", what);
  } else {
    printf("  FAIL: %s\n", what);
    ++g_fail_count;
  }
}

// Builds a 3-element synthetic table (vacuum, O2, CO2) in the wire format
// ElementTable::Load expects: int32 count, then that many Element records.
ElementTable MakeTestTable() {
  std::vector<Element> els(3);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;                    // vacuum-ish; molarMass 0 so it never contributes moles
  els[1].id = 1;
  els[1].molarMass = 0.032f;        // O2, kg/mol
  els[2].id = 2;
  els[2].molarMass = 0.044f;        // CO2, kg/mol

  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));

  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

constexpr uint16_t kVacuum = 0;
constexpr uint16_t kO2 = 1;
constexpr uint16_t kCO2 = 2;

// ---------------------------------------------------------------- projection rules, count > 1
//
// `sim/projection.h`'s three per-cell rules -- `DominantElement`, `SolidFraction`,
// `MeanTemperature` -- all take `(phases, count)` and all loop correctly for count > 1, but
// `project_cell` still hardcodes `const int count = 1`, so NOTHING in this repository has ever
// executed their general path. They have been written-and-never-run since the volume-fractions
// work, which is the state a rule is in right before it is trusted for the first time.
//
// Pressure-aware phase change is what makes them reachable: a cell holding gaseous and liquid
// CO2 at once. These arms exercise the general path directly, ahead of anything feeding it, so the
// rules are proven before the feature that depends on them exists rather than after.
//
// A four-element table, because these rules need what `MakeTestTable` deliberately does not
// carry: a real `state` (so `IsSolid` can answer) and a real `specificHeatCapacity` (so the
// heat-capacity weighting has something to weigh). Vacuum, gaseous CO2, liquid CO2 and a
// solid, with the two CO2 phases given specific heats that differ by more than 2x -- which is
// what real CO2 does, and the reason mass weighting stopped being good enough.
ElementTable MakeProjectionTable() {
  std::vector<Element> els(4);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;  els[0].state = kStateVacuum;
  els[1].id = 1;  els[1].state = kStateGas;     // gaseous CO2
  els[1].molarMass = 0.044f;  els[1].specificHeatCapacity = 0.846f;
  els[2].id = 2;  els[2].state = kStateLiquid;  // liquid CO2
  els[2].molarMass = 0.044f;  els[2].specificHeatCapacity = 2.000f;
  els[3].id = 3;  els[3].state = kStateSolid;   // any solid
  els[3].molarMass = 0.100f;  els[3].specificHeatCapacity = 1.000f;

  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));

  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic projection ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

// ===================================================================================
// The cell condensation rule (`CondensationAllowed`, sim/physics.h).
//
// Stationeers' gas condensation test as a gate on Klei's low-temperature branch. The
// arms below pin four things the implementation could get wrong quietly:
//
//   1. An element nobody described keeps Klei's threshold EXACTLY. This is what makes the
//      823-scenario byte-identity gate safe by construction, so it is asserted, not assumed.
//   2. Pressure under the floor refuses -- the Mars defect, and the whole point of the change.
//   3. A curve-carrying LIQUID still freezes. OniFramework pushes one MaterialProperties to
//      both halves of a family, so the liquid carries its gas's curve while `CanCondense`
//      reads false for every liquid in Stationeers' table. Keying the rule on "has a curve"
//      would have refused freezing outright, and nothing else in the suite would have noticed.
//   4. The clamp stays. Bypassing it would only be
//      safe if the clamp is provably unreachable below critical and protective above it.
//
// A six-element table: the two CO2 phases with real Stationeers curve constants, a nitrogen
// liquid/solid pair for the freezing arm, and helium -- whose `MinLiquidPressure` really is
// 0.0 Pa, so only the `CanCondense` table stops it, which is why that table cannot be inferred.
// `liquid_co2_freezes` gives the liquid CO2 member a low-temperature branch it does not
// otherwise have. Defaulted off so every arm written before the boil rule sees the same table
// it always did; the one arm that needs it is asserting that a REFUSED BOIL falls through to
// the freeze branch rather than stranding the cell.
ElementTable MakeCondensationTable(bool liquid_co2_freezes = false) {
  std::vector<Element> els(6);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;  els[0].state = kStateVacuum;
  // Gaseous CO2. `lowTemp` is ONI's own one-atmosphere condensation point, and the
  // `lowTempTransitionIdx` makes this a real gas -> liquid branch.
  els[1].id = 1;  els[1].state = kStateGas;     els[1].molarMass = 44.0f;
  els[1].specificHeatCapacity = 0.846f;  els[1].lowTemp = 194.65f;
  els[1].lowTempTransitionIdx = 2;       els[1].highTempTransitionIdx = kNoElement;
  els[2].id = 2;  els[2].state = kStateLiquid;  els[2].molarMass = 44.0f;
  els[2].specificHeatCapacity = 2.000f;  els[2].highTemp = 194.65f;
  els[2].highTempTransitionIdx = 1;      els[2].lowTempTransitionIdx = kNoElement;
  if (liquid_co2_freezes) {
    // ONI's own arrangement for this family: liquid CO2 freezes to the solid a little under
    // where Klei has it boiling, because Klei's 194.65 K is a one-atmosphere boiling point for
    // a liquid that cannot exist at one atmosphere at all.
    els[2].lowTemp = 216.15f;
    els[2].lowTempTransitionIdx = 4;
  }
  // Liquid nitrogen freezing to solid nitrogen: a LIQUID whose low-temperature branch must
  // survive the rule untouched.
  els[3].id = 3;  els[3].state = kStateLiquid;  els[3].molarMass = 28.0f;
  els[3].specificHeatCapacity = 2.042f;  els[3].lowTemp = 63.15f;
  els[3].lowTempTransitionIdx = 4;       els[3].highTempTransitionIdx = kNoElement;
  els[4].id = 4;  els[4].state = kStateSolid;   els[4].molarMass = 28.0f;
  els[4].specificHeatCapacity = 1.040f;  els[4].lowTempTransitionIdx = kNoElement;
  els[4].highTempTransitionIdx = kNoElement;
  // Helium, which condenses in no table anywhere.
  els[5].id = 5;  els[5].state = kStateGas;     els[5].molarMass = 4.0f;
  els[5].specificHeatCapacity = 5.193f;  els[5].lowTemp = 4.22f;
  els[5].lowTempTransitionIdx = 2;       els[5].highTempTransitionIdx = kNoElement;

  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));

  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic condensation ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

// Stationeers' own constants, `MoleHelper.EvaporationCoefficientA/B`.
constexpr float kCO2CurveA = 1.579573e-26f;
constexpr float kCO2CurveB = 12.195837931f;
constexpr float kCO2MinLiquidPressurePa = 517000.0f;  // 517 kPa, as in Stationeers
constexpr float kN2CurveA = 5.5757107833e-07f;
constexpr float kN2CurveB = 4.40221368946f;

void WriteCurve(ElementTable& table, int32_t id, float a, float b, float freezing, float critical,
                float latent) {
  const float v[5] = {a, b, freezing, critical, latent};
  for (int32_t k = 0; k < ext::kPhaseCurveArity; ++k) {
    uint32_t bits = 0;
    memcpy(&bits, &v[k], sizeof(float));
    table.MutableAttributes().Write(table.PhaseCurveAttribute(), id, k, bits);
  }
}

void TestCellCondensationRule() {
  printf("\n=== cell condensation rule ===\n");
  ElementTable table = MakeCondensationTable();
  constexpr uint16_t kGasCO2 = 1, kLiqCO2 = 2, kLiqN2 = 3, kSolidN2 = 4, kHelium = 5;

  // Stationeers derives each freezing/critical constant from its OWN curve at its own bounds:
  // TRIPLE_POINT_TEMPERATURE_CARBON_DIOXIDE_K = EvaporationTemperature(CO2, 517 kPa) and
  // CRITICAL_TEMPERATURE_CARBON_DIOXIDE_K = EvaporationTemperature(CO2, 6000 kPa). Computing
  // them the same way here keeps the test honest about the identity the clamp argument rests on.
  ElementTable::PhaseCurve raw_co2;
  raw_co2.a = kCO2CurveA;  raw_co2.b = kCO2CurveB;
  raw_co2.freezing_k = 0.0f;  raw_co2.critical_k = 1.0e9f;  raw_co2.latent_j_per_kg = 571000.0f;
  const float co2_freezing = EvaporationTemperatureClampedK(raw_co2, 517000.0f);
  const float co2_critical = EvaporationTemperatureClampedK(raw_co2, 6000000.0f);
  printf("  CO2 curve: freezing(=raw at 517 kPa) = %.4f K, critical(=raw at 6 MPa) = %.4f K\n",
         co2_freezing, co2_critical);
  Check(co2_freezing > 217.0f && co2_freezing < 218.0f,
        "CO2 freezing point derives from its own curve at 517 kPa (~217.8 K)");
  Check(co2_critical > 266.0f && co2_critical < 267.0f,
        "CO2 critical point derives from its own curve at 6 MPa (~266.3 K)");

  ElementTable::PhaseCurve co2 = raw_co2;
  co2.freezing_k = co2_freezing;
  co2.critical_k = co2_critical;

  // -------- ARM 1: an undescribed element keeps Klei's threshold, untouched.
  PhaseEntry cell{};
  cell.element = kGasCO2;
  cell.mass = 1.0f;
  cell.temperature = 150.0f;  // far below lowTemp - 3, so Klei's branch has already fired
  Check(CondensationAllowed(table, cell, kLiqCO2, table.AnyCondensationRules()),
        "an element with no registered attributes keeps Klei's threshold (gate safe by construction)");

  // Half a ruleset is still no ruleset: a curve with no `sim.can_condense` must not engage.
  WriteCurve(table, /*id=*/1, co2.a, co2.b, co2.freezing_k, co2.critical_k, co2.latent_j_per_kg);
  Check(CondensationAllowed(table, cell, kLiqCO2, table.AnyCondensationRules()),
        "a curve without sim.can_condense is not a rule -- still vanilla");

  // -------- ARM 2: the Mars case. Described, but four orders of magnitude under the floor.
  table.MutableAttributes().WriteF32(table.CanCondenseAttribute(), 1, 1.0f);
  table.MutableAttributes().WriteF32(table.MinLiquidPressureAttribute(), 1,
                                     kCO2MinLiquidPressurePa);
  // 1 kg of CO2 at 210 K in a 1 m^3 cell: n = 1000/44 mol, P = nRT/V ~ 39.7 kPa. Martian
  // surface pressure is lower still; either way it is far under the 517 kPa floor.
  cell.mass = 1.0f;
  cell.temperature = 210.0f;
  const float mars_pressure =
      gas::PressureFromMoles(cell.mass * gas::kGramsPerKilogram / 44.0f, cell.temperature,
                             g_tunables.cell_volume_m3);
  printf("  Mars-like cell: 1.0 kg CO2 at 210 K -> %.1f Pa (floor is %.0f Pa)\n", mars_pressure,
         kCO2MinLiquidPressurePa);
  Check(mars_pressure < kCO2MinLiquidPressurePa, "the Mars-like cell really is under the floor");
  Check(!CondensationAllowed(table, cell, kLiqCO2, table.AnyCondensationRules()),
        "CO2 under its 517 kPa floor REFUSES to condense however cold it gets (the Mars defect)");

  // And it refuses at every temperature, not just this one -- a floor is not a threshold.
  bool refused_everywhere = true;
  for (float t = 60.0f; t <= 190.0f; t += 5.0f) {
    cell.temperature = t;
    if (CondensationAllowed(table, cell, kLiqCO2, table.AnyCondensationRules())) refused_everywhere = false;
  }
  Check(refused_everywhere, "the pressure floor refuses across 60..190 K, not at one temperature");

  // -------- ARM 3: above the floor, the saturation temperature decides.
  //
  // The two tests are NOT independent, and this arm is built around that. A cell's pressure is
  // `nRT/V`, so it falls with its own temperature: cooling a fixed mass toward its saturation
  // point pushes it back DOWN through its pressure floor. 12 kg of CO2 clears 517 kPa at 240 K
  // and no longer does at 214 K, which is the first shape this test was written in and why it
  // failed. The honest arm holds the MASS fixed and moves only the temperature, with the floor
  // cleared at both ends.
  //
  // 14 kg: 556 kPa at 210 K (t_sat 219.1, so it condenses) and 635 kPa at 240 K (t_sat 221.5,
  // so it does not).
  cell.mass = 14.0f;
  cell.temperature = 210.0f;
  const float cold_pressure =
      gas::PressureFromMoles(cell.mass * gas::kGramsPerKilogram / 44.0f, cell.temperature,
                             g_tunables.cell_volume_m3);
  const float cold_t_sat = EvaporationTemperatureClampedK(co2, cold_pressure);
  printf("  14 kg CO2 at 210 K -> %.0f Pa, t_sat = %.2f K\n", cold_pressure, cold_t_sat);
  Check(cold_pressure > kCO2MinLiquidPressurePa, "the pressurised cell clears the floor at 210 K");
  Check(210.0f < cold_t_sat && CondensationAllowed(table, cell, kLiqCO2, table.AnyCondensationRules()),
        "above the floor and below t_sat, the rule permits the transition");

  cell.temperature = 240.0f;
  const float warm_pressure =
      gas::PressureFromMoles(cell.mass * gas::kGramsPerKilogram / 44.0f, cell.temperature,
                             g_tunables.cell_volume_m3);
  const float warm_t_sat = EvaporationTemperatureClampedK(co2, warm_pressure);
  printf("  14 kg CO2 at 240 K -> %.0f Pa, t_sat = %.2f K\n", warm_pressure, warm_t_sat);
  Check(warm_pressure > kCO2MinLiquidPressurePa, "the same cell still clears the floor at 240 K");
  Check(240.0f > warm_t_sat && !CondensationAllowed(table, cell, kLiqCO2, table.AnyCondensationRules()),
        "above the floor and above t_sat, the rule refuses (Temperature >= t_sat -> Invalid)");

  // -------- ARM 3b: RESTRICTIVE-ONLY, asserted end to end through TransitionCell.
  //
  // The property the whole design rests on. `CondensationAllowed` is an `&&` on Klei's branch,
  // so a cell the rule PERMITS still only transitions if Klei's fixed threshold also fired.
  // At 210 K the 14 kg cell above is below its saturation temperature and over its floor --
  // Stationeers would condense it -- and Klei's `lowTemp - 3` is 191.65 K, so nothing happens.
  //
  // That gap is deliberate and is documented at the rule: a transition the rule ADDED would
  // oscillate, because the product liquid's boil-back threshold is still a fixed
  // one-atmosphere constant with no pressure term. Asserting it here means the day someone
  // lifts the restriction, this arm fails and points at the reason.
  {
    World w;
    w.Allocate(3, 3);
    const size_t mid = w.Padded(1 + 1 * 3);
    std::vector<StateChangeOre> ores;

    w.Phase(mid).element = kGasCO2;
    w.Phase(mid).mass = 14.0f;
    w.Phase(mid).temperature = 210.0f;
    const bool fired_permitted = TransitionCell(&w, table, 1 + 1, 1 + 1, &ores);
    Check(!fired_permitted && w.Phase(mid).element == kGasCO2,
          "a cell the RULE permits does not transition unless Klei's threshold also fired "
          "(restrictive-only: the rule can subtract a transition, never add one)");

    // And the subtraction itself, end to end: the same element cold enough for Klei's branch,
    // under its pressure floor. Vanilla would have made this liquid CO2; the rule refuses.
    w.Phase(mid).element = kGasCO2;
    w.Phase(mid).mass = 1.0f;       // 1 kg -> ~37 kPa at 185 K, far under the 517 kPa floor
    w.Phase(mid).temperature = 185.0f;  // under lowTemp - TransitionMargin = 191.65 K
    const bool fired_refused = TransitionCell(&w, table, 1 + 1, 1 + 1, &ores);
    Check(!fired_refused && w.Phase(mid).element == kGasCO2,
          "under the floor, a cell past Klei's threshold stays gas -- the defect fix, end to end");

    // The control that proves the arm above is testing the RULE and not the geometry: the same
    // cell, same temperature, with the rule withdrawn, must transition exactly as vanilla did.
    ElementTable vanilla = MakeCondensationTable();
    w.Phase(mid).element = kGasCO2;
    w.Phase(mid).mass = 1.0f;
    w.Phase(mid).temperature = 185.0f;
    const bool fired_vanilla = TransitionCell(&w, vanilla, 1 + 1, 1 + 1, &ores);
    Check(fired_vanilla && w.Phase(mid).element == kLiqCO2,
          "...and with no rule registered the SAME cell condenses, as vanilla always did");
  }

  // -------- ARM 4: Helium. Floor 0.0 Pa, so ONLY the table stops it.
  WriteCurve(table, /*id=*/5, kN2CurveA, kN2CurveB, 1.0f, 5.2f, 20000.0f);
  table.MutableAttributes().WriteF32(table.CanCondenseAttribute(), 5, 0.0f);
  table.MutableAttributes().WriteF32(table.MinLiquidPressureAttribute(), 5, 0.0f);
  PhaseEntry helium{};
  helium.element = kHelium;
  helium.mass = 1.0f;
  helium.temperature = 2.0f;
  Check(!CondensationAllowed(table, helium, kLiqCO2, table.AnyCondensationRules()),
        "Helium refuses on the CanCondense table alone -- its pressure floor is 0.0 Pa");

  // -------- ARM 5: a curve-carrying LIQUID still freezes.
  // This is the arm that would have caught keying the rule on "has a curve". Liquid nitrogen
  // carries its gas's curve because RegisterFamily pushes one MaterialProperties to both.
  WriteCurve(table, /*id=*/3, kN2CurveA, kN2CurveB, 40.0f, 190.0f, 199000.0f);
  table.MutableAttributes().WriteF32(table.CanCondenseAttribute(), 3, 0.0f);
  table.MutableAttributes().WriteF32(table.MinLiquidPressureAttribute(), 3, 6300.0f);
  PhaseEntry n2{};
  n2.element = kLiqN2;
  n2.mass = 100.0f;
  n2.temperature = 50.0f;  // well under its 63.15 K freezing point
  Check(CondensationAllowed(table, n2, kSolidN2, table.AnyCondensationRules()),
        "a LIQUID carrying a curve and can_condense=0 still freezes (rule is gas->liquid only)");

  // -------- ARM 6: the clamp. Retracting the doc's bypass is only safe if these hold.
  // Below the floor the lower clamp moves the answer a long way -- and every one of those
  // pressures is refused before the curve is ever evaluated, which is why it is unreachable.
  const float raw_at_2470 = EvaporationTemperatureClampedK(raw_co2, 2470.0f);
  const float clamped_at_2470 = EvaporationTemperatureClampedK(co2, 2470.0f);
  printf("  at 2.47 kPa: raw = %.2f K, clamped = %.2f K (gate refuses this pressure first)\n",
         raw_at_2470, clamped_at_2470);
  Check(clamped_at_2470 > raw_at_2470 + 70.0f,
        "below the floor the lower clamp moves t_sat by ~77 K -- the doc's worry, unreachable");
  Check(2470.0f < kCO2MinLiquidPressurePa,
        "...unreachable because 2.47 kPa is refused by the floor before the curve is evaluated");

  // At and above the floor the lower clamp is a no-op, because freezing_k IS raw(floor).
  bool lower_clamp_inert = true;
  for (float p = kCO2MinLiquidPressurePa; p <= 6000000.0f; p *= 1.5f) {
    if (EvaporationTemperatureClampedK(co2, p) < EvaporationTemperatureClampedK(raw_co2, p)) {
      lower_clamp_inert = false;
    }
  }
  Check(lower_clamp_inert,
        "at every pressure the floor admits, the lower clamp is inert (freezing_k == raw(floor))");

  // The upper clamp is the half that earns its keep: above the critical pressure the raw curve
  // would hand back a saturation temperature above the critical temperature, and a cell there
  // would condense into a liquid that cannot exist.
  const float raw_8mpa = EvaporationTemperatureClampedK(raw_co2, 8000000.0f);
  const float clamped_8mpa = EvaporationTemperatureClampedK(co2, 8000000.0f);
  printf("  at 8 MPa: raw = %.2f K, clamped = %.2f K (critical is %.2f K)\n", raw_8mpa,
         clamped_8mpa, co2_critical);
  Check(raw_8mpa > co2_critical && clamped_8mpa <= co2_critical + 1e-3f,
        "above critical pressure the upper clamp holds t_sat at the critical temperature");
  cell.mass = 12.0f;
  cell.temperature = 270.0f;
  Check(270.0f < raw_8mpa && 270.0f > clamped_8mpa,
        "a 270 K cell at 8 MPa would condense UNCLAMPED and correctly refuses CLAMPED");
}

// The cell boil rule (`BoilingAllowed` / `AmbientPressureAtLiquidCellPa`,
// sim/physics.h) -- the other half of the pressure term.
//
// The condensation rule could only ever SUBTRACT a transition because the boil-back test was
// Klei's fixed one-atmosphere `highTemp`. These arms assert the replacement in both
// directions: the ambient pressure a liquid cell sits under, and the gate that reads it.
void TestCellBoilRule() {
  printf("\n=== cell boil rule ===\n");
  ElementTable table = MakeCondensationTable();
  constexpr uint16_t kGasCO2 = 1, kLiqCO2 = 2, kLiqN2 = 3, kSolidN2 = 4;
  (void)kLiqN2;
  (void)kSolidN2;

  // -------- ARM 1: the ambient pressure itself, one column shape at a time.
  //
  // Every number below is arithmetic that can be checked by hand, which is the point: the
  // hydrostatic term is `mass * g` exactly (a 1 m^2 cell cross-section), so a 1000 kg tile is
  // 9806.65 Pa and nothing about it is a fitted constant.
  {
    World w;
    w.Allocate(3, 6);
    const int32_t px = 1 + 1, py0 = 1 + 1;  // padded coords of game column x=1
    ElementTable& t = table;

    // (a) OPEN TO VACUUM. Nothing above, so the only term is the cell's own half-mass.
    w.Phase(w.Padded(1 + 1 * 3)).element = kLiqCO2;
    w.Phase(w.Padded(1 + 1 * 3)).mass = 500.0f;
    w.Phase(w.Padded(1 + 1 * 3)).temperature = 200.0f;
    const float open = AmbientPressureAtLiquidCellPa(w, t, px, py0);
    const float expect_open = 0.5f * 500.0f * 9.80665f;
    printf("  open to vacuum: %.1f Pa (expected %.1f)\n", open, expect_open);
    Check(std::fabs(open - expect_open) < 0.5f,
          "a liquid cell open to vacuum is pressed only by half of its own mass");

    // (b) GAS ABOVE. The gas cell's own nRT/V, plus the same half-mass.
    const size_t above = w.Padded(1 + 2 * 3);
    w.Phase(above).element = kGasCO2;
    w.Phase(above).mass = 1.2f;
    w.Phase(above).temperature = 300.0f;
    const float gas_pa = gas::PressureFromMoles(1.2f * gas::kGramsPerKilogram / 44.0f, 300.0f,
                                                g_tunables.cell_volume_m3);
    const float with_gas = AmbientPressureAtLiquidCellPa(w, t, px, py0);
    printf("  gas above: %.1f Pa = %.1f gas + %.1f head\n", with_gas, gas_pa, expect_open);
    Check(std::fabs(with_gas - (gas_pa + expect_open)) < 1.0f,
          "gas above the column contributes its own pressure");

    // (c) SOLID ABOVE. A sealed cell has no ambient to read and keeps the head alone --
    // which is what leaves Klei's threshold governing a sealed tile.
    w.Phase(above).element = kSolidN2;
    w.Phase(above).mass = 900.0f;
    w.Phase(above).temperature = 50.0f;
    const float sealed = AmbientPressureAtLiquidCellPa(w, t, px, py0);
    printf("  solid above: %.1f Pa\n", sealed);
    Check(std::fabs(sealed - expect_open) < 0.5f,
          "a solid ceiling contributes nothing -- a sealed liquid tile keeps its head only");

    // (d) A COLUMN. Two full liquid tiles on top of the cell, then gas.
    w.Phase(above).element = kLiqCO2;
    w.Phase(above).mass = 1000.0f;
    w.Phase(above).temperature = 200.0f;
    const size_t above2 = w.Padded(1 + 3 * 3);
    w.Phase(above2).element = kLiqCO2;
    w.Phase(above2).mass = 1000.0f;
    w.Phase(above2).temperature = 200.0f;
    const size_t sky = w.Padded(1 + 4 * 3);
    w.Phase(sky).element = kGasCO2;
    w.Phase(sky).mass = 1.2f;
    w.Phase(sky).temperature = 300.0f;
    const float deep = AmbientPressureAtLiquidCellPa(w, t, px, py0);
    const float expect_deep = gas_pa + (2000.0f + 0.5f * 500.0f) * 9.80665f;
    printf("  under 2 full tiles: %.1f Pa (expected %.1f)\n", deep, expect_deep);
    Check(std::fabs(deep - expect_deep) < 1.0f,
          "the column above presses with its own mass -- 1000 kg of liquid is 9.81 kPa, "
          "which is a metre of water and is not a tuned number");
    Check(deep > with_gas,
          "and depth therefore matters: the same cell under two tiles is at a higher "
          "pressure than the same cell open to the same sky");
  }

  // -------- ARM 2: the gate, and ROW 12's EXACT CASE.
  //
  // This is the arm the whole workstream exists for. Without pressure-dependent phase change,
  // condensing CO2 at 2 MPa yields liquid at 241.5 K -- 240 K plus `TransitionOvershoot` --
  // which Klei's fixed 194.65 K boil-back threshold then boils straight back, every substep,
  // re-flooding the room graph on each flip. At 2 MPa the curve puts t_sat at 243.37 K, so the
  // pressure-aware rule refuses that boil and the oscillation cannot start.
  {
    WriteCurve(table, /*id=*/1, kCO2CurveA, kCO2CurveB, 217.82f, 266.31f, 13636.0f);
    ElementTable::PhaseCurve co2;
    Check(table.PhaseCurveOf(kGasCO2, &co2), "the curve is readable off the GAS member");
    const float t_sat_2mpa = EvaporationTemperatureClampedK(co2, 2000000.0f);
    printf("  t_sat at 2 MPa = %.2f K; the liquid row 12 describes is at 241.50 K\n", t_sat_2mpa);
    Check(t_sat_2mpa > 241.5f && t_sat_2mpa < 244.0f,
          "CO2's saturation temperature at 2 MPa is above the 241.5 K a 240 K condensation "
          "leaves behind -- which is what makes the flip-flop impossible");

    World w;
    w.Allocate(3, 4);
    const int32_t px = 1 + 1, py = 1 + 1;
    const size_t mid = w.Padded(1 + 1 * 3);
    const size_t above = w.Padded(1 + 2 * 3);
    std::vector<StateChangeOre> ores;

    // The liquid CO2 cell, under 2 MPa of its own gas. 2 MPa at 300 K is 35.3 kg in a cell.
    auto set_scene = [&](float liquid_t) {
      w.Phase(mid).element = kLiqCO2;
      w.Phase(mid).mass = 0.0f;  // no head: this arm is about the gas term alone
      w.Phase(mid).temperature = liquid_t;
      w.Phase(above).element = kGasCO2;
      w.Phase(above).temperature = 300.0f;
      w.Phase(above).mass = 2000000.0f * 44.0f /
                            (gas::kGasConstantR * 300.0f) / gas::kGramsPerKilogram;
    };
    set_scene(241.5f);
    const float ambient = AmbientPressureAtLiquidCellPa(w, table, px, py);
    printf("  the gas above is %.0f Pa\n", ambient);
    Check(ambient > 1.9e6f && ambient < 2.1e6f, "the scene really is at about 2 MPa");
    Check(!BoilingAllowed(w, table, w.Phase(mid), px, py, kGasCO2, table.AnyPhaseCurves()),
          "ROW 12 UNBLOCKED: liquid CO2 at 241.5 K under 2 MPa is BELOW its saturation "
          "temperature and the rule refuses the boil Klei's fixed threshold wanted");

    // Mass back, so `TransitionCell` has something to transition, and end to end.
    w.Phase(mid).mass = 1.0f;
    const bool fired = TransitionCell(&w, table, px, py, &ores,
                                      PhaseRules{table.AnyCondensationRules(),
                                                 table.AnyPhaseCurves()});
    Check(!fired && w.Phase(mid).element == kLiqCO2,
          "...and end to end through TransitionCell the cell stays liquid CO2");

    // The control. Same cell, same temperature, rule withdrawn: vanilla boils it, which is
    // what proves the arm above is testing the RULE and not the geometry.
    ElementTable vanilla = MakeCondensationTable();
    w.Phase(mid).element = kLiqCO2;
    w.Phase(mid).mass = 1.0f;
    w.Phase(mid).temperature = 241.5f;
    const bool fired_vanilla = TransitionCell(&w, vanilla, px, py, &ores);
    Check(fired_vanilla && w.Phase(mid).element == kGasCO2,
          "...and with no curve registered the SAME cell boils, as vanilla always did -- "
          "which is the oscillation, measured");
  }

  // -------- ARM 3: RESTRICTIVE-ONLY, the same property the condensation rule has.
  //
  // The rule is an `&&` on Klei's branch, so a cell the rule would boil does not boil unless
  // Klei's fixed threshold fired too. Asserting it means the day someone lifts the
  // restriction, this arm fails and points at the reason.
  {
    World w;
    w.Allocate(3, 4);
    const int32_t px = 1 + 1, py = 1 + 1;
    const size_t mid = w.Padded(1 + 1 * 3);
    std::vector<StateChangeOre> ores;

    // FINDING, and it cost this arm one rewrite: with CO2's own numbers there is no case
    // where the rule permits a boil Klei refuses, because the LOWER CLAMP holds t_sat at the
    // freezing point (217.82 K) and that is already above this table's Klei threshold of
    // 194.65 + 3 K. Liquid CO2 below its own triple point cannot exist, so the clamp is
    // saying something true. To assert the restrictive-only PROPERTY, the curve needs a
    // freezing point below Klei's boiling threshold -- which is the ordinary arrangement for
    // every real substance, water included (273.15 K against 372.15 K), and is only unusual
    // for CO2 because its liquid does not exist at one atmosphere at all.
    ElementTable low = MakeCondensationTable();
    WriteCurve(low, /*id=*/1, kCO2CurveA, kCO2CurveB, 100.0f, 266.31f, 13636.0f);
    w.Phase(mid).element = kLiqCO2;
    w.Phase(mid).mass = 1.0f;
    w.Phase(mid).temperature = 150.0f;
    Check(BoilingAllowed(w, low, w.Phase(mid), px, py, kGasCO2, low.AnyPhaseCurves()),
          "in vacuum the rule PERMITS a boil well under Klei's threshold");
    const bool fired = TransitionCell(&w, low, px, py, &ores,
                                      PhaseRules{low.AnyCondensationRules(),
                                                 low.AnyPhaseCurves()});
    Check(!fired && w.Phase(mid).element == kLiqCO2,
          "...and nothing happens anyway: the rule can subtract a boil, never add one");
  }

  // -------- ARM 4: the rule is keyed on the CURVE and the PHASE PAIR, nothing else.
  //
  // Stationeers gates its Liquid case on `MoleHelper.CanEvaporate` (`:223`), which reads true
  // for all fifteen liquids and false for every gas -- so it says exactly what the phase of
  // the element says, and there is no second table to carry. These arms pin that reading.
  {
    World w;
    w.Allocate(3, 3);
    const int32_t px = 1 + 1, py = 1 + 1;
    const size_t mid = w.Padded(1 + 1 * 3);

    // A GAS cell never reaches the rule, whatever its curve says.
    w.Phase(mid).element = kGasCO2;
    w.Phase(mid).mass = 1.0f;
    w.Phase(mid).temperature = 100.0f;
    Check(BoilingAllowed(w, table, w.Phase(mid), px, py, kGasCO2, table.AnyPhaseCurves()),
          "a gas cell is not a liquid and the boil rule declines to have an opinion");

    // A liquid whose high-temperature target is not a gas is not a boil either.
    w.Phase(mid).element = kLiqCO2;
    Check(BoilingAllowed(w, table, w.Phase(mid), px, py, kSolidN2, table.AnyPhaseCurves()),
          "a liquid -> solid target is freezing, not boiling, and keeps Klei's threshold");

    // And an undescribed element keeps Klei's threshold -- unset is not zero, which is what
    // makes the byte-identity gate safe by construction.
    ElementTable bare = MakeCondensationTable();
    Check(!bare.AnyPhaseCurves(),
          "a table nobody has written to reports no curves at all (the offline state)");
    Check(BoilingAllowed(w, bare, w.Phase(mid), px, py, kGasCO2, bare.AnyPhaseCurves()),
          "and with no curve registered the rule permits everything Klei permits");
  }

  // -------- ARM 5: A REFUSED BOIL DOES NOT STRAND THE CELL.
  //
  // `TransitionCell` tests the branches as an if / else-if, so a high branch the rule refuses
  // falls through to the low one. That is not a detail: liquid CO2 at 200 K is below its own
  // triple point, where Klei's fixed 194.65 K boiling point has it becoming GAS and the real
  // substance becomes SOLID. Refusing the boil is what lets the freeze happen, so the rule
  // does not merely subtract a wrong transition -- here it uncovers the right one.
  {
    ElementTable freezes = MakeCondensationTable(/*liquid_co2_freezes=*/true);
    WriteCurve(freezes, /*id=*/1, kCO2CurveA, kCO2CurveB, 217.82f, 266.31f, 13636.0f);
    World w;
    w.Allocate(3, 3);
    const int32_t px = 1 + 1, py = 1 + 1;
    const size_t mid = w.Padded(1 + 1 * 3);
    std::vector<StateChangeOre> ores;
    w.Phase(mid).element = kLiqCO2;
    w.Phase(mid).mass = 1.0f;
    w.Phase(mid).temperature = 200.0f;  // past Klei's 197.65 K boil threshold, under 213.15 K
    const bool fired = TransitionCell(&w, freezes, px, py, &ores,
                                      PhaseRules{freezes.AnyCondensationRules(),
                                                 freezes.AnyPhaseCurves()});
    Check(fired && w.Phase(mid).element == kSolidN2,
          "a boil the rule refuses falls through to the freeze branch: liquid CO2 at 200 K is "
          "below its triple point and becomes SOLID, where vanilla made it gas");

    // The control, and it is the same cell in the same table with the curve withdrawn.
    ElementTable no_curve = MakeCondensationTable(/*liquid_co2_freezes=*/true);
    w.Phase(mid).element = kLiqCO2;
    w.Phase(mid).mass = 1.0f;
    w.Phase(mid).temperature = 200.0f;
    const bool fired_vanilla = TransitionCell(&w, no_curve, px, py, &ores);
    Check(fired_vanilla && w.Phase(mid).element == kGasCO2,
          "...and with no curve the SAME cell boils to gas, which is the transition the rule "
          "replaced rather than merely removed");
  }
}

void TestProjectionMultiPhaseRules() {
  printf("\n=== projection rules on a multi-phase cell (count > 1) ===\n");
  ElementTable table = MakeProjectionTable();
  constexpr uint16_t kGasCO2 = 1, kLiqCO2 = 2, kSolid = 3;

  // -------- MeanTemperature: the single-phase path stays BIT-exact.
  // Not "close to": `m*T/m` is not `T` in float, and projection.h records that every gas
  // scenario went one ulp adrift the one time this division was allowed to happen. The
  // heat-capacity change must not have reintroduced it.
  {
    PhaseEntry one{};
    one.element = kGasCO2; one.mass = 3.25f; one.temperature = 293.15f;
    Check(MeanTemperature(&one, 1, table) == 293.15f,
          "MeanTemperature: one phase returns its own temperature bit-exactly, no division");
    PhaseEntry massless{};
    massless.element = kGasCO2; massless.mass = 0.0f; massless.temperature = 293.15f;
    Check(MeanTemperature(&massless, 1, table) == 293.15f,
          "MeanTemperature: a massless single phase keeps its temperature, not 0 K");
  }

  // -------- MeanTemperature: two phases weight by HEAT CAPACITY, not by mass.
  // Equal masses, specific heats 0.846 and 2.000, temperatures 200 K and 300 K. Mass
  // weighting would say 250.0; the heat-capacity mean is pulled toward the liquid.
  {
    PhaseEntry two[2]{};
    two[0].element = kGasCO2; two[0].mass = 1.0f; two[0].temperature = 200.0f;
    two[1].element = kLiqCO2; two[1].mass = 1.0f; two[1].temperature = 300.0f;
    const float got = MeanTemperature(two, 2, table);
    const float mc0 = 1.0f * 0.846f, mc1 = 1.0f * 2.000f;
    const float want = (mc0 * 200.0f + mc1 * 300.0f) / (mc0 + mc1);
    printf("  two-phase mean: got %.6f K, heat-capacity answer %.6f K, mass answer 250.0 K\n",
           got, want);
    Check(std::fabs(got - want) < 1e-4f,
          "MeanTemperature: two phases are weighted by mass * specific heat");
    Check(std::fabs(got - 250.0f) > 1.0f,
          "MeanTemperature: and that is NOT the mass-weighted answer -- the fix is load-bearing");
  }

  // -------- MeanTemperature: one contributor among several is exact, and the all-zero
  // specific-heat case falls back to mass weighting instead of dividing by zero.
  {
    PhaseEntry two[2]{};
    two[0].element = kGasCO2; two[0].mass = 0.0f; two[0].temperature = 111.0f;
    two[1].element = kLiqCO2; two[1].mass = 4.0f; two[1].temperature = 277.75f;
    Check(MeanTemperature(two, 2, table) == 277.75f,
          "MeanTemperature: a single contributor among several reports its temperature exactly");

    ElementTable zero_table = MakeTestTable();  // every specificHeatCapacity is 0 there
    PhaseEntry z[2]{};
    z[0].element = kO2;  z[0].mass = 1.0f; z[0].temperature = 200.0f;
    z[1].element = kCO2; z[1].mass = 3.0f; z[1].temperature = 300.0f;
    const float zf = MeanTemperature(z, 2, zero_table);
    Check(std::fabs(zf - 275.0f) < 1e-4f,
          "MeanTemperature: all-zero specific heats fall back to the mass-weighted mean");
  }

  // -------- HasSolidPhase / SolidFraction: the premise the relaxed solidity cache rests on.
  // A gas+liquid cell is never PART solid, which is why `!HasSolidPhase` is a sound second
  // arm for `solid_unchanged` and why `count == 1` alone was stricter than its justification.
  {
    PhaseEntry gl[2]{};
    gl[0].element = kGasCO2; gl[0].mass = 2.0f; gl[0].temperature = 250.0f;
    gl[1].element = kLiqCO2; gl[1].mass = 5.0f; gl[1].temperature = 250.0f;
    Check(!HasSolidPhase(gl, 2, table),
          "HasSolidPhase: a gas+liquid cell has no solid phase -- the cache stays valid");
    Check(SolidFraction(gl, 2, table) == 0.0f,
          "SolidFraction: and its solid fraction is exactly 0, so ProjectSolid cannot move");

    PhaseEntry with_solid[2]{};
    with_solid[0].element = kGasCO2; with_solid[0].mass = 2.0f;
    with_solid[1].element = kSolid;  with_solid[1].mass = 5.0f;
    Check(HasSolidPhase(with_solid, 2, table),
          "HasSolidPhase: a cell with real solid mass is part solid -- the cache is surrendered");
    Check(SolidFraction(with_solid, 2, table) > 0.0f && SolidFraction(with_solid, 2, table) < 1.0f,
          "SolidFraction: a part-solid cell reports a fraction strictly between 0 and 1");

    PhaseEntry massless_solid[2]{};
    massless_solid[0].element = kGasCO2; massless_solid[0].mass = 2.0f;
    massless_solid[1].element = kSolid;  massless_solid[1].mass = 0.0f;
    Check(!HasSolidPhase(massless_solid, 2, table),
          "HasSolidPhase: a solid phase carrying no mass does not make the cell part solid");

    // The single-phase SOLID cell is the case a straight substitution of the guard would have
    // broken: it keeps the cache today via the `count == 1` arm, and `HasSolidPhase` is true
    // for it -- so the two arms are genuinely different questions, not one spelled two ways.
    PhaseEntry solid_only{};
    solid_only.element = kSolid; solid_only.mass = 800.0f;
    Check(HasSolidPhase(&solid_only, 1, table),
          "HasSolidPhase: true for a single-phase solid -- which is why the guard needed a "
          "disjunction, not a substitution");
  }

  // -------- DominantElement: by VOLUME across phases, not by mass.
  // Equal masses of two phases with the same molar mass tie and resolve by lower element id;
  // the solid, denser per the table, needs less mass to dominate.
  {
    PhaseEntry two[2]{};
    two[0].element = kLiqCO2; two[0].mass = 1.0f;
    two[1].element = kGasCO2; two[1].mass = 4.0f;
    Check(DominantElement(two, 2, table) == kGasCO2,
          "DominantElement: the larger volume wins across a two-phase list");
    Check(TotalMass(two, 2) == 5.0f, "TotalMass: sums every phase in the list");

    PhaseEntry zero_mass[2]{};
    zero_mass[0].element = kGasCO2; zero_mass[0].mass = 0.0f;
    zero_mass[1].element = kLiqCO2; zero_mass[1].mass = 0.0f;
    Check(DominantElement(zero_mass, 2, table) == kGasCO2,
          "DominantElement: an all-massless list falls back to the first phase rather than "
          "reading uninitialised state");
  }
}

// Single species, two cells, one high-pressure one empty: mass should flow one direction,
// conserve exactly, and pressures should converge.
void TestSinglePairEqualizes() {
  printf("\n=== single-species pair ===\n");
  ElementTable table = MakeTestTable();
  World w;
  w.Allocate(3, 1);
  const size_t a = w.Padded(0);
  const size_t b = w.Padded(1);
  w.Phase(a).temperature = 300.0f;
  w.Phase(b).temperature = 300.0f;
  w.Phase(a).element = kVacuum;
  w.Phase(b).element = kVacuum;

  InjectSpecies(w, a, kO2, 10.0f);  // b starts empty

  const float mass_before = w.GasMass(a, FindSlot(w, a, kO2));
  for (int i = 0; i < 200; ++i) MixPair(w, table, a, b, 0.2f);

  const int slot_a = FindSlot(w, a, kO2);
  const int slot_b = FindSlot(w, b, kO2);
  const float mass_a_after = slot_a >= 0 ? w.GasMass(a, slot_a) : 0.0f;
  const float mass_b_after = slot_b >= 0 ? w.GasMass(b, slot_b) : 0.0f;
  const float total_after = mass_a_after + mass_b_after;

  printf("  before: a=%.4f kg, b=0 kg\n", mass_before);
  printf("  after 200 steps: a=%.4f kg, b=%.4f kg (total %.4f, started %.4f)\n",
         mass_a_after, mass_b_after, total_after, mass_before);
  Check(std::fabs(total_after - mass_before) < 1e-4f, "mass conserved across the pair");
  Check(std::fabs(mass_a_after - mass_b_after) < 0.05f * mass_before,
        "equal-volume equal-temperature pair converges toward equal mass");

  const float pa = CellPressure(w, table, a);
  const float pb = CellPressure(w, table, b);
  printf("  final pressure: a=%.4f Pa, b=%.4f Pa\n", pa, pb);
  Check(std::fabs(pa - pb) < 0.05f * pa, "partial pressures converge");
}

// MixPair carries heat with the mass it moves (moving mass alone would let a promoted room
// gain energy from nothing). Warm O2 on one side, cold CO2 on the other, real specific heats,
// and a vanilla gas under b's mixture so the vanilla-mass share of the ledger booking is
// exercised too. It is not a liquid pool, because the mixture is never given to a cell holding
// liquid (see TestMixPairSkipsLiquid); a vanilla gas sharing a cell with the mixture is a real
// state. MakeTestTable's elements carry no specific heat, which is why this test has its own
// table.
void TestMixPairCarriesHeat() {
  printf("\n=== MixPair carries heat with the mass ===\n");
  std::vector<Element> els(4);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;  els[0].state = kStateVacuum;
  els[1].id = 1;  els[1].state = kStateGas;     els[1].molarMass = 0.032f;
  els[1].specificHeatCapacity = 1.005f;         // O2
  els[2].id = 2;  els[2].state = kStateGas;     els[2].molarMass = 0.044f;
  els[2].specificHeatCapacity = 0.846f;         // CO2
  els[3].id = 3;  els[3].state = kStateGas;     els[3].molarMass = 0.028f;
  els[3].specificHeatCapacity = 1.040f;         // N2, held as vanilla mass
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic ElementTable failed to load\n");
    ++g_fail_count;
    return;
  }

  World w;
  w.Allocate(3, 1);
  const size_t a = w.Padded(0);
  const size_t b = w.Padded(1);
  w.Phase(a).element = 0;
  w.Phase(a).temperature = 400.0f;
  w.Phase(b).element = 3;  // 0.5 kg of vanilla N2 shares b's temperature with the mixture
  w.Phase(b).mass = 0.5f;
  w.Phase(b).temperature = 250.0f;
  InjectSpecies(w, a, 1, 2.0f);
  InjectSpecies(w, b, 2, 2.0f);

  auto cell_energy = [&](size_t c) {
    double hc = w.Phase(c).mass > 0.0f
                    ? static_cast<double>(w.Phase(c).mass) *
                          table.At(w.Phase(c).element).specificHeatCapacity
                    : 0.0;
    for (int s = 0; s < kMaxSpeciesPerCell; ++s) {
      if (!(w.GasOccupiedMask(c) & (1u << s))) continue;
      hc += static_cast<double>(w.GasMass(c, s)) * table.At(w.GasSpecies(c, s)).specificHeatCapacity;
    }
    return hc * w.Phase(c).temperature;
  };
  const double before = cell_energy(a) + cell_energy(b);
  const double grid_before = GridCellEnergy(w, table, b);
  const double emitted_before = w.EnergyBooks().emitted;
  for (int i = 0; i < 200; ++i) MixPair(w, table, a, b, 0.2f);
  const double after = cell_energy(a) + cell_energy(b);
  const double booked = w.EnergyBooks().emitted - emitted_before;
  const double grid_delta = GridCellEnergy(w, table, b) - grid_before;

  printf("  a %.4f K, b %.4f K; m*c*T %.6f -> %.6f kJ (drift %.3e)\n", w.Phase(a).temperature,
         w.Phase(b).temperature, before, after, after - before);
  printf("  vanilla N2 in b: grid energy moved %.6f kJ, ledger booked %.6f kJ\n", grid_delta, booked);
  Check(std::fabs(after - before) < 1e-4 * before,
        "energy conserved: the pair's total m*c*T is unchanged after 200 steps of mixing");
  Check(w.Phase(a).temperature < 400.0f && w.Phase(b).temperature > 250.0f,
        "the heat moved: a cooled from 400 K as cold CO2 arrived, b warmed from 250 K as warm O2 "
        "arrived");
  Check(grid_delta > 0.0 && std::fabs(booked - grid_delta) < 1e-9 + 1e-6 * std::fabs(grid_delta),
        "the vanilla gas in b warmed with the mixture, and the ledger booked exactly that as "
        "emitted energy -- the mixture is outside the grid's books");
}

// Film/headspace coexistence and transactional full-cell evacuation.
ElementTable MakeLiquidMixtureTable(bool physical_masses = false) {
  std::vector<Element> els(5);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;  els[0].state = kStateVacuum;
  els[1].id = 1;  els[1].state = kStateGas;     els[1].molarMass = 0.032f;
  els[1].specificHeatCapacity = 1.005f;         // O2
  els[2].id = 2;  els[2].state = kStateGas;     els[2].molarMass = 0.044f;
  els[2].specificHeatCapacity = 0.846f;         // CO2
  els[3].maxMass = 1000.0f;
  els[3].viscosity = 125.0f;
  els[3].id = 3;  els[3].state = kStateLiquid;  els[3].specificHeatCapacity = 4.179f;  // water
  els[4].id = 4;  els[4].state = kStateSolid;   els[4].specificHeatCapacity = 0.8f;    // rock
  if (physical_masses) { els[1].molarMass = 32.0f; els[2].molarMass = 44.0f; }
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

// The same five elements with water freezing to the rock (the small-freeze preflight arm):
// water's low transition is the rock at 273.15 K, and the rock's default mass makes a 10 kg
// film a small freeze (10 / 1000 <= the 0.8 `SmallFreezeOreRatio`). The rock keeps maxMass 0,
// so it has no gas volume and the transition reaches the gas preflight.
ElementTable MakeFilmFreezeTable() {
  std::vector<Element> els(5);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;  els[0].state = kStateVacuum;
  els[1].id = 1;  els[1].state = kStateGas;     els[1].molarMass = 0.032f;
  els[1].specificHeatCapacity = 1.005f;         // O2
  els[2].id = 2;  els[2].state = kStateGas;     els[2].molarMass = 0.044f;
  els[2].specificHeatCapacity = 0.846f;         // CO2
  els[3].maxMass = 1000.0f;
  els[3].viscosity = 125.0f;
  els[3].id = 3;  els[3].state = kStateLiquid;  els[3].specificHeatCapacity = 4.179f;  // water
  els[3].lowTemp = 273.15f;  els[3].lowTempTransitionIdx = 4;
  els[3].highTemp = 372.15f; els[3].highTempTransitionIdx = kNoElement;
  els[4].id = 4;  els[4].state = kStateSolid;   els[4].specificHeatCapacity = 0.8f;    // rock
  els[4].defaultValues.mass = 1000.0f;
  for (int k : {0, 1, 2, 4}) {
    els[k].lowTempTransitionIdx = kNoElement;
    els[k].highTempTransitionIdx = kNoElement;
  }
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic film-freeze ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

// Subcases of the liquid/mixture admission arm; keep the published arm census unchanged.
bool FilmRoomRegression(ElementTable table) {
  World w;
  w.Allocate(15, 9);
  // 35 DirtyWater films, endpoints 0.035 and 0.47 kg, exact prescribed sum 7.76 kg.
  double film_mass = 0.0;
  for (size_t c = 0; c < 135; ++c) {
    const size_t p = w.Padded(c);
    w.Phase(p).temperature = 295.0f;
    if (c < 35) {
      w.Phase(p).element = 3;
      w.Phase(p).mass = c == 0 ? 0.035f : c == 34 ? 0.47f : 7.255f / 33.0f;
      film_mass += w.Phase(p).mass;
    }
  }
  // Physically correct molecular masses for this room (the older synthetic fixtures use
  // deliberately tiny molar masses). The film's full-cell definition is 1000 kg/m3.
  table = MakeLiquidMixtureTable(true);
  InjectSpecies(w, w.Padded(0), 1, 150.0f);
  InjectSpecies(w, w.Padded(134), 2, 40.0f);
  auto totals = [&]() {
    double mass = 0.0, energy = 0.0;
    for (size_t c = 0; c < 135; ++c) {
      const size_t p = w.Padded(c);
      double hc = gas::GasHeatCapacity(w, table, p);
      for (int k = 0; k < kMaxSpeciesPerCell; ++k) mass += w.GasMass(p, k);
      hc += static_cast<double>(w.Phase(p).mass) * table.At(w.Phase(p).element).specificHeatCapacity;
      energy += hc * w.Phase(p).temperature;
    }
    return std::pair<double, double>(mass, energy);
  };
  const auto before = totals();
  RoomGraph rooms = BuildRoomGraph(w, table, 15, 9);
  SetRoomOwned(rooms, 0, true);
  for (int i = 0; i < 12000; ++i) {
    EvictMixtureFromCondensedCells(w, table, rooms, 0);
    MixRoomPooled(w, table, rooms, 0.5f);
  }
  double volume = 0.0, moles = 0.0;
  for (size_t c = 0; c < 135; ++c) {
    volume += GasVolume(w, table, w.Padded(c));
    moles += CellMoles(w, table, w.Padded(c));
  }
  const double expected = moles * g_tunables.gas_constant_r * 295.0 / volume;
  const double full = moles * g_tunables.gas_constant_r * 295.0 / 135.0;
  double worst = 0.0, worst_full = 0.0;
  int occupied = 0;
  for (size_t c = 0; c < 135; ++c) {
    const size_t p = w.Padded(c);
    occupied += w.GasOccupiedMask(p) != 0;
    worst = std::max(worst, std::fabs(CellPressure(w, table, p) / expected - 1.0));
    worst_full = std::max(worst_full, std::fabs(CellPressure(w, table, p) / full - 1.0));
  }
  const auto after = totals();
  OniRoomAggregate aggregate{};
  const bool aggregated = ComputeRoomAggregate(w, table, rooms, 0, &aggregate);
  bool ok = occupied == 135 && worst < 0.01 && worst_full < 0.01 &&
      std::fabs(film_mass - 7.76) < 1e-6 && std::fabs(after.first - before.first) < 1e-4 &&
      std::fabs(after.second - before.second) < 1e-5 * before.second && aggregated &&
      aggregate.mixtureCellCount == 135 && std::fabs(aggregate.meanPressurePa / expected - 1.0) < 0.01;
  printf("  135-cell DirtyWater regression: %s, films %.6f kg, gas %.6f kg, Vgas %.9f m3, "
         "occupied %d, worst P %.6f%% / full %.6f%%, mass drift %.3g, energy drift %.3g\n",
         ok ? "PASS" : "FAIL", film_mass, after.first, volume, occupied, worst * 100,
         worst_full * 100, after.first - before.first, after.second - before.second);
  // Unequal-volume pressure and stirring equilibrium, plus transactional admission refusal.
  World pair;
  pair.Allocate(2, 1);
  const size_t a = pair.Padded(0), b = pair.Padded(1);
  pair.Phase(a).temperature = pair.Phase(b).temperature = 295.0f;
  pair.Phase(b).element = 3; pair.Phase(b).mass = 500.0f;
  InjectSpecies(pair, a, 1, 2.0f); InjectSpecies(pair, b, 1, 1.0f);
  const float pa = CellPressure(pair, table, a);
  const bool stirred = StirPair(pair, table, a, b, 0.125f);
  ok &= !stirred && std::fabs(CellPressure(pair, table, b) / pa - 1.0f) < 1e-6f;
  RoomGraph pg = BuildRoomGraph(pair, table, 2, 1);
  SetRoomOwned(pg, 0, true);
  pair.MutableProperties(a) |= kGasImpermeable;
  ok &= !AdmitLiquid(pair, table, &pg, b, 3, 1000.0f, 0) && pair.GasMass(b, 0) == 1.0f;
  ok &= GasVolumeForLiquid(table, 4, 0.0f) == 0.0f &&
        GasVolumeForLiquid(table, 3, 1001.0f) == 0.0f;
  Tunables larger = g_tunables;
  larger.cell_volume_m3 = 2.0f;
  ok &= std::fabs(GasVolumeForLiquid(table, 3, 500.0f, larger) - 1.0f) < 1e-6f;
  ok &= GasVolumeForLiquid(table, 3, 999.998f) > 0.0f &&
        GasVolumeForLiquid(table, 3, 999.9995f) == 0.0f;
  for (float invalid : {0.0f, -1.0f, std::numeric_limits<float>::infinity(),
                        std::numeric_limits<float>::quiet_NaN()}) {
    ElementTable invalid_table = table;
    invalid_table.MutableAttributes().WriteF32(invalid_table.LiquidDensityAttribute(), 3, invalid);
    ok &= GasVolumeForLiquid(invalid_table, 3, 0.1f) == 0.0f;
  }
  ElementTable dense = table;
  dense.MutableAttributes().WriteF32(dense.LiquidDensityAttribute(), 3, 2000.0f);
  ok &= std::fabs(GasVolumeForLiquid(dense, 3, 500.0f) - 0.75f) < 1e-6f;
  // A hot film falls/spreads while gas remains spatially owned. Close the combined books.
  World moving;
  moving.Allocate(3, 3);
  for (size_t c = 0; c < 9; ++c) {
    const size_t p = moving.Padded(c);
    moving.Phase(p).temperature = 300.0f;
    InjectSpecies(moving, p, 1, 1.0f);
  }
  moving.Phase(moving.Padded(7)).element = 3;
  moving.Phase(moving.Padded(7)).mass = 0.47f;
  moving.Phase(moving.Padded(7)).temperature = 350.0f;
  RoomGraph moving_rooms = BuildRoomGraph(moving, table, 3, 3);
  SetRoomOwned(moving_rooms, 0, true);
  auto moving_energy = [&]() {
    double total = 0.0;
    for (size_t c = 0; c < 9; ++c) {
      const size_t p = moving.Padded(c);
      total += GridCellEnergy(moving, table, p) + gas::GasHeatCapacity(moving, table, p) *
               moving.Phase(p).temperature;
    }
    return total;
  };
  const double moving_before = moving_energy();
  for (int i = 0; i < 20; ++i)
    for (size_t ri = 0; ri < moving.RegionCount(); ++ri)
      StepFlow(&moving, table, false, 0, ri, &moving_rooms);
  double liquid_after = 0.0;
  for (size_t c = 0; c < 9; ++c) {
    const size_t p = moving.Padded(c);
    liquid_after += moving.Phase(p).mass;
    ok &= moving.GasMass(p, FindSlot(moving, p, 1)) == 1.0f;
  }
  ok &= std::fabs(moving_energy() - moving_before) < 1e-5 * moving_before &&
        std::fabs(liquid_after - 0.47) < 1e-6 && moving.Phase(moving.Padded(7)).mass < 0.47f;
  printf("  moving film: liquid %.9f kg, combined energy drift %.6g kJ: %s\n",
         liquid_after, moving_energy() - moving_before, ok ? "PASS" : "FAIL");
  DiseaseTable diseases;
  // Actual drain-side add/removal: instant equilibration closes both layers' energy books.
  World landing;
  landing.Allocate(3, 3);
  const size_t landing_cell = landing.Padded(4);
  landing.Phase(landing_cell).temperature = 400.0f;
  InjectSpecies(landing, landing_cell, 1, 1.0f);
  const CellModContext cm{&landing, &table, &diseases, 0};
  const double incoming = 0.47 * table.At(3).specificHeatCapacity * 290.0;
  const double gas_before = gas::GasHeatCapacity(landing, table, landing_cell) * 400.0;
  AddLiquid(cm, landing_cell, 3, 0.47f, 290.0f, 0xFF, 0);
  const double landed_energy = GridCellEnergy(landing, table, landing_cell) +
      gas::GasHeatCapacity(landing, table, landing_cell) * landing.Phase(landing_cell).temperature;
  ok &= landing.Phase(landing_cell).mass == 0.47f &&
        std::fabs(landed_energy - gas_before - incoming) < 1e-5 * landed_energy;
  const float shared_t = landing.Phase(landing_cell).temperature;
  RemoveFromCell(cm, landing_cell, kStateLiquid, -0.47f);
  ok &= landing.Phase(landing_cell).mass == 0.0f &&
        landing.Phase(landing_cell).temperature == shared_t && landing.GasMass(landing_cell, 0) == 1.0f;
  for (size_t c = 0; c < 9; ++c)
    if (c != 4) landing.Phase(landing.Padded(c)).element = 4;
  // A sourceless add (its caller has given the mass up) is never refused, or the mass would be
  // deleted. With no neighbour to evacuate into, the slots stay parked in a cell with no
  // headspace (pressure 0, so no mixing pair touches them) until a mixing tick can move them,
  // and the one shared temperature closes both layers' energy books.
  const double full_before = GridCellEnergy(landing, table, landing_cell) +
      gas::GasHeatCapacity(landing, table, landing_cell) * landing.Phase(landing_cell).temperature;
  const double full_incoming = 1000.0 * table.At(3).specificHeatCapacity * 290.0;
  AddLiquid(cm, landing_cell, 3, 1000.0f, 290.0f, 0xFF, 0);
  const double full_after = GridCellEnergy(landing, table, landing_cell) +
      gas::GasHeatCapacity(landing, table, landing_cell) * landing.Phase(landing_cell).temperature;
  ok &= landing.Phase(landing_cell).mass == 1000.0f && landing.GasMass(landing_cell, 0) == 1.0f &&
        !(GasVolume(landing, table, landing_cell) > 0.0f) &&
        CellPressure(landing, table, landing_cell) == 0.0f &&
        std::fabs(full_after - full_before - full_incoming) < 1e-5 * full_after;
  printf("  landing / drain / sourceless full inflow lands, gas parked: %s\n", ok ? "PASS" : "FAIL");
  // The existing blob stores vanilla films and gas slots independently, without a version change.
  const auto bytes = EncodeSaveBlob(w.ToBlob(0, 0, table, diseases));
  SaveBlob decoded;
  std::string error;
  World loaded;
  const bool restored = DecodeSaveBlob(bytes.data(), bytes.size(), &decoded, &error) &&
                        loaded.FromBlob(decoded, table, diseases, &error);
  ok &= restored;
  if (restored) {
    for (size_t c = 0; c < 135; ++c) {
      const size_t p = w.Padded(c), q = loaded.Padded(c);
      ok &= w.Phase(p).element == loaded.Phase(q).element &&
            w.Phase(p).mass == loaded.Phase(q).mass &&
            w.Phase(p).temperature == loaded.Phase(q).temperature &&
            CellPressure(w, table, p) == CellPressure(loaded, table, q);
    }
  }
  printf("  unequal volume stir / full fill refusal / densities / epsilon / film save: %s\n",
         ok ? "PASS" : "FAIL");
  // An eviction through a throwaway graph (the drain-side and transition sites build one on the
  // spot) must not wake the target through it: the live graph's awake count would stay 0 and
  // the room would be skipped. Deferred, the next mixing tick wakes it through the live graph.
  World wake;
  wake.Allocate(2, 1);
  const size_t wa = wake.Padded(0), wb = wake.Padded(1);
  wake.Phase(wa).temperature = wake.Phase(wb).temperature = 295.0f;
  InjectSpecies(wake, wa, 1, 1.0f);
  wake.Phase(wa).element = 3; wake.Phase(wa).mass = 1000.0f;
  RoomGraph live = BuildRoomGraph(wake, table, 2, 1);
  SetRoomOwned(live, 0, true);
  for (size_t q : {wa, wb}) { wake.MutableGasSleeping(q) = 1; RoomOnCellSlept(live, q); }
  RoomGraph scratch = BuildRoomGraph(wake, table, 2, 1);
  const bool evicted = EvictMixture(wake, table, &scratch, wa, 0, true);
  const bool deferred = evicted && wake.GasOccupiedMask(wa) == 0 && FindSlot(wake, wb, 1) >= 0 &&
      wake.GasSleeping(wb) == 1 && wake.GasDirty(wb) == 1 && live.awake_count[0] == 0;
  std::vector<uint8_t> wake_stable(wake.GameCount(), 0);
  TickRoomPooledMixing(wake, table, live, 0.5f, wake_stable, 1000);
  const bool woke = wake.GasSleeping(wb) == 0 && live.awake_count[0] > 0;
  ok &= deferred && woke;
  printf("  scratch-graph eviction defers its wake to the live graph: %s (deferred %d, woke %d)\n",
         deferred && woke ? "PASS" : "FAIL", deferred, woke);
  return ok;
}

void TestLiquidMeetsMixture() {
  printf("\n=== liquid films share gas headspace ===\n");
  ElementTable table = MakeLiquidMixtureTable();
  constexpr uint16_t kWater = 3, kRock = 4;
  auto slots_mass = [&](const World& w, size_t c) {
    double m = 0.0;
    for (int s = 0; s < kMaxSpeciesPerCell; ++s) {
      if (w.GasOccupiedMask(c) & (1u << s)) m += w.GasMass(c, s);
    }
    return m;
  };
  auto cell_energy = [&](const World& w, size_t c) {
    double hc = w.Phase(c).mass > 0.0f
                    ? static_cast<double>(w.Phase(c).mass) *
                          table.At(w.Phase(c).element).specificHeatCapacity
                    : 0.0;
    for (int s = 0; s < kMaxSpeciesPerCell; ++s) {
      if (!(w.GasOccupiedMask(c) & (1u << s))) continue;
      hc += static_cast<double>(w.GasMass(c, s)) *
            table.At(w.GasSpecies(c, s)).specificHeatCapacity;
    }
    return hc * w.Phase(c).temperature;
  };

  // MixPair shares a film cell and equilibrates the two layers' heat.
  {
    World w;
    w.Allocate(2, 1);
    const size_t a = w.Padded(0), b = w.Padded(1);
    w.Phase(a).element = 0;
    w.Phase(a).temperature = 300.0f;
    w.Phase(b).element = kWater;
    w.Phase(b).mass = 0.5f;
    w.Phase(b).temperature = 280.0f;
    InjectSpecies(w, a, kO2, 2.0f);
    for (int i = 0; i < 50; ++i) MixPair(w, table, a, b, 0.2f);
    printf("  gas beside water: water cell slots mask 0x%02x after 50 steps\n",
           w.GasOccupiedMask(b));
    Check(w.GasOccupiedMask(b) != 0 && w.Phase(b).temperature > 280.0f && FilmRoomRegression(table),
          "MixPair admits films, shares heat, and passes the headspace regression subcases");
    InjectSpecies(w, b, kCO2, 0.1f);
    const double total_before = slots_mass(w, a) + slots_mass(w, b);
    for (int i = 0; i < 50; ++i) MixPair(w, table, a, b, 0.2f);
    const int sb = FindSlot(w, b, kCO2);
    const float left = sb >= 0 ? w.GasMass(b, sb) : 0.0f;
    printf("  stray CO2 in the water cell: 0.1000 kg -> %.4f kg\n", left);
    Check(left < 0.1f && std::fabs(slots_mass(w, a) + slots_mass(w, b) - total_before) < 1e-6,
          "a film cell exchanges species with its neighbour, conserving mass");
  }

  // EvictMixture, into the first qualifying neighbour, heat and all.
  {
    World w;
    w.Allocate(3, 3);
    for (size_t c = 0; c < 9; ++c) w.Phase(w.Padded(c)).temperature = 290.0f;
    const size_t mid = w.Padded(4), up = w.Padded(7), left = w.Padded(3);
    w.Phase(mid).element = kWater;  // a liquid cell carrying stray slots
    w.Phase(mid).mass = 10.0f;
    w.Phase(mid).temperature = 300.0f;
    InjectSpecies(w, mid, kO2, 1.0f);
    InjectSpecies(w, mid, kCO2, 0.5f);
    w.Phase(up).temperature = 250.0f;
    InjectSpecies(w, up, kO2, 0.2f);
    RoomGraph g = BuildRoomGraph(w, table, 3, 3);
    w.MutableGasSleeping(up) = 1;
    RoomOnCellSlept(g, up);
    const int32_t awake_before = g.awake_count[static_cast<size_t>(g.room_of[up])];
    const double mass_before = slots_mass(w, mid) + slots_mass(w, up);
    const double energy_before = cell_energy(w, mid) + cell_energy(w, up);
    const double emitted_before = w.EnergyBooks().emitted;
    const bool ok = EvictMixture(w, table, &g, mid, 0);
    const double energy_after = cell_energy(w, mid) + cell_energy(w, up);
    printf("  evict up: ok %d, mid mask 0x%02x, up O2 %.4f CO2 %.4f kg at %.4f K; "
           "m*c*T %.6f -> %.6f kJ\n",
           ok, w.GasOccupiedMask(mid), w.GasMass(up, FindSlot(w, up, kO2)),
           w.GasMass(up, FindSlot(w, up, kCO2)), w.Phase(up).temperature, energy_before,
           energy_after);
    Check(ok && w.GasOccupiedMask(mid) == 0 && w.Phase(mid).temperature == 300.0f &&
              std::fabs(slots_mass(w, up) - mass_before) < 1e-6,
          "EvictMixture moves every slot to the neighbour above (rotation 0), all the mass, "
          "and leaves the liquid's temperature alone");
    Check(std::fabs(energy_after - energy_before) < 1e-9 * energy_before &&
              w.Phase(up).temperature > 250.0f && w.Phase(up).temperature < 300.0f,
          "the heat goes with the gas: the pair's m*c*T is unchanged and the target settles "
          "between the two temperatures");
    Check(w.EnergyBooks().emitted == emitted_before,
          "a target holding no vanilla mass books nothing on the grid's ledger");
    Check(w.GasSleeping(up) == 0 &&
              g.awake_count[static_cast<size_t>(g.room_of[up])] == awake_before + 1,
          "the target is woken and the room's awake count follows");

    // A partial film above remains the first eligible evacuation target.
    w.Phase(up).element = kWater;
    w.Phase(up).mass = 5.0f;
    InjectSpecies(w, mid, kCO2, 0.3f);
    const bool ok2 = EvictMixture(w, table, &g, mid, 0);
    Check(ok2 && FindSlot(w, up, kCO2) >= 0 && w.GasOccupiedMask(mid) == 0 &&
              FindSlot(w, left, kCO2) < 0,
          "a neighbour holding a thin liquid film accepts evacuated gas in its headspace");
  }

  // Refusal: a one-cell room has no neighbour to take the gas, so nothing moves.
  {
    World w;
    w.Allocate(3, 3);
    for (size_t c = 0; c < 9; ++c) {
      w.Phase(w.Padded(c)).element = kRock;
      w.Phase(w.Padded(c)).mass = 100.0f;
      w.Phase(w.Padded(c)).temperature = 290.0f;
    }
    const size_t mid = w.Padded(4);
    w.Phase(mid).element = kWater;
    w.Phase(mid).mass = 10.0f;
    InjectSpecies(w, mid, kO2, 1.0f);
    RoomGraph g = BuildRoomGraph(w, table, 3, 3);
    const bool ok = EvictMixture(w, table, &g, mid, 0);
    Check(!ok && std::fabs(slots_mass(w, mid) - 1.0) < 1e-9,
          "with nowhere to go EvictMixture refuses and the slots stay exactly as they were");
  }

  // SwapMixture: the slots travel with the PhaseEntry.
  {
    World w;
    w.Allocate(1, 2);
    const size_t lo = w.Padded(0), hi = w.Padded(1);
    InjectSpecies(w, lo, kO2, 0.4f);
    w.MutableGasSleeping(lo) = 1;
    SwapMixture(w, lo, hi);
    Check(w.GasOccupiedMask(lo) == 0 && FindSlot(w, hi, kO2) >= 0 &&
              w.GasMass(hi, FindSlot(w, hi, kO2)) == 0.4f && w.GasSleeping(hi) == 1 &&
              w.GasSleeping(lo) == 0,
          "SwapMixture exchanges the slots and the sleep flags of the two cells");
  }

  // Film heat (1): AddSolid's vertical-displacement overwrite over a sealed film cell. The liquid
  // has nowhere to go and the gas cannot be evacuated, so the gas stays parked under the solid;
  // the overwrite writes the solid's temperature and the parked gas keeps its own heat.
  {
    World w;
    w.Allocate(3, 3);
    for (size_t c = 0; c < 9; ++c) {
      w.Phase(w.Padded(c)).element = kRock;
      w.Phase(w.Padded(c)).mass = 100.0f;
      w.Phase(w.Padded(c)).temperature = 290.0f;
    }
    const size_t mid = w.Padded(4);
    w.Phase(mid).element = kWater;
    w.Phase(mid).mass = 0.47f;
    w.Phase(mid).temperature = 400.0f;
    InjectSpecies(w, mid, kO2, 1.0f);
    DiseaseTable diseases;
    const CellModContext cm{&w, &table, &diseases, 0};
    const double gas_heat = GasHeatCapacity(w, table, mid) * w.Phase(mid).temperature;
    AddSolid(cm, mid, kRock, 10.0f, 290.0f, 0xFF, 0, kDoVerticalDisplacement);
    const double expected = 10.0 * table.At(kRock).specificHeatCapacity * 290.0 + gas_heat;
    const double got = cell_energy(w, mid);
    printf("  cx-008 AddSolid over a sealed film: cell %.6f kJ, expected %.6f kJ\n", got, expected);
    Check(w.Phase(mid).element == kRock && w.Phase(mid).mass == 10.0f &&
              std::fabs(slots_mass(w, mid) - 1.0) < 1e-9 &&
              std::fabs(got - expected) < 1e-6 * expected,
          "cx-008: AddSolid's displacement overwrite keeps the parked gas's heat (solid + gas "
          "energy closes)");
  }

  // Film heat (2): FlowKeepInflow's spawn branch over a film holding resident gas. stepflowtest's
  // shape: W (100 kg, 300 K) takes inflow from L (900 kg, 350 K) earlier in the sweep, then falls
  // into the open cell below as a particle at its start mass and temperature; W keeps the inflow
  // at the temperature that closes the liquid's books, and the gas keeps its own heat. The
  // freeze table's water has the 273.15 / 372.15 K window `SpawnFallingLiquid` tests (the
  // mixture table's water has none, so no particle would spawn); the heat capacities match.
  {
    const ElementTable flow = MakeFilmFreezeTable();
    World w;
    w.Allocate(5, 4);
    auto pad = [&](int x, int y) { return w.Padded(static_cast<size_t>(x + y * 5)); };
    auto set = [&](int x, int y, uint16_t el, float kg, float t) {
      PhaseEntry& p = w.Phase(pad(x, y));
      p.element = el;
      p.mass = kg;
      p.temperature = t;
    };
    for (int y = 0; y < 4; ++y)
      for (int x = 0; x < 5; ++x) set(x, y, kRock, 100.0f, 300.0f);
    set(1, 2, kWater, 900.0f, 350.0f);
    set(1, 1, kWater, 900.0f, 350.0f);
    set(2, 2, kWater, 100.0f, 300.0f);
    set(2, 1, 0, 0.0f, 0.0f);
    set(3, 2, 0, 0.0f, 0.0f);
    const size_t wc = pad(2, 2);
    InjectSpecies(w, wc, kO2, 5.0f);
    auto total = [&]() {
      double e = 0.0;
      for (size_t c = 0; c < 20; ++c) e += cell_energy(w, w.Padded(c));
      return e;
    };
    const double before = total();
    RoomGraph rooms = BuildRoomGraph(w, flow, 5, 4);
    std::vector<SpawnFallingLiquidInfo> falling;
    const Tunables saved = g_tunables;
    g_tunables.flow_keep_inflow = 1;
    for (size_t ri = 0; ri < w.RegionCount(); ++ri)
      StepFlow(&w, flow, false, 0, ri, &rooms, &falling, nullptr, true, nullptr);
    g_tunables = saved;
    double after = total();
    for (const SpawnFallingLiquidInfo& f : falling)
      after += static_cast<double>(f.mass) * table.At(kWater).specificHeatCapacity * f.temperature;
    printf("  cx-008 keep-inflow spawn over a film with gas: %zu particle(s), W %.4f kg at "
           "%.4f K, energy drift %.6g kJ\n",
           falling.size(), w.Phase(wc).mass, w.Phase(wc).temperature, after - before);
    Check(falling.size() == 1 && w.Phase(wc).element == kWater && w.Phase(wc).mass > 0.0f &&
              std::fabs(slots_mass(w, wc) - 5.0) < 1e-9 &&
              std::fabs(after - before) < 1e-7 * before,
          "cx-008: FlowKeepInflow's kept-temperature closure keeps the resident gas's heat "
          "(grid + gas + particle energy closes)");
  }

  // Film heat (3): a thin film whose freeze is a small freeze drops ore and empties the cell, so a
  // resident gas that cannot be evacuated no longer refuses it; the gas keeps its heat.
  {
    const ElementTable freeze = MakeFilmFreezeTable();
    World w;
    w.Allocate(3, 3);
    for (size_t c = 0; c < 9; ++c) {
      w.Phase(w.Padded(c)).element = kRock;
      w.Phase(w.Padded(c)).mass = 100.0f;
      w.Phase(w.Padded(c)).temperature = 260.0f;
    }
    const size_t mid = w.Padded(4);
    w.Phase(mid).element = kWater;
    w.Phase(mid).mass = 10.0f;
    w.Phase(mid).temperature = 250.0f;
    InjectSpecies(w, mid, kO2, 1.0f);
    const double gas_before = GasHeatCapacity(w, freeze, mid) * w.Phase(mid).temperature;
    std::vector<StateChangeOre> ores;
    const bool fired = TransitionCell(&w, freeze, 1 + 1, 1 + 1, &ores, PhaseRules{}, nullptr,
                                      nullptr, true);
    const double after = GridCellEnergy(w, freeze, mid) +
                         GasHeatCapacity(w, freeze, mid) * w.Phase(mid).temperature;
    printf("  cx-008 small freeze under sealed gas: fired %d, ores %zu, element %u, "
           "energy %.6f -> %.6f kJ\n",
           fired, ores.size(), w.Phase(mid).element, gas_before, after);
    Check(fired && ores.size() == 1 && ores[0].element == kRock && ores[0].mass == 10.0f &&
              freeze.Phase(w.Phase(mid).element) != kStateLiquid &&
              std::fabs(slots_mass(w, mid) - 1.0) < 1e-9 &&
              std::fabs(after - gas_before) < 1e-9 * gas_before,
          "cx-008: a small freeze under gas that cannot evacuate drops ore and keeps the gas's "
          "heat");
  }
}

// Two DIFFERENT species, each starting on opposite sides, should each equalize
// independently (Dalton's law) rather than the mixture behaving as one lump.
void TestTwoSpeciesIndependent() {
  printf("\n=== two independent species, opposite starting sides ===\n");
  ElementTable table = MakeTestTable();
  World w;
  w.Allocate(3, 1);
  const size_t a = w.Padded(0);
  const size_t b = w.Padded(1);
  w.Phase(a).temperature = 300.0f;
  w.Phase(b).temperature = 300.0f;

  InjectSpecies(w, a, kO2, 10.0f);   // only in a
  InjectSpecies(w, b, kCO2, 10.0f);  // only in b

  for (int i = 0; i < 200; ++i) MixPair(w, table, a, b, 0.2f);

  const int o2_a = FindSlot(w, a, kO2), o2_b = FindSlot(w, b, kO2);
  const int co2_a = FindSlot(w, a, kCO2), co2_b = FindSlot(w, b, kCO2);
  const float o2_total = (o2_a >= 0 ? w.GasMass(a, o2_a) : 0.0f) +
                          (o2_b >= 0 ? w.GasMass(b, o2_b) : 0.0f);
  const float co2_total = (co2_a >= 0 ? w.GasMass(a, co2_a) : 0.0f) +
                           (co2_b >= 0 ? w.GasMass(b, co2_b) : 0.0f);

  printf("  O2:  a=%.4f b=%.4f (total %.4f)\n",
         o2_a >= 0 ? w.GasMass(a, o2_a) : 0.0f, o2_b >= 0 ? w.GasMass(b, o2_b) : 0.0f,
         o2_total);
  printf("  CO2: a=%.4f b=%.4f (total %.4f)\n",
         co2_a >= 0 ? w.GasMass(a, co2_a) : 0.0f, co2_b >= 0 ? w.GasMass(b, co2_b) : 0.0f,
         co2_total);

  Check(std::fabs(o2_total - 10.0f) < 1e-4f, "O2 mass conserved");
  Check(std::fabs(co2_total - 10.0f) < 1e-4f, "CO2 mass conserved");
  Check(o2_a >= 0 && o2_b >= 0 && std::fabs(w.GasMass(a, o2_a) - w.GasMass(b, o2_b)) < 0.5f,
        "O2 crossed over and equalized independently of CO2");
  Check(co2_a >= 0 && co2_b >= 0 &&
        std::fabs(w.GasMass(a, co2_a) - w.GasMass(b, co2_b)) < 0.5f,
        "CO2 crossed over and equalized independently of O2");
  // Both species ending up on both sides is the actual point: real gas mixing, not
  // vanilla's one-element-per-tile swap.
  Check(w.GasOccupiedMask(a) != 0 && (w.GasOccupiedMask(a) & (w.GasOccupiedMask(a) - 1)) != 0,
        "cell a ends up holding two distinct species at once (occupied_mask has 2 bits set)");
}

// A cold cell and a hot cell, same species mass, should NOT show equal pressure — this is
// the sanity check that CellPressure is actually reading temperature, not just mass.
void TestTemperatureAffectsPressure() {
  printf("\n=== same mass, different temperature ===\n");
  ElementTable table = MakeTestTable();
  World w;
  w.Allocate(2, 1);
  const size_t a = w.Padded(0);
  const size_t b = w.Padded(1);
  w.Phase(a).temperature = 400.0f;
  w.Phase(b).temperature = 200.0f;
  InjectSpecies(w, a, kO2, 5.0f);
  InjectSpecies(w, b, kO2, 5.0f);

  const float pa = CellPressure(w, table, a);
  const float pb = CellPressure(w, table, b);
  printf("  hot cell (400K): %.4f Pa, cold cell (200K): %.4f Pa\n", pa, pb);
  Check(pa > pb, "hot cell reads higher pressure than cold cell at equal mass (PV=nRT)");
}

// Total mass across every occupied slot in the grid — the invariant both the naive and the
// dirty/sleep sweep must preserve exactly (mixing only ever moves mass between cells, never
// creates or destroys it).
double TotalGasMass(const World& w, int32_t width, int32_t height) {
  double total = 0.0;
  for (int32_t y = 0; y < height; ++y) {
    for (int32_t x = 0; x < width; ++x) {
      const size_t p = w.Padded(static_cast<size_t>(y) * width + x);
      const uint8_t mask = w.GasOccupiedMask(p);
      for (int s = 0; s < kMaxSpeciesPerCell; ++s) {
        if (mask & (1u << s)) total += w.GasMass(p, s);
      }
    }
  }
  return total;
}

// Seeds a `width` x `height` grid at vacuum/300K, then injects a burst of O2 into a small
// square in the middle: an empty map with one large injected mass.
void SeedInjectionMap(World& w, int32_t width, int32_t height) {
  w.Allocate(width, height);
  for (int32_t y = 0; y < height; ++y) {
    for (int32_t x = 0; x < width; ++x) {
      w.Phase(w.Padded(static_cast<size_t>(y) * width + x)).temperature = 300.0f;
    }
  }
  const int32_t cx = width / 2, cy = height / 2;
  for (int32_t y = cy - 5; y < cy + 5; ++y) {
    for (int32_t x = cx - 5; x < cx + 5; ++x) {
      if (x < 0 || y < 0 || x >= width || y >= height) continue;
      InjectSpecies(w, w.Padded(static_cast<size_t>(y) * width + x), kO2, 100.0f);
    }
  }
}

// Step-4 perf pass. Runs the same injection-map scenario through the naive full sweep and
// through the dirty/sleep-aware sweep, times both, and reports the speedup, measured rather than
// assumed.
// Sleep policy lives here, not in gas_mixture.h: a cell that produced no dirty flag for
// `kSleepThreshold` consecutive ticks is put to sleep; MixPair wakes one immediately the
// moment a real transfer touches it. This threshold is a first guess to tune once there's a
// reason to, not a frozen constant.
void RunPerfBenchmark(int32_t width, int32_t height, int ticks) {
  constexpr int kSleepThreshold = 5;
  constexpr float kRate = 0.2f;
  const size_t cells = static_cast<size_t>(width) * height;
  printf("\n=== step-4 perf: %dx%d grid (%zu cells), %d ticks, rate=%.2f ===\n", width,
         height, cells, ticks, kRate);

  ElementTable table = MakeTestTable();

  // Naive: unconditional full sweep every tick.
  World naive;
  SeedInjectionMap(naive, width, height);
  const double mass_before = TotalGasMass(naive, width, height);
  const auto t0 = std::chrono::steady_clock::now();
  for (int i = 0; i < ticks; ++i) MixGridNaive(naive, table, width, height, kRate);
  const auto t1 = std::chrono::steady_clock::now();
  const double naive_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
  const double mass_after_naive = TotalGasMass(naive, width, height);

  // Dirty/sleep: same scenario, same rate, but cells that go `kSleepThreshold` ticks
  // without a dirty flag are parked and skipped until a neighbor wakes them.
  World lazy;
  SeedInjectionMap(lazy, width, height);
  std::vector<uint8_t> stable(cells, 0);
  const auto t2 = std::chrono::steady_clock::now();
  for (int i = 0; i < ticks; ++i) {
    for (size_t c = 0; c < cells; ++c) lazy.MutableGasDirty(lazy.Padded(c)) = 0;
    MixGridDirtySleep(lazy, table, width, height, kRate);
    for (size_t c = 0; c < cells; ++c) {
      const size_t p = lazy.Padded(c);
      if (lazy.GasDirty(p)) {
        stable[c] = 0;
      } else if (stable[c] < 255) {
        if (++stable[c] >= kSleepThreshold) lazy.MutableGasSleeping(p) = 1;
      }
    }
  }
  const auto t3 = std::chrono::steady_clock::now();
  const double lazy_ms = std::chrono::duration<double, std::milli>(t3 - t2).count();
  const double mass_after_lazy = TotalGasMass(lazy, width, height);

  size_t sleeping_count = 0;
  for (size_t c = 0; c < cells; ++c) {
    if (lazy.GasSleeping(lazy.Padded(c))) ++sleeping_count;
  }

  printf("  naive:       %.2f ms total, %.4f ms/tick\n", naive_ms, naive_ms / ticks);
  printf("  dirty/sleep: %.2f ms total, %.4f ms/tick (%.1f%% of cells asleep by the end)\n",
         lazy_ms, lazy_ms / ticks, 100.0 * static_cast<double>(sleeping_count) / cells);
  printf("  speedup: %.2fx\n", lazy_ms > 0.0 ? naive_ms / lazy_ms : 0.0);

  Check(std::fabs(mass_after_naive - mass_before) < 1e-2, "naive sweep conserves mass");
  Check(std::fabs(mass_after_lazy - mass_before) < 1e-2, "dirty/sleep sweep conserves mass");
  Check(std::fabs(mass_after_lazy - mass_after_naive) < 1.0,
        "dirty/sleep and naive reach the same final mass distribution (within tolerance)");
}

// Partitions a grid into a checkerboard of rooms via 1-cell-thick walls
// (kGasImpermeable), each wall carrying exactly one doorway cell so rooms are connected but
// only through a narrow gap — a burst injected into one room's interior takes many ticks to
// reach a distant room inside a short test window, if it reaches one at all. `room_size` is
// each room's interior side length; a wall column/row is inserted after every `room_size`
// cells.
void BuildWalledTestMap(World& w, int32_t width, int32_t height, int32_t room_size) {
  w.Allocate(width, height);
  for (int32_t y = 0; y < height; ++y) {
    for (int32_t x = 0; x < width; ++x) {
      w.Phase(w.Padded(static_cast<size_t>(y) * width + x)).temperature = 300.0f;
    }
  }
  for (int32_t x = room_size; x < width; x += room_size + 1) {
    const int32_t doorway_y = (x / (room_size + 1)) % height;
    for (int32_t y = 0; y < height; ++y) {
      if (y == doorway_y) continue;
      w.MutableProperties(w.Padded(static_cast<size_t>(y) * width + x)) |= kGasImpermeable;
    }
  }
  for (int32_t y = room_size; y < height; y += room_size + 1) {
    const int32_t doorway_x = (y / (room_size + 1)) % width;
    for (int32_t x = 0; x < width; ++x) {
      if (x == doorway_x) continue;
      w.MutableProperties(w.Padded(static_cast<size_t>(y) * width + x)) |= kGasImpermeable;
    }
  }
}

// Room perf pass: same injection-burst idea as RunPerfBenchmark, but on a
// walled, multi-room grid, comparing three sweeps that all walk the identical wall-respecting
// pair set (RoomGraph's interior_pairs + boundary_pairs) so the only variable is *how much of
// that set each sweep bothers to visit*:
//   flat        - every pair, every tick, unconditionally (the walled equivalent of the naive
//                 baseline)
//   dirty/sleep - the per-pair "skip if both ends already asleep" technique, no room
//                 grouping
//   room-pooled - gas_rooms.h's MixRoomPooled: skips a fully-asleep room's whole interior
//                 block via one awake_count read, per-pair skip still applies within an
//                 active room
void RunRoomPerfBenchmark(int32_t width, int32_t height, int32_t room_size, int ticks) {
  constexpr int kSleepThreshold = 5;
  constexpr float kRate = 0.2f;
  printf("\n=== step-4b perf: %dx%d grid, room_size=%d, %d ticks ===\n", width, height,
         room_size, ticks);

  ElementTable table = MakeTestTable();

  auto seed = [&](World& w) {
    BuildWalledTestMap(w, width, height, room_size);
    const int32_t cx = room_size / 2, cy = room_size / 2;
    for (int32_t y = cy - 5; y < cy + 5; ++y) {
      for (int32_t x = cx - 5; x < cx + 5; ++x) {
        if (x < 0 || y < 0 || x >= width || y >= height) continue;
        InjectSpecies(w, w.Padded(static_cast<size_t>(y) * width + x), kO2, 100.0f);
      }
    }
  };
  const size_t cells = static_cast<size_t>(width) * height;

  // flat: unconditional walk of the room graph's own pair list, every tick.
  World flat;
  seed(flat);
  RoomGraph flat_graph = BuildRoomGraph(flat, table, width, height);
  const double mass_before_flat = TotalGasMass(flat, width, height);
  const auto t0 = std::chrono::steady_clock::now();
  for (int i = 0; i < ticks; ++i) {
    for (const auto& pr : flat_graph.interior_pairs) MixPair(flat, table, pr.a, pr.b, kRate);
    for (const auto& pr : flat_graph.boundary_pairs) MixPair(flat, table, pr.a, pr.b, kRate);
  }
  const auto t1 = std::chrono::steady_clock::now();
  const double flat_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
  const double mass_after_flat = TotalGasMass(flat, width, height);

  // dirty/sleep: same pair list, per-pair skip when both ends are already asleep.
  World lazy;
  seed(lazy);
  RoomGraph lazy_graph = BuildRoomGraph(lazy, table, width, height);
  std::vector<uint8_t> lazy_stable(cells, 0);
  const double mass_before_lazy = TotalGasMass(lazy, width, height);
  const auto t2 = std::chrono::steady_clock::now();
  for (int i = 0; i < ticks; ++i) {
    for (size_t c = 0; c < cells; ++c) lazy.MutableGasDirty(lazy.Padded(c)) = 0;
    auto run_pair = [&](size_t a, size_t b) {
      if (lazy.GasSleeping(a) && lazy.GasSleeping(b)) return;
      MixPair(lazy, table, a, b, kRate);
    };
    for (const auto& pr : lazy_graph.interior_pairs) run_pair(pr.a, pr.b);
    for (const auto& pr : lazy_graph.boundary_pairs) run_pair(pr.a, pr.b);
    for (size_t c = 0; c < cells; ++c) {
      const size_t p = lazy.Padded(c);
      if (lazy.GasDirty(p)) {
        lazy_stable[c] = 0;
      } else if (lazy_stable[c] < 255) {
        if (++lazy_stable[c] >= kSleepThreshold) lazy.MutableGasSleeping(p) = 1;
      }
    }
  }
  const auto t3 = std::chrono::steady_clock::now();
  const double lazy_ms = std::chrono::duration<double, std::milli>(t3 - t2).count();
  const double mass_after_lazy = TotalGasMass(lazy, width, height);

  // room-pooled: MixRoomPooled, skipping whole sleeping rooms via awake_count.
  World pooled;
  seed(pooled);
  RoomGraph pooled_graph = BuildRoomGraph(pooled, table, width, height);
  std::vector<uint8_t> pooled_stable(cells, 0);
  const double mass_before_pooled = TotalGasMass(pooled, width, height);
  const auto t4 = std::chrono::steady_clock::now();
  for (int i = 0; i < ticks; ++i) {
    for (size_t c = 0; c < cells; ++c) pooled.MutableGasDirty(pooled.Padded(c)) = 0;
    MixRoomPooled(pooled, table, pooled_graph, kRate);
    for (size_t c = 0; c < cells; ++c) {
      const size_t p = pooled.Padded(c);
      if (pooled.GasDirty(p)) {
        pooled_stable[c] = 0;
      } else if (pooled_stable[c] < 255) {
        if (++pooled_stable[c] >= kSleepThreshold) {
          if (!pooled.GasSleeping(p)) RoomOnCellSlept(pooled_graph, p);
          pooled.MutableGasSleeping(p) = 1;
        }
      }
    }
  }
  const auto t5 = std::chrono::steady_clock::now();
  const double pooled_ms = std::chrono::duration<double, std::milli>(t5 - t4).count();
  const double mass_after_pooled = TotalGasMass(pooled, width, height);

  size_t rooms_asleep = 0;
  for (int32_t r = 0; r < pooled_graph.RoomCount(); ++r) {
    if (pooled_graph.awake_count[static_cast<size_t>(r)] == 0) ++rooms_asleep;
  }

  printf("  rooms: %d\n", pooled_graph.RoomCount());
  printf("  flat (walled, unconditional):           %.2f ms total, %.4f ms/tick\n", flat_ms,
         flat_ms / ticks);
  printf("  dirty/sleep (walled, no room grouping):  %.2f ms total, %.4f ms/tick\n", lazy_ms,
         lazy_ms / ticks);
  printf("  room-pooled:                             %.2f ms total, %.4f ms/tick"
         " (%zu/%d rooms fully asleep by the end)\n",
         pooled_ms, pooled_ms / ticks, rooms_asleep, pooled_graph.RoomCount());
  printf("  speedup vs flat: dirty/sleep %.2fx, room-pooled %.2fx\n",
         lazy_ms > 0.0 ? flat_ms / lazy_ms : 0.0, pooled_ms > 0.0 ? flat_ms / pooled_ms : 0.0);

  Check(std::fabs(mass_after_flat - mass_before_flat) < 1e-2,
        "flat walled sweep conserves mass");
  Check(std::fabs(mass_after_lazy - mass_before_lazy) < 1e-2,
        "dirty/sleep walled sweep conserves mass");
  Check(std::fabs(mass_after_pooled - mass_before_pooled) < 1e-2,
        "room-pooled sweep conserves mass");
  Check(std::fabs(mass_after_pooled - mass_after_flat) < 1.0,
        "room-pooled and flat reach the same final mass distribution (within tolerance)");
  Check(rooms_asleep > 0, "at least one room goes fully asleep and gets skipped whole");
}

// Count of cells holding any gas at all — a spread proxy for how far the injected burst has
// propagated by the end of a run. Not a precision metric, just enough to see whether a slower
// mixing cadence visibly lags equalization or not.
size_t OccupiedCellCount(const World& w, int32_t width, int32_t height) {
  size_t n = 0;
  for (int32_t y = 0; y < height; ++y) {
    for (int32_t x = 0; x < width; ++x) {
      if (w.GasOccupiedMask(w.Padded(static_cast<size_t>(y) * width + x)) != 0) ++n;
    }
  }
  return n;
}

// Multi-rate ticking. Same walled/room-pooled scenario as RunRoomPerfBenchmark, but the whole
// MixRoomPooled pass is gated by TickRates::mixing_every_n_ticks via ShouldTick
// (abi/gas_mixture_abi.h) instead of running every tick. A tick the gate skips does zero
// work — no array reset, no bookkeeping — matching the literal meaning of "this subsystem
// runs at a slower cadence," not a rescan that happens to find nothing changed.
//
// Only mixing_every_n_ticks is exercised: convection_every_n_ticks/radiant_every_n_ticks have
// no kernel in this codebase yet (see ShouldTick's doc comment) — building stub kernels just
// to demonstrate the gate would be inventing work ahead of the plan.
//
// The finding that matters isn't "fewer passes is faster" — that's arithmetic, not a
// measurement. It's what a slower cadence actually costs in spread (how far the injected
// burst has propagated by the end), alongside the speed number, on the same scenario
// RunRoomPerfBenchmark already validated for correctness.
void RunMultiRateBenchmark(int32_t width, int32_t height, int32_t room_size, int ticks) {
  constexpr int kSleepThreshold = 5;
  constexpr float kRate = 0.2f;
  printf(
      "\n=== step-4 perf: multi-rate mixing cadence, %dx%d grid, %d ticks ===\n",
      width, height, ticks);

  ElementTable table = MakeTestTable();
  auto seed = [&](World& w) {
    BuildWalledTestMap(w, width, height, room_size);
    const int32_t cx = room_size / 2, cy = room_size / 2;
    for (int32_t y = cy - 5; y < cy + 5; ++y) {
      for (int32_t x = cx - 5; x < cx + 5; ++x) {
        if (x < 0 || y < 0 || x >= width || y >= height) continue;
        InjectSpecies(w, w.Padded(static_cast<size_t>(y) * width + x), kO2, 100.0f);
      }
    }
  };
  const size_t cells = static_cast<size_t>(width) * height;
  const uint8_t rates[] = {1, 2, 4, 8};
  double ms_at_rate1 = 0.0, ms_at_rate8 = 0.0;

  printf("  %-12s %12s %16s %8s\n", "mixing rate", "ms/tick", "spread (cells)", "mass");
  for (uint8_t every_n : rates) {
    World w;
    seed(w);
    RoomGraph g = BuildRoomGraph(w, table, width, height);
    std::vector<uint8_t> stable(cells, 0);
    const double mass_before = TotalGasMass(w, width, height);
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < ticks; ++i) {
      if (!ShouldTick(static_cast<uint64_t>(i), every_n)) continue;
      for (size_t c = 0; c < cells; ++c) w.MutableGasDirty(w.Padded(c)) = 0;
      MixRoomPooled(w, table, g, kRate);
      for (size_t c = 0; c < cells; ++c) {
        const size_t p = w.Padded(c);
        if (w.GasDirty(p)) {
          stable[c] = 0;
        } else if (stable[c] < 255) {
          if (++stable[c] >= kSleepThreshold) {
            if (!w.GasSleeping(p)) RoomOnCellSlept(g, p);
            w.MutableGasSleeping(p) = 1;
          }
        }
      }
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    const double mass_after = TotalGasMass(w, width, height);
    const size_t spread = OccupiedCellCount(w, width, height);
    const bool mass_ok = std::fabs(mass_after - mass_before) < 1e-2;

    printf("  every_n=%-4u %12.4f %16zu %8s\n", every_n, ms / ticks, spread,
           mass_ok ? "ok" : "BAD");
    Check(mass_ok, "multi-rate sweep conserves mass at this cadence");

    if (every_n == 1) ms_at_rate1 = ms;
    if (every_n == 8) ms_at_rate8 = ms;
  }

  printf("  every_n=8 vs every_n=1: %.2fx wall time\n",
         ms_at_rate1 > 0.0 ? ms_at_rate8 / ms_at_rate1 : 0.0);
  Check(ms_at_rate8 < ms_at_rate1,
        "an 8x slower mixing cadence costs less wall time than every-tick");
}

// Step-4c perf pass: what the stir adds to a mixing tick.
// Closed square rooms (no doorways, so every room is its own graph room), all promoted, 1 kg O2
// at 300 K per cell. Two regimes, each timed through TickRoomPooledMixing with the stir off and
// at StirShare(0.33/s, 0.2 s):
//   settled - a uniform room, warmed up until every cell sleeps. MixRoomPooled skips such a
//             room on one awake_count read; StirRoomPooled deliberately does not (gas_rooms.h,
//             "UNLIKE MixRoomPooled"), so this row is the price of that choice;
//   pocket  - each room holds a 10x10 pocket at 3000 K and 0.1 kg (equal pressure, a
//             campfire's shape), so MixPair has nothing to do and the stir does all the work.
// Prints only; executes no Check().
void RunStirPerfBenchmark(int32_t width, int32_t height, int32_t room_size, int ticks) {
  constexpr int kSleepThreshold = 5;
  constexpr float kRate = 0.2f;
  const float share = StirShare(0.33f, 0.2f);
  printf("\n=== step-4c perf: stir, %dx%d grid, closed rooms %dx%d, %d ticks, share=%.4f ===\n",
         width, height, room_size, room_size, ticks, share);

  // MakeProjectionTable, not MakeTestTable: the stir weighs heat capacities, and MakeTestTable
  // carries none (every settle would be skipped and the run would time a stir that never cools).
  ElementTable table = MakeProjectionTable();
  constexpr uint16_t kGas = 1;  // gaseous CO2, c = 0.846
  const size_t cells = static_cast<size_t>(width) * height;

  auto build = [&](World& w, bool pocket) {
    w.Allocate(width, height);
    for (int32_t y = 0; y < height; ++y) {
      for (int32_t x = 0; x < width; ++x) {
        const size_t p = w.Padded(static_cast<size_t>(y) * width + x);
        const int32_t lx = x % (room_size + 1), ly = y % (room_size + 1);
        if (lx == room_size || ly == room_size) {
          w.MutableProperties(p) |= kGasImpermeable;
          w.Phase(p).temperature = 300.0f;
          continue;
        }
        const bool hot = pocket && lx >= 2 && lx < 12 && ly >= 2 && ly < 12;
        w.Phase(p).temperature = hot ? 3000.0f : 300.0f;
        InjectSpecies(w, p, kGas, hot ? 0.1f : 1.0f);
      }
    }
    for (size_t p = 0; p < w.PaddedCount(); ++p) w.MutableGasDirty(p) = 0;
  };
  auto promote_all = [&](World& w) {
    RoomGraph g0 = BuildRoomGraph(w, table, width, height);
    for (size_t p = 0; p < g0.room_of.size(); ++p) {
      if (g0.room_of[p] >= 0) w.MutableRoomPromoted(p) = 1;
    }
  };

  printf("  %-8s %-6s %10s %10s %12s %12s\n", "regime", "stir", "ms/tick", "ns/pair",
         "awake end", "spread K");
  for (int regime = 0; regime < 2; ++regime) {
    const bool pocket = regime == 1;
    double ms_off = 0.0;
    for (int with_stir = 0; with_stir < 2; ++with_stir) {
      World w;
      build(w, pocket);
      promote_all(w);
      RoomGraph g = BuildRoomGraph(w, table, width, height);
      std::vector<uint8_t> stable(cells, 0);
      const float s = with_stir ? share : 0.0f;
      if (!pocket) {
        for (int i = 0; i < kSleepThreshold + 2; ++i) {
          TickRoomPooledMixing(w, table, g, kRate, stable, kSleepThreshold, s);
        }
      }
      const size_t interior = g.interior_pairs.size();
      const auto t0 = std::chrono::steady_clock::now();
      for (int i = 0; i < ticks; ++i) {
        TickRoomPooledMixing(w, table, g, kRate, stable, kSleepThreshold, s);
      }
      const auto t1 = std::chrono::steady_clock::now();
      const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / ticks;
      if (!with_stir) ms_off = ms;
      int64_t awake = 0;
      for (int32_t r = 0; r < g.RoomCount(); ++r) awake += g.awake_count[static_cast<size_t>(r)];
      float tmin = 1e30f, tmax = 0.0f;
      for (size_t c = 0; c < cells; ++c) {
        const size_t p = w.Padded(c);
        if (w.GasOccupiedMask(p) == 0) continue;
        tmin = std::min(tmin, w.Phase(p).temperature);
        tmax = std::max(tmax, w.Phase(p).temperature);
      }
      const size_t centre = w.Padded(static_cast<size_t>(6) * width + 6);
      printf("  %-8s tmin %.3f tmax %.3f centre(6,6) %.3f K\n", pocket ? "pocket" : "settled",
             tmin, tmax, w.Phase(centre).temperature);
      printf("  %-8s %-6s %10.4f %10.2f %12lld %12.1f\n", pocket ? "pocket" : "settled",
             with_stir ? "0.33" : "off", ms,
             interior > 0 ? ms * 1e6 / static_cast<double>(interior) : 0.0,
             static_cast<long long>(awake), tmax - tmin);
      if (with_stir) {
        printf("  %-8s stir adds %.4f ms/tick (%.2fx)\n", pocket ? "pocket" : "settled",
               ms - ms_off, ms_off > 0.0 ? ms / ms_off : 0.0);
      }
    }
  }
}

// =========================================================================================
// THE PUBLISHED MESSAGE SURFACE, AND ITS DRIFT GUARD.
//
// This arm is in gastest rather than vftest ON PURPOSE, and the reason is a constraint
// rather than a preference. `vftest` and `bench` both take `--corpus` as a mandatory
// argument and a corpus is recorded from a running game, so neither can run on a machine without
// the game. `gastest` compiles the sim's kernels into itself and reads nothing, which makes it
// the ONE suite any machine can run -- and the message table is compile-
// time, so checking it needs no game content either. Putting the guard anywhere else would
// have made it a check only a machine that owns the game ever runs.
//
// `vftest` holds the other half, which genuinely does need a DLL: that the table is actually
// EXPORTED, that the descriptors round-trip through the ABI boundary, and that the refusals
// leave the caller's buffer alone. This half is the table itself.
//
// The literal list below is TYPED OUT BY HAND. Expanding ONI_EXT_MESSAGE_LIST here would
// make the arm pass by construction and prove nothing -- the same standard the phase
// guard is held to. Written out independently it is a second opinion, and a message whose
// delivery is changed in the header without anyone deciding to change the published surface
// fails here with the offending row named.
//
// If this fails after a genuine, intended change, the fix is to update BOTH this list and
// ONI_EXT_MESSAGE_LIST -- and to treat a `delivery` change as the ABI break it is, because a
// caller's code shape depends on it: a mod that reads back in the same tick works against
// IMMEDIATE and silently reads a stale value against QUEUED.
void TestExtMessageTable() {
  printf("--- published message surface ---\n");
  namespace ext = oni_sim::ext;
  struct Expect {
    const char* name;
    int32_t id;
    int32_t messageClass;
    int32_t delivery;
    int32_t phase;
  };
  static const Expect kExpected[] = {
      {"kSetCellThermalMassBonus", 0x4F4E4931, ext::kMessageClassParameter,
       ext::kDeliveryQueued, ext::kPhaseConduction},
      {"kInjectGasSpecies", 0x4F4E4932, ext::kMessageClassOperation, ext::kDeliveryQueued,
       ext::kPhaseDrain},
      {"kRemoveVanillaMass", 0x4F4E4933, ext::kMessageClassOperation, ext::kDeliveryQueued,
       ext::kPhaseDrain},
      {"kConvertToVanillaMass", 0x4F4E4934, ext::kMessageClassOperation, ext::kDeliveryQueued,
       ext::kPhaseDrain},
      {"kPromoteRoom", 0x4F4E4935, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kSetInvertedGravityElement", 0x4F4E4936, ext::kMessageClassParameter,
       ext::kDeliveryQueued, ext::kPhaseFlow},
      {"kSetMolecularMass", 0x4F4E4937, ext::kMessageClassParameter, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      {"kSetBuildingWasteHeatKilowatts", 0x4F4E4938, ext::kMessageClassParameter,
       ext::kDeliveryQueued, ext::kPhaseBuildingHeat},
      {"kSetBuildingExhaust", 0x4F4E4939, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseBuildingHeat},
      {"kSetBuildingRadiation", 0x4F4E493A, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseBuildingHeat},
      {"kSetEnvironmentTemperature", 0x4F4E493B, ext::kMessageClassParameter,
       ext::kDeliveryQueued, ext::kPhaseBuildingHeat},
      {"kSetRandomState", 0x4F4E493C, ext::kMessageClassCheckpoint, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kSetSchedulingState", 0x4F4E493D, ext::kMessageClassCheckpoint, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kSetStableTicks", 0x4F4E493E, ext::kMessageClassCheckpoint, ext::kDeliveryQueued,
       ext::kPhasePostProcess},
      {"kSetDiseaseGrowth", 0x4F4E493F, ext::kMessageClassCheckpoint, ext::kDeliveryQueued,
       ext::kPhaseDiseasePostProcess},
      {"kSetRegistryState", 0x4F4E4940, ext::kMessageClassCheckpoint, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kRegisterCellProperty", 0x4F4E4941, ext::kMessageClassStore, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      {"kSetCellProperty", 0x4F4E4942, ext::kMessageClassStore, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kSetExtCellState", 0x4F4E4943, ext::kMessageClassCheckpoint, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kPublishCellProperty", 0x4F4E4944, ext::kMessageClassStore, ext::kDeliveryQueued,
       ext::kPhaseProject},
      {"kSubscribeEventStream", 0x4F4E4945, ext::kMessageClassStore, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kRegisterElementAttribute", 0x4F4E4946, ext::kMessageClassStore,
       ext::kDeliveryImmediate, ext::kPhaseUnpublished},
      {"kSetElementAttribute", 0x4F4E4947, ext::kMessageClassStore, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      {"kSetBuildingConvection", 0x4F4E4948, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseBuildingHeat},
      {"kSetWorldEnvironment", 0x4F4E4949, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kSetWorldSun", 0x4F4E494A, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kSetCellRadiation", 0x4F4E494B, ext::kMessageClassCheckpoint, ext::kDeliveryImmediate,
       ext::kPhaseRadiationField},
      {"kSetBlockedGasAddPolicy", 0x4F4E494C, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseDrain},
      {"kSetCellPropertyTransport", 0x4F4E494D, ext::kMessageClassStore, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      {"kAddCellPropertyAmount", 0x4F4E494E, ext::kMessageClassStore, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      // The generic field solver. The registration is immediate and returns the
      // field index, like the other two registrations; the source is a parameter of a phase,
      // so it is queued and names the phase that reads it.
      {"kRegisterField", 0x4F4E494F, ext::kMessageClassStore, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      {"kSetFieldSource", 0x4F4E4950, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseFields},
      // Payload mixing. A parameter of one phase, so it is
      // queued and names the phase that reads it, exactly as kSetFieldSource does.
      {"kSetPayloadMixing", 0x4F4E4951, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhasePayloadMixing},
      // Multi-disease. A session parameter, so queued and drained like the other policy
      // switch it is modelled on, kSetBlockedGasAddPolicy.
      {"kSetMultiDiseasePolicy", 0x4F4E4952, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseDrain},
      // The dissolved tint. A drawing parameter read by the projection's texture fill, so it
      // is queued and names Project. It shipped on master with NO row here and none in the
      // list, which left `IsQueuedExtMessage` false for it -- the drain that applies it never
      // saw it. The row is what makes the message reach its handler at all.
      {"kSetDissolvedTint", 0x4F4E4953, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseProject},
      // Odour. A parameter of the gas half of the payload mixing pass, which is the
      // only reader of a decay rate, so it names that phase as kSetPayloadMixing does.
      {"kSetPayloadDecay", 0x4F4E4954, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhasePayloadMixing},
      // Effervescence, a parameter of its own phase.
      {"kSetEffervescence", 0x4F4E4955, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseEffervescence},
      // Tunables: immediate, so `SubstepSeconds` can be set while no world exists (there is
      // no drain without a frame), and so it can return its result. Read by every phase.
      {"kSetTunable", 0x4F4E4956, ext::kMessageClassParameter, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      // The ninth checkpoint component, the visibility mask. Immediate for the reason
      // kSetCellRadiation is: the next PrepareGameData writes a buffer this restores, before
      // a queued message would drain.
      {"kSetVisibilityState", 0x4F4E4957, ext::kMessageClassCheckpoint, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      // The next Load is a checkpoint restore. Immediate because it is sent BEFORE the
      // Load, which is handled on the calling thread; a queued one would drain after it.
      {"kSetLoadIsRestore", 0x4F4E4958, ext::kMessageClassCheckpoint, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      // Smoke. A parameter of the gas half of the payload mixing pass, the only reader of a
      // settle rate, so it names that phase as kSetPayloadDecay does.
      {"kSetGasPayloadSettle", 0x4F4E4959, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhasePayloadMixing},
      // The sprinkler's heat path: an operation on one cell, applied in the drain like
      // kInjectGasSpecies, so queued and naming the drain.
      {"kModifyMixtureCellEnergy", 0x4F4E495A, ext::kMessageClassOperation, ext::kDeliveryQueued,
       ext::kPhaseDrain},
      // Steam Room: kPromoteRoom with the room's gas moved in. Unpublished, as kPromoteRoom is.
      {"kPromoteRoomAbsorb", 0x4F4E495B, ext::kMessageClassParameter, ext::kDeliveryQueued,
       ext::kPhaseUnpublished},
      // Multiplayer: the lockstep frame cadence. Immediate, because it changes
      // what the next PrepareGameData does; a checkpoint-class switch read by no phase.
      {"kSetDeterministicCadence", 0x4F4E495C, ext::kMessageClassCheckpoint,
       ext::kDeliveryImmediate, ext::kPhaseUnpublished},
      // Multiplayer: the vanilla lock. Immediate, because it swaps the tunable
      // table and returns its result; a checkpoint-class switch read by no phase.
      {"kSetVanillaLock", 0x4F4E495D, ext::kMessageClassCheckpoint, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      // Chemistry: a row of the reaction table, content data that returns its ChemResult.
      // Immediate for the registration reason; no phase reads it (SIM_ChemApply does).
      {"kSetChemReaction", 0x4F4E495E, ext::kMessageClassParameter, ext::kDeliveryImmediate,
       ext::kPhaseUnpublished},
      // Chemistry: binds a lane of chem.solute_mass to a species; read by StepChemistry.
      {"kSetSoluteLane", 0x4F4E495F, ext::kMessageClassParameter, ext::kDeliveryImmediate,
       ext::kPhaseChemistry},
  };
  const int32_t expected_n = static_cast<int32_t>(sizeof(kExpected) / sizeof(kExpected[0]));

  // The macro's own row order and contents, expanded here so the two can be compared. This
  // expansion is the SUBJECT of the check, not the check -- kExpected above is the opinion.
  struct Row {
    const char* name;
    int32_t id;
    int32_t messageClass;
    int32_t delivery;
    int32_t phase;
  };
  static const Row kRows[] = {
#define ONI_EXT_MESSAGE_TESTROW(e, n, i, c, d, p) {n, ext::i, ext::c, ext::d, ext::p},
      ONI_EXT_MESSAGE_LIST(ONI_EXT_MESSAGE_TESTROW)
#undef ONI_EXT_MESSAGE_TESTROW
  };
  const int32_t actual_n = static_cast<int32_t>(sizeof(kRows) / sizeof(kRows[0]));

  Check(actual_n == expected_n,
        "ONI_EXT_MESSAGE_LIST has the number of rows this test independently expects -- an "
        "extension message added without publishing its delivery fails here");
  Check(actual_n == ext::kExtMessageCount,
        "and kExtMessageCount agrees with the row count it is generated from");
  printf("    (header declares %d messages, this test expects %d)\n", actual_n, expected_n);

  bool names_ok = true, ids_ok = true, class_ok = true, delivery_ok = true, phase_ok = true;
  for (int32_t i = 0; i < expected_n && i < actual_n; ++i) {
    if (strcmp(kRows[i].name, kExpected[i].name) != 0) {
      printf("    message %d: header says \"%s\", this test expects \"%s\"\n", i,
             kRows[i].name, kExpected[i].name);
      names_ok = false;
    }
    if (kRows[i].id != kExpected[i].id) {
      printf("    message %d (%s): id 0x%08X, expected 0x%08X\n", i, kRows[i].name,
             kRows[i].id, kExpected[i].id);
      ids_ok = false;
    }
    if (kRows[i].messageClass != kExpected[i].messageClass) {
      printf("    message %d (%s): class %d, expected %d\n", i, kRows[i].name,
             kRows[i].messageClass, kExpected[i].messageClass);
      class_ok = false;
    }
    if (kRows[i].delivery != kExpected[i].delivery) {
      printf("    message %d (%s): delivery %d, expected %d\n", i, kRows[i].name,
             kRows[i].delivery, kExpected[i].delivery);
      delivery_ok = false;
    }
    if (kRows[i].phase != kExpected[i].phase) {
      printf("    message %d (%s): phase %d, expected %d\n", i, kRows[i].name, kRows[i].phase,
             kExpected[i].phase);
      phase_ok = false;
    }
  }
  Check(names_ok, "every message name matches, in order");
  Check(ids_ok,
        "every wire id matches -- the id is what SIM_HandleMessage takes, so this is the "
        "field a mod compiled against an older header would disagree with");
  Check(class_ok,
        "every class matches: eight of these are the checkpoint ABI and extend nothing, and "
        "that is published as a field rather than as prose (EXTENSION-POINTS.md 6.1)");
  Check(delivery_ok,
        "every delivery matches -- THE point of this item: queued means a same-tick read-back "
        "returns the old value, and four ids do not");
  Check(phase_ok, "every declared reading phase matches");

  // The delivery census, pinned as a number. A row flipped from queued to immediate and a
  // second flipped the other way would leave every per-row check above passing on a list that
  // had been reordered to match -- this one still fails. 19 and 4 are the counts
  // EXTENSION-POINTS.md 3.2 publishes.
  int32_t queued = 0, immediate = 0;
  for (int32_t i = 0; i < actual_n; ++i) {
    if (kRows[i].delivery == ext::kDeliveryQueued) ++queued;
    if (kRows[i].delivery == ext::kDeliveryImmediate) ++immediate;
  }
  Check(queued == 34 && immediate == 13,
        "34 queued, 13 immediate -- the census the docs publish, checked as a total so that "
        "two compensating edits cannot pass");

  // The immediate ones by name, because WHICH ones is the load-bearing part. The three
  // registrations have to be immediate (registration closes at the first allocate, and each
  // returns the index everything later needs); the two element-attribute writes were made
  // immediate after the tick of latency turned out to be a race. Anything else appearing here
  // is a design change, not a maintenance edit.
  bool immediate_set_ok = true;
  for (int32_t i = 0; i < actual_n; ++i) {
    if (kRows[i].delivery != ext::kDeliveryImmediate) continue;
    const bool known = strcmp(kRows[i].name, "kSetMolecularMass") == 0 ||
                       strcmp(kRows[i].name, "kRegisterCellProperty") == 0 ||
                       strcmp(kRows[i].name, "kRegisterElementAttribute") == 0 ||
                       strcmp(kRows[i].name, "kSetElementAttribute") == 0 ||
                       // Checkpoint radiation: the only published component, and a queued
                       // restore landed one frame after the first publication (abi header).
                       strcmp(kRows[i].name, "kSetCellRadiation") == 0 ||
                       // The third registration. Immediate for the same reason the first two
                       // are: it returns the index every later message needs, and a queued
                       // registration would hand its caller a sequencing problem with no
                       // answer.
                       strcmp(kRows[i].name, "kRegisterField") == 0 ||
                       // A tunable: queued could never set SubstepSeconds (refused while a
                       // world exists, and no frame drains without one), and it returns its
                       // result to the caller.
                       strcmp(kRows[i].name, "kSetTunable") == 0 ||
                       // Checkpoint visibility: the next PrepareGameData writes one of the
                       // buffers it restores, before a queued restore would drain.
                       strcmp(kRows[i].name, "kSetVisibilityState") == 0 ||
                       // Restore mode: sent before the Load, which is handled on the calling
                       // thread, so a queued one would drain after the Load it was for.
                       strcmp(kRows[i].name, "kSetLoadIsRestore") == 0 ||
                       // The lockstep cadence: it changes what the very next
                       // PrepareGameData does, which a queued switch would learn a frame late.
                       strcmp(kRows[i].name, "kSetDeterministicCadence") == 0 ||
                       // The vanilla lock: it swaps the tunable table, which a
                       // queued swap would leave to a frame that already read the old one, and
                       // returns its result.
                       strcmp(kRows[i].name, "kSetVanillaLock") == 0 ||
                       // A reaction row: content data pushed at load whose result (an
                       // unbalanced row is refused) is the only place a refusal can be acted on,
                       // and SIM_ChemApply on the same tick must see the row just pushed.
                       strcmp(kRows[i].name, "kSetChemReaction") == 0 ||
                       // A solute lane: same reason as a reaction row, and a row naming a lane
                       // species resolves against the binding, so it must land first.
                       strcmp(kRows[i].name, "kSetSoluteLane") == 0;
    if (!known) {
      printf("    %s is declared immediate and this test does not know why\n", kRows[i].name);
      immediate_set_ok = false;
    }
  }
  Check(immediate_set_ok,
        "the immediate messages are the ones with a written reason to be immediate");

  // THE DISPATCHER'S TWO PREDICATES, against this test's own hand-typed opinion. Both are
  // generated from ONI_EXT_MESSAGE_LIST -- which means the generator needs a check that is NOT
  // generated from the same list, or it passes by construction. kExpected above is that check:
  // a person typed it, including every delivery, and it is the only thing in this file entitled
  // to disagree with the header.
  //
  // IsQueuedExtMessage is the one that decides behaviour. An id it returns false for is applied
  // inside SIM_HandleMessage, on the caller's thread, before the call returns; an id it returns
  // true for lands on the deferred queue and takes effect at the next drain. That was previously
  // encoded as which terms somebody had remembered to write into a disjunction.
  bool queued_predicate_ok = true, ours_predicate_ok = true;
  for (int32_t i = 0; i < expected_n; ++i) {
    const bool want_queued = kExpected[i].delivery == ext::kDeliveryQueued;
    if (ext::IsQueuedExtMessage(kExpected[i].id) != want_queued) {
      printf("    %s: IsQueuedExtMessage says %d, this test expects %d\n", kExpected[i].name,
             ext::IsQueuedExtMessage(kExpected[i].id) ? 1 : 0, want_queued ? 1 : 0);
      queued_predicate_ok = false;
    }
    if (!ext::IsExtMessage(kExpected[i].id)) {
      printf("    %s: IsExtMessage does not recognise its own id\n", kExpected[i].name);
      ours_predicate_ok = false;
    }
  }
  Check(ours_predicate_ok,
        "IsExtMessage recognises every id this test knows about -- the generated replacement "
        "for KnownMessage's 23-line chain");
  Check(queued_predicate_ok,
        "IsQueuedExtMessage agrees with the delivery column for every id, as typed out by hand "
        "here -- the generated replacement for QueueDeferredMessage's 19-term disjunction, "
        "whose ABSENCES used to be that column");

  // Both predicates must say no to an id that is not ours, since a caller asking about
  // somebody else's message is asking whether WE defer it. 0 is Klei's own "no message" and
  // the two neighbours of our range are the ids a fencepost error would reach.
  Check(!ext::IsExtMessage(0) && !ext::IsQueuedExtMessage(0),
        "id 0 is not ours and is not queued by us");
  Check(!ext::IsExtMessage(ext::kExtMessageIdFirst - 1) &&
            !ext::IsExtMessage(ext::kExtMessageIdLast + 1),
        "neither neighbour of the id range is claimed -- a fencepost in the generator would "
        "claim one of them");
  Check(!ext::IsQueuedExtMessage(ext::kExtMessageIdLast + 1),
        "and an unclaimed id is not queued either, so an unknown message can never be filed "
        "onto the deferred queue by a predicate that was merely being permissive");

  // Ids are contiguous and ascending. The header's static_assert leans on this to notice a
  // constant added with no row; if the property stops holding, that assert stops meaning
  // anything, so it is checked here rather than assumed.
  //
  // A gap is allowed only for an id the header reserves: `kExtMessageReservedIds` is how the
  // header's assert accounts for undefined ones (none in this release). So "contiguous" means:
  // ascending, every step +1 except a step over exactly those ids, and the number of skipped ids
  // equals the reserved count.
  bool contiguous = true;
  int32_t skipped = 0;
  int32_t want = ext::kExtMessageIdFirst;
  for (int32_t i = 0; i < actual_n; ++i) {
    while (kRows[i].id != want && (want == 0x4F4E4952 || want == 0x4F4E4954 ||
                                   want == 0x4F4E495A)) {
      ++want;
      ++skipped;
    }
    if (kRows[i].id != want) contiguous = false;
    ++want;
  }
  if (skipped != ext::kExtMessageReservedIds) contiguous = false;
  Check(contiguous,
        "ids are contiguous and ascending from kExtMessageIdFirst -- the property the "
        "header's row-count assert depends on");

  // An Operation is applied at the drain by definition (EXTENSION-POINTS.md 3.1), so a row
  // that calls itself an Operation and names some other phase is describing something the
  // class does not permit.
  bool ops_ok = true;
  for (int32_t i = 0; i < actual_n; ++i) {
    if (kRows[i].messageClass == ext::kMessageClassOperation &&
        kRows[i].phase != ext::kPhaseDrain) {
      printf("    %s is an Operation but names phase %d, not the drain\n", kRows[i].name,
             kRows[i].phase);
      ops_ok = false;
    }
  }
  Check(ops_ok, "every Operation names the drain as the phase that applies it");
}


// =========================================================================================
// THE PUBLISHED C HEADER, AND THE HALF OF ITS GUARD THAT IS A COMPILE
// ERROR RATHER THAN AN ARM.
//
// `abi/sim_ext_api.h` is the C view of the extension ABI: what a third party binds against.
// `abi/sim_abi_ext.h` is the C++ view, and carries the reasoning. Two files describing one
// wire format is a drift hazard, so the two are held together mechanically.
//
// FOUR MECHANISMS, AND THIS FILE OWNS THE THIRD:
//
//   1. `sim/simdll.cpp` includes the C header, so a declared signature that drifts from its
//      definition is a compile error at the definition -- C++ will not overload an
//      `extern "C"` function.
//   2. The eight types that appear in an export's signature are DEFINED in the C header and
//      aliased by the C++ one. One definition; nothing to drift.
//   3. Everything else -- 23 ids, 8 enums, 4 caps, 7 well-known names, 21 payload layouts --
//      is RESTATED in the C header, and checked here.
//   4. `tools/check-ext-api-header.sh` diffs the declared exports against the built DLL's
//      export table, in both directions, because a MISSING declaration is not an error to
//      any compiler anywhere.
//
// WHY RESTATED AND NOT SHARED. The same standard the phase guard and the message guard are
// held to: a check generated from its own subject passes by construction. A
// published header that is a `#define` away from the internal one proves the two agree
// because they are the same text, which is not the question. Written out independently it is
// a second opinion, and the assertions below are what make holding one cheap.
//
// WHY MOST OF IT IS static_assert AND NOT Check(). A layout comparison has no runtime: both
// sides are compile-time constants, so the honest place to fail is the build, where a wrong
// answer cannot be committed at all rather than merely reported by a suite somebody has to
// run. The `Check()` arms below cover the residue that genuinely needs one -- the string
// constants, which cannot be compared at compile time in C++17 -- plus the counts, which are
// worth PRINTING so a reader of the log can see how much was checked.
//
// This lives in gastest for the same reason the message guard does: `vftest` and `bench`
// require a corpus recorded from a running game. gastest reads
// nothing, and a header comparison needs no game content either.

#define ONI_ABI_SAME_SIZE(c_type, cxx_type)                                                 \
  static_assert(sizeof(c_type) == sizeof(cxx_type),                                         \
                #c_type " and " #cxx_type " disagree about their size -- abi/sim_ext_api.h " \
                "and abi/sim_abi_ext.h describe different wire formats")

// Offset AND exact type, not offset alone: two fields at the same offset with the same width
// but different types (a float where an int32 belongs) is a real way to get this wrong, and
// it is invisible to a size or an offset comparison.
#define ONI_ABI_SAME_FIELD(c_type, cxx_type, field)                                         \
  static_assert(offsetof(c_type, field) == offsetof(cxx_type, field),                       \
                #c_type "::" #field " is at a different offset than " #cxx_type "::" #field); \
  static_assert(std::is_same<decltype(c_type::field), decltype(cxx_type::field)>::value,    \
                #c_type "::" #field " has a different type than " #cxx_type "::" #field)

#define ONI_ABI_SAME_VALUE(c_const, cxx_const)                                              \
  static_assert(static_cast<int64_t>(c_const) == static_cast<int64_t>(cxx_const),           \
                #c_const " and " #cxx_const " are different numbers")

namespace abi_guard {
namespace ext = oni_sim::ext;

// ---- the 23 message ids -----------------------------------------------------------------
ONI_ABI_SAME_VALUE(ONI_MSG_SET_CELL_THERMAL_MASS_BONUS, ext::kSetCellThermalMassBonus);
ONI_ABI_SAME_VALUE(ONI_MSG_INJECT_GAS_SPECIES, ext::kInjectGasSpecies);
ONI_ABI_SAME_VALUE(ONI_MSG_REMOVE_VANILLA_MASS, ext::kRemoveVanillaMass);
ONI_ABI_SAME_VALUE(ONI_MSG_CONVERT_TO_VANILLA_MASS, ext::kConvertToVanillaMass);
ONI_ABI_SAME_VALUE(ONI_MSG_PROMOTE_ROOM, ext::kPromoteRoom);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_INVERTED_GRAVITY_ELEMENT, ext::kSetInvertedGravityElement);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_MOLECULAR_MASS, ext::kSetMolecularMass);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_BUILDING_WASTE_HEAT_KW, ext::kSetBuildingWasteHeatKilowatts);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_BUILDING_EXHAUST, ext::kSetBuildingExhaust);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_BUILDING_RADIATION, ext::kSetBuildingRadiation);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_ENVIRONMENT_TEMPERATURE, ext::kSetEnvironmentTemperature);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_RANDOM_STATE, ext::kSetRandomState);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_SCHEDULING_STATE, ext::kSetSchedulingState);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_STABLE_TICKS, ext::kSetStableTicks);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_DISEASE_GROWTH, ext::kSetDiseaseGrowth);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_REGISTRY_STATE, ext::kSetRegistryState);
ONI_ABI_SAME_VALUE(ONI_MSG_REGISTER_CELL_PROPERTY, ext::kRegisterCellProperty);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_CELL_PROPERTY, ext::kSetCellProperty);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_EXT_CELL_STATE, ext::kSetExtCellState);
ONI_ABI_SAME_VALUE(ONI_MSG_PUBLISH_CELL_PROPERTY, ext::kPublishCellProperty);
ONI_ABI_SAME_VALUE(ONI_MSG_SUBSCRIBE_EVENT_STREAM, ext::kSubscribeEventStream);
ONI_ABI_SAME_VALUE(ONI_MSG_REGISTER_ELEMENT_ATTRIBUTE, ext::kRegisterElementAttribute);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_ELEMENT_ATTRIBUTE, ext::kSetElementAttribute);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_BUILDING_CONVECTION, ext::kSetBuildingConvection);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_WORLD_ENVIRONMENT, ext::kSetWorldEnvironment);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_WORLD_SUN, ext::kSetWorldSun);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_CELL_RADIATION, ext::kSetCellRadiation);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_BLOCKED_GAS_ADD_POLICY, ext::kSetBlockedGasAddPolicy);
ONI_ABI_SAME_VALUE(ONI_BLOCKED_GAS_ADD_VANILLA, ext::kBlockedGasAddVanilla);
ONI_ABI_SAME_VALUE(ONI_BLOCKED_GAS_ADD_PROMOTE_AND_MIX, ext::kBlockedGasAddPromoteAndMix);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_CELL_PROPERTY_TRANSPORT, ext::kSetCellPropertyTransport);
ONI_ABI_SAME_VALUE(ONI_MSG_ADD_CELL_PROPERTY_AMOUNT, ext::kAddCellPropertyAmount);
ONI_ABI_SAME_VALUE(ONI_TRANSPORT_STATIC, ext::kTransportStatic);
ONI_ABI_SAME_VALUE(ONI_TRANSPORT_FOLLOWS_LIQUID_MASS, ext::kTransportFollowsLiquidMass);
ONI_ABI_SAME_VALUE(ONI_DISSOLVED_GAS_LANES, ext::kDissolvedGasLanes);
ONI_ABI_SAME_VALUE(ONI_TRANSPORT_FOLLOWS_GAS_MASS, ext::kTransportFollowsGasMass);
ONI_ABI_SAME_VALUE(ONI_ODOUR_LANES, ext::kOdourLanes);
ONI_ABI_SAME_VALUE(ONI_ODOUR_FUNK, ext::kOdourFunk);
ONI_ABI_SAME_VALUE(ONI_ODOUR_STINK, ext::kOdourStink);
ONI_ABI_SAME_VALUE(ONI_ODOUR_ROT, ext::kOdourRot);
ONI_ABI_SAME_VALUE(ONI_PARTICULATE_LANES, ext::kParticulateLanes);
ONI_ABI_SAME_VALUE(ONI_PARTICULATE_SOOT, ext::kParticulateSoot);
ONI_ABI_SAME_VALUE(ONI_PARTICULATE_ASH, ext::kParticulateAsh);
ONI_ABI_SAME_VALUE(ONI_PARTICULATE_DUST, ext::kParticulateDust);
ONI_ABI_SAME_VALUE(ONI_PARTICULATE_SPARE, ext::kParticulateSpare);
ONI_ABI_SAME_VALUE(ONI_TRANSPORT_FOLLOWS_GAS_MASS_CONSERVED, ext::kTransportFollowsGasMassConserved);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_GAS_PAYLOAD_SETTLE, ext::kSetGasPayloadSettle);
ONI_ABI_SAME_VALUE(ONI_MSG_MODIFY_MIXTURE_CELL_ENERGY, ext::kModifyMixtureCellEnergy);
ONI_ABI_SAME_VALUE(ONI_MSG_PROMOTE_ROOM_ABSORB, ext::kPromoteRoomAbsorb);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_DETERMINISTIC_CADENCE, ext::kSetDeterministicCadence);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_CHEM_REACTION, ext::kSetChemReaction);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_SOLUTE_LANE, ext::kSetSoluteLane);
ONI_ABI_SAME_VALUE(ONI_CHEM_MAX_TERMS, ext::kChemMaxTerms);
ONI_ABI_SAME_VALUE(ONI_CHEM_MAX_REACTIONS, ext::kChemMaxReactions);
ONI_ABI_SAME_VALUE(ONI_CHEM_ACID_BASE_ARITY, ext::kChemAcidBaseArity);
ONI_ABI_SAME_VALUE(ONI_CHEM_OK, ext::kChemOk);
ONI_ABI_SAME_VALUE(ONI_CHEM_BAD_PAYLOAD, ext::kChemBadPayload);
ONI_ABI_SAME_VALUE(ONI_CHEM_BAD_TERMS, ext::kChemBadTerms);
ONI_ABI_SAME_VALUE(ONI_CHEM_UNBALANCED, ext::kChemUnbalanced);
ONI_ABI_SAME_VALUE(ONI_CHEM_TABLE_FULL, ext::kChemTableFull);
ONI_ABI_SAME_VALUE(ONI_CHEM_UNKNOWN_REACTION, ext::kChemUnknownReaction);
ONI_ABI_SAME_VALUE(ONI_CHEM_UNKNOWN_ELEMENT, ext::kChemUnknownElement);
ONI_ABI_SAME_VALUE(ONI_CHEM_UNSET_ENTHALPY, ext::kChemUnsetEnthalpy);
ONI_ABI_SAME_VALUE(ONI_CHEM_SHORT_INPUT, ext::kChemShortInput);
ONI_ABI_SAME_VALUE(ONI_CHEM_NO_HEAT_CAPACITY, ext::kChemNoHeatCapacity);
ONI_ABI_SAME_VALUE(ONI_CHEM_ENERGY_DEFICIT, ext::kChemEnergyDeficit);
ONI_ABI_SAME_VALUE(ONI_CHEM_SMALL_OUTPUT, ext::kChemSmallOutput);
ONI_ABI_SAME_VALUE(ONI_PAYLOAD_RELEASED_MASSLESS, ext::kPayloadReleasedMassless);
ONI_ABI_SAME_VALUE(ONI_PAYLOAD_RELEASED_EFFERVESCENCE, ext::kPayloadReleasedEffervescence);
ONI_ABI_SAME_VALUE(ONI_PAYLOAD_CONSUMER_MASS_CONSUMPTION, ext::kPayloadConsumerMassConsumption);
ONI_ABI_SAME_VALUE(ONI_EXTRA_DISEASE_HANDED_OFF_ORE, ext::kExtraDiseaseHandedOffOre);
ONI_ABI_SAME_VALUE(ONI_EXTRA_DISEASE_HANDED_OFF_FALLING_LIQUID, ext::kExtraDiseaseHandedOffFallingLiquid);
ONI_ABI_SAME_VALUE(ONI_MSG_FIRST, ext::kExtMessageIdFirst);
ONI_ABI_SAME_VALUE(ONI_MSG_LAST, ext::kExtMessageIdLast);

// ---- the enums a caller switches on ------------------------------------------------------
ONI_ABI_SAME_VALUE(ONI_EXT_F32, ext::kExtF32);
ONI_ABI_SAME_VALUE(ONI_EXT_U8, ext::kExtU8);
ONI_ABI_SAME_VALUE(ONI_EXT_U16, ext::kExtU16);
ONI_ABI_SAME_VALUE(ONI_EXT_I32, ext::kExtI32);
ONI_ABI_SAME_VALUE(ONI_EXT_ELEMENT_IDX, ext::kExtElementIdx);
ONI_ABI_SAME_VALUE(ONI_EXT_NO_ELEMENT, ext::kExtNoElement);
ONI_ABI_SAME_VALUE(ONI_PERSIST_SAVED, ext::kSaved);
ONI_ABI_SAME_VALUE(ONI_PERSIST_REHYDRATED, ext::kRehydrated);
ONI_ABI_SAME_VALUE(ONI_PERSIST_CHECKPOINT_ONLY, ext::kCheckpointOnly);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_BAD_NAME, ext::kExtRegisterBadName);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_DUPLICATE, ext::kExtRegisterDuplicate);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_RESERVED, ext::kExtRegisterReserved);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_BAD_TYPE, ext::kExtRegisterBadType);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_CLOSED, ext::kExtRegisterClosed);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_FULL, ext::kExtRegisterFull);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_UNSUPPORTED, ext::kExtRegisterUnsupported);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_BAD_ARITY, ext::kExtRegisterBadArity);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_SHORT_PAYLOAD, ext::kExtRefusalShortPayload);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_UNKNOWN_MESSAGE, ext::kExtRefusalUnknownMessage);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_BAD_TARGET, ext::kExtRefusalBadTarget);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_NOT_FINITE, ext::kExtRefusalNotFinite);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_OUT_OF_RANGE, ext::kExtRefusalOutOfRange);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_WORLD_LOADED, ext::kExtRefusalWorldLoaded);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_RESERVED_BITS, ext::kExtRefusalReservedBits);
ONI_ABI_SAME_VALUE(ONI_EXT_REFUSAL_CROSS_FIELD, ext::kExtRefusalCrossField);
ONI_ABI_SAME_VALUE(ONI_PHASE_SCOPE_FRAME, ext::kPhaseScopeFrame);
ONI_ABI_SAME_VALUE(ONI_PHASE_SCOPE_SUBSTEP, ext::kPhaseScopeSubstep);
ONI_ABI_SAME_VALUE(ONI_PHASE_SCOPE_REGION, ext::kPhaseScopeRegion);
ONI_ABI_SAME_VALUE(ONI_PHASE_SCOPE_GRID_IN_REGION, ext::kPhaseScopeGridInRegion);
ONI_ABI_SAME_VALUE(ONI_PHASE_GATE_NONE, ext::kPhaseGateNone);
ONI_ABI_SAME_VALUE(ONI_PHASE_GATE_SUBSTEP, ext::kPhaseGateSubstep);
ONI_ABI_SAME_VALUE(ONI_PHASE_GATE_WORLD, ext::kPhaseGateWorld);
ONI_ABI_SAME_VALUE(ONI_DELIVERY_QUEUED, ext::kDeliveryQueued);
ONI_ABI_SAME_VALUE(ONI_DELIVERY_IMMEDIATE, ext::kDeliveryImmediate);
ONI_ABI_SAME_VALUE(ONI_MESSAGE_CLASS_PARAMETER, ext::kMessageClassParameter);
ONI_ABI_SAME_VALUE(ONI_MESSAGE_CLASS_OPERATION, ext::kMessageClassOperation);
ONI_ABI_SAME_VALUE(ONI_MESSAGE_CLASS_STORE, ext::kMessageClassStore);
ONI_ABI_SAME_VALUE(ONI_MESSAGE_CLASS_CHECKPOINT, ext::kMessageClassCheckpoint);
ONI_ABI_SAME_VALUE(ONI_PHASE_UNPUBLISHED, ext::kPhaseUnpublished);
ONI_ABI_SAME_VALUE(ONI_EXT_MAX_ARITY, ext::kExtMaxArity);
ONI_ABI_SAME_VALUE(ONI_EXT_MAX_EVENT_STREAMS, ext::kExtMaxEventStreams);
ONI_ABI_SAME_VALUE(ONI_EXT_STREAM_BYTES_PER_FRAME, ext::kExtStreamBytesPerFrame);
ONI_ABI_SAME_VALUE(ONI_EXT_MAX_ELEMENT_ATTRIBUTES, ext::kExtMaxElementAttributes);
// The generic field solver . Both message ids, the three refusal codes the
// registration can return, all four enums and both caps -- the whole published surface, because
// the C header is what a third-party mod compiles against and nothing else compares the two.
ONI_ABI_SAME_VALUE(ONI_MSG_REGISTER_FIELD, ext::kRegisterField);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_FIELD_SOURCE, ext::kSetFieldSource);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_PAYLOAD_MIXING, ext::kSetPayloadMixing);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_DISSOLVED_TINT, ext::kSetDissolvedTint);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_EFFERVESCENCE, ext::kSetEffervescence);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_TUNABLE, ext::kSetTunable);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_VISIBILITY_STATE, ext::kSetVisibilityState);
ONI_ABI_SAME_VALUE(ONI_MSG_SET_LOAD_IS_RESTORE, ext::kSetLoadIsRestore);
ONI_ABI_SAME_VALUE(ONI_TUNABLE_RESET_ALL, ext::kTunableResetAll);
ONI_ABI_SAME_VALUE(ONI_TUNABLE_F32, oni_sim::kTunableF32);
ONI_ABI_SAME_VALUE(ONI_TUNABLE_I32, oni_sim::kTunableI32);
ONI_ABI_SAME_VALUE(ONI_TUNABLE_F64, oni_sim::kTunableF64);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_MAX_SOLVENTS, ext::kEffervescenceMaxSolvents);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_BAD_PROPERTY, ext::kExtRegisterBadProperty);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_BAD_ATTRIBUTE, ext::kExtRegisterBadAttribute);
ONI_ABI_SAME_VALUE(ONI_EXT_REGISTER_BAD_RULE, ext::kExtRegisterBadRule);
ONI_ABI_SAME_VALUE(ONI_ATTEN_FLAT, ext::kAttenFlat);
ONI_ABI_SAME_VALUE(ONI_ATTEN_RADIATION_MASS, ext::kAttenRadiationMass);
ONI_ABI_SAME_VALUE(ONI_ATTEN_LIGHT_MASS, ext::kAttenLightMass);
ONI_ABI_SAME_VALUE(ONI_COMBINE_TRANSMISSION, ext::kCombineTransmission);
ONI_ABI_SAME_VALUE(ONI_COMBINE_EXPOSURE, ext::kCombineExposure);
ONI_ABI_SAME_VALUE(ONI_DECAY_NONE, ext::kDecayNone);
ONI_ABI_SAME_VALUE(ONI_DECAY_FACTOR, ext::kDecayFactor);
ONI_ABI_SAME_VALUE(ONI_SOURCE_POINT, ext::kSourcePoint);
ONI_ABI_SAME_VALUE(ONI_SOURCE_DIRECTIONAL, ext::kSourceDirectional);
ONI_ABI_SAME_VALUE(ONI_SOURCE_ELEMENT, ext::kSourceElement);
ONI_ABI_SAME_VALUE(ONI_EXT_MAX_FIELDS, ext::kExtMaxFields);
ONI_ABI_SAME_VALUE(ONI_EXT_MAX_FIELD_SOURCES, ext::kExtMaxFieldSources);
// The raycast's two masks . The phase bits are `1 << phase` over world.h's own phase
// enum, and the property bits are Sim.Cell.Properties -- which the sim restates in world.h and
// the C header restates again, so both copies are held to the one the sim actually tests.
ONI_ABI_SAME_VALUE(ONI_RAYCAST_PHASE_VACUUM, 1u << kStateVacuum);
ONI_ABI_SAME_VALUE(ONI_RAYCAST_PHASE_GAS, 1u << kStateGas);
ONI_ABI_SAME_VALUE(ONI_RAYCAST_PHASE_LIQUID, 1u << kStateLiquid);
ONI_ABI_SAME_VALUE(ONI_RAYCAST_PHASE_SOLID, 1u << kStateSolid);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_GAS_IMPERMEABLE, kGasImpermeable);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_LIQUID_IMPERMEABLE, kLiquidImpermeable);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_SOLID_IMPERMEABLE, kSolidImpermeable);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_UNBREAKABLE, kUnbreakable);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_TRANSPARENT, kTransparent);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_OPAQUE, kOpaque);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_NOTIFY_ON_MELT, kNotifyOnMelt);
ONI_ABI_SAME_VALUE(ONI_CELL_PROPERTY_CONSTRUCTED_TILE, kConstructedTile);

// ---- the 21 restated payload layouts ------------------------------------------------------
// ONI1 reuses Klei's own SetCellFloatValueMessage layout rather than declaring one of its
// own, so the C header's restatement is checked against Klei's struct, not against an ext one.
ONI_ABI_SAME_SIZE(OniSetCellThermalMassBonusMessage, oni_sim::SetCellFloatValueMessage);
ONI_ABI_SAME_FIELD(OniSetCellThermalMassBonusMessage, oni_sim::SetCellFloatValueMessage, cellIdx);
ONI_ABI_SAME_FIELD(OniSetCellThermalMassBonusMessage, oni_sim::SetCellFloatValueMessage, value);

ONI_ABI_SAME_SIZE(OniInjectGasSpeciesMessage, ext::InjectGasSpeciesMessage);
ONI_ABI_SAME_FIELD(OniInjectGasSpeciesMessage, ext::InjectGasSpeciesMessage, cellIdx);
ONI_ABI_SAME_FIELD(OniInjectGasSpeciesMessage, ext::InjectGasSpeciesMessage, speciesIdx);
ONI_ABI_SAME_FIELD(OniInjectGasSpeciesMessage, ext::InjectGasSpeciesMessage, massKg);
ONI_ABI_SAME_FIELD(OniInjectGasSpeciesMessage, ext::InjectGasSpeciesMessage, temperatureK);

ONI_ABI_SAME_SIZE(OniRemoveVanillaMassMessage, ext::RemoveVanillaMassMessage);
ONI_ABI_SAME_FIELD(OniRemoveVanillaMassMessage, ext::RemoveVanillaMassMessage, cellIdx);
ONI_ABI_SAME_FIELD(OniRemoveVanillaMassMessage, ext::RemoveVanillaMassMessage, massKg);

ONI_ABI_SAME_SIZE(OniConvertToVanillaMassMessage, ext::ConvertToVanillaMassMessage);
ONI_ABI_SAME_FIELD(OniConvertToVanillaMassMessage, ext::ConvertToVanillaMassMessage, cellIdx);
ONI_ABI_SAME_FIELD(OniConvertToVanillaMassMessage, ext::ConvertToVanillaMassMessage, speciesIdx);
ONI_ABI_SAME_FIELD(OniConvertToVanillaMassMessage, ext::ConvertToVanillaMassMessage, massKg);
ONI_ABI_SAME_FIELD(OniConvertToVanillaMassMessage, ext::ConvertToVanillaMassMessage, temperatureK);

ONI_ABI_SAME_SIZE(OniPromoteRoomMessage, ext::PromoteRoomMessage);
ONI_ABI_SAME_FIELD(OniPromoteRoomMessage, ext::PromoteRoomMessage, cellIdx);
ONI_ABI_SAME_SIZE(OniPromoteRoomAbsorbMessage, ext::PromoteRoomAbsorbMessage);
ONI_ABI_SAME_FIELD(OniPromoteRoomAbsorbMessage, ext::PromoteRoomAbsorbMessage, cellIdx);
ONI_ABI_SAME_SIZE(OniSetDeterministicCadenceMessage, ext::SetDeterministicCadenceMessage);
ONI_ABI_SAME_FIELD(OniSetDeterministicCadenceMessage, ext::SetDeterministicCadenceMessage, enabled);
ONI_ABI_SAME_FIELD(OniSetDeterministicCadenceMessage, ext::SetDeterministicCadenceMessage,
                   reserved);
static_assert(std::is_same<OniChemReactionTerm, ext::ChemTerm>::value,
              "ext::ChemTerm is an alias of the published OniChemReactionTerm, not a copy");
ONI_ABI_SAME_SIZE(OniSetChemReactionMessage, ext::SetChemReactionMessage);
ONI_ABI_SAME_FIELD(OniSetChemReactionMessage, ext::SetChemReactionMessage, reactionId);
ONI_ABI_SAME_FIELD(OniSetChemReactionMessage, ext::SetChemReactionMessage, clear);
ONI_ABI_SAME_FIELD(OniSetChemReactionMessage, ext::SetChemReactionMessage, reactantCount);
ONI_ABI_SAME_FIELD(OniSetChemReactionMessage, ext::SetChemReactionMessage, productCount);
ONI_ABI_SAME_FIELD(OniSetChemReactionMessage, ext::SetChemReactionMessage, terms);

ONI_ABI_SAME_SIZE(OniSetInvertedGravityElementMessage, ext::SetInvertedGravityElementMessage);
ONI_ABI_SAME_FIELD(OniSetInvertedGravityElementMessage, ext::SetInvertedGravityElementMessage,
                   elementIdx);

ONI_ABI_SAME_SIZE(OniSetMolecularMassMessage, ext::SetMolecularMassMessage);
ONI_ABI_SAME_FIELD(OniSetMolecularMassMessage, ext::SetMolecularMassMessage, idHash);
ONI_ABI_SAME_FIELD(OniSetMolecularMassMessage, ext::SetMolecularMassMessage, gPerMol);

ONI_ABI_SAME_SIZE(OniSetBuildingWasteHeatKilowattsMessage,
                  ext::SetBuildingWasteHeatKilowattsMessage);
ONI_ABI_SAME_FIELD(OniSetBuildingWasteHeatKilowattsMessage,
                   ext::SetBuildingWasteHeatKilowattsMessage, handle);
ONI_ABI_SAME_FIELD(OniSetBuildingWasteHeatKilowattsMessage,
                   ext::SetBuildingWasteHeatKilowattsMessage, kilowatts);

ONI_ABI_SAME_SIZE(OniSetBuildingExhaustMessage, ext::SetBuildingExhaustMessage);
ONI_ABI_SAME_FIELD(OniSetBuildingExhaustMessage, ext::SetBuildingExhaustMessage, handle);
ONI_ABI_SAME_FIELD(OniSetBuildingExhaustMessage, ext::SetBuildingExhaustMessage, kilowatts);
ONI_ABI_SAME_FIELD(OniSetBuildingExhaustMessage, ext::SetBuildingExhaustMessage, maxTemperature);

ONI_ABI_SAME_SIZE(OniSetBuildingRadiationMessage, ext::SetBuildingRadiationMessage);
ONI_ABI_SAME_FIELD(OniSetBuildingRadiationMessage, ext::SetBuildingRadiationMessage, handle);
ONI_ABI_SAME_FIELD(OniSetBuildingRadiationMessage, ext::SetBuildingRadiationMessage,
                   radiationFactor);
ONI_ABI_SAME_FIELD(OniSetBuildingRadiationMessage, ext::SetBuildingRadiationMessage,
                   surfaceAreaM2);

ONI_ABI_SAME_SIZE(OniSetBuildingConvectionMessage, ext::SetBuildingConvectionMessage);
ONI_ABI_SAME_FIELD(OniSetBuildingConvectionMessage, ext::SetBuildingConvectionMessage, handle);
ONI_ABI_SAME_FIELD(OniSetBuildingConvectionMessage, ext::SetBuildingConvectionMessage,
                   convectionFactor);
ONI_ABI_SAME_FIELD(OniSetBuildingConvectionMessage, ext::SetBuildingConvectionMessage,
                   surfaceAreaM2);
ONI_ABI_SAME_FIELD(OniSetBuildingConvectionMessage, ext::SetBuildingConvectionMessage,
                   reachCells);

ONI_ABI_SAME_SIZE(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage, worldIndex);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage, sinkKelvin);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage,
                   peakIrradianceWPerM2);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage, fullSunLux);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage,
                   solarAbsorptivity);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage,
                   surfacePressureKPa);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage,
                   boundaryTemperatureK);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage, boundaryRate);
ONI_ABI_SAME_FIELD(OniSetWorldEnvironmentMessage, ext::SetWorldEnvironmentMessage,
                   boundaryElement);

ONI_ABI_SAME_SIZE(OniSetEnvironmentTemperatureMessage, ext::SetEnvironmentTemperatureMessage);
ONI_ABI_SAME_FIELD(OniSetEnvironmentTemperatureMessage, ext::SetEnvironmentTemperatureMessage,
                   kelvin);

ONI_ABI_SAME_SIZE(OniSetRandomStateMessage, ext::SetRandomStateMessage);
ONI_ABI_SAME_FIELD(OniSetRandomStateMessage, ext::SetRandomStateMessage, state);

ONI_ABI_SAME_SIZE(OniSetStableTicksMessage, ext::SetStableTicksMessage);
ONI_ABI_SAME_FIELD(OniSetStableTicksMessage, ext::SetStableTicksMessage, count);

ONI_ABI_SAME_SIZE(OniSetDiseaseGrowthMessage, ext::SetDiseaseGrowthMessage);
ONI_ABI_SAME_FIELD(OniSetDiseaseGrowthMessage, ext::SetDiseaseGrowthMessage, count);
ONI_ABI_SAME_SIZE(OniSetCellRadiationMessage, ext::SetCellRadiationMessage);
ONI_ABI_SAME_FIELD(OniSetCellRadiationMessage, ext::SetCellRadiationMessage, count);
ONI_ABI_SAME_SIZE(OniSetBlockedGasAddPolicyMessage, ext::SetBlockedGasAddPolicyMessage);
ONI_ABI_SAME_FIELD(OniSetBlockedGasAddPolicyMessage, ext::SetBlockedGasAddPolicyMessage, policy);

ONI_ABI_SAME_SIZE(OniRegisterCellPropertyMessage, ext::RegisterCellPropertyMessage);
ONI_ABI_SAME_FIELD(OniRegisterCellPropertyMessage, ext::RegisterCellPropertyMessage, name);
ONI_ABI_SAME_FIELD(OniRegisterCellPropertyMessage, ext::RegisterCellPropertyMessage, type);
ONI_ABI_SAME_FIELD(OniRegisterCellPropertyMessage, ext::RegisterCellPropertyMessage, persist);
ONI_ABI_SAME_FIELD(OniRegisterCellPropertyMessage, ext::RegisterCellPropertyMessage, arity);
ONI_ABI_SAME_FIELD(OniRegisterCellPropertyMessage, ext::RegisterCellPropertyMessage,
                   defaultBits);

ONI_ABI_SAME_SIZE(OniSetCellPropertyMessage, ext::SetCellPropertyMessage);
ONI_ABI_SAME_FIELD(OniSetCellPropertyMessage, ext::SetCellPropertyMessage, cellIdx);
ONI_ABI_SAME_FIELD(OniSetCellPropertyMessage, ext::SetCellPropertyMessage, propertyIdx);
ONI_ABI_SAME_FIELD(OniSetCellPropertyMessage, ext::SetCellPropertyMessage, component);
ONI_ABI_SAME_FIELD(OniSetCellPropertyMessage, ext::SetCellPropertyMessage, valueBits);

ONI_ABI_SAME_SIZE(OniPublishCellPropertyMessage, ext::PublishCellPropertyMessage);
ONI_ABI_SAME_FIELD(OniPublishCellPropertyMessage, ext::PublishCellPropertyMessage, propertyIdx);
ONI_ABI_SAME_FIELD(OniPublishCellPropertyMessage, ext::PublishCellPropertyMessage, enable);

ONI_ABI_SAME_SIZE(OniSubscribeEventStreamMessage, ext::SubscribeEventStreamMessage);
ONI_ABI_SAME_FIELD(OniSubscribeEventStreamMessage, ext::SubscribeEventStreamMessage, streamIdx);
ONI_ABI_SAME_FIELD(OniSubscribeEventStreamMessage, ext::SubscribeEventStreamMessage, enable);

ONI_ABI_SAME_SIZE(OniRegisterElementAttributeMessage, ext::RegisterElementAttributeMessage);
ONI_ABI_SAME_FIELD(OniRegisterElementAttributeMessage, ext::RegisterElementAttributeMessage,
                   name);
ONI_ABI_SAME_FIELD(OniRegisterElementAttributeMessage, ext::RegisterElementAttributeMessage,
                   type);
ONI_ABI_SAME_FIELD(OniRegisterElementAttributeMessage, ext::RegisterElementAttributeMessage,
                   arity);

ONI_ABI_SAME_SIZE(OniSetElementAttributeMessage, ext::SetElementAttributeMessage);
ONI_ABI_SAME_FIELD(OniSetElementAttributeMessage, ext::SetElementAttributeMessage, attrIdx);
ONI_ABI_SAME_FIELD(OniSetElementAttributeMessage, ext::SetElementAttributeMessage, idHash);
ONI_ABI_SAME_FIELD(OniSetElementAttributeMessage, ext::SetElementAttributeMessage, component);
ONI_ABI_SAME_FIELD(OniSetElementAttributeMessage, ext::SetElementAttributeMessage, valueBits);
ONI_ABI_SAME_FIELD(OniSetElementAttributeMessage, ext::SetElementAttributeMessage, clear);

ONI_ABI_SAME_SIZE(OniExtRefusedMessage, ext::ExtRefusedMessage);
ONI_ABI_SAME_SIZE(OniSetCellPropertyTransportMessage, ext::SetCellPropertyTransportMessage);
ONI_ABI_SAME_SIZE(OniAddCellPropertyAmountMessage, ext::AddCellPropertyAmountMessage);
ONI_ABI_SAME_FIELD(OniAddCellPropertyAmountMessage, ext::AddCellPropertyAmountMessage, amount);
ONI_ABI_SAME_SIZE(OniLiquidPayloadReleased, ext::LiquidPayloadReleased);
ONI_ABI_SAME_FIELD(OniLiquidPayloadReleased, ext::LiquidPayloadReleased, reason);
ONI_ABI_SAME_SIZE(OniLiquidPayloadConsumed, ext::LiquidPayloadConsumed);
ONI_ABI_SAME_FIELD(OniLiquidPayloadConsumed, ext::LiquidPayloadConsumed, temperatureK);
ONI_ABI_SAME_FIELD(OniExtRefusedMessage, ext::ExtRefusedMessage, messageId);
ONI_ABI_SAME_FIELD(OniExtRefusedMessage, ext::ExtRefusedMessage, reason);
ONI_ABI_SAME_FIELD(OniExtRefusedMessage, ext::ExtRefusedMessage, payloadBytes);
ONI_ABI_SAME_FIELD(OniExtRefusedMessage, ext::ExtRefusedMessage, expectedBytes);

// The field solver's two payloads. Every field of both, not only the size: the two messages
// carry ten and eleven scalars respectively and a pair swapped between them would still be 40
// and 44 bytes.
ONI_ABI_SAME_SIZE(OniRegisterFieldMessage, ext::RegisterFieldMessage);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, propertyIdx);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, attributeIdx);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, attributeFallback);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, law);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, combine);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, decayMode);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, decayKeep);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, floorValue);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, clampLo);
ONI_ABI_SAME_FIELD(OniRegisterFieldMessage, ext::RegisterFieldMessage, clampHi);
ONI_ABI_SAME_SIZE(OniSetPayloadMixingMessage, ext::SetPayloadMixingMessage);
ONI_ABI_SAME_FIELD(OniSetPayloadMixingMessage, ext::SetPayloadMixingMessage, propertyIdx);
ONI_ABI_SAME_FIELD(OniSetPayloadMixingMessage, ext::SetPayloadMixingMessage, share);
ONI_ABI_SAME_SIZE(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, enabled);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, fullScaleGramsPerKg);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, maxBlend);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, laneWeight);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, laneColour);
ONI_ABI_SAME_SIZE(OniSetEffervescenceMessage, ext::SetEffervescenceMessage);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, enabled);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, margin);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, ratePerSecond);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, periodSeconds);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, minReleaseKg);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, laneHenryMolPerM3Pa);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, laneVantHoffK);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, laneMolarMassKgPerMol);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage,
                   lanePartialMolarVolumeM3PerMol);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, solventCount);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, solventElementIdx);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage, solventFactor);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessage, ext::SetEffervescenceMessage,
                   solventDensityKgPerM3);
ONI_ABI_SAME_SIZE(OniSetEffervescenceMessageV2, ext::SetEffervescenceMessageV2);
// `base` is each header's own 248-byte struct, checked above; its offset is 0 in both by
// construction, so only the appended fields are compared here.
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessageV2, ext::SetEffervescenceMessageV2,
                   surfaceRatePerSecond);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessageV2, ext::SetEffervescenceMessageV2,
                   surfaceMinReleaseKg);
ONI_ABI_SAME_FIELD(OniSetEffervescenceMessageV2, ext::SetEffervescenceMessageV2, laneElementIdx);
ONI_ABI_SAME_SIZE(OniSetTunableMessage, ext::SetTunableMessage);
ONI_ABI_SAME_FIELD(OniSetTunableMessage, ext::SetTunableMessage, tunableId);
ONI_ABI_SAME_FIELD(OniSetTunableMessage, ext::SetTunableMessage, reserved);
ONI_ABI_SAME_FIELD(OniSetTunableMessage, ext::SetTunableMessage, valueBits);
ONI_ABI_SAME_SIZE(OniSetVisibilityStateMessage, ext::SetVisibilityStateMessage);
ONI_ABI_SAME_FIELD(OniSetVisibilityStateMessage, ext::SetVisibilityStateMessage, count);
ONI_ABI_SAME_FIELD(OniSetVisibilityStateMessage, ext::SetVisibilityStateMessage, simSlot);
ONI_ABI_SAME_SIZE(OniSetLoadIsRestoreMessage, ext::SetLoadIsRestoreMessage);
ONI_ABI_SAME_FIELD(OniSetLoadIsRestoreMessage, ext::SetLoadIsRestoreMessage, restore);
ONI_ABI_SAME_FIELD(OniSetLoadIsRestoreMessage, ext::SetLoadIsRestoreMessage, reserved);
ONI_ABI_SAME_VALUE(ONI_PAYLOAD_RELEASED_SURFACE, ext::kPayloadReleasedSurface);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_SURFACES, ext::kEffervescenceCensusSurfaces);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_SURFACE_RELEASES,
                   ext::kEffervescenceCensusSurfaceReleases);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_SURFACE_KG, ext::kEffervescenceCensusSurfaceKg);
ONI_ABI_SAME_VALUE(ONI_PAYLOAD_ABSORBED_SURFACE, ext::kPayloadAbsorbedSurface);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_SURFACE_UPTAKES,
                   ext::kEffervescenceCensusSurfaceUptakes);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_SURFACE_UPTAKE_KG,
                   ext::kEffervescenceCensusSurfaceUptakeKg);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_SURFACE_UPTAKE_HEAT_KJ,
                   ext::kEffervescenceCensusSurfaceUptakeHeatKJ);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_FIZZ_CONFINED, ext::kEffervescenceCensusFizzConfined);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_KG_CONFINED, ext::kEffervescenceCensusKgConfined);
ONI_ABI_SAME_VALUE(ONI_EFFERVESCENCE_CENSUS_FIELDS, ext::kEffervescenceCensusFields);
ONI_ABI_SAME_VALUE(ONI_HYDRO_CENSUS_FIELDS, ext::kHydroCensusFields);
ONI_ABI_SAME_VALUE(ONI_MIXTURE_PHASE_CENSUS_FIELDS, ext::kMixturePhaseCensusFields);
static_assert(ONI_EFFERVESCENCE_DEFAULT_SURFACE_RATE_PER_SECOND ==
                  ext::kEffervescenceDefaultSurfaceRatePerSecond &&
                  ONI_EFFERVESCENCE_DEFAULT_SURFACE_MIN_RELEASE_KG ==
                  ext::kEffervescenceDefaultSurfaceMinReleaseKg,
              "abi/sim_ext_api.h and abi/sim_abi_ext.h disagree about the surface exchange's "
              "defaults");
ONI_ABI_SAME_VALUE(ONI_PAYLOAD_MIXING_ALL_PROPERTIES, ext::kPayloadMixingAllProperties);
// A FLOAT, so `ONI_ABI_SAME_VALUE` is the wrong tool: its int64 cast would turn both sides
// into zero and pass for any pair of values below one. Compared directly.
static_assert(ONI_PAYLOAD_MIXING_DEFAULT_SHARE == ext::kPayloadMixingDefaultShare,
              "abi/sim_ext_api.h and abi/sim_abi_ext.h disagree about the default payload "
              "mixing share");
ONI_ABI_SAME_SIZE(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, enabled);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, fullScaleGramsPerKg);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, maxBlend);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, laneWeight);
ONI_ABI_SAME_FIELD(OniSetDissolvedTintMessage, ext::SetDissolvedTintMessage, laneColour);
static_assert(ONI_DISSOLVED_TINT_DEFAULT_FULL_SCALE == ext::kDissolvedTintDefaultFullScale &&
                  ONI_DISSOLVED_TINT_DEFAULT_MAX_BLEND == ext::kDissolvedTintDefaultMaxBlend,
              "abi/sim_ext_api.h and abi/sim_abi_ext.h disagree about the tint defaults");
ONI_ABI_SAME_SIZE(OniSetPayloadDecayMessage, ext::SetPayloadDecayMessage);
ONI_ABI_SAME_FIELD(OniSetPayloadDecayMessage, ext::SetPayloadDecayMessage, propertyIdx);
ONI_ABI_SAME_FIELD(OniSetPayloadDecayMessage, ext::SetPayloadDecayMessage, component);
ONI_ABI_SAME_FIELD(OniSetPayloadDecayMessage, ext::SetPayloadDecayMessage, halfLifeSeconds);
ONI_ABI_SAME_FIELD(OniSetPayloadDecayMessage, ext::SetPayloadDecayMessage, floor);
ONI_ABI_SAME_SIZE(OniSetGasPayloadSettleMessage, ext::SetGasPayloadSettleMessage);
ONI_ABI_SAME_FIELD(OniSetGasPayloadSettleMessage, ext::SetGasPayloadSettleMessage, propertyIdx);
ONI_ABI_SAME_FIELD(OniSetGasPayloadSettleMessage, ext::SetGasPayloadSettleMessage, component);
ONI_ABI_SAME_FIELD(OniSetGasPayloadSettleMessage, ext::SetGasPayloadSettleMessage, halfLifeSeconds);
ONI_ABI_SAME_FIELD(OniSetGasPayloadSettleMessage, ext::SetGasPayloadSettleMessage,
                   surfaceMultiplier);
ONI_ABI_SAME_FIELD(OniSetGasPayloadSettleMessage, ext::SetGasPayloadSettleMessage,
                   targetPropertyIdx);
ONI_ABI_SAME_SIZE(OniModifyMixtureCellEnergyMessage, ext::ModifyMixtureCellEnergyMessage);
ONI_ABI_SAME_FIELD(OniModifyMixtureCellEnergyMessage, ext::ModifyMixtureCellEnergyMessage, cellIdx);
ONI_ABI_SAME_FIELD(OniModifyMixtureCellEnergyMessage, ext::ModifyMixtureCellEnergyMessage,
                   kilojoules);
static_assert(ONI_PARTICULATE_DEFAULT_HALF_LIFE_SOOT == ext::kParticulateDefaultHalfLifeSoot &&
                  ONI_PARTICULATE_DEFAULT_HALF_LIFE_ASH == ext::kParticulateDefaultHalfLifeAsh &&
                  ONI_PARTICULATE_DEFAULT_HALF_LIFE_DUST == ext::kParticulateDefaultHalfLifeDust &&
                  ONI_PARTICULATE_DEFAULT_SURFACE_MULTIPLIER ==
                      ext::kParticulateDefaultSurfaceMultiplier,
              "abi/sim_ext_api.h and abi/sim_abi_ext.h disagree about the particulate defaults");
ONI_ABI_SAME_VALUE(ONI_PAYLOAD_DECAY_ALL_COMPONENTS, ext::kPayloadDecayAllComponents);
static_assert(ONI_ODOUR_DEFAULT_HALF_LIFE_FUNK == ext::kOdourDefaultHalfLifeFunk &&
                  ONI_ODOUR_DEFAULT_HALF_LIFE_STINK == ext::kOdourDefaultHalfLifeStink &&
                  ONI_ODOUR_DEFAULT_HALF_LIFE_ROT == ext::kOdourDefaultHalfLifeRot &&
                  ONI_ODOUR_DEFAULT_FLOOR == ext::kOdourDefaultFloor,
              "abi/sim_ext_api.h and abi/sim_abi_ext.h disagree about the odour defaults");

ONI_ABI_SAME_SIZE(OniSetFieldSourceMessage, ext::SetFieldSourceMessage);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, fieldIdx);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, sourceId);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, kind);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, strength);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, target);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, radiusX);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, radiusY);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, coneDirection);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, coneAngle);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, dirX);
ONI_ABI_SAME_FIELD(OniSetFieldSourceMessage, ext::SetFieldSourceMessage, dirY);

// ---- and the eight the C header OWNS, asserted the other way round ------------------------
// These are aliases, so `sizeof` agreeing is a tautology. What is NOT a tautology is that
// the alias still points at a type of the size the ABI promises: a field added to one of
// these in sim_ext_api.h changes what every consumer's buffer has to be, and the numbers
// below are the ones every marshalling layer is written against.
static_assert(sizeof(OniExtPhaseDesc) == 44, "ExtPhaseDesc is 44 bytes on the wire");
static_assert(sizeof(OniExtMessageDesc) == 60, "ExtMessageDesc is 60 bytes on the wire");
static_assert(sizeof(OniExtCellPropertyDesc) == 76, "ExtCellPropertyDesc is 76 bytes");
static_assert(sizeof(OniExtEventStreamDesc) == 60, "ExtEventStreamDesc is 60 bytes");
static_assert(sizeof(OniExtElementAttributeDesc) == 80, "ExtElementAttributeDesc is 80 bytes");
static_assert(sizeof(OniExtFieldDesc) == 96, "ExtFieldDesc is 96 bytes");
static_assert(sizeof(OniExtPublishedProperty) == 80, "ExtPublishedProperty is 80 bytes");
static_assert(sizeof(OniExtPublishedStream) == 72, "ExtPublishedStream is 72 bytes");
static_assert(sizeof(OniSetSchedulingStateMessage) == 20, "SetSchedulingState is 20 bytes");
static_assert(sizeof(OniExtTunableDesc) == 312, "ExtTunableDesc is 312 bytes");
static_assert(std::is_same<oni_sim::ext::ExtTunableDesc, ::OniExtTunableDesc>::value,
              "the C++ ExtTunableDesc is supposed to BE the published one");
static_assert(std::is_same<oni_sim::ext::ExtPhaseDesc, ::OniExtPhaseDesc>::value,
              "the C++ ExtPhaseDesc is supposed to BE the published one, not a copy of it");
static_assert(std::is_same<oni_sim::ext::ExtMessageDesc, ::OniExtMessageDesc>::value,
              "the C++ ExtMessageDesc is supposed to BE the published one");
static_assert(std::is_same<oni_sim::ext::ExtFieldDesc, ::OniExtFieldDesc>::value,
              "the C++ ExtFieldDesc is supposed to BE the published one");

}  // namespace abi_guard

// The residue that cannot be a static_assert. A string literal comparison is not a constant
// expression in C++17, and these eight names are ABI: a mod resolves a property or a stream
// by spelling one, so a name that differs between the two headers is a lookup that returns
// -1 for a reason nobody can see.
// ===================================================================================
// The grid raycast (sim/raycast.h, published as SIM_QueryRaycast).
//
// Its whole claim is that it is Klei's radiation ray walk with a stop condition added, so both
// halves of that claim are checked against something that is NOT sim/raycast.h:
//
//   * WHICH CELLS. The set comes from `RadiationAbsorptionAlongLine` itself, probed: a vacuum
//     world with one absorbing cell dims the ray iff the walk steps on that cell. That is the
//     radiation field's own answer to "is this cell between", with no second walk involved.
//     Ordered from the caller's start, the reference then finds the first stopping cell, the one
//     before it, and a product over the prefix -- a plain second implementation of the rest.
//   * THE TRANSMISSION. With both masks zero it must be `RadiationAbsorptionAlongLine`'s float,
//     BIT FOR BIT; with a stop, within 1e-5 of the reference's double product (the order of a
//     float product is the only thing allowed to differ).
//
// Every line is cast BOTH WAYS. Klei's walk always runs low-to-high on the major axis, so a ray
// cast from the high end is the case a tidier implementation gets wrong without noticing: it
// would walk its own cells in its own order and pass every test written from the low end.
ElementTable MakeRaycastTable() {
  std::vector<Element> els(4);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;  els[0].state = kStateVacuum;  els[0].radiationAbsorptionFactor = 0.0f;
  els[1].id = 1;  els[1].state = kStateGas;     els[1].radiationAbsorptionFactor = 0.05f;
  els[2].id = 2;  els[2].state = kStateLiquid;  els[2].radiationAbsorptionFactor = 0.3f;
  els[3].id = 3;  els[3].state = kStateSolid;   els[3].radiationAbsorptionFactor = 0.8f;
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic raycast ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

void TestRaycast() {
  printf("\n=== grid raycast: Klei's ray walk with a stop condition ===\n");
  const ElementTable table = MakeRaycastTable();
  constexpr int32_t kW = 13, kH = 9;

  // The world the rays are cast through: every phase, random masses, and properties set on
  // some cells, so both masks and the constructed-tile branch of the absorption all run.
  World world;
  world.Allocate(kW, kH);
  uint32_t rng = 0x2545F491u;
  auto next = [&rng]() { rng = rng * 1664525u + 1013904223u; return rng >> 8; };
  for (int32_t c = 0; c < kW * kH; ++c) {
    const size_t p = world.Padded(static_cast<size_t>(c));
    const uint16_t e = static_cast<uint16_t>(next() % 4);
    world.Phase(p).element = e;
    world.Phase(p).mass = e == 0 ? 0.0f : static_cast<float>(next() % 3000) * 0.5f;
    uint8_t props = 0;
    if (e == 3 && next() % 3 == 0) props |= kConstructedTile;
    if (next() % 7 == 0) props |= kSolidImpermeable;
    if (e == 3 && next() % 4 == 0) props |= kTransparent;  // a window: solid, but see-through
    world.MutableProperties(p) = props;
  }

  // The probe world: vacuum everywhere, one absorbing cell moved around.
  World probe;
  probe.Allocate(kW, kH);
  for (int32_t c = 0; c < kW * kH; ++c) {
    const size_t p = probe.Padded(static_cast<size_t>(c));
    probe.Phase(p).element = 0;
    probe.Phase(p).mass = 0.0f;
  }
  const int32_t pw = world.PaddedWidth();

  struct Line { int32_t x0, y0, x1, y1; };
  std::vector<Line> lines;
  // The shapes a walk gets wrong first: a point, both axes, both diagonals, a knight's move.
  lines.push_back({4, 4, 4, 4});
  lines.push_back({1, 3, kW, 3});
  lines.push_back({6, 1, 6, kH});
  lines.push_back({1, 1, 9, 9});
  lines.push_back({1, 9, 9, 1});
  lines.push_back({3, 3, 4, 5});
  while (lines.size() < 200) {
    lines.push_back({static_cast<int32_t>(1 + next() % kW), static_cast<int32_t>(1 + next() % kH),
                     static_cast<int32_t>(1 + next() % kW), static_cast<int32_t>(1 + next() % kH)});
  }

  struct Masks { uint32_t phase, property, ignore; const char* name; };
  const Masks masks[] = {
      {0u, 0u, 0u, "nothing"},
      {1u << kStateSolid, 0u, 0u, "solid"},
      {(1u << kStateLiquid) | (1u << kStateSolid), 0u, 0u, "liquid|solid"},
      {1u << kStateGas, 0u, 0u, "gas"},
      {0u, kConstructedTile, 0u, "constructed tile"},
      {1u << kStateVacuum, kSolidImpermeable, 0u, "vacuum or solid-impermeable"},
      {1u << kStateSolid, 0u, kTransparent, "solid, except transparent"},
      {1u << kStateSolid, kSolidImpermeable, kSolidImpermeable, "ignore beats both masks"},
  };

  int rays = 0, reversed_rays = 0, stopped = 0, stopped_reversed = 0;
  int set_mismatch = 0, endpoint_mismatch = 0, result_mismatch = 0, unmasked_bit_mismatch = 0;
  int unmasked_shape_mismatch = 0;
  int ignore_mattered = 0;  // rays whose answer the ignore mask changed
  std::vector<size_t> ordered;
  for (const Line& base : lines) {
    for (int dir = 0; dir < 2; ++dir) {
      const Line l = dir == 0 ? base : Line{base.x1, base.y1, base.x0, base.y0};
      const size_t start = static_cast<size_t>(l.y0) * pw + l.x0;
      const size_t end = static_cast<size_t>(l.y1) * pw + l.x1;

      // The cell set, from Klei's own function.
      ordered.clear();
      for (int32_t c = 0; c < kW * kH; ++c) {
        const size_t p = probe.Padded(static_cast<size_t>(c));
        probe.Phase(p).element = 3;
        probe.Phase(p).mass = 100.0f;
        if (RadiationAbsorptionAlongLine(probe, table, l.x0, l.y0, l.x1, l.y1) < 1.0f) {
          ordered.push_back(p);
        }
        probe.Phase(p).element = 0;
        probe.Phase(p).mass = 0.0f;
      }
      const bool along_x = std::abs(l.y1 - l.y0) <= std::abs(l.x1 - l.x0);
      auto dist = [&](size_t p) {
        const int32_t x = static_cast<int32_t>(p % pw), y = static_cast<int32_t>(p / pw);
        return along_x ? std::abs(x - l.x0) : std::abs(y - l.y0);
      };
      std::sort(ordered.begin(), ordered.end(),
                [&](size_t a, size_t b) { return dist(a) < dist(b); });
      const int32_t span = along_x ? std::abs(l.x1 - l.x0) : std::abs(l.y1 - l.y0);
      if (static_cast<int32_t>(ordered.size()) != span + 1) ++set_mismatch;
      if (ordered.empty() || ordered.front() != start || ordered.back() != end) {
        ++endpoint_mismatch;
      }

      for (const Masks& m : masks) {
        const RaycastHit got =
            Raycast(world, table, l.x0, l.y0, l.x1, l.y1, m.phase, m.property, m.ignore);
        ++rays;
        if (m.ignore != 0 &&
            Raycast(world, table, l.x0, l.y0, l.x1, l.y1, m.phase, m.property, 0u).hit != got.hit) {
          ++ignore_mattered;
        }
        const bool is_reversed = along_x ? l.x1 < l.x0 : l.y1 < l.y0;
        if (is_reversed) ++reversed_rays;

        // The reference: first stopping cell from the start, the cell before it, the prefix.
        size_t hit = RaycastHit::kNoCell, last_clear = RaycastHit::kNoCell;
        int32_t visited = 0;
        double product = 1.0;
        for (size_t k = 0; k < ordered.size(); ++k) {
          const size_t p = ordered[k];
          product *= 1.0 - static_cast<double>(RadiationAbsorption(world, table, p));
          ++visited;
          // Written out rather than calling RaycastStops, so the reference does not share
          // the rule it is checking.
          const uint8_t props = world.Properties()[p];
          const bool phase_stop = ((m.phase >> table.Phase(world.Phase(p).element)) & 1u) != 0;
          if ((props & m.ignore) == 0 && (phase_stop || (props & m.property) != 0)) {
            hit = p;
            break;
          }
          last_clear = p;
        }
        if (product > 1.0) product = 1.0;
        if (product < 0.0) product = 0.0;
        if (hit != RaycastHit::kNoCell) {
          ++stopped;
          if (is_reversed) ++stopped_reversed;
        }
        if (got.hit != hit || got.last_clear != last_clear || got.visited != visited ||
            std::fabs(static_cast<double>(got.transmission) - product) > 1e-5) {
          if (result_mismatch < 3) {
            printf("  mismatch (%d,%d)->(%d,%d) stop on %s: got hit %zd clear %zd visited %d "
                   "T %.7f; reference hit %zd clear %zd visited %d T %.7f\n",
                   l.x0, l.y0, l.x1, l.y1, m.name, static_cast<ptrdiff_t>(got.hit),
                   static_cast<ptrdiff_t>(got.last_clear), got.visited, got.transmission,
                   static_cast<ptrdiff_t>(hit), static_cast<ptrdiff_t>(last_clear), visited,
                   product);
          }
          ++result_mismatch;
        }
        if (m.phase == 0 && m.property == 0 && m.ignore == 0) {
          const float klei = RadiationAbsorptionAlongLine(world, table, l.x0, l.y0, l.x1, l.y1);
          uint32_t a_bits, b_bits;
          memcpy(&a_bits, &got.transmission, 4);
          memcpy(&b_bits, &klei, 4);
          if (a_bits != b_bits) ++unmasked_bit_mismatch;
          if (got.hit != RaycastHit::kNoCell || got.last_clear != end ||
              got.visited != span + 1) {
            ++unmasked_shape_mismatch;
          }
        }
      }
    }
  }
  printf("  %d rays over %zu lines cast both ways, %d of them from the high end; %d stopped "
         "(%d of those from the high end)\n",
         rays, lines.size(), reversed_rays, stopped, stopped_reversed);
  Check(set_mismatch == 0 && endpoint_mismatch == 0,
        "Klei's walk, probed one cell at a time, visits one cell per step of the major axis, "
        "starting at the caller's start and ending at its end -- in both directions");
  printf("  the ignore mask changed the answer of %d rays\n", ignore_mattered);
  Check(reversed_rays > 0 && stopped > 0 && stopped_reversed > 0 && stopped < rays &&
            ignore_mattered > 0,
        "the sample actually exercises the high-end start, stopped rays, stopped high-end rays, "
        "rays that run clear and rays the ignore mask let through -- a reference that never "
        "disagrees about nothing proves nothing");
  Check(result_mismatch == 0,
        "every ray's hit, last clear cell, visited count and transmission match the reference "
        "built from Klei's own cell set, under eight stop conditions, cast both ways");
  Check(unmasked_bit_mismatch == 0,
        "with nothing to stop it the transmission IS RadiationAbsorptionAlongLine's float, bit for "
        "bit -- cast from either end");
  Check(unmasked_shape_mismatch == 0,
        "and with nothing to stop it the ray reports no hit, the caller's end as its last clear "
        "cell, and the whole line visited");

  // The start cell counts. A ray cast from inside a solid is stopped where it starts, with no
  // clear cell before it -- the case a caller reads `lastClear == -1` for.
  {
    size_t solid = RaycastHit::kNoCell;
    for (int32_t c = 0; c < kW * kH && solid == RaycastHit::kNoCell; ++c) {
      const size_t p = world.Padded(static_cast<size_t>(c));
      // Not in the first or last column, so a ray can leave it in both directions.
      const int32_t x = static_cast<int32_t>(p % pw);
      if (world.Phase(p).element == 3 && x > 1 && x < kW) solid = p;
    }
    const int32_t sx = static_cast<int32_t>(solid % pw), sy = static_cast<int32_t>(solid / pw);
    const RaycastHit r = Raycast(world, table, sx, sy, kW, sy, 1u << kStateSolid, 0u, 0u);
    Check(r.hit == solid && r.last_clear == RaycastHit::kNoCell && r.visited == 1,
          "a ray cast from inside a solid stops on its own start cell, with no clear cell before "
          "it and one cell visited");
    const RaycastHit back = Raycast(world, table, sx, sy, 1, sy, 1u << kStateSolid, 0u, 0u);
    Check(back.hit == solid && back.last_clear == RaycastHit::kNoCell && back.visited == 1,
          "and the same cast the other way, from the high end, where the answer comes out "
          "of the END of Klei's order rather than the start");
  }
}

void TestExtApiHeader() {
  printf("--- published C header (abi/sim_ext_api.h) ---\n");
  namespace ext = oni_sim::ext;
  struct NamePair { const char* c; const char* cxx; const char* what; };
  static const NamePair kNames[] = {
      {ONI_PROP_THERMAL_MASS_BONUS, ext::kThermalMassBonusProperty, "sim.thermal_mass_bonus"},
      {ONI_PROP_GAS_OCCUPIED_MASK, ext::kGasOccupiedMaskProperty, "sim.gas_occupied_mask"},
      {ONI_PROP_GAS_SPECIES, ext::kGasSpeciesProperty, "sim.gas_species"},
      {ONI_PROP_GAS_MASS, ext::kGasMassProperty, "sim.gas_mass"},
      {ONI_PROP_ROOM_PROMOTED, ext::kRoomPromotedProperty, "sim.room_promoted"},
      {ONI_ATTR_MOLECULAR_MASS, ext::kAttrMolecularMass, "sim.molecular_mass"},
      {ONI_ATTR_LATENT_FUSION, ext::kAttrLatentFusion, "sim.latent_fusion"},
      {ONI_STREAM_MESSAGE_REFUSED, ext::kStreamMessageRefused, "sim.message_refused"},
      {ONI_PROP_ODOUR, ext::kOdourProperty, "sim.odour"},
      {ONI_PROP_PARTICULATE, ext::kParticulateProperty, "sim.particulate"},
      {ONI_PROP_DEPOSIT, ext::kDepositProperty, "sim.deposit"},
      {ONI_PROP_SOLUTE_MASS, ext::kSoluteMassProperty, "chem.solute_mass"},
      {ONI_ATTR_CHEM_SOLVENT, ext::kAttrChemSolvent, "chem.solvent"},
  };
  bool names_ok = true;
  for (size_t i = 0; i < sizeof(kNames) / sizeof(kNames[0]); ++i) {
    if (strcmp(kNames[i].c, kNames[i].cxx) != 0) {
      printf("    name %zu: C header says \"%s\", C++ header says \"%s\"\n", i, kNames[i].c,
             kNames[i].cxx);
      names_ok = false;
    }
  }
  Check(names_ok,
        "the well-known property/attribute/stream names are spelled identically in "
        "abi/sim_ext_api.h and abi/sim_abi_ext.h");

  // The id range, checked as arithmetic rather than as a restatement: a published header that
  // has 23 ids in it while the DLL's table has 24 is a header describing a DLL that no longer
  // exists, and the contiguity the DLL already asserts is what makes this subtraction legal.
  Check(ONI_MSG_LAST - ONI_MSG_FIRST + 1 - ONI_MSG_RESERVED_IDS == ext::kExtMessageCount &&
            ONI_MSG_RESERVED_IDS == ext::kExtMessageReservedIds,
        "the C header's id range covers exactly the number of messages the DLL publishes");
  printf("    (ids 0x%08X..0x%08X, %d messages; %d payload layouts across %d fields, and\n"
         "     %d constants, are checked at COMPILE time and cannot reach this line)\n",
         ONI_MSG_FIRST, ONI_MSG_LAST, ext::kExtMessageCount, 22, 55, 64);
}

// ===================================================================================
// The generic field solver (sim/fields.h, published as kRegisterField /
// kSetFieldSource / SIM_ExtField*).
//
// Its claim is narrow and checkable: a field is a registered arity-1 F32 cell property plus
// one of the walks the sim ALREADY performs, generalised. So the two walks are asserted
// against the functions they generalise -- `RadiationAbsorptionAlongLine` in sim/radiation.h
// and `ComputeSunBeam` in sim/textures.h -- rather than against numbers typed into this file.
// A copy of a loop header that is checked against its own original is a copy that cannot
// quietly drift; a copy checked against a table of expected floats is a copy that drifts the
// moment somebody re-records the table.
//
// And the two INVARIANTS are asserted with their faults
// planted, because an invariant nobody has seen fail is an invariant nobody has tested:
//
//   * a rule writes only inside the region rect -- the thing that keeps region-parallel
//     stepping possible;
//   * a rule never advances the shared LCG -- the thing that keeps `diffsim` byte-identity
//     true for a world that has registered a field.
// ===================================================================================

// Four elements, as MakeRaycastTable's, but carrying BOTH absorption factors and a maxMass,
// because the light law reads all three and the radiation law reads one of them.
ElementTable MakeFieldTable() {
  std::vector<Element> els(4);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0; els[0].state = kStateVacuum; els[0].radiationAbsorptionFactor = 0.0f;
  els[0].lightAbsorptionFactor = 0.0f;  els[0].maxMass = 0.0f;
  els[1].id = 1; els[1].state = kStateGas;    els[1].radiationAbsorptionFactor = 0.05f;
  els[1].lightAbsorptionFactor = 0.10f; els[1].maxMass = 2.0f;
  els[2].id = 2; els[2].state = kStateLiquid; els[2].radiationAbsorptionFactor = 0.3f;
  els[2].lightAbsorptionFactor = 0.45f; els[2].maxMass = 1000.0f;
  els[3].id = 3; els[3].state = kStateSolid;  els[3].radiationAbsorptionFactor = 0.8f;
  els[3].lightAbsorptionFactor = 0.9f;  els[3].maxMass = 0.0f;
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic field ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

// The random world both oracle arms walk: every phase, masses that straddle `maxMass`, and
// the property bits that make the constructed-tile branch of the radiation law run.
void FillFieldWorld(World& w, int32_t kW, int32_t kH) {
  uint32_t rng = 0x9E3779B9u;
  auto next = [&rng]() { rng = rng * 1664525u + 1013904223u; return rng >> 8; };
  for (int32_t c = 0; c < kW * kH; ++c) {
    const size_t p = w.Padded(static_cast<size_t>(c));
    const uint16_t e = static_cast<uint16_t>(next() % 4);
    w.Phase(p).element = e;
    w.Phase(p).mass = e == 0 ? 0.0f : static_cast<float>(next() % 3000) * 0.5f;
    uint8_t props = 0;
    if (e == 3 && next() % 3 == 0) props |= kConstructedTile;
    if (next() % 7 == 0) props |= kSolidImpermeable;
    w.MutableProperties(p) = props;
  }
}

// A registration message that is VALID, so each refusal arm below breaks exactly one field of
// it and the refusal it gets back names the thing it broke. A zeroed message is NOT valid --
// its clamp range is [0, 0], which would silently pin every value at zero -- and starting the
// arms from one would have made "refused" and "accepted but useless" the same shape.
ext::RegisterFieldMessage GoodFieldMessage(int32_t property_idx, int32_t attribute_idx) {
  ext::RegisterFieldMessage m{};
  m.propertyIdx = property_idx;
  m.attributeIdx = attribute_idx;
  m.attributeFallback = 0.0f;
  m.law = ext::kAttenFlat;
  m.combine = ext::kCombineTransmission;
  m.decayMode = ext::kDecayNone;
  m.decayKeep = 1.0f;
  m.floorValue = 0.0f;
  m.clampLo = 0.0f;
  m.clampHi = 1.0f;
  return m;
}

void TestFieldSolver() {
  printf("\n=== generic field solver: a property that has been given a rule ===\n");

  // -------------------------------------------------------------------- registration
  {
    World reg_world;
    ext::CellPropertyRegistry& props = reg_world.ExtCells();
    ElementTable table = MakeFieldTable();
    ext::ElementAttributeRegistry& attrs = table.MutableAttributes();
    std::string err;

    const int32_t p_ok = props.Register("test.field_ok", ext::kExtF32, ext::kRehydrated, 1, 0,
                                        false, &err);
    const int32_t p_two = props.Register("test.field_two", ext::kExtF32, ext::kRehydrated, 1, 0,
                                         false, &err);
    const int32_t p_i32 = props.Register("test.field_i32", ext::kExtI32, ext::kRehydrated, 1, 0,
                                         false, &err);
    const int32_t p_vec = props.Register("test.field_vec", ext::kExtF32, ext::kRehydrated, 4, 0,
                                         false, &err);
    const int32_t a_ok = attrs.Register("test.field_atten", ext::kExtF32, 1, false, &err);
    Check(p_ok >= 0 && p_two >= 0 && p_i32 >= 0 && p_vec >= 0 && a_ok >= 0,
          "the four properties and one attribute these arms are built on all registered");

    ext::FieldRegistry reg;
    err.clear();
    Check(reg.Register(props, attrs, GoodFieldMessage(p_ok, a_ok), &err) == 0 && err.empty(),
          "a field over an F32 arity-1 property with a registered attribute is field 0");

    // Each of these breaks exactly ONE field of the message above.
    struct Refusal {
      const char* what;
      ext::ExtRegisterResult code;
      ext::RegisterFieldMessage m;
    };
    ext::RegisterFieldMessage dup = GoodFieldMessage(p_ok, a_ok);
    ext::RegisterFieldMessage no_prop = GoodFieldMessage(9999, a_ok);
    ext::RegisterFieldMessage wrong_type = GoodFieldMessage(p_i32, a_ok);
    ext::RegisterFieldMessage wrong_arity = GoodFieldMessage(p_vec, a_ok);
    ext::RegisterFieldMessage no_attr = GoodFieldMessage(p_two, 9999);
    ext::RegisterFieldMessage bad_law = GoodFieldMessage(p_two, a_ok);
    bad_law.law = 99;
    ext::RegisterFieldMessage bad_combine = GoodFieldMessage(p_two, a_ok);
    bad_combine.combine = 99;
    ext::RegisterFieldMessage bad_decay = GoodFieldMessage(p_two, a_ok);
    bad_decay.decayMode = 99;
    ext::RegisterFieldMessage big_keep = GoodFieldMessage(p_two, a_ok);
    big_keep.decayKeep = 1.5f;
    ext::RegisterFieldMessage nan_keep = GoodFieldMessage(p_two, a_ok);
    nan_keep.decayKeep = std::numeric_limits<float>::quiet_NaN();
    ext::RegisterFieldMessage flipped = GoodFieldMessage(p_two, a_ok);
    flipped.clampLo = 1.0f;
    flipped.clampHi = 0.0f;

    const Refusal refusals[] = {
        {"a second field on the same property", ext::kExtRegisterDuplicate, dup},
        {"a property index nothing registered", ext::kExtRegisterBadProperty, no_prop},
        {"an I32 property -- a field is a float field", ext::kExtRegisterBadProperty,
         wrong_type},
        {"an arity-4 property -- a field is one value per cell", ext::kExtRegisterBadProperty,
         wrong_arity},
        {"an attribute index nothing registered", ext::kExtRegisterBadAttribute, no_attr},
        {"a law outside the enum", ext::kExtRegisterBadRule, bad_law},
        {"a combine mode outside the enum", ext::kExtRegisterBadRule, bad_combine},
        {"a decay mode outside the enum", ext::kExtRegisterBadRule, bad_decay},
        {"a decay factor above 1", ext::kExtRegisterBadRule, big_keep},
        {"a decay factor that is NaN", ext::kExtRegisterBadRule, nan_keep},
        {"a clamp range with its ends swapped", ext::kExtRegisterBadRule, flipped},
    };
    bool refusals_ok = true, reasons_ok = true;
    for (const Refusal& r : refusals) {
      err.clear();
      const int32_t got = reg.Register(props, attrs, r.m, &err);
      if (got != -static_cast<int32_t>(r.code)) {
        printf("    %s: got %d, expected %d\n", r.what, got, -static_cast<int32_t>(r.code));
        refusals_ok = false;
      }
      // A refusal that does not say why is a refusal a mod author cannot act on -- the reason
      // three codes exist here rather than one.
      if (err.empty()) {
        printf("    %s: refused with an empty reason\n", r.what);
        reasons_ok = false;
      }
    }
    Check(refusals_ok, "every bad registration is refused with the code that names what was "
                       "wrong, not one general failure");
    Check(reasons_ok, "and every refusal carries a written reason");

    err.clear();
    ext::RegisterFieldMessage no_atten = GoodFieldMessage(p_two, -1);
    Check(reg.Register(props, attrs, no_atten, &err) == 1,
          "attribute -1 is ACCEPTED: a field that asked for no attenuation is not a field "
          "with a bad attribute");
    Check(reg.Count() == 2, "and the two accepted registrations are the only two rows");
    Check(reg.FindByProperty(p_ok) == 0 && reg.FindByProperty(p_i32) == -1,
          "FindByProperty answers for a property that has a field and -1 for one that does "
          "not -- the export's whole lookup path");

    // The cap. Registered on fresh properties, because the duplicate rule would refuse them
    // first and this arm is about the cap rather than about the duplicate.
    ext::FieldRegistry full;
    bool cap_ok = true;
    for (int32_t i = 0; i < ext::kExtMaxFields; ++i) {
      char name[64];
      snprintf(name, sizeof(name), "test.field_cap%d", i);
      const int32_t pi = props.Register(name, ext::kExtF32, ext::kRehydrated, 1, 0, false, &err);
      if (pi < 0 || full.Register(props, attrs, GoodFieldMessage(pi, -1), &err) != i) {
        cap_ok = false;
        break;
      }
    }
    err.clear();
    const int32_t over = props.Register("test.field_over", ext::kExtF32, ext::kRehydrated, 1, 0,
                                        false, &err);
    err.clear();
    Check(cap_ok && full.Register(props, attrs, GoodFieldMessage(over, -1), &err) ==
                        -static_cast<int32_t>(ext::kExtRegisterFull),
          "the 33rd field is refused as full rather than allocated -- a mod registering in a "
          "loop hits a wall with a name in the log");
  }

  // ------------------------------------------------------------------------ sources
  {
    World reg_world;
    ext::CellPropertyRegistry& props = reg_world.ExtCells();
    ElementTable table = MakeFieldTable();
    std::string err;
    const int32_t pi = props.Register("test.field_src", ext::kExtF32, ext::kRehydrated, 1, 0,
                                      false, &err);
    ext::FieldRegistry reg;
    const int32_t fi = reg.Register(props, table.MutableAttributes(),
                                    GoodFieldMessage(pi, -1), &err);

    ext::FieldSource s;
    s.id = 7;
    s.kind = ext::kSourcePoint;
    s.strength = 2.0f;
    Check(!reg.SetSource(fi + 99, s),
          "a source for a field index nothing registered is refused, not dropped -- a field "
          "index comes back from a registration, so a bad one is a caller bug");
    Check(reg.SetSource(fi, s) && reg.At(fi)->sources.size() == 1,
          "the first source lands");
    s.strength = 5.0f;
    Check(reg.SetSource(fi, s) && reg.At(fi)->sources.size() == 1 &&
              reg.At(fi)->sources[0].strength == 5.0f,
          "re-sending the same owner id REPLACES rather than appends -- which is what makes "
          "the after-load re-push idempotent");
    s.strength = 0.0f;
    Check(reg.SetSource(fi, s) && reg.At(fi)->sources.empty(),
          "strength 0 removes the source");
    s.id = 404;
    Check(reg.SetSource(fi, s) && reg.At(fi)->sources.empty(),
          "and removing one that was never there is not an error: a source contributing "
          "nothing and a source that is not there are the same thing");

    bool source_cap_ok = true;
    for (int32_t i = 0; i < ext::kExtMaxFieldSources; ++i) {
      ext::FieldSource f;
      f.id = 1000 + i;
      f.strength = 1.0f;
      if (!reg.SetSource(fi, f)) { source_cap_ok = false; break; }
    }
    ext::FieldSource over;
    over.id = 9999;
    over.strength = 1.0f;
    Check(source_cap_ok && !reg.SetSource(fi, over),
          "the 65th source on one field is refused -- the cap that stops one field from "
          "silently costing a hundred ellipse rasters a substep");
  }

  // ------------------------------------------------- oracle 1: the field IS the radiation walk
  {
    constexpr int32_t kW = 13, kH = 9;
    ElementTable table = MakeFieldTable();
    World world;
    world.Allocate(kW, kH);
    FillFieldWorld(world, kW, kH);
    // Klei's own tunables, set to values that are not the defaults so the arm would notice a
    // law that ignored them. `RadiationMaxMass` is deliberately NOT zero here; the zero case
    // is its own arm below.
    world.SetRadiationParam(2, 0.2f);   // base weight
    world.SetRadiationParam(3, 0.7f);   // density weight
    world.SetRadiationParam(4, 0.35f);  // constructed factor
    world.SetRadiationParam(5, 800.0f); // max mass

    // The attribute the FIELD reads is a mirror of the element table's own
    // `radiationAbsorptionFactor`. That is the whole point of the arm: same numbers, one
    // reached through registry 2 and one out of Klei's struct, and the two walks must agree.
    std::string err;
    ext::ElementAttributeRegistry& attrs = table.MutableAttributes();
    const int32_t ai = attrs.Register("test.rad_mirror", ext::kExtF32, 1, false, &err);
    for (int32_t i = 0; i < table.Count(); ++i) {
      const Element& el = table.At(static_cast<uint16_t>(i));
      uint32_t bits = 0;
      const float v = el.radiationAbsorptionFactor;
      memcpy(&bits, &v, 4);
      attrs.Write(ai, el.id, 0, bits);
    }

    ext::Field f;
    f.property = 0;
    f.attribute = ai;
    f.fallback = 0.0f;
    f.law = ext::kAttenRadiationMass;
    f.combine = ext::kCombineTransmission;
    ext::FieldAttenuation atten;
    atten.Build(table, attrs, f);

    uint32_t rng = 0xB5297A4Du;
    auto next = [&rng]() { rng = rng * 1664525u + 1013904223u; return rng >> 8; };
    struct Line { int32_t x0, y0, x1, y1; };
    std::vector<Line> lines;
    lines.push_back({4, 4, 4, 4});
    lines.push_back({1, 3, kW, 3});
    lines.push_back({6, 1, 6, kH});
    lines.push_back({1, 1, 9, 9});
    lines.push_back({1, 9, 9, 1});
    lines.push_back({3, 3, 4, 5});
    while (lines.size() < 300) {
      lines.push_back({static_cast<int32_t>(1 + next() % kW),
                       static_cast<int32_t>(1 + next() % kH),
                       static_cast<int32_t>(1 + next() % kW),
                       static_cast<int32_t>(1 + next() % kH)});
    }

    int mismatches = 0, dimmed = 0;
    for (const Line& l : lines) {
      const float klei = RadiationAbsorptionAlongLine(world, table, l.x0, l.y0, l.x1, l.y1);
      const float mine = ext::FieldAttenuationAlongLine(world, table, atten, f,
                                                        l.x0, l.y0, l.x1, l.y1);
      if (memcmp(&klei, &mine, sizeof(float)) != 0) {
        if (mismatches < 4) {
          printf("    line (%d,%d)->(%d,%d): Klei %.9g, field %.9g\n", l.x0, l.y0, l.x1, l.y1,
                 static_cast<double>(klei), static_cast<double>(mine));
        }
        ++mismatches;
      }
      if (klei < 1.0f) ++dimmed;
    }
    Check(mismatches == 0,
          "a field with the radiation law and the transmission combine IS "
          "RadiationAbsorptionAlongLine, bit for bit, over 300 lines -- which is what keeps "
          "the third copy of Klei's Bresenham header in this tree honest");
    // A green arm over 300 lines that never attenuated anything would prove only that two
    // functions both return 1.0.
    Check(dimmed > 200, "and the lines actually crossed something: most of them came back "
                        "attenuated, so the agreement is not two functions both returning 1");

    // THE NaN CORNER, and the reason `FieldAbsorbed` does not take its transparent-element
    // shortcut for this law. With max mass zero, a transparent cell's mass term is 0 * inf,
    // and the game's SSE min/max clamp returns 1.0 for the NaN where a comparison clamp -- or an
    // early return of 0 -- would call the cell transparent. Opaque and transparent are not a
    // rounding difference.
    World zero_mass;
    zero_mass.Allocate(kW, kH);
    FillFieldWorld(zero_mass, kW, kH);
    zero_mass.SetRadiationParam(5, 0.0f);
    int nan_mismatches = 0;
    for (const Line& l : lines) {
      const float klei =
          RadiationAbsorptionAlongLine(zero_mass, table, l.x0, l.y0, l.x1, l.y1);
      const float mine = ext::FieldAttenuationAlongLine(zero_mass, table, atten, f,
                                                        l.x0, l.y0, l.x1, l.y1);
      if (memcmp(&klei, &mine, sizeof(float)) != 0) ++nan_mismatches;
    }
    Check(nan_mismatches == 0,
          "and it still agrees with a radiation max mass of ZERO, where the absorption is a "
          "NaN that Klei's clamp turns into a fully opaque cell");
  }

  // ------------------------------------------------- oracle 2: the field IS the sun beam
  {
    constexpr int32_t kW = 21, kH = 15;
    ElementTable table = MakeFieldTable();
    World world;
    world.Allocate(kW, kH);
    FillFieldWorld(world, kW, kH);
    World::WorldOffset off;
    off.x = 0; off.y = 0; off.w = kW; off.h = kH;
    world.AddWorldOffset(off);

    std::string err;
    ext::ElementAttributeRegistry& attrs = table.MutableAttributes();
    const int32_t ai = attrs.Register("test.light_mirror", ext::kExtF32, 1, false, &err);
    for (int32_t i = 0; i < table.Count(); ++i) {
      const Element& el = table.At(static_cast<uint16_t>(i));
      uint32_t bits = 0;
      const float v = el.lightAbsorptionFactor;
      memcpy(&bits, &v, 4);
      attrs.Write(ai, el.id, 0, bits);
    }

    ext::Field f;
    f.property = 0;
    f.attribute = ai;
    f.law = ext::kAttenLightMass;
    f.combine = ext::kCombineExposure;
    f.decay_mode = ext::kDecayNone;
    f.floor_value = 0.0f;
    f.clamp_lo = 0.0f;
    f.clamp_hi = 1.0f;
    ext::FieldAttenuation atten;
    atten.Build(table, attrs, f);

    // The projection the sun beam reads, filled from the same cells the field walks. Without
    // this the two would be reading two different grids and the comparison would mean nothing.
    ProjectionBuffers projected;
    projected.Allocate(static_cast<size_t>(kW) * static_cast<size_t>(kH));
    for (int32_t c = 0; c < kW * kH; ++c) {
      const size_t p = world.Padded(static_cast<size_t>(c));
      projected.element[static_cast<size_t>(c)] = world.Phases()[p].element;
      projected.mass[static_cast<size_t>(c)] = world.Phases()[p].mass;
    }

    // Overhead, both diagonals within 45 degrees, and both low suns -- the row branch, the
    // column branch and the two sides each one can arrive from.
    const World::SunDirection suns[] = {
        {0.0f, 1.0f}, {0.4f, 1.0f}, {-0.4f, 1.0f}, {1.0f, 0.35f}, {-1.0f, 0.35f},
    };
    int beam_mismatches = 0, lit_cells = 0, dark_cells = 0;
    std::vector<float> klei_lanes, field_lanes;
    std::vector<uint8_t> beam(static_cast<size_t>(kW) * static_cast<size_t>(kH), 0);
    std::vector<float> values(world.PaddedCount(), 0.0f);
    const World::PaddedRect whole{1, 1, kW + 1, kH + 1};
    for (const World::SunDirection& sun : suns) {
      world.SetWorldSun(0, sun);
      ComputeSunBeam(world, table, projected, &klei_lanes, &beam);

      std::fill(values.begin(), values.end(), 0.0f);
      ext::FieldSource s;
      s.id = 1;
      s.kind = ext::kSourceDirectional;
      s.strength = 1.0f;
      s.target = 0;
      s.dir_x = sun.dir_x;
      s.dir_y = sun.dir_y;
      ext::StepFieldDirectional(world, table, atten, f, s, values.data(), whole, &field_lanes);

      for (int32_t c = 0; c < kW * kH; ++c) {
        const size_t p = world.Padded(static_cast<size_t>(c));
        // Klei's texture is a byte; the field's value is the float behind it. The comparison
        // is therefore the byte Klei writes against the byte the field's value would produce,
        // truncated exactly as `ComputeSunBeam` truncates it.
        const uint8_t mine = values[p] > 0.0f ? static_cast<uint8_t>(values[p] * 255.0f) : 0;
        if (mine != beam[static_cast<size_t>(c)]) {
          if (beam_mismatches < 4) {
            printf("    sun (%.2f,%.2f) cell %d: beam %u, field %u\n",
                   static_cast<double>(sun.dir_x), static_cast<double>(sun.dir_y), c,
                   beam[static_cast<size_t>(c)], mine);
          }
          ++beam_mismatches;
        }
        if (beam[static_cast<size_t>(c)] != 0) ++lit_cells; else ++dark_cells;
      }
    }
    Check(beam_mismatches == 0,
          "a field with the light law and the exposure combine IS ComputeSunBeam over five "
          "sun directions -- the row branch, the column branch, and both sides each arrives "
          "from");
    Check(lit_cells > 0 && dark_cells > 0,
          "and the world actually cast shadows: both lit and dark cells are present, so the "
          "agreement is not two functions both writing zero");
  }

  // ----------------------------------------------- invariant 1: writes stay in the region
  {
    constexpr int32_t kW = 21, kH = 15;
    ElementTable table = MakeFieldTable();
    World world;
    world.Allocate(kW, kH);
    FillFieldWorld(world, kW, kH);

    ext::Field f;
    f.property = 0;
    f.attribute = -1;
    f.law = ext::kAttenFlat;
    f.combine = ext::kCombineTransmission;
    f.clamp_lo = 0.0f;
    f.clamp_hi = 1e9f;
    ext::FieldAttenuation atten;
    atten.Build(table, table.Attributes(), f);

    // A region covering a quarter of the world, and a source at its centre whose radius
    // reaches well past every edge of it.
    const World::PaddedRect rect{3, 3, 11, 9};
    ext::FieldSource s;
    s.id = 1;
    s.kind = ext::kSourcePoint;
    s.strength = 100.0f;
    s.target = static_cast<int32_t>(6 * world.PaddedWidth() + 7);
    s.radius_x = 9;
    s.radius_y = 9;
    s.cone_angle = 360.0f;

    std::vector<float> values(world.PaddedCount(), 0.0f);
    ext::StepFieldPoint(world, table, atten, f, s, values.data(), rect);

    int outside = 0, inside = 0;
    for (int32_t y = 0; y < world.PaddedHeight(); ++y) {
      for (int32_t x = 0; x < world.PaddedWidth(); ++x) {
        const size_t p = static_cast<size_t>(y) * static_cast<size_t>(world.PaddedWidth()) +
                         static_cast<size_t>(x);
        if (values[p] == 0.0f) continue;
        const bool in = x >= rect.x0 && y >= rect.y0 && x < rect.x1 && y < rect.y1;
        if (in) ++inside; else ++outside;
      }
    }
    Check(outside == 0,
          "a point source whose radius reaches past every edge of its region writes NOTHING "
          "outside the region rect -- the invariant region-parallel stepping needs");
    Check(inside > 0, "and it did write inside it, so the arm is not passing on an empty run");

    // THE FAULT, PLANTED. The same loop with the clip removed, so that the check above is
    // shown to fail when the invariant is broken rather than merely to pass when it holds.
    std::vector<float> unclipped(world.PaddedCount(), 0.0f);
    const World::PaddedRect no_clip{0, 0, world.PaddedWidth(), world.PaddedHeight()};
    ext::StepFieldPoint(world, table, atten, f, s, unclipped.data(), no_clip);
    int fault_outside = 0;
    for (int32_t y = 0; y < world.PaddedHeight(); ++y) {
      for (int32_t x = 0; x < world.PaddedWidth(); ++x) {
        const size_t p = static_cast<size_t>(y) * static_cast<size_t>(world.PaddedWidth()) +
                         static_cast<size_t>(x);
        if (unclipped[p] == 0.0f) continue;
        if (!(x >= rect.x0 && y >= rect.y0 && x < rect.x1 && y < rect.y1)) ++fault_outside;
      }
    }
    Check(fault_outside > 0,
          "and the same source given the WHOLE world as its rect writes outside that region "
          "-- the check above has teeth");

    // `FieldAdd` is the one write path, and it refuses on its own rather than trusting the
    // loop that called it. A rule that forgot the clip entirely still cannot write out.
    std::vector<float> direct(world.PaddedCount(), 0.0f);
    ext::FieldAdd(direct.data(), rect, world.PaddedWidth(), f, rect.x0 - 1, rect.y0, 1.0f);
    ext::FieldAdd(direct.data(), rect, world.PaddedWidth(), f, rect.x1, rect.y0, 1.0f);
    ext::FieldAdd(direct.data(), rect, world.PaddedWidth(), f, rect.x0, rect.y1, 1.0f);
    bool untouched = true;
    for (float v : direct) { if (v != 0.0f) untouched = false; }
    ext::FieldAdd(direct.data(), rect, world.PaddedWidth(), f, rect.x0, rect.y0, 1.0f);
    Check(untouched &&
              direct[static_cast<size_t>(rect.y0) *
                     static_cast<size_t>(world.PaddedWidth()) +
                     static_cast<size_t>(rect.x0)] == 1.0f,
          "FieldAdd itself refuses three out-of-rect coordinates and accepts the corner -- "
          "the clip lives in the write path, not in each rule's loop");
  }

  // --------------------------------------- invariant 2: the shared LCG is never advanced
  {
    constexpr int32_t kW = 21, kH = 15;
    ElementTable table = MakeFieldTable();
    World world;
    world.Allocate(kW, kH);
    FillFieldWorld(world, kW, kH);
    World::WorldOffset off;
    off.x = 0; off.y = 0; off.w = kW; off.h = kH;
    world.AddWorldOffset(off);
    world.SetWorldSun(0, {0.3f, 1.0f});

    std::string err;
    ext::CellPropertyRegistry& props = world.ExtCells();
    // Registration closes at Allocate, so this world gets its property before it is sized --
    // which is the rule every extension property lives under, not a quirk of this test.
    World lcg;
    ext::CellPropertyRegistry& lcg_props = lcg.ExtCells();
    const int32_t pi = lcg_props.Register("test.field_lcg", ext::kExtF32, ext::kRehydrated, 1,
                                          0, false, &err);
    lcg.Allocate(kW, kH);
    FillFieldWorld(lcg, kW, kH);
    lcg.AddWorldOffset(off);
    lcg.SetWorldSun(0, {0.3f, 1.0f});
    (void)props;

    ext::FieldState state;
    ext::RegisterFieldMessage m = GoodFieldMessage(pi, -1);
    m.decayMode = ext::kDecayFactor;
    m.decayKeep = 0.5f;
    m.clampHi = 1e9f;
    const int32_t fi = state.registry.Register(lcg_props, table.Attributes(), m, &err);

    // One source of every kind, so that every walk in the file runs before the state is read.
    ext::FieldSource point;
    point.id = 1;
    point.kind = ext::kSourcePoint;
    point.strength = 10.0f;
    point.target = static_cast<int32_t>(7 * lcg.PaddedWidth() + 9);
    point.radius_x = 6;
    point.radius_y = 4;
    point.cone_angle = 360.0f;
    ext::FieldSource beam;
    beam.id = 2;
    beam.kind = ext::kSourceDirectional;
    beam.strength = 1.0f;
    beam.target = 0;
    beam.dir_x = 0.3f;
    beam.dir_y = 1.0f;
    ext::FieldSource elem;
    elem.id = 3;
    elem.kind = ext::kSourceElement;
    elem.strength = 0.01f;
    elem.target = 3;
    state.registry.SetSource(fi, point);
    state.registry.SetSource(fi, beam);
    state.registry.SetSource(fi, elem);

    const uint32_t seed = 0x1234ABCDu;
    lcg.SetRandomState(seed);
    for (size_t ri = 0; ri < lcg.RegionCount(); ++ri) {
      ext::StepFields(&lcg, table, &lcg_props, table.Attributes(), &state, ri);
    }
    Check(lcg.RandomState() == seed,
          "a field that stepped a point source, a directional sweep, an element source and a "
          "decay pass left the shared LCG exactly where it found it -- which is why a world "
          "with a field registered is still byte-identical to vanilla in diffsim");

    const float* stepped = lcg_props.MutableF32(pi);
    int written = 0;
    for (size_t i = 0; i < lcg.PaddedCount(); ++i) { if (stepped[i] != 0.0f) ++written; }
    Check(written > 0, "and it did step: the field is not empty, so the LCG arm is not "
                       "passing because nothing ran");

    // THE FAULT, PLANTED: one draw from the stream this phase is forbidden to touch, so the
    // check above is shown to be capable of failing.
    const uint32_t before = lcg.RandomState();
    (void)lcg.NextRandomState();
    Check(lcg.RandomState() != before,
          "and a single NextRandomState() call DOES move it -- the check above has teeth");
  }

  // ------------------------------------- the two parameters are load-bearing, not decoration
  {
    constexpr int32_t kW = 13, kH = 9;
    ElementTable table = MakeFieldTable();
    World world;
    world.Allocate(kW, kH);
    FillFieldWorld(world, kW, kH);

    std::string err;
    ext::ElementAttributeRegistry& attrs = table.MutableAttributes();
    const int32_t ai = attrs.Register("test.both_laws", ext::kExtF32, 1, false, &err);
    for (int32_t i = 0; i < table.Count(); ++i) {
      const Element& el = table.At(static_cast<uint16_t>(i));
      uint32_t bits = 0;
      const float v = el.radiationAbsorptionFactor;
      memcpy(&bits, &v, 4);
      attrs.Write(ai, el.id, 0, bits);
    }

    ext::Field t_field;
    t_field.property = 0;
    t_field.attribute = ai;
    t_field.law = ext::kAttenFlat;
    t_field.combine = ext::kCombineTransmission;
    ext::Field e_field = t_field;
    e_field.combine = ext::kCombineExposure;
    ext::FieldAttenuation atten;
    atten.Build(table, attrs, t_field);

    int differing = 0;
    for (int32_t y = 1; y <= kH; ++y) {
      const float a = ext::FieldAttenuationAlongLine(world, table, atten, t_field, 1, y, kW, y);
      const float b = ext::FieldAttenuationAlongLine(world, table, atten, e_field, 1, y, kW, y);
      if (memcmp(&a, &b, sizeof(float)) != 0) ++differing;
    }
    Check(differing > 0,
          "transmission and exposure are NOT the same walk with a different name: the same "
          "line through the same world gives different carriers");

    // The same for the laws: a flat law and the radiation law over one attribute disagree,
    // because the second mixes the cell's mass in.
    ext::Field r_field = t_field;
    r_field.law = ext::kAttenRadiationMass;
    world.SetRadiationParam(5, 800.0f);
    int law_differing = 0;
    for (int32_t y = 1; y <= kH; ++y) {
      const float a = ext::FieldAttenuationAlongLine(world, table, atten, t_field, 1, y, kW, y);
      const float b = ext::FieldAttenuationAlongLine(world, table, atten, r_field, 1, y, kW, y);
      if (memcmp(&a, &b, sizeof(float)) != 0) ++law_differing;
    }
    Check(law_differing > 0,
          "and the flat law and the radiation law disagree over the same attribute -- the "
          "law is the mass mixing, not a label");

    // Decay applied twice is not decay applied once. The arm exists because `StepFields`
    // runs the decay pass once per field per region, and a field whose regions overlapped
    // would decay a cell twice in one substep -- which is the failure a region rework would
    // introduce and nothing else in this file would see.
    ext::Field d_field = t_field;
    d_field.decay_mode = ext::kDecayFactor;
    d_field.decay_keep = 0.5f;
    d_field.clamp_hi = 1e9f;
    const World::PaddedRect rect{1, 1, kW + 1, kH + 1};
    std::vector<float> once(world.PaddedCount(), 4.0f);
    std::vector<float> twice(world.PaddedCount(), 4.0f);
    ext::StepFieldDecay(world, d_field, once.data(), rect);
    ext::StepFieldDecay(world, d_field, twice.data(), rect);
    ext::StepFieldDecay(world, d_field, twice.data(), rect);
    const size_t probe = static_cast<size_t>(world.PaddedWidth()) + 1;
    Check(once[probe] == 2.0f && twice[probe] == 1.0f,
          "decay applied twice is not decay applied once -- a region rework that stepped a "
          "cell in two regions would halve it twice, and this is what would say so");
  }

  // -------------------------------------------------------------- an idle field does nothing
  {
    constexpr int32_t kW = 13, kH = 9;
    ElementTable table = MakeFieldTable();
    std::string err;
    World world;
    ext::CellPropertyRegistry& props = world.ExtCells();
    const int32_t pi = props.Register("test.field_idle", ext::kExtF32, ext::kRehydrated, 1, 0,
                                      false, &err);
    world.Allocate(kW, kH);
    FillFieldWorld(world, kW, kH);

    ext::FieldState state;
    const int32_t fi = state.registry.Register(props, table.Attributes(),
                                               GoodFieldMessage(pi, -1), &err);
    Check(fi == 0 && state.registry.At(fi)->Idle(),
          "a field with no decay and no source reports itself idle");

    float* values = props.MutableF32(pi);
    for (size_t i = 0; i < world.PaddedCount(); ++i) {
      values[i] = static_cast<float>(i % 7) * 0.25f;
    }
    std::vector<float> before(values, values + world.PaddedCount());
    for (size_t ri = 0; ri < world.RegionCount(); ++ri) {
      ext::StepFields(&world, table, &props, table.Attributes(), &state, ri);
    }
    Check(memcmp(before.data(), values, before.size() * sizeof(float)) == 0,
          "and stepping it changes not one byte: an idle field still HOLDS its values and a "
          "mod can still read and write them -- it simply is not swept");
  }
}

}  // namespace

// Physical latent heats: the planetary
// accumulator's per-transition energy, one arm per branch, against hand arithmetic.
//
// `LatentEnergyOfTransition` is handed the element the cell WAS and reads the one it is NOW, so
// each arm writes the "now" element into the cell and passes the "was" -- no `TransitionCell`,
// because what is under test is the billing, not the threshold. The values are STATED, not read
// back out of the table: what matters is that the sim multiplies by the number it was given and
// adds the right two, which an oracle re-reading the attribute could not tell.
// =======================================================================================
// ext::kSetMultiDiseasePolicy -- a cell that holds more than one disease.
// =======================================================================================
//
// `diffsim` cannot test this and that is not a gap in it: diffsim's oracle is Klei's own DLL,
// and Klei has no answer for "what do two diseases in one cell do" because Klei cannot
// represent the question. So the arms below are explicit expected values, and the ONE arm
// that does have a Klei answer -- degeneracy -- is checked here as mine-against-mine and in
// `diffsim` as mine-against-Klei, which are different claims and both are needed.

// `MakeDiseaseBlob` lives in disease_blob.h: vftest loads the same table into the DLL.

// A world of one gas, one region, every cell the same. `Allocate` gives a single default
// region covering the interior, which is what the sweeps iterate.
void BuildDiseaseWorld(World& w, const ElementTable& table, int32_t width, int32_t height) {
  w.Allocate(width, height);
  for (int32_t c = 0; c < width * height; ++c) {
    const size_t p = w.Padded(static_cast<size_t>(c));
    w.Phase(p).element = 1;  // the gas row of MakeFieldTable
    w.Phase(p).mass = 1.0f;
    w.Phase(p).temperature = 293.0f;
  }
  (void)table;
}

// One substep of the pair sweep, snapshot included. The snapshot is refreshed here rather
// than inside the kernel because that is where `StepPhysics` does it, and a test that took
// its own shortcut would not be testing the thing that ships.
void StepDiseaseOnce(World& w, const ElementTable& elements, const DiseaseTable& diseases) {
  // Once a "frame", before the region loop, which is where `SimData::UpdateData` puts it and
  // the only position from which the empty-slot gate can be exercised at all: the latch is
  // cleared by this and set by any write, so a harness that never called it would leave the
  // gate permanently shut and test nothing.
  w.RefreshDiseaseSlotsUsed();
  for (size_t ri = 0; ri < w.RegionCount(); ++ri) {
    const World::PaddedRect& r = w.PaddedRegion(ri);
    RefreshDiseaseSnapshot(DiseaseSweepStart(), w, ri, w.PaddedWidth(), w.PaddedHeight(),
                           r.x0, r.y0, r.x1, r.y1);
    RefreshDiseaseSlotSnapshot(DiseaseSweepStartSlots(), w, ri, w.PaddedWidth(),
                               w.PaddedHeight(), r.x0, r.y0, r.x1, r.y1);
    StepDiseaseDiffusion(&w, elements, diseases, ri);
  }
}

// Total germs of one disease over the whole grid, across every slot.
int64_t TotalGerms(const World& w, uint8_t idx) {
  int64_t total = 0;
  for (size_t p = 0; p < w.PaddedCount(); ++p) {
    for (int s = 0; s < w.DiseaseSlotCount(); ++s) {
      if (SlotIdx(w, p, s) == idx) total += SlotCount(w, p, s);
    }
  }
  return total;
}

// How many diseases a cell holds.
int CellDiseaseCount(const World& w, size_t p) {
  int n = 0;
  for (int s = 0; s < w.DiseaseSlotCount(); ++s) {
    if (SlotIdx(w, p, s) != 0xFF) ++n;
  }
  return n;
}

// ===================================================================================
// Odour (sim/payload_mix.h): odour, a
// gas-carried amount that mixes between any two gases, decays per channel and is scrubbed off
// any cell that stops carrying gas. White-box on the primitives and the kernel; vftest drives
// the same thing through the DLL with real elements.
//
// The table has TWO gases, which `MakeFieldTable` does not: "mixes between any two gases" is
// the one rule where the gas half deliberately differs from the liquid half's same-element gate,
// so an arm that could only ever put one gas next to itself would test the liquid rule twice.
ElementTable MakeOdourTable() {
  std::vector<Element> els(5);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0; els[0].state = kStateVacuum;
  els[1].id = 1; els[1].state = kStateGas;    els[1].maxMass = 2.0f;
  els[2].id = 2; els[2].state = kStateGas;    els[2].maxMass = 2.0f;
  // Real-ish gases for the arm that runs the vanilla movers: oxygen's and carbon dioxide's molar
  // masses, so the two differ in density and the displacement sweep has something to decide.
  els[1].molarMass = 32.0f; els[1].specificHeatCapacity = 1.005f;
  els[2].molarMass = 44.0f; els[2].specificHeatCapacity = 0.846f;
  // And a pressure-sweep rate: `StepGasPressure` moves `flow * (mc - mn)` a pair, so a gas with
  // the zero this memset leaves never moves at all -- which is how the first run of the
  // concentration arm passed with the pressure hook deleted. 0.12 is of vanilla's order.
  els[1].flow = 0.12f;
  els[2].flow = 0.12f;
  els[3].id = 3; els[3].state = kStateLiquid; els[3].maxMass = 1000.0f;
  els[4].id = 4; els[4].state = kStateSolid;
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic odour ElementTable failed to load\n");
    ++g_fail_count;
  }
  return table;
}

void TestOdour() {
  printf("\n=== odour: odour rides gas, mixes, decays, and leaves with it ===\n");
  constexpr uint16_t kGasA = 1, kGasB = 2, kLiquid = 3, kSolid = 4, kVac = 0;
  const ElementTable elements = MakeOdourTable();
  constexpr int32_t kW = 8, kH = 6;

  // Every cell gas A at 1 kg, so each arm writes only the cells it is about.
  auto build = [&](World& w) {
    w.Allocate(kW, kH);
    for (int32_t c = 0; c < kW * kH; ++c) {
      PhaseEntry& e = w.Phase(w.Padded(static_cast<size_t>(c)));
      e.element = kGasA;
      e.mass = 1.0f;
      e.temperature = 293.0f;
    }
  };
  auto cell = [&](const World& w, int32_t x, int32_t y) {
    return w.Padded(static_cast<size_t>(y * kW + x));
  };
  auto put = [&](World& w, size_t c, int32_t lane, float v) {
    uint32_t bits = 0;
    memcpy(&bits, &v, sizeof(bits));
    return w.ExtCells().Write(w.OdourProperty(), c, lane, bits);
  };
  auto get = [&](const World& w, size_t c, int32_t lane) {
    return w.ExtCells().F32(w.OdourProperty())[c * ext::kOdourLanes + static_cast<size_t>(lane)];
  };
  auto total = [&](const World& w, int32_t lane) {
    double t = 0.0;
    for (int32_t c = 0; c < kW * kH; ++c) t += get(w, w.Padded(static_cast<size_t>(c)), lane);
    return t;
  };
  auto step = [&](World& w) {
    w.RecountGasPayload();
    for (size_t ri = 0; ri < w.RegionCount(); ++ri) StepPayloadMixing(&w, elements, ri);
  };
  // Decay off on every lane, so an arm about mixing or moving reads a conserved total.
  auto no_decay = [&](World& w) {
    w.ExtCells().SetDecay(w.OdourProperty(), ext::kPayloadDecayAllComponents, 0.0f, 0.0f);
    w.RefreshLiquidPayload();
  };

  // ---------------------------------------------------------------- registration
  {
    World w;
    build(w);
    const int32_t op = w.OdourProperty();
    const ext::CellPropertyRegistry::Property* p = w.ExtCells().At(op);
    Check(op >= 0 && p != nullptr && p->name == ext::kOdourProperty,
          "odour/registered: the sim registers sim.odour itself");
    Check(p != nullptr && p->arity == ext::kOdourLanes && p->type == ext::kExtF32 &&
              p->persist == ext::kSaved,
          "odour/registered: f32, three channels, saved");
    Check(p != nullptr && p->follows_gas_mass && !p->follows_liquid_mass,
          "odour/registered: carried by gas and not by liquid");
    Check(p != nullptr && p->mix_share == ext::kPayloadMixingDefaultShare,
          "odour/registered: mixing at the house share from the start");
    Check(p != nullptr && p->decay_half_life[ext::kOdourFunk] == ext::kOdourDefaultHalfLifeFunk &&
              p->decay_half_life[ext::kOdourStink] == ext::kOdourDefaultHalfLifeStink &&
              p->decay_half_life[ext::kOdourRot] == ext::kOdourDefaultHalfLifeRot &&
              p->decay_floor == ext::kOdourDefaultFloor,
          "odour/registered: each channel with its own default half-life, and the floor");
    Check(p != nullptr && op > w.DissolvedMassProperty(),
          "odour/registered: after sim.dissolved_mass, so every earlier blob order holds");
    bool in_gas = false, in_liquid = false;
    for (const World::PayloadProperty& q : w.GasPayloadProperties()) in_gas |= q.idx == op;
    for (const World::PayloadProperty& q : w.PayloadProperties()) in_liquid |= q.idx == op;
    Check(in_gas && !in_liquid,
          "odour/registered: hoisted into the gas list and not the liquid one");
    Check(!w.GasPayloadActive(),
          "odour/gate: a world that smells of nothing does not open the gas gate");
    put(w, cell(w, 3, 3), ext::kOdourFunk, 1.0f);
    Check(w.GasPayloadActive(), "odour/gate: one write opens it");
  }

  // ---------------------------------------------------------------- the movers
  {
    World w;
    build(w);
    const size_t a = cell(w, 2, 2), b = cell(w, 3, 2);
    put(w, a, ext::kOdourFunk, 8.0f);
    put(w, a, ext::kOdourRot, 4.0f);
    w.GasPayloadMove(a, b, 0.25f);
    Check(get(w, b, ext::kOdourFunk) == 2.0f && get(w, a, ext::kOdourFunk) == 6.0f &&
              get(w, b, ext::kOdourRot) == 1.0f && get(w, a, ext::kOdourRot) == 3.0f,
          "odour/move: a quarter of the gas carries a quarter of every channel");
    w.GasPayloadMove(a, b, 1.0f);
    Check(get(w, a, ext::kOdourFunk) == 0.0f && get(w, a, ext::kOdourRot) == 0.0f &&
              get(w, b, ext::kOdourFunk) == 8.0f && get(w, b, ext::kOdourRot) == 4.0f,
          "odour/move: all of the gas carries all of it, with no residue left behind");
    const size_t c = cell(w, 5, 4);
    put(w, c, ext::kOdourStink, 7.0f);
    SwapCells(&w, b, c);
    Check(get(w, c, ext::kOdourFunk) == 8.0f && get(w, b, ext::kOdourStink) == 7.0f &&
              get(w, b, ext::kOdourFunk) == 0.0f,
          "odour/swap: SwapCells, the funnel every density swap goes through, swaps it");
    ClearCell(&w, elements, c);
    Check(get(w, c, ext::kOdourFunk) == 0.0f && get(w, c, ext::kOdourRot) == 0.0f,
          "odour/clear: a cleared cell keeps none, so a refill cannot inherit the old smell");
  }
  {
    // `DisplaceGas`: a cell's whole gas shoved into a neighbour takes its odour whole.
    World w;
    build(w);
    const size_t dst = cell(w, 3, 3);
    for (int32_t y = 0; y < kH; ++y) {
      for (int32_t x = 0; x < kW; ++x) {
        const size_t c = cell(w, x, y);
        if (c == dst) continue;
        w.Phase(c).element = kSolid;
        w.Phase(c).mass = 100.0f;
      }
    }
    const size_t up = cell(w, 3, 4);
    w.Phase(up).element = kVac;
    w.Phase(up).mass = 0.0f;
    put(w, dst, ext::kOdourStink, 5.0f);
    const bool moved = DisplaceGas(&w, elements, dst, 0, nullptr, false);
    Check(moved && get(w, up, ext::kOdourStink) == 5.0f && get(w, dst, ext::kOdourStink) == 0.0f,
          "odour/displace: gas shoved aside whole carries its odour whole");
  }

  // ---------------------------------------------------------------- every hook, held to account
  //
  // THE CONCENTRATION INVARIANT. Give every gas cell odour in exact proportion to its mass. A
  // mover that carries its share of odour with its share of gas keeps every cell on that same
  // ratio -- a fraction leaves with the same fraction, a swap swaps both, a whole-cell merge of
  // two cells on one ratio stays on it -- so after any amount of vanilla gas movement every
  // cell still reads k per kilogram. A mover whose hook is MISSING leaves the gas it moved
  // odourless, and the cell it filled reads below k. Unlike vftest's black-box draught, this
  // cannot be satisfied by some other mover doing the work, because each cell is checked.
  // Mixing and decay are off, so the only things that can move odour are the hooks.
  {
    std::vector<uint8_t> dblob = MakeDiseaseBlob({1.0f}, 5);
    DiseaseTable diseases;
    Check(diseases.Load(dblob.data(), dblob.size()), "odour/concentration: disease table loads");
    World w;
    build(w);
    no_decay(w);
    w.ExtCells().SetMixShare(w.OdourProperty(), 0.0f);
    w.RefreshLiquidPayload();
    const float kLane[ext::kOdourLanes] = {10.0f, 20.0f, 5.0f};
    std::vector<float> before(static_cast<size_t>(kW * kH));
    for (int32_t y = 0; y < kH; ++y) {
      for (int32_t x = 0; x < kW; ++x) {
        const size_t c = cell(w, x, y);
        PhaseEntry& e = w.Phase(c);
        // Unequal masses everywhere and a heavier gas on the right, so the pressure sweep and
        // the displacement sweep both have work; two vacuum cells for gas to rush into.
        e.element = x >= kW / 2 ? kGasB : kGasA;
        e.mass = 0.2f + 0.25f * static_cast<float>((x * 7 + y * 3) % 8);
        if ((x == 6 && y == 1) || (x == 2 && y == 4)) {
          e.element = kVac;
          e.mass = 0.0f;
          e.temperature = 0.0f;
        }
        for (int32_t lane = 0; lane < ext::kOdourLanes; ++lane) {
          if (e.mass > 0.0f) put(w, c, lane, kLane[lane] * e.mass);
        }
        before[static_cast<size_t>(y * kW + x)] = e.mass;
      }
    }
    int32_t hdir = 1;
    for (int s = 0; s < 20; ++s) {
      hdir = -hdir;
      for (size_t ri = 0; ri < w.RegionCount(); ++ri) {
        StepGasPressure(&w, elements, diseases, hdir, ri);
        StepGasDisplacement(&w, elements, hdir, ri);
      }
    }
    int32_t moved = 0, off_ratio = 0, stranded = 0;
    for (int32_t y = 0; y < kH; ++y) {
      for (int32_t x = 0; x < kW; ++x) {
        const size_t c = cell(w, x, y);
        const float m = GasCarrierMass(w, elements, c);
        if (std::fabs(w.Phase(c).mass - before[static_cast<size_t>(y * kW + x)]) > 1e-6f) ++moved;
        for (int32_t lane = 0; lane < ext::kOdourLanes; ++lane) {
          const float v = get(w, c, lane);
          if (!(m > 0.0f)) {
            if (v != 0.0f) ++stranded;
            continue;
          }
          const float want = kLane[lane] * m;
          if (std::fabs(v - want) > 1e-4f * (want > 1.0f ? want : 1.0f)) ++off_ratio;
        }
      }
    }
    printf("  concentration invariant: %d cells' gas moved, %d cell-channels off ratio, %d stranded\n",
           moved, off_ratio, stranded);
    Check(moved > kW,
          "odour/concentration: the vanilla gas movers really moved gas here (not a vacuous pass)");
    Check(off_ratio == 0,
          "odour/concentration: after 20 substeps of pressure and displacement every gas cell "
          "still holds odour in proportion to its gas -- no mover left its share behind");
    Check(stranded == 0,
          "odour/concentration: and no cell without gas holds any");
  }

  // ---------------------------------------------------------------- the kernel: mixing
  {
    // Two DIFFERENT gases, equal mass: the pair closes the house share of its gap in a substep.
    World w;
    build(w);
    no_decay(w);
    const size_t a = cell(w, 3, 2), b = cell(w, 4, 2);
    w.Phase(b).element = kGasB;
    put(w, a, ext::kOdourFunk, 16.0f);
    const double before = total(w, ext::kOdourFunk);
    step(w);
    Check(get(w, b, ext::kOdourFunk) > 0.0f,
          "odour/mix: it crosses from one gas into a different one");
    Check(std::fabs(total(w, ext::kOdourFunk) - before) < 1e-4,
          "odour/mix: and mixing creates and destroys none of it");
  }
  {
    // Equal amount per kilogram across unequal masses is already mixed: nothing moves.
    World w;
    build(w);
    no_decay(w);
    const size_t a = cell(w, 3, 2), b = cell(w, 4, 2);
    for (int32_t y = 0; y < kH; ++y) {
      for (int32_t x = 0; x < kW; ++x) {
        const size_t c = cell(w, x, y);
        if (c == a || c == b) continue;
        w.Phase(c).element = kSolid;
        w.Phase(c).mass = 100.0f;
      }
    }
    w.Phase(a).mass = 2.0f;
    w.Phase(b).mass = 0.5f;
    put(w, a, ext::kOdourRot, 8.0f);
    put(w, b, ext::kOdourRot, 2.0f);
    step(w);
    Check(get(w, a, ext::kOdourRot) == 8.0f && get(w, b, ext::kOdourRot) == 2.0f,
          "odour/mix: four units a kilogram on both sides is mixed, whatever the masses");
  }
  {
    // THE PHASE GATE: gas beside liquid and beside rock, and odour stays in the gas.
    World w;
    build(w);
    no_decay(w);
    const size_t g = cell(w, 3, 3), liq = cell(w, 4, 3), rock = cell(w, 3, 4);
    w.Phase(liq).element = kLiquid;
    w.Phase(liq).mass = 500.0f;
    w.Phase(rock).element = kSolid;
    w.Phase(rock).mass = 100.0f;
    put(w, g, ext::kOdourStink, 9.0f);
    step(w);
    Check(get(w, liq, ext::kOdourStink) == 0.0f && get(w, rock, ext::kOdourStink) == 0.0f,
          "odour/gate: it does not seep into water or rock");
  }
  {
    // THE PROMOTED ROOM. The vanilla grid reads vacuum; the species slots hold the gas. A scrub
    // that believed the vanilla grid would erase odour exactly where duplicants live.
    World w;
    build(w);
    no_decay(w);
    const size_t a = cell(w, 3, 3), b = cell(w, 4, 3);
    // Walled in, so the pair's two cells are the whole room and their sum is the whole amount.
    for (int32_t y = 0; y < kH; ++y) {
      for (int32_t x = 0; x < kW; ++x) {
        w.Phase(cell(w, x, y)).element = kSolid;
        w.Phase(cell(w, x, y)).mass = 100.0f;
      }
    }
    for (const size_t c : {a, b}) {
      w.Phase(c).element = kVac;
      w.Phase(c).mass = 0.0f;
      w.MutableGasOccupiedMask(c) = 1;
      w.MutableGasSpecies(c, 0) = kGasA;
      w.MutableGasMass(c, 0) = 1.0f;
    }
    Check(GasCarrierMass(w, elements, a) == 1.0f,
          "odour/promoted: a promoted cell's species slots are its carrier mass");
    put(w, a, ext::kOdourFunk, 10.0f);
    step(w);
    Check(get(w, a, ext::kOdourFunk) > 0.0f && get(w, b, ext::kOdourFunk) > 0.0f &&
              std::fabs(get(w, a, ext::kOdourFunk) + get(w, b, ext::kOdourFunk) - 10.0f) < 1e-5f,
          "odour/promoted: it survives the scrub there and mixes between the room's cells");
  }

  // ---------------------------------------------------------------- the kernel: decay, scrub
  {
    World w;
    build(w);
    // Mixing off, so each cell's value is its own decay and nothing else.
    w.ExtCells().SetMixShare(w.OdourProperty(), 0.0f);
    w.RefreshLiquidPayload();
    const size_t c = cell(w, 3, 3);
    put(w, c, ext::kOdourFunk, 100.0f);
    put(w, c, ext::kOdourStink, 100.0f);
    put(w, c, ext::kOdourRot, 100.0f);
    step(w);
    Check(get(w, c, ext::kOdourFunk) ==
                  100.0f * std::exp2(-g_tunables.substep_seconds / ext::kOdourDefaultHalfLifeFunk) &&
              get(w, c, ext::kOdourStink) ==
                  100.0f * std::exp2(-g_tunables.substep_seconds / ext::kOdourDefaultHalfLifeStink) &&
              get(w, c, ext::kOdourRot) ==
                  100.0f * std::exp2(-g_tunables.substep_seconds / ext::kOdourDefaultHalfLifeRot),
          "odour/decay: one substep multiplies each channel by its own half-life's factor");
    Check(get(w, c, ext::kOdourFunk) < get(w, c, ext::kOdourStink) &&
              get(w, c, ext::kOdourStink) < get(w, c, ext::kOdourRot),
          "odour/decay: funk fades fastest and rot slowest");
    // One half-life of funk is 600 substeps: the value halves, to float precision.
    World h;
    build(h);
    h.ExtCells().SetMixShare(h.OdourProperty(), 0.0f);
    h.RefreshLiquidPayload();
    put(h, c, ext::kOdourFunk, 64.0f);
    const int n = static_cast<int>(ext::kOdourDefaultHalfLifeFunk / g_tunables.substep_seconds + 0.5f);
    for (int i = 0; i < n; ++i) step(h);
    Check(std::fabs(get(h, c, ext::kOdourFunk) - 32.0f) < 0.01f,
          "odour/decay: after one funk half-life of substeps, half is left");
  }
  {
    World w;
    build(w);
    w.ExtCells().SetMixShare(w.OdourProperty(), 0.0f);
    w.RefreshLiquidPayload();
    const size_t c = cell(w, 3, 3);
    // Rot's factor is 2^(-0.2/600) = 0.99977, so 1.0001 of the floor lands just under it.
    put(w, c, ext::kOdourRot, ext::kOdourDefaultFloor * 1.0001f);
    step(w);
    Check(get(w, c, ext::kOdourRot) == 0.0f,
          "odour/floor: a channel that decays below the floor reads exactly zero");
    w.RecountGasPayload();
    Check(!w.GasPayloadActive(),
          "odour/gate: and once nothing is left the frame's recount shuts the gate again");
  }
  {
    World w;
    build(w);
    const size_t live = cell(w, 1, 1), rock = cell(w, 3, 3), vac = cell(w, 5, 3);
    w.Phase(rock).element = kSolid;
    w.Phase(rock).mass = 100.0f;
    w.Phase(vac).element = kVac;
    w.Phase(vac).mass = 0.0f;
    put(w, live, ext::kOdourFunk, 50.0f);
    put(w, rock, ext::kOdourFunk, 5.0f);
    put(w, vac, ext::kOdourRot, 5.0f);
    step(w);
    Check(get(w, rock, ext::kOdourFunk) == 0.0f && get(w, vac, ext::kOdourRot) == 0.0f,
          "odour/scrub: a cell that stopped carrying gas -- rock, vacuum -- is scrubbed");
    w.RecountGasPayload();
    Check(w.GasPayloadActive(),
          "odour/gate: while any is left anywhere, the recount leaves the gate open");
  }

  // ---------------------------------------------------------------- the registry's refusals
  {
    World w;
    build(w);
    ext::CellPropertyRegistry& reg = w.ExtCells();
    const int32_t op = w.OdourProperty();
    Check(!reg.SetDecay(op, ext::kOdourLanes, 10.0f, 0.0f) &&
              !reg.SetDecay(op, -2, 10.0f, 0.0f),
          "odour/decay-refused: a component outside the arity");
    Check(!reg.SetDecay(op, 0, std::numeric_limits<float>::quiet_NaN(), 0.0f) &&
              !reg.SetDecay(op, 0, 10.0f, std::numeric_limits<float>::infinity()),
          "odour/decay-refused: a non-finite half-life or floor");
    Check(!reg.SetDecay(w.DissolvedMassProperty(), 0, 10.0f, 0.0f),
          "odour/decay-refused: a liquid-carried property, whose ledger decay would unbalance");
    Check(reg.SetFollowsLiquidMass(op, true) && !reg.At(op)->follows_gas_mass &&
              reg.At(op)->decay_half_life[ext::kOdourRot] == 0.0f && reg.At(op)->decay_floor == 0.0f,
          "odour/transport: moving it to liquid clears the gas carry AND its decay");
    Check(reg.SetFollowsGasMass(op, true) && !reg.At(op)->follows_liquid_mass,
          "odour/transport: and back to gas clears the liquid carry");
    Check(reg.SetDecay(op, ext::kPayloadDecayAllComponents, 30.0f, 0.5f) &&
              reg.At(op)->decay_half_life[0] == 30.0f && reg.At(op)->decay_half_life[2] == 30.0f &&
              reg.At(op)->decay_floor == 0.5f,
          "odour/decay: all components at once, with the floor");
  }
}

// Smoke (sim/payload_mix.h): particulate, a CONSERVED
// gas-carried amount that moves and mixes as odour does but never vanishes -- it settles into the
// static deposit, and falls out into it wherever its gas is gone. White-box on the primitives and
// the kernel, on the odour table (two gases, a liquid, a solid). Every arm that is about
// conservation sums particulate AND deposit over the grid, because that sum is the claim.
void TestParticulate() {
  printf("\n=== smoke: particulate rides gas conserved, settles into the deposit ===\n");
  constexpr uint16_t kGasA = 1, kGasB = 2, kLiquid = 3, kSolid = 4, kVac = 0;
  const ElementTable elements = MakeOdourTable();
  constexpr int32_t kW = 8, kH = 6;
  constexpr int32_t kL = ext::kParticulateLanes;

  auto build = [&](World& w) {
    w.Allocate(kW, kH);
    for (int32_t c = 0; c < kW * kH; ++c) {
      PhaseEntry& e = w.Phase(w.Padded(static_cast<size_t>(c)));
      e.element = kGasA;
      e.mass = 1.0f;
      e.temperature = 293.0f;
    }
  };
  auto cell = [&](const World& w, int32_t x, int32_t y) {
    return w.Padded(static_cast<size_t>(y * kW + x));
  };
  auto put = [&](World& w, size_t c, int32_t lane, float v) {
    uint32_t bits = 0;
    memcpy(&bits, &v, sizeof(bits));
    return w.ExtCells().Write(w.ParticulateProperty(), c, lane, bits);
  };
  auto get = [&](const World& w, size_t c, int32_t lane) {
    return w.ExtCells().F32(w.ParticulateProperty())[c * kL + static_cast<size_t>(lane)];
  };
  auto dep = [&](const World& w, size_t c, int32_t lane) {
    return w.ExtCells().F32(w.DepositProperty())[c * kL + static_cast<size_t>(lane)];
  };
  // Over the whole padded array, not the interior: an amount that leaked into the padding would
  // still be "conserved" by an interior sum that missed it, and that is not the claim.
  auto sum_of = [&](const World& w, int32_t prop) {
    double t = 0.0;
    const float* f = w.ExtCells().F32(prop);
    for (size_t i = 0; i < w.ExtCells().Cells() * static_cast<size_t>(kL); ++i) t += f[i];
    return t;
  };
  auto grand = [&](const World& w) {
    return sum_of(w, w.ParticulateProperty()) + sum_of(w, w.DepositProperty());
  };
  auto step = [&](World& w) {
    w.RecountGasPayload();
    for (size_t ri = 0; ri < w.RegionCount(); ++ri) StepPayloadMixing(&w, elements, ri);
  };
  // Settling off (target cleared), so an arm about the movers reads the gas lanes alone.
  auto no_settle = [&](World& w) {
    w.ExtCells().SetSettle(w.ParticulateProperty(), ext::kPayloadDecayAllComponents, 0.0f, 1.0f,
                           -1);
    w.RefreshLiquidPayload();
  };
  const float dt = g_tunables.substep_seconds;

  // ---------------------------------------------------------------- registration
  {
    World w;
    build(w);
    const int32_t pp = w.ParticulateProperty(), dp = w.DepositProperty();
    const ext::CellPropertyRegistry::Property* p = w.ExtCells().At(pp);
    const ext::CellPropertyRegistry::Property* d = w.ExtCells().At(dp);
    Check(p != nullptr && p->name == ext::kParticulateProperty && d != nullptr &&
              d->name == ext::kDepositProperty,
          "particulate/registered: the sim registers sim.particulate and sim.deposit itself");
    Check(p != nullptr && d != nullptr && p->arity == kL && d->arity == kL &&
              p->type == ext::kExtF32 && d->type == ext::kExtF32 && p->persist == ext::kSaved &&
              d->persist == ext::kSaved,
          "particulate/registered: both f32, four lanes, saved");
    Check(p != nullptr && p->follows_gas_mass && p->conserved_gas && !p->follows_liquid_mass,
          "particulate/registered: carried by gas, CONSERVED");
    Check(d != nullptr && !d->follows_gas_mass && !d->follows_liquid_mass,
          "particulate/registered: the deposit is static on its cell");
    Check(p != nullptr && p->mix_share == ext::kPayloadMixingDefaultShare &&
              p->settle_target == dp &&
              p->settle_half_life[ext::kParticulateSoot] == ext::kParticulateDefaultHalfLifeSoot &&
              p->settle_half_life[ext::kParticulateAsh] == ext::kParticulateDefaultHalfLifeAsh &&
              p->settle_half_life[ext::kParticulateDust] == ext::kParticulateDefaultHalfLifeDust &&
              p->settle_half_life[ext::kParticulateSpare] == 0.0f &&
              p->settle_surface_multiplier == ext::kParticulateDefaultSurfaceMultiplier,
          "particulate/registered: house mixing, settling into sim.deposit at the placeholder rates, "
          "spare lane off");
    Check(dp > w.OdourProperty() && pp > dp,
          "particulate/registered: after sim.odour, so every earlier blob order holds");
    Check(!w.GasPayloadActive(), "particulate/gate: a world that burns nothing keeps the gate shut");
    put(w, cell(w, 3, 3), ext::kParticulateSoot, 1.0f);
    Check(w.GasPayloadActive(), "particulate/gate: one write opens it");
  }

  // ---------------------------------------------------------------- the messages' rules
  {
    World w;
    build(w);
    ext::CellPropertyRegistry& reg = w.ExtCells();
    const int32_t pp = w.ParticulateProperty(), dp = w.DepositProperty();
    Check(!reg.SetDecay(pp, ext::kPayloadDecayAllComponents, 60.0f, 0.0f),
          "particulate/rules: decay is refused for a conserved amount");
    Check(!reg.SetSettle(w.OdourProperty(), 0, 60.0f, 1.0f, -1),
          "particulate/rules: settle is refused for an unconserved gas amount (odour)");
    Check(!reg.SetSettle(pp, kL, 60.0f, 1.0f, dp) && !reg.SetSettle(pp, -2, 60.0f, 1.0f, dp),
          "particulate/rules: settle is refused for a component outside the arity");
    Check(!reg.SetSettle(pp, 0, std::nanf(""), 1.0f, dp) &&
              !reg.SetSettle(pp, 0, 60.0f, INFINITY, dp),
          "particulate/rules: and for a non-finite rate or multiplier");
    Check(!reg.SetSettle(pp, 0, 60.0f, 1.0f, pp) && !reg.SetSettle(pp, 0, 60.0f, 1.0f, 999) &&
              !reg.SetSettle(pp, 0, 60.0f, 1.0f, w.OdourProperty()) &&
              !reg.SetSettle(pp, 0, 60.0f, 1.0f, w.DissolvedMassProperty()),
          "particulate/rules: and for a target that is itself, unregistered, gas-carried or "
          "liquid-carried");
    Check(reg.At(pp)->settle_target == dp &&
              reg.At(pp)->settle_half_life[0] == ext::kParticulateDefaultHalfLifeSoot,
          "particulate/rules: a refused message changed nothing");
    Check(reg.SetSettle(pp, 0, 60.0f, 0.25f, dp) && reg.At(pp)->settle_surface_multiplier == 1.0f,
          "particulate/rules: a multiplier below 1 is clamped to 1, not refused");
    Check(reg.SetFollowsGasMass(w.OdourProperty(), true, /*conserved=*/true) &&
              reg.At(w.OdourProperty())->decay_half_life[0] == 0.0f,
          "particulate/rules: switching odour to the conserved carrier clears its decay rates");
  }

  // ---------------------------------------------------------------- the movers and the drop
  {
    World w;
    build(w);
    const size_t a = cell(w, 2, 2), b = cell(w, 3, 2);
    put(w, a, ext::kParticulateSoot, 8.0f);
    put(w, a, ext::kParticulateDust, 4.0f);
    w.GasPayloadMove(a, b, 0.25f);
    Check(get(w, b, ext::kParticulateSoot) == 2.0f && get(w, a, ext::kParticulateSoot) == 6.0f &&
              get(w, b, ext::kParticulateDust) == 1.0f,
          "particulate/move: a quarter of the gas carries a quarter of every lane");
    const size_t c = cell(w, 5, 4);
    put(w, c, ext::kParticulateAsh, 7.0f);
    SwapCells(&w, b, c);
    Check(get(w, c, ext::kParticulateSoot) == 2.0f && get(w, b, ext::kParticulateAsh) == 7.0f,
          "particulate/swap: SwapCells swaps it");
    ClearCell(&w, elements, c);
    Check(get(w, c, ext::kParticulateSoot) == 0.0f && dep(w, c, ext::kParticulateSoot) == 2.0f &&
              dep(w, c, ext::kParticulateDust) == 1.0f,
          "particulate/clear: a cleared cell's particulate FALLS OUT into its deposit, whole");
  }

  // ---------------------------------------------------------------- the scrub falls out
  {
    World w;
    build(w);
    const size_t g = cell(w, 3, 3), s = cell(w, 4, 3), v = cell(w, 5, 3), l = cell(w, 6, 3);
    for (size_t c : {g, s, v, l}) put(w, c, ext::kParticulateSoot, 3.0f);
    // Three exits nobody hooks: the cell turned to rock, to vacuum and to water.
    w.Phase(s).element = kSolid;
    w.Phase(s).mass = 100.0f;
    w.Phase(v).element = kVac;
    w.Phase(v).mass = 0.0f;
    w.Phase(l).element = kLiquid;
    w.Phase(l).mass = 500.0f;
    no_settle(w);
    // With no target the conserved answer is to leave it: nothing moves on the gasless cells.
    w.ExtCells().SetMixShare(w.ParticulateProperty(), 0.0f);
    w.RefreshLiquidPayload();
    step(w);
    Check(get(w, s, ext::kParticulateSoot) == 3.0f && get(w, v, ext::kParticulateSoot) == 3.0f &&
              get(w, l, ext::kParticulateSoot) == 3.0f,
          "particulate/scrub: with no settle target a gasless cell KEEPS its amount (not zeroed)");
    w.ExtCells().SetSettle(w.ParticulateProperty(), ext::kPayloadDecayAllComponents, 0.0f, 1.0f,
                           w.DepositProperty());
    w.RefreshLiquidPayload();
    const double before = grand(w);
    step(w);
    Check(get(w, s, ext::kParticulateSoot) == 0.0f && dep(w, s, ext::kParticulateSoot) == 3.0f &&
              get(w, v, ext::kParticulateSoot) == 0.0f && dep(w, v, ext::kParticulateSoot) == 3.0f &&
              get(w, l, ext::kParticulateSoot) == 0.0f && dep(w, l, ext::kParticulateSoot) == 3.0f,
          "particulate/scrub: with a target, rock, vacuum and water each drop it into the deposit");
    Check(get(w, g, ext::kParticulateSoot) == 3.0f && dep(w, g, ext::kParticulateSoot) == 0.0f,
          "particulate/scrub: and the gas cell keeps its own (settling is off)");
    Check(grand(w) == before, "particulate/scrub: and nothing is created or destroyed");
  }

  // ---------------------------------------------------------------- settling
  {
    // Open air: mixing off, every lane in one cell well away from any solid.
    World w;
    build(w);
    w.ExtCells().SetMixShare(w.ParticulateProperty(), 0.0f);
    w.RefreshLiquidPayload();
    const size_t c = cell(w, 3, 3);
    for (int32_t k = 0; k < kL; ++k) put(w, c, k, 100.0f);
    step(w);
    const float soot = 100.0f * std::exp2(-dt / ext::kParticulateDefaultHalfLifeSoot);
    const float dust = 100.0f * std::exp2(-dt / ext::kParticulateDefaultHalfLifeDust);
    Check(std::fabs(get(w, c, ext::kParticulateSoot) - soot) < 1e-4f &&
              std::fabs(get(w, c, ext::kParticulateDust) - dust) < 1e-4f,
          "particulate/settle: one substep in open air keeps each lane's half-life factor");
    Check(get(w, c, ext::kParticulateSpare) == 100.0f && dep(w, c, ext::kParticulateSpare) == 0.0f,
          "particulate/settle: the spare lane has no rate and does not settle");
    Check(get(w, c, ext::kParticulateDust) < get(w, c, ext::kParticulateAsh) &&
              get(w, c, ext::kParticulateAsh) < get(w, c, ext::kParticulateSoot),
          "particulate/settle: dust falls fastest and soot lingers longest");
    Check(std::fabs(get(w, c, ext::kParticulateSoot) + dep(w, c, ext::kParticulateSoot) - 100.0f) <
              1e-4f,
          "particulate/settle: what left the air is in the deposit on the same cell");
    // Beside a wall: the same lane settles at the multiplied rate.
    World h;
    build(h);
    h.ExtCells().SetMixShare(h.ParticulateProperty(), 0.0f);
    h.RefreshLiquidPayload();
    const size_t wc = cell(h, 3, 3), floor = cell(h, 3, 2);
    h.Phase(floor).element = kSolid;
    h.Phase(floor).mass = 100.0f;
    put(h, wc, ext::kParticulateSoot, 100.0f);
    step(h);
    const float walled =
        100.0f * std::exp2(-dt * ext::kParticulateDefaultSurfaceMultiplier /
                           ext::kParticulateDefaultHalfLifeSoot);
    Check(std::fabs(get(h, wc, ext::kParticulateSoot) - walled) < 1e-4f,
          "particulate/settle: on a floor it settles at the surface multiplier's rate");
    // One soot half-life in open air: half is left, half is deposited.
    World o;
    build(o);
    o.ExtCells().SetMixShare(o.ParticulateProperty(), 0.0f);
    o.RefreshLiquidPayload();
    put(o, c, ext::kParticulateSoot, 64.0f);
    const int n = static_cast<int>(ext::kParticulateDefaultHalfLifeSoot / dt + 0.5f);
    for (int i = 0; i < n; ++i) step(o);
    Check(std::fabs(get(o, c, ext::kParticulateSoot) - 32.0f) < 0.05f &&
              std::fabs(dep(o, c, ext::kParticulateSoot) - 32.0f) < 0.05f,
          "particulate/settle: after one soot half-life, half in the air and half deposited");
  }

  // ---------------------------------------------------------------- conservation under everything
  //
  // The vanilla gas movers, mixing, settling and three cells changed out from under the gas
  // mid-run (rock, vacuum, water) plus a ClearCell: the grid's particulate + deposit must not
  // move by more than float rounding. This is the claim the transport value makes.
  {
    std::vector<uint8_t> dblob = MakeDiseaseBlob({1.0f}, 5);
    DiseaseTable diseases;
    Check(diseases.Load(dblob.data(), dblob.size()), "particulate/conserve: disease table loads");
    World w;
    build(w);
    for (int32_t y = 0; y < kH; ++y) {
      for (int32_t x = 0; x < kW; ++x) {
        const size_t c = cell(w, x, y);
        PhaseEntry& e = w.Phase(c);
        e.element = x >= kW / 2 ? kGasB : kGasA;
        e.mass = 0.2f + 0.25f * static_cast<float>((x * 7 + y * 3) % 8);
        if ((x == 6 && y == 1) || (x == 2 && y == 4)) {
          e.element = kVac;
          e.mass = 0.0f;
          e.temperature = 0.0f;
          continue;
        }
        for (int32_t k = 0; k < kL; ++k) put(w, c, k, (1.0f + k) * e.mass);
      }
    }
    const double before = grand(w);
    int32_t hdir = 1;
    double worst = 0.0;
    for (int s = 0; s < 60; ++s) {
      hdir = -hdir;
      w.RecountGasPayload();
      for (size_t ri = 0; ri < w.RegionCount(); ++ri) {
        StepGasPressure(&w, elements, diseases, hdir, ri);
        StepGasDisplacement(&w, elements, hdir, ri);
        StepPayloadMixing(&w, elements, ri);
      }
      if (s == 10) {
        const size_t r = cell(w, 1, 1);
        w.Phase(r).element = kSolid;
        w.Phase(r).mass = 100.0f;
      }
      if (s == 20) {
        const size_t v = cell(w, 5, 3);
        w.Phase(v).element = kVac;
        w.Phase(v).mass = 0.0f;
      }
      if (s == 30) {
        const size_t l = cell(w, 3, 0);
        w.Phase(l).element = kLiquid;
        w.Phase(l).mass = 400.0f;
      }
      if (s == 40) ClearCell(&w, elements, cell(w, 4, 4));
      const double drift = std::fabs(grand(w) - before) / before;
      if (drift > worst) worst = drift;
    }
    printf("  conservation: particulate+deposit %.6f before, %.6f after, worst relative drift %.2e\n",
           before, grand(w), worst);
    Check(worst < 1e-5,
          "particulate/conserve: 60 substeps of pressure, displacement, mixing, settling and four "
          "gas exits leave particulate + deposit unchanged to float rounding");
    Check(sum_of(w, w.DepositProperty()) > 0.0,
          "particulate/conserve: and settling really ran (the deposit is not empty)");
  }

  // ---------------------------------------------------------------- saved, and absent when empty
  {
    std::vector<uint8_t> dblob = MakeDiseaseBlob({1.0f}, 5);
    DiseaseTable diseases;
    diseases.Load(dblob.data(), dblob.size());
    World clean;
    build(clean);
    const SaveBlob none = clean.ToBlob(0, 0, elements, diseases);
    bool named = false;
    for (const SaveExtProperty& e : none.ext) {
      named |= e.name == ext::kParticulateProperty || e.name == ext::kDepositProperty;
    }
    Check(!named, "particulate/save: a world that burned nothing saves neither property");
    World src;
    build(src);
    const size_t a = cell(src, 2, 3), b = cell(src, 5, 1);
    put(src, a, ext::kParticulateSoot, 1.25f);
    put(src, a, ext::kParticulateSpare, 0.5f);
    uint32_t bits = 0;
    const float dv = 2.75f;
    memcpy(&bits, &dv, sizeof(bits));
    src.ExtCells().Write(src.DepositProperty(), b, ext::kParticulateAsh, bits);
    const std::vector<uint8_t> bytes = EncodeSaveBlob(src.ToBlob(0, 0, elements, diseases));
    SaveBlob decoded;
    std::string err;
    Check(DecodeSaveBlob(bytes.data(), bytes.size(), &decoded, &err),
          "particulate/save: the blob decodes");
    World dst;
    Check(dst.FromBlob(decoded, elements, diseases, &err), "particulate/save: and loads");
    Check(get(dst, a, ext::kParticulateSoot) == 1.25f && get(dst, a, ext::kParticulateSpare) == 0.5f &&
              dep(dst, b, ext::kParticulateAsh) == 2.75f,
          "particulate/save: both properties come back, lane for lane");
  }
}

// ----------------------------------------------------------------------------------------
// The extra disease slots survive a save (saveblob.h, kSaveVersionDiseaseSlots).
//
// Everything here goes through the functions the DLL calls -- `ToBlob`, `EncodeSaveBlob`,
// `DecodeSaveBlob`, `FromBlob`/`LoadIntoCluster`, `InstallPendingDiseaseSlots` -- in the order
// the DLL calls them. What the DLL adds on top (the install sitting after the policy at the
// top of a physics frame, the note on the game's thread) is ordering, and vftest owns it.

namespace {

// Every slot of every cell, as one comparable list: (cell, slot, idx, count, accum, infest).
struct SlotRow {
  size_t cell;
  int slot;
  uint8_t idx;
  int32_t count;
  float accum;
  uint8_t infest;
  bool operator==(const SlotRow& o) const {
    return cell == o.cell && slot == o.slot && idx == o.idx && count == o.count &&
           memcmp(&accum, &o.accum, sizeof(float)) == 0 && infest == o.infest;
  }
};

std::vector<SlotRow> ExtraSlotRows(const World& w) {
  std::vector<SlotRow> rows;
  if (!w.MultiDisease()) return rows;
  for (size_t p = 0; p < w.PaddedCount(); ++p) {
    for (int s = 1; s < ext::kDiseaseSlots; ++s) {
      const DiseaseSlotEntry& e = w.DiseaseSlot(p, s);
      if (e.idx == 0xFF) break;
      rows.push_back({p, s, e.idx, e.count, e.accum, e.infest});
    }
  }
  return rows;
}

}  // namespace

void TestDiseaseSlotSave() {
  printf("\n=== multi-disease save (kSaveVersionDiseaseSlots): the slots past the first ===\n");

  ElementTable elements = MakeFieldTable();
  std::vector<uint8_t> dblob = MakeDiseaseBlob({1.0f, 2.0f, 3.0f}, 4);
  DiseaseTable diseases;
  Check(diseases.Load(dblob.data(), dblob.size()), "slot save: synthetic disease table loads");

  constexpr int32_t kW = 12, kH = 6;
  // Two diseases' worth of germs in cell A plus a third, two in cell B. Cell C holds one:
  // it has no extra slot and must write no entry.
  World src;
  src.SetMultiDisease(true);
  BuildDiseaseWorld(src, elements, kW, kH);
  const size_t a = src.Padded(static_cast<size_t>(3 + 2 * kW));
  const size_t b = src.Padded(static_cast<size_t>(8 + 4 * kW));
  const size_t c = src.Padded(static_cast<size_t>(5 + 1 * kW));
  AddDiseaseToCell(&src, diseases, a, 2, 900000);
  AddDiseaseToCell(&src, diseases, a, 0, 50000);
  AddDiseaseToCell(&src, diseases, a, 1, 7000);
  AddDiseaseToCell(&src, diseases, b, 1, 300000);
  AddDiseaseToCell(&src, diseases, b, 0, 1234);
  AddDiseaseToCell(&src, diseases, c, 0, 4242);
  // The growth remainder and infestation age are carried too; give one slot values no
  // default could produce, so a writer that dropped them cannot pass by accident.
  WriteSlot(&src, diseases, a, 2, SlotIdx(src, a, 2), SlotCount(src, a, 2), 9, 0.375f);
  const std::vector<SlotRow> before = ExtraSlotRows(src);
  Check(before.size() == 3, "slot save: the source world holds three extra slots (two in A, one in B)");
  const int64_t germs_before[3] = {TotalGerms(src, 0), TotalGerms(src, 1), TotalGerms(src, 2)};

  // ---------------------------------------------------------------- nothing to say
  {
    World one;
    one.SetMultiDisease(true);
    BuildDiseaseWorld(one, elements, kW, kH);
    AddDiseaseToCell(&one, diseases, c, 0, 4242);
    Check(one.ToBlob(0, 0, elements, diseases).version == kSaveVersion,
          "slot save: a policy world where no two diseases met still saves Klei's v15");
    World off;
    BuildDiseaseWorld(off, elements, kW, kH);
    AddDiseaseToCell(&off, diseases, c, 0, 4242);
    Check(off.ToBlob(0, 0, elements, diseases).version == kSaveVersion,
          "slot save: and so does a world with the policy off");
  }

  // ---------------------------------------------------------------- the round trip
  const SaveBlob saved = src.ToBlob(0, 0, elements, diseases);
  Check(saved.version == kSaveVersionDiseaseSlots, "slot save: a world with extra slots saves at v20");
  Check(saved.disease_slots.size() == 3, "slot save: one entry per occupied extra slot, no more");
  Check(saved.ext.empty(),
        "slot save: with no extension data at all -- the v20-only empty section is exercised");
  Check(!saved.element_palette.empty(), "slot save: and v20 carries the palette its version claims");
  const std::vector<uint8_t> bytes = EncodeSaveBlob(saved);
  Check(bytes.size() == SaveBlobSize(saved), "slot save: the encoder writes exactly SaveBlobSize bytes");
  SaveBlob decoded;
  std::string err;
  Check(DecodeSaveBlob(bytes.data(), bytes.size(), &decoded, &err),
        "slot save: the v20 blob decodes");
  Check(EncodeSaveBlob(decoded) == bytes, "slot save: and re-encodes byte for byte");

  {
    World dst;
    dst.SetMultiDisease(true);
    Check(dst.FromBlob(decoded, elements, diseases, &err), "slot save: the v20 blob loads");
    Check(dst.PendingDiseaseSlots().size() == 3 && ExtraSlotRows(dst).empty(),
          "slot save: a load HOLDS the entries -- no slot is written before the first frame");
    Check(EncodeSaveBlob(dst.ToBlob(0, 0, elements, diseases)) == bytes,
          "slot save: a save taken before that frame writes the held entries, byte for byte");
    InstallPendingDiseaseSlots(&dst, diseases);
    Check(dst.InstalledDiseaseSlots() == 3 && dst.DroppedDiseaseSlots() == 0 &&
              dst.PendingDiseaseSlots().empty(),
          "slot save: the install puts all three in and leaves nothing pending");
    Check(ExtraSlotRows(dst) == before,
          "slot save: every extra slot is back -- disease, count, remainder and age, cell for cell");
    bool slot0 = true;
    for (size_t p = 0; p < src.PaddedCount(); ++p) {
      slot0 = slot0 && src.DiseaseIdx(p) == dst.DiseaseIdx(p) &&
              src.Disease()[p].count == dst.Disease()[p].count;
    }
    Check(slot0, "slot save: and slot 0 is what it was in every cell");
    Check(TotalGerms(dst, 0) == germs_before[0] && TotalGerms(dst, 1) == germs_before[1] &&
              TotalGerms(dst, 2) == germs_before[2],
          "slot save: no germ of any disease is lost across the save");
    Check(EncodeSaveBlob(dst.ToBlob(0, 0, elements, diseases)) == bytes,
          "slot save: and saving the restored world writes the same blob again");
  }

  // ---------------------------------------------------------------- the drop rules
  {
    World dst;  // policy OFF at the first frame
    Check(dst.FromBlob(decoded, elements, diseases, &err), "slot save: policy off: the blob loads");
    InstallPendingDiseaseSlots(&dst, diseases);
    Check(dst.InstalledDiseaseSlots() == 0 && dst.DroppedDiseaseSlots() == 3 &&
              dst.PendingDiseaseSlots().empty(),
          "slot save: policy off at the first frame: all three dropped, counted, none held");
    Check(dst.DiseaseIdx(a) == src.DiseaseIdx(a) && dst.Disease()[a].count == src.Disease()[a].count,
          "slot save: policy off: slot 0 is untouched by the drop");
  }
  {
    World dst;
    dst.SetMultiDisease(true);
    Check(dst.FromBlob(decoded, elements, diseases, &err), "slot save: changed cell: the blob loads");
    // What a queued message or a load-time transition can do between the load and the frame.
    ClearSlot(&dst, a, 0);
    InstallPendingDiseaseSlots(&dst, diseases);
    Check(dst.InstalledDiseaseSlots() == 1 && dst.DroppedDiseaseSlots() == 2,
          "slot save: a cell that lost its slot-0 disease drops its entries; the other cell keeps its own");
    Check(dst.DiseaseIdx(a) == 0xFF && dst.DiseaseSlot(a, 1).idx == 0xFF,
          "slot save: and the emptied cell stays empty -- invariant (a) holds");
  }
  {
    // A table without disease 2 (hash 1002): cell A's slot 0 is disease 2 there, so under this
    // table it loads as no disease and both of A's entries go; B's disease 0 still resolves.
    std::vector<uint8_t> two = MakeDiseaseBlob({1.0f, 2.0f}, 4);
    DiseaseTable fewer;
    fewer.Load(two.data(), two.size());
    World dst;
    dst.SetMultiDisease(true);
    Check(dst.FromBlob(decoded, elements, fewer, &err), "slot save: fewer diseases: the blob loads");
    InstallPendingDiseaseSlots(&dst, fewer);
    Check(dst.InstalledDiseaseSlots() == 1 && dst.DroppedDiseaseSlots() == 2,
          "slot save: a disease this table does not know drops its entries, and only those");
  }

  // ---------------------------------------------------------------- the cluster path
  {
    const int32_t ox = 4, oy = 3;
    const SaveBlob placed = src.ToBlob(ox, oy, elements, diseases);
    World big;
    big.SetMultiDisease(true);
    BuildDiseaseWorld(big, elements, 24, 14);
    // A stale second disease where the blob is about to land: the previous world's, which the
    // load must clear rather than leave behind the blob's own slot 0.
    const size_t stale = static_cast<size_t>(oy + 1) * static_cast<size_t>(big.PaddedWidth()) +
                         static_cast<size_t>(ox + 1 + 2);
    AddDiseaseToCell(&big, diseases, stale, 0, 5000);
    AddDiseaseToCell(&big, diseases, stale, 1, 5000);
    Check(big.DiseaseSlot(stale, 1).idx != 0xFF, "slot save: cluster: the stale slot is there to clear");
    Check(big.LoadIntoCluster(placed, elements, diseases, &err), "slot save: cluster: the blob loads at its offset");
    Check(big.DiseaseSlot(stale, 1).idx == 0xFF,
          "slot save: cluster: a cell the blob overwrote keeps no slot of the world before it");
    InstallPendingDiseaseSlots(&big, diseases);
    Check(big.InstalledDiseaseSlots() == 3 && big.DroppedDiseaseSlots() == 0,
          "slot save: cluster: all three install");
    // The same rows, each moved by the offset.
    std::vector<SlotRow> want = before;
    for (SlotRow& r : want) {
      const size_t lx = r.cell % static_cast<size_t>(src.PaddedWidth());
      const size_t ly = r.cell / static_cast<size_t>(src.PaddedWidth());
      r.cell = (ly + oy) * static_cast<size_t>(big.PaddedWidth()) + (lx + ox);
    }
    Check(ExtraSlotRows(big) == want, "slot save: cluster: every slot lands in the cell its slot 0 did");
  }

  // ---------------------------------------------------------------- a blob that lies
  {
    const size_t tail = saved.disease_slots.size() * sizeof(SaveDiseaseSlot);
    const size_t first = bytes.size() - tail;  // the first entry's offset
    auto corrupt = [&](const char* what, auto edit) {
      std::vector<uint8_t> bad = bytes;
      edit(bad);
      SaveBlob out;
      std::string why;
      Check(!DecodeSaveBlob(bad.data(), bad.size(), &out, &why), what);
    };
    corrupt("slot save: refused: an entry in slot 0", [&](std::vector<uint8_t>& v) {
      v[first + offsetof(SaveDiseaseSlot, slot)] = 0;
    });
    corrupt("slot save: refused: an entry past the last slot", [&](std::vector<uint8_t>& v) {
      v[first + offsetof(SaveDiseaseSlot, slot)] = kSaveMaxExtraDiseaseSlots + 1;
    });
    corrupt("slot save: refused: an entry outside the grid", [&](std::vector<uint8_t>& v) {
      const int32_t cell = static_cast<int32_t>(saved.Count());
      memcpy(&v[first + offsetof(SaveDiseaseSlot, cell)], &cell, 4);
    });
    corrupt("slot save: refused: an entry with no germs", [&](std::vector<uint8_t>& v) {
      const int32_t zero = 0;
      memcpy(&v[first + offsetof(SaveDiseaseSlot, count)], &zero, 4);
    });
    corrupt("slot save: refused: a non-finite remainder", [&](std::vector<uint8_t>& v) {
      const float nan = std::numeric_limits<float>::quiet_NaN();
      memcpy(&v[first + offsetof(SaveDiseaseSlot, accum)], &nan, 4);
    });
    corrupt("slot save: refused: two entries out of order", [&](std::vector<uint8_t>& v) {
      std::swap_ranges(v.begin() + static_cast<std::ptrdiff_t>(first),
                       v.begin() + static_cast<std::ptrdiff_t>(first + sizeof(SaveDiseaseSlot)),
                       v.begin() + static_cast<std::ptrdiff_t>(first + sizeof(SaveDiseaseSlot)));
    });
    corrupt("slot save: refused: a truncated section", [&](std::vector<uint8_t>& v) {
      v.resize(v.size() - 1);
    });
    corrupt("slot save: refused: a zero entry count", [&](std::vector<uint8_t>& v) {
      const int32_t zero = 0;
      memcpy(&v[first - 4], &zero, 4);
      v.resize(first);
    });
    // And a v19 blob may still not carry an empty extension section: the relaxation is v20's.
    SaveBlob v19 = saved;
    v19.version = kSaveVersionElementPalette;
    v19.disease_slots.clear();
    std::vector<uint8_t> v19b = EncodeSaveBlob(v19);
    const int32_t zero = 0;
    std::vector<uint8_t> forged(v19b.begin(), v19b.begin() + static_cast<std::ptrdiff_t>(
                                                             SaveBlobFixedSize(v19.version, v19.width, v19.height)));
    forged.insert(forged.end(), reinterpret_cast<const uint8_t*>(&zero),
                  reinterpret_cast<const uint8_t*>(&zero) + 4);
    forged.insert(forged.end(), v19b.begin() + static_cast<std::ptrdiff_t>(
                                                   SaveBlobFixedSize(v19.version, v19.width, v19.height)),
                  v19b.end());
    SaveBlob out;
    std::string why;
    Check(!DecodeSaveBlob(forged.data(), forged.size(), &out, &why),
          "slot save: refused: a v19 blob with an empty extension section, as before");
  }
}

void TestMultiDisease() {
  printf("\n=== multi-disease (kSetMultiDiseasePolicy): a cell that holds more than one ===\n");

  ElementTable elements = MakeFieldTable();

  // ---------------------------------------------------------------- 10a, degeneracy
  //
  // The strongest arm and the cheapest: one disease, stepped twice over, once with the policy
  // off and once with it on. Multi-slot code walking a single-slot world must reproduce
  // single-slot numbers to the bit -- not approximately, and not "within a germ".
  {
    std::vector<uint8_t> blob = MakeDiseaseBlob({1.0f, 2.0f}, 4);
    DiseaseTable diseases;
    Check(diseases.Load(blob.data(), blob.size()), "degeneracy: synthetic disease table loads");

    std::vector<int32_t> off_counts;
    std::vector<int32_t> on_counts;
    for (int arm = 0; arm < 2; ++arm) {
      World w;
      BuildDiseaseWorld(w, elements, 12, 6);
      if (arm == 1) w.SetMultiDisease(true);
      AddDiseaseToCell(&w, diseases, w.Padded(static_cast<size_t>(2 + 2 * 12)), 0, 800000);
      AddDiseaseToCell(&w, diseases, w.Padded(static_cast<size_t>(7 + 3 * 12)), 0, 90000);
      for (int t = 0; t < 12; ++t) StepDiseaseOnce(w, elements, diseases);
      std::vector<int32_t>& out = arm == 0 ? off_counts : on_counts;
      for (size_t p = 0; p < w.PaddedCount(); ++p) out.push_back(w.Disease()[p].count);
    }
    Check(off_counts == on_counts,
          "degeneracy: one disease, policy on reproduces policy off cell for cell");

    int64_t moved = 0;
    for (int32_t v : off_counts) moved += v;
    Check(moved == 890000, "degeneracy: and the single-slot arm conserved its germs");
  }

  // ---------------------------------------------------------------- 10b, coexistence
  //
  // The case vanilla cannot represent. Two diseases meet head on; under vanilla one of them
  // is destroyed by `MergeDiseaseCounts`, and the whole point of the policy is that neither
  // is. There is no Klei answer to compare against, so the claims are stated outright:
  // both survive, both spread, and neither loses a germ doing it.
  {
    std::vector<uint8_t> blob = MakeDiseaseBlob({1.0f, 4.0f}, 4);
    DiseaseTable diseases;
    diseases.Load(blob.data(), blob.size());

    World w;
    BuildDiseaseWorld(w, elements, 12, 6);
    w.SetMultiDisease(true);
    const size_t left = w.Padded(static_cast<size_t>(4 + 3 * 12));
    const size_t right = w.Padded(static_cast<size_t>(5 + 3 * 12));
    AddDiseaseToCell(&w, diseases, left, 0, 640000);
    AddDiseaseToCell(&w, diseases, right, 1, 640000);

    Check(TotalGerms(w, 0) == 640000 && TotalGerms(w, 1) == 640000,
          "coexistence: both diseases are in the world before the sweep");

    for (int t = 0; t < 10; ++t) StepDiseaseOnce(w, elements, diseases);

    Check(TotalGerms(w, 0) > 0, "coexistence: disease 0 survived meeting a stronger one");
    Check(TotalGerms(w, 1) > 0, "coexistence: disease 1 survived meeting a weaker one");
    Check(TotalGerms(w, 0) == 640000 && TotalGerms(w, 1) == 640000,
          "coexistence: and every germ of both is still accounted for");

    int shared = 0;
    for (size_t p = 0; p < w.PaddedCount(); ++p) {
      if (CellDiseaseCount(w, p) >= 2) ++shared;
    }
    Check(shared > 0, "coexistence: at least one cell now holds both at once");

    // Invariant (b). Disease 1's strength is four times disease 0's, so wherever both are
    // present in comparable numbers the stronger one is what `DiseaseIdx` reports -- which
    // is what the germ overlay and every vanilla reader will show.
    bool dominance_ok = true;
    for (size_t p = 0; p < w.PaddedCount(); ++p) {
      if (SlotIdx(w, p, 0) == 0xFF) continue;
      const float top = SlotClaim(diseases, w, p, 0);
      for (int sl = 1; sl < w.DiseaseSlotCount(); ++sl) {
        if (SlotIdx(w, p, sl) == 0xFF) break;
        if (SlotClaim(diseases, w, p, sl) > top) dominance_ok = false;
      }
    }
    Check(dominance_ok, "coexistence: invariant (b), slot 0 holds the dominant disease");

    // Invariant (a). The pair sweep's clean-pair skip is a single compare against slot 0 and
    // is only complete because of this.
    bool compact_ok = true;
    for (size_t p = 0; p < w.PaddedCount(); ++p) {
      bool seen_empty = false;
      for (int sl = 0; sl < w.DiseaseSlotCount(); ++sl) {
        if (SlotIdx(w, p, sl) == 0xFF) {
          seen_empty = true;
        } else if (seen_empty) {
          compact_ok = false;
        }
      }
    }
    Check(compact_ok, "coexistence: invariant (a), slots are compacted with empties at the tail");
  }

  // ---------------------------------------------------------------- 10c, overflow
  //
  // Fill every slot, then add one more. The claim is exact: the result equals what TODAY's
  // `MergeDiseaseCounts` produces between the newcomer and the WEAKEST resident. That is what
  // makes the failure mode of this model the current model rather than a new one.
  {
    const int n = ext::kDiseaseSlots + 1;
    std::vector<float> strengths;
    for (int i = 0; i < n; ++i) strengths.push_back(1.0f + static_cast<float>(i));
    std::vector<uint8_t> blob = MakeDiseaseBlob(strengths, 4);
    DiseaseTable diseases;
    diseases.Load(blob.data(), blob.size());

    World w;
    BuildDiseaseWorld(w, elements, 6, 4);
    w.SetMultiDisease(true);
    const size_t c = w.Padded(static_cast<size_t>(2 + 1 * 6));

    // Descending strength, so the LAST one added is the weakest and the newcomer will be
    // merged against a slot that is not the one it happens to sit beside.
    for (int i = 0; i < ext::kDiseaseSlots; ++i) {
      AddDiseaseToCell(&w, diseases, c, static_cast<uint8_t>(i), 10000 * (i + 1));
    }
    Check(CellDiseaseCount(w, c) == ext::kDiseaseSlots,
          "overflow: all eight slots are occupied before the ninth disease arrives");

    // Find the weakest resident the way the kernel will, and compute the expected result
    // from the vanilla merge BEFORE the add, so the expectation is independent of it.
    int weakest = 0;
    float weakest_claim = SlotClaim(diseases, w, c, 0);
    for (int sl = 1; sl < ext::kDiseaseSlots; ++sl) {
      const float claim = SlotClaim(diseases, w, c, sl);
      if (claim < weakest_claim) {
        weakest_claim = claim;
        weakest = sl;
      }
    }
    const uint8_t loser_idx = SlotIdx(w, c, weakest);
    const int32_t loser_count = SlotCount(w, c, weakest);
    const uint8_t newcomer = static_cast<uint8_t>(ext::kDiseaseSlots);
    const DiseaseMerge expected =
        MergeDiseaseCounts(diseases, loser_idx, loser_count, newcomer, 50000);

    AddDiseaseToCell(&w, diseases, c, newcomer, 50000);

    Check(CellDiseaseCount(w, c) == ext::kDiseaseSlots,
          "overflow: the cell still holds exactly eight, not nine");
    bool found = false;
    for (int sl = 0; sl < ext::kDiseaseSlots; ++sl) {
      if (SlotIdx(w, c, sl) == expected.idx && SlotCount(w, c, sl) == expected.count) {
        found = true;
      }
    }
    Check(found, "overflow: the surviving slot is exactly vanilla's MergeDiseaseCounts result");
  }

  // ---------------------------------------------------------------- turning it back off
  //
  // The policy is a session switch, and a mod that sends it twice must not corrupt a world.
  // Turning it off frees the extra slots and the germs in them stop existing; the cell keeps
  // its dominant disease, which is the one every vanilla reader was already seeing.
  {
    std::vector<uint8_t> blob = MakeDiseaseBlob({1.0f, 4.0f}, 4);
    DiseaseTable diseases;
    diseases.Load(blob.data(), blob.size());
    World w;
    BuildDiseaseWorld(w, elements, 6, 4);
    w.SetMultiDisease(true);
    const size_t c = w.Padded(static_cast<size_t>(2 + 1 * 6));
    AddDiseaseToCell(&w, diseases, c, 0, 10000);
    AddDiseaseToCell(&w, diseases, c, 1, 20000);
    Check(CellDiseaseCount(w, c) == 2, "policy off: the cell held two before the switch");
    const uint8_t dominant = w.DiseaseIdx(c);
    w.SetMultiDisease(false);
    Check(w.DiseaseSlotCount() == 1, "policy off: a cell is back to one slot");
    Check(w.DiseaseIdx(c) == dominant,
          "policy off: and it kept the dominant disease the overlay was already showing");
  }

  // ------------------------------------------------- the empty-slot gate, and its control
  //
  // `World::DiseaseSlotsMaybeUsed` lets `RefreshDiseaseSlotSnapshot` skip a copy of
  // `kExtraDiseaseSlots` entries per padded cell when no cell has ever overflowed into one.
  // A gate is only worth having if it fires, and only safe if it fires ONLY then, so both
  // halves are asserted -- and the first of them is the positive control this project's rules
  // require, because a gate that is permanently shut passes every other test in this file.
  {
    std::vector<uint8_t> blob = MakeDiseaseBlob({1.0f, 4.0f}, 4);
    DiseaseTable diseases;
    diseases.Load(blob.data(), blob.size());

    // THE CONTROL: one disease per cell never reaches slot 1, so the latch must come back
    // clear and the copy must be the one that did not happen.
    World w;
    BuildDiseaseWorld(w, elements, 12, 6);
    w.SetMultiDisease(true);
    Check(!w.DiseaseSlotsMaybeUsed(), "gate: a freshly switched-on policy has used no slot");
    AddDiseaseToCell(&w, diseases, w.Padded(static_cast<size_t>(3 + 3 * 12)), 0, 400000);
    for (int t = 0; t < 6; ++t) StepDiseaseOnce(w, elements, diseases);
    Check(!w.DiseaseSlotsMaybeUsed(),
          "gate: one disease a cell never touches slot 1, so the gate stays shut");

    // AND THE SNAPSHOT IS STILL RIGHT. This is what the gate must not break: the pair sweep
    // reads this vector, it refuses to run at all if the length disagrees with the grid, and
    // a skipped copy has to leave exactly what a taken copy would have left.
    const size_t want = w.PaddedCount() * static_cast<size_t>(kExtraDiseaseSlots);
    Check(DiseaseSweepStartSlots().size() == want,
          "gate: a skipped copy still leaves the snapshot sized for the grid");
    bool same = true;
    for (size_t i = 0; i < want && same; ++i) {
      const DiseaseSlotEntry& a = DiseaseSweepStartSlots()[i];
      const DiseaseSlotEntry& b = w.DiseaseSlots()[i];
      same = a.idx == b.idx && a.count == b.count && a.infest == b.infest && a.accum == b.accum;
    }
    Check(same, "gate: and the snapshot it left agrees with the grid entry for entry");

    // THE OTHER HALF: a cell that really does hold two diseases must set the latch, or the
    // gate would skip a copy of slots that are not empty and the sweep would read zeros.
    const size_t cell = w.Padded(static_cast<size_t>(8 + 4 * 12));
    AddDiseaseToCell(&w, diseases, cell, 0, 200000);
    AddDiseaseToCell(&w, diseases, cell, 1, 200000);
    Check(SlotIdx(w, cell, 1) != 0xFF, "gate: the two-disease cell really did claim slot 1");
    Check(w.DiseaseSlotsMaybeUsed(), "gate: and claiming it opened the gate");
    StepDiseaseOnce(w, elements, diseases);
    Check(w.DiseaseSlotsMaybeUsed(),
          "gate: which stays open while the second disease is still there");

    // THE ARM THAT ACTUALLY CATCHES A BROKEN GATE, and it exists because the four above do
    // not: with the gate forced to skip unconditionally, every one of them still passed. A
    // skipped copy leaves the snapshot EMPTY, the sweep then reads no slot-1 disease anywhere,
    // and nothing that only counts germs notices -- an unmoved germ is still a conserved germ.
    // So the claim has to be made against the snapshot itself, refreshed here rather than
    // through `StepDiseaseOnce` because the sweep that follows it would move the grid out from
    // under the comparison.
    {
      const World::PaddedRect& r0 = w.PaddedRegion(0);
      RefreshDiseaseSlotSnapshot(DiseaseSweepStartSlots(), w, 0, w.PaddedWidth(),
                                 w.PaddedHeight(), r0.x0, r0.y0, r0.x1, r0.y1);
      bool live_same = DiseaseSweepStartSlots().size() == want;
      for (size_t i = 0; i < want && live_same; ++i) {
        const DiseaseSlotEntry& a = DiseaseSweepStartSlots()[i];
        const DiseaseSlotEntry& b = w.DiseaseSlots()[i];
        live_same =
            a.idx == b.idx && a.count == b.count && a.infest == b.infest && a.accum == b.accum;
      }
      Check(live_same,
            "gate: an OPEN gate copies the occupied slots, entry for entry");
    }

    // WHY THERE IS NO BEHAVIOURAL ARM HERE, which cost two attempts to establish. A gate
    // this wrong ought to show as a disease that stops spreading, and it does not, because
    // slot 0 is a FACADE and its snapshot is the legacy one that is taken whatever this gate
    // does. Seed two diseases in a cell and the stronger takes slot 0 and spreads normally;
    // let it diffuse away and the weaker is promoted INTO slot 0 by the dominance rule and
    // spreads normally too. Both versions of that arm passed against a gate forced
    // permanently shut. Germ conservation cannot see it either -- an unmoved germ is a
    // conserved germ. The snapshot comparison above is the arm that fails, so it is the only
    // one kept: a test that passes when the thing it names is broken is worse than no test,
    // because it is counted.

    // SELF-HEALING. The latch is monotone between recounts, not forever: once the slot is
    // empty again the next recount clears it and the copy stops being paid for.
    for (int s2 = 1; s2 < ext::kDiseaseSlots; ++s2) {
      for (size_t pc = 0; pc < w.PaddedCount(); ++pc) ClearSlot(&w, pc, s2);
    }
    w.RefreshDiseaseSlotsUsed();
    Check(!w.DiseaseSlotsMaybeUsed(), "gate: an emptied slot closes the gate again");
    bool cleared = true;
    for (size_t i = 0; i < want && cleared; ++i) cleared = DiseaseSweepStartSlots()[i].idx == 0xFF;
    Check(cleared, "gate: and closing it emptied the snapshot the sweep would have read");
  }

  // ------------------------------------------- the empty-slot fast path, and the audit
  //
  // `NormalizeDiseaseSlots` takes two exits before its two loops: the global latch, and a
  // per-cell test of slot 1. Both are claims about invariant (a), and a claim about an
  // invariant is only worth what the invariant is worth -- which is why the audit arms
  // below share this block with the fast-path arms rather than sitting somewhere else.
  //
  // THE FACADE IS WHY THESE ARE ALL WHITE-BOX. A slot fault is invisible to anything that
  // reads `DiseaseIdx` or counts germs: the dominance rule keeps promoting SOMETHING into
  // slot 0, so the overlay looks right and the totals balance while slots 1..7 are wrong.
  // Four earlier arms in this project passed against a gate that was forced permanently
  // shut. So every claim here is made against the slot array entry for entry.
  {
    std::vector<uint8_t> blob = MakeDiseaseBlob({1.0f, 2.0f, 4.0f}, 4);
    DiseaseTable diseases;
    diseases.Load(blob.data(), blob.size());

    // The full body of `NormalizeDiseaseSlots`, transcribed WITHOUT either exit. This is the
    // oracle the fast path has to reproduce, and it is written out here rather than called
    // through some flag in the sim because a flag would let one edit change both sides.
    auto reference_normalize = [&](World& w, size_t c) {
      const int slots = ext::kDiseaseSlots;
      for (int sl = 0; sl < slots; ++sl) {
        if (SlotIdx(w, c, sl) != 0xFF && SlotCount(w, c, sl) <= 0) ClearSlot(&w, c, sl);
      }
      int write = 0;
      for (int sl = 0; sl < slots; ++sl) {
        if (SlotIdx(w, c, sl) == 0xFF) continue;
        if (write != sl) {
          CopySlot(&w, diseases, c, sl, write);
          ClearSlot(&w, c, sl);
        }
        ++write;
      }
      if (write >= 2) {
        int best = 0;
        float best_claim = SlotClaim(diseases, w, c, 0);
        for (int sl = 1; sl < write; ++sl) {
          const float claim = SlotClaim(diseases, w, c, sl);
          if (claim > best_claim) {
            best_claim = claim;
            best = sl;
          }
        }
        if (best != 0) SwapSlots(&w, diseases, c, 0, best);
      }
    };

    // One cell state, as eight (idx, count) pairs. 0xFF is empty.
    struct SlotState {
      uint8_t idx;
      int32_t count;
    };
    // The corpus. It is chosen so that the states the fast path MUST NOT take are in it: a
    // clean cell and a one-disease cell exercise the exit, and everything from row 3 down
    // needs the loops to run. Rows 5 and 6 are the ones that catch a fast path taken on the
    // strength of slot 0 alone -- slot 0 is empty or dying while slot 1 is not.
    const std::vector<std::vector<SlotState>> corpus = {
        {{0xFF, 0}},                                        // clean
        {{0, 500}},                                         // one disease
        {{0, 0}},                                           // one disease, count spent
        {{0, -7}},                                          // one disease, gone negative
        {{2, 100}, {0, 900}},                               // two, out of dominance order
        {{0xFF, 0}, {1, 400}},                              // (a) broken: slot 0 empty
        {{0, 0}, {2, 600}},                                 // (a) about to break: slot 0 dying
        {{0, 300}, {1, 0}, {2, 700}},                       // a hole in the middle
        {{2, 10}, {1, 20}, {0, 30}},                        // three, reversed
        {{0, 1}, {1, 1}, {2, 1}, {0xFF, 0}, {1, 5}},        // a hole then an occupant
    };

    World w;
    BuildDiseaseWorld(w, elements, 8, 5);
    w.SetMultiDisease(true);

    auto install = [&](World& world, size_t c, const std::vector<SlotState>& st) {
      for (int sl = 0; sl < ext::kDiseaseSlots; ++sl) ClearSlot(&world, c, sl);
      for (size_t sl = 0; sl < st.size(); ++sl) {
        if (st[sl].idx == 0xFF) continue;
        WriteSlot(&world, diseases, c, static_cast<int>(sl), st[sl].idx, st[sl].count, 0, 0.0f);
      }
    };
    auto snapshot = [&](const World& world, size_t c) {
      std::vector<SlotState> out;
      for (int sl = 0; sl < ext::kDiseaseSlots; ++sl) {
        out.push_back(SlotState{SlotIdx(world, c, sl), SlotCount(world, c, sl)});
      }
      return out;
    };

    // THE LATCH IS FORCED OPEN for this sweep. `install` writes through `MutableDiseaseSlot`
    // so it opens by itself, but saying so is the point: with the latch shut the first
    // disjunct takes every call and the second one is never reached, so a corpus run under a
    // shut latch would test nothing about the per-cell test.
    Check(w.DiseaseSlotsMaybeUsed() == false,
          "fast path: the latch starts shut on a freshly switched-on policy");

    bool corpus_same = true;
    size_t first_bad = corpus.size();
    for (size_t i = 0; i < corpus.size(); ++i) {
      const size_t live = w.Padded(static_cast<size_t>(1 + 1 * 8));
      const size_t ref = w.Padded(static_cast<size_t>(3 + 3 * 8));
      install(w, live, corpus[i]);
      install(w, ref, corpus[i]);
      NormalizeDiseaseSlots(&w, diseases, live);
      reference_normalize(w, ref);
      const std::vector<SlotState> a = snapshot(w, live);
      const std::vector<SlotState> b = snapshot(w, ref);
      for (size_t sl = 0; sl < a.size(); ++sl) {
        if (a[sl].idx != b[sl].idx || a[sl].count != b[sl].count) {
          if (corpus_same) first_bad = i;
          corpus_same = false;
        }
      }
    }
    if (!corpus_same) printf("    (first disagreeing corpus row: %zu)\n", first_bad);
    Check(corpus_same,
          "fast path: it agrees with the unguarded body on every slot of every corpus state");
    Check(w.DiseaseSlotsMaybeUsed(),
          "fast path: and the corpus really did run with the latch open");

    // THE LATCH ARM. Same claim on the other disjunct: with no slot ever claimed, the exit
    // must still perform vanilla's zero test on slot 0 and must still leave a live cell
    // alone. A latch fast path that returned unconditionally would leave a spent cell
    // holding a disease with a count of zero, which every vanilla reader would then show.
    {
      World lw;
      BuildDiseaseWorld(lw, elements, 6, 4);
      lw.SetMultiDisease(true);
      Check(!lw.DiseaseSlotsMaybeUsed(), "fast path: latch arm starts with the latch shut");
      const size_t spent = lw.Padded(static_cast<size_t>(1 + 1 * 6));
      const size_t live = lw.Padded(static_cast<size_t>(2 + 1 * 6));
      WriteSlot(&lw, diseases, spent, 0, 0, 0, 0, 0.0f);
      WriteSlot(&lw, diseases, live, 0, 1, 250, 0, 0.0f);
      Check(!lw.DiseaseSlotsMaybeUsed(), "fast path: a slot-0 write does not open the latch");
      NormalizeDiseaseSlots(&lw, diseases, spent);
      NormalizeDiseaseSlots(&lw, diseases, live);
      Check(SlotIdx(lw, spent, 0) == 0xFF,
            "fast path: the latch exit still clears a slot 0 whose count is spent");
      Check(SlotIdx(lw, live, 0) == 1 && SlotCount(lw, live, 0) == 250,
            "fast path: and leaves a live one exactly as it was");
    }

    // -------------------------------------------------------------- the audit, class 2
    //
    // Seven vanilla sites write slot 0 as part of destroying or moving a cell's contents.
    // Before this commit they left slots 1..7 standing and the ageing pass then PROMOTED one
    // of them into slot 0 -- germs surviving an evaporation, or a disease staying behind
    // while its gas swapped away. Each arm below normalises afterwards on purpose, because
    // that promotion is the thing that made the old behaviour observable at all.
    auto two_disease_cell = [&](World& world, size_t c) {
      AddDiseaseToCell(&world, diseases, c, 0, 10000);
      AddDiseaseToCell(&world, diseases, c, 1, 20000);
    };

    {
      World aw;
      BuildDiseaseWorld(aw, elements, 6, 4);
      aw.SetMultiDisease(true);
      const size_t a = aw.Padded(static_cast<size_t>(1 + 1 * 6));
      const size_t b = aw.Padded(static_cast<size_t>(2 + 1 * 6));
      two_disease_cell(aw, a);
      Check(CellDiseaseCount(aw, a) == 2 && CellDiseaseCount(aw, b) == 0,
            "audit/swap: one cell holds two diseases and its neighbour holds none");
      SwapCells(&aw, a, b);
      NormalizeDiseaseSlots(&aw, diseases, a);
      NormalizeDiseaseSlots(&aw, diseases, b);
      Check(CellDiseaseCount(aw, a) == 0,
            "audit/swap: both diseases left the cell the gas left");
      Check(CellDiseaseCount(aw, b) == 2,
            "audit/swap: and both arrived in the cell the gas arrived in");
      Check(TotalGerms(aw, 0) == 10000 && TotalGerms(aw, 1) == 20000,
            "audit/swap: with every germ of both still in the world");
    }

    {
      World aw;
      BuildDiseaseWorld(aw, elements, 6, 4);
      aw.SetMultiDisease(true);
      const size_t c = aw.Padded(static_cast<size_t>(2 + 2 * 6));
      two_disease_cell(aw, c);
      ClearCell(&aw, elements, c);
      NormalizeDiseaseSlots(&aw, diseases, c);
      Check(CellDiseaseCount(aw, c) == 0,
            "audit/clear: an evaporated cell keeps no disease in any slot");
      Check(TotalGerms(aw, 0) == 0 && TotalGerms(aw, 1) == 0,
            "audit/clear: and none of them is promoted back by the next normalisation");
    }

    {
      World aw;
      BuildDiseaseWorld(aw, elements, 6, 4);
      aw.SetMultiDisease(true);
      const size_t c = aw.Padded(static_cast<size_t>(2 + 2 * 6));
      two_disease_cell(aw, c);
      ClearCellDisease(&aw, c);
      NormalizeDiseaseSlots(&aw, diseases, c);
      Check(CellDiseaseCount(aw, c) == 0,
            "audit/cleardisease: ClearDisease means every disease, not the visible one");
    }

    {
      World aw;
      BuildDiseaseWorld(aw, elements, 6, 4);
      aw.SetMultiDisease(true);
      CellModContext cm;
      cm.w = &aw;
      cm.elements = &elements;
      cm.diseases = &diseases;
      const size_t c = aw.Padded(static_cast<size_t>(2 + 2 * 6));
      two_disease_cell(aw, c);
      SetCellDisease(cm, c, 2, 777);
      NormalizeDiseaseSlots(&aw, diseases, c);
      Check(CellDiseaseCount(aw, c) == 1,
            "audit/setdisease: an overwrite leaves the cell holding exactly what it wrote");
      Check(SlotIdx(aw, c, 0) == 2 && SlotCount(aw, c, 0) == 777,
            "audit/setdisease: and that is the disease and the count it was given");
    }

    // CLASS 1, ASSERTED AS SUCH. The audit's other class is the one deliberately left alone,
    // and leaving it alone is a claim too: a cell that KEEPS its contents and loses its
    // dominant disease must end up holding the rest, not nothing. This is the arm that would
    // fail if someone "tidied up" the class 1 sites by clearing the extra slots there too.
    {
      World aw;
      BuildDiseaseWorld(aw, elements, 6, 4);
      aw.SetMultiDisease(true);
      const size_t c = aw.Padded(static_cast<size_t>(2 + 2 * 6));
      two_disease_cell(aw, c);
      const uint8_t dominant = aw.DiseaseIdx(c);
      // The raw clear `StepGasPressure` performs when a pair transfer drains slot 0.
      aw.MutableDiseaseIdx(c) = 0xFF;
      aw.MutableDisease(c).count = 0;
      aw.MutableDisease(c).diseaseHash = 0;
      NormalizeDiseaseSlots(&aw, diseases, c);
      Check(CellDiseaseCount(aw, c) == 1,
            "audit/class1: a drained slot 0 leaves the cell holding the other disease");
      Check(aw.DiseaseIdx(c) != dominant && aw.DiseaseIdx(c) != 0xFF,
            "audit/class1: promoted into slot 0, where every vanilla reader can see it");
    }

    // ================================================================ the transfer half
    //
    // Once only slot 0 PARTICIPATED in a vanilla transfer: gas moved out of a
    // cell and carried the dominant disease with it while the other seven stayed behind in
    // matter that had left. These arms are white-box on purpose -- the facade means a
    // black-box germ total balances whether or not the extras moved, because whatever is
    // left gets promoted into slot 0 and the overlay looks right either way.

    // A snapshot of one cell's extra slots, in the layout `GasDiseaseSweepStartSlots` has, so
    // the transfer under test reads exactly the vector shape it reads in the sim.
    auto slot_snapshot = [&](const World& world) {
      std::vector<DiseaseSlotEntry> snap(
          world.PaddedCount() * static_cast<size_t>(kExtraDiseaseSlots));
      for (size_t pp = 0; pp < world.PaddedCount(); ++pp) {
        for (int sl = 1; sl < ext::kDiseaseSlots; ++sl) {
          snap[pp * static_cast<size_t>(kExtraDiseaseSlots) + static_cast<size_t>(sl - 1)] =
              world.DiseaseSlot(pp, sl);
        }
      }
      return snap;
    };
    // The count of one disease in one cell, over every slot. Distinct from `SlotCount`, which
    // needs to be told which slot to look in -- the whole point here is that the slot moves.
    auto germs_of = [&](const World& world, size_t c, uint8_t idx) {
      int32_t n = 0;
      for (int sl = 0; sl < ext::kDiseaseSlots; ++sl) {
        if (SlotIdx(world, c, sl) == idx) n += SlotCount(world, c, sl);
      }
      return n;
    };

    // Half the gas leaves, so half of BOTH diseases leaves with it -- and slot 0's half is
    // vanilla's own business, so this arm asserts only the extra slot and the conservation.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t src = tw.Padded(static_cast<size_t>(1 + 1 * 6));
      const size_t dst = tw.Padded(static_cast<size_t>(2 + 1 * 6));
      AddDiseaseToCell(&tw, diseases, src, 0, 10000);
      AddDiseaseToCell(&tw, diseases, src, 1, 20000);
      const uint8_t minor = SlotIdx(tw, src, 1);
      const int32_t minor_before = SlotCount(tw, src, 1);
      Check(minor != 0xFF && minor_before > 0,
            "transfer/gas: the source really has a second disease to move");
      const std::vector<DiseaseSlotEntry> snap = slot_snapshot(tw);
      TransferExtraDiseaseSlots(&tw, diseases, snap, src, dst, 0.5f);
      Check(germs_of(tw, dst, minor) == minor_before / 2,
            "transfer/gas: half the gas carries half of the disease that is not dominant");
      Check(germs_of(tw, src, minor) == minor_before - minor_before / 2,
            "transfer/gas: and the source keeps the other half");
      Check(TotalGerms(tw, minor) == minor_before,
            "transfer/gas: with no germ created or destroyed in the move");
      Check(germs_of(tw, dst, SlotIdx(tw, src, 0)) == 0 && CellDiseaseCount(tw, dst) == 1,
            "transfer/gas: and slot 0's own transfer is left to vanilla's line above it");
    }

    // A RELOAD OF THE SAME SIZE, AND THE SNAPSHOT IT USED TO INHERIT. Both slot snapshots are thread_local and outlive the grid
    // they were taken from, and a closed latch is exactly when `RefreshDiseaseSlotSnapshot`
    // keeps a correctly sized snapshot instead of copying. `Allocate` with the policy still ON
    // closes the latch, so before `SlotSnapshotEpoch` a load (or new world) of the same padded
    // size kept the previous grid's slots until the latch next opened -- and when it opened in
    // the middle of a sweep, `TransferExtraDiseaseSlots` priced that sweep's moves against
    // them. This arm failed all three of its last checks before the fix: the last one read
    // 800 germs becoming 40,000. It builds that sequence directly: snapshot taken, grid
    // reallocated, the sweep's own refresh, a cell overflowed mid-sweep, then the transfer.
    {
      constexpr size_t k = static_cast<size_t>(kExtraDiseaseSlots);
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t src = tw.Padded(static_cast<size_t>(1 + 1 * 6));
      const size_t dst = tw.Padded(static_cast<size_t>(2 + 1 * 6));
      auto refresh_both = [&]() {
        const World::PaddedRect& r0 = tw.PaddedRegion(0);
        RefreshDiseaseSlotSnapshot(DiseaseSweepStartSlots(), tw, 0, tw.PaddedWidth(),
                                   tw.PaddedHeight(), r0.x0, r0.y0, r0.x1, r0.y1);
        RefreshDiseaseSlotSnapshot(GasDiseaseSweepStartSlots(), tw, 0, tw.PaddedWidth(),
                                   tw.PaddedHeight(), r0.x0, r0.y0, r0.x1, r0.y1);
      };
      auto all_empty = [&](const std::vector<DiseaseSlotEntry>& snap) {
        for (const DiseaseSlotEntry& e : snap) {
          if (e.idx != 0xFF) return false;
        }
        return true;
      };
      WriteSlot(&tw, diseases, src, 0, 0, 90000, 0, 0.0f);
      WriteSlot(&tw, diseases, src, 1, 1, 80000, 0, 0.0f);
      refresh_both();
      // The positive control: without it a snapshot that never took anything passes the rest.
      Check(GasDiseaseSweepStartSlots().size() == tw.PaddedCount() * k &&
                GasDiseaseSweepStartSlots()[src * k].idx == 1 &&
                DiseaseSweepStartSlots()[src * k].idx == 1,
            "reload: the first grid's second disease is in both slot snapshots");

      BuildDiseaseWorld(tw, elements, 6, 4);  // Allocate, policy still on: the load path
      tw.SetMultiDisease(true);
      Check(!tw.DiseaseSlotsMaybeUsed(), "reload: the reallocated grid has used no slot");
      refresh_both();  // the sweep's own refresh, latch closed
      Check(all_empty(GasDiseaseSweepStartSlots()),
            "reload: the gas slot snapshot holds nothing from the grid it replaced");
      Check(all_empty(DiseaseSweepStartSlots()),
            "reload: the liquid slot snapshot holds nothing from the grid it replaced");

      // Mid-sweep: the cell overflows into slot 1 (opening the latch) after the refresh, then
      // is the source of a pair. Same two diseases, a hundredth of the counts.
      WriteSlot(&tw, diseases, src, 0, 0, 900, 0, 0.0f);
      WriteSlot(&tw, diseases, src, 1, 1, 800, 0, 0.0f);
      Check(tw.DiseaseSlotsMaybeUsed(), "reload: the mid-sweep overflow opened the latch");
      const int64_t before = TotalGerms(tw, 1);
      TransferExtraDiseaseSlots(&tw, diseases, GasDiseaseSweepStartSlots(), src, dst, 0.5f);
      Check(TotalGerms(tw, 1) == before,
            "reload: a mid-sweep overflow moves no germ that the grid did not hold");
      // Leave no stale snapshot behind for the arms after this one, whatever the result.
      DiseaseSweepStartSlots().clear();
      GasDiseaseSweepStartSlots().clear();
    }

    // THE ARM THAT PINS THE SNAPSHOT. `UpdatePressure` runs this block three times for one
    // source -- once per neighbour direction -- and each hit prices its fraction against the
    // START-of-substep count while decrementing the live one. Three quarter-hits off one
    // snapshot must therefore move three quarters of the starting count. Read the grid live
    // instead and the shares decay geometrically (a quarter, then a quarter of what is left),
    // which is both less than this and a different rate from the one slot 0 moves at.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t src = tw.Padded(static_cast<size_t>(1 + 2 * 6));
      const size_t dst = tw.Padded(static_cast<size_t>(2 + 2 * 6));
      AddDiseaseToCell(&tw, diseases, src, 0, 10000);
      AddDiseaseToCell(&tw, diseases, src, 1, 20000);
      const uint8_t minor = SlotIdx(tw, src, 1);
      const int32_t start = SlotCount(tw, src, 1);
      const std::vector<DiseaseSlotEntry> snap = slot_snapshot(tw);
      for (int hit = 0; hit < 3; ++hit) {
        TransferExtraDiseaseSlots(&tw, diseases, snap, src, dst, 0.25f);
      }
      const int32_t flat = 3 * (start / 4);
      Check(germs_of(tw, dst, minor) == flat,
            "transfer/gas: three quarter-hits off one snapshot move three flat quarters");
      Check(germs_of(tw, src, minor) == start - flat,
            "transfer/gas: and the source is left with exactly the remaining quarter");
    }

    // A snapshot entry the live cell no longer holds in slots 1..7 is SKIPPED, not guessed
    // at. This is what stops a disease being moved twice when it was promoted into slot 0
    // earlier in the same sweep: slot 0's own transfer already moves it.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t src = tw.Padded(static_cast<size_t>(1 + 3 * 6));
      const size_t dst = tw.Padded(static_cast<size_t>(2 + 3 * 6));
      AddDiseaseToCell(&tw, diseases, src, 0, 10000);
      AddDiseaseToCell(&tw, diseases, src, 1, 20000);
      const uint8_t minor = SlotIdx(tw, src, 1);
      const std::vector<DiseaseSlotEntry> snap = slot_snapshot(tw);
      // The disease leaves slots 1..7 between the snapshot and the transfer.
      ClearSlot(&tw, src, 1);
      TransferExtraDiseaseSlots(&tw, diseases, snap, src, dst, 1.0f);
      Check(germs_of(tw, dst, minor) == 0,
            "transfer/gas: a snapshot entry the cell no longer holds moves nothing");
      Check(TotalGerms(tw, minor) == 0,
            "transfer/gas: and invents no germs out of a stale snapshot row");
    }

    // The snapshot entry is matched to a live slot BY DISEASE INDEX. A cell that received
    // germs earlier in the same sweep has been renormalised, so snapshot slot 1 and live slot
    // 1 need not be the same disease, and a transfer keyed on the slot NUMBER would move the
    // wrong one at the wrong price.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t src = tw.Padded(static_cast<size_t>(3 + 1 * 6));
      const size_t dst = tw.Padded(static_cast<size_t>(4 + 1 * 6));
      // Three diseases, then the two extras exchanged behind the snapshot's back.
      WriteSlot(&tw, diseases, src, 0, 0, 30000, 0, 0.0f);
      WriteSlot(&tw, diseases, src, 1, 1, 20000, 0, 0.0f);
      WriteSlot(&tw, diseases, src, 2, 2, 8000, 0, 0.0f);
      const std::vector<DiseaseSlotEntry> snap = slot_snapshot(tw);
      SwapSlots(&tw, diseases, src, 1, 2);
      Check(SlotIdx(tw, src, 1) == 2 && SlotIdx(tw, src, 2) == 1,
            "transfer/gas: the live slots really did move under the snapshot");
      TransferExtraDiseaseSlots(&tw, diseases, snap, src, dst, 0.5f);
      Check(germs_of(tw, dst, 1) == 10000,
            "transfer/gas: a reordered slot is still found, and priced from ITS snapshot row");
      Check(germs_of(tw, dst, 2) == 4000,
            "transfer/gas: and so is the one it changed places with");
    }

    // Draining a slot in the middle leaves no HOLE. Every other reader of these slots --
    // `ClearExtraDiseaseSlots`, `SwapExtraDiseaseSlots`, `GrowCellMulti`, `AgeCellMulti` --
    // stops at the first empty one, so a hole silently hides everything past it.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t src = tw.Padded(static_cast<size_t>(3 + 2 * 6));
      const size_t dst = tw.Padded(static_cast<size_t>(4 + 2 * 6));
      WriteSlot(&tw, diseases, src, 0, 0, 30000, 0, 0.0f);
      WriteSlot(&tw, diseases, src, 1, 1, 100, 0, 0.0f);
      WriteSlot(&tw, diseases, src, 2, 2, 50000, 0, 0.0f);
      const std::vector<DiseaseSlotEntry> snap = slot_snapshot(tw);
      // Slot 1 drains outright; slot 2 keeps almost all of itself.
      TransferExtraDiseaseSlots(&tw, diseases, snap, src, dst, 1.0f);
      Check(SlotIdx(tw, src, 1) == 0xFF,
            "transfer/compact: a fully drained middle slot leaves the prefix");
      Check(CellDiseaseCount(tw, src) == 1,
            "transfer/compact: and nothing is hidden behind the hole it would have left");
      Check(germs_of(tw, dst, 1) == 100 && germs_of(tw, dst, 2) == 50000,
            "transfer/compact: both extras arrived whole at the destination");
    }

    // ---------------------------------------------------------------- DoSublimation's shape
    //
    // Its delivery OVERWRITES the free cell's disease rather than merging into it, so the
    // slot-aware half overwrites all eight. That is also the defect an earlier
    // audit missed at this site: leaving the destination's minor diseases standing under a
    // freshly overwritten slot 0 makes the survivors of a cell that no longer exists into the
    // dominant disease of the one that replaced it.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t solid = tw.Padded(static_cast<size_t>(1 + 1 * 6));
      const size_t free = tw.Padded(static_cast<size_t>(2 + 1 * 6));
      WriteSlot(&tw, diseases, solid, 0, 0, 40000, 0, 0.0f);
      WriteSlot(&tw, diseases, solid, 1, 1, 8000, 0, 0.0f);
      // What the free cell held before the sublimate landed on it -- TWO extras against the
      // solid's one, so the trailing clear has something to do that the copy itself does not.
      WriteSlot(&tw, diseases, free, 0, 2, 999, 0, 0.0f);
      WriteSlot(&tw, diseases, free, 1, 3, 777, 0, 0.0f);
      WriteSlot(&tw, diseases, free, 2, 4, 555, 0, 0.0f);
      CopyExtraDiseaseSlotsScaled(&tw, solid, free, 0.25f);
      Check(germs_of(tw, free, 3) == 0 && germs_of(tw, free, 4) == 0,
            "transfer/sublimate: the overwritten cell keeps none of its own minor diseases");
      Check(germs_of(tw, free, 1) == 2000,
            "transfer/sublimate: and takes the solid's, at the share the mass took");
      Check(SlotIdx(tw, free, 0) == 2,
            "transfer/sublimate: with slot 0 left to vanilla's own overwrite");
    }

    // The solid pays its share on BOTH exits, including the merge exit where the germs are
    // never delivered anywhere -- because that is what slot 0 does there. A germ that
    // survives a sublimation purely for sitting in slot 3 would be a policy-on divergence in
    // the one place nobody would look for one.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t solid = tw.Padded(static_cast<size_t>(1 + 2 * 6));
      WriteSlot(&tw, diseases, solid, 0, 0, 40000, 0, 0.0f);
      WriteSlot(&tw, diseases, solid, 1, 1, 8000, 0, 0.0f);
      DrainExtraDiseaseSlots(&tw, solid, 0.25f);
      Check(germs_of(tw, solid, 1) == 6000,
            "transfer/sublimate: the merge exit still takes the extras' share out of the solid");
      Check(TotalGerms(tw, 1) == 6000,
            "transfer/sublimate: and destroys it, exactly as it destroys slot 0's");
    }

    // --------------------------------------------------------------------- the consumer
    //
    // Through the real `RemoveMassFromCell`, not a helper, because the ORDER is the thing
    // that can go wrong: `ClearCellDisease` fires a line later and clears every slot, so
    // extras taken after it would be reported as nothing and destroyed as everything.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t c = tw.Padded(static_cast<size_t>(2 + 2 * 6));
      WriteSlot(&tw, diseases, c, 0, 0, 40000, 0, 0.0f);
      WriteSlot(&tw, diseases, c, 1, 1, 8000, 0, 0.0f);
      WriteSlot(&tw, diseases, c, 2, 2, 400, 0, 0.0f);
      ConsumedMassInfo info{};
      info.diseaseIdx = 0xFF;
      float remaining = 0.5f;  // half the cell's 1.0 kg
      tw.ExtraDiseaseBeginConsume();
      RemoveMassFromCell(&tw, elements, diseases, &remaining, tw.Phase(c).element, &info, c);
      tw.ExtraDiseaseEndConsume(ext::kPayloadConsumerElementConsumer, 42);
      const std::vector<ext::ExtraDiseaseConsumed>& rec = tw.ExtraDiseaseConsumedRecords();
      Check(rec.size() == 2,
            "transfer/consume: one record per disease the report has no field for");
      int32_t got1 = 0, got2 = 0;
      bool keyed = true;
      bool dominant_reported = false;
      for (const ext::ExtraDiseaseConsumed& r : rec) {
        if (r.kind != ext::kPayloadConsumerElementConsumer || r.id != 42) keyed = false;
        if (r.diseaseIdx == 1) got1 = r.count;
        if (r.diseaseIdx == 2) got2 = r.count;
        if (r.diseaseIdx == 0) dominant_reported = true;
      }
      Check(keyed, "transfer/consume: keyed by the consumer that took them");
      Check(got1 == 4000 && got2 == 200,
            "transfer/consume: reporting the share of each that the mass took");
      Check(!dominant_reported,
            "transfer/consume: and NOT the dominant one, which ConsumedMassInfo already carries");
      Check(info.diseaseIdx == 0 && info.diseaseCount == 20000,
            "transfer/consume: which it does, unchanged, exactly as it did before this");
      Check(germs_of(tw, c, 1) == 4000 && germs_of(tw, c, 2) == 200,
            "transfer/consume: the cell is left holding what the consumer did not take");
    }

    // A consumer nobody will hear back from. The germs are still gone -- vanilla destroys
    // germs at a consumer every day -- but there is no route to report them on, and inventing
    // a cell to put them back in would be worse than the silence.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      tw.SetMultiDisease(true);
      const size_t c = tw.Padded(static_cast<size_t>(3 + 2 * 6));
      WriteSlot(&tw, diseases, c, 0, 0, 40000, 0, 0.0f);
      WriteSlot(&tw, diseases, c, 1, 1, 8000, 0, 0.0f);
      tw.ExtraDiseaseConsumedRecords().clear();
      ConsumedMassInfo info{};
      info.diseaseIdx = 0xFF;
      float remaining = 0.5f;
      tw.ExtraDiseaseBeginConsume();
      RemoveMassFromCell(&tw, elements, diseases, &remaining, tw.Phase(c).element, &info, c);
      tw.ExtraDiseaseEndConsume(ext::kPayloadConsumerMassConsumption, -1);
      Check(tw.ExtraDiseaseConsumedRecords().empty(),
            "transfer/consume: a consumer with no callback is reported to nobody");
      Check(germs_of(tw, c, 1) == 4000,
            "transfer/consume: and the germs it took are gone all the same");
    }

    // ------------------------------------- the hand-off half
    //
    // Where the game is handed a record with room for one disease -- an ore record or a
    // falling-liquid record -- the cell's OTHER diseases go out on the same stream as a
    // consumer's, keyed by a hand-off kind and the record's game cell, and the source pays the
    // same share of each. The headless suites never reach a hand-off site (a headless sim
    // refuses every falling liquid), so this is the helpers' contract; the sites are one call
    // each and the twin arm in bench proves the grid half.
    {
      World hw;
      BuildDiseaseWorld(hw, elements, 6, 4);
      hw.SetMultiDisease(true);
      const size_t c = hw.Padded(static_cast<size_t>(3 + 2 * 6));
      WriteSlot(&hw, diseases, c, 0, 0, 50000, 0, 0.0f);
      WriteSlot(&hw, diseases, c, 1, 1, 8000, 0, 0.0f);
      WriteSlot(&hw, diseases, c, 2, 2, 301, 0, 0.0f);
      hw.ExtraDiseaseConsumedRecords().clear();
      ExtraGerms g;
      LoadExtraGermsLive(hw, c, &g);
      Check(g.n == 2, "hand-off: the live load sees the two diseases past the dominant one");
      int32_t share[ext::kDiseaseSlots - 1] = {};
      ShareExtraGerms(g, 0.25f, share);
      HandOffExtraGerms(&hw, ext::kExtraDiseaseHandedOffOre, 77, g, share);
      PayExtraGerms(&hw, c, g, share);
      const std::vector<ext::ExtraDiseaseConsumed>& rec = hw.ExtraDiseaseConsumedRecords();
      int32_t got1 = 0, got2 = 0;
      bool keyed = rec.size() == 2;
      for (const ext::ExtraDiseaseConsumed& r : rec) {
        if (r.kind != ext::kExtraDiseaseHandedOffOre || r.id != 77) keyed = false;
        if (r.diseaseIdx == 1) got1 = r.count;
        if (r.diseaseIdx == 2) got2 = r.count;
      }
      Check(keyed, "hand-off: one row per extra disease, kind ore, id the record's game cell");
      Check(got1 == 2000 && got2 == 75,
            "hand-off: each the truncated share slot 0's rule gives, (int)(0.25 * count)");
      Check(germs_of(hw, c, 1) == 6000 && germs_of(hw, c, 2) == 226 &&
                germs_of(hw, c, 0) == 50000,
            "hand-off: the source pays exactly what left, and slot 0 is the caller's business");

      // The whole-cell form: every germ of every extra disease, and a share that empties a
      // slot closes the hole so the occupied prefix stays contiguous (invariant (a)).
      hw.ExtraDiseaseConsumedRecords().clear();
      LoadExtraGermsLive(hw, c, &g);
      HandOffExtraGerms(&hw, ext::kExtraDiseaseHandedOffFallingLiquid, 5, g, g.count);
      PayExtraGerms(&hw, c, g, g.count);
      int64_t handed = 0;
      for (const ext::ExtraDiseaseConsumed& r : hw.ExtraDiseaseConsumedRecords()) {
        if (r.kind == ext::kExtraDiseaseHandedOffFallingLiquid && r.id == 5) handed += r.count;
      }
      Check(handed == 6226 && SlotIdx(hw, c, 1) == 0xFF,
            "hand-off: whole, as a falling-liquid record: all 6226 germs, and the slots emptied");

      // Policy off: nothing loads, nothing is reported, nothing is paid.
      World ow;
      BuildDiseaseWorld(ow, elements, 6, 4);
      AddDiseaseToCell(&ow, diseases, ow.Padded(static_cast<size_t>(3 + 2 * 6)), 0, 50000);
      ExtraGerms og;
      LoadExtraGermsLive(ow, ow.Padded(static_cast<size_t>(3 + 2 * 6)), &og);
      Check(og.n == 0 && ow.ExtraDiseaseConsumedRecords().empty(),
            "hand-off: with the policy off the load is empty and the stream stays silent");
    }

    // ------------------------------------------------- what the ABI's read hands back
    //
    // `SIM_ExtReadCellDiseases` is four lines of argument checking around `ReadCellDiseases`,
    // and this is the walk itself: the order, and the sizing contract that lets a caller ask
    // how big a buffer it needs before it owns one. vftest owns the export's boundary
    // behaviour -- the null buffer, the out-of-range cell, the policy round-trip -- because
    // those need a loaded DLL, and none of them can see a cell with three diseases in it.
    {
      World rw;
      BuildDiseaseWorld(rw, elements, 6, 4);
      rw.SetMultiDisease(true);
      const size_t c = rw.Padded(static_cast<size_t>(2 + 1 * 6));
      AddDiseaseToCell(&rw, diseases, c, 0, 10000);
      AddDiseaseToCell(&rw, diseases, c, 1, 20000);
      AddDiseaseToCell(&rw, diseases, c, 2, 300);
      ext::ExtCellDisease rows[ext::kDiseaseSlots];
      memset(rows, 0x5A, sizeof(rows));
      const int32_t n = ReadCellDiseases(rw, c, rows, ext::kDiseaseSlots);
      Check(n == 3, "abi/read: a cell holding three diseases reports three");
      Check(rows[0].diseaseIdx == SlotIdx(rw, c, 0) && rows[0].count == SlotCount(rw, c, 0),
            "abi/read: dominant first, which is invariant (b) and not a sort done here");
      bool ordered = true;
      for (int32_t i = 0; i < n; ++i) {
        if (rows[i].diseaseIdx != SlotIdx(rw, c, static_cast<int>(i)) ||
            rows[i].count != SlotCount(rw, c, static_cast<int>(i)) ||
            rows[i].infest != SlotInfest(rw, c, static_cast<int>(i))) {
          ordered = false;
        }
      }
      Check(ordered, "abi/read: and every row after it is that slot, field for field");

      // THE SIZING CONTRACT. A buffer too small does not truncate the ANSWER, only the copy.
      memset(rows, 0x5A, sizeof(rows));
      Check(ReadCellDiseases(rw, c, rows, 1) == 3,
            "abi/read: a buffer with room for one still reports three -- the return sizes the "
            "buffer, it does not report the copy");
      Check(rows[0].diseaseIdx == SlotIdx(rw, c, 0),
            "abi/read: the one row it had room for is the dominant one");
      Check(reinterpret_cast<const unsigned char*>(&rows[1])[0] == 0x5A,
            "abi/read: and it wrote nothing past the room it was given");
      Check(ReadCellDiseases(rw, c, nullptr, 0) == 3,
            "abi/read: a null buffer counts without copying");

      // A clean cell, and a cell whose only disease is slot 0, both with the policy ON.
      const size_t clean = rw.Padded(static_cast<size_t>(4 + 1 * 6));
      Check(ReadCellDiseases(rw, clean, rows, ext::kDiseaseSlots) == 0,
            "abi/read: a clean cell reports nothing");
      const size_t one = rw.Padded(static_cast<size_t>(4 + 2 * 6));
      AddDiseaseToCell(&rw, diseases, one, 1, 55);
      Check(ReadCellDiseases(rw, one, rows, ext::kDiseaseSlots) == 1 && rows[0].count == 55,
            "abi/read: and a cell with one reports one, whatever the slot count says");
    }

    // The same read with the policy OFF, which is the case a caller must not need a second
    // code path for: one slot, and the walk collapses onto the legacy arrays.
    {
      World rw;
      BuildDiseaseWorld(rw, elements, 6, 4);
      const size_t c = rw.Padded(static_cast<size_t>(2 + 1 * 6));
      AddDiseaseToCell(&rw, diseases, c, 0, 10000);
      ext::ExtCellDisease rows[ext::kDiseaseSlots];
      Check(ReadCellDiseases(rw, c, rows, ext::kDiseaseSlots) == 1 && rows[0].diseaseIdx == 0 &&
                rows[0].count == 10000,
            "abi/read: with the policy off the same call reads slot 0 out of the legacy arrays");
    }

    // THE POLICY-OFF CLAIM, made where it can be checked rather than argued. Every helper
    // this commit adds is called unconditionally from a vanilla code path, so each one has to
    // return on its first test with the policy off -- and with it ON but nothing overflowed,
    // which is the case the monotone latch covers and the common one by design.
    {
      World tw;
      BuildDiseaseWorld(tw, elements, 6, 4);
      const size_t a = tw.Padded(static_cast<size_t>(1 + 1 * 6));
      const size_t b = tw.Padded(static_cast<size_t>(2 + 1 * 6));
      AddDiseaseToCell(&tw, diseases, a, 0, 10000);
      const std::vector<DiseaseSlotEntry> empty;
      TransferExtraDiseaseSlots(&tw, diseases, empty, a, b, 1.0f);
      CopyExtraDiseaseSlotsScaled(&tw, a, b, 1.0f);
      DrainExtraDiseaseSlots(&tw, a, 1.0f);
      ConsumeExtraDiseaseSlots(&tw, a, 1.0f);
      Check(tw.DiseaseIdx(a) == 0 && tw.Disease()[a].count == 10000,
            "transfer/off: with the policy off every new helper leaves the cell alone");
      Check(tw.DiseaseIdx(b) == 0xFF,
            "transfer/off: and puts nothing into the cell it would have moved germs to");

      World lw;
      BuildDiseaseWorld(lw, elements, 6, 4);
      lw.SetMultiDisease(true);
      const size_t la = lw.Padded(static_cast<size_t>(1 + 1 * 6));
      const size_t lb = lw.Padded(static_cast<size_t>(2 + 1 * 6));
      AddDiseaseToCell(&lw, diseases, la, 0, 10000);
      Check(!lw.DiseaseSlotsMaybeUsed(),
            "transfer/off: one disease a cell never opens the latch");
      const std::vector<DiseaseSlotEntry> snap = slot_snapshot(lw);
      TransferExtraDiseaseSlots(&lw, diseases, snap, la, lb, 1.0f);
      CopyExtraDiseaseSlotsScaled(&lw, la, lb, 1.0f);
      DrainExtraDiseaseSlots(&lw, la, 1.0f);
      ConsumeExtraDiseaseSlots(&lw, la, 1.0f);
      Check(!lw.DiseaseSlotsMaybeUsed(),
            "transfer/off: and the latch is still shut after all four have been called");
      Check(lw.DiseaseIdx(la) == 0 && lw.Disease()[la].count == 10000 &&
                lw.DiseaseIdx(lb) == 0xFF,
            "transfer/off: policy on, nothing overflowed, and nothing moved");
    }
  }
}

void TestLatentEnergyOfTransition() {
  printf("\n=== planetary latent accumulator: vaporization, fusion, and both ===\n");
  constexpr uint16_t kGasCO2 = 1, kLiqCO2 = 2, kLiqN2 = 3, kSolid = 4;
  // CO2's physical values at the registry's 44.01 g/mol, rounded: 15,420 J/mol and 9,019 J/mol.
  constexpr double kVap = 350000.0;
  constexpr double kFus = 205000.0;
  constexpr float kMass = 2.0f;

  World w;
  w.Allocate(3, 3);
  const int32_t px = 1 + 1, py = 1 + 1;
  const size_t mid = w.Padded(1 + 1 * 3);
  std::vector<uint8_t> sky(9, 255);

  auto energy = [&](const ElementTable& table, uint16_t was, uint16_t now) {
    w.Phase(mid).element = now;
    w.Phase(mid).mass = kMass;
    w.Phase(mid).temperature = 200.0f;
    return LatentEnergyOfTransition(w, table, mid, was, px, py, 3, 3, sky);
  };
  auto near = [](double got, double want) {
    return want == 0.0 ? got == 0.0 : std::fabs(got - want) <= std::fabs(want) * 1.0e-6;
  };

  // Liquid CO2 freezes in this table (element 4), so all six branches are reachable.
  ElementTable table = MakeCondensationTable(/*liquid_co2_freezes=*/true);
  WriteCurve(table, kGasCO2, kCO2CurveA, kCO2CurveB, 217.82f, 266.31f, static_cast<float>(kVap));
  WriteCurve(table, kLiqCO2, kCO2CurveA, kCO2CurveB, 217.82f, 266.31f, static_cast<float>(kVap));

  // -------- CONTROL FIRST: the curve alone, which is what every framework before this one pushes.
  Check(!table.AnyLatentFusion(), "a table with curves and no fusion entry reports no fusion");
  Check(near(energy(table, kGasCO2, kLiqCO2), kMass * kVap),
        "condensation is billed its vaporization exactly as before");
  Check(energy(table, kLiqCO2, kSolid) == 0.0,
        "with no sim.latent_fusion a freeze contributes NOTHING, not the vaporization number");
  Check(energy(table, kGasCO2, kSolid) == 0.0,
        "and a deposition is not billed its vaporization half alone: a latent heat that is not "
        "fully described is not guessed at");

  // -------- Fusion described on every member, as `SendPhaseData` pushes it.
  for (uint16_t id : {kGasCO2, kLiqCO2, kSolid}) {
    table.MutableAttributes().WriteF32(table.LatentFusionAttribute(), id,
                                       static_cast<float>(kFus));
  }
  Check(table.AnyLatentFusion(), "and once written, the table reports it");
  float read_back = 0.0f;
  Check(table.LatentFusionOf(kLiqCO2, &read_back) && read_back == static_cast<float>(kFus),
        "LatentFusionOf reads the value back off the element");
  Check(!table.LatentFusionOf(kLiqN2, &read_back),
        "and reports ABSENT, not zero, for an element nobody described");

  struct Arm { const char* name; uint16_t was; uint16_t now; double want; };
  const Arm arms[] = {
      {"gas -> liquid   +m*L_vap", kGasCO2, kLiqCO2, kMass * kVap},
      {"liquid -> gas   -m*L_vap", kLiqCO2, kGasCO2, -kMass * kVap},
      {"liquid -> solid +m*L_fus", kLiqCO2, kSolid, kMass * kFus},
      {"solid -> liquid -m*L_fus", kSolid, kLiqCO2, -kMass * kFus},
      {"gas -> solid    +m*(L_vap+L_fus)", kGasCO2, kSolid, kMass * (kVap + kFus)},
      {"solid -> gas    -m*(L_vap+L_fus)", kSolid, kGasCO2, -kMass * (kVap + kFus)},
  };
  for (const Arm& a : arms) {
    const double got = energy(table, a.was, a.now);
    printf("  %-34s %+.6g J (hand %+.6g J)\n", a.name, got, a.want);
    Check(near(got, a.want), a.name);
  }

  // -------- READ OFF THE NON-SOLID MEMBER. A different fusion value on the solid must not move
  // a freeze or a melt; a different one on the gas must move only the gas <-> solid pair.
  table.MutableAttributes().WriteF32(table.LatentFusionAttribute(), kSolid, 1.0f);
  Check(near(energy(table, kLiqCO2, kSolid), kMass * kFus) &&
            near(energy(table, kSolid, kLiqCO2), -kMass * kFus),
        "a freeze and a melt read fusion off the LIQUID, never the solid");
  table.MutableAttributes().WriteF32(table.LatentFusionAttribute(), kGasCO2, 1000.0f);
  Check(near(energy(table, kGasCO2, kSolid), kMass * (kVap + 1000.0)) &&
            near(energy(table, kLiqCO2, kSolid), kMass * kFus),
        "a deposition reads fusion off the GAS, and that leaves the liquid's freeze alone");

  // -------- THE SKY GATE IS UNCHANGED for the new branches: weighted by the lit fraction, zero
  // when shaded.
  sky[1 * 3 + 1] = 51;  // 51/255 = 0.2
  Check(near(energy(table, kLiqCO2, kSolid), kMass * kFus * (51.0 / 255.0)),
        "a freeze under a partial sky is weighted by the lit fraction, as a condensation is");
  sky[1 * 3 + 1] = 0;
  Check(energy(table, kLiqCO2, kSolid) == 0.0, "and a shaded freeze is not the planet's at all");
}


// ---------------------------------------------------------------- what caps a column
//
// Effervescence (`sim/effervescence.h`) reads the pressure on a column from the cell above it. The
// liquid kernel moves water a whole cell per substep and leaves the cell it vacated empty until
// gas flows back, so a pond under a full atmosphere shows a VACUUM cap for a few substeps at a
// time, and read at 0 Pa that gap would fizz water nowhere near saturated. (In a live dissolving
// test the census found this case rare -- 3 of 2210 false fizzes -- and a thin-gas cap the rest,
// which `TestEffervescenceThinPocket` covers.) Three two-cell columns of the same liquid, same
// temperature, same load, differing only in their cap:
//
//   x 1  GAS       gas directly above
//   x 4  BORROWED  an empty cell above, gas beside it and above it
//   x 7  VACUUM    an empty cell above, nothing beside or above it
//
// The kernel is driven directly, one pass, so no liquid kernel can refill the gap first -- the
// only way to hold a gap still long enough to test the rule on it.
void TestEffervescenceCap() {
  printf("\n=== effervescence: a cap holding no gas is weighed by its neighbours ===\n");
  ElementTable table = MakeCondensationTable();
  constexpr uint16_t kGasCO2 = 1, kLiq = 2, kSolid = 4;
  constexpr int32_t W = 9, H = 6;
  constexpr float kT = 300.0f, kGasKg = 1.8f, kLiqKg = 1000.0f;
  constexpr float kH = 3.3e-4f, kVantHoff = 2400.0f, kMolar = 0.044f;

  // The surface pressure every non-vacuum column should see: 1.8 kg of CO2 over one cubic
  // metre (the liquid under it is a full 1000 kg at 1000 kg/m3, so it adds no free volume).
  const float gas_pa = kGasKg / kMolar * g_tunables.gas_constant_r * kT / 1.0f;
  const float henry = kH * std::exp(kVantHoff * (1.0f / kT - 1.0f / g_tunables.fizz_reference_k));

  struct Result {
    float by_col[3] = {0.0f, 0.0f, 0.0f};
    double census[ext::kEffervescenceCensusFields] = {};
    double released = 0.0;
  };
  auto run = [&](float load_x_top) -> Result {
    Result out;
    World w;
    w.Allocate(W, H);
    auto set = [&](int x, int y, uint16_t el, float kg) {
      PhaseEntry& e = w.Phase(w.Padded(static_cast<size_t>(x + y * W)));
      e.element = el;
      e.mass = kg;
      e.temperature = kT;
    };
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        // Solid under the cap row everywhere but the three columns; gas over the left two
        // thirds of the cap row and above; vacuum over the right third.
        if (y < 2) set(x, y, kSolid, 1000.0f);
        else if (x <= 5) set(x, y, kGasCO2, kGasKg);
        else set(x, y, kVacuum, 0.0f);
      }
    }
    const int cols[3] = {1, 4, 7};
    // The top cell's static capacity, which is what the load is a multiple of.
    const float top_pa = gas_pa + 0.5f * kLiqKg * g_tunables.standard_gravity;
    const float load = load_x_top * henry * top_pa * kMolar * 1.0f;
    float* d = w.DissolvedMassData();
    for (int c : cols) {
      for (int y = 0; y < 2; ++y) {
        set(c, y, kLiq, kLiqKg);
        d[w.Padded(static_cast<size_t>(c + y * W)) * ext::kDissolvedGasLanes] = load;
      }
    }
    set(4, 2, kVacuum, 0.0f);  // the gap: vacuum, with gas at (3,2), (5,2) and (4,3)
    w.ExtCells().NoteNonzero(w.DissolvedMassProperty());

    World::Effervescence& cfg = w.MutableEffervescenceConfig();
    cfg.enabled = true;
    cfg.margin = 0.10f;
    cfg.rate_per_second = 0.10f;
    cfg.period_seconds = 1.0f;
    cfg.min_release_kg = 0.0f;
    cfg.lane_henry[0] = kH;
    cfg.lane_vant_hoff_k[0] = kVantHoff;
    cfg.lane_molar_kg[0] = kMolar;
    cfg.solvent_count = 1;
    cfg.solvent_element[0] = kLiq;
    cfg.solvent_factor[0] = 1.0f;
    cfg.solvent_density[0] = 1000.0f;

    StepEffervescence(&w, table, 1.0f);
    for (const ext::LiquidPayloadReleased& r : w.PayloadReleased()) {
      const int x = r.cell % W;
      const int k = x == 1 ? 0 : x == 4 ? 1 : x == 7 ? 2 : -1;
      if (k >= 0) out.by_col[k] += r.amount;
      out.released += r.amount;
    }
    for (int i = 0; i < ext::kEffervescenceCensusFields; ++i) {
      out.census[i] = w.EffervescenceConfig().census[i];
    }
    return out;
  };

  // (a) Half of saturation: under gas it holds, in the gap it must hold too, under vacuum it
  // must go.
  const Result half = run(0.5f);
  printf("  load 0.5x: released gas %.4f g, borrowed %.4f g, vacuum %.4f g\n",
         half.by_col[0] * 1000.0f, half.by_col[1] * 1000.0f, half.by_col[2] * 1000.0f);
  printf("  census: passes %.0f, columns gas/borrowed/vacuum/confined %.0f/%.0f/%.0f/%.0f, "
         "fizzing cells %.0f/%.0f/%.0f\n",
         half.census[ext::kEffervescenceCensusPasses],
         half.census[ext::kEffervescenceCensusColumnsGas],
         half.census[ext::kEffervescenceCensusColumnsBorrowed],
         half.census[ext::kEffervescenceCensusColumnsVacuum],
         half.census[ext::kEffervescenceCensusColumnsConfined],
         half.census[ext::kEffervescenceCensusFizzGas],
         half.census[ext::kEffervescenceCensusFizzBorrowed],
         half.census[ext::kEffervescenceCensusFizzVacuum]);
  Check(half.by_col[0] == 0.0f, "half-saturated liquid under gas does not fizz");
  Check(half.by_col[1] == 0.0f,
        "and neither does the same liquid under an EMPTY cell with gas beside it -- the gap a "
        "sloshing pond leaves is weighed at its neighbours' pressure, not at 0 Pa");
  Check(half.by_col[2] > 0.0f,
        "but under genuine vacuum, with no gas beside or above the cap, it degasses");
  Check(half.census[ext::kEffervescenceCensusPasses] == 1.0 &&
            half.census[ext::kEffervescenceCensusColumnsGas] == 1.0 &&
            half.census[ext::kEffervescenceCensusColumnsBorrowed] == 1.0 &&
            half.census[ext::kEffervescenceCensusColumnsVacuum] == 1.0,
        "the census sorts the three columns into gas, borrowed and vacuum, one pass");
  Check(half.census[ext::kEffervescenceCensusFizzGas] == 0.0 &&
            half.census[ext::kEffervescenceCensusFizzBorrowed] == 0.0 &&
            half.census[ext::kEffervescenceCensusFizzVacuum] == 2.0,
        "and counts both vacuum-capped cells as the only fizzing cells");
  Check(std::fabs(half.census[ext::kEffervescenceCensusKgVacuum] - half.released) < 1e-9,
        "and its kilograms are exactly what went out on the released stream");

  // (b) Twice saturation: now all three fizz, and the gap column must release EXACTLY what the
  // gas column does -- the borrowed pressure is the neighbour's, not an approximation of it.
  const Result twice = run(2.0f);
  printf("  load 2x: released gas %.6f g, borrowed %.6f g, vacuum %.6f g\n",
         twice.by_col[0] * 1000.0f, twice.by_col[1] * 1000.0f, twice.by_col[2] * 1000.0f);
  Check(twice.by_col[0] > 0.0f, "twice-saturated liquid under gas fizzes");
  Check(twice.by_col[1] == twice.by_col[0],
        "and the gap column releases exactly what the gas column does");
  Check(twice.by_col[2] > twice.by_col[0],
        "and the vacuum column more than either");
  Check(twice.census[ext::kEffervescenceCensusFizzBorrowed] == 2.0 &&
            std::fabs(twice.census[ext::kEffervescenceCensusKgBorrowed] - twice.by_col[1]) < 1e-6,
        "and the census books the gap column's release as borrowed");
}

// ---------------------------------------------------------------- a thin pocket reads its column
//
// What a live dissolving test's census found behind 2207 of 2210 false fizzes: the cell capping the
// water held a few GRAMS of CO2 -- the pocket the falling water had vacated, which ONI's gas
// spreading had not yet refilled from the full cells right above it -- and read alone it put the
// surface at a few hundred pascals. The surface now pools the gas column above the cap
// (`FizzSurfacePressure`, Stationeers' `Room.CacheRoomData` on a bounded column). Three two-cell
// columns of the same liquid, same load, differing only above the surface:
//
//   x 1  POCKET   7.9 g of CO2 in the cap, 1.8 kg in every cell above it
//   x 4  FULL     1.8 kg in the cap and above
//   x 7  SEALED   7.9 g in the cap and a solid lid right above it: the pocket IS the gas
void TestEffervescenceThinPocket() {
  printf("\n=== effervescence: a thin pocket is read with the gas column above it ===\n");
  ElementTable table = MakeCondensationTable();
  constexpr uint16_t kGasCO2 = 1, kLiq = 2, kSolid = 4;
  constexpr int32_t W = 9, H = 14;
  constexpr float kT = 300.0f, kGasKg = 1.8f, kPocketKg = 0.0079f, kLiqKg = 1000.0f;
  constexpr float kH = 3.3e-4f, kVantHoff = 2400.0f, kMolar = 0.044f;
  const float henry = kH * std::exp(kVantHoff * (1.0f / kT - 1.0f / g_tunables.fizz_reference_k));
  const float full_pa = kGasKg / kMolar * g_tunables.gas_constant_r * kT;

  World w;
  w.Allocate(W, H);
  auto set = [&](int x, int y, uint16_t el, float kg) {
    PhaseEntry& e = w.Phase(w.Padded(static_cast<size_t>(x + y * W)));
    e.element = el;
    e.mass = kg;
    e.temperature = kT;
  };
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      if (y < 2) set(x, y, kSolid, 1000.0f);
      else set(x, y, kGasCO2, kGasKg);
    }
  }
  const int cols[3] = {1, 4, 7};
  const float top_pa = full_pa + 0.5f * kLiqKg * g_tunables.standard_gravity;
  const float load = 0.5f * henry * top_pa * kMolar * 1.0f;  // half of saturation under FULL gas
  float* d = w.DissolvedMassData();
  for (int c : cols) {
    for (int y = 0; y < 2; ++y) {
      set(c, y, kLiq, kLiqKg);
      d[w.Padded(static_cast<size_t>(c + y * W)) * ext::kDissolvedGasLanes] = load;
    }
  }
  set(1, 2, kGasCO2, kPocketKg);
  set(7, 2, kGasCO2, kPocketKg);
  set(7, 3, kSolid, 1000.0f);
  // Past the pooling bound of the pocket column: 1000x the gas, which must not be counted.
  for (int y = 2 + g_tunables.fizz_surface_column_cells; y < H; ++y) {
    set(1, y, kGasCO2, 1000.0f * kGasKg);
  }
  w.ExtCells().NoteNonzero(w.DissolvedMassProperty());

  World::Effervescence& cfg = w.MutableEffervescenceConfig();
  cfg.enabled = true;
  cfg.margin = 0.10f;
  cfg.rate_per_second = 0.10f;
  cfg.period_seconds = 1.0f;
  cfg.min_release_kg = 0.0f;
  cfg.lane_henry[0] = kH;
  cfg.lane_vant_hoff_k[0] = kVantHoff;
  cfg.lane_molar_kg[0] = kMolar;
  cfg.solvent_count = 1;
  cfg.solvent_element[0] = kLiq;
  cfg.solvent_factor[0] = 1.0f;
  cfg.solvent_density[0] = 1000.0f;

  // The readings themselves, against the ideal gas by hand.
  const float* dm = w.DissolvedMassData();
  const float pocket_alone = FizzGasPressure(w, cfg, table, w.Padded(1 + 2 * W), dm);
  // `FizzSurfacePressure` takes PADDED coordinates, as the kernel's walk does.
  auto pooled_at = [&](int x, int y) {
    const size_t p = w.Padded(static_cast<size_t>(x + y * W));
    const size_t pw = static_cast<size_t>(w.PaddedWidth());
    return FizzSurfacePressure(w, cfg, table, static_cast<int32_t>(p % pw),
                               static_cast<int32_t>(p / pw), dm);
  };
  const float pocket_pooled = pooled_at(1, 2);
  const float full_pooled = pooled_at(4, 2);
  const float sealed_pooled = pooled_at(7, 2);
  const double want_pooled =
      (kPocketKg + (g_tunables.fizz_surface_column_cells - 1) * static_cast<double>(kGasKg)) /
          kMolar *
      g_tunables.gas_constant_r * kT / g_tunables.fizz_surface_column_cells;
  printf("  pocket alone %.1f Pa, pooled %.1f Pa (want %.1f); full %.1f Pa (want %.1f); "
         "sealed %.1f Pa\n",
         pocket_alone, pocket_pooled, want_pooled, full_pooled, full_pa, sealed_pooled);
  Check(std::fabs(pocket_pooled - want_pooled) < 1e-4 * want_pooled,
        "a thin pocket pools with the gas above it: sum(n T) R / sum(V) over the column, and "
        "no further than the bound -- the 1000x gas past it is not counted");
  Check(full_pooled == FizzGasPressure(w, cfg, table, w.Padded(4 + 2 * W), dm),
        "a uniform column pools to exactly its single cell's reading");
  Check(sealed_pooled == pocket_alone,
        "and a pocket under a solid lid pools with nothing -- the pocket is all the gas there is");

  StepEffervescence(&w, table, 1.0f);
  float by_col[3] = {0.0f, 0.0f, 0.0f};
  for (const ext::LiquidPayloadReleased& r : w.PayloadReleased()) {
    const int x = r.cell % W;
    const int k = x == 1 ? 0 : x == 4 ? 1 : x == 7 ? 2 : -1;
    if (k >= 0) by_col[k] += r.amount;
  }
  printf("  load 0.5x of full: released pocket %.4f g, full %.4f g, sealed %.4f g\n",
         by_col[0] * 1000.0f, by_col[1] * 1000.0f, by_col[2] * 1000.0f);
  Check(by_col[1] == 0.0f, "half-saturated liquid under a full column holds its gas");
  Check(by_col[0] == 0.0f,
        "and so does the same liquid under a THIN POCKET with that column above it -- the "
        "live test's false fizz");
  Check(by_col[2] > 0.0f,
        "but under a sealed pocket that really is a few grams of gas, it degasses");
}

// ---------------------------------------------------------------- the free surface outgasses
//
// A bubble needs the dissolved gas to beat the TOTAL pressure; a free surface only
// needs it to beat the PARTIAL pressure of that gas above. Three two-cell columns of the same
// liquid, each holding CO2 at HALF of what the total pressure keeps in solution -- so none of
// them fizzes -- under the same total pressure of different gas:
//
//   x 1  HELIUM   no CO2 above: the top cell outgasses all of its excess, which is all of it
//   x 4  CO2      the gas above is all CO2: half-saturated, nothing to give
//   x 7  MIXTURE  pure CO2 held in the MIXTURE layer, the cell itself reading vacuum (a promoted
//                 room), walled in so no neighbour can lend it a pressure: 0.29 read this as a
//                 vacuum surface and fizzed it; it must now read exactly like x 4
void TestEffervescenceSurface() {
  printf("\n=== effervescence: a free surface trades gas with the gas above it ===\n");
  ElementTable table = MakeCondensationTable();
  constexpr uint16_t kGasCO2 = 1, kLiq = 2, kSolid = 4, kHelium = 5;
  constexpr int32_t W = 9, H = 8;
  constexpr float kT = 300.0f, kGasKg = 1.8f, kLiqKg = 1000.0f;
  constexpr float kH = 3.3e-4f, kVantHoff = 2400.0f, kMolar = 0.044f, kRate = 0.01f;
  const float henry = kH * std::exp(kVantHoff * (1.0f / kT - 1.0f / g_tunables.fizz_reference_k));
  const float full_pa = kGasKg / kMolar * g_tunables.gas_constant_r * kT;
  const float helium_kg = kGasKg / kMolar * 0.004f;  // the same moles, so the same pressure
  const float top_pa = full_pa + 0.5f * kLiqKg * g_tunables.standard_gravity;
  const float load = 0.5f * henry * top_pa * kMolar * 1.0f;
  const double leave = 1.0 - std::exp(-static_cast<double>(kRate));
  const size_t lanes = static_cast<size_t>(ext::kDissolvedGasLanes);

  // Columns x = 1 (helium above), 4 (CO2 in the grid above) and 7 (CO2 in the mixture layer of a
  // promoted room above), each two liquid cells under six gas cells.
  struct Options {
    bool long_form = true;
    float load_scale = 1.0f;     // 0: nothing dissolved anywhere
    float co2_cap_kg = kGasKg;   // the CO2 column's cap cell alone
    float co2_cap_k = kT;
  };
  struct Result {
    float top[3] = {0.0f, 0.0f, 0.0f};
    float bottom[3] = {0.0f, 0.0f, 0.0f};
    int surface_records = 0;
    int absorbed_records = 0;
    int fizz_records = 0;
    float mix_pa = 0.0f;
    float co2_cap_kg = 0.0f;
    float mix_cap_kg = 0.0f;
    float lane_top[3] = {0.0f, 0.0f, 0.0f};
    float liquid_top_k[3] = {0.0f, 0.0f, 0.0f};
    double ledger_kg = 0.0;
    double ledger_kj = 0.0;
    double census[ext::kEffervescenceCensusFields] = {};
  };
  auto run = [&](const Options& o) -> Result {
    Result out;
    World w;
    w.Allocate(W, H);
    auto set = [&](int x, int y, uint16_t el, float kg) {
      PhaseEntry& e = w.Phase(w.Padded(static_cast<size_t>(x + y * W)));
      e.element = el;
      e.mass = kg;
      e.temperature = kT;
    };
    for (int y = 0; y < H; ++y) {
      for (int x = 0; x < W; ++x) {
        if (y < 2 || x == 6 || x == 8) set(x, y, kSolid, 1000.0f);
        else if (x <= 2) set(x, y, kHelium, helium_kg);
        else if (x <= 5) set(x, y, kGasCO2, kGasKg);
        else set(x, y, kVacuum, 0.0f);  // x 7: the facade of a promoted room
      }
    }
    for (int y = 2; y < H; ++y) {
      const size_t p = w.Padded(static_cast<size_t>(7 + y * W));
      w.MutableGasSpecies(p, 0) = kGasCO2;
      w.MutableGasMass(p, 0) = kGasKg;
      w.MutableGasOccupiedMask(p) = 1;
    }
    PhaseEntry& co2_cap = w.Phase(w.Padded(static_cast<size_t>(4 + 2 * W)));
    co2_cap.mass = o.co2_cap_kg;
    co2_cap.temperature = o.co2_cap_k;
    const int cols[3] = {1, 4, 7};
    float* d = w.DissolvedMassData();
    for (int c : cols) {
      for (int y = 0; y < 2; ++y) {
        set(c, y, kLiq, kLiqKg);
        d[w.Padded(static_cast<size_t>(c + y * W)) * lanes] = load * o.load_scale;
      }
    }
    if (o.load_scale > 0.0f) w.ExtCells().NoteNonzero(w.DissolvedMassProperty());

    World::Effervescence& cfg = w.MutableEffervescenceConfig();
    cfg.enabled = true;
    cfg.margin = 0.10f;
    cfg.rate_per_second = 0.10f;
    cfg.period_seconds = 1.0f;
    cfg.min_release_kg = 0.0f;
    cfg.lane_henry[0] = kH;
    cfg.lane_vant_hoff_k[0] = kVantHoff;
    cfg.lane_molar_kg[0] = kMolar;
    cfg.solvent_count = 1;
    cfg.solvent_element[0] = kLiq;
    cfg.solvent_factor[0] = 1.0f;
    cfg.solvent_density[0] = 1000.0f;
    if (o.long_form) {
      cfg.surface_rate_per_second = kRate;
      cfg.surface_min_release_kg = 0.0f;
      cfg.lane_element[0] = kGasCO2;
    }
    out.mix_pa = FizzGasPressure(w, cfg, table, w.Padded(7 + 2 * W), w.DissolvedMassData());

    StepEffervescence(&w, table, 1.0f);
    for (const ext::LiquidPayloadReleased& r : w.PayloadReleased()) {
      const int x = r.cell % W;
      const int y = r.cell / W;
      const int k = x == 1 ? 0 : x == 4 ? 1 : x == 7 ? 2 : -1;
      if (k < 0) continue;
      (y == 1 ? out.top : out.bottom)[k] += r.amount;
      if (r.reason == ext::kPayloadReleasedSurface) ++out.surface_records;
      if (r.reason == ext::kPayloadAbsorbedSurface) ++out.absorbed_records;
      if (r.reason == ext::kPayloadReleasedEffervescence) ++out.fizz_records;
    }
    out.co2_cap_kg = w.Phase(w.Padded(static_cast<size_t>(4 + 2 * W))).mass;
    out.mix_cap_kg = w.GasMass(w.Padded(static_cast<size_t>(7 + 2 * W)), 0);
    for (int k = 0; k < 3; ++k) {
      const size_t top = w.Padded(static_cast<size_t>(cols[k] + 1 * W));
      out.lane_top[k] = w.DissolvedMassData()[top * lanes];
      out.liquid_top_k[k] = w.Phase(top).temperature;
    }
    out.ledger_kg = w.Books().dissolved_surface;
    out.ledger_kj = w.EnergyBooks().dissolved_surface;
    for (int i = 0; i < ext::kEffervescenceCensusFields; ++i) {
      out.census[i] = w.EffervescenceConfig().census[i];
    }
    return out;
  };

  // What the CO2 columns can hold at the surface: H p M V at the pooled CO2 pressure, which is
  // the whole column's (the cells all hold the same gas at the same temperature).
  const double capacity = static_cast<double>(henry) * full_pa * kMolar * 1.0;
  const double deficit_want = (capacity - load) * leave;

  const Result on = run(Options{});
  const double want = static_cast<double>(load) * leave;
  printf("  mixture cap reads %.1f Pa (a CO2 cell reads %.1f Pa)\n", on.mix_pa, full_pa);
  printf("  top cells: helium %+.4f g (want %+.4f g), CO2 %+.4f g, mixture %+.4f g (want %+.4f g "
         "each); bottom cells %.4f/%.4f/%.4f g; %d surface, %d absorbed, %d fizz records\n",
         on.top[0] * 1000.0f, want * 1000.0, on.top[1] * 1000.0f, on.top[2] * 1000.0f,
         -deficit_want * 1000.0, on.bottom[0] * 1000.0f, on.bottom[1] * 1000.0f,
         on.bottom[2] * 1000.0f, on.surface_records, on.absorbed_records, on.fizz_records);
  Check(std::fabs(on.mix_pa - full_pa) < 1e-4f * full_pa,
        "a cell whose gas is in the MIXTURE layer reads that gas's pressure, not vacuum's");
  Check(on.fizz_records == 0,
        "half-saturated liquid fizzes under none of the three -- including the promoted room, "
        "which 0.29 read as a vacuum surface");
  Check(std::fabs(on.top[0] - want) < 1e-5 * want,
        "under helium the top cell outgasses (kg - H p_CO2 M V)(1 - e^-k) with p_CO2 = 0");
  Check(std::fabs(-on.top[1] - deficit_want) < 1e-4 * deficit_want &&
            std::fabs(-on.top[2] - deficit_want) < 1e-4 * deficit_want,
        "under CO2 -- in the grid or in the mixture -- it ABSORBS (H p_CO2 M V - kg)(1 - e^-k), "
        "published as a negative record");
  Check(on.absorbed_records == 2 && on.surface_records == 1,
        "two absorbed records (reason 11) and one released (reason 10)");
  Check(std::fabs((kGasKg - on.co2_cap_kg) + on.top[1]) < 1e-6f &&
            std::fabs((kGasKg - on.mix_cap_kg) + on.top[2]) < 1e-6f,
        "the cap cell gave up exactly what the surface took -- the vanilla cell and the mixture "
        "slot alike");
  Check(std::fabs(on.lane_top[1] - (load - on.top[1])) < 1e-6f &&
            std::fabs(on.lane_top[2] - (load - on.top[2])) < 1e-6f,
        "and the lane holds exactly that much more");
  Check(on.bottom[0] == 0.0f && on.bottom[1] == 0.0f && on.bottom[2] == 0.0f,
        "and only the TOP cell exchanges: the cell below it waits for mixing to bring it up");
  Check(std::fabs(on.ledger_kg - static_cast<double>(on.top[1])) < 1e-9,
        "the mass ledger charges the vanilla cell's loss at dissolved_surface, and not the "
        "mixture's, which field 0 never counted");
  Check(on.census[ext::kEffervescenceCensusSurfaces] == 3.0 &&
            on.census[ext::kEffervescenceCensusSurfaceReleases] == 1.0 &&
            std::fabs(on.census[ext::kEffervescenceCensusSurfaceKg] - on.top[0]) < 1e-9 &&
            on.census[ext::kEffervescenceCensusSurfaceUptakes] == 2.0 &&
            std::fabs(on.census[ext::kEffervescenceCensusSurfaceUptakeKg] +
                      (on.top[1] + on.top[2])) < 1e-6 &&
            on.census[ext::kEffervescenceCensusSurfaceUptakeHeatKJ] == 0.0,
        "the census counts three surfaces, one release, two uptakes, their kilograms, and no "
        "heat -- everything is at one temperature");

  // A THIN CAP: the column above pushes as hard as ever, but the cell touching the surface holds
  // 4 g. Half of it, and never under 2 g: the surface takes 2 g, not the 6.7 g it wanted.
  Options thin;
  thin.co2_cap_kg = 0.004f;
  const Result t = run(thin);
  printf("  thin 4 g cap: absorbed %.4f g, cap left %.4f g\n", -t.top[1] * 1000.0f,
         t.co2_cap_kg * 1000.0f);
  Check(std::fabs(-t.top[1] - 0.002f) < 1e-7f && std::fabs(t.co2_cap_kg - 0.002f) < 1e-7f,
        "a thin cap gives up at most half of what it holds, and never drops under 2 g");

  // A HOT CAP: the absorbed gas carries m c (T_cap - T_liquid) into the liquid, and both ledgers
  // see the grid's own change.
  Options hot;
  hot.co2_cap_k = 350.0f;
  const Result h = run(hot);
  const double hot_kg = -static_cast<double>(h.top[1]);
  const double heat = hot_kg * 0.846 * (350.0 - kT);
  const double rise = heat / (static_cast<double>(kLiqKg) * 2.0);
  const double grid_kj = (static_cast<double>(h.liquid_top_k[1]) - kT) * kLiqKg * 2.0 -
                         hot_kg * 0.846 * 350.0;
  printf("  hot 350 K cap: absorbed %.4f g, liquid %+.6f K (want %+.6f), heat %.5f kJ, energy "
         "ledger %.5f kJ (grid change %.5f)\n", hot_kg * 1000.0,
         h.liquid_top_k[1] - kT, rise, h.census[ext::kEffervescenceCensusSurfaceUptakeHeatKJ],
         h.ledger_kj, grid_kj);
  Check(hot_kg > 0.0 && std::fabs(h.census[ext::kEffervescenceCensusSurfaceUptakeHeatKJ] - heat) <
                            1e-9 + 1e-5 * heat,
        "gas from a hotter cap pays m c_gas (T_cap - T_liquid) into the liquid");
  Check(std::fabs((h.liquid_top_k[1] - kT) - rise) < 2e-5,
        "and the liquid warms by exactly that over its own heat capacity (to a float step)");
  Check(std::fabs(h.ledger_kj - grid_kj) < 1e-6,
        "and the energy ledger's dissolved_surface is the grid's own change: the gas cell's "
        "m c T leaving, the heat landing");

  // NOTHING DISSOLVED ANYWHERE: absorption is how plain liquid starts holding gas, so the pass
  // cannot wait for a lane to be non-zero first.
  Options plain;
  plain.load_scale = 0.0f;
  const Result pl = run(plain);
  const double plain_want = capacity * leave;
  printf("  plain liquid: helium %+.4f g, CO2 %+.4f g, mixture %+.4f g (want %+.4f g)\n",
         pl.top[0] * 1000.0f, pl.top[1] * 1000.0f, pl.top[2] * 1000.0f, -plain_want * 1000.0);
  Check(pl.top[0] == 0.0f && std::fabs(-pl.top[1] - plain_want) < 1e-4 * plain_want &&
            std::fabs(-pl.top[2] - plain_want) < 1e-4 * plain_want,
        "liquid holding nothing absorbs from the CO2 above it, and nothing from the helium");

  Options short_form;
  short_form.long_form = false;
  const Result off = run(short_form);
  Check(off.surface_records == 0 && off.absorbed_records == 0 && off.top[0] == 0.0f &&
            off.top[1] == 0.0f && off.census[ext::kEffervescenceCensusSurfaces] == 0.0,
        "and the short form of the message leaves the exchange off, both ways");
}


// CONDENSATION IN A PROMOTED ROOM: a promoted room's steam condenses by
// its PARTIAL pressure into falling-liquid records, never below saturation, and only through
// the falling-liquid delivery gates. Stationeers' water curve (`MoleHelper.EvaporationCoefficientA/B`,
// Water/Steam: 3.8782059839e-19, 7.90030107708, so P_sat = A T^B kPa),
// its 6.3 kPa triple-point floor and 273.15 K freezing point (`Chemistry`). The
// latent heat is the physical 2257 kJ/kg, not Stationeers' per-mole figure.
ElementTable MakeSteamTable() {
  std::vector<Element> els(5);
  memset(els.data(), 0, els.size() * sizeof(Element));
  els[0].id = 0;  els[0].state = kStateVacuum;
  els[1].id = 1;  els[1].state = kStateGas;     els[1].molarMass = 18.0f;  // steam
  els[1].specificHeatCapacity = 2.0f;    els[1].lowTemp = 372.5f;
  els[1].lowTempTransitionIdx = 2;       els[1].highTempTransitionIdx = kNoElement;
  els[2].id = 2;  els[2].state = kStateLiquid;  els[2].molarMass = 18.0f;  // water
  els[2].specificHeatCapacity = 4.179f;  els[2].lowTemp = 273.15f;  els[2].highTemp = 372.5f;
  els[2].lowTempTransitionIdx = kNoElement;  els[2].highTempTransitionIdx = 1;
  els[3].id = 3;  els[3].state = kStateGas;     els[3].molarMass = 32.0f;  // oxygen
  els[3].specificHeatCapacity = 1.005f;  els[3].lowTemp = 90.19f;
  els[3].lowTempTransitionIdx = kNoElement;  els[3].highTempTransitionIdx = kNoElement;
  els[4].id = 4;  els[4].state = kStateSolid;   els[4].molarMass = 50.0f;  // a floor
  els[4].specificHeatCapacity = 0.79f;
  els[4].lowTempTransitionIdx = kNoElement;  els[4].highTempTransitionIdx = kNoElement;
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable table;
  if (!table.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic steam ElementTable failed to load\n");
    ++g_fail_count;
  }
  constexpr float kA = 3.8782059839e-19f, kB = 7.90030107708f;
  ElementTable::PhaseCurve raw;
  raw.a = kA;  raw.b = kB;  raw.freezing_k = 0.0f;  raw.critical_k = 1.0e9f;
  raw.latent_j_per_kg = 2257000.0f;
  // Stationeers' CRITICAL_TEMPERATURE_WATER_K is its own curve at 6000 kPa (`Chemistry`).
  const float critical = EvaporationTemperatureClampedK(raw, 6000000.0f);
  WriteCurve(table, 1, kA, kB, 273.15f, critical, 2257000.0f);
  table.MutableAttributes().WriteF32(table.CanCondenseAttribute(), 1, 1.0f);
  table.MutableAttributes().WriteF32(table.MinLiquidPressureAttribute(), 1, 6300.0f);
  return table;
}

void TestMixtureCondensation() {
  printf("\n=== liquid layer L1: mixture steam condenses by partial pressure ===\n");
  const ElementTable table = MakeSteamTable();
  constexpr uint16_t kSteam = 1, kWater = 2, kO2 = 3, kFloor = 4;
  const float volume = g_tunables.cell_volume_m3;
  const float gas_r = g_tunables.gas_constant_r;
  // A 3 x 3 world: a solid floor row, a promoted room above it. The steam sits in the middle cell
  // (game 4) with 50 kg of oxygen, enough heat capacity that a drop's latent heat warms it by a
  // fraction of a kelvin.
  struct Rig {
    World w;
    RoomGraph g;
    std::vector<uint8_t> visible;
    std::vector<SpawnFallingLiquidInfo> falling;
    MixturePhaseTotals totals;
    size_t mid = 0;
  };
  auto make = [&](float steam_kg, bool promote, bool headless) {
    Rig r;
    r.w.Allocate(3, 3);
    if (headless) r.w.SetHeadlessForTest(true);
    for (size_t c = 0; c < 9; ++c) r.w.Phase(r.w.Padded(c)).temperature = 300.0f;
    for (size_t c = 0; c < 3; ++c) {
      r.w.Phase(r.w.Padded(c)).element = kFloor;
      r.w.Phase(r.w.Padded(c)).mass = 1000.0f;
    }
    for (size_t c = 3; c < 9; ++c) InjectSpecies(r.w, r.w.Padded(c), kO2, 50.0f);
    r.mid = r.w.Padded(4);
    if (steam_kg > 0.0f) InjectSpecies(r.w, r.mid, kSteam, steam_kg);
    r.g = BuildRoomGraph(r.w, table, 3, 3);
    if (promote) SetRoomOwned(r.g, r.g.room_of[r.mid], true);
    r.visible.assign(9, 1);
    return r;
  };
  auto steam_of = [&](const World& w, size_t c) {
    const int s = FindSlot(w, c, kSteam);
    return s >= 0 ? static_cast<double>(w.GasMass(c, s)) : 0.0;
  };
  auto sat_kg = [&](float t) {
    const double sat_pa = 1000.0 * 3.8782059839e-19 * std::pow(static_cast<double>(t), 7.90030107708);
    return sat_pa * volume / (gas_r * t) * 18.0 / gas::kGramsPerKilogram;
  };
  auto step = [&](Rig& r, bool debug_editing = false) {
    StepMixtureStateChange(&r.w, table, 0, &r.g, r.visible.data(), debug_editing, &r.falling,
                           &r.totals);
  };

  // -------- ARM 1: supersaturated steam gives one drop, of the minimum size, and closes.
  {
    Rig r = make(0.3f, true, false);
    const double sat = sat_kg(300.0f);
    const double before = steam_of(r.w, r.mid);
    const double hc_before = mixture_phase::CellHeatCapacityKJ(r.w, table, r.mid);
    printf("  0.3 kg steam at 300 K: saturation %.4f kg (P_sat %.1f kPa)\n", sat,
           3.8782059839e-19 * std::pow(300.0, 7.90030107708));
    step(r);
    const double after = steam_of(r.w, r.mid);
    const float t_after = r.w.Phase(r.mid).temperature;
    const double hc_after = mixture_phase::CellHeatCapacityKJ(r.w, table, r.mid);
    const bool one = r.falling.size() == 1 && r.totals.drops == 1;
    printf("  one substep: %zu record(s), %.4f kg condensed, steam %.4f -> %.4f kg, T %.4f K\n",
           r.falling.size(), r.totals.condensed_kg, before, after, t_after);
    Check(sat < 0.3 && one, "steam over its saturation pressure condenses: one falling record");
    if (one) {
      const SpawnFallingLiquidInfo& d = r.falling[0];
      Check(d.elemIdx == kWater && d.cellIdx == 4 && std::fabs(d.mass - 0.01f) < 1e-6f &&
                d.diseaseIdx == 0xFF,
            "the record is water, in the steam's own game cell, MixtureDropMinKg (0.01 kg) "
            "when the Stationeers share is smaller, carrying no germs");
      Check(std::fabs((before - after) - d.mass) < 1e-6,
            "mass closes: the steam lost exactly what the record carries");
      const double latent = d.mass * 2257.0;
      Check(std::fabs(r.totals.latent_kj - latent) < 1e-6 &&
                std::fabs((t_after - 300.0f) - latent / hc_after) < 1e-3,
            "the latent heat (m L) lands in the cell's shared temperature, and is booked");
      Check(std::fabs(hc_before - hc_after - d.mass * 2.0) < 1e-6,
            "the cell's heat capacity fell by exactly the steam that left");
    }
  }

  // -------- ARM 2: run it out. It condenses to saturation and stops; never below.
  {
    Rig r = make(0.3f, true, false);
    for (int i = 0; i < 400; ++i) step(r);
    const float t = r.w.Phase(r.mid).temperature;
    const double left = steam_of(r.w, r.mid);
    printf("  400 substeps: %lld drops, %.4f kg condensed, steam left %.4f kg (saturation at "
           "%.3f K is %.4f kg)\n",
           static_cast<long long>(r.totals.drops), r.totals.condensed_kg, left, t, sat_kg(t));
    Check(std::fabs(left + r.totals.condensed_kg - 0.3) < 1e-5,
          "steam left + condensed = the 0.3 kg it started with");
    Check(left >= sat_kg(t) - 1e-6 && left < sat_kg(t) + 0.01 + 1e-6,
          "it stops within one drop of saturation, never under it");
  }

  // -------- ARM 3: under saturation nothing happens.
  {
    Rig r = make(0.05f, true, false);
    for (int i = 0; i < 20; ++i) step(r);
    Check(r.falling.empty() && r.totals.drops == 0 && steam_of(r.w, r.mid) == 0.05f,
          "0.05 kg of steam (under saturation) never condenses");
  }

  // -------- ARM 4: every gate refuses, counts, and leaves the gas alone.
  {
    Rig r = make(0.3f, false, false);  // not promoted: the kernel does not see it
    step(r);
    Check(r.falling.empty() && r.totals.refused_kg == 0.0 && steam_of(r.w, r.mid) == 0.3f,
          "an unpromoted cell is not the mixture's: nothing condenses and nothing is counted");
  }
  {
    Rig r = make(0.3f, true, true);
    step(r);
    printf("  headless: refused %.4f kg\n", r.totals.refused_kg);
    Check(r.falling.empty() && r.totals.refused_kg > 0.0 && steam_of(r.w, r.mid) == 0.3f,
          "headless hands nothing to the game: refused, counted, the steam stays");
  }
  {
    Rig r = make(0.3f, true, false);
    r.visible.assign(9, 0);
    step(r);
    Check(r.falling.empty() && r.totals.refused_kg > 0.0 && steam_of(r.w, r.mid) == 0.3f,
          "a cell the game cannot see is refused and counted");
    step(r, /*debug_editing=*/true);
    Check(r.falling.size() == 1, "debug editing overrides visibility, as the delivery gate does");
  }
  {
    Rig r = make(0.3f, true, false);
    r.w.MutableProperties(r.w.Padded(1)) |= kLiquidImpermeable;
    step(r);
    Check(r.falling.empty() && r.totals.refused_kg > 0.0,
          "a liquid-impermeable cell below refuses the drop");
  }
  {
    const int32_t saved = g_tunables.mixture_condensation;
    g_tunables.mixture_condensation = 0;
    Rig r = make(0.3f, true, false);
    step(r);
    g_tunables.mixture_condensation = saved;
    Check(r.falling.empty() && r.totals.refused_kg == 0.0 && steam_of(r.w, r.mid) == 0.3f,
          "MixtureCondensation 0 turns the whole pass off");
  }

  // -------- ARM 5: the floor reads TOTAL pressure, the dew point PARTIAL pressure.
  {
    ElementTable floored = MakeSteamTable();
    floored.MutableAttributes().WriteF32(floored.MinLiquidPressureAttribute(), 1, 1.0e7f);
    Rig r = make(0.3f, true, false);
    StepMixtureStateChange(&r.w, floored, 0, &r.g, r.visible.data(), false, &r.falling,
                           &r.totals);
    Check(r.falling.empty(), "a cell whose total pressure is under the floor never condenses");
    // And the oxygen, 50 kg of it, does not count towards the steam's own saturation: with
    // the oxygen gone and the same steam, the same single drop comes out.
    Rig bare = make(0.3f, true, false);
    for (size_t c = 3; c < 9; ++c) RemoveSpecies(bare.w, bare.w.Padded(c), kO2, 50.0f);
    step(bare);
    Check(bare.falling.size() == 1,
          "dew point is partial pressure: 0.3 kg of steam condenses with or without 50 kg of O2");
  }

  // -------- ARM 6: a described species is delivered across its CURVE's range. 80 kg of
  // CO2 at 250 K is ~3.8 MPa against a ~2.8 MPa saturation pressure, so it condenses -- at a
  // temperature 52 K over liquid CO2's own one-atmosphere highTemp (194.65 K here), which the
  // Klei-range gate would refuse. Stationeers' CO2 curve and 517 kPa floor (MoleHelper/Mole).
  {
    ElementTable co2t = MakeCondensationTable();
    constexpr uint16_t kGasCO2 = 1, kLiqCO2 = 2;
    ElementTable::PhaseCurve raw;
    raw.a = kCO2CurveA;  raw.b = kCO2CurveB;  raw.freezing_k = 0.0f;  raw.critical_k = 1.0e9f;
    raw.latent_j_per_kg = 571000.0f;
    const float freezing = EvaporationTemperatureClampedK(raw, 517000.0f);
    const float critical = EvaporationTemperatureClampedK(raw, 6000000.0f);
    WriteCurve(co2t, kGasCO2, kCO2CurveA, kCO2CurveB, freezing, critical, 571000.0f);
    co2t.MutableAttributes().WriteF32(co2t.CanCondenseAttribute(), kGasCO2, 1.0f);
    co2t.MutableAttributes().WriteF32(co2t.MinLiquidPressureAttribute(), kGasCO2,
                                      kCO2MinLiquidPressurePa);
    World w;
    w.Allocate(3, 3);
    for (size_t c = 0; c < 9; ++c) w.Phase(w.Padded(c)).temperature = 250.0f;
    for (size_t c = 0; c < 3; ++c) {
      w.Phase(w.Padded(c)).element = 4;  // the table's solid as the floor (only this kernel runs)
      w.Phase(w.Padded(c)).mass = 1000.0f;
    }
    const size_t mid = w.Padded(4);
    InjectSpecies(w, mid, kGasCO2, 80.0f);
    for (size_t c = 3; c < 9; ++c) {
      if (w.Padded(c) != mid) InjectSpecies(w, w.Padded(c), kGasCO2, 1.0f);
    }
    RoomGraph g = BuildRoomGraph(w, co2t, 3, 3);
    SetRoomOwned(g, g.room_of[mid], true);
    std::vector<uint8_t> vis(9, 1);
    std::vector<SpawnFallingLiquidInfo> falling;
    MixturePhaseTotals totals;
    StepMixtureStateChange(&w, co2t, 0, &g, vis.data(), false, &falling, &totals);
    printf("  80 kg CO2 at 250 K (curve %.2f..%.2f K, liquid highTemp %.2f K): %zu record(s), "
           "%.4f kg, refused %.4f kg\n",
           freezing, critical, co2t.At(kLiqCO2).highTemp, falling.size(), totals.condensed_kg,
           totals.refused_kg);
    Check(falling.size() == 1 && falling[0].elemIdx == kLiqCO2 && totals.refused_kg == 0.0 &&
              falling[0].temperature > co2t.At(kLiqCO2).highTemp + 3.0f,
          "compressed cold CO2 rains out as liquid CO2 at 250 K: a described species is gated "
          "on its curve's freezing..critical range, not the liquid's 1-atm highTemp");
  }
}

// The thin-liquid clear in StepPostProcess (a film under `thin_liquid_kg` becomes vacuum) must
// not delete the heat of the mixture slots that share the cleared cell's temperature. The
// film's own m*c*T is booked as ThinLiquid; without ClearCell's guard the slots' share would
// be deleted unbooked (0.005 kg of water under 1 kg of O2 at 600 K would lose 603 kJ in one
// step).
//
// Every arm is a 3x3 world with water in the centre cell at 600 K. An arm passes when the
// change in total heat (phase entries plus slots) equals what the energy books recorded.
void TestThinFilmKeepsSlotHeat() {
  printf("\n=== thin-liquid clear keeps the mixture slots' heat ===\n");
  const ElementTable table = MakeLiquidMixtureTable(true);
  struct Result {
    double unbooked, slot_mass_after;
    float temperature;
    uint16_t element;
  };
  auto arm = [&](const char* name, float water_kg, float o2_kg, bool whole_room, int steps) {
    World w;
    w.Allocate(3, 3);
    const int32_t region[4] = {0, 0, 3, 3};
    w.SetActiveRegions(region, 1);
    const size_t centre = w.Padded(4);
    w.Phase(centre).element = 3;
    w.Phase(centre).mass = water_kg;
    w.Phase(centre).temperature = 600.0f;
    if (o2_kg > 0.0f) InjectSpecies(w, centre, 1, o2_kg);
    if (whole_room) {
      for (size_t c = 0; c < 9; ++c) {
        const size_t p = w.Padded(c);
        if (p == centre) continue;
        w.Phase(p).temperature = 600.0f;
        InjectSpecies(w, p, 1, 1.0f);
      }
    }
    auto total = [&]() {
      double e = 0.0;
      for (size_t c = 0; c < 9; ++c) {
        const size_t p = w.Padded(c);
        double hc = GasHeatCapacity(w, table, p);
        hc += static_cast<double>(w.Phase(p).mass) *
              table.At(w.Phase(p).element).specificHeatCapacity;
        e += hc * w.Phase(p).temperature;
      }
      return e;
    };
    auto books = [&]() {
      const auto& b = w.EnergyBooks();
      return b.thin_liquid + b.unstable + b.cleared + b.wisp + b.consumed + b.emitted;
    };
    const double before = total(), booked_before = books();
    std::vector<UnstableCellInfo> unstable;
    std::vector<SpawnFallingLiquidInfo> falling;
    for (int s = 0; s < steps; ++s) {
      for (size_t ri = 0; ri < w.RegionCount(); ++ri) {
        StepPostProcess(&w, table, static_cast<uint16_t>(s), &unstable, ri, &falling);
      }
    }
    Result r;
    r.unbooked = (total() - before) - (books() - booked_before);
    r.slot_mass_after = 0.0;
    for (int k = 0; k < kMaxSpeciesPerCell; ++k) r.slot_mass_after += w.GasMass(centre, k);
    r.temperature = w.Phase(centre).temperature;
    r.element = w.Phase(centre).element;
    printf("  %-10s water %.3f kg, O2 %.1f kg, %d step(s): unbooked %.6f kJ, centre %.1f K, "
           "element %u, %zu unstable, %zu falling\n",
           name, water_kg, o2_kg, steps, r.unbooked, r.temperature, r.element, unstable.size(),
           falling.size());
    return r;
  };

  const Result bare = arm("no slots", 0.005f, 0.0f, false, 1);
  Check(std::fabs(bare.unbooked) <= 1e-3 && bare.element == 0 && bare.temperature == 0.0f,
        "a thin film with no slots clears to vacuum at 0 K and its heat is booked (vanilla)");
  const Result film = arm("slots", 0.005f, 1.0f, false, 1);
  Check(std::fabs(film.unbooked) <= 1e-3,
        "a thin film cleared under a mixture slot deletes no unbooked heat");
  Check(film.element == 0 && film.temperature == 600.0f && film.slot_mass_after == 1.0,
        "the cleared cell is vacuum, and its slot keeps its mass and its 600 K");
  const Result thick = arm("thick", 0.5f, 1.0f, false, 1);
  Check(std::fabs(thick.unbooked) <= 1e-3 && thick.element == 3 && thick.temperature == 600.0f,
        "a film above the threshold is not cleared (control)");
  for (float kg : {0.005f, 0.05f, 0.5f, 5.0f}) {
    const Result room = arm("whole room", kg, 1.0f, true, 10);
    Check(std::fabs(room.unbooked) <= 1e-3,
          "ten post-process steps over a slot-filled room delete no unbooked heat");
  }
}

// LIQUID LAYER, the thin film: in a mixture-owned cell the
// thin-liquid clear hands its film to `EvaporateThinFilm`, and what the cell's vapour pressure
// and heat allow becomes steam in the cell's own slots, paying its latent heat. Before this the
// film was deleted (a gas-leak scene lost 0.10 kg of 69.2 kg sprayed).
//
// Every arm is the L1 rig: a floor row, a room of oxygen above it, a water film in the middle
// cell. An arm's heat closes when the change in total m*c*T equals the vanilla books (the film
// leaving the grid) plus the film census (the vapour's m*c*T in, the latent heat out).
void TestThinFilmEvaporatesIntoMixture() {
  printf("\n=== liquid layer: a thin film evaporates into its mixture cell ===\n");
  const ElementTable table = MakeSteamTable();
  constexpr uint16_t kSteam = 1, kWater = 2, kO2 = 3, kFloor = 4;
  const float volume = g_tunables.cell_volume_m3;
  const float gas_r = g_tunables.gas_constant_r;
  auto sat_kg = [&](float t) {
    const double sat_pa = 1000.0 * 3.8782059839e-19 * std::pow(static_cast<double>(t), 7.90030107708);
    return sat_pa * volume / (gas_r * t) * 18.0 / gas::kGramsPerKilogram;
  };
  struct Result {
    double steam, evaporated, unbooked, o2;
    float temperature;
    uint16_t element;
    double refused[World::kFilmGateCount];
    // True when `gate` holds `kg` (within `tol`) and every other gate holds nothing.
    bool OnlyGate(int32_t gate, double kg, double tol) const {
      for (int32_t k = 0; k < World::kFilmGateCount; ++k) {
        if (k == gate ? std::fabs(refused[k] - kg) > tol : refused[k] != 0.0) return false;
      }
      return true;
    }
  };
  auto arm = [&](const char* name, float film_kg, float t, float o2_kg, float steam_kg,
                 bool promote, bool fill_slots) {
    World w;
    w.Allocate(3, 3);
    const int32_t region[4] = {0, 0, 3, 3};
    w.SetActiveRegions(region, 1);
    for (size_t c = 0; c < 9; ++c) w.Phase(w.Padded(c)).temperature = t;
    for (size_t c = 0; c < 3; ++c) {
      w.Phase(w.Padded(c)).element = kFloor;
      w.Phase(w.Padded(c)).mass = 1000.0f;
    }
    const size_t mid = w.Padded(4);
    for (size_t c = 3; c < 9; ++c) {
      const float kg = w.Padded(c) == mid ? o2_kg : 50.0f;
      if (kg > 0.0f) InjectSpecies(w, w.Padded(c), kO2, kg);
    }
    if (steam_kg > 0.0f) InjectSpecies(w, mid, kSteam, steam_kg);
    if (fill_slots) {
      // Eight occupied slots and none of them steam: the table has one other gas, so the
      // remaining seven hold more oxygen.
      for (int k = 1; k < kMaxSpeciesPerCell; ++k) {
        w.MutableGasSpecies(mid, k) = kO2;
        w.MutableGasMass(mid, k) = 0.1f;
      }
      w.MutableGasOccupiedMask(mid) = 0xFF;
    }
    RoomGraph g = BuildRoomGraph(w, table, 3, 3);
    if (promote) SetRoomOwned(g, g.room_of[mid], true);
    w.Phase(mid).element = kWater;
    w.Phase(mid).mass = film_kg;
    auto total = [&]() {
      double e = 0.0;
      for (size_t c = 0; c < 9; ++c) {
        const size_t p = w.Padded(c);
        double hc = GasHeatCapacity(w, table, p);
        hc += static_cast<double>(w.Phase(p).mass) *
              table.At(w.Phase(p).element).specificHeatCapacity;
        e += hc * w.Phase(p).temperature;
      }
      return e;
    };
    auto books = [&]() {
      const auto& b = w.EnergyBooks();
      const auto& f = w.FilmEvaporationBooks();
      return b.thin_liquid + b.unstable + b.cleared + b.wisp + b.consumed + b.emitted +
             f.vapour_kj - f.latent_kj;
    };
    const double before = total(), booked_before = books();
    std::vector<UnstableCellInfo> unstable;
    std::vector<SpawnFallingLiquidInfo> falling;
    StepPostProcess(&w, table, 0, &unstable, 0, &falling, nullptr, false, nullptr, {}, nullptr,
                    &g);
    Result r;
    r.unbooked = (total() - before) - (books() - booked_before);
    const int s = FindSlot(w, mid, kSteam);
    r.steam = s >= 0 ? static_cast<double>(w.GasMass(mid, s)) : 0.0;
    r.o2 = 0.0;
    for (int k = 0; k < kMaxSpeciesPerCell; ++k)
      if (w.GasSpecies(mid, k) == kO2) r.o2 += w.GasMass(mid, k);
    r.evaporated = w.FilmEvaporationBooks().kg;
    r.temperature = w.Phase(mid).temperature;
    r.element = w.Phase(mid).element;
    printf("  %-12s film %.4f kg at %.1f K, O2 %.2f kg, steam %.4f kg: steam after %.6f kg, "
           "evaporated %.6f kg, centre %.4f K, unbooked %.6f kJ\n",
           name, film_kg, t, o2_kg, steam_kg, r.steam, r.evaporated, r.temperature, r.unbooked);
    printf("  %-12s refused kg by gate:", "");
    for (int32_t k = 0; k < World::kFilmGateCount; ++k) {
      r.refused[k] = w.FilmRefusedKg(k);
      printf(" %.6f", r.refused[k]);
    }
    printf("\n");
    return r;
  };

  // Dry and warm: the whole film goes, and 50 kg of oxygen pays 0.005 kg * 2257 kJ/kg.
  const Result dry = arm("dry", 0.005f, 400.0f, 50.0f, 0.0f, true, false);
  Check(dry.element == 0 && dry.steam == static_cast<double>(0.005f) &&
            dry.evaporated == static_cast<double>(0.005f),
        "a thin film in a dry promoted cell becomes steam in that cell, all of it");
  const double dry_t = 400.0 - 0.005 * 2257.0 / (50.0 * 1.005 + 0.005 * 2.0);
  Check(std::fabs(dry.temperature - dry_t) <= 1e-3 && dry.o2 == 50.0,
        "the cell pays the latent heat out of its shared temperature, priced over slots + vapour");
  Check(std::fabs(dry.unbooked) <= 2e-3, "the dry arm's heat closes against the books");
  Check(dry.OnlyGate(-1, 0.0, 0.0), "a film that evaporates whole books no refusal at any gate");

  // Saturated: nothing can evaporate, so the film is cleared as before.
  const float wet_steam = static_cast<float>(2.0 * sat_kg(320.0f));
  const Result wet = arm("saturated", 0.005f, 320.0f, 50.0f, wet_steam, true, false);
  Check(wet.element == 0 && wet.steam == static_cast<double>(wet_steam) &&
            wet.evaporated == 0.0 && wet.temperature == 320.0f,
        "a film in a saturated cell does not evaporate (cleared as vanilla, slots untouched)");
  Check(std::fabs(wet.unbooked) <= 1e-3, "the saturated arm's heat closes against the books");
  Check(wet.OnlyGate(World::kFilmGateAtOrBelowSat, 0.005f, 0.0),
        "the saturated arm books its whole film at the saturation-temperature gate");

  // 2 g short of saturation: only those 2 g of the 5 g film evaporate.
  const float near_steam = static_cast<float>(sat_kg(320.0f) - 0.002);
  const Result near = arm("near sat", 0.005f, 320.0f, 50.0f, near_steam, true, false);
  Check(std::fabs(near.evaporated - 0.002) <= 2e-5 &&
            std::fabs(near.steam - sat_kg(320.0f)) <= 2e-5,
        "evaporation stops at the saturation pressure of the cell's own temperature");
  Check(std::fabs(near.unbooked) <= 2e-3, "the near-saturation arm's heat closes");
  Check(near.OnlyGate(World::kFilmGateRemainder, 0.003, 2e-5) &&
            std::fabs(near.refused[World::kFilmGateRemainder] + near.evaporated - 0.005f) <= 1e-9,
        "what saturation left of the film is booked as the remainder");

  // Thin gas: 0.05 kg of oxygen cannot pay for 5 g of steam, so only what its heat above the
  // saturation temperature affords evaporates and the cell does not go below it.
  const Result thin = arm("thin gas", 0.005f, 400.0f, 0.05f, 0.0f, true, false);
  Check(thin.evaporated > 0.0 && thin.evaporated < 0.005 && thin.temperature >= 273.15f - 0.01f,
        "a cell that cannot afford the latent heat evaporates only what it can pay for");
  Check(std::fabs(thin.unbooked) <= 1e-3, "the thin-gas arm's heat closes");
  Check(thin.OnlyGate(World::kFilmGateRemainder, 0.005f - thin.evaporated, 1e-9),
        "what the cell could not pay for is booked as the remainder");

  // Not promoted: vanilla owns the cell and the clear is today's.
  const Result plain = arm("not promoted", 0.005f, 400.0f, 50.0f, 0.0f, false, false);
  Check(plain.steam == 0.0 && plain.evaporated == 0.0 && plain.temperature == 400.0f,
        "outside a promoted room the film is cleared as before");
  Check(plain.OnlyGate(World::kFilmGateNotOwned, 0.005f, 0.0),
        "a film over slots in a room that is not promoted books at the ownership gate");

  // Eight slots of other gas: nowhere for the vapour to go.
  const Result full = arm("full slots", 0.005f, 400.0f, 50.0f, 0.0f, true, true);
  Check(full.steam == 0.0 && full.evaporated == 0.0 && full.temperature == 400.0f,
        "a cell whose eight slots hold other species refuses and clears as before");
  Check(full.OnlyGate(World::kFilmGateSlotsFull, 0.005f, 0.0),
        "the full cell books its whole film at the slots-full gate");

  // No gas in the cell at all: the vanilla clear, 0 K, and the first gate.
  const Result bare = arm("no slots", 0.005f, 400.0f, 0.0f, 0.0f, true, false);
  Check(bare.evaporated == 0.0 && bare.temperature == 0.0f &&
            bare.OnlyGate(World::kFilmGateNoSlots, 0.005f, 0.0),
        "a film in a promoted cell with no gas clears to 0 K and books at the no-slots gate");
}

int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IONBF, 0);
  bool perf = false;
  const char* goldens_path = "GOLDENS.txt";
  bool record_goldens = false;
  const char* noncanonical = nullptr;
  char noncanonical_buf[256];
  for (int i = 1; i < argc; ++i) {
    // Whitelist, as in the other two suites. `--perf` runs a different body entirely and
    // executes no Check() at all, so it must not be allowed to assert -- or to re-record.
    if (!noncanonical &&
        strcmp(argv[i], "--goldens") != 0 &&
        strcmp(argv[i], "--record-goldens") != 0) {
      if (i + 1 < argc && argv[i + 1][0] != '-') {
        snprintf(noncanonical_buf, sizeof(noncanonical_buf), "%s %s", argv[i], argv[i + 1]);
      } else {
        snprintf(noncanonical_buf, sizeof(noncanonical_buf), "%s", argv[i]);
      }
      noncanonical = noncanonical_buf;
    }
    if (!strcmp(argv[i], "--goldens") && i + 1 < argc) goldens_path = argv[++i];
    if (!strcmp(argv[i], "--record-goldens")) record_goldens = true;
    if (!strcmp(argv[i], "--perf")) perf = true;
  }
  if (perf) {
    RunPerfBenchmark(200, 200, 300);  // 40,000 cells, matches the design doc's benchmark size
    RunRoomPerfBenchmark(200, 200, 24, 300);  // walled multi-room variant
    RunMultiRateBenchmark(200, 200, 24, 300);  // mixing_every_n_ticks cadence
    RunStirPerfBenchmark(200, 200, 24, 300);   // the room stir
  } else {
    TestExtMessageTable();
    TestExtApiHeader();
    TestRaycast();
    TestSinglePairEqualizes();
    TestTwoSpeciesIndependent();
    TestMixPairCarriesHeat();
    TestLiquidMeetsMixture();
    TestTemperatureAffectsPressure();
    TestProjectionMultiPhaseRules();
    TestCellCondensationRule();
    TestCellBoilRule();
    TestFieldSolver();
    TestLatentEnergyOfTransition();
    TestMultiDisease();
    TestDiseaseSlotSave();
    TestOdour();
    TestParticulate();
    TestEffervescenceCap();
  TestEffervescenceThinPocket();
  TestEffervescenceSurface();
  TestMixtureCondensation();
  TestThinFilmKeepsSlotHeat();
  TestThinFilmEvaporatesIntoMixture();
  }
  printf("\n%s\n", g_fail_count == 0 ? "done: all PASS" : "done: FAILURES PRESENT");
  const bool goldens_ok = goldens::CheckCount(goldens_path, "gastest.checks", g_check_count,
                                              record_goldens, noncanonical);
  return (g_fail_count == 0 && goldens_ok) ? 0 : 1;
}
