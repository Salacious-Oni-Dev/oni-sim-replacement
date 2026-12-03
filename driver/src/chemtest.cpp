// Chemistry -- the offline suite for sim/chemistry.h, the reaction table and its executor.
//
// Links the real kernel directly, as
// ignitiontest does, on a synthetic element table carrying the five species of the chlor-alkali
// row, and calls `ChemReactionTable::Set` and `ChemApply` -- the same two functions the
// `kSetChemReaction` handler and `SIM_ChemApply` call in simdll.cpp.
//
// The byte-identity half of the gate is the existing suites: no offline scenario pushes a row or
// a formation enthalpy, so diffsim, vftest, gastest and every bench golden must hold unchanged.
//
// Exit code 0 on all PASS and a matching `chemtest.checks` in GOLDENS.txt.

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <vector>

#include "goldens.h"

#include "../../abi/sim_abi_ext.h"
#include "../../sim/chemistry.h"
#include "../../sim/world.h"

using namespace oni_sim;

namespace {

int g_fail_count = 0;
long g_check_count = 0;

void Check(bool cond, const char* what) {
  ++g_check_count;
  printf("  %s: %s\n", cond ? "PASS" : "FAIL", what);
  if (!cond) ++g_fail_count;
}

bool Near(double a, double b, double rel) {
  const double scale = std::fabs(a) > std::fabs(b) ? std::fabs(a) : std::fabs(b);
  return std::fabs(a - b) <= rel * (scale > 0.0 ? scale : 1.0);
}

enum : uint16_t { kSaltWater, kWater, kCaustic, kChlorine, kHydrogen, kInert, kNoCp, kCount };
// Element hashes. Arbitrary but distinct: the attribute registry and the rows are keyed by them.
constexpr int32_t kIdOf[kCount] = {2000, 2001, 2002, 2003, 2004, 2005, 2006};
constexpr int32_t kNotInTable = 2999;

// Specific heats, J/(g K), Klei's unit. Salt Water and Water are Klei's elements.yaml values;
// Caustic's 3.9 is an estimate; Cl2 and H2 are Klei's gases.
constexpr float kCpOf[kCount] = {4.1f, 4.179f, 3.9f, 0.48f, 2.4f, 1.0f, 0.0f};

// Standard enthalpies of formation, kJ/mol, and molar masses, g/mol (handbook values, not yet
// checked against a second source). The arithmetic below is the framework's: per
// kg of each ELEMENT, a solution being its solute's share plus its solvent's.
constexpr double kHfNaClAq = -407.27, kMmNaCl = 58.443;
constexpr double kHfH2O = -285.83, kMmH2O = 18.015;
constexpr double kHfNaOHAq = -470.11, kMmNaOH = 39.997;
double PerKg(double kj_per_mol, double g_per_mol) { return kj_per_mol * 1e6 / g_per_mol; }
const double kHfSaltWater = 0.07 * PerKg(kHfNaClAq, kMmNaCl) + 0.93 * PerKg(kHfH2O, kMmH2O);
const double kHfCaustic =
    0.050095 * PerKg(kHfNaOHAq, kMmNaOH) + (1.0 - 0.050095) * PerKg(kHfH2O, kMmH2O);

// The chlor-alkali row per kg of Salt Water (MILESTONE-1, "Chemistry, per kg of Salt Water").
constexpr float kKgCl2 = 0.042464f, kKgH2 = 0.0012073f, kKgCaustic = 0.956329f;
constexpr int32_t kChlorAlkali = 0x43484C41;  // "CHLA"
constexpr int32_t kRecombine = 0x52434D42;    // "RCMB": the same row run backwards
// The work at 3.1 V, J per kg of Salt Water, and dH, J per kg (MILESTONE-1).
constexpr double kDrivenPerKg = 358.25e3;
constexpr double kDhPerKg = 267.09e3;

ElementTable MakeTable(bool with_inert = true) {
  std::vector<Element> els(with_inert ? kCount : kInert);
  memset(els.data(), 0, els.size() * sizeof(Element));
  for (size_t i = 0; i < els.size(); ++i) {
    els[i].id = kIdOf[i];
    els[i].specificHeatCapacity = kCpOf[i];
    els[i].state = kStateLiquid;
  }
  els[kChlorine].state = kStateGas;
  els[kHydrogen].state = kStateGas;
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

// What Mod 2 pushes through `Chemistry.RegisterSpecies`. Cl2
// and H2 are elements in their standard state, so their formation enthalpy is written as an
// explicit ZERO, which is a different answer from unset.
void Describe(ElementTable* t) {
  ext::ElementAttributeRegistry& a = t->MutableAttributes();
  const int32_t hf = t->ChemFormationEnthalpyAttribute();
  a.WriteF32(hf, kIdOf[kSaltWater], static_cast<float>(kHfSaltWater));
  a.WriteF32(hf, kIdOf[kWater], static_cast<float>(PerKg(kHfH2O, kMmH2O)));
  a.WriteF32(hf, kIdOf[kCaustic], static_cast<float>(kHfCaustic));
  a.WriteF32(hf, kIdOf[kChlorine], 0.0f);
  a.WriteF32(hf, kIdOf[kHydrogen], 0.0f);
  a.WriteF32(hf, kIdOf[kNoCp], 0.0f);
}

ext::SetChemReactionMessage Row(int32_t id, std::vector<ext::ChemTerm> in,
                                std::vector<ext::ChemTerm> out) {
  ext::SetChemReactionMessage m{};
  m.reactionId = id;
  m.reactantCount = static_cast<int32_t>(in.size());
  m.productCount = static_cast<int32_t>(out.size());
  int32_t k = 0;
  for (const ext::ChemTerm& t : in) {
    if (k < ext::kChemMaxTerms) m.terms[k] = t;
    ++k;
  }
  for (const ext::ChemTerm& t : out) {
    if (k < ext::kChemMaxTerms) m.terms[k] = t;
    ++k;
  }
  return m;
}

ext::SetChemReactionMessage ChlorAlkaliRow() {
  return Row(kChlorAlkali, {{kIdOf[kSaltWater], 1.0f}},
             {{kIdOf[kChlorine], kKgCl2}, {kIdOf[kHydrogen], kKgH2},
              {kIdOf[kCaustic], kKgCaustic}});
}
ext::SetChemReactionMessage RecombineRow() {
  return Row(kRecombine,
             {{kIdOf[kChlorine], kKgCl2}, {kIdOf[kHydrogen], kKgH2},
              {kIdOf[kCaustic], kKgCaustic}},
             {{kIdOf[kSaltWater], 1.0f}});
}

struct Applied {
  int32_t status = -1;
  OniChemMass out[ext::kChemMaxTerms] = {};
  OniChemApplySummary sum{};
};

Applied Apply(ChemReactionTable* table, const ElementTable& t, int32_t id,
              std::vector<OniChemMass> in, float extent, double driven,
              int32_t capacity = ext::kChemMaxTerms) {
  Applied a;
  if (table->NeedsResolve(t)) table->Resolve(t);
  const ChemRow* row = table->Find(id);
  if (row == nullptr) {
    a.status = ext::kChemUnknownReaction;
    return a;
  }
  a.status = ChemApply(*row, t, in.data(), static_cast<int32_t>(in.size()), extent, driven,
                       a.out, capacity, &a.sum);
  return a;
}

double SensibleJ(const ElementTable& t, const OniChemMass& m) {
  for (uint16_t i = 0; i < kCount; ++i) {
    if (kIdOf[i] == m.idHash) {
      return static_cast<double>(m.kg) * static_cast<double>(t.SpecificHeat(i)) * 1000.0 *
             static_cast<double>(m.temperatureK);
    }
  }
  return std::nan("");
}

// Arm 1: the kg-balance refusal, and the rest of what registration refuses.
void TestRegistration() {
  printf("registration\n");
  ChemReactionTable table;
  Check(table.Set(ChlorAlkaliRow()) == ext::kChemOk && table.Count() == 1,
        "the chlor-alkali row (1 kg in, 1.0000003 kg out) is accepted");
  ext::SetChemReactionMessage heavy = ChlorAlkaliRow();
  heavy.reactionId = 7;
  heavy.terms[1].kgPerExtent *= 1.01f;  // Cl2 +1 %: the row is no longer mass-balanced
  Check(table.Set(heavy) == ext::kChemUnbalanced && table.Find(7) == nullptr,
        "an unbalanced copy (Cl2 +1 %) is refused at registration and not stored");
  ext::SetChemReactionMessage just_out = ChlorAlkaliRow();
  just_out.reactionId = 8;
  just_out.terms[3].kgPerExtent += 2e-6f;  // 2e-6 relative over the tolerance
  Check(table.Set(just_out) == ext::kChemUnbalanced,
        "2e-6 relative is outside the 1e-6 tolerance");
  ext::SetChemReactionMessage zero = ChlorAlkaliRow();
  zero.terms[2].kgPerExtent = 0.0f;
  Check(table.Set(zero) == ext::kChemBadTerms, "a zero-kg term is refused");
  ext::SetChemReactionMessage nan_kg = ChlorAlkaliRow();
  nan_kg.terms[2].kgPerExtent = std::nanf("");
  Check(table.Set(nan_kg) == ext::kChemBadTerms, "a NaN-kg term is refused");
  Check(table.Set(Row(9, {{kIdOf[kWater], 0.5f}, {kIdOf[kWater], 0.5f}},
                      {{kIdOf[kCaustic], 1.0f}})) == ext::kChemBadTerms,
        "a species twice on one side is refused");
  Check(table.Set(Row(10, {{kIdOf[kWater], 1.0f}, {kIdOf[kSaltWater], 1.0f}},
                      {{kIdOf[kWater], 1.0f}, {kIdOf[kCaustic], 1.0f}})) == ext::kChemOk,
        "the same species on both sides (a solvent passing through) is legal");
  Check(table.Set(Row(11, {}, {{kIdOf[kWater], 1.0f}})) == ext::kChemBadTerms,
        "a row with no reactant is refused");
  ext::SetChemReactionMessage nine = ChlorAlkaliRow();
  nine.reactantCount = 4;
  nine.productCount = 5;
  Check(table.Set(nine) == ext::kChemBadTerms, "more than kChemMaxTerms terms is refused");
  const int32_t before = table.Count();
  ext::SetChemReactionMessage again = ChlorAlkaliRow();
  again.terms[2] = {kIdOf[kCaustic], kKgCaustic + kKgH2};  // fold H2 into the caustic: balanced
  again.productCount = 2;
  Check(table.Set(again) == ext::kChemOk && table.Count() == before &&
            table.Find(kChlorAlkali)->products == 2,
        "a second push of an id replaces its row, never accumulates");
  ext::SetChemReactionMessage clear{};
  clear.reactionId = kChlorAlkali;
  clear.clear = 1;
  Check(table.Set(clear) == ext::kChemOk && table.Find(kChlorAlkali) == nullptr &&
            table.Count() == before - 1,
        "clear removes the row");
  Check(table.Set(clear) == ext::kChemOk, "clearing an absent row is not a refusal");
  ChemReactionTable full;
  int32_t accepted = 0;
  for (int32_t i = 0; i < ext::kChemMaxReactions; ++i) {
    ext::SetChemReactionMessage m = ChlorAlkaliRow();
    m.reactionId = 100 + i;
    if (full.Set(m) == ext::kChemOk) ++accepted;
  }
  ext::SetChemReactionMessage over = ChlorAlkaliRow();
  over.reactionId = 100 + ext::kChemMaxReactions;
  ext::SetChemReactionMessage replace = ChlorAlkaliRow();
  replace.reactionId = 100;
  Check(accepted == ext::kChemMaxReactions && full.Set(over) == ext::kChemTableFull &&
            full.Set(replace) == ext::kChemOk,
        "the table holds kChemMaxReactions rows, refuses one more, and still takes a replace");
}

// Arm 2: the round trip. Energy identity, the real dH, and a Hess cycle releasing nothing.
void TestRoundTrip(const ElementTable& t) {
  printf("round trip\n");
  ChemReactionTable table;
  table.Set(ChlorAlkaliRow());
  table.Set(RecombineRow());
  const Applied f = Apply(&table, t, kChlorAlkali, {{kIdOf[kSaltWater], 5.0f, 300.0f}}, 1.0f,
                          kDrivenPerKg);
  Check(f.status == ext::kChemOk && f.sum.reactantCount == 1 && f.sum.productCount == 3,
        "1 kg of Salt Water electrolyses: one reactant consumed, three products");
  Check(Near(f.sum.enthalpyJ, kDhPerKg, 1e-3),
        "dH from the per-kg formation enthalpies is MILESTONE-1's 267.09 kJ per kg (0.1 %)");
  Check(Near(f.sum.heatJ, kDrivenPerKg - f.sum.enthalpyJ, 1e-12) &&
            Near(f.sum.heatJ, 91.16e3, 1e-3),
        "the heat is the work minus dH: 91.16 kJ per kg at 3.1 V");
  double kg_in = 0.0, kg_out = 0.0, e_in = 0.0, e_out = 0.0;
  for (int32_t i = 0; i < 4; ++i) {
    (i < 1 ? kg_in : kg_out) += f.out[i].kg;
    (i < 1 ? e_in : e_out) += SensibleJ(t, f.out[i]);
  }
  Check(f.out[0].kg == 1.0f && Near(kg_in, kg_out, 1e-6), "mass in equals mass out (1e-6)");
  Check(f.out[1].temperatureK == f.out[2].temperatureK &&
            f.out[2].temperatureK == f.out[3].temperatureK,
        "every product is born at one temperature");
  // The products' T is a float, so the identity closes to float rounding of one temperature.
  Check(Near(e_out, e_in + f.sum.drivenJ - f.sum.enthalpyJ, 1e-6),
        "energy identity: products' m*cp*T = reactants' m*cp*T + work - dH");
  std::vector<OniChemMass> back(f.out + 1, f.out + 4);
  const Applied r = Apply(&table, t, kRecombine, back, 1.0f, 0.0);
  Check(r.status == ext::kChemOk && r.out[3].kg == 1.0f, "the reverse row recombines 1 kg");
  Check(std::fabs(f.sum.enthalpyJ + r.sum.enthalpyJ) <= 1e-9 * std::fabs(f.sum.enthalpyJ),
        "Hess: A->B->A releases 0 to 1e-9 relative");
  Check(Near(r.sum.heatJ, f.sum.enthalpyJ, 1e-12), "the reverse releases exactly forward's dH");
  const Applied half = Apply(&table, t, kChlorAlkali, {{kIdOf[kSaltWater], 5.0f, 300.0f}}, 0.5f,
                             kDrivenPerKg * 0.5);
  Check(half.status == ext::kChemOk && Near(half.sum.enthalpyJ, f.sum.enthalpyJ * 0.5, 1e-9) &&
            half.out[1].temperatureK == f.out[1].temperatureK,
        "half the extent at half the work: half of everything, the same temperature");
}

// Arm 3: determinism.
void TestDeterminism(const ElementTable& t) {
  printf("determinism\n");
  ChemReactionTable table;
  table.Set(ChlorAlkaliRow());
  const std::vector<OniChemMass> in = {{kIdOf[kSaltWater], 0.37f, 311.3f}};
  const Applied a = Apply(&table, t, kChlorAlkali, in, 0.0055831f, 2000.0 * 0.2);
  const Applied b = Apply(&table, t, kChlorAlkali, in, 0.0055831f, 2000.0 * 0.2);
  Check(a.status == ext::kChemOk && memcmp(a.out, b.out, sizeof(a.out)) == 0 &&
            memcmp(&a.sum, &b.sum, sizeof(a.sum)) == 0,
        "two calls on one 200 ms tick of the 2000 W cell are byte-identical");
}

// Arm 4: unset reads as unset, not 0, and every apply refusal.
void TestRefusals(const ElementTable& t, const ElementTable& bare) {
  printf("unset and refusals\n");
  float v = 1.0f;
  Check(!bare.FormationEnthalpyOf(kIdOf[kSaltWater], &v) && v == 1.0f,
        "on an undescribed table the formation enthalpy is UNSET (not 0)");
  Check(t.FormationEnthalpyOf(kIdOf[kChlorine], &v) && v == 0.0f,
        "Cl2's explicit zero reads as a value of zero");
  ChemReactionTable table;
  table.Set(ChlorAlkaliRow());
  const std::vector<OniChemMass> one = {{kIdOf[kSaltWater], 1.0f, 300.0f}};
  Check(Apply(&table, bare, kChlorAlkali, one, 1.0f, kDrivenPerKg).status ==
            ext::kChemUnsetEnthalpy,
        "a row over undescribed species is refused (UnsetEnthalpy), never run against 0");
  Check(Apply(&table, t, 12345, one, 1.0f, 0.0).status == ext::kChemUnknownReaction,
        "an unknown reaction id is refused");
  Check(Apply(&table, t, kChlorAlkali, one, 1.0000005f, kDrivenPerKg).status == ext::kChemOk,
        "a reactant short by float rounding (5e-7) is within the slack");
  Check(Apply(&table, t, kChlorAlkali, one, 1.01f, kDrivenPerKg).status ==
            ext::kChemShortInput,
        "a reactant 1 % short is refused (ShortInput)");
  Check(Apply(&table, t, kChlorAlkali, {{kIdOf[kWater], 9.0f, 300.0f}}, 1.0f, kDrivenPerKg)
                .status == ext::kChemShortInput,
        "a reactant missing from the inputs is refused (ShortInput)");
  Check(Apply(&table, t, kChlorAlkali, {{kIdOf[kSaltWater], 1.0f, 50.0f}}, 1.0f, 0.0).status ==
            ext::kChemEnergyDeficit,
        "unpowered at 50 K the products would be below 0 K: refused, not floored");
  Check(Apply(&table, t, kChlorAlkali, one, 1.0f, kDrivenPerKg, 3).status ==
            ext::kChemSmallOutput,
        "an output array shorter than the row is refused");
  Check(Apply(&table, t, kChlorAlkali, one, 0.0f, kDrivenPerKg).status ==
                ext::kChemBadPayload &&
            Apply(&table, t, kChlorAlkali, one, 1.0f, -1.0).status == ext::kChemBadPayload &&
            Apply(&table, t, kChlorAlkali, one, std::nanf(""), 0.0).status ==
                ext::kChemBadPayload &&
            Apply(&table, t, kChlorAlkali, {{kIdOf[kSaltWater], 1.0f, std::nanf("")}}, 1.0f,
                  0.0).status == ext::kChemBadPayload,
        "zero extent, negative work, a NaN extent or a NaN temperature is refused");
  table.Set(Row(20, {{kIdOf[kSaltWater], 1.0f}}, {{kNotInTable, 1.0f}}));
  Check(Apply(&table, t, 20, one, 1.0f, 0.0).status == ext::kChemUnknownElement,
        "a species the element table does not hold is refused");
  table.Set(Row(21, {{kIdOf[kSaltWater], 1.0f}}, {{kIdOf[kNoCp], 1.0f}}));
  Check(Apply(&table, t, 21, one, 1.0f, 0.0).status == ext::kChemNoHeatCapacity,
        "products with no heat capacity are refused");
  const Applied refused = Apply(&table, t, kChlorAlkali, one, 1.01f, kDrivenPerKg);
  Check(refused.sum.enthalpyJ == 0.0 && refused.sum.productCount == 0,
        "a refused apply leaves the summary zeroed");
}

// The resolution cache: a row written, or a table reloaded, is re-resolved; nothing else is.
void TestResolve() {
  printf("resolution\n");
  ElementTable t = MakeTable(/*with_inert=*/false);
  Describe(&t);
  ChemReactionTable table;
  table.Set(ChlorAlkaliRow());
  Check(table.NeedsResolve(t), "a fresh table needs resolving");
  table.Resolve(t);
  Check(!table.NeedsResolve(t), "and does not after it, so the steady state takes no barrier");
  table.Set(Row(30, {{kIdOf[kSaltWater], 1.0f}}, {{kIdOf[kInert], 1.0f}}));
  Check(table.NeedsResolve(t), "a row written since needs resolving");
  table.Resolve(t);
  const std::vector<OniChemMass> one = {{kIdOf[kSaltWater], 1.0f, 300.0f}};
  Applied a;
  a.status = ChemApply(*table.Find(30), t, one.data(), 1, 1.0f, 0.0, a.out, 8, &a.sum);
  Check(a.status == ext::kChemUnknownElement, "Inert is not in this table yet");
  const ElementTable wider = MakeTable(/*with_inert=*/true);
  std::vector<Element> els(kCount);
  for (uint16_t i = 0; i < kCount; ++i) els[i] = wider.At(i);
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = kCount;
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  t.Load(blob.data(), blob.size());
  // Salt Water's own value, so the row is thermoneutral: this arm is about resolution, and a
  // zero here would make it endothermic by 15 MJ/kg and correctly refused as an energy deficit.
  t.MutableAttributes().WriteF32(t.ChemFormationEnthalpyAttribute(), kIdOf[kInert],
                                 static_cast<float>(kHfSaltWater));
  Check(table.NeedsResolve(t), "a reloaded element table needs resolving");
  table.Resolve(t);
  a.status = ChemApply(*table.Find(30), t, one.data(), 1, 1.0f, 0.0, a.out, 8, &a.sum);
  Check(a.status == ext::kChemOk, "and after it the new species resolves");
}

// ================================================================================================
// Chemistry, solutions: the cell pass, `StepChemistry`. A second synthetic
// table: Water the solvent, a concentrated-acid liquid (Interface cell A), a sulfate SOLID (the
// precipitate), and Rock filling the rest. Lanes 0 H2SO4(aq) and 1 NaOH(aq) are species-only
// hashes; lane 2 Na2SO4(aq) is bound to the solid's own hash, so it can precipitate. The pay
// callback lands on the PhaseEntry and books chem_reaction_heat, standing in for PayCellEnergy
// (simdll.cpp), whose hand-off is the ONIZ message's and is covered by vftest's ONIZ arms.
// Enthalpies, kJ/mol (handbook values, as above).
enum : uint16_t { kM2Rock, kM2Water, kM2Acid, kM2Sulfate, kM2Count };
constexpr int32_t kM2Id[kM2Count] = {3000, 3001, 3002, 3003};
constexpr float kM2Cp[kM2Count] = {1.0f, 4.179f, 1.38f, 1.07f};
constexpr int32_t kLaneAcidHash = 3101, kLaneBaseHash = 3102;
constexpr double kMmH2SO4 = 98.079, kMmNa2SO4 = 142.04;
const double kHfAcidLiq = PerKg(-813.99, kMmH2SO4);
const double kHfAcidAq = PerKg(-909.27, kMmH2SO4);
const double kHfBaseAq = PerKg(kHfNaOHAq, kMmNaOH);
const double kHfSulfAq = PerKg(-1389.5, kMmNa2SO4);
const double kHfSulfS = PerKg(-1387.08, kMmNa2SO4);
const double kHfWater = PerKg(kHfH2O, kMmH2O);
// H2SO4 + 2 NaOH -> Na2SO4 + 2 H2O, per kg of H2SO4; water closes the balance exactly.
const float kKgBase = static_cast<float>(2.0 * kMmNaOH / kMmH2SO4);
const float kKgSulf = static_cast<float>(kMmNa2SO4 / kMmH2SO4);
const float kKgWater = 1.0f + kKgBase - kKgSulf;
constexpr int32_t kNeutralise = 0x4E455554;  // "NEUT"
constexpr int32_t kDilute = 0x44494C55;      // "DILU"
constexpr int32_t kM2W = 4, kM2H = 3;

// `conduct`: the two liquids get a conductivity (water's 0.609, acid's a stand-in 0.5), for the
// one arm that runs `StepConduction`; the rest of the solution arms never conduct and keep 0.
ElementTable MakeM2Table(bool conduct = false) {
  std::vector<Element> els(kM2Count);
  memset(els.data(), 0, els.size() * sizeof(Element));
  for (size_t i = 0; i < els.size(); ++i) {
    els[i].id = kM2Id[i];
    els[i].specificHeatCapacity = kM2Cp[i];
    els[i].state = kStateLiquid;
  }
  if (conduct) {
    els[kM2Water].thermalConductivity = 0.609f;
    els[kM2Acid].thermalConductivity = 0.5f;
    els[kM2Water].liquidSurfaceAreaMultiplier = els[kM2Acid].liquidSurfaceAreaMultiplier = 1.0f;
  }
  els[kM2Rock].state = kStateSolid;
  els[kM2Sulfate].state = kStateSolid;
  std::vector<uint8_t> blob(4 + els.size() * sizeof(Element));
  const int32_t n = static_cast<int32_t>(els.size());
  memcpy(blob.data(), &n, 4);
  memcpy(blob.data() + 4, els.data(), els.size() * sizeof(Element));
  ElementTable t;
  if (!t.Load(blob.data(), blob.size())) {
    printf("  FAIL: synthetic M2 ElementTable failed to load\n");
    ++g_fail_count;
  }
  ext::ElementAttributeRegistry& a = t.MutableAttributes();
  const int32_t hf = t.ChemFormationEnthalpyAttribute();
  a.WriteF32(hf, kM2Id[kM2Water], static_cast<float>(kHfWater));
  a.WriteF32(hf, kM2Id[kM2Acid], static_cast<float>(kHfAcidLiq));
  a.WriteF32(hf, kM2Id[kM2Sulfate], static_cast<float>(kHfSulfS));
  a.WriteF32(hf, kM2Id[kM2Rock], 0.0f);
  a.WriteF32(t.ChemSolventAttribute(), kM2Id[kM2Water], 1.0f);
  return t;
}

void BindLanes(World* w) {
  World::SoluteLane l;
  l.bound = true;
  l.solubility293 = INFINITY;
  l.species_hash = kLaneAcidHash;
  l.hf_aq_j_per_kg = static_cast<float>(kHfAcidAq);
  w->MutableSoluteLane(0) = l;
  l.species_hash = kLaneBaseHash;
  l.hf_aq_j_per_kg = static_cast<float>(kHfBaseAq);
  w->MutableSoluteLane(1) = l;
  l.species_hash = kM2Id[kM2Sulfate];
  l.solubility293 = 0.28f;  // kg per kg of water at 293 K
  l.slope_per_k = 0.0f;
  l.hf_aq_j_per_kg = static_cast<float>(kHfSulfAq);
  w->MutableSoluteLane(2) = l;
}

void BuildM2World(World* w) {
  w->Allocate(kM2W, kM2H);
  for (int32_t c = 0; c < kM2W * kM2H; ++c) {
    PhaseEntry& e = w->Phase(w->Padded(static_cast<size_t>(c)));
    e.element = kM2Rock;
    e.mass = 100.0f;
    e.temperature = 293.15f;
  }
  BindLanes(w);
}

size_t M2Cell(const World& w, int32_t x, int32_t y) {
  return w.Padded(static_cast<size_t>(y * kM2W + x));
}
void SetCell(World* w, int32_t x, int32_t y, uint16_t el, float kg) {
  PhaseEntry& e = w->Phase(M2Cell(*w, x, y));
  e.element = el;
  e.mass = kg;
  e.temperature = 293.15f;
}
float* Lanes(World* w, int32_t x, int32_t y) {
  return w->SoluteMassData() + M2Cell(*w, x, y) * static_cast<size_t>(ext::kSoluteLanes);
}

struct M2Run {
  std::vector<StateChangeOre> ores;
  double grid_kg = 0.0, grid_kj = 0.0;  // the grid's own change
  double chem_grid = 0.0, heat = 0.0, precip = 0.0;
};

// One pass over `w` (dt = the period, so it walks once). `seen` is every cell's visibility.
M2Run RunPass(World* w, ChemReactionTable* table, const ElementTable& t, bool seen) {
  M2Run r;
  std::vector<uint8_t> visible(w->GameCount(), seen ? 1 : 0);
  const double m0 = w->TotalGridMass(), e0 = w->TotalGridEnergy(t);
  const double g0 = w->Books().chem_grid, h0 = w->EnergyBooks().chem_reaction_heat,
               p0 = w->EnergyBooks().chem_precipitate;
  auto pay = [&](int32_t game_cell, double kj) {
    PhaseEntry& e = w->Phase(w->Padded(static_cast<size_t>(game_cell)));
    const double hc = static_cast<double>(e.mass) * t.SpecificHeat(e.element);
    const float before = e.temperature;
    e.temperature = static_cast<float>(static_cast<double>(before) + kj / hc);
    w->NoteChemReactionHeat(hc * (static_cast<double>(e.temperature) - before));
  };
  StepChemistry(w, table, t, g_tunables.chem_period_seconds, visible.data(), false, &r.ores, pay);
  r.grid_kg = w->TotalGridMass() - m0;
  r.grid_kj = w->TotalGridEnergy(t) - e0;
  r.chem_grid = w->Books().chem_grid - g0;
  r.heat = w->EnergyBooks().chem_reaction_heat - h0;
  r.precip = w->EnergyBooks().chem_precipitate - p0;
  return r;
}

ext::SetChemReactionKindTail Kind(int32_t kind, float rate = 0.0f) {
  ext::SetChemReactionKindTail k{};
  k.kind = kind;
  k.rateKgPerSecond = rate;
  return k;
}

void TestM2Registration() {
  printf("\n=== chemistry M2: the kind tail and lane-bound pricing ===\n");
  ChemReactionTable table;
  const ext::SetChemReactionMessage neut =
      Row(kNeutralise, {{kLaneAcidHash, 1.0f}, {kLaneBaseHash, kKgBase}},
          {{kM2Id[kM2Sulfate], kKgSulf}, {kM2Id[kM2Water], kKgWater}});
  Check(sizeof(ext::SetChemReactionKindTail) == 8 && sizeof(ext::SetSoluteLaneMessage) == 24,
        "m2/abi: the kind tail is 8 bytes and the lane message 24");
  Check(table.Set(neut) == ext::kChemOk && table.Find(kNeutralise)->kind == ext::kChemDirect &&
            !table.AnyCellRows(),
        "m2/kind: an 80-byte row is kChemDirect, M1's meaning, and no cell row exists");
  const ext::SetChemReactionKindTail bad = Kind(7);
  Check(table.Set(neut, &bad) == ext::kChemBadKind, "m2/kind: an unknown kind is refused");
  const ext::SetChemReactionKindTail no_rate = Kind(ext::kChemInterface, 0.0f);
  Check(table.Set(neut, &no_rate) == ext::kChemBadKind,
        "m2/kind: an Interface row without a positive rate is refused");
  const ext::SetChemReactionKindTail in_sol = Kind(ext::kChemInSolution, 5.0f);
  Check(table.Set(neut, &in_sol) == ext::kChemOk &&
            table.Find(kNeutralise)->kind == ext::kChemInSolution &&
            table.Find(kNeutralise)->rate == 0.0f && table.AnyCellRows() &&
            !table.AnyInterfaceRows(),
        "m2/kind: InSolution stores, ignores a rate, and opens the gate's first half");
}

void TestM2Gate() {
  printf("\n=== chemistry M2: the pass's gate ===\n");
  const ElementTable t = MakeM2Table();
  const ElementTable bare = MakeTable();
  World w;
  BuildM2World(&w);
  SetCell(&w, 1, 1, kM2Water, 100.0f);
  ChemReactionTable none;
  M2Run r = RunPass(&w, &none, t, true);
  Check(r.grid_kg == 0.0 && r.grid_kj == 0.0 && r.ores.empty() && none.elapsed_seconds == 0.0f,
        "m2/gate: no cell row registered -> returns before even the throttle counts");
  ChemReactionTable rows;
  const ext::SetChemReactionKindTail in_sol = Kind(ext::kChemInSolution);
  rows.Set(Row(kNeutralise, {{kLaneAcidHash, 1.0f}, {kLaneBaseHash, kKgBase}},
               {{kM2Id[kM2Sulfate], kKgSulf}, {kM2Id[kM2Water], kKgWater}}),
           &in_sol);
  r = RunPass(&w, &rows, t, true);
  Check(r.grid_kj == 0.0 && rows.elapsed_seconds == 0.0f,
        "m2/gate: a row but every lane zero and no Interface row -> nothing walks");
  World plain;
  plain.Allocate(kM2W, kM2H);
  Lanes(&plain, 1, 1)[0] = 1.0f;
  plain.NoteSoluteNonzero();
  r = RunPass(&plain, &rows, bare, true);
  Check(r.grid_kj == 0.0 && rows.elapsed_seconds == 0.0f,
        "m2/gate: a table with no solvent element -> nothing walks (every vanilla world)");
}

void TestM2Neutralise() {
  printf("\n=== chemistry M2: InSolution neutralisation to completion ===\n");
  const ElementTable t = MakeM2Table();
  World w;
  BuildM2World(&w);
  SetCell(&w, 1, 1, kM2Water, 100.0f);
  float* l = Lanes(&w, 1, 1);
  l[0] = 0.98f;
  l[1] = 1.0f;
  w.NoteSoluteNonzero();
  ChemReactionTable rows;
  const ext::SetChemReactionKindTail in_sol = Kind(ext::kChemInSolution);
  Check(rows.Set(Row(kNeutralise, {{kLaneAcidHash, 1.0f}, {kLaneBaseHash, kKgBase}},
                     {{kM2Id[kM2Sulfate], kKgSulf}, {kM2Id[kM2Water], kKgWater}}),
                 &in_sol) == ext::kChemOk,
        "m2/neutralise: the row registers kg-balanced");
  const M2Run r = RunPass(&w, &rows, t, true);
  // The extent the pass ran: all 0.98 kg of acid, less at most the cell's float step's worth,
  // which waits for a later pass rather than rounding away (TestM2SubUlp).
  const double extent = 0.98 - static_cast<double>(l[0]);
  const double dh = extent * (kKgSulf * kHfSulfAq + kKgWater * kHfWater - kHfAcidAq -
                              kKgBase * kHfBaseAq) / 1000.0;
  Check(l[0] >= 0.0f && static_cast<double>(l[0]) * kKgWater <= 7.7e-6,
        "m2/neutralise: the limiting acid runs to zero in one pass, to the 100 kg cell's float step");
  Check(Near(l[1], 1.0 - extent * kKgBase, 1e-5) && Near(l[2], extent * kKgSulf, 1e-5),
        "m2/neutralise: the base left over and the sulfate made, by the row times the extent");
  Check(Near(r.grid_kg, extent * kKgWater, 1e-4) && Near(r.chem_grid, r.grid_kg, 1e-6),
        "m2/neutralise: the water made joins the cell, and chem_grid books exactly the grid change");
  Check(Near(r.heat, -dh, 2e-3) && dh < 0.0,
        "m2/neutralise: chem_reaction_heat is -dH from the AQUEOUS enthalpies (exothermic)");
  Check(Near(r.grid_kj, r.heat - r.precip, 1e-3) && r.precip == 0.0,
        "m2/neutralise: the grid's energy moved by heat - precipitate: nothing created");
  Check(w.Phase(M2Cell(w, 1, 1)).temperature > 293.15f && r.ores.empty(),
        "m2/neutralise: the cell warms, and nothing precipitates under the solubility");
  const M2Run again = RunPass(&w, &rows, t, true);
  Check(again.grid_kj == 0.0 && again.heat == 0.0,
        "m2/neutralise: a second pass with no acid left does nothing");
}

// A full 1000 kg cell holds its mass to 6.1e-5 kg, so a water
// product below half that rounds away while the lanes still pay for it. The pass must not
// lose that matter: whatever the lanes give up, the grid gains.
void TestM2SubUlp() {
  printf("\n=== chemistry M2: a product smaller than the cell's float step ===\n");
  const ElementTable t = MakeM2Table();
  World w;
  BuildM2World(&w);
  SetCell(&w, 1, 1, kM2Water, 1000.0f);
  float* l = Lanes(&w, 1, 1);
  l[0] = 5e-5f;
  l[1] = 1.0f;
  w.NoteSoluteNonzero();
  const float acid0 = l[0];
  ChemReactionTable rows;
  const ext::SetChemReactionKindTail in_sol = Kind(ext::kChemInSolution);
  rows.Set(Row(kNeutralise, {{kLaneAcidHash, 1.0f}, {kLaneBaseHash, kKgBase}},
               {{kM2Id[kM2Sulfate], kKgSulf}, {kM2Id[kM2Water], kKgWater}}),
           &in_sol);
  double lanes0 = 0.0;
  for (int32_t i = 0; i < ext::kSoluteLanes; ++i) lanes0 += l[i];
  const M2Run r = RunPass(&w, &rows, t, true);
  double lanes1 = 0.0;
  for (int32_t i = 0; i < ext::kSoluteLanes; ++i) lanes1 += l[i];
  printf("  lanes %.9g kg, grid %+.9g kg, water asked %.9g kg\n", lanes1 - lanes0, r.grid_kg,
         5e-5 * kKgWater);
  Check(Near(lanes1 - lanes0 + r.grid_kg, 0.0, 1e-9) && Near(r.chem_grid, r.grid_kg, 1e-12),
        "m2/subulp: at 1000 kg the lanes lose exactly what the grid gains (no product rounds away)");
  Check(l[0] == acid0 && r.grid_kj == 0.0 && r.heat == 0.0,
        "m2/subulp: a water product below the cell's half step defers: lanes, grid and heat untouched");
}

void TestM2Interface() {
  printf("\n=== chemistry M2: Interface dilution across a face, and its floor ===\n");
  const ElementTable t = MakeM2Table();
  World w;
  BuildM2World(&w);
  SetCell(&w, 1, 1, kM2Water, 100.0f);
  SetCell(&w, 2, 1, kM2Acid, 10.0f);
  ChemReactionTable rows;
  const float rate = 0.5f;
  const ext::SetChemReactionKindTail iface = Kind(ext::kChemInterface, rate);
  Check(rows.Set(Row(kDilute, {{kM2Id[kM2Acid], 1.0f}}, {{kLaneAcidHash, 1.0f}}), &iface) ==
                ext::kChemOk &&
            rows.AnyInterfaceRows(),
        "m2/interface: the dilution row registers as Interface");
  const M2Run r = RunPass(&w, &rows, t, true);
  const double extent = static_cast<double>(rate) * g_tunables.chem_period_seconds;
  const double dh = extent * (kHfAcidAq - kHfAcidLiq) / 1000.0;
  Check(Near(Lanes(&w, 1, 1)[0], extent, 1e-5) &&
            Near(w.Phase(M2Cell(w, 2, 1)).mass, 10.0 - extent, 1e-5),
        "m2/interface: rate x period of acid leaves cell A into cell B's lane (a world with "
        "every lane zero still walks)");
  Check(Near(r.chem_grid, -extent, 1e-4) && Near(r.grid_kg, r.chem_grid, 1e-6),
        "m2/interface: chem_grid books the acid leaving the grid for the lane");
  Check(Near(r.heat, -dh, 2e-3) && dh < 0.0,
        "m2/interface: chem_reaction_heat is -dH of dilution; the acid's own m c T moves with it "
        "into the water cell's payment and nets out");
  Check(Near(r.grid_kj, r.heat, 1e-3) &&
            w.Phase(M2Cell(w, 2, 1)).temperature == 293.15f &&
            w.Phase(M2Cell(w, 1, 1)).temperature > 293.15f,
        "m2/interface: the dilution heat lands in the WATER cell; cell A keeps its temperature");
  SetCell(&w, 2, 1, kM2Acid, g_tunables.chem_interface_floor_kg + 0.02f);
  RunPass(&w, &rows, t, true);
  Check(Near(w.Phase(M2Cell(w, 2, 1)).mass, g_tunables.chem_interface_floor_kg, 1e-4),
        "m2/interface: cell A is never taken below ChemInterfaceFloorKg");
}

void TestM2Precipitate() {
  printf("\n=== chemistry M2: precipitation, seen and unseen ===\n");
  const ElementTable t = MakeM2Table();
  for (int seen = 1; seen >= 0; --seen) {
    World w;
    BuildM2World(&w);
    SetCell(&w, 1, 1, kM2Water, 10.0f);
    Lanes(&w, 1, 1)[2] = 5.0f;
    w.NoteSoluteNonzero();
    ChemReactionTable rows;
    const ext::SetChemReactionKindTail iface = Kind(ext::kChemInterface, 1.0f);
    rows.Set(Row(kDilute, {{kM2Id[kM2Acid], 1.0f}}, {{kLaneAcidHash, 1.0f}}), &iface);
    const M2Run r = RunPass(&w, &rows, t, seen != 0);
    const double excess = 5.0 - 0.28 * 10.0;
    if (seen) {
      Check(r.ores.size() == 1 && r.ores[0].element == kM2Sulfate &&
                Near(r.ores[0].mass, excess, 1e-5) && r.ores[0].game_cell == 1 * kM2W + 1 &&
                Near(Lanes(&w, 1, 1)[2], 2.8, 1e-5),
            "m2/precipitate: a seen cell drops the excess over solubility as debris of the "
            "solid, AT the reacting cell (StateChangeOre)");
      const double mct = excess * kM2Cp[kM2Sulfate] * 293.15;
      Check(Near(r.precip, mct, 1e-4) && r.grid_kg == 0.0 && r.chem_grid == 0.0,
            "m2/precipitate: chem_precipitate is its m c T; no grid mass moved (lane -> debris)");
      Check(Near(r.grid_kj, r.heat - r.precip, 1e-3) &&
                Near(r.heat, -excess * (kHfSulfS - kHfSulfAq) / 1000.0, 2e-3) &&
                w.Phase(M2Cell(w, 1, 1)).temperature < 293.15f,
            "m2/precipitate: the heat of crystallisation is booked, the debris' m c T is paid "
            "by the solution (a lane holds none), and the books close");
    } else {
      Check(r.ores.empty() && Lanes(&w, 1, 1)[2] == 5.0f && r.grid_kj == 0.0,
            "m2/precipitate: an UNSEEN cell keeps the excess supersaturated: no debris, no heat, "
            "nothing deleted");
    }
  }
}

// A conduction residual (mean 723 J, end -356 J, against ~4.5e10 J in the grid).
// Conduction writes each end of a pair back as its own float (physics.h, `new_a - start + a`),
// so a pair that conserves in double need not conserve in the grid, and no ledger bucket sees
// the difference. Bodies: 24 + 12 water cells at 1000 kg and six acid cells of
// the run's 95.07 kg on the spill, 120 s at the run's mean reaction heat (pool 8.74 MJ, the
// spill's top row 24.22 MJ), paid in as a float temperature change and booked as exactly that
// change in double. With conduction off the books must close to the bit; with it on, the
// residual is conduction's rounding alone, and it grows with the writes: no fixed floor bounds it.
struct FloorRun {
  double mean = 0.0, se = 0.0, end = 0.0, peak = 0.0, floor = 0.0, acid_rise = 0.0;
  double at[4] = {};
  int samples = 0;
};
FloorRun RunFloor(const ElementTable& t, bool conduct) {
  constexpr int32_t kW = 32, kH = 10;
  World w;
  w.Allocate(kW, kH);
  auto cell = [&](int32_t x, int32_t y) -> PhaseEntry& {
    return w.Phase(w.Padded(static_cast<size_t>(y * kW + x)));
  };
  auto set = [&](int32_t x, int32_t y, uint16_t el, float kg) {
    PhaseEntry& e = cell(x, y);
    e.element = el;
    e.mass = kg;
    e.temperature = 300.0f;
  };
  for (int32_t y = 0; y < kH; ++y) {
    for (int32_t x = 0; x < kW; ++x) set(x, y, kM2Rock, 100.0f);
  }
  std::vector<std::pair<int32_t, int32_t>> pool, spill_top, body;
  for (int32_t y = 5; y <= 6; ++y) {
    for (int32_t x = 6; x <= 17; ++x) pool.push_back({x, y});
    for (int32_t x = 20; x <= 25; ++x) {
      body.push_back({x, y});
      if (y == 6) spill_top.push_back({x, y});
    }
  }
  for (const auto& p : pool) body.push_back(p);
  for (const auto& p : body) set(p.first, p.second, kM2Water, 1000.0f);
  for (int32_t x = 20; x <= 25; ++x) {
    set(x, 7, kM2Acid, static_cast<float>(95.0688 / 6.0));
    cell(x, 7).temperature = 280.0f;  // poured cold, so the pair clears Klei's 1 K dead zone
    body.push_back({x, 7});
  }
  double booked = 0.0;  // kJ, exactly what the payments changed
  auto pay = [&](const std::pair<int32_t, int32_t>& p, double kj) {
    PhaseEntry& e = cell(p.first, p.second);
    const double hc = static_cast<double>(e.mass) * t.SpecificHeat(e.element);
    const float before = e.temperature;
    e.temperature = static_cast<float>(static_cast<double>(before) + kj / hc);
    booked += hc * (static_cast<double>(e.temperature) - before);
  };
  const double dt = static_cast<double>(g_tunables.substep_seconds);
  const int per_second = static_cast<int>(std::lround(1.0 / dt));
  const double pool_kj = 8740.0 / 120.0 * dt / static_cast<double>(pool.size());
  const double spill_kj = 24219.0 / 120.0 * dt / static_cast<double>(spill_top.size());
  const double e0 = w.TotalGridEnergy(t);
  std::vector<double> r;
  FloorRun out;
  for (int s = 1; s <= 120 * per_second; ++s) {
    for (const auto& p : pool) pay(p, pool_kj);
    for (const auto& p : spill_top) pay(p, spill_kj);
    if (conduct) StepConduction(&w, t, 0);
    if (s % per_second != 0) continue;
    const double j = (w.TotalGridEnergy(t) - e0 - booked) * 1000.0;
    r.push_back(j);
    const int sec = s / per_second;
    if (sec % 30 == 0) out.at[sec / 30 - 1] = j;
  }
  double sum = 0.0, sq = 0.0;
  for (double v : r) {
    sum += v;
    out.peak = std::max(out.peak, std::fabs(v));
  }
  out.samples = static_cast<int>(r.size());
  out.mean = sum / out.samples;
  for (double v : r) sq += (v - out.mean) * (v - out.mean);
  out.se = std::sqrt(sq / (out.samples - 1)) / std::sqrt(static_cast<double>(out.samples));
  out.end = r.back();
  for (const auto& p : body) {
    const PhaseEntry& e = cell(p.first, p.second);
    out.floor += static_cast<double>(e.mass) * t.SpecificHeat(e.element) *
                 static_cast<double>(std::nextafter(e.temperature, INFINITY) - e.temperature) *
                 1000.0;
  }
  out.acid_rise = cell(20, 7).temperature - 280.0;
  return out;
}

void TestM2FloatFloor() {
  printf("\n=== chemistry M2: the ledger's float floor (NEUTRALISE N9) ===\n");
  const ElementTable t = MakeM2Table(true);
  for (int conduct = 0; conduct <= 1; ++conduct) {
    const FloorRun f = RunFloor(t, conduct != 0);
    printf("  conduction %s: residual mean %.3g J, SE %.3g J, end %.3g J, peak %.3g J; "
           "t+30/60/90/120 %.1f %.1f %.1f %.1f J; floor Sum m c ulp(T) %.1f J; acid %+.4f K\n",
           conduct ? "on " : "off", f.mean, f.se, f.end, f.peak, f.at[0], f.at[1], f.at[2],
           f.at[3], f.floor, f.acid_rise);
    if (!conduct) {
      Check(f.peak < 1e-3,
            "m2/floor: heat paid as a float temperature change and booked as that change closes "
            "to the double sum's rounding (< 1 mJ); the payment is not the floor");
    } else {
      // Informational past this check: the drift grows with the writes (a random walk, not a
      // floor; 9.8 kJ peak against Sum m c ulp(T) 4.6 kJ in one run), so no fixed bound
      // holds it; an in-game check of this balance runs with conduction off (MinConductionDelta).
      Check(f.acid_rise > 0.0 && f.peak > 0.0,
            "m2/floor: conduction's per-end float writes alone leave a residual (vanilla-class "
            "float drift, outside M2's books)");
    }
  }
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
  const ElementTable bare = MakeTable();
  ElementTable described = MakeTable();
  Describe(&described);
  Check(sizeof(ext::SetChemReactionMessage) == 80 && sizeof(OniChemMass) == 12 &&
            sizeof(OniChemApplySummary) == 40,
        "the payload and records are the sizes the ABI says");
  Check(bare.ChemFormationEnthalpyAttribute() >= 0 && bare.ChemAcidBaseAttribute() >= 0 &&
            bare.Attributes().At(bare.ChemAcidBaseAttribute())->arity == 2,
        "both chem.* attributes register first-party, acid_base at arity 2");
  TestRegistration();
  TestRoundTrip(described);
  TestDeterminism(described);
  TestRefusals(described, bare);
  TestResolve();
  TestM2Registration();
  TestM2Gate();
  TestM2Neutralise();
  TestM2SubUlp();
  TestM2Interface();
  TestM2Precipitate();
  TestM2FloatFloor();
  printf("\n%s\n", g_fail_count == 0 ? "done: all PASS" : "done: FAILURES PRESENT");
  const bool goldens_ok = goldens::CheckCount(goldens_path, "chemtest.checks", g_check_count,
                                              record_goldens, noncanonical);
  return (g_fail_count == 0 && goldens_ok) ? 0 : 1;
}
