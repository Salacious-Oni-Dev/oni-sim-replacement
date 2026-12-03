// The reaction table and its executors.
//
// One reaction table, two executors. The table is written by `ext::kSetChemReaction`;
// `ChemApply` below is the arithmetic, and `SIM_ChemApply` exposes it as a pure function so a
// building can run a row inside its own `Storage` (for example a chlor-alkali cell). The native
// cell pass calls the same function on world cells, which is the point of having exactly one.
//
// THE THREE INVARIANTS, each true by construction rather than by a caller's care:
//   * MASS. A row is kg per kg of extent and is refused at registration unless its two sides
//     agree to `kChemBalanceTolerance`. The products of an apply are the row times the extent.
//   * ENERGY. The products are born at ONE temperature: the consumed reactants' m*cp*T, plus the
//     work the caller supplied, minus the reaction enthalpy, over the products' m*cp. That is
//     "born at feed temperature, then the heat added in proportion to m*cp" written as the
//     single division it reduces to. Nothing is floored: an apply whose products
//     would be at or below 0 K is refused, so the arithmetic can never create energy.
//   * HESS. The enthalpy is never in the row. It is the products' `chem.formation_enthalpy` sum
//     minus the reactants', read when the row is applied, so A->B->A releases nothing.
//
// NOTHING HERE IS SAVED and nothing touches the world. The rows are content data the managed
// side re-pushes every load, as element attributes are.
#pragma once

#include <cmath>
#include <cstdint>
#include <vector>

#include "../abi/sim_abi_ext.h"
#include "physics.h"
#include "world.h"

namespace oni_sim {

struct ChemRow {
  int32_t id = 0;
  int32_t reactants = 0;
  int32_t products = 0;
  ext::ChemTerm terms[ext::kChemMaxTerms] = {};
  // What runs the row. kChemDirect (a building's apply) unless the message carried
  // the optional kind tail; `rate` is kChemInterface's kg of extent per second per shared face.
  int32_t kind = ext::kChemDirect;
  float rate = 0.0f;
  // Element-table indices of `terms`, resolved against `resolved_generation` of the table;
  // `kUnresolved` for a species the table does not hold.
  uint16_t index[ext::kChemMaxTerms] = {};
};

class ChemReactionTable {
 public:
  static constexpr uint16_t kUnresolved = 0xFFFF;

  // Validates and stores one row, replacing any row with the same id. Returns a ChemResult.
  // `tail` is the optional kind tail, null for an 80-byte message without one.
  int32_t Set(const ext::SetChemReactionMessage& m,
              const ext::SetChemReactionKindTail* tail = nullptr) {
    if (m.clear != 0) {
      for (size_t i = 0; i < rows_.size(); ++i) {
        if (rows_[i].id == m.reactionId) {
          rows_.erase(rows_.begin() + static_cast<std::ptrdiff_t>(i));
          break;
        }
      }
      return ext::kChemOk;
    }
    const int32_t r = m.reactantCount;
    const int32_t p = m.productCount;
    if (r < 1 || p < 1 || r + p > ext::kChemMaxTerms) return ext::kChemBadTerms;
    double kg_in = 0.0;
    double kg_out = 0.0;
    for (int32_t i = 0; i < r + p; ++i) {
      const float kg = m.terms[i].kgPerExtent;
      if (!(kg > 0.0f) || !std::isfinite(kg)) return ext::kChemBadTerms;
      // A species twice on ONE side is two rows' worth of bookkeeping in one and is refused;
      // the same species on both sides (a solvent passing through) is legal.
      const int32_t lo = i < r ? 0 : r;
      for (int32_t j = lo; j < i; ++j) {
        if (m.terms[j].idHash == m.terms[i].idHash) return ext::kChemBadTerms;
      }
      (i < r ? kg_in : kg_out) += static_cast<double>(kg);
    }
    if (std::fabs(kg_in - kg_out) > ext::kChemBalanceTolerance * kg_in) {
      return ext::kChemUnbalanced;
    }
    ChemRow row;
    if (tail != nullptr) {
      if (tail->kind != ext::kChemDirect && tail->kind != ext::kChemInSolution &&
          tail->kind != ext::kChemInterface) {
        return ext::kChemBadKind;
      }
      if (tail->kind == ext::kChemInterface &&
          (!(tail->rateKgPerSecond > 0.0f) || !std::isfinite(tail->rateKgPerSecond))) {
        return ext::kChemBadKind;
      }
      row.kind = tail->kind;
      row.rate = tail->kind == ext::kChemInterface ? tail->rateKgPerSecond : 0.0f;
    }
    row.id = m.reactionId;
    row.reactants = r;
    row.products = p;
    for (int32_t i = 0; i < r + p; ++i) {
      row.terms[i] = m.terms[i];
      row.index[i] = kUnresolved;
    }
    ++writes_;
    for (ChemRow& existing : rows_) {
      if (existing.id == row.id) {
        existing = row;
        return ext::kChemOk;
      }
    }
    if (static_cast<int32_t>(rows_.size()) >= ext::kChemMaxReactions) return ext::kChemTableFull;
    rows_.push_back(row);
    return ext::kChemOk;
  }

  const ChemRow* Find(int32_t id) const {
    for (const ChemRow& row : rows_) {
      if (row.id == id) return &row;
    }
    return nullptr;
  }
  int32_t Count() const { return static_cast<int32_t>(rows_.size()); }
  const std::vector<ChemRow>& Rows() const { return rows_; }
  // Whether any row is one `kPhaseChemistry` runs: the first half of the pass's gate.
  bool AnyCellRows() const {
    for (const ChemRow& row : rows_) {
      if (row.kind != ext::kChemDirect) return true;
    }
    return false;
  }
  // Whether any row is an Interface: such a row can start in a world whose lanes are all zero.
  bool AnyInterfaceRows() const {
    for (const ChemRow& row : rows_) {
      if (row.kind == ext::kChemInterface) return true;
    }
    return false;
  }
  // `StepChemistry`'s throttle: sim seconds since its last walk. Not saved, as effervescence's.
  float elapsed_seconds = 0.0f;

  // Whether the stored indices were computed against a different table, or a row was written
  // since. The export resolves behind a worker barrier only when this is true, so the steady
  // state costs no barrier at all.
  bool NeedsResolve(const ElementTable& elements) const {
    return resolved_writes_ != writes_ || resolved_generation_ != elements.Generation() ||
           !resolved_once_;
  }
  // Must run where nothing else reads the table's hash index (behind `WaitIdle`): the index is
  // built lazily on first use.
  void Resolve(const ElementTable& elements) {
    for (ChemRow& row : rows_) {
      for (int32_t i = 0; i < row.reactants + row.products; ++i) {
        const int32_t h = row.terms[i].idHash;
        row.index[i] = elements.HasHash(h) ? elements.IndexOfHash(h) : kUnresolved;
      }
    }
    resolved_writes_ = writes_;
    resolved_generation_ = elements.Generation();
    resolved_once_ = true;
  }

 private:
  std::vector<ChemRow> rows_;
  uint64_t writes_ = 0;
  uint64_t resolved_writes_ = 0;
  uint32_t resolved_generation_ = 0;
  bool resolved_once_ = false;
};

// The arithmetic. `row` must have been resolved against `elements`. On kChemOk, `out` holds
// the reactants consumed then the products made, and `summary` (never null here) is filled.
//
// With `world` given, a term whose species is bound to a solute lane is priced at the lane's
// AQUEOUS formation enthalpy (`kSetSoluteLane`), so a building that dissolves its product into a
// lane books the heat of solution; its cp is the element's when there is one, else 0 (a lane
// carries no heat capacity). Without `world` (a building's apply), every term is priced at its
// element's formation enthalpy.
inline int32_t ChemApply(const ChemRow& row, const ElementTable& elements,
                         const OniChemMass* inputs, int32_t input_count, float extent_kg,
                         double driven_j, OniChemMass* out, int32_t capacity,
                         OniChemApplySummary* summary, const World* world = nullptr) {
  *summary = OniChemApplySummary{};
  if ((input_count > 0 && inputs == nullptr) || input_count < 0 || !(extent_kg > 0.0f) ||
      !std::isfinite(extent_kg) || !(driven_j >= 0.0) || !std::isfinite(driven_j)) {
    return ext::kChemBadPayload;
  }
  const int32_t n = row.reactants + row.products;
  if (out == nullptr || capacity < n) return ext::kChemSmallOutput;
  double kg[ext::kChemMaxTerms];
  double cp[ext::kChemMaxTerms];  // J/(kg K)
  double hf[ext::kChemMaxTerms];  // J/kg
  double t_in[ext::kChemMaxTerms] = {};
  for (int32_t i = 0; i < n; ++i) {
    const int32_t lane = world != nullptr ? world->SoluteLaneOf(row.terms[i].idHash) : -1;
    if (lane >= 0) {
      const float v = world->SoluteLaneAt(lane).hf_aq_j_per_kg;
      if (!std::isfinite(v)) return ext::kChemUnsetEnthalpy;
      hf[i] = static_cast<double>(v);
      cp[i] = row.index[i] == ChemReactionTable::kUnresolved
                  ? 0.0
                  : static_cast<double>(elements.SpecificHeat(row.index[i])) * 1000.0;
      kg[i] = static_cast<double>(row.terms[i].kgPerExtent) * static_cast<double>(extent_kg);
      continue;
    }
    if (row.index[i] == ChemReactionTable::kUnresolved) return ext::kChemUnknownElement;
    float v = 0.0f;
    if (!elements.FormationEnthalpyOf(row.terms[i].idHash, &v) || !std::isfinite(v)) {
      return ext::kChemUnsetEnthalpy;
    }
    hf[i] = static_cast<double>(v);
    // Klei's specificHeatCapacity is J/(g K); the sim's mass is kg.
    cp[i] = static_cast<double>(elements.SpecificHeat(row.index[i])) * 1000.0;
    kg[i] = static_cast<double>(row.terms[i].kgPerExtent) * static_cast<double>(extent_kg);
  }
  double sensible_in = 0.0;
  for (int32_t i = 0; i < row.reactants; ++i) {
    const OniChemMass* found = nullptr;
    for (int32_t j = 0; j < input_count; ++j) {
      if (inputs[j].idHash == row.terms[i].idHash) {
        found = &inputs[j];
        break;
      }
    }
    if (found == nullptr) return ext::kChemShortInput;
    if (!(found->kg >= 0.0f) || !std::isfinite(found->kg) || !(found->temperatureK >= 0.0f) ||
        !std::isfinite(found->temperatureK)) {
      return ext::kChemBadPayload;
    }
    // The slack is for the caller's own rounding of extent = have / kgPerExtent, not a licence
    // to overdraw: the consumed figure written back is the row's, and the caller removes it.
    if (kg[i] > static_cast<double>(found->kg) * (1.0 + ext::kChemBalanceTolerance)) {
      return ext::kChemShortInput;
    }
    t_in[i] = static_cast<double>(found->temperatureK);
    sensible_in += kg[i] * cp[i] * t_in[i];
  }
  double enthalpy = 0.0;
  double capacity_out = 0.0;
  for (int32_t i = 0; i < n; ++i) {
    if (i < row.reactants) {
      enthalpy -= kg[i] * hf[i];
    } else {
      enthalpy += kg[i] * hf[i];
      capacity_out += kg[i] * cp[i];
    }
  }
  if (!(capacity_out > 0.0)) return ext::kChemNoHeatCapacity;
  const double heat = driven_j - enthalpy;
  const double t_out = (sensible_in + heat) / capacity_out;
  if (!(t_out > 0.0) || !std::isfinite(t_out)) return ext::kChemEnergyDeficit;
  for (int32_t i = 0; i < n; ++i) {
    out[i].idHash = row.terms[i].idHash;
    out[i].kg = static_cast<float>(kg[i]);
    out[i].temperatureK = static_cast<float>(i < row.reactants ? t_in[i] : t_out);
  }
  summary->status = ext::kChemOk;
  summary->reactantCount = row.reactants;
  summary->productCount = row.products;
  summary->enthalpyJ = enthalpy;
  summary->heatJ = heat;
  summary->drivenJ = driven_j;
  return ext::kChemOk;
}

// ================================================================================================
// THE CELL PASS -- `kPhaseChemistry`.
//
// The second executor of the one table. It runs the kChemInSolution and kChemInterface rows on
// world cells; kChemDirect rows are a building's and never run here.
//   * InSolution, inside ONE solvent cell: every reactant is a lane of `chem.solute_mass` or the
//     cell's own element (the solvent), every product a lane, the solvent, or a solid element
//     (debris in the cell). To completion of the limiting reactant, every pass.
//   * Interface, across a face: reactant 0 is the vanilla element of cell A (a liquid or a gas;
//     mixture-layer gas is not read), the rest are lanes or the solvent of the
//     face-adjacent solvent cell B, every product goes into B. `rate` kg of extent per second per
//     shared face, over the elapsed interval, never taking A below ChemInterfaceFloorKg.
//   * Precipitation, per lane of every reacting or solute-holding cell: a lane above its
//     solubility at the cell's temperature (`kSetSoluteLane`) gives the excess to the game as debris
//     of the species' SOLID element at the cell, on the StateChangeOre path. That path is gated on
//     the game seeing the cell (Klei's `SpawnOre` rule, physics.h's small-freeze push), so in an
//     unseen cell the excess stays in the lane, supersaturated, and is retried next pass: never
//     deleted, never forced.
//
// ENERGY, NOTHING CREATED. Lanes carry no heat capacity (they are T-less, the solvent's
// temperature is the solution's). Every product is born at the cell's temperature and every
// reactant leaves at its own, and the one payment into cell B closes the books:
//     pay = -dH + sum(removed reactants) m c T_src - sum(born products) m c T_B
// in kJ (Klei's cp is kJ/(kg K); `chem.formation_enthalpy` and a lane's aqueous enthalpy are J/kg).
// A lane-bound term is priced at the lane's aqueous enthalpy, so the heat of solution books when a
// precipitate leaves a lane and Hess holds over every path. The payment is `PayCellEnergy` with the
// transition deferred to the next substep's StepStateChange (not yet verified in game) and the
// ONIZ hand-off kept: what the cell cannot take goes to its gas neighbours, then its carry.
//
// LEDGER. chem_grid = the PhaseEntry mass the pass moved (into or out of a lane, or out as a direct
// solid product); chem_reaction_heat = what the payment landed plus born-minus-removed m c T;
// chem_precipitate = the debris' m c T. The grid changes by heat - precipitate per pass.
//
// WHAT IT CANNOT DISTURB. It returns on its first lines unless a cell row is registered, an element
// is a solvent, and either a solute is nonzero somewhere or an Interface row exists, so every
// vanilla world and every golden is byte-identical.
//
// THE WALK is the whole padded grid once per ChemPeriodSeconds, effervescence's shape, gated as
// above. Its cost is bounded by effervescence's walk (bench `--settle`, a 2000-cell acid pond);
// a walk that costs more needs an active list.
// ================================================================================================

namespace chem_detail {

// A term's role in one cell, resolved per pass.
enum TermClass : uint8_t { kTermSkip = 0, kTermLane, kTermElement };

struct PassRow {
  const ChemRow* row = nullptr;
  bool ok = false;
  TermClass cls[ext::kChemMaxTerms] = {};
  int8_t lane[ext::kChemMaxTerms] = {};
  double hf_kj[ext::kChemMaxTerms] = {};  // kJ per kg
  double cp[ext::kChemMaxTerms] = {};     // kJ/(kg K); 0 for a lane
  // The one non-solid element a term names other than an Interface's reactant 0: the solvent the
  // row needs cell B to be. kUnresolved = any solvent.
  uint16_t solvent = ChemReactionTable::kUnresolved;
  bool solid_product = false;  // a direct solid product: needs the cell seen
};

// Resolves one row for this pass. False (row skipped all pass) when a species is neither a bound
// lane nor a resolved element, an enthalpy is unset, or the row's shape is not one this executor
// can run (two different solvents, a non-solid non-solvent product, an Interface reactant 0 that
// is a lane or a solid).
inline bool ResolvePassRow(const ChemRow& row, const ElementTable& el, const World& w,
                           PassRow* out) {
  out->row = &row;
  const int32_t n = row.reactants + row.products;
  for (int32_t i = 0; i < n; ++i) {
    const int32_t h = row.terms[i].idHash;
    const bool interface_a = row.kind == ext::kChemInterface && i == 0;
    const int32_t lane = interface_a ? -1 : w.SoluteLaneOf(h);
    if (lane >= 0) {
      const float v = w.SoluteLaneAt(lane).hf_aq_j_per_kg;
      if (!std::isfinite(v)) return false;
      out->cls[i] = kTermLane;
      out->lane[i] = static_cast<int8_t>(lane);
      out->hf_kj[i] = static_cast<double>(v) / 1000.0;
      out->cp[i] = 0.0;
      continue;
    }
    const uint16_t idx = row.index[i];
    if (idx == ChemReactionTable::kUnresolved) return false;
    float v = 0.0f;
    if (!el.FormationEnthalpyOf(h, &v) || !std::isfinite(v)) return false;
    out->cls[i] = kTermElement;
    out->lane[i] = -1;
    out->hf_kj[i] = static_cast<double>(v) / 1000.0;
    out->cp[i] = static_cast<double>(el.SpecificHeat(idx));
    if (interface_a) {
      const uint8_t ph = el.Phase(idx);
      if (ph != kStateLiquid && ph != kStateGas) return false;
      continue;
    }
    if (i >= row.reactants && el.IsSolid(idx)) {
      out->solid_product = true;
      continue;
    }
    if (!el.IsSolvent(idx)) return false;
    if (out->solvent != ChemReactionTable::kUnresolved && out->solvent != idx) return false;
    out->solvent = idx;
  }
  out->ok = true;
  return true;
}

// The running books of one cell B over one pass.
struct CellBooks {
  double pay_kj = 0.0;
  double removed_kj = 0.0;  // m c T of reactants that left the grid
  double born_kj = 0.0;     // m c T of products born, debris included
  double grid_kg = 0.0;     // PhaseEntry mass moved, signed as the grid sees it
  bool reacted = false;
};

// Applies `extent` of `pr` in cell B (padded `b`, its PhaseEntry `cb`, its lanes `lanes`). For an
// Interface row `ca` is cell A's PhaseEntry, else null. The caller has checked every availability.
inline void ApplyExtent(const PassRow& pr, double extent, PhaseEntry* cb, float* lanes,
                        PhaseEntry* ca, int32_t game_b, std::vector<StateChangeOre>* ores,
                        CellBooks* books) {
  const ChemRow& row = *pr.row;
  const int32_t n = row.reactants + row.products;
  // A grid cell holds its mass as a float, so a term smaller than half its step (6.1e-5 kg at
  // 1000 kg) would round away while the lanes still paid for it (-12.5 g over a neutralisation run).
  // The extent shrinks to what every grid term actually moves, never past what was available,
  // so the lanes pay exactly for the grid's change; a term that cannot move at all defers.
  for (int32_t i = 0; i < n; ++i) {
    if (pr.cls[i] == kTermLane) continue;
    const bool reactant = i < row.reactants;
    const PhaseEntry* cell = (row.kind == ext::kChemInterface && i == 0) ? ca : cb;
    if (!reactant && row.index[i] != cb->element) continue;  // debris holds its own float
    const double per = static_cast<double>(row.terms[i].kgPerExtent);
    const float before = cell->mass;
    const double kg = per * extent;
    float next = static_cast<float>(static_cast<double>(before) + (reactant ? -kg : kg));
    double moved = std::fabs(static_cast<double>(next) - static_cast<double>(before));
    if (moved > kg) {
      next = std::nextafter(next, before);
      moved = std::fabs(static_cast<double>(next) - static_cast<double>(before));
    }
    if (moved / per < extent) extent = moved / per;
  }
  if (!(extent > 0.0)) return;
  const double tb = static_cast<double>(cb->temperature);
  double dh_kj = 0.0;
  for (int32_t i = 0; i < n; ++i) {
    const bool reactant = i < row.reactants;
    const double kg = static_cast<double>(row.terms[i].kgPerExtent) * extent;
    dh_kj += (reactant ? -kg : kg) * pr.hf_kj[i];
    if (pr.cls[i] == kTermLane) {
      float& lane = lanes[pr.lane[i]];
      const float next = static_cast<float>(static_cast<double>(lane) + (reactant ? -kg : kg));
      lane = next > 0.0f ? next : 0.0f;
      continue;
    }
    PhaseEntry* cell = (row.kind == ext::kChemInterface && i == 0) ? ca : cb;
    if (reactant) {
      const float before = cell->mass;
      const float next = static_cast<float>(static_cast<double>(before) - kg);
      cell->mass = next > 0.0f ? next : 0.0f;
      const double took = static_cast<double>(before) - static_cast<double>(cell->mass);
      books->removed_kj += took * pr.cp[i] * static_cast<double>(cell->temperature);
      books->grid_kg -= took;
      continue;
    }
    if (row.index[i] == cb->element) {
      const float before = cb->mass;
      cb->mass = static_cast<float>(static_cast<double>(before) + kg);
      const double gave = static_cast<double>(cb->mass) - static_cast<double>(before);
      books->born_kj += gave * pr.cp[i] * tb;
      books->grid_kg += gave;
      continue;
    }
    // A direct solid product: debris at B, at B's temperature. Its mass came out of the grid's
    // reactants or a lane, so it is in no grid bucket of its own.
    ores->push_back({game_b, row.index[i], static_cast<float>(kg), cb->temperature});
    books->born_kj += kg * pr.cp[i] * tb;
  }
  books->pay_kj += -dh_kj;
  books->reacted = true;
}

// The largest extent `pr` can run in B (and from A), before the rate cap. Lanes and the solvent are
// used to the floor; 0 when a reactant is missing.
inline double AvailableExtent(const PassRow& pr, const PhaseEntry& cb, const float* lanes,
                              const PhaseEntry* ca, float floor_kg) {
  const ChemRow& row = *pr.row;
  double extent = HUGE_VAL;
  for (int32_t i = 0; i < row.reactants; ++i) {
    double have = 0.0;
    if (pr.cls[i] == kTermLane) {
      have = static_cast<double>(lanes[pr.lane[i]]);
    } else {
      const PhaseEntry& cell = (row.kind == ext::kChemInterface && i == 0) ? *ca : cb;
      have = static_cast<double>(cell.mass) - static_cast<double>(floor_kg);
    }
    if (!(have > 0.0)) return 0.0;
    const double e = have / static_cast<double>(row.terms[i].kgPerExtent);
    if (e < extent) extent = e;
  }
  return extent == HUGE_VAL ? 0.0 : extent;
}

}  // namespace chem_detail

// The pass. `dt` is the substep's sim seconds; the walk runs once per ChemPeriodSeconds and
// reacts by the whole elapsed interval. `visible` / `debug_editing` are the frame's, for the
// debris gate; `ores` is the frame's StateChangeOre list; `pay(game_cell, kJ)` is
// `PayCellEnergy(game_cell, kJ, /*transition=*/false, /*book_chem=*/true)`.
template <typename Pay>
inline void StepChemistry(World* w, ChemReactionTable* table, const ElementTable& el, float dt,
                          const uint8_t* visible, bool debug_editing,
                          std::vector<StateChangeOre>* ores, Pay pay) {
  using namespace chem_detail;
  if (!table->AnyCellRows() || !el.AnySolvent()) return;
  float* solutes = w->SoluteMassData();
  if (solutes == nullptr) return;
  if (!w->SoluteMaybeNonzero() && !table->AnyInterfaceRows()) return;
  const Tunables tun = g_tunables;  // tunables.h, THE ONE RULE
  table->elapsed_seconds += dt;
  if (table->elapsed_seconds < tun.chem_period_seconds) return;
  const float elapsed = table->elapsed_seconds;
  table->elapsed_seconds = 0.0f;
  if (table->NeedsResolve(el)) table->Resolve(el);

  // Per pass: the runnable rows, the solvent flag and the "is some Interface row's A" flag per
  // element index, so the walk reads no attribute per cell.
  std::vector<PassRow> rows;
  rows.reserve(table->Rows().size());
  std::vector<uint8_t> solvent(static_cast<size_t>(el.Count()), 0);
  std::vector<uint8_t> a_elem(static_cast<size_t>(el.Count()), 0);
  for (int32_t i = 0; i < el.Count(); ++i) {
    solvent[static_cast<size_t>(i)] = el.IsSolvent(static_cast<uint16_t>(i)) ? 1 : 0;
  }
  for (const ChemRow& row : table->Rows()) {
    if (row.kind == ext::kChemDirect) continue;
    PassRow pr;
    if (!ResolvePassRow(row, el, *w, &pr)) continue;
    if (row.kind == ext::kChemInterface) a_elem[row.index[0]] = 1;
    rows.push_back(pr);
  }
  // A lane's solid element and its pure-phase enthalpy, for precipitation.
  uint16_t lane_solid[ext::kSoluteLanes];
  double lane_dh_kj[ext::kSoluteLanes] = {};  // aq -> solid, kJ per kg: hf_solid - hf_aq
  double lane_cp[ext::kSoluteLanes] = {};
  for (int32_t l = 0; l < ext::kSoluteLanes; ++l) {
    lane_solid[l] = ChemReactionTable::kUnresolved;
    const World::SoluteLane& sl = w->SoluteLaneAt(l);
    float hs = 0.0f;
    if (!sl.bound || std::isinf(sl.solubility293) || !el.HasHash(sl.species_hash)) continue;
    const uint16_t idx = el.IndexOfHash(sl.species_hash);
    if (!el.IsSolid(idx) || !el.FormationEnthalpyOf(sl.species_hash, &hs) || !std::isfinite(hs) ||
        !std::isfinite(sl.hf_aq_j_per_kg)) {
      continue;
    }
    lane_solid[l] = idx;
    lane_dh_kj[l] = (static_cast<double>(hs) - static_cast<double>(sl.hf_aq_j_per_kg)) / 1000.0;
    lane_cp[l] = static_cast<double>(el.SpecificHeat(idx));
  }

  ONI_SWEEP(kChemistry);
  const int32_t pw = w->PaddedWidth();
  const int32_t ph = w->PaddedHeight();
  const int32_t gw = w->GameWidth();
  const double floor_kg = tun.chem_interface_floor_kg;
  const double min_extent = tun.chem_min_extent_kg;
  static const int kDx[4] = {0, 0, -1, 1};
  static const int kDy[4] = {1, -1, 0, 0};
  for (int32_t y = 1; y + 1 < ph; ++y) {
    ONI_EXAMINED(kChemistry, pw - 2);
    for (int32_t x = 1; x + 1 < pw; ++x) {
      const size_t b = static_cast<size_t>(y) * static_cast<size_t>(pw) + static_cast<size_t>(x);
      PhaseEntry& cb = w->Phase(b);
      if (!solvent[cb.element] || !(cb.mass > 0.0f)) continue;
      const int32_t game_b = (y - 1) * gw + (x - 1);
      if (game_b < 0 || static_cast<size_t>(game_b) >= w->GameCount()) continue;
      const bool seen = debug_editing || (visible != nullptr && visible[game_b] != 0);
      float* lanes = solutes + b * static_cast<size_t>(ext::kSoluteLanes);
      CellBooks books;
      for (const PassRow& pr : rows) {
        if (pr.solvent != ChemReactionTable::kUnresolved && pr.solvent != cb.element) continue;
        if (pr.solid_product && !seen) continue;
        if (pr.row->kind == ext::kChemInSolution) {
          const double e = AvailableExtent(pr, cb, lanes, nullptr, floor_kg);
          if (e >= min_extent && e > 0.0) {
            ApplyExtent(pr, e, &cb, lanes, nullptr, game_b, ores, &books);
          }
          continue;
        }
        for (int k = 0; k < 4; ++k) {
          const size_t a = static_cast<size_t>(y + kDy[k]) * static_cast<size_t>(pw) +
                           static_cast<size_t>(x + kDx[k]);
          PhaseEntry& ca = w->Phase(a);
          if (!a_elem[ca.element] || ca.element != pr.row->index[0]) continue;
          double e = AvailableExtent(pr, cb, lanes, &ca, static_cast<float>(floor_kg));
          const double cap = static_cast<double>(pr.row->rate) * static_cast<double>(elapsed);
          if (e > cap) e = cap;
          if (e >= min_extent && e > 0.0) {
            ApplyExtent(pr, e, &cb, lanes, &ca, game_b, ores, &books);
            w->MarkProjectDirty(a);
            w->TouchSubstance(a);
          }
        }
      }
      // Precipitation: every bound lane with a solid element, against the cell's solvent mass.
      if (seen) {
        for (int32_t l = 0; l < ext::kSoluteLanes; ++l) {
          if (lane_solid[l] == ChemReactionTable::kUnresolved || !(lanes[l] > 0.0f)) continue;
          const double limit = static_cast<double>(w->SoluteLaneAt(l).SolubilityAt(cb.temperature)) *
                               static_cast<double>(cb.mass);
          const double excess = static_cast<double>(lanes[l]) - limit;
          if (!(excess >= min_extent)) continue;
          const float next = static_cast<float>(static_cast<double>(lanes[l]) - excess);
          const double kg = static_cast<double>(lanes[l]) - static_cast<double>(next);
          lanes[l] = next;
          ores->push_back({game_b, lane_solid[l], static_cast<float>(kg), cb.temperature});
          const double mct = kg * lane_cp[l] * static_cast<double>(cb.temperature);
          books.born_kj += mct;
          books.pay_kj += -kg * lane_dh_kj[l];
          w->NoteChemPrecipitate(mct);
          books.reacted = true;
        }
      }
      if (!books.reacted) continue;
      ONI_CHANGED(kChemistry);
      w->NoteSoluteNonzero();
      w->NoteChemGrid(books.grid_kg);
      w->NoteChemReactionHeat(books.born_kj - books.removed_kj);
      w->MarkProjectDirty(b);
      w->TouchSubstance(b);
      const double kj = books.pay_kj + books.removed_kj - books.born_kj;
      if (kj != 0.0) pay(game_b, kj);
    }
  }
}

}  // namespace oni_sim
