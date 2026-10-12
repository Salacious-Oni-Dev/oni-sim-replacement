// Germs: how they spread between cells, and how they grow and die inside one.
//
// Klei's `Disease` class. Three entry points matter and this
// file is all three:
//
//   * `Disease::UpdateCells` — one pair of neighbouring cells. Called from
//     `SimBase::UpdateData`, once for the right neighbour
//     and once for the one above, over the whole region, after the liquid sweep.
//   * `Disease::PostProcess` — the growth and decay sweep, plus the pass that
//     ages every cell's infestation counter. Called once per region, the
//     last thing `UpdateData` does before the substep counter turns over.
//   * `Disease::AddDiseaseToCell` — the only writer. Both of the above go
//     through it, and so does every message that puts germs into a cell.
//
// What is *not* here: `DiseaseEmitter` and `DiseaseConsumer` are components, registered by handle the way buildings are, and they are what
// makes a slime tile or a duplicant produce germs in the first place. Nothing in this file
// creates disease; it only moves, grows and kills what a message put there. The radiation
// block — which looks up `Radioactive Contaminants` by hash and seeds it into
// irradiated cells — belongs to the radiation subsystem and is likewise absent.
#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "tunables.h"
#include "world.h"

#include "census.h"

namespace oni_sim {

// A half-life of infinity means "never decays" and
// short-circuits to a factor of exactly 1 rather than going through `powf`, which would
// return 1 anyway but only for the finite inputs.
inline const float kDiseaseNeverDecays = std::numeric_limits<float>::infinity();

// One substep, negated, and the base. The game spells the decay `2^(-0.2/halfLife)` rather than the `0.5^(0.2/halfLife)` it is
// mathematically, and the same -0.2 is reused as the plain multiplier on the
// under-population death rate — so that rate is a positive kill and is *subtracted*.
//
// The base is the tunable `DiseaseDecayBase`, and the -0.2 is not a constant of its own: it is
// the negated substep, `-SubstepSeconds`, and negating a float is exact, so it is Klei's
// -0.20000000298023224f to the bit at the default.

// The only constant the pair sweep has. A neighbour pair moves an eighth of
// the count that separates them, scaled by the element's diffusion rate. The tunable
// `DiseaseDiffusionShare` (tunables.def).

// Klei's own cap: the infestation counter saturates at 254 rather than wrapping
// through 255, which is the value `minDiffusionInfestationTickCount` is compared against.
// The tunable `MaxInfestationTicks` (tunables.def), a ceiling.

// A half-life turned into the fraction that survives one substep. The two special cases are
// tested against 0 and against +inf, both before the call, so a
// zero half-life kills everything outright and an infinite one changes nothing.
inline float DiseaseDecayFactor(float half_life, const Tunables& tun) {
  if (half_life == 0.0f) return 0.0f;
  if (half_life == kDiseaseNeverDecays) return 1.0f;
  return std::pow(tun.disease_decay_base, -tun.substep_seconds / half_life);
}

// How much of a cell's germ count survives one substep at this temperature.
//
// `temperature_range` is `{minViable, minGrowth, maxGrowth, maxViable}` and the sweep walks
// it for the first entry the temperature does not exceed. The band between minGrowth and
// maxGrowth is the one case that returns 1 without looking at a half-life at all; below and
// above it the half-life is interpolated between the two entries that bracket the
// temperature, and outside the outermost entries it is held flat.
//
// The walk is spelled the way the game spells it because the ends matter. The loop breaks on
// an unordered compare, so a NaN temperature lands in the first band rather than falling off
// the end; and the `i - 1` that becomes -1 at the first entry is
// what makes the below-minViable case interpolate a range of zero width and so read a
// single half-life.
inline float DiseaseTemperatureFactor(const DiseaseInfo& d, float temperature,
                                      const Tunables& tun) {
  int hit = 3;      // the upper bracket
  int reached = 3;  // how many entries the temperature cleared
  int lower = 3;    // the lower bracket before the clamp
  for (int i = 0; i < 4; ++i) {
    if (!(temperature > d.temperature_range[i])) {
      lower = i - 1;
      reached = i;
      hit = i;
      break;
    }
  }
  const int lo_idx = lower >= 0 ? lower : hit;
  // The growth band. `lo_idx == 1 && reached == 2` is the temperature sitting between
  // minGrowth and maxGrowth, and it is the only exit that never reads a half-life.
  if (lo_idx == 1 && reached == 2) return 1.0f;

  const float hl_lo = d.temperature_half_lives[lo_idx];
  const float hl_hi = d.temperature_half_lives[hit];
  if (hl_lo == kDiseaseNeverDecays) return 1.0f;
  if (hl_hi == kDiseaseNeverDecays) return 1.0f;

  const float lo = d.temperature_range[lo_idx];
  const float span = d.temperature_range[hit] - lo;
  float t = 0.0f;
  if (span > 0.0f) t = (temperature - lo) / span;
  const float half_life = (1.0f - t) * hl_lo + t * hl_hi;
  return DiseaseDecayFactor(half_life, tun);
}

// `Disease::CalculateFinalDiseaseCount`. The merge rule on its own, with no
// cell attached: given what a container already holds and what is arriving, which disease
// survives and how many germs of it there are.
//
// The rule is not symmetric. Each side's claim is its count times its `strength`, and:
//
//   * If **A**'s claim is the larger one, the survivor is `countB - (claimA / claimB) * countA`
//     taken as an absolute value, with the sign choosing which of the two diseases it is.
//   * Otherwise B is dropped on the floor and A is returned unchanged. Not "the stronger one
//     wins" — A wins the tie *and* every case where B is stronger.
//
// This is the same arithmetic the merge inside `AddDiseaseToCell` does, so the two share one
// function here; the standalone entry point
// exists so that `do_remove` can merge into a `ConsumedMassInfo`, which is not a cell.
struct DiseaseMerge {
  uint8_t idx;
  int32_t count;
  // False only when the table cannot resolve one of the two indices, which is what a world
  // loaded before the disease table arrives looks like. Klei has no such check — its
  // `operator[]` is unchecked — so this is a guard rather than a behaviour.
  bool valid;
};

inline DiseaseMerge MergeDiseaseCounts(const DiseaseTable& table, uint8_t idx_a,
                                       int32_t count_a, uint8_t idx_b, int32_t count_b) {
  if (idx_a == idx_b) return DiseaseMerge{idx_a, count_b + count_a, true};
  if (idx_a == 0xFF) return DiseaseMerge{idx_b, count_b, true};
  if (idx_b == 0xFF) return DiseaseMerge{idx_a, count_a, true};

  const DiseaseInfo* a = table.Get(idx_a);
  const DiseaseInfo* b = table.Get(idx_b);
  if (a == nullptr || b == nullptr) return DiseaseMerge{idx_a, count_a, false};

  const float claim_a = static_cast<float>(count_a) * a->strength;
  const float claim_b = static_cast<float>(count_b) * b->strength;
  if (claim_b < claim_a) {
    const float ratio = claim_a / claim_b;
    const float left = static_cast<float>(count_b) - ratio * static_cast<float>(count_a);
    const int32_t signed_left = static_cast<int32_t>(left);
    return DiseaseMerge{signed_left < 0 ? idx_a : idx_b,
                        signed_left < 0 ? -signed_left : signed_left, true};
  }
  if (count_a < 0) return DiseaseMerge{idx_b, -count_a, true};
  return DiseaseMerge{idx_a, count_a, true};
}

// =======================================================================================
// ext::kSetMultiDiseasePolicy -- a cell that holds more than one disease.
// =======================================================================================
//
// EVERYTHING BELOW IS DEAD CODE WHEN THE POLICY IS OFF, and that is a structural claim rather
// than a hope. The three kernels each keep their vanilla body exactly as it was and dispatch
// to a separate multi-slot body at the top; no line of the vanilla path was refactored to be
// shared, because a shared helper is a place where a rounding order can change and a
// bit-exactness gate can only tell you afterwards. This shape is built for the gate: policy off must be bit-identical to Klei, and policy on with at most one disease
// per cell must be bit-identical to policy off.
//
// THE SLOT MODEL. Slot 0 is the four arrays vanilla already has, and holds the DOMINANT
// disease by `count * strength` -- the same ordering vanilla's own merge uses to decide a
// fight. Slots 1..kDiseaseSlots-1 are `World::DiseaseSlot`. Two invariants hold after every
// write, both maintained by `NormalizeDiseaseSlots`:
//
//   (a) COMPACTED, EMPTIES AT THE TAIL. Slot 0 empty implies every slot empty. The pair
//       sweep's clean-pair skip is a single compare against slot 0 (`StepDiseaseDiffusion`),
//       and it stays a single compare only because of this. Without it, the skip would become
//       an eight-slot scan of every clean cell in the world -- which is very nearly all of
//       them -- and the slot count would stop being free.
//   (b) DOMINANT FIRST. Everything that reads `DiseaseIdx` -- the projection, the germ
//       overlay, the save blob, `PrimaryElement` pickup -- reads slot 0 and must see the
//       disease a player would call "the one in this tile".

// Slot `s` of cell `c`, dispatching slot 0 to the legacy arrays. Written as four readers
// rather than one struct view because slot 0's four fields live in four different arrays.
inline uint8_t SlotIdx(const World& w, size_t c, int s) {
  return s == 0 ? w.DiseaseIdx(c) : w.DiseaseSlot(c, s).idx;
}
inline int32_t SlotCount(const World& w, size_t c, int s) {
  return s == 0 ? w.Disease()[c].count : w.DiseaseSlot(c, s).count;
}
inline uint8_t SlotInfest(const World& w, size_t c, int s) {
  return s == 0 ? w.DiseaseInfest()[c] : w.DiseaseSlot(c, s).infest;
}
inline float SlotAccum(const World& w, size_t c, int s) {
  return s == 0 ? w.DiseaseAccum()[c] : w.DiseaseSlot(c, s).accum;
}

// The claim a slot has on the cell: the same `count * strength` product `MergeDiseaseCounts`
// prices a fight with. An empty slot claims nothing, and an index the table cannot resolve
// claims nothing either -- which is what a world loaded before the disease table arrives
// looks like, and is the same guard `MergeDiseaseCounts` carries.
inline float SlotClaim(const DiseaseTable& table, const World& w, size_t c, int s) {
  const uint8_t idx = SlotIdx(w, c, s);
  if (idx == 0xFF) return 0.0f;
  const DiseaseInfo* d = table.Get(idx);
  if (d == nullptr) return 0.0f;
  return static_cast<float>(SlotCount(w, c, s)) * d->strength;
}

inline void ClearSlot(World* w, size_t c, int s) {
  if (s == 0) {
    w->MutableDiseaseIdx(c) = 0xFF;
    w->MutableDisease(c).count = 0;
    w->MutableDisease(c).diseaseHash = 0;
    w->MutableDiseaseInfest(c) = 0;
    w->MutableDiseaseAccum(c) = 0.0f;
    return;
  }
  w->MutableDiseaseSlot(c, s) = DiseaseSlotEntry{};
}

inline void WriteSlot(World* w, const DiseaseTable& table, size_t c, int s, uint8_t idx,
                      int32_t count, uint8_t infest, float accum) {
  if (s == 0) {
    w->MutableDiseaseIdx(c) = idx;
    w->MutableDisease(c).count = count;
    w->MutableDisease(c).diseaseHash = idx == 0xFF ? 0 : table.HashOf(idx);
    w->MutableDiseaseInfest(c) = infest;
    w->MutableDiseaseAccum(c) = accum;
    return;
  }
  DiseaseSlotEntry& e = w->MutableDiseaseSlot(c, s);
  e.idx = idx;
  e.count = count;
  e.infest = infest;
  e.accum = accum;
}

inline void CopySlot(World* w, const DiseaseTable& table, size_t c, int from, int to) {
  if (from == to) return;
  WriteSlot(w, table, c, to, SlotIdx(*w, c, from), SlotCount(*w, c, from),
            SlotInfest(*w, c, from), SlotAccum(*w, c, from));
}

inline void SwapSlots(World* w, const DiseaseTable& table, size_t c, int a, int b) {
  if (a == b) return;
  const uint8_t ai = SlotIdx(*w, c, a);
  const int32_t ac = SlotCount(*w, c, a);
  const uint8_t an = SlotInfest(*w, c, a);
  const float aa = SlotAccum(*w, c, a);
  CopySlot(w, table, c, b, a);
  WriteSlot(w, table, c, b, ai, ac, an, aa);
}

// ------------------------------------------------- the slot half of a whole-cell write
//
// AUDIT. Vanilla writes the four legacy arrays directly in a dozen places, and
// under the policy each of those is a write to slot 0 that leaves slots 1..7 standing. The
// audit sorted every one of them into two classes, and only the second is a defect:
//
//   CLASS 1, SELF-HEALING. The cell KEEPS its contents and one disease legitimately left it
//   -- a pair transfer that drained slot 0 (`StepGasPressure`), a consumer that took the
//   dominant disease (`ApplyConsumeDisease`), a count-only managed change
//   (`ApplyDiseaseModification` naming no disease; one that names a disease takes the slot add,
//   because Klei's handler relabels the cell rather than adding). Invariant (a) is broken for the rest of the substep and `StepDiseasePostProcess`'s ageing
//   pass repairs it by promoting slot 1, which is the right answer: those germs are still in
//   that cell. The cost is one substep in which `StepDiseaseDiffusion`'s clean-pair skip
//   reads an empty slot 0 and skips a cell that is not clean. Left alone, deliberately.
//
//   CLASS 2, A DEFECT. The cell's contents are DESTROYED or MOVED and slot 0 is cleared as
//   part of that -- `ClearCell`, the unstable-solid release, `SwapCells`, `ClearDisease`,
//   `SetDisease`, a dig, the world-init border ring. Here the ageing pass promoting slot 1 is
//   exactly wrong: it resurrects germs into a cell that was evaporated to vacuum, or leaves a
//   disease behind in a cell whose gas has swapped away. These two helpers are what those
//   sites call, and they are why this audit had to happen before the empty-slot fast path
//   below: a fast path is a claim about the invariant, so the invariant had to be true first.
//
// Both are no-ops with the policy off -- `disease_slots_` is empty then, so the guard is
// safety and not only bit-exactness -- and both are free until some cell has actually
// claimed a slot, which is what the monotone latch reports.
//
// THE TRANSFER HALF IS BUILT, and this paragraph used to say it was not. All
// three sites the audit registered -- the gas-pressure pair loop, `DoSublimation` and the germ
// consumer -- now move every occupied slot's share and not just the dominant one, through
// `TransferExtraDiseaseSlots` below. One thing about that piece is NOT a defect and is not
// going away: `ConsumedMassInfo` is a VANILLA 20-byte struct with room for one `diseaseIdx`,
// so the consumer can TAKE eight diseases but can only REPORT one through the array the game's
// own managed code reads. The other seven ride out on `sim.extra_disease_consumed` instead,
// which is an ext stream beside it rather than a change to a struct vanilla owns.
inline void ClearExtraDiseaseSlots(World* w, size_t c) {
  if (!w->MultiDisease() || !w->DiseaseSlotsMaybeUsed()) return;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    // Invariant (a) holds among slots 1..7 whatever slot 0 is doing -- every write past the
    // first goes through `WriteSlot`/`ClearSlot` under `NormalizeDiseaseSlots` -- so the
    // first empty one ends the occupied prefix.
    if (w->DiseaseSlot(c, s).idx == 0xFF) break;
    w->MutableDiseaseSlot(c, s) = DiseaseSlotEntry{};
  }
}

// The germs go where the matter goes. `SwapCells` exchanges slot 0 field by field because
// slot 0's four fields live in four different arrays; slots 1..7 are one struct and swap as
// one. The loop ends at the first index empty on BOTH sides, since either side's occupied
// prefix can be the longer.
inline void SwapExtraDiseaseSlots(World* w, size_t a, size_t b) {
  if (!w->MultiDisease() || !w->DiseaseSlotsMaybeUsed()) return;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    if (w->DiseaseSlot(a, s).idx == 0xFF && w->DiseaseSlot(b, s).idx == 0xFF) break;
    const DiseaseSlotEntry t = w->DiseaseSlot(a, s);
    w->MutableDiseaseSlot(a, s) = w->DiseaseSlot(b, s);
    w->MutableDiseaseSlot(b, s) = t;
  }
}

// Invariant (a) among slots 1..7 ONLY, leaving slot 0 exactly as it found it.
//
// `NormalizeDiseaseSlots` is the general repair and this is not a cheaper version of it: it
// deliberately does LESS. A transfer that drains one of a cell's extra slots leaves a hole in
// the middle of the occupied prefix, and every other reader of those slots -- this file's own
// `ClearExtraDiseaseSlots` and `SwapExtraDiseaseSlots`, `GrowCellMulti`, `AgeCellMulti` --
// stops at the first empty one, so the hole has to be closed before the substep continues.
// Calling the general repair instead would also PROMOTE a survivor into slot 0, and doing that
// inside `UpdatePressure`'s pair loop would defeat the gate that limits one source to one real
// transfer per substep: the second and third directional hits read a live slot-0 index of
// 0xFF and no-op, and a promotion puts a fresh valid index back under them, to be moved again
// at an amount priced for a different disease. So slot 0 is left broken here when it breaks,
// which is the CLASS 1 state the audit above describes, and the ageing pass repairs it.
inline void CompactExtraDiseaseSlots(World* w, size_t c) {
  int write = 1;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    if (w->DiseaseSlot(c, s).idx == 0xFF) continue;
    if (write != s) {
      w->MutableDiseaseSlot(c, write) = w->DiseaseSlot(c, s);
      w->MutableDiseaseSlot(c, s) = DiseaseSlotEntry{};
    }
    ++write;
  }
}

// ------------------------------------- the extras' half of a raw whole-cell disease write
//
// `DoSublimation`'s delivery (physics.h) does not MERGE a disease into the cell
// it fills -- it overwrites the cell's index and count outright, because the cell it is
// filling was vacuum or has just had its gas shoved into a neighbour. These two helpers are
// the slot-aware half of that, and they are deliberately not `TransferExtraDiseaseSlots`
// above: there is no snapshot at that site (slot 0 is read live there too) and there is no
// merge to resolve, so there is no `DiseaseTable` to consult and none is threaded in.
//
// `dst` KEEPS NOTHING. Clearing first is not tidiness, it is the class-2 fix this site needed
// in its own right: overwriting slot 0 while slots 1..7 stand leaves the cell's old dominant
// disease destroyed and its minor ones alive, which breaks invariant (b) and hands the ageing
// pass a cell whose "dominant" disease is one the player never saw. The first audit
// filed this site under CLASS 1 on the strength of its TRANSFER being incomplete and missed
// that its WRITE was a class-2 defect as well.
inline void CopyExtraDiseaseSlotsScaled(World* w, size_t src, size_t dst, float fraction) {
  if (!w->MultiDisease() || !w->DiseaseSlotsMaybeUsed()) return;
  int write = 1;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    const DiseaseSlotEntry e = w->DiseaseSlot(src, s);
    if (e.idx == 0xFF) break;
    const int32_t amount = static_cast<int32_t>(fraction * static_cast<float>(e.count));
    // Truncated, and a slot whose share rounds to nothing simply does not arrive -- the same
    // rule `disease_share` applies to slot 0 one line above the call site.
    if (amount <= 0) continue;
    DiseaseSlotEntry& d = w->MutableDiseaseSlot(dst, write);
    d = e;
    d.count = amount;
    ++write;
  }
  for (int s = write; s < ext::kDiseaseSlots; ++s) {
    if (w->DiseaseSlot(dst, s).idx == 0xFF) break;
    w->MutableDiseaseSlot(dst, s) = DiseaseSlotEntry{};
  }
}

// `fraction` of each of `src`'s extra slots stops existing, the twin of vanilla's
// `MutableDisease(n).count -= disease_share` on slot 0.
//
// It is called on BOTH of `DoSublimation`'s exits, including the one where the germs are
// never delivered anywhere, because that is what slot 0 does there: the solid pays its share
// whether or not the free cell takes it (the merge path's disease rule lives inside
// Klei's merge and is not modelled), and germs that behave better than the dominant disease
// purely for sitting in slot 3 would be a policy-on divergence in the one place nobody would
// think to look for one.
inline void DrainExtraDiseaseSlots(World* w, size_t src, float fraction) {
  if (!w->MultiDisease() || !w->DiseaseSlotsMaybeUsed()) return;
  bool drained = false;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    DiseaseSlotEntry& e = w->MutableDiseaseSlot(src, s);
    if (e.idx == 0xFF) break;
    const int32_t amount = static_cast<int32_t>(fraction * static_cast<float>(e.count));
    if (amount <= 0) continue;
    const int32_t remaining = e.count - amount;
    if (remaining < 1) {
      e = DiseaseSlotEntry{};
      drained = true;
    } else {
      e.count = remaining;
    }
  }
  if (drained) CompactExtraDiseaseSlots(w, src);
}

// ------------------------------------------------------------- the read half of the ABI
//
// Every disease one cell holds, DOMINANT FIRST -- which is invariant (b) rather than a sort
// done here -- into a caller's buffer. Returns how many the cell HAS, which may exceed `max`:
// the return value sizes the buffer, it does not report the copy. `out` may be null, which
// counts without copying so a caller can size a buffer before it owns one.
//
// It lives here rather than inside `SIM_ExtReadCellDiseases` so that the walk is testable
// without loading the DLL: gastest owns a real disease table and cells holding three diseases,
// and vftest owns the export's boundary behaviour. The export is the four lines of argument
// checking around this call and nothing else.
//
// The loop stops at the first empty slot on invariant (a) -- slot 0 empty implies every slot
// empty -- the same single compare the pair sweep's clean-cell skip is built on.
inline int32_t ReadCellDiseases(const World& w, size_t c, ext::ExtCellDisease* out,
                                int32_t max) {
  const int slots = w.DiseaseSlotCount();
  int32_t n = 0;
  for (int s = 0; s < slots; ++s) {
    const uint8_t idx = SlotIdx(w, c, s);
    if (idx == 0xFF) break;
    if (out != nullptr && n < max) {
      out[n].diseaseIdx = idx;
      out[n].count = SlotCount(w, c, s);
      out[n].infest = SlotInfest(w, c, s);
    }
    ++n;
  }
  return n;
}

// The consumer's half: `fraction` of each extra slot leaves the cell AND is remembered, so
// that `World::ExtraDiseaseEndConsume` can report it on "sim.extra_disease_consumed".
//
// The plain product is deliberate, and it is the one place this could have been "better" than
// vanilla and must not be. Slot 0's share is `(int)(count * (take / mass_before))`, truncated,
// so a consumer that drains a cell leaves slot 0's rounding remainder behind to be destroyed a
// line later by `ClearCellDisease`. Rounding the extras up to the whole count when the cell
// empties -- which is what `World::PayloadConsume` correctly does for a liquid payload, where
// the remainder is a real quantity of matter with nowhere to go -- would make a germ in slot 3
// survive a consumer that a germ in slot 0 does not.
inline void ConsumeExtraDiseaseSlots(World* w, size_t cell, float fraction) {
  if (!w->MultiDisease() || !w->DiseaseSlotsMaybeUsed()) return;
  bool drained = false;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    DiseaseSlotEntry& e = w->MutableDiseaseSlot(cell, s);
    if (e.idx == 0xFF) break;
    const int32_t amount = static_cast<int32_t>(fraction * static_cast<float>(e.count));
    if (amount <= 0) continue;
    w->NoteExtraDiseaseConsumed(e.idx, amount);
    const int32_t remaining = e.count - amount;
    if (remaining < 1) {
      e = DiseaseSlotEntry{};
      drained = true;
    } else {
      e.count = remaining;
    }
  }
  if (drained) CompactExtraDiseaseSlots(w, cell);
}

// Restores both invariants. Called after every write that can break one, which is every
// write: an add, a transfer, a growth step.
//
// THE EMPTY-SLOT FAST PATH, and the measurement that forced it. Before it, the two loops
// below ran unconditionally on every call: `bench --settle 4000` on the asteroid makes
// 4,936,443 `AddDiseaseToCell` calls per 50 measured ticks, 99.99% of them no-ops, and
// `StepDiseasePostProcess`'s ageing pass adds one call for every cell in the world every
// substep on top of that. Fourteen scattered reads into an 8.37 MB array, ~1.4M of them a
// frame, for a cell that holds one disease or none. That was the whole of the unexplained
// +0.55 ms on `StepGasPressure` and most of the +0.72 ms on `StepDisease`; an earlier
// comment here claimed "a clean cell exits on the first compare", which was not what the
// code did.
//
// Two gates, cheapest first, and they are two because neither alone is enough:
//
//   (a) THE GLOBAL LATCH. No cell has ever claimed a slot, so there is nothing to walk and
//       not even one scattered read is paid. Free on the world this policy is actually for
//       -- the slot count is chosen to make overflow rare -- but it is GLOBAL, so it stops paying the
//       moment one cell anywhere overflows.
//   (b) THE PER-CELL TEST. Slot 1 empty means slots 2..7 are empty by invariant (a), so the
//       only slot that can hold anything is slot 0 and the whole normalisation collapses to
//       vanilla's own zero test. One scattered read instead of fourteen, and unlike (a) it
//       keeps paying at real occupancy: a world where one cell in a hundred holds two
//       diseases still takes this exit on the other ninety-nine.
//
// Why the collapse is exact rather than close. With slots 1..7 empty: step 1 can only reach
// slot 0; step 2 leaves `write` at 0 or 1 and moves nothing; step 3 needs `write >= 2` and
// never runs. So the body below, entered in that state, does exactly what this line does.
inline void NormalizeDiseaseSlots(World* w, const DiseaseTable& table, size_t c) {
  if (!w->DiseaseSlotsMaybeUsed() || w->DiseaseSlot(c, 1).idx == 0xFF) {
    if (w->DiseaseIdx(c) != 0xFF && w->Disease()[c].count <= 0) ClearSlot(w, c, 0);
    return;
  }

  const int slots = ext::kDiseaseSlots;

  // 1. A slot whose count has reached zero or below stops existing, which is vanilla's own
  //    rule for the cell applied to the slot.
  for (int s = 0; s < slots; ++s) {
    if (SlotIdx(*w, c, s) != 0xFF && SlotCount(*w, c, s) <= 0) ClearSlot(w, c, s);
  }

  // 2. Compact, preserving relative order so the result does not depend on which slot
  //    happened to empty.
  int write = 0;
  for (int s = 0; s < slots; ++s) {
    if (SlotIdx(*w, c, s) == 0xFF) continue;
    if (write != s) {
      CopySlot(w, table, c, s, write);
      ClearSlot(w, c, s);
    }
    ++write;
  }

  // 3. Dominant first. Strictly greater, so a tie keeps the slot that was already ahead and
  //    the order does not churn between two equal diseases on every substep.
  if (write >= 2) {
    int best = 0;
    float best_claim = SlotClaim(table, *w, c, 0);
    for (int s = 1; s < write; ++s) {
      const float claim = SlotClaim(table, *w, c, s);
      if (claim > best_claim) {
        best_claim = claim;
        best = s;
      }
    }
    if (best != 0) SwapSlots(w, table, c, 0, best);
  }
}

// ---------------------------------------------------- install a load's disease slots
//
// Called at the top of the first frame after a load that runs physics, after the policy has
// reached the world and before any kernel (simdll.cpp, beside `SetMultiDisease`). See
// `World::PendingDiseaseSlots` for why a load cannot do this itself. Every entry leaves the
// pending list here, installed or dropped, and nothing is ever installed later than this.
//
// An entry is DROPPED, and counted, when:
//   * the policy is off -- the same rule as switching it off, which destroys the extra slots
//     rather than merging them into slot 0 (`World::SetMultiDisease`);
//   * its cell no longer holds, in slot 0, the disease the blob had there. Queued messages
//     and the load-time state transitions run between the load and this frame; an entry
//     belongs beside its dominant disease, and a cell that has lost that disease has lost the
//     context the entry was saved in;
//   * this disease table does not know its hash (a mod's disease uninstalled), or it names
//     the disease slot 0 already holds, or the cell has no free slot left for it. Our own
//     writer produces neither of the last two; a hand-edited blob can.
//
// What survives goes through `WriteSlot`, the funnel, and each touched cell is normalized
// afterwards, so both invariants hold whatever order the blob listed a cell's slots in.
inline void InstallPendingDiseaseSlots(World* w, const DiseaseTable& table) {
  std::vector<PendingDiseaseSlot> pending = w->TakePendingDiseaseSlots();
  if (pending.empty()) return;
  if (!w->MultiDisease()) {
    w->SetDiseaseSlotInstallResult(0, static_cast<int32_t>(pending.size()));
    return;
  }
  int32_t restored = 0;
  int32_t dropped = 0;
  std::vector<size_t> touched;
  for (const PendingDiseaseSlot& pd : pending) {
    const SaveDiseaseSlot& e = pd.entry;
    const size_t c = static_cast<size_t>(e.cell);
    if (e.cell < 0 || c >= w->PaddedCount() || pd.slot0_hash == 0 || w->DiseaseIdx(c) == 0xFF ||
        w->Disease()[c].diseaseHash != pd.slot0_hash) {
      ++dropped;
      continue;
    }
    const uint8_t idx = table.IndexOfHash(e.diseaseHash);
    if (idx == 0xFF || idx == w->DiseaseIdx(c)) {
      ++dropped;
      continue;
    }
    int free_slot = -1;
    bool duplicate = false;
    for (int s = 1; s < ext::kDiseaseSlots; ++s) {
      const uint8_t held = w->DiseaseSlot(c, s).idx;
      if (held == 0xFF) {
        free_slot = s;
        break;
      }
      if (held == idx) {
        duplicate = true;
        break;
      }
    }
    if (duplicate || free_slot < 0) {
      ++dropped;
      continue;
    }
    WriteSlot(w, table, c, free_slot, idx, e.count, e.infest, e.accum);
    ++restored;
    if (touched.empty() || touched.back() != c) touched.push_back(c);
  }
  for (size_t c : touched) NormalizeDiseaseSlots(w, table, c);
  w->SetDiseaseSlotInstallResult(restored, dropped);
}

// The multi-slot half of `AddDiseaseToCell`. Same signature, same meaning: `count` germs of
// `idx` arrive at `cell`.
//
// Four outcomes, and only the last one loses information:
//
//   * The cell already holds this disease: the counts add. No infestation reset, because the
//     cell's identity did not change -- vanilla's rule, applied per slot.
//   * A free slot: the newcomer takes it, at infestation age 0, which is what vanilla does
//     when a cell's disease changes identity.
//   * A free slot but nothing to put in it (`count <= 0`, a removal of a disease this cell
//     does not have): nothing happens. Vanilla would have run a merge here whose arithmetic
//     divides by a zero claim; there is no information to preserve and no reason to inherit
//     the edge case.
//   * NO free slot -- the overflow case, and the only place germs are still destroyed. Today's
//     `MergeDiseaseCounts` runs between the newcomer and the WEAKEST resident. That is the
//     vanilla rule applied at the boundary rather than a new rule invented for it, so the
//     failure mode of this model is the current model.
inline void AddDiseaseToCellMulti(World* w, const DiseaseTable& table, size_t cell,
                                  uint8_t idx, int32_t count) {
  const int slots = ext::kDiseaseSlots;

  // A no-op add still reaches vanilla's zero test, which is how a cell left holding a
  // non-positive count gets cleared. Normalizing is that test over every slot.
  if (idx == 0xFF || count == 0) {
    NormalizeDiseaseSlots(w, table, cell);
    return;
  }

  int match = -1;
  int free_slot = -1;
  for (int s = 0; s < slots; ++s) {
    const uint8_t si = SlotIdx(*w, cell, s);
    if (si == idx) {
      match = s;
      break;
    }
    // Invariant (a) means the first empty slot is the only one worth remembering.
    if (si == 0xFF) {
      free_slot = s;
      break;
    }
  }

  if (match >= 0) {
    WriteSlot(w, table, cell, match, idx, SlotCount(*w, cell, match) + count,
              SlotInfest(*w, cell, match), SlotAccum(*w, cell, match));
  } else if (free_slot >= 0) {
    if (count > 0) WriteSlot(w, table, cell, free_slot, idx, count, 0, 0.0f);
  } else {
    int weakest = 0;
    float weakest_claim = SlotClaim(table, *w, cell, 0);
    for (int s = 1; s < slots; ++s) {
      const float claim = SlotClaim(table, *w, cell, s);
      if (claim < weakest_claim) {
        weakest_claim = claim;
        weakest = s;
      }
    }
    const uint8_t cur_idx = SlotIdx(*w, cell, weakest);
    const DiseaseMerge m =
        MergeDiseaseCounts(table, cur_idx, SlotCount(*w, cell, weakest), idx, count);
    if (!m.valid) return;
    // Vanilla resets the infestation age when the identity changes and keeps the growth
    // remainder unless the slot empties, which `NormalizeDiseaseSlots` then does.
    const uint8_t infest = m.idx == cur_idx ? SlotInfest(*w, cell, weakest) : 0;
    WriteSlot(w, table, cell, weakest, m.idx, m.count, infest,
              SlotAccum(*w, cell, weakest));
  }

  NormalizeDiseaseSlots(w, table, cell);
}

// `Disease::AddDiseaseToCell`. Merges `count` germs of `idx` into whatever the
// cell already holds and writes the result back.
//
// The merge is the interesting part, and it is not symmetric. When the two diseases differ,
// each side's claim on the cell is its count times its `strength`, and:
//
//   * If the **resident** claim is the larger one, the incoming germs are consumed and the
//     survivor is `residentCount * (residentClaim / incomingClaim) - incomingCount`, taken
//     as an absolute value with whichever disease the sign picks out.
//   * Otherwise the incoming germs are dropped on the floor and the cell is left exactly as
//     it was. Not "the stronger one wins" — the resident wins the tie *and* every case where
//     the newcomer is stronger. `CalculateFinalDiseaseCount` is the same
//     arithmetic in a standalone function and has the same asymmetry, so this is Klei's
//     rule rather than an artefact of one call site.
//
// A count that reaches zero or below clears the cell outright, and a cell whose disease
// *changes identity* has its infestation age reset while one that merely gains germs of the
// disease it already had does not.
inline void AddDiseaseToCell(World* w, const DiseaseTable& table, size_t cell, uint8_t idx,
                             int32_t count) {
  // ext::kSetMultiDiseasePolicy. Everything below this line is the vanilla body, untouched.
  if (w->MultiDisease()) {
    AddDiseaseToCellMulti(w, table, cell, idx, count);
    return;
  }
  const uint8_t cur_idx = w->DiseaseIdx(cell);
  const int32_t cur_count = w->Disease()[cell].count;

  // The resident is A and the newcomer is B. The `idx == 0xFF` case falls out of the shared
  // rule as "keep what you have", and still falls through to the write and the zero test
  // below, as the game's sim does.
  const DiseaseMerge m = MergeDiseaseCounts(table, cur_idx, cur_count, idx, count);
  if (!m.valid) return;
  const uint8_t final_idx = m.idx;
  const int32_t final_count = m.count;

  w->MutableDiseaseIdx(cell) = final_idx;
  w->MutableDisease(cell).count = final_count;
  w->MutableDisease(cell).diseaseHash =
      final_idx == 0xFF ? 0 : table.HashOf(final_idx);

  if (final_count > 0) {
    if (final_idx != cur_idx) w->MutableDiseaseInfest(cell) = 0;
    return;
  }
  w->MutableDiseaseIdx(cell) = 0xFF;
  w->MutableDisease(cell).count = 0;
  w->MutableDisease(cell).diseaseHash = 0;
  w->MutableDiseaseInfest(cell) = 0;
  w->MutableDiseaseAccum(cell) = 0.0f;
}

// ------------------------------------------ the extras' half of master's germ carriers
//
// Master grew a dozen germ carriers while this policy was being built on its own branch: the
// liquid mover's share, both displacements' slices and whole-cell moves, the
// off-gas and sublimation deliveries, partial melt, the overfull liquid's upward
// push, and the ore and falling-liquid hand-offs (spawned, frozen and condensed, and the transition ore).
// Each moves slot 0 by vanilla's own rule. These five helpers give every one of them the
// same rule for slots 1..7, so a minor disease travels exactly as the dominant one would:
//
//   load   the cell's extra diseases, from the LIVE cell or from the substep's SNAPSHOT --
//          whichever the call site prices slot 0 against;
//   share  each one's share, `(int)(fraction * (float)count)`, truncated like slot 0's;
//   deliver  into a destination cell, merged by `AddDiseaseToCell`;
//   pay    the same shares out of the source's live slots, matched by disease index (see
//          `TransferExtraDiseaseSlots` for why by index);
//   hand off  to the game, when the record that carries slot 0 has room for one disease only:
//          the extras go out on "sim.extra_disease_consumed" with a hand-off kind and the
//          record's game cell as the id.
//
// All of it is empty -- `n == 0`, every loop zero trips -- with the policy off, and while no
// cell has ever overflowed into slot 1.
struct ExtraGerms {
  int n = 0;
  uint8_t idx[ext::kDiseaseSlots - 1];
  int32_t count[ext::kDiseaseSlots - 1];
};

inline void LoadExtraGermsLive(const World& w, size_t c, ExtraGerms* g) {
  g->n = 0;
  if (!w.MultiDisease() || !w.DiseaseSlotsMaybeUsed()) return;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    const DiseaseSlotEntry& e = w.DiseaseSlot(c, s);
    if (e.idx == 0xFF) break;
    if (e.count <= 0) continue;
    g->idx[g->n] = e.idx;
    g->count[g->n] = e.count;
    ++g->n;
  }
}

// `snap` is the extra slots' half of the snapshot the call site's slot 0 is priced against
// (`DiseaseSweepStartSlots` beside `DiseaseSweepStart`, `GasDiseaseSweepStartSlots` beside
// `GasDiseaseSweepStart`). One that was not taken for this grid loads nothing, as
// `TransferExtraDiseaseSlots` refuses it.
inline void LoadExtraGermsSnapshot(const World& w, const std::vector<DiseaseSlotEntry>& snap,
                                   size_t c, ExtraGerms* g) {
  g->n = 0;
  if (!w.MultiDisease() || !w.DiseaseSlotsMaybeUsed()) return;
  const size_t k = static_cast<size_t>(kExtraDiseaseSlots);
  if (snap.size() != w.PaddedCount() * k) return;
  for (size_t s = 0; s < k; ++s) {
    const DiseaseSlotEntry& e = snap[c * k + s];
    if (e.idx == 0xFF) break;
    if (e.count <= 0) continue;
    g->idx[g->n] = e.idx;
    g->count[g->n] = e.count;
    ++g->n;
  }
}

inline void ShareExtraGerms(const ExtraGerms& g, float fraction, int32_t* out) {
  for (int i = 0; i < g.n; ++i) {
    out[i] = static_cast<int32_t>(fraction * static_cast<float>(g.count[i]));
  }
}

inline void DeliverExtraGerms(World* w, const DiseaseTable& table, size_t dst,
                              const ExtraGerms& g, const int32_t* share) {
  for (int i = 0; i < g.n; ++i) {
    if (share[i] > 0) AddDiseaseToCell(w, table, dst, g.idx[i], share[i]);
  }
}

inline void PayExtraGerms(World* w, size_t src, const ExtraGerms& g, const int32_t* share) {
  if (g.n == 0) return;
  bool drained = false;
  for (int i = 0; i < g.n; ++i) {
    if (share[i] <= 0) continue;
    for (int t = 1; t < ext::kDiseaseSlots; ++t) {
      DiseaseSlotEntry& l = w->MutableDiseaseSlot(src, t);
      if (l.idx != g.idx[i]) continue;
      const int32_t remaining = l.count - share[i];
      if (remaining < 1) {
        l = DiseaseSlotEntry{};
        drained = true;
      } else {
        l.count = remaining;
      }
      break;
    }
  }
  if (drained) CompactExtraDiseaseSlots(w, src);
}

inline void HandOffExtraGerms(World* w, int32_t kind, int64_t game_cell, const ExtraGerms& g,
                              const int32_t* share) {
  for (int i = 0; i < g.n; ++i) {
    if (share[i] > 0) {
      w->NoteExtraDiseaseHandedOff(kind, static_cast<int32_t>(game_cell), g.idx[i], share[i]);
    }
  }
}

// ----------------------------------------------- the transfer half: every slot, not slot 0
//
// `fraction` of each of `src`'s EXTRA slots moves to `dst`, priced against `snap` -- the
// start-of-substep copy -- exactly as the caller prices slot 0. Slot 0 is not touched here:
// its transfer is vanilla's own code and stays vanilla's own code, bit for bit.
//
// WHY THE SNAPSHOT AND NOT THE GRID. See `GasDiseaseSweepStartSlots` in world.h. In one word:
// the three directional hits have to price against one fixed number or the same disease leaves
// a cell at a different rate depending on which slot it is sitting in.
//
// WHY THE SNAPSHOT ENTRY IS MATCHED TO A LIVE SLOT BY DISEASE INDEX AND NOT BY SLOT NUMBER.
// A cell that has RECEIVED germs earlier in this same sweep has had `NormalizeDiseaseSlots`
// run on it by `AddDiseaseToCellMulti`, which re-sorts by dominance -- so snapshot slot 3 and
// live slot 3 need not be the same disease. Matching by index makes this conservative in the
// one direction that matters: a disease the snapshot lists but the live cell no longer holds
// in slots 1..7 is SKIPPED rather than guessed at, and a disease promoted into slot 0 since
// the snapshot is left to slot 0's own transfer, so nothing can move twice.
//
// The live search does not break on the first empty slot, because this loop itself can have
// just emptied one. The compaction at the end is what closes that hole again.
inline void TransferExtraDiseaseSlots(World* w, const DiseaseTable& table,
                                      const std::vector<DiseaseSlotEntry>& snap, size_t src,
                                      size_t dst, float fraction) {
  if (!w->MultiDisease() || !w->DiseaseSlotsMaybeUsed()) return;
  // The per-cell gate, the same one `NormalizeDiseaseSlots` takes: slot 1 empty means this
  // cell has nothing past the dominant disease and there is nothing here to move.
  if (w->DiseaseSlot(src, 1).idx == 0xFF) return;
  const size_t k = static_cast<size_t>(kExtraDiseaseSlots);
  // A policy that is on but whose snapshot has not been taken for this grid is a
  // half-initialised state, not a licence to read a stale one -- `StepDiseaseDiffusion` makes
  // the same refusal about its own snapshot for the same reason.
  if (snap.size() != w->PaddedCount() * k) return;
  const size_t base = src * k;

  bool drained = false;
  for (int s = 1; s < ext::kDiseaseSlots; ++s) {
    const DiseaseSlotEntry e = snap[base + static_cast<size_t>(s - 1)];
    if (e.idx == 0xFF) break;  // invariant (a) held when the snapshot was taken
    if (e.count <= 0) continue;
    const int32_t amount = static_cast<int32_t>(fraction * static_cast<float>(e.count));
    if (amount <= 0) continue;
    int live = -1;
    for (int t = 1; t < ext::kDiseaseSlots; ++t) {
      if (w->DiseaseSlot(src, t).idx == e.idx) {
        live = t;
        break;
      }
    }
    if (live < 0) continue;
    AddDiseaseToCell(w, table, dst, e.idx, amount);
    // `AddDiseaseToCell` normalises the DESTINATION, never the source, so `live` is still the
    // slot it was a line ago.
    DiseaseSlotEntry& l = w->MutableDiseaseSlot(src, live);
    const int32_t remaining = l.count - amount;
    if (remaining < 1) {
      l = DiseaseSlotEntry{};
      drained = true;
    } else {
      l.count = remaining;
    }
  }
  if (drained) CompactExtraDiseaseSlots(w, src);
}

// `Disease::GetDiffusionScale`. How fast this cell lets germs out, or zero if
// it is not infested enough to let any out at all.
//
// Both gates are per element and per disease: a cell needs at least `minDiffusionCount`
// germs, and it must have held them for at least `minDiffusionInfestationTickCount`
// substeps. The second is why the infestation counter exists — it is what stops a single
// germ landing in a tile and immediately smearing across the map.
inline float DiseaseDiffusionScale(const World& w, const ElementTable& elements,
                                   const DiseaseTable& table,
                                   const std::vector<DiseaseEntry>& start, size_t cell) {
  (void)elements;
  // **The snapshot, not the live grid.** `Disease::GetDiffusionScale` reads its
  // index, its count and its infestation age from `param_1->cells` — the copy taken before
  // the sweep — while every write the sweep makes goes to `updatedCells`. Reading live here
  // costs a cell its diffusion the moment one transfer drops it under `minDiffusionCount`:
  // granite's threshold is exactly 1,000,000, so a cell seeded with a round million moved
  // germs to the *first* of its four neighbours and then refused the other three, which is
  // `germthresh` and the fringe half of `germemit`. Klei prices all four transfers against
  // the same pre-sweep number.
  const uint8_t idx = start[cell].idx;
  const DiseaseInfo* d = table.Get(idx);
  if (d == nullptr) return 0.0f;
  const uint16_t elem = w.Phase(cell).element;
  if (elem >= d->growth.size()) return 0.0f;
  const ElemGrowthInfo& g = d->growth[elem];
  if (start[cell].count < g.minDiffusionCount) return 0.0f;
  if (start[cell].infest < g.minDiffusionInfestationTickCount) return 0.0f;
  return g.diffusionScale;
}

// ---------------------------------------------- the multi-slot pair sweep and growth sweep

// One disease as the pre-sweep snapshot saw it. The pair sweep prices every transfer against
// these and never against the live grid, for the reason `DiseaseDiffusionScale` gives at
// length: reading live costs a cell its diffusion the moment one transfer drops it under
// `minDiffusionCount`, and Klei prices all of a cell's transfers against the same number.
struct SnapDisease {
  uint8_t idx;
  int32_t count;
  uint8_t infest;
};

// A cell's diseases as the snapshot saw them, dominant first, empties dropped. Returns how
// many there were. `out` must hold `ext::kDiseaseSlots`.
inline int SnapshotDiseases(const std::vector<DiseaseEntry>& start,
                            const std::vector<DiseaseSlotEntry>& slots, size_t c,
                            SnapDisease* out) {
  int n = 0;
  if (start[c].idx != 0xFF) {
    out[n++] = SnapDisease{start[c].idx, start[c].count, start[c].infest};
  } else {
    // Invariant (a): slot 0 empty means every slot is empty, so there is nothing to scan.
    return 0;
  }
  if (slots.empty()) return n;
  const size_t base = c * static_cast<size_t>(kExtraDiseaseSlots);
  for (int k = 0; k < kExtraDiseaseSlots; ++k) {
    const DiseaseSlotEntry& e = slots[base + static_cast<size_t>(k)];
    if (e.idx == 0xFF) break;
    out[n++] = SnapDisease{e.idx, e.count, e.infest};
  }
  return n;
}

// `Disease::GetDiffusionScale` for one disease of one cell, taking the count and the
// infestation age as arguments rather than reading them out of a single-disease snapshot.
// The gates and their order are the vanilla function's, unchanged.
inline float DiseaseDiffusionScaleFor(const World& w, const DiseaseTable& table, size_t cell,
                                      uint8_t idx, int32_t count, uint8_t infest) {
  const DiseaseInfo* d = table.Get(idx);
  if (d == nullptr) return 0.0f;
  const uint16_t elem = w.Phase(cell).element;
  if (elem >= d->growth.size()) return 0.0f;
  const ElemGrowthInfo& g = d->growth[elem];
  if (count < g.minDiffusionCount) return 0.0f;
  if (infest < g.minDiffusionInfestationTickCount) return 0.0f;
  return g.diffusionScale;
}

// One pair of neighbouring cells, per disease.
//
// This is the vanilla pair rule applied once for each disease the pair holds between them,
// and the important thing is what is MISSING: vanilla's fourth branch, the cross-index fight
// where the stronger disease exports into the weaker and one of them is destroyed, has no
// counterpart here. Two different diseases meeting is no longer a fight, because both now fit.
// The fight still exists -- it is in `AddDiseaseToCellMulti`'s overflow arm and nowhere else.
//
// The phase gate comes first and is unchanged: two cells in different states never exchange,
// so germs still do not cross between a gas and the liquid bubbling through it.
inline void DiseaseUpdatePairMulti(World* w, const ElementTable& elements,
                                   const DiseaseTable& table,
                                   const std::vector<DiseaseEntry>& start,
                                   const std::vector<DiseaseSlotEntry>& slots, size_t a,
                                   size_t b, float diffusion_share) {
  const uint8_t state_a = elements.At(w->Phase(a).element).state & 3;
  const uint8_t state_b = elements.At(w->Phase(b).element).state & 3;
  if (state_a != state_b) return;

  SnapDisease da[ext::kDiseaseSlots];
  SnapDisease db[ext::kDiseaseSlots];
  const int na = SnapshotDiseases(start, slots, a, da);
  const int nb = SnapshotDiseases(start, slots, b, db);
  if (na == 0 && nb == 0) return;

  // A's diseases in slot order, then B's that A does not have, also in slot order. Fixed and
  // independent of anything but the snapshot, so the sweep stays order-independent across
  // pairs the way the single-slot one is.
  bool b_taken[ext::kDiseaseSlots] = {};

  auto transfer = [&](uint8_t idx, int32_t count_a, uint8_t infest_a, bool has_a,
                      int32_t count_b, uint8_t infest_b, bool has_b) {
    int32_t to_a = 0;
    int32_t to_b = 0;
    if (has_a && has_b) {
      const int32_t diff = count_b - count_a;
      // The richer cell's element sets the rate, exactly as the single-slot rule does.
      const bool from_b = diff > 0;
      const float scale = DiseaseDiffusionScaleFor(*w, table, from_b ? b : a, idx,
                                                   from_b ? count_b : count_a,
                                                   from_b ? infest_b : infest_a);
      to_a = static_cast<int32_t>(scale * (static_cast<float>(diff) * diffusion_share));
      to_b = -to_a;
    } else if (has_b) {
      const float scale = DiseaseDiffusionScaleFor(*w, table, b, idx, count_b, infest_b);
      to_a = static_cast<int32_t>(static_cast<float>(count_b) * diffusion_share * scale);
      to_b = -to_a;
    } else {
      const float scale = DiseaseDiffusionScaleFor(*w, table, a, idx, count_a, infest_a);
      const int32_t amount =
          static_cast<int32_t>(static_cast<float>(count_a) * diffusion_share * scale);
      to_a = -amount;
      to_b = amount;
    }
    if (to_a != 0) AddDiseaseToCell(w, table, a, idx, to_a);
    if (to_b != 0) AddDiseaseToCell(w, table, b, idx, to_b);
  };

  for (int i = 0; i < na; ++i) {
    int j = -1;
    for (int k = 0; k < nb; ++k) {
      if (db[k].idx == da[i].idx) {
        j = k;
        break;
      }
    }
    if (j >= 0) {
      b_taken[j] = true;
      transfer(da[i].idx, da[i].count, da[i].infest, true, db[j].count, db[j].infest, true);
    } else {
      transfer(da[i].idx, da[i].count, da[i].infest, true, 0, 0, false);
    }
  }
  for (int k = 0; k < nb; ++k) {
    if (b_taken[k]) continue;
    transfer(db[k].idx, 0, 0, false, db[k].count, db[k].infest, true);
  }
}

// One pair of neighbouring cells, `Disease::UpdateCells`.
//
// Four cases, and every one of them ends in the same two `AddDiseaseToCell` calls: a
// quantity leaves one cell and the same quantity arrives at the other, so the pair conserves
// germs exactly even when the two cells hold different diseases.
//
//   * Same disease on both sides: an eighth of the difference moves, scaled by the diffusion
//     rate **of the richer cell**, and the direction follows the sign.
//   * One side clean: an eighth of the infected side's whole count moves out.
//   * Both infected, different diseases: whichever side has the larger `count * strength`
//     exports an eighth of its own count into the other, where `AddDiseaseToCell` resolves
//     the collision.
//
// The phase gate comes first and is absolute: the two cells' elements must be in the same
// state, so germs never cross between a gas and the liquid it is bubbling through, or out of
// a solid into the air above it: the low two bits (the state) of the two elements' state
// bytes must be equal.
inline void DiseaseUpdatePair(World* w, const ElementTable& elements,
                              const DiseaseTable& table,
                              const std::vector<DiseaseEntry>& start, size_t a, size_t b,
                              float diffusion_share) {
  const uint8_t state_a = elements.At(w->Phase(a).element).state & 3;
  const uint8_t state_b = elements.At(w->Phase(b).element).state & 3;
  if (state_a != state_b) return;

  const uint8_t idx_a = start[a].idx;
  const uint8_t idx_b = start[b].idx;

  int32_t to_a = 0;
  int32_t to_b = 0;
  uint8_t give_a = idx_a;
  uint8_t give_b = idx_b;

  if (idx_a == idx_b) {
    if (idx_a == 0xFF) return;
    const int32_t diff = start[b].count - start[a].count;
    // The richer cell's element is what sets the rate, so a germ-rich tile next to bare
    // rock diffuses at the tile's rate rather than the rock's.
    const size_t source = diff > 0 ? b : a;
    const float scale = DiseaseDiffusionScale(*w, elements, table, start, source);
    to_a = static_cast<int32_t>(scale * (static_cast<float>(diff) * diffusion_share));
    to_b = -to_a;
    give_a = idx_a;
    give_b = idx_b;
  } else if (idx_a == 0xFF) {
    const float scale = DiseaseDiffusionScale(*w, elements, table, start, b);
    to_a = static_cast<int32_t>(static_cast<float>(start[b].count) *
                                diffusion_share * scale);
    to_b = -to_a;
    give_a = idx_b;
    give_b = idx_b;
  } else if (idx_b == 0xFF) {
    const float scale = DiseaseDiffusionScale(*w, elements, table, start, a);
    const int32_t amount = static_cast<int32_t>(static_cast<float>(start[a].count) *
                                                diffusion_share * scale);
    to_a = -amount;
    to_b = amount;
    give_a = idx_a;
    give_b = idx_a;
  } else {
    const DiseaseInfo* da = table.Get(idx_a);
    const DiseaseInfo* db = table.Get(idx_b);
    if (da == nullptr || db == nullptr) return;
    const float claim_a = static_cast<float>(start[a].count) * da->strength;
    const float claim_b = static_cast<float>(start[b].count) * db->strength;
    if (claim_a > claim_b) {
      const float scale = DiseaseDiffusionScale(*w, elements, table, start, a);
      const int32_t amount = static_cast<int32_t>(static_cast<float>(start[a].count) *
                                                  scale * diffusion_share);
      to_a = -amount;
      to_b = amount;
      give_a = idx_a;
      give_b = idx_a;
    } else {
      const float scale = DiseaseDiffusionScale(*w, elements, table, start, b);
      to_a = static_cast<int32_t>(static_cast<float>(start[b].count) * scale *
                                  diffusion_share);
      to_b = -to_a;
      give_a = idx_b;
      give_b = idx_b;
    }
  }

  if (to_a != 0) AddDiseaseToCell(w, table, a, give_a, to_a);
  if (to_b != 0) AddDiseaseToCell(w, table, b, give_b, to_b);
}

// The pair sweep. `SimBase::UpdateData`'s inner loop: every cell in the
// region against the one to its right and the one above it, skipping a pair only when both
// halves are clean.
//
// It prices against `SimData::cells`, and that is the copy `UpdateData` takes,
// after both liquid sweeps: the germs the liquid carried this substep are already in it. So
// the snapshot is retaken here, over the same rectangle `StepFlow` took its own.
inline void StepDiseaseDiffusion(World* w, const ElementTable& elements,
                                 const DiseaseTable& table, size_t ri) {
  ONI_SWEEP(kDisease);
  const World::PaddedRect& r = w->PaddedRegion(ri);
  const int32_t pw = w->PaddedWidth();
  RefreshDiseaseSnapshot(DiseaseSweepStart(), *w, ri, pw, w->PaddedHeight(), r.x0, r.y0, r.x1,
                         r.y1);
  const std::vector<DiseaseEntry>& start = DiseaseSweepStart();
  if (start.size() != w->PaddedCount()) return;
  const float share = g_tunables.disease_diffusion_share;  // tunables.h, THE ONE RULE
  // ext::kSetMultiDiseasePolicy: the extra slots' half of the same copy, retaken at the same
  // instant as slot 0's above, after the liquid sweeps moved germs. A no-op, and no
  // allocation, when the policy is off.
  const bool multi = w->MultiDisease();
  RefreshDiseaseSlotSnapshot(DiseaseSweepStartSlots(), *w, ri, pw, w->PaddedHeight(), r.x0, r.y0,
                             r.x1, r.y1);
  const std::vector<DiseaseSlotEntry>& slots = DiseaseSweepStartSlots();
  // A policy that is on but whose snapshot has not been taken for this grid is a
  // half-initialised state, not a licence to read a stale one.
  if (multi && slots.size() != w->PaddedCount() * static_cast<size_t>(kExtraDiseaseSlots)) {
    return;
  }
  for (int32_t y = r.y0; y < r.y1; ++y) {
    ONI_EXAMINED(kDisease, r.x1 - r.x0);
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t c = static_cast<size_t>(y) * pw + x;
      // The clean-pair skip, and the single compare invariant (a) exists to protect. Under
      // the policy, slot 0 empty means every slot of that cell is empty, so this test is as
      // complete with eight slots as it is with one.
      if (start[c].idx != 0xFF || start[c + 1].idx != 0xFF) {
        if (multi) {
          DiseaseUpdatePairMulti(w, elements, table, start, slots, c, c + 1, share);
        } else {
          DiseaseUpdatePair(w, elements, table, start, c, c + 1, share);
        }
      }
      if (start[c].idx != 0xFF || start[c + pw].idx != 0xFF) {
        if (multi) {
          DiseaseUpdatePairMulti(w, elements, table, start, slots, c, c + pw, share);
        } else {
          DiseaseUpdatePair(w, elements, table, start, c, c + pw, share);
        }
      }
    }
  }
}

// Growth and decay for one cell, once per slot. The arithmetic inside the loop is vanilla's,
// transcribed field for field onto a slot rather than a cell, and that is the whole change:
// each disease now decays on ITS OWN temperature band and keeps ITS OWN growth remainder,
// which is the reason a single slot could not represent two diseases in the first place.
//
// The crowding rule still reads the CELL's mass, because crowding is about how much matter
// the germs are living in and the cell has one mass however many diseases are in it. Two
// diseases in a wisp of gas are each measured against that wisp, not against half of it.
inline void GrowCellMulti(World* w, const DiseaseTable& table, bool radiation_enabled,
                          size_t c, const Tunables& tun) {
  if (w->DiseaseIdx(c) == 0xFF) return;  // invariant (a): nothing else can be occupied
  const int slots = ext::kDiseaseSlots;
  const PhaseEntry& cell = w->Phase(c);

  for (int sl = 0; sl < slots; ++sl) {
    const uint8_t idx = SlotIdx(*w, c, sl);
    if (idx == 0xFF) break;  // invariant (a) again: the tail is empty
    const DiseaseInfo* d = table.Get(idx);
    if (d == nullptr) continue;
    if (cell.element >= d->growth.size()) continue;
    const ElemGrowthInfo& g = d->growth[cell.element];

    const float temp_factor = DiseaseTemperatureFactor(*d, cell.temperature, tun);
    const float count = static_cast<float>(SlotCount(*w, c, sl));
    float delta = count * temp_factor + SlotAccum(*w, c, sl) - count;

    const float min_count = cell.mass * g.minCountPerKG;
    bool crowded = true;
    if (!(min_count > count)) {
      if (!(count > cell.mass * g.maxCountPerKG)) {
        delta += (DiseaseDecayFactor(g.populationHalfLife, tun) - 1.0f) * count;
        crowded = false;
      }
    }
    if (crowded) {
      const float again = static_cast<float>(SlotCount(*w, c, sl));
      if (again < min_count) {
        delta += g.underPopulationDeathRate * -tun.substep_seconds;
      } else {
        delta += (DiseaseDecayFactor(g.overPopulationHalfLife, tun) - 1.0f) * count;
      }
    }

    if (radiation_enabled) {
      delta -= w->Radiation()[c] * d->radiation_kill_rate;
    }

    const int32_t whole = static_cast<int32_t>(delta);
    WriteSlot(w, table, c, sl, idx, SlotCount(*w, c, sl) + whole, SlotInfest(*w, c, sl),
              delta - static_cast<float>(whole));
  }
}

// The ageing half. Slot 0 is aged on EVERY cell, infected or not, because vanilla ages every
// cell -- a cell the growth pass emptied is cleared to age 0 and then immediately ticked to 1,
// and that off-by-one is observable through `minDiffusionInfestationTickCount`.
//
// Empty slots past the first are skipped rather than aged, and that is unobservable rather
// than merely cheap: an empty slot's age is read by nothing (`DiseaseDiffusionScaleFor` is
// only reached for a disease the snapshot found), and a slot that is claimed later is written
// with age 0 explicitly. Ageing them would mean touching every one of the seven extra slots of
// every clean cell in the world on every substep, which is the whole grid, every substep,
// for a number nobody reads.
inline void AgeCellMulti(World* w, size_t c, int32_t max_infestation) {
  const int32_t next0 = w->DiseaseInfest()[c] + 1;
  w->MutableDiseaseInfest(c) =
      next0 < max_infestation ? static_cast<uint8_t>(next0) : static_cast<uint8_t>(max_infestation);

  if (w->DiseaseIdx(c) == 0xFF) return;
  for (int sl = 1; sl < ext::kDiseaseSlots; ++sl) {
    // Read through the const accessor first: `MutableDiseaseSlot` sets the "some cell may hold
    // a second disease" latch, so taking it for an EMPTY slot set the latch on the first
    // infected cell of every substep, and lever (a) of `NormalizeDiseaseSlots` never paid in a
    // policy-on world with germs (found in review).
    if (w->DiseaseSlot(c, sl).idx == 0xFF) break;
    DiseaseSlotEntry& e = w->MutableDiseaseSlot(c, sl);
    const int32_t next = e.infest + 1;
    e.infest = next < max_infestation ? static_cast<uint8_t>(next)
                                      : static_cast<uint8_t>(max_infestation);
  }
}

// `Disease::PostProcess`. Two passes over the region: growth and decay, then
// the ageing sweep that clears anything the first pass took to zero.
//
// The first pass computes one signed delta per cell and holds the fraction back:
//
//     delta  = count * temperatureFactor - count          // temperature
//            + (populationFactor - 1) * count             // crowding, one of three rules
//            - radiation * radiationKillRate              // only when radiation is on
//            + whatever the last substep could not spend
//
// then truncates it towards zero, adds the whole part to the count and keeps the remainder
// in the cell's accumulator. That accumulator is the reason a disease with a half-life
// measured in minutes does anything at all at 0.2 s a substep: without it every delta would
// truncate to zero and nothing would ever decay.
//
// The crowding rule is a three-way branch on the cell's *mass*, not on its count alone:
// below `mass * minCountPerKG` the germs die at a flat rate per second; above
// `mass * maxCountPerKG` they decay on `overPopulationHalfLife`; in between they decay on
// `populationHalfLife`. So the same germ count is thriving in a wisp of gas and dying in a
// dense one.
inline void StepDiseasePostProcess(World* w, const ElementTable& elements,
                                   const DiseaseTable& table, bool radiation_enabled,
                                   size_t ri) {
  // The `kDisease` slot's second sweep, and the call site joins them under one `PROF` block
  // the way `StepFlow` and `StepLiquidDisplacement` are joined -- so `invocations` counts both.
  ONI_SWEEP(kDisease);
  (void)elements;
  const World::PaddedRect& r = w->PaddedRegion(ri);
  const int32_t pw = w->PaddedWidth();
  const bool multi = w->MultiDisease();
  const Tunables tun = g_tunables;  // tunables.h, THE ONE RULE
  const float neg_substep = -tun.substep_seconds;
  const int32_t max_infestation = tun.max_infestation_ticks;

  for (int32_t y = r.y0; y < r.y1; ++y) {
    ONI_EXAMINED(kDisease, r.x1 - r.x0);
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t c = static_cast<size_t>(y) * pw + x;
      if (multi) {
        GrowCellMulti(w, table, radiation_enabled, c, tun);
        continue;
      }
      const uint8_t idx = w->DiseaseIdx(c);
      if (idx == 0xFF) continue;
      const DiseaseInfo* d = table.Get(idx);
      if (d == nullptr) continue;

      const PhaseEntry& cell = w->Phase(c);
      if (cell.element >= d->growth.size()) continue;
      const ElemGrowthInfo& g = d->growth[cell.element];

      const float temp_factor = DiseaseTemperatureFactor(*d, cell.temperature, tun);
      const float count = static_cast<float>(w->Disease()[c].count);
      float delta = count * temp_factor + w->DiseaseAccum()[c] - count;

      const float min_count = cell.mass * g.minCountPerKG;
      bool crowded = true;
      if (!(min_count > count)) {
        if (!(count > cell.mass * g.maxCountPerKG)) {
          delta += (DiseaseDecayFactor(g.populationHalfLife, tun) - 1.0f) * count;
          crowded = false;
        }
      }
      if (crowded) {
        // Re-read rather than reuse `count`: the same value here, but read back from the grid
        // where the two branches rejoin, as the game's sim does.
        const float again = static_cast<float>(w->Disease()[c].count);
        if (again < min_count) {
          delta += g.underPopulationDeathRate * neg_substep;
        } else {
          delta += (DiseaseDecayFactor(g.overPopulationHalfLife, tun) - 1.0f) * count;
        }
      }

      if (radiation_enabled) {
        delta -= w->Radiation()[c] * d->radiation_kill_rate;
      }

      const int32_t whole = static_cast<int32_t>(delta);
      w->MutableDiseaseAccum(c) = delta - static_cast<float>(whole);
      w->MutableDisease(c).count += whole;
    }
  }

  // The ageing pass. Separate from the first because it also has to catch the
  // cells the first pass emptied — and it runs over every cell in the region, infected or
  // not, so a cell that was cleaned out keeps counting from zero.
  for (int32_t y = r.y0; y < r.y1; ++y) {
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t c = static_cast<size_t>(y) * pw + x;
      if (multi) {
        // The same two steps in the same order -- clear what the growth pass emptied, then
        // age -- with the clear generalised to every slot. `NormalizeDiseaseSlots` also
        // re-sorts dominance, which the growth pass can have broken: a disease outside its
        // temperature band shrinks while the one beside it does not.
        NormalizeDiseaseSlots(w, table, c);
        AgeCellMulti(w, c, max_infestation);
        continue;
      }
      if (w->Disease()[c].count <= 0) {
        w->MutableDiseaseIdx(c) = 0xFF;
        w->MutableDisease(c).count = 0;
        w->MutableDisease(c).diseaseHash = 0;
        w->MutableDiseaseInfest(c) = 0;
        w->MutableDiseaseAccum(c) = 0.0f;
      }
      const int32_t next = w->DiseaseInfest()[c] + 1;
      w->MutableDiseaseInfest(c) =
          next < max_infestation ? static_cast<uint8_t>(next)
                                : static_cast<uint8_t>(max_infestation);
    }
  }
}

}  // namespace oni_sim
