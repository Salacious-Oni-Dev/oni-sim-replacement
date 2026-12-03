#pragma once
// LIQUID HYDROSTATICS, phase H1: incompressible liquid with depth pressure.
//
// Off unless the tunable `HydrostaticsEnabled` is 1; with it at 0 this file is never entered
// and `StepFlow` / `StepPostProcess` run exactly what they run without it.
//
// WHAT VANILLA DOES. Klei's `UpdateLiquid` has no pressure. A full cell holds 1% more mass than
// the full cell above it (`LiquidPressureRatio`), and that stored mass is the only thing that
// makes two joined pools level: a 30-deep pool's floor cell holds 1335 kg of water, a bulk
// modulus of ~1 MPa where real water's is 2.2 GPa.
//
// WHAT THIS DOES INSTEAD, per region, after both liquid sweeps:
//   1. SEGMENTS. A segment is a vertical run of liquid cells in one column (any liquids, any
//      fill). It is CONFINED when its top cell is full and the cell above it is a solid or
//      liquid-impermeable, FREE otherwise.
//   2. PRESSURE. Top down, each cell's floor pressure is g times the liquid mass resting on that
//      floor, its own included: P = g * sum(m). That is rho g h for a column of full cells and
//      holds for any stack of liquids (oil on water). Surface pressure is 0 (gas does
//      not push on liquid in phase 1).
//   3. FACES. Across each horizontal face between two cells of the SAME liquid, the push is the
//      integral of the pressure difference over the face, per metre of width:
//          I = P_floor * h - g * m * h / 2,   h = min(m / rho, 1)
//      so two full cells push by their floor-pressure difference, and two shallow surface cells
//      by rho g (f_a^2 - f_b^2) / 2, the shallow-water term. The transfer is linear in that
//      difference, q = C * dI * dt * (viscosity / reference), then capped at the
//      element's viscosity (Klei's per-substep cap) and at half the source, and the faces two
//      segments share are scaled together to a share of the mass that would level the pair
//      (`HydroLevelShare`; see the note at the limit, it is per pair and not per face). All
//      faces are planned from the grid as it stands and then applied, so the order cells are
//      visited in moves nothing. A face between two DIFFERENT liquids passes no mass;
//      `StepLiquidDisplacement` and `DoDensityDisplacement` keep that job.
//   4. COLUMNS. Within each run of one liquid in a segment, bottom up: a cell over rho * 1 m^3
//      pushes the excess to the cell above, a cell under it pulls from the cell above. So
//      overfill rises to the run's top in one pass (an incompressible column passes volume
//      straight through), and a cell a face drained is refilled from above. Overfill at the top
//      of a FREE segment is lifted into the gas above by `StepFlow`'s up branch next substep, the
//      vanilla path; overfill under a solid or under another liquid is held (census).
//   5. The pressure field is recomputed after the moves and published for `StepPostProcess`
//      (`HydroBreakPressure`), the census, and the readers `SIM_ExtCopyHydroPressure` and
//      `SIM_ExtHydroProbe` (H3), with each cell's segment surface and confinement beside it.
//
// With `HydroSolver` 0 that is all of it (H1): a CONFINED segment is rigid -- it gives through its
// faces like any other, but takes no inflow past the room it has below rho * 1 m^3, so a flooded
// U-bend under a ceiling does not transmit head.
//
// PHASE H2 (`HydroSolver` 1, the default). Step 3 is instead ONE
// IMPLICIT SOLVE PER CONNECTED BODY. H1's explicit pair levelling is a diffusion: its levelling
// time grows with columns^2 (243 s on the HYDRO basin), and no conductance fixes that, because an
// explicit scheme must cap each pair's share to stay stable. Backward Euler on the segment graph:
//
//   nodes  = segments; edges = the same-liquid faces two segments share (none between two
//            liquids), each face linearised as  q_f = q0_f + w_f (x_a - x_b)  kg this substep,
//            q0_f = dt C' dI_f (H1's push at the grid as it stands), w_f = dt C' area_f;
//   x_i    = FREE segment: the rise in pressure under its surface this substep, g * (kg gained),
//            because a 1 m-wide column gaining m kg presses g m harder at every face below;
//            CONFINED segment: its top pressure P_c itself, since it cannot store volume;
//   rows   = FREE:     x_i / g + sum_e w_e (x_i - x_j) = -sum_e q0_e
//            CONFINED:           sum_e w_e (x_i - x_j) = excess_i - sum_e q0_e
//            (excess: kg its cells hold over rho * 1 m^3, which must leave).
//
// A graph Laplacian plus a non-negative diagonal: symmetric, an M-matrix, so the solve is stable
// at any dt and depth and cannot overshoot a level (discrete maximum principle). Solved by
// Jacobi-preconditioned conjugate gradients per body, in segment order, single-threaded, so it is
// deterministic. Then each face moves q_f through the same mover as H1 and step 4 re-packs the
// columns. It is the pressure step of a semi-implicit shallow-water scheme: phase H5's waves add
// an explicit per-face momentum term to the right-hand side; nothing here has to change for it.
//
//   * area_f is the UPSTREAM cell's wetted height, so a thin film spilling over
//     a sill conducts like the column feeding it, not like the film.
//   * No per-face cap by default: `HydroFaceCap` 1 restores Klei's viscosity cap.
//   * A body with no FREE segment is SEALED: its overfill is compression, read through the bulk
//     modulus, P = K * (overfill m^3) / (body m^3), and the edges only even it
//     out between the body's segments.
//   * SIPHON FLOOR: a confined top the solve wants below -`HydroReferencePa` is clamped
//     there and the body re-solved. It then loses volume, its top goes partial, and next substep
//     it is FREE: the column has broken, as a real siphon's does.
//   * Nothing is kept between substeps: P_c is a function of the grid, so nothing is saved.
//
// The field this kernel publishes then includes P_c (each confined segment's pressure is built
// down from it), so `HydroBreakPressure` sees confined pressure too.
//
// Every transfer is the vanilla mover's: `AddMassAndUpdateTemperature` at the source's
// temperature, germs by the liquid mover's rule `(int)((kg / mass) * count)`, the Layer C payload by the same
// share, the flow accumulator at the cell that gave, and the energy ledger's `mover` row charged
// whatever float rounding the pair gained.
//
// WHICH GRID IT READS: the LIVE grid, as `StepFlow` and
// `StepLiquidDisplacement` left it. It runs after both and after neither of their snapshots is
// read again: `SnapshotFlowElements` follows it, so the flow texture and the germ pair sweep see
// the grid this kernel left.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "../abi/sim_abi_ext.h"
#include "disease.h"
#include "gas_rooms.h"
#include "hydro_state.h"
#include "physics.h"
#include "tunables.h"
#include "world.h"

namespace oni_sim {


inline void StepHydrostatic(World* w, const ElementTable& table, size_t ri,
                            const gas::RoomGraph* rooms = nullptr,
                            const DiseaseTable* diseases = nullptr) {
  const Tunables tun = g_tunables;  // tunables.h, THE ONE RULE
  if (tun.hydrostatics_enabled == 0) return;
  // BACKWARDS PHYSICS (tunables.def `GravityInverted`): the columns below are built bottom-up,
  // and `StepFlow` gives every liquid vanilla's mirrored pour while gravity points up
  // (`hydro_same_liquid` there is false for an inverted liquid), so this pass stands down.
  if (tun.gravity_inverted != 0) return;

  HydroState& h = Hydro();
  const World::PaddedRect& r = w->PaddedRegion(ri);
  const int32_t pw = w->PaddedWidth();
  const size_t gw = static_cast<size_t>(w->GameWidth());
  const size_t n = w->PaddedCount();
  std::vector<PhaseEntry>& cells = w->Phases();
  const std::vector<uint8_t>& props = w->Properties();
  const uint16_t inverted = w->InvertedGravityElement();
  const bool carry_germs = diseases != nullptr && w->DiseaseActive();
  const double g = static_cast<double>(tun.standard_gravity);
  const double dt = static_cast<double>(tun.substep_seconds);

  if (h.pressure.size() != n) h.pressure.assign(n, 0.0f);
  if (h.seg_of.size() != n) h.seg_of.assign(n, -1);
  if (h.surface.size() != n) h.surface.assign(n, -1.0f);
  if (h.confined.size() != n) h.confined.assign(n, 0);
  if (h.top_pa.size() != n) h.top_pa.assign(n, 0.0f);
  if (tun.hydro_gas_coupling != 0 && h.surf_pa.size() != n) h.surf_pa.assign(n, 0.0f);
  h.segs.clear();
  h.moves.clear();

  double* census = h.census;
  census[ext::kHydroCensusPasses] += 1.0;

  auto at = [&](int32_t x, int32_t y) { return static_cast<size_t>(y) * pw + x; };
  auto game_of = [&](size_t c) {
    const size_t x = c % static_cast<size_t>(pw);
    const size_t y = c / static_cast<size_t>(pw);
    return (y - 1) * gw + (x - 1);
  };
  // A cell this kernel moves. The element whose gravity is inverted keeps vanilla flow whole:
  // its "down" is up, and a segment is a gravity column.
  auto wet = [&](size_t c) {
    const uint16_t el = cells[c].element;
    return table.Phase(el) == kStateLiquid && el != inverted &&
           !gas::IsMixtureOwnedCell(*w, rooms, c);
  };
  auto rho_of = [&](uint16_t el) { return static_cast<double>(table.At(el).maxMass); };

  // ---- 1. segments -------------------------------------------------------------------------
  for (int32_t y = r.y0; y < r.y1; ++y) {
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t c = at(x, y);
      h.seg_of[c] = -1;
      h.surface[c] = -1.0f;
      h.confined[c] = 0;
      h.top_pa[c] = 0.0f;
      if (!h.surf_pa.empty()) h.surf_pa[c] = 0.0f;
    }
  }
  // Row by row, the grid's memory order (RW-PERF-1: the column walk this replaces strided one
  // padded row per cell over the whole region and was the solver's largest pass on Cantaloupe,
  // 1.29 of 3.95 ms a frame). Each column keeps its open segment; a dry cell closes it. Every
  // segment's room is summed bottom to top as the column walk summed it, so it is bit-identical.
  const int32_t rw = r.x1 - r.x0;
  h.col_open.assign(static_cast<size_t>(std::max(rw, 0)), -1);
  h.segs_rows.clear();
  for (int32_t y = r.y0; y < r.y1; ++y) {
    for (int32_t x = r.x0; x < r.x1; ++x) {
      const size_t c = at(x, y);
      int32_t& open = h.col_open[static_cast<size_t>(x - r.x0)];
      if (!wet(c)) {
        open = -1;
        continue;
      }
      if (open < 0) {
        open = static_cast<int32_t>(h.segs_rows.size());
        h.segs_rows.push_back(HydroState::Segment{x, y, y, false, 0.0});
      }
      HydroState::Segment& s = h.segs_rows[static_cast<size_t>(open)];
      s.y1 = y;
      s.room += std::max(0.0, rho_of(cells[c].element) - static_cast<double>(cells[c].mass));
      h.seg_of[c] = open;
    }
  }
  // Back into column order (x, then y0): a stable counting sort by column, since the row walk
  // opens a column's segments bottom to top. Indices then match the column walk's.
  h.col_start.assign(static_cast<size_t>(std::max(rw, 0)) + 1, 0);
  for (const HydroState::Segment& s : h.segs_rows) ++h.col_start[static_cast<size_t>(s.x - r.x0) + 1];
  for (int32_t i = 0; i < rw; ++i) h.col_start[static_cast<size_t>(i) + 1] += h.col_start[static_cast<size_t>(i)];
  h.segs.resize(h.segs_rows.size());
  h.seg_remap.resize(h.segs_rows.size());
  for (size_t k = 0; k < h.segs_rows.size(); ++k) {
    const int32_t idx = h.col_start[static_cast<size_t>(h.segs_rows[k].x - r.x0)]++;
    h.seg_remap[k] = idx;
    h.segs[static_cast<size_t>(idx)] = h.segs_rows[k];
  }
  for (HydroState::Segment& s : h.segs) {
    const size_t top = at(s.x, s.y1);
    // Solver 1 reads a top within 0.1% of rho as full: the solve's transfers are floats, and
    // a confined pipe whose top came back 0.01 kg short read FREE, lost its tension and drained
    // a running siphon back into its source. The shortfall is a signed excess the solve refills.
    const double full_at = rho_of(cells[top].element) * (tun.hydro_solver != 0 ? 0.999 : 1.0);
    const bool top_full = static_cast<double>(cells[top].mass) >= full_at;
    bool open_above = false;
    if (s.y1 + 1 < r.y1) {
      const size_t above = at(s.x, s.y1 + 1);
      open_above = table.Phase(cells[above].element) <= kStateGas &&
                   !(props[above] & kLiquidImpermeable);
    }
    s.confined = top_full && !open_above;
    if (!s.confined) s.room = 0.0;  // room is a confined segment's only
    s.surf_pa = 0.0;
    s.pocket = -1;
  }
  for (int32_t y = r.y0; y < r.y1; ++y) {
    for (int32_t x = r.x0; x < r.x1; ++x) {
      int32_t& so = h.seg_of[at(x, y)];
      if (so >= 0) so = h.seg_remap[static_cast<size_t>(so)];
    }
  }

  // ---- 1b (H4). gas pockets over the free surfaces ----------------------------------------
  // PHASE H4 (`HydroGasCoupling`).
  // A FREE top feels the pressure of the whole gas POCKET over it: the connected gas and vacuum
  // cells above it, bounded by solids, gas-impermeable cells, liquid and the region's edge. The
  // pocket's pressure is ideal gas over its whole volume, sum(n R T) / V, which is the mean of its
  // cells' `gas::CellPressure` with V counting the empty part of every partial top under it too.
  // NOT the cell directly above: ONI gas spreads cell to cell far slower than the solve moves water, and a moving
  // surface sweeps a pocket's gas into one cell through `DisplaceGas`; read cell by cell the
  // surface then sees the vacuum under that pile, and a gas manometer flipped 857 times without
  // settling (hydrotest, H4 arms). A real pocket is uniform at the speed water moves.
  // In the kernel's gauge frame: surf_pa = p_abs - HydroReferencePa, so gas at exactly the
  // reference reads as an uncoupled surface does; a vacuum pocket reads -reference, absolute zero. A partial top
  // under a solid joins the gas beside it, or is its own vacuum pocket when there is none
  // (below). A top at the region's edge keeps 0.
  if (tun.hydro_gas_coupling != 0) {
    if (h.pocket_of.size() != n) h.pocket_of.assign(n, -1);
    h.pockets.clear();
    h.pocket_cells_touched.clear();
    auto gas_cell = [&](size_t c) {
      return table.Phase(cells[c].element) <= kStateGas && !(props[c] & kGasImpermeable);
    };
    auto cell_pa = [&](size_t c) -> double {
      if (w->GasOccupiedMask(c) != 0) return static_cast<double>(gas::CellPressure(*w, table, c, tun));
      const PhaseEntry& e = cells[c];
      if (table.IsVacuum(e.element) || !(e.mass > 0.0f)) return 0.0;
      const float molar = table.MolecularMassOf(e.element);
      if (!(molar > 0.0f)) return 0.0;
      return static_cast<double>(gas::PressureFromMoles(e.mass * gas::kGramsPerKilogram / molar,
                                                         e.temperature, tun.cell_volume_m3,
                                                         tun.gas_constant_r));
    };
    // A FREE segment's PARTIAL top cell: its empty part is gas space, so the flood crosses it.
    auto open_top = [&](size_t c) {
      const int32_t so = h.seg_of[c];
      if (so < 0) return false;
      const HydroState::Segment& o = h.segs[static_cast<size_t>(so)];
      return !o.confined && at(o.x, o.y1) == c &&
             static_cast<double>(cells[c].mass) < rho_of(cells[c].element);
    };
    size_t pocket_gas_cells = 0;
    // Flood the pocket that holds gas cell `seed`, breadth first in a fixed neighbour order
    // (deterministic), unless an earlier top already flooded it; returns its id. The flood also
    // crosses the empty part of every partial top it meets, as a connector only (the pass that
    // gives the top its pocket counts that volume): a drained pipe cell beside a reservoir's last,
    // partial row is the reservoir's air, not a vacuum of its own. Before this the big siphon's
    // dry intake (43,9), vacuum between the reservoir's partial top (42,9) and the up leg, flooded
    // as a 1-cell vacuum pocket (hydrotest, scenario 3, gas on).
    auto pocket_from = [&](size_t seed) -> int32_t {
      if (h.pocket_of[seed] >= 0) return h.pocket_of[seed];
      const int32_t id = static_cast<int32_t>(h.pockets.size());
      h.pockets.push_back(HydroState::Pocket{});
      HydroState::Pocket& pk = h.pockets.back();
      h.pocket_queue.clear();
      h.pocket_queue.push_back(seed);
      h.pocket_of[seed] = id;
      h.pocket_cells_touched.push_back(seed);
      for (size_t qi = 0; qi < h.pocket_queue.size(); ++qi) {
        const size_t c = h.pocket_queue[qi];
        if (gas_cell(c)) {
          pk.pa_sum += cell_pa(c);
          pk.cells += 1.0;
          ++pocket_gas_cells;
        }
        const int32_t cx = static_cast<int32_t>(c % static_cast<size_t>(pw));
        const int32_t cy = static_cast<int32_t>(c / static_cast<size_t>(pw));
        const int32_t nb[4][2] = {{cx, cy + 1}, {cx - 1, cy}, {cx + 1, cy}, {cx, cy - 1}};
        for (const auto& q : nb) {
          if (q[0] < r.x0 || q[0] >= r.x1 || q[1] < r.y0 || q[1] >= r.y1) continue;
          const size_t d = at(q[0], q[1]);
          if (h.pocket_of[d] >= 0 || !(gas_cell(d) || open_top(d))) continue;
          h.pocket_of[d] = id;
          h.pocket_cells_touched.push_back(d);
          h.pocket_queue.push_back(d);
        }
      }
      return id;
    };
    auto top_fill = [&](const HydroState::Segment& s) {
      const size_t top = at(s.x, s.y1);
      return static_cast<double>(cells[top].mass) / rho_of(cells[top].element);
    };
    // The FREE segment whose PARTIAL top is cell (x, y), or -1: its empty part is open sideways.
    auto side_top = [&](int32_t x, int32_t y) -> int32_t {
      if (x < r.x0 || x >= r.x1) return -1;
      const int32_t so = h.seg_of[at(x, y)];
      if (so < 0) return -1;
      const HydroState::Segment& o = h.segs[static_cast<size_t>(so)];
      if (o.confined || o.y1 != y || !(top_fill(o) < 1.0)) return -1;
      return so;
    };
    // Pass 1: a top open to a gas cell. The pocket the empty part of the top cell opens into: the
    // gas over it, else the gas beside it (left, then right). A partial top under a solid is still
    // open to a gas cell at its own height -- the big siphon's outlet, a pipe cell under the wall's
    // granite with the basin's air beside it, read as its own vacuum (-101325 Pa) on the substep
    // the valve opened and parted the down leg twice (hydrotest, H4 big siphon).
    h.pocket_wait.clear();
    for (size_t si = 0; si < h.segs.size(); ++si) {
      HydroState::Segment& s = h.segs[si];
      if (s.confined || s.y1 + 1 >= r.y1) continue;
      size_t seed = at(s.x, s.y1 + 1);
      if (h.pocket_of[at(s.x, s.y1)] >= 0) {
        seed = at(s.x, s.y1);  // crossed by an earlier flood: already that pocket's space
      } else if (!gas_cell(seed)) {
        seed = n;
        if (s.x - 1 >= r.x0 && gas_cell(at(s.x - 1, s.y1))) {
          seed = at(s.x - 1, s.y1);
        } else if (s.x + 1 < r.x1 && gas_cell(at(s.x + 1, s.y1))) {
          seed = at(s.x + 1, s.y1);
        }
      }
      if (seed == n) {
        h.pocket_wait.push_back(static_cast<int32_t>(si));
        continue;
      }
      s.pocket = pocket_from(seed);
      h.pockets[static_cast<size_t>(s.pocket)].cells += std::max(0.0, 1.0 - top_fill(s));
    }
    // Pass 2: a partial top under a solid with a PARTIAL top beside it (left, then right) shares
    // that top's pocket: the empty parts of the two cells are one space. Chained until nothing
    // changes, so a half-full pipe under rock reads the gas at whichever end it reaches. Before
    // this the showcase siphon's outlet (40,4), under granite, read as its own vacuum the substep
    // `StepFlow` put 125 kg into the basin cell beside it: at -101325 Pa it drew that water and
    // the down leg into itself (2052 kg) and the siphon never ran (hydrotest, showcase canvas H4).
    // A run touching two pockets joins the first it finds (left first, lowest segment first).
    for (bool grew = true; grew;) {
      grew = false;
      for (int32_t& wi : h.pocket_wait) {
        if (wi < 0) continue;
        HydroState::Segment& s = h.segs[static_cast<size_t>(wi)];
        for (const int32_t nx : {s.x - 1, s.x + 1}) {
          const int32_t o = side_top(nx, s.y1);
          if (o < 0 || h.segs[static_cast<size_t>(o)].pocket < 0) continue;
          s.pocket = h.segs[static_cast<size_t>(o)].pocket;
          h.pockets[static_cast<size_t>(s.pocket)].cells += std::max(0.0, 1.0 - top_fill(s));
          wi = -1;
          grew = true;
          break;
        }
      }
    }
    // Pass 3: what is left is shut in by solid or full liquid all round. Each run of such tops
    // side by side is ONE vacuum pocket (ONI keeps one element per cell, so the empty part of a
    // cell holds no gas): a barometer's column, broken under its cap, stands under absolute zero.
    // UNLESS the liquid under the cap opens sideways into gas lower down: a full cell of the same
    // body (not a surface) with a gas or vacuum cell beside it, or the empty part of a partial top
    // that already has its pocket. A cell is a metre wide, so gas
    // enters such an opening and rises to the cap: the run reads that gas's pocket, its empty part
    // counted in the pocket's volume. Before this the big siphon, drained, hung its up leg (44,
    // 9..16) under a vacuum cap with its foot open to the reservoir's air through the dry intake
    // (43,9), its last water a partial top under the reservoir's air: the crest never emptied and
    // the reservoir drained to a 0.05-row film (hydrotest, scenario 3, gas on); with gas off
    // the cap read 0 and the tube broke at the same substep.
    // A barometer's foot stands in its basin (the basin's surface is a top, not a side opening), so
    // it still stands under absolute zero. The walk crosses into a same-liquid column only under
    // that column's ceiling (gas in it rises there otherwise), in a fixed order, and caches its
    // answer per segment for the pass.
    if (h.vent_seen.size() < h.segs.size()) {
      h.vent_seen.resize(h.segs.size(), 0u);
      h.vent_known.resize(h.segs.size(), 0u);
      h.vent_pocket.resize(h.segs.size(), -1);
    }
    if (++h.vent_pass == 0u) {
      std::fill(h.vent_known.begin(), h.vent_known.end(), 0u);
      h.vent_pass = 1u;
    }
    // A walk's answer is kept for its start segment; a NONE also for every segment it visited
    // (what those reach is a subset of what the start reaches: the crossings are one-way).
    auto vent_of = [&](int32_t s0) -> int32_t {
      if (h.vent_known[static_cast<size_t>(s0)] == h.vent_pass) return h.vent_pocket[static_cast<size_t>(s0)];
      if (++h.vent_gen == 0u) {
        std::fill(h.vent_seen.begin(), h.vent_seen.end(), 0u);
        h.vent_gen = 1u;
      }
      h.vent_queue.clear();
      h.vent_queue.push_back(s0);
      h.vent_seen[static_cast<size_t>(s0)] = h.vent_gen;
      int32_t found = -1;
      for (size_t qi = 0; qi < h.vent_queue.size() && found < 0; ++qi) {
        const HydroState::Segment& q = h.segs[static_cast<size_t>(h.vent_queue[qi])];
        const int32_t ytop = q.confined ? q.y1 : q.y1 - 1;  // a FREE top is a surface, not an opening
        for (int32_t y = q.y0; y <= ytop && found < 0; ++y) {
          const uint16_t el = cells[at(q.x, y)].element;
          for (const int32_t nx : {q.x - 1, q.x + 1}) {
            if (nx < r.x0 || nx >= r.x1) continue;
            const size_t d = at(nx, y);
            if (gas_cell(d)) {
              found = pocket_from(d);
              break;
            }
            const int32_t o = h.seg_of[d];
            if (o >= 0 && open_top(d) && h.segs[static_cast<size_t>(o)].pocket >= 0) {
              found = h.segs[static_cast<size_t>(o)].pocket;  // the empty part of a partial top
              break;
            }
            // Gas in a neighbouring column rises in it; it comes sideways into this one only from
            // under that column's ceiling (the cell over (nx, y) neither gas nor liquid). Before
            // this the walk went from the H4 barometer's tube into its open basin and vented
            // through the basin's own uneven surface ((8,6) beside the lower top (9,6)): the
            // column fell to the basin (hydrotest, H4 barometer, with pass 4).
            if (y + 1 >= r.y1) continue;
            const size_t up = at(nx, y + 1);
            if (gas_cell(up) || h.seg_of[up] >= 0) continue;
            if (o >= 0 && h.vent_seen[static_cast<size_t>(o)] != h.vent_gen && cells[d].element == el) {
              h.vent_seen[static_cast<size_t>(o)] = h.vent_gen;
              h.vent_queue.push_back(o);
            }
          }
        }
      }
      if (found < 0) {
        for (const int32_t v : h.vent_queue) {
          h.vent_known[static_cast<size_t>(v)] = h.vent_pass;
          h.vent_pocket[static_cast<size_t>(v)] = -1;
        }
      } else {
        h.vent_known[static_cast<size_t>(s0)] = h.vent_pass;
        h.vent_pocket[static_cast<size_t>(s0)] = found;
      }
      return found;
    };
    for (const int32_t wi : h.pocket_wait) {
      if (wi < 0) continue;
      if (h.segs[static_cast<size_t>(wi)].pocket >= 0) continue;
      int32_t id = vent_of(wi);
      if (id < 0) {
        id = static_cast<int32_t>(h.pockets.size());
        h.pockets.push_back(HydroState::Pocket{});
      }
      HydroState::Segment& s = h.segs[static_cast<size_t>(wi)];
      s.pocket = id;
      h.pockets[static_cast<size_t>(id)].cells += std::max(0.0, 1.0 - top_fill(s));
      for (const int32_t dx : {-1, 1}) {
        for (int32_t x = s.x + dx;; x += dx) {
          const int32_t o = side_top(x, s.y1);
          if (o < 0 || h.segs[static_cast<size_t>(o)].pocket >= 0) break;
          HydroState::Segment& os = h.segs[static_cast<size_t>(o)];
          os.pocket = id;
          h.pockets[static_cast<size_t>(id)].cells += std::max(0.0, 1.0 - top_fill(os));
        }
      }
    }
    // Pass 4: a SEALED pocket over a top whose liquid opens, lower down and by pass 3's rule, into
    // a pocket at a HIGHER pressure takes that pocket's gas: it enters the opening, rises to the
    // space and fills it, so the space joins the vented pocket and counts in its volume. The join
    // then moves the gas there for real, so the space holds it when the opening shuts again. The
    // other way round (the sealed pocket the higher) gas cannot sink through the liquid: the
    // pocket pushes its liquid down on its own pressure, and joins once the opening is bared.
    // Pass 3 vents a FULL cap; without this the same tube read the vent while its cap was full and
    // absolute zero once its column had fallen and left vacuum cells over the top (pass 1 floods
    // those as a sealed pocket), so the big siphon's up leg (44, 9..16) fell and was shoved back
    // up on alternate substeps, the crest overfull at 1151 kg, for ~9 s of the break (hydrotest,
    // scenario 3, gas on, S3CREST). A barometer's vacuum stays: its foot is a top, not an opening.
    // Lowest segment first, so the result does not depend on which top of a shared pocket is met.
    h.pocket_alias.assign(h.pockets.size(), -1);
    h.bubble_from.clear();
    h.bubble_to.clear();
    auto root_of = [&](int32_t id) {
      // A pocket the walk flooded after the table was sized has no alias.
      while (static_cast<size_t>(id) < h.pocket_alias.size() &&
             h.pocket_alias[static_cast<size_t>(id)] >= 0)
        id = h.pocket_alias[static_cast<size_t>(id)];
      return id;
    };
    auto pocket_p = [&](int32_t id) {
      const HydroState::Pocket& pk = h.pockets[static_cast<size_t>(id)];
      return pk.cells > 0.0 ? pk.pa_sum / pk.cells : 0.0;
    };
    for (size_t si = 0; si < h.segs.size(); ++si) {
      const HydroState::Segment& s = h.segs[si];
      if (s.confined || s.pocket < 0) continue;
      const int32_t vac = root_of(s.pocket);
      int32_t id = vent_of(static_cast<int32_t>(si));
      if (id < 0) continue;
      id = root_of(id);
      if (id == vac || !(pocket_p(vac) < pocket_p(id))) continue;
      HydroState::Pocket& into = h.pockets[static_cast<size_t>(id)];
      HydroState::Pocket& from = h.pockets[static_cast<size_t>(vac)];
      into.cells += from.cells;
      into.pa_sum += from.pa_sum;
      from.cells = 0.0;
      from.pa_sum = 0.0;
      h.pocket_alias[static_cast<size_t>(vac)] = id;
      h.bubble_from.push_back(vac);
      h.bubble_to.push_back(id);
    }
    if (!h.bubble_from.empty()) {
      for (int32_t& t : h.bubble_to) t = root_of(t);
      for (HydroState::Segment& o : h.segs) {
        if (o.pocket >= 0) o.pocket = root_of(o.pocket);
      }
    }
    for (HydroState::Pocket& pk : h.pockets) {
      pk.p_abs = pk.cells > 0.0 ? pk.pa_sum / pk.cells : 0.0;
    }
    for (HydroState::Segment& s : h.segs) {
      if (s.pocket < 0) continue;
      s.surf_pa = h.pockets[static_cast<size_t>(s.pocket)].p_abs -
                  static_cast<double>(tun.hydro_reference_pa);
    }
    census[ext::kHydroCensusPockets] = static_cast<double>(h.pockets.size());
    census[ext::kHydroCensusPocketCells] = static_cast<double>(pocket_gas_cells);
  }

  // ---- 2. pressure -------------------------------------------------------------------------
  // `with_top`: build each segment down from its top pressure (P_c, phase H2; 0 for a free
  // segment and for every segment with the solver at 0). The face pass reads the field without
  // it: the solve finds P_c from scratch each substep.
  auto compute_pressure = [&](bool with_top) -> double {
    double pmax = 0.0;
    for (int32_t y = r.y0; y < r.y1; ++y) {
      for (int32_t x = r.x0; x < r.x1; ++x) h.pressure[at(x, y)] = 0.0f;
    }
    for (const HydroState::Segment& s : h.segs) {
      // D1: surface pressure 0, unless H4 is on (a FREE top's gas, `surf_pa`; 0 otherwise).
      double acc = s.surf_pa + (with_top ? s.top_pa : 0.0);
      for (int32_t y = s.y1; y >= s.y0; --y) {
        const size_t c = at(s.x, y);
        acc += g * static_cast<double>(cells[c].mass);
        h.pressure[c] = static_cast<float>(acc);
      }
      pmax = std::max(pmax, acc);
    }
    return pmax;
  };
  compute_pressure(false);

  // The face push of one cell, and its wetted height. The height is the cell's own fill for
  // every cell, not only a segment's top: `StepFlow` can leave a cell of this liquid holding
  // nothing above a partial one (post-process clears it later in the substep), and costing the
  // partial cell as full because something empty sits on it froze a pool into alternating
  // columns. A full cell is 1 either way.
  //
  // H4: the gas over a FREE surface presses on the WHOLE face, the dry part above the water as
  // well as the wetted part (where it rides on top of the liquid's own head). So the push is the
  // liquid's head over the wetted height plus `surf_pa` over the full height:
  //     I = (P_floor - p_s) * h - g * m * h / 2 + p_s
  // and two partial cells under one pocket differ by rho g (f_a^2 - f_b^2) / 2 again, as with D1.
  // Read over the wetted height only, p_s pushed `p_s * (h_a - h_b)` from the fuller cell to the
  // emptier: 62 kPa x 0.5 m moved a full cell sideways every substep under the big siphon's
  // sealed basin and froze it into alternating water and vacuum columns. With coupling off p_s
  // is 0 and this is the expression above, bit for bit.
  auto face_push = [&](size_t c, double* height) {
    const double m = static_cast<double>(cells[c].mass);
    const double hh = std::min(m / rho_of(cells[c].element), 1.0);
    *height = hh;
    const int32_t si = h.seg_of[c];
    const double ps = si >= 0 ? h.segs[static_cast<size_t>(si)].surf_pa : 0.0;
    if (ps != 0.0) {
      return (static_cast<double>(h.pressure[c]) - ps) * hh - g * m * hh * 0.5 + ps;
    }
    return static_cast<double>(h.pressure[c]) * hh - g * m * hh * 0.5;
  };

  // ---- 3 (H1). faces: plan ------------------------------------------------------------------
  if (tun.hydro_solver == 0) {
    // Column by column, so the faces one pair of segments shares come out consecutive.
    for (int32_t x = r.x0; x + 1 < r.x1; ++x) {
      for (int32_t y = r.y0; y < r.y1; ++y) {
        const size_t a = at(x, y);
        const size_t b = a + 1;
        if (h.seg_of[a] < 0 || h.seg_of[b] < 0) continue;
        if (cells[a].element != cells[b].element) continue;  // different liquids pass no mass
        if ((props[a] | props[b]) & kLiquidImpermeable) continue;
        double ha = 0.0, hb = 0.0;
        const double ia = face_push(a, &ha);
        const double ib = face_push(b, &hb);
        const double d = ia - ib;
        if (d == 0.0) continue;
        const size_t src = d > 0.0 ? a : b;
        const size_t dst = d > 0.0 ? b : a;
        const double push = std::fabs(d);
        const Element& e = table.At(cells[src].element);
        double q = static_cast<double>(tun.hydro_conductance) * push * dt *
                   (static_cast<double>(e.viscosity) /
                    static_cast<double>(tun.hydro_viscosity_reference));
        q = std::min(q, static_cast<double>(e.viscosity));
        q = std::min(q, 0.5 * static_cast<double>(cells[src].mass));
        if (!(q > 0.0)) continue;
        const uint64_t pair =
            (static_cast<uint64_t>(static_cast<uint32_t>(h.seg_of[src])) << 32) |
            static_cast<uint64_t>(static_cast<uint32_t>(h.seg_of[dst]));
        h.moves.push_back(HydroState::Move{static_cast<uint32_t>(src), static_cast<uint32_t>(dst),
                                           static_cast<float>(q), dst < src ? 0 : 1, pair,
                                           push / (g * std::max(ha + hb, 0.05))});
      }
    }
    // The levelling limit is a limit on a PAIR OF SEGMENTS, not on a face. Taking mass out of any
    // row of a column lowers the whole column (step 4 moves the gap to its top), so two columns
    // sharing n full rows are levelled by one face's worth of mass, not n. Limiting each face on
    // its own let every row move its share and the pair overshot by n, and a pool sloshed between
    // alternating columns forever. So each run of faces with the same (source, destination) pair
    // is scaled together to at most `HydroLevelShare` of the largest single-face level in it.
    for (size_t i = 0; i < h.moves.size();) {
      size_t j = i;
      double total = 0.0, level = 0.0;
      while (j < h.moves.size() && h.moves[j].pair == h.moves[i].pair) {
        total += static_cast<double>(h.moves[j].kg);
        level = std::max(level, h.moves[j].level);
        ++j;
      }
      const double cap = static_cast<double>(tun.hydro_level_share) * level;
      if (total > cap) {
        const double scale = cap / total;
        for (size_t k = i; k < j; ++k) {
          h.moves[k].kg = static_cast<float>(static_cast<double>(h.moves[k].kg) * scale);
        }
      }
      i = j;
    }
  }

  // One transfer of `kg` of the same liquid from `src` to `dst`: the vanilla mover's arithmetic.
  // The Layer C payload is either live for the whole pass or not at all: only an ext write from
  // the game sets `maybe_nonzero`, and a move never does, so the check is made once (it walked
  // the payload list on every transfer, 2.4% of a Cantaloupe frame; perf, kprof028).
  const bool payload_on = w->PayloadActive();
  auto transfer = [&](size_t src, size_t dst, float kg, int32_t slot) {
    PhaseEntry& s = cells[src];
    PhaseEntry& d = cells[dst];
    const double before = GridCellEnergy(*w, table, src) + GridCellEnergy(*w, table, dst);
    const uint8_t germ_idx = w->DiseaseIdx(src);
    int32_t share = 0;
    if (carry_germs && germ_idx != 0xFF && s.mass > 0.0f) {
      share = static_cast<int32_t>((kg / s.mass) * static_cast<float>(w->Disease()[src].count));
    }
    if (payload_on && s.mass > 0.0f) w->PayloadMove(src, dst, kg >= s.mass ? 1.0f : kg / s.mass);
    AddMassAndUpdateTemperature(&d, kg, s.temperature);
    s.mass -= kg;
    if (s.mass < 0.0f) s.mass = 0.0f;
    if (share != 0) {
      AddDiseaseToCell(w, *diseases, dst, germ_idx, share);
      ModifyCellDiseaseCount(w, src, -share);
    }
    const double delta =
        GridCellEnergy(*w, table, src) + GridCellEnergy(*w, table, dst) - before;
    w->NoteMoverEnergy(delta);
    census[ext::kHydroCensusEnergyResidualKJ] += delta;
    w->AddFlow(src, game_of(src), slot, kg);
  };

  // ---- 3 (H2). faces: one implicit solve per connected body ---------------------------------
  // See the file header, PHASE H2. Faces column by column, as H1 plans them, so the faces one
  // pair of segments shares come out consecutive and fold into one edge.
  auto solve_bodies = [&]() {
    const size_t ns = h.segs.size();
    h.faces.clear();
    h.edges.clear();
    // Segment by segment (RW-PERF-1): h.segs is in column order, so this visits exactly the wet
    // cells the full column walk visited, in its order, without reading every cell of the region.
    for (const HydroState::Segment& sg : h.segs) {
      if (sg.x + 1 >= r.x1) continue;
      for (int32_t y = sg.y0; y <= sg.y1; ++y) {
        const size_t a = at(sg.x, y);
        const size_t b = a + 1;
        if (h.seg_of[b] < 0) continue;
        if (cells[a].element != cells[b].element) continue;  // D6
        if ((props[a] | props[b]) & kLiquidImpermeable) continue;
        double ha = 0.0, hb = 0.0;
        const double d = face_push(a, &ha) - face_push(b, &hb);
        // Upstream wetted height; with no push, the deeper side's.
        const double area = d > 0.0 ? ha : (d < 0.0 ? hb : std::max(ha, hb));
        if (!(area > 0.0)) continue;
        const Element& e = table.At(cells[a].element);
        const double cdt = static_cast<double>(tun.hydro_conductance) * dt *
                           (static_cast<double>(e.viscosity) /
                            static_cast<double>(tun.hydro_viscosity_reference));
        if (!(cdt > 0.0)) continue;
        h.faces.push_back(HydroState::Face{static_cast<uint32_t>(a), static_cast<uint32_t>(b),
                                           h.seg_of[a], h.seg_of[b], cdt * area, cdt * d});
        if (!h.edges.empty() && h.edges.back().a == h.seg_of[a] &&
            h.edges.back().b == h.seg_of[b]) {
          h.edges.back().w += cdt * area;
          h.edges.back().q0 += cdt * d;
        } else {
          h.edges.push_back(HydroState::Edge{h.seg_of[a], h.seg_of[b], cdt * area, cdt * d});
        }
      }
    }

    // Per segment: what its cells hold over rho * 1 m^3. A CONFINED segment must pass exactly
    // that on this substep; a FREE one lifts its own overfill in step 4, as H1 does.
    for (HydroState::Segment& s : h.segs) {
      s.excess = 0.0;
      s.excess_m3 = 0.0;
      s.top_pa = 0.0;
      for (int32_t y = s.y0; y <= s.y1; ++y) {
        const size_t c = at(s.x, y);
        const double rho = rho_of(cells[c].element);
        const double over = static_cast<double>(cells[c].mass) - rho;
        s.excess += over;
        s.excess_m3 += over / rho;
      }
    }

    // Adjacency, CSR.
    h.adj_start.assign(ns + 1, 0);
    for (const HydroState::Edge& e : h.edges) {
      ++h.adj_start[static_cast<size_t>(e.a) + 1];
      ++h.adj_start[static_cast<size_t>(e.b) + 1];
    }
    for (size_t i = 0; i < ns; ++i) h.adj_start[i + 1] += h.adj_start[i];
    h.adj.assign(static_cast<size_t>(h.adj_start[ns]), -1);
    {
      std::vector<int32_t>& fill = h.members;  // reused as a cursor here
      fill.assign(h.adj_start.begin(), h.adj_start.end() - 1);
      for (size_t k = 0; k < h.edges.size(); ++k) {
        h.adj[static_cast<size_t>(fill[static_cast<size_t>(h.edges[k].a)]++)] =
            static_cast<int32_t>(k);
        h.adj[static_cast<size_t>(fill[static_cast<size_t>(h.edges[k].b)]++)] =
            static_cast<int32_t>(k);
      }
    }
    auto other = [&](const HydroState::Edge& e, int32_t i) { return e.a == i ? e.b : e.a; };
    // kg leaving i along e at the grid as it stands (q0 is + from a to b).
    auto q0_out = [&](const HydroState::Edge& e, int32_t i) { return e.a == i ? e.q0 : -e.q0; };

    h.body_of.assign(ns, -1);
    h.fixed.assign(ns, 0);
    h.x.assign(ns, 0.0);
    h.rhs.assign(ns, 0.0);
    h.res.assign(ns, 0.0);
    h.zz.assign(ns, 0.0);
    h.pp.assign(ns, 0.0);
    h.ap.assign(ns, 0.0);
    const double inv_g = 1.0 / g;
    const double tol = static_cast<double>(tun.hydro_solve_tol_kg);
    const int32_t max_iters = tun.hydro_solve_max_iters;
    const double floor_pa = -static_cast<double>(tun.hydro_reference_pa);
    auto storage = [&](int32_t i) { return h.segs[static_cast<size_t>(i)].confined ? 0.0 : inv_g; };
    // (A v)_i over the unknowns: storage plus the Laplacian, a fixed neighbour reading 0 (its
    // known pressure is on the right-hand side).
    // PHASE H4: FREE segments under one gas pocket share its spring. A column gaining kg_j
    // shrinks the pocket by kg_j / rho, so the pocket's pressure rises by c sum_j kg_j, with
    // c = p / (rho V) Pa per kg (ideal gas, isothermal over a substep), and every surface under it
    // feels that rise: x = M kg with M = g I + c u u^T over the group. The storage term is M^-1,
    // by Sherman-Morrison  v / g - k sum_group(v),  k = c / (g (g + c n)): still symmetric
    // positive definite, so CG and the maximum principle hold, and the spring is implicit, so a
    // 1-cell pocket over a column cannot ring. With the coupling off no segment is in a group.
    h.grp_of.assign(ns, -1);
    auto group_sums = [&](const std::vector<double>& v, const std::vector<int32_t>& members) {
      if (h.grp_k.empty()) return;
      std::fill(h.grp_sum.begin(), h.grp_sum.end(), 0.0);
      for (int32_t i : members) {
        const int32_t gi = h.grp_of[static_cast<size_t>(i)];
        if (gi >= 0) h.grp_sum[static_cast<size_t>(gi)] += v[static_cast<size_t>(i)];
      }
    };
    auto apply_a = [&](const std::vector<double>& v, int32_t i) {
      const size_t si = static_cast<size_t>(i);
      double s = storage(i) * v[si];
      if (h.grp_of[si] >= 0) {
        const size_t gi = static_cast<size_t>(h.grp_of[si]);
        s -= h.grp_k[gi] * h.grp_sum[gi];
      }
      for (int32_t k = h.adj_start[si]; k < h.adj_start[si + 1]; ++k) {
        const HydroState::Edge& e = h.edges[static_cast<size_t>(h.adj[static_cast<size_t>(k)])];
        const size_t j = static_cast<size_t>(other(e, i));
        s += e.w * (v[si] - (h.fixed[j] ? 0.0 : v[j]));
      }
      return s;
    };
    // The Jacobi diagonal, once per segment (RW-PERF-1: it was summed again on every CG
    // iteration); storage and the edge weights do not change during the solve. Same order.
    h.dg.resize(ns);
    for (size_t si = 0; si < ns; ++si) {
      double s = storage(static_cast<int32_t>(si));
      for (int32_t k = h.adj_start[si]; k < h.adj_start[si + 1]; ++k) {
        s += h.edges[static_cast<size_t>(h.adj[static_cast<size_t>(k)])].w;
      }
      h.dg[si] = s;
    }
    auto diag = [&](int32_t i) { return h.dg[static_cast<size_t>(i)]; };
    double worst_residual = 0.0;
    double max_confined = 0.0;
    size_t bodies = 0, sealed = 0;
    std::vector<int32_t>& body = h.members;  // this body's segments (the CSR cursor is done)
    for (size_t seed = 0; seed < ns; ++seed) {
      if (h.body_of[seed] >= 0) continue;
      // Collect the body (depth-first, in a fixed order: deterministic).
      body.clear();
      body.push_back(static_cast<int32_t>(seed));
      h.body_of[seed] = static_cast<int32_t>(bodies);
      for (size_t k = 0; k < body.size(); ++k) {
        const size_t i = static_cast<size_t>(body[k]);
        for (int32_t m = h.adj_start[i]; m < h.adj_start[i + 1]; ++m) {
          const HydroState::Edge& e = h.edges[static_cast<size_t>(h.adj[static_cast<size_t>(m)])];
          const int32_t j = other(e, static_cast<int32_t>(i));
          if (h.body_of[static_cast<size_t>(j)] < 0) {
            h.body_of[static_cast<size_t>(j)] = static_cast<int32_t>(bodies);
            body.push_back(j);
          }
        }
      }
      ++bodies;
      bool has_free = false;
      double excess_kg = 0.0, excess_m3 = 0.0, volume = 0.0;
      for (int32_t i : body) {
        const HydroState::Segment& s = h.segs[static_cast<size_t>(i)];
        has_free = has_free || !s.confined;
        excess_kg += s.excess;
        excess_m3 += s.excess_m3;
        volume += static_cast<double>(s.y1 - s.y0 + 1);
      }
      if (body.size() == 1 && has_free) continue;  // a lone free column: nothing to level
      // H4 gas springs: one group per pocket among this body's FREE segments.
      h.grp_k.clear();
      h.grp_pocket.clear();
      h.grp_n.clear();
      if (tun.hydro_gas_coupling != 0) {
        for (int32_t i : body) {
          const HydroState::Segment& s = h.segs[static_cast<size_t>(i)];
          if (s.confined || s.pocket < 0) continue;
          const HydroState::Pocket& pk = h.pockets[static_cast<size_t>(s.pocket)];
          if (!(pk.p_abs > 0.0) || !(pk.cells > 0.0)) continue;  // a vacuum pocket is no spring
          int32_t gi = -1;
          for (size_t k = 0; k < h.grp_pocket.size(); ++k) {
            if (h.grp_pocket[k] == s.pocket) gi = static_cast<int32_t>(k);
          }
          if (gi < 0) {
            gi = static_cast<int32_t>(h.grp_pocket.size());
            h.grp_pocket.push_back(s.pocket);
            h.grp_n.push_back(0);
            h.grp_k.push_back(0.0);
          }
          h.grp_of[static_cast<size_t>(i)] = gi;
          ++h.grp_n[static_cast<size_t>(gi)];
        }
        for (size_t k = 0; k < h.grp_pocket.size(); ++k) {
          const HydroState::Pocket& pk = h.pockets[static_cast<size_t>(h.grp_pocket[k])];
          // rho of the body's liquid: every face in a body joins one element (D6).
          const double rho = rho_of(cells[at(h.segs[static_cast<size_t>(body[0])].x,
                                             h.segs[static_cast<size_t>(body[0])].y0)].element);
          const double c =
              pk.p_abs / (rho * pk.cells * static_cast<double>(tun.cell_volume_m3));
          h.grp_k[k] = c / (g * (g + c * static_cast<double>(h.grp_n[k])));
        }
        h.grp_sum.assign(h.grp_k.size(), 0.0);
        for (int32_t i : body) {
          const int32_t gi = h.grp_of[static_cast<size_t>(i)];
          if (gi >= 0) h.dg[static_cast<size_t>(i)] -= h.grp_k[static_cast<size_t>(gi)];
        }
      }
      // A SEALED body: no free surface to take volume. Each segment keeps a share of the
      // body's overfill in proportion to its volume, which makes the system consistent; the
      // edges even out the rest; and the shared overfill is compression (bulk modulus).
      double bulk = 0.0;
      if (!has_free) {
        ++sealed;
        if (excess_m3 > 0.0) {
          bulk = static_cast<double>(tun.hydro_bulk_modulus) * excess_m3 / volume;
        }
      }
      for (int32_t i : body) {
        const size_t si = static_cast<size_t>(i);
        const HydroState::Segment& s = h.segs[si];
        double b = 0.0;
        if (s.confined) {
          b = s.excess;
          if (!has_free) b -= excess_kg * static_cast<double>(s.y1 - s.y0 + 1) / volume;
        }
        for (int32_t m = h.adj_start[si]; m < h.adj_start[si + 1]; ++m) {
          b -= q0_out(h.edges[static_cast<size_t>(h.adj[static_cast<size_t>(m)])], i);
        }
        h.rhs[si] = b;
        h.x[si] = 0.0;
      }
      // Conjugate gradients, Jacobi-preconditioned, then the siphon floor: any confined top
      // below -reference is fixed there and the body solved again (at most a few rounds; a
      // fixed segment stays fixed).
      for (int round = 0; round < 4; ++round) {
        double rz = 0.0, rmax = 0.0;
        group_sums(h.x, body);
        for (int32_t i : body) {
          const size_t si = static_cast<size_t>(i);
          if (h.fixed[si]) continue;
          double b = h.rhs[si];
          for (int32_t m = h.adj_start[si]; m < h.adj_start[si + 1]; ++m) {
            const HydroState::Edge& e =
                h.edges[static_cast<size_t>(h.adj[static_cast<size_t>(m)])];
            const size_t j = static_cast<size_t>(other(e, i));
            if (h.fixed[j]) b += e.w * h.x[j];
          }
          h.res[si] = b - apply_a(h.x, i);
          const double dg = diag(i);
          h.zz[si] = dg > 0.0 ? h.res[si] / dg : 0.0;
          h.pp[si] = h.zz[si];
          rz += h.res[si] * h.zz[si];
          rmax = std::max(rmax, std::fabs(h.res[si]));
        }
        int32_t it = 0;
        while (rmax > tol && it < max_iters) {
          double pap = 0.0;
          group_sums(h.pp, body);
          for (int32_t i : body) {
            const size_t si = static_cast<size_t>(i);
            if (h.fixed[si]) continue;
            h.ap[si] = apply_a(h.pp, i);
            pap += h.pp[si] * h.ap[si];
          }
          if (!(pap > 0.0)) break;
          const double alpha = rz / pap;
          double rz_new = 0.0;
          rmax = 0.0;
          for (int32_t i : body) {
            const size_t si = static_cast<size_t>(i);
            if (h.fixed[si]) continue;
            h.x[si] += alpha * h.pp[si];
            h.res[si] -= alpha * h.ap[si];
            const double dg = diag(i);
            h.zz[si] = dg > 0.0 ? h.res[si] / dg : 0.0;
            rz_new += h.res[si] * h.zz[si];
            rmax = std::max(rmax, std::fabs(h.res[si]));
          }
          const double beta = rz > 0.0 ? rz_new / rz : 0.0;
          rz = rz_new;
          for (int32_t i : body) {
            const size_t si = static_cast<size_t>(i);
            if (!h.fixed[si]) h.pp[si] = h.zz[si] + beta * h.pp[si];
          }
          ++it;
        }
        census[ext::kHydroCensusSolveIterations] += static_cast<double>(it);
        worst_residual = std::max(worst_residual, rmax);
        if (!has_free) break;  // a sealed body has no floor to break against
        bool clamped = false;
        for (int32_t i : body) {
          const size_t si = static_cast<size_t>(i);
          // Only a segment that is NOT overfull can be in tension. An overfull confined segment
          // (excess > 0: its cells hold more than rho * 1 m^3) is in compression; its solved top
          // pressure reads below the floor only because the overpacked mass inflates its own
          // face pushes, and pinning it there dropped its mass balance: on Cantaloupe a segment
          // that had to pass +37.6 t took in 515 t, the next substep emptied it, and the columns
          // flipped to vacuum every substep (~2000 liquid events/frame uncapped; RW-PERF-1).
          if (h.segs[si].confined && !h.fixed[si] && h.segs[si].excess <= 0.0 &&
              h.x[si] < floor_pa) {
            h.fixed[si] = 1;
            h.x[si] = floor_pa;
            census[ext::kHydroCensusSiphonBreaks] += 1.0;
            clamped = true;
          }
        }
        if (!clamped) break;
      }
      // A sealed body's pressures are defined up to a constant: pin their volume-weighted mean
      // at the bulk pressure.
      if (!has_free) {
        double mean = 0.0;
        for (int32_t i : body) {
          const HydroState::Segment& s = h.segs[static_cast<size_t>(i)];
          mean += h.x[static_cast<size_t>(i)] * static_cast<double>(s.y1 - s.y0 + 1);
        }
        mean /= volume;
        for (int32_t i : body) h.x[static_cast<size_t>(i)] += bulk - mean;
      }
      for (int32_t i : body) {
        HydroState::Segment& s = h.segs[static_cast<size_t>(i)];
        if (s.confined) {
          s.top_pa = h.x[static_cast<size_t>(i)];
          max_confined = std::max(max_confined, s.top_pa);
        }
      }
    }
    census[ext::kHydroCensusBodies] = static_cast<double>(bodies);
    census[ext::kHydroCensusSealedBodies] = static_cast<double>(sealed);
    census[ext::kHydroCensusWorstResidualKg] = worst_residual;
    census[ext::kHydroCensusMaxConfinedPa] = max_confined;

    // Each face moves q0 + w (x_a - x_b), through H1's mover. A solved face flux can be several
    // times what the face cell holds (a dam break moves tonnes through a 1 m face in a substep).
    // The source column is incompressible, so what leaves through the face is replaced by the
    // column above it sliding down: whatever the face cell cannot give is drawn from the cells
    // above it in the same run of this liquid, nearest first, and the column step re-packs the
    // run. Taking it from the face cell alone emptied whole stretches of a column in one
    // substep, which the column step could not refill and the water then fell through.
    // Whatever the run cannot give is a mass balance the next substep's solve sees and settles.
    // ONE DIRECTION PER EDGE. The solve is on edges, so only an edge's total is a solution; its
    // faces carry that total in proportion to their conductance (w), all the same way. Splitting
    // it by each face's own q0 + w dx gave opposite signs on one edge -- a full column pushing
    // through its lower faces while the thin cells above the neighbour's surface "returned" water
    // they did not hold -- and the realised transfer was several times the solved one.
    // IN ROUNDS. A solved flux through a 1-cell link (a pipe's crest, an inlet) can be several
    // cells' worth in one substep. Applied face by face, the link gives what it holds before its
    // inflow arrives, the column above it runs dry, and a full siphon reads as broken. So the
    // faces apply in N equal rounds, N set so no face moves more than a quarter cell per round:
    // every link is refilled each round before it can empty. N = 1 for any settled body.
    // N IS PER BODY. Two bodies share no cell (a face joins two segments of one body), so one
    // body's rounds cannot refill or drain another's links, and the quarter-cell rule is a rule on
    // a body's own faces. It was one N for the region: on Cantaloupe one fast link (29 rounds on
    // average) sliced every face of all ~289 bodies 29 ways, 381589 face-rounds a substep where
    // the bodies' own N need 116162 (kprof029 HYDROSTAT; 3.5 bodies need more than 1 round).
    h.face_q.assign(h.faces.size(), 0.0);
    std::vector<double> body_scale(bodies, 1.0);
    double worst_cells = 0.0;
    std::vector<double>& body_worst = h.body_worst;
    body_worst.assign(bodies, 0.0);
    size_t ei = 0;
    for (size_t fi = 0; fi < h.faces.size(); ++fi) {
      const HydroState::Face& f = h.faces[fi];
      while (ei + 1 < h.edges.size() && !(h.edges[ei].a == f.sa && h.edges[ei].b == f.sb)) ++ei;
      const HydroState::Edge& e = h.edges[ei];
      const double total = e.q0 + e.w * (h.x[static_cast<size_t>(e.a)] -
                                         h.x[static_cast<size_t>(e.b)]);
      double q = e.w > 0.0 ? total * (f.w / e.w) : 0.0;
      if (q == 0.0) continue;
      const uint16_t el = cells[q > 0.0 ? f.a : f.b].element;
      // HydroFaceCap: one factor per BODY, not a clamp per face. Clamping each face on its own
      // after the solve breaks every segment's balance (a segment whose outflow edge is clipped
      // harder than its inflow edges gains what the solve said it loses: the x 22 column in the
      // Cantaloupe pool, +21 t for a solved -7 t). Scaling the whole body keeps every net flux's
      // sign and only slows the step toward the solved state.
      if (tun.hydro_face_cap != 0) {
        const double cap = static_cast<double>(table.At(el).viscosity);
        double& sc = body_scale[static_cast<size_t>(h.body_of[static_cast<size_t>(f.sa)])];
        if (std::fabs(q) > cap) sc = std::min(sc, cap / std::fabs(q));
      }
      h.face_q[fi] = q;
    }
    for (size_t fi = 0; fi < h.faces.size(); ++fi) {
      double& q = h.face_q[fi];
      if (q == 0.0) continue;
      const HydroState::Face& f = h.faces[fi];
      if (tun.hydro_face_cap != 0) q *= body_scale[static_cast<size_t>(h.body_of[static_cast<size_t>(f.sa)])];
      const uint16_t el = cells[q > 0.0 ? f.a : f.b].element;
      const double cells_moved = std::fabs(q) / static_cast<double>(table.At(el).maxMass);
      worst_cells = std::max(worst_cells, cells_moved);
      double& bw = body_worst[static_cast<size_t>(h.body_of[static_cast<size_t>(f.sa)])];
      bw = std::max(bw, cells_moved);
    }
    auto rounds_for = [](double worst) {
      return static_cast<int32_t>(std::min(64.0, std::max(1.0, std::ceil(worst / 0.25))));
    };
    const int32_t rounds = rounds_for(worst_cells);  // the most any body needs
    census[ext::kHydroCensusApplyRounds] = static_cast<double>(rounds);
    // The faces with a move to make, in face order, each with its body's N. A round walks only
    // the faces whose body still has rounds to go, so after the first only the few fast bodies'.
    h.live_faces.clear();
    h.live_rounds.clear();
    for (size_t fi = 0; fi < h.faces.size(); ++fi) {
      const int32_t nb = rounds_for(
          body_worst[static_cast<size_t>(h.body_of[static_cast<size_t>(h.faces[fi].sa)])]);
      if (h.face_q[fi] / static_cast<double>(nb) != 0.0) {
        h.live_faces.push_back(static_cast<uint32_t>(fi));
        h.live_rounds.push_back(nb);
      }
    }
    for (int32_t round = 0; round < rounds; ++round) {
      size_t keep = 0;
      for (size_t li = 0; li < h.live_faces.size(); ++li) {
        const uint32_t fi = h.live_faces[li];
        const int32_t nb = h.live_rounds[li];
        if (nb > round + 1) {  // this body applies again next round
          h.live_faces[keep] = fi;
          h.live_rounds[keep] = nb;
          ++keep;
        }
        const HydroState::Face& f = h.faces[fi];
        const double q = h.face_q[fi] / static_cast<double>(nb);
        const size_t src = q > 0.0 ? f.a : f.b;
        const size_t dst = q > 0.0 ? f.b : f.a;
        if (cells[src].element != cells[dst].element) continue;
        const double want = std::fabs(q);
        const uint16_t el = cells[src].element;
        const int32_t sx = static_cast<int32_t>(src % static_cast<size_t>(pw));
        const int32_t top_y = h.segs[static_cast<size_t>(h.seg_of[src])].y1;
        const int32_t slot = dst < src ? 0 : 1;
        double moved = 0.0;
        for (int32_t y = static_cast<int32_t>(src / static_cast<size_t>(pw));
             y <= top_y && want - moved >= static_cast<double>(tun.hydro_min_flow_kg); ++y) {
          const size_t k = at(sx, y);
          if (cells[k].element != el) break;  // a run boundary: no other liquid is drawn
          const float kg = static_cast<float>(
              std::min(want - moved, static_cast<double>(cells[k].mass)));
          if (!(kg >= tun.hydro_min_flow_kg)) continue;
          transfer(k, dst, kg, slot);
          moved += static_cast<double>(kg);
        }
        // A face at or near the TOP of its run (a pipe's leg feeding a crest: inflow at the
        // bottom, outflow at the top) has nothing above it to slide down, and the run's own
        // column step comes only after every round. So whatever the face cell and the cells
        // above could not give is drawn from the cells BELOW it in the same run, nearest first:
        // an incompressible column passes volume straight through, and the column step re-packs
        // it. Drawn from above only, a 6-cell up leg passed ~1 t of a solved 1.25 t a substep,
        // the crest gave the difference to the down leg, emptied in two substeps and the full
        // showcase siphon read as broken (hydrotest TestBigSiphon, shelf 7 depth 5).
        const int32_t bot_y = h.segs[static_cast<size_t>(h.seg_of[src])].y0;
        for (int32_t y = static_cast<int32_t>(src / static_cast<size_t>(pw)) - 1;
             y >= bot_y && want - moved >= static_cast<double>(tun.hydro_min_flow_kg); --y) {
          const size_t k = at(sx, y);
          if (cells[k].element != el) break;  // a run boundary: no other liquid is drawn
          const float kg = static_cast<float>(
              std::min(want - moved, static_cast<double>(cells[k].mass)));
          if (!(kg >= tun.hydro_min_flow_kg)) continue;
          transfer(k, dst, kg, slot);
          moved += static_cast<double>(kg);
        }
        if (moved > 0.0) {
          if (round == 0) census[ext::kHydroCensusFaceMoves] += 1.0;
          census[ext::kHydroCensusFluxKg] += moved;
        }
      }
      // Only the faces kept above go round again. Without this a body whose N was done kept
      // applying q / N up to the region's N, and moved that many times its solved flux.
      h.live_faces.resize(keep);
      h.live_rounds.resize(keep);
    }
  };

  // ---- 3. faces: apply ---------------------------------------------------------------------
  if (tun.hydro_solver == 0) {
    for (const HydroState::Move& mv : h.moves) {
      const size_t src = mv.src, dst = mv.dst;
      if (cells[src].element != cells[dst].element) continue;
      float kg = std::min(mv.kg, cells[src].mass);
      // A confined segment takes no inflow past its free room (H1: no pressure solve).
      HydroState::Segment& ds = h.segs[static_cast<size_t>(h.seg_of[dst])];
      if (ds.confined) kg = static_cast<float>(std::min(static_cast<double>(kg), ds.room));
      if (!(kg >= tun.hydro_min_flow_kg)) continue;
      if (ds.confined) ds.room -= static_cast<double>(kg);
      transfer(src, dst, kg, mv.slot);
      census[ext::kHydroCensusFaceMoves] += 1.0;
      census[ext::kHydroCensusFluxKg] += static_cast<double>(kg);
    }
  } else {
    solve_bodies();
  }

  // ---- 4. columns --------------------------------------------------------------------------
  const float min_kg = tun.hydro_min_flow_kg;
  // Solver 1: a cell under rho draws from the NEAREST cells above it in its run, not only the
  // one directly above, because the solve's faces can leave several cells of a column short at
  // once. Overfill still rides up one cell at a time, which carries all of it in one pass.
  if (tun.hydro_solver != 0) {
    for (const HydroState::Segment& s : h.segs) {
      for (int32_t y = s.y0; y < s.y1; ++y) {
        const size_t c = at(s.x, y);
        const uint16_t el = cells[c].element;
        if (cells[at(s.x, y + 1)].element != el) continue;  // a run boundary: no mass crosses
        const float rho = table.At(el).maxMass;
        if (cells[c].mass > rho) {
          const float kg = cells[c].mass - rho;
          if (kg >= min_kg) {
            transfer(c, at(s.x, y + 1), kg, 3);
            census[ext::kHydroCensusPushUpKg] += static_cast<double>(kg);
          }
          continue;
        }
        for (int32_t k = y + 1; k <= s.y1 && cells[c].mass < rho; ++k) {
          const size_t u = at(s.x, k);
          if (cells[u].element != el) break;
          const float kg = std::min(rho - cells[c].mass, cells[u].mass);
          if (!(kg >= min_kg)) continue;
          transfer(u, c, kg, 2);
          census[ext::kHydroCensusPullDownKg] += static_cast<double>(kg);
        }
      }
    }
  } else {
    for (const HydroState::Segment& s : h.segs) {
      for (int32_t y = s.y0; y < s.y1; ++y) {
        const size_t c = at(s.x, y);
        const size_t u = at(s.x, y + 1);
        if (cells[c].element != cells[u].element) continue;  // a run boundary: no mass crosses
        const float rho = table.At(cells[c].element).maxMass;
        const float m = cells[c].mass;
        if (m > rho) {
          const float kg = m - rho;
          if (kg >= min_kg) {
            transfer(c, u, kg, 3);
            census[ext::kHydroCensusPushUpKg] += static_cast<double>(kg);
          }
        } else if (m < rho && cells[u].mass > 0.0f) {
          const float kg = std::min(rho - m, cells[u].mass);
          if (kg >= min_kg) {
            transfer(u, c, kg, 2);
            census[ext::kHydroCensusPullDownKg] += static_cast<double>(kg);
          }
        }
      }
    }
  }

  // ---- 4b (H2). a free surface rises into the space above it -------------------------------
  // The solve can raise a FREE segment's surface past its top cell in one substep (a basin
  // filling from a deep neighbour). Step 4 brings that overfill up to the top cell; left there,
  // the only way out would be `StepFlow`'s up branch, which halves it per substep, and a cell
  // holding tonnes reads as metres of head and drives the faces back the other way. So the
  // overfill is carried on up now, as the column it is: into vacuum directly, and into gas after
  // `DisplaceGas` (the mover `StepFlow`'s up branch uses) has moved the gas aside. It stops at
  // a solid, a liquid-impermeable cell, a cell the gas cannot be moved out of (a mixture-owned
  // room, nowhere to put it) or the region's edge, and holds there as H1 does. Solver 1 only:
  // solver 0 is H1 exactly.
  if (tun.hydro_solver != 0) {
    for (size_t si = 0; si < h.segs.size(); ++si) {
      HydroState::Segment& s = h.segs[si];
      if (s.confined) continue;
      while (true) {
        const size_t top = at(s.x, s.y1);
        const double rho = rho_of(cells[top].element);
        const double over = static_cast<double>(cells[top].mass) - rho;
        if (!(over >= static_cast<double>(min_kg))) break;
        if (s.y1 + 1 >= r.y1) break;
        const size_t above = at(s.x, s.y1 + 1);
        if (props[above] & kLiquidImpermeable) break;
        const uint8_t phase = table.Phase(cells[above].element);
        if (phase == kStateGas && cells[above].mass > 0.0f) {
          if (!DisplaceGas(w, table, above, 0, nullptr, false, rooms, diseases)) break;
        }
        if (!table.IsVacuum(cells[above].element) && cells[above].mass > 0.0f) break;
        if (table.Phase(cells[above].element) > kStateGas) break;
        if (gas::IsMixtureOwnedCell(*w, rooms, above)) break;
        cells[above].element = cells[top].element;
        cells[above].mass = 0.0f;
        cells[above].temperature = cells[top].temperature;
        w->TouchSubstance(above);
        transfer(top, above, static_cast<float>(over), 3);
        census[ext::kHydroCensusPushUpKg] += over;
        ++s.y1;
        h.seg_of[above] = static_cast<int32_t>(si);
      }
    }
  }

  // ---- 4c (H4). the gas a vent lets in -------------------------------------------------------
  // Pass 4 of 1b joined a sealed pocket to the higher-pressure pocket its liquid opens into; this
  // moves that gas into the space for real. Each gas cell of the vented pocket gives what it holds
  // over the joined pressure, its own element into the space's cells of the same element or into
  // a vacuum cell (which takes that element), until each space cell stands at the joined
  // pressure. The gas teleports, as the pocket's one pressure already does (1b). Mass, energy
  // (`transfer` charges the pair) and germs move together. Without this the space stayed vacuum,
  // so whenever the opening shut again (the big siphon's intake, re-sealed on alternate substeps
  // by the water its own falling leg pushed out) it read absolute zero, sucked the legs back up
  // and the crest flickered for the rest of the take (hydrotest, scenario 3, gas on). A cell the
  // mixture layer owns, or that holds mixture data, is neither a giver nor a taker.
  if (tun.hydro_gas_coupling != 0 && !h.bubble_from.empty()) {
    const double vol = static_cast<double>(tun.cell_volume_m3);
    const double gas_r = static_cast<double>(tun.gas_constant_r);
    // The mass of element `el` at temperature `t` that stands at `pa` in one cell.
    auto kg_at = [&](double pa, uint16_t el, float t) -> double {
      const double molar = static_cast<double>(table.MolecularMassOf(el));
      if (!(molar > 0.0) || !(t > 0.0f)) return 0.0;
      return pa * vol / (gas_r * static_cast<double>(t)) * molar /
             static_cast<double>(gas::kGramsPerKilogram);
    };
    auto free_gas = [&](size_t c) {
      return table.Phase(cells[c].element) <= kStateGas && !(props[c] & kGasImpermeable) &&
             w->GasOccupiedMask(c) == 0 && !gas::IsMixtureOwnedCell(*w, rooms, c);
    };
    // Bucket the flooded cells by pocket once (a stable counting sort: each bucket keeps the
    // touched order), so a join walks its two pockets' cells only. Filtering the whole touched
    // list by `pocket_of` per join visits the same cells in the same order, but cost joins x
    // cells x cells: on Cantaloupe, where a flood covers the colony's air, 2.8 of the kernel's
    // 15 ms a frame (perf, kprof028). `pocket_of` does not change in this step.
    const size_t npk = h.pockets.size();
    h.pocket_cell_start.assign(npk + 1, 0);
    for (size_t c : h.pocket_cells_touched) {
      ++h.pocket_cell_start[static_cast<size_t>(h.pocket_of[c]) + 1];
    }
    for (size_t i = 0; i < npk; ++i) h.pocket_cell_start[i + 1] += h.pocket_cell_start[i];
    h.pocket_cells.resize(h.pocket_cells_touched.size());
    {
      std::vector<int32_t>& cur = h.pocket_wait;  // done with: reused as a cursor here
      cur.assign(h.pocket_cell_start.begin(), h.pocket_cell_start.end() - 1);
      for (size_t c : h.pocket_cells_touched) {
        h.pocket_cells[static_cast<size_t>(cur[static_cast<size_t>(h.pocket_of[c])]++)] = c;
      }
    }
    for (size_t bi = 0; bi < h.bubble_from.size(); ++bi) {
      const int32_t from = h.bubble_from[bi], into = h.bubble_to[bi];
      const double pa = h.pockets[static_cast<size_t>(into)].p_abs;
      if (!(pa > 0.0)) continue;
      const size_t* into_cells = h.pocket_cells.data() + h.pocket_cell_start[static_cast<size_t>(into)];
      const size_t into_n = static_cast<size_t>(h.pocket_cell_start[static_cast<size_t>(into) + 1] -
                                                h.pocket_cell_start[static_cast<size_t>(into)]);
      const size_t* from_cells = h.pocket_cells.data() + h.pocket_cell_start[static_cast<size_t>(from)];
      const size_t from_n = static_cast<size_t>(h.pocket_cell_start[static_cast<size_t>(from) + 1] -
                                                h.pocket_cell_start[static_cast<size_t>(from)]);
      for (size_t ci = 0; ci < into_n; ++ci) {
        const size_t c = into_cells[ci];
        if (!free_gas(c) || table.IsVacuum(cells[c].element)) continue;
        if (!(cells[c].mass > 0.0f)) continue;
        double give = static_cast<double>(cells[c].mass) -
                      kg_at(pa, cells[c].element, cells[c].temperature);
        for (size_t ti = 0; ti < from_n; ++ti) {
          const size_t t = from_cells[ti];
          if (!(give >= static_cast<double>(min_kg))) break;
          if (!free_gas(t)) continue;
          const bool vac = table.IsVacuum(cells[t].element) || !(cells[t].mass > 0.0f);
          if (!vac && cells[t].element != cells[c].element) continue;
          const float t_k = vac ? cells[c].temperature : cells[t].temperature;
          const double need = kg_at(pa, cells[c].element, t_k) -
                              (vac ? 0.0 : static_cast<double>(cells[t].mass));
          if (!(need >= static_cast<double>(min_kg))) continue;
          const double kg = std::min(give, need);
          if (vac) {
            cells[t].element = cells[c].element;
            cells[t].mass = 0.0f;
            cells[t].temperature = cells[c].temperature;
            w->TouchSubstance(t);
          }
          transfer(c, t, static_cast<float>(kg), 3);
          give -= kg;
        }
      }
    }
  }

  // ---- 5. publish --------------------------------------------------------------------------
  const double pmax = compute_pressure(true);
  double held = 0.0;
  size_t confined = 0;
  for (const HydroState::Segment& s : h.segs) {
    if (s.confined) ++confined;
    // The probe's surface: the top cell's game row (padded row - 1) plus its fill.
    const size_t top = at(s.x, s.y1);
    const double fill =
        std::min(static_cast<double>(cells[top].mass) / rho_of(cells[top].element), 1.0);
    const float level = static_cast<float>(static_cast<double>(s.y1 - 1) + fill);
    for (int32_t y = s.y0; y <= s.y1; ++y) {
      const size_t c = at(s.x, y);
      held += std::max(0.0, static_cast<double>(cells[c].mass) - rho_of(cells[c].element));
      h.surface[c] = level;
      h.confined[c] = s.confined ? 1 : 0;
      h.top_pa[c] = static_cast<float>(s.top_pa);
      if (!h.surf_pa.empty()) h.surf_pa[c] = static_cast<float>(s.surf_pa);
    }
  }
  census[ext::kHydroCensusSegments] = static_cast<double>(h.segs.size());
  census[ext::kHydroCensusConfined] = static_cast<double>(confined);
  census[ext::kHydroCensusOverfillHeldKg] = held;
  census[ext::kHydroCensusMaxPressurePa] = pmax;
  // H4: unlabel this pass's pockets (only the cells it touched), so the next pass starts clean.
  for (size_t c : h.pocket_cells_touched) h.pocket_of[c] = -1;
  h.pocket_cells_touched.clear();
}

}  // namespace oni_sim
