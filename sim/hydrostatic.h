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
    }
  }
  for (int32_t x = r.x0; x < r.x1; ++x) {
    int32_t y = r.y0;
    while (y < r.y1) {
      if (!wet(at(x, y))) {
        ++y;
        continue;
      }
      HydroState::Segment s{x, y, y, false, 0.0};
      while (y + 1 < r.y1 && wet(at(x, y + 1))) ++y;
      s.y1 = y;
      const size_t top = at(x, s.y1);
      // Solver 1 reads a top within 0.1% of rho as full: the solve's transfers are floats, and
      // a confined pipe whose top came back 0.01 kg short read FREE, lost its tension and drained
      // a running siphon back into its source. The shortfall is a signed excess the solve refills.
      const double full_at = rho_of(cells[top].element) * (tun.hydro_solver != 0 ? 0.999 : 1.0);
      const bool top_full = static_cast<double>(cells[top].mass) >= full_at;
      bool open_above = false;
      if (s.y1 + 1 < r.y1) {
        const size_t above = at(x, s.y1 + 1);
        open_above = table.Phase(cells[above].element) <= kStateGas &&
                     !(props[above] & kLiquidImpermeable);
      }
      s.confined = top_full && !open_above;
      if (s.confined) {
        for (int32_t yy = s.y0; yy <= s.y1; ++yy) {
          const size_t c = at(x, yy);
          s.room += std::max(0.0, rho_of(cells[c].element) - static_cast<double>(cells[c].mass));
        }
      }
      const int32_t idx = static_cast<int32_t>(h.segs.size());
      for (int32_t yy = s.y0; yy <= s.y1; ++yy) h.seg_of[at(x, yy)] = idx;
      h.segs.push_back(s);
      ++y;
    }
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
      double acc = with_top ? s.top_pa : 0.0;  // surface pressure 0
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
  auto face_push = [&](size_t c, double* height) {
    const double m = static_cast<double>(cells[c].mass);
    const double hh = std::min(m / rho_of(cells[c].element), 1.0);
    *height = hh;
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
  auto transfer = [&](size_t src, size_t dst, float kg, int32_t slot) {
    PhaseEntry& s = cells[src];
    PhaseEntry& d = cells[dst];
    const double before = GridCellEnergy(*w, table, src) + GridCellEnergy(*w, table, dst);
    const uint8_t germ_idx = w->DiseaseIdx(src);
    int32_t share = 0;
    if (carry_germs && germ_idx != 0xFF && s.mass > 0.0f) {
      share = static_cast<int32_t>((kg / s.mass) * static_cast<float>(w->Disease()[src].count));
    }
    if (s.mass > 0.0f) w->PayloadMove(src, dst, kg >= s.mass ? 1.0f : kg / s.mass);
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
    for (int32_t x = r.x0; x + 1 < r.x1; ++x) {
      for (int32_t y = r.y0; y < r.y1; ++y) {
        const size_t a = at(x, y);
        const size_t b = a + 1;
        if (h.seg_of[a] < 0 || h.seg_of[b] < 0) continue;
        if (cells[a].element != cells[b].element) continue;  // different liquids pass no mass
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
    auto apply_a = [&](const std::vector<double>& v, int32_t i) {
      const size_t si = static_cast<size_t>(i);
      double s = storage(i) * v[si];
      for (int32_t k = h.adj_start[si]; k < h.adj_start[si + 1]; ++k) {
        const HydroState::Edge& e = h.edges[static_cast<size_t>(h.adj[static_cast<size_t>(k)])];
        const size_t j = static_cast<size_t>(other(e, i));
        s += e.w * (v[si] - (h.fixed[j] ? 0.0 : v[j]));
      }
      return s;
    };
    auto diag = [&](int32_t i) {
      const size_t si = static_cast<size_t>(i);
      double s = storage(i);
      for (int32_t k = h.adj_start[si]; k < h.adj_start[si + 1]; ++k) {
        s += h.edges[static_cast<size_t>(h.adj[static_cast<size_t>(k)])].w;
      }
      return s;
    };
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
          if (h.segs[si].confined && !h.fixed[si] && h.x[si] < floor_pa) {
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
    h.face_q.assign(h.faces.size(), 0.0);
    double worst_cells = 0.0;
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
      if (tun.hydro_face_cap != 0) {
        const double cap = static_cast<double>(table.At(el).viscosity);
        q = std::max(-cap, std::min(cap, q));
      }
      h.face_q[fi] = q;
      worst_cells = std::max(worst_cells, std::fabs(q) / static_cast<double>(table.At(el).maxMass));
    }
    const int32_t rounds =
        static_cast<int32_t>(std::min(64.0, std::max(1.0, std::ceil(worst_cells / 0.25))));
    census[ext::kHydroCensusApplyRounds] = static_cast<double>(rounds);
    for (int32_t round = 0; round < rounds; ++round) {
      for (size_t fi = 0; fi < h.faces.size(); ++fi) {
        const HydroState::Face& f = h.faces[fi];
        const double q = h.face_q[fi] / static_cast<double>(rounds);
        if (q == 0.0) continue;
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
        if (moved > 0.0) {
          if (round == 0) census[ext::kHydroCensusFaceMoves] += 1.0;
          census[ext::kHydroCensusFluxKg] += moved;
        }
      }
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
    }
  }
  census[ext::kHydroCensusSegments] = static_cast<double>(h.segs.size());
  census[ext::kHydroCensusConfined] = static_cast<double>(confined);
  census[ext::kHydroCensusOverfillHeldKg] = held;
  census[ext::kHydroCensusMaxPressurePa] = pmax;
}

}  // namespace oni_sim
