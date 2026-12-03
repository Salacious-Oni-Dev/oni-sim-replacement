#pragma once
// The state liquid hydrostatics keeps between its kernel and its readers (phase H1).
//
// Split out of `hydrostatic.h` because `physics.h` reads it -- `StepPostProcess` feeds
// `DoPressureBreak` the hydrostatic head instead of the cell's mass when the mode is on -- and
// `hydrostatic.h` itself needs `physics.h`'s movers. Everything here is plain data.
//
// One instance, not a `World` member and not `thread_local`: the kernel runs on the sim's worker
// and `SIM_DebugHydrostaticCensus` reads it from the game thread after `WaitIdle`, so the two must
// see the same object. Nothing in it is saved: the pressure field is recomputed from the grid
// every substep, and the census is cumulative since the sim was initialised (`ResetHydroState`).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "../abi/sim_abi_ext.h"

namespace oni_sim {

struct HydroState {
  // Pa at the FLOOR of each liquid cell the last pass covered, 0 everywhere else. Sized to the
  // padded grid by the kernel; empty until the mode has run once.
  std::vector<float> pressure;
  // For the probe (`SIM_ExtHydroProbe`), per padded cell, written beside `pressure` at the end
  // of a pass: the segment's free-surface height in GAME rows (the top cell's game row plus its
  // fill, min(m / rho, 1)), -1 for a cell in no segment; and 1 when the segment is CONFINED.
  // Kept per cell rather than read off `segs`, because `segs` is one region's scratch and the
  // next region's pass overwrites it.
  std::vector<float> surface;
  std::vector<uint8_t> confined;
  // Phase H2 (`HydroSolver` 1): the top pressure of each cell's segment, Pa gauge, as the solve
  // left it -- `P_c` for a CONFINED segment, 0 for a FREE one and for every cell with the solver
  // at 0. `pressure` already includes it; this is the term on its own, which effervescence reads
  // (`HydroConfinedSurfacePa`).
  std::vector<float> top_pa;
  std::vector<float> surf_pa;  // H4: each cell's segment surface gas pressure, gauge (0 if none)
  double census[ext::kHydroCensusFields] = {};

  // Scratch, kept here so a pass does not allocate.
  struct Segment {
    int32_t x;
    int32_t y0;      // bottom row (padded), inclusive
    int32_t y1;      // top row (padded), inclusive
    bool confined;   // full top cell under a solid or a liquid-impermeable cell
    double room;     // kg the segment can still take below rho * 1 m^3 per cell (confined only)
    // Phase H2 solve, per segment (node):
    double excess = 0.0;      // kg above rho * 1 m^3 summed over its cells (negative: room)
    double excess_m3 = 0.0;   // the same as volume, each cell's own rho
    double top_pa = 0.0;      // P_c when confined, else 0; what the field is built from
    double surf_pa = 0.0;     // H4: a FREE top's gas pressure, gauge (0 when confined or off)
    int32_t pocket = -1;      // H4: the gas pocket over a FREE top, -1 when none or off
  };
  std::vector<int32_t> seg_of;   // padded cell -> segment index, -1 when not in one
  std::vector<Segment> segs;
  // Phase H4: gas pockets over FREE tops, labelled once per pass (padded cell -> pocket, -1).
  std::vector<int32_t> pocket_of;
  std::vector<size_t> pocket_cells_touched;  // cells labelled this pass, to clear them after
  std::vector<size_t> pocket_queue;
  std::vector<int32_t> pocket_wait;  // H4: free tops not yet given a pocket (segment indices)
  // H4 pass 3: per segment, the pocket a shut-in top's liquid opens into through a side opening
  // (-1: none), valid while vent_known[segment] == vent_pass (one per substep); vent_seen ==
  // vent_gen marks the segments one walk has visited; vent_queue is the walk's queue.
  std::vector<uint32_t> vent_seen;
  std::vector<uint32_t> vent_known;  // == vent_pass: vent_pocket[segment] is this pass's answer
  std::vector<int32_t> vent_pocket;
  std::vector<int32_t> vent_queue;
  uint32_t vent_gen = 0;
  uint32_t vent_pass = 0;
  struct Pocket {
    double pa_sum = 0.0;  // sum of its gas cells' ideal-gas pressures (each n R T / V_cell)
    double cells = 0.0;   // its gas and vacuum cells, plus the empty part of the tops under it
    double p_abs = 0.0;   // pa_sum / cells: n R T / V over the whole pocket
  };
  std::vector<Pocket> pockets;
  std::vector<int32_t> pocket_alias;  // pass 4: a sealed pocket -> the vented pocket it joins, -1 none
  std::vector<int32_t> bubble_from;   // pass 4 joins, in order: the sealed pocket ...
  std::vector<int32_t> bubble_to;     // ... and the pocket whose gas the pass-4 join moves into it
  // Pass-4 join: `pocket_cells_touched` bucketed by `pocket_of` (CSR, stable, so each bucket keeps
  // the touched order). Each join then walks only its two pockets' cells, not every cell flooded.
  std::vector<int32_t> pocket_cell_start;  // size pockets + 1
  std::vector<size_t> pocket_cells;        // the touched cells, grouped by pocket
  std::vector<uint32_t> live_faces;        // H2 apply: faces whose per-round q is not 0
  std::vector<int32_t> live_rounds;        // ... and each one's body N (rounds)
  std::vector<double> body_worst;          // H2 apply: per body, the most cells a face moves
  // Per body during the solve: the FREE segments under one pocket share its gas spring.
  std::vector<int32_t> grp_of;     // segment -> group in the current body, -1 none
  std::vector<double> grp_k;       // the storage correction c / (g (g + c n)) of each group
  std::vector<double> grp_sum;     // scratch: the sum of a vector over a group's members
  std::vector<int32_t> grp_pocket; // the pocket each group stands for
  std::vector<int32_t> grp_n;      // its member count
  struct Move {
    uint32_t src;
    uint32_t dst;
    float kg;
    int32_t slot;
    uint64_t pair;   // (source segment << 32) | destination segment
    double level;    // kg that would level this face's two cells on their own
  };
  std::vector<Move> moves;

  // Phase H2 scratch. A FACE is one horizontal same-liquid face between two segments; an EDGE is
  // every face two segments share, summed. The solve is on edges, the transfers are per face.
  struct Face {
    uint32_t a;      // left cell (padded)
    uint32_t b;      // right cell
    int32_t sa;      // their segments
    int32_t sb;
    double w;        // kg per Pa this face moves per substep: dt * C * (visc / ref) * area
    double q0;       // kg it moves at the grid as it stands, + from a to b: dt * C' * dI
  };
  std::vector<Face> faces;
  struct Edge {
    int32_t a;       // segment indices, a < b in face order
    int32_t b;
    double w;        // sum of the faces' w
    double q0;       // sum of the faces' q0, + from a to b
  };
  std::vector<Edge> edges;
  std::vector<int32_t> adj_start;   // CSR over edges by segment, size segs + 1
  std::vector<int32_t> adj;         // edge indices
  std::vector<int32_t> body_of;     // segment -> body, -1 unvisited
  std::vector<int32_t> members;     // one body's segments, scratch
  std::vector<uint8_t> fixed;       // segment's pressure is known (siphon floor), not solved
  std::vector<double> x, rhs, res, zz, pp, ap;   // per segment, the conjugate-gradient vectors
  std::vector<double> face_q;       // per face, solved kg this substep, + from a to b
  // Segment build scratch: the build walks the region row by row, the
  // grid's own memory order, then sorts the segments back into column order (x, then y0), the
  // order every later pass and the edge folding rely on.
  std::vector<Segment> segs_rows;   // segments in the order the row walk opens them
  std::vector<int32_t> col_open;    // per region column: its open segment in segs_rows, -1 none
  std::vector<int32_t> col_start;   // counting sort by column, size width + 1
  std::vector<int32_t> seg_remap;   // segs_rows index -> h.segs index
  std::vector<double> dg;           // per segment, the CG Jacobi diagonal (fixed for a solve)
};

inline HydroState& Hydro() {
  static HydroState s;
  return s;
}

// A new world: no field, a fresh census. Called where the sim allocates its cells.
inline void ResetHydroState() {
  HydroState& h = Hydro();
  h.pressure.clear();
  h.surface.clear();
  h.confined.clear();
  h.top_pa.clear();
  h.surf_pa.clear();
  for (double& d : h.census) d = 0.0;
}

// What `DoPressureBreak` is handed for a liquid cell when the mode is on. Vanilla hands it
// `mass / maxMass`, which in a settled vanilla column is `ratio^(depth - 1)` at a cell `depth`
// full cells below the surface, because each full cell holds 1% more than the one above it.
// Under L2 nothing is compressed, so that number would never leave 1 and walls could never
// break. This gives the break law the same number from the head instead:
//
//     depth = P_floor / (rho * g)       full cells of this liquid's weight above the floor
//     p     = ratio^(depth - 1)         1 for a single full cell, as in vanilla
//
// so a wall that vanilla water breaks at a given depth, L2 water breaks at the same depth.
// A cell the last pass did not cover reads 1, which never breaks.
inline float HydroBreakPressure(size_t cell, float max_mass, float gravity, float ratio) {
  const HydroState& h = Hydro();
  if (cell >= h.pressure.size() || !(max_mass > 0.0f) || !(gravity > 0.0f)) return 1.0f;
  // The liquid's own head only: with H4 the field also carries the gas pressure on the
  // surface, and the break law is vanilla's depth law, calibrated on liquid depth.
  const double surf = cell < h.surf_pa.size() ? static_cast<double>(h.surf_pa[cell]) : 0.0;
  const double depth = (static_cast<double>(h.pressure[cell]) - surf) /
                       (static_cast<double>(max_mass) * static_cast<double>(gravity));
  if (!(depth > 1.0)) return 1.0f;
  // Capped so a sealed body under the bulk modulus (phase H2; megapascals for a kilogram) hands
  // the break law a large finite number, not infinity: 1.01^1389 is already 1e6, past any wall.
  return static_cast<float>(
      std::min(std::pow(static_cast<double>(ratio), depth - 1.0), 1.0e6));
}

// Phase H2: what effervescence and the probe read as the surface term of a
// column capped by a solid. With the mode on and the implicit solver, a cell the last pass found
// in a CONFINED segment reads the reference pressure plus its segment's top pressure `P_c`
// (never below 0, because the solve clamps `P_c` at -reference). False otherwise, and the caller
// keeps its "confined never fizzes" rule: mode off, solver 0, or a cell no pass covered.
template <typename Tun>
inline bool HydroConfinedSurfacePa(size_t cell, float* surface_pa, const Tun& tun) {
  if (tun.hydrostatics_enabled == 0 || tun.hydro_solver == 0) return false;
  const HydroState& h = Hydro();
  if (cell >= h.confined.size() || cell >= h.top_pa.size() || h.confined[cell] == 0) return false;
  *surface_pa = std::max(0.0f, tun.hydro_reference_pa + h.top_pa[cell]);
  return true;
}

}  // namespace oni_sim
