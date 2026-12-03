# Changelog

Notable changes to this repository, newest first. All SDK repositories share one version
number per release; see [Compatibility](https://github.com/Salacious-Oni-Dev/oni-sdk-docs/blob/main/guides/compatibility.md).

## 0.1.0-beta.1

Targets U60, build 764025, Spaced Out. Simulation library version: 0.3.

- Chemistry: mods can register reactions and dissolved solute lanes, and run reactions on
  masses they hold through `SIM_ChemApply`. Solutes travel with liquid and are saved with it.
- Lockstep support: deterministic frame cadence, `SIM_ExtStateDigest` and a vanilla lock let
  callers compare simulation state and refuse extension writes while the lock is held.
- Real Water: connected liquid columns respond to depth and gas pressure, including U-tubes,
  siphons and liquid airlocks. New tunables also support reversed gravity, heat conduction and
  phase transitions for Backwards Physics.
- Planetary atmosphere boundaries now account for gas-mixture rooms, including whether the
  room is open to the sky. Conduit energy accounting includes changes to stored contents.
- New driver suites cover chemistry and lockstep behavior. Hydrostatic tests add gas-pressure
  coupling, barometers, manometers and liquid airlocks; `marsdepth` probes ground temperatures.

## 0.1.0-alpha.2 (2026-10-12)

Oxygen Not Included: now with actual reasons for the oxygen to be not included.

Library version 0.2. Supported game build: 744825. Includes the 0.1.0-alpha.1.1 dig fix. No
Alpha 1 message, export or save layout is removed or changed; this release adds.

- One change to the game's own behaviour: a liquid cell handed to the game as a falling drop
  now keeps what a neighbour poured into it earlier in the same sweep. The game's library
  deleted that liquid. The `FlowKeepInflow` tunable set to 0 restores the game's arithmetic.
- Liquid depth pressure (hydrostatics): liquid is incompressible, a column presses on what is
  under it, connected bodies level out, and a siphon flows and breaks at the height water can
  actually be lifted. Off unless a mod switches it on (`HydrostaticsEnabled`); ten more tunables
  shape it. `SIM_ExtCopyHydroPressure` and `SIM_ExtHydroProbe` read it.
- Several diseases per cell (`kSetMultiDiseasePolicy`): up to eight diseases share a cell
  instead of the strongest destroying the rest. The published disease fields still report the
  dominant one, so nothing that reads them changes. `SIM_ExtReadCellDiseases` reads every slot.
- Odour (`sim.odour`) and airborne particulate (`sim.particulate`, settling into
  `sim.deposit`): amounts that ride the gas. Odour fades at a rate its owner sets
  (`kSetPayloadDecay`); particulate is conserved and settles onto surfaces
  (`kSetGasPayloadSettle`).
- Gas mixtures: steam and other vapours condense once their partial pressure passes
  saturation and fall as liquid; a promoted room conducts heat with its walls and its pond; a
  slow stir evens out a hot spot that pressure alone would leave standing; and
  `kModifyMixtureCellEnergy` puts heat into, or takes it out of, a cell the mixture holds.
  Heat a cell cannot take is passed to its gas neighbours or held for its next payment, never
  deleted. `kPromoteRoomAbsorb` promotes a room and takes its air in with it.
  `SIM_GasTemperature` reads a mixture cell's temperature.
- Combustion support: the simulation scans for cells where a fuel gas meets enough oxidiser
  above its ignition temperature and reports them on the `sim.autoignition` event stream. Which
  elements are fuels and oxidisers is up to a mod.
- `GasThermalModel`: an optional gas-flow law driven by ideal-gas pressure instead of mass. Off
  by default.
- Save format versions 20 (the extra disease slots) and 21 (held heat), written only by a world
  that needs them; see [SAVE-FORMAT](docs/SAVE-FORMAT.md). The
  [extension points](docs/EXTENSION-POINTS.md) table lists the five new messages.
- New offline suites in `driver/`: `hydrotest`, `ignitiontest`, `stepflowtest`, `thermalgas`
  and `drainflake`.

## 0.1.0-alpha.1.1 (2026-10-04)

A fix release for this repository only; the other SDK repositories stay at 0.1.0-alpha.1.
Supported game build: 744825.

- A dug tile could stay in place until the world was reloaded. When a cell was dug the
  simulation emptied it but left it holding element index 0, which is a solid. A cell's solidity
  is read from its element with no mass test, so the emptied cell still counted as solid: the
  game was never told the cell had opened, the tile kept being drawn, and the dig was sent again
  every frame until the world was reloaded. The ore was always handed back in full, so no mass
  was lost; only the cell's state was wrong. The emptied cell now holds vacuum and is announced
  open on the next frame, as the game's own library does. The offline `dig` scenario now checks
  both the element and the announcement.

## 0.1.0-alpha.1 (2026-10-01)

First public release. Supported game build: 744825.

- A replacement `SimDLL.dll` that accepts every message the game sends to its own library and
  publishes the same data back. With no mod using the extensions it aims to behave like the
  game's own library; `diffsim` compares the two scenario by scenario.
- The simulation frame runs on a worker thread of its own, overlapped with the game's managed
  code and rendering, as the game's own library does.
- An extension surface for mods, declared in `abi/`: per-cell gas mixtures, registries for
  extra per-cell properties and per-element attributes, per-frame event streams, phase change
  inside conduit runs, a grid raycast, and mass and energy ledgers. Nothing changes until a mod
  asks for it.
- Gas-mixture temperatures blend by heat capacity (mass × specific heat). Injecting a gas with
  `kInjectGasSpecies`, and a `MassEmission` into a room the gas-mixture layer has taken over
  ([promoted](docs/GAS-MIXTURES.md#ownership-which-engine-simulates-a-cell)), both land at a
  temperature that neither makes nor loses energy. Only a mod that uses gas mixtures promotes a
  room, so the game alone never reaches the second path.
- Checkpoint messages that restore the run state a save cannot carry: the random stream, the
  scheduling counters, the unstable-solid countdowns, the disease-growth remainders, the
  component registries, per-cell extension properties, the radiation field and the visibility
  mask. A restore can skip the load-time state transition (`kSetLoadIsRestore`), so a replayed
  run resumes identically. The same world always produces the same checkpoint bytes.
- Every fixed number the simulation runs on is in one table, `sim/tunables.def`, with the
  game's own values as defaults. A mod can read and set each one while the game runs.
- `CellEnergyCarry`, a tunable for the rounding of `ModifyCellEnergy`. The game writes each
  payment as one float temperature step, so a payment that is small against the cell's heat
  capacity lands too much or too little by the same amount every time. With the row on, each
  cell keeps the remainder and adds it to its next payment; a payment cut short by the overheat
  ceiling or the temperature clamp is still refused. It is off by default, and off is the
  game's own arithmetic, bit for bit. [Energy ledger](docs/LEDGERS.md) field 40 reports the
  energy the carries hold.
- `SIM_Version()` reports the library's version, so a mod or a bug report can tell which
  library ran.
- The game's in-library event profiler, KProfiler, with the game's capture format and HTTP
  control routes on `127.0.0.1`. It also records the simulation's own kernels.
  `tools/kprofile2chrome.py` converts a capture for Chrome's trace viewer.
- The build reads the game's message layouts from an installed copy and checks the size of
  every one, so a game update that changes a layout fails the build.
- Offline tools in `driver/` that run the library with no game process (`gastest`, `diffsim`,
  `vftest`, `bench` and others), and a passthrough library in `shim/` that records the game's
  messages into a test corpus.
- A Windows installer: it refuses unlisted game builds, verifies the package, keeps a checked
  backup of the game's own library, and restores it on uninstall.
- `sim\build.ps1` builds the library on Windows in PowerShell, without WSL or bash. Releases
  are built with `sim/build.sh`; a Windows build is a development build (see the README).
