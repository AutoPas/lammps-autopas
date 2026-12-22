---
applyTo: "src/AUTOPAS/**,src/accelerator_autopas.h,cmake/Modules/Packages/AUTOPAS.cmake,cmake/Modules/AutoPasFmtPatch.cmake,examples/PACKAGES/autopas/**,cmake/CMakeLists.txt,src/lammps.cpp,src/lammps.h,src/suffix.h,src/timer.h,src/finish.cpp,src/domain.h,src/neighbor.h,src/output.h,src/fix_indent.h"
---

# AUTOPAS Package (this fork only)

This repository is a fork of LAMMPS that adds the AUTOPAS package.  The package computes
short-range pair interactions with the AutoPas node-level auto-tuning library
(https://github.com/AutoPas/AutoPas).  Nearly all fork-specific code is in `src/AUTOPAS/`.
Everything else is upstream LAMMPS, apart from the hooks listed under "Activation", and the
other LAMMPS instructions apply to it.

## Build

- CMake only: the package has no `Install.sh`, so the legacy make build cannot build it.
  ```bash
  cmake -S cmake -B build -D PKG_AUTOPAS=on -D BUILD_OMP=on
  cmake --build build -j 8
  ```
- `PKG_AUTOPAS` is off by default (it is one of the `SUFFIX_PACKAGES` in
  `cmake/CMakeLists.txt`).
- Configuring downloads AutoPas (git, `FetchContent`) and spdlog (tarball), so it needs
  network access.  `-D AUTOPAS_TAG=<tag or commit>` selects the AutoPas version (default
  `v2.0.0`); `-D GIT_SUBMODULES_SSH=on` clones over ssh.  AutoPas's `AUTOPAS_OPENMP` follows
  `BUILD_OMP`, and AutoPas adds `-march=native` to the `lammps` target.
- C++17 only: `AUTOPAS.cmake` stops with an error if `CMAKE_CXX_STANDARD` is 20 or more,
  which includes every KOKKOS build.
- fmt and spdlog: AutoPas v2 includes spdlog, and so fmt, in its public headers, and every
  package file also includes LAMMPS's fmt.  To leave only one fmt in the build:
  - `AUTOPAS.cmake` points the `fmt::fmt` target at a copy of LAMMPS's `src/fmt`;
  - it declares spdlog 1.17.0 with `SPDLOG_FMT_EXTERNAL` before AutoPas, so AutoPas builds
    that spdlog instead of its own (the first `FetchContent` declaration of a name wins);
  - `cmake/Modules/AutoPasFmtPatch.cmake` patches five AutoPas v2.0.0 headers at fetch time
    so that fmt 10 can format AutoPas's option and enum types.
  This is temporary.  It goes away once AutoPas keeps spdlog and fmt out of its public
  headers (planned for AutoPas v3); the fork then switches to C++20.
- Style registries (`styles/style_*.cpp`) are generated at configure time: re-run `cmake`
  after adding a style file.

## Testing

There are no unit tests for the package.  Check a change by running an input with AutoPas and
comparing it with a plain LAMMPS run of the same input (thermo output, energies).

- The inputs are in `examples/PACKAGES/autopas/`: `accelerate/in.lj` (`-v x/y/z` scale the
  box, `-v t` sets the number of steps), `crack/in.crack` and `obstacle/in.obstacle`.  Any
  AutoPas input needs `atom_modify map yes sort 0 0`.
  ```bash
  lmp -in in.lj -autopas on notune t lc_c08 c LinkedCells d AoS n disabled -sf autopas -v t 1000
  ```
- For a plain reference of `in.lj`, change `neigh_modify` to `delay 0 every 1 check no`.
  With the input's `every 20 check no`, plain LAMMPS misses some pairs and its results drift
  away.  With that change, the fixed LinkedCells configuration above matches plain LAMMPS to
  roundoff.
- When comparing with tuning on, restrict it to LinkedCells (`c LinkedCells`): AutoPas v2.0.0
  has bugs in other containers that were fixed after that release.
- `crack` and `obstacle` are 2d systems run as thin 3d slabs with `fix enforce2d`, because
  AutoPas is 3d only.  Current LAMMPS refuses `fix enforce2d` in a 3d simulation (only
  `enforce2d/autopas` skips that check).  For a plain reference, replace it with
  `fix setforce NULL NULL 0.0` and add `velocity all set NULL NULL 0.0` before `run`.

## Runtime flags

AutoPas mode needs both flags:

- `-autopas on [args...]` creates `AutoPasLMP`.  Every following argument that does not start
  with `-` is passed to it.
- `-sf autopas` makes LAMMPS pick the `/autopas` variants of styles.

The AutoPas arguments are parsed in the `AutoPasLMP` constructor (`src/AUTOPAS/autopas.cpp`):

| Argument | Sets |
|---|---|
| `log <level>` | Log level |
| `t` or `traversals` | Allowed traversals |
| `c` or `containers` | Allowed containers |
| `d` or `data` | Allowed data layouts |
| `n` or `newton` | Allowed Newton3 options |
| `i` or `interval` | Tuning interval |
| `s` or `strategies` | Tuning strategies |
| `f` or `rule_file` | Rule file |
| `selector` | Selector strategy |
| `vc_size` | Verlet cluster size |
| `samples` | Number of samples |
| `evidence` | Max evidence |
| `pred_ror`, `pred_mtpwt` | Predictive-tuning parameters |
| `bayesian_af` | Bayesian acquisition function |
| `csf` | Cell size factors |
| `estimator` | Load estimators |
| `notune` | Turns tuning off |

AutoPas's own `parseOptions` parses the values and accepts close matches, but rejects
ambiguous names (use `vlc_sliced_balanced`, not `balanced-sliced-verlet`).  With `notune`,
traversal, container, data layout, Newton3 and cell size factor must each have exactly one
value.

## Architecture

### Activation

Two separate mechanisms turn AutoPas on:

1. **Core class swap (`-autopas on`).** `LAMMPS::create()` in `src/lammps.cpp` builds
   `CommAutoPas`, `NeighborAutoPas`, `DomainAutoPas`, `AtomAutoPas`, atom style
   `atomic/autopas` and `OutputAutoPas` instead of the stock classes.  Kokkos is checked
   first, so `-k on` wins.  Without the package, `src/accelerator_autopas.h` supplies dummy
   classes guarded by `LMP_AUTOPAS`.  The other hooks in core files, which must survive every
   merge from upstream:
   - `lammps.h`: the `autopas`, `atomAP` and `memoryAP` members;
   - `suffix.h`: `Suffix::AUTOPAS` (`1 << 5`);
   - `timer.h` and `finish.cpp`: `Timer::AUTOPAS` and its line in the timing summary;
   - `virtual` on `Domain::image_check`, `box_too_small_check` and both `closest_image`,
     on `Neighbor::decide`, and on `Output::setup`, `write`, `write_dump`, `write_restart`;
   - `protected` instead of `private` in `fix_indent.h`;
   - `cmake/CMakeLists.txt`: `AUTOPAS` in `SUFFIX_PACKAGES` and in the `PKG_WITH_INCL` loop.
2. **Style suffix (`-sf autopas`).** These styles exist: pair `lj/cut`; fixes `nve`,
   `addforce`, `aveforce`, `setforce`, `enforce2d`, `indent`, `temp/rescale`; compute `temp`;
   run style `verlet`.  A command without an `/autopas` variant falls back to the stock
   style, which reads `atom->x/v/f` (see below) and so does not work with AutoPas.

### Where particle data lives

This is the main invariant to respect when editing.

- `PairLJCutAutoPas::init_style()` calls `AutoPasLMP::init_autopas()`, which builds the
  AutoPas container and calls `move_into()`.
- `move_into()` copies all local atoms into AutoPas and then deliberately destroys
  `atom->x`, `atom->v` and `atom->f`, so code that still uses them crashes instead of
  silently using stale data.
- From then on, position, velocity and force exist only on the AutoPas particles
  (`MoleculeLJLammps` in `autopas_particle.h`).  Each particle stores its LAMMPS local index
  (`getLocalID()`).  All other per-atom data (`type`, `mask`, `tag`, ...) stays in the LAMMPS
  arrays and is looked up by that index.
- `copy_back()` and `move_back()` write the data back to the LAMMPS arrays.
- AutoPas-aware code checks `lmp->autopas->is_initialized()` and falls back to the base class
  when it is false (for example `DomainAutoPas::pbc()`).

Per-particle work uses the AutoPas iterators inside an OpenMP parallel region.  The iterators
split the particles among the threads, so there is no `omp for`:

```cpp
#pragma omp parallel default(none) shared(...)
for (auto iter = lmp->autopas->iterate<autopas::IteratorBehavior::owned>(); iter.isValid(); ++iter) {
  ...
}
```

Use `owned` for local atoms, `halo` for ghosts and `ownedOrHalo` for both.
`iterate_auto(first, last)` picks one from a LAMMPS index range, and `particles_by_slab()`
returns region iterators for the borders communication.

`particle_by_index(i)` finds the particle of LAMMPS local index `i` through an index
structure (`_index_vector`) that maps each local index to a pointer into AutoPas's storage.
It is rebuilt lazily after any change (adding a particle, `update_autopas()`), because AutoPas
may move particles in memory.  Never keep the returned pointer.

### Timestep flow

- **Neighbor.** `NeighborAutoPas::decide()` calls `AutoPasLMP::update_autopas()`, which calls
  AutoPas's `updateContainer()`, and returns 1 on every step.  `updateContainer()` turns all
  halo particles into dummies and removes the owned particles that left the box, so atoms
  must be exchanged and all ghosts re-sent on every step.  AutoPas still rebuilds its own
  neighbor lists only every `max(neigh_modify every, delay)` steps.  The removed particles
  wait in `_leavingParticles` for `DomainAutoPas::pbc()` and `CommAutoPas::exchange()`.
  `NeighborAutoPas::build()` returns early, so LAMMPS never builds its neighbor lists.
- **Comm.** `CommAutoPas` (a `CommBrick` subclass) packs and unpacks through
  `AtomVecAutopas`, which works on AutoPas particles.
- **Force.** `PairLJCutAutoPas::compute()` builds `AutoPasLMP::PairFunctorType`, calls
  `iterate_pairwise()`, and copies back the virial and the potential energy.  The functor is
  `LJFunctorLammpsAVX` (`autopas_lj_functor_avx.h`); `autopas_lj_functor.h` is a variant
  without AVX.  Both are adapted copies of AutoPas's LJ functor.

### Design constraints

These are deliberate, not bugs to fix in passing:

- LJ mixing is off: only `epsilon[1][1]` and `sigma[1][1]` are used, with a warning for more
  than one type.
- Interactions can only be excluded by type (`get_interaction_map()`); group and molecule
  exclusions stop with an error.
- `init_autopas()` forces `newton`, `newton_pair` and `newton_bond` off.  AutoPas functors do
  not exchange forces with ghosts.
- AutoPas needs atom IDs and a global atom map.
- Shrink-wrapped boundaries: `DomainAutoPas::reset_box()` pads the box by 1% of its length
  (`get_box_grow_factor()`, against LAMMPS's 0.01%) and never shrinks it.  Each change of the
  box moves all particles out of AutoPas, re-creates AutoPas and moves them back in.
- AutoPas requires every side of a rank's box to be at least the interaction length (cutoff
  plus skin).

### Adding an `/autopas` style

`RegisterStylesExt(... autopas ...)` in `AUTOPAS.cmake` picks up a file only if it is named
`<base>_autopas.h` / `.cpp` and `<base>.h` is a style header of core LAMMPS or of an enabled
package.  Sources that are not styles (`autopas.cpp`, `comm_autopas.cpp`, ...) are listed in
`AUTOPAS_SOURCES` in that file by hand.  Set `suffix_flag |= Suffix::AUTOPAS` in the
constructor, as `PairLJCutAutoPas` does.

## Updating

- **LAMMPS.** The fork's history is joined with upstream's, so a new release is merged with
  `git merge <stable tag>`.  Take upstream's version of conflicting core files and re-apply
  the hooks listed under "Activation".  The merge commit must build with the package off.
- **AutoPas.** Change `AUTOPAS_TAG`.  The package follows the AutoPas API closely, so a new
  version usually means changes to `autopas.{h,cpp}` and both functor headers.  Each patch in
  `AutoPasFmtPatch.cmake` is skipped if its search text is missing, so check that they still
  apply, or remove them.
