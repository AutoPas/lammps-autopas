# This is a fork of LAMMPS extended by AutoPas

The AUTOPAS package computes short-range pair interactions with
[AutoPas](https://github.com/AutoPas/AutoPas), a node-level auto-tuning library for particle
simulations. Everything else is upstream LAMMPS: see `README` for LAMMPS itself.

## How to run with AutoPas

### Compile

The package can only be built with CMake. Configuring downloads AutoPas from GitHub, so it needs
network access.

```bash
cd lammps-autopas

cmake -S cmake -B build \
    -DPKG_AUTOPAS=yes \
    -DBUILD_OMP=yes \
    -DWITH_GZIP=false \
    -DWITH_JPEG=false \
    -DWITH_PNG=false

cmake --build build
```

- `-DAUTOPAS_TAG=<tag or commit>` selects the AutoPas version (default `v2.0.0`).
- `-DGIT_SUBMODULES_SSH=yes` clones AutoPas over ssh.
- The package needs C++17, LAMMPS's default, so it cannot be combined with KOKKOS, which needs
  C++20.

### Run

AutoPas mode needs both `-autopas on` and `-sf autopas`. Every argument after `-autopas on` that
does not start with `-` configures AutoPas. The examples are in `examples/PACKAGES/autopas`.

Examples:
```bash
cd examples/PACKAGES/autopas/accelerate

lmp -i in.lj -autopas on log debug -sf autopas -v t 1000 -v x 128 -v y 128 -v z 128
```
or

```bash
lmp -i in.lj -autopas on notune t vlc_sliced_balanced c VerletListsCells d AoS n disabled estimator none -sf autopas -v t 1000 -v x 128 -v y 128 -v z 128
```
