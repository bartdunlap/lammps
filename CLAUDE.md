# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What is LAMMPS?

Large-scale Atomic/Molecular Massively Parallel Simulator — a classical molecular dynamics code. ~4,000 C++ files, 98 optional packages, GPL v2. Primary languages: C++17 (core), C, Fortran, Python (interfaces).

## Build Commands

**CMake source directory is `cmake/`, NOT the repo root.** Use `-S cmake`.

```bash
# Minimal build
mkdir build && cmake -S cmake -B build -C cmake/presets/basic.cmake && cmake --build build -j4

# Development build (matches CI)
cmake -S cmake -B build \
  -C cmake/presets/gcc.cmake \
  -C cmake/presets/most.cmake \
  -D ENABLE_TESTING=on \
  -D DOWNLOAD_POTENTIALS=off \
  -G Ninja
cmake --build build

# Enable specific packages
cmake -S cmake -B build -C cmake/presets/basic.cmake -D PKG_MOLECULE=on

# Traditional make (legacy, subset of packages)
cd src && make serial   # or: make mpi
```

Executable: `build/lmp` (CMake) or `src/lmp_serial` / `src/lmp_mpi` (Make).


## macOS Build Notes                                                        
                             
The Mesa SDK (`/Applications/mesasdk/bin/g++`) may be on PATH and causes header
conflicts with the macOS SDK. Always specify the system compiler explicitly:
                                          
```bash                               
cmake -S cmake -B build \                                                                                               
  -D CMAKE_CXX_COMPILER=/usr/bin/clang++ \
  -D CMAKE_C_COMPILER=/usr/bin/clang \                                                                                  
```

## Testing

```bash
# Unit tests (requires -D ENABLE_TESTING=on at configure time)
cd build && ctest -V
cd build && ctest -V -R <test_name>   # single test

# Regression tests (need Python env with numpy, pyyaml, junit_xml)
python3 tools/regression-tests/run_tests.py \
  --lmp-bin=build/lmp \
  --config-file=tools/regression-tests/config_quick.yaml \
  --examples-top-level=examples
```

See CLAUDE.local.md for the virtual environment.

## Style Checks (run before committing)

```bash
cd src && make check              # all checks
cd src && make fix-whitespace     # auto-fix formatting
cd src && make fix-permissions    # auto-fix file permissions
```

## Architecture

**Entry point:** `src/main.cpp` creates a `LAMMPS` object (`src/lammps.cpp`) which owns core managers: `Atom`, `Domain`, `Force`, `Modify`, `Neighbor`, `Comm`, `Update`, `Output`, `Group`, `Input`.

**Style registration pattern:** Each style header has a dual-purpose structure:
```cpp
#ifdef PAIR_CLASS
// clang-format off
PairStyle(lj/cut, PairLJCut);
// clang-format on
#else
// ... normal class definition ...
#endif
```
When `PAIR_CLASS` is defined, it registers the style name→class mapping. Same pattern for `FIX_CLASS`, `COMPUTE_CLASS`, `BOND_CLASS`, `DUMP_CLASS`, `REGION_CLASS`, etc.

**Packages** live in `src/[PACKAGE_NAME]/` directories (e.g., `src/MANYBODY/`, `src/KSPACE/`, `src/KOKKOS/`). Each contains style implementations that extend the base classes in `src/`.

## Code Style Rules

- **ASCII only** in all source files — no Unicode (causes CI failures)
- **No VLAs** (variable-length arrays) — checked by CI
- **No alternative tokens** for logical operators: use `&&` not `and`, `||` not `or`, `!` not `not`, `^` not `xor` (MSVC compatibility)
- `.clang-format` in `src/` — LLVM-based, 100-column limit, 2-space indent, braces after functions
- `.cpp`/`.h` files must NOT be executable; `.sh`/`.py` files SHOULD be

## Documentation

- RST format in `doc/src/`, American English, ASCII only
- New commands: add `.. versionadded:: TBD` directive
- Modified commands: add `.. versionchanged:: TBD` directive
- Validate: `cd doc && make html` (must produce no warnings)
- Spelling: `cd doc && make spelling` (add exceptions to `doc/utils/sphinx-config/false-positives.txt`)

## Key Conventions

- PRs target `develop` branch (not `master` or `release`)
- New files in package dirs must be added to `src/.gitignore`
- Renamed/removed package files must be added to `src/Purge.list`
- Switching Make↔CMake: run `make -C src purge` before CMake, or `make -C src clean-all` before Make
- Out-of-source builds only — never build in `src/` or repo root
- `DOWNLOAD_POTENTIALS=off` recommended to avoid network dependencies
