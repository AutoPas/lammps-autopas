---
paths:
  - "src/AUTOPAS/**"
  - "src/accelerator_autopas.h"
  - "cmake/Modules/Packages/AUTOPAS.cmake"
  - "cmake/Modules/AutoPasFmtPatch.cmake"
  - "examples/PACKAGES/autopas/**"
  - "cmake/CMakeLists.txt"
  - "src/lammps.cpp"
  - "src/lammps.h"
  - "src/suffix.h"
  - "src/timer.h"
  - "src/finish.cpp"
  - "src/domain.h"
  - "src/neighbor.h"
  - "src/output.h"
  - "src/fix_indent.h"
---

Working on the AUTOPAS package or its hooks in core LAMMPS: read
`.github/instructions/autopas.instructions.md` now (build, fmt/spdlog workaround, testing
against plain LAMMPS, where particle data lives, design constraints).
