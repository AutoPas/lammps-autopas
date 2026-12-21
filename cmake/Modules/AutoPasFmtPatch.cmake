# Patch for the AutoPas sources, run by Packages/AUTOPAS.cmake as PATCH_COMMAND.
#
# The AUTOPAS package builds spdlog with LAMMPS's own fmt library (fmt 10,
# SPDLOG_FMT_EXTERNAL), see Packages/AUTOPAS.cmake. AutoPas v2.0.0 was written
# for spdlog's bundled fmt 8 and needs two changes for that:
#
# 1. Logger.h and FLOPLogger.h include spdlog's bundled fmt directly through
#    <spdlog/fmt/bundled/ranges.h>. That copy has the same include guards and
#    namespace as LAMMPS's fmt, so it must not be used. spdlog's wrapper header
#    <spdlog/fmt/ranges.h> includes the fmt that spdlog was configured with.
# 2. fmt 9 and later no longer format types through operator<<, so log messages
#    with option values do not compile. Option.h gets the format_as() function
#    that AutoPas added for the same reason after v2.0.0 (copied unchanged).
# 3. For the same reason, OwnershipState.h gets AutoPas's later format_as() for
#    OwnershipState (copied unchanged).
# 4. fmt 10 no longer formats enums implicitly as integers. Two error messages
#    format a CellType (StaticCellSelector.h) and a BuildVerletListType
#    (VerletLists.h); they get a static_cast<int>. AutoPas has no counterpart
#    for these: it later removed StaticCellSelector.h, and its newer fmt still
#    accepts the unscoped BuildVerletListType.
#
# Each change is applied only if the file still has the original text, so the
# script does nothing for AutoPas versions that already contain the changes.
# Remove this script, and its use in Packages/AUTOPAS.cmake, once AutoPas keeps
# spdlog and fmt out of its public headers.
#
# Usage: cmake -D SOURCE_DIR=<AutoPas source dir> -P AutoPasFmtPatch.cmake

function(autopas_patch_file file search replace)
  set(_path "${SOURCE_DIR}/${file}")
  if(NOT EXISTS "${_path}")
    return()
  endif()
  file(READ "${_path}" _content)
  string(FIND "${_content}" "${search}" _pos)
  if(_pos EQUAL -1)
    return()
  endif()
  string(REPLACE "${search}" "${replace}" _content "${_content}")
  file(WRITE "${_path}" "${_content}")
  message(STATUS "Patched ${file} for LAMMPS's fmt")
endfunction()

foreach(_file src/autopas/utils/logging/Logger.h src/autopas/utils/logging/FLOPLogger.h)
  autopas_patch_file(${_file} "<spdlog/fmt/bundled/ranges.h>" "<spdlog/fmt/ranges.h>")
endforeach()

file(READ "${SOURCE_DIR}/src/autopas/options/Option.h" _option_h)
string(FIND "${_option_h}" "format_as" _has_format_as)
if(_has_format_as EQUAL -1)
  autopas_patch_file(src/autopas/options/Option.h
    "};\n}  // namespace options\n"
    "};\n\n/**\n * Function required for modern fmt/spdlog integration (fmt v9+).\n * @tparam actualOption_T The Option type (Curiously recurring template pattern.)\n * @param opt\n * @return string representation\n */\ntemplate <typename actualOption_T>\ninline std::string format_as(const Option<actualOption_T> &opt) {\n  return opt.to_string();\n}\n\n}  // namespace options\n")
endif()

file(READ "${SOURCE_DIR}/src/autopas/particles/OwnershipState.h" _ownership_state_h)
string(FIND "${_ownership_state_h}" "format_as" _has_format_as)
if(_has_format_as EQUAL -1)
  autopas_patch_file(src/autopas/particles/OwnershipState.h
    "/**\n * Insertion operator for OwnershipState."
    "/**\n * This function is needed to pass an ownership state to spdlog/fmt.\n * @param state the OwnershipState to format\n * @return string representation of the ownership state\n */\ninline std::string format_as(const OwnershipState &state) {\n  switch (state) {\n    case OwnershipState::dummy:\n      return \"dummy\";\n    case OwnershipState::owned:\n      return \"owned\";\n    case OwnershipState::halo:\n      return \"halo\";\n    default:\n      return \"unknown state: 0b\" + std::bitset<4>(static_cast<int64_t>(state)).to_string();\n  }\n}\n\n/**\n * Insertion operator for OwnershipState.")
endif()

autopas_patch_file(src/autopas/utils/StaticCellSelector.h
  "\"CelltypeEnum: {}\",\n      cellType);"
  "\"CelltypeEnum: {}\",\n      static_cast<int>(cellType));")
autopas_patch_file(src/autopas/containers/verletListsCellBased/verletLists/VerletLists.h
  "unsupported BuildVerletListType: {}\",\n                                         _buildVerletListType);"
  "unsupported BuildVerletListType: {}\",\n                                         static_cast<int>(_buildVerletListType));")
