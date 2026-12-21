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
