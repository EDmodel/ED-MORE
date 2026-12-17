# SPDX-License-Identifier: Apache-2.0
#----- Every model configuration the examples ship is accepted by the config reader. ---------------#
#
# An example's config is run by a script the build never sees, so a key the reader moved or dropped
# would break the example unnoticed. Each config below is read by load_example_config (the reader
# edmore uses: every key it must know, its PFT file, its io_config) from the directory its example
# runs edmore from. No forcing, census or state file is opened, so the examples' input data is not
# needed. Every refused config is listed with the reader's message, not just the first.
#
# Not read here, because they are not what edmore takes as its config, or cannot be read without data:
#   example 02's phenology.toml, the calibration.toml files, the *_site.toml and *_census.toml files
#       are settings of Python scripts; the output_variables / io_config / pft files are read by the
#       configs below that name them (example 06's ed_config_io_region.toml is read only through a region
#       config its run script writes from example 05's ed_config_regrowth.toml and the ED_ERA5land archive)
#
# Usage: cmake -DLOADER=<load_example_config> -DSOURCE_DIR=<repo> -P check_example_configs.cmake
cmake_minimum_required(VERSION 3.20)

set(sites bci harvard tonzi toolik)
# Each entry: <directory edmore runs from, relative to the repository>|<config relative to it>
set(configs ".|examples/example03_demography/example_config_main.toml"
            "examples/example05_forest_regeneration|ed_config_regeneration.toml"
            "examples/example05_forest_regeneration/palo_verde|ed_config_inventory.toml"
            "examples/example05_forest_regeneration/palo_verde|ed_config_regrowth.toml")
foreach(site IN LISTS sites)
   set(dir examples/example04_column_biophysics/sites/${site})
   list(APPEND configs "${dir}|ed_config_eval.toml" "${dir}|calibration/ed_config_calibrated.toml")
endforeach()
# The first entry runs from the repository root: its census and PFT paths are relative to it.

set(refused "")
set(n 0)
foreach(entry IN LISTS configs)
   string(REPLACE "|" ";" parts "${entry}")
   list(GET parts 0 dir)
   list(GET parts 1 config)
   if(NOT EXISTS "${SOURCE_DIR}/${dir}/${config}")
      string(APPEND refused "\n  ${dir}/${config}: the file is not there")
      continue()
   endif()
   execute_process(COMMAND ${LOADER} ${config} WORKING_DIRECTORY ${SOURCE_DIR}/${dir}
                   RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
   math(EXPR n "${n} + 1")
   if(NOT status EQUAL 0)
      string(APPEND refused "\n  ${dir}/${config}: refused:\n${out}${err}")
   endif()
   # The output-selection file the config names is there, relative to the config's directory.
   file(STRINGS ${SOURCE_DIR}/${dir}/${config} io_line REGEX "^io_config *= *\"[^\"]+\"")
   if(io_line MATCHES "^io_config *= *\"([^\"]+)\"")
      get_filename_component(config_dir ${SOURCE_DIR}/${dir}/${config} DIRECTORY)
      if(NOT EXISTS "${config_dir}/${CMAKE_MATCH_1}" AND NOT EXISTS "${SOURCE_DIR}/${dir}/${CMAKE_MATCH_1}")
         string(APPEND refused "\n  ${dir}/${config}: its io_config file ${CMAKE_MATCH_1} is not there")
      endif()
   endif()
endforeach()

# Example 06 names its output-selection file from its run script, not from a config on disk.
if(NOT EXISTS "${SOURCE_DIR}/examples/example06_regional_run/ed_config_io_region.toml")
   string(APPEND refused "\n  examples/example06_regional_run/ed_config_io_region.toml: the file is not there")
endif()

# Every example config on disk is in the list or deliberately not one.
file(GLOB_RECURSE found RELATIVE ${SOURCE_DIR} ${SOURCE_DIR}/examples/*/ed_config_*.toml
     ${SOURCE_DIR}/examples/*/example_config_main.toml)
foreach(file IN LISTS found)
   if(file MATCHES "/ed_config_io_[^/]*\\.toml$")
      continue()   # an output-selection file, read through the config that names it
   endif()
   set(listed FALSE)
   foreach(entry IN LISTS configs)
      string(REPLACE "|" ";" parts "${entry}")
      list(GET parts 0 dir)
      list(GET parts 1 config)
      if(dir STREQUAL ".")
         set(full "${config}")
      else()
         set(full "${dir}/${config}")
      endif()
      if(file STREQUAL full)
         set(listed TRUE)
      endif()
   endforeach()
   if(NOT listed)
      string(APPEND refused "\n  ${file}: a config the test does not read; add it to check_example_configs.cmake")
   endif()
endforeach()

if(refused)
   message(FATAL_ERROR "example configs the reader refuses or the test misses:${refused}")
endif()
message(STATUS "${n} example configs read")
