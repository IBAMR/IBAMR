## ---------------------------------------------------------------------
##
## Copyright (c) 2025 - 2026 by the IBAMR developers
## All rights reserved.
##
## This file is part of IBAMR.
##
## IBAMR is free software and is distributed under the 3-clause BSD
## license. The full text of the license can be found in the file
## COPYRIGHT at the top level directory of IBAMR.
##
## ---------------------------------------------------------------------

FIND_PACKAGE(Doxygen)
IF(NOT DOXYGEN_FOUND)
  MESSAGE(FATAL_ERROR
    "Could not find doxygen which is required for building the documentation"
    )
ELSE()
  MESSAGE(STATUS "Using doxygen version ${DOXYGEN_VERSION}")
ENDIF()

#
# Use a custom layout file to disable the 'Related Pages' tab
#
CONFIGURE_FILE(
  ${CMAKE_CURRENT_SOURCE_DIR}/DoxygenLayout.xml.in
  ${CMAKE_CURRENT_BINARY_DIR}/DoxygenLayout.xml
  )

#
# MathJax 4 draws the Unicode letters of formula-macros.tex with its own fonts;
# MathJax 2 takes them from the reader's system fonts. Doxygen supports MathJax 4
# from version 1.15.
#
IF(NOT (${DOXYGEN_VERSION} VERSION_LESS 1.15))
  SET(IBAMR_DOXYGEN_MATHJAX_VERSION "MATHJAX_VERSION        = MathJax_4")
  SET(IBAMR_DOXYGEN_MATHJAX_EXTENSIONS "ams")
ELSE()
  SET(IBAMR_DOXYGEN_MATHJAX_VERSION "")
  SET(IBAMR_DOXYGEN_MATHJAX_EXTENSIONS "TeX/AMSmath TeX/AMSsymbols TeX/unicode")
ENDIF()

#
# Doxygen configuration file:
#
CONFIGURE_FILE(
  ${CMAKE_CURRENT_SOURCE_DIR}/options.dox.in
  ${CMAKE_CURRENT_BINARY_DIR}/options.dox
  )

#
# Pre-process the Markdown files to get something Doxygen understands
#
FILE(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated-headers")
SET(_generated_headers "")
MACRO(IBAMR_CONVERT_MD_TO_H _md_file _h_file _groupname _grouptitle _brieftext)
  SET(_outfile "${CMAKE_CURRENT_BINARY_DIR}/generated-headers/${_h_file}")
  ADD_CUSTOM_COMMAND(
    DEPENDS
      ${CMAKE_SOURCE_DIR}/doc/${_md_file}
      ${CMAKE_SOURCE_DIR}/doc/doxygen/scripts/filter.pl
    OUTPUT ${_outfile}
    COMMAND
      echo "/\*\* @defgroup ${_groupname} ${_grouptitle}" > ${_outfile} &&
      echo "@brief ${_brieftext}" >> ${_outfile}                        &&
      cat ${CMAKE_SOURCE_DIR}/doc/${_md_file} >> ${_outfile}            &&
      echo "\*/" >> ${_outfile}
    VERBATIM
  )
  LIST(APPEND _generated_headers
    ${CMAKE_CURRENT_BINARY_DIR}/generated-headers/${_h_file})
ENDMACRO()

IBAMR_CONVERT_MD_TO_H(ci.md ci.h
  "ci"
  "Continuous Integration"
  "Description of IBAMR's Continuous Integration (CI) infrastructure.")

IBAMR_CONVERT_MD_TO_H(cmake.md cmake.h
  "cmake"
  "Build System"
  "Description of IBAMR's build system.")

IBAMR_CONVERT_MD_TO_H(mpi.md mpi.h
  "mpi"
  "Using IBAMR with MPI"
  "How to use IBAMR with MPI and job systems.")

IBAMR_CONVERT_MD_TO_H(git.md git.h
  "git"
  "Introduction to using git"
  "How IBAMR uses git for developing new features.")

IBAMR_CONVERT_MD_TO_H(glossary.md glossary.h
  "glossary"
  "Glossary"
  "Definitions of the terms used in IBAMR's documentation, comments, error messages, changelog entries, and pull requests.")

IBAMR_CONVERT_MD_TO_H(input-and-restart-databases.md input-and-restart-databases.h
  "databases"
  "Input and Restart Databases"
  "How IBAMR uses databases for setting up objects.")

IBAMR_CONVERT_MD_TO_H(testrunner.md testrunner.h
  "tests"
  "Test Runner"
  "Description of IBAMR's test runner, attest.")

IBAMR_CONVERT_MD_TO_H(visualization.md visualization.h
  "visualization"
  "Visualizing IBAMR output"
  "How to view IBAMR's output with VisIt or ParaView.")

#
# Rather than list all headers use GLOB
#
FILE(GLOB _doxygen_dependencies
  "${SAMRAI_ROOT}/include/*.h"
  "${CMAKE_SOURCE_DIR}/include/ibamr/*.h"
  "${CMAKE_SOURCE_DIR}/ibtk/include/ibtk/*.h"
)

LIST(APPEND _doxygen_dependencies ${CMAKE_CURRENT_SOURCE_DIR}/main.md)
LIST(APPEND _doxygen_dependencies ${_generated_headers})

SET(_doxygen_input
  ${SAMRAI_ROOT}/include
  ${CMAKE_SOURCE_DIR}/include/ibamr
  ${CMAKE_SOURCE_DIR}/ibtk/include/ibtk

  ${CMAKE_BINARY_DIR}/ibtk/include/ibtk/config.h

  ${CMAKE_CURRENT_SOURCE_DIR}/main.md

  ${CMAKE_CURRENT_BINARY_DIR}/generated-headers
  )

MACRO(TO_STRING _variable)
  SET(${_variable} "")
  FOREACH(_var  ${ARGN})
    SET(${_variable} "${${_variable}} ${_var}")
  ENDFOREACH()
  STRING(STRIP "${${_variable}}" ${_variable})
ENDMACRO()

TO_STRING(_doxygen_input_string ${_doxygen_input})

FILE(APPEND "${CMAKE_CURRENT_BINARY_DIR}/options.dox"
  "
  INPUT = ${_doxygen_input_string}
  "
  )

# If we use a reasonably modern doxygen version, make sure it is run in parallel
IF(NOT (${DOXYGEN_VERSION} VERSION_LESS 1.9))
  FILE(APPEND "${CMAKE_CURRENT_BINARY_DIR}/options.dox" "
#---------------------------------------------------------------------------
# Configuration options related parallelization
#---------------------------------------------------------------------------
NUM_PROC_THREADS       = 0
DOT_NUM_THREADS        = 0"
    )
  MESSAGE(STATUS "Letting doxygen run with multiple threads")
ENDIF()

#
## Run Doxygen
##
ADD_CUSTOM_COMMAND(
  OUTPUT
    ${CMAKE_BINARY_DIR}/doxygen.log
  COMMAND ${DOXYGEN_EXECUTABLE}
    ${CMAKE_CURRENT_BINARY_DIR}/options.dox
    > ${CMAKE_BINARY_DIR}/doxygen.log 2>&1 # *pssst*
    || ${CMAKE_COMMAND} -E copy ${CMAKE_BINARY_DIR}/doxygen.log ${CMAKE_BINARY_DIR}/doxygen.err
  COMMAND ${CMAKE_COMMAND} -E echo "-- Documentation is available at ${CMAKE_CURRENT_BINARY_DIR}/ibamr/index.html"
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
  DEPENDS
    ${_doxygen_dependencies}
    ${CMAKE_CURRENT_BINARY_DIR}/options.dox
    ${CMAKE_CURRENT_SOURCE_DIR}/formula-macros.tex
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/filter.pl
  COMMENT "Generating documentation via doxygen."
  VERBATIM
  )
ADD_CUSTOM_TARGET(doxygen ALL
  DEPENDS ${CMAKE_BINARY_DIR}/doxygen.log
  )
ADD_DEPENDENCIES(documentation doxygen)
