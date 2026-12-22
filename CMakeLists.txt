#--------------------------------------------------------------------
# List of available command-line options:
#   -DDEBUG_MODE:BOOL=<ON or OFF>
#   -DLOCAL_INSTALL_ALL:BOOL=<ON or OFF>
#   -DCMAKE_INSTALL_PREFIX:PATH=<HEPfit installation directory>
#   -DNOMCMC:BOOL=<ON or OFF>
#   -DBOOST_INCLUDE_DIR:PATH=<include path>/boost/
#   -DRGESOLVER_CONFIG_DIR:PATH=<rgesolver-config directory>
#   -DGSL_CONFIG_DIR:PATH=<gsl-config directory>
#   -DROOT_CONFIG_DIR:PATH=<root-config directory>
#   -DMPICXX:BOOL=<ON or OFF>
#   -DMPIBAT:BOOL=<ON or OFF>
#   -DBAT_INSTALL:BOOL=<ON or OFF>
#   -DBAT_INSTALL_DIR:PATH=<BAT installation directory>
#   -DLOOPTOOLS:BOOL=<ON or OFF>
#   -DLOOPTOOLS_DIR:PATH=<LoopTools directory>
#   -DINTEL_FORTRAN:BOOL=<ON or OFF>
#--------------------------------------------------------------------
cmake_minimum_required(VERSION 3.10)
if (CMAKE_VERSION VERSION_GREATER_EQUAL "3.24.0")
  cmake_policy(SET CMP0135 NEW)
endif()

if(DEBUG_MODE)
  set(CMAKE_VERBOSE_MAKEFILE ON)
endif(DEBUG_MODE)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

project(HEPfit)

# default boolean flags
option(DEBUG_MODE "Debug mode" OFF)
option(LOCAL_INSTALL_ALL "Local installation" OFF)
option(NOMCMC "No MCMC mode" OFF)
option(MPICXX "Use MPI" OFF)
option(MPIBAT "Use MPI BAT" OFF)
option(BAT_INSTALL "Download and install BAT" ON)
option(LOOPTOOLS "Use LoopTools library" OFF)
option(INTEL_FORTRAN "Use ifort libraries" OFF)

# Local installation option
if(LOCAL_INSTALL_ALL)
  set(CMAKE_INSTALL_PREFIX ${CMAKE_CURRENT_BINARY_DIR}/HEPfit
      CACHE PATH "HEPfit installation directory" FORCE)
  set(BAT_INSTALL_DIR ${CMAKE_CURRENT_BINARY_DIR}/BAT
      CACHE PATH "BAT installation directory" FORCE)
  #set(MPIBAT ON CACHE BOOL "Use MPI BAT" FORCE)
  # set(BAT_INSTALL ON CACHE BOOL "Download and install BAT" FORCE)
endif()

# MPIBAT forces use of MPI
if(MPIBAT)
  set(MPICXX ON CACHE BOOL "Use MPI" FORCE)
endif()

# HEPfit installation path
if(NOT IS_ABSOLUTE ${CMAKE_INSTALL_PREFIX})
   set(CMAKE_INSTALL_PREFIX ${CMAKE_CURRENT_BINARY_DIR}/${CMAKE_INSTALL_PREFIX}
       CACHE PATH "HEPfit installation directory" FORCE)
endif()
string(REGEX REPLACE "^~" "$ENV{HOME}" TMP_DIR ${CMAKE_INSTALL_PREFIX})
set(CMAKE_INSTALL_PREFIX ${TMP_DIR} CACHE PATH "HEPfit installation directory" FORCE)
unset(TMP_DIR)

# BAT installation path
if(BAT_INSTALL_DIR)
  set(BAT_INSTALL_DIR ${BAT_INSTALL_DIR} 
      CACHE PATH "BAT installation directory" FORCE)
#else()
 # set(BAT_INSTALL_DIR /usr/local 
  #    CACHE PATH "BAT installation directory")
endif()
if(NOT IS_ABSOLUTE ${BAT_INSTALL_DIR})
   set(BAT_INSTALL_DIR ${CMAKE_CURRENT_BINARY_DIR}/${BAT_INSTALL_DIR}
       CACHE PATH "BAT installation directory" FORCE)
endif()
string(REGEX REPLACE "^~" "$ENV{HOME}" TMP_DIR ${BAT_INSTALL_DIR})
set(BAT_INSTALL_DIR ${TMP_DIR} CACHE PATH "BAT installation directory" FORCE)
unset(TMP_DIR)

# Fortran libraries 
if(INTEL_FORTRAN)
  set(LFORTRAN "ifport;ifcore;imf;svml;irc")
  #set(LFORTRAN "ifport;ifcore;imf;svml;irc;ipgo;irc_s")
else()
  set(LFORTRAN "gfortran")
endif()

##########  Colored output  ##########

if(NOT WIN32)
  string(ASCII 27 Esc)
  set(ColReset    "${Esc}[m")
  set(Red         "${Esc}[31m")
  set(RedBold     "${Esc}[1;31m")
  set(Magenta     "${Esc}[35m")
  set(MagentaBold "${Esc}[1;35m")
endif()

##########  BOOST  ##########

# find_package(Boost) is not used.

set(BOOST_ERROR_MESSAGE "Boost headers could not be found. Please specify the Boost include path with ${RedBold}-DBOOST_INCLUDE_DIR=<include path>/boost/${ColReset}.")

if(NOT BOOST_INCLUDE_DIR)
  find_path(BOOST_INCLUDE_DIR "boost/tokenizer.hpp" HINTS ENV C_INCLUDE_PATH ENV CPLUS_INCLUDE_PATH DOC "Boost include path")
  if(BOOST_INCLUDE_DIR)
    set(BOOST_INCLUDE_DIR "${BOOST_INCLUDE_DIR}/boost/" CACHE PATH "Boost include path" FORCE)
  else()
    message(FATAL_ERROR "${BOOST_ERROR_MESSAGE}")
  endif()
else()
  set(BOOST_INCLUDE_DIR ${BOOST_INCLUDE_DIR} CACHE PATH "Boost include path" FORCE)
  find_path(TMP_BOOST_INC "tokenizer.hpp" PATHS ${BOOST_INCLUDE_DIR} NO_DEFAULT_PATH)
  if(NOT TMP_BOOST_INC)
    unset(TMP_BOOST_INC CACHE)
    message(FATAL_ERROR "${BOOST_ERROR_MESSAGE}")
  else()
    unset(TMP_BOOST_INC CACHE)
  endif()
endif()

message(STATUS "Found Boost headers in ${BOOST_INCLUDE_DIR}")
string(REGEX REPLACE "/boost$" "" BOOST_INC ${BOOST_INCLUDE_DIR})


##########  GSL  ##########

if(NOT GSL_CONFIG_DIR)
  find_program(GSL_CONFIG gsl-config)
  if(GSL_CONFIG)
    string(REGEX REPLACE "/gsl-config$" "" TMP_PATH ${GSL_CONFIG})
    set(GSL_CONFIG_DIR ${TMP_PATH} CACHE PATH "Path to gsl-config")
    unset(TMP_PATH)
  endif()
else()
  set(GSL_CONFIG_DIR ${GSL_CONFIG_DIR} CACHE PATH "Path to gsl-config" FORCE)
  find_program(GSL_CONFIG gsl-config PATHS ${GSL_CONFIG_DIR} NO_DEFAULT_PATH)
endif()
if(NOT GSL_CONFIG)
  unset(GSL_CONFIG CACHE)
  message(FATAL_ERROR "gsl-confg could not be found. Please specify the directory of gsl-config with ${RedBold}-DGSL_CONFIG_DIR=<directory>${ColReset}.")
else()  
  message(STATUS "Found gsl-config in ${GSL_CONFIG_DIR}")
  execute_process(COMMAND ${GSL_CONFIG} --version
                  OUTPUT_VARIABLE GSL_VERSION
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "GSL version: ${GSL_VERSION}")
  execute_process(COMMAND ${GSL_CONFIG} --cflags
                  OUTPUT_VARIABLE GSL_CFLAGS
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "GSL cflags: ${GSL_CFLAGS}")
  execute_process(COMMAND ${GSL_CONFIG} --libs
                  OUTPUT_VARIABLE GSL_LIBS
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "GSL libs: ${GSL_LIBS}")
  string(REGEX MATCH "^-L[^ ]+" GSL_LIB_PATH ${GSL_LIBS})
  if(NOT GSL_LIB_PATH)
    string(REGEX REPLACE "bin$" "lib" GSL_LIB_PATH ${GSL_CONFIG_DIR})
  else()
    string(REGEX REPLACE "^-L" "" GSL_LIB_PATH ${GSL_LIB_PATH})
  endif()
  unset(GSL_CONFIG CACHE)
endif()

##########  ROOT  ##########

if(NOT ROOT_CONFIG_DIR)
  find_program(ROOT_CONFIG root-config DOC "root-config")
  if(ROOT_CONFIG)
    string(REGEX REPLACE "/root-config$" "" TMP_PATH ${ROOT_CONFIG})
    set(ROOT_CONFIG_DIR ${TMP_PATH} CACHE PATH "Path to root-config")
    unset(TMP_PATH)
  endif()
else()
  set(ROOT_CONFIG_DIR ${ROOT_CONFIG_DIR} CACHE PATH "Path to root-config" FORCE)
  find_program(ROOT_CONFIG root-config PATHS ${ROOT_CONFIG_DIR} NO_DEFAULT_PATH DOC "root-config")
endif()
if(NOT ROOT_CONFIG)
  unset(ROOT_CONFIG CACHE)
  message(FATAL_ERROR "root-config could not be found. Please specify the directory of root-config with ${RedBold}-DROOT_CONFIG_DIR=<directory>${ColReset}.")
else()
  message(STATUS "Found root-config in ${ROOT_CONFIG_DIR}")
  execute_process(COMMAND ${ROOT_CONFIG} --version
                  OUTPUT_VARIABLE ROOT_VERSION
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "ROOT version: ${ROOT_VERSION}")
  execute_process(COMMAND ${ROOT_CONFIG} --cflags
                  OUTPUT_VARIABLE ROOT_CFLAGS
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "ROOT cflags: ${ROOT_CFLAGS}")
  execute_process(COMMAND ${ROOT_CONFIG} --libs
                  OUTPUT_VARIABLE ROOT_LIBS
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  set(ROOT_LIBS "${ROOT_LIBS} -lMathMore")                
  message(STATUS "ROOT libs: ${ROOT_LIBS}")
  execute_process(COMMAND ${ROOT_CONFIG} --ldflags
                  OUTPUT_VARIABLE ROOT_LDFLAGS
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "ROOT ldflags: ${ROOT_LDFLAGS}")
  execute_process(COMMAND ${ROOT_CONFIG} --libdir
                  OUTPUT_VARIABLE ROOT_LIB_PATH
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  string(REGEX REPLACE "/$" "" ROOT_SYS ${ROOT_CONFIG_DIR})
  string(REGEX REPLACE "/bin$" "" ROOT_SYS ${ROOT_SYS})
  unset(ROOT_CONFIG CACHE)
endif()

##########  MPI  ##########

if(MPICXX)
  add_definitions(-D_MPI)
  if(CMAKE_CXX_COMPILER MATCHES "(^.*)mpic..$")
    set(MPI_CXX_COMPILER ${CMAKE_CXX_COMPILER} CACHE FILEPATH "MPI CXX compiler wrapper" FORCE)
  endif()
  # FindMPI attempts to determine MPI variables using MPI_CXX_COMPILER if available.
  find_package(MPI)
  if(NOT MPI_CXX_FOUND)
    string(REGEX REPLACE "/bin/mpic..$" "" TMP_MPI_PATH ${MPI_CXX_COMPILER})
    find_path(TMP_MPI_BIN_PATH "mpicxx" PATHS ${TMP_MPI_PATH}/bin)
    find_path(TMP_MPI_INC_PATH "mpi.h" PATHS ${TMP_MPI_PATH}/include)
    unset(TMP_MPI_PATH)
    if(TMP_MPI_BIN_PATH AND TMP_MPI_INC_PATH)
      message(STATUS "Found MPI binaries in ${TMP_MPI_BIN_PATH} and headers in ${TMP_MPI_INC_PATH}")
      set(MPI_CXX_COMPILER ${TMP_MPI_BIN_PATH}/mpicxx CACHE FILEPATH "MPI CXX compiler wrapper" FORCE)
      set(MPI_CXX_INCLUDE_PATH ${TMP_MPI_INC_PATH} CACHE PATH "MPI CXX include path" FORCE)
      include_directories(${MPI_CXX_INCLUDE_PATH})
      unset(TMP_MPI_BIN_PATH CACHE)
      unset(TMP_MPI_INC_PATH CACHE)
    else()
      unset(TMP_MPI_BIN_PATH CACHE)
      unset(TMP_MPI_INC_PATH CACHE)
      message(FATAL_ERROR "MPI support has been requested but implementation could not be found. Please specify the location of the mpicxx compiler with ${RedBold}-DMPI_CXX_COMPILER=<path to mpi>/mpicxx${ColReset} or ${RedBold}-DCMAKE_CXX_COMPILER=<path to mpi>/mpicxx${ColReset}.")
    endif()
  endif(NOT MPI_CXX_FOUND)
  include_directories(${MPI_CXX_INCLUDE_PATH})
  string(REGEX REPLACE "/bin/mpic..$" "" TMP_MPI_PATH ${MPI_CXX_COMPILER})
  if(IS_DIRECTORY "${TMP_MPI_PATH}/lib")
    set(MPI_LIB_PATH ${TMP_MPI_PATH}/lib)
  elseif(IS_DIRECTORY "${TMP_MPI_PATH}/lib64")
    set(MPI_LIB_PATH ${TMP_MPI_PATH}/lib64)
  else()
    message(STATUS "Not defined MPI_LIB_PATH")
  endif()
  unset(TMP_MPI_PATH)
  set(CMAKE_CXX_COMPILER ${MPI_CXX_COMPILER} CACHE FILEPATH "CXX compiler" FORCE)
endif(MPICXX)


##########  BAT  ##########

if(NOT NOMCMC)

# Prefer the exported package from modern bat_MPI; legacy BAT remains supported.
set(HEPFIT_BAT_TARGET "")
if(NOT BAT_INSTALL)
  if(BAT_INSTALL_DIR)
    find_package(BAT CONFIG QUIET PATHS "${BAT_INSTALL_DIR}" NO_DEFAULT_PATH)
  else()
    find_package(BAT CONFIG QUIET)
  endif()
  if(TARGET BAT::BAT)
    set(HEPFIT_BAT_TARGET BAT::BAT)
    set(IBAT "${BAT_INCLUDE_DIR}/BAT")
    find_library(LBAT BAT PATHS "${BAT_LIBRARY_DIR}" NO_DEFAULT_PATH)
    message(STATUS "Using exported BAT CMake package from ${BAT_DIR}")
  endif()
endif()
message(STATUS "Looking for BAT in ${BAT_INSTALL_DIR} or in paths defined by ENV")
# An explicit prefix takes precedence over environment installations. Mixing new
# headers with an older libBAT can otherwise pass detection and fail at link time.
if(BAT_INSTALL_DIR)
  find_path(IBAT "BCModel.h" PATHS "${BAT_INSTALL_DIR}/include/BAT" NO_DEFAULT_PATH)
  find_library(LBAT BAT PATHS "${BAT_INSTALL_DIR}/lib" "${BAT_INSTALL_DIR}/lib64" "${BAT_INSTALL_DIR}/lib32" NO_DEFAULT_PATH)
endif()
find_path(IBAT "BCModel.h" PATHS ENV CPATH ${BAT_INSTALL_DIR}/include PATH_SUFFIXES BAT)
find_library(LBAT BAT PATHS ENV LD_LIBRARY_PATH ${BAT_INSTALL_DIR} PATH_SUFFIXES lib lib32 lib64)
if(IBAT AND LBAT)
  string(REGEX REPLACE "/BAT$" "" BAT_INCLUDE_PATH ${IBAT})
  string(REGEX REPLACE "/libBAT.*$" "" BAT_LIB_PATH ${LBAT})
  get_filename_component(BAT_INSTALL_DIR "${BAT_INCLUDE_PATH}" DIRECTORY)
  message(STATUS "Found BAT headers in ${BAT_INCLUDE_PATH} and libs in ${BAT_LIB_PATH}")
  if(BAT_INSTALL)
    if(MPIBAT)
      message(STATUS "${RedBold}Your BAT installation in ${BAT_INSTALL_DIR} will be overwritten with the MPI patched version if you proceed.\n.  Set -DBAT_INSTALL=OFF if you wish to override this.${ColReset}")
    else()
      message(STATUS "${RedBold}Your BAT installation in ${BAT_INSTALL_DIR} will be overwritten if you proceed.\n.  Set -DBAT_INSTALL=OFF if you wish to override this.${ColReset}")
    endif()
  else()
    if(MPIBAT)
      message(STATUS "${RedBold}Your BAT installation in ${BAT_INSTALL_DIR} will be preserved and used since you requested -DBAT_INSTALL=OFF. \n Make sure it is patched for use with HEPfit and MPI.${ColReset}")
    else()
      message(STATUS "${RedBold}Your BAT installation in ${BAT_INSTALL_DIR} will be preserved and used since you requested -DBAT_INSTALL=OFF. \n Make sure it is patched for use with HEPfit.${ColReset}")
    endif()
  endif()
else(IBAT AND LBAT)
  if(NOT BAT_INSTALL)
    unset(IBAT CACHE)
    unset(LBAT CACHE)
    message(FATAL_ERROR "BAT could not be found. Please supply the correct path to BAT with the option ${RedBold}-DBAT_INSTALL_DIR=<BAT installation path>${ColReset}. Alternatively, setting the option ${RedBold}-DBAT_INSTALL=ON${ColReset}, I'll download and install BAT at the default location /usr/local/, where you can specify a custom installatation location with ${RedBold}-DBAT_INSTALL_DIR=<BAT custom installation path>${ColReset}.")  
  endif()
endif(IBAT AND LBAT)

if(BAT_INSTALL)
  	if(IBAT OR LBAT)
    	message(STATUS "BAT found in ${BAT_INSTALL_DIR} will be overwritten!")
  	endif(IBAT OR LBAT)
	message(STATUS "${RedBold}I'll download and install BAT into ${BAT_INSTALL_DIR}.${ColReset}")
	include(ExternalProject)
	set(BAT_VERSION "1.0.0")
	set(BAT_FILENAME "BAT-${BAT_VERSION}.tar.gz")
	find_file(BAT_URL ${BAT_FILENAME} PATHS ${CMAKE_CURRENT_BINARY_DIR} NO_DEFAULT_PATH)
	if(NOT BAT_URL)
	  set(BAT_URL https://github.com/bat/bat/releases/download/v${BAT_VERSION}/${BAT_FILENAME})
	else()
	  message(STATUS "Found ${BAT_FILENAME} in the current directory")
	endif()
	set(BAT_SHA256 620e8069d85f18f8504137823621cbb578fa5b159e3074f0f2379ac295dd1482)
	if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.24")
	  # BAT ships generated Autotools files whose timestamps must stay ordered.
	  set(BAT_EXTRACT_TIMESTAMP DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
	endif()
	configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/BAT_make_wrapper.sh.in"
	               "${CMAKE_CURRENT_BINARY_DIR}/BAT_make_wrapper.sh" @ONLY)
	if(CMAKE_GENERATOR MATCHES "Makefiles")
	  set(BAT_MAKE $(MAKE))
	else()
	  set(BAT_MAKE make)
	endif()
	set(BAT_CONFIGURE "./configure")
	if(BAT_INSTALL_DIR)
	  set(BAT_CONFIGURE "${BAT_CONFIGURE} --prefix=${BAT_INSTALL_DIR}")
	endif()
	if(ROOT_SYS)
	  set(BAT_CONFIGURE "${BAT_CONFIGURE} --with-rootsys=${ROOT_SYS}")
	endif()
	if(MPIBAT)
	  message(STATUS "${RedBold}Enable MPI support${ColReset}")
	  set(PATCH patch -p1 -N < ${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/BAT-${BAT_VERSION}_mpi_patch.txt)
	  ExternalProject_Add(
	    BATBUILD
	    PREFIX BATBUILD
	    TMP_DIR BATBUILD/tmp
	    STAMP_DIR BATBUILD/stamp
	    SOURCE_DIR BATBUILD/src
	    BINARY_DIR BATBUILD/src
	    INSTALL_DIR BATBUILD/src
	    DOWNLOAD_DIR ${CMAKE_CURRENT_BINARY_DIR}
	    URL ${BAT_URL}
	    URL_HASH SHA256=${BAT_SHA256}
	    ${BAT_EXTRACT_TIMESTAMP}
	    PATCH_COMMAND ${PATCH}
	    CONFIGURE_COMMAND sh ${CMAKE_CURRENT_BINARY_DIR}/BAT_make_wrapper.sh ${BAT_CONFIGURE} ${MPI_CXX_COMPILER}
	    BUILD_COMMAND sh ${CMAKE_CURRENT_BINARY_DIR}/BAT_make_wrapper.sh ${BAT_MAKE}
	    INSTALL_COMMAND make install
	    )
	else(MPIBAT)
	  set(PATCH patch -p1 -N < ${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/BAT-${BAT_VERSION}_patch.txt)
	  ExternalProject_Add(
	    BATBUILD
	    PREFIX BATBUILD
	    TMP_DIR BATBUILD/tmp
	    STAMP_DIR BATBUILD/stamp
	    SOURCE_DIR BATBUILD/src
	    BINARY_DIR BATBUILD/src
	    INSTALL_DIR BATBUILD/src
	    DOWNLOAD_DIR ${CMAKE_CURRENT_BINARY_DIR}
	    URL ${BAT_URL}
	    URL_HASH SHA256=${BAT_SHA256}
	    ${BAT_EXTRACT_TIMESTAMP}
	    PATCH_COMMAND ${PATCH}
	    CONFIGURE_COMMAND sh ${CMAKE_CURRENT_BINARY_DIR}/BAT_make_wrapper.sh ${BAT_CONFIGURE}
	    BUILD_COMMAND sh ${CMAKE_CURRENT_BINARY_DIR}/BAT_make_wrapper.sh ${BAT_MAKE}
	    INSTALL_COMMAND make install
	    )
	endif(MPIBAT)
	set(BAT_INCLUDE_PATH ${BAT_INSTALL_DIR}/include)
	set(BAT_LIB_PATH ${BAT_INSTALL_DIR}/lib)
endif(BAT_INSTALL)

# Detect the external bat_MPI API without requiring PT in legacy BAT builds.
# Recheck on every configuration: BAT_INSTALL_DIR may have changed.
include(CheckCXXSourceCompiles)
set(_pt_saved_flags "${CMAKE_REQUIRED_FLAGS}")
set(_pt_saved_includes "${CMAKE_REQUIRED_INCLUDES}")
set(_pt_saved_type "${CMAKE_TRY_COMPILE_TARGET_TYPE}")
set(CMAKE_REQUIRED_FLAGS "${ROOT_CFLAGS} ${MPI_COMPILE_FLAGS}")
set(CMAKE_REQUIRED_INCLUDES "${BAT_INCLUDE_PATH};${MPI_CXX_INCLUDE_DIRS}")
set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
unset(HEPFIT_BAT_HAS_DISJOINT_FLAT_PRIOR CACHE)
unset(HEPFIT_BAT_HAS_PT CACHE)
unset(HEPFIT_BAT_HAS_PT_STREAMING CACHE)
unset(HEPFIT_BAT_HAS_STAGED_WARMUP CACHE)
unset(HEPFIT_BAT_HAS_CONVERGENCE_CHECKS CACHE)
unset(HEPFIT_BAT_HAS_FAILED_SETTLING_OUTPUT CACHE)
unset(HEPFIT_BAT_HAS_TARGET_CONVERGENCE CACHE)
unset(HEPFIT_BAT_HAS_SMOOTH_ADAPTATION CACHE)
unset(HEPFIT_BAT_HAS_PROPOSAL_CACHE CACHE)
unset(HEPFIT_BAT_HAS_PROPOSAL_RESUME CACHE)
unset(HEPFIT_BAT_HAS_RESUME_RVALUE_HISTORY CACHE)
unset(HEPFIT_BAT_HAS_PT_TEMPERATURE_ADAPTATION CACHE)
unset(HEPFIT_BAT_HAS_PT_RESEEDING CACHE)
unset(HEPFIT_BAT_HAS_CHAIN_RESEEDING CACHE)
unset(HEPFIT_BAT_HAS_INTERVAL_JUMPS CACHE)
unset(HEPFIT_BAT_HAS_PT_GAP_FILL CACHE)
unset(HEPFIT_BAT_HAS_PROPOSAL_TRANSFORMS CACHE)
if(BAT_INSTALL)
  # The bundled download is legacy BAT even if the current prefix has a PT API.
  set(HEPFIT_BAT_HAS_DISJOINT_FLAT_PRIOR FALSE)
  set(HEPFIT_BAT_HAS_PT FALSE)
  set(HEPFIT_BAT_HAS_PT_STREAMING FALSE)
  set(HEPFIT_BAT_HAS_STAGED_WARMUP FALSE)
  set(HEPFIT_BAT_HAS_CONVERGENCE_CHECKS FALSE)
  set(HEPFIT_BAT_HAS_FAILED_SETTLING_OUTPUT FALSE)
  set(HEPFIT_BAT_HAS_TARGET_CONVERGENCE FALSE)
  set(HEPFIT_BAT_HAS_SMOOTH_ADAPTATION FALSE)
  set(HEPFIT_BAT_HAS_PROPOSAL_CACHE FALSE)
  set(HEPFIT_BAT_HAS_PROPOSAL_RESUME FALSE)
  set(HEPFIT_BAT_HAS_RESUME_RVALUE_HISTORY FALSE)
  set(HEPFIT_BAT_HAS_PT_TEMPERATURE_ADAPTATION FALSE)
  set(HEPFIT_BAT_HAS_PT_RESEEDING FALSE)
  set(HEPFIT_BAT_HAS_CHAIN_RESEEDING FALSE)
  set(HEPFIT_BAT_HAS_INTERVAL_JUMPS FALSE)
  set(HEPFIT_BAT_HAS_PT_GAP_FILL FALSE)
  set(HEPFIT_BAT_HAS_PROPOSAL_TRANSFORMS FALSE)
else()
check_cxx_source_compiles("#include <BAT/BCDisjointFlatPrior.h>
int main() { BCDisjointFlatPrior prior({{0., 1.}, {2., 3.}}); }
" HEPFIT_BAT_HAS_DISJOINT_FLAT_PRIOR)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto configure = &BCEngineMCMC::SetParallelTempering;
    auto transport = &BCEngineMCMC::WriteParallelTemperingTransport;
    auto replicas = &BCEngineMCMC::GetReplicaIDs;
    (void) configure; (void) transport; (void) replicas;
}" HEPFIT_BAT_HAS_PT)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() { auto streaming = &BCEngineMCMC::SetPTDiagnosticsOutput; (void)streaming; }
" HEPFIT_BAT_HAS_PT_STREAMING)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto policy = &BCEngineMCMC::SetPreRunPolicy;
    auto output = &BCEngineMCMC::SetPreRunStatusOutput;
    auto status = &BCEngineMCMC::GetPreRunStatus;
    auto staged = BCEngineMCMC::kPreRunStaged;
    auto legacy = BCEngineMCMC::kPreRunLegacy;
    (void) policy; (void) output; (void) status; (void) staged; (void) legacy;
}" HEPFIT_BAT_HAS_STAGED_WARMUP)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
#if !defined(BAT_HAS_FULL_PRODUCTION_CONVERGENCE) || !BAT_HAS_FULL_PRODUCTION_CONVERGENCE
#error BAT must check all retained production draws
#endif
int main() {
    // The same signature was also used by a version that subsampled production.
    void (BCEngineMCMC::*check)(unsigned, unsigned, const std::string&, unsigned) =
        &BCEngineMCMC::SetConvergenceChecks;
    (void)check;
}" HEPFIT_BAT_HAS_CONVERGENCE_CHECKS)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
#if !defined(BAT_HAS_FAILED_SETTLING_OUTPUT) || !BAT_HAS_FAILED_SETTLING_OUTPUT
#error No failed settling output
#endif
int main() { return 0; }" HEPFIT_BAT_HAS_FAILED_SETTLING_OUTPUT)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
#if !defined(BAT_HAS_TARGET_CONVERGENCE) || !BAT_HAS_TARGET_CONVERGENCE
#error No target convergence API
#endif
int main() {
    BCEngineMCMC::ProductionPolicy policy;
    auto configure = &BCEngineMCMC::SetProductionPolicy;
    (void) configure;
}" HEPFIT_BAT_HAS_TARGET_CONVERGENCE)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto method = &BCEngineMCMC::SetScaleAdaptation;
    auto smooth = BCEngineMCMC::kScaleSmooth;
    auto legacy = BCEngineMCMC::kScaleLegacy;
    (void) method; (void) smooth; (void) legacy;
}" HEPFIT_BAT_HAS_SMOOTH_ADAPTATION)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto load = &BCEngineMCMC::LoadProposalFunction;
    auto save = &BCEngineMCMC::SetProposalFunctionOutput;
    (void) load; (void) save;
}" HEPFIT_BAT_HAS_PROPOSAL_CACHE)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() { auto resume = &BCEngineMCMC::ResumeProposalFunction; (void)resume; }
" HEPFIT_BAT_HAS_PROPOSAL_RESUME)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() { auto history = &BCEngineMCMC::SetResumeRValueHistory; (void)history; }
" HEPFIT_BAT_HAS_RESUME_RVALUE_HISTORY)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto configure = &BCEngineMCMC::SetPTTemperatureAdaptation;
    auto output = &BCEngineMCMC::SetPTTemperatureAdaptationOutput;
    (void)configure; (void)output;
}" HEPFIT_BAT_HAS_PT_TEMPERATURE_ADAPTATION)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto configure = &BCEngineMCMC::SetPTPreRunReseeding;
    auto output = &BCEngineMCMC::SetPTPreRunReseedingOutput;
    (void)configure; (void)output;
}" HEPFIT_BAT_HAS_PT_RESEEDING)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto configure = &BCEngineMCMC::SetPreRunChainReseeding;
    auto output = &BCEngineMCMC::SetPreRunReseedingOutput;
    (void)configure; (void)output;
}" HEPFIT_BAT_HAS_CHAIN_RESEEDING)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto configure = &BCEngineMCMC::SetIntervalJumps;
    auto output = &BCEngineMCMC::SetIntervalJumpOutput;
    auto mirror = BCEngineMCMC::kIntervalJumpMirror;
    auto translate = BCEngineMCMC::kIntervalJumpTranslate;
    (void)configure; (void)output; (void)mirror; (void)translate;
}" HEPFIT_BAT_HAS_INTERVAL_JUMPS)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto configure = &BCEngineMCMC::SetPTGapFill;
    auto output = &BCEngineMCMC::SetPTGapFillOutput;
    static_assert(BCEngineMCMC::kGapFillEvaluation == 6., \"worker code\");
    (void)configure; (void)output;
}" HEPFIT_BAT_HAS_PT_GAP_FILL)
check_cxx_source_compiles("#include <BAT/BCEngineMCMC.h>
int main() {
    auto configure = &BCEngineMCMC::SetProposalTransform;
    BCEngineMCMC::ProposalTransform kinds[] = {BCEngineMCMC::kProposalLog, BCEngineMCMC::kProposalLogit};
    (void)configure; (void)kinds;
}" HEPFIT_BAT_HAS_PROPOSAL_TRANSFORMS)
endif()
set(CMAKE_REQUIRED_FLAGS "${_pt_saved_flags}")
set(CMAKE_REQUIRED_INCLUDES "${_pt_saved_includes}")
set(CMAKE_TRY_COMPILE_TARGET_TYPE "${_pt_saved_type}")
if(HEPFIT_BAT_HAS_PT_STREAMING)
  add_definitions(-DHEPFIT_BAT_HAS_PT_STREAMING)
endif()
if(HEPFIT_BAT_HAS_PT)
  add_definitions(-DHEPFIT_BAT_HAS_PT)
  message(STATUS "BAT supports Parallel Tempering and transport diagnostics")
else()
  message(STATUS "BAT has no PT API: ordinary MCMC remains available")
endif()
message(STATUS "BAT staged warmup: ${HEPFIT_BAT_HAS_STAGED_WARMUP}; smooth adaptation: ${HEPFIT_BAT_HAS_SMOOTH_ADAPTATION}")
message(STATUS "BAT proposal cache: ${HEPFIT_BAT_HAS_PROPOSAL_CACHE}; resume adaptation: ${HEPFIT_BAT_HAS_PROPOSAL_RESUME}")
message(STATUS "BAT supports resuming R-value history: ${HEPFIT_BAT_HAS_RESUME_RVALUE_HISTORY}")
message(STATUS "BAT PT temperature adaptation: ${HEPFIT_BAT_HAS_PT_TEMPERATURE_ADAPTATION}")
message(STATUS "BAT PT prerun replica reseeding: ${HEPFIT_BAT_HAS_PT_RESEEDING}; chain reseeding: ${HEPFIT_BAT_HAS_CHAIN_RESEEDING}")
message(STATUS "BAT interval jumps for disjoint flat priors: ${HEPFIT_BAT_HAS_INTERVAL_JUMPS}")
message(STATUS "BAT PT gap filling for disjoint flat priors: ${HEPFIT_BAT_HAS_PT_GAP_FILL}")
message(STATUS "BAT proposal transforms (log, logit): ${HEPFIT_BAT_HAS_PROPOSAL_TRANSFORMS}")

unset(IBAT CACHE)
unset(LBAT CACHE)

endif(NOT NOMCMC)

##########  LoopTools  ##########

if(LOOPTOOLS)
  add_definitions(-DUSE_LOOPTOOLS)
  if(NOT LOOPTOOLS_DIR)
    find_path(TMP_INC "clooptools.h")
    find_library(TMP_LIB ooptools)
  else()
    set(LOOPTOOLS_DIR ${LOOPTOOLS_DIR} CACHE PATH "LoopTools directory" FORCE)
    find_path(TMP_INC "clooptools.h" PATHS ${LOOPTOOLS_DIR}/include NO_DEFAULT_PATH)
    find_library(TMP_LIB ooptools PATHS ${LOOPTOOLS_DIR} NO_DEFAULT_PATH PATH_SUFFIXES lib lib32 lib64)
  endif()
  if(TMP_INC AND TMP_LIB)
    if(NOT LOOPTOOLS_DIR)
      string(REGEX REPLACE "/include$" "" TMP_INC_PATH ${TMP_INC})
      set(LOOPTOOLS_DIR "${TMP_INC_PATH}" CACHE PATH "LoopTools directory")
    endif()
    string(REGEX REPLACE "/libooptools.*$" "" TMP_LIB_PATH ${TMP_LIB})
    set(LOOPTOOLS_LIB_PATH ${TMP_LIB_PATH})
    unset(TMP_LIB_PATH)
    message(STATUS "Found LoopTools headers in ${LOOPTOOLS_DIR}/include and libs in ${LOOPTOOLS_LIB_PATH}")
  else()
    message(FATAL_ERROR "LoopTools headers and/or libs could not be found. Please specify the LoopTools path with ${RedBold}-DLOOPTOOLS_DIR=<LoopTools installation path>${ColReset}.")
  endif()
  unset(TMP_INC CACHE)
  unset(TMP_LIB CACHE)
endif(LOOPTOOLS)

##########  RGESolver  ##########

if(NOT RGESOLVER_CONFIG_DIR)
  find_program(RGESOLVER_CONFIG rgesolver-config)
  if(RGESOLVER_CONFIG)
    string(REGEX REPLACE "/rgesolver-config$" "" TMP_PATH ${RGESOLVER_CONFIG})
    set(RGESOLVER_CONFIG_DIR ${TMP_PATH} CACHE PATH "Path to rgesolver-config")
    unset(TMP_PATH)
  endif()
else()
  set(RGESOLVER_CONFIG_DIR ${RGESOLVER_CONFIG_DIR} CACHE PATH "Path to rgesolver-config" FORCE)
  find_program(RGESOLVER_CONFIG rgesolver-config PATHS ${RGESOLVER_CONFIG_DIR} NO_DEFAULT_PATH)
endif()
if(NOT RGESOLVER_CONFIG)
  unset(RGESOLVER_CONFIG CACHE)
  message(FATAL_ERROR "rgesolver-confg could not be found. Please specify the directory of rgesolver-config with ${RedBold}-DRGESOLVER_CONFIG_DIR=<directory>${ColReset}.")
else()  
  message(STATUS "Found rgesolver-config in ${RGESOLVER_CONFIG_DIR}")
  # rgesolver-config passes its options to pkg-config: --version would give the pkg-config version
  execute_process(COMMAND ${RGESOLVER_CONFIG} --modversion
                  OUTPUT_VARIABLE RGESOLVER_VERSION
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "RGESOLVER version: ${RGESOLVER_VERSION}")
  execute_process(COMMAND ${RGESOLVER_CONFIG} --cflags
                  OUTPUT_VARIABLE RGESOLVER_CFLAGS
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  string(REGEX REPLACE "bin" "include" RGESOLVER_INC_DIR ${RGESOLVER_CONFIG_DIR})
  message(STATUS "RGESOLVER include path: ${RGESOLVER_INC_DIR}")
  message(STATUS "RGESOLVER cflags: ${RGESOLVER_CFLAGS}")
  execute_process(COMMAND ${RGESOLVER_CONFIG} --libs
                  OUTPUT_VARIABLE RGESOLVER_LIBS
                  OUTPUT_STRIP_TRAILING_WHITESPACE)
  message(STATUS "RGESOLVER libs: ${RGESOLVER_LIBS}")
  string(REGEX MATCH "^-L[^ ]+" RGESOLVER_LIB_PATH ${RGESOLVER_LIBS})
  if(NOT RGESOLVER_LIB_PATH)
    string(REGEX REPLACE "bin$" "lib" RGESOLVER_LIB_PATH ${RGESOLVER_CONFIG_DIR})
  else()
    string(REGEX REPLACE "^-L" "" RGESOLVER_LIB_PATH ${RGESOLVER_LIB_PATH})
  endif()
  # Full path of the library file, used to relink when RGESolver is updated
  unset(RGESOLVER_LIBRARY CACHE)
  find_library(RGESOLVER_LIBRARY NAMES RGESolver PATHS ${RGESOLVER_LIB_PATH} NO_DEFAULT_PATH)
  if(NOT RGESOLVER_LIBRARY)
    message(WARNING "libRGESolver not found in ${RGESOLVER_LIB_PATH}: HEPfit will not be relinked automatically when RGESolver is updated.")
  endif()
  unset(RGESOLVER_CONFIG CACHE)

  # Recompile the sources that see the RGESolver headers when their content changes.
  # The time stamps are not enough: installing RGESolver keeps those of its source files,
  # which can be older than the HEPfit objects. NewPhysics, InputParser and Analysis use
  # RGESOLVER_HEADER_STAMP as OBJECT_DEPENDS of their sources.
  set(RGESOLVER_HEADER_STAMP ${CMAKE_BINARY_DIR}/rgesolver_headers.stamp)
  add_custom_target(rgesolver_headers
                    COMMAND ${CMAKE_COMMAND} -DINC_DIR=${RGESOLVER_INC_DIR} -DSTAMP=${RGESOLVER_HEADER_STAMP}
                            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/RGESolverHeaderStamp.cmake
                    BYPRODUCTS ${RGESOLVER_HEADER_STAMP}
                    COMMENT "Checking the RGESolver headers"
                    VERBATIM)
endif()





##########  FeynHiggs  ##########
#
#option(FH_INSTALL "Install FeynHiggs" OFF)
#if(NOT FH_INSTALL_DIR)
#  set(FH_INSTALL_DIR /usr/local)
#endif()
#if(NOT IS_ABSOLUTE ${FH_INSTALL_DIR})
#   set(FH_INSTALL_DIR ${CMAKE_CURRENT_BINARY_DIR}/${FH_INSTALL_DIR})
#endif()
#STRING(REGEX REPLACE "^~" "$ENV{HOME}" FH_INSTALL_DIR ${FH_INSTALL_DIR})
#
#message(STATUS "looking for FeynHiggs in ${FH_INSTALL_DIR}")
#find_path(IFH "CFeynHiggs.h" PATHS ${FH_INSTALL_DIR}/include NO_DEFAULT_PATH)
#find_library(LFH NAMES libFH.a FH PATHS ${FH_INSTALL_DIR} NO_DEFAULT_PATH PATH_SUFFIXES lib lib32 lib64)
#if(IFH AND LFH)
#  set(FH_INC ${IFH})
#  string(REGEX REPLACE "/libFH.*$" "" FH_LIB ${LFH})
#  message(STATUS "Found FeynHiggs include in ${FH_INC}")
#  message("   and libs in ${FH_LIB}")
#else(IFH AND LFH)
#  if(NOT FH_INSTALL)
#    message(FATAL_ERROR "FeynHiggs include files and libs could not be found. Please specify the correct path to FeynHiggs with -DFH_INSTALL_DIR=<FeynHiggs installation path> or install FeynHiggs with the option -DFH_INSTALL=on, where I'll download and install FeynHiggs at the default location /usr/local/. If you want me to install FeynHiggs at a custom location, you can specify it with -DFH_INSTALL_DIR=<FeynHiggs installation path>")
#  endif()
#endif(IFH AND LFH)
#
#if(FH_INSTALL)
#  if(NOT IFH OR NOT LFH)
#    message(STATUS "${MagentaBold}I'll download and install FeynHiggs into ${FH_INSTALL_DIR}.${ColReset}")
#    set(CONFIGURE_FH ./configure --prefix=${FH_INSTALL_DIR})
#    set(FH_INC ${FH_INSTALL_DIR}/include)
#    set(FH_LIB ${FH_INSTALL_DIR}/lib ${FH_INSTALL_DIR}/lib32 ${FH_INSTALL_DIR}/lib64)
#    include(ExternalProject)
#    ExternalProject_Add(
#      FHBUILD
#      PREFIX FHBUILD
#      SOURCE_DIR FHBUILD/src
#      STAMP_DIR FHBUILD/src
#      BINARY_DIR FHBUILD/src
#      INSTALL_DIR FHBUILD/src
#      URL http://wwwth.mpp.mpg.de/members/heinemey/feynhiggs/newversion/FeynHiggs-2.10.0.tar.gz
#      CONFIGURE_COMMAND ${CONFIGURE_FH}
#      BUILD_COMMAND make
#      INSTALL_COMMAND make install
#      )
#  endif()
#endif()
#
##message("FH_INC: ${FH_INC}")
##message("FH_LIB: ${FH_LIB}")
##message("LFH: ${LFH}")

##########  DEBUG  ##########

if(DEBUG_MODE)
  message("\nCache variables:")
  message("  CMAKE_CXX_COMPILER:FILEPATH = ${CMAKE_CXX_COMPILER}")
  message("  CMAKE_INSTALL_PREFIX:PATH = ${CMAKE_INSTALL_PREFIX}")
  message("  DEBUG_MODE:BOOL = ${DEBUG_MODE}")
  message("  LOCAL_INSTALL_ALL:BOOL = ${LOCAL_INSTALL_ALL}")
  message("  NOMCMC:BOOL = ${NOMCMC}")
  message("  BOOST_INCLUDE_DIR:PATH = ${BOOST_INCLUDE_DIR}")
  message("  GSL_CONFIG_DIR:PATH = ${GSL_CONFIG_DIR}")
  message("  ROOT_CONFIG_DIR:PATH = ${ROOT_CONFIG_DIR}")
  message("  MPICXX:BOOL = ${MPICXX}")
  message("  MPI_CXX_COMPILER:FILEPATH = ${MPI_CXX_COMPILER}")
  #message("  MPI_CXX_INCLUDE_PATH:PATH = ${MPI_CXX_INCLUDE_PATH}")
  message("  MPIBAT:BOOL = ${MPIBAT}")
  message("  BAT_INSTALL:BOOL = ${BAT_INSTALL}")
  message("  BAT_INSTALL_DIR:PATH = ${BAT_INSTALL_DIR}")
  message("  LOOPTOOLS:BOOL = ${LOOPTOOLS}")
  message("  LOOPTOOLS_DIR:PATH = ${LOOPTOOLS_DIR}")
  message("  INTEL_FORTRAN:BOOL = ${INTEL_FORTRAN}")

  message("\nNormal variables:")
  message("  LIBTYPE = ${LIBTYPE}")
  message("  BOOST_INC = ${BOOST_INC}")
  message("  GSL_VERSION = ${GSL_VERSION}")
  message("  GSL_CFLAGS = ${GSL_CFLAGS}")
  message("  GSL_LIBS = ${GSL_LIBS}")
  message("  GSL_LIB_PATH = ${GSL_LIB_PATH}")
  message("  ROOT_VERSION = ${ROOT_VERSION}")
  message("  ROOT_CFLAGS = ${ROOT_CFLAGS}")
  message("  ROOT_LIBS = ${ROOT_LIBS}")
  message("  ROOT_LDFLAGS = ${ROOT_LDFLAGS}")
  message("  ROOT_LIB_PATH = ${ROOT_LIB_PATH}")
  message("  ROOT_SYS = ${ROOT_SYS}")
  message("  MPI_LIB_PATH=${MPI_LIB_PATH}")
  message("  BAT_FILENAME = ${BAT_FILENAME}")
  message("  BAT_URL = ${BAT_URL}")
  message("  BAT_SHA256 = ${BAT_SHA256}")
  message("  BAT_CONFIGURE = ${BAT_CONFIGURE}")
  message("  BAT_MAKE = ${BAT_MAKE}")
  message("  BAT_INCLUDE_PATH = ${BAT_INCLUDE_PATH}")
  message("  BAT_LIB_PATH = ${BAT_LIB_PATH}")
  message("  RGESOLVER_VERSION = ${RGESOLVER_VERSION}")
  message("  RGESOLVER_CFLAGS = ${RGESOLVER_CFLAGS}")
  message("  RGESOLVER_LIBS = ${RGESOLVER_LIBS}")
  message("  RGESOLVER_LIB_PATH = ${RGESOLVER_LIB_PATH}")
  message("  LOOPTOOLS_LIB_PATH = ${LOOPTOOLS_LIB_PATH}")
  message("  LFORTRAN = ${LFORTRAN}")
  message("")

endif(DEBUG_MODE)

##############################

set(PROJECTLIST ComputeObservables EventGeneration InputParser EW Flavour FlavourWilsonCoefficient LeptonFlavour NewPhysics Observables GeneralSUSY SUSY THDM THDMW GeneralTHDM GeorgiMachacek LeftRightSymmetricModel StandardModel LoopFunctions SUSYMassInsertion MFV pMSSM)

if(NOT NOMCMC)
  set(PROJECTLIST MonteCarlo ${PROJECTLIST})
endif(NOT NOMCMC)

# sub-directories
foreach(_project ${PROJECTLIST})
  add_subdirectory(${_project})
endforeach(_project)
# Optional model tests (defined in Analysis/CMakeLists.txt); run them with ctest.
option(HEPFIT_BUILD_MODEL_TESTS "Build HEPfit model tests" OFF)
if(HEPFIT_BUILD_MODEL_TESTS)
  enable_testing()
endif()
add_subdirectory(Analysis)

# HEPfit library libHEPfit.a
# foreach(_project ${PROJECTLIST})
#   set(OBJECTLIST ${OBJECTLIST} $<TARGET_OBJECTS:${_project}>)
# endforeach(_project)
# add_library(HEPfit STATIC ${OBJECTLIST})

if(TARGET BATBUILD)
  add_dependencies(MonteCarlo BATBUILD)
  add_dependencies(analysis BATBUILD)
endif()
# INSTALL(TARGETS HEPfit DESTINATION lib COMPONENT library)

# HEPfit header file HEPfit.h 
# list(REVERSE PROJECTLIST)
# foreach(_project ${PROJECTLIST})
#   file(GLOB HEADERS ${_project}/src/*.h)
#   foreach(_header ${HEADERS})
#     get_filename_component(_tmp ${_header} NAME)
#     if(NOT ${_tmp} MATCHES "InputParameters.h")
#       set(INCLUDE_LIST "${INCLUDE_LIST}\#include\ \"${_tmp}\"\n")
#       if(NOT ${_tmp} MATCHES "MonteCarlo.h" AND NOT ${_tmp} MATCHES "MonteCarloEngine.h")
#         set(NOMCMC_INCLUDE_LIST "${NOMCMC_INCLUDE_LIST}\#include\ \"${_tmp}\"\n")
#       endif()
#     endif()
#   endforeach(_header)
# endforeach(_project)
# if(NOT NOMCMC)
#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/HEPfit.h.in"
#                  "${CMAKE_CURRENT_BINARY_DIR}/HEPfit.h" @ONLY)
# else(NOT NOMCMC)
#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/HEPfit_noMCMC.h.in"
#                  "${CMAKE_CURRENT_BINARY_DIR}/HEPfit.h" @ONLY)
# endif(NOT NOMCMC)
# INSTALL(FILES ${CMAKE_CURRENT_BINARY_DIR}/HEPfit.h 
#         DESTINATION include/HEPfit COMPONENT header)
      
# # pkg-config (FindPkgConfig in CMake 2.8.8 contains a bug)
# #find_package(PkgConfig)
# #if(PKG_CONFIG_FOUND)
#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/HEPfit.pc.in" 
#                  "${CMAKE_CURRENT_BINARY_DIR}/HEPfit.pc" @ONLY)
#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/hepfit-config.in" 
#                  "${CMAKE_CURRENT_BINARY_DIR}/hepfit-config" @ONLY)
#   INSTALL(PROGRAMS ${CMAKE_CURRENT_BINARY_DIR}/hepfit-config ${CMAKE_CURRENT_BINARY_DIR}/HEPfit.pc 
#           DESTINATION bin COMPONENT hepfit-config)
#endif()

# # example programs
# set(EXAMPLE_LIBS " ")
# set(EXAMPLE_RPATHS "-Wl,-rpath,${GSL_LIB_PATH}")
# set(EXAMPLE_RPATHS "-Wl,-rpath,${ROOT_LIB_PATH} ${EXAMPLE_RPATHS}")
# if(MPI_LIB_PATH)
#   set(EXAMPLE_RPATHS "-Wl,-rpath,${MPI_LIB_PATH} ${EXAMPLE_RPATHS}")
# endif(MPI_LIB_PATH)
# if(LOOPTOOLS)
#   set(EXAMPLE_CXXFLAGS "-I${LOOPTOOLS_DIR}/include ${EXAMPLE_CXXFLAGS}")
#   set(EXAMPLE_LIBS "-L${LOOPTOOLS_LIB_PATH} -looptools -l${LFORTRAN} ${EXAMPLE_LIBS}")
#   set(EXAMPLE_RPATHS "-Wl,-rpath,${LOOPTOOLS_LIB_PATH} ${EXAMPLE_RPATHS}")
# endif(LOOPTOOLS)
# #
# #set(EXAMPLE_CXXFLAGS "-I${FH_INC} ${EXAMPLE_CXXFLAGS}")
# #set(EXAMPLE_LIBS "-L${FH_LIB} -lFH ${EXAMPLE_LIBS}")
# #set(EXAMPLE_RPATHS "-Wl,-rpath,${FH_LIB} ${EXAMPLE_RPATHS}")
# #
# set(EXAMPLE_NOMCMC_CXXFLAGS "${EXAMPLE_CXXFLAGS}")
# set(EXAMPLE_NOMCMC_LIBS "${EXAMPLE_LIBS}")
# set(EXAMPLE_NOMCMC_RPATHS "${EXAMPLE_RPATHS}")
# if(MPICXX)
#   set(EXAMPLE_MCMC_CXX "${MPI_CXX_COMPILER}")
#   set(EXAMPLE_CXXFLAGS "-D_MPI ${EXAMPLE_CXXFLAGS}")
# else(MPICXX)
#   set(EXAMPLE_MCMC_CXX "${CMAKE_CXX_COMPILER}")
# endif(MPICXX)
# if(NOT NOMCMC)
#   set(EXAMPLE_CXXFLAGS "-I${BAT_INCLUDE_PATH} ${EXAMPLE_CXXFLAGS}")
#   set(EXAMPLE_LIBS "-L${BAT_LIB_PATH} -lBATmodels -lBAT ${EXAMPLE_LIBS}")
#   set(EXAMPLE_RPATHS "-Wl,-rpath,${BAT_LIB_PATH} ${EXAMPLE_RPATHS}")
#   set(EXAMPLE_NOMCMC_CXXFLAGS "${EXAMPLE_CXXFLAGS}")
#   set(EXAMPLE_NOMCMC_LIBS "${EXAMPLE_LIBS}")
#   set(EXAMPLE_NOMCMC_RPATHS "${EXAMPLE_RPATHS}")
# endif(NOT NOMCMC)
# configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/LibMode_config/Makefile.in"
#                "${CMAKE_CURRENT_BINARY_DIR}/examples/LibMode_config/Makefile" @ONLY)
# configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/LibMode_config/libmode_config.cpp"
#                "${CMAKE_CURRENT_BINARY_DIR}/examples/LibMode_config/libmode_config.cpp" @ONLY)
# configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/LibMode_header/Makefile.in"
#                "${CMAKE_CURRENT_BINARY_DIR}/examples/LibMode_header/Makefile" @ONLY)
# configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/LibMode_header/libmode_header.cpp"
#                "${CMAKE_CURRENT_BINARY_DIR}/examples/LibMode_header/libmode_header.cpp" @ONLY)
# configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/EventGeneration/Makefile.in"
#                "${CMAKE_CURRENT_BINARY_DIR}/examples/EventGeneration/Makefile" @ONLY)
# configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/EventGeneration/EventGeneration.cpp"
#                "${CMAKE_CURRENT_BINARY_DIR}/examples/EventGeneration/EventGeneration.cpp" @ONLY)
# file(GLOB CONF_FILES ${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/config/*.conf)
# foreach(_confFile ${CONF_FILES})
#   get_filename_component(_confFileName ${_confFile} NAME)
#   configure_file("${_confFile}" 
#                  "${CMAKE_CURRENT_BINARY_DIR}/examples/config/${_confFileName}" COPYONLY)
# endforeach(_confFile)
# file(GLOB INPUT_FILES ${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/config/input/*.root)
# foreach(_inputFile ${INPUT_FILES})
#   get_filename_component(_inputFileName ${_inputFile} NAME)
#   configure_file("${_inputFile}" 
#                  "${CMAKE_CURRENT_BINARY_DIR}/examples/config/input/${_inputFileName}" COPYONLY)
# endforeach(_inputFile)

# if(NOT NOMCMC)
#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/MonteCarloMode/Makefile.in"
#                  "${CMAKE_CURRENT_BINARY_DIR}/examples/MonteCarloMode/Makefile" @ONLY)
#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/MonteCarloMode/MCMC.cpp"
#                  "${CMAKE_CURRENT_BINARY_DIR}/examples/MonteCarloMode/MCMC.cpp" @ONLY)
#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/MonteCarloMode/MonteCarlo.conf"
#                  "${CMAKE_CURRENT_BINARY_DIR}/examples/MonteCarloMode/MonteCarlo.conf" COPYONLY)

#   configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/myModel/Makefile.in"
#                  "${CMAKE_CURRENT_BINARY_DIR}/examples/myModel/Makefile" @ONLY)
#   set(_myDirs . config src)
#   foreach(_myDir ${_myDirs})
#     set(_myExts h cpp conf)
#     foreach(_myExt ${_myExts})
#       file(GLOB _myFiles ${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/examples-src/myModel/${_myDir}/*.${_myExt})
#       foreach(_myFile ${_myFiles})
#         get_filename_component(_myFileName ${_myFile} NAME)
#         configure_file("${_myFile}" 
#                        "${CMAKE_CURRENT_BINARY_DIR}/examples/myModel/${_myDir}/${_myFileName}" COPYONLY)
#         #message(STATUS "${_myFile}")
#       endforeach(_myFile)
#     endforeach(_myExt)
#   endforeach(_myDir)
# endif(NOT NOMCMC)
# message(STATUS "Generated example codes in examples/")

# file(GLOB INPUT_FILES ${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/InputFiles/THDM/tabs/*.dat)
# foreach(_inputFile ${INPUT_FILES})
#     get_filename_component(_inputFileName ${_inputFile} NAME)
#     configure_file("${_inputFile}"
#                    "${CMAKE_CURRENT_BINARY_DIR}/InputFiles/THDM/tabs/${_inputFileName}" COPYONLY)
# endforeach(_inputFile)

message(STATUS "CMAKE_INSTALL_PREFIX has been set to ${CMAKE_INSTALL_PREFIX}")

# make uninstall
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/Packaging/etc/cmake_uninstall.cmake.in"
               "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake" @ONLY)
add_custom_target(uninstall COMMAND ${CMAKE_COMMAND} 
                  -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake)


# Optional HEPfit-specific regression tests; BAT owns the sampler/statistics tests.
option(HEPFIT_BUILD_PT_TESTS "Build HEPfit Parallel Tempering integration tests" OFF)
set(HEPFIT_DIAGNOSTICS_PYTHON "" CACHE FILEPATH "Python with bat_MPI diagnostics dependencies installed")
set(HEPFIT_BAT_SOURCE_DIR "" CACHE PATH "bat_MPI source containing diagnostics/analyze_mcmc.py")
if(HEPFIT_BUILD_PT_TESTS)
  enable_testing()
  set(_proposal_resume_test_option "")
  if(HEPFIT_BAT_HAS_PROPOSAL_RESUME)
    set(_proposal_resume_test_option --expect-resume)
  endif()
  set(_rvalue_history_test_option "")
  if(HEPFIT_BAT_HAS_RESUME_RVALUE_HISTORY)
    set(_rvalue_history_test_option --expect-rvalue-history)
  endif()
  add_executable(HEPfitFlatIntervalsConfigTest InputParser/tests/flat_intervals_config_test.cpp
    Observables/src/ModelParameter.cpp)
  target_include_directories(HEPfitFlatIntervalsConfigTest PRIVATE Observables/src ${BOOST_INC})
  add_test(NAME HEPfit_flat_intervals_config COMMAND HEPfitFlatIntervalsConfigTest)
  add_executable(HEPfitPTConfigTest MonteCarlo/tests/pt_config_test.cpp)
  target_include_directories(HEPfitPTConfigTest PRIVATE MonteCarlo/src)
  add_test(NAME HEPfit_PT_config COMMAND HEPfitPTConfigTest)
  add_executable(HEPfitWarmupConfigTest MonteCarlo/tests/warmup_config_test.cpp)
  target_include_directories(HEPfitWarmupConfigTest PRIVATE MonteCarlo/src)
  add_test(NAME HEPfit_warmup_config COMMAND HEPfitWarmupConfigTest)
  add_executable(HEPfitProposalConfigTest MonteCarlo/tests/proposal_config_test.cpp)
  target_include_directories(HEPfitProposalConfigTest PRIVATE MonteCarlo/src)
  add_test(NAME HEPfit_proposal_config COMMAND HEPfitProposalConfigTest)
  if(HEPFIT_BAT_HAS_DISJOINT_FLAT_PRIOR AND HEPFIT_BAT_HAS_PT AND MPIBAT AND HEPFIT_DIAGNOSTICS_PYTHON)
    set(_interval_jump_test_option "")
    if(HEPFIT_BAT_HAS_INTERVAL_JUMPS)
      set(_interval_jump_test_option --expect-interval-jumps)
    endif()
    set(_gap_fill_test_option "")
    if(HEPFIT_BAT_HAS_PT_GAP_FILL)
      set(_gap_fill_test_option --expect-gap-fill)
    endif()
    set(_proposal_transform_test_option "")
    if(HEPFIT_BAT_HAS_PROPOSAL_TRANSFORMS)
      set(_proposal_transform_test_option --expect-proposal-transforms)
    endif()
    add_test(NAME HEPfit_disjoint_prior COMMAND ${HEPFIT_DIAGNOSTICS_PYTHON}
      ${CMAKE_SOURCE_DIR}/MonteCarlo/tests/test_disjoint_prior.py
      --analysis $<TARGET_FILE:analysis> --mpiexec ${MPIEXEC_EXECUTABLE} "--mpi-flags=${MPIEXEC_PREFLAGS}"
      ${_interval_jump_test_option} ${_gap_fill_test_option}
      ${_proposal_transform_test_option})
    set_tests_properties(HEPfit_disjoint_prior PROPERTIES TIMEOUT 240 RUN_SERIAL TRUE
      ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
  endif()
  if(HEPFIT_BAT_HAS_PT_TEMPERATURE_ADAPTATION AND MPIBAT AND HEPFIT_DIAGNOSTICS_PYTHON AND HEPFIT_BAT_SOURCE_DIR)
    set(_pt_reseed_test_option "")
    if(HEPFIT_BAT_HAS_PT_RESEEDING)
      set(_pt_reseed_test_option --expect-reseed)
    endif()
    add_test(NAME HEPfit_temperature_adaptation COMMAND ${HEPFIT_DIAGNOSTICS_PYTHON}
      ${CMAKE_SOURCE_DIR}/MonteCarlo/tests/test_temperature_adaptation.py
      --analysis $<TARGET_FILE:analysis> --bat-source ${HEPFIT_BAT_SOURCE_DIR}
      --mpiexec ${MPIEXEC_EXECUTABLE} "--mpi-flags=${MPIEXEC_PREFLAGS}" ${_proposal_resume_test_option}
      ${_pt_reseed_test_option})
    set_tests_properties(HEPfit_temperature_adaptation PROPERTIES TIMEOUT 180 RUN_SERIAL TRUE
      ENVIRONMENT "MPLCONFIGDIR=${CMAKE_BINARY_DIR}/diagnostics-mpl;XDG_CACHE_HOME=${CMAKE_BINARY_DIR}/diagnostics-cache;PYTHONDONTWRITEBYTECODE=1")
  endif()
  if(HEPFIT_BAT_HAS_PT AND MPIBAT AND HEPFIT_DIAGNOSTICS_PYTHON AND HEPFIT_BAT_SOURCE_DIR)
    set(_pt_streaming_test_option "")
    if(HEPFIT_BAT_HAS_PT_STREAMING)
      set(_pt_streaming_test_option --expect-streaming)
    endif()
    add_test(NAME HEPfit_PT_integration COMMAND ${HEPFIT_DIAGNOSTICS_PYTHON}
      ${CMAKE_SOURCE_DIR}/MonteCarlo/tests/test_pt_integration.py
      --analysis $<TARGET_FILE:analysis> --bat-source ${HEPFIT_BAT_SOURCE_DIR}
      --mpiexec ${MPIEXEC_EXECUTABLE} "--mpi-flags=${MPIEXEC_PREFLAGS}" ${_pt_streaming_test_option})
    set_tests_properties(HEPfit_PT_integration PROPERTIES TIMEOUT 180 RUN_SERIAL TRUE
      ENVIRONMENT "MPLCONFIGDIR=${CMAKE_BINARY_DIR}/diagnostics-mpl;XDG_CACHE_HOME=${CMAKE_BINARY_DIR}/diagnostics-cache;PYTHONDONTWRITEBYTECODE=1")
    if(HEPFIT_BAT_HAS_CONVERGENCE_CHECKS)
      set(_settling_output_test_option "")
      if(NOT HEPFIT_BAT_HAS_FAILED_SETTLING_OUTPUT)
        set(_settling_output_test_option --legacy-settling)
      endif()
      if(HEPFIT_BAT_HAS_TARGET_CONVERGENCE)
        add_test(NAME HEPfit_target_convergence COMMAND ${HEPFIT_DIAGNOSTICS_PYTHON}
          ${CMAKE_SOURCE_DIR}/MonteCarlo/tests/test_target_convergence.py
          --analysis $<TARGET_FILE:analysis> --mpiexec ${MPIEXEC_EXECUTABLE} "--mpi-flags=${MPIEXEC_PREFLAGS}"
          ${_settling_output_test_option})
        set_tests_properties(HEPfit_target_convergence PROPERTIES TIMEOUT 240 RUN_SERIAL TRUE
          ENVIRONMENT "MPLCONFIGDIR=${CMAKE_BINARY_DIR}/diagnostics-mpl;XDG_CACHE_HOME=${CMAKE_BINARY_DIR}/diagnostics-cache;PYTHONDONTWRITEBYTECODE=1")
      endif()
      add_test(NAME HEPfit_rank_convergence COMMAND ${HEPFIT_DIAGNOSTICS_PYTHON}
        ${CMAKE_SOURCE_DIR}/MonteCarlo/tests/test_convergence.py
        --analysis $<TARGET_FILE:analysis> --mpiexec ${MPIEXEC_EXECUTABLE} "--mpi-flags=${MPIEXEC_PREFLAGS}"
        ${_settling_output_test_option})
      set_tests_properties(HEPfit_rank_convergence PROPERTIES TIMEOUT 180 RUN_SERIAL TRUE
        ENVIRONMENT "MPLCONFIGDIR=${CMAKE_BINARY_DIR}/diagnostics-mpl;XDG_CACHE_HOME=${CMAKE_BINARY_DIR}/diagnostics-cache;PYTHONDONTWRITEBYTECODE=1")
    endif()
    if(HEPFIT_BAT_HAS_STAGED_WARMUP AND HEPFIT_BAT_HAS_SMOOTH_ADAPTATION)
      set(_chain_reseed_test_option "")
      if(HEPFIT_BAT_HAS_CHAIN_RESEEDING)
        set(_chain_reseed_test_option --expect-chain-reseed)
      endif()
      add_test(NAME HEPfit_warmup_integration COMMAND ${HEPFIT_DIAGNOSTICS_PYTHON}
        ${CMAKE_SOURCE_DIR}/MonteCarlo/tests/test_warmup_integration.py
        --analysis $<TARGET_FILE:analysis> --bat-source ${HEPFIT_BAT_SOURCE_DIR}
        --mpiexec ${MPIEXEC_EXECUTABLE} "--mpi-flags=${MPIEXEC_PREFLAGS}" ${_pt_streaming_test_option}
        ${_chain_reseed_test_option})
      set_tests_properties(HEPfit_warmup_integration PROPERTIES TIMEOUT 240 RUN_SERIAL TRUE
        ENVIRONMENT "MPLCONFIGDIR=${CMAKE_BINARY_DIR}/diagnostics-mpl;XDG_CACHE_HOME=${CMAKE_BINARY_DIR}/diagnostics-cache;PYTHONDONTWRITEBYTECODE=1")
      if(HEPFIT_BAT_HAS_PROPOSAL_CACHE)
        add_test(NAME HEPfit_proposal_integration COMMAND ${HEPFIT_DIAGNOSTICS_PYTHON}
          ${CMAKE_SOURCE_DIR}/MonteCarlo/tests/test_proposal_integration.py
          --analysis $<TARGET_FILE:analysis> --bat-source ${HEPFIT_BAT_SOURCE_DIR}
          --mpiexec ${MPIEXEC_EXECUTABLE} "--mpi-flags=${MPIEXEC_PREFLAGS}" ${_pt_streaming_test_option} ${_proposal_resume_test_option} ${_rvalue_history_test_option})
        set_tests_properties(HEPfit_proposal_integration PROPERTIES TIMEOUT 240 RUN_SERIAL TRUE
          ENVIRONMENT "MPLCONFIGDIR=${CMAKE_BINARY_DIR}/diagnostics-mpl;XDG_CACHE_HOME=${CMAKE_BINARY_DIR}/diagnostics-cache;PYTHONDONTWRITEBYTECODE=1")
      endif()
    endif()
  endif()
endif()
