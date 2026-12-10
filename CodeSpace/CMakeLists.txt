cmake_minimum_required(VERSION 3.20)
project(H3LAnalysisToolkit VERSION 0.3.0 LANGUAGES CXX)

# ROOT's compiler standard and ABI are part of the analysis environment.
find_package(ROOT 6.30 REQUIRED COMPONENTS
  Core RIO Tree TreePlayer Hist Graf Gpad Physics MathCore Matrix
  Minuit2 ROOTDataFrame RooFit RooFitCore)
if(NOT CMAKE_CXX_STANDARD)
  if(DEFINED ROOT_CXX_STANDARD)
    set(CMAKE_CXX_STANDARD ${ROOT_CXX_STANDARD})
  else()
    set(CMAKE_CXX_STANDARD 17)
  endif()
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
# Conda can list ROOT's prefix as an implicit compiler include directory. Make
# ROOT headers explicit so reconfiguration does not discard them for rootcling.
include_directories(${ROOT_INCLUDE_DIRS})
foreach(root_include IN LISTS ROOT_INCLUDE_DIRS)
  add_compile_options("-I${root_include}")
endforeach()
option(H3L_DISABLE_LIBCPP_AVAILABILITY "Work around mixed Conda Clang/libc++ availability annotations" OFF)
if(H3L_DISABLE_LIBCPP_AVAILABILITY)
  add_compile_definitions(_LIBCPP_DISABLE_AVAILABILITY)
endif()

find_path(H3L_JSON_INCLUDE_DIR nlohmann/json.hpp HINTS ${ROOT_INCLUDE_DIRS})
if(NOT H3L_JSON_INCLUDE_DIR)
  message(FATAL_ERROR "Missing nlohmann/json.hpp; install nlohmann_json in the ROOT environment")
endif()

add_library(h3l_analysis SHARED
  src/cpp/analysis/AnalysisEngine.cxx
  src/cpp/binning/BinPlanBuilder.cxx
  src/cpp/integrated_yield/IntegratedYield.cxx
  src/cpp/analysis/WorkflowRunner.cxx
  entrypoints/ProcessWP.C
  third_party/alipwg/AliPWGFunc.cxx)
target_include_directories(h3l_analysis PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>
  ${H3L_JSON_INCLUDE_DIR})
target_link_libraries(h3l_analysis PUBLIC
  ROOT::Core ROOT::RIO ROOT::Tree ROOT::TreePlayer ROOT::Hist ROOT::Graf
  ROOT::Gpad ROOT::Physics ROOT::MathCore ROOT::Matrix ROOT::Minuit2
  ROOT::ROOTDataFrame ROOT::RooFit ROOT::RooFitCore)

# The reference implementation and its ROOT dictionary are compiled once.
ROOT_GENERATE_DICTIONARY(G__H3LReference
  ${CMAKE_CURRENT_SOURCE_DIR}/third_party/alipwg/AliPWGFunc.h
  MODULE h3l_analysis LINKDEF ${CMAKE_CURRENT_SOURCE_DIR}/cmake/ReferenceLinkDef.h)

add_executable(h3l-analysis src/cpp/main.cxx)
target_link_libraries(h3l-analysis PRIVATE h3l_analysis)
set_target_properties(h3l_analysis h3l-analysis PROPERTIES
  INSTALL_RPATH_USE_LINK_PATH TRUE)
if(APPLE)
  set_target_properties(h3l-analysis PROPERTIES INSTALL_RPATH "@loader_path/../lib;${ROOT_LIBRARY_DIR}")
else()
  set_target_properties(h3l-analysis PROPERTIES INSTALL_RPATH "$ORIGIN/../lib;${ROOT_LIBRARY_DIR}")
endif()
set_target_properties(h3l_analysis PROPERTIES INSTALL_RPATH "${ROOT_LIBRARY_DIR}")
include(GNUInstallDirs)
install(TARGETS h3l_analysis h3l-analysis
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES
  ${CMAKE_CURRENT_BINARY_DIR}/libh3l_analysis_rdict.pcm
  ${CMAKE_CURRENT_BINARY_DIR}/libh3l_analysis.rootmap
  DESTINATION ${CMAKE_INSTALL_LIBDIR} OPTIONAL)
install(DIRECTORY include/h3l DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  FILES_MATCHING PATTERN "*.h" PATTERN "*.hpp")
install(DIRECTORY third_party/alipwg DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/third_party
  FILES_MATCHING PATTERN "*.h")

include(CTest)
if(BUILD_TESTING)
  add_executable(h3l-path-test tests/test_portable_paths.cxx)
  target_include_directories(h3l-path-test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
  add_test(NAME portable_macro_paths COMMAND h3l-path-test)
  add_test(NAME compiled_cli_help COMMAND h3l-analysis --help)
  add_test(NAME compiled_missing_config COMMAND h3l-analysis /h3l/nonexistent-config.json)
  set_tests_properties(compiled_missing_config PROPERTIES WILL_FAIL TRUE)
endif()
