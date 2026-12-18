# dupme_gcmc: Production Multi-Species DU-PME GCMC & SACP Engine
cmake_minimum_required(VERSION 3.16)
project(dupme_gcmc VERSION 1.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(dupme_gcmc
  src/main.cpp
  src/config.cpp
  src/system.cpp
  src/pme.cpp
  src/recip.cpp
  src/engine.cpp
  src/selftest.cpp
  src/bench.cpp)

target_include_directories(dupme_gcmc PRIVATE src)
target_include_directories(dupme_gcmc SYSTEM PRIVATE third_party/pocketfft)
# Single-threaded FFTs; cache FFT plans between calls (thread-safe across replica threads).
target_compile_definitions(dupme_gcmc PRIVATE POCKETFFT_NO_MULTITHREADING POCKETFFT_CACHE_SIZE=16)

find_package(Threads REQUIRED)
target_link_libraries(dupme_gcmc PRIVATE Threads::Threads)

if(MSVC)
  # Strict IEEE-754 semantics: /fp:precise, never /fp:fast.
  target_compile_options(dupme_gcmc PRIVATE /W4 /fp:precise /permissive- /EHsc /bigobj
    $<$<CONFIG:Release>:/O2>)
  target_compile_definitions(dupme_gcmc PRIVATE _CRT_SECURE_NO_WARNINGS _USE_MATH_DEFINES)
else()
  target_compile_options(dupme_gcmc PRIVATE -Wall -Wextra -fno-fast-math)
endif()

foreach(cfg "" _DEBUG _RELEASE _RELWITHDEBINFO _MINSIZEREL)
  set_target_properties(dupme_gcmc PROPERTIES RUNTIME_OUTPUT_DIRECTORY${cfg} ${CMAKE_BINARY_DIR}/bin)
endforeach()

include(GNUInstallDirs)
install(TARGETS dupme_gcmc RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY fixtures/ DESTINATION ${CMAKE_INSTALL_DATADIR}/dupme_gcmc/fixtures)

include(CTest)
if(BUILD_TESTING)
  add_test(NAME selftest COMMAND dupme_gcmc selftest)
endif()
