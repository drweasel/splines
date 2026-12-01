cmake_minimum_required(VERSION 3.10)

add_executable(unit_tests
  natural_spline_test.cpp
  bezier_spline_test.cpp
  polynomials_test.cpp
  zeros_test.cpp
  util_test.cpp
  )

target_link_libraries(unit_tests PRIVATE Splines Catch2::Catch2 Catch2WithMain)

include(Catch)
catch_discover_tests(unit_tests)

