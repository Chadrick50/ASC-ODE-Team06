cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

set (CMAKE_CXX_STANDARD 20)

include(FetchContent)
FetchContent_Declare(Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG v3.5.4)
FetchContent_MakeAvailable(Catch2)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)

add_subdirectory (mechsystem)

add_executable (test_mass_spring demos/test_mass_spring.cpp)
target_link_libraries (test_mass_spring PUBLIC nanoblas)

add_executable (test_RC_circuit demos/test_RC_circuit.cpp)
target_link_libraries (test_RC_circuit PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

add_executable (convergence_study demos/convergence_study.cpp)
target_link_libraries (convergence_study PUBLIC nanoblas)

add_executable (rc_circuit_study demos/rc_circuit_study.cpp)
target_link_libraries (rc_circuit_study PUBLIC nanoblas)
add_executable(demo_nonlinear demos/autodiff_nonlinear_test/demo_nonlinear.cpp)
target_link_libraries(demo_nonlinear PUBLIC nanoblas)

add_executable(demo_legendre demos/legendre_test/demo_legendre.cpp)
target_link_libraries(demo_legendre PUBLIC nanoblas)

add_executable(demo_pendulum demos/pendulum_test/demo_pendulum.cpp)
target_link_libraries(demo_pendulum PUBLIC nanoblas)

add_executable (rk_convergence_study demos/rk_convergence_study.cpp)
target_link_libraries (rk_convergence_study PUBLIC nanoblas)

add_executable (rk_comparison demos/rk_comparison.cpp)
target_link_libraries (rk_comparison PUBLIC nanoblas)

add_executable (gauss_points demos/gauss_points.cpp)
target_link_libraries (gauss_points PUBLIC nanoblas)

add_executable (pendulum_energy demos/pendulum_energy.cpp)
target_link_libraries (pendulum_energy PUBLIC nanoblas)

enable_testing()
add_executable(tests tests/testConvergence.cpp tests/testButcher.cpp tests/testGaussPoints.cpp tests/testConstraint.cpp)
target_link_libraries(tests PRIVATE nanoblas Catch2::Catch2WithMain)

add_executable(adaptive_test demos/chapter20_tests/adaptive_test.cpp)
target_link_libraries(adaptive_test PUBLIC nanoblas)

add_executable(rk_order_test demos/chapter20_tests/rk_order_test.cpp)
target_link_libraries(adaptive_test PUBLIC nanoblas)

add_executable(arenstorf_test demos/chapter20_tests/arenstorf_test.cpp)
target_link_libraries(arenstorf_test PUBLIC nanoblas)

add_executable(oregonator_test demos/chapter20_tests/oregonator_test.cpp)
target_link_libraries(oregonator_test PUBLIC nanoblas)

add_executable(oregonator_implicit_test demos/chapter20_tests/oregonator_implicit_test.cpp)
target_link_libraries(oregonator_implicit_test PUBLIC nanoblas)

include(CTest)
include(Catch)
catch_discover_tests(tests)
