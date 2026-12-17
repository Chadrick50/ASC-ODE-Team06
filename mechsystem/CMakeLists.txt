add_executable (test_mechsystem mass_spring.cpp)

add_executable (pendulum_constraint pendulum_constraint.cpp)

add_executable (pendulum_dae pendulum_dae.cpp)

add_executable (chain_verlet chain_verlet.cpp)

find_package(Python 3.8 COMPONENTS Interpreter Development REQUIRED)

execute_process(
  COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE PYBIND11_DIR)
list(APPEND CMAKE_PREFIX_PATH "${PYBIND11_DIR}")
find_package(pybind11 CONFIG REQUIRED)

pybind11_add_module(mass_spring bind_mass_spring.cpp)

