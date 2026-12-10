cmake_minimum_required(VERSION 3.13.4)
find_package(deal.II 9.5 REQUIRED HINTS ${DEAL_II_DIR} $ENV{DEAL_II_DIR})
deal_ii_initialize_cached_variables()
project(solidos LANGUAGES CXX)
# CHOLMOD y UMFPACK de SuiteSparse (paquete libsuitesparse-dev, ya instalado con libdeal.ii-dev) para rapido_solidos.h
find_library(CHOLMOD_LIB cholmod REQUIRED)
find_library(UMFPACK_LIB umfpack REQUIRED)
find_package(Threads REQUIRED)
# Conducción transitoria en los sólidos con la refrigeración por agua de §10 (--agua ninguna: sin agua)
add_executable(conduccion_solidos_agua conduccion_solidos_agua.cc)
target_compile_features(conduccion_solidos_agua PRIVATE cxx_std_17)
deal_ii_setup_target(conduccion_solidos_agua)
# set_property en vez de target_link_libraries: no choca con la forma que use deal_ii_setup_target
set_property(TARGET conduccion_solidos_agua APPEND PROPERTY LINK_LIBRARIES ${CHOLMOD_LIB} ${UMFPACK_LIB} Threads::Threads)
