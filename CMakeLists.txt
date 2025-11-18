cmake_minimum_required(VERSION 3.22)
project(hausdorff)

set(CMAKE_CXX_STANDARD 14)

# Rutas de tus propios headers
include_directories(
        .
        IO
        Logs
        K2tree
        Util
)

# ==== LIBRERÍA libcds ====
# Toma automáticamente todos los .cpp de libcds
file(GLOB_RECURSE LIBCDS_SRC
        ${CMAKE_SOURCE_DIR}/libcds/src/*.cpp
)

# Crea una librería estática llamada "cds"
add_library(cds STATIC ${LIBCDS_SRC})

# Rutas de include de libcds
target_include_directories(cds PUBLIC
        ${CMAKE_SOURCE_DIR}/libcds/include
)

# ==== EJECUTABLE hausdorff ====
add_executable(hausdorff
        K2tree/K2tree.cpp
        Util/Factory.cpp
        Util/Point.cpp
        Util/TimeMesure.cpp
        utils.cpp
        ryu-kamata.cpp
        main.cpp
        K2tree/HausdorffNutanon.h
        K2tree/HausdorffHDK3.h
        K2tree/HausdorffNaive.h
        K2tree/HausdorffRomero.h
        K2tree/HausdorffTaha.h
        K2tree/HausdorffNutanon.cpp
        K2tree/HausdorffNaive.cpp
        K2tree/HausdorffTaha.cpp
        K2tree/HausdorffHDK3.cpp
        K2tree/HausdorffRomero.cpp
        K2tree/common.h
)

# Vincula tu ejecutable con la librería cds
target_link_libraries(hausdorff PRIVATE cds)
