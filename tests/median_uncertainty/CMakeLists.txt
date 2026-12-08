cmake_minimum_required(VERSION 3.22)
project(MedianUncertaintyRegression LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
get_filename_component(MYANALYSIS_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Tree Graf Gpad Gui Spectrum MathMore Minuit MathCore EG GenVector)
add_executable(median_uncertainty_probe probe.cpp "${MYANALYSIS_ROOT}/common/src/mip_fit.cpp" "${MYANALYSIS_ROOT}/common/src/hodo.cpp")
target_include_directories(median_uncertainty_probe PRIVATE "${MYANALYSIS_ROOT}/common/include" ${ROOT_INCLUDE_DIRS})
target_link_libraries(median_uncertainty_probe PRIVATE ${ROOT_LIBRARIES})
target_compile_options(median_uncertainty_probe PRIVATE -ffunction-sections -fdata-sections)
target_link_options(median_uncertainty_probe PRIVATE -Wl,--gc-sections)
set_target_properties(median_uncertainty_probe PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
add_library(median_writer_compile OBJECT
 "${MYANALYSIS_ROOT}/calibration/src/BH2_HDPRM.cpp" "${MYANALYSIS_ROOT}/calibration/src/BHT_HDPRM.cpp"
 "${MYANALYSIS_ROOT}/calibration/src/CVC_HDPRM.cpp" "${MYANALYSIS_ROOT}/calibration/src/T1_HDPRM.cpp"
 "${MYANALYSIS_ROOT}/calibration/src/SAC3_HDPRM.cpp" "${MYANALYSIS_ROOT}/calibration/src/HTOF_Calib.cpp"
 "${MYANALYSIS_ROOT}/calibration/src/BH2_MIP_PREVIEW.cpp" "${MYANALYSIS_ROOT}/calibration/src/HODO_FIT_PREVIEW.cpp")
target_include_directories(median_writer_compile PRIVATE "${MYANALYSIS_ROOT}/common/include" ${ROOT_INCLUDE_DIRS})

add_library(median_preview_common OBJECT
 "${MYANALYSIS_ROOT}/common/src/mip_fit.cpp"
 "${MYANALYSIS_ROOT}/common/src/hodo.cpp"
 "${MYANALYSIS_ROOT}/common/src/ana_helper.cpp"
 "${MYANALYSIS_ROOT}/common/src/progress_bar.cpp"
 "${MYANALYSIS_ROOT}/common/src/d5_helper.cpp"
 "${MYANALYSIS_ROOT}/common/src/opg_helper.cpp"
 "${MYANALYSIS_ROOT}/common/src/dcana.cpp")
target_include_directories(median_preview_common PRIVATE "${MYANALYSIS_ROOT}/common/include" ${ROOT_INCLUDE_DIRS})
target_compile_options(median_preview_common PRIVATE -ffunction-sections -fdata-sections)
foreach(name BH2_MIP_PREVIEW HODO_FIT_PREVIEW)
 add_executable(median_${name} "${MYANALYSIS_ROOT}/calibration/src/${name}.cpp" $<TARGET_OBJECTS:median_preview_common>)
 target_include_directories(median_${name} PRIVATE "${MYANALYSIS_ROOT}/common/include" ${ROOT_INCLUDE_DIRS})
 target_link_libraries(median_${name} PRIVATE ${ROOT_LIBRARIES})
 target_link_options(median_${name} PRIVATE -Wl,--gc-sections)
 set_target_properties(median_${name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
endforeach()


# Deployable executables remain entirely below this test build directory.
# No output is written to the source checkout's bin/ or .build/.
foreach(name BH2_HDPRM BHT_HDPRM CVC_HDPRM T1_HDPRM SAC3_HDPRM HTOF_Calib)
 add_executable(median_${name} "${MYANALYSIS_ROOT}/calibration/src/${name}.cpp" $<TARGET_OBJECTS:median_preview_common>)
 target_include_directories(median_${name} PRIVATE "${MYANALYSIS_ROOT}/common/include" ${ROOT_INCLUDE_DIRS})
 target_link_libraries(median_${name} PRIVATE ${ROOT_LIBRARIES})
 target_link_options(median_${name} PRIVATE -Wl,--gc-sections)
 set_target_properties(median_${name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
endforeach()
