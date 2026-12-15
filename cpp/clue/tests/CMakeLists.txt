# Macro for doing the process for a new test file
macro(ADD_TEST_EXECUTABLE testname)
    add_executable(${PROJECT_NAME}_${testname}
                    ${CMAKE_CURRENT_SOURCE_DIR}/${testname}.cpp)
    target_link_libraries(${PROJECT_NAME}_${testname} PRIVATE ${PROJECT_NAME})
    add_test(NAME ${testname} COMMAND ${PROJECT_NAME}_${testname})
endmacro()

ADD_TEST_EXECUTABLE(LA_Subspace_Tests)
ADD_TEST_EXECUTABLE(LA_Vector_Tests)
ADD_TEST_EXECUTABLE(RF_Tests)
ADD_TEST_EXECUTABLE(LA_LIMDD_Tests)
# The LIMDD tests compare a benchmark circuit with mqt-core's simulation
target_compile_definitions(${PROJECT_NAME}_LA_LIMDD_Tests PRIVATE
                           CLUE_CIRCUITS_DIR="${PROJECT_SOURCE_DIR}/../../tests/quantum/circuits")
# Regression test of a QolDDer bug (controlled gates gave wrong states in a long-used diagram), at the default
# scalar threshold and at 1e-16, where the bug showed most
ADD_TEST_EXECUTABLE(QolDDer_Gates_Tests)
add_test(NAME QolDDer_Gates_Tests_threshold_1e-16 COMMAND ${PROJECT_NAME}_QolDDer_Gates_Tests 1e-16)