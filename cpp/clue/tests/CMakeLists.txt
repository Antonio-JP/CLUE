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
# Reproducer of a QolDDer bug (controlled gates give wrong states in a long-used diagram): it fails until QolDDer
# is fixed, so it is disabled. Run build/tests/CLUE_QolDDer_Gates_Tests directly, and enable it once it passes.
ADD_TEST_EXECUTABLE(QolDDer_Gates_Tests)
set_tests_properties(QolDDer_Gates_Tests PROPERTIES DISABLED TRUE)