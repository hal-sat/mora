add_executable(test_mora test_mora.cpp)
target_link_libraries(test_mora PRIVATE mora_lib)

foreach(case half_space two_layers low_velocity_layer close_pair
             elastic_limit viscoelastic attenuated_crossing
             medium_response max_modes ellipticity
             frequency_dependent_q)
  add_test(NAME ${case} COMMAND test_mora ${case})
endforeach()
