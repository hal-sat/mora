add_executable(test_swd_delta test_swd_delta.cpp)
target_link_libraries(test_swd_delta PRIVATE swd_delta_lib)

foreach(case half_space two_layers low_velocity_layer close_pair
             elastic_limit viscoelastic attenuated_crossing
             medium_response max_modes ellipticity)
  add_test(NAME ${case} COMMAND test_swd_delta ${case})
endforeach()
