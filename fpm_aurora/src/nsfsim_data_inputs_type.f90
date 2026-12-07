module nsfsim_data_inputs_type
  use iso_c_binding

  implicit none

  type, bind(C) :: inputs_type
     integer(c_int) :: key_mat_size = 0
     type(c_ptr) :: key_mat


     integer(c_int) :: vec_mat_size = 0
     type(c_ptr) :: vec_mat

  end type inputs_type
end module nsfsim_data_inputs_type
