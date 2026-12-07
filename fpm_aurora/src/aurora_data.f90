module nsfsim_data_module
  use iso_c_binding
  use array_container_module, only: ac_hash_table
  use aurora_atomic_ledger, only: ledger_stop
  implicit none
  private
  public :: nsfsim_data, nsfsim_data_init, nsfsim_data_free

  type :: nsfsim_data_type
     type(ac_hash_table) :: inputs
  end type
  type(nsfsim_data_type), target, save :: nsfsim_data

  interface
     subroutine adapter_free() bind(C, name="aurora_nsfsim_free")
     end subroutine
  end interface
contains
  subroutine nsfsim_data_init() bind(C, name="nsfsim_data_init")
    call nsfsim_data_free()
    call nsfsim_data%inputs%init()
  end subroutine

  subroutine nsfsim_data_free() bind(C, name="nsfsim_data_free")
    call adapter_free()
    call ledger_stop()
    if (nsfsim_data%inputs%is_init) call nsfsim_data%inputs%free()
  end subroutine
end module
