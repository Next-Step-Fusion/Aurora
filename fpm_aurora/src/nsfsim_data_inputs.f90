module nsfsim_data_inputs
  use iso_c_binding

  use nsfsim_data_inputs_type

  use array_container_module
  use nsfsim_data_module, only: nsfsim_data

  implicit none
  public

  interface nsfsim_data_inputs_insert_array !NOTE: this dispatch doesn't work
     module procedure nsfsim_data_inputs_insert_array_1d_integer
     module procedure nsfsim_data_inputs_insert_array_1d_real
     module procedure nsfsim_data_inputs_insert_array_2d_integer
     module procedure nsfsim_data_inputs_insert_array_2d_real
  end interface nsfsim_data_inputs_insert_array

  interface nsfsim_data_inputs_assign
     module procedure nsfsim_data_inputs_assign_integer
     module procedure nsfsim_data_inputs_assign_real
  end interface nsfsim_data_inputs_assign

  interface nsfsim_data_inputs_element
     module procedure nsfsim_data_inputs_element_1d_integer
     module procedure nsfsim_data_inputs_element_1d_real
     module procedure nsfsim_data_inputs_element_2d_integer
     module procedure nsfsim_data_inputs_element_2d_real
  end interface nsfsim_data_inputs_element

contains

  subroutine nsfsim_data_inputs_insert(c_key, container) bind(C, name="nsfsim_data_inputs_insert")
    character(kind=c_char, len=1), intent(in) :: c_key(HASH_TABLE_KEY_LENGTH)
    type(array_container), intent(in) :: container
    
    character(len=HASH_TABLE_KEY_LENGTH) :: c_key_str
    integer :: i

    do i=1, HASH_TABLE_KEY_LENGTH
       c_key_str(i:i) = c_key(i)
    end do

    call nsfsim_data%inputs%insert(key=c_key_str, val=container)
  end subroutine nsfsim_data_inputs_insert

  subroutine nsfsim_data_inputs_get(c_key, container) bind(C, name="nsfsim_data_inputs_get")
    character(kind=c_char, len=1), intent(in) :: c_key(HASH_TABLE_KEY_LENGTH)
    type(array_container), intent(out) :: container

    character(len=HASH_TABLE_KEY_LENGTH) :: c_key_str
    integer :: i

    do i=1, HASH_TABLE_KEY_LENGTH
       c_key_str(i:i) = c_key(i)
    end do

    call nsfsim_data%inputs%get(key=c_key_str, val=container)
  end subroutine nsfsim_data_inputs_get

  subroutine nsfsim_data_inputs_delete(c_key) bind(C, name="nsfsim_data_inputs_delete")
    character(kind=c_char, len=1), intent(in) :: c_key(HASH_TABLE_KEY_LENGTH)
    character(len=HASH_TABLE_KEY_LENGTH) :: c_key_str
    integer :: i

    do i=1, HASH_TABLE_KEY_LENGTH
       c_key_str(i:i) = c_key(i)
    end do

    call nsfsim_data%inputs%delete(key=c_key_str)
  end subroutine nsfsim_data_inputs_delete

  function nsfsim_data_inputs_shape(key) result(out)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    integer(c_int) :: out(2)

    type(array_container) :: container

    call nsfsim_data%inputs%get(key, container)
    ! TODO: handle absent record

    out(1) = container%size_a
    out(2) = container%size_b
  end function nsfsim_data_inputs_shape

  ! nsfsim_data_inputs_insert_array

  subroutine nsfsim_data_inputs_insert_array_1d_integer(c_key, size_a, arr)
    character(kind=c_char, len=1), intent(in) :: c_key(HASH_TABLE_KEY_LENGTH)
    integer(c_int), intent(in) :: size_a
    integer, intent(in), target :: arr(:)

    type(array_container) :: container

    container%size_a = size_a
    container%size_b = 1
    container%data_type = "i"
    container%data = c_loc(arr)

    call nsfsim_data_inputs_insert(c_key, container)
  end subroutine nsfsim_data_inputs_insert_array_1d_integer

  subroutine nsfsim_data_inputs_insert_array_2d_integer(c_key, size_a, size_b, arr)
    character(kind=c_char, len=1), intent(in) :: c_key(HASH_TABLE_KEY_LENGTH)
    integer(c_int), intent(in) :: size_a
    integer(c_int), intent(in) :: size_b
    integer, intent(in), target :: arr(:,:)

    type(array_container) :: container

    container%size_a = size_a
    container%size_b = size_b
    container%data_type = "i"
    container%data = c_loc(arr)

    call nsfsim_data_inputs_insert(c_key, container)
  end subroutine nsfsim_data_inputs_insert_array_2d_integer

  subroutine nsfsim_data_inputs_insert_array_1d_real(c_key, size_a, arr)
    character(kind=c_char, len=1), intent(in) :: c_key(HASH_TABLE_KEY_LENGTH)
    integer(c_int), intent(in) :: size_a
    real(8), intent(in), target :: arr(:)

    type(array_container) :: container

    container%size_a = size_a
    container%size_b = 1
    container%data_type = "d"
    container%data = c_loc(arr)

    call nsfsim_data_inputs_insert(c_key, container)
  end subroutine nsfsim_data_inputs_insert_array_1d_real

  subroutine nsfsim_data_inputs_insert_array_2d_real(c_key, size_a, size_b, arr)
    character(kind=c_char, len=1), intent(in) :: c_key(HASH_TABLE_KEY_LENGTH)
    integer(c_int), intent(in) :: size_a
    integer(c_int), intent(in) :: size_b
    real(8), intent(in), target :: arr(:,:)

    type(array_container) :: container

    container%size_a = size_a
    container%size_b = size_b
    container%data_type = "d"
    container%data = c_loc(arr)

    call nsfsim_data_inputs_insert(c_key, container)
  end subroutine nsfsim_data_inputs_insert_array_2d_real



  ! nsfsim_data_inputs_assign


  subroutine nsfsim_data_inputs_assign_integer(key, arr)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    integer, dimension(*), intent(inout) :: arr

    type(array_container) :: container
    integer(c_int), pointer :: arr_ptr(:)
    integer :: i

    call nsfsim_data%inputs%get(key, container)
    ! TODO: handle absent record

    if (c_associated(container%data)) then
       call c_f_pointer(container%data, arr_ptr, [container%size_a])

       do i = 1, container%size_a
          arr(i) = arr_ptr(i)
       end do
    else
       ! TODO: handle exception
       return
    end if
  end subroutine nsfsim_data_inputs_assign_integer

  subroutine nsfsim_data_inputs_assign_real(key, arr)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    real(8), dimension(*), intent(inout) :: arr

    type(array_container) :: container
    real(c_double), pointer :: arr_ptr(:)
    integer :: i

    call nsfsim_data%inputs%get(key, container)
    ! TODO: handle absent record

    if (c_associated(container%data)) then
       call c_f_pointer(container%data, arr_ptr, [container%size_a])

       do i = 1, container%size_a
          arr(i) = arr_ptr(i)
       end do
    else
       ! TODO: handle exception
       return
    end if
  end subroutine nsfsim_data_inputs_assign_real


  ! nsfsim_data_inputs_element


  subroutine nsfsim_data_inputs_element_1d_integer(out, key, a)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    integer(c_int), intent(in) :: a
    integer(c_int), intent(out) :: out

    type(array_container) :: container
    integer(c_int), pointer :: arr_ptr(:)

    call nsfsim_data%inputs%get(key, container)
    ! TODO: handle absent record

    if (container%data_type /= "i") then
       print*, "Assignment of integer from non-integer array container:"
       print*, key, a
       call exit(13)            ! NOTE: arrange on status numbers
    end if

    if (c_associated(container%data)) then
       if (container%size_b == 1) then
          call c_f_pointer(container%data, arr_ptr, [container%size_a])
          out = arr_ptr(a)      ! TODO: check boundaries
       else
          ! TODO: handle exception
       end if
    else
       ! TODO: handle exception
       return
    end if
  end subroutine nsfsim_data_inputs_element_1d_integer

  subroutine nsfsim_data_inputs_element_2d_integer(out, key, a, b)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    integer(c_int), intent(in) :: a, b
    integer(c_int), intent(out) :: out

    type(array_container) :: container
    integer(c_int), pointer :: arr_ptr(:,:)

    call nsfsim_data%inputs%get(key, container)
    ! TODO: handle absent record

    if (container%data_type /= "i") then
       print*, "Assignment of integer from non-integer array container."
       print*, key, a, b
       call exit(13)            ! NOTE: arrange on status numbers
    end if

    if (c_associated(container%data)) then
       if (container%size_b /= 1) then
          call c_f_pointer(container%data, arr_ptr, [container%size_a, container%size_b])
          out = arr_ptr(a,b)    ! TODO: check boundaries
       else
          ! TODO: handle exception
       end if
    else
       ! TODO: handle exception
       return
    end if
  end subroutine nsfsim_data_inputs_element_2d_integer

  subroutine nsfsim_data_inputs_element_1d_real(out, key, a)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    integer(c_int), intent(in) :: a
    real(c_double), intent(out) :: out

    type(array_container) :: container
    real(c_double), pointer :: arr_ptr(:)

    call nsfsim_data%inputs%get(key, container)
    ! TODO: handle absent record

    if (container%data_type /= "d") then
       print*, "Assignment of double from non-double array container."
       print*, key, a
       call exit(13)            ! NOTE: arrange on status numbers
    end if

    if (c_associated(container%data)) then
       if (container%size_b == 1) then
          call c_f_pointer(container%data, arr_ptr, [container%size_a])
          out = arr_ptr(a)      ! TODO: check boundaries
       else
          ! TODO: handle exception
       end if
    else
       ! TODO: handle exception
       return
    end if
  end subroutine nsfsim_data_inputs_element_1d_real

  subroutine nsfsim_data_inputs_element_2d_real(out, key, a, b)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    integer(c_int), intent(in) :: a, b
    real(c_double), intent(out) :: out

    type(array_container) :: container
    real(c_double), pointer :: arr_ptr(:,:)

    call nsfsim_data%inputs%get(key, container)
    ! TODO: handle absent record

    if (container%data_type /= "d") then
       print*, "Assignment of double from non-double array container."
       print*, key, a, b
       call exit(13)            ! NOTE: arrange on status numbers
    end if

    if (c_associated(container%data)) then
       if (container%size_b /= 1) then
          call c_f_pointer(container%data, arr_ptr, [container%size_a, container%size_b])
          out = arr_ptr(a,b)    ! TODO: check boundaries
       else
          ! TODO: handle exception
       end if
    else
       ! TODO: handle exception
       return
    end if
  end subroutine nsfsim_data_inputs_element_2d_real
end module nsfsim_data_inputs
