module array_container_module
  use iso_c_binding

  implicit none
  private

  public :: array_container, ac_hash_table
  public :: hash_function, HASH_TABLE_KEY_LENGTH

  integer, parameter :: HASH_TABLE_SIZE = 51
  integer, parameter :: HASH_TABLE_KEY_LENGTH = 32

  type, bind(C) :: array_container
     integer(c_int) :: size_a
     integer(c_int) :: size_b
     character(c_char) :: data_type
     type(c_ptr) :: data
  end type array_container

  type :: ac_hash_node
     character(len=:), allocatable :: key
     type(array_container) :: val
     type(ac_hash_node), pointer :: next => null()
   contains
     procedure :: insert => insert_node
     procedure :: get => get_node
     procedure :: free => free_node
  end type ac_hash_node

  type ac_hash_table
     type(ac_hash_node), allocatable :: buckets(:)
     integer :: buckets_len = 0
     logical :: is_init = .false.
   contains
     procedure :: init => init_hash_table
     procedure :: insert => insert_hash_table_node
     procedure :: get => get_hash_table_node
     procedure :: delete => delete_hash_table_node
     procedure :: present => hash_table_node_present
     procedure :: free => free_hash_table
     procedure :: keys => hash_table_keys
  end type ac_hash_table

contains

  integer function hash_function(key, hash_size) result(hash_value)
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    integer, intent(in) :: hash_size
    integer :: i

    hash_value = 0
    do i = 1, len(key)
      hash_value = mod(hash_value * 31 + ichar(key(i:i)), hash_size)
    end do
  end function hash_function


  recursive subroutine insert_node(node, key, val)
    class(ac_hash_node), intent(inout) :: node
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    type(array_container), intent(in) :: val
    integer :: keylen

    keylen = len(key)
    if (allocated(node%key)) then
       if (node%key /= key) then
          if ( .not. associated(node%next) ) allocate(node%next)
          call insert_node(node%next, key, val)
       else
          node%val = val
       end if
    else
       if (.not. allocated(node%key)) &
            allocate(character(len=keylen) :: node%key)
       node%key = key
       node%val = val
    end if
  end subroutine insert_node

  recursive subroutine get_node(node, key, val)
    class(ac_hash_node), intent(in) :: node
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    type(array_container), intent(out) :: val

    if (allocated(node%key) .and. (node%key == key)) then
       val = node%val
    else if(associated(node%next)) then
       call get_node(node%next, key, val)
    else
       val%data_type = "u"
       val%size_a = 0
       val%size_b = 0
       val%data = c_null_ptr
       return
    end if
  end subroutine get_node

  recursive subroutine free_node(node)
    class(ac_hash_node), intent(inout) :: node
    if (associated(node%next)) then
       call free_node(node%next)
       deallocate(node%next)
    end if
    node%next => null()
    if (allocated(node%key)) deallocate(node%key)
    ! TODO: deallocation of the array_container value???
  end subroutine free_node


  subroutine init_hash_table(tbl, tbl_len)
    class(ac_hash_table), intent(inout) :: tbl
    integer, optional, intent(in) :: tbl_len

    if (allocated(tbl%buckets)) deallocate(tbl%buckets)
    if (present(tbl_len)) then
       allocate(tbl%buckets(0:tbl_len-1))
       tbl%buckets_len = tbl_len
    else
       allocate(tbl%buckets(0:HASH_TABLE_SIZE-1))
       tbl%buckets_len = HASH_TABLE_SIZE
    end if
    tbl%is_init = .true.
  end subroutine init_hash_table

  subroutine insert_hash_table_node(tbl, key, val)
    class(ac_hash_table), intent(inout) :: tbl
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    type(array_container), intent(in) :: val
    integer :: hash

    hash = hash_function(key=key, hash_size=tbl%buckets_len)
    call tbl%buckets(hash)%insert(key=key, val=val)
  end subroutine insert_hash_table_node

  subroutine get_hash_table_node(tbl, key, val)
    class(ac_hash_table), intent(in) :: tbl
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    type(array_container), intent(out) :: val
    integer :: hash

    hash = hash_function(key=key, hash_size=tbl%buckets_len)
    call tbl%buckets(hash)%get(key=key, val=val)
  end subroutine get_hash_table_node

  subroutine delete_hash_table_node(tbl, key)
    class(ac_hash_table), intent(inout) :: tbl
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    type(array_container) :: val
    integer :: hash

    hash = hash_function(key=key, hash_size=tbl%buckets_len)
    val%data_type = "u"
    val%size_a = 0
    val%size_b = 0
    val%data = c_null_ptr
    call tbl%buckets(hash)%insert(key=key, val=val)
  end subroutine delete_hash_table_node

  logical function hash_table_node_present(tbl, key) result(is_present)
    class(ac_hash_table), intent(in) :: tbl
    character(len=HASH_TABLE_KEY_LENGTH), intent(in) :: key
    type(array_container) :: val
    integer :: hash

    hash = hash_function(key=key, hash_size=tbl%buckets_len)
    call tbl%buckets(hash)%get(key=key, val=val)
    if (val%data_type == "u") then
       is_present = .false.
    else
       is_present = .true.
    end if
  end function hash_table_node_present

  subroutine hash_table_keys(tbl, keys)
    class(ac_hash_table), intent(in) :: tbl
    character(len=HASH_TABLE_KEY_LENGTH), allocatable, intent(out) :: keys(:)
    character(len=HASH_TABLE_KEY_LENGTH) :: tmp
    integer :: count, i, j
    count=0
    if (allocated(tbl%buckets)) then
       do i=lbound(tbl%buckets,1),ubound(tbl%buckets,1)
          call count_live_nodes(tbl%buckets(i),count)
       enddo
    endif
    allocate(keys(count))
    count=0
    if (allocated(tbl%buckets)) then
       do i=lbound(tbl%buckets,1),ubound(tbl%buckets,1)
          call collect_live_nodes(tbl%buckets(i),keys,count)
       enddo
    endif
    do i=2,size(keys)
       tmp=keys(i)
       j=i-1
       do while(j>=1)
          if(keys(j)<=tmp) exit
          keys(j+1)=keys(j)
          j=j-1
       enddo
       keys(j+1)=tmp
    enddo
  end subroutine hash_table_keys

  recursive subroutine count_live_nodes(node,count)
    type(ac_hash_node), intent(in) :: node
    integer, intent(inout) :: count
    if(allocated(node%key)) then
       if(node%val%data_type/='u') count=count+1
    endif
    if(associated(node%next)) call count_live_nodes(node%next,count)
  end subroutine count_live_nodes

  recursive subroutine collect_live_nodes(node,keys,count)
    type(ac_hash_node), intent(in) :: node
    character(len=HASH_TABLE_KEY_LENGTH), intent(inout) :: keys(:)
    integer, intent(inout) :: count
    if(allocated(node%key)) then
       if(node%val%data_type/='u') then
          count=count+1
          keys(count)=node%key
       endif
    endif
    if(associated(node%next)) call collect_live_nodes(node%next,keys,count)
  end subroutine collect_live_nodes

  subroutine free_hash_table(tbl)
    class(ac_hash_table), intent(inout) :: tbl
    integer :: i, low, high

    low = lbound(tbl%buckets, dim=1)
    high = ubound(tbl%buckets, dim=1)
    if (allocated(tbl%buckets)) then
       do i=low, high
          call tbl%buckets(i)%free()
       end do
       deallocate(tbl%buckets)
    end if
    tbl%is_init = .false.
  end subroutine free_hash_table
end module array_container_module
