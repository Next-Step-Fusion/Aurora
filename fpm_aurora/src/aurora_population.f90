module aurora_population
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  real(8), parameter :: roundoff_factor=128.d0*epsilon(1.d0)
  public :: validate_input_population, accept_solver_population
contains
  logical function validate_input_population(nz) result(accepted)
    real(8), intent(inout) :: nz(:,:)
    real(8) :: tol
    integer :: i

    accepted=.false.
    if(.not.all(ieee_is_finite(nz))) return
    if(any(nz<0.d0)) then
       do i=1,size(nz,1)
          tol=roundoff_factor*max(0.d0,maxval(nz(i,:)))
          if(any(nz(i,:)<-tol)) return
       enddo
       call remove_negative_roundoff(nz)
    endif
    accepted=.true.
  end function validate_input_population

  logical function accept_solver_population(nz) result(accepted)
    real(8), intent(inout) :: nz(:,:)
    real(8) :: tol

    accepted=.false.
    if(.not.all(ieee_is_finite(nz))) return
    if(any(nz<0.d0)) then
       tol=roundoff_factor*max(maxval(abs(nz)),tiny(1.d0)/epsilon(1.d0))
       if(any(nz<-tol)) return
       call remove_negative_roundoff(nz)
    endif
    accepted=.true.
  end function accept_solver_population

  subroutine remove_negative_roundoff(nz)
    real(8), intent(inout) :: nz(:,:)
    real(8) :: positive, deficit
    integer :: i

    do i=1,size(nz,1)
       if(all(nz(i,:)>=0.d0)) cycle
       positive=sum(nz(i,:),mask=nz(i,:)>0.d0)
       deficit=-sum(nz(i,:),mask=nz(i,:)<0.d0)
       if(positive>deficit) then
          nz(i,:)=max(nz(i,:),0.d0)*(1.d0-deficit/positive)
       else
          nz(i,:)=0.d0
       endif
    enddo
  end subroutine remove_negative_roundoff
end module aurora_population
