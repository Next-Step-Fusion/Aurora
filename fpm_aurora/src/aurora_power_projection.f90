module aurora_power_projection
  use iso_c_binding,only: c_double
  use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
  implicit none
  private
  public :: project_nodal_power
contains
  subroutine project_nodal_power(n,power,weights,vi,vn,ha2,dh1,dh2,rhs,volume,scale,boundary,ierr)
    integer,intent(in) :: n
    real(c_double),intent(in) :: power(n,2),weights(n),vi(n),vn(n),ha2(n),dh1(n),dh2(n)
    real(c_double),intent(out) :: rhs(n,2),volume(n),scale(n),boundary(2)
    integer,intent(out) :: ierr
    real(c_double),parameter :: unit=1602.176634d0,twopi=8.d0*atan(1.d0)
    real(c_double) :: b
    integer :: i
    ierr=1;rhs=0.d0;volume=0.d0;scale=0.d0;boundary=0.d0
    if(n<3.or.any(weights<0.d0).or.weights(1)/=0.d0) return
    if(.not.all(ieee_is_finite(power)).or..not.all(ieee_is_finite(weights))) return
    if(.not.all(ieee_is_finite(vi)).or..not.all(ieee_is_finite(vn)).or. &
         .not.all(ieee_is_finite(ha2)).or..not.all(ieee_is_finite(dh1)).or. &
         .not.all(ieee_is_finite(dh2))) return
    do i=1,n-1
       b=dh2(i)*vn(i)+dh1(i)*vn(i+1)
       volume(i)=twopi*1.d-6*ha2(i)*(dh2(i)*vi(i)+dh1(i)*vi(i+1))
       if(b<=0.d0.or.volume(i)<=0.d0.or..not.ieee_is_finite(volume(i))) return
       scale(i)=volume(i)/b
       rhs(i,:)=power(i,:)*weights(i)/(unit*scale(i))
    enddo
    boundary=power(n,:)*weights(n)
    ierr=0
  end subroutine
end module
