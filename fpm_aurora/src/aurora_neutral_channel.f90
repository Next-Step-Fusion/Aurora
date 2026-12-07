module aurora_neutral_channel
  use iso_c_binding,only: c_double
  use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
  implicit none
  private
  real(c_double),parameter :: ev=1.602176634d-19
  public :: neutral_reactions,neutral_transport
contains
  recursive subroutine neutral_reactions(n,u,ion,s,r,ti,potential,plt,prb,dt, &
       ionized,recombined,atomic,photons,ion_heat,ierr)
    real(c_double),intent(inout) :: n(:),u(:),ion(:)
    real(c_double),intent(in) :: s(:),r(:),ti(:),potential,plt(:),prb(:),dt
    real(c_double),intent(out) :: ionized(:),recombined(:),atomic(:),photons(:),ion_heat(:)
    integer,intent(out) :: ierr
    real(c_double) :: total,nn,ii,uu,old_u
    integer :: j
    ierr=0
    ionized=0.d0;recombined=0.d0;atomic=0.d0;photons=0.d0;ion_heat=0.d0
    if(dt<=0.d0.or.potential<=0.d0.or.any(n<0.d0).or.any(u<0.d0).or.any(ion<0.d0).or. &
         any(s<0.d0).or.any(r<0.d0).or.any(ti<0.d0)) then
       ierr=1;return
    endif
    if(.not.ieee_is_finite(dt).or..not.ieee_is_finite(potential).or. &
         .not.all(ieee_is_finite(n)).or..not.all(ieee_is_finite(u)).or. &
         .not.all(ieee_is_finite(ion)).or..not.all(ieee_is_finite(s)).or. &
         .not.all(ieee_is_finite(r)).or..not.all(ieee_is_finite(ti)).or. &
         .not.all(ieee_is_finite(plt)).or..not.all(ieee_is_finite(prb)).or. &
         any(plt<0.d0).or.any(prb<0.d0).or.any(n==0.d0.and.u/=0.d0)) then
       ierr=1;return
    endif
    do j=1,size(n)
       total=n(j)+ion(j);old_u=u(j)
       nn=(n(j)+dt*r(j)*total)/(1.d0+dt*(s(j)+r(j)))
       ii=(ion(j)+dt*s(j)*total)/(1.d0+dt*(s(j)+r(j)))
       uu=(u(j)+dt*r(j)*ii*1.5d0*ti(j)*ev)/(1.d0+dt*s(j))
       ionized(j)=dt*s(j)*nn;recombined(j)=dt*r(j)*ii
       atomic(j)=potential*ev*(ionized(j)-recombined(j))
       photons(j)=dt*(nn*plt(j)+ii*prb(j))
       ion_heat(j)=old_u-uu
       n(j)=nn;u(j)=uu;ion(j)=ii
    enddo
  end subroutine

  recursive subroutine neutral_transport(n,u,w,x,d,v,escape,dt,lost_n,lost_u,ierr)
    real(c_double),intent(inout) :: n(:),u(:)
    real(c_double),intent(in) :: w(:),x(:),d(:),v(:),escape,dt
    real(c_double),intent(out) :: lost_n,lost_u
    integer,intent(out) :: ierr
    real(c_double) :: lower(size(n)),diag(size(n)),upper(size(n)),rn(size(n)),ru(size(n))
    real(c_double) :: dr,g,vel,left,right,factor
    integer :: i,m
    ierr=0;lost_n=0.d0;lost_u=0.d0;m=size(n)
    if(m<3.or.dt<=0.d0.or.escape<0.d0.or.any(d<0.d0).or.any(w(2:)<=0.d0).or. &
         any(x(2:)<=x(:m-1)).or.any(n<0.d0).or.any(u<0.d0)) then
       ierr=1;return
    endif
    if(.not.ieee_is_finite(dt).or..not.ieee_is_finite(escape).or. &
         .not.all(ieee_is_finite(n)).or..not.all(ieee_is_finite(u)).or. &
         .not.all(ieee_is_finite(w)).or..not.all(ieee_is_finite(x)).or. &
         .not.all(ieee_is_finite(d)).or..not.all(ieee_is_finite(v))) then
       ierr=1;return
    endif
    lower=0.d0;upper=0.d0;diag=w;rn=w*n;ru=w*u
    diag(1)=1.d0;rn(1)=0.d0;ru(1)=0.d0
    do i=2,m-1
       dr=x(i+1)-x(i);g=0.5d0*(w(i)+w(i+1))/dr
       vel=0.5d0*(v(i)+v(i+1))
       left=g*(0.5d0*(d(i)+d(i+1))/dr+max(vel,0.d0))
       right=g*(0.5d0*(d(i)+d(i+1))/dr+max(-vel,0.d0))
       diag(i)=diag(i)+dt*left;upper(i)=-dt*right
       lower(i+1)=-dt*left;diag(i+1)=diag(i+1)+dt*right
    enddo
    diag(m)=diag(m)+dt*escape*w(m)
    do i=2,m
       factor=lower(i)/diag(i-1)
       diag(i)=diag(i)-factor*upper(i-1)
       rn(i)=rn(i)-factor*rn(i-1);ru(i)=ru(i)-factor*ru(i-1)
    enddo
    n(m)=rn(m)/diag(m);u(m)=ru(m)/diag(m)
    do i=m-1,2,-1
       n(i)=(rn(i)-upper(i)*n(i+1))/diag(i)
       u(i)=(ru(i)-upper(i)*u(i+1))/diag(i)
    enddo
    n(1)=n(2);u(1)=u(2)
    lost_n=dt*escape*w(m)*n(m);lost_u=dt*escape*w(m)*u(m)
    if(.not.all(ieee_is_finite(n)).or..not.all(ieee_is_finite(u))) ierr=1
  end subroutine
end module
