module aurora_charge_exchange
  use iso_c_binding,only: c_double
  use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
  implicit none
  private
  public :: cx_advance,cx_advance_mixture,cx_table_temperature
  real(c_double),parameter :: ev=1.602176634d-19
contains
  pure function cx_table_temperature(ti,t0,mi,mh,md) result(t)
    real(c_double),intent(in) :: ti(:),t0(:),mi,mh,md
    real(c_double) :: t(size(ti))
    t=(mi*mh/(mi+mh))*(ti/mi+t0/md)
  end function

  recursive subroutine cx_advance_mixture(nz,n0,rate,prc,potential,t0,donor_I,dt, &
       delta,events,photons,heat,ierr,neutral_n,neutral_u,ti,rtol)
    real(c_double),intent(inout) :: nz(:,:),n0(:,:)
    real(c_double),intent(in) :: rate(:,:,:),prc(:,:,:),potential(:),t0(:,:),donor_I(2),dt
    real(c_double),intent(out) :: delta(:,:),events(:,:),photons(:,:),heat(:,:)
    integer,intent(out) :: ierr
    real(c_double),intent(inout),optional :: neutral_n(:),neutral_u(:)
    real(c_double),intent(in),optional :: ti(:),rtol
    real(c_double) :: next(size(nz,1),size(nz,2)),pool(size(n0,1),2)
    real(c_double) :: ext(size(nz,1),size(nz,2)-1,2),tol,x,q,emitted,spent
    integer :: i,z,j,nr,nion,first
    ierr=1;delta=0.d0;events=0.d0;photons=0.d0;heat=0.d0
    nr=size(nz,1);nion=size(nz,2);first=3
    if(nr<1.or.nion<2.or.size(n0,1)/=nr.or.size(n0,2)/=2) return
    if(any(shape(rate)/=[nr,nion-1,2]).or.any(shape(prc)/=shape(rate))) return
    if(any(shape(t0)/=[nr,2]).or.size(potential)/=nion-1) return
    if(any(shape(delta)/=shape(nz)).or.any(shape(events)/=[nr,2]).or. &
         any(shape(photons)/=[nr,2]).or.any(shape(heat)/=[nr,2])) return
    tol=1.d-6;if(present(rtol)) tol=rtol
    if(.not.ieee_is_finite(dt).or.dt<=0.d0.or..not.ieee_is_finite(tol).or.tol<=0.d0.or.tol>=1.d0) return
    if(any(nz<0.d0).or.any(n0<0.d0).or.any(rate<0.d0).or.any(prc<0.d0).or.any(t0<0.d0).or. &
         any(donor_I<=0.d0).or.any(potential<=0.d0)) return
    if(any(prc>0.d0.and.rate==0.d0)) return
    if(.not.all(ieee_is_finite(nz)).or..not.all(ieee_is_finite(n0)).or. &
         .not.all(ieee_is_finite(rate)).or..not.all(ieee_is_finite(prc)).or. &
         .not.all(ieee_is_finite(t0)).or..not.all(ieee_is_finite(donor_I)).or. &
         .not.all(ieee_is_finite(potential))) return
    if((present(neutral_n).neqv.present(neutral_u)).or.(present(neutral_n).neqv.present(ti))) return
    if(present(neutral_n)) then
       if(size(neutral_n)/=nr.or.size(neutral_u)/=nr.or.size(ti)/=nr) return
       if(any(neutral_n<0.d0).or.any(neutral_u<0.d0).or.any(ti<0.d0).or. &
            .not.all(ieee_is_finite(neutral_n)).or..not.all(ieee_is_finite(neutral_u)).or. &
            .not.all(ieee_is_finite(ti))) return
       first=2
    endif
    next=nz;pool=n0;ext=0.d0
    do i=1,nr
       call integrate_cell(next(i,:),pool(i,:),rate(i,:,:),first,dt,tol,ext(i,:,:),ierr)
       if(ierr/=0) return
    enddo

    do i=1,nr
       do j=1,2
          spent=sum(ext(i,:,j))
          if(spent>n0(i,j)) then
             if(spent-n0(i,j)>128.d0*epsilon(spent)*max(n0(i,j),tiny(spent))) then
                ierr=2;return
             endif
             ext(i,:,j)=ext(i,:,j)*(n0(i,j)/spent)
          endif
          pool(i,j)=max(0.d0,n0(i,j)-sum(ext(i,:,j)))
       enddo
    enddo
    do z=first,nion
       delta(:,z)=delta(:,z)-sum(ext(:,z-1,:),dim=2)
       delta(:,z-1)=delta(:,z-1)+sum(ext(:,z-1,:),dim=2)
    enddo
    next=nz+delta
    if(present(neutral_n)) next(:,1)=nz(:,1)
    do i=1,nr
       if(any(next(i,:) < -128.d0*epsilon(tol)*max(maxval(nz(i,:)),tiny(tol)))) then
          ierr=2;return
       endif
    enddo

    nz=max(0.d0,next);n0=pool
    do z=first,nion
       do i=1,nr
          x=sum(ext(i,z-1,:))
          if(z==2) then
             neutral_n(i)=neutral_n(i)+x*1.d6
             neutral_u(i)=neutral_u(i)+x*1.d6*1.5d0*ti(i)*ev
          endif
          do j=1,2
             if(ext(i,z-1,j)<=0.d0) cycle
             emitted=prc(i,z-1,j)/rate(i,z-1,j)
             events(i,j)=events(i,j)+ext(i,z-1,j)
             photons(i,j)=photons(i,j)+ext(i,z-1,j)*emitted
             q=(potential(z-1)-donor_I(j))*ev-emitted+1.5d0*t0(i,j)*ev
             if(z==2) q=q-1.5d0*ti(i)*ev
             heat(i,j)=heat(i,j)+ext(i,z-1,j)*q
          enddo
       enddo
    enddo
    ierr=0
  end subroutine

  recursive subroutine integrate_cell(a,b,rate,first,dt,tol,total,ierr)
    real(c_double),intent(inout) :: a(:),b(2)
    real(c_double),intent(in) :: rate(:,:),dt,tol
    integer,intent(in) :: first
    real(c_double),intent(out) :: total(:,:)
    integer,intent(out) :: ierr
    real(c_double) :: coarse(size(a)),fine(size(a)),bc(2),bf(2)
    real(c_double) :: ec(size(a)-1,2),ef(size(a)-1,2),e2(size(a)-1,2)
    real(c_double) :: correction(size(a)-1,2),increment(size(a)-1,2),updated(size(a)-1,2)
    real(c_double) :: t,h,err,as,bs(2),factor
    integer :: work
    ierr=0;total=0.d0;correction=0.d0
    if(first>size(a)) return
    if(sum(a(first:))==0.d0.or.sum(b)==0.d0.or.maxval(rate(first-1:,:))==0.d0) return
    as=max(sum(a(2:)),tiny(1.d0));bs=max(b,tiny(1.d0));t=0.d0;h=dt;work=0
    do while(t<dt)
       work=work+1
       if(work>100000.or.h<=0.d0.or.t+h==t) then
          ierr=2;return
       endif
       h=min(h,dt-t)
       coarse=a;bc=b;fine=a;bf=b
       call sweep(coarse,bc,rate,first,h,ec,ierr);if(ierr/=0) return
       call sweep(fine,bf,rate,first,h*.5d0,ef,ierr);if(ierr/=0) return
       call sweep(fine,bf,rate,first,h*.5d0,e2,ierr);if(ierr/=0) return
       ef=ef+e2
       err=max(maxval(abs(fine-coarse))/as,maxval(abs(bf-bc)/bs),maxval(abs(ef-ec))/as)
       if(.not.ieee_is_finite(err)) then
          ierr=2;return
       endif
       if(err<=tol) then
          a=fine;b=bf
          increment=ef-correction;updated=total+increment
          correction=(updated-total)-increment;total=updated
          t=t+h
          if(dt-t<=8.d0*epsilon(dt)*dt) t=dt
       endif
       factor=2.d0
       if(err>0.d0) factor=min(2.d0,max(.1d0,.9d0*sqrt(tol/err)))
       h=h*factor
    enddo
  end subroutine

  recursive subroutine sweep(a,b,rate,first,h,ext,ierr)
    real(c_double),intent(inout) :: a(:),b(2)
    real(c_double),intent(in) :: rate(:,:),h
    integer,intent(in) :: first
    real(c_double),intent(out) :: ext(:,:)
    integer,intent(out) :: ierr
    real(c_double) :: x(2),amount
    integer :: z
    ext=0.d0;ierr=0
    do z=first,size(a)
       if(a(z)<=0.d0.or.all(rate(z-1,:)*b<=0.d0)) cycle
       call pair_extent(a(z),b,h*rate(z-1,:),x,ierr);if(ierr/=0) return
       amount=sum(x);a(z)=max(0.d0,a(z)-amount);b=max(0.d0,b-x)
       if(z>2) a(z-1)=a(z-1)+amount
       ext(z-1,:)=x
    enddo
  end subroutine

  recursive subroutine pair_extent(a,b,k,x,ierr)
    real(c_double),intent(in) :: a,b(2),k(2)
    real(c_double),intent(out) :: x(2)
    integer,intent(out) :: ierr
    real(c_double) :: s,an,bn(2),kn(2),u,lo,hi,g,dg,trial,t(2),f(2)
    integer :: it
    ierr=0;x=0.d0;s=max(a,maxval(b));an=a/s;bn=b/s;kn=k*s
    if(.not.all(ieee_is_finite(kn))) then
       ierr=1;return
    endif
    lo=0.d0;hi=an;u=an/(1.d0+sum(kn*bn))
    do it=1,160
       t=kn*u;f=t/(1.d0+t)
       g=u-an+sum(bn*f)
       if(abs(g)<=32.d0*epsilon(g)*max(an,tiny(an))) exit
       if(g>0.d0) then
          hi=u
       else
          lo=u
       endif
       dg=1.d0+sum((kn/(1.d0+t))*(bn/(1.d0+t)))
       trial=u-g/dg
       if(trial<=lo.or.trial>=hi.or..not.ieee_is_finite(trial)) trial=.5d0*(lo+hi)
       u=trial
    enddo
    if(it>160) then
       ierr=2;return
    endif
    x=min(b,s*bn*f)
    if(sum(x)>a) x=x*(a/sum(x))
  end subroutine

  recursive subroutine cx_advance(nz,n0,rate,prc,potential,t0,donor_I,dt,delta,events,photons,heat,ierr, &
       neutral_n,neutral_u,ti,rtol)
    real(c_double),intent(inout) :: nz(:,:),n0(:)
    real(c_double),intent(in) :: rate(:,:),prc(:,:),potential(:),t0(:),donor_I,dt
    real(c_double),intent(out) :: delta(:,:),events(:),photons(:),heat(:)
    integer,intent(out) :: ierr
    real(c_double),intent(inout),optional :: neutral_n(:),neutral_u(:)
    real(c_double),intent(in),optional :: ti(:),rtol
    real(c_double) :: pool(size(n0),2),rates(size(rate,1),size(rate,2),2),powers(size(prc,1),size(prc,2),2)
    real(c_double) :: temps(size(t0),2),e(size(n0),2),p(size(n0),2),q(size(n0),2)
    pool=0.d0;pool(:,1)=n0;rates=0.d0;rates(:,:,1)=rate;powers=0.d0;powers(:,:,1)=prc
    temps=0.d0;temps(:,1)=t0
    call cx_advance_mixture(nz,pool,rates,powers,potential,temps,[donor_I,donor_I],dt, &
         delta,e,p,q,ierr,neutral_n,neutral_u,ti,rtol)
    if(ierr==0) n0=pool(:,1)
    events=e(:,1);photons=p(:,1);heat=q(:,1)
  end subroutine
end module
