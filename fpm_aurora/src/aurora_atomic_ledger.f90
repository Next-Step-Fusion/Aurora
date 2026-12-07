module aurora_atomic_ledger
  use iso_c_binding
  implicit none
  private
  type :: ledger_state
     logical :: enabled=.false.,material_neutrals=.false.
     real(c_double) :: rtol=1.d-4
     real(c_double),allocatable :: energy(:),delta(:,:),photons(:),birth(:),death(:)
  end type
  type(ledger_state),target,save :: ledger
  public :: ledger,ledger_state,ledger_start,ledger_stop,ledger_region,thermal_flux_power
contains
  subroutine ledger_start(nr,potentials,rtol)
    integer,intent(in) :: nr
    real(c_double),intent(in) :: potentials(:)
    real(c_double),intent(in),optional :: rtol
    integer :: z
    call ledger_stop()
    allocate(ledger%energy(size(potentials)+1),ledger%delta(nr,size(potentials)+1),ledger%photons(nr),ledger%birth(nr),ledger%death(nr))
    ledger%energy(1)=0.d0
    do z=1,size(potentials)
       ledger%energy(z+1)=ledger%energy(z)+potentials(z)
    enddo
    ledger%delta=0.d0;ledger%photons=0.d0;ledger%birth=0.d0;ledger%death=0.d0;ledger%enabled=.true.
    ledger%rtol=1.d-4;if(present(rtol)) ledger%rtol=rtol
  end subroutine
  subroutine ledger_stop()
    ledger%enabled=.false.;ledger%material_neutrals=.false.
    if(allocated(ledger%energy)) deallocate(ledger%energy,ledger%delta,ledger%photons,ledger%birth,ledger%death)
  end subroutine
  recursive subroutine thermal_flux_power(w,dn,t,dt,p)

    real(c_double),intent(in) :: w(:),dn(:),t(:),dt
    real(c_double),intent(out) :: p(:)
    real(c_double) :: flux,energy_in,energy_out,temp
    integer :: i,n
    flux=0.d0;energy_in=0.d0;p=0.d0;n=size(w)
    do i=2,n
       flux=flux-dn(i)*w(i)/dt
       temp=t(i)
       if(flux<0.d0.and.i<n) temp=t(i+1)
       energy_out=1.5d0*temp*1.602176634d-19*flux
       p(i)=(energy_in-energy_out)/w(i)
       energy_in=energy_out
    enddo
    p(1)=p(2)
  end subroutine
  subroutine ledger_region(address,bytes)
    type(c_ptr),intent(out) :: address
    integer(c_size_t),intent(out) :: bytes
    address=c_loc(ledger);bytes=storage_size(ledger,kind=c_size_t)/8
  end subroutine
end module
