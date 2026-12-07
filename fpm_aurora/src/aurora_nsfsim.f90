! Low-level adapter for nsfsim_data and key names.
! C entry points (all arguments by address):
!   void aurora_nsfsim_init(int *ierr);   read configuration and ADAS tables
!   void aurora_nsfsim_step(int *ierr);   advance every impurity by plasma_dt
!   void aurora_nsfsim_free(void);        release buffers, delete the keys it registered
!   void aurora_nsfsim_error_key(char key[32]);  key of the last error (blank-padded)
! Error codes: 0 ok; 1 missing key; 2 wrong type or shape; 3 null data pointer;
!   4 invalid value; 5 step before init; 10 + k: aur_advance returned k.

module aurora_nsfsim
  use aurora_population, only: validate_input_population
  use aurora_neutral_channel,only: neutral_reactions,neutral_transport
  use aurora_charge_exchange,only: cx_advance,cx_advance_mixture,cx_table_temperature
  use aurora_atomic_ledger, only: ledger,ledger_start,ledger_stop,thermal_flux_power
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use iso_c_binding
  use array_container_module, only: array_container, ac_hash_table, HASH_TABLE_KEY_LENGTH
  use nsfsim_data_module, only: nsfsim_data
  implicit none
  private
  public :: aurora_nsfsim_init, aurora_nsfsim_step, aurora_nsfsim_free, aurora_nsfsim_error_key

  public :: aurora_nsfsim_allocate_state, aurora_nsfsim_sync

  integer, parameter :: KL = HASH_TABLE_KEY_LENGTH
  integer, parameter :: E_OK = 0, E_MISSING = 1, E_SHAPE = 2, E_NULL = 3, E_VALUE = 4, &
                        E_NOINIT = 5, E_ADVANCE = 10
  real(c_double), parameter :: PI = 3.141592653589793d0, TRACE_FLOOR = 1.d-10
  ! atomic masses of the CX donors H, D, T [amu]
  real(c_double), parameter :: DONOR_MASS(3) = [1.00782503207d0, 2.01410177811d0, 3.01604928199d0]

  type :: adas_t
     integer :: nne = 0, nt = 0, nst = 0
     real(c_double), allocatable :: ne(:), te(:), data(:, :, :)
  end type adas_t

  type :: imp_t
     integer :: Z = 0, nion = 0
     real(c_double) :: A = 0.d0, E0 = 3.d0
     real(c_double) :: cx_MH = 2.d0
     type(adas_t) :: scd, acd, ccd, plt, prb, prc
     real(c_double),allocatable :: potentials(:),P_atomic(:),P_photon(:),U_ion(:),n_ions(:),P_trans_e(:),P_trans_i(:),cx_delta(:),P_cx_rad(:),P_cx_i(:)
     real(c_double),allocatable :: own_n0(:),own_u0(:),own_neutral_losses(:),nz_full(:,:),P_neutral_i(:)
     real(c_double), allocatable :: own_nz(:, :), own_wprev(:), own_res(:)
     ! output buffers (persist between calls, registered under their keys)
     real(c_double), allocatable :: n_tot(:), n_z1(:), n_z2(:), zmean(:), P_line(:), P_cont(:)
     real(c_double), allocatable :: D(:, :), V(:, :), N_core(:), edge(:)
  end type imp_t


  interface
     subroutine aur_advance(n_core, n_sol, nion, nth, &
       vol_m3, R0_cm, bound_sep, lim_sep, dlen, &
       ne_core, Te_core, Ti_core, n0_core, decay_ne, decay_Te, decay_Ti, &
       D_anom, V_anom, &
       facit_on, rotation_model, Zi, A_main, A_imp, Ni_core, zeff_core, q_core, mach_core, &
       have_geom, R_cont, Z_cont, a_m, R0_m, B0_axis, trace_floor, &
       scd_nne, scd_nt, scd_ne, scd_te, scd_data, &
       acd_nne, acd_nt, acd_ne, acd_te, acd_data, &
       ccd_nne, ccd_nt, ccd_nst, ccd_ne, ccd_te, ccd_data, &
       plt_nne, plt_nt, plt_ne, plt_te, plt_data, &
       prb_nne, prb_nt, prb_ne, prb_te, prb_data, &
       cx_on, evolneut, alg_opt, &
       src_rate, E0_eV, source_cm_out_lcfs, src_div_rate, &
       edge_mode, rcl, screen, rcmb, taudiv, taupump, tauwret, &
       S_pump, voldiv, cond, volpump, leak, surfmain, surfdiv, &
       clen_div_m, clen_lim_m, mach_sol, &
       dt, n_sub, saw_on, r_saw, dsaw, &
       nz, w_prev, R0_prev, reservoirs, &
       rvol, D_used, V_used, n_tot, n_z1, n_z2, zmean, P_line, P_cont, N_conf, &
       edge_fluxes, ierr)
       IMPLICIT NONE
       INTEGER, INTENT(IN) :: n_core, n_sol, nion, nth
       REAL*8,  INTENT(IN) :: vol_m3(n_core), R0_cm, bound_sep, lim_sep, dlen
       REAL*8,  INTENT(IN) :: ne_core(n_core), Te_core(n_core), Ti_core(n_core), n0_core(n_core)
       REAL*8,  INTENT(IN) :: decay_ne, decay_Te, decay_Ti
       REAL*8,  INTENT(IN) :: D_anom(n_core, nion), V_anom(n_core, nion)
       INTEGER, INTENT(IN) :: facit_on, rotation_model, have_geom
       REAL*8,  INTENT(IN) :: Zi, A_main, A_imp
       REAL*8,  INTENT(IN) :: Ni_core(n_core), zeff_core(n_core), q_core(n_core), mach_core(n_core)
       REAL*8,  INTENT(IN) :: R_cont(n_core, nth), Z_cont(n_core, nth), a_m, R0_m, B0_axis, trace_floor
       INTEGER, INTENT(IN) :: scd_nne, scd_nt, acd_nne, acd_nt, ccd_nne, ccd_nt, ccd_nst
       INTEGER, INTENT(IN) :: plt_nne, plt_nt, prb_nne, prb_nt
       REAL*8,  INTENT(IN) :: scd_ne(scd_nne), scd_te(scd_nt), scd_data(scd_nne, scd_nt, nion-1)
       REAL*8,  INTENT(IN) :: acd_ne(acd_nne), acd_te(acd_nt), acd_data(acd_nne, acd_nt, nion-1)
       REAL*8,  INTENT(IN) :: ccd_ne(ccd_nne), ccd_te(ccd_nt), ccd_data(ccd_nne, ccd_nt, ccd_nst)
       REAL*8,  INTENT(IN) :: plt_ne(plt_nne), plt_te(plt_nt), plt_data(plt_nne, plt_nt, nion-1)
       REAL*8,  INTENT(IN) :: prb_ne(prb_nne), prb_te(prb_nt), prb_data(prb_nne, prb_nt, nion-1)
       INTEGER, INTENT(IN) :: cx_on, evolneut, alg_opt, edge_mode, n_sub, saw_on
       REAL*8,  INTENT(IN) :: src_rate, E0_eV, source_cm_out_lcfs, src_div_rate
       REAL*8,  INTENT(IN) :: rcl, screen, rcmb, taudiv, taupump, tauwret
       REAL*8,  INTENT(IN) :: S_pump, voldiv, cond, volpump, leak, surfmain, surfdiv
       REAL*8,  INTENT(IN) :: clen_div_m, clen_lim_m, mach_sol, dt, r_saw, dsaw
       REAL*8,  INTENT(INOUT) :: nz(n_core+n_sol, nion), w_prev(n_core+n_sol), R0_prev, reservoirs(11)
       REAL*8,  INTENT(OUT) :: rvol(n_core+n_sol), D_used(n_core+n_sol, nion), V_used(n_core+n_sol, nion)
       REAL*8,  INTENT(OUT) :: n_tot(n_core), n_z1(n_core), n_z2(n_core), zmean(n_core)
       REAL*8,  INTENT(OUT) :: P_line(n_core), P_cont(n_core), N_conf, edge_fluxes(8)
       INTEGER, INTENT(OUT) :: ierr
     end subroutine aur_advance
  end interface


  type :: adapter_runtime
  type(imp_t), allocatable :: imps(:)
  real(c_double), allocatable :: own_R0prev(:), out_rvol(:), out_rho(:)
  character(len=KL), allocatable :: registered(:)
  real(c_double) :: donor_I=0.d0
  real(c_double),allocatable :: cx_total(:),cx_total_dt(:,:),cx_rad_dt(:,:),cx_heat_dt(:,:)
  integer :: n_registered = 0
  character(len=KL) :: last_key = ' '
  logical :: initialized = .false.,balanced=.false.,neutral_on=.false.,cx_dual=.false.
  integer :: nr_alloc = -1

  integer :: n_sub = 1, alg_opt = 1, evolneut = 0, cx_on = 0, edge_mode = 0, n_sol = 0
  integer :: facit_on = 0, rot_model = 0
  real(c_double) :: donor_I_dt(2)=0.d0
  real(c_double) :: donor_mass=2.01410177811d0
  integer :: cx_model=0
  real(c_double) :: cx_rtol=1.d-6,atomic_rtol=1.d-4
  real(c_double) :: Zi_main = 1.d0, A_main = 2.d0
  real(c_double) :: bound_sep = 2.d0, lim_sep = 1.d0, dlen = 0.05d0
  real(c_double) :: dec_ne = 0.d0, dec_te = 1.d0, dec_ti = 1.d0
  real(c_double) :: clen_div = 17.d0, clen_lim = 0.5d0, mach_sol = 0.1d0
  real(c_double) :: rcl = 0.d0, rcmb = 1.d0, screen = 0.d0
  real(c_double) :: taudiv = 0.05d0, taupump = 0.5d0, tauwret = 0.05d0
  real(c_double) :: S_pump = 0.d0, voldiv = 0.d0, volpump = 0.d0, cond = 0.d0, leak = 0.d0
  real(c_double) :: surfmain = 1.d5, surfdiv = 1.d4, src_cm_out = 1.d0, saw_width = 1.d0
  end type
  type(adapter_runtime),target,save :: default_runtime
  type(adapter_runtime),pointer,save :: runtime=>default_runtime
  type(ac_hash_table),pointer,save :: alternate_table=>null()
  integer,parameter,public :: aurora_adapter_init=1,aurora_adapter_step=2,aurora_adapter_sync=3,aurora_adapter_free=4
  public :: adapter_runtime, aurora_adapter_call
  public :: aurora_adapter_runtime_region

contains

  function input_table() result(table)
    type(ac_hash_table),pointer :: table
    table=>nsfsim_data%inputs
    if(associated(alternate_table)) table=>alternate_table
  end function

  recursive subroutine aurora_adapter_call(state,table,operation,ierr,error_key)
    type(adapter_runtime),target,intent(inout) :: state
    type(ac_hash_table),target,intent(inout) :: table
    integer,intent(in) :: operation
    integer(c_int),intent(out) :: ierr
    character(KL),intent(out) :: error_key

    runtime=>state
    alternate_table=>table
    ierr=0
    select case(operation)
    case(aurora_adapter_init)
       call aurora_nsfsim_init(ierr)
    case(aurora_adapter_step)
       call aurora_nsfsim_step(ierr)
    case(aurora_adapter_sync)
       call aurora_nsfsim_sync(ierr)
    case(aurora_adapter_free)
       call aurora_nsfsim_free()
    end select
    error_key=runtime%last_key
    runtime=>default_runtime
    nullify(alternate_table)
  end subroutine

  ! ====================================================================== entry points

  subroutine aurora_nsfsim_init(ierr) bind(C, name='aurora_nsfsim_init')
    integer(c_int), intent(out) :: ierr
    integer(c_int), pointer :: zs(:)
    real(c_double), pointer :: as(:)
    integer :: n_imp, k, nz_, na, neutralflag

    ierr = E_OK
    call aurora_nsfsim_free()

    call get_i1('aurora_imp_Z', zs, n_imp, ierr);  if (ierr /= 0) return
    call get_r1('aurora_imp_A', as, na, ierr);     if (ierr /= 0) return
    if (na /= n_imp .or. n_imp < 1) then
       call fail('aurora_imp_A', E_SHAPE, ierr);  return
    end if

    runtime%n_sub     = iscal('aurora_n_substeps', 1, ierr)
    runtime%alg_opt   = iscal('aurora_alg_opt', 1, ierr)
    runtime%evolneut  = iscal('aurora_evolneut', 0, ierr)
    runtime%cx_on     = iscal('aurora_cx_on', 0, ierr)
    runtime%edge_mode = iscal('aurora_edge_model', 0, ierr)
    runtime%n_sol     = iscal('aurora_n_sol', -1, ierr)
    runtime%facit_on  = iscal('aurora_facit_on', 0, ierr)
    runtime%rot_model = iscal('aurora_facit_rotation_model', 0, ierr)
    runtime%Zi_main   = dble(iscal('aurora_main_Z', 1, ierr))
    runtime%A_main    = rscal('aurora_main_A', 2.d0, ierr)
    runtime%bound_sep = rscal('aurora_bound_sep', 2.d0, ierr)
    runtime%lim_sep   = rscal('aurora_lim_sep', 1.d0, ierr)
    runtime%dlen      = rscal('aurora_decay_length_boundary', 0.05d0, ierr)
    runtime%dec_ne    = rscal('aurora_sol_decay_ne', 0.d0, ierr)
    runtime%dec_te    = rscal('aurora_sol_decay_Te', 1.d0, ierr)
    runtime%dec_ti    = rscal('aurora_sol_decay_Ti', 1.d0, ierr)
    runtime%clen_div  = rscal('aurora_clen_divertor', 17.d0, ierr)
    runtime%clen_lim  = rscal('aurora_clen_limiter', 0.5d0, ierr)
    runtime%mach_sol  = rscal('aurora_SOL_mach', 0.1d0, ierr)
    runtime%rcl       = rscal('aurora_wall_recycling', 0.d0, ierr)
    runtime%rcmb      = rscal('aurora_div_recomb_ratio', 1.d0, ierr)
    runtime%screen    = rscal('aurora_div_neut_screen', 0.d0, ierr)
    runtime%taudiv    = rscal('aurora_tau_div_SOL', 0.05d0, ierr)
    runtime%taupump   = rscal('aurora_tau_pump', 0.5d0, ierr)
    runtime%tauwret   = rscal('aurora_tau_rcl_ret', 0.05d0, ierr)
    runtime%S_pump    = rscal('aurora_S_pump', 0.d0, ierr)
    runtime%voldiv    = rscal('aurora_vol_div', 0.d0, ierr)
    runtime%volpump   = rscal('aurora_vol_pump', 0.d0, ierr)
    runtime%cond      = rscal('aurora_L_divpump', 0.d0, ierr)
    runtime%leak      = rscal('aurora_L_leak', 0.d0, ierr)
    runtime%surfmain  = rscal('aurora_surf_mainwall', 1.d5, ierr)
    runtime%surfdiv   = rscal('aurora_surf_divwall', 1.d4, ierr)
    runtime%src_cm_out = rscal('aurora_source_cm_out_lcfs', 1.d0, ierr)
    runtime%saw_width = rscal('aurora_saw_crash_width', 1.d0, ierr)
    if (ierr /= 0) return
    if (runtime%n_sol < 1) then
       call fail('aurora_n_sol', E_MISSING, ierr);  return
    end if
    if (runtime%n_sub < 1) then
       call fail('aurora_n_substeps', E_VALUE, ierr);  return
    end if

    runtime%balanced=iscal('aurora_coupling_on',0,ierr)==1.and.iscal('aurora_feedback',1,ierr)==1
    neutralflag=iscal('aurora_cx_dual',0,ierr)
    if(ierr/=0) return
    if(neutralflag<0.or.neutralflag>1.or. &
         (neutralflag==1.and.(.not.runtime%balanced.or.runtime%cx_on/=1))) then
       call fail('aurora_cx_dual',E_VALUE,ierr);return
    endif
    runtime%cx_dual=neutralflag==1
    runtime%atomic_rtol=rscal('aurora_atomic_rtol',1.d-4,ierr)
    runtime%cx_rtol=rscal('aurora_cx_rtol',1.d-6,ierr)
    if(ierr/=0) return
    if(.not.ieee_is_finite(runtime%atomic_rtol).or..not.ieee_is_finite(runtime%cx_rtol).or. &
         runtime%atomic_rtol<=0.d0.or.runtime%atomic_rtol>=.1d0.or. &
         runtime%cx_rtol<=0.d0.or.runtime%cx_rtol>=.1d0) then
       call fail('aurora_atomic_rtol/cx_rtol',E_VALUE,ierr);return
    endif
    if(runtime%balanced.and.runtime%cx_on/=0) then
       runtime%cx_model=iscal('aurora_cx_rate_model',-1,ierr)
       if(ierr/=0) return
       if(runtime%cx_model<0.or.runtime%cx_model>2) then
          call fail('aurora_cx_rate_model',E_VALUE,ierr);return
       endif
    endif
    if(runtime%cx_dual) then
       runtime%donor_I_dt(1)=rscal('aurora_cx_D_I_eV',-1.d0,ierr)
       runtime%donor_I_dt(2)=rscal('aurora_cx_T_I_eV',-1.d0,ierr)
       if(ierr/=0) return
       if(any(runtime%donor_I_dt<=0.d0).or..not.all(ieee_is_finite(runtime%donor_I_dt))) then
          call fail('aurora_cx_D/T_I_eV',E_VALUE,ierr);return
       endif
    endif
    neutralflag=iscal('aurora_cx_neutral_on',1,ierr)
    if(ierr/=0) return
    if(neutralflag<0.or.neutralflag>1) then
       call fail('aurora_cx_neutral_on',E_VALUE,ierr);return
    endif
    runtime%neutral_on=runtime%balanced.and.runtime%cx_on/=0.and.neutralflag==1
    if(runtime%balanced.and.(runtime%alg_opt/=1.or.(runtime%cx_on/=0.and.runtime%evolneut/=0))) then
       call fail('aurora_alg_opt/evolneut',E_VALUE,ierr);return
    endif
    if(any(zs<1).or.any(zs>118).or.any(.not.ieee_is_finite(as)).or.any(as<=0.d0)) then
       call fail('aurora_imp_Z/A',E_VALUE,ierr);return
    endif
    do k=1,n_imp
       if(count(zs==zs(k))/=1) then
          call fail('aurora_imp_Z',E_VALUE,ierr);return
       endif
    enddo
    if(runtime%balanced.and.runtime%cx_on/=0.and..not.runtime%cx_dual) then
       runtime%donor_I=rscal('aurora_cx_donor_I_eV',-1.d0,ierr)
       if(ierr/=0) return
       if(.not.ieee_is_finite(runtime%donor_I).or.runtime%donor_I<=0.d0) then
          call fail('aurora_cx_donor_I_eV',E_VALUE,ierr);return
       endif
       na=iscal('aurora_cx_donor_A',2,ierr)
       if(ierr/=0) return
       if(na<1.or.na>3) then
          call fail('aurora_cx_donor_A',E_VALUE,ierr);return
       endif
       runtime%donor_mass=DONOR_MASS(na)
    endif
    allocate(runtime%imps(n_imp))
    do k = 1, n_imp
       nz_ = zs(k)
       runtime%imps(k)%Z = nz_
       runtime%imps(k)%nion = nz_ + 1
       if(runtime%balanced) then
          call read_potentials(nz_,runtime%imps(k)%potentials,ierr)
          if(ierr/=0) return
       endif
       runtime%imps(k)%A = as(k)
       runtime%imps(k)%E0 = rscal(zkey(nz_, 'source_energy'), 3.d0, ierr)
       call read_adas(nz_, 'scd', nz_, runtime%imps(k)%scd, ierr);  if (ierr /= 0) return
       call read_adas(nz_, 'acd', nz_, runtime%imps(k)%acd, ierr);  if (ierr /= 0) return
       call read_adas(nz_, 'plt', nz_, runtime%imps(k)%plt, ierr);  if (ierr /= 0) return
       call read_adas(nz_, 'prb', nz_, runtime%imps(k)%prb, ierr);  if (ierr /= 0) return
       if (runtime%cx_on /= 0) then
          call read_adas(nz_, 'ccd', -1, runtime%imps(k)%ccd, ierr);  if (ierr /= 0) return
          if(runtime%balanced) then
             if(runtime%imps(k)%ccd%nst/=nz_) then
                call fail(zkey(nz_,'ccd_logdata'),E_SHAPE,ierr);return
             endif
             call read_adas(nz_,'prc',nz_,runtime%imps(k)%prc,ierr);if(ierr/=0) return
             if(runtime%cx_model==1) then
                runtime%imps(k)%cx_MH=rscal(zkey(nz_,'cx_MH'),-1.d0,ierr);if(ierr/=0) return
                if(.not.ieee_is_finite(runtime%imps(k)%cx_MH).or.runtime%imps(k)%cx_MH<=0.d0) then
                   call fail(zkey(nz_,'cx_MH'),E_VALUE,ierr);return
                endif
             endif
          endif
       else
          allocate(runtime%imps(k)%ccd%ne(2), runtime%imps(k)%ccd%te(2), runtime%imps(k)%ccd%data(2, 2, 1))
          runtime%imps(k)%ccd%nne = 2;  runtime%imps(k)%ccd%nt = 2;  runtime%imps(k)%ccd%nst = 1
          runtime%imps(k)%ccd%ne = 0.d0;  runtime%imps(k)%ccd%te = 0.d0;  runtime%imps(k)%ccd%data = 0.d0
       end if
    end do
    runtime%initialized = .true.
  end subroutine aurora_nsfsim_init


  recursive subroutine aurora_nsfsim_step(ierr) bind(C, name='aurora_nsfsim_step')
    integer(c_int), intent(out) :: ierr

    real(c_double), pointer :: rho(:), vol(:), ne(:), te(:), ti(:), ni(:), zeff(:), q(:)
    real(c_double), pointer :: n0p(:), machp(:), Rc(:, :), Zc(:, :), p2(:, :)
    real(c_double), pointer :: nz(:, :), wprev(:), res(:), R0prev(:),material_n(:),material_u(:),losses(:)
    real(c_double), allocatable, target :: n0(:), mach(:)
    real(c_double), allocatable :: Rcont(:, :), Zcont(:, :), Dan(:, :), Van(:, :)
    real(c_double), allocatable :: rvol(:), dummy(:)
    real(c_double),allocatable :: old_nz(:,:),delta_e(:),delta_i(:),Tf(:),Tif(:),pe(:),heat_i(:)
    real(c_double),pointer :: neutral_T(:)
    real(c_double),allocatable :: cx_delta(:,:),cx_rate(:,:,:),cx_prc(:,:,:),cx_events(:),cx_rad(:),cx_heat(:)
    real(c_double),allocatable :: mix_n0(:,:),mix_T(:,:),mix_events(:,:),mix_rad(:,:),mix_heat(:,:)
    real(c_double) :: donor_I
    real(c_double) :: dt, R0_m, R0_cm, B0, a_m, src, src_div, r_saw, R0_old
    integer :: n_rho, nr, nth, k, z, m, saw_on, aerr, nion

    ierr = E_OK
    if (.not. runtime%initialized) then
       call fail('aurora_nsfsim_init', E_NOINIT, ierr);  return
    end if

    ! ---- plasma stat
    dt = rscal('plasma_dt', -1.d0, ierr)
    if (ierr /= 0) return
    if (dt <= 0.d0) then
       call fail('plasma_dt', E_VALUE, ierr);  return
    end if
    call get_r1('plasma_rho', rho, n_rho, ierr);              if (ierr /= 0) return
    call get_r1n('plasma_volume', n_rho, vol, ierr);          if (ierr /= 0) return
    call get_r1n('plasma_ne', n_rho, ne, ierr);               if (ierr /= 0) return
    call get_r1n('plasma_Te', n_rho, te, ierr);               if (ierr /= 0) return
    call get_r1n('plasma_Ti', n_rho, ti, ierr);               if (ierr /= 0) return
    R0_m = rscal('plasma_R0', -1.d0, ierr)
    if (ierr /= 0) return
    if (R0_m <= 0.d0) then
       call fail('plasma_R0', E_MISSING, ierr);  return
    end if
    R0_cm = R0_m * 100.d0

    allocate(n0(n_rho), mach(n_rho))
    n0 = 0.d0
    mach = 0.d0
    if (runtime%cx_on /= 0) then
       call get_r1n('plasma_n0', n_rho, n0p, ierr);  if (ierr /= 0) return
       n0 = n0p * 1.d-6
    end if

    if (runtime%facit_on /= 0) then
       call get_r1n('plasma_ni_main', n_rho, ni, ierr);   if (ierr /= 0) return
       call get_r1n('plasma_zeff', n_rho, zeff, ierr);    if (ierr /= 0) return
       call get_r1n('plasma_q', n_rho, q, ierr);          if (ierr /= 0) return
       B0 = rscal('plasma_B0', 0.d0, ierr)
       a_m = rscal('plasma_aminor', 0.d0, ierr)
       if (ierr /= 0) return
       if (B0 == 0.d0) then
          call fail('plasma_B0', E_MISSING, ierr);  return
       end if
       if (a_m <= 0.d0) then
          call fail('plasma_aminor', E_MISSING, ierr);  return
       end if
       if (present_key('plasma_mach_i')) then
          call get_r1n('plasma_mach_i', n_rho, machp, ierr);  if (ierr /= 0) return
          mach = machp
       end if
       call get_r2('plasma_R_contours', n_rho, Rc, nth, ierr);  if (ierr /= 0) return
       call get_r2n('plasma_Z_contours', n_rho, nth, Zc, ierr); if (ierr /= 0) return
       allocate(Rcont(n_rho, nth), Zcont(n_rho, nth))
       Rcont = Rc
       Zcont = Zc
    else
       nth = 1
       allocate(Rcont(n_rho, 1), Zcont(n_rho, 1))
       Rcont = 0.d0
       Zcont = 0.d0
       B0 = 0.d0
       a_m = 1.d0
       ni => mach
       zeff => mach
       q => mach
    end if

    saw_on = iscal('plasma_saw_crash', 0, ierr)
    r_saw = rscal('plasma_saw_radius', 0.d0, ierr) * 100.d0
    if (ierr /= 0) return

    nr = n_rho + runtime%n_sol
    if (nr /= runtime%nr_alloc) then
       call alloc_outputs(n_rho, nr)
       runtime%nr_alloc = nr
    end if
    call state_r1(trim('aurora_R0_prev'), 1, runtime%own_R0prev, R0prev, ierr)
    if (ierr /= 0) return
    R0_old = R0prev(1)
    allocate(rvol(nr), dummy(1))

    if(allocated(runtime%cx_total)) then
       if(size(runtime%cx_total)/=n_rho) deallocate(runtime%cx_total)
    endif
    if(.not.allocated(runtime%cx_total)) allocate(runtime%cx_total(n_rho))
    runtime%cx_total=0.d0
    if(runtime%balanced.and.runtime%cx_on/=0.and.runtime%cx_dual) then
       if(.not.allocated(runtime%cx_total_dt)) then
          allocate(runtime%cx_total_dt(n_rho,2),runtime%cx_rad_dt(n_rho,2),runtime%cx_heat_dt(n_rho,2))
       endif
       allocate(mix_n0(n_rho,2),mix_T(n_rho,2))
       call get_r1n('plasma_cx_D_n0',n_rho,n0p,ierr);if(ierr/=0) return
       mix_n0(:,1)=n0p*1.d-6
       call get_r1n('plasma_cx_T_n0',n_rho,n0p,ierr);if(ierr/=0) return
       mix_n0(:,2)=n0p*1.d-6
       call get_r1n('plasma_cx_D_T0',n_rho,neutral_T,ierr);if(ierr/=0) return
       mix_T(:,1)=neutral_T
       call get_r1n('plasma_cx_T_T0',n_rho,neutral_T,ierr);if(ierr/=0) return
       mix_T(:,2)=neutral_T
       runtime%cx_total_dt=0.d0;runtime%cx_rad_dt=0.d0;runtime%cx_heat_dt=0.d0
    endif
    if(runtime%balanced.and.runtime%cx_on/=0.and..not.runtime%cx_dual) then
       call get_r1n('plasma_cx_T0',n_rho,neutral_T,ierr);if(ierr/=0) return
       donor_I=runtime%donor_I
       if(donor_I<=0.d0.or.any(n0<0.d0).or.any(neutral_T<0.d0)) then
          call fail('aurora_cx_donor_I_eV/T0',E_VALUE,ierr);return
       endif
    endif

    do k = 1, size(runtime%imps)
       nion = runtime%imps(k)%nion
       z = runtime%imps(k)%Z
       call population_view(zkey(z,'nz'),nr,nion,runtime%imps(k)%own_nz,nz,ierr)
       if(ierr/=0) return
       call state_r1(zkey(z, 'vol_prev'), nr, runtime%imps(k)%own_wprev, wprev, ierr); if (ierr /= 0) return
       call state_r1(zkey(z, 'reservoirs'), 11, runtime%imps(k)%own_res, res, ierr);  if (ierr /= 0) return

       ! scenario (section 4.3)
       src = rscal(zkey(z, 'source_rate'), -1.d0, ierr)
       src_div = rscal(zkey(z, 'source_div'), 0.d0, ierr)
       if (ierr /= 0) return
       if (src < 0.d0) then
          call fail(zkey(z, 'source_rate'), E_MISSING, ierr);  return
       end if
       allocate(Dan(n_rho, nion), Van(n_rho, nion))
       call get_r2(zkey(z, 'D_anom'), n_rho, p2, m, ierr);  if (ierr /= 0) return
       call spread_charges(p2, m, nion, 1.d4, Dan, ierr)
       if (ierr /= 0) then
          call fail(zkey(z, 'D_anom'), E_SHAPE, ierr);  return
       end if
       call get_r2(zkey(z, 'V_anom'), n_rho, p2, m, ierr);  if (ierr /= 0) return
       call spread_charges(p2, m, nion, 1.d2, Van, ierr)
       if (ierr /= 0) then
          call fail(zkey(z, 'V_anom'), E_SHAPE, ierr);  return
       end if

       if(runtime%balanced) then
          call ledger_start(nr,runtime%imps(k)%potentials,runtime%atomic_rtol)
          allocate(old_nz(nr,nion),delta_e(nr),delta_i(nr),Tf(nr),Tif(nr),pe(nr),heat_i(nr))
          old_nz=nz
          ledger%material_neutrals=runtime%neutral_on
       endif
       call aur_advance(n_rho, runtime%n_sol, nion, nth, &
            vol, R0_cm, runtime%bound_sep, runtime%lim_sep, runtime%dlen, &
            ne * 1.d-6, te, ti, n0, runtime%dec_ne, runtime%dec_te, runtime%dec_ti, &
            Dan, Van, &
            runtime%facit_on, runtime%rot_model, runtime%Zi_main, runtime%A_main, runtime%imps(k)%A, ni, zeff, q, mach, &
            1, Rcont, Zcont, a_m, R0_m, B0, TRACE_FLOOR, &
            runtime%imps(k)%scd%nne, runtime%imps(k)%scd%nt, runtime%imps(k)%scd%ne, runtime%imps(k)%scd%te, runtime%imps(k)%scd%data, &
            runtime%imps(k)%acd%nne, runtime%imps(k)%acd%nt, runtime%imps(k)%acd%ne, runtime%imps(k)%acd%te, runtime%imps(k)%acd%data, &
            runtime%imps(k)%ccd%nne, runtime%imps(k)%ccd%nt, runtime%imps(k)%ccd%nst, runtime%imps(k)%ccd%ne, runtime%imps(k)%ccd%te, &
            runtime%imps(k)%ccd%data, &
            runtime%imps(k)%plt%nne, runtime%imps(k)%plt%nt, runtime%imps(k)%plt%ne, runtime%imps(k)%plt%te, runtime%imps(k)%plt%data, &
            runtime%imps(k)%prb%nne, runtime%imps(k)%prb%nt, runtime%imps(k)%prb%ne, runtime%imps(k)%prb%te, runtime%imps(k)%prb%data, &
            merge(0,runtime%cx_on,runtime%balanced), runtime%evolneut, runtime%alg_opt, &
            src, runtime%imps(k)%E0, runtime%src_cm_out, src_div, &
            runtime%edge_mode, runtime%rcl, runtime%screen, runtime%rcmb, runtime%taudiv, runtime%taupump, runtime%tauwret, &
            runtime%S_pump, runtime%voldiv, runtime%cond, runtime%volpump, runtime%leak, runtime%surfmain, runtime%surfdiv, &
            runtime%clen_div, runtime%clen_lim, runtime%mach_sol, &
            dt, runtime%n_sub, saw_on, r_saw, runtime%saw_width, &
            nz, wprev, R0_old, res, &
            rvol, runtime%imps(k)%D, runtime%imps(k)%V, runtime%imps(k)%n_tot, runtime%imps(k)%n_z1, runtime%imps(k)%n_z2, &
            runtime%imps(k)%zmean, runtime%imps(k)%P_line, runtime%imps(k)%P_cont, runtime%imps(k)%N_core(1), &
            runtime%imps(k)%edge, aerr)
       deallocate(Dan, Van)
       if(runtime%balanced) runtime%imps(k)%P_atomic= &
            matmul(ledger%delta(1:n_rho,:),ledger%energy)*1.602176634d-13/dt
       if(runtime%neutral_on.and.aerr==0) then
          call neutral_views(k,nr,material_n,material_u,losses,ierr)
          if(ierr/=0) then
             call ledger_stop();return
          endif
          call advance_material(k,n_rho,nr,nz,rvol,wprev,ne,te,ti,dt,ierr)
          if(ierr/=0) then
             call ledger_stop();return
          endif
       endif
       if(runtime%balanced.and.aerr==0.and.runtime%cx_on/=0) then
          allocate(cx_delta(n_rho,nion),cx_rate(n_rho,nion-1,2),cx_prc(n_rho,nion-1,2), &
               cx_events(n_rho),cx_rad(n_rho),cx_heat(n_rho))
          if(runtime%cx_dual) then
             do m=1,2
                call cx_coefficients(k,n_rho,ne,ti,mix_T(:,m),DONOR_MASS(m+1),m+1,cx_rate(:,:,m),cx_prc(:,:,m),ierr)
                if(ierr/=0) then
                   call ledger_stop();return
                endif
             enddo
          else
             call cx_coefficients(k,n_rho,ne,ti,neutral_T,runtime%donor_mass, &
                  iscal('aurora_cx_donor_A',2,ierr),cx_rate(:,:,1),cx_prc(:,:,1),ierr)
             if(ierr/=0) then
                call ledger_stop();return
             endif
          endif
          if(runtime%cx_dual) then
             allocate(mix_events(n_rho,2),mix_rad(n_rho,2),mix_heat(n_rho,2))
             if(runtime%neutral_on) then
                call cx_advance_mixture(nz(1:n_rho,:),mix_n0,cx_rate,cx_prc,runtime%imps(k)%potentials, &
                     mix_T,runtime%donor_I_dt,dt,cx_delta,mix_events,mix_rad,mix_heat,aerr, &
                     material_n(1:n_rho),material_u(1:n_rho),ti,runtime%cx_rtol)
             else
                call cx_advance_mixture(nz(1:n_rho,:),mix_n0,cx_rate,cx_prc,runtime%imps(k)%potentials, &
                     mix_T,runtime%donor_I_dt,dt,cx_delta,mix_events,mix_rad,mix_heat,aerr,rtol=runtime%cx_rtol)
             endif
             cx_events=sum(mix_events,dim=2);cx_rad=sum(mix_rad,dim=2);cx_heat=sum(mix_heat,dim=2)
             runtime%cx_total_dt=runtime%cx_total_dt+mix_events*1.d6
             runtime%cx_rad_dt=runtime%cx_rad_dt+mix_rad*1.d6/dt
             runtime%cx_heat_dt=runtime%cx_heat_dt+mix_heat*1.d6/dt
             deallocate(mix_events,mix_rad,mix_heat)
          else if(runtime%neutral_on) then
             call cx_advance(nz(1:n_rho,:),n0,cx_rate(:,:,1),cx_prc(:,:,1),runtime%imps(k)%potentials,neutral_T, &
                  donor_I,dt,cx_delta,cx_events,cx_rad,cx_heat,aerr,material_n(1:n_rho),material_u(1:n_rho),ti,runtime%cx_rtol)
          else
          call cx_advance(nz(1:n_rho,:),n0,cx_rate(:,:,1),cx_prc(:,:,1),runtime%imps(k)%potentials,neutral_T, &
               donor_I,dt,cx_delta,cx_events,cx_rad,cx_heat,aerr,rtol=runtime%cx_rtol)
          endif
          if(aerr/=0) then
             call ledger_stop();call fail(zkey(z,'cx'),E_VALUE,ierr);return
          endif
          runtime%imps(k)%cx_delta=cx_events*1.d6
          runtime%cx_total=runtime%cx_total+runtime%imps(k)%cx_delta
          runtime%imps(k)%P_cx_rad=cx_rad*1.d6/dt
          runtime%imps(k)%P_cx_i=cx_heat*1.d6/dt
          ! Remove CX as well as electron reactions from the transport-only residual.
          ledger%delta(1:n_rho,:)=ledger%delta(1:n_rho,:)+cx_delta
          deallocate(cx_rate,cx_prc,cx_events,cx_rad,cx_heat)
       endif
       if(runtime%balanced) then
          if(allocated(cx_delta)) then
             deallocate(cx_delta)
          endif
          runtime%imps(k)%P_photon=ledger%photons(1:n_rho)*1.d6/dt
          delta_e=0.d0
          do m=2,nion
             delta_e=delta_e+dble(m-1)*(nz(:,m)-old_nz(:,m)-ledger%delta(:,m))*1.d6
          enddo
          delta_i=sum(nz(:,2:)-old_nz(:,2:)-ledger%delta(:,2:),dim=2)*1.d6
          Tf=te(n_rho);Tf(1:n_rho)=te
          Tif=ti(n_rho);Tif(1:n_rho)=ti
          call thermal_flux_power(wprev*1.d-6,delta_e,Tf,dt,pe)
          call thermal_flux_power(wprev*1.d-6,delta_i,Tif,dt,heat_i)
          runtime%imps(k)%P_trans_e=pe(1:n_rho)
          runtime%imps(k)%P_trans_i=heat_i(1:n_rho)+runtime%imps(k)%P_neutral_i
          ! New ions thermalize from the specified neutral injection energy.
          delta_i=sum(ledger%delta(:,2:),dim=2)*1.d6/dt
          runtime%imps(k)%P_trans_i=runtime%imps(k)%P_trans_i+1.602176634d-19* &
               (ledger%birth(1:n_rho)*1.d6/dt*merge(runtime%imps(k)%E0,ti,runtime%imps(k)%E0>0.d0)- &
               ledger%death(1:n_rho)*1.d6/dt*1.5d0*ti)
          deallocate(old_nz,delta_e,delta_i,Tf,Tif,pe,heat_i)
          call ledger_stop()
       endif
       if (aerr /= 0) then
          call fail(zkey(z, 'nz'), E_ADVANCE + aerr, ierr);  return
       end if
       if(runtime%balanced.and.runtime%cx_on/=0) then
          call aur_moments(n_rho,nion,nz(1:n_rho,:),runtime%imps(k)%n_tot,runtime%imps(k)%n_z1, &
               runtime%imps(k)%n_z2,runtime%imps(k)%zmean)
          runtime%imps(k)%N_core(1)=sum(wprev(1:n_rho)*sum(nz(1:n_rho,:),dim=2))
       endif
       R0_old = R0prev(1)        ! every impurity sees the previous R0

       ! ---- outputs (section 4.6), SI
       runtime%imps(k)%n_tot = runtime%imps(k)%n_tot * 1.d6
       runtime%imps(k)%n_z1 = runtime%imps(k)%n_z1 * 1.d6
       runtime%imps(k)%n_z2 = runtime%imps(k)%n_z2 * 1.d6
       runtime%imps(k)%P_line = runtime%imps(k)%P_line * 1.d6
       runtime%imps(k)%P_cont = runtime%imps(k)%P_cont * 1.d6
       runtime%imps(k)%D = runtime%imps(k)%D * 1.d-4
       runtime%imps(k)%V = runtime%imps(k)%V * 1.d-2
       runtime%imps(k)%edge = runtime%imps(k)%edge * (2.d0 * PI * R0_cm)
       runtime%imps(k)%n_ions=sum(nz(1:n_rho,2:),dim=2)*1.d6
       if(runtime%neutral_on) call material_outputs(k,n_rho,nr,nz,wprev,rvol,ne,te,ierr)
       if(ierr/=0) return
       call publish1(zkey(z,'n_ions'),runtime%imps(k)%n_ions)
       call publish1(zkey(z, 'n_tot'), runtime%imps(k)%n_tot)
       call publish1(zkey(z, 'n_Z1'), runtime%imps(k)%n_z1)
       call publish1(zkey(z, 'n_Z2'), runtime%imps(k)%n_z2)
       call publish1(zkey(z, 'Zmean'), runtime%imps(k)%zmean)
       call publish1(zkey(z, 'P_line'), runtime%imps(k)%P_line)
       call publish1(zkey(z, 'P_cont'), runtime%imps(k)%P_cont)
       call publish2(zkey(z, 'D'), runtime%imps(k)%D)
       call publish2(zkey(z, 'V'), runtime%imps(k)%V)
       call publish1(zkey(z, 'N_core'), runtime%imps(k)%N_core)
       if(runtime%balanced) then
          call publish1(zkey(z,'cx_delta'),runtime%imps(k)%cx_delta)
          call publish1(zkey(z,'P_cx_rad'),runtime%imps(k)%P_cx_rad)
          call publish1(zkey(z,'P_cx_i'),runtime%imps(k)%P_cx_i)
          call publish1(zkey(z,'P_atomic'),runtime%imps(k)%P_atomic)
          call publish1(zkey(z,'P_photon'),runtime%imps(k)%P_photon)
          call publish1(zkey(z,'P_trans_e'),runtime%imps(k)%P_trans_e)
          call publish1(zkey(z,'P_trans_i'),runtime%imps(k)%P_trans_i)
       endif
       call publish1(zkey(z, 'edge_fluxes'), runtime%imps(k)%edge)
    end do

    if(runtime%balanced) call publish1('aurora_cx_consumed',runtime%cx_total)
    if(runtime%cx_dual) then
       call publish1('aurora_cx_D_consumed',runtime%cx_total_dt(:,1))
       call publish1('aurora_cx_T_consumed',runtime%cx_total_dt(:,2))
       call publish1('aurora_cx_D_P_rad',runtime%cx_rad_dt(:,1))
       call publish1('aurora_cx_T_P_rad',runtime%cx_rad_dt(:,2))
       call publish1('aurora_cx_D_P_i',runtime%cx_heat_dt(:,1))
       call publish1('aurora_cx_T_P_i',runtime%cx_heat_dt(:,2))
    endif
    R0prev(1) = R0_cm
    runtime%out_rvol = rvol
    runtime%out_rho = rvol / rvol(n_rho)
    call publish1('aurora_rvol', runtime%out_rvol)
    call publish1('aurora_rho', runtime%out_rho)
  end subroutine aurora_nsfsim_step


  recursive subroutine aurora_nsfsim_allocate_state(ncore,ierr)
    integer,intent(in) :: ncore
    integer(c_int),intent(out) :: ierr
    real(c_double),pointer :: p(:),p2(:,:)
    integer :: k,nr
    ierr=0
    if(.not.runtime%initialized) then
       call fail('aurora_nsfsim_init',E_NOINIT,ierr);return
    endif
    nr=ncore+runtime%n_sol
    if(runtime%nr_alloc/=nr) then
       call alloc_outputs(ncore,nr)
       runtime%nr_alloc=nr
    endif
    if(allocated(runtime%cx_total)) then
       if(size(runtime%cx_total)/=ncore) deallocate(runtime%cx_total)
    endif
    if(.not.allocated(runtime%cx_total)) then
       allocate(runtime%cx_total(ncore));runtime%cx_total=0.d0
    endif
    if(.not.present_key('aurora_cx_consumed')) call publish1('aurora_cx_consumed',runtime%cx_total)
    if(runtime%cx_dual.and..not.allocated(runtime%cx_total_dt)) then
       allocate(runtime%cx_total_dt(ncore,2),runtime%cx_rad_dt(ncore,2),runtime%cx_heat_dt(ncore,2))
       runtime%cx_total_dt=0.d0;runtime%cx_rad_dt=0.d0;runtime%cx_heat_dt=0.d0
       if(.not.present_key('aurora_cx_D_consumed')) call publish1('aurora_cx_D_consumed',runtime%cx_total_dt(:,1))
       if(.not.present_key('aurora_cx_T_consumed')) call publish1('aurora_cx_T_consumed',runtime%cx_total_dt(:,2))
       if(.not.present_key('aurora_cx_D_P_rad')) call publish1('aurora_cx_D_P_rad',runtime%cx_rad_dt(:,1))
       if(.not.present_key('aurora_cx_T_P_rad')) call publish1('aurora_cx_T_P_rad',runtime%cx_rad_dt(:,2))
       if(.not.present_key('aurora_cx_D_P_i')) call publish1('aurora_cx_D_P_i',runtime%cx_heat_dt(:,1))
       if(.not.present_key('aurora_cx_T_P_i')) call publish1('aurora_cx_T_P_i',runtime%cx_heat_dt(:,2))
    endif
    call state_r1('aurora_R0_prev',1,runtime%own_R0prev,p,ierr)
    do k=1,size(runtime%imps)
       if(ierr/=0) return
       call population_view(zkey(runtime%imps(k)%Z,'nz'),nr,runtime%imps(k)%nion,runtime%imps(k)%own_nz,p2,ierr)
       if(ierr/=0) return
       call state_r1(zkey(runtime%imps(k)%Z,'vol_prev'),nr,runtime%imps(k)%own_wprev,p,ierr)
       if(ierr/=0) return
       call state_r1(zkey(runtime%imps(k)%Z,'reservoirs'),11,runtime%imps(k)%own_res,p,ierr)
       if(ierr/=0) return
       if(runtime%neutral_on) then
          call allocate_material(k,ncore,nr,ierr);if(ierr/=0) return
       endif
       runtime%imps(k)%n_ions=sum(p2(1:ncore,2:),dim=2)*1.d6
       if(runtime%balanced) call potential_moment(p2(1:ncore,:),runtime%imps(k)%potentials,runtime%imps(k)%U_ion)
       call aur_moments(ncore,runtime%imps(k)%nion,p2(1:ncore,:),runtime%imps(k)%n_tot, &
            runtime%imps(k)%n_z1,runtime%imps(k)%n_z2,runtime%imps(k)%zmean)
       runtime%imps(k)%n_tot=runtime%imps(k)%n_tot*1.d6
       runtime%imps(k)%n_z1=runtime%imps(k)%n_z1*1.d6
       runtime%imps(k)%n_z2=runtime%imps(k)%n_z2*1.d6
       if(runtime%balanced) then
          if(.not.present_key(zkey(runtime%imps(k)%Z,'cx_delta'))) &
               call publish1(zkey(runtime%imps(k)%Z,'cx_delta'),runtime%imps(k)%cx_delta)
          if(.not.present_key(zkey(runtime%imps(k)%Z,'P_cx_rad'))) &
               call publish1(zkey(runtime%imps(k)%Z,'P_cx_rad'),runtime%imps(k)%P_cx_rad)
          if(.not.present_key(zkey(runtime%imps(k)%Z,'P_cx_i'))) &
               call publish1(zkey(runtime%imps(k)%Z,'P_cx_i'),runtime%imps(k)%P_cx_i)
          if(.not.present_key(zkey(runtime%imps(k)%Z,'P_trans_e'))) &
               call publish1(zkey(runtime%imps(k)%Z,'P_trans_e'),runtime%imps(k)%P_trans_e)
          if(.not.present_key(zkey(runtime%imps(k)%Z,'P_trans_i'))) &
               call publish1(zkey(runtime%imps(k)%Z,'P_trans_i'),runtime%imps(k)%P_trans_i)
       endif
       if(.not.present_key(zkey(runtime%imps(k)%Z,'n_ions'))) &
            call publish1(zkey(runtime%imps(k)%Z,'n_ions'),runtime%imps(k)%n_ions)
       if(runtime%balanced) then
          if(.not.present_key(zkey(runtime%imps(k)%Z,'U_ion'))) &
               call publish1(zkey(runtime%imps(k)%Z,'U_ion'),runtime%imps(k)%U_ion)
          if(.not.present_key(zkey(runtime%imps(k)%Z,'P_atomic'))) &
               call publish1(zkey(runtime%imps(k)%Z,'P_atomic'),runtime%imps(k)%P_atomic)
          if(.not.present_key(zkey(runtime%imps(k)%Z,'P_photon'))) &
               call publish1(zkey(runtime%imps(k)%Z,'P_photon'),runtime%imps(k)%P_photon)
       endif
       if(.not.present_key(zkey(runtime%imps(k)%Z,'n_tot'))) call publish1(zkey(runtime%imps(k)%Z,'n_tot'),runtime%imps(k)%n_tot)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'n_Z1'))) call publish1(zkey(runtime%imps(k)%Z,'n_Z1'),runtime%imps(k)%n_z1)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'n_Z2'))) call publish1(zkey(runtime%imps(k)%Z,'n_Z2'),runtime%imps(k)%n_z2)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'P_line'))) call publish1(zkey(runtime%imps(k)%Z,'P_line'),runtime%imps(k)%P_line)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'P_cont'))) call publish1(zkey(runtime%imps(k)%Z,'P_cont'),runtime%imps(k)%P_cont)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'N_core'))) call publish1(zkey(runtime%imps(k)%Z,'N_core'),runtime%imps(k)%N_core)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'D'))) call publish2(zkey(runtime%imps(k)%Z,'D'),runtime%imps(k)%D)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'V'))) call publish2(zkey(runtime%imps(k)%Z,'V'),runtime%imps(k)%V)
       if(.not.present_key(zkey(runtime%imps(k)%Z,'edge_fluxes'))) &
            call publish1(zkey(runtime%imps(k)%Z,'edge_fluxes'),runtime%imps(k)%edge)
    enddo
  end subroutine

  ! Geometry/diagnostics refresh with NO time step, same at initialization.
  recursive subroutine aurora_nsfsim_sync(ierr) bind(C,name='aurora_nsfsim_sync')
    integer(c_int),intent(out) :: ierr
    real(c_double),pointer :: rho(:),vol(:),ne(:),te(:),nz(:,:),wp(:),res(:),Rprev(:)
    real(c_double),allocatable :: rv(:),pro(:),qpr(:),w(:),full(:),nef(:),tef(:)
    real(c_double),allocatable :: line(:,:),cont(:,:),pl(:),pc(:)
    real(c_double) :: R0,oldR,prox,lcfs
    integer :: nc,nr,k,ni,i,remap_error,z
    external :: aur_grid_from_volume,aur_volume_weights,aur_remap,aur_sol_extend,aur_moments,aur_radiation
    ierr=0
    if(.not.runtime%initialized) then
       call fail('aurora_nsfsim_init',E_NOINIT,ierr);return
    endif
    call get_r1('plasma_rho',rho,nc,ierr);if(ierr/=0) return
    call get_r1n('plasma_volume',nc,vol,ierr);if(ierr/=0) return
    call get_r1n('plasma_ne',nc,ne,ierr);if(ierr/=0) return
    call get_r1n('plasma_Te',nc,te,ierr);if(ierr/=0) return
    R0=rscal('plasma_R0',-1.d0,ierr)*100.d0
    if(ierr/=0) return
    if(nc<3.or.R0<=0.d0.or.vol(1)/=0.d0) then
       call fail('plasma_volume',E_VALUE,ierr);return
    endif
    do i=2,nc
       if(vol(i)<=vol(i-1)) then
          call fail('plasma_volume',E_VALUE,ierr);return
       endif
    enddo
    call aurora_nsfsim_allocate_state(nc,ierr);if(ierr/=0) return
    nr=nc+runtime%n_sol
    allocate(rv(nr),pro(nr),qpr(nr),w(nr),full(nr),nef(nr),tef(nr),pl(nr),pc(nr))
    call aur_grid_from_volume(nc,vol,R0,runtime%bound_sep,runtime%n_sol,rv,pro,qpr,prox,lcfs)
    call aur_volume_weights(nr,rv,pro,R0,w)
    full=0.d0;full(1:nc)=ne*1.d-6
    call aur_sol_extend(nr,rv,lcfs,full,runtime%dec_ne,nef)
    full=0.d0;full(1:nc)=te
    call aur_sol_extend(nr,rv,lcfs,full,runtime%dec_te,tef)
    nef=max(nef,1.d10);tef=max(tef,1.01d0)
    call state_r1('aurora_R0_prev',1,runtime%own_R0prev,Rprev,ierr);if(ierr/=0) return
    oldR=Rprev(1)
    do k=1,size(runtime%imps)
       ni=runtime%imps(k)%nion;z=runtime%imps(k)%Z
       call population_view(zkey(z,'nz'),nr,ni,runtime%imps(k)%own_nz,nz,ierr)
       if(ierr/=0) return
       call state_r1(zkey(z,'vol_prev'),nr,runtime%imps(k)%own_wprev,wp,ierr);if(ierr/=0) return
       call state_r1(zkey(z,'reservoirs'),11,runtime%imps(k)%own_res,res,ierr);if(ierr/=0) return
       if(any(wp(2:nr)>0.d0).and.(any(wp/=w).or.oldR/=R0)) then
          if(runtime%neutral_on) then
             call remap_material(k,nr,wp,w,ierr);if(ierr/=0) return
          endif
          call aur_remap(nr,ni,nz,wp,w,oldR,R0,res,remap_error)
          if(remap_error/=0) then
             call fail(zkey(z,'vol_prev'),E_ADVANCE+remap_error,ierr);return
          endif
       endif
       wp=w
       call aur_moments(nc,ni,nz(1:nc,:),runtime%imps(k)%n_tot,runtime%imps(k)%n_z1,runtime%imps(k)%n_z2,runtime%imps(k)%zmean)
       allocate(line(nr,ni-1),cont(nr,ni-1))
       call aur_radiation(nr,ni,nz,nef,tef, &
            runtime%imps(k)%plt%nne,runtime%imps(k)%plt%nt,runtime%imps(k)%plt%ne,runtime%imps(k)%plt%te,runtime%imps(k)%plt%data, &
            runtime%imps(k)%prb%nne,runtime%imps(k)%prb%nt,runtime%imps(k)%prb%ne,runtime%imps(k)%prb%te,runtime%imps(k)%prb%data,line,cont,pl,pc)
       deallocate(line,cont)
       runtime%imps(k)%n_tot=runtime%imps(k)%n_tot*1.d6;runtime%imps(k)%n_z1=runtime%imps(k)%n_z1*1.d6;runtime%imps(k)%n_z2=runtime%imps(k)%n_z2*1.d6
       runtime%imps(k)%P_line=pl(1:nc)*1.d6;runtime%imps(k)%P_cont=pc(1:nc)*1.d6
       runtime%imps(k)%N_core(1)=sum(w(1:nc)*sum(nz(1:nc,:),dim=2))
       runtime%imps(k)%n_ions=sum(nz(1:nc,2:),dim=2)*1.d6
       if(runtime%neutral_on) call material_outputs(k,nc,nr,nz,w,rv,ne,te,ierr)
       if(ierr/=0) return
       call publish1(zkey(z,'n_ions'),runtime%imps(k)%n_ions)
       if(runtime%balanced) then
          call potential_moment(nz(1:nc,:),runtime%imps(k)%potentials,runtime%imps(k)%U_ion)
          call publish1(zkey(z,'U_ion'),runtime%imps(k)%U_ion)
       endif
       call publish1(zkey(z,'N_core'),runtime%imps(k)%N_core)
       call publish1(zkey(z,'n_tot'),runtime%imps(k)%n_tot)
       call publish1(zkey(z,'n_Z1'),runtime%imps(k)%n_z1)
       call publish1(zkey(z,'n_Z2'),runtime%imps(k)%n_z2)
       call publish1(zkey(z,'Zmean'),runtime%imps(k)%zmean)
       call publish1(zkey(z,'P_line'),runtime%imps(k)%P_line)
       call publish1(zkey(z,'P_cont'),runtime%imps(k)%P_cont)
    enddo
    Rprev(1)=R0
    runtime%out_rvol=rv;runtime%out_rho=rv/lcfs
    call publish1('aurora_rvol',runtime%out_rvol)
    call publish1('aurora_rho',runtime%out_rho)
  end subroutine

  subroutine aurora_nsfsim_free() bind(C, name='aurora_nsfsim_free')
    integer :: i
    type(ac_hash_table),pointer :: table
    table=>input_table()
    do i = 1, runtime%n_registered
       call table%delete(runtime%registered(i))
    end do
    runtime%n_registered = 0
    call ledger_stop()
    if(allocated(runtime%cx_total)) deallocate(runtime%cx_total)
    if(allocated(runtime%cx_total_dt)) deallocate(runtime%cx_total_dt,runtime%cx_rad_dt,runtime%cx_heat_dt)
    if (allocated(runtime%registered)) deallocate(runtime%registered)
    if (allocated(runtime%imps)) deallocate(runtime%imps)
    if (allocated(runtime%own_R0prev)) deallocate(runtime%own_R0prev)
    if (allocated(runtime%out_rvol)) deallocate(runtime%out_rvol)
    if (allocated(runtime%out_rho)) deallocate(runtime%out_rho)
    runtime%nr_alloc = -1
    runtime%initialized = .false.
    runtime%last_key = ' '
  end subroutine aurora_nsfsim_free


  subroutine aurora_nsfsim_error_key(c_key) bind(C, name='aurora_nsfsim_error_key')
    character(kind=c_char), intent(out) :: c_key(KL)
    c_key = transfer(runtime%last_key, c_key)
  end subroutine aurora_nsfsim_error_key


  function zkey(z, suffix) result(key)
    integer, intent(in) :: z
    character(len=*), intent(in) :: suffix
    character(len=KL) :: key
    character(len=8) :: zs
    write(zs, '(I0)') z
    key = 'aurora_z' // trim(zs) // '_' // suffix
  end function zkey

  subroutine fail(key, code, ierr)
    character(len=*), intent(in) :: key
    integer, intent(in) :: code
    integer(c_int), intent(inout) :: ierr
    runtime%last_key = key
    ierr = code
  end subroutine fail

  logical function present_key(key)
    character(len=*), intent(in) :: key
    character(len=KL) :: k
    type(ac_hash_table),pointer :: table
    k = key
    table=>input_table()
    present_key = table%present(k)
  end function present_key

  subroutine look(key, want, ac, ierr)
    character(len=*), intent(in) :: key
    character, intent(in) :: want
    type(array_container), intent(out) :: ac
    integer(c_int), intent(inout) :: ierr
    character(len=KL) :: k
    type(ac_hash_table),pointer :: table
    k = key
    table=>input_table()
    if (.not. table%present(k)) then
       call fail(key, E_MISSING, ierr);  return
    end if
    call table%get(k, ac)
    if (ac%data_type /= want .or. ac%size_a < 1 .or. ac%size_b < 1) then
       call fail(key, E_SHAPE, ierr);  return
    end if
    if (.not. c_associated(ac%data)) call fail(key, E_NULL, ierr)
  end subroutine look

  subroutine get_r1(key, p, n, ierr)
    character(len=*), intent(in) :: key
    real(c_double), pointer, intent(out) :: p(:)
    integer, intent(out) :: n
    integer(c_int), intent(inout) :: ierr
    type(array_container) :: ac
    n = 0
    nullify(p)
    call look(key, 'd', ac, ierr);  if (ierr /= 0) return
    if (ac%size_b /= 1) then
       call fail(key, E_SHAPE, ierr);  return
    end if
    n = ac%size_a
    call c_f_pointer(ac%data, p, [n])
  end subroutine get_r1

  subroutine get_r1n(key, n, p, ierr)
    character(len=*), intent(in) :: key
    integer, intent(in) :: n
    real(c_double), pointer, intent(out) :: p(:)
    integer(c_int), intent(inout) :: ierr
    integer :: m
    call get_r1(key, p, m, ierr);  if (ierr /= 0) return
    if (m /= n) call fail(key, E_SHAPE, ierr)
  end subroutine get_r1n

  subroutine get_i1(key, p, n, ierr)
    character(len=*), intent(in) :: key
    integer(c_int), pointer, intent(out) :: p(:)
    integer, intent(out) :: n
    integer(c_int), intent(inout) :: ierr
    type(array_container) :: ac
    n = 0
    nullify(p)
    call look(key, 'i', ac, ierr);  if (ierr /= 0) return
    if (ac%size_b /= 1) then
       call fail(key, E_SHAPE, ierr);  return
    end if
    n = ac%size_a
    call c_f_pointer(ac%data, p, [n])
  end subroutine get_i1

  subroutine get_r2(key, n, p, m, ierr)
    character(len=*), intent(in) :: key
    integer, intent(in) :: n
    real(c_double), pointer, intent(out) :: p(:, :)
    integer, intent(out) :: m
    integer(c_int), intent(inout) :: ierr
    type(array_container) :: ac
    m = 0
    nullify(p)
    call look(key, 'd', ac, ierr);  if (ierr /= 0) return
    if (ac%size_a /= n) then
       call fail(key, E_SHAPE, ierr);  return
    end if
    m = ac%size_b
    call c_f_pointer(ac%data, p, [n, m])
  end subroutine get_r2

  subroutine get_r2n(key, n, m, p, ierr)
    character(len=*), intent(in) :: key
    integer, intent(in) :: n, m
    real(c_double), pointer, intent(out) :: p(:, :)
    integer(c_int), intent(inout) :: ierr
    integer :: mm
    call get_r2(key, n, p, mm, ierr);  if (ierr /= 0) return
    if (mm /= m) call fail(key, E_SHAPE, ierr)
  end subroutine get_r2n

  real(c_double) function rscal(key, default, ierr)
    character(len=*), intent(in) :: key
    real(c_double), intent(in) :: default
    integer(c_int), intent(inout) :: ierr
    real(c_double), pointer :: p(:)
    integer :: n
    rscal = default
    if (ierr /= 0) return
    if (.not. present_key(key)) return
    call get_r1(key, p, n, ierr);  if (ierr /= 0) return
    if (n /= 1) then
       call fail(key, E_SHAPE, ierr);  return
    end if
    rscal = p(1)
  end function rscal

  integer function iscal(key, default, ierr)
    character(len=*), intent(in) :: key
    integer, intent(in) :: default
    integer(c_int), intent(inout) :: ierr
    integer(c_int), pointer :: p(:)
    integer :: n
    iscal = default
    if (ierr /= 0) return
    if (.not. present_key(key)) return
    call get_i1(key, p, n, ierr);  if (ierr /= 0) return
    if (n /= 1) then
       call fail(key, E_SHAPE, ierr);  return
    end if
    iscal = p(1)
  end function iscal

  subroutine read_adas(z, t, nst_expected, tab, ierr)
    integer, intent(in) :: z, nst_expected
    character(len=*), intent(in) :: t
    type(adas_t), intent(inout) :: tab
    integer(c_int), intent(inout) :: ierr
    real(c_double), pointer :: pne(:), pte(:), pd(:, :)
    type(array_container) :: ac
    integer :: nne, nt
    call get_r1(zkey(z, t // '_logne'), pne, nne, ierr);  if (ierr /= 0) return
    call get_r1(zkey(z, t // '_logte'), pte, nt, ierr);   if (ierr /= 0) return
    call look(zkey(z, t // '_logdata'), 'd', ac, ierr);   if (ierr /= 0) return
    if (ac%size_a /= nne * nt .or. (nst_expected > 0 .and. ac%size_b /= nst_expected)) then
       call fail(zkey(z, t // '_logdata'), E_SHAPE, ierr);  return
    end if
    call c_f_pointer(ac%data, pd, [nne * nt, ac%size_b])
    tab%nne = nne
    tab%nt = nt
    tab%nst = ac%size_b
    allocate(tab%ne(nne), tab%te(nt), tab%data(nne, nt, tab%nst))
    tab%ne = pne
    tab%te = pte
    tab%data = reshape(pd, [nne, nt, tab%nst])
  end subroutine read_adas

  subroutine spread_charges(p, m, nion, factor, out, ierr)

    real(c_double), intent(in) :: p(:, :), factor
    integer, intent(in) :: m, nion
    real(c_double), intent(out) :: out(:, :)
    integer(c_int), intent(inout) :: ierr
    integer :: z
    if (m == 1) then
       do z = 1, nion
          out(:, z) = p(:, 1) * factor
       end do
       out(:, 1) = 0.d0
    else if (m == nion) then
       out = p * factor
    else
       ierr = E_SHAPE
    end if
  end subroutine spread_charges

  recursive subroutine remember(key)
    character(len=*), intent(in) :: key
    character(len=KL), allocatable :: tmp(:)
    character(len=KL) :: k
    integer :: i
    k = key
    do i = 1, runtime%n_registered
       if (runtime%registered(i) == k) return
    end do
    if (.not. allocated(runtime%registered)) allocate(runtime%registered(32))
    if (runtime%n_registered == size(runtime%registered)) then
       allocate(tmp(2 * runtime%n_registered))
       tmp(1:runtime%n_registered) = runtime%registered
       call move_alloc(tmp, runtime%registered)
    end if
    runtime%n_registered = runtime%n_registered + 1
    runtime%registered(runtime%n_registered) = k
  end subroutine remember

  subroutine publish1(key, arr)
    character(len=*), intent(in) :: key
    real(c_double), intent(in), target :: arr(:)
    character(len=KL) :: k
    type(ac_hash_table),pointer :: table
    k = key
    table=>input_table()
    call table%insert(k,array_container(int(size(arr),c_int),1_c_int,'d',c_loc(arr)))
    call remember(key)
  end subroutine publish1

  subroutine publish2(key, arr)
    character(len=*), intent(in) :: key
    real(c_double), intent(in), target :: arr(:, :)
    character(len=KL) :: k
    type(ac_hash_table),pointer :: table
    k = key
    table=>input_table()
    call table%insert(k,array_container(int(size(arr,1),c_int),int(size(arr,2),c_int),'d',c_loc(arr)))
    call remember(key)
  end subroutine publish2

  subroutine state_r1(key, n, own, p, ierr)
    character(len=*), intent(in) :: key
    integer, intent(in) :: n
    real(c_double), allocatable, target, intent(inout) :: own(:)
    real(c_double), pointer, intent(out) :: p(:)
    integer(c_int), intent(inout) :: ierr
    if (present_key(key)) then
       call get_r1n(key, n, p, ierr)
       return
    end if
    if (allocated(own)) deallocate(own)
    allocate(own(n))
    own = 0.d0
    call publish1(key, own)
    p => own
  end subroutine state_r1

  subroutine population_view(key, n, m, own, p, ierr)
    character(len=*), intent(in) :: key
    integer, intent(in) :: n, m
    real(c_double), allocatable, target, intent(inout) :: own(:, :)
    real(c_double), pointer, intent(out) :: p(:, :)
    integer(c_int), intent(inout) :: ierr
    if (present_key(key)) then
       call get_r2n(key, n, m, p, ierr)
       if(ierr==0) then
          if(.not.validate_input_population(p)) call fail(key,E_VALUE,ierr)
       endif
       return
    end if
    if (allocated(own)) deallocate(own)
    allocate(own(n, m))
    own = 0.d0
    call publish2(key, own)
    p => own
  end subroutine population_view

  subroutine alloc_outputs(n_rho, nr)
    integer, intent(in) :: n_rho, nr
    integer :: k, nion
    if (allocated(runtime%out_rvol)) deallocate(runtime%out_rvol, runtime%out_rho)
    allocate(runtime%out_rvol(nr), runtime%out_rho(nr))
    do k = 1, size(runtime%imps)
       nion = runtime%imps(k)%nion
       if (allocated(runtime%imps(k)%n_tot)) deallocate(runtime%imps(k)%n_tot, runtime%imps(k)%n_z1, runtime%imps(k)%n_z2, &
            runtime%imps(k)%zmean, runtime%imps(k)%P_line, runtime%imps(k)%P_cont, runtime%imps(k)%D, runtime%imps(k)%V, &
            runtime%imps(k)%N_core, runtime%imps(k)%edge)
       allocate(runtime%imps(k)%n_tot(n_rho), runtime%imps(k)%n_z1(n_rho), runtime%imps(k)%n_z2(n_rho), &
            runtime%imps(k)%zmean(n_rho), runtime%imps(k)%P_line(n_rho), runtime%imps(k)%P_cont(n_rho), &
            runtime%imps(k)%D(nr, nion), runtime%imps(k)%V(nr, nion), runtime%imps(k)%N_core(1), runtime%imps(k)%edge(8))
       if(allocated(runtime%imps(k)%P_atomic)) deallocate(runtime%imps(k)%P_atomic,runtime%imps(k)%P_photon, &
            runtime%imps(k)%U_ion,runtime%imps(k)%n_ions,runtime%imps(k)%P_trans_e,runtime%imps(k)%P_trans_i, &
            runtime%imps(k)%cx_delta,runtime%imps(k)%P_cx_rad,runtime%imps(k)%P_cx_i)
       allocate(runtime%imps(k)%P_atomic(n_rho),runtime%imps(k)%P_photon(n_rho), &
            runtime%imps(k)%U_ion(n_rho),runtime%imps(k)%n_ions(n_rho), &
            runtime%imps(k)%P_trans_e(n_rho),runtime%imps(k)%P_trans_i(n_rho), &
            runtime%imps(k)%cx_delta(n_rho),runtime%imps(k)%P_cx_rad(n_rho),runtime%imps(k)%P_cx_i(n_rho))
       if(allocated(runtime%imps(k)%nz_full)) deallocate(runtime%imps(k)%nz_full,runtime%imps(k)%P_neutral_i)
       allocate(runtime%imps(k)%nz_full(nr,nion),runtime%imps(k)%P_neutral_i(n_rho))
       runtime%imps(k)%nz_full=0.d0;runtime%imps(k)%P_neutral_i=0.d0
       runtime%imps(k)%cx_delta=0.d0;runtime%imps(k)%P_cx_rad=0.d0;runtime%imps(k)%P_cx_i=0.d0
       runtime%imps(k)%P_atomic=0.d0;runtime%imps(k)%P_photon=0.d0
       runtime%imps(k)%P_trans_e=0.d0;runtime%imps(k)%P_trans_i=0.d0
       runtime%imps(k)%U_ion=0.d0;runtime%imps(k)%n_ions=0.d0
       runtime%imps(k)%n_tot=0.d0;runtime%imps(k)%n_z1=0.d0;runtime%imps(k)%n_z2=0.d0;runtime%imps(k)%zmean=0.d0
       runtime%imps(k)%P_line=0.d0;runtime%imps(k)%P_cont=0.d0;runtime%imps(k)%D=0.d0;runtime%imps(k)%V=0.d0
       runtime%imps(k)%N_core=0.d0;runtime%imps(k)%edge=0.d0
    end do
  end subroutine alloc_outputs



  subroutine neutral_views(k,nr,n0,u0,losses,ierr)
    integer,intent(in) :: k,nr
    real(c_double),pointer,intent(out) :: n0(:),u0(:),losses(:)
    integer(c_int),intent(inout) :: ierr
    integer :: z
    z=runtime%imps(k)%Z
    call state_r1(zkey(z,'n0_state'),nr,runtime%imps(k)%own_n0,n0,ierr);if(ierr/=0) return
    call state_r1(zkey(z,'U0_state'),nr,runtime%imps(k)%own_u0,u0,ierr);if(ierr/=0) return
    call state_r1(zkey(z,'neutral_losses'),2,runtime%imps(k)%own_neutral_losses,losses,ierr)
  end subroutine

  subroutine allocate_material(k,nc,nr,ierr)
    integer,intent(in) :: k,nc,nr
    integer(c_int),intent(inout) :: ierr
    real(c_double),pointer :: n0(:),u0(:),losses(:)
    call neutral_views(k,nr,n0,u0,losses,ierr)
    if(ierr/=0) return
    if(any(n0<0.d0).or.any(u0<0.d0).or.any(n0==0.d0.and.u0/=0.d0).or. &
         .not.all(ieee_is_finite(n0)).or..not.all(ieee_is_finite(u0)).or. &
         any(losses<0.d0).or..not.all(ieee_is_finite(losses))) then
       call fail(zkey(runtime%imps(k)%Z,'n0_state/U0_state'),E_VALUE,ierr);return
    endif
    if(.not.present_key(zkey(runtime%imps(k)%Z,'nz_full'))) &
         call publish2(zkey(runtime%imps(k)%Z,'nz_full'),runtime%imps(k)%nz_full)
  end subroutine

  recursive subroutine remap_material(k,nr,oldw,neww,ierr)
    integer,intent(in) :: k,nr
    real(c_double),intent(in) :: oldw(:),neww(:)
    integer(c_int),intent(inout) :: ierr
    real(c_double),pointer :: n0(:),u0(:),losses(:)
    real(c_double) :: factor(nr)
    call neutral_views(k,nr,n0,u0,losses,ierr);if(ierr/=0) return
    factor(2:)=oldw(2:)/neww(2:);factor(1)=factor(2)
    n0=n0*factor;u0=u0*factor
  end subroutine

  recursive subroutine advance_material(k,nc,nr,nz,rv,w,ne,te,ti,dt,ierr)
    integer,intent(in) :: k,nc,nr
    real(c_double),intent(inout) :: nz(:,:)
    real(c_double),intent(in) :: rv(:),w(:),ne(:),te(:),ti(:),dt
    integer(c_int),intent(inout) :: ierr
    real(c_double),pointer :: n0(:),u0(:),losses(:),prof(:)
    real(c_double) :: full(nr),nef(nr),tef(nr),tif(nr),ion(nr),oldion(nr),dn(nr)
    real(c_double) :: s(nr,runtime%imps(k)%Z),r(nr,runtime%imps(k)%Z)
    real(c_double) :: plt(nr,runtime%imps(k)%Z),prb(nr,runtime%imps(k)%Z)
    real(c_double) :: ionized(nr),recombined(nr),atomic(nr),photons(nr),heat(nr),d(nr),v(nr),tau,ln,lu
    integer :: z,err
    z=runtime%imps(k)%Z
    call neutral_views(k,nr,n0,u0,losses,ierr);if(ierr/=0) return
    full=ne(nc)*1.d-6;full(1:nc)=ne*1.d-6
    call aur_sol_extend(nr,rv,rv(nc),full,runtime%dec_ne,nef)
    full=te(nc);full(1:nc)=te
    call aur_sol_extend(nr,rv,rv(nc),full,runtime%dec_te,tef)
    full=ti(nc);full(1:nc)=ti
    call aur_sol_extend(nr,rv,rv(nc),full,runtime%dec_ti,tif)
    nef=max(nef,1.d10);tef=max(tef,1.01d0);tif=max(tif,1.01d0)
    tif(1:nc)=ti
    d=0.d0;v=0.d0
    if(present_key(zkey(z,'D_neutral'))) then
       call get_r1n(zkey(z,'D_neutral'),nc,prof,ierr);if(ierr/=0) return
       d(1:nc)=prof*1.d4;d(nc+1:)=d(nc)
    endif
    if(present_key(zkey(z,'V_neutral'))) then
       call get_r1n(zkey(z,'V_neutral'),nc,prof,ierr);if(ierr/=0) return
       v(1:nc)=prof*1.d2;v(nc+1:)=v(nc)
    endif
    tau=rscal(zkey(z,'neutral_tau'),0.d0,ierr);if(ierr/=0) return
    if(tau<0.d0.or..not.ieee_is_finite(tau).or..not.all(ieee_is_finite(d)).or..not.all(ieee_is_finite(v))) then
       call fail(zkey(z,'neutral_transport'),E_VALUE,ierr);return
    endif
    full=0.d0
    if(tau>0.d0) full=1.d0/tau
    call neutral_transport(n0,u0,w*1.d-6,rv,d,v,full(1),dt,ln,lu,err)
    if(err/=0) then
       call fail(zkey(z,'neutral_transport'),E_VALUE,ierr);return
    endif
    losses(1)=losses(1)+ln;losses(2)=losses(2)+lu
    call aur_atom_interp(runtime%imps(k)%scd%nne,runtime%imps(k)%scd%nt,z, &
         runtime%imps(k)%scd%ne,runtime%imps(k)%scd%te,runtime%imps(k)%scd%data,nr,log10(nef),log10(tef),s)
    call aur_atom_interp(runtime%imps(k)%acd%nne,runtime%imps(k)%acd%nt,z, &
         runtime%imps(k)%acd%ne,runtime%imps(k)%acd%te,runtime%imps(k)%acd%data,nr,log10(nef),log10(tef),r)
    call aur_atom_interp(runtime%imps(k)%plt%nne,runtime%imps(k)%plt%nt,z, &
         runtime%imps(k)%plt%ne,runtime%imps(k)%plt%te,runtime%imps(k)%plt%data,nr,log10(nef),log10(tef),plt)
    call aur_atom_interp(runtime%imps(k)%prb%nne,runtime%imps(k)%prb%nt,z, &
         runtime%imps(k)%prb%ne,runtime%imps(k)%prb%te,runtime%imps(k)%prb%data,nr,log10(nef),log10(tef),prb)
    ion=nz(:,2)*1.d6;oldion=ion
    call neutral_reactions(n0,u0,ion,s(:,1),r(:,1),tif,runtime%imps(k)%potentials(1), &
         plt(:,1),prb(:,1),dt,ionized,recombined,atomic,photons,heat,err)
    if(err/=0) then
       call fail(zkey(z,'neutral_reactions'),E_VALUE,ierr);return
    endif
    nz(:,2)=ion*1.d-6
    ledger%delta(:,1)=ledger%delta(:,1)-(ion-oldion)*1.d-6
    ledger%delta(:,2)=ledger%delta(:,2)+(ion-oldion)*1.d-6
    ledger%photons=ledger%photons+photons*1.d-6
    runtime%imps(k)%P_atomic=runtime%imps(k)%P_atomic+atomic(1:nc)/dt
    runtime%imps(k)%P_neutral_i=heat(1:nc)/dt
  end subroutine

  recursive subroutine material_outputs(k,nc,nr,nz,w,rv,ne,te,ierr)
    integer,intent(in) :: k,nc,nr
    real(c_double),intent(in) :: nz(:,:),w(:),rv(:),ne(:),te(:)
    integer(c_int),intent(inout) :: ierr
    real(c_double),pointer :: n0(:),u0(:),losses(:)
    real(c_double) :: full(nr),nef(nr),tef(nr),plt(nr,runtime%imps(k)%Z)
    integer :: z
    z=runtime%imps(k)%Z
    call neutral_views(k,nr,n0,u0,losses,ierr);if(ierr/=0) return
    runtime%imps(k)%n_tot=runtime%imps(k)%n_tot+n0(1:nc)
    runtime%imps(k)%zmean=runtime%imps(k)%n_z1/max(runtime%imps(k)%n_tot,tiny(1.d0))
    runtime%imps(k)%N_core(1)=runtime%imps(k)%N_core(1)+sum(w(1:nc)*1.d-6*n0(1:nc))
    runtime%imps(k)%nz_full=nz;runtime%imps(k)%nz_full(:,1)=nz(:,1)+n0*1.d-6
    full=ne(nc)*1.d-6;full(1:nc)=ne*1.d-6
    call aur_sol_extend(nr,rv,rv(nc),full,runtime%dec_ne,nef)
    full=te(nc);full(1:nc)=te
    call aur_sol_extend(nr,rv,rv(nc),full,runtime%dec_te,tef)
    call aur_atom_interp(runtime%imps(k)%plt%nne,runtime%imps(k)%plt%nt,z, &
         runtime%imps(k)%plt%ne,runtime%imps(k)%plt%te,runtime%imps(k)%plt%data, &
         nr,log10(max(nef,1.d10)),log10(max(tef,1.01d0)),plt)
    runtime%imps(k)%P_line=runtime%imps(k)%P_line+n0(1:nc)*plt(1:nc,1)
    call publish2(zkey(z,'nz_full'),runtime%imps(k)%nz_full)
  end subroutine


  recursive subroutine cx_coefficients(k,n,ne,ti,t0,m_donor,isotope,rate,prc,ierr)
    integer,intent(in) :: k,n,isotope
    real(c_double),intent(in) :: ne(n),ti(n),t0(n),m_donor
    real(c_double),intent(out) :: rate(:,:),prc(:,:)
    integer(c_int),intent(inout) :: ierr
    real(c_double) :: lne(n),lt(n),A,MH
    real(c_double),pointer :: p(:,:)
    character(1),parameter :: donors(3)=['H','D','T']
    integer :: m
    if(ierr/=0) return
    if(runtime%cx_model==2) then
       call get_r2n(zkey(runtime%imps(k)%Z,'cx_'//donors(isotope)//'_rate'),n,size(rate,2),p,ierr)
       if(ierr/=0) return
       rate=p*1.d6
       call get_r2n(zkey(runtime%imps(k)%Z,'cx_'//donors(isotope)//'_prc'),n,size(prc,2),p,ierr)
       if(ierr/=0) return
       prc=p*1.d6
       return
    endif
    A=runtime%imps(k)%A;MH=runtime%imps(k)%cx_MH
    lne=log10(max(ne*1.d-6,1.d10))
    
    lt=log10(max(ti,tiny(1.d0)))
    if(runtime%cx_model==1) lt=log10(max(cx_table_temperature(ti,t0,A,MH,m_donor),tiny(1.d0)))
    call aur_atom_interp(runtime%imps(k)%ccd%nne,runtime%imps(k)%ccd%nt,size(rate,2), &
         runtime%imps(k)%ccd%ne,runtime%imps(k)%ccd%te,runtime%imps(k)%ccd%data,n,lne,lt,rate)
    call aur_atom_interp(runtime%imps(k)%prc%nne,runtime%imps(k)%prc%nt,size(prc,2), &
         runtime%imps(k)%prc%ne,runtime%imps(k)%prc%te,runtime%imps(k)%prc%data,n,lne,lt,prc)
    do m=1,size(rate,2)
       rate(:,m)=rate(:,m)/max(ne*1.d-6,1.d10)
       prc(:,m)=prc(:,m)/max(ne*1.d-6,1.d10)
    enddo
  end subroutine

  subroutine read_potentials(z,p,ierr)
    integer,intent(in) :: z
    real(c_double),allocatable,intent(out) :: p(:)
    integer(c_int),intent(inout) :: ierr
    real(c_double),pointer :: v(:)
    call get_r1n(zkey(z,'ionization_eV'),z,v,ierr)
    if(ierr/=0) return
    if(any(.not.ieee_is_finite(v)).or.any(v<=0.d0)) then
       call fail(zkey(z,'ionization_eV'),E_VALUE,ierr);return
    endif
    p=v
  end subroutine
  recursive subroutine potential_moment(nz,p,u)
    real(c_double),intent(in) :: nz(:,:),p(:)
    real(c_double),intent(out) :: u(:)
    real(c_double) :: e
    integer :: z
    u=0.d0;e=0.d0
    do z=2,size(nz,2)
       e=e+p(z-1)
       u=u+nz(:,z)*e*1.602176634d-13
    enddo
  end subroutine

  subroutine aurora_adapter_runtime_region(address,bytes)
    type(c_ptr),intent(out) :: address
    integer(c_size_t),intent(out) :: bytes
    address=c_loc(default_runtime)
    bytes=storage_size(default_runtime,kind=c_size_t)/8
  end subroutine
end module aurora_nsfsim
