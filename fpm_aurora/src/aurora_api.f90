subroutine aur_gradient(n, x, f, edge_order, df)
  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: n, edge_order
  REAL*8,  INTENT(IN)  :: x(n), f(n)
  REAL*8,  INTENT(OUT) :: df(n)

  REAL*8  :: dx(n-1), dx1, dx2, a, b, c, h
  INTEGER :: i
  LOGICAL :: uniform

  dx = x(2:n) - x(1:n-1)
  uniform = all(dx == dx(1))

  if (uniform) then
     h = dx(1)
     do i = 2, n-1
        df(i) = (f(i+1) - f(i-1)) / (2.d0 * h)
     end do
     if (edge_order == 1) then
        df(1) = (f(2) - f(1)) / h
        df(n) = (f(n) - f(n-1)) / h
     else
        a = -1.5d0 / h
        b = 2.d0 / h
        c = -0.5d0 / h
        df(1) = a * f(1) + b * f(2) + c * f(3)
        a = 0.5d0 / h
        b = -2.d0 / h
        c = 1.5d0 / h
        df(n) = a * f(n-2) + b * f(n-1) + c * f(n)
     end if
  else
     do i = 2, n-1
        dx1 = dx(i-1)
        dx2 = dx(i)
        a = -(dx2) / (dx1 * (dx1 + dx2))
        b = (dx2 - dx1) / (dx1 * dx2)
        c = dx1 / (dx2 * (dx1 + dx2))
        df(i) = a * f(i-1) + b * f(i) + c * f(i+1)
     end do
     if (edge_order == 1) then
        df(1) = (f(2) - f(1)) / dx(1)
        df(n) = (f(n) - f(n-1)) / dx(n-1)
     else
        dx1 = dx(1)
        dx2 = dx(2)
        a = -(2.d0 * dx1 + dx2) / (dx1 * (dx1 + dx2))
        b = (dx1 + dx2) / (dx1 * dx2)
        c = - dx1 / (dx2 * (dx1 + dx2))
        df(1) = a * f(1) + b * f(2) + c * f(3)
        dx1 = dx(n-2)
        dx2 = dx(n-1)
        a = (dx2) / (dx1 * (dx1 + dx2))
        b = - (dx2 + dx1) / (dx1 * dx2)
        c = (2.d0 * dx2 + dx1) / (dx2 * (dx1 + dx2))
        df(n) = a * f(n-2) + b * f(n-1) + c * f(n)
     end if
  end if
end subroutine aur_gradient


subroutine aur_grid_from_rvol(nr, rvol, dr_0, pro, qpr, prox)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr
  REAL*8,  INTENT(IN)  :: rvol(nr), dr_0
  REAL*8,  INTENT(OUT) :: pro(nr), qpr(nr), prox

  REAL*8  :: rho(nr), d1(nr), d2(nr)
  INTEGER :: i

  do i = 1, nr
     rho(i) = dble(i-1)
  end do
  call aur_gradient(nr, rvol, rho, 2, d1)
  call aur_gradient(nr, rvol, d1, 2, d2)

  pro = 0.5d0 * d1
  qpr(1) = 0.d0
  do i = 2, nr
     qpr(i) = pro(i) / rvol(i) + 0.5d0 * d2(i)
  end do
  pro(1) = 2.d0 / dr_0**2
  prox = 2.d0 * pro(nr)
end subroutine aur_grid_from_rvol


subroutine aur_grid_from_volume(n_core, vol_m3, R0_cm, bound_sep, n_sol, &
                                rvol, pro, qpr, prox, rvol_lcfs)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: n_core, n_sol
  REAL*8,  INTENT(IN)  :: vol_m3(n_core), R0_cm, bound_sep
  REAL*8,  INTENT(OUT) :: rvol(n_core+n_sol), pro(n_core+n_sol), qpr(n_core+n_sol)
  REAL*8,  INTENT(OUT) :: prox, rvol_lcfs

  REAL*8  :: pi, step
  INTEGER :: i

  pi = 4.d0 * atan(1.d0)
  do i = 1, n_core
     rvol(i) = sqrt(vol_m3(i) / (2.d0 * pi**2 * (R0_cm / 100.d0))) * 100.d0
  end do
  rvol(1) = 0.d0
  rvol_lcfs = rvol(n_core)

  ! np.linspace(0, bound_sep, n_sol + 1)[1:]
  step = bound_sep / dble(n_sol)
  do i = 1, n_sol
     rvol(n_core + i) = rvol_lcfs + dble(i) * step
  end do
  rvol(n_core + n_sol) = rvol_lcfs + bound_sep

  call aur_grid_from_rvol(n_core + n_sol, rvol, rvol(2) - rvol(1), pro, qpr, prox)
end subroutine aur_grid_from_volume


subroutine aur_sol_extend(nr, rvol, rvol_lcfs, prof_in, decay, prof_out)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr
  REAL*8,  INTENT(IN)  :: rvol(nr), rvol_lcfs, prof_in(nr), decay
  REAL*8,  INTENT(OUT) :: prof_out(nr)

  INTEGER :: i, il

  il = 1
  do i = 1, nr
     if (rvol(i) <= rvol_lcfs) il = i
  end do
  do i = 1, nr
     if (i <= il) then
        prof_out(i) = prof_in(i)
     else if (decay > 0.d0) then
        prof_out(i) = prof_in(il) * exp(-(rvol(i) - rvol(il)) / decay)
     else
        prof_out(i) = prof_in(il)
     end if
  end do
end subroutine aur_sol_extend


subroutine aur_grid_coords(n, g, np_, c, idx, frac)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: n, np_
  REAL*8,  INTENT(IN)  :: g(n), c(np_)
  INTEGER, INTENT(OUT) :: idx(np_)
  REAL*8,  INTENT(OUT) :: frac(np_)

  REAL*8  :: dg(n-1), mg, sg, md, sd, off, scl, coord, slope
  INTEGER :: i, j, lo, hi, mid
  LOGICAL :: eq

  dg = g(2:n) - g(1:n-1)
  mg = sum(g) / dble(n)
  sg = sqrt(sum((g - mg)**2) / dble(n))
  md = sum(dg) / dble(n-1)
  sd = sqrt(sum((dg - md)**2) / dble(n-1))
  eq = (sd / sg < 0.01d0)

  off = g(1)
  scl = (g(n) - g(1)) / dble(n - 1)

  do i = 1, np_
     if (eq) then
        coord = c(i) - off
        coord = coord / scl
     else
        if (c(i) <= g(1)) then
           coord = 0.d0
        else if (c(i) >= g(n)) then
           coord = dble(n - 1)
        else
           lo = 1
           hi = n
           do while (hi - lo > 1)
              mid = (lo + hi) / 2
              if (g(mid) <= c(i)) then
                 lo = mid
              else
                 hi = mid
              end if
           end do
           j = lo
           slope = 1.d0 / (g(j+1) - g(j))
           coord = dble(j - 1) + slope * (c(i) - g(j))
        end if
     end if
     coord = min(max(coord, 0.d0), dble(n) - 1.00001d0)
     idx(i) = int(coord)
     frac(i) = coord - dble(idx(i))
     idx(i) = idx(i) + 1
  end do
end subroutine aur_grid_coords


subroutine aur_atom_interp(n_ne, n_t, nst, logne_tab, logte_tab, logdata, &
                           np_, logne, logte, out)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: n_ne, n_t, nst, np_
  REAL*8,  INTENT(IN)  :: logne_tab(n_ne), logte_tab(n_t), logdata(n_ne, n_t, nst)
  REAL*8,  INTENT(IN)  :: logne(np_), logte(np_)
  REAL*8,  INTENT(OUT) :: out(np_, nst)

  REAL*8  :: v(n_ne, n_t, nst), ln10
  REAL*8  :: a0, a1, a2, a3, tmp, fx(np_), fy(np_)
  INTEGER :: ix(np_), iy(np_), i, s, ie, it
  LOGICAL :: one_d

  ln10 = log(10.d0)


  one_d = .true.
  do s = 1, nst
     do it = 1, n_t
        do ie = 1, n_ne
           v(ie, it, s) = logdata(ie, it, s) + logne_tab(ie)
        end do
     end do
  end do
  do s = 1, nst
     do it = 1, n_t
        do ie = 1, n_ne
           if (abs(v(ie, it, s) - v(1, it, s)) >= 0.05d0) one_d = .false.
        end do
     end do
  end do

  if (one_d) then
     call aur_grid_coords(n_t, logte_tab, np_, logte, iy, fy)
     do s = 1, nst
        do i = 1, np_
           a0 = v(1, iy(i), s) * ln10
           a1 = v(1, iy(i)+1, s) * ln10 - a0
           out(i, s) = exp(a1 * fy(i) + a0)
        end do
     end do
  else
     v = v * ln10
     call aur_grid_coords(n_ne, logne_tab, np_, logne, ix, fx)
     call aur_grid_coords(n_t,  logte_tab, np_, logte, iy, fy)
     do s = 1, nst
        do i = 1, np_
           a0 = v(ix(i),   iy(i),   s)
           a1 = v(ix(i)+1, iy(i),   s) - a0
           a2 = v(ix(i),   iy(i)+1, s) - a0
           a3 = v(ix(i)+1, iy(i)+1, s) - a2 - a1 - a0
           tmp = a1 * fx(i) + a0
           out(i, s) = tmp + (a3 * fx(i) + a2) * fy(i)
           out(i, s) = exp(out(i, s))
        end do
     end do
  end if
end subroutine aur_atom_interp


subroutine aur_rates(nr, nion, ne, Te, Ti, n0, evolneut, cx_on, &
                     scd_nne, scd_nt, scd_ne, scd_te, scd_data, &
                     acd_nne, acd_nt, acd_ne, acd_te, acd_data, &
                     ccd_nne, ccd_nt, ccd_nst, ccd_ne, ccd_te, ccd_data, &
                     S_rates, R_rates)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr, nion, evolneut, cx_on
  REAL*8,  INTENT(IN)  :: ne(nr), Te(nr), Ti(nr), n0(nr)
  INTEGER, INTENT(IN)  :: scd_nne, scd_nt, acd_nne, acd_nt, ccd_nne, ccd_nt, ccd_nst
  REAL*8,  INTENT(IN)  :: scd_ne(scd_nne), scd_te(scd_nt), scd_data(scd_nne, scd_nt, nion-1)
  REAL*8,  INTENT(IN)  :: acd_ne(acd_nne), acd_te(acd_nt), acd_data(acd_nne, acd_nt, nion-1)
  REAL*8,  INTENT(IN)  :: ccd_ne(ccd_nne), ccd_te(ccd_nt), ccd_data(ccd_nne, ccd_nt, ccd_nst)
  REAL*8,  INTENT(OUT) :: S_rates(nr, nion), R_rates(nr, nion)

  REAL*8  :: logne(nr), logte(nr), logti(nr), cx(nr, ccd_nst)
  INTEGER :: z

  logne = log10(ne)
  logte = log10(Te)

  S_rates = 0.d0
  R_rates = 0.d0
  call aur_atom_interp(scd_nne, scd_nt, nion-1, scd_ne, scd_te, scd_data, &
                       nr, logne, logte, S_rates(:, 1:nion-1))
  call aur_atom_interp(acd_nne, acd_nt, nion-1, acd_ne, acd_te, acd_data, &
                       nr, logne, logte, R_rates(:, 1:nion-1))

  if (cx_on /= 0) then
     logti = log10(Ti)
     call aur_atom_interp(ccd_nne, ccd_nt, ccd_nst, ccd_ne, ccd_te, ccd_data, &
                          nr, logne, logti, cx)
     do z = 1, min(nion-1, ccd_nst)
        R_rates(:, z) = R_rates(:, z) + cx(:, z) * (n0 / ne)
     end do
  end if

  if (evolneut == 0) R_rates(:, 1) = 0.d0
end subroutine aur_rates


subroutine aur_par_loss_rate(nr, rvol, Te, rvol_lcfs, lim_sep, clen_div_m, clen_lim_m, &
                             mach, A_main, dv)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr
  REAL*8,  INTENT(IN)  :: rvol(nr), Te(nr), rvol_lcfs, lim_sep, clen_div_m, clen_lim_m
  REAL*8,  INTENT(IN)  :: mach, A_main
  REAL*8,  INTENT(OUT) :: dv(nr)

  REAL*8, PARAMETER :: q_e = 1.602176634d-19, m_p = 1.67262192595d-27
  REAL*8  :: vpf
  INTEGER :: i

  vpf = mach * sqrt(q_e / m_p / A_main)
  dv = 0.d0
  do i = 1, nr
     if (rvol(i) >= rvol_lcfs + lim_sep) then
        dv(i) = vpf * sqrt(3.d0 * Te(i) + Te(i)) / clen_lim_m
     else if (rvol(i) >= rvol_lcfs) then
        dv(i) = vpf * sqrt(3.d0 * Te(i) + Te(i)) / clen_div_m
     end if
  end do
end subroutine aur_par_loss_rate


subroutine aur_radial_source(nr, rvol, pro, S0, Ti, rvol_lcfs, source_cm_out_lcfs, &
                             E0_eV, A_imp, prof)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr
  REAL*8,  INTENT(IN)  :: rvol(nr), pro(nr), S0(nr), Ti(nr)
  REAL*8,  INTENT(IN)  :: rvol_lcfs, source_cm_out_lcfs, E0_eV, A_imp
  REAL*8,  INTENT(OUT) :: prof(nr)

  REAL*8, PARAMETER :: q_e = 1.602176634d-19, m_p = 1.67262192595d-27
  REAL*8  :: r_src, v(nr), E0(nr), pnorm, pi
  INTEGER :: i, is

  pi = 4.d0 * atan(1.d0)
  r_src = rvol_lcfs + source_cm_out_lcfs

  is = count(rvol < r_src)
  is = min(is, nr)
  is = max(is, 1)

  if (E0_eV > 0.d0) then
     E0 = E0_eV
  else
     E0 = Ti
  end if
  v = -sqrt(2.d0 * q_e * E0 / (A_imp * m_p)) * 100.d0

  prof = 0.d0
  prof(is) = -0.0625d0 * S0(is) / pro(is) / v(is)
  do i = is-1, 2, -1
     prof(i) = prof(i+1) + 0.25d0 * (S0(i+1) / pro(i+1) / v(i+1) + S0(i) / pro(i) / v(i))
  end do
  do i = 2, is-1
     prof(i) = exp(max(prof(i), -100.d0))
     prof(i) = prof(i) * (rvol(is) * v(is) / rvol(i) / v(i))
  end do
  prof(is) = 1.d0

  pnorm = 0.d0
  do i = 1, nr
     pnorm = pnorm + prof(i) * S0(i) * (rvol(i) / pro(i))
  end do
  pnorm = pi * pnorm
  prof = prof / pnorm
end subroutine aur_radial_source


subroutine aur_radiation(nr, nion, nz, ne, Te, &
                         plt_nne, plt_nt, plt_ne, plt_te, plt_data, &
                         prb_nne, prb_nt, prb_ne, prb_te, prb_data, &
                         line_rad, cont_rad, P_line, P_cont)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr, nion, plt_nne, plt_nt, prb_nne, prb_nt
  REAL*8,  INTENT(IN)  :: nz(nr, nion), ne(nr), Te(nr)
  REAL*8,  INTENT(IN)  :: plt_ne(plt_nne), plt_te(plt_nt), plt_data(plt_nne, plt_nt, nion-1)
  REAL*8,  INTENT(IN)  :: prb_ne(prb_nne), prb_te(prb_nt), prb_data(prb_nne, prb_nt, nion-1)
  REAL*8,  INTENT(OUT) :: line_rad(nr, nion-1), cont_rad(nr, nion-1), P_line(nr), P_cont(nr)

  REAL*8  :: logne(nr), logte(nr), pltne(nr, nion-1), prbne(nr, nion-1)
  INTEGER :: z

  logne = log10(ne)
  logte = log10(Te)
  call aur_atom_interp(plt_nne, plt_nt, nion-1, plt_ne, plt_te, plt_data, nr, logne, logte, pltne)
  call aur_atom_interp(prb_nne, prb_nt, nion-1, prb_ne, prb_te, prb_data, nr, logne, logte, prbne)

  do z = 1, nion-1
     line_rad(:, z) = max(nz(:, z) * pltne(:, z), 1.d-60)
     cont_rad(:, z) = nz(:, z+1) * prbne(:, z)
  end do
  P_line = sum(line_rad, dim=2)
  P_cont = sum(cont_rad, dim=2)
end subroutine aur_radiation


subroutine aur_moments(nr, nion, nz, n_tot, n_z1, n_z2, zmean)
  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr, nion
  REAL*8,  INTENT(IN)  :: nz(nr, nion)
  REAL*8,  INTENT(OUT) :: n_tot(nr), n_z1(nr), n_z2(nr), zmean(nr)

  INTEGER :: z

  n_tot = 0.d0
  n_z1 = 0.d0
  n_z2 = 0.d0
  do z = 1, nion
     n_tot = n_tot + nz(:, z)
     n_z1 = n_z1 + dble(z-1) * nz(:, z)
     n_z2 = n_z2 + dble(z-1)**2 * nz(:, z)
  end do
  where (n_tot > 0.d0)
     zmean = n_z1 / n_tot
  elsewhere
     zmean = 0.d0
  end where
end subroutine aur_moments


subroutine aur_step(nr, nion, nz, dts, n_sub, D, V, par_loss, src_core, rcl_prof, &
                    S_rates, R_rates, Raxis, rvol, pro, qpr, dlen, &
                    rvol_lcfs, dbound, dlim, prox, &
                    edge_mode, rcl_in, screen, rcmb, taudiv, taupump, tauwret, &
                    S_pump, voldiv, cond, volpump, leak, surfmain, surfdiv, src_div, &
                    alg_opt, evolneut, saw_on, r_saw, dsaw, &
                    reservoirs, edge_fluxes)

  use aurora_atomic_ledger, only: ledger
  IMPLICIT NONE
  INTEGER, INTENT(IN)    :: nr, nion, n_sub, edge_mode, alg_opt, evolneut, saw_on
  REAL*8,  INTENT(INOUT) :: nz(nr, nion)
  REAL*8,  INTENT(IN)    :: dts(n_sub)
  REAL*8,  INTENT(IN)    :: D(nr, nion), V(nr, nion)
  REAL*8,  INTENT(IN)    :: par_loss(nr), src_core(nr), rcl_prof(nr)
  REAL*8,  INTENT(IN)    :: S_rates(nr, nion), R_rates(nr, nion)
  REAL*8,  INTENT(IN)    :: Raxis, rvol(nr), pro(nr), qpr(nr), dlen
  REAL*8,  INTENT(IN)    :: rvol_lcfs, dbound, dlim, prox
  REAL*8,  INTENT(IN)    :: rcl_in, screen, rcmb, taudiv, taupump, tauwret
  REAL*8,  INTENT(IN)    :: S_pump, voldiv, cond, volpump, leak, surfmain, surfdiv, src_div
  REAL*8,  INTENT(IN)    :: r_saw, dsaw
  REAL*8,  INTENT(INOUT) :: reservoirs(11)
  REAL*8,  INTENT(OUT)   :: edge_fluxes(8)

  INTEGER, PARAMETER :: species = 1
  REAL*8  :: ra(nr, nion), rn(nr, nion), dt, rcl
  REAL*8  :: rfl_prof(nr), spt_prof(nr, 1+species)
  REAL*8  :: zero1(species), zero2(1+species)
  REAL*8  :: divnew, pumpnew, divold, pumpold, Nmainret, Ndivret, Nmainwall, Ndivwall, nout
  REAL*8  :: tsu, dsu, dsul
  REAL*8  :: rcld, rcld_refl, rcld_recl, div_flux_impl, div_fluxes_sput(1+species)
  REAL*8  :: rclb, rcls, rclp
  REAL*8  :: rclw, rclw_refl, rclw_recl, main_flux_impl, main_fluxes_sput(1+species)
  REAL*8  :: a(nr, nion), b(nr, nion), c(nr, nion), d1(nr), bet(nr), gam(nr)
  LOGICAL :: evolveneut
  INTEGER :: k

  if (edge_mode == 0) then
     rcl = -1.d0
  else
     rcl = rcl_in
  end if
  evolveneut = (evolneut /= 0)

  rfl_prof = rcl_prof
  do k = 1, 1+species
     spt_prof(:, k) = rcl_prof
  end do
  zero1 = 0.d0
  zero2 = 0.d0

  divnew    = reservoirs(1)
  pumpnew   = reservoirs(2)
  Nmainret  = reservoirs(3)
  Ndivret   = reservoirs(4)
  Nmainwall = reservoirs(5)
  Ndivwall  = reservoirs(6)
  nout      = reservoirs(7)
  tsu       = reservoirs(8)
  dsu       = reservoirs(9)
  dsul      = reservoirs(10)

  rcls      = reservoirs(11)
  rcld = 0.d0; rclb = 0.d0; rclp = 0.d0; rclw = 0.d0
  rn = nz

  do k = 1, n_sub
     dt = dts(k)
     ra = rn
     divold = divnew
     pumpold = pumpnew

     if (alg_opt == 0) then
        call impden0(nion, nr, species, ra, rn, D, V, par_loss, src_core, &
             rcl_prof, rfl_prof, spt_prof, .false., S_rates, R_rates, &
             Raxis, rvol, pro, qpr, dlen, dt, &
             surfmain, surfdiv, .false., 0, 0, 0.d0, 0.d0, &
             zero1, zero1, zero2, zero2, 0.d0, 0.d0, 0.d0, 0.d0, &
             rcl, screen, rcmb, tsu, dsu, dsul, divold, pumpold, &
             taudiv, tauwret, leak, volpump, a, b, c, d1, bet, gam, &
             Nmainret, Ndivret, rcld, rcld_refl, rcld_recl, div_flux_impl, div_fluxes_sput, &
             rclb, rcls, rclp, rclw, rclw_refl, rclw_recl, main_flux_impl, main_fluxes_sput)
     else
        call impden1(nion, nr, species, ra, rn, D, V, par_loss, src_core, &
             rcl_prof, rfl_prof, spt_prof, .false., S_rates, R_rates, &
             Raxis, rvol, dlen, dt, &
             surfmain, surfdiv, .false., 0, 0, 0.d0, 0.d0, &
             zero1, zero1, zero2, zero2, 0.d0, 0.d0, 0.d0, 0.d0, &
             rcl, screen, rcmb, tsu, dsu, dsul, divold, pumpold, &
             taudiv, tauwret, leak, volpump, evolveneut, &
             Nmainret, Ndivret, rcld, rcld_refl, rcld_recl, div_flux_impl, div_fluxes_sput, &
             rclb, rcls, rclp, rclw, rclw_refl, rclw_recl, main_flux_impl, main_fluxes_sput)
     end if

     if (saw_on /= 0 .and. k == n_sub) then
        call saw_mix(nion, nr, rn, r_saw, dsaw, rvol, pro)
     end if

     call edge_model(nion, nr, ra, rn, D, V, par_loss, dt, rvol_lcfs, &
          dbound, dlim, prox, rvol, pro, .false., rcl, rcmb, taudiv, taupump, &
          S_pump, voldiv, cond, volpump, leak, src_div, rcld, rcls, divold, pumpold, &
          divnew, pumpnew, Nmainwall, Ndivwall, nout, tsu, dsu, dsul)
  end do

  nz = rn
  reservoirs = (/ divnew, pumpnew, Nmainret, Ndivret, Nmainwall, Ndivwall, nout, &
                  tsu, dsu, dsul, rcls /)
  edge_fluxes = (/ tsu, dsu, dsul, rcld, rclb, rcls, rclp, rclw /)
end subroutine aur_step


subroutine aur_volume_weights(nr, rvol, pro, R0_cm, w)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr
  REAL*8,  INTENT(IN)  :: rvol(nr), pro(nr), R0_cm
  REAL*8,  INTENT(OUT) :: w(nr)

  REAL*8 :: pi

  pi = 4.d0 * atan(1.d0)
  w = 2.d0 * pi * R0_cm * pi * rvol / pro
end subroutine aur_volume_weights


subroutine aur_remap(nr, nion, nz, w_old, w_new, R0_old, R0_new, reservoirs, ierr)

  IMPLICIT NONE
  INTEGER, INTENT(IN)    :: nr, nion
  REAL*8,  INTENT(INOUT) :: nz(nr, nion)
  REAL*8,  INTENT(IN)    :: w_old(nr), w_new(nr), R0_old, R0_new
  REAL*8,  INTENT(INOUT) :: reservoirs(11)
  INTEGER, INTENT(OUT)   :: ierr

  REAL*8  :: f(nr)
  INTEGER :: i

  ierr = 0
  if (any(w_old(2:nr) <= 0.d0) .or. any(w_new(2:nr) <= 0.d0) .or. &
      R0_old <= 0.d0 .or. R0_new <= 0.d0) then
     ierr = 1
     return
  end if

  do i = 2, nr
     f(i) = w_old(i) / w_new(i)
  end do
  f(1) = f(2)
  do i = 1, nr
     nz(i, :) = nz(i, :) * f(i)
  end do
  reservoirs = reservoirs * (R0_old / R0_new)
end subroutine aur_remap


recursive subroutine aur_advance(n_core, n_sol, nion, nth, &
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

  use aurora_atomic_ledger, only: ledger,ledger_state
  use aurora_population, only: validate_input_population, accept_solver_population
  use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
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

  INTEGER :: nr, i, z, k, n_effective
  REAL*8 :: safe_rate,dr_min,error,photon_scale
  type(ledger_state) :: initial_ledger,coarse_ledger
  REAL*8 :: initial_nz(n_core+n_sol,nion),coarse_nz(n_core+n_sol,nion)
  REAL*8 :: before_step(n_core+n_sol,nion),density_scale(n_core+n_sol)
  REAL*8 :: initial_res(11),coarse_res(11)
  REAL*8 :: nz_int(n_core+n_sol, nion)
  REAL*8  :: pi, pro(n_core+n_sol), qpr(n_core+n_sol), prox, rvol_lcfs
  REAL*8  :: w(n_core+n_sol), full(n_core+n_sol)
  REAL*8  :: ne(n_core+n_sol), Te(n_core+n_sol), Ti(n_core+n_sol), n0(n_core+n_sol)
  REAL*8  :: S(n_core+n_sol, nion), R(n_core+n_sol, nion), dv(n_core+n_sol)
  REAL*8  :: prof(n_core+n_sol), src_core(n_core+n_sol), rcl_prof(n_core+n_sol)
  REAL*8, ALLOCATABLE :: trace_dts(:)
  REAL*8  :: substep_dt(1), line(n_core+n_sol, nion-1), cont(n_core+n_sol, nion-1)
  REAL*8  :: Pl(n_core+n_sol), Pc(n_core+n_sol)
  REAL*8  :: r_mid(n_core), rmid_cm(n_core), drdr(n_core), rho_f(n_core)
  REAL*8  :: gTi(n_core), gNi(n_core), gNz(n_core), Nz_si(n_core), TeTi(n_core)
  REAL*8  :: Dz(n_core), Kz(n_core), Hz(n_core), Vc(n_core)

  ierr = 0
  nr = n_core + n_sol
  pi = 4.d0 * atan(1.d0)

  if (n_sub < 1 .or. dt <= 0.d0 .or. n_sol < 1 .or. n_core < 3) then
     ierr = 2
     return
  end if
  do i = 2, n_core
     if (vol_m3(i) <= vol_m3(i-1)) then
        ierr = 2
        return
     end if
  end do

  if(.not.validate_input_population(nz)) then
     ierr=2
     return
  endif
  call aur_grid_from_volume(n_core, vol_m3, R0_cm, bound_sep, n_sol, rvol, pro, qpr, prox, rvol_lcfs)
  call aur_volume_weights(nr, rvol, pro, R0_cm, w)
  if (any(w_prev(2:nr) > 0.d0)) then
     call aur_remap(nr, nion, nz, w_prev, w, R0_prev, R0_cm, reservoirs, ierr)
     if (ierr /= 0) return
  end if

  full(1:n_core) = ne_core
  full(n_core+1:nr) = 0.d0
  call aur_sol_extend(nr, rvol, rvol_lcfs, full, decay_ne, ne)
  full(1:n_core) = Te_core
  call aur_sol_extend(nr, rvol, rvol_lcfs, full, decay_Te, Te)
  full(1:n_core) = Ti_core
  call aur_sol_extend(nr, rvol, rvol_lcfs, full, decay_Ti, Ti)
  full(1:n_core) = n0_core
  call aur_sol_extend(nr, rvol, rvol_lcfs, full, 0.d0, n0)
  Te = max(Te, 1.01d0)
  Ti = max(Ti, 1.01d0)
  ne = max(ne, 1.d10)

  call aur_rates(nr, nion, ne, Te, Ti, n0, evolneut, cx_on, &
       scd_nne, scd_nt, scd_ne, scd_te, scd_data, &
       acd_nne, acd_nt, acd_ne, acd_te, acd_data, &
       ccd_nne, ccd_nt, ccd_nst, ccd_ne, ccd_te, ccd_data, S, R)
  call aur_par_loss_rate(nr, rvol, Te, rvol_lcfs, lim_sep, clen_div_m, clen_lim_m, mach_sol, A_main, dv)
  call aur_radial_source(nr, rvol, pro, S(:, 1), Ti, rvol_lcfs, source_cm_out_lcfs, E0_eV, A_imp, prof)
  src_core = prof * (src_rate / (2.d0 * pi * R0_cm))
  if (edge_mode /= 0 .and. rcl >= 0.d0) then
     rcl_prof = prof
  else
     rcl_prof = 0.d0
  end if

  do z = 1, nion
     D_used(1:n_core, z) = D_anom(:, z)
     V_used(1:n_core, z) = V_anom(:, z)
     D_used(n_core+1:nr, z) = D_anom(n_core, z)
     V_used(n_core+1:nr, z) = V_anom(n_core, z)
  end do

  if (facit_on /= 0) then
     do k = 1, n_core
        r_mid(k) = 0.5d0 * (maxval(R_cont(k, :)) - minval(R_cont(k, :)))
     end do
     rho_f = r_mid / a_m
     rmid_cm = r_mid * 100.d0
     call aur_gradient(n_core, rmid_cm, rvol(1:n_core), 2, drdr)
     call aur_gradient(n_core, r_mid, Ti(1:n_core), 1, gTi)
     call aur_gradient(n_core, r_mid, Ni_core, 1, gNi)
     TeTi = Te(1:n_core) / Ti(1:n_core)
     do z = 2, nion
        Nz_si = max(nz(1:n_core, z) * 1.d6, trace_floor * Ni_core)
        call aur_gradient(n_core, r_mid, Nz_si, 1, gNz)

        call aur_facit(n_core - 1, rho_f(2:n_core), dble(z-1), A_imp, Zi, A_main, &
             Ti(2:n_core), Ni_core(2:n_core), Nz_si(2:n_core), &
             mach_core(2:n_core), zeff_core(2:n_core), gTi(2:n_core), gNi(2:n_core), &
             gNz(2:n_core), a_m / R0_m, B0_axis, R0_m, abs(q_core(2:n_core)), &
             rotation_model, TeTi(2:n_core), nth, have_geom, &
             R_cont(2:n_core, :), Z_cont(2:n_core, :), &
             Dz(2:n_core), Kz(2:n_core), Hz(2:n_core), Vc(2:n_core))
        Dz(1) = Dz(2)
        Vc(1) = 0.d0
        D_used(1:n_core, z) = D_used(1:n_core, z) + Dz * 1.d4 * drdr**2
        V_used(1:n_core, z) = V_used(1:n_core, z) + Vc * 1.d2 * drdr
     end do
  end if

  if(ledger%enabled) then

     dr_min=minval(rvol(2:nr)-rvol(1:nr-1))

     safe_rate=0.d0
     if(evolneut/=0) safe_rate=maxval(S(:,1))
     do z=2,nion
        safe_rate=max(safe_rate,maxval(S(:,z)+R(:,z-1)))
     enddo
     safe_rate=safe_rate+2.d0*maxval(abs(D_used))/dr_min**2+ &
          maxval(abs(V_used))/dr_min+maxval(dv)
     if(.not.(dt*safe_rate<100000.d0)) then
        ierr=3;return
     endif
     n_effective=max(n_sub,ceiling(dt*safe_rate)+1)
     initial_nz=nz;initial_res=reservoirs;initial_ledger=ledger
     call advance_interval(n_effective)
     do
        coarse_nz=nz;coarse_res=reservoirs;coarse_ledger=ledger
        if(n_effective>100000) then
           ierr=3;return
        endif
        n_effective=2*n_effective
        nz=initial_nz;reservoirs=initial_res;ledger=initial_ledger
        call advance_interval(n_effective)
        density_scale=max(sum(abs(initial_nz),dim=2),sum(abs(nz),dim=2),1.d-100)
        error=maxval(abs(nz-coarse_nz)/spread(density_scale,2,nion))
        error=max(error,maxval(abs(ledger%delta-coarse_ledger%delta)/spread(density_scale,2,nion)))
        photon_scale=max(maxval(abs(ledger%photons)),1.d-100)
        error=max(error,maxval(abs(ledger%photons-coarse_ledger%photons)/ &
             max(abs(ledger%photons),photon_scale*1.d-10)))
        error=max(error,maxval(abs(reservoirs-coarse_res)/max(abs(reservoirs),abs(coarse_res),1.d-100)))
        if(.not.ieee_is_finite(error).or..not.all(ieee_is_finite(nz))) then
           ierr=3;return
        endif
        if(error<=ledger%rtol) then
           if(accept_solver_population(nz)) exit
        endif
     enddo
  else

     n_effective=n_sub
     do
        coarse_nz=nz
        coarse_res=reservoirs
        allocate(trace_dts(n_effective))
        trace_dts=dt/dble(n_effective)
        call aur_step(nr,nion,coarse_nz,trace_dts,n_effective,D_used,V_used,dv,src_core,rcl_prof,S,R, &
             R0_cm,rvol,pro,qpr,dlen,rvol_lcfs,bound_sep,lim_sep,prox, &
             edge_mode,rcl,screen,rcmb,taudiv,taupump,tauwret,S_pump,voldiv,cond,volpump,leak,surfmain,surfdiv, &
             src_div_rate/(2.d0*pi*R0_cm),alg_opt,evolneut,saw_on,r_saw,dsaw,coarse_res,edge_fluxes)
        deallocate(trace_dts)
        if(accept_solver_population(coarse_nz)) exit
        if(n_effective>100000) then
           ierr=3
           return
        endif
        n_effective=2*n_effective
     enddo
     nz=coarse_nz
     reservoirs=coarse_res
  endif

  call aur_moments(n_core, nion, nz(1:n_core, :), n_tot, n_z1, n_z2, zmean)
  call aur_radiation(nr, nion, nz, ne, Te, plt_nne, plt_nt, plt_ne, plt_te, plt_data, &
       prb_nne, prb_nt, prb_ne, prb_te, prb_data, line, cont, Pl, Pc)
  P_line = Pl(1:n_core)
  P_cont = Pc(1:n_core)
  N_conf = 0.d0
  do i = 1, n_core
     N_conf = N_conf + w(i) * sum(nz(i, :))
  end do

  w_prev = w
  R0_prev = R0_cm
contains
  subroutine advance_interval(count)
    integer,intent(in) :: count
    integer :: step
    substep_dt=dt/dble(count);nz_int=0.d0
    do step=1,count
       before_step=nz
       call aur_step(nr,nion,nz,substep_dt,1,D_used,V_used,dv,src_core,rcl_prof,S,R, &
            R0_cm,rvol,pro,qpr,dlen,rvol_lcfs,bound_sep,lim_sep,prox, &
            edge_mode,rcl,screen,rcmb,taudiv,taupump,tauwret,S_pump,voldiv,cond,volpump,leak,surfmain,surfdiv, &
            src_div_rate/(2.d0*pi*R0_cm),alg_opt,evolneut,0,r_saw,dsaw,reservoirs,edge_fluxes)
       if(evolneut==0) before_step(:,1)=nz(:,1)
       nz_int=nz_int+.5d0*(before_step+nz)*substep_dt(1)
    enddo

    if(saw_on/=0) call saw_mix(nion,nr,nz,r_saw,dsaw,rvol,pro)
    call aur_radiation(nr,nion,nz_int,ne,Te,plt_nne,plt_nt,plt_ne,plt_te,plt_data, &
         prb_nne,prb_nt,prb_ne,prb_te,prb_data,line,cont,Pl,Pc)
    if(ledger%material_neutrals) then
       ledger%photons=ledger%photons+Pl+Pc-cont(:,1)
    else
       ledger%photons=ledger%photons+Pl+Pc
    endif
  end subroutine
end subroutine aur_advance
