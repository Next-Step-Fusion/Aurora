! Fortran port of aurora/facit.py
! FACIT: P. Maget, D. Fajardo, C. Angioni, P. Manas; copyright CEA and IPP,
! CeCILL-C licence (see the header of aurora/facit.py). References:
!   Maget et al 2020 PPCF 62 105001; Fajardo et al 2022 PPCF 64 055017;
!   Maget et al 2022 PPCF 64 069501; Fajardo et al 2023 PPCF 65 035021.
!
! Ported: rotation_model 0, 1 (circular geometry, analytical asymmetries) and 2,
! flux-surface contours RV, ZV (Jacobian) or circular geometry, fsaout=True,
! nat_asym=True, no ICRH asymmetry (fH=0), FV = R0*B0, no dpsidx.
! Not ported for now: full_geom=True (iterative asymmetries, rotation_model 1 only). maybe later


subroutine aur_facit(nr, rho_in, Zimp, Aimp, Zi, Ai, Ti, Ni, Nimp_in, Machi_in, Zeff, &
                     gradTi, gradNi, gradNimp, invaspct, B0, R0, qmag, &
                     rotation_model, Te_Ti, nth, have_geom, RV_in, ZV_in, &
                     Dz, Kz, Hz, Vconv)

  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nr, rotation_model, nth, have_geom
  REAL*8,  INTENT(IN)  :: rho_in(nr), Zimp, Aimp, Zi, Ai
  REAL*8,  INTENT(IN)  :: Ti(nr), Ni(nr), Nimp_in(nr), Machi_in(nr), Zeff(nr)
  REAL*8,  INTENT(IN)  :: gradTi(nr), gradNi(nr), gradNimp(nr)
  REAL*8,  INTENT(IN)  :: invaspct, B0, R0, qmag(nr), Te_Ti(nr)
  REAL*8,  INTENT(IN)  :: RV_in(nr, nth), ZV_in(nr, nth)
  REAL*8,  INTENT(OUT) :: Dz(nr), Kz(nr), Hz(nr), Vconv(nr)

  REAL*8, PARAMETER :: mp = 1.672623d-27, me = 9.1096d-31, qe = 1.60217653d-19
  REAL*8, PARAMETER :: eps0 = 8.8542d-12

  REAL*8 :: pi, eps_pi_fac, mi, mimp, amin, FVpol, step
  REAL*8 :: rho(nr), eps(nr), Nimp(nr), Machi(nr)
  REAL*8 :: gln_Ni(nr), gln_Ti(nr), gln_Nimp(nr)
  REAL*8 :: theta(nth), RV(nr, nth), JV(nr, nth)
  REAL*8 :: rr(nr), dRdr(nr, nth), dZdr(nr, nth), dRdth(nr, nth), dZdth(nr, nth)
  REAL*8 :: col(nr), row(nth), drow(nth)
  INTEGER :: i, j


  REAL*8 :: e, e2, ft, LnII, LnZI, LnZZ, Tauii, Tauzi, Tauiz, Tauzz
  REAL*8 :: nuz, g, nuistar, alpha, mu_ie, Mach2, Mzs
  REAL*8 :: f1, f2, f3, fG, fU, fv, fdps, fhbp
  REAL*8 :: y11zb, y11zp, y11zps, y12zb, y12zp, y12zps
  REAL*8 :: y11ib, y11ip, y11ips, y12ib, y12ip, y12ips
  REAL*8 :: C0z, ki, wcz, rhoLz2, K11i, K12i, K11z, K12z
  REAL*8 :: CgeoG, CgeoU, CclG, e0imp, CG0
  REAL*8 :: DPS, KPS, HPS, DBP, KBP, HBP, DCL, KCL, HCL
  REAL*8 :: zr, tmp, num_, den_

  pi = 4.d0 * atan(1.d0)
  eps_pi_fac = 3.d0 * eps0**2 * (2.d0 * pi / qe)**1.5d0 / qe

  mi = Ai * mp
  mimp = Aimp * mp
  rho = max(1.d-6, rho_in)
  eps = max(0.005d0, rho * invaspct)
  amin = invaspct * R0
  FVpol = R0 * B0

  if (sum(Nimp_in) / dble(nr) < 1.d0) then
     Nimp = 1.d0
  else
     Nimp = Nimp_in
  end if

  gln_Ni = gradNi / Ni
  gln_Ti = gradTi / Ti
  gln_Nimp = gradNimp / Nimp
  if (rho(1) == 1.d-6) then
     gln_Ni(1) = 0.d0
     gln_Ti(1) = 0.d0
     gln_Nimp(1) = 0.d0
  end if

  Machi = Machi_in
  if (rotation_model == 0) Machi = Machi * 0.d0

  ! theta = np.linspace(0, 2 pi, nth)
  step = (2.d0 * pi) / dble(nth - 1)
  do j = 1, nth
     theta(j) = dble(j - 1) * step + 0.d0
  end do
  theta(nth) = 2.d0 * pi

  if (have_geom /= 0) then
     RV = RV_in
     rr = amin * rho
     do j = 1, nth
        col = RV(:, j)
        call aur_gradient(nr, rr, col, 1, dRdr(:, j))
        col = ZV_in(:, j)
        call aur_gradient(nr, rr, col, 1, dZdr(:, j))
     end do
     do i = 1, nr
        row = RV(i, :)
        call aur_gradient(nth, theta, row, 1, drow)
        dRdth(i, :) = drow
        row = ZV_in(i, :)
        call aur_gradient(nth, theta, row, 1, drow)
        dZdth(i, :) = drow
     end do
     do j = 1, nth
        do i = 1, nr
           JV(i, j) = RV(i, j) * sqrt((dRdr(i,j)**2 + dZdr(i,j)**2) * (dRdth(i,j)**2 + dZdth(i,j)**2) &
                      - (dRdr(i,j) * dRdth(i,j) + dZdr(i,j) * dZdth(i,j))**2)
        end do
     end do
  else
     do j = 1, nth
        do i = 1, nr
           RV(i, j) = R0 * (1.d0 + eps(i) * cos(theta(j)))
           JV(i, j) = B0 / (qmag(i) * RV(i, j))
        end do
     end do
  end if

  zr = Zimp / Zi

  do i = 1, nr
     e = eps(i)
     e2 = e**2
     ft = 1.d0 - (1.d0 - e)**1.5d0 / (sqrt(1.d0 + e) * (1.d0 + 1.46d0 * sqrt(e)))


     LnII = 23.d0 - log(Zi**3.d0 * sqrt(2.d0 * (Ni(i) / 1.d6))) + 1.5d0 * log(Ti(i))
     LnZI = 23.d0 - log(Zi * Zimp * sqrt((Ni(i) / 1.d6) * Zi**2 + (Nimp(i) / 1.d6) * Zimp**2)) &
            + 1.5d0 * log(Ti(i))
     LnZZ = 23.d0 - log(Zimp**3.d0 * sqrt(2.d0 * (Nimp(i) / 1.d6))) + 1.5d0 * log(Ti(i))


     Tauii = (eps_pi_fac * sqrt(mi) * Ti(i)**1.5d0) / (Zi**4.d0 * Ni(i) * LnII)
     Tauzi = sqrt(Aimp / Ai) * ((Zi**2 * LnII) / (Zimp**2 * LnZI)) * Tauii
     Tauiz = ((Zi**2 * Ni(i) * LnII) / (Zimp**2 * Nimp(i) * LnZI)) * Tauii
     Tauzz = sqrt(Aimp / Ai) * ((Zi**4.d0 * Ni(i) * LnII) / (Zimp**4.d0 * Nimp(i) * LnZZ)) * Tauii

     nuz = 1.d0 / (sqrt(1.d0 + Aimp / Ai) * Tauzi)
     g = (qmag(i) * R0) / (sqrt(2.d0 * (qe * Ti(i)) / mi) * Tauii)
     nuistar = g / e**1.5d0
     alpha = Zimp**2 * Nimp(i) / (Zi**2 * Ni(i))
     mu_ie = (96.d0 * sqrt(2.d0) / 125.d0) * (1.d0 / Zi**2) * sqrt(me / mi) * ((1.d0 / Te_Ti(i))**1.5d0)

     Mach2 = Machi(i)**2
     Mzs = sqrt(Aimp / Ai - (Zimp / Zi) * Zeff(i) / (Zeff(i) + 1.d0 / Te_Ti(i))) * Machi(i)

     f1 = (1.74d0 * (1.d0 - 0.028d0 * Aimp) + 10.25d0 / (1.d0 + Aimp / 3.d0)**2.8d0) &
          - 0.423d0 * (1.d0 - 0.136d0 * Aimp) * ft**1.25d0
     f2 = (88.28389935d0 + 10.50852772d0 * Zimp) / (1.d0 + 0.2157175d0 * Zimp**2.57338463d0)
     f3 = (-4.45719179d+06 + 2.72813878d+06 * Zimp) / (1.d0 + 5.26716920d+06 * Zimp**8.33610108d-01)
     if (rotation_model == 2) then
        f2 = f2 * exp(-10.d0 * Mzs**2)
        f3 = f3 * ((1.d0 + (1.d0 + 1.86d6 * ft**11.07d0 * (1.d0 - ft)**7.36d0) * Mzs**4.d0) &
             * exp(-0.8d0 * Mzs**2))
     end if

     tmp = 2.8d0 * (1.d0 - 0.63d0 * ft)                                
     fG = (1.d0 + (-1.4d0 * ft**7.d0 + 2.23d0 * (1.d0 - 0.31d0 * ft)) * Mzs**tmp) &
          **(3.5d0 * (1.d0 - ft) / tmp) &
          * (1.d0 + 0.2d0 * Mzs**(4.d0 * ft)) &
          / (1.d0 + 0.38d0 * ft**4.d0 * Mzs**(3.95d0 * (1.d0 + 0.424d0 * ft * (1.d0 - 0.65d0 * ft))))
     fU = (2.72d0 * (1.d0 - 0.91d0 * ft) * Mzs**(2.98d0 * (1.d0 - 0.471d0 * ft))) &
          * (1.d0 + 0.95d0 * (1.d0 - ft)**4.d0 * Mzs**(4.d0 * ft)) &
          / (1.d0 + (0.1314d0 * ft**2.84d0 + 3.178d0 * ft**11.4d0) &
             * Mzs**(-9.38d0 * (ft - 0.5d0)**2 + 4.64d0))

     y11zb = (8.d0 * (1.d0 - ft)**20.d0 - 0.66d0 * ft**4.9d0 + 0.94d0) &
             * ((1.085d4 + 9.3d3 * 14.d0 / Zimp**(5.d0/3.d0)) / (1.d0 + 14.d0 / Zimp**(5.d0/3.d0))) &
             * ft**4.6d0 * (1.d0 - ft) &
             / (1.d0 + 9.44d3 * (1.d0 - 2d-3 * Zimp) * ft**4.16d0)
     y11zp = 1.d0
     y11zps = 1.d0
     y12zb = (1.8d3 + 7.54d0 * Zimp**1.8d0) * ft**(4.05d0 * (1.d0 + 0.0039d0 * Zimp)) &
             * (1.d0 - ft)**(0.7d0 * (1.d0 + 0.015d0 * Zimp)) &
             / (1.d0 + 1276.d0 * (1.d0 + 0.053d0 * Zimp) * ft**3.6d0)
     y12zp = 1.d0
     y12zps = 1.d0
     y12ib = (571.6d0 * (1.d0 + 0.84d0 * Zimp + 7.8d-7 * Zimp**5.15d0) * ft**(3.43d0 * (1.d0 + 0.012d0 * Zimp)) &
             * (1.d0 - ft)**(1.2d0 * (1.d0 + 1.6d-8 * Zimp**5.1d0)) / (1.d0 + 500.d0 * ft**(8.d0/3.d0)) + 1d-3)
     y11ib = ((5.91d-5 * Zimp + 0.812d0 + 0.806d0 / Zimp**0.44d0) &
             + (0.013d0 * Zimp + 0.098d0 - 7.03d0 / Zimp**1.04d0) * ft &
             + (-0.047d0 * Zimp + 0.79d0 + 13.8d0 / Zimp**1.26d0) * ft**2 &
             + (0.04d0 * Zimp - 0.575d0 - 9.64d0 / Zimp**1.31d0) * ft**3.d0) * y12ib
     y11ip = 1.d0
     y11ips = 1.d0 / ((1.d0 + (99.d0 / 44.d0**6.d0) * Zimp**6.d0))
     y12ip = 1.d0
     y12ips = 1.d0

     if (rotation_model == 2) then
        tmp = (1.d0 + (1.d0 + 14.86d0 * (1.d0 - ft)**16.45d0 + 15.27d0 * ft**7.4d0) &
              * Mzs**(0.77d0 * (1.d0 + 4.11d0 * ft))) &
              * exp(-(0.01d0 * (1.d0 + 359.d0 * ft**2.5d0 + 1078.d0 * ft**12.d0)) * Mzs**2)
        num_ = (1.d0 + (6.39d0 * (1.d0 - ft)**15.8d0 + 0.1d0) * sqrt(Mzs)) &
               / (1.d0 + 0.943d0 * (1.d0 + 3.5d0 * ft) * Mzs**(10.d0/3.d0))
        den_ = 1.d0 / (1.d0 + 2.d0 * ft * Mzs)
        y11zb = y11zb * tmp
        y11zp = y11zp * (tmp / num_)
        y11zps = y11zps * (tmp / (num_ * den_))
        y11ib = y11ib * tmp
        y11ip = y11ip * tmp
        y11ips = y11ips * tmp

        tmp = (1.d0 + (6.13d0 + 28.18d0 * ft**2.13d0 + 336.25d0 * (1.d0 - ft)**11.65d0) &
              * Mzs**(0.5d0 + 9.55d0 * ft**1.14d0 * (1.d0 - ft)**1.42d0)) &
              / (1.d0 + ((0.0087d0 + 4.49d0 * ft**3.48d0) / (1.d0 + 0.873d0 * ft**3.48d0)) &
              * Mzs**(3.6d0 * (1.d0 - 0.36d0 * ft)))
        num_ = (1.d0 + (1.d0 - ft)**8.d0 * (113.5d0 * ft**8.46d0) * Mzs**(11.d0 * (1.d0 - ft))) &
               / (1.d0 + (113.5d0 * ft**8.46d0) * Mzs**(11.d0 * (1.d0 - ft)))
        den_ = (1.d0 + 0.035d0 * 10.d0 * Mzs**4.d0) / (1.d0 + 10.d0 * Mzs**4.d0)
        y12zb = y12zb * tmp
        y12zp = y12zp * (tmp / num_)
        y12zps = y12zps * (tmp / (num_ * den_))
        tmp = exp(-10.d0 * Mzs**2)
        y12ib = y12ib * tmp
        y12ip = y12ip * tmp
        y12ips = y12ips * tmp
        fv = 1.5d0 * exp(-10.d0 * Mzs**2)
        fhbp = (0.135d0 + 2.647d-3 * Zimp**1.464d0 + 3.478d-10 * Zimp**5.347d0) &
               * ((1.d0 + (3.d0 / (1.d0 + 1d-7 * Zimp**6.d0)) * (1.d0 / (1.d0 + 1.2d5 * ft**12.d0)) * Mzs) &
               / (1.d0 + (3.d0 / (1.d0 + 1d-7 * Zimp**6.d0)) * (1.208d0 - 4.46d0 * ft + 4.394d0 * ft**2) &
               * Mzs**2))
     else
        fv = 1.5d0
        fhbp = (1.01579172d+00 + (-1.78923911d-03) * Zimp) / (1.d0 + 6.60170647d-13 * Zimp**6.66398825d+00)
     end if
     fdps = ((0.711d0 + 2.08d-3 * Zimp**1.26d0) / (1.d0 + 1.06d-11 * Zimp**5.78d0))


     C0z = (1.5d0 / (1.d0 + f1 * (Ai / Aimp)) &
           - (0.29d0 + 0.68d0 * alpha) / (0.59d0 + alpha + (1.34d0 + f2) * g**(-2.d0))) &
           / (1.d0 + f3 * mu_ie * g**2)


     call facit_ki(nuistar, ft, Zeff(i), Machi(i), ki)

     wcz = Zimp * qe * B0 / mimp
     rhoLz2 = (2.d0 * (qe * Ti(i)) / mimp) / wcz**2

     call facit_kvisc(Nimp(i), Ni(i), Ti(i), Ai, Aimp, Zi, Zimp, Tauii, Tauzz, Tauiz, Tauzi, &
                      e, ft, R0, qmag(i), &
                      y11zb, y11zp, y11zps, y12zb, y12zp, y12zps, &
                      y11ib, y11ip, y11ips, y12ib, y12ip, y12ips, &
                      K11i, K12i, K11z, K12z)

     if (rotation_model == 0) then
        CgeoG = 2.d0 * e2 * (0.96d0 * (1.d0 - 0.54d0 * ft**4.5d0))
        CgeoU = 0.d0
        CclG = 1.d0 + 2.d0 * e2
        e0imp = 1.d0
     else if (rotation_model == 1) then
        call facit_rm1(rho(i), e, e2, invaspct, qmag(i), nuz / wcz, Aimp, Ai, Zimp, Zi, &
                       Te_Ti(i), Zeff(i), Mach2, C0z, ki, &
                       gln_Ti(i) * amin, gln_Ni(i) * amin, gln_Nimp(i) * amin, &
                       CgeoG, CgeoU, CclG)
        e0imp = 1.d0
     else
        CG0 = 2.d0 * e2 * (0.96d0 * (1.d0 - 0.54d0 * ft**4.5d0))
        CgeoG = fG * CG0
        CgeoU = fU * CG0
        CclG = 1.d0 + 2.d0 * e2
        do j = 1, nth
           row(j) = exp(Mzs**2 * ((RV(i, j)**2 - RV(i, 1)**2) / R0**2))
        end do
        call facit_fluxavg(nth, row, JV(i, :), e0imp)
     end if

     DPS = fdps * qmag(i)**2 * rhoLz2 * nuz * (CgeoG / (2.d0 * e2)) / e0imp
     KPS = zr * DPS
     HPS = (-(1.d0 + zr * (C0z - 1.d0)) + (CgeoU / CgeoG) * zr * (C0z + ki)) * DPS

     DBP = (1.5d0 * (qe * Ti(i)) / (Zimp**2 * qe**2 * FVpol**2 * Nimp(i))) &
           * (1.d0 / (1.d0 / K11i + 1.d0 / K11z)) / e0imp
     KBP = zr * DBP
     HBP = fhbp * (zr * (K12i / K11i - fv) - (K12z / K11z - fv)) * DBP

     DCL = (CclG * 2.d0 * e2 / CgeoG) * DPS / (2.d0 * qmag(i)**2)
     KCL = zr * DCL
     HCL = -(1.d0 + zr * (C0z - 1.d0)) * DCL

     Dz(i) = DPS + DBP + DCL
     Kz(i) = KPS + KBP + KCL
     Hz(i) = HPS + HBP + HCL
     Vconv(i) = Kz(i) * gln_Ni(i) + Hz(i) * gln_Ti(i)
  end do
end subroutine aur_facit


subroutine facit_ki(nui_star, ft, Zeff, Machi, kiv)
  IMPLICIT NONE
  REAL*8, INTENT(IN)  :: nui_star, ft, Zeff, Machi
  REAL*8, INTENT(OUT) :: kiv
  REAL*8 :: c01, c02, c03, l1k, l2k, l3k, l4k, l5k, l6k, ki0

  c01 = 0.53d0 * (1.d0 + 0.646d0 * Machi**1.5d0)
  c02 = 1.158d0 * (1.d0 - 0.968d0 * Machi**1.56d0)
  c03 = -0.98d0 * (1.d0 - 1.228d0 * Machi**1.7d0)
  l1k = 5.7d0 * (1.d0 - ft)**6.7d0 + 0.38d0
  l2k = (-1.52d0 + 38.4d0 * (1.d0 - ft)**3.02d0 * ft**2.07d0) &
        + (-1.d0 + 2.6d0 * ft) * Machi**(2.5d0 * (1.d0 - 0.6d0 * ft))
  l3k = 0.25d0 + 1.2d0 * (1.d0 - ft)**3.65d0
  l5k = 0.1d0 * (1.d0 - ft)**1.46d0 * ft**4.33d0 + 0.051d0 * (1.d0 - 0.82d0 * ft) * Machi**2.5d0
  l4k = 0.8d0 + (1.25d0 * ft + 0.585d0) * Machi
  l6k = (-0.05d0 + 1.95d0 * ft**2.5d0) / (1.d0 + 2.55d0 * ft**17.d0) &
        + (-((0.217d0 + 14.57d0 * ft**6.3d0) / (1.d0 + 5.62d0 * ft**5.72d0)) * Machi**1.5d0)
  ki0 = -(c01 + 0.055d0 * (Zeff - 1.d0)) * (1.d0 - ft) / ((0.53d0 + 0.17d0 * (Zeff - 1.d0)) &
        * (1.d0 - (c02 - 0.065d0 * (Zeff - 1.d0)) * ft - c03 * ft**2))
  kiv = ((ki0 + (l1k) * Zeff * sqrt(ft * nui_star) + l2k * nui_star**0.25d0) &
        / (1.d0 + l3k * sqrt(nui_star)) &
        - l4k * l5k * nui_star**2 * ft**6.d0 + l6k * nui_star**0.25d0) &
        / (1.d0 + l5k * nui_star**2 * ft**6.d0)
end subroutine facit_ki


subroutine facit_kvisc(nimp, ni, ti, Ai, Aimp, Zi, Zimp, Tauii, Tauzz, Tauiz, Tauzi, &
                       eps, ft, R0, qmag, &
                       y11zb, y11zp, y11zps, y12zb, y12zp, y12zps, &
                       y11ib, y11ip, y11ips, y12ib, y12ip, y12ips, &
                       K11i, K12i, K11a, K12a)
  IMPLICIT NONE
  REAL*8, INTENT(IN)  :: nimp, ni, ti, Ai, Aimp, Zi, Zimp, Tauii, Tauzz, Tauiz, Tauzi
  REAL*8, INTENT(IN)  :: eps, ft, R0, qmag
  REAL*8, INTENT(IN)  :: y11zb, y11zp, y11zps, y12zb, y12zp, y12zps
  REAL*8, INTENT(IN)  :: y11ib, y11ip, y11ips, y12ib, y12ip, y12ips
  REAL*8, INTENT(OUT) :: K11i, K12i, K11a, K12a

  REAL*8, PARAMETER :: mp = 1.672623d-27, qe = 1.60217653d-19
  REAL*8 :: pi, wii, waa, fac_a_P, fac_i_P, K11aP, K12aP, K11iP, K12iP
  REAL*8 :: r00, r01, r11, xai, xia, x2ai, x2ia, xfac_ai, xfac_ia
  REAL*8 :: q00, q01, q11, qai00, qia00, qai01, qia01, qai11, qia11
  REAL*8 :: fqai, fqia, qa00, qi00, qa01, qi01, qa11, qi11, Qa, Qi
  REAL*8 :: la11, la12, li11, li12, fac_imp, fac_ion, K11aPS, K12aPS, K11iPS, K12iPS
  REAL*8 :: fac_B, nDai, nD2ai, nDia, nD2ia, nDaa, nD2aa, nDii, nD2ii
  REAL*8 :: K11aB, K12aB, K11iB, K12iB

  pi = 4.d0 * atan(1.d0)
  wii = sqrt(2.d0 * (qe * ti) / (Ai * mp)) / (qmag * R0)
  waa = sqrt(Ai / Aimp) * wii
  fac_a_P = nimp * (qe * ti) * sqrt(pi) / (3.d0 * waa)
  fac_i_P = ni * (qe * ti) * sqrt(pi) / (3.d0 * wii)
  K11aP = fac_a_P * 2.d0
  K12aP = fac_a_P * 2.d0 * 3.d0
  K11iP = fac_i_P * 2.d0
  K12iP = fac_i_P * 2.d0 * 3.d0

  r00 = 1.d0 / sqrt(2.d0)
  r01 = 1.5d0 / sqrt(2.d0)
  r11 = 3.75d0 / sqrt(2.d0)
  xai = sqrt(Aimp / Ai)
  xia = 1.d0 / xai
  x2ai = xai**2
  x2ia = xia**2
  xfac_ai = sqrt(1.d0 + x2ai)
  xfac_ia = sqrt(1.d0 + x2ia)
  q00 = 8.d0 / 2.d0**1.5d0
  q01 = 15.d0 / 2.d0**2.5d0
  q11 = 132.5d0 / 2.d0**3.5d0
  qai00 = (3.d0 + 5.d0 * x2ai) / xfac_ai**3.d0
  qia00 = (3.d0 + 5.d0 * x2ia) / xfac_ia**3.d0
  qai01 = 1.5d0 * (3.d0 + 7.d0 * x2ai) / xfac_ai**5.d0
  qia01 = 1.5d0 * (3.d0 + 7.d0 * x2ia) / xfac_ia**5.d0
  qai11 = (35.d0 * x2ai**3.d0 + 38.5d0 * x2ai**2 + 46.25d0 * x2ai + 12.75d0) / xfac_ai**7.d0
  qia11 = (35.d0 * x2ia**3.d0 + 38.5d0 * x2ia**2 + 46.25d0 * x2ia + 12.75d0) / xfac_ia**7.d0
  fqai = (ni * Zi**2 / (nimp * Zimp**2))
  fqia = 1.d0 / fqai
  qa00 = fqai * qai00 + q00 - r00
  qi00 = fqia * qia00 + q00 - r00
  qa01 = fqai * qai01 + q01 - r01
  qi01 = fqia * qia01 + q01 - r01
  qa11 = fqai * qai11 + q11 - r11
  qi11 = fqia * qia11 + q11 - r11
  Qa = 0.4d0 * (qa00 * qa11 - qa01 * qa01)
  Qi = 0.4d0 * (qi00 * qi11 - qi01 * qi01)
  la11 = qa11 / Qa
  la12 = 3.5d0 * (qa11 + qa01) / Qa
  li11 = qi11 / Qi
  li12 = 3.5d0 * (qi11 + qi01) / Qi
  fac_imp = nimp * (qe * ti) * Tauzz
  fac_ion = ni * (qe * ti) * Tauii
  K11aPS = fac_imp * la11
  K12aPS = fac_imp * la12
  K11iPS = fac_ion * li11
  K12iPS = fac_ion * li12

  fac_B = (ft / (1.d0 - ft)) * (2.d0 * R0**2 * qmag**2 / (3.d0 * eps**2))
  nDai = (xfac_ai + x2ai * log(xai / (1.d0 + xfac_ai))) / Tauzi
  nD2ai = 1.d0 / (xfac_ai * Tauzi)
  nDia = (xfac_ia + x2ia * log(xia / (1.d0 + xfac_ia))) / Tauiz
  nD2ia = 1.d0 / (xfac_ia * Tauiz)
  nDaa = (sqrt(2.d0) + log(1.d0 / (1.d0 + sqrt(2.d0)))) / Tauzz
  nD2aa = 1.d0 / (sqrt(2.d0) * Tauzz)
  nDii = (sqrt(2.d0) + log(1.d0 / (1.d0 + sqrt(2.d0)))) / Tauii
  nD2ii = 1.d0 / (sqrt(2.d0) * Tauii)
  K11aB = fac_B * nimp * (Aimp * mp) * (nDai + nDaa)
  K12aB = fac_B * nimp * (Aimp * mp) * (nD2ai + nD2aa)
  K11iB = fac_B * ni * (Ai * mp) * (nDia + nDii)
  K12iB = fac_B * ni * (Ai * mp) * (nD2ia + nD2ii)

  K11a = y11zb * K11aB / ((1.d0 + y11zb * K11aB / (y11zp * K11aP)) * (1.d0 + y11zp * K11aP / (y11zps * K11aPS)))
  K12a = y12zb * K12aB / ((1.d0 + y12zb * K12aB / (y12zp * K12aP)) * (1.d0 + y12zp * K12aP / (y12zps * K12aPS)))
  K11i = y11ib * K11iB / ((1.d0 + y11ib * K11iB / (y11ip * K11iP)) * (1.d0 + y11ip * K11iP / (y11ips * K11iPS)))
  K12i = y12ib * K12iB / ((1.d0 + y12ib * K12iB / (y12ip * K12iP)) * (1.d0 + y12ip * K12iP / (y12ips * K12iPS)))
end subroutine facit_kvisc


subroutine facit_fluxavg(nth, QV, JV, avg)
  IMPLICIT NONE
  INTEGER, INTENT(IN)  :: nth
  REAL*8,  INTENT(IN)  :: QV(nth), JV(nth)
  REAL*8,  INTENT(OUT) :: avg
  REAL*8  :: num_, den_
  INTEGER :: j

  num_ = 0.d0
  den_ = 0.d0
  do j = 1, nth - 1
     den_ = den_ + 1.d0 * (JV(j+1) + JV(j)) / 2.d0
     num_ = num_ + 1.d0 * (QV(j+1) * JV(j+1) + QV(j) * JV(j)) / 2.d0
  end do
  avg = num_ / den_
end subroutine facit_fluxavg


subroutine facit_rm1(rho, eps, eps2, invaspct, qmag, nuswcz, Aimp, Ai, Zimp, Zi, &
                     Te_Ti, Zeff, Machi2, C0z, ki, gTa, gNa, gZa, CgeoG, CgeoU, CclG)

  IMPLICIT NONE
  REAL*8, INTENT(IN)  :: rho, eps, eps2, invaspct, qmag, nuswcz, Aimp, Ai, Zimp, Zi
  REAL*8, INTENT(IN)  :: Te_Ti, Zeff, Machi2, C0z, ki, gTa, gNa, gZa
  REAL*8, INTENT(OUT) :: CgeoG, CgeoU, CclG

  REAL*8 :: UU, GG, AsymPhi0, AsymPhi1, dNH, dNV, deltaM, dminphia, dmajphia
  REAL*8 :: UG, Ae, AGe, HH, CD0, QQ, FF, KK, CD, CDV, RD, DD, num_, cosa, sina
  REAL*8 :: deltan, vDeltan, dD2, TperpTpar

  UU = -(Zimp / Zi) * (C0z + ki) * gTa
  GG = gZa - (Zimp / Zi) * gNa + (1.d0 + (Zimp / Zi) * (C0z - 1.d0)) * gTa

  TperpTpar = (1.d0 - 1.d0) * exp(-(rho / 1.d0)**2) + 1.d0
  AsymPhi0 = eps / (1.d0 + Zeff * (Te_Ti)) * &
             (0.d0 * (TperpTpar - 1.d0) * 1.d0 / (1.d0 + TperpTpar * (1.d0 - 1.d0)) + 2.d0 * Machi2)
  AsymPhi1 = 0.d0
  dNH = -Zi * (Te_Ti) * AsymPhi0 + 2.d0 * eps * Machi2
  dNV = -Zi * (Te_Ti) * AsymPhi1

  deltaM = 2.d0 * (Aimp / Ai) * Machi2 * eps
  dminphia = Zimp * (Te_Ti) * AsymPhi0
  dmajphia = Zimp * (Te_Ti) * AsymPhi1

  UG = 1.d0 + UU / GG
  Ae = nuswcz * qmag**2 / invaspct
  AGe = Ae * GG
  HH = 1.d0
  CD0 = -eps / UG
  QQ = CD0 * (dNV / (eps)) * (UG - 1.d0)
  FF = CD0 * (1.d0 - 0.5d0 * dNH * (UG - 1.d0) / (eps))
  KK = 1.d0
  CD = FF - 0.5d0 * (dminphia - deltaM)
  CDV = -0.5d0 * (dmajphia + QQ)
  RD = sqrt((FF + 0.5d0 * (dminphia - deltaM))**2 + 0.25d0 * (dmajphia - QQ)**2)
  DD = RD**2 + AGe**2 * (RD / CD0)**2
  num_ = ((AGe / CD0)**2 - 1.d0) * (FF / (CD0) + 0.5d0 * (dminphia - deltaM) / CD0) + &
         (AGe / CD0) * (0.5d0 * dNV * (UG - 1.d0) / (eps) - 0.5d0 * dmajphia / CD0)
  cosa = RD * CD0 * num_ / DD
  num_ = 2.d0 * AGe * (FF / CD0 + 0.5d0 * (dminphia - deltaM) / CD0) + ((AGe / CD0)**2 - 1.d0) * &
         (0.5d0 * dmajphia - 0.5d0 * dNV * CD0 * (UG - 1.d0) / ((eps)))
  sina = RD * num_ / DD
  deltan = CD + RD * cosa
  vDeltan = CDV + RD * sqrt(KK / HH) * sina

  dD2 = 0.5d0 * (deltan**2 + vDeltan**2)
  CgeoG = 2.d0 * eps * deltan + dD2 + 2.d0 * eps2
  CgeoU = -(eps * (dNH - deltan) - dD2 + 0.5d0 * (deltan * dNH + vDeltan * dNV))
  CclG = 1.d0 + eps * deltan + 2.d0 * eps2
end subroutine facit_rm1
