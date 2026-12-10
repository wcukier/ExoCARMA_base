! LLM-GENERATED — UNVERIFIED (tier: physics)
! Remove this banner only after completing the checks in Assistant/POLICY.md §2.
!! Two-stream longwave radiative transfer for the radiatively coupled version
!! of CARMA.
!!
!! Toon, McKay & Ackerman (1989), following pyHARP's ``toon_mckay89_longwave``
!! (MIT licensed; derived from Elsie Lee's ``Exo-FMS_column_ck``).
!!
!! Conventions:
!!  * Arrays passed in and out are bottom-to-top (index 1 deepest), as in CARMA.
!!    The recursion runs top-down, so arrays are reversed on entry and exit.
!!  * Units are SI (W/m^2); the caller converts to cgs.
!!
!! @author Wolf Cukier
module rad_rtsolve

  use carma_precision_mod
  use, intrinsic :: iso_c_binding, only : c_double

  implicit none

  private
  public :: toon_lw_column
  !! Also used by ``rad_swsolve``.
  public :: dtridgl

  real(kind=f), parameter :: PI_F  = 3.14159265358979323846_f
  real(kind=f), parameter :: TWOPI = 2._f * PI_F
  real(kind=f), parameter :: UBARI = 0.5_f

  !! At or below this single-scattering albedo a layer is purely absorbing.
  real(kind=f), parameter :: WABS = 1.e-4_f

  integer, parameter :: NMU = 5

  !! Gauss quadrature points and weights for the angular integration.
  real(kind=f), parameter :: UARR(NMU) = &
      (/ 0.0985350858_f, 0.3045357266_f, 0.5620251898_f, &
         0.8019865821_f, 0.9601901429_f /)
  real(kind=f), parameter :: WUARR(NMU) = &
      (/ 0.0157479145_f, 0.0739088701_f, 0.1463869871_f, &
         0.1671746381_f, 0.0967815902_f /)

  interface
    pure function c_expm1(x) bind(C, name="expm1")
      import :: c_double
      real(c_double), value :: x
      real(c_double)        :: c_expm1
    end function c_expm1
  end interface

contains

  !! (e^x - 1) / x, with its limit 1 at x = 0.
  pure function exprel(x)

    implicit none

    real(kind=f), intent(in) :: x
    real(kind=f)             :: exprel

    if (x == 0._f) then
      exprel = 1._f
    else
      exprel = real(c_expm1(real(x, c_double)), kind=f) / x
    end if

    return
  end function exprel


  !! (e^-a - e^-(1+delta)a) / delta, finite at delta = 0 (lam mu = 1).
  pure function resonant_ratio(delta, a, exp_neg_a)

    implicit none

    real(kind=f), intent(in) :: delta, a, exp_neg_a
    real(kind=f)             :: resonant_ratio

    real(kind=f) :: b, m

    b = (1._f + delta) * a
    m = min(a, b)

    if (m == a) then
      resonant_ratio = a * exp_neg_a * exprel(-abs(delta * a))
    else
      resonant_ratio = a * exp(-m) * exprel(-abs(delta * a))
    end if

    return
  end function resonant_ratio


  !! Thomas algorithm for a tridiagonal system. ``c`` and ``d`` are overwritten.
  pure subroutine dtridgl(n, a, b, c, d, x)

    implicit none

    integer, intent(in)         :: n
    real(kind=f), intent(in)    :: a(n), b(n)
    real(kind=f), intent(inout) :: c(n), d(n)
    real(kind=f), intent(out)   :: x(n)

    integer      :: i
    real(kind=f) :: denom

    c(1) = c(1) / b(1)
    d(1) = d(1) / b(1)

    do i = 2, n
      denom = b(i) - a(i) * c(i-1)
      if (denom == 0._f) denom = 1.e-12_f   ! zero-pivot guard

      if (i < n) then
        c(i) = c(i) / denom
      else
        c(i) = 0._f
      end if

      d(i) = (d(i) - a(i) * d(i-1)) / denom
    end do

    x(n) = d(n)

    do i = n-1, 1, -1
      x(i) = d(i) - c(i) * x(i+1)
    end do

    return
  end subroutine dtridgl


  !! Solve the longwave two-stream problem for a single column at a single
  !! spectral point.
  !!
  !! All input and output arrays are bottom-to-top: index 1 is the deepest
  !! layer/level, index nlay (or nlay+1) is the top of the atmosphere.
  subroutine toon_lw_column(nlay, dtau_in, w0_in, g_in, be_in, a_surf, &
                            top_emission_flag, btop_factor, hard_surface, &
                            delta_eddington_lw, f_up, f_dn, &
                            f_up_mid, f_dn_mid, be_corr_in, bsurf_in)

    implicit none

    integer, intent(in)      :: nlay               !! number of layers
    real(kind=f), intent(in) :: dtau_in(nlay)      !! layer optical thickness
    real(kind=f), intent(in) :: w0_in(nlay)        !! single scattering albedo
    real(kind=f), intent(in) :: g_in(nlay)         !! asymmetry parameter
    real(kind=f), intent(in) :: be_in(nlay+1)      !! level Planck intensity [W/m^2/sr]
    real(kind=f), intent(in) :: a_surf             !! surface albedo
    integer, intent(in)      :: top_emission_flag  !! <0 auto, 0 none, 1 full Planck
    real(kind=f), intent(in) :: btop_factor        !! scales tau_top when auto
    logical, intent(in)      :: hard_surface       !! .false. for a gas giant
    logical, intent(in)      :: delta_eddington_lw !! rescale w0/dtau/g

    real(kind=f), intent(out) :: f_up(nlay+1)      !! upward flux [W/m^2]
    real(kind=f), intent(out) :: f_dn(nlay+1)      !! downward flux [W/m^2]
    real(kind=f), intent(out), optional :: f_up_mid(nlay)  !! layer-midpoint upward flux
    real(kind=f), intent(out), optional :: f_dn_mid(nlay)  !! layer-midpoint downward flux

    !! Layer Planck intensity minus the mean of its two level values [W/m^2/sr].
    !! Zero for a smooth profile; without it a layer-to-layer temperature
    !! oscillation is invisible to the level-based source and grows.
    real(kind=f), intent(in), optional :: be_corr_in(nlay)

    !! Surface Planck intensity [W/m^2/sr]; default the deepest level's.
    real(kind=f), intent(in), optional :: bsurf_in

    integer :: nlev, l, k, n, m, i

    ! top-down working copies
    real(kind=f) :: dtau(nlay), w0(nlay), hg(nlay), be(nlay+1), be_c(nlay)
    logical      :: have_corr, scattering, absorbing
    real(kind=f) :: alp(nlay), lam(nlay), gam(nlay), term(nlay)
    real(kind=f) :: B0(nlay), B1(nlay)
    real(kind=f) :: Cpm1(nlay), Cmm1(nlay), Cp(nlay), Cm(nlay)

    !! e^-(lam dtau) and e^-(lam dtau / 2).
    real(kind=f) :: Em(nlay), em1_mid(nlay)

    !! e^-(dtau/mu) and growing-mode ratios per angle, reused by the upward sweep.
    real(kind=f) :: att(NMU, nlay), ratio(NMU, nlay)
    real(kind=f) :: att_mid(NMU, nlay), ratio_mid(NMU, nlay)

    real(kind=f) :: Af(2*nlay), Bf(2*nlay), Cf(2*nlay), Df(2*nlay), xkk(2*nlay)
    real(kind=f) :: Cwrk(2*nlay), Dwrk(2*nlay)
    real(kind=f) :: xk1(nlay), xk2(nlay)

    real(kind=f) :: g(nlay), h(nlay), xj(nlay), xk(nlay)
    real(kind=f) :: alpha1(nlay), alpha2(nlay), sigma1(nlay), sigma2(nlay)

    real(kind=f) :: up_lev(nlay+1), dn_lev(nlay+1)
    real(kind=f) :: up_mid(nlay), dn_mid(nlay)
    real(kind=f) :: surf_dn(NMU)

    real(kind=f) :: g_sq, Btop, Btop_g, Bsurf, bsurf_flux, a_row
    real(kind=f) :: P1, P2, P3, P4, Q1, Q2, Q3, Q4, r1, r2
    real(kind=f) :: u, a, em2, em2_mid, em3, rat, rat_mid
    real(kind=f) :: lw, lw_next, lw_up_lambert, fdn_surf, wsum
    real(kind=f) :: l_u_p1, l_u_m1, common_den, term_val, mid_val

    nlev = nlay + 1
    l    = 2 * nlay

    ! ---- reverse to top-down and apply optional delta-Eddington scaling -----
    do k = 1, nlay
      i = nlay - k + 1

      if (delta_eddington_lw) then
        g_sq    = g_in(i) * g_in(i)
        w0(k)   = ((1._f - g_sq) * w0_in(i)) / (1._f - w0_in(i) * g_sq)
        dtau(k) = (1._f - w0_in(i) * g_sq) * dtau_in(i)
        hg(k)   = g_in(i) / (1._f + g_in(i))
      else
        w0(k)   = w0_in(i)
        dtau(k) = dtau_in(i)
        hg(k)   = g_in(i)
      end if
    end do

    do k = 1, nlev
      be(k) = be_in(nlev - k + 1)
    end do

    have_corr = present(be_corr_in)

    be_c(:) = 0._f
    if (have_corr) then
      do k = 1, nlay
        be_c(k) = be_corr_in(nlay - k + 1)
      end do
    end if

    ! An all-absorbing column needs no tridiagonal solve.
    scattering = any(w0(:) > WABS)

    ! ---- per-layer two-stream coefficients ----------------------------------
    do k = 1, nlay
      alp(k)  = sqrt((1._f - w0(k)) / (1._f - w0(k) * hg(k)))
      lam(k)  = alp(k) * (1._f - w0(k) * hg(k)) / UBARI
      gam(k)  = (1._f - alp(k)) / (1._f + alp(k))
      term(k) = UBARI / (1._f - w0(k) * hg(k))

      ! Source linear in tau across the layer, B(tau) = B0 + B1*tau, plus the
      ! layer correction be_c. An optically negligible layer uses the level mean.
      if (dtau(k) <= 1.e-6_f) then
        B1(k) = 0._f
        B0(k) = 0.5_f * (be(k+1) + be(k)) + be_c(k)
      else
        B1(k) = (be(k+1) - be(k)) / dtau(k)
        B0(k) = be(k) + be_c(k)
      end if

      Cpm1(k) = B0(k) + B1(k) * term(k)
      Cmm1(k) = B0(k) - B1(k) * term(k)
      Cp(k)   = B0(k) + B1(k) * dtau(k) + B1(k) * term(k)
      Cm(k)   = B0(k) + B1(k) * dtau(k) - B1(k) * term(k)

      if (scattering) then
        Em(k)      = exp(-lam(k) * dtau(k))
        em1_mid(k) = exp(-0.5_f * lam(k) * dtau(k))
      else
        Em(k)      = 0._f
        em1_mid(k) = 0._f
      end if
    end do

    ! ---- boundary conditions -------------------------------------------------
    if (top_emission_flag < 0) then
      ! Auto: effective optical depth dtau(1)*btop_factor above the model top
      ! (btop_factor = p(1)/(p(2)-p(1)), as in PICASO's get_thermal_1d).
      Btop = (1._f - exp(-(dtau(1) * btop_factor) / UBARI)) * be(1)
    else
      Btop = real(top_emission_flag, kind=f) * be(1)
    end if

    if (present(bsurf_in)) then
      Bsurf = bsurf_in
    else
      Bsurf = be(nlev)
    end if

    if (hard_surface) then
      ! Terrestrial: surface emits as a blackbody reduced by emissivity.
      bsurf_flux = (1._f - a_surf) * Bsurf
    else
      ! Gas giant: Planck plus its gradient extrapolated below the deepest
      ! level, which carries the internal heat flux.
      bsurf_flux = Bsurf + B1(nlay) * UBARI
    end if

    ! ---- tridiagonal system --------------------------------------------------
    ! Growing mode referenced to the layer bottom, so only e^-(lam dtau) appears.
    ! P and Q map (Y1, Y2) to the diffuse fluxes at the layer bottom and top.
    xkk(:) = 0._f

    if (scattering) then
      Af(1) = 0._f
      Bf(1) = gam(1) * Em(1) + 1._f
      Cf(1) = gam(1) * Em(1) - 1._f
      Df(1) = Btop - Cmm1(1)

      do n = 1, nlay - 1
        P1 = 1._f + gam(n) * Em(n)
        P2 = 1._f - gam(n) * Em(n)
        P3 = gam(n) + Em(n)
        P4 = gam(n) - Em(n)
        Q1 = Em(n+1) + gam(n+1)
        Q2 = Em(n+1) - gam(n+1)
        Q3 = gam(n+1) * Em(n+1) + 1._f
        Q4 = gam(n+1) * Em(n+1) - 1._f
        r1 = Cpm1(n+1) - Cp(n)
        r2 = Cmm1(n+1) - Cm(n)

        ! Eliminating Y2 of layer n+1 ...
        Af(2*n) = Q4 * P1 - Q2 * P3
        Bf(2*n) = Q4 * P2 - Q2 * P4
        Cf(2*n) = Q2 * Q3 - Q4 * Q1
        Df(2*n) = Q4 * r1 - Q2 * r2

        ! ... and Y1 of layer n.
        Af(2*n+1) = P3 * P2 - P1 * P4
        Bf(2*n+1) = P1 * Q3 - P3 * Q1
        Cf(2*n+1) = P1 * Q4 - P3 * Q2
        Df(2*n+1) = P3 * r1 - P1 * r2
      end do

      ! Only a hard surface reflects.
      if (hard_surface) then
        a_row = a_surf
      else
        a_row = 0._f
      end if

      P1 = 1._f + gam(nlay) * Em(nlay)
      P2 = 1._f - gam(nlay) * Em(nlay)
      P3 = gam(nlay) + Em(nlay)
      P4 = gam(nlay) - Em(nlay)

      Af(l) = P1 - a_row * P3
      Bf(l) = P2 - a_row * P4
      Cf(l) = 0._f
      Df(l) = bsurf_flux - Cp(nlay) + a_row * Cm(nlay)

      Cwrk(:) = Cf(:)
      Dwrk(:) = Df(:)

      call dtridgl(l, Af, Bf, Cwrk, Dwrk, xkk)
    end if

    ! ---- source function terms ----------------------------------------------
    ! xk1 (growing mode) is at the layer bottom, xk2 (decaying) at the top.
    do n = 1, nlay
      xk1(n) = xkk(2*n-1) + xkk(2*n)
      xk2(n) = xkk(2*n-1) - xkk(2*n)

      ! Catastrophic cancellation guard.
      if (abs(xk2(n)) < 1.e-30_f * abs(xkk(2*n))) xk2(n) = 0._f

      if (w0(n) <= WABS) then
        ! Effectively pure absorption: the scattering source vanishes.
        g(n)      = 0._f
        h(n)      = 0._f
        xj(n)     = 0._f
        xk(n)     = 0._f
        alpha1(n) = TWOPI * B0(n)
        alpha2(n) = TWOPI * B1(n)
        sigma1(n) = alpha1(n)
        sigma2(n) = alpha2(n)
      else
        common_den = 1._f + alp(n)
        g(n)  = TWOPI * w0(n) * xk1(n) * (1._f + hg(n) * alp(n)) / common_den
        h(n)  = TWOPI * w0(n) * xk2(n) * (1._f - hg(n) * alp(n)) / common_den
        xj(n) = TWOPI * w0(n) * xk1(n) * (1._f - hg(n) * alp(n)) / common_den
        xk(n) = TWOPI * w0(n) * xk2(n) * (1._f + hg(n) * alp(n)) / common_den

        term_val  = UBARI * w0(n) * hg(n) / (1._f - w0(n) * hg(n))
        alpha1(n) = TWOPI * (B0(n) + B1(n) * term_val)
        alpha2(n) = TWOPI * B1(n)
        sigma1(n) = TWOPI * (B0(n) - B1(n) * term_val)
        sigma2(n) = alpha2(n)
      end if
    end do

    ! ---- angular quadrature: downward sweep, TOA to bottom -------------------
    up_lev(:) = 0._f
    dn_lev(:) = 0._f
    up_mid(:) = 0._f
    dn_mid(:) = 0._f
    wsum      = 0._f

    do m = 1, NMU
      u    = UARR(m)
      wsum = wsum + WUARR(m)

      if (top_emission_flag < 0) then
        Btop_g = (1._f - exp(-(dtau(1) * btop_factor) / u)) * be(1)
      else
        Btop_g = real(top_emission_flag, kind=f) * be(1)
      end if

      lw = TWOPI * Btop_g
      dn_lev(1) = dn_lev(1) + lw * WUARR(m)

      do k = 1, nlay
        a      = dtau(k) / u
        em2    = exp(-a)
        em2_mid = exp(-0.5_f * dtau(k) / u)
        l_u_p1 = lam(k) * u + 1._f
        l_u_m1 = lam(k) * u - 1._f

        absorbing = (w0(k) <= WABS)
        if (absorbing) then
          rat     = 0._f
          rat_mid = 0._f
        else
          rat     = resonant_ratio(l_u_m1, a, em2)
          rat_mid = resonant_ratio(l_u_m1, 0.5_f * dtau(k) / u, em2_mid)
        end if

        lw_next = lw * em2 &
                + (xj(k) / l_u_p1) * (1._f - em2 * Em(k)) &
                + xk(k) * rat &
                + sigma1(k) * (1._f - em2) &
                + sigma2(k) * (u * em2 + dtau(k) - u)

        ! Same integral to half the layer's optical depth.
        mid_val = lw * em2_mid &
                + (xj(k) / l_u_p1) * (em1_mid(k) - em2_mid * Em(k)) &
                + xk(k) * rat_mid &
                + sigma1(k) * (1._f - em2_mid) &
                + sigma2(k) * (u * em2_mid + 0.5_f * dtau(k) - u)

        dn_mid(k) = dn_mid(k) + mid_val * WUARR(m)

        att(m, k)       = em2
        ratio(m, k)     = rat
        att_mid(m, k)   = em2_mid
        ratio_mid(m, k) = rat_mid

        lw = lw_next
        dn_lev(k+1) = dn_lev(k+1) + lw * WUARR(m)
      end do

      surf_dn(m) = lw
    end do

    ! A hard surface reflects the downwelling flux isotropically (Lambertian).
    fdn_surf = 0._f
    do m = 1, NMU
      fdn_surf = fdn_surf + surf_dn(m) * WUARR(m)
    end do

    lw_up_lambert = TWOPI * (1._f - a_surf) * Bsurf
    if (wsum /= 0._f) lw_up_lambert = lw_up_lambert + a_surf * fdn_surf / wsum

    ! ---- angular quadrature: upward sweep, bottom to TOA ---------------------
    do m = 1, NMU
      u = UARR(m)

      if (hard_surface) then
        lw = lw_up_lambert
      else
        lw = TWOPI * (Bsurf + B1(nlay) * u)
      end if

      up_lev(nlev) = up_lev(nlev) + lw * WUARR(m)

      do k = nlay, 1, -1
        em2     = att(m, k)
        em2_mid = att_mid(m, k)
        em3     = Em(k) * em2
        l_u_p1  = lam(k) * u + 1._f

        lw_next = lw * em2 &
                + g(k) * ratio(m, k) &
                + (h(k) / l_u_p1) * (1._f - em3) &
                + alpha1(k) * (1._f - em2) &
                + alpha2(k) * (u - (dtau(k) + u) * em2)

        mid_val = lw * em2_mid &
                + g(k) * ratio_mid(m, k) &
                + (h(k) / l_u_p1) * (em1_mid(k) - Em(k) * em2_mid) &
                + alpha1(k) * (1._f - em2_mid) &
                + alpha2(k) * (u + 0.5_f * dtau(k) - (dtau(k) + u) * em2_mid)

        up_mid(k) = up_mid(k) + mid_val * WUARR(m)

        lw = lw_next
        up_lev(k) = up_lev(k) + lw * WUARR(m)
      end do
    end do

    ! ---- back to bottom-to-top ordering --------------------------------------
    do k = 1, nlev
      f_up(k) = up_lev(nlev - k + 1)
      f_dn(k) = dn_lev(nlev - k + 1)
    end do

    if (present(f_up_mid)) then
      do k = 1, nlay
        f_up_mid(k) = up_mid(nlay - k + 1)
      end do
    end if

    if (present(f_dn_mid)) then
      do k = 1, nlay
        f_dn_mid(k) = dn_mid(nlay - k + 1)
      end do
    end if

    return
  end subroutine toon_lw_column

end module rad_rtsolve
