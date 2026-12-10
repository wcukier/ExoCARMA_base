! LLM-GENERATED — UNVERIFIED (tier: physics)
! Remove this banner only after completing the checks in Assistant/POLICY.md §2.
!! Band-integrated Planck intensity, for the radiatively coupled version of
!! CARMA.
!!
!! Wiscombe's PLKAVG algorithm (as shipped with DISORT), following pyHARP's
!! ``bbflux_wavenumber`` (MIT licensed), integrates the Planck function over a
!! wavenumber interval. Every g-point in a correlated-k band carries the
!! intensity of the whole band, and the Gauss weights (summing to one per band)
!! average within it.
!!
!! Unlike ``planck.F90`` (monochromatic, cgs), this module works in SI
!! (W/m^2/sr); ``rad_rce`` converts to cgs.
!!
!! @author Wolf Cukier
module rad_planck

  use carma_precision_mod
  use, intrinsic :: iso_c_binding, only : c_double

  implicit none

  private
  public :: bbflux_wavenumber, bbflux_wavenumber_col

  ! CODATA 2018, SI.
  real(kind=f), parameter :: C2    = 1.438776877503933_f      ! h*c/k [cm K]
  real(kind=f), parameter :: SIGMA = 5.670374419184429e-8_f   ! Stefan-Boltzmann [W/m^2/K^4]
  real(kind=f), parameter :: C1    = 1.1910429723971884e-8_f  ! 2*h*c^2 [W/(m^2 sr (cm^-1)^4)]

  real(kind=f), parameter :: PI_F   = 3.14159265358979323846_f
  real(kind=f), parameter :: SIGDPI = SIGMA / PI_F
  real(kind=f), parameter :: CONC   = 15._f / PI_F**4

  !! Power series for v <= VCUT, exponential series above.
  real(kind=f), parameter :: VCUT = 1.5_f

  !! Maximum exponential-series terms; the next is < 1e-12 at VCUT.
  integer, parameter :: NEXP = 16

  !! Power-series coefficients (through B14); truncation error 6e-12 at VCUT.
  real(kind=f), parameter :: A1 =  1._f / 3._f
  real(kind=f), parameter :: A2 = -1._f / 8._f
  real(kind=f), parameter :: A3 =  1._f / 60._f
  real(kind=f), parameter :: A4 = -1._f / 5040._f
  real(kind=f), parameter :: A5 =  1._f / 272160._f
  real(kind=f), parameter :: A6 = -1._f / 13305600._f
  real(kind=f), parameter :: A7 =  1._f / 622702080._f
  real(kind=f), parameter :: A8 = -691._f / 19615115520000._f
  real(kind=f), parameter :: A9 =  1._f / 1270312243200._f

  interface
    pure function c_expm1(x) bind(C, name="expm1")
      import :: c_double
      real(c_double), value :: x
      real(c_double)        :: c_expm1
    end function c_expm1
  end interface

contains

  !! Fraction of sigma*T^4/pi emitted below v (power series).
  pure function fraction_below(v)

    implicit none

    real(kind=f), intent(in) :: v
    real(kind=f)             :: fraction_below

    real(kind=f) :: vsq, s

    vsq = v * v
    s   = A8 + vsq * A9
    s   = A7 + vsq * s
    s   = A6 + vsq * s
    s   = A5 + vsq * s
    s   = A4 + vsq * s
    s   = A3 + vsq * s
    s   = A2 + v * s
    s   = A1 + v * s

    fraction_below = CONC * vsq * v * s

    return
  end function fraction_below


  !! Fraction of sigma*T^4/pi emitted above v (exponential series).
  pure function fraction_above(v)

    implicit none

    real(kind=f), intent(in) :: v
    real(kind=f)             :: fraction_above

    real(kind=f) :: ex, exm, mv, d, next
    integer      :: m

    ex  = exp(-v)
    exm = 1._f
    d   = 0._f

    do m = 1, NEXP
      mv   = real(m, kind=f) * v
      exm  = exm * ex
      next = d + exm * (6._f + mv * (6._f + mv * (3._f + mv))) &
                 / real(m, kind=f)**4
      if (next == d) exit
      d = next
    end do

    fraction_above = CONC * d

    return
  end function fraction_above


  !! Planck intensity integrated from wn1 to wn2 at temp [W/m^2/sr].
  function bbflux_wavenumber(wn1, wn2, temp)

    implicit none

    real(kind=f), intent(in) :: wn1   !! lower wavenumber [cm^-1]
    real(kind=f), intent(in) :: wn2   !! upper wavenumber [cm^-1], >= wn1
    real(kind=f), intent(in) :: temp  !! temperature [K], > 0
    real(kind=f)             :: bbflux_wavenumber  !! [W/m^2/sr]

    real(kind=f) :: v1, v2, ans
    logical      :: small1, small2

    ! Equal edges: intensity per wavenumber.
    if (wn1 == wn2) then
      bbflux_wavenumber = C1 * wn1 * wn1 * wn1 &
                          / real(c_expm1(real(C2 * wn1 / temp, c_double)), kind=f)
      return
    end if

    v1 = C2 * wn1 / temp
    v2 = C2 * wn2 / temp

    small1 = (v1 <= VCUT)
    small2 = (v2 <= VCUT)

    if (small1 .and. small2) then
      ans = fraction_below(v2) - fraction_below(v1)
    else if (small1) then
      ! Total minus the tails below wn1 and above wn2.
      ans = (1._f - fraction_below(v1)) - fraction_above(v2)
    else
      ans = fraction_above(v1) - fraction_above(v2)
    end if

    bbflux_wavenumber = ans * SIGDPI * temp**4

    return
  end function bbflux_wavenumber


  !! Band-integrated Planck intensity for a whole column of temperatures.
  subroutine bbflux_wavenumber_col(wn1, wn2, temp, be)

    implicit none

    real(kind=f), intent(in)  :: wn1        !! lower wavenumber [cm^-1]
    real(kind=f), intent(in)  :: wn2        !! upper wavenumber [cm^-1]
    real(kind=f), intent(in)  :: temp(:)    !! temperatures [K]
    real(kind=f), intent(out) :: be(:)      !! intensity [W/m^2/sr]

    integer :: i

    do i = 1, size(temp)
      be(i) = bbflux_wavenumber(wn1, wn2, temp(i))
    end do

    return
  end subroutine bbflux_wavenumber_col

end module rad_planck
