! LLM-GENERATED — UNVERIFIED (tier: physics)
! Remove this banner only after completing the checks in Assistant/POLICY.md §2.
! Include shortname defintions, so that the F77 code does not have to be modified to
! reference the CARMA structure.
#include "carma_globaer.h"

!! Fast microphysics for one layer and substep with the gas depletion solved
!! implicitly (backward Euler in the gas).  Without do_implicit_gas this is a
!! single explicit microfast pass.
!!
!! Finds the gas g* for which the rates evaluated at g* return g* at the end of
!! the substep, so every process sees the same end-of-substep gas and no
!! reservoir is overdrawn.  The final gas is always the start-of-substep gas less
!! the condensate formed, so mass is conserved whatever g* is; convergence only
!! sets how consistent the rates are with that final gas.
!!
!! The explicit pass is kept when no gas changes by more than implicit_trigger.
!! If the iteration does not converge a retry is requested; on the last allowed
!! retry the best iterate is accepted.  Temperatures and latent heating stay
!! explicit: each pass starts from the start-of-substep temperature.
subroutine microfast_implicit(carma, cstate, iz, rc, maxrate, dtime_in, nretries_in, dt_suggest)

  ! types
  use carma_precision_mod
  use carma_enums_mod
  use carma_constants_mod
  use carma_planet_mod
  use carma_condensate_mod
  use carma_types_mod
  use carmastate_mod
  use carma_mod

  implicit none

  type(carma_type), intent(inout)      :: carma       !! the carma object
  type(carmastate_type), intent(inout) :: cstate      !! the carma state object
  integer, intent(in)                  :: iz          !! z index
  integer, intent(inout)               :: rc          !! return code, negative indicates failure
  real(kind=f), intent(in)             :: maxrate     !! PETER
  real(kind=f), intent(in)             :: dtime_in    !! thread-local dtime for this substep
  real(kind=f), intent(in)             :: nretries_in !! thread-local retry count
  real(kind=f), intent(inout)          :: dt_suggest  !! substep size the failing rates could tolerate [s]

  ! Local declarations
  integer, parameter        :: MAXBT    = 8          ! backtracking halvings per Newton step
  real(kind=f), parameter   :: FD_STEP  = 1.e-5_f    ! finite-difference step in ln(g)
  real(kind=f), parameter   :: MAX_DLN  = 2._f       ! largest change of ln(g) per Newton step
  real(kind=f), parameter   :: ACT_FRAC = 1.e-3_f    ! a gas joins the solve when it changes by more than
                                                     ! ACT_FRAC*implicit_trigger in the explicit pass
  real(kind=f), parameter   :: ATOL_FRAC = 1.e-12_f  ! absolute tolerance, as a fraction of the starting gas

  real(kind=f)              :: pc0(NBIN,NELEM)       ! start-of-substep state of this layer
  real(kind=f)              :: pcnucl0(NBIN,NELEM)
  real(kind=f)              :: gc0(NGAS)
  real(kind=f)              :: t_save
  real(kind=f)              :: rlheat0
  real(kind=f)              :: partheat0

  integer                   :: iactive(NGAS)         ! gases solved for
  integer                   :: nactive
  integer                   :: igas
  integer                   :: i, j, k, iter, ibacktrack, ipiv
  integer                   :: npass                 ! microfast passes spent on this substep
  integer                   :: method                ! 0 = Newton, 1 = bracketed fallback,
                                                     ! 2 = bracketed, at a switch point
  logical                   :: at_switch             ! the bracketed solve stopped on a jump in the residual
  integer                   :: rc_pass
  logical                   :: converged
  logical                   :: accepted
  real(kind=f)              :: log_gas(NGAS)         ! ln of the trial gas
  real(kind=f)              :: res(NGAS)             ! residual (g_new - g*) / gc0
  real(kind=f)              :: log_gas_try(NGAS)
  real(kind=f)              :: res_try(NGAS)
  real(kind=f)              :: log_gas_best(NGAS)
  real(kind=f)              :: res_sq_best
  real(kind=f)              :: gc_out(NGAS)
  real(kind=f)              :: jac(NGAS,NGAS)
  real(kind=f)              :: d_log_gas(NGAS)
  real(kind=f)              :: res_sq, res_sq_try, lambda, d_log_gas_max, piv, tmp
  real(kind=f)              :: dt_explicit
  real(kind=f)              :: gstar(NGAS)
  integer                   :: isolve                ! Newton solves this substep (a key swap forces a second)
  integer                   :: iexpand               ! passes over the active set (a gas left out may join)
  logical                   :: added
  logical                   :: swapped
  real(kind=f), parameter   :: KEY_HYST = 0.1_f      ! a reactant takes over as key only once its supply is
                                                     ! this fraction below the current key's
  integer, parameter        :: MAXSWEEP = 10         ! sweeps over the solved gases in the bracketed fallback
  integer, parameter        :: MAXBRK   = 60         ! bracket-shrinking steps per gas in the bracketed
                                                     ! fallback
  integer, parameter        :: NILLIN   = 10         ! Illinois steps before the bracketed fallback bisects
  integer, parameter        :: MAXEXPND = 40         ! doublings when searching upward for a bracket
  real(kind=f), parameter   :: LO_FRAC  = 1.e-30_f   ! lower bracket end, as a fraction of the starting gas

  ! Snapshot everything a microfast pass changes for this layer, so that each
  ! pass starts from the start-of-substep state.
  pc0(:,:)     = pc(iz,:,:)
  pcnucl0(:,:) = pc_nucl(iz,:,:)
  gc0(:)       = gc(iz,:)
  t_save       = t(iz)
  rlheat0      = rlheat(iz)
  partheat0    = partheat(iz)

  ! Key reactants are chosen from the start-of-substep gas and held fixed while
  ! the rates are iterated, since a key change is a discontinuity in the rates.
  call select_keys(gc0, swapped)

  if (.not. do_implicit_gas) then
    call microfast(carma, cstate, iz, rc, maxrate, dtime_in, nretries_in, dt_suggest, gc0, I_GASCHECK_CLAMP)
    return
  end if

  ! Explicit pass: rates at the start-of-substep gas.  Kept if no gas moves far.
  rc_pass     = RC_OK
  dt_explicit = dt_suggest
  call microfast(carma, cstate, iz, rc_pass, maxrate, dtime_in, nretries_in, dt_explicit, gc0, I_GASCHECK_RETRY)

  if (rc_pass < RC_OK) then
    rc = rc_pass
    return
  end if

  npass = 1

  gc_out(:) = gc(iz,:)

  if (rc_pass == RC_OK) then
    if (all(abs(gc_out(:) - gc0(:)) <= implicit_trigger * gc0(:))) then
      dt_suggest = dt_explicit
      return
    end if
  end if

  ! Gases the explicit pass moved appreciably are solved for; the others keep the
  ! start-of-substep value for their rates.
  nactive = 0

  do igas = 1, NGAS
    if (gc0(igas) <= 0._f) cycle

    if ((gc_out(igas) < 0._f) .or. &
        (abs(gc_out(igas) - gc0(igas)) > ACT_FRAC * implicit_trigger * gc0(igas))) then
      nactive = nactive + 1
      iactive(nactive) = igas
    end if
  end do

  ! Newton iteration in ln(g*) from the start-of-substep gas, whose residual the
  ! explicit pass already gives.  If the converged gas changes a condensate's key
  ! reactant, the solve is repeated once with the new keys.  A gas outside the
  ! solve that the converged state moves appreciably joins it, and the solve is
  ! repeated from the converged gas.
  do i = 1, nactive
    log_gas(i) = log(gc0(iactive(i)))
  end do

  do iexpand = 1, NGAS
    do isolve = 1, 2
      if ((isolve == 1) .and. (iexpand == 1)) then
        do i = 1, nactive
          res(i) = (gc_out(iactive(i)) - gc0(iactive(i))) / gc0(iactive(i))
        end do
      else
        call residual(log_gas, res, rc_pass)

        if (rc_pass < RC_OK) then
          rc = rc_pass
          return
        end if

        gc_out(:) = gc(iz,:)
      end if

      res_sq          = sum(res(1:nactive)**2)
      log_gas_best(:) = log_gas(:)
      res_sq_best     = res_sq
      converged       = is_converged(log_gas, gc_out)

      iter = 0

      do while ((.not. converged) .and. (iter < implicit_maxit))
        iter = iter + 1

        ! Finite-difference Jacobian of the residual with respect to ln(g*).
        do j = 1, nactive
          log_gas_try(1:nactive) = log_gas(1:nactive)
          log_gas_try(j)         = log_gas(j) + FD_STEP
          call residual(log_gas_try, res_try, rc_pass)

          if (rc_pass < RC_OK) then
            rc = rc_pass
            return
          end if

          jac(1:nactive, j) = (res_try(1:nactive) - res(1:nactive)) / FD_STEP
        end do

        ! Solve jac * d_log_gas = -res by Gaussian elimination with partial pivoting.
        d_log_gas(1:nactive) = -res(1:nactive)

        do k = 1, nactive
          ipiv = k

          do i = k+1, nactive
            if (abs(jac(i,k)) > abs(jac(ipiv,k))) ipiv = i
          end do

          if (jac(ipiv,k) == 0._f) exit

          if (ipiv /= k) then
            do j = 1, nactive
              tmp         = jac(k,j)
              jac(k,j)    = jac(ipiv,j)
              jac(ipiv,j) = tmp
            end do

            tmp             = d_log_gas(k)
            d_log_gas(k)    = d_log_gas(ipiv)
            d_log_gas(ipiv) = tmp
          end if

          do i = k+1, nactive
            piv = jac(i,k) / jac(k,k)
            jac(i,k:nactive) = jac(i,k:nactive) - piv * jac(k,k:nactive)
            d_log_gas(i) = d_log_gas(i) - piv * d_log_gas(k)
          end do
        end do

        if (any(jac(1:nactive,1:nactive) /= jac(1:nactive,1:nactive))) exit

        do k = nactive, 1, -1
          if (jac(k,k) == 0._f) exit
          d_log_gas(k) = (d_log_gas(k) - sum(jac(k,k+1:nactive) * d_log_gas(k+1:nactive))) / jac(k,k)
        end do

        if (k > 0) exit

        ! Bound the step in ln(g), then backtrack until the residual norm drops.
        d_log_gas_max = maxval(abs(d_log_gas(1:nactive)))
        if (d_log_gas_max > MAX_DLN) d_log_gas(1:nactive) = d_log_gas(1:nactive) * (MAX_DLN / d_log_gas_max)

        lambda   = 1._f
        accepted = .false.

        do ibacktrack = 0, MAXBT
          log_gas_try(1:nactive) = log_gas(1:nactive) + lambda * d_log_gas(1:nactive)
          call residual(log_gas_try, res_try, rc_pass)

          if (rc_pass < RC_OK) then
            rc = rc_pass
            return
          end if

          res_sq_try = sum(res_try(1:nactive)**2)

          if (res_sq_try < (1._f - 1.e-4_f * lambda) * res_sq) then
            accepted = .true.
            exit
          end if

          lambda = 0.5_f * lambda
        end do

        if (.not. accepted) exit

        log_gas(1:nactive) = log_gas_try(1:nactive)
        res(1:nactive)     = res_try(1:nactive)
        res_sq             = res_sq_try
        gc_out(:)          = gc(iz,:)

        if (res_sq < res_sq_best) then
          log_gas_best(1:nactive) = log_gas(1:nactive)
          res_sq_best             = res_sq
        end if

        converged = is_converged(log_gas, gc_out)
      end do

      ! Newton needs a residual smooth enough for its slope to point at the root;
      ! near an exhausted reservoir it is not (nucleation switching on and off,
      ! bins evaporating away), and the line search stalls.  The bracketed solve
      ! needs only the sign change of the residual.
      method = 0

      if (.not. converged) then
        call bracket_solve(converged, at_switch)
        if (rc < RC_OK) return
        if (converged) method = merge(2, 1, at_switch)
      end if

      if (.not. (converged .and. isolve == 1)) exit

      gstar(:) = gc0(:)

      do i = 1, nactive
        gstar(iactive(i)) = exp(log_gas(i))
      end do

      call select_keys(gstar, swapped)
      if (.not. swapped) exit
    end do   ! isolve

    if (.not. converged) exit

    added = .false.

    do igas = 1, NGAS
      if (gc0(igas) <= 0._f) cycle
      if (any(iactive(1:nactive) == igas)) cycle

      if ((gc_out(igas) < 0._f) .or. &
          (abs(gc_out(igas) - gc0(igas)) > ACT_FRAC * implicit_trigger * gc0(igas))) then
        nactive          = nactive + 1
        iactive(nactive) = igas
        log_gas(nactive) = log(gc0(igas))
        added            = .true.
      end if
    end do

    if (.not. added) exit
  end do   ! iexpand

  ! Diagnostic: layer, number of solved gases, Newton iterations, passes,
  ! converged flag, best residual, method and the solved gases.
  if (do_printdiag) write(lundiag,'(a,i4,2i3,i5,i2,es13.4e3,i2,*(i3))') 'I', iz, nactive, iter, npass, &
    merge(1, 0, converged), res_sq_best, method, (iactive(i), i = 1, nactive)

  ! Not converged: ask for a shorter substep while retries remain; on the last
  ! one, accept the best iterate (still mass conserving).
  if (.not. converged) then
    if (nretries_in < maxretries) then
      call restore()
      dt_suggest = min(dt_suggest, 0.5_f * dtime_in)
      rc = RC_WARNING_RETRY
      return
    end if

    log_gas(1:nactive) = log_gas_best(1:nactive)
  end if

  ! Final pass at g*, with the usual positivity and threshold checks.
  call restore()

  do i = 1, nactive
    gc(iz,iactive(i)) = exp(log_gas(i))
  end do

  call microfast(carma, cstate, iz, rc, maxrate, dtime_in, nretries_in, dt_suggest, gc0, I_GASCHECK_CLAMP)

  return

contains

  !! Bracketed fallback: each solved gas in turn is found in ln(g) with the
  !! others held, sweeping until the joint fixed point converges; Illinois
  !! (safeguarded regula falsi) steps, then bisection.  For a single gas a
  !! bracket exists: with no gas the residual is positive, with ample gas
  !! negative.  A process that switches on at some abundance makes the residual
  !! jump across zero; the bracket then closes on the switch point and its lower
  !! end is accepted once narrower than implicit_rtol.  ok = .false. when no
  !! bracket is found.
  subroutine bracket_solve(ok, jumped_any)
    logical, intent(out) :: ok
    logical, intent(out) :: jumped_any
    integer              :: isweep, k, idouble, ishrink, last_moved
    real(kind=f)         :: log_lo, log_hi, log_mid, res_lo, res_hi, res_mid, gc_mid
    real(kind=f)         :: res_lo_true, res_hi_true
    real(kind=f)         :: log_tmp(NGAS), res_tmp(NGAS)
    logical              :: gas_ok
    logical              :: jumped(NGAS)

    ok = .false.
    jumped_any = .false.

    do isweep = 1, MAXSWEEP
      jumped(:) = .false.

      do k = 1, nactive
        log_tmp(1:nactive) = log_gas(1:nactive)
        call residual(log_tmp, res_tmp, rc_pass)

        if (rc_pass < RC_OK) then
          rc = rc_pass
          return
        end if

        if (res_tmp(k) == 0._f) cycle

        ! Bracket the root of this gas's residual: positive at log_lo, negative
        ! at log_hi.
        if (res_tmp(k) < 0._f) then
          log_hi = log_tmp(k)
          res_hi = res_tmp(k)
          log_lo = log(LO_FRAC * gc0(iactive(k)))
          log_tmp(k) = log_lo
          call residual(log_tmp, res_tmp, rc_pass)

          if (rc_pass < RC_OK) then
            rc = rc_pass
            return
          end if

          res_lo = res_tmp(k)
          if (res_lo <= 0._f) return
        else
          log_lo = log_tmp(k)
          res_lo = res_tmp(k)
          log_hi = log_lo
          res_hi = res_lo

          do idouble = 1, MAXEXPND
            log_hi = log_hi + log(2._f)
            log_tmp(k) = log_hi
            call residual(log_tmp, res_tmp, rc_pass)

            if (rc_pass < RC_OK) then
              rc = rc_pass
              return
            end if

            res_hi = res_tmp(k)
            if (res_hi < 0._f) exit
            log_lo = log_hi
            res_lo = res_hi
          end do

          if (res_hi >= 0._f) return
        end if

        res_lo_true = res_lo
        res_hi_true = res_hi

        ! Illinois iteration (regula falsi, halving the retained end's residual
        ! whenever the same end is kept twice), then bisection, which halves
        ! the bracket every step even across a jump.
        last_moved = 0
        gas_ok     = .false.

        do ishrink = 1, MAXBRK
          if (abs(log_hi - log_lo) <= implicit_rtol) then
            ! Closed on a jump: take the lower end, whose residual is positive,
            ! so the end-of-step gas exceeds the trial gas and stays positive.
            if (do_printdiag) write(lundiag,'(a,i4,i3,4es13.4e3)') 'J', iz, iactive(k), &
              exp(log_lo), exp(log_hi), res_lo_true, res_hi_true
            log_mid    = log_lo
            gas_ok     = .true.
            jumped(k)  = .true.
            jumped_any = .true.
            exit
          end if

          if (ishrink <= NILLIN) then
            log_mid = (log_lo * res_hi - log_hi * res_lo) / (res_hi - res_lo)
          else
            log_mid = 0.5_f * (log_lo + log_hi)
          end if

          log_tmp(k) = log_mid
          call residual(log_tmp, res_tmp, rc_pass)

          if (rc_pass < RC_OK) then
            rc = rc_pass
            return
          end if

          res_mid = res_tmp(k)
          gc_mid  = exp(log_mid)

          if (abs(res_mid) * gc0(iactive(k)) <= implicit_rtol * gc_mid + ATOL_FRAC * gc0(iactive(k))) then
            gas_ok = .true.
            exit
          end if

          ! res_lo_true and res_hi_true keep the true residuals at the bracket
          ! ends; res_lo and res_hi carry the Illinois down-weighting.
          if (res_mid > 0._f) then
            log_lo      = log_mid
            res_lo      = res_mid
            res_lo_true = res_mid
            if (last_moved == 1) res_hi = 0.5_f * res_hi
            last_moved = 1
          else
            log_hi      = log_mid
            res_hi      = res_mid
            res_hi_true = res_mid
            if (last_moved == -1) res_lo = 0.5_f * res_lo
            last_moved = -1
          end if
        end do

        if (.not. gas_ok) return
        log_gas(k) = log_mid
      end do

      ! Joint check at the updated gases.
      call residual(log_gas, res, rc_pass)

      if (rc_pass < RC_OK) then
        rc = rc_pass
        return
      end if

      gc_out(:) = gc(iz,:)
      res_sq = sum(res(1:nactive)**2)

      if (res_sq < res_sq_best) then
        log_gas_best(1:nactive) = log_gas(1:nactive)
        res_sq_best             = res_sq
      end if

      if (converged_or_switched(log_gas, gc_out, jumped)) then
        ok = .true.
        return
      end if

      if (nactive == 1) return
    end do
  end subroutine bracket_solve

  !! As is_converged, but a gas whose bracket closed on a switch point counts
  !! as converged while its end-of-substep gas is not below its trial gas: the
  !! other gases may have moved since its bracket closed, and a negative
  !! residual there would drive it below zero.
  logical function converged_or_switched(log_gas_in, gc_out_in, jumped_in)
    real(kind=f), intent(in) :: log_gas_in(NGAS)
    real(kind=f), intent(in) :: gc_out_in(NGAS)
    logical, intent(in)      :: jumped_in(NGAS)
    integer                  :: k
    real(kind=f)             :: gc_trial, tol

    converged_or_switched = .true.

    do k = 1, nactive
      gc_trial = exp(log_gas_in(k))
      tol      = implicit_rtol * gc_trial + ATOL_FRAC * gc0(iactive(k))

      if (jumped_in(k)) then
        if (gc_out_in(iactive(k)) < gc_trial - tol) then
          converged_or_switched = .false.
          return
        end if
      else if (abs(gc_out_in(iactive(k)) - gc_trial) > tol) then
        converged_or_switched = .false.
        return
      end if
    end do
  end function converged_or_switched

  !! Make each multi-reactant condensate's key the reactant with the smallest
  !! impingement supply per formula unit, n_j v_th,j / nu_j (proportional to
  !! gc_j / M_j**1.5 / nu_j at a common temperature), switching only when the
  !! newcomer undercuts the current key by KEY_HYST.
  subroutine select_keys(gc_eval, changed)
    real(kind=f), intent(in) :: gc_eval(NGAS)
    logical, intent(out)     :: changed
    integer                  :: ig, jg, igrow, ikey_cur, ikey_best
    real(kind=f)             :: supply_cur, supply_best, supply_j

    changed = .false.

    do ig = 1, NGROUP
      igrow = igrowgas(ienconc(ig))
      if (igrow == 0) cycle
      if (count(carma%f_stofact(ig, :) /= 0) < 2) cycle
      ikey_cur    = ikey(iz,ig)
      supply_cur  = supply(ig, ikey_cur, gc_eval)
      ikey_best   = ikey_cur
      supply_best = supply_cur

      do jg = 1, NGAS
        if (carma%f_stofact(ig, jg) == 0) cycle
        supply_j = supply(ig, jg, gc_eval)

        if (supply_j < supply_best) then
          ikey_best   = jg
          supply_best = supply_j
        end if
      end do

      if ((ikey_best /= ikey_cur) .and. (supply_best < (1._f - KEY_HYST) * supply_cur)) then
        if (do_printdiag) write(lundiag,'(a,4i4)') 'K', iz, ig, ikey_cur, ikey_best
        ikey(iz,ig) = ikey_best
        changed = .true.
      end if
    end do
  end subroutine select_keys

  !! Impingement supply of reactant jg per formula unit of condensate ig.
  real(kind=f) function supply(ig, jg, gc_eval)
    integer, intent(in)      :: ig, jg
    real(kind=f), intent(in) :: gc_eval(NGAS)

    supply = max(gc_eval(jg), 0._f) / (gwtmol_dif(jg) * sqrt(gwtmol_dif(jg))) &
             / real(carma%f_stofact(ig, jg), f)
  end function supply

  !! Restore the start-of-substep state of the layer.
  subroutine restore()
    pc(iz,:,:)      = pc0(:,:)
    pc_nucl(iz,:,:) = pcnucl0(:,:)
    gc(iz,:)        = gc0(:)
    t(iz)           = t_save
    rlheat(iz)      = rlheat0
    partheat(iz)    = partheat0
  end subroutine restore

  !! Residual (g_new - g*) / gc0 of a pass whose rates see the trial gas exp(log_gas_in).
  subroutine residual(log_gas_in, res_out, rc_out)
    real(kind=f), intent(in)  :: log_gas_in(NGAS)
    real(kind=f), intent(out) :: res_out(NGAS)
    integer, intent(out)      :: rc_out
    integer                   :: k
    real(kind=f)              :: dt_unused

    call restore()

    do k = 1, nactive
      gc(iz,iactive(k)) = exp(log_gas_in(k))
    end do

    rc_out    = RC_OK
    dt_unused = huge(1._f)
    call microfast(carma, cstate, iz, rc_out, maxrate, dtime_in, nretries_in, dt_unused, gc0, I_GASCHECK_NONE)
    npass = npass + 1
    if (rc_out >= RC_OK) rc_out = RC_OK

    do k = 1, nactive
      res_out(k) = (gc(iz,iactive(k)) - exp(log_gas_in(k))) / gc0(iactive(k))
    end do
  end subroutine residual

  !! The trial gas reproduces itself to within implicit_rtol (relative) or
  !! ATOL_FRAC of the starting gas (absolute) for every solved gas.
  logical function is_converged(log_gas_in, gc_out_in)
    real(kind=f), intent(in) :: log_gas_in(NGAS)
    real(kind=f), intent(in) :: gc_out_in(NGAS)
    integer                  :: k
    real(kind=f)             :: gc_trial

    is_converged = .true.

    do k = 1, nactive
      gc_trial = exp(log_gas_in(k))

      if (abs(gc_out_in(iactive(k)) - gc_trial) > implicit_rtol * gc_trial + ATOL_FRAC * gc0(iactive(k))) then
        is_converged = .false.
        return
      end if
    end do
  end function is_converged

end subroutine microfast_implicit
