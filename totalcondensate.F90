! LLM-GENERATED — UNVERIFIED (tier: physics)
! Remove this banner only after completing the checks in Assistant/POLICY.md §2.
! Include shortname defintions, so that the F77 code does not have to be modified to
! reference the CARMA structure.
#include "carma_globaer.h"

!! This routine calculates the total amount of condensate associated with
!! each gas, in units of the gas mass consumed to form it, and the total
!! latent heat content of the condensate.
!!
!! @author Chuck Bardeen
!! @version Nov-2009
subroutine totalcondensate(carma, cstate, iz, total_ice, total_liquid, total_rlheat, rc)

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

  type(carma_type), intent(in)         :: carma   !! the carma object
  type(carmastate_type), intent(inout) :: cstate  !! the carma state object
  integer, intent(in)                  :: iz      !! z index
  real(kind=f), intent(out)            :: total_ice(NGAS)      !! total ice [g gas equivalent / x/y/z]
  real(kind=f), intent(out)            :: total_liquid(NGAS)   !! total liquid [g gas equivalent / x/y/z]
  real(kind=f), intent(out)            :: total_rlheat         !! total latent heat of the condensate [erg / x/y/z]
  integer, intent(inout)               :: rc      !! return code, negative indicates failure

  ! Local declarations
  integer                              :: igroup  ! group index
  integer                              :: icore   ! core index
  integer                              :: igas    ! gas index
  integer                              :: igascore    ! gas index of volatile core
  integer                              :: ibin    ! bin index
  integer                              :: ielem   ! element index
  integer                              :: i
  integer                              :: jgas    ! depleted gas index
  integer                              :: igroupcore  ! group of the volatile core
  real(kind=f)                         :: coremass
  real(kind=f)                         :: volatilemass
  real(kind=f)                         :: sto_j        ! g of gas jgas per g condensate
  real(kind=f)                         :: rlh          ! latent heat of the condensate [erg/mol]


  ! Initialize local variables for keeping track of gas changes due
  ! to nucleation and growth in each particle group.
  total_ice(:)    = 0._f
  total_liquid(:) = 0._f
  total_rlheat    = 0._f

  ! Iterate over each particle type and total up that ones that interact
  ! with the gases.
  !
  ! This code assumes that all changes in condensate are associated with
  ! growth in a particular gas. This doesn't handle all possible changes
  ! associated with nucleation, if the group do not also participate in
  ! growth.
  do igroup = 1,NGROUP

    ielem = ienconc(igroup)     ! element of particle number concentration

    igas = igrowgas(ielem)      ! condensing gas

    igascore = 0
    icore = 0

    if ((itype(ielem) == I_VOLATILE) .and. (igas /= 0)) then

      do ibin = 1, NBIN
   
        ! If this group has core masses, then determine the involatile component.
        coremass = 0._f
      
        do i = 1, ncore(igroup)
          icore = icorelem(i, igroup)
          coremass = coremass + pc(iz, ibin, icore)
        end do

	! Assume ncore = 1 or 0 always
	if (icore > 0) then
	  if ( itype(ievp2elem(icore)) == I_VOLATILE ) then
	    igascore   = igrowgas(ievp2elem(icore))
	    igroupcore = igelem(ievp2elem(icore))
	  endif
	endif
        
        volatilemass = (pc(iz, ibin, ielem) * rmass(ibin, igroup)) - coremass
        
        ! There seem to be times when the coremass becomes larger than the total
        ! mass. This shouldn't happen, but check for it here.
        !
        ! NOTE: This can be caused by advection in the parent model or sedimentation
        ! in this model.
        if (volatilemass > 0._f) then
          ! Charge every gas the group depletes; the latent heat is per mole
          ! of condensate.
          do jgas = 1, NGAS
            if (carma%f_stofact(igroup, jgas) == 0) cycle
            sto_j = gwtmol_dif(jgas) / gwtmol(igroup) * carma%f_stofact(igroup, jgas)

            if (is_grp_ice(igroup)) then
              total_ice(jgas) = total_ice(jgas) + volatilemass * sto_j
            else
              total_liquid(jgas) = total_liquid(jgas) + volatilemass * sto_j
            end if
          end do

          rlh = rlhe(iz,igroup)
          if (is_grp_ice(igroup)) rlh = rlh + rlhm(iz,igroup)
          total_rlheat = total_rlheat + volatilemass / gwtmol(igroup) * rlh
        end if

        ! The same for the mass of a volatile core, charged to the core's group.
        if (igascore > 0) then
          do jgas = 1, NGAS
            if (carma%f_stofact(igroupcore, jgas) == 0) cycle
            sto_j = gwtmol_dif(jgas) / gwtmol(igroupcore) * carma%f_stofact(igroupcore, jgas)

            if (is_grp_ice(igroupcore)) then
              total_ice(jgas) = total_ice(jgas) + coremass * sto_j
            else
              total_liquid(jgas) = total_liquid(jgas) + coremass * sto_j
            end if
          end do

          rlh = rlhe(iz,igroupcore)
          if (is_grp_ice(igroupcore)) rlh = rlh + rlhm(iz,igroupcore)
          total_rlheat = total_rlheat + coremass / gwtmol(igroupcore) * rlh
        end if
      end do
    end if
  end do

  return
end
