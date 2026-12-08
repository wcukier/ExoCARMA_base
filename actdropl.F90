! LLM-GENERATED — UNVERIFIED (tier: physics)
! Remove this banner only after completing the checks in Assistant/POLICY.md §2.
! Include shortname defintions, so that the F77 code does not have to be modified to
! reference the CARMA structure.
#include "carma_globaer.h"

!! This routine evaluates particle loss rates due to nucleation <rnuclg>:
!! droplet activation only.
!!  
!! The loss rates for all particle elements in a particle group are equal.
!!
!! To avoid nucleation into an evaporating bin, this subroutine must
!! be called after growp, which evaluates evaporation loss rates <evaplg>.
!!
!! @author Andy Ackerman
!! @version Dec-1995
!subroutine actdropl(carma, cstate, iz, rc)
subroutine actdropl(carma, cstate, iz, rc, maxrate)           !PETER

  ! types
  use carma_precision_mod
  use carma_enums_mod
  use carma_constants_mod
  use carma_planet_mod
  use carma_condensate_mod
  use carma_types_mod
  use carmastate_mod
  use carma_mod
  use sulfate_utils

  implicit none

  type(carma_type), intent(in)         :: carma   !! the carma object
  type(carmastate_type), intent(inout) :: cstate  !! the carma state object
  integer, intent(in)                  :: iz      !! z index
  integer, intent(inout)               :: rc      !! return code, negative indicates failure
  real(kind=f), optional, intent(in)   :: maxrate !! PETER

  !  Local declarations
  integer                              :: igas    !! gas index
  integer                              :: igroup  !! group index
  integer                              :: ibin    !! bin index
  integer                              :: iepart  !! element for condensing group index
  integer                              :: inuc    !! nucleating element index
  integer                              :: ienucto !! index of target nucleation element
  integer                              :: ignucto !! index of target nucleation group
  integer                              :: inucto  !! index of target nucleation bin
  integer                              :: ccn_gas  !! gas that makes up seed
  integer                              :: jgas    !! candidate key reactant
  logical                              :: evapfrom_nucto !! .true. when target droplets are evaporating
  real(kind=f)      :: rho_cond   ! condensate mass density (g/cm3)
  real(kind=f)      :: molgerm      ! Zeldovich factor (for homogeneous nucleation) 
  real(kind=f)      :: gc_cgs
  real(kind=f)      :: surftens
  real(kind=f)      :: rvap
  real(kind=f)      :: agnuc
  real(kind=f)      :: deltafg
  real(kind=f)      :: surfcond
  real(kind=f)      :: fluxmol
  real(kind=f)      :: nukey
  real(kind=f)      :: nuj        ! stoichiometric factor of <jgas>
  real(kind=f)      :: zgeom      ! geometric factor of the heterogeneous Zeldovich factor
  real(kind=f)      :: rate_j     ! nucleation rate with <jgas> as the key reactant
  real(kind=f)      :: curvfact
  real(kind=f)      :: zv
  real(kind=f)      :: radratio
  real(kind=f)                   :: fo
  real(kind=f)                   :: phi
  real(kind=f)                   :: temp1
  real(kind=f)                   :: imucos
  real(kind=f)                   :: Wsl !adhesion, used to calculate contact angle! use early Berthelot relation (approximate as entirely polar or nonpolar)
  real(kind=f)                   :: interfacial !interfacial tension
  !real(kind=f), parameter        :: osfreq = 1.0e13_f
  !real(kind=f), parameter        :: dsrpnrgy = 0.18_f ! for water only! Units are eV
  !real(kind=f), parameter        :: osfreq = 3.0e12_f
  !real(kind=f), parameter        :: dsrpnrgy = 2._f ! for KCl on Ag! Units are eV
  real(kind=f)        :: osfreq

  ! This calculation is only necessary for temperatures greater
  ! than -40C.

  ! PETER: By passing temperature restrictions for H2SO4 calculations
  !  if( t(iz) .ge. (T0 - 40._f) ) then
  if( t(iz) .ge. 0._f ) then ! TODO: WC change these to guard clauses (if ... return)

    ! Loop over particle groups.
    do igroup = 1,NGROUP
    
      ! Bypass calculation if few particles are present
      if( pconmax(iz,igroup) .gt. FEW_PC )then
  
        iepart = ienconc( igroup )            ! particle number density element
  
        ! Calculate nucleation loss rates.  Do not allow nucleation into
        ! an evaporating bin.
        do inuc = 1,nnuc2elem(iepart)

          igas = inucgas(iepart,inuc2elem(inuc,iepart))                ! condensing gas
	        ! write(*,*) iz, inuc, iepart, inuc2elem(inuc,iepart), igas

	        if( igas .ne. 0 )then
          
            ienucto = inuc2elem(inuc,iepart)
            if( ienucto .ne. 0 )then
              ignucto = igelem( ienucto )
            else
              ignucto = 0
            endif

            ! Only compute nucleation rate for droplet activation
            if( (inucproc(iepart,ienucto) .eq. I_DROPACT) .or.  &
	            (inucproc(iepart,ienucto) .eq. I_HETGEN) ) then
      
              ! Loop over particle bins.  Loop from largest to smallest for 
              ! evaluation of index of smallest bin nucleated during time step <inucstep>.
              do ibin = NBIN, 1, -1
      
                if( ignucto .ne. 0 )then
                  inucto = inuc2bin(ibin,igroup,ignucto)
                else
                  inucto = 0
                endif
      
                ! Set <evapfrom_nucto> to .true. when target droplets are evaporating
                if( inucto .ne. 0 )then
                 evapfrom_nucto = evaplg(inucto,ignucto,iz) .gt. 0._f
                else
                 evapfrom_nucto = .false.
                endif

                if( (.not. evapfrom_nucto) .and. &
                    (pc(iz,ibin,iepart) .gt. SMALL_PC) )then

                  if( inucproc(iepart,ienucto) .eq. I_DROPACT ) then
		                if (supsatl(iz,ignucto) .gt. scrit(iz,ibin,igroup)) then
 		                  rnuclg(ibin,igroup,ignucto,iz) = 1.0e3_f
		                endif
                  else  
                    ! if (igas .eq. igash2o) then
                    !   rho_cond = RHO_W
                    if (igas .eq. igash2so4) then
                      rho_cond = sulfate_density(carma, wtpct(iz), t(iz), rc)
                    else
                      rho_cond = carma%f_group(ignucto)%f_rho_cond !WC
                    endif

	  
                    surftens = surfacetens(iz,ignucto)

                    ! Gao 2017 eqn 4, per key molecule
                    nukey = real(max(carma%f_stofact(ignucto, igas), 1), f)
	                  agnuc = max(0._f,akelvin(iz,ignucto)/(nukey*log(supsatl(iz,ignucto) + 1._f)))
	            
	                  ccn_gas = igrowgas(iepart)

  	                if (agnuc .eq. 0._f) then
                      rnuclg(ibin,igroup,ignucto,iz) = 0._f
                    else
	                 
	                    if (mucos(iepart,ienucto) .eq. 0._f) then
                        ! Set minimum contact angle to 0.1 degrees
                        imucos = min(surfacetens(iz,igroup)/surftens,0.9999984769_f)
                      else
                        imucos = mucos(iepart,ienucto)
                      endif

                      ! F - Gao 2017 Eqn A.3
                      deltafg = 4._f / 3._f * PI * surftens * agnuc**2 		! For user's choice condensate only 

	                    radratio = r(ibin,igroup)/agnuc
                      
                      ! Gao 2017 Eqn A.9
  	                  phi = sqrt(1._f - 2._f * imucos * radratio + radratio**2)
	                    fo = (radratio - imucos) / phi !Gao 2017 A.10
	                    temp1 = 2._f - 3._f*fo + fo**3

	                    if (log10(abs(temp1)) < -15._f) temp1 = 0._f

                      ! f - Gao 2017 Eqn A.7
	                    curvfact = 0.5_f *(1._f + ((1._f - &
	 	                    imucos*radratio)/phi)**3 + radratio**3 * &
		                    temp1 + 3._f * imucos * &
	                      radratio**2 * (fo - 1._f))

                      ! Geometric factor of the heterogeneous Zeldovich factor: H. Vehkamaki,
                      ! et al. 2007, Technical Note: The heterogeneous Zeldovich factor,
                      ! Atmos. Chem. Phys., 7, 309-313, 2007
                      zgeom = sqrt(4._f/(2._f + ((1._f - imucos*radratio) * &
	 	                    (2._f - 4._f*imucos*radratio - (imucos**2 - &
		                    3._f)*radratio**2)) / phi**3))

                      ! LLM-GENERATED — UNVERIFIED (tier: physics)
                      ! The barrier is the same for every key reactant; the kinetic
                      ! prefactor is not.  The rate is that of the reactant giving the
                      ! slowest nucleation, the rate-determining step (Gail & Sedlmayr
                      ! 2014, Sect. 12.1).
                      rnuclg(ibin,igroup,ignucto,iz) = -1._f

                      do jgas = 1, NGAS
                        if ((jgas /= igas) .and. (carma%f_stofact(ignucto, jgas) == 0)) cycle
                        nuj    = real(max(carma%f_stofact(ignucto, jgas), 1), f)
                        rvap   = RGAS / gwtmol_dif(jgas)
                        gc_cgs = max(gc(iz,jgas), 0._f) / (zmet(iz)*xmet(iz)*ymet(iz))

                        ! ν - Gao 2018 Eqn 11
                        osfreq = 1.6e11_f * sqrt(desorption(ignucto,jgas)*EV2ERG/BK/gwtmol_dif(jgas))

                        ! Φ - Gao 2017 A.4
                        fluxmol = gc_cgs * rvap * t(iz) / sqrt(2._f * PI * &
                          (gwtmol_dif(jgas) / AVG) * BK * t(iz))

                        ! c_surf - Gao 2017 A.11
                        surfcond = fluxmol / osfreq * exp(desorption(ignucto,jgas) * &
                          EV2ERG / (BK * t(iz)))

                        ! g (molecules of <jgas> in a particle with radius a_c)
                        molgerm = 4._f / 3._f * PI * rho_cond * agnuc**3 &
                          * nuj / gwtmol(ignucto) * AVG

                        ! Zeldovich factor
                        zv = sqrt(deltafg &
                          / (3._f * PI * BK * t(iz) * molgerm**2)) * zgeom

                        ! Gao 2017 A.6
                        rate_j = (4._f * PI**2 * r(ibin,igroup)**2 * &
                          agnuc**2 * fluxmol * surfcond * &
                          zv * exp( -1._f * deltafg * &
                          curvfact / (BK * t(iz))))

                        if ((rnuclg(ibin,igroup,ignucto,iz) < 0._f) .or. &
                            (rate_j < rnuclg(ibin,igroup,ignucto,iz))) then
                          rnuclg(ibin,igroup,ignucto,iz) = rate_j
                        end if
                      end do

                      !DPOW Check --> change units of rnuclg to CARMA units if not in I_CART, possibly need to divide instead of multiply

                      rnuclg(ibin,igroup,ignucto,iz) = rnuclg(ibin,igroup,ignucto,iz)
                      !write(*,*) "iz, igas, igroup, ibin, dtime, ignucto, rnuclg, agnuc, fluxmol, surfcond, zv, deltafg, molgerm, curvfact, imucos, radratio, phi, fo, temp1"
                      !write(*,*) iz, igas, igroup, ibin, dtime, ignucto, rnuclg(ibin,igroup,ignucto), agnuc, fluxmol, surfcond, zv, deltafg, molgerm, curvfact, imucos, radratio, phi, fo, temp1


                    endif
		              endif
                endif
              enddo   ! ibin = 1,NBIN
            endif    ! inucproc(iepart,ienucto) .eq. I_DROPACT
          endif     ! inuc = 1,nnuc2elem(iepart)
        enddo      ! (igas = inucgas(igroup)) .ne. 0 
      endif       ! pconmax(iz,igroup) .gt. FEW_PC
    enddo        ! igroup = 1,NGROUP
  endif         ! t(iz) .ge. T0-40.

  ! Return to caller with particle loss rates due to nucleation evaluated.
  return
end
