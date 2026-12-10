!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : a d i f a _ m o d
!
!  Purpose : compute advective and diffusive fluxes of energy, 
!            water and dust
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! Copyright (C) 2017-2022 Potsdam Institute for Climate Impact Research,
!                         Andrey Ganopolski and Matteo Willeit
!
! This file is part of CLIMBER-X.
!
! CLIMBER-X is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
! CLIMBER-X is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
! You should have received a copy of the GNU General Public License
! along with CLIMBER-X.  If not, see <http://www.gnu.org/licenses/>.
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
module adifa_mod

  use atm_params, only : wp
  use atm_params, only : diff_stab, c_diff_slope, diff_slope_max
  use atm_params, only : cp, Rd
  use atm_params, only : tstep
  use atm_params, only : l_dust, i_adv
  use atm_params, only : l_write_timer
  use atm_grid, only : im, imc, jm, jmc, km, kdif_top
  use atm_grid, only : dplt, dplx, dply, dplx_dif, dply_dif, dplx_dif0, dy, dxt, dxu, sqr
  use atm_grid, only : pl, z3l
  use adv_fct_mod, only : fct_level, fct_diag_add
  !$ use omp_lib

  implicit none

  private
  public :: adifa

  ! flux corrected transport (i_adv=2) work space, allocated on first use.
  ! rx/ry are the antidiffusive limiter ratios on the u- and v-faces; the CO2
  ! ones carry a single level because cam is uniform over the column.
  real(wp), allocatable, dimension(:,:,:) :: rx_dse, rx_wtr, rx_dst, rx_co2
  real(wp), allocatable, dimension(:,:,:) :: ry_dse, ry_wtr, ry_dst, ry_co2
  real(wp), allocatable, dimension(:,:,:) :: fmx_col, fmy_col, dm_col, cam_col

contains
    
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  a d i f a
  !   Purpose    :  compute advective and diffusive fluxes of energy, 
  !              :  water and dust
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine adifa(fax, fay, fax_psi, fay_psi, fax_psi_topo, fay_psi_topo, &
    tp, t3, q3, d3, cam, diffx, diffy, diffx_wtr, diffy_wtr, &
    convdse, convwtr_adv, convdst, convco2, faxdse, faxwtr, faxdst, faxco2, faydse, faywtr, faydst, fayco2, &
    fdxdse, fdxwtr, fdxdst, fdxco2, fdydse, fdywtr, fdydst, fdyco2, &
    convdse_psi, convdse_psi_topo)

    implicit none

    real(wp), intent(in   ) :: fax(:,:,:)
    real(wp), intent(in   ) :: fay(:,:,:)
    ! the column mass correction, split into its grad(psi) and grad(psi_topo) parts
    real(wp), intent(in   ) :: fax_psi(:,:,:)
    real(wp), intent(in   ) :: fay_psi(:,:,:)
    real(wp), intent(in   ) :: fax_psi_topo(:,:,:)
    real(wp), intent(in   ) :: fay_psi_topo(:,:,:)
    real(wp), intent(in   ) :: tp(:,:,:)
    real(wp), intent(in   ) :: t3(:,:,:)   ! layer temperature, for the isentropic slope of the sloping-mixing term
    real(wp), intent(in   ) :: q3(:,:,:)
    real(wp), intent(in   ) :: d3(:,:,:)
    real(wp), intent(in   ) :: cam(:,:)
    real(wp), intent(in   ) :: diffx(:,:)
    real(wp), intent(in   ) :: diffy(:,:)
    real(wp), intent(in   ) :: diffx_wtr(:,:)   ! water vapour, dust and CO2
    real(wp), intent(in   ) :: diffy_wtr(:,:)
    
    real(wp), intent(inout) :: convdse(:,:)
    real(wp), intent(inout) :: convwtr_adv(:,:)   ! advective moisture convergence
    real(wp), intent(inout) :: convdst(:,:)
    real(wp), intent(inout) :: convco2(:,:)

    real(wp), intent(out  ) :: faxdse(:,:)
    real(wp), intent(out  ) :: faxwtr(:,:)
    real(wp), intent(out  ) :: faxdst(:,:)
    real(wp), intent(out  ) :: faxco2(:,:)
    real(wp), intent(out  ) :: faydse(:,:)
    real(wp), intent(out  ) :: faywtr(:,:)
    real(wp), intent(out  ) :: faydst(:,:)
    real(wp), intent(out  ) :: fayco2(:,:)
    real(wp), intent(out  ) :: fdxdse(:,:)
    real(wp), intent(out  ) :: fdxwtr(:,:)
    real(wp), intent(out  ) :: fdxdst(:,:)
    real(wp), intent(out  ) :: fdxco2(:,:)
    real(wp), intent(out  ) :: fdydse(:,:)
    real(wp), intent(out  ) :: fdywtr(:,:)
    real(wp), intent(out  ) :: fdydst(:,:)
    real(wp), intent(out  ) :: fdyco2(:,:)
    ! advective DSE convergence carried by each part of the mass correction, W/m2.
    ! Formed with the same upstream values as convdse, so the three add up exactly:
    ! the advective part of convdse is the sum of these two and the uncorrected flux.
    real(wp), intent(out  ) :: convdse_psi(:,:)
    real(wp), intent(out  ) :: convdse_psi_topo(:,:)

    integer :: i, j, k, imi, jmi
    real(wp) :: tpup, qup, dup, cup
    real(wp) :: dpl_x, dpl_y, kx
    real(wp) :: tp_ijk, tp_i1jk, tp_ij1k
    real(wp) :: q3_ijk, q3_i1jk, q3_ij1k
    real(wp) :: d3_ijk, d3_i1jk, d3_ij1k
    real(wp) :: c3_ij, c3_i1j, c3_ij1
    real(wp) :: fax_ijk, fay_ijk
    real(wp) :: cmass, ctp, mc_psi, mc_psi_topo, m_k
    integer :: ipl
    integer :: idg_dse, idg_wtr
    integer :: n, nfct
    real(wp), dimension(4,jm,km) :: dacc_dse, dacc_wtr   ! per level limiter diagnostics
    real(wp), dimension(4,jm,1)  :: dacc_nul             ! not used, the diagnostics are off for these
    real(wp), dimension(imc,jm) :: faxdse_psi, faxdse_psi_topo
    ! tropospheric mass weighted mean of tp, the reference the parts are measured against
    real(wp), dimension(im,jm) :: tp_col
    real(wp), dimension(im,jmc) :: faydse_psi, faydse_psi_topo
    ! sloping eddy mixing (c_diff_slope > 0)
    real(wp), parameter :: thz_min = 1.e-3_wp   ! K/m, no cross term in near-neutral (or unstable) layers
    real(wp) :: pfac(km)                         ! (p/p0)^-kappa of the layer mid pressures, theta = t3*pfac
    real(wp) :: sl, dzf, thz, thy, thx
    integer :: klo, kup


    !-----------------------------------
    ! flux corrected transport: antidiffusive limiter ratios
    !-----------------------------------
    ! Computed here, before the flux loop, because the limiter needs the whole
    ! horizontal field of a level at once. They are then applied face by face
    ! below, where they shift the face value from upstream towards centred.
    if (i_adv.eq.2) then

      if (.not.allocated(rx_dse)) then
        allocate(rx_dse(imc,jm,km), ry_dse(im,jmc,km))
        allocate(rx_wtr(imc,jm,km), ry_wtr(im,jmc,km))
        allocate(rx_dst(imc,jm,km), ry_dst(im,jmc,km))
        allocate(rx_co2(imc,jm,1),  ry_co2(im,jmc,1))
        allocate(fmx_col(imc,jm,1), fmy_col(im,jmc,1))
        allocate(dm_col(im,jm,1),   cam_col(im,jm,1))
        rx_dst = 0._wp
        ry_dst = 0._wp
      endif

      ! the limiter activity diagnostics ride along with the rest of the timer
      ! output; without it fct_ratios does no book keeping at all
      idg_dse = 0
      idg_wtr = 0
      if (l_write_timer) then
        idg_dse = 1
        idg_wtr = 2
      endif

      ! CO2 is uniform over the column, so its limiter is a single level problem
      ! carried by the column integrated mass flux and the column mass
      !$omp parallel do private(i,j,k)
      do j=1,jmc
        do i=1,imc
          if (j.le.jm) then
            fmx_col(i,j,1) = 0._wp
            do k=1,km
              fmx_col(i,j,1) = fmx_col(i,j,1) + fax(i,j,k)
            enddo
          endif
          if (i.le.im) then
            fmy_col(i,j,1) = 0._wp
            do k=1,km
              fmy_col(i,j,1) = fmy_col(i,j,1) + fay(i,j,k)
            enddo
          endif
          if (i.le.im .and. j.le.jm) then
            dm_col(i,j,1) = 0._wp
            do k=1,km
              dm_col(i,j,1) = dm_col(i,j,1) + dplt(i,j,k)
            enddo
            cam_col(i,j,1) = cam(i,j)
          endif
        enddo
      enddo
      !$omp end parallel do

      ! The limiter of each level is independent of the others, and so is that of each tracer:
      ! all (tracer, level) pairs are done in one parallel loop, as there are only km levels
      ! per tracer. Items 1:km are dse, km+1:2km water, 2km+1 CO2 and 2km+2:3km+1 dust.
      nfct = 2*km+1
      if (l_dust) nfct = nfct+km
      !$omp parallel do schedule(dynamic,1) private(n)
      do n=1,nfct
        if (n.le.km) then
          call fct_level(n, fax, fay, dplt, tp, rx_dse, ry_dse, dacc_dse(:,:,n), idg_dse)
        else if (n.le.2*km) then
          call fct_level(n-km, fax, fay, dplt, q3, rx_wtr, ry_wtr, dacc_wtr(:,:,n-km), idg_wtr)
        else if (n.eq.2*km+1) then
          call fct_level(1, fmx_col, fmy_col, dm_col, cam_col, rx_co2, ry_co2, dacc_nul(:,:,1), 0)
        else
          call fct_level(n-2*km-1, fax, fay, dplt, d3, rx_dst, ry_dst, dacc_nul(:,:,1), 0)
        endif
      enddo
      !$omp end parallel do
      if (idg_dse.gt.0) call fct_diag_add(km, dacc_dse, idg_dse)
      if (idg_wtr.gt.0) call fct_diag_add(km, dacc_wtr, idg_wtr)

    endif


    do k=1,km
      pfac(k) = (0.5_wp*(pl(k)+pl(k+1)))**(-Rd/cp)
    enddo

    !$omp parallel do collapse(2) private(i, j, k, imi, jmi, tpup, qup, dup, cup, dpl_x, dpl_y, kx) &
    !$omp private (sl, dzf, thz, thy, thx, klo, kup) &
    !$omp private (tp_ijk, tp_i1jk, tp_ij1k, q3_ijk, q3_i1jk, q3_ij1k, d3_ijk, d3_i1jk, d3_ij1k, c3_ij, c3_i1j, c3_ij1, fax_ijk, fay_ijk) &
    !$omp private (ipl, cmass, ctp, m_k) 
    do j=1,jm
      do i=1,im

        jmi=max(1,j-1)
        imi=i-1
        if (imi.eq.0) imi=im

        ! initialize vertically integrated fluxes
        faxdse(i,j) = 0._wp      
        faxdse_psi(i,j) = 0._wp
        faxdse_psi_topo(i,j) = 0._wp
        faxwtr(i,j) = 0._wp
        faxdst(i,j) = 0._wp
        faxco2(i,j) = 0._wp

        faydse(i,j) = 0._wp
        faydse_psi(i,j) = 0._wp
        faydse_psi_topo(i,j) = 0._wp
        faywtr(i,j) = 0._wp
        faydst(i,j) = 0._wp
        fayco2(i,j) = 0._wp

        fdxdse(i,j) = 0._wp
        fdxwtr(i,j) = 0._wp       
        fdxdst(i,j) = 0._wp       
        fdxco2(i,j) = 0._wp       

        fdydse(i,j) = 0._wp      
        fdywtr(i,j) = 0._wp
        fdydst(i,j) = 0._wp 
        fdyco2(i,j) = 0._wp 

        ipl = modulo(i,im) + 1
        cmass = 0._wp
        ctp   = 0._wp
        do k=1,km-2                                    ! troposphere, as for the diffusion
          m_k   = 0.5_wp*(dplx(i,j,k)+dplx(ipl,j,k))   ! cell layer mass
          cmass = cmass + m_k
          ctp   = ctp   + m_k*tp(i,j,k)
        enddo
        if (cmass.gt.0._wp) then
          tp_col(i,j) = ctp/cmass
        else
          tp_col(i,j) = tp(i,j,1)
        endif

        c3_ij  = cam(i,j)
        c3_i1j = cam(imi,j)
        c3_ij1 = cam(i,jmi)

        ! integrate fluxes vertically
        do k=1,km

          ! for efficiency, to avoid accessing same element of 3d arrays several times
          tp_ijk  = tp(i,j,k)
          tp_i1jk = tp(imi,j,k)
          tp_ij1k = tp(i,jmi,k)
          q3_ijk  = q3(i,j,k)
          q3_i1jk = q3(imi,j,k)
          q3_ij1k = q3(i,jmi,k)
          d3_ijk  = d3(i,j,k)
          d3_i1jk = d3(imi,j,k)
          d3_ij1k = d3(i,jmi,k)

          fax_ijk = fax(i,j,k)
          fay_ijk = fay(i,j,k)

          !-----------------------------------
          ! advective fluxes
          !-----------------------------------

          !-----------------------------------
          ! zonal components

          ! upstream zonal advection: upstream is the west cell (imi)
          ! for fax>0, the current cell (i) for fax<=0.
          if (fax_ijk.gt.0._wp) then
            tpup = tp_i1jk
            qup  = q3_i1jk
            dup  = d3_i1jk
            cup  = c3_i1j
          else
            tpup = tp_ijk
            qup  = q3_ijk
            dup  = d3_ijk
            cup  = c3_ij
          endif
          if (i_adv.eq.2) then
            ! move the face value from upstream towards centred by the limiter
            ! ratio; the same face value multiplies fax, fax_psi and fax_psi_topo
            ! below, so the three still add up to the total advective flux
            tpup = tpup + rx_dse(i,j,k)*(0.5_wp*(tp_ijk+tp_i1jk)-tpup)
            qup  = qup  + rx_wtr(i,j,k)*(0.5_wp*(q3_ijk+q3_i1jk)-qup)
            dup  = dup  + rx_dst(i,j,k)*(0.5_wp*(d3_ijk+d3_i1jk)-dup)
            cup  = cup  + rx_co2(i,j,1)*(0.5_wp*(c3_ij+c3_i1j)-cup)
          endif
          faxdse(i,j) = faxdse(i,j) + fax_ijk*tpup ! kg/s * K
          faxdse_psi(i,j)      = faxdse_psi(i,j)      + fax_psi(i,j,k)*tpup
          faxdse_psi_topo(i,j) = faxdse_psi_topo(i,j) + fax_psi_topo(i,j,k)*tpup
          faxwtr(i,j) = faxwtr(i,j) + fax_ijk*qup  ! kg/s * kg/kg
          faxdst(i,j) = faxdst(i,j) + fax_ijk*dup
          faxco2(i,j) = faxco2(i,j) + fax_ijk*cup  ! kg/s * kgCO2/kg = kgCO2/s

          !-----------------------------------
          ! meridional components

          ! Upstream values
          if (fay_ijk.gt.0._wp) then
            tpup = tp_ijk
            qup  = q3_ijk
            dup  = d3_ijk
            cup  = c3_ij
          else
            tpup = tp_ij1k
            qup  = q3_ij1k
            dup  = d3_ij1k
            cup  = c3_ij1
          endif
          if (i_adv.eq.2) then
            tpup = tpup + ry_dse(i,j,k)*(0.5_wp*(tp_ijk+tp_ij1k)-tpup)
            qup  = qup  + ry_wtr(i,j,k)*(0.5_wp*(q3_ijk+q3_ij1k)-qup)
            dup  = dup  + ry_dst(i,j,k)*(0.5_wp*(d3_ijk+d3_ij1k)-dup)
            cup  = cup  + ry_co2(i,j,1)*(0.5_wp*(c3_ij+c3_ij1)-cup)
          endif
          faydse(i,j) = faydse(i,j) + fay_ijk*tpup ! kg/s * K
          faydse_psi(i,j)      = faydse_psi(i,j)      + fay_psi(i,j,k)*tpup
          faydse_psi_topo(i,j) = faydse_psi_topo(i,j) + fay_psi_topo(i,j,k)*tpup
          ! the same mass flux and upstream DSE the advection uses, kept per level so that the
          ! zonal mean part can be subtracted after the i loop
          faywtr(i,j) = faywtr(i,j) + fay_ijk*qup  ! kg/s * kg/kg
          faydst(i,j) = faydst(i,j) + fay_ijk*dup
          fayco2(i,j) = fayco2(i,j) + fay_ijk*cup

          !-----------------------------------
          ! diffusive fluxes
          !-----------------------------------

          if (k.le.kdif_top) then   ! up to the layer holding p_top_diff

            !-----------------------------------
            ! zonal diffusive fluxes; the face mass carries the vertical profile of the diffusivity.
            ! zonal diffusivity = EKE macro-diffusivity diffx + uniform numerical-stabilisation diffusivity diff_stab.
            ! The eddy-depth weights (c_diff_depth) apply to the EKE part only: diff_stab is numerical, not eddy
            ! mixing, and acts over the full diffused column (dplx_dif0); weighting it too removed the damping
            ! above ~6 km in the tropics (diff_depth_min) and let a 30-day warm-pool oscillation grow.
            dpl_x = dplx_dif(i,j,k)
            kx = diffx(i,j)*dpl_x+diff_stab*dplx_dif0(i,j,k)   ! m2/s * kg/m2
            fdxdse(i,j) = fdxdse(i,j) + kx*dy*(tp_i1jk-tp_ijk)/dxt(j) ! m2/s * K * kg/m2 = kg/s * K
            ! water vapour, dust and CO2: their own EKE diffusivity (c_diff_wtr; moisture mixes along isentropes like a passive tracer)
            kx = diffx_wtr(i,j)*dpl_x+diff_stab*dplx_dif0(i,j,k)
            fdxwtr(i,j) = fdxwtr(i,j) + kx*dy*(q3_i1jk-q3_ijk)/dxt(j)
            fdxdst(i,j) = fdxdst(i,j) + kx*dy*(d3_i1jk-d3_ijk)/dxt(j)
            fdxco2(i,j) = fdxco2(i,j) + kx*dy*(c3_i1j-c3_ij)/dxt(j)

            !-----------------------------------
            ! meridional diffusive fluxes
            dpl_y = dply_dif(i,j,k)
            fdydse(i,j) = fdydse(i,j) + diffy(i,j)*dxu(j)*dpl_y*(tp_ijk-tp_ij1k)/dy
            fdywtr(i,j) = fdywtr(i,j) + diffy_wtr(i,j)*dxu(j)*dpl_y*(q3_ijk-q3_ij1k)/dy
            fdydst(i,j) = fdydst(i,j) + diffy_wtr(i,j)*dxu(j)*dpl_y*(d3_ijk-d3_ij1k)/dy
            fdyco2(i,j) = fdyco2(i,j) + diffy_wtr(i,j)*dxu(j)*dpl_y*(c3_ij-c3_ij1)/dy

            !-----------------------------------
            ! sloping eddy mixing: baroclinic eddies exchange parcels along a slope c_diff_slope times
            ! the isentropic slope s = -(dtheta/dy)/(dtheta/dz) (about half of it, Eady wedge), so the
            ! layer flux is -K*(dX/dy + c_diff_slope*s*dX/dz) instead of -K*dX/dy along the pressure
            ! surface. It reduces the heat flux (dDSE/dz > 0) and enhances the moisture flux (dq/dz < 0)
            ! (ERA5: analysis/era5_eke/kdse_conversion_physics.jl). Meridional (here) and zonal (below)
            ! fluxes of the layered tracers, EKE part of the diffusivity only (not diff_stab); CO2 is
            ! uniform in the column. The vertical eddy flux of the rotated tensor redistributes within
            ! the column only and is not needed for the column budget.
            ! Vertical derivatives: centred between the layers below and above, mean of the two
            ! columns of the face; one-sided where the layer below is under the face surface.
            if (c_diff_slope.gt.0._wp .and. dpl_y.gt.0._wp .and. j.gt.1) then
              kup = min(k+1,km)   ! k = km only if p_top_diff lies in the top layer
              klo = k
              if (k.gt.1) then
                if (dply_dif(i,j,k-1).gt.0._wp) klo = k-1
              endif
              if (kup.eq.klo) klo = k-1
              dzf = 0.25_wp*(z3l(i,j,kup)+z3l(i,j,kup+1)+z3l(i,jmi,kup)+z3l(i,jmi,kup+1) &
                            -z3l(i,j,klo)-z3l(i,j,klo+1)-z3l(i,jmi,klo)-z3l(i,jmi,klo+1))
              thz = 0.5_wp*(t3(i,j,kup)*pfac(kup)+t3(i,jmi,kup)*pfac(kup) &
                           -t3(i,j,klo)*pfac(klo)-t3(i,jmi,klo)*pfac(klo))/dzf
              if (thz.gt.thz_min) then
                thy = (t3(i,j,k)-t3(i,jmi,k))*pfac(k)/dy
                sl = max(-diff_slope_max, min(diff_slope_max, -c_diff_slope*thy/thz))
                ! dX/dz of the face, times the mixing slope; same sign convention as the gradient term
                fdydse(i,j) = fdydse(i,j) + diffy(i,j)*dxu(j)*dpl_y*sl &
                  *0.5_wp*(tp(i,j,kup)+tp(i,jmi,kup)-tp(i,j,klo)-tp(i,jmi,klo))/dzf
                fdywtr(i,j) = fdywtr(i,j) + diffy_wtr(i,j)*dxu(j)*dpl_y*sl &
                  *0.5_wp*(q3(i,j,kup)+q3(i,jmi,kup)-q3(i,j,klo)-q3(i,jmi,klo))/dzf
                fdydst(i,j) = fdydst(i,j) + diffy_wtr(i,j)*dxu(j)*dpl_y*sl &
                  *0.5_wp*(d3(i,j,kup)+d3(i,jmi,kup)-d3(i,j,klo)-d3(i,jmi,klo))/dzf
              endif
            endif

            ! zonal sloping-mixing term on face i (between imi and i, flux positive eastward):
            ! F = -K*(dX/dx + c_diff_slope*s_x*dX/dz), s_x = -(dtheta/dx)/(dtheta/dz). Zonal isentropic
            ! slopes are largest across winter coasts (warm ocean - cold continent). ERA5 local test
            ! (analysis/era5_eke/kslope_zonal_local_era5.jl): no change in zonal flux-gradient skill, but
            ! the zonal moisture/heat amplitude ratio becomes ~0.7-0.85 as in the meridional direction,
            ! so the same two diffusivities (c_diff_dse, c_diff_wtr) hold in both directions.
            if (c_diff_slope.gt.0._wp .and. dpl_x.gt.0._wp) then
              kup = min(k+1,km)
              klo = k
              if (k.gt.1) then
                if (dplx_dif(i,j,k-1).gt.0._wp) klo = k-1
              endif
              if (kup.eq.klo) klo = k-1
              dzf = 0.25_wp*(z3l(i,j,kup)+z3l(i,j,kup+1)+z3l(imi,j,kup)+z3l(imi,j,kup+1) &
                            -z3l(i,j,klo)-z3l(i,j,klo+1)-z3l(imi,j,klo)-z3l(imi,j,klo+1))
              thz = 0.5_wp*(t3(i,j,kup)*pfac(kup)+t3(imi,j,kup)*pfac(kup) &
                           -t3(i,j,klo)*pfac(klo)-t3(imi,j,klo)*pfac(klo))/dzf
              if (thz.gt.thz_min) then
                thx = (t3(i,j,k)-t3(imi,j,k))*pfac(k)/dxt(j)
                sl = max(-diff_slope_max, min(diff_slope_max, -c_diff_slope*thx/thz))
                fdxdse(i,j) = fdxdse(i,j) - diffx(i,j)*dy*dpl_x*sl &
                  *0.5_wp*(tp(i,j,kup)+tp(imi,j,kup)-tp(i,j,klo)-tp(imi,j,klo))/dzf
                fdxwtr(i,j) = fdxwtr(i,j) - diffx_wtr(i,j)*dy*dpl_x*sl &
                  *0.5_wp*(q3(i,j,kup)+q3(imi,j,kup)-q3(i,j,klo)-q3(imi,j,klo))/dzf
                fdxdst(i,j) = fdxdst(i,j) - diffx_wtr(i,j)*dy*dpl_x*sl &
                  *0.5_wp*(d3(i,j,kup)+d3(imi,j,kup)-d3(i,j,klo)-d3(imi,j,klo))/dzf
              endif
            endif

          endif

        enddo

      enddo
    enddo
    !$omp end parallel do

    ! no-flux condition at the poles
    faydse(:,jmc) = 0._wp              
    faydse_psi(:,jmc) = 0._wp
    faydse_psi_topo(:,jmc) = 0._wp
    faywtr(:,jmc) = 0._wp          
    faydst(:,jmc) = 0._wp          
    fayco2(:,jmc) = 0._wp          
    fdydse(:,jmc) = 0._wp              
    fdywtr(:,jmc) = 0._wp        
    fdydst(:,jmc) = 0._wp 
    fdyco2(:,jmc) = 0._wp 

    ! Cycling
    faxdse(imc,:) = faxdse(1,:)              
    faxdse_psi(imc,:) = faxdse_psi(1,:)
    faxdse_psi_topo(imc,:) = faxdse_psi_topo(1,:)
    faxwtr(imc,:) = faxwtr(1,:)          
    faxdst(imc,:) = faxdst(1,:)          
    faxco2(imc,:) = faxco2(1,:)          
    fdxdse(imc,:) = fdxdse(1,:)              
    fdxwtr(imc,:) = fdxwtr(1,:)        
    fdxdst(imc,:) = fdxdst(1,:)        
    fdxco2(imc,:) = fdxco2(1,:)        


    !-----------------------------------
    ! fluxes convergency
    !-----------------------------------

    !$omp parallel do collapse(2) private(i,j,k,mc_psi,mc_psi_topo)
    do j=1,jm
      do i=1,im

        !-----------------------------------
        ! dry static energy (advection only; the diffusion is applied implicitly by diffuse_impl)
        convdse(i,j)= &
                       (faxdse(i,j)  -faxdse(i+1,j) &
                       +faydse(i,j+1)-faydse(i,j)) &
                       /sqr(i,j) * cp  ! K * kg/s / m2 * J/kg/K = J/m2/s = W/m2

        ! The part of it carried by each half of the column mass correction.
        !
        ! Neither half is mass conserving on its own - grad(psi) removes the dynamic
        ! share of the spurious column convergence and grad(psi_topo) the topographic
        ! share, and only their sum with the uncorrected flux closes the column. Each
        ! is therefore reported against a reference: the SAME column mass correction
        ! spread through the troposphere in proportion to layer mass, which is the
        ! least perturbing way of removing it. What is written out is the excess over
        ! that reference,
        !     sum_k mc_k*(tp_k - tp_trop) * cp / area ,
        ! so it answers how much the CHOICE OF LEVEL for the compensation adds to the
        ! local dry static energy budget. It is in W/m2 and directly comparable with
        ! convdse. A column that exports mass, mc<0, from levels above the tropospheric
        ! mean reads negative: the compensation is cooling that column, and it cools it
        ! more the higher the band sits.
        !
        ! Note that taken raw, without any reference, each part would instead carry a
        ! term (column mass imbalance)*tp of order fac*cp*theta/area - several hundred
        ! W/m2, an order of magnitude above the placement signal, cancelling only when
        ! the three are added back up.
        !
        ! The reference is the TROPOSPHERIC mean, not the whole column, because both
        ! bands lie in the troposphere and because the two stratospheric layers carry a
        ! fifth of the column pressure at theta of 380-520 K. That drags a full column
        ! mean to ~334 K at 67N, above the tropopause value itself, so every possible
        ! tropospheric placement would read as a large positive anomaly and a band
        ! sitting at the tropopause would read as harmless.
        !
        ! Subtracting a reference does not break the decomposition: the three column
        ! imbalances sum to zero, so the subtracted pieces do too and the parts still
        ! add up to the advective convdse. Only the split is reference dependent - the
        ! sum, and the difference between two runs, are not.
        mc_psi      = 0._wp
        mc_psi_topo = 0._wp
        do k=1,km
          mc_psi      = mc_psi      + fax_psi(i,j,k)     -fax_psi(i+1,j,k) &
                                    + fay_psi(i,j+1,k)   -fay_psi(i,j,k)
          mc_psi_topo = mc_psi_topo + fax_psi_topo(i,j,k)-fax_psi_topo(i+1,j,k) &
                                    + fay_psi_topo(i,j+1,k)-fay_psi_topo(i,j,k)
        enddo
        convdse_psi(i,j) = &
                       (faxdse_psi(i,j)  -faxdse_psi(i+1,j) &
                       +faydse_psi(i,j+1)-faydse_psi(i,j) &
                       -mc_psi*tp_col(i,j)) &
                       /sqr(i,j) * cp
        convdse_psi_topo(i,j) = &
                       (faxdse_psi_topo(i,j)  -faxdse_psi_topo(i+1,j) &
                       +faydse_psi_topo(i,j+1)-faydse_psi_topo(i,j) &
                       -mc_psi_topo*tp_col(i,j)) &
                       /sqr(i,j) * cp

        !-----------------------------------
        ! water (advection only)
        convwtr_adv(i,j)= (faxwtr(i,j)  -faxwtr(i+1,j) &
                          +faywtr(i,j+1)-faywtr(i,j)) &
                          /sqr(i,j)       ! kg/kg * kg/s / m2 = kg/m2/s

        !-----------------------------------
        ! dust (advection only)
        convdst(i,j)= &
                       (faxdst(i,j)  -faxdst(i+1,j) &
                       +faydst(i,j+1)-faydst(i,j)) &
                       /sqr(i,j)

        !-----------------------------------
        ! carbon (advection only)
        convco2(i,j)= &
                       (faxco2(i,j)  -faxco2(i+1,j) &
                       +fayco2(i,j+1)-fayco2(i,j)) &
                       /sqr(i,j)        ! kgCO2/s/m2

      enddo
    enddo
    !$omp end parallel do

    return

  end subroutine adifa

end module adifa_mod
