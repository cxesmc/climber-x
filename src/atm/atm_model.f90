!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : a t m _ m o d e l
!
!  Purpose : main of atmospheric model SESAM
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
module atm_model

    use atm_params, only : wp
    use ncio
    use constants, only : T0, fqsat, pi, frac_vu
    use timer, only: nday_year, doy, mon, nmon_year, nstep_mon_atm, time_soy_atm, time_eoy_atm
    use timer, only : time_feedback_save, time_feedback_analysis
    use timer, only : time_feedback_save_tg, time_feedback_analysis_tg
    use timer, only : monthly2daily
    use climber_grid, only: lon, lat 
    use control, only: restart_in_dir, atm_restart, flag_dust
    use control, only : l_feedbacks

    use atm_params, only : atm_params_init
    use atm_params, only : nstep_fast
    use atm_params, only : i_aslp_sw_eke
    use atm_params, only : n_slp_clim_harm
    use atm_params, only : p0, ra, nsmooth_cda
    use atm_params, only : ars_ot, ars_im, h_ars, l_dust, l_dust_rad
    use atm_params, only : i_swr_gas, a_gas_vu
    use atm_params, only : i_rbstr
    use atm_params, only : l_diag_rf_so4
    use atm_params, only : l_write_timer
    use atm_params, only : synsurmin
    use atm_params, only : i_adv
    use atm_params, only : c_filt_conv, nord_filt_conv, lat_filt_conv_polar, n_filt_polar
    use atm_params, only : tam_init
    use atm_params, only : ecs_scale, ecs_scale_dT
    use atm_grid, only : atm_grid_init, atm_grid_update, diff_depth_update
    use atm_grid, only : im, imc, jm, jmc, km, kmc, k500, nm, cost, pl, zl, z3, z3l
    use atm_grid, only : i_ocn, i_sic, i_lnd, i_ice, i_lake
    use atm_grid, only : dxt, dy, fit, sqr, dplt
    use atm_params, only : tstep, diff_stab
    use constants, only : pi
    use atm_def, only : atm_class
    use adv_fct_mod, only : fct_acc, fct_diag_reset

    use lw_radiation_mod, only : lw_radiation, lwr_set_gstr
    use sw_radiation_mod, only : sw_radiation, sw_cosz_eff
    use wvel_mod, only : wvel
    use clouds_mod, only : clouds
    use vesta_mod, only : hscales, vesta, tropoheight, tropopause_pressure
    use crisa_mod, only : crisa
    use slp_mod, only : azslp, zslp, efe_diag, col_prev_unset
    use atm_grid, only : cheat
    use timer, only : dt_atm
    use u2d_mod, only : u2d, usur
    use u3d_mod, only : u3d
    use synop_mod, only : synop
    use adifa_mod, only : adifa
    use diffuse_impl_mod, only : diffuse_impl
    use dust_mod, only : dust
    use time_step_mod, only : time_step, dtcol_prev_unset
    use feedbacks_mod, only : feedback_type, feedback_init, feedback_save, feedback_analysis, feedback_write, feedback_tg
    use rad_kernels_mod, only : rad_kernels_type, rad_kernels_init, rad_kernels, rad_kernels_write
    use smooth_atm_mod, only : smooth2, shapiro2dx, limit_filt_wtr, polar_filter_taper
    !$  use omp_lib

    implicit none
    
    type(feedback_type) :: fb 
    type(rad_kernels_type) :: rk

    real(wp) :: eke_mon(im,jm,0:13)
    integer, dimension(nday_year) :: m0, m1
    real(wp), dimension(nday_year) :: wtm0, wtm1

    private
    public :: atm_init, atm_update, atm_end
    public :: atm_write_restart

contains

  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  a t m _ u p d a t e
  ! Purpose  :  update atmosphere
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_update(atm)

    implicit none

    type(atm_class) :: atm

    integer :: niter
    real(wp) :: ecs_scale_now
    !$ real(wp) :: time1,time2

    real(wp), dimension(im,jm) :: prc_save
    real(wp), dimension(im,jm) :: eke_sw   ! EKE for the transient-eddy forcing of the stationary waves (i_aslp_sw_eke)
    ! scratch output of the SW calls without anthropogenic SO4 (l_diag_rf_so4)
    real(wp), dimension(im,jm) :: so4_0, alb_cld_x, swr_top_x, swr_top_cs_x, swr_top_cld_x, swr_sur_x
    real(wp), dimension(im,jm,nm) :: fswr_sur_x, fswr_sur_cs_x, fswr_sur_cld_x
    real(wp), dimension(im,jm,nm) :: q2_lag   ! q2 as it was when the surface models made evp
    real(wp), dimension(im,jm) :: convwtr_raw   ! moisture convergence before the 2dx filter
    ! lowest tropospheric relative humidity the filtered convergence may leave in a column (well above the qam floor of 1e-6)
    real(wp), parameter :: wfrac_filt_min = 0.02_wp

    
    atm%eke_era_clim = wtm0(doy)*eke_mon(:,:,m0(doy)) + wtm1(doy)*eke_mon(:,:,m1(doy)) 

    !$ if(l_write_timer) print *

    !-------------------------------------------------
    ! update topography
    !-------------------------------------------------
    if (time_soy_atm) then
      call atm_grid_update(atm%zs, atm%frst, atm%zsa, &      ! in
        atm%zsa_smooth, atm%slope, atm%slope_x, atm%slope_y, atm%ra2, atm%ra2a, atm%pzsa0, atm%pzsa, atm%psa, atm%ps)   ! out
    endif

    !-------------------------------------------------
    ! cross isobar angle
    !-------------------------------------------------
    if (doy.eq.1 .or. mod(doy,10).eq.0) then
      !$ time1 = omp_get_wtime()
      call crisa(atm%frst, atm%z0m, atm%zoro, &
        atm%cd, atm%cda, atm%cd0, atm%cd0a, atm%acbar, atm%sin_cos_acbar, atm%cos_acbar, atm%sin_acbar, atm%epsa)
      call smooth2(atm%cda,nsmooth_cda)
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer) print *,'crisa',time2-time1
    endif

    !-------------------------------------------------
    ! longwave radiation
    !-------------------------------------------------
    !$ time1 = omp_get_wtime()
    ecs_scale_now = ecs_scale + ecs_scale_dT*atm%dt2m_glob_ann_cum
    call lwr_set_gstr(atm%had_fi, atm%had_width)
    call lw_radiation(ecs_scale_now, atm%frst, atm%zsa, atm%zs, atm%htrop, atm%hcld, atm%ra2, &   ! in
      atm%gams, atm%gamb, atm%gamt, atm%tam, atm%ram, atm%hrm, atm%ttrop, atm%cld, atm%clot, &
      atm%co2, atm%ch4, atm%n2o, atm%cfc11, atm%cfc12, atm%co2e, atm%o3, &  ! in
      atm%flwr_up_sur, &  ! in
      atm%lwr_sur, atm%flwr_dw_sur, atm%flwr_dw_sur_cs, atm%flwr_dw_sur_cld, &    ! out
      atm%lwr_top, atm%lwr_top_cs, atm%lwr_top_cld, atm%lwr_tro, atm%lwr_cld)    ! out
    !$ time2 = omp_get_wtime()
    !$ if(l_write_timer) print *,'lwr',time2-time1

    if (flag_dust .and. l_dust .and. l_dust_rad) then
      atm%aerosol_ot(:,:) = atm%dust_ot(:,:)
    else
      ! background aerosol optical depth, decreasing with surface elevation with the aerosol scale height h_ars
      atm%aerosol_ot(:,:) = ars_ot*exp(-atm%zsa(:,:)/h_ars)
    endif
    atm%aerosol_im(:,:) = ars_im

    !-------------------------------------------------
    ! shortwave radiation
    !-------------------------------------------------
    !$ time1 = omp_get_wtime()
    ! effective cos z of the daily SW column for the current day (from the hourly cos z)
    call sw_cosz_eff(atm%cosz(doy,:,:), atm%coszm(doy,:), atm%coszm_sw(doy,:))
    call sw_radiation(atm%frst, atm%swr_dw_top, atm%coszm_sw, atm%cld, atm%wcon, atm%zsa, &    ! in
      atm%alb_vu_s, atm%alb_vu_c, atm%alb_ir_s, atm%alb_ir_c, atm%clot, atm%hcld, atm%hqeff, atm%aerosol_ot, atm%aerosol_im, atm%so4, &    ! in
      atm%alb_cld, atm%swr_top, atm%swr_top_cs, atm%swr_top_cld, atm%swr_sur, atm%fswr_sur, atm%fswr_sur_cs, atm%fswr_sur_cld, & ! out
      atm%dswd_dalb_vu_cs, atm%dswd_dalb_ir_cs, atm%dswd_dalb_vu_cld, atm%dswd_dalb_ir_cld, atm%dswd_dz_ir_cs, atm%dswd_dz_ir_cld, &  ! out
      atm%swr_dw_sur_vis_cs, atm%swr_dw_sur_nir_cs, atm%swr_dw_sur_vis_cld, atm%swr_dw_sur_nir_cld, &
      zs=atm%zs)
    !$ time2 = omp_get_wtime()
    !$ if(l_write_timer) print *,'swr',time2-time1

    if (l_diag_rf_so4) then
      ! SO4 radiative forcing at TOA, diagnosed with the same state but without anthropogenic SO4:
      ! direct = SW(so4, clot) - SW(0, clot); indirect = SW(0, clot) - SW(0, clot_nat).
      ! There are no cloud adjustments to SO4 in the model (only Twomey), so this is close to the ERF.
      !$ time1 = omp_get_wtime()
      so4_0 = 0._wp
      call sw_radiation(atm%frst, atm%swr_dw_top, atm%coszm_sw, atm%cld, atm%wcon, atm%zsa, &    ! in
        atm%alb_vu_s, atm%alb_vu_c, atm%alb_ir_s, atm%alb_ir_c, atm%clot, atm%hcld, atm%hqeff, atm%aerosol_ot, atm%aerosol_im, so4_0, &    ! in
        alb_cld_x, swr_top_x, swr_top_cs_x, swr_top_cld_x, swr_sur_x, fswr_sur_x, fswr_sur_cs_x, fswr_sur_cld_x, & ! out
        zs=atm%zs)
      atm%rf_so4_de = atm%swr_top - swr_top_x
      atm%rf_so4_ie = swr_top_x
      call sw_radiation(atm%frst, atm%swr_dw_top, atm%coszm_sw, atm%cld, atm%wcon, atm%zsa, &    ! in
        atm%alb_vu_s, atm%alb_vu_c, atm%alb_ir_s, atm%alb_ir_c, atm%clot_nat, atm%hcld, atm%hqeff, atm%aerosol_ot, atm%aerosol_im, so4_0, &    ! in
        alb_cld_x, swr_top_x, swr_top_cs_x, swr_top_cld_x, swr_sur_x, fswr_sur_x, fswr_sur_cs_x, fswr_sur_cld_x, & ! out
        zs=atm%zs)
      atm%rf_so4_ie = atm%rf_so4_ie - swr_top_x
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer) print *,'swr rf_so4',time2-time1
    endif

    !-------------------------------------------------
    ! total radiation
    !-------------------------------------------------
    atm%rb_top = atm%swr_top + atm%lwr_top
    atm%rb_sur = atm%swr_sur + atm%lwr_sur
    atm%rb_atm = atm%rb_top  - atm%rb_sur 
    if (i_rbstr.eq.1) then
      ! longwave radiation balance only
      atm%rb_str = atm%lwr_top - atm%lwr_tro
    else if (i_rbstr.eq.2) then
      ! include also solar radiation absorbtion by stratospheric O3, with the same VU absorptance as in the SW
      ! (vertical path): 0.02=1-ITF_O3 for the constant O3 transmission, a_gas_vu if i_swr_gas==1
      if (i_swr_gas.eq.1) then
        atm%rb_str = atm%lwr_top - atm%lwr_tro + frac_vu*a_gas_vu*atm%swr_dw_top
      else
        atm%rb_str = atm%lwr_top - atm%lwr_tro + frac_vu*0.02*atm%swr_dw_top    ! 0.02=1-ITF_O3
      endif
    endif

    !-------------------------------------------------
    ! update prognostic tropopause height
    !-------------------------------------------------
    !$ time1 = omp_get_wtime()
    call tropoheight(atm%had_fi, atm%had_width, atm%rb_str, atm%hcld, &      ! in
      atm%htrop)      ! inout
    ! zonal mean relative tropopause pressure, hypsometric like the heights of the levels
    call tropopause_pressure(atm%zsa, atm%tam, atm%gams, atm%gamb, atm%gamt, atm%htrop, &   ! in
      atm%ptrop)   ! out
    !$ time2 = omp_get_wtime()
    !$ if(l_write_timer) print *,'htrop',time2-time1

    !-------------------------------------------------
    ! feedback analysis
    !-------------------------------------------------
    ! accumulate the global mean temperature of the two climate states over the last
    ! nyear_feedback_avg years of each phase. Must come before feedback_analysis, which
    ! forms the temperature difference on the last day of the run.
    if (l_feedbacks .and. time_feedback_save_tg)     call feedback_tg(atm%t2, atm%frst, 1, fb)
    if (l_feedbacks .and. time_feedback_analysis_tg) call feedback_tg(atm%t2, atm%frst, 2, fb)

    if (l_feedbacks .and. time_feedback_analysis) then 
      ! feedback analysis
      call feedback_analysis(fb, atm%frst, atm%zs, atm%zsa, atm%htrop, atm%hcld, atm%tskin, atm%t2, atm%ra2, & 
        atm%gams, atm%gamb, atm%gamt, atm%tam, atm%ram, atm%hrm, atm%hqeff, atm%wcon, atm%q2, atm%ttrop, atm%cld, &
        atm%co2, atm%ch4, atm%n2o, atm%cfc11, atm%cfc12, atm%o3, atm%flwr_up_sur, &  
        atm%swr_dw_top, atm%coszm_sw, atm%alb_vu_s, atm%alb_vu_c, atm%alb_ir_s, atm%alb_ir_c, atm%clot, atm%aerosol_ot, atm%aerosol_im, atm%so4, &
        atm%had_fi, atm%had_width)
      ! radiative kernels 
      call rad_kernels(rk, atm%frst, atm%zs, atm%zsa, atm%htrop, atm%hcld, atm%ra2, & 
        atm%gams, atm%gamb, atm%gamt, atm%tam, atm%ram, atm%hrm, atm%hqeff, atm%wcon, atm%q2, atm%ttrop, atm%cld, &
        atm%co2, atm%ch4, atm%n2o, atm%cfc11, atm%cfc12, atm%o3, atm%flwr_up_sur, &  
        atm%swr_dw_top, atm%coszm_sw, atm%alb_vu_s, atm%alb_vu_c, atm%alb_ir_s, atm%alb_ir_c, atm%clot, atm%aerosol_ot, atm%aerosol_im, atm%so4)
      if (time_eoy_atm) then
        call feedback_write(fb)
        call rad_kernels_write(rk)
      endif
    endif

    !-------------------------------------------------
    ! dynamics 
    !-------------------------------------------------

    !-------------------------------------------------
    ! azonal sea level pressure
    !$ time1 = omp_get_wtime()
    if (i_aslp_sw_eke.eq.2) then
      eke_sw = atm%eke_era_clim
    else
      eke_sw = atm%eke
    endif
    call azslp(doy, atm%tlay, atm%htrop, atm%zsa, atm%uz500, atm%u3, atm%frlnd, atm%tsl, eke_sw, &  ! in
      atm%aslp, &   ! inout
      atm%aslp_temp, atm%aslp_sw_topo, atm%aslp_sw_eddy, &
      atm%aslp_temp_hcoef, atm%aslp_temp_hacc, atm%aslp_temp_hnday, atm%aslp_temp_hnyr, atm%aslp_temp_lc) ! out
    !$ time2 = omp_get_wtime()
    !$ if(l_write_timer) print *,'azslp',(time2-time1)

    !-------------------------------------------------
    ! zonal sea level pressure and total sea level pressure
    !$ time1 = omp_get_wtime()
    ! fdydse and t3 are from the previous step: adifa and vesta run further down, see
    ! slp_mod::zslp.
    call zslp(atm%sin_cos_acbar, atm%tsl, atm%aslp, atm%pzsa, atm%rzs, & ! in
      atm%fdydse, atm%t3, atm%q3, atm%htrop, atm%ttrop, atm%efe, & ! in
      atm%ficz, atm%mtz, atm%slp, atm%had_fi, atm%had_width)  ! out
    !$ time2 = omp_get_wtime()
    !$ if(l_write_timer) print *,'zslp',(time2-time1)

    !-------------------------------------------------
    ! 2d geostrophic and ageostrophic wind components in the PBL
    !$ time1 = omp_get_wtime()
    call u2d(atm%slp, atm%sin_cos_acbar, &  ! in
      atm%ugb, atm%vgb, atm%uab, atm%vab) ! out
    !$ time2 = omp_get_wtime()
    !$ if(l_write_timer) print *,'u2d',(time2-time1)


    ! fast time step

    ! q2 at the moment evp was produced
    q2_lag = atm%q2

    ! initialize precipitation to be cumulated over fast time steps
    prc_save = atm%prc
    atm%prc  = 0._wp
    atm%prcw = 0._wp
    atm%prcs = 0._wp
    ! the diagnostic split too, so that it stays consistent with prc
    atm%prc_conv = 0._wp
    atm%prc_over = 0._wp

    do niter=1,nstep_fast

      !-------------------------------------------------
      ! 3d velocity field
      !-------------------------------------------------
      !$ time1 = omp_get_wtime()
      call u3d(niter, atm%pzsa, atm%ptrop, atm%ugb, atm%vgb, atm%uab, atm%vab, atm%t3, & ! in
        atm%ua, atm%va, atm%uter, atm%vter, atm%u3, atm%v3, atm%w3, atm%w3_nt, atm%uz500, &  ! out   
        atm%fax, atm%faxo, atm%fay, atm%fayo, atm%fac, atm%fac_topo, atm%psi, atm%psi_topo, &  ! out
        atm%fax_psi, atm%fay_psi, atm%fax_psi_topo, atm%fay_psi_topo)  ! out
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer .and. niter.eq.1) print *,'u3d1',(time2-time1)*nstep_fast
      !$ if(l_write_timer .and. niter.eq.2) print *,'u3d2',(time2-time1)*nstep_fast

      !-------------------------------------------------
      ! 2d near surface (10 m) wind components
      !-------------------------------------------------
      if (niter.eq.1) then
        !$ time1 = omp_get_wtime()
        call usur(atm%ugb, atm%vgb, atm%epsa, atm%cos_acbar, atm%sin_acbar, atm%tskina, atm%cd0a, &
          atm%frst, atm%frlnd, atm%zsa, atm%gams, atm%gamb, atm%synsur, &
          atm%usk, atm%vsk, & 
          atm%us, atm%vs)
        !$ time2 = omp_get_wtime()
        !$ if(l_write_timer) print *,'usur',(time2-time1)
      endif

      !-------------------------------------------------
      ! effective vertical velocities
      !-------------------------------------------------
      if (niter.eq.1) then
        !$ time1 = omp_get_wtime()
        call wvel(atm%w3_nt, atm%wsyn, atm%winda, atm%sigoro, &    ! in
          atm%wcld, atm%woro, atm%weff)   ! out
        !$ time2 = omp_get_wtime()
        !$ if(l_write_timer) print *,'wvel',time2-time1
      endif

      !-------------------------------------------------
      ! clouds
      !-------------------------------------------------
      if (niter.eq.1) then
        !$ time1 = omp_get_wtime()
        call clouds(atm%frst, atm%weff, atm%wcld, atm%zsa, atm%t2a, atm%ram, atm%qam, atm%r2a, atm%q2a, atm%wcon, atm%htrop, atm%so4, &    ! in
          atm%tam, atm%gams, atm%gamb, atm%gamt, &    ! in
          atm%fweff, atm%cld_rh, atm%cld_low, atm%cld, atm%hcld, atm%hcld_rh, atm%hcld_low, atm%clot, &    ! out
          clot_nat=atm%clot_nat)    ! inout, only used with l_diag_rf_so4
        !$ time2 = omp_get_wtime()
        !$ if(l_write_timer) print *,'cld',time2-time1
      endif


      !-------------------------------------------------
      ! vertical structure of atmosphere
      !-------------------------------------------------

      ! lapse rate and height scales of moisture and dust
      !$ time1 = omp_get_wtime()
      call hscales(atm%frst, atm%ra2a, atm%sha, atm%tskina, atm%tam, atm%qam, atm%ram, atm%tsl, atm%wcon, atm%wcld, &  ! in
        atm%had_fi, atm%had_width, &   ! in
        atm%gams, atm%gamb, atm%gamt, atm%hrm, &    ! inout
        atm%hqeff, atm%hdust)    ! out
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer .and. niter.eq.1) print *,'hscales',(time2-time1)*nstep_fast

      ! vertical profiles of temperature, humidity and dust
      !$ time1 = omp_get_wtime()
      call vesta(atm%zsa, atm%zsa_smooth, atm%tam, atm%gams, atm%gamb, atm%gamt, atm%htrop, atm%ram, atm%hrm, atm%dam, atm%hdust, &  ! in
        atm%A_trop, atm%W_strat, atm%dtcol, atm%t3, atm%q3, atm%tp, atm%d3, atm%ttrop, atm%rzs)    ! out
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer .and. niter.eq.1) print *,'vesta',(time2-time1)*nstep_fast

      !-------------------------------------------------
      ! dust
      !-------------------------------------------------
      if (flag_dust .and. l_dust .and. niter.eq.1) then
        ! compute dust load, deposition and optical thickness
        !$ time1 = omp_get_wtime()
        call dust(atm%dam, prc_save, atm%ra2a, atm%hdust, &
          atm%dust_load, atm%dust_dep_dry, atm%dust_dep_wet, atm%dust_dep, atm%dust_ot)
        !$ time2 = omp_get_wtime()
        !$ if(l_write_timer .and. niter.eq.1) print *,'dust',time2-time1
      endif

      !-------------------------------------------------
      ! synoptic processes
      !-------------------------------------------------
      if (niter.eq.1) then
        !$ time1 = omp_get_wtime()
        call synop(atm%frst, atm%zs, atm%uter, atm%vter, atm%u3, atm%v3, atm%us, atm%vs, atm%tp, &    ! in
          atm%zsa, atm%cda, atm%cd, atm%epsa, atm%tskin, atm%t2, &    ! in
          atm%eke, atm%cdif, &    ! inout
          atm%synprod, atm%synsur, atm%winda, atm%wind, atm%taux, atm%tauy, &  ! out 
          atm%diffx, atm%diffy, atm%diffx_wtr, atm%diffy_wtr, atm%wsyn)    ! out
        !$ time2 = omp_get_wtime()
        !$ if(l_write_timer) print *,'synop',time2-time1
      endif

      !-------------------------------------------------
      ! advection-diffusion
      !-------------------------------------------------
      ! eddy depth of the macro-diffusion (only if c_diff_depth > 0), from t3/z3l just updated by vesta
      call diff_depth_update(atm%t3, atm%zsa)
      !$ time1 = omp_get_wtime()
      call adifa(atm%fax, atm%fay, &
        atm%fax_psi, atm%fay_psi, atm%fax_psi_topo, atm%fay_psi_topo, &   ! in
        atm%tp, atm%t3, atm%q3, atm%d3, atm%cam, &
        atm%diffx, atm%diffy, atm%diffx_wtr, atm%diffy_wtr, &   ! in
        atm%convdse, atm%convwtr_adv, atm%convdst, atm%convco2, &   ! out 
        atm%faxdse, atm%faxwtr, atm%faxdst, atm%faxco2, &  ! out
        atm%faydse, atm%faywtr, atm%faydst, atm%fayco2, &  ! out
        atm%fdxdse, atm%fdxwtr, atm%fdxdst, atm%fdxco2, &  ! out
        atm%fdydse, atm%fdywtr, atm%fdydst, atm%fdyco2, &  ! out
        atm%convdse_psi, atm%convdse_psi_topo)             ! out
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer .and. niter.eq.1) print *,'adifa',(time2-time1)*nstep_fast

      !-------------------------------------------------
      ! implicit (unconditionally stable) horizontal
      ! diffusion of the prognostic columns - zonal and meridional
      !-------------------------------------------------
      !$ time1 = omp_get_wtime()
      call diffuse_impl(atm%diffx, atm%diffy, atm%diffx_wtr, atm%diffy_wtr, &   ! in
        atm%ra2a, atm%hdust, &                                                                                  ! in
        atm%fdxdse, atm%fdxwtr, atm%fdxdst, atm%fdxco2, &                                                       ! inout, explicit -> realized
        atm%fdydse, atm%fdywtr, atm%fdydst, atm%fdyco2, &                                                       ! inout, explicit -> realized
        atm%tam, atm%wcon, atm%dam, atm%cam, &                                                                  ! inout
        atm%convwtr_dif)                                                                                        ! out
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer .and. niter.eq.1) print *,'diffuse_impl',(time2-time1)*nstep_fast

      convwtr_raw = atm%convwtr_adv
      !-------------------------------------------------
      ! grid-scale (2dx) checkerboard control on the convergences
      !-------------------------------------------------
      if (c_filt_conv.gt.0._wp) then
        call shapiro2dx(atm%convdse,     sqr, c_filt_conv, nord_filt_conv)
        call shapiro2dx(atm%convwtr_adv, sqr, c_filt_conv, nord_filt_conv)
        call shapiro2dx(atm%convwtr_dif, sqr, c_filt_conv, nord_filt_conv)
        if (l_dust) call shapiro2dx(atm%convdst, sqr, c_filt_conv, nord_filt_conv)
      endif
      !-------------------------------------------------
      ! polar zonal Fourier filter on the convergences: damps the zonal waves that are shorter, in metres,
      ! than the shortest wave resolved at lat_filt_conv_polar (Arakawa-Lamb taper). The 2dx Shapiro filter
      ! counts wavelengths in grid cells, so it spares the 4-7dx (100-170 km at 87.5N) polar-row noise.
      ! Applied AFTER the Shapiro filter: its meridional sweep mixes neighbouring rows and would put the
      ! shorter waves of the row equatorward back onto the filtered polar rows.
      !-------------------------------------------------
      call polar_filter_taper(atm%convdse, cost, cos(lat_filt_conv_polar*pi/180._wp), n_filt_polar)
      call polar_filter_taper(atm%convwtr_adv, cost, cos(lat_filt_conv_polar*pi/180._wp), n_filt_polar)
      call polar_filter_taper(atm%convwtr_dif, cost, cos(lat_filt_conv_polar*pi/180._wp), n_filt_polar)
      if (l_dust) call polar_filter_taper(atm%convdst, cost, cos(lat_filt_conv_polar*pi/180._wp), n_filt_polar)

      ! the advective part is what drains the column water in time_step: keep the filters from emptying it
      ! (rows mixed by the polar Fourier filter take the withheld water from the whole row)
      call limit_filt_wtr(atm%convwtr_adv, convwtr_raw, sqr, atm%wcon, atm%W_strat+wfrac_filt_min*atm%A_trop, atm%evpa, tstep, &
        max(1,nord_filt_conv), rowfull=(cost.lt.cos(lat_filt_conv_polar*pi/180._wp)))

      atm%convwtr(:,:) = atm%convwtr_adv(:,:) + atm%convwtr_dif(:,:)

      !-------------------------------------------------
      ! time step, prognostic equations for temperature, humidity and dust
      !-------------------------------------------------
      !$ time1 = omp_get_wtime()
      call time_step(atm%frst, atm%zs, atm%zsa, atm%ps, atm%psa, atm%ra2a, atm%evpa, atm%convwtr, atm%convwtr_adv, atm%wcon, atm%A_trop, atm%W_strat, atm%dtcol, atm%eke_era_clim, &   ! in
        atm%tskin, atm%convdse, atm%rb_atm, atm%sha, atm%gams, atm%gamb, atm%gamt, atm%hrm, atm%htrop, &     ! in
        atm%evp, atm%wind, atm%Cde, q2_lag, &     ! in
        atm%convdst, atm%dust_emis, atm%dust_dep, atm%hdust, &     ! in
        atm%convco2, atm%co2flx, &     ! in
        atm%dtcol_prev, &   ! inout
        atm%tam, atm%qam, atm%dam, atm%cam, atm%prc, atm%prcw, atm%prcs, atm%prc_conv, atm%prc_over, &   ! inout
        atm%q2, atm%q2a, atm%ram, atm%r2, atm%r2a, atm%tsl, atm%tlay, atm%t2, atm%t2a, atm%tskina, atm%error)  ! out
      !$ time2 = omp_get_wtime()
      !$ if(l_write_timer .and. niter.eq.1) print *,'time_Step',(time2-time1)*nstep_fast

      if (atm%error) exit

      ! CFL / diffusion stability diagnostic (per latitude; prints running max on the last sub-step)
      if (l_write_timer) call cfl_diag(l_write_timer.and.niter.eq.nstep_fast, atm%u3, atm%v3, atm%fax, atm%fay, &
        max(atm%diffx,atm%diffx_wtr), max(atm%diffy,atm%diffy_wtr))

    enddo

    !-------------------------------------------------
    ! diagnostic energy flux equator from boundary fluxes and column energy storage
    !-------------------------------------------------
    call efe_diag(atm%rb_atm, atm%sha, atm%lha, cheat, atm%tam, atm%dtcol, atm%wcon, sqr, dt_atm, &  ! in
      atm%tcol_prev, atm%wcon_prev, &  ! inout
      atm%aht_eq, atm%efe)   ! out

    ! mean precipitation over fast time steps
    atm%prc  = atm%prc/nstep_fast
    atm%prcw = atm%prcw/nstep_fast
    atm%prcs = atm%prcs/nstep_fast
    atm%prc_conv = atm%prc_conv/nstep_fast
    atm%prc_over = atm%prc_over/nstep_fast

    !-------------------------------------------------
    ! save for feedback analysis
    !-------------------------------------------------
    if (l_feedbacks .and. time_feedback_save) then
      ! save fields needed for feedback analysis in derived type fb
      call feedback_save(atm%co2, atm%tam, atm%cld, atm%hcld, atm%clot, atm%gams, atm%gamb, atm%gamt, &
        atm%htrop, atm%ttrop, atm%ram, atm%hrm, atm%hqeff, atm%wcon, atm%q2, atm%aerosol_ot, atm%aerosol_im, atm%so4, &
        atm%frst, atm%tskin, atm%t2, atm%alb_vu_s, atm%alb_vu_c, atm%alb_ir_s, atm%alb_ir_c, atm%flwr_up_sur, &
        fb)
    endif

    !-------------------------------------------------
    ! monthly mean 2m temperature of the current year (grid cell mean and over land)
    !-------------------------------------------------
    if (time_soy_atm) then
      atm%t2m_mon = 0._wp
      atm%t2m_mon_lnd = 0._wp
    endif
    atm%t2m_mon(:,:,mon) = atm%t2m_mon(:,:,mon) + sum(atm%t2*atm%frst,3)/nstep_mon_atm
    where (atm%frst(:,:,i_lnd).gt.0._wp)
      atm%t2m_mon_lnd(:,:,mon) = atm%t2m_mon_lnd(:,:,mon) + atm%t2(:,:,i_lnd)/nstep_mon_atm
    endwhere

   return

  end subroutine atm_update


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  c f l _ d i a g
  !   Purpose    :  per-latitude running-max advective Courant and diffusion
  !              :  stability numbers, to find which rows limit the fast time step
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine cfl_diag(do_print, u3, v3, fax, fay, diffx, diffy)

    implicit none

    logical,  intent(in) :: do_print
    real(wp), intent(in) :: u3(:,:,:), v3(:,:,:)
    real(wp), intent(in) :: fax(:,:,:), fay(:,:,:)
    real(wp), intent(in) :: diffx(:,:), diffy(:,:)

    integer :: i, j, k
    real(wp) :: umax, vmax, dxmax, dymax, cimax, comax, fin, fout, mass
    real(wp) :: rdse, rwtr, fbad
    logical  :: do_print_fct
    real(wp), save :: cx_max(jm) = 0._wp   ! running-max zonal advective Courant per latitude
    real(wp), save :: cy_max(jm) = 0._wp   ! running-max meridional advective Courant
    real(wp), save :: ci_max(jm) = 0._wp   ! running-max INFLOW mass Courant, dt*(mass entering the cell)/(cell mass)
    real(wp), save :: co_max(jm) = 0._wp   ! running-max OUTFLOW mass Courant, for reference only
    real(wp), save :: dx_max(jm) = 0._wp   ! running-max zonal diffusion number
    real(wp), save :: dy_max(jm) = 0._wp   ! running-max meridional diffusion number
    real(wp), save :: cm_warned = 1._wp    ! largest inflow mass Courant already warned about
    integer,  save :: ncall = 0            ! sub-steps since the FCT diagnostic was last reported
    integer,  save :: nrep  = 0            ! annual FCT reports issued so far

    ! update the per-latitude running maxima from the current sub-step
    !$omp parallel do private(i,j,k,umax,vmax,dxmax,dymax,cimax,comax,fin,fout,mass)
    do j=1,jm
      umax = 0._wp; vmax = 0._wp; dxmax = 0._wp; dymax = 0._wp; cimax = 0._wp; comax = 0._wp
      do k=1,km
        do i=1,im
          umax = max(umax, abs(u3(i,j,k)))
          vmax = max(vmax, abs(v3(i,j,k)))
          ! mass entering cell (i,j,k) through its four faces; this, not u*dt/dx and not
          ! the outflow, is the condition the advective-form donor-cell update (and with
          ! it the FCT limiter) actually needs. The outflow is carried alongside because
          ! the two differ by the level's horizontal mass divergence, which is large.
          mass = dplt(i,j,k)*sqr(i,j)
          if (mass.gt.0._wp) then
            fin  = max(0._wp,fax(i,j,k)) + max(0._wp,-fax(i+1,j,k)) &
                 + max(0._wp,fay(i,j+1,k)) + max(0._wp,-fay(i,j,k))
            fout = max(0._wp,-fax(i,j,k)) + max(0._wp,fax(i+1,j,k)) &
                 + max(0._wp,-fay(i,j+1,k)) + max(0._wp,fay(i,j,k))
            cimax = max(cimax, tstep*fin/mass)
            comax = max(comax, tstep*fout/mass)
          endif
        enddo
      enddo
      do i=1,im
        dxmax = max(dxmax, diffx(i,j)+diff_stab)   ! worst diffusivity over tracers
        dymax = max(dymax, diffy(i,j))
      enddo
      cx_max(j) = max(cx_max(j), umax*tstep/dxt(j))
      cy_max(j) = max(cy_max(j), vmax*tstep/dy)
      ci_max(j) = max(ci_max(j), cimax)
      co_max(j) = max(co_max(j), comax)
      dx_max(j) = max(dx_max(j), dxmax*tstep/dxt(j)**2)
      dy_max(j) = max(dy_max(j), dymax*tstep/dy**2)
    enddo
    !$omp end parallel do

    ! with FCT, warn as soon as the inflow mass Courant passes 1 - beyond it the low
    ! order leg is no longer a convex combination and the limiter silently falls back
    ! to upstream in the offending cells. Reported once per 5% increase, not every step.
    if (i_adv.eq.2 .and. maxval(ci_max).gt.cm_warned) then
      print '(a,f7.2,a,i3,a)', ' WARNING atm FCT: inflow mass Courant number =',maxval(ci_max), &
        ' > 1 at j =',maxloc(ci_max,1),' ; those cells revert to upstream. Increase nstep_fast.'
      cm_warned = maxval(ci_max)*1.05_wp
    endif

    ! how much of the available antidiffusion the limiter actually lets through:
    ! 1 is centred differencing, 0 is plain upstream, so 1-r is the share of the
    ! upstream numerical diffusion that FCT has failed to remove. Reported once a
    ! year, then the accumulators are reset. Part of the timer output: adifa only
    ! fills fct_acc when l_write_timer is set. The mass Courant warning above is
    ! not gated - it is the safety net that says the limiter is degrading.
    ncall = ncall + 1
    do_print_fct = l_write_timer .and. i_adv.eq.2 .and. ncall.ge.nday_year*nstep_fast
    if (do_print_fct) then
      rdse = 0._wp; rwtr = 0._wp; fbad = 0._wp
      if (sum(fct_acc(2,:,1)).gt.0._wp) rdse = sum(fct_acc(1,:,1))/sum(fct_acc(2,:,1))
      if (sum(fct_acc(2,:,2)).gt.0._wp) rwtr = sum(fct_acc(1,:,2))/sum(fct_acc(2,:,2))
      if (sum(fct_acc(4,:,1)).gt.0._wp) fbad = sum(fct_acc(3,:,1))/sum(fct_acc(4,:,1))
      print '(a,f6.3,a,f6.3,a,f6.2,a)', ' atm FCT (annual mean): antidiffusion admitted, dse =',rdse, &
        ' , water =',rwtr,' ; cells at the CFL fallback =',100._wp*fbad,' %'
      ! the latitudinal structure once, in the first year: enough to tell a fallback
      ! confined to a few orographic columns from one that has spread over the domain
      if (nrep.eq.0) then
        print '(a)', '       j   lat[deg]      C_in     C_out      r_dse     r_wtr    fCFL[%]'
        do j=1,jm
          rdse = 0._wp; rwtr = 0._wp; fbad = 0._wp
          if (fct_acc(2,j,1).gt.0._wp) rdse = fct_acc(1,j,1)/fct_acc(2,j,1)
          if (fct_acc(2,j,2).gt.0._wp) rwtr = fct_acc(1,j,2)/fct_acc(2,j,2)
          if (fct_acc(4,j,1).gt.0._wp) fbad = 100._wp*fct_acc(3,j,1)/fct_acc(4,j,1)
          print '(i8,f9.1,5f11.3)', j, fit(j)*180._wp/pi, ci_max(j), co_max(j), rdse, rwtr, fbad
        enddo
        print *
      endif
      nrep = nrep + 1
      call fct_diag_reset
      ncall = 0
    endif

    if (.not.do_print) return

    print *
    print '(a,es10.3,a)', ' ===== atm CFL / diffusion stability (running max over run), tstep =',tstep,' s ====='
    print '(a)',          '   donor-cell advection stable if Courant < 1 ; diffusion numbers Dx+Dy > 0.5 would be unstable'
    print '(a)',          '   explicitly, the implicit ADI solve is not limited by them (they show how strongly it damps)'
    print '(a)',          '   C_in is the condition the FCT limiter needs; C_out is shown only to expose the'
    print '(a)',          '   per-level horizontal mass divergence, which is balanced by the vertical mass flux.'
    print '(a)',          '   r_dse, r_wtr = share of the available antidiffusion admitted (1 = centred, 0 = upstream),'
    print '(a)',          '   fCFL = share of cells whose limiter was zeroed by the CFL fallback; all three annual means.'
    print '(a,f7.2,a,i3)','   global max Courant_x   =',maxval(cx_max),'   at j =',maxloc(cx_max,1)
    print '(a,f7.2,a,i3)','   global max Courant_y   =',maxval(cy_max),'   at j =',maxloc(cy_max,1)
    print '(a,f7.2,a,i3)','   global max Courant_in  =',maxval(ci_max),'   at j =',maxloc(ci_max,1)
    print '(a,f7.2,a,i3)','   global max Courant_out =',maxval(co_max),'   at j =',maxloc(co_max,1)
    print '(a,f7.3,a,i3)','   global max (Dx+Dy)     =',maxval(dx_max+dy_max),'   at j =',maxloc(dx_max+dy_max,1)
    print '(a)',          '       j   lat[deg]    Cadv_x    Cadv_y      C_in     C_out     Ddif_x    Ddif_y     Dx+Dy      r_dse     r_wtr    fCFL[%]'
    do j=1,jm
      rdse = 0._wp; rwtr = 0._wp; fbad = 0._wp
      if (fct_acc(2,j,1).gt.0._wp) rdse = fct_acc(1,j,1)/fct_acc(2,j,1)
      if (fct_acc(2,j,2).gt.0._wp) rwtr = fct_acc(1,j,2)/fct_acc(2,j,2)
      if (fct_acc(4,j,1).gt.0._wp) fbad = 100._wp*fct_acc(3,j,1)/fct_acc(4,j,1)
      print '(i8,f9.1,10f11.3)', j, fit(j)*180._wp/pi, cx_max(j), cy_max(j), ci_max(j), co_max(j), &
        dx_max(j), dy_max(j), dx_max(j)+dy_max(j), rdse, rwtr, fbad
    enddo
    print *

  end subroutine cfl_diag


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  a t m _ i n i t
  ! Purpose  :  initialize atm
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_init(atm,frlnd,zsa,sigoro,co2)

    implicit none

    type(atm_class) :: atm
    real(wp), intent(in) :: frlnd(:,:)
    real(wp), intent(in) :: zsa(:,:)
    real(wp), intent(in) :: sigoro(:,:)
    real(wp), intent(in) :: co2

    integer :: i, j, ja, n


    ! initialize/read atmosphere model parameters
    call atm_params_init

    ! initialize atmospheric grid
    call atm_grid_init

    ! allocate 
    call atm_alloc(atm)
    
    atm%pl = pl(:)
    atm%zl = zl(:)

    ! CO2 mass mixing ratio
    atm%cam(:,:) = co2*1.e-6_wp * 44.0095_wp/28.97_wp  ! kgCO2/kg

    if (atm_restart) then
      ! read restart file

      call atm_read_restart(trim(restart_in_dir)//"/atm_restart.nc",atm)
      ! rzs is not in the restart: isothermal T0 column until vesta's first call
      atm%rzs = max(atm%zsa,0._wp)/T0

    else
      ! initial atmosperic state without restart      
      
      atm%had_fi   = 0._wp
      atm%had_width = pi/3._wp
      atm%aslp_temp_hnday = 0._wp
      atm%aslp_temp_hnyr = 0._wp
      atm%aslp_temp_lc = 9999._wp   ! not yet initialised: set from the first call's contrast

       do i=1,im
        do j=1,jm
         ja = jm-j+1

         atm%zsa(i,j) = max(0._wp,zsa(i,ja))
         atm%sigoro(i,j) = sigoro(i,ja)
         atm%frlnd(i,j) = frlnd(i,ja)
         atm%f_ice_lake(i,j) = 0._wp
         atm%frst(i,j,:) = 0._wp   ! fixme
         atm%ra2a(i,j) = ra

         !atm%tam(i,j) = 30._wp*cost(j)+T0
         atm%tam(i,j) = tam_init*cost(j)+T0
         atm%t2a(i,j) = atm%tam(i,j)
         atm%tskina(i,j) = atm%tam(i,j)
         atm%tsl(i,j) = atm%tam(i,j)
         atm%tlay(i,j) = atm%tam(i,j)
         atm%rzs(i,j) = max(zsa(i,ja),0._wp)/T0
         atm%gams(i,j) = 5.e-3_wp
         atm%gamb(i,j) = 5.e-3_wp
         atm%gamt(i,j) = 8.e-3_wp
         atm%hrm(i,j) = 2000._wp
         atm%qam(i,j) = 0.8_wp*fqsat(atm%tam(i,j),p0)
         atm%q2a(i,j) = atm%qam(i,j)
         atm%ram(i,j) = 0.8_wp
         atm%hqeff(i,j) = 2000._wp
         atm%wcon(i,j) = 1._wp
         atm%A_trop(i,j) = 1._wp
         atm%W_strat(i,j) = 0._wp
         atm%prc(i,j) = 0._wp
         atm%prcs(i,j,:) = 0._wp
         atm%prcw(i,j,:) = 0._wp
         atm%evpa(i,j) = 0._wp
         atm%evp(i,j,:) = 0._wp
         atm%Cde(i,j,:) = 1.3e-3_wp
         atm%cld(i,j) = 0.5_wp
         atm%cld_rh(i,j) = 0.5_wp
         atm%cld_low(i,j) = 0._wp
         atm%hcld(i,j) = 4000._wp
         atm%hcld_rh(i,j) = 4000._wp
         atm%hcld_low(i,j) = 1500._wp
         atm%clot(i,j) = 1._wp
         atm%htrop(i,j) = 12.e3_wp*(1._wp+0.5_wp*cost(j))
         atm%rb_sur(i,j) = 0._wp
         atm%rb_atm(i,j) = 0._wp
         atm%eke(i,j) = 0._wp
         atm%cdif(i,j) = 0._wp
         atm%ps(i,j,:) = p0
         atm%psa(i,j) = p0
         atm%slp(i,j) = p0
         atm%aslp(i,j) = 0._wp      
         atm%aslp_sw_topo(i,j) = 0._wp
         atm%aslp_sw_eddy(i,j) = 0._wp
         atm%aslp_temp_hcoef(i,j,:) = 0._wp
         atm%aslp_temp_hacc(i,j,:) = 0._wp

         atm%winda(i,j) = 1._wp
         atm%wind(i,j,:) = 1._wp
         atm%us(i,j,:) = 0._wp
         atm%vs(i,j,:) = 0._wp
         atm%usk(i,j) = 0._wp
         atm%vsk(i,j) = 0._wp
         atm%ugb(i,j) = 0._wp
         atm%vgb(i,j) = 0._wp
         atm%uab(i,j) = 0._wp
         atm%vab(i,j) = 0._wp
         atm%wsyn(i,j) = 0._wp
         atm%t2m_mon(i,j,:) = T0+15._wp       ! first-year global mean temperature
         atm%t2m_mon_lnd(i,j,:) = T0+20._wp   ! first-year coldest month temperature over land
         atm%synsur(i,j,:) = synsurmin   ! read by usur on the first substep, before synop sets it
         atm%wcld(i,j) = 0._wp
         atm%weff(i,j) = 0._wp
         atm%woro(i,j) = 0._wp
         atm%fweff(i,j) = 0._wp
         atm%uz500(j) = 0._wp

         atm%convwtr(i,j) = 0._wp
         atm%convwtr_adv(i,j) = 0._wp
         atm%convdse(i,j) = 0._wp
         atm%psi(i,j) = 0._wp
         atm%psi_topo(i,j) = 0._wp
         atm%convdse_psi(i,j) = 0._wp
         atm%convdse_psi_topo(i,j) = 0._wp

         atm%dam(i,j) = 0._wp
         atm%hdust(i,j) = 2000._wp
         atm%dust_ot(i,j) = 0._wp
         atm%dust_load(i,j) = 0._wp 
         atm%dust_dep(i,j) = 0._wp   
         atm%dust_dep_dry(i,j) = 0._wp 
         atm%dust_dep_wet(i,j) = 0._wp 

         atm%so4(i,j) = 0._wp

         do n=1,nm
           atm%tskin(i,j,n) = atm%tam(i,j)
           atm%t2(i,j,n) = atm%tam(i,j)
           atm%q2(i,j,n) = atm%qam(i,j)
           atm%r2(i,j,n) = atm%ram(i,j)
         enddo

        enddo
       enddo        

         atm%u3 = 0._wp  
         atm%v3 = 0._wp
         atm%w3 = 0._wp
         atm%w3_nt = 0._wp

         atm%uter = 0._wp  
         atm%vter = 0._wp

         call vesta(atm%zsa, atm%zsa, atm%tam, atm%gams, atm%gamb, atm%gamt, atm%htrop, atm%ram, atm%hrm, atm%dam, atm%hdust, &  ! in
           atm%A_trop, atm%W_strat, atm%dtcol, atm%t3, atm%q3, atm%tp, atm%d3, atm%ttrop, atm%rzs)    ! out
         ! initialize column water from vesta's reconstruction: wcon = ram·A_trop + W_strat
         atm%wcon = atm%ram*atm%A_trop + atm%W_strat

    endif

    ! SO4 forcing diagnostic: not in the restart, start from the current clot (adjusts within ~10 days)
    atm%clot_nat = atm%clot
    atm%rf_so4_de = 0._wp
    atm%rf_so4_ie = 0._wp

    if (l_feedbacks) then
      call feedback_init(fb)
      call rad_kernels_init(rk)
    endif


    call monthly2daily(m0,m1,wtm0,wtm1)
    ! ERA5 all-band (6-hourly, all sub-monthly) 1000-200 hPa EKE above the surface, the reference of the model EKE (analysis/era5_eke)
    call nc_read("input/era5_eke_all_1981_2010_5x5.nc","eke_all_int_ag",eke_mon(:,jm:1:-1,1:12),start=[1,1,1],count=[im,jm,12])
    eke_mon(:,:,0)   = eke_mon(:,:,12)
    eke_mon(:,:,13)  = eke_mon(:,:,1)

    atm%t2m_glob_ann = 0._wp
    atm%dt2m_glob_ann_cum = 0._wp

    atm%error = .false.

    print*
    print*,'======================================================='
    print*,' Initialisation of ATMOSPHERE complete'
    print*,'======================================================='
    print*

  return

  end subroutine atm_init


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  a t m _ a l l o c
  ! Purpose  :  allocate all state variables 
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_alloc(atm)

    implicit none 

    type(atm_class) :: atm

     allocate(atm%pl(kmc))
     allocate(atm%zl(kmc))

     allocate(atm%solar(nday_year,24,jm))
     allocate(atm%solarm(nday_year,jm))
     allocate(atm%cosz(nday_year,24,jm))
     allocate(atm%coszm(nday_year,jm))
     allocate(atm%coszm_sw(nday_year,jm)); atm%coszm_sw = 0._wp

     allocate(atm%cam(im,jm))  
     allocate(atm%co2flx(im,jm))
     allocate(atm%C13flx(im,jm))
     allocate(atm%C14flx(im,jm))

     allocate(atm%idivide_pac_atl(jm))
     allocate(atm%idivide_atl_indpac(jm))

     allocate(atm%zs(im,jm,nm))
     allocate(atm%zsa(im,jm))
     allocate(atm%zsa_smooth(im,jm))
     allocate(atm%slope(im,jm))
     allocate(atm%slope_x(im,jm))
     allocate(atm%slope_y(im,jm))
     allocate(atm%pzsa0(im,jm))
     allocate(atm%pzsa(im,jm))
     allocate(atm%frlnd(im,jm))
     allocate(atm%frocn(im,jm))
     allocate(atm%f_ice_lake(im,jm))
     allocate(atm%sigoro(im,jm))

     allocate(atm%tam(im,jm))  
     allocate(atm%qam(im,jm))  
     allocate(atm%ram(im,jm))  
     allocate(atm%gams(im,jm)) 
     allocate(atm%gamb(im,jm)) 
     allocate(atm%gamt(im,jm)) 
     allocate(atm%dam(im,jm))  
     allocate(atm%hrm(im,jm))  
     allocate(atm%hqeff(im,jm)) 
     allocate(atm%wcon(im,jm))
     allocate(atm%A_trop(im,jm))
     allocate(atm%W_strat(im,jm))
     allocate(atm%dtcol(im,jm))
     allocate(atm%dtcol_prev(im,jm))
     ! sentinel: time_step seeds dtcol_prev from the first dtcol it sees (cold start, or a restart file
     ! without it), so the first step carries no spurious correction
     atm%dtcol_prev(:,:) = dtcol_prev_unset
     allocate(atm%tcol_prev(im,jm))
     allocate(atm%wcon_prev(im,jm))
     ! sentinel: the energy flux equator diagnostic takes its storage term from the next call on
     atm%tcol_prev(:,:) = col_prev_unset
     atm%wcon_prev(:,:) = col_prev_unset
     atm%aht_eq  = 0._wp
     atm%efe     = 0._wp
     atm%ficz    = 0._wp
     allocate(atm%mtz(jm))
     atm%mtz     = 0._wp
     allocate(atm%cld_rh(im,jm)) 
     allocate(atm%cld_low(im,jm)) 
     allocate(atm%cld(im,jm)) 
     allocate(atm%cld_dat(im,jm)) 
     allocate(atm%cld_day_dat(im,jm)) 
     allocate(atm%prc(im,jm)) 
     allocate(atm%prcw(im,jm,nm))
     allocate(atm%prcs(im,jm,nm))
     allocate(atm%prc_conv(im,jm))
     allocate(atm%prc_over(im,jm))
     allocate(atm%hcld(im,jm))
     allocate(atm%hcld_rh(im,jm))
     allocate(atm%hcld_low(im,jm))
     allocate(atm%clot(im,jm)) 
     allocate(atm%alb_cld(im,jm)) 
     allocate(atm%htrop(im,jm)) 
     allocate(atm%ptrop(jm)) 
     allocate(atm%ttrop(im,jm))  
     allocate(atm%winda(im,jm))   
     allocate(atm%wind(im,jm,nm))   
     allocate(atm%aerosol_ot(im,jm)) 
     allocate(atm%aerosol_im(im,jm)) 
     allocate(atm%so4(im,jm))
     allocate(atm%clot_nat(im,jm))
     allocate(atm%rf_so4_de(im,jm))
     allocate(atm%rf_so4_ie(im,jm))
     allocate(atm%o3(im,jm,kmc)) 

     allocate(atm%hdust(im,jm)) 
     allocate(atm%dust_load(im,jm)) 
     allocate(atm%dust_emis(im,jm)) 
     allocate(atm%dust_dep(im,jm)) 
     allocate(atm%dust_dep_dry(im,jm)) 
     allocate(atm%dust_dep_wet(im,jm)) 
     allocate(atm%dust_ot(im,jm)) 

     allocate(atm%frst(im,jm,nm))
     allocate(atm%tskin(im,jm,nm)) 
     allocate(atm%t2(im,jm,nm)) 
     allocate(atm%ra2(im,jm,nm))
     allocate(atm%q2(im,jm,nm))  
     allocate(atm%r2(im,jm,nm))   
     allocate(atm%alb_vu_s(im,jm,nm))
     allocate(atm%alb_vu_c(im,jm,nm))
     allocate(atm%alb_ir_s(im,jm,nm))
     allocate(atm%alb_ir_c(im,jm,nm))
     allocate(atm%cd(im,jm,nm)) 
     allocate(atm%cd0(im,jm,nm)) 
     allocate(atm%z0m(im,jm,nm)) 
     allocate(atm%zoro(im,jm)) 

     allocate(atm%ra2a(im,jm))
     allocate(atm%cda(im,jm))
     allocate(atm%cd0a(im,jm))
     allocate(atm%sha(im,jm))
     ! sha is set by the coupler each step, but hscales reads it and it enters a tanh, so it must
     ! not be undefined on the first call. Zero puts gam_s at the midpoint of (gams_min,
     ! the unstable limit gamb+dgams), which is harmless.
     atm%sha(:,:) = 0._wp
     allocate(atm%lha(im,jm))
     allocate(atm%evpa(im,jm))
     allocate(atm%evp(im,jm,nm))
     allocate(atm%Cde(im,jm,nm))
     allocate(atm%tskina(im,jm))
     allocate(atm%t2a(im,jm))
     allocate(atm%q2a(im,jm))
     allocate(atm%r2a(im,jm))
 
     allocate(atm%t3(im,jm,km))
     allocate(atm%q3(im,jm,km))
     allocate(atm%tp(im,jm,km)) 
     allocate(atm%d3(im,jm,km))
 
     allocate(atm%acbar(im,jm))
     allocate(atm%sin_cos_acbar(im,jm))
     allocate(atm%cos_acbar(im,jm,nm))
     allocate(atm%sin_acbar(im,jm,nm))
     allocate(atm%epsa(im,jm,nm))
     allocate(atm%slp(im,jm))
     allocate(atm%slp_dat(im,jm))
     allocate(atm%tsl_dat(im,jm))
     allocate(atm%ps(im,jm,nm))
     allocate(atm%psa(im,jm))
     allocate(atm%aslp(im,jm))
     allocate(atm%aslp_temp(im,jm))
     allocate(atm%aslp_sw_topo(im,jm))
     allocate(atm%aslp_sw_eddy(im,jm))
     allocate(atm%aslp_temp_hcoef(im,jm,2*n_slp_clim_harm+1))
     allocate(atm%aslp_temp_hacc(im,jm,2*n_slp_clim_harm+1))
     allocate(atm%aslp_temp_lc(jm))
     allocate(atm%us(im,jm,nm))
     allocate(atm%vs(im,jm,nm))
     allocate(atm%usk(im,jm))
     allocate(atm%vsk(im,jm))
     allocate(atm%ugb(im,jm))
     allocate(atm%vgb(im,jm))
     allocate(atm%uab(imc,jm))
     allocate(atm%vab(im,jmc))
     allocate(atm%taux(im,jm,nm))
     allocate(atm%tauy(im,jm,nm))
     allocate(atm%uz500(jm))
     allocate(atm%wcld(im,jm))
     allocate(atm%woro(im,jm))
     allocate(atm%wsyn(im,jm))
     allocate(atm%weff(im,jm))   
     allocate(atm%fweff(im,jm))   

     allocate(atm%ua(im,jm,km))
     allocate(atm%va(im,jm,km))
     allocate(atm%u3(im,jm,km))
     allocate(atm%v3(im,jm,km))
     allocate(atm%uter(im,jm,km))
     allocate(atm%vter(im,jm,km))
     allocate(atm%fax(imc,jm,km))
     allocate(atm%faxo(imc,jm,km))
     allocate(atm%fay(im,jmc,km))
     allocate(atm%fayo(im,jmc,km))
     allocate(atm%fac(im,jm))
     allocate(atm%fac_topo(im,jm))
     allocate(atm%psi(im,jm))
     allocate(atm%psi_topo(im,jm))
     allocate(atm%fax_psi(imc,jm,km))
     allocate(atm%fay_psi(im,jmc,km))
     allocate(atm%fax_psi_topo(imc,jm,km))
     allocate(atm%fay_psi_topo(im,jmc,km))
     allocate(atm%convdse_psi(im,jm))
     allocate(atm%convdse_psi_topo(im,jm))
     allocate(atm%w3(im,jm,kmc))
     allocate(atm%w3_nt(im,jm,kmc))

     allocate(atm%convdse(im,jm))
     allocate(atm%convwtr(im,jm))
     allocate(atm%convwtr_adv(im,jm))
     allocate(atm%convwtr_dif(im,jm))
     allocate(atm%convdst(im,jm))
     allocate(atm%convco2(im,jm))
     allocate(atm%faxdse(imc,jm))
     allocate(atm%faxwtr(imc,jm))
     allocate(atm%faxdst(imc,jm))
     allocate(atm%faxco2(imc,jm))
     allocate(atm%faydse(im,jmc))
     allocate(atm%faywtr(im,jmc))
     allocate(atm%faydst(im,jmc))
     allocate(atm%fayco2(im,jmc))
     allocate(atm%fdxdse(imc,jm))
     allocate(atm%fdxwtr(imc,jm))
     allocate(atm%fdxdst(imc,jm))
     allocate(atm%fdxco2(imc,jm))
     allocate(atm%fdydse(im,jmc))
     ! zslp reads fdydse, and adifa, which fills it, runs later in the step
     atm%fdydse(:,:) = 0._wp
     allocate(atm%fdywtr(im,jmc))
     allocate(atm%fdydst(im,jmc))
     allocate(atm%fdyco2(im,jmc))

     allocate(atm%fswr_sur(im,jm,nm))
     allocate(atm%fswr_sur_cs(im,jm,nm))
     allocate(atm%fswr_sur_cld(im,jm,nm))
     allocate(atm%flwr_dw_sur(im,jm,nm))
     allocate(atm%flwr_dw_sur_cs(im,jm,nm))
     allocate(atm%flwr_dw_sur_cld(im,jm,nm))
     allocate(atm%flwr_up_sur(im,jm,nm))

     allocate(atm%dswd_dalb_vu_cs(im,jm))
     allocate(atm%dswd_dalb_ir_cs(im,jm))
     allocate(atm%dswd_dalb_vu_cld(im,jm))
     allocate(atm%dswd_dalb_ir_cld(im,jm))
     allocate(atm%dswd_dz_ir_cs(im,jm))
     allocate(atm%dswd_dz_ir_cld(im,jm))
     allocate(atm%swr_dw_sur_vis_cs(im,jm))
     allocate(atm%swr_dw_sur_nir_cs(im,jm))
     allocate(atm%swr_dw_sur_vis_cld(im,jm))
     allocate(atm%swr_dw_sur_nir_cld(im,jm))

     allocate(atm%rb_top(im,jm))
     allocate(atm%rb_sur(im,jm))
     allocate(atm%rb_atm(im,jm))
     allocate(atm%rb_str(im,jm))     
     allocate(atm%swr_dw_top(im,jm))
     allocate(atm%swr_top(im,jm))
     allocate(atm%swr_top_cs(im,jm))
     allocate(atm%swr_top_cld(im,jm))
     allocate(atm%swr_sur(im,jm))
     allocate(atm%lwr_top(im,jm))
     allocate(atm%lwr_top_cs(im,jm))
     allocate(atm%lwr_top_cld(im,jm))
     allocate(atm%lwr_sur(im,jm))
     allocate(atm%lwr_tro(im,jm))
     allocate(atm%lwr_cld(im,jm))

     allocate(atm%tsl(im,jm))
     allocate(atm%tlay(im,jm))
     allocate(atm%rzs(im,jm))

     allocate(atm%eke_era_clim(im,jm))
     allocate(atm%eke(im,jm))
     allocate(atm%synprod(im,jm))
     allocate(atm%synsur(im,jm,nm))
     allocate(atm%t2m_mon(im,jm,nmon_year))
     allocate(atm%t2m_mon_lnd(im,jm,nmon_year))
     allocate(atm%cdif(im,jm) )    
     allocate(atm%diffx(imc,jm))
     allocate(atm%diffy(im,jmc))
     allocate(atm%diffx_wtr(imc,jm))
     allocate(atm%diffy_wtr(im,jmc))

   return

  end subroutine atm_alloc 


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  a t m _ e n d
  ! Purpose  :  deallocate all state variables 
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_end(atm)

    implicit none 

    type(atm_class) :: atm


    call atm_dealloc(atm)


   return

  end subroutine atm_end


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  a t m _ d e a l l o c
  ! Purpose  :  deallocate all state variables 
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_dealloc(atm)

    implicit none 

    type(atm_class) :: atm

     deallocate(atm%solar)
     deallocate(atm%solarm)
     deallocate(atm%cosz)
     deallocate(atm%coszm)
     deallocate(atm%coszm_sw)

     deallocate(atm%cam)  
     deallocate(atm%co2flx)
     deallocate(atm%C13flx)
     deallocate(atm%C14flx)

     deallocate(atm%idivide_pac_atl)
     deallocate(atm%idivide_atl_indpac)

     deallocate(atm%zs)
     deallocate(atm%zsa)
     deallocate(atm%zsa_smooth)
     deallocate(atm%slope)
     deallocate(atm%slope_x)
     deallocate(atm%slope_y)
     deallocate(atm%pzsa0)
     deallocate(atm%pzsa)
     deallocate(atm%frlnd)
     deallocate(atm%frocn)
     deallocate(atm%f_ice_lake)
     deallocate(atm%sigoro)

     deallocate(atm%tam)  
     deallocate(atm%qam)  
     deallocate(atm%ram)  
     deallocate(atm%gams) 
     deallocate(atm%gamb) 
     deallocate(atm%gamt) 
     deallocate(atm%dam)  
     deallocate(atm%hrm)  
     deallocate(atm%hqeff) 
     deallocate(atm%wcon)
     deallocate(atm%A_trop)
     deallocate(atm%W_strat)
     deallocate(atm%dtcol)
     deallocate(atm%dtcol_prev)
     deallocate(atm%tcol_prev)
     deallocate(atm%mtz)
     deallocate(atm%wcon_prev)
     deallocate(atm%cld_rh) 
     deallocate(atm%cld_low) 
     deallocate(atm%cld) 
     deallocate(atm%cld_dat) 
     deallocate(atm%cld_day_dat) 
     deallocate(atm%prc) 
     deallocate(atm%prcw)
     deallocate(atm%prcs)
     deallocate(atm%prc_conv)
     deallocate(atm%prc_over)
     deallocate(atm%hcld)
     deallocate(atm%hcld_rh)
     deallocate(atm%hcld_low)
     deallocate(atm%clot) 
     deallocate(atm%alb_cld) 
     deallocate(atm%htrop) 
     deallocate(atm%ptrop) 
     deallocate(atm%ttrop)  
     deallocate(atm%winda)   
     deallocate(atm%wind)   
     deallocate(atm%aerosol_ot) 
     deallocate(atm%aerosol_im) 
     deallocate(atm%so4) 
     deallocate(atm%clot_nat)
     deallocate(atm%rf_so4_de)
     deallocate(atm%rf_so4_ie)
     deallocate(atm%o3) 

     deallocate(atm%hdust) 
     deallocate(atm%dust_load) 
     deallocate(atm%dust_emis) 
     deallocate(atm%dust_dep) 
     deallocate(atm%dust_dep_dry) 
     deallocate(atm%dust_dep_wet) 
     deallocate(atm%dust_ot) 

     deallocate(atm%frst)
     deallocate(atm%t2) 
     deallocate(atm%tskin) 
     deallocate(atm%ra2)
     deallocate(atm%q2)  
     deallocate(atm%r2)   
     deallocate(atm%alb_vu_s)
     deallocate(atm%alb_vu_c)
     deallocate(atm%alb_ir_s)
     deallocate(atm%alb_ir_c)
     deallocate(atm%cd) 
     deallocate(atm%cd0)
     deallocate(atm%z0m) 
     deallocate(atm%zoro) 

     deallocate(atm%ra2a)
     deallocate(atm%cda)
     deallocate(atm%cd0a)
     deallocate(atm%sha)
     deallocate(atm%lha)
     deallocate(atm%evpa)
     deallocate(atm%evp)
     deallocate(atm%Cde)
     deallocate(atm%tskina)
     deallocate(atm%t2a)
     deallocate(atm%q2a)
     deallocate(atm%r2a)
 
     deallocate(atm%t3)
     deallocate(atm%q3)
     deallocate(atm%tp) 
     deallocate(atm%d3)
 
     deallocate(atm%acbar)
     deallocate(atm%sin_cos_acbar)
     deallocate(atm%cos_acbar)
     deallocate(atm%sin_acbar)
     deallocate(atm%epsa)
     deallocate(atm%slp)
     deallocate(atm%slp_dat)
     deallocate(atm%tsl_dat)
     deallocate(atm%ps)
     deallocate(atm%psa)
     deallocate(atm%aslp)
     deallocate(atm%aslp_temp)
     deallocate(atm%aslp_sw_topo)
     deallocate(atm%aslp_sw_eddy)
     deallocate(atm%aslp_temp_hcoef)
     deallocate(atm%aslp_temp_hacc)
     deallocate(atm%aslp_temp_lc)
     deallocate(atm%us)
     deallocate(atm%vs)
     deallocate(atm%usk)
     deallocate(atm%vsk)
     deallocate(atm%ugb)
     deallocate(atm%vgb)
     deallocate(atm%uab)
     deallocate(atm%vab)
     deallocate(atm%taux)
     deallocate(atm%tauy)
     deallocate(atm%uz500)
     deallocate(atm%wcld)
     deallocate(atm%woro)
     deallocate(atm%wsyn)
     deallocate(atm%weff)   
     deallocate(atm%fweff)   

     deallocate(atm%ua)
     deallocate(atm%va)
     deallocate(atm%u3)
     deallocate(atm%v3)
     deallocate(atm%w3)
     deallocate(atm%w3_nt)
     deallocate(atm%uter)
     deallocate(atm%vter)
     deallocate(atm%fax)
     deallocate(atm%faxo)
     deallocate(atm%fay)
     deallocate(atm%fayo)
     deallocate(atm%fac)
     deallocate(atm%fac_topo)
     deallocate(atm%psi)
     deallocate(atm%psi_topo)
     deallocate(atm%fax_psi)
     deallocate(atm%fay_psi)
     deallocate(atm%fax_psi_topo)
     deallocate(atm%fay_psi_topo)
     deallocate(atm%convdse_psi)
     deallocate(atm%convdse_psi_topo)
     deallocate(atm%diffx)
     deallocate(atm%diffy)
     deallocate(atm%diffx_wtr)
     deallocate(atm%diffy_wtr)

     deallocate(atm%convdse)
     deallocate(atm%convwtr)
     deallocate(atm%convwtr_adv)
     deallocate(atm%convwtr_dif)
     deallocate(atm%convdst)
     deallocate(atm%convco2)
     deallocate(atm%faxdse)
     deallocate(atm%faxwtr)
     deallocate(atm%faxdst)
     deallocate(atm%faxco2)
     deallocate(atm%faydse)
     deallocate(atm%faywtr)
     deallocate(atm%faydst)
     deallocate(atm%fayco2)
     deallocate(atm%fdxdse)
     deallocate(atm%fdxwtr)
     deallocate(atm%fdxdst)
     deallocate(atm%fdxco2)
     deallocate(atm%fdydse)
     deallocate(atm%fdywtr)
     deallocate(atm%fdydst)
     deallocate(atm%fdyco2)

     deallocate(atm%fswr_sur)
     deallocate(atm%fswr_sur_cs)
     deallocate(atm%fswr_sur_cld)
     deallocate(atm%flwr_dw_sur)
     deallocate(atm%flwr_dw_sur_cs)
     deallocate(atm%flwr_dw_sur_cld)
     deallocate(atm%flwr_up_sur)

     deallocate(atm%dswd_dalb_vu_cs)
     deallocate(atm%dswd_dalb_ir_cs)
     deallocate(atm%dswd_dalb_vu_cld)
     deallocate(atm%dswd_dalb_ir_cld)
     deallocate(atm%dswd_dz_ir_cs)
     deallocate(atm%dswd_dz_ir_cld)
     deallocate(atm%swr_dw_sur_vis_cs)
     deallocate(atm%swr_dw_sur_nir_cs)
     deallocate(atm%swr_dw_sur_vis_cld)
     deallocate(atm%swr_dw_sur_nir_cld)

     deallocate(atm%rb_top)
     deallocate(atm%rb_sur)
     deallocate(atm%rb_atm)
     deallocate(atm%rb_str)     
     deallocate(atm%swr_dw_top)
     deallocate(atm%swr_top)
     deallocate(atm%swr_top_cs)
     deallocate(atm%swr_top_cld)
     deallocate(atm%swr_sur)
     deallocate(atm%lwr_top)
     deallocate(atm%lwr_top_cs)
     deallocate(atm%lwr_top_cld)
     deallocate(atm%lwr_sur)
     deallocate(atm%lwr_tro)
     deallocate(atm%lwr_cld)

     deallocate(atm%tsl)
     deallocate(atm%tlay)
     deallocate(atm%rzs)

     deallocate(atm%eke_era_clim)
     deallocate(atm%eke)
     deallocate(atm%synprod)
     deallocate(atm%synsur)
     deallocate(atm%t2m_mon)
     deallocate(atm%t2m_mon_lnd)
     deallocate(atm%cdif)    

   return

  end subroutine atm_dealloc 


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  a t m _ w r i t e _ r e s t a r t
  ! Purpose  :  Write restart netcdf file 
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_write_restart(fnm,atm)

    implicit none

    character (len=*) :: fnm
    type(atm_class) :: atm


    call nc_create(fnm)
    call nc_write_dim(fnm,"lon",x=lon,axis="x")
    call nc_write_dim(fnm,"lat",x=lat,axis="y")
    call nc_write_dim(fnm,"nm",x=1,dx=1,nx=nm)
    call nc_write_dim(fnm,"plev",x=pl(1:km),axis="z")
    call nc_write_dim(fnm,"plevc",x=pl(1:kmc),axis="z")
    call nc_write_dim(fnm,"latc",x=1,dx=1,nx=jmc)
    call nc_write_dim(fnm,"x",x=[1])
    call nc_write_dim(fnm,"mon",x=1,dx=1,nx=nmon_year)
    call nc_write_dim(fnm,"nharm",x=1,dx=1,nx=2*n_slp_clim_harm+1)

    call nc_write(fnm,"had_fi   ",     atm%had_fi   ,     dim1="x",  long_name="",units="")
    call nc_write(fnm,"had_width",     atm%had_width,     dim1="x",  long_name="",units="")

    call nc_write(fnm,"tam      ",     atm%tam      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"t2a      ",     atm%t2a      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"tskina   ",     atm%tskina   ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"t2       ",     atm%t2       ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"tskin    ",     atm%tskin    ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"tsl      ",     atm%tsl      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"tlay     ",     atm%tlay     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"gams     ",     atm%gams     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"gamb     ",     atm%gamb     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"gamt     ",     atm%gamt     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"hrm      ",     atm%hrm      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"qam      ",     atm%qam      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"q2a      ",     atm%q2a      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"q2       ",     atm%q2       ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"ram      ",     atm%ram      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"r2       ",     atm%r2       ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"r2a      ",     atm%r2a      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"hqeff    ",     atm%hqeff    ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"wcon     ",     atm%wcon     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"prc      ",     atm%prc      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"cld      ",     atm%cld      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"cld_rh   ",     atm%cld_rh   ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"cld_low  ",     atm%cld_low  ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"hcld     ",     atm%hcld     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"clot     ",     atm%clot     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"dam      ",     atm%dam      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"hdust    ",     atm%hdust    ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"dust_ot  ",     atm%dust_ot  ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"so4      ",     atm%so4      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"htrop    ",     atm%htrop    ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"ttrop    ",     atm%ttrop    ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"rb_sur   ",     atm%rb_sur   ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"eke      ",     atm%eke      ,     dims=["lon","lat"],long_name="eddy kinetic energy",units="m2/s2")
    call nc_write(fnm,"cdif     ",     atm%cdif     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"slp      ",     atm%slp      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"ps       ",     atm%ps       ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"aslp     ",     atm%aslp     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"aslp_temp_hcoef",atm%aslp_temp_hcoef,dims=["lon  ","lat  ","nharm"],long_name="",units="")
    call nc_write(fnm,"aslp_temp_hacc",atm%aslp_temp_hacc,dims=["lon  ","lat  ","nharm"],long_name="",units="")
    call nc_write(fnm,"aslp_temp_hnday",atm%aslp_temp_hnday,dim1="x",long_name="",units="")
    call nc_write(fnm,"aslp_temp_hnyr",atm%aslp_temp_hnyr,dim1="x",long_name="",units="")
    call nc_write(fnm,"aslp_temp_lc",atm%aslp_temp_lc,dims=["lat"],long_name="",units="K")
    call nc_write(fnm,"winda    ",     atm%winda    ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"wind     ",     atm%wind     ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"us       ",     atm%us       ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"vs       ",     atm%vs       ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"usk      ",     atm%usk      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"vsk      ",     atm%vsk      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"uz500    ",     atm%uz500    ,     dims=["lat"],long_name="",units="")
    call nc_write(fnm,"wsyn     ",     atm%wsyn     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"woro     ",     atm%woro     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"wcld     ",     atm%wcld     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"weff     ",     atm%weff     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"fweff    ",     atm%fweff    ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"convdse  ",     atm%convdse  ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"convwtr  ",     atm%convwtr  ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"ra2a     ",     atm%ra2a     ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"frlnd    ",     atm%frlnd    ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"f_ice_lake ",   atm%f_ice_lake,    dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"frst     ",     atm%frst     ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"Cde      ",     atm%Cde      ,     dims=["lon","lat","nm "],long_name="",units="")
    call nc_write(fnm,"efe      ",     atm%efe      ,     dim1="x",  long_name="energy flux equator",units="deg")
    call nc_write(fnm,"ficz     ",     atm%ficz     ,     dim1="x",  long_name="ITCZ latitude of the meridional cell geometry",units="rad")
    call nc_write(fnm,"fdydse   ",     atm%fdydse   ,     dims=["lon ","latc"],long_name="meridional diffusive DSE flux, read by zslp before adifa",units="kg/s*K")
    call nc_write(fnm,"tcol_prev",     atm%tcol_prev,     dims=["lon","lat"],long_name="column temperature tam+dtcol at the previous step",units="K")
    call nc_write(fnm,"wcon_prev",     atm%wcon_prev,     dims=["lon","lat"],long_name="column water at the previous step",units="kg/m2")
    call nc_write(fnm,"dtcol_prev",    atm%dtcol_prev,    dims=["lon","lat"],long_name="dtcol at the previous step",units="K")
    call nc_write(fnm,"zsa      ",     atm%zsa      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"psa      ",     atm%psa      ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"sigoro   ",     atm%sigoro   ,     dims=["lon","lat"],long_name="",units="")
    call nc_write(fnm,"u3      ",     atm%u3      ,     dims=["lon ","lat ","plev"],long_name="",units="")
    call nc_write(fnm,"v3      ",     atm%v3      ,     dims=["lon ","lat ","plev"],long_name="",units="")
    call nc_write(fnm,"w3      ",     atm%w3      ,     dims=["lon  ","lat  ","plevc"],long_name="",units="")
    call nc_write(fnm,"t3      ",     atm%t3      ,     dims=["lon ","lat ","plev"],long_name="",units="")
    call nc_write(fnm,"tp      ",     atm%tp      ,     dims=["lon ","lat ","plev"],long_name="",units="")
    call nc_write(fnm,"q3      ",     atm%q3      ,     dims=["lon ","lat ","plev"],long_name="",units="")
    call nc_write(fnm,"d3      ",     atm%d3      ,     dims=["lon ","lat ","plev"],long_name="",units="")
    ! read before they are recomputed on the first step: z3 by zslp (before vesta), synsur by usur (before synop)
    call nc_write(fnm,"z3",            z3,                dims=["lon ","lat ","plev"],long_name="geometric height of the layer centres, from vesta",units="m")
    call nc_write(fnm,"z3l",           z3l,               dims=["lon  ","lat  ","plevc"],long_name="geometric height of the level interfaces, from vesta",units="m")
    call nc_write(fnm,"synsur",        atm%synsur,        dims=["lon","lat","nm "],long_name="synoptic surface wind speed",units="m/s")
    call nc_write(fnm,"t2m_mon",       atm%t2m_mon,       dims=["lon","lat","mon"],long_name="monthly mean 2m temperature",units="K")
    call nc_write(fnm,"t2m_mon_lnd",   atm%t2m_mon_lnd,   dims=["lon","lat","mon"],long_name="monthly mean 2m temperature over land",units="K")


   return

  end subroutine atm_write_restart


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  a t m _ r e a d _ r e s t a r t
  ! Purpose  :  read restart netcdf file 
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_read_restart(fnm,atm)

    implicit none

    character (len=*) :: fnm
    type(atm_class) :: atm


    call nc_read(fnm,"had_fi   ",     atm%had_fi   )
    call nc_read(fnm,"had_width",     atm%had_width)

    call nc_read(fnm,"tam      ",     atm%tam     ) 
    call nc_read(fnm,"t2a      ",     atm%t2a     ) 
    call nc_read(fnm,"t2       ",     atm%t2      ) 
    call nc_read(fnm,"tskina   ",     atm%tskina  ) 
    call nc_read(fnm,"tskin    ",     atm%tskin   ) 
    call nc_read(fnm,"tsl      ",     atm%tsl     ) 
    ! sea level-500 hPa layer-mean temperature (named tsksl in older restarts; recomputed at the first step)
    if (nc_exists_var(fnm,"tlay")) then
      call nc_read(fnm,"tlay",     atm%tlay    )
    else if (nc_exists_var(fnm,"tsksl")) then
      call nc_read(fnm,"tsksl",    atm%tlay    )
    else
      atm%tlay = atm%tam
    endif
    call nc_read(fnm,"gams     ",     atm%gams    ) 
    call nc_read(fnm,"gamb     ",     atm%gamb    ) 
    call nc_read(fnm,"gamt     ",     atm%gamt    ) 
    call nc_read(fnm,"hrm      ",     atm%hrm     ) 
    call nc_read(fnm,"qam      ",     atm%qam     ) 
    call nc_read(fnm,"q2a      ",     atm%q2a     ) 
    call nc_read(fnm,"q2       ",     atm%q2      ) 
    call nc_read(fnm,"ram      ",     atm%ram     ) 
    call nc_read(fnm,"r2       ",     atm%r2      ) 
    call nc_read(fnm,"r2a      ",     atm%r2a     ) 
    call nc_read(fnm,"hqeff    ",     atm%hqeff   ) 
    call nc_read(fnm,"wcon     ",     atm%wcon    )
    call nc_read(fnm,"prc      ",     atm%prc     )
    call nc_read(fnm,"cld      ",     atm%cld     ) 
    call nc_read(fnm,"cld_rh   ",     atm%cld_rh  ) 
    call nc_read(fnm,"cld_low  ",     atm%cld_low ) 
    call nc_read(fnm,"hcld     ",     atm%hcld    ) 
    call nc_read(fnm,"clot     ",     atm%clot    ) 
    call nc_read(fnm,"dam      ",     atm%dam     ) 
    call nc_read(fnm,"hdust    ",     atm%hdust   ) 
    call nc_read(fnm,"dust_ot  ",     atm%dust_ot ) 
    call nc_read(fnm,"so4      ",     atm%so4     ) 
    call nc_read(fnm,"htrop    ",     atm%htrop   ) 
    call nc_read(fnm,"ttrop    ",     atm%ttrop   ) 
    call nc_read(fnm,"rb_sur   ",     atm%rb_sur  ) 
    if (nc_exists_var(fnm,"eke")) then
      call nc_read(fnm,"eke",atm%eke)
    else
      ! old restart: synoptic energy sam = 2*EKE
      call nc_read(fnm,"sam",atm%eke)
      atm%eke = 0.5_wp*atm%eke
    endif
    call nc_read(fnm,"cdif     ",     atm%cdif    ) 
    call nc_read(fnm,"slp      ",     atm%slp     ) 
    call nc_read(fnm,"ps       ",     atm%ps      ) 
    call nc_read(fnm,"aslp     ",     atm%aslp    ) 
    ! seasonal climatology of aslp_temp (c_slp_clim_f<1); restarted from scratch if absent or with another n_slp_clim_harm
    atm%aslp_temp_hcoef = 0._wp
    atm%aslp_temp_hacc  = 0._wp
    atm%aslp_temp_hnday = 0._wp
    atm%aslp_temp_hnyr  = 0._wp
    if (nc_exists_var(fnm,"aslp_temp_hcoef")) then
      if (nc_size(fnm,"nharm").eq.2*n_slp_clim_harm+1) then
        call nc_read(fnm,"aslp_temp_hcoef",atm%aslp_temp_hcoef)
        call nc_read(fnm,"aslp_temp_hacc",atm%aslp_temp_hacc)
        call nc_read(fnm,"aslp_temp_hnday",atm%aslp_temp_hnday)
        call nc_read(fnm,"aslp_temp_hnyr",atm%aslp_temp_hnyr)
      endif
    endif
    ! land contrast weighting the upstream shift of aslp_temp; re-initialised from the first call if absent
    atm%aslp_temp_lc = 9999._wp
    if (nc_exists_var(fnm,"aslp_temp_lc")) call nc_read(fnm,"aslp_temp_lc",atm%aslp_temp_lc)
    call nc_read(fnm,"winda    ",     atm%winda   ) 
    call nc_read(fnm,"wind     ",     atm%wind    ) 
    call nc_read(fnm,"us       ",     atm%us      ) 
    call nc_read(fnm,"vs       ",     atm%vs      ) 
    call nc_read(fnm,"usk      ",     atm%usk     ) 
    call nc_read(fnm,"vsk      ",     atm%vsk     ) 
    call nc_read(fnm,"uz500    ",     atm%uz500   ) 
    call nc_read(fnm,"wsyn     ",     atm%wsyn    ) 
    call nc_read(fnm,"woro     ",     atm%woro    ) 
    call nc_read(fnm,"wcld     ",     atm%wcld    ) 
    call nc_read(fnm,"weff     ",     atm%weff    ) 
    call nc_read(fnm,"fweff    ",     atm%fweff   ) 
    call nc_read(fnm,"convdse  ",     atm%convdse ) 
    call nc_read(fnm,"convwtr  ",     atm%convwtr ) 
    call nc_read(fnm,"ra2a     ",     atm%ra2a    ) 
    call nc_read(fnm,"frlnd    ",     atm%frlnd   ) 
    call nc_read(fnm,"f_ice_lake   ",     atm%f_ice_lake  ) 
    call nc_read(fnm,"frst     ",     atm%frst    )
    if (nc_exists_var(fnm,"Cde")) then
      call nc_read(fnm,"Cde",atm%Cde)
    else
      atm%Cde = 1.3e-3_wp
    endif
    if (nc_exists_var(fnm,"tcol_prev")) then
      call nc_read(fnm,"efe",       atm%efe      )
      call nc_read(fnm,"tcol_prev", atm%tcol_prev)
      call nc_read(fnm,"wcon_prev", atm%wcon_prev)
    endif
    if (nc_exists_var(fnm,"dtcol_prev")) then
      call nc_read(fnm,"dtcol_prev", atm%dtcol_prev)
    endif
    ! used by azslp/zslp on the first step, before zslp/adifa set them
    if (nc_exists_var(fnm,"ficz")) then
      call nc_read(fnm,"ficz",   atm%ficz  )
    endif
    if (nc_exists_var(fnm,"fdydse")) then
      call nc_read(fnm,"fdydse", atm%fdydse)
    endif
    call nc_read(fnm,"zsa      ",     atm%zsa     ) 
    call nc_read(fnm,"psa      ",     atm%psa     ) 
    call nc_read(fnm,"sigoro   ",     atm%sigoro  ) 
    call nc_read(fnm,"u3       ",     atm%u3      ) 
    call nc_read(fnm,"v3       ",     atm%v3      ) 
    call nc_read(fnm,"w3       ",     atm%w3      ) 
    call nc_read(fnm,"t3       ",     atm%t3      ) 
    call nc_read(fnm,"tp       ",     atm%tp      ) 
    call nc_read(fnm,"q3       ",     atm%q3      ) 
    call nc_read(fnm,"d3       ",     atm%d3      ) 
    call nc_read(fnm,"z3",          z3 )
    call nc_read(fnm,"z3l",         z3l)
    call nc_read(fnm,"synsur",      atm%synsur)
    call nc_read(fnm,"t2m_mon",     atm%t2m_mon)
    call nc_read(fnm,"t2m_mon_lnd", atm%t2m_mon_lnd)

    print *,'read restart file ',fnm

   return

  end subroutine atm_read_restart


end module atm_model


