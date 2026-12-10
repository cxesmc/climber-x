!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : a t m _ g r i d
!
!  Purpose : definition of atmospheric grid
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
module atm_grid

  use atm_params, only : wp
  use nml, only : nml_read
  use constants, only : pi, r_earth, omega, g, Rd, T0
  use climber_grid, only: ni, nj, dlat
  use control, only : out_dir
  use atm_params, only : atm_mass, hatm, amas, ra, hcld_base, fcormin, i_fcorg
  use atm_params, only : l_p0_var, p0, ps0, cp, p_top_adv, p_top_ugb_eq, lat_top_ugb_eq, p_top_diff, c_diff_depth, diff_depth_min
  use smooth_atm_mod, only : smooth2

  implicit none

  integer, parameter :: im = ni
  integer, parameter :: jm = nj
  integer, parameter :: imc = im+1
  integer, parameter :: jmc = jm+1
  integer, parameter :: jeq=jm/2
  integer, parameter :: jpn=jm/6
  integer, parameter :: jtn=jm/3
  integer, parameter :: jts=jm*2/3
  integer, parameter :: jps=jm*5/6
  integer :: km
  integer :: kmc
  integer, parameter :: nm = 5  !! number of macro surface types
  !! index of surface types
  integer, parameter :: i_ocn = 1
  integer, parameter :: i_sic = 2
  integer, parameter :: i_lnd = 3
  integer, parameter :: i_ice = 4  
  integer, parameter :: i_lake = 5
  real(wp) :: zsa_scale
  real(wp) :: zsa_scale_dyn
  integer :: nsmooth_zsa
  integer :: llwr
  integer :: nlwr1
  integer :: nlwr2
  integer :: nlwr3
  integer :: nlwr4
  integer :: llwr1
  integer :: llwr2
  integer :: llwr3
  integer :: llwr4
      
  real(wp) :: fit(jm)
  real(wp) :: fiu(jmc)
  real(wp) :: thetat(jm)
  real(wp) :: cost(jm)
  real(wp) :: sint(jm)
  real(wp) :: costhetat(jm)
  real(wp) :: sinthetat(jm)
  real(wp) :: signf(jm)
  real(wp) :: cosu(jmc)
  real(wp) :: sinu(jmc)      
  real(wp) :: dxt(jm)
  real(wp) :: dxtg(jm)    !! m, zonal spacing of cell means for gradients (area-mean cos(lat) of the row)
  real(wp) :: dxu(jmc)
  real(wp) :: sqr(im,jm)
  real(wp) :: esqr      !! Earth surface area
  real(wp) :: dy
  real(wp) :: aim
 
  real(wp) :: fcort(jm)
  real(wp) :: fcorg(jm)      !! s, the reciprocal-Coriolis factor of the geostrophic PBL wind, see i_fcorg
  real(wp) :: fcorta_sqrt(jm)
  real(wp) :: fcorta(jm)
  real(wp) :: fcorua(jmc)
       
  real(wp) :: plx(imc,jm)
  real(wp) :: plx_trop(imc,jm)   !! tropospheric (k<=km-2) zonal column mass
  integer  :: kdif_top           !! highest layer with macro-diffusion, the layer holding p_top_diff
  real(wp) :: plx_dif(imc,jm)    !! tropospheric zonal column mass weighted by the vertical profile of the diffusivity, for implicit zonal diffusion
  real(wp) :: plx_dif0(imc,jm)   !! the same without the eddy-depth weights (c_diff_depth): column mass of the stabilisation diffusivity diff_stab
  real(wp) :: ply(im,jmc)
  real(wp) :: ply_trop(im,jmc)   !! tropospheric (k<=km-2) meridional column mass
  real(wp) :: ply_dif(im,jmc)    !! tropospheric meridional column mass weighted by the vertical profile of the diffusivity, for implicit meridional diffusion
  integer :: k1(im,jm)  
  integer :: kweff(im,jm)  !! k-index for effective vertical velocity leve (w-grid)
  integer :: k1000
  integer :: k900
  integer :: k850
  integer :: k700
  integer :: k500
  integer :: k300
  integer :: k_dse_lo
  integer :: k_dse_up

  real(wp), allocatable :: pl(:)
  real(wp), allocatable :: dpl(:)
  real(wp), allocatable :: rdpl(:)   ! 1/dpl
  real(wp), allocatable :: ftop(:)   !! fraction of each layer below p_top_adv, the top of the geostrophic and thermal wind mass fluxes
  real(wp), allocatable :: ftopg(:,:) !! (jm,km) fraction of each layer below the top of the geostrophic (ugb,vgb) mass flux, see p_top_ugb_eq
  real(wp), allocatable :: zl(:)
  real(wp), allocatable :: zc(:)
  real(wp), allocatable :: z3(:,:,:)    !! m, geometric height of the layer centres (pressure exp(-zc/hatm)*p0) from the hypsometric equation, set by vesta
  real(wp), allocatable :: z3l(:,:,:)   !! m, the same for the level interfaces zl (kmc levels)
  real(wp), allocatable :: cheat(:,:)    !! column heat capacity, J/m2/K; see atm_grid_update
  real(wp), allocatable :: dplt(:,:,:)   !! layer mass at T-points, kg/m2 (dplx/dply are face quantities); used as the cell mass by the FCT advection
  real(wp), allocatable :: dplx(:,:,:)
  real(wp), allocatable :: dply(:,:,:)
  real(wp), allocatable :: dplx_dif(:,:,:)   !! zonal face layer mass of the macro-diffusion (above the face surface, below p_top_diff)
  real(wp), allocatable :: dply_dif(:,:,:)   !! meridional face layer mass of the macro-diffusion
  real(wp), allocatable :: dplx_dif0(:,:,:)  !! zonal face layer mass of the macro-diffusion before the eddy-depth weights (c_diff_depth)
  real(wp), allocatable :: dply_dif0(:,:,:)  !! meridional face layer mass of the macro-diffusion before the eddy-depth weights
  real(wp) :: hdif_c(jm)                     !! m, Charney depth h_C of the latitude rows (c_diff_depth > 0), diagnostic
  real(wp), allocatable :: dplxo(:,:,:)
  real(wp), allocatable :: dplyo(:,:,:)
  integer, allocatable :: kplxo(:,:)
  integer, allocatable :: kplyo(:,:)
  real(wp), allocatable :: exp_zc(:)

contains

  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  a t m _ g r i d _ i n i t 
  !   Purpose    :  initialize atmospheric grid
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_grid_init

    implicit none

    integer :: i, j, k
    real(wp) :: fcortp, fcorup, cosm, ptopg
    character(len=256) :: fnm


    fnm = trim(out_dir)//"/atm_par.nml"
    call nml_read(fnm,"atm_par","llwr",llwr)
    call nml_read(fnm,"atm_par","km",km)
    call nml_read(fnm,"atm_par","zsa_scale",zsa_scale)
    call nml_read(fnm,"atm_par","zsa_scale_dyn",zsa_scale_dyn)
    call nml_read(fnm,"atm_par","nsmooth_zsa",nsmooth_zsa)
    kmc = km+1

    ! allocate
    allocate(pl(kmc))
    allocate(dpl(km))
    allocate(rdpl(km))
    allocate(ftop(km))
    allocate(ftopg(jm,km))
    allocate(zl(kmc))
    allocate(zc(km))
    allocate(z3(im,jm,km))
    allocate(z3l(im,jm,kmc))
    allocate(cheat(im,jm))
    allocate(dplt(im,jm,km))
    allocate(dplx(im,jm,km))
    allocate(dply(im,jm,km))
    allocate(dplx_dif(im,jm,km))
    allocate(dply_dif(im,jm,km))
    allocate(dplx_dif0(im,jm,km))
    allocate(dply_dif0(im,jm,km))
    allocate(dplxo(im,jm,km))
    allocate(dplyo(im,jm,km))
    allocate(kplxo(im,jm))
    allocate(kplyo(im,jm))
    allocate(exp_zc(km))

    ! read pressure levels from namelist
    call nml_read(fnm,"atm_par","pl",pl)

    ! layers for longwave radiation
    if (mod(llwr,5).ne.0) then
      print *,'abort llwr is not a multiple of 5'
      stop
    endif      
    nlwr1 = llwr/5*2 
    nlwr2 = llwr/5 
    nlwr3 = llwr/5 
    nlwr4 = llwr/5 
    llwr1 = nlwr1
    llwr2 = llwr1+nlwr2
    llwr3 = llwr2+nlwr3
    llwr4 = llwr3+nlwr4 
    if (llwr4.ne.llwr) then
      print *,'abort llwr4 ne llwr'
      stop
    endif       

    ! grid size and area   

    aim = 1._wp/im   

    dy = pi*r_earth/jm

    do j=1,jm
      fit(j) = pi*(90._wp+dlat/2._wp-dlat*j)/180._wp
      thetat(j) = pi/2.-fit(j)
      cost(j) = cos(fit(j))
      sint(j) = sin(fit(j))
      costhetat(j) = cos(thetat(j))
      sinthetat(j) = sin(thetat(j))
      dxt(j) = dy*cost(j)
    enddo

    do j=1,jmc
      fiu(j) = pi*(90._wp+dlat-dlat*j)/180._wp
      cosu(j) = cos(fiu(j))
      sinu(j) = sin(fiu(j))       
      dxu(j) = dy*cosu(j)
    enddo

    ! Grid spacing for gradients of cell means. The mean of a field that is linear across the pole,
    ! T = a*R*cos(lat)*cos(lon), over a row is a*R*<cos(lat)>*cos(lon), with <cos(lat)> the area mean
    ! of cos(lat) over the row (the distance of the row centroid from the axis), not cos at the cell
    ! centre. A zonal difference of cell means therefore has to be divided by dy*<cos(lat)>, which is
    ! 1.33x dxt on the polar rows, 1.04x on the next rows and 1 elsewhere.
    ! dxt itself stays the geometric cell width used for areas, face lengths and fluxes.
    do j=1,jm
      ! <cos(lat)> = int cos^2 dlat / int cos dlat over the row
      cosm = ((fiu(j)-fiu(j+1))/2._wp + (sin(2._wp*fiu(j))-sin(2._wp*fiu(j+1)))/4._wp) / (sinu(j)-sinu(j+1))
      dxtg(j) = dy*cosm
    enddo

    do j=1,jm
      do i=1,im
        sqr(i,j) = dxt(j)*dy
      enddo

      if (j.le.jm/2) then
        signf(j) = 1._wp
      else
        signf(j) = -1._wp
      endif

    enddo 

    esqr = 0._wp
    do i=1,im
      do j=1,jm
        esqr = esqr+sqr(i,j)
      enddo
    enddo

    ! Coriolis parameter

    do j=1,jm
      fcortp = 2._wp*omega*sint(j) 
      fcort(j) = signf(j)*max(ABS(fcortp),fcormin)
      fcorta(j) = max(ABS(fcortp),fcormin)
      fcorta_sqrt(j) = sqrt(abs(fcorta(j)))
      ! fcorg is the factor u2d.f90 divides the SLP gradient by to form ugb/vgb.
      !   0  fcorg = 1/fcort, the original. fcort is floored in MAGNITUDE at fcormin but keeps
      !      its sign, so |fcorg| is LARGEST on the two rows either side of the equator and
      !      reverses between them; ugb jumps by 2*|dpdy|/(fcormin*ra) there.
      !   1  fcorg = f/(f**2+fcormin**2), the Rayleigh-damped geostrophic balance with fcormin
      !      doubling as the linear drag rate. Same regularisation, opposite behaviour at the
      !      equator: |fcorg| peaks at 1/(2*fcormin) where |f| = fcormin and goes to ZERO at
      !      f = 0, so ugb crosses zero continuously. It is also the factor consistent with the
      !      ageostrophic wind uab/vab, which already carries the down-gradient companion of the
      !      same balance; only the geostrophic half was left singular.
      ! fcorta/fcorua are unsigned and were never discontinuous, so they are untouched.
      if (i_fcorg.eq.0) then
        fcorg(j) = 1._wp/fcort(j)
      else if (i_fcorg.eq.1) then
        fcorg(j) = fcortp/(fcortp**2 + fcormin**2)
      else
        stop 'i_fcorg'
      endif
    enddo

    do j=1,jm
      fcorup = 2._wp*omega*sinu(j)
      fcorua(j) = max(ABS(fcorup),fcormin)
    enddo


    ! pressure levels

    ra = p0/(Rd*T0)     ! kg/m3, air density at pressure p0 and temperature T0

    ps0 = atm_mass/esqr*g               !! Pa, average surface pressure
   
    do k=1,km
      dpl(k) = pl(k)-pl(k+1)
      rdpl(k) = 1._wp/dpl(k)
    enddo

    ! The geostrophic (ugb,vgb) and the thermal wind (uter,vter) mass fluxes are carried up to the
    ! nominal top pressure p_top_adv; the layer holding the top carries the part of it below the top.
    do k=1,km
      ftop(k) = max(0._wp, min(1._wp, (pl(k)-p_top_adv/1000._wp)*rdpl(k)))
    enddo
    ! The geostrophic wind alone can be given a lower top near the equator, where the regularised
    ! fcorg makes it divergent: p_top_ugb_eq at the equator, blended to p_top_adv with a Gaussian in
    ! latitude of e-folding width lat_top_ugb_eq. p_top_ugb_eq = p_top_adv gives ftopg = ftop.
    do j=1,jm
      if (p_top_ugb_eq.eq.p_top_adv) then
        ftopg(j,:) = ftop(:)
      else
        ptopg = p_top_adv + (p_top_ugb_eq-p_top_adv)*exp(-(fit(j)*180._wp/pi/lat_top_ugb_eq)**2)
        do k=1,km
          ftopg(j,k) = max(0._wp, min(1._wp, (pl(k)-ptopg/1000._wp)*rdpl(k)))
        enddo
      endif
    enddo

    ! model z-levels

    do k=1,km
      zl(k) = -hatm*log(pl(k))
    enddo
    zl(kmc) = 30.e3_wp

    ! layer centers
    do k=1,km
      zc(k) = 0.5_wp*(zl(k+1)+zl(k))
      exp_zc(k) = exp(-zc(k)/hatm)
    enddo

    ! geometric heights of the levels, z* until the first call of vesta
    do k=1,km
      z3(:,:,k) = zc(k)
    enddo
    do k=1,kmc
      z3l(:,:,k) = zl(k)
    enddo

    ! k-index of selected pressure levels
    k1000 = 1
    k900  = minloc(abs(pl-0.9_wp),1)
    k850  = minloc(abs(pl-0.85_wp),1)
    k700  = minloc(abs(pl-0.7_wp),1)
    k500  = minloc(abs(pl-0.5_wp),1)
    k300  = minloc(abs(pl-0.3_wp),1)

    ! layer centres nearest the lower and upper branch of the Ferrel cell (~1300 and ~7300 m,
    ! i.e. roughly 850 and 400 hPa); zc, not zl, because t3 is carried at layer centres.
    ! Used by the i_mmc_fer=2/3 closure in slp_mod::zslp
    k_dse_lo = minloc(abs(zc-1300._wp),1)
    k_dse_up = minloc(abs(zc-7300._wp),1)

    print *,'k 1000 hPa',k1000, ', z 1000 hPa',zl(k1000)
    print *,'k 900  hPa',k900,  ', z 900  hPa',zl(k900)
    print *,'k 850  hPa',k850,  ', z 850  hPa',zl(k850)
    print *,'k 700  hPa',k700,  ', z 700  hPa',zl(k700)
    print *,'k 500  hPa',k500,  ', z 500  hPa',zl(k500)
    print *,'k 300  hPa',k300,  ', z 500  hPa',zl(k300)
    print *,'k dse lo  ',k_dse_lo, ', zc      ',zc(k_dse_lo)
    print *,'k dse up  ',k_dse_up, ', zc      ',zc(k_dse_up)

    ! initialize, needed by vesta
    kweff(:,:) = 4

    ! highest layer reached by the macro-diffusion: the highest layer whose bottom lies below the
    ! nominal top pressure p_top_diff
    if (p_top_diff.le.0._wp .or. p_top_diff.ge.1000._wp*pl(2)) then
      print *,'ERROR: p_top_diff must lie between 0 and ',1000._wp*pl(2),' hPa (nominal), p_top_diff = ',p_top_diff
      stop 'ERROR in atm_grid_init: p_top_diff out of range'
    endif
    kdif_top = 1
    do k=1,km
      if (pl(k).gt.p_top_diff/1000._wp) kdif_top = k
    enddo
    print *,'macro-diffusion top: p_top_diff = ',p_top_diff,' hPa, highest diffused layer kdif_top = ',kdif_top

    return

  end subroutine atm_grid_init


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  a t m _ g r i d _ u p d a t e
  !   Purpose    :  update atmospheric grid
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine atm_grid_update(zs, frst, zsa, &
      zsa_smooth, slope, slope_x, slope_y, ra2, ra2a, pzsa0, pzsa, psa, ps)

    implicit none

    real(wp), intent(inout) :: zs(:,:,:)
    real(wp), intent(in   ) :: frst(:,:,:)
    real(wp), intent(inout) :: zsa(:,:)

    real(wp), intent(out  ) :: zsa_smooth(:,:)
    real(wp), intent(out  ) :: slope(:,:)
    real(wp), intent(out  ) :: slope_x(:,:)
    real(wp), intent(out  ) :: slope_y(:,:)
    real(wp), intent(out  ) :: ra2(:,:,:)
    real(wp), intent(out  ) :: ra2a(:,:)
    real(wp), intent(out  ) :: pzsa0(:,:)
    real(wp), intent(out  ) :: pzsa(:,:)
    real(wp), intent(out  ) :: psa(:,:)
    real(wp), intent(out  ) :: ps(:,:,:)

    integer :: i, j, k, n, imi, ipl
    real(wp) :: dp, px, py, pxd, pyd, dpld


    zs = zsa_scale * zs
    zsa = zsa_scale * zsa

    ! scale/smooth topography for dynamics
    zsa_smooth = zsa
    zsa_smooth = zsa_scale_dyn*zsa_smooth
    call smooth2(zsa_smooth,nsmooth_zsa)

    ! topography slopes
    do i=1,im
      imi=i-1
      if (imi.lt.1) imi=im  
      ipl=i+1
      if (ipl.gt.im) ipl=1
      do j=1,jm
        slope_x(i,j) = (min(3000._wp,zsa(i,j))-min(3000._wp,zsa(imi,j)))/dxt(j)    ! on u-grid
      enddo
      slope_y(i,1) = 0._wp
      do j=2,jm
        slope_y(i,j) = (min(3000._wp,zsa(i,j-1))-min(3000._wp,zsa(i,j)))/dy        ! on v-grid
      enddo
    enddo

    do i=1,im
      imi=i-1
      if (imi.lt.1) imi=im  
      ipl=i+1
      if (ipl.gt.im) ipl=1
      do j=2,jm-1
        slope(i,j) = sqrt((0.5_wp*(slope_x(i,j)+slope_x(ipl,j)))**2+(0.5_wp*(slope_y(i,j)+slope_y(i,j+1)))**2)
      enddo
      slope(i,1) = 0._wp
      slope(i,jm) = 0._wp
    enddo
    call smooth2(slope,1)

    ! pressure at surface of smooth topography
    pzsa0 = exp(-zsa/hatm)

    ! pressure at surface of smooth topography
    pzsa = exp(-zsa_smooth/hatm)

    if (l_p0_var) then

      ! compute mean sea level pressure from topography and mean surface pressure (conserved)
      dp = 0._wp
      do i=1,im
        do j=1,jm
          dp = dp + exp(-zsa(i,j)/hatm) * sqr(i,j)/esqr
        enddo
      enddo
      p0 = ps0/dp ! Pa, average sea level pressure

    endif

    amas = p0/g ! kg/m2, average mass of atmospheric column

    ra = p0/(Rd*T0)     ! kg/m3, air density at pressure p0 and temperature T0

    ! Column heat capacity, J/m2/K.  For a hydrostatic column the internal plus potential
    ! energy is the enthalpy, int(cv*T + g*z)dm = int(cp*T)dm, so the reservoir is cp*M 
    cheat = pzsa*amas*cp

    ! k-index of first layer above topography 
    do i=1,im
      do j=1,jm
        do k=1,km
          if (zc(k).ge.zsa(i,j)) then
            k1(i,j) = k
            exit
          endif
        enddo
      enddo
    enddo

    ! k-index for vertical velocity for clouds
    do i=1,im
      do j=1,jm
        do k=1,kmc
          if (zl(k).gt.max(zsa(i,j),hcld_base)) then
            kweff(i,j) = k
            exit
          endif
        enddo
      enddo
    enddo

    ! surface air density and pressure, function only of elevation
    do i=1,im
      do j=1,jm
        psa(i,j) = p0*exp(-zsa(i,j)/hatm)
        ra2a(i,j) = 0._wp
        do n=1,nm       
          ra2(i,j,n) = ra*exp(-zs(i,j,n)/hatm)
          ra2a(i,j) = ra2a(i,j)+frst(i,j,n)*ra2(i,j,n)        
          ps(i,j,n) = p0*exp(-zs(i,j,n)/hatm)
        enddo
      enddo
    enddo

    do i=1,im
      do j=1,jm

        imi=i-1
        if (imi.lt.1) imi=im 

        px = (pzsa(i,j)+pzsa(imi,j))*0.5_wp
        ! face surface pressure of the diffusive fluxes: the higher of the two surfaces, so that
        ! only layers with air on both sides diffuse (below it one column has only its
        ! extrapolated sub-surface profile)
        pxd = min(pzsa(i,j),pzsa(imi,j))

        plx(i,j) = 0._wp
        plx_trop(i,j) = 0._wp
        plx_dif(i,j) = 0._wp
        plx_dif0(i,j) = 0._wp

        ! layer mass at the T-point itself, the cell mass of the advection.
        ! Built from pzsa(i,j) rather than from the face average px, so that the
        ! cell mass is consistent with where the tracer is carried.
        do k=1,km
          if (pzsa(i,j).le.pl(k+1)) then
            dplt(i,j,k) = 0._wp
          elseif (pzsa(i,j).lt.pl(k)) then
            dplt(i,j,k) = (pzsa(i,j)-pl(k+1))*amas
          else
            dplt(i,j,k) = (pl(k)-pl(k+1))*amas
          endif
        enddo

        do k=1,km
          if (px.le.pl(k+1))then
            dplx(i,j,k) = 0._wp
          elseif (px.lt.pl(k)) then
            dplx(i,j,k) = (px-pl(k+1))*amas
          else
            dplx(i,j,k) = (pl(k)-pl(k+1))*amas
          endif
          plx(i,j) = plx(i,j)+dplx(i,j,k)
          ! face layer mass of the macro-diffusion: K uniform from the face surface (the higher of the two
          ! surfaces) up to the fixed nominal pressure p_top_diff at all latitudes, the layer holding the top
          ! cut in pressure. ERA5 (analysis/era5_eke/kdiff_top_era5.jl): a 100 hPa top fits the transient eddy
          ! heat flux better than the lapse-rate tropopause (rms 0.27 vs 0.29), mostly by adding the
          ! lower-stratosphere flux at high latitudes, where the model tropopause is also 1.5-2 km too low.
          dpld = max(0._wp,min(pl(k),pxd)-max(pl(k+1),p_top_diff/1000._wp))*amas
          dplx_dif(i,j,k) = dpld
          dplx_dif0(i,j,k) = dpld
          ! tropospheric column mass (k<=km-2) and diffused column mass (k<=kdif_top, see adifa)
          if (k.le.km-2) plx_trop(i,j) = plx_trop(i,j)+dplx(i,j,k)
          if (k.le.kdif_top) plx_dif(i,j) = plx_dif(i,j)+dplx_dif(i,j,k)
          if (k.le.kdif_top) plx_dif0(i,j) = plx_dif0(i,j)+dplx_dif0(i,j,k)
          ! orographic component
          dplxo(i,j,k) = max(0._wp,min(pl(k),max(pzsa(imi,j),pzsa(i,j)))-pl(k+1))*amas
        enddo

      enddo
    enddo    

    ! periodic closure: face imc is the same physical face as face 1
    plx(imc,:)      = plx(1,:)
    plx_trop(imc,:) = plx_trop(1,:)
    plx_dif(imc,:)  = plx_dif(1,:)
    plx_dif0(imc,:) = plx_dif0(1,:)


    do i=1,im
      do j=2,jm

        py = (pzsa(i,j)+pzsa(i,j-1))*0.5_wp
        pyd = min(pzsa(i,j),pzsa(i,j-1))

        ply(i,j) = 0._wp
        ply_trop(i,j) = 0._wp
        ply_dif(i,j) = 0._wp

        do k=1,km
          if (py.le.pl(k+1))then
            dply(i,j,k) = 0._wp
          elseif (py.lt.pl(k)) then
            dply(i,j,k) = (py-pl(k+1))*amas
          else
            dply(i,j,k) = (pl(k)-pl(k+1))*amas
          endif
          ply(i,j) = ply(i,j)+dply(i,j,k)
          dpld = max(0._wp,min(pl(k),pyd)-max(pl(k+1),p_top_diff/1000._wp))*amas
          dply_dif(i,j,k) = dpld   ! as dplx_dif
          dply_dif0(i,j,k) = dpld
          ! tropospheric column mass (k<=km-2) and diffused column mass (k<=kdif_top, see adifa)
          if (k.le.km-2) ply_trop(i,j) = ply_trop(i,j)+dply(i,j,k)
          if (k.le.kdif_top) ply_dif(i,j) = ply_dif(i,j)+dply_dif(i,j,k)
          ! orographic component
          dplyo(i,j,k) = max(0._wp,min(pl(k),max(pzsa(i,j-1),pzsa(i,j)))-pl(k+1))*amas
        enddo

      enddo
    enddo
    dply(:,1,:) = 0._wp
    dplyo(:,1,:) = 0._wp
    ! no flux through the poles
    ply(:,1)     = 0._wp
    ply(:,jmc)   = 0._wp
    ply_trop(:,1)   = 0._wp
    ply_trop(:,jmc) = 0._wp

    ! k-index of first layer above topography
    do i=1,im
      do j=1,jm
        do k=1,km
          if (dplx(i,j,k).gt.0._wp) then  ! first layer above topography
            kplxo(i,j) = k
            exit
          endif
        enddo
      enddo
    enddo
    do i=1,im
      do j=2,jm
        do k=1,km
          if (dply(i,j,k).gt.0._wp) then  ! first layer above topography
            kplyo(i,j) = k
            exit
          endif
        enddo
      enddo
    enddo
    kplyo(:,1) = 1

    return

  end subroutine atm_grid_update

  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  diff_depth_update
  !   Purpose    :  eddy depth of the macro-diffusion (c_diff_depth > 0)
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine diff_depth_update(t3, zsa)

    ! The macro-diffusivity is limited to the depth of the baroclinic eddies, the Charney depth
    ! h_C = f^2 Lambda/(beta N^2) = a tan(lat) s_theta (thermal wind; s_theta = isentropic slope):
    ! shallow on the equatorward flank of the storm tracks, through the whole troposphere at high
    ! latitudes. K(z) = K w(z), w = 1 below h = c_diff_depth*h_C, linear to 0 at 2h (z above the face
    ! surface, layer midpoint), h >= diff_depth_min. Moisture lies below ~3 km and hardly feels it; the
    ! effect is on the DSE flux (ERA5 per-layer test with the slope term, one K for heat and moisture:
    ! rms 0.275 -> 0.234 for c_diff_depth = 1, analysis/era5_eke/kdse_conversion_physics.jl Part 7).
    ! s_theta per latitude row from the zonal-mean theta of the layers between 850 and 300 hPa (nominal):
    ! ratio of the mass-weighted poleward-decreasing meridional gradient to the vertical gradient.
    ! Applied every step to the pressure-based layer masses dplx_dif0/dply_dif0 of atm_grid_update.

    implicit none

    real(wp), intent(in) :: t3(:,:,:)
    real(wp), intent(in) :: zsa(:,:)

    integer :: i, j, k, imi, j1, j2
    real(wp) :: thm(jm,km), zmm(jm,km), pf(km), pm, num, den, thy, thz, sgn, h, zs_f, lo, zt, w

    if (c_diff_depth.le.0._wp) return

    do k=1,km
      pf(k) = (0.5_wp*(pl(k)+pl(k+1)))**(-Rd/cp)
    enddo
    ! zonal means of theta and of the layer midpoint height
    do j=1,jm
      do k=1,km
        thm(j,k) = sum(t3(:,j,k))/real(im,wp)*pf(k)
        zmm(j,k) = 0.5_wp*sum(z3l(:,j,k)+z3l(:,j,k+1))/real(im,wp)
      enddo
    enddo
    ! Charney depth per row
    do j=1,jm
      j1 = max(j-1,1)      ! north
      j2 = min(j+1,jm)     ! south
      sgn = sign(1._wp,fit(j))
      num = 0._wp
      den = 0._wp
      do k=2,km-1
        pm = 0.5_wp*(pl(k)+pl(k+1))
        if (pm.gt.0.85_wp .or. pm.lt.0.3_wp) cycle
        ! poleward-decreasing meridional theta gradient (j increases southward)
        thy = -sgn*(thm(j1,k)-thm(j2,k))/(real(j2-j1,wp)*dy)
        thz = (thm(j,k+1)-thm(j,k-1))/(zmm(j,k+1)-zmm(j,k-1))
        num = num + thy*dpl(k)
        den = den + thz*dpl(k)
      enddo
      hdif_c(j) = 0._wp
      if (den.gt.0._wp) hdif_c(j) = r_earth*abs(tan(fit(j)))*max(num,0._wp)/den
    enddo

    !$omp parallel do private(i,j,k,imi,h,zs_f,lo,zt,w)
    do j=1,jm
      do i=1,im
        imi = i-1
        if (imi.lt.1) imi = im
        ! zonal face: depth of the row
        h = max(diff_depth_min, c_diff_depth*hdif_c(j))
        zs_f = max(zsa(i,j),zsa(imi,j))
        plx_dif(i,j) = 0._wp
        do k=1,km
          lo = max(0.5_wp*(z3l(i,j,k)+z3l(imi,j,k)), zs_f)
          zt = 0.5_wp*(z3l(i,j,k+1)+z3l(imi,j,k+1))
          w = 0._wp
          if (zt.gt.lo) w = max(0._wp, min(1._wp, 2._wp-(0.5_wp*(lo+zt)-zs_f)/h))
          dplx_dif(i,j,k) = dplx_dif0(i,j,k)*w
          if (k.le.kdif_top) plx_dif(i,j) = plx_dif(i,j)+dplx_dif(i,j,k)
        enddo
        ! meridional face j (between rows j-1 and j): mean depth of the two rows
        if (j.ge.2) then
          h = max(diff_depth_min, c_diff_depth*0.5_wp*(hdif_c(j)+hdif_c(j-1)))
          zs_f = max(zsa(i,j),zsa(i,j-1))
          ply_dif(i,j) = 0._wp
          do k=1,km
            lo = max(0.5_wp*(z3l(i,j,k)+z3l(i,j-1,k)), zs_f)
            zt = 0.5_wp*(z3l(i,j,k+1)+z3l(i,j-1,k+1))
            w = 0._wp
            if (zt.gt.lo) w = max(0._wp, min(1._wp, 2._wp-(0.5_wp*(lo+zt)-zs_f)/h))
            dply_dif(i,j,k) = dply_dif0(i,j,k)*w
            if (k.le.kdif_top) ply_dif(i,j) = ply_dif(i,j)+dply_dif(i,j,k)
          enddo
        endif
      enddo
    enddo
    !$omp end parallel do
    plx_dif(imc,:) = plx_dif(1,:)
    ply_dif(:,1)   = 0._wp
    ply_dif(:,jmc) = 0._wp

    return

  end subroutine diff_depth_update

end module atm_grid
