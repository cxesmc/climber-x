!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : o c n _ g r i d
!
!  Purpose : ocean grid definition
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! Copyright (C) 2017-2022 Potsdam Institute for Climate Impact Research,
!                         Neil R. Edwards and Matteo Willeit
!
! This file is part of CLIMBER-X.
!
! This file was ported from the original c-GOLDSTEIN model,
! see Edwards and Marsh (2005)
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
module ocn_grid

  use precision, only : wp, dp
  use ncio
  use timer, only : year
  use constants, only : pi, r_earth
  use climber_grid, only: ni, nj, lon, lat, basin_mask, i_atlantic, area
  use control, only: in_dir, out_dir
  use ocn_params, only : ocn_depth_min, nlayers, i_smooth, smooth_fac, zw_in
  use ocn_params, only : dbl
  use ocn_params, only : i_isl, isl_area_min, l_isl_ant, l_isl_aus, l_isl_grl, l_isl_ame, l_isl_pole, n_isl, lat_isl, lon_isl
  
  implicit none

  integer :: maxi     !! number of gridcells in longitudinal direction []
  integer :: maxj     !! number of gridcells in latitudinal direction []
  integer :: maxk     !! number of gridcells in vertical direction []
  integer, parameter :: maxisles = 10     !! maximum allowed number of islands []
  integer, parameter :: maxislet = 20  !! maximum number of landmasses attached to islands
  integer :: n_isles   !! actual number of islands []
  integer :: mpi 
  integer :: mpxi 
  integer :: mpxj 

  ! ocean masks, vary in time
  integer, allocatable :: mask_ocn(:,:)  !! 2D ocean mask []
  integer, allocatable :: mask_c(:,:,:)  !! 3D ocean mask on c-grid (tracer grid) []
  integer, allocatable :: mask_u(:,:,:)  !! 3D ocean mask on u-grid []
  integer, allocatable :: mask_v(:,:,:)  !! 3D ocean mask on v-grid []
  integer, allocatable :: mask_w(:,:,:)  !! 3D ocean mask on w-grid []

  real(wp), dimension(:,:), allocatable :: topo   !! topography [m]
  real(wp), dimension(:,:), allocatable :: bathy   !! bathymetry [m]
  integer, dimension(:,:), allocatable :: k1       !! index of the first wet ocean grid cell, counting starts from bottom []
  integer :: k1_shelf
  integer :: k1_1000
  integer :: k1_3000
  integer, dimension(:,:,:), allocatable :: ku       !! index of the first wet ocean grid cell on velocity grid (u,v) []
  logical, dimension(:,:), allocatable :: getj     !!  array to avoid J term in flat regions

  integer, dimension(:,:), allocatable :: map, edge, islands
  integer, dimension(:,:), allocatable :: map_isles
  integer, dimension(:,:), allocatable :: map_isles_ext
  integer, dimension(:,:,:), allocatable :: map_edge
  integer, dimension(:,:,:), allocatable :: map_path
  real(wp), allocatable :: psiles(:)
  integer, dimension(:,:), allocatable :: lpisl, ipisl, jpisl !! islands path integral arrays
  integer, dimension(:), allocatable :: npi    !! islands path integral array

  integer, dimension(20) :: i_idx_isl       !! i-index of islands
  integer, dimension(20) :: j_idx_isl       !! j-index of islands

  ! reference land cells of the present-day landmasses, used to select the islands for i_isl==1 and to
  ! identify the landmasses on both sides of the straits with prescribed barotropic throughflow (momentum)
  integer, parameter :: n_lm = 5
  integer, parameter :: lm_eur = 1   !! Eurasia (+Africa), mainland for i_isl==1
  integer, parameter :: lm_ame = 2   !! America
  integer, parameter :: lm_ant = 3   !! Antarctica
  integer, parameter :: lm_aus = 4   !! Australia
  integer, parameter :: lm_grl = 5   !! Greenland
  character(len=10), parameter :: lm_name(n_lm) = ["Eurasia   ","America   ","Antarctica","Australia ","Greenland "]
  real(wp), parameter :: lon_lm(n_lm) = [  82.5_wp, -102.5_wp,  -2.5_wp, 132.5_wp, -42.5_wp]   !! degE
  real(wp), parameter :: lat_lm(n_lm) = [  42.5_wp,   47.5_wp, -87.5_wp, -27.5_wp,  72.5_wp]   !! degN
  integer, dimension(n_lm) :: i_lm   !! i-index of the landmass reference cells
  integer, dimension(n_lm) :: j_lm   !! j-index of the landmass reference cells

  real(wp) :: depth  !! maximum ocean depth, updated during runtime! [m]
  real(wp) :: phi0   !! easternmost longitude [radians] 
  real(wp) :: dphi   !! longitudinal resolution [radians] 
  real(wp) :: rdphi  !! reverse of dphi [1/radians] 
  real(wp) :: dtheta !! latitudinal resolution [radians]
  real(wp) :: dy     !! latitudinal grid-cell width [m]
  real(wp) :: rdy    !! reverse of dy [1/m]
  real(wp), dimension(:), allocatable :: s   !! sine of latitude at cell centers []
  real(wp), dimension(:), allocatable :: sv  !! sine of latitude at cell edges []
  real(wp), dimension(:), allocatable :: ds  !! Delta(s) []
  real(wp), dimension(:), allocatable :: dsv !! Delta(sv) []
  real(wp), dimension(:), allocatable :: rds !! reverse of ds
  real(wp), dimension(:), allocatable :: rdsv!! reverse of dsv
  real(wp), dimension(:), allocatable :: rds2!! 2.0/(dsv(j)+dsv(j-1))
  real(wp), dimension(:), allocatable :: c   !! cosine of latitude at cell centers []
  real(wp), dimension(:), allocatable :: cv  !! cosine of latitude at cell edges []
  real(wp), dimension(:), allocatable :: cv2 !! cv(j)*cv(j)*rdsv(j)
  real(wp), dimension(:), allocatable :: rc  !! reverse of c
  real(wp), dimension(:), allocatable :: rc2 !! rc*rc*rdphi
  real(wp), dimension(:), allocatable :: rcv !! reverse of cv
  real(wp), dimension(:), allocatable :: dx  !! longitudinal grid-cell width at cell centers [m] 
  real(wp), dimension(:), allocatable :: rdx !! reverse of dx
  real(wp), dimension(:), allocatable :: dxv !! longitudinal grid-cell width at cell edges [m]
  real(wp), dimension(:), allocatable :: rdxv!! reverse of dxv
  real(wp), dimension(:), allocatable :: zro !! depth of layer center, zero at the surface, decreasing [m]
  real(wp), dimension(:), allocatable :: dz_nom  !! NOMINAL (un-stretched) layer thickness, reference for the deep-layer volume stretch [m]
  real(wp), dimension(:), allocatable :: zro_nom !! NOMINAL (un-stretched) layer-centre depth, for truncating bathymetry to levels consistently in init and update [m]
  real(wp), dimension(:), allocatable :: zw  !! depth of layer edges, zero at the surface, decreasing [m]
  real(wp), dimension(:), allocatable :: dz  !! nominal thickness of layers [m]
  real(wp), dimension(:), allocatable :: dza !! thickness between layer centers [m]
  real(wp), dimension(:), allocatable :: rdz  !! reverse of dz [1/m] 
  real(wp), dimension(:), allocatable :: rdza !! reverse of dza [1/m]
  real(wp), dimension(:), allocatable :: f_ek   !! layer mean of d(tau/tau0)/dz times dbl**2/2 for tau = tau0*(1+z/dbl)**2, sums to dbl**2/2 over dz [m]

  real(wp) :: dzz
  real(wp), dimension(:,:), allocatable :: dzg !! 2D "depth" grid of difference between each pair of levels [m]
  real(wp), dimension(:,:), allocatable :: rdzg!! reverse of dzg [1/m]
  real(wp), dimension(:,:), allocatable :: z2dzg!! 2D "depth" grid of difference between squares of levels [m2]
  real(wp), dimension(:,:,:), allocatable :: h !! seabed depth [m]
  real(wp), dimension(:,:,:), allocatable :: rh !! reverse of seabed depth [1/m]

  real(dp) :: ocn_area_tot   !! total surface area of ocean [m2]
  real(dp) :: ocn_vol_tot    !! total ocean volume [m3]
  real(wp), dimension(:,:), allocatable :: ocn_area  !! horizonzal area of ocean cells (ocean fraction is accounted for) [m2]
  real(wp), dimension(:,:,:), allocatable :: ocn_vol  !! volume of ocean cells (ocean fraction is accounted for) [m2]

  type grid_class
    integer :: ni, nj, nk
    real(wp), dimension(:), allocatable :: lat  !! latitude [deg]
    real(wp), dimension(:), allocatable :: lon  !! longitude [deg]
    integer, dimension(:,:), allocatable :: k1  !! ocean first layer (bottom) index []
    integer, dimension(:,:), allocatable :: mask_ocn  !! ocean mask []
    real(dp) :: ocn_area_tot   !! total surface area of ocean [m2]
    real(wp), dimension(:,:), allocatable :: ocn_area  !! horizonzal area of ocean cells (ocean fraction is accounted for) [m2]
    real(wp), dimension(:,:), allocatable :: ocn_area_old  !! horizonzal area of ocean cells (ocean fraction is accounted for) [m2]
    real(dp) :: ocn_vol_tot    !! total ocean volume [m3]
    real(dp) :: ocn_vol_tot_real    !! real total ocean volume derived from high resolution bathymetry and sea level [m3]
    real(wp), dimension(:,:,:), allocatable :: ocn_vol  !! volume of ocean cells (ocean fraction is accounted for) [m2]
    real(wp), dimension(:,:,:), allocatable :: ocn_vol_old  !! volume of ocean cells (ocean fraction is accounted for) [m2]
    integer, allocatable :: mask_c(:,:,:)  !! 3D ocean mask on c-grid (tracer grid) []
    real(wp), dimension(:), allocatable :: zro !! depth of layer center, zero at the surface, decreasing [m]
    real(wp), dimension(:), allocatable :: zw  !! depth of layer edges, zero at the surface, decreasing [m]
    real(wp), dimension(:), allocatable :: dz  !! thickness of layers [m] 
    real(wp), dimension(:), allocatable :: dza !! thickness between layer centers [m]
  end type

contains

  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  o c n _ g r i d _ i n i t
  ! Purpose  :  initialize ocean grid
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine ocn_grid_init(f_ocn,topo_in,ocn_vol_tot_real,grid)

    implicit none

    real(wp), intent(in) :: f_ocn(:,:)  !! ocean fracŧion
    real(wp), intent(in) :: topo_in(:,:)  !! 'real' ocean bathymetry [m]
    real(dp), intent(in) :: ocn_vol_tot_real
    type(grid_class), intent(inout) :: grid

    integer :: i, j, k, n
    real(wp) :: th0, th1, s0, s1, theta, thv, dth, deg_to_rad
    real(wp) :: tv1
    real(wp) :: zfac
    real(dp) :: ocn_vol_tot_1000


    maxi = ni   
    maxj = nj  
    mpi = 2*(maxi+maxj)
    mpxi = maxi
    mpxj = maxj+1
    ! number of ocean layers
    maxk = nlayers

    ! allocate variables
    allocate(grid%k1(maxi,maxj))
    allocate(grid%mask_ocn(maxi,maxj))
    allocate(grid%ocn_area(maxi,maxj))
    allocate(grid%ocn_vol(maxi,maxj,maxk))
    allocate(grid%ocn_area_old(maxi,maxj))
    allocate(grid%ocn_vol_old(maxi,maxj,maxk))
    allocate(grid%mask_c(maxi,maxj,maxk))
    allocate(grid%zro(maxk))
    allocate(grid%zw(0:maxk))
    allocate(grid%dz(maxk))
    allocate(grid%dza(maxk))
    allocate(grid%lat(maxj))
    allocate(grid%lon(maxi))

    allocate(s(0:maxj))
    allocate(sv(0:maxj))
    allocate(ds(maxj))
    allocate(dsv(1:maxj-1))
    allocate(rds(maxj))
    allocate(rds2(2:maxj-1))
    allocate(rdsv(1:maxj-1))
    allocate(c(0:maxj))
    allocate(cv(0:maxj))
    allocate(cv2(1:maxj-1))
    allocate(rc(0:maxj))
    allocate(rc2(0:maxj)) 
    allocate(rcv(1:maxj-1))
    allocate(dx(maxj))
    allocate(rdx(maxj))
    allocate(dxv(0:maxj))
    allocate(rdxv(0:maxj))
    allocate(zro(maxk))
    allocate(zro_nom(maxk))
    allocate(dz_nom(maxk))
    allocate(zw(0:maxk))
    allocate(dz(maxk))
    allocate(dza(maxk))
    allocate(dzg(maxk,maxk))
    allocate(rdz(maxk))
    allocate(rdza(maxk))
    allocate(rdzg(maxk,maxk))
    allocate(z2dzg(maxk,maxk))
    allocate(f_ek(maxk))
    allocate(h(3,0:maxi+1,0:maxj+1))
    allocate(rh(3,0:maxi+1,0:maxj+1))
    allocate(ocn_area(maxi,maxj))
    allocate(ocn_vol(maxi,maxj,maxk))
    allocate(topo(maxi,maxj))
    allocate(bathy(maxi,maxj))
    allocate(k1(0:maxi+1,0:maxj+1))
    allocate(ku(2,maxi,maxj))
    allocate(getj(maxi,maxj))
    allocate(map(maxi,maxj))
    allocate(edge(maxi,maxj))
    allocate(islands(maxi,maxj))
    allocate(map_edge(maxi,maxj,maxisles))
    allocate(map_path(maxi,maxj,maxisles))
    allocate(map_isles(maxi,maxj))
    allocate(map_isles_ext(0:maxi+1,0:maxj+1))
    allocate(psiles(mpxi*mpxj))
    allocate(lpisl(mpi,maxisles))
    allocate(ipisl(mpi,maxisles))
    allocate(jpisl(mpi,maxisles))
    allocate(npi(maxisles))
    allocate(mask_ocn(maxi,maxj))
    allocate(mask_c(maxi,maxj,maxk))
    allocate(mask_u(maxi,maxj,maxk))
    allocate(mask_v(maxi,maxj,maxk))
    allocate(mask_w(maxi,maxj,maxk))
  
    !-------------------------------------------------------------
    ! set up horizontal grid
    !-------------------------------------------------------------

    th0 = - pi/2._wp
    th1 = pi/2._wp
    s0 = sin(th0)
    s1 = sin(th1)
    deg_to_rad = pi/180._wp

    phi0 = -180.0*deg_to_rad 
    dphi = 2._wp*pi/maxi
    rdphi = 1._wp/dphi

    sv(0) = s0
    cv(0) = cos(th0)
    ! set up const dlat grid
    dth = (th1 - th0)/maxj
    dtheta = dth
    do j=1,maxj
      thv = th0 + j*dth
      theta = thv - 0.5_wp*dth
      sv(j) = sin(thv)
      s(j) = sin(theta)
      cv(j) = cos(thv)
    enddo

    do j=1,maxj
      ds(j) = sv(j) - sv(j-1)
      rds(j) = 1._wp/ds(j)
      c(j) = sqrt(1._wp - s(j)*s(j))
      rc(j) = 1._wp/c(j)
      rc2(j) = rc(j)*rc(j)*rdphi
      if (j.lt.maxj) then
        dsv(j) = s(j+1) - s(j)
        rdsv(j) = 1._wp/dsv(j)
        cv2(j) = cv(j)*cv(j)*rdsv(j)
        rcv(j) = 1._wp/cv(j)
        if(j.gt.1) rds2(j) = 2._wp/(dsv(j)+dsv(j-1))
      endif
    enddo

    ! meridional grid resolution
    dy = dtheta*R_earth ! m
    rdy = 1._wp/dy
    ! zonal grid resolution at cell center (tracer points)
    do j=1,maxj
      dx(j) = dphi*R_earth*c(j)
      rdx(j) = 1._wp/dx(j)
    enddo
    ! zonal grid resolution on v-grid (meridional cell edges)
    do j=0,maxj
      dxv(j) = dphi*R_earth*cv(j)
      rdxv(j) = 1._wp/dxv(j)
    enddo

    !-------------------------------------------------------------
    ! set up vertical grid
    !-------------------------------------------------------------

    do k=1,maxk
      dz(maxk-k+1) = (zw_in(k+1)-zw_in(k))/zw_in(maxk+1)
    enddo
    depth = zw_in(maxk+1)

    zw(maxk) = 0._wp
    do k=maxk,1,-1
      zw(k-1) = zw(k) - dz(k)
      zro(k) = 0.5_wp*(zw(k) + zw(k-1))
    enddo
    dza(maxk) = 0._wp ! never referenced
    do k=maxk-1,1,-1
      dza(k) = zro(k+1)-zro(k)
    enddo

    zro = zro*depth  ! m
    zw  = zw*depth  ! m
    dz  = dz*depth  ! m
    dza = dza*depth  ! m

    ! store the nominal (un-stretched) layer centres; bathymetry is always truncated to these,
    ! so init and the dynamic update produce consistent level indices regardless of the zfac depth stretch
    zro_nom = zro
    dz_nom  = dz

    ! exact layer integral of the parabolic wind-stress profile tau = tau0*(1+z/dbl)**2 in the boundary layer, used by velc
    do k=maxk,1,-1
      f_ek(k) = 0.5_wp*dbl**2*(max(0._wp,1._wp+zw(k)/dbl)**2 - max(0._wp,1._wp+zw(k-1)/dbl)**2)/(zw(k)-zw(k-1))
    enddo

    print*,'layer #, layer top, layer mid, layer thick, dz layer mid, f_ek'
    write(6,'(i7,5f12.4)')(k,zw(k),zro(k),dz(k),dza(k),f_ek(k),k=maxk,1,-1)

    ! define shelf depth, needed? fixme
    k1_shelf = maxk
    tv1 = 1000._wp
    do k=maxk,1,-1
      if (abs(zw(k-1)+ocn_depth_min).lt.tv1) then
        k1_shelf = k
        tv1 = abs(zw(k-1)+ocn_depth_min)
      endif
    enddo
    print *,'k1_shelf',k1_shelf
    print *,'depth shelf',zw(k1_shelf-1),zro(k1_shelf)

    ! define 1000 m level depth
    k1_1000 = maxk
    tv1 = 1000._wp
    do k=maxk,1,-1
      if (abs(zw(k-1)+1000._wp).lt.tv1) then
        k1_1000 = k
        tv1 = abs(zw(k-1)+1000._wp)
      endif
    enddo
    print *,'k1_1000',k1_1000
    print *,'depth 1000',zw(k1_1000-1),zro(k1_1000)

    ! define 3000 m level depth
    k1_3000 = maxk
    tv1 = 3000._wp
    do k=maxk,1,-1
      if (abs(zw(k-1)+3000._wp).lt.tv1) then
        k1_3000 = k
        tv1 = abs(zw(k-1)+3000._wp)
      endif
    enddo
    print *,'k1_3000',k1_3000
    print *,'depth 3000',zw(k1_3000-1),zro(k1_3000)

    !-------------------------------------------------------------
    ! set bathymetry (smooth -> condition -> truncate -> shelf clamp -> mask)
    !-------------------------------------------------------------

    call compute_bathy(topo_in, f_ocn)

    ! actual total ocean volume, and the part below 1000 m, on nominal levels
    ocn_vol_tot = 0._wp
    ocn_vol_tot_1000 = 0._wp
    do j=1,maxj
      do i=1,maxi
        do k=1,maxk
          if (k.ge.k1(i,j)) then
            ocn_vol_tot = ocn_vol_tot + dx(j)*dy*dz(k)*f_ocn(i,j)
            if (k.le.k1_1000) ocn_vol_tot_1000 = ocn_vol_tot_1000 + dx(j)*dy*dz(k)*f_ocn(i,j)
          endif
        enddo
      enddo
    enddo

    ! scale only the deep (below 1000 m) layer thicknesses to match the real total ocean volume
    ! (high-resolution bathymetry), leaving the dynamically active upper ocean -- and the depth
    ! coordinate there -- at nominal levels. Consistent with the deep-only correction in ocn_grid_update.
    zfac = 1._wp + (ocn_vol_tot_real-ocn_vol_tot)/ocn_vol_tot_1000

    dz(1:k1_1000) = dz(1:k1_1000) * zfac

    ! rebuild interfaces, mid-depths and centre spacings from the adjusted thicknesses
    zw(maxk) = 0._wp
    do k=maxk,1,-1
      zw(k-1) = zw(k) - dz(k)
      zro(k) = 0.5_wp*(zw(k) + zw(k-1))
    enddo
    dza(maxk) = 0._wp ! never referenced
    do k=maxk-1,1,-1
      dza(k) = zro(k+1)-zro(k)
    enddo

    ! truncated bathymetry for output
    do j=1,maxj
      do i=1,maxi
        bathy(i,j) = zw(min(maxk,k1(i,j)-1))
      enddo
    enddo

    ! ocean area and volume
    do j=1,maxj
      do i=1,maxi
        if (k1(i,j).le.maxk) then
          ocn_area(i,j) = dx(j)*dy*f_ocn(i,j)
        else
          ocn_area(i,j) = 0._wp
        endif
        do k=1,maxk
          if (k.ge.k1(i,j)) then
            ocn_vol(i,j,k) = dx(j)*dy*dz(k)*f_ocn(i,j)
          else
            ocn_vol(i,j,k) = 0._wp
          endif
        enddo
      enddo
    enddo

    ! copy to grid type
    grid%ni = maxi
    grid%nj = maxj
    grid%nk = maxk
    grid%lat = lat
    grid%lon = lon

    grid%zro    = zro     
    grid%zw     = zw     
    grid%dz     = dz     
    grid%dza    = dza    
    grid%k1     = k1(1:maxi,1:maxj)

    grid%ocn_area = ocn_area
    grid%ocn_vol  = ocn_vol

    ocn_area_tot = 0._wp
    do j=1,maxj
      do i=1,maxi
        if (k1(i,j).le.maxk) then
          ocn_area(i,j) = dx(j)*dy*f_ocn(i,j)
          ocn_area_tot = ocn_area_tot + ocn_area(i,j)
        else
          ocn_area(i,j) = 0._wp
        endif
      enddo
    enddo
    grid%ocn_area_tot = ocn_area_tot

    ! compute total ocean volume for new surface area
    ocn_vol_tot = 0._wp
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          if (k.ge.k1(i,j)) then
            ocn_vol_tot = ocn_vol_tot + dx(j)*dy*dz(k)*f_ocn(i,j)
          endif
        enddo
      enddo
    enddo
    grid%ocn_vol_tot = ocn_vol_tot

    ! find index of island grid cells
    if (i_isl.eq.2) then
      do n=1,n_isl
        call nearest_cell(lon_isl(n),lat_isl(n), i_idx_isl(n),j_idx_isl(n))
      enddo
    endif

    ! find index of landmass reference cells
    do n=1,n_lm
      call nearest_cell(lon_lm(n),lat_lm(n), i_lm(n),j_lm(n))
    enddo

    return

  end subroutine ocn_grid_init


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  n e a r e s t _ c e l l
  !   Purpose    :  indices of the tracer cell closest to a given longitude/latitude
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine nearest_cell(lon_deg, lat_deg, inear, jnear)

    implicit none

    real(wp), intent(in) :: lon_deg, lat_deg
    integer, intent(out) :: inear, jnear

    integer :: i, j
    real(wp) :: dist, dist_min


    inear = 1
    dist_min = huge(1._wp)
    do i=1,maxi
      ! longitude distance wrapped to [0,pi]
      dist = abs(modulo(phi0+(i-0.5_wp)*dphi-pi*lon_deg/180._wp+pi,2._wp*pi)-pi)
      if (dist.lt.dist_min) then
        inear = i
        dist_min = dist
      endif
    enddo
    jnear = 1
    dist_min = huge(1._wp)
    do j=1,maxj
      dist = abs(s(j)-sin(pi*lat_deg/180._wp))
      if (dist.lt.dist_min) then
        jnear = j
        dist_min = dist
      endif
    enddo

    return

  end subroutine nearest_cell


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  o c n _ g r i d _ u p d a t e
  ! Purpose  :  update ocean grid
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine ocn_grid_update(f_ocn,z_ocn,grid)

    use dim_name, only: dim_lon, dim_lat, dim_time
    use climber_grid, only : lon, lat

    implicit none

    real(wp), dimension(:,:), intent(in) :: f_ocn
    real(wp), dimension(:,:), intent(in) :: z_ocn   !! ocean-model bathymetry (grid-cell bedrock elevation), relative to sea level [m]
    type(grid_class), intent(inout) :: grid

    integer :: i, j, k, kk, ip1, jp1, ncells, n
    integer :: spole, npole
    integer :: n_isles_land                        ! number of islands that are actual landmasses (excl. pole islands)
    logical :: pole_isl_s, pole_isl_n              ! is the south/north pole treated as a separate island?
    integer :: ii, jr, jrow, lab1                  ! for polar-row edge closure and checks
    logical :: bad_idx                             ! path indices out of range
    logical :: is_mainland
    logical :: mainland_found                       ! has the mainland (island 1) been identified (i_isl=1,2)?
    logical :: is_island
    real(wp) :: isl_area
    real(wp) :: zfac
    integer :: lo, rk, mm, itmp                    ! for ordering automatic islands by area
    integer, dimension(maxisles) :: perm, newlab   ! perm(rk)=old label of rk-th largest; newlab(old)=new label
    real(wp), dimension(maxisles) :: a_isl         ! landmass area per label
    integer, allocatable :: map_edge_tmp(:,:,:)
    integer :: n_islet, n1                                           ! landmasses attached to an island
    integer, dimension(maxi,maxj,maxislet) :: islet_edge
    integer, dimension(maxislet) :: islet_label
    integer, dimension(mpi) :: ip_tmp, jp_tmp, lp_tmp
    integer, dimension(maxi,maxj) :: map_path_tmp
    real(dp) :: ocn_vol_tot_1000
    real(dp) :: ocn_vol_tot_old

    integer :: ncid
    character (len=256) :: fnm
    real(8) :: empty_time(0)
    logical, save :: l_write_isl = .false.

    grid%ocn_area_old = grid%ocn_area
    grid%ocn_vol_old  = grid%ocn_vol

    !--------------------------------------------------------
    ! update ocean mask
    !--------------------------------------------------------
    mask_ocn = grid%mask_ocn

    !--------------------------------------------------------
    ! dynamically recompute the bathymetry from the current ocean bed elevation z_ocn,
    ! applying the same smoothing/conditioning/truncation/shelf-clamp/masking as at init.
    ! cells thus wet/dry/deepen/shoal with sea level; the tracer re-mapping in
    ! ocn_grid_update_state handles the resulting volume changes.
    !--------------------------------------------------------
    call compute_bathy(z_ocn, f_ocn)

    grid%k1 = k1(1:maxi,1:maxj)

    !--------------------------------------------------------
    ! update ocean surface area and volume
    !--------------------------------------------------------

    ocn_area_tot = 0._wp
    do j=1,maxj
      do i=1,maxi
        if (k1(i,j).le.maxk) then
          ocn_area(i,j) = dx(j)*dy*f_ocn(i,j)
          ocn_area_tot = ocn_area_tot + ocn_area(i,j)
        else
          ocn_area(i,j) = 0._wp
        endif
      enddo
    enddo
    grid%ocn_area_tot = ocn_area_tot
    grid%ocn_area = ocn_area

    ! start from the nominal layer thicknesses, so that the deep-layer stretch below depends only on
    ! the current geometry: rescaling the previous year's dz accumulates round-off from year to year,
    ! which a restart (dz rebuilt from the nominal levels) does not reproduce
    dz = dz_nom

    ! compute total ocean volume for new surface area
    ocn_vol_tot = 0._wp
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          if (k.ge.k1(i,j)) then
            ocn_vol_tot = ocn_vol_tot + dx(j)*dy*dz(k)*f_ocn(i,j)
          endif
        enddo
      enddo
    enddo

    !print *,'ocn_vol_tot_real',grid%ocn_vol_tot_real,'ocn_vol_tot before',ocn_vol_tot

    !--------------------------------------------------------
    ! scale depth
    !--------------------------------------------------------

    !-------------------------------------------------------------
    ! set up vertical grid
    !-------------------------------------------------------------

    ! compute total ocean volume below 1000 m
    ocn_vol_tot_1000 = 0._wp
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          if (k.ge.k1(i,j) .and. k.le.k1_1000) then
            ocn_vol_tot_1000 = ocn_vol_tot_1000 + dx(j)*dy*dz(k)*f_ocn(i,j)
          endif
        enddo
      enddo
    enddo

    ! compute depth factor needed to get required volume change
    zfac = 1._wp + (grid%ocn_vol_tot_real-ocn_vol_tot)/ocn_vol_tot_1000 

    dz(1:k1_1000) = dz(1:k1_1000) * zfac

    zw(maxk) = 0._wp
    do k=maxk,1,-1
      zw(k-1) = zw(k) - dz(k)
      zro(k) = 0.5_wp*(zw(k) + zw(k-1))
    enddo
    dza(maxk) = 0._wp ! never referenced
    do k=maxk-1,1,-1
      dza(k) = zro(k+1)-zro(k)
    enddo

    grid%zro = zro
    grid%zw  = zw 
    grid%dz  = dz 
    grid%dza = dza

    ! update depth dependent variables
    do k=1,maxk-1
     rdz(k) = 1._wp/dz(k)
     rdza(k) = 1._wp/dza(k)
    enddo
    rdz(maxk) = 1._wp/dz(maxk)

    dzz = dz(maxk)*dza(maxk-1)
    do k=maxk,1,-1
     do kk=maxk,1,-1
      dzg(k,kk) = zw(k)-zw(kk-1)
      z2dzg(k,kk) = -zw(k)*zw(k) + zw(kk-1)*zw(kk-1)
      if (k.ne.(kk-1)) then
       rdzg(k,kk) = 1._wp/dzg(k,kk)
      else
       ! This number should be inifinite. Large number used instead
       rdzg(k,kk) = 1.e20_wp
      endif
     enddo
    enddo

    ! truncated bathymetry for output
    do j=1,maxj
      do i=1,maxi
        bathy(i,j) = zw(min(maxk,k1(i,j)-1))
      enddo
    enddo

    !--------------------------------------------------------
    ! update ocean volume
    !--------------------------------------------------------
    ocn_vol_tot = 0._wp
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          if (k.ge.k1(i,j)) then
            ocn_vol(i,j,k) = dx(j)*dy*dz(k)*f_ocn(i,j)
            ocn_vol_tot = ocn_vol_tot + ocn_vol(i,j,k)
          else
            ocn_vol(i,j,k) = 0._wp
          endif
        enddo
      enddo
    enddo
    grid%ocn_vol_tot = ocn_vol_tot
    grid%ocn_vol = ocn_vol

    ocn_vol_tot_old = sum(grid%ocn_vol_old)

    if (abs(ocn_vol_tot-ocn_vol_tot_old)/ocn_vol_tot.gt.1e-2_wp) then
      print *,'WARNING: large change in ocean volume!'
      print *,'old ocean volume',ocn_vol_tot_old
      print *,'new ocean volume',ocn_vol_tot
    endif

    !print *,'ocn_vol_tot_real',grid%ocn_vol_tot_real,'ocn_vol_tot after',ocn_vol_tot

    !--------------------------------------------------------
    ! update ocean k1 masks
    !--------------------------------------------------------

    ! update ocean mask on c-grid
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          if (k.ge.k1(i,j)) then
            mask_c(i,j,k) = 1
          else
            mask_c(i,j,k) = 0
          endif
        enddo
      enddo
    enddo
    grid%mask_c = mask_c
    ! update ocean mask on velocity grids
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          ! update ocean mask on u-grid
          ip1 = i+1
          if (ip1.eq.maxi+1) ip1=1
          if (k.ge.max(k1(i,j),k1(ip1,j))) then
            mask_u(i,j,k) = 1
          else
            mask_u(i,j,k) = 0
          endif
          ! update ocean mask on v-grid
          jp1 = min(maxj,j+1)
          if (j.lt.maxj .and. k.ge.max(k1(i,j),k1(i,jp1))) then
            mask_v(i,j,k) = 1
          else
            mask_v(i,j,k) = 0
          endif
          ! update ocean mask on w-grid
          if (k.ge.k1(i,j) .and. k.lt.maxk) then
            mask_w(i,j,k) = 1
          else
            mask_w(i,j,k) = 0
          endif
        enddo
      enddo
    enddo

    ! update seabed depth h
    h = 0._wp
    rh = 0._wp
    do j=maxj+1,0,-1
     do i=0,maxi+1
      if(k1(i,j).le.maxk) then
       do k=k1(i,j),maxk
        h(3,i,j) = h(3,i,j) + dz(k)
       enddo
       rh(3,i,j) = 1._wp/h(3,i,j)
      endif
     enddo
    enddo
    do j=0,maxj+1
     do i=0,maxi
      h(1,i,j) = min(h(3,i,j),h(3,i+1,j))
      if (max(k1(i,j),k1(i+1,j)).le.maxk) rh(1,i,j) = 1._wp/h(1,i,j)
     enddo
     ! periodic copy (needed by the flux-form Coriolis stencil, which reaches the u-face i+1 at i=maxi)
     h(1,maxi+1,j) = h(1,1,j)
     rh(1,maxi+1,j) = rh(1,1,j)
    enddo
    do j=0,maxj
     do i=0,maxi+1
      h(2,i,j) = min(h(3,i,j),h(3,i,j+1))
      if (max(k1(i,j),k1(i,j+1)).le.maxk) rh(2,i,j) = 1._wp/h(2,i,j)
     enddo
    enddo

    ! derive mask on velocity grid
    do j=1,maxj
     do i=1,maxi
      ku(1,i,j) = max(k1(i,j),k1(i+1,j))
      ku(2,i,j) = max(k1(i,j),k1(i,j+1))
     enddo
    enddo

    ! array to avoid J term in flat regions
    ! For non-trivial coasts essential to avoid adding J term at non-Psi points.
    ! Hence first condition ensures (i,j) is a wet Psi point, 2nd that bottom is not flat.
    do j=1,maxj
       do i=1,maxi
          if ((max(k1(i,j),k1(i+1,j),k1(i,j+1),k1(i+1,j+1)).le.maxk) .and. &
             (k1(i,j).ne.k1(i,j+1).or.k1(i,j).ne.k1(i+1,j) .or.k1(i,j).ne.k1(i+1,j+1))) then
             getj(i,j) = .true.
          else
             getj(i,j) = .false.
          endif
       enddo
    enddo

    !--------------------------------------------------------
    ! update islands 
    !--------------------------------------------------------

    where (k1(1:maxi,1:maxj).gt.maxk) 
      map = 1    ! land
      map_isles = -1
    elsewhere
      map = 0     ! ocean
      map_isles = 0
    endwhere

    ! identify isles
    if (i_isl.eq.0) then
      n_isles = 0
    else
      n_isles = 1
    endif
    mainland_found = .false.
    do i=1,maxi
      do j=1,maxj
        if (map_isles(i,j).eq.-1) then   ! unclaimed land,found new island
          ! initialize
          islands = 0
          edge = 0
          call fill_island(i,j)   ! fill current island
          ! if the island reaches a polar row (i.e. j=1 or j=maxj), its edge should encircle the pole
          if (any(islands(:,1)==1)) then
            do ii=1,maxi
              if (map(ii,1)==0) edge(ii,1) = 1
            enddo
          endif
          if (any(islands(:,maxj)==1)) then
            do ii=1,maxi
              if (map(ii,maxj)==0) edge(ii,maxj) = 1
            enddo
          endif
          ! count number of cells in island
          ncells = count(islands==1)
          is_island = .false.
          is_mainland = .false.

          if (i_isl.eq.1) then
            ! manual island determination
            if (ncells>10) then
              if (islands(i_lm(lm_eur),j_lm(lm_eur)).eq.1) then
                ! Eurasia, set to mainland, island 1
                is_island = .true.
                is_mainland = .true.
              endif
              if (l_isl_ant .and. islands(i_lm(lm_ant),j_lm(lm_ant)).eq.1) then
                ! Antarctica
                is_island = .true.
              endif
              if (l_isl_aus .and. islands(i_lm(lm_aus),j_lm(lm_aus)).eq.1) then
                ! Australia
                is_island = .true.
              endif
              if (l_isl_grl .and. islands(i_lm(lm_grl),j_lm(lm_grl)).eq.1) then
                ! Greenland
                is_island = .true.
              endif
              if (l_isl_ame .and. islands(i_lm(lm_ame),j_lm(lm_ame)).eq.1) then
                ! America
                is_island = .true.
              endif
            endif
            if (is_island) then
              ! create new island
              if (is_mainland) then
                ! Mainland, island 1
                map_edge(:,:,1) = edge
                mainland_found = .true.
                where (islands.eq.1)
                  map_isles = 1
                endwhere
              else
                n_isles = n_isles+1 ! increase index
                if (n_isles.gt.maxisles) then
                  print *
                  print *,'ERROR: number of islands in the ocean larger than maximum allowed number: ', n_isles, '>', maxisles
                  print *,'increase maxisles in src/ocn/ocn_grid.f90'
                  stop 'ERROR: number of islands in the ocean larger than maximum allowed number, increase maxisles in src/ocn/ocn_grid.f90'
                endif
                map_edge(:,:,n_isles) = edge
                where (islands.eq.1)
                  map_isles = n_isles
                endwhere
              endif
            else
              ! landmass not selected as an island: mark it, it is resolved after the labelling
              ! (attached to a nearby island if there is one, otherwise to the mainland)
              where (islands.eq.1)
                map_isles = -2
              endwhere
            endif
          endif

          if (i_isl.eq.2) then
            ! manual island determination
            do n=1,n_isl
              if (islands(i_idx_isl(n),j_idx_isl(n)).eq.1) then
                is_island = .true.
                if (n.eq.1) is_mainland = .true.
              endif
            enddo
            if (is_island) then
              ! create new island
              if (is_mainland) then
                ! Mainland, island 1
                map_edge(:,:,1) = edge
                mainland_found = .true.
                where (islands.eq.1)
                  map_isles = 1
                endwhere
              else
                n_isles = n_isles+1 ! increase index
                if (n_isles.gt.maxisles) then
                  print *
                  print *,'ERROR: number of islands in the ocean larger than maximum allowed number: ', n_isles, '>', maxisles
                  print *,'increase maxisles in src/ocn/ocn_grid.f90'
                  stop 'ERROR: number of islands in the ocean larger than maximum allowed number, increase maxisles in src/ocn/ocn_grid.f90'
                endif
                map_edge(:,:,n_isles) = edge
                where (islands.eq.1)
                  map_isles = n_isles
                endwhere
              endif
            else
              ! add island to mainland (island 1)
              where (islands.eq.1)
                map_isles = 1
              endwhere
            endif
          endif

          if (i_isl.eq.0) then
            ! automatic island determination
            isl_area = sum(area, islands==1)*1.e-12_wp      ! mln km2
            if (isl_area>isl_area_min) then
              ! create new island (provisional label, in scan order; final labels are
              ! reordered by decreasing area after the loop, with the largest as mainland)
              n_isles = n_isles+1 ! increase index
              if (n_isles.gt.maxisles) then
                print *
                print *,'ERROR: number of islands in the ocean larger than maximum allowed number: ', n_isles, '>', maxisles
                print *,'increase maxisles in src/ocn/ocn_grid.f90'
                stop 'ERROR: number of islands in the ocean larger than maximum allowed number, increase maxisles in src/ocn/ocn_grid.f90'
              endif
              map_edge(:,:,n_isles) = edge
              where (islands.eq.1)
                map_isles = n_isles
              endwhere
            else
              ! sub-threshold land: mark to be merged into the mainland (done after the
              ! area ordering below, so it follows the largest landmass, not scan-order label 1)
              where (islands.eq.1)
                map_isles = -2
              endwhere
            endif
          endif

        endif
      enddo
    enddo

    if ((i_isl.eq.1 .or. i_isl.eq.2) .and. .not.mainland_found) then
      print *
      print *,'ERROR in ocn_grid_update: mainland (island 1) not found for i_isl =',i_isl
      if (i_isl.eq.1) then
        print *,'the Eurasia reference cell is not part of a landmass with more than 10 cells (e.g. paleo geography);'
      else
        print *,'the first island location (lon_isl(1),lat_isl(1)) is not on land;'
      endif
      print *,'use i_isl=0 (automatic) or i_isl=2 with suitable lon_isl/lat_isl'
      stop 'ERROR in ocn_grid_update: mainland (island 1) not found'
    endif

    ! for automatic island determination, order the landmass labels by decreasing area so
    ! that label 1 (the mainland) is the largest landmass and the remaining islands are
    ! indexed by decreasing area (deterministic, and a well-conditioned mainland reference).
    ! Physical results are invariant to island indexing, but the labelling is made reproducible.
    if (i_isl.eq.0 .and. n_isles.ge.1) then
      ! area of each provisional label
      do lo=1,n_isles
        a_isl(lo) = sum(area, map_isles.eq.lo)
      enddo
      ! selection sort of labels by decreasing area: perm(rk) = old label of the rk-th largest
      do lo=1,n_isles
        perm(lo) = lo
      enddo
      do rk=1,n_isles-1
        do mm=rk+1,n_isles
          if (a_isl(perm(mm)).gt.a_isl(perm(rk))) then
            itmp = perm(rk); perm(rk) = perm(mm); perm(mm) = itmp
          endif
        enddo
      enddo
      ! new label for each old label
      do rk=1,n_isles
        newlab(perm(rk)) = rk
      enddo
      ! relabel the landmass map (single pass; newlab is a bijection on 1..n_isles)
      do j=1,maxj
        do i=1,maxi
          if (map_isles(i,j).ge.1) map_isles(i,j) = newlab(map_isles(i,j))
        enddo
      enddo
      ! reorder the island edge maps consistently
      allocate(map_edge_tmp(maxi,maxj,maxisles))
      map_edge_tmp(:,:,1:n_isles) = map_edge(:,:,1:n_isles)
      do rk=1,n_isles
        map_edge(:,:,rk) = map_edge_tmp(:,:,perm(rk))
      enddo
      deallocate(map_edge_tmp)
    endif

    ! Land that belongs to no island (too small, or not selected) is attached to the closest island if it sits within a couple grid cells from it
    call attach_small_landmasses(map_isles, n_islet, islet_edge, islet_label)
    where (map_isles.eq.-2) map_isles = 1

    ! if several landmasses touch the polar row, they should be one landmass, not several.
    ! --> report and stop (via l_write_isl)
    do jr=1,2
      if (jr==1) then
        jrow = 1
      else
        jrow = maxj
      endif
      lab1 = 0
      do ii=1,maxi
        if (map_isles(ii,jrow)>=1) then
          if (lab1==0) then
            lab1 = map_isles(ii,jrow)
          else if (map_isles(ii,jrow)/=lab1) then
            print *,'ERROR: more than one landmass touches polar row j =',jrow
            print *,'landmass labels:',lab1,map_isles(ii,jrow)
            print *,'merge them manually (e.g. i_isl=2) or modify the land-sea mask'
            l_write_isl = .true.
            exit
          endif
        endif
      enddo
    enddo

    ! number of isles, remove the mainland
    n_isles = n_isles-1
    n_isles_land = n_isles
    pole_isl_s = .false.
    pole_isl_n = .false.

    ! east-west axis is mirrored and polar values are land (this bit is tricky and may
    ! need hand-editting if there are complex polar islands)
    map_isles_ext(1:maxi,1:maxj) = map_isles
    if (l_isl_pole) then
      ! the polar psi row gets the label of the largest landmass (total area) within the
      ! 2 rows next to the pole. If there is no land there, the pole is treated as an
      ! additional island, so that its psi is determined by the island path integral
      ! (single-valued pressure around the polar cap) instead of being pinned to the
      ! mainland value. Two landmasses both reaching the same polar row are not
      ! supported (they touch at the pole); this is checked above and stops the run.
      spole = largest_label(map_isles(:,1:2),map_isles)
      npole = largest_label(map_isles(:,maxj-1:maxj),map_isles)
      if (spole.eq.0) then
        n_isles = n_isles+1
        spole = n_isles+1
        pole_isl_s = .true.
      endif
      if (npole.eq.0) then
        n_isles = n_isles+1
        npole = n_isles+1
        pole_isl_n = .true.
      endif
      if (n_isles+1.gt.maxisles) then
        print *
        print *,'ERROR: number of landmasses incl. pole islands larger than maximum allowed number: ', n_isles+1, '>', maxisles
        print *,'increase maxisles in src/ocn/ocn_grid.f90'
        stop 'ERROR: number of islands in the ocean larger than maximum allowed number, increase maxisles in src/ocn/ocn_grid.f90'
      endif
    else
      ! legacy: highest label within the 2 rows next to the pole, 0 (=mainland psi) if no land
      spole = maxval(map_isles_ext(:,1:2))
      npole = maxval(map_isles_ext(:,maxj-1:maxj))
    endif
    ! a landmass assigned to a polar psi row should reach that row, otherwise its
    ! island path does not enclose the pole (known inconsistency, only reported)
    if (.not.pole_isl_s .and. spole>=2 .and. .not.any(map_isles(:,1)==spole)) &
      print *,'WARNING: south polar psi row assigned to landmass',spole,' which does not reach j=1'
    if (.not.pole_isl_n .and. npole>=2 .and. .not.any(map_isles(:,maxj)==npole)) &
      print *,'WARNING: north polar psi row assigned to landmass',npole,' which does not reach j=maxj'
    map_isles_ext(:,0) = spole
    map_isles_ext(:,maxj+1) = npole
    map_isles_ext(0,:) = map_isles_ext(maxi,:)
    map_isles_ext(maxi+1,:) = map_isles_ext(1,:)

    ! islands on psi grid
    do i=1,maxi
      do j=0,maxj
        psiles(i + j*maxi) = max(map_isles_ext(i,j),map_isles_ext(i+1,j),map_isles_ext(i,j+1),map_isles_ext(i+1,j+1))
      enddo
    enddo
    if (l_isl_pole) then
      ! psi must be constant along the polar rows: overwrite, because the max() above would
      ! mix labels where a landmass with a higher label touches the polar row
      do i=1,maxi
        psiles(i) = spole
        psiles(i + maxj*maxi) = npole
      enddo
    endif

    !--------------------------------------------------------
    ! process island edges
    !--------------------------------------------------------

    do i=1,n_isles_land+1
      call process_edge(map_edge(:,:,i))
    enddo
    do n=1,n_islet
      call process_edge(islet_edge(:,:,n))
    enddo

    !--------------------------------------------------------
    ! create paths from edges
    !--------------------------------------------------------

    do i = 2,n_isles_land+1
      call create_path(map_edge(:,:,i), npi(i-1), ipisl(:,i-1), jpisl(:,i-1), lpisl(:,i-1), map_path(:,:,i))
    enddo

    ! pole islands: closed path along the u-points of the T-row next to the pole
    if (pole_isl_s) then
      call create_pole_path(1, npi(spole-1), ipisl(:,spole-1), jpisl(:,spole-1), lpisl(:,spole-1), map_path(:,:,spole))
      map_edge(:,:,spole) = 0
      map_edge(:,1,spole) = 1
    endif
    if (pole_isl_n) then
      call create_pole_path(maxj, npi(npole-1), ipisl(:,npole-1), jpisl(:,npole-1), lpisl(:,npole-1), map_path(:,:,npole))
      map_edge(:,:,npole) = 0
      map_edge(:,maxj,npole) = 1
    endif

    ! A landmass attached to an island shares its streamfunction constant, so its loop belongs to the constraint of
    ! that island: the single constant is determined by the sum of the path integrals around all its landmasses. A
    ! landmass whose surrounding cells are not all wet has no closed loop and is left out of the constraint.
    do n=1,n_islet
      if (sum(islet_edge(:,:,n)).eq.0) then
        print *,'WARNING: no closed path around the landmass attached to island',islet_label(n)
        cycle
      endif
      i = islet_label(n)
      call create_path(islet_edge(:,:,n), n1, ip_tmp, jp_tmp, lp_tmp, map_path_tmp)
      if (n1.lt.1 .or. npi(i-1).lt.1) then
        ! create_path failed for the attached landmass or for the island itself (npi = -1): do not append
        print *,'WARNING: no valid path for the landmass attached to island',i,' (or for the island itself)'
        cycle
      endif
      if (npi(i-1)+n1.gt.mpi) stop 'ERROR in ocn_grid_update: path around island and attached landmasses too long'
      ipisl(npi(i-1)+1:npi(i-1)+n1,i-1) = ip_tmp(1:n1)
      jpisl(npi(i-1)+1:npi(i-1)+n1,i-1) = jp_tmp(1:n1)
      lpisl(npi(i-1)+1:npi(i-1)+n1,i-1) = lp_tmp(1:n1)
      where (map_path_tmp.gt.0) map_path(:,:,i) = map_path_tmp+npi(i-1)
      where (islet_edge(:,:,n).eq.1) map_edge(:,:,i) = 1
      npi(i-1) = npi(i-1)+n1
    enddo

    do i=1,n_isles
      if (npi(i) < 1) then
        print *,'ERROR: no valid path for island',i,' (landmass',i+1,'), npi =',npi(i)
        l_write_isl = .true.
        cycle
      endif
      if (npi(i).gt.mpi) then
        print *,'path integral around island too long'
        l_write_isl = .true.
      endif
      do j=1,npi(i)
        bad_idx = .false.
        if (abs(lpisl(j,i)).ne.1.and.abs(lpisl(j,i)).ne.2) then
          print *,'bad path: lpisl',j,i,lpisl(j,i)
          l_write_isl = .true.
        endif
        if (ipisl(j,i).gt.maxi.or.ipisl(j,i).lt.1) then
          print *,'bad path: ipisl',j,i,ipisl(j,i)
          bad_idx = .true.
          l_write_isl = .true.
        endif
        if (jpisl(j,i).gt.maxj.or.jpisl(j,i).lt.1) then
          print *,'bad path: jpisl',j,i,jpisl(j,i)
          bad_idx = .true.
          l_write_isl = .true.
        endif
        if (.not.bad_idx) then
          if (k1(ipisl(j,i),jpisl(j,i)).gt.maxk) then
            print *,'dry path',j,i,ipisl(j,i),jpisl(j,i),k1(ipisl(j,i),jpisl(j,i)),maxk
            l_write_isl = .true.
          endif
        endif
      enddo
    enddo

    if (l_write_isl .or. year.eq.1) then
      fnm = trim(out_dir)//"/check_islands.nc"
      call nc_create(fnm)
      call nc_open(fnm,ncid,writable=.TRUE.)
      call nc_write_dim(fnm,dim_time, x=empty_time, units="years BP", unlimited=.TRUE.,ncid=ncid)
      call nc_write_dim(fnm,dim_lon,x=lon,axis="x",ncid=ncid)
      call nc_write_dim(fnm,dim_lat,x=lat,axis="y",ncid=ncid)
      call nc_write_dim(fnm,"nisles",x=[(i, i=1,maxisles)],axis="z",ncid=ncid)
      call nc_close(ncid)

      call nc_open(fnm,ncid,writable=.TRUE.)
      call nc_write(fnm,dim_time,    real(year,wp), dim1=dim_time,start=[year],count=[1],ncid=ncid)    
      call nc_write(fnm,"k1",     k1(1:maxi,1:maxj),dims=[dim_lon,dim_lat,dim_time],start=[1,1,year],count=[maxi,maxj,1],long_name="density",units="?",ncid=ncid)
      call nc_write(fnm,"mask_ocn",     real(mask_ocn,wp),dims=[dim_lon,dim_lat,dim_time],start=[1,1,year],count=[maxi,maxj,1],long_name="density",units="?",ncid=ncid)
      call nc_write(fnm,"map_isles",     map_isles,dims=[dim_lon,dim_lat,dim_time],start=[1,1,year],count=[maxi,maxj,1],long_name="density",units="?",ncid=ncid)
      call nc_write(fnm,"map_edge",     map_edge,dims=[dim_lon,dim_lat,"nisles",dim_time],start=[1,1,1,year],count=[maxi,maxj,maxisles,1],long_name="density",units="?",ncid=ncid)
      call nc_write(fnm,"map_path",     map_path,dims=[dim_lon,dim_lat,"nisles",dim_time],start=[1,1,1,year],count=[maxi,maxj,maxisles,1],long_name="density",units="?",ncid=ncid)
      call nc_close(ncid)

      if (l_write_isl) stop
    endif


  end subroutine ocn_grid_update


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Subroutine :  c o m p u t e _ b a t h y
  ! Purpose  :  derive the discrete bathymetry (bottom-layer index k1, masked by the land/sea
  !             fraction) from the (real, possibly time-varying) ocean bed elevation
  !             z_bed: smooth -> optionally condition (steep-smooth/despike) -> truncate to the
  !             NOMINAL levels -> clamp to shelf depth -> apply the land/sea mask. Used in both
  !             ocn_grid_init (fixed bathymetry at start) and ocn_grid_update (dynamic bathymetry
  !             following sea level / GIA / sediment each year).
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine compute_bathy(z_bed, f_ocn)

    implicit none

    real(wp), intent(in) :: z_bed(:,:)   !! ocean bed elevation, relative to sea level, negative [m]
    real(wp), intent(in) :: f_ocn(:,:)   !! ocean fraction []

    integer :: k1p(maxi,maxj)   ! potential bottom-layer index (before applying the land/sea mask)

    topo = z_bed

    ! smooth the bathymetry with a binomial filter, over ocean cells only (land neighbours excluded)
    if (i_smooth.eq.1) then
      if (smooth_fac.gt.0._wp) call smooth_topo(topo, smooth_fac, f_ocn.gt.0._wp)
    else if (i_smooth.ne.0) then
      stop 'ERROR: ocn i_smooth must be 0 or 1'
    endif

    ! truncate to nominal depth levels -> potential bottom-layer index
    call truncate_topo(topo, k1p)
    ! minimum depth <-> shelf depth
    where (k1p.gt.k1_shelf) k1p = k1_shelf

    ! apply land/sea mask
    k1(1:maxi,1:maxj) = k1p(1:maxi,1:maxj)
    where (f_ocn.eq.0._wp) k1(1:maxi,1:maxj) = 99
    ! periodic boundary conditions in longitude
    k1(0,1:maxj) = k1(maxi,1:maxj)
    k1(maxi+1,1:maxj) = k1(1,1:maxj)
    ! North Pole and South Pole 'islands'
    k1(:,0) = 99
    k1(:,maxj+1) = 99

  end subroutine compute_bathy


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Subroutine :  s m o o t h _ t o p o
  ! Purpose  :  smooth bathymetry with a 1-2-1 binomial filter (9-point, [1 2 1]/4 x [1 2 1]/4),
  !             response cos^2(kx/2)*cos^2(ky/2): all 2dx modes (incl. the checkerboard) are
  !             removed in one pass, the response is in [0,1] and monotonic, and all weights are
  !             positive (no new extrema). smooth_fac is continuous: floor(smooth_fac) full passes
  !             plus a fractional pass (1-f)*topo + f*filtered with f = the remainder, so that the
  !             smoothing variance is ~0.5*smooth_fac grid cells^2 per direction.
  !             Only cells with mask=.true. are smoothed and used as neighbours (weights
  !             renormalised over them); periodic in longitude, one-sided at the first/last row.
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine smooth_topo(topo, smooth_fac, mask)

    implicit none

    real(wp), intent(inout) :: topo(:,:)
    real(wp), intent(in) :: smooth_fac
    logical, intent(in) :: mask(:,:)

    real(wp), parameter :: wb(-1:1) = [0.25_wp, 0.5_wp, 0.25_wp]

    integer :: ipass, npass, i, j, ii, jj, di, dj, im, jm
    real(wp) :: f, w, wsum, s
    real(wp), allocatable :: Y(:,:)

    im = size(topo,1)
    jm = size(topo,2)
    allocate(Y(im,jm))

    npass = ceiling(smooth_fac)

    do ipass=1,npass

      ! weight of the filtered field: 1 for full passes, the remainder for the last pass
      f = min(1._wp, smooth_fac-real(ipass-1,wp))

      Y = topo

      do j=1,jm
        do i=1,im
          if (.not.mask(i,j)) cycle
          s = 0._wp
          wsum = 0._wp
          do dj=-1,1
            jj = j+dj
            if (jj.lt.1 .or. jj.gt.jm) cycle
            do di=-1,1
              ii = modulo(i+di-1,im)+1
              if (.not.mask(ii,jj)) cycle
              w = wb(di)*wb(dj)
              s = s + w*Y(ii,jj)
              wsum = wsum + w
            enddo
          enddo
          topo(i,j) = (1._wp-f)*Y(i,j) + f*s/wsum
        enddo
      enddo

    enddo

    deallocate(Y)

  end subroutine smooth_topo


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Subroutine :  t r u n c a t e _ t o p o
  ! Purpose  :  truncate bathymetry to depth levels
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine truncate_topo(topo,k1)

    implicit none

    real(wp), intent(in) :: topo(:,:)
    integer, intent(out) :: k1(:,:)
    
    integer :: k


    k1 = 99
    do k=maxk,1,-1
      where (topo < zro_nom(k)) k1 = k
    enddo
    where (topo > zro_nom(maxk) .and. topo < 0) k1 = maxk


  end subroutine truncate_topo


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  f i l l _ i s l a n d
  ! Purpose  :  identify islands
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  recursive subroutine fill_island(i,j) 

    implicit none

    integer, intent(in) :: i, j

    integer :: im1, ip1, jm1, jp1


    if (map(i,j) == 1 .and. islands(i,j) == 0) then

      ! This is a contiguous cell - index it
      islands(i,j) = 1

      ! Check its perimeters for cells with a different value
      if (i > 1) then
        if (map((i-1),j).ne.1) edge((i-1),j) = 1 
      endif
      if (i > 1 .and. j > 1) then
        if (map((i-1),(j-1)) .ne. 1) edge((i-1),(j-1)) = 1
      endif
      if (i > 1 .and. j < maxj) then
        if (map((i-1),(j+1)) .ne. 1) edge((i-1),(j+1)) = 1
      endif
      if (i < maxi) then
        if (map(i+1,j) .ne. 1) edge(i+1,j) = 1
      endif
      if (i < maxi .and. j > 1) then
        if (map((i+1),(j-1)) .ne. 1) edge((i+1),(j-1)) = 1
      endif
      if (i < maxi .and. j < maxj) then
        if (map((i+1),(j+1)) .ne. 1) edge((i+1),(j+1)) = 1
      endif
      if (j > 1) then
        if (map(i,j-1) .ne. 1) edge(i,j-1) = 1
      endif
      if (j < maxj) then
        if (map(i,j+1) .ne. 1) edge(i,j+1) = 1
      endif

      ! And again for east-west boundary 
      if (i == 1) then
        if (map(maxi,j) .ne. 1) edge(maxi,j) = 1
        if (j > 1) then
          if (map(maxi,(j-1)) .ne. 1) edge(maxi,(j-1)) = 1
        endif
        if (j < maxj) then
          if (map(maxi,(j+1)) .ne. 1) edge(maxi,(j+1)) = 1
        endif
      endif
      if (i == maxi) then
        if (map(1,j) .ne. 1) edge(1,j) = 1
        if (j > 1) then
          if (map(1,(j-1)) .ne. 1) edge(1,(j-1)) = 1
        endif
        if (j < maxj) then
          if (map(1,(j+1)) .ne. 1) edge(1,(j+1)) = 1
        endif
      endif

      ! Now recursively search neighbouring cells
      ! West
      im1 = i-1
      if (im1 > 0) then
        call fill_island(im1,j)
      endif
      ! East
      ip1 = i+1
      if (ip1 < (maxi+1)) then
        call fill_island(ip1,j)
      endif
      ! South
      jm1 = j-1
      if (jm1 > 0) then
        call fill_island(i,jm1)
      endif
      ! North
      jp1 = j+1
      if (jp1 < (maxj+1)) then
        call fill_island(i,jp1)
      endif
      ! North-west
      im1 = i-1
      jp1 = j+1
      if (im1 > 0 .and. jp1 < (maxj+1)) then
        call fill_island(im1,jp1)
      endif
      ! South-west
      im1 = i-1
      jm1 = j-1
      if (im1 > 0 .and. jm1 > 0) then
        call fill_island(im1,jm1)
      endif
      ! North-east
      ip1 = i+1
      jp1 = j+1
      if (ip1 < (maxi+1) .and. jp1 < (maxj+1)) then
        call fill_island(ip1,jp1)
      endif
      ! South-east
      ip1 = i+1
      jm1 = j-1
      if (ip1 < (maxi+1) .and. jm1 > 0) then
        call fill_island(ip1,jm1)
      endif

      ! wrap east-west
      ! Jump west
      if (i == 1) then
        call fill_island(maxi,j)
        jm1 = j-1
        if (jm1 > 0) then
          call fill_island(maxi,jm1)
        endif
        jp1 = j+1
        if (jp1 < (maxj+1)) then
          call fill_island(maxi,jp1)
        endif
      endif
      ! Jump east
      if (i == maxi) then
        call fill_island(1,j)
        jm1 = j-1
        if (jm1 > 0) then
          call fill_island(1,jm1)
        endif
        jp1 = j+1
        if (jp1 < (maxj+1)) then
          call fill_island(1,jp1)
        endif
      endif

    endif

  end subroutine fill_island


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Subroutine :  a t t a c h _ s m a l l _ l a n d m a s s e s
  ! Purpose    :  give land that belongs to no island (map_isles = -2) the label of an island lying within
  !               n_attach cells, so that the psi points around it carry that island's streamfunction constant
  !               instead of being pinned to the mainland value psi = 0.
  !               Land further away from any island keeps its -2 marker and is tied to the mainland.
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine attach_small_landmasses(map_isles, n_islet, islet_edge, islet_label)

    implicit none

    integer, intent(inout) :: map_isles(:,:)
    integer, intent(out) :: n_islet                    !! number of attached landmasses
    integer, intent(out) :: islet_edge(:,:,:)          !! edge map of each attached landmass
    integer, intent(out) :: islet_label(:)             !! label of the island each one is attached to

    integer, allocatable :: map_new(:,:)
    integer :: i, j, ii, jj, iii, r, isl
    logical :: l_main
    integer, parameter :: n_attach = 2   ! search radius [cells]


    allocate(map_new, MOLD=map_isles)
    map_new = map_isles

    do j=1,maxj
      do i=1,maxi
        if (map_isles(i,j).ne.-2) cycle    ! land not belonging to any island
        isl = 0
        ! nearest labelled landmass, searching outward ring by ring. The mainland wins ties: a landmass that is
        ! no further from the mainland than from an island keeps psi = 0, as before
        do r=1,n_attach
          isl = 0
          l_main = .false.
          do jj=max(1,j-r),min(maxj,j+r)
            do ii=i-r,i+r
              if (max(abs(ii-i),abs(jj-j)).ne.r) cycle   ! ring of radius r only
              iii = ii
              if (iii.lt.1) iii = iii+maxi
              if (iii.gt.maxi) iii = iii-maxi
              if (map_isles(iii,jj).eq.1) l_main = .true.                             ! mainland
              if (map_isles(iii,jj).ge.2 .and. isl.eq.0) isl = map_isles(iii,jj)      ! island
            enddo
          enddo
          if (l_main) then
            isl = 0
            exit
          endif
          if (isl.gt.0) exit
        enddo
        if (isl.gt.0) map_new(i,j) = isl
      enddo
    enddo

    ! a landmass carries a single streamfunction constant: label it as a whole, and store its edge for the island
    ! constraint. Labels of the cells attached above are >=2 in map_new only, map_isles still holds -2 there.
    n_islet = 0
    islet_edge = 0
    islet_label = 0
    do j=1,maxj
      do i=1,maxi
        if (map_isles(i,j).eq.-2 .and. map_new(i,j).ge.2) then
          isl = map_new(i,j)
          islands = 0
          edge = 0
          call fill_island(i,j)
          where (islands.eq.1)
            map_isles = isl
            map_new = isl
          endwhere
          n_islet = n_islet+1
          if (n_islet.gt.size(islet_label)) stop 'ERROR in attach_small_landmasses: too many landmasses attached to islands'
          islet_edge(:,:,n_islet) = edge
          islet_label(n_islet) = isl
        endif
      enddo
    enddo

    map_isles = map_new

    deallocate(map_new)

  end subroutine attach_small_landmasses


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Subroutine :  p r o c e s s _ e d g e
  ! Purpose    :  remove dangling edge points and points with too many neighbours from an island edge
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine process_edge(map_edge)

    implicit none

    integer, intent(inout) :: map_edge(:,:)

    integer :: flag, flagi, sum1, sum2, sum1i, sum2i


    flag = 0
    do while (flag==0)
      sum1 = sum(map_edge)
      flagi = 0
      ! get rid of dangling edge points with only one neighbor in its four cell neighborhood
      do while (flagi==0)
        sum1i = sum(map_edge)
        call lonely_cell_edge(map_edge)
        sum2i = sum(map_edge)
        if (sum2i==sum1i) flagi = 1
      enddo
      flagi = 0
      ! clean edge, fix cells with too many neighbors
      do while (flagi==0)
        sum1i = sum(map_edge)
        call clean_edge(map_edge)
        sum2i = sum(map_edge)
        if (sum2i==sum1i) flagi = 1
      enddo
      sum2 = sum(map_edge)
      if (sum2==sum1) flag = 1
    enddo

  end subroutine process_edge


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  l o n e l y _ c e l l _ e d g e
  ! Purpose  :  find and remove lonely cells in island edges
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine lonely_cell_edge(map_edge)

    implicit none

    integer, intent(inout) :: map_edge(:,:)

    integer, allocatable :: map_edge_new(:,:)

    integer :: i, j, nbors


    allocate(map_edge_new, MOLD=map_edge)

    ! Set up output array
    map_edge_new = map_edge

    ! Loop through cells counting four cell neighbours
    do i=1,maxi
      do j=1,maxj
        nbors = 0
        ! Standard four cell neighbourhood
        if (j < maxj) then
          if (map_edge(i,j+1) == 1) nbors = nbors + 1
        endif
        if (i < maxi) then
          if (map_edge(i+1,j) == 1) nbors = nbors + 1
        endif
        if (j > 1) then
          if (map_edge(i,j-1) == 1) nbors = nbors + 1
        endif
        if (i > 1) then
          if (map_edge(i-1,j) == 1) nbors = nbors + 1
        endif
        ! East-west boundary cells
        if (i == 1) then
          if (map_edge(maxi,j) == 1) nbors = nbors + 1
        endif
        if (i == maxi) then 
          if (map_edge(1,j) == 1) nbors = nbors + 1
        endif
        ! If no or one neighbour, cell dies
        if (nbors<=1) map_edge_new(i,j) = 0
      enddo
    enddo

    map_edge = map_edge_new

    deallocate(map_edge_new)

  end subroutine lonely_cell_edge


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  c l e a n _ e d g e
  ! Purpose  :  clean island edges with too many neighbors
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine clean_edge(map_edge)

    implicit none

    integer, intent(inout) :: map_edge(:,:)

    integer, allocatable :: map_nbors(:,:)
    integer, allocatable :: map_sqr(:,:)

    integer :: i, j, ip1, nbors


    allocate(map_nbors, MOLD=map_edge)
    allocate(map_sqr, MOLD=map_edge)

    ! Loop through cells counting four cell neighbours
    do i=1,maxi
      do j=1,maxj
        if (map_edge(i,j).eq.1) then
          nbors = 0
          ! Standard four cell neighbourhood
          if (j < maxj) then
            if (map_edge(i,j+1) == 1) nbors = nbors + 1
          endif
          if (i < maxi) then
            if (map_edge(i+1,j) == 1) nbors = nbors + 1
          endif
          if (j > 1) then
            if (map_edge(i,j-1) == 1) nbors = nbors + 1
          endif
          if (i > 1) then
            if (map_edge(i-1,j) == 1) nbors = nbors + 1
          endif
          ! East-west boundary cells
          if (i == 1) then
            if (map_edge(maxi,j) == 1) nbors = nbors + 1
          endif
          if (i == maxi) then 
            if (map_edge(1,j) == 1) nbors = nbors + 1
          endif
          ! store neighbor count 
          map_nbors(i,j) = nbors
        else
          map_nbors(i,j) = 0
        endif
      enddo
    enddo

    do i=1,maxi
      ip1 = i+1
      if (ip1==maxi+1) ip1=1
      do j=1,maxj-1
        if (map_edge(i,j)==1 .and. map_edge(ip1,j)==1 .and. map_edge(i,j+1)==1 .and. map_edge(ip1,j+1)==1) then
          ! square of edge points found
          ! remove from edge those points in the square that have less than 3 neighbors
          if (map_nbors(i,  j  )<3) map_edge(i,  j  ) = 0
          if (map_nbors(ip1,j  )<3) map_edge(ip1,j  ) = 0
          if (map_nbors(i,  j+1)<3) map_edge(i,  j+1) = 0
          if (map_nbors(ip1,j+1)<3) map_edge(ip1,j+1) = 0
        endif
      enddo
    enddo

    deallocate(map_sqr, map_nbors)

  end subroutine clean_edge


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  c r e a t e _ p a t h
  ! Purpose  :  check island paths and save
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine create_path(map_edge, &
                        npi, ipisl, jpisl, lpisl, map_path)

    implicit none

    integer, intent(in) :: map_edge(:,:)

    integer, intent(out) :: npi        ! number of path points; -1 on error
    integer, dimension(:), intent(out) :: ipisl, jpisl, lpisl
    integer, dimension(:,:), intent(out) :: map_path

    integer :: i, j, n, nmax, firstx, firsty, lastx, lasty
    integer :: flag, endflag, lastcell
    integer, dimension(4) :: nbors


    ipisl = 0
    jpisl = 0
    lpisl = 0
    map_path = 0
    npi = -1
    nmax = size(ipisl)

    ! Work out most NW edge cell
    flag = 0
    firstx = -1
    firsty = -1
    do i=1,maxi
      do j=maxj,1,-1
        if (flag == 0 .and. map_edge(i,j).eq.1) then
          firstx = i 
          firsty = j
          flag = 1
        endif
      enddo
    enddo

    if (flag == 0) then
      print *,'ERROR in create_path: island edge map is empty, no start cell found'
      return
    endif

    ! Initialise path arrays
    lastx = firstx
    lasty = firsty
    n = 1
    endflag = 0

    ! Initialise path variables
    lastcell = 1

    ! Loop through cells finding four cell neighbours
    do while (endflag == 0)
      if (n > nmax) then
        print *,'ERROR in create_path: path longer than maximum length mpi =',nmax
        return
      endif
      i = lastx
      j = lasty
      map_path(lastx, lasty) = n
      nbors = 0
      ! Standard four cell neighbourhood
      if (i < maxi) then
        if (map_edge(i+1,j) == 1) nbors(2) = 1
      endif
      if (j < maxj) then
        if (map_edge(i,j+1) == 1) nbors(1) = 1
      endif
      if (i > 1) then
        if (map_edge(i-1,j) == 1) nbors(4) = 1
      endif
      if (j > 1) then 
        if (map_edge(i,j-1) == 1) nbors(3) = 1
      endif
      ! East-west boundary cells
      if (i == 1) then
        if (map_edge(maxi,j) == 1) nbors(4) = 1
      endif
      if (i == maxi) then
        if (map_edge(1,j) == 1) nbors(2) = 1
      endif
      ! Blank neighbours if this is the first cell
      if (n == 1) then
        nbors(1) = 0
        nbors(4) = 0
      endif
      ! Blank last neighbour
      nbors(lastcell) = 0
      ! Check that only one neighbour remains
      if (sum(nbors) > 1) then
        nbors(4) = 0
      endif
      if (sum(nbors) > 1) then
        nbors(1) = 0
      endif
      if (sum(nbors) > 1) then
        nbors(2) = 0
      endif
      if (sum(nbors) > 1) stop 'ERROR in create_path: ambiguous island edge (more than one neighbour left)'
      ! Act on neighbourhood information
      ! Need to note the interface rather than the cell!
      if (nbors(1) == 1) then
        ! North
        ipisl(n) = lastx
        jpisl(n) = lasty
        lpisl(n) = +2
        lastcell = 3
        lastx = lastx
        lasty = lasty + 1
      else if (nbors(2) == 1) then
        ! East
        ipisl(n) = lastx
        jpisl(n) = lasty
        lpisl(n) = +1
        lastcell = 4
        lastx = lastx + 1
        lasty = lasty 
      else if (nbors(3) == 1) then
        ! South
        ipisl(n) = lastx
        jpisl(n) = lasty - 1
        lpisl(n) = -2
        lastcell = 1
        lastx = lastx
        lasty = lasty - 1
      else if (nbors(4) == 1) then
        ! West
        ipisl(n) = lastx - 1
        jpisl(n) = lasty
        lpisl(n) = -1
        lastcell = 2
        lastx = lastx - 1
        lasty = lasty
      endif
      ! Check if this means the cell has cross the east-west boundary
      if (lastx == maxi + 1) then
        lastx = 1
      else if (lastx == 0) then
        lastx = maxi
      endif
      if (ipisl(n) == maxi + 1) then
        ipisl(n) = 1
      else if (ipisl(n) == 0) then
        ipisl(n) = maxi
      endif
      ! Check if we're back at the start cell
      if (lastx == firstx .and. lasty == firsty) then
        endflag = 1
      endif
      n = n + 1

    enddo

    npi = n-1

  end subroutine create_path


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  c r e a t e _ p o l e _ p a t h
  ! Purpose  :  closed island path around the polar cap, along the u-points
  !             of T-row jrow (1 = south pole, maxj = north pole)
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine create_pole_path(jrow, &
                              npi, ipisl, jpisl, lpisl, map_path)

    implicit none

    integer, intent(in) :: jrow

    integer, intent(out) :: npi
    integer, dimension(:), intent(out) :: ipisl, jpisl, lpisl
    integer, dimension(:,:), intent(out) :: map_path

    integer :: n


    ipisl = 0
    jpisl = 0
    lpisl = 0
    map_path = 0

    ! eastward along the row; the loop orientation only flips the sign of the island equation
    do n=1,maxi
      ipisl(n) = n
      jpisl(n) = jrow
      lpisl(n) = +1
      map_path(n,jrow) = n
    enddo
    npi = maxi

  end subroutine create_pole_path


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Function :  l a r g e s t _ l a b e l
  ! Purpose  :  label of the largest landmass (total area) present in map_sub,
  !             0 if map_sub contains no landmass
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  integer function largest_label(map_sub,map_isles)

    implicit none

    integer, dimension(:,:), intent(in) :: map_sub     ! part of map_isles to search
    integer, dimension(:,:), intent(in) :: map_isles   ! full landmass label map

    integer :: lab
    real(wp) :: a, a_max


    largest_label = 0
    a_max = -1._wp
    do lab=1,maxval(map_sub)
      if (any(map_sub.eq.lab)) then
        a = sum(area, map_isles.eq.lab)
        if (a.gt.a_max) then
          a_max = a
          largest_label = lab
        endif
      endif
    enddo

  end function largest_label


end module ocn_grid
