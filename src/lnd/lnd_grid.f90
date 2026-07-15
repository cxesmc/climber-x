!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : l n d _ g r i d
!
!  Purpose : land model grid
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! Copyright (C) 2017-2022 Potsdam Institute for Climate Impact Research,
!                         Matteo Willeit and Andrey Ganopolski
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
module lnd_grid

  use precision, only : wp
  use climber_grid, only : ni, nj, lat

  implicit none

     integer :: i
  
     integer,  parameter :: nx = ni
     integer,  parameter :: ny = nj

     ! levels
     integer,  parameter :: nl = 5
     real(wp), dimension(0:nl) :: z = (/0._wp,0.1_wp,0.3_wp,0.7_wp,1.5_wp,3.1_wp/)! z(0) is overwritten with 0.5*h_snow
     real(wp), dimension(0:nl) :: z_int, dz, rdz, rdz_pos, rdz_neg
     ! levels for lakes, bottom layer adjusted for lake depth
     !integer,  parameter :: nl_l = 7
     !real(wp), dimension(0:nl_l) :: z_l = (/0._wp,0.2_wp,0.5_wp,1._wp,2._wp,10._wp,20._wp,50._wp/)! z_l(0) is overwritten with 0.5*h_snow
     integer,  parameter :: nl_l = 10
     real(wp), dimension(0:nl_l) :: z_l = (/0._wp,0.2_wp,0.5_wp,1._wp,2._wp,5._wp,10._wp,20._wp,30._wp,50._wp,100._wp/)! z_l(0) is overwritten with 0.5*h_snow
     !real(wp), dimension(0:nl_l) :: z_l = (/0._wp,0.2_wp,0.5_wp,1._wp,2._wp,5._wp,8._wp,11._wp,14._wp,17._wp,20._wp/)! z_l(0) is overwritten with 0.5*h_snow
     real(wp), dimension(0:nl_l) :: z_int_l, dz_l, rdz_l, rdz_pos_l, rdz_neg_l

     ! levels for carbon (including burial layer) 
     integer,  parameter :: nlc = nl+1
     real(wp), dimension(0:nlc) :: z_c 
     real(wp), dimension(0:nlc) :: z_int_c, dz_c, rdz_c, rdz_pos_c, rdz_neg_c

     ! surface types, PFTs
     integer,  parameter :: ntrees = 2 ! number of tree PFTs
     integer,  parameter :: ngrass = 2 ! number of grass PFTs
     integer,  parameter :: nshrub = 1 ! number of shrub PFTs
     integer,  parameter :: npft = ntrees + ngrass + nshrub ! total number of PFTs
     integer,  parameter :: nsurf = npft + 3 ! pfts + bare soil + lake + ice
     integer,  parameter :: nveg = npft + 1 ! pfts + bare soil

     integer,  parameter, dimension(nsurf) :: i_surf = [( i, i=1, nsurf )]
     integer,  parameter :: i_bare = npft + 1
     integer,  parameter :: i_lake = npft + 2
     integer,  parameter :: i_ice = npft + 3

     integer,  parameter, dimension(npft) :: i_pft = [( i, i=1, npft )]
     integer,  parameter, dimension(ntrees) :: i_trees = [( i, i=1, ntrees )]
     integer,  parameter, dimension(ngrass) :: i_grass = [( i, i=ntrees+1, ntrees+ngrass )]
     integer,  parameter, dimension(nshrub) :: i_shrub = [( i, i=ntrees+ngrass+1, npft )]   

     ! flags: (1=belonging, 0=not belonging)
     integer,  parameter, dimension(nsurf) :: flag_pft = [( 1, i=1, npft), ( 0, i=1, 3)]    
     integer,  parameter, dimension(nsurf) :: flag_veg = [( 1, i=1, nveg), ( 0, i=1, 2)]
     integer,  parameter, dimension(npft) :: flag_tree  = [( 1, i=1, ntrees), ( 0, i=ntrees+1, npft)]
     integer,  parameter, dimension(npft) :: flag_grass = [( 0, i=1, ntrees), ( 1, i=ntrees+1, ntrees+ngrass), ( 0, i=ntrees+ngrass+1, npft)]
     integer,  parameter, dimension(npft) :: flag_shrub = [( 0, i=1, ntrees+ngrass), ( 1, i=ntrees+ngrass+1, npft)]
     ! carbon
     integer,  parameter :: ncarb = 5
     integer,  parameter :: ic_min = 1
     integer,  parameter :: ic_peat = 2
     integer,  parameter :: ic_shelf = 3
     integer,  parameter :: ic_ice = 4
     integer,  parameter :: ic_lake = 5
     ! ground/snow types
     integer,  parameter :: nsoil = 3  ! vegetation, ice, lake
     integer,  parameter, dimension(nsoil) :: i_soil = (/1,2,3/)
     integer,  parameter :: is_veg = 1
     integer,  parameter :: is_ice = 2
     integer,  parameter :: is_lake = 3


contains

  subroutine lnd_grid_init

  implicit none

  integer :: k


    z(0) = 0._wp 
    dz(0) = 0._wp
    ! vertical layers thickness
    dz(1) = 0.5_wp * ( z(1) + z(2) )
    do k=2,nl-1
     dz(k) = 0.5_wp * ( z(k+1) - z(k-1) )
    enddo
    dz(nl) = z(nl) - z(nl-1)

    ! depth of vertical layer interfaces
    z_int(0) = 0._wp ! snow - soil interface
    do k=1,nl-1
     z_int(k) = 0.5_wp * ( z(k) + z(k+1) )
    enddo
    z_int(nl) = z(nl) + 0.5_wp * dz(nl)

    print *,'z',z
    print *,'z_int',z_int
    print *,'dz',dz

    ! reciprocals to speed up fortran
    rdz(1:nl) = 1._wp/dz(1:nl)
    do k=1,nl-1
     rdz_pos(k) = 1._wp/(z(k+1)-z(k))
    enddo
    rdz_pos(nl) = 0._wp
    do k=2,nl
     rdz_neg(k) = 1._wp/(z(k)-z(k-1))
    enddo

    ! for lakes
    z_l(0) = 0._wp 
    dz_l(0) = 0._wp
    ! vertical layers thickness
    dz_l(1) = 0.5_wp * ( z_l(1) + z_l(2) )
    do k=2,nl_l-1
     dz_l(k) = 0.5_wp * ( z_l(k+1) - z_l(k-1) )
    enddo
    dz_l(nl_l) = z_l(nl_l) - z_l(nl_l-1)

    ! depth of vertical layer interfaces
    z_int_l(0) = 0._wp ! snow - lake interface
    do k=1,nl_l-1
     z_int_l(k) = 0.5_wp * ( z_l(k) + z_l(k+1) )
    enddo
    z_int_l(nl_l) = z_l(nl_l) + 0.5_wp * dz_l(nl_l)

    ! reciprocals to speed up fortran
    rdz_l(1:nl_l) = 1._wp/dz_l(1:nl_l)
    do k=1,nl_l-1
     rdz_pos_l(k) = 1._wp/(z_l(k+1)-z_l(k))
    enddo
    rdz_pos_l(nl_l) = 0._wp
    do k=2,nl_l
     rdz_neg_l(k) = 1._wp/(z_l(k)-z_l(k-1))
    enddo

    ! for carbon
    z_c(0:nl) = z
    z_c(nlc) = z(nl) + dz(nl)! 4.7_wp
    dz_c(0) = 0._wp
    ! vertical layers thickness
    dz_c(1) = 0.5_wp * ( z_c(1) + z_c(2) )
    do k=2,nlc-1
     dz_c(k) = 0.5_wp * ( z_c(k+1) - z_c(k-1) )
    enddo
    dz_c(nlc) = z_c(nlc) - z_c(nlc-1)

    ! depth of vertical layer interfaces
    z_int_c(0) = 0._wp ! snow - soil interface
    do k=1,nlc-1
     z_int_c(k) = 0.5_wp * ( z_c(k) + z_c(k+1) )
    enddo
    z_int_c(nlc) = z_c(nlc) + 0.5_wp * dz_c(nlc)

    print *,'z_c',z_c
    print *,'z_int_c',z_int_c
    print *,'dz_c',dz_c

    ! reciprocals to speed up fortran
    rdz_c(1:nlc) = 1._wp/dz_c(1:nlc)
    do k=1,nlc-1
     rdz_pos_c(k) = 1._wp/(z_c(k+1)-z_c(k))
    enddo
    rdz_pos_c(nlc) = 0._wp
    do k=2,nlc
     rdz_neg_c(k) = 1._wp/(z_c(k)-z_c(k-1))
    enddo

  return

  end subroutine lnd_grid_init

end module lnd_grid



