!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : g e o _ p a r a m s
!
!  Purpose : geography model parameters
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! Copyright (C) 2017-2022 Potsdam Institute for Climate Impact Research,
!                         Matteo Willeit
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
module geo_params

  use precision, only : wp
  use nml
  use control, only : out_dir
  use climber_grid, only : ni, nj

  implicit none

  integer :: i_geo

  logical :: l_visc_3d
  character (len=256) :: visc_1d_file
  character (len=256) :: visc_3d_file
  character (len=256) :: vilma_grid_file
  real(wp) :: f_visc_sd
  real(wp) :: sigma_log10_visc
  real(wp) :: visc_log10_min
  real(wp) :: visc_log10_max

  integer :: i_equilibrium
  logical :: l_z_bed_ini_eq
  real(wp) :: dz_bed_ini

  character (len=256) :: geo_ref_file
  integer :: i_z_bed_std
  real(wp) :: z_bed_std_const
  logical :: l_use_z_bed_std_lowres
  character (len=256) :: z_bed_std_file
  character (len=256) :: geo_eq_file

  character (len=256) :: z_bed_rel_file

  real(wp) :: f_crit
  real(wp) :: f_crit_eq
  logical :: l_ocn_below_shelf
  logical :: l_connect_ocn
  logical :: l_close_panama
  logical :: l_close_bering
  logical :: l_close_hudson
  logical :: l_close_baltic
  logical :: l_close_custom
  integer, parameter :: n_close_custom_max = 50
  integer :: i_close_custom(n_close_custom_max)
  integer :: j_close_custom(n_close_custom_max)
  integer :: n_close_custom
  integer :: i_fix_cell_grl

  real(wp) :: h_ice_min

  integer :: i_z_min_max
  real(wp) :: sigma_filter
  real(wp) :: z_ocn_max_quant

  integer :: i_lakes
  real(wp) :: lake_area_crit 
  real(wp) :: lake_sea_z_crit 

  real(wp) :: lon_ocn_origin
  real(wp) :: lat_ocn_origin

  integer :: n_coast_cells

  real(wp) :: gia_time_lag

  integer :: i_q_geo
  real(wp) :: q_geo_const
  character (len=256) :: q_geo_file

  integer :: i_q_geo_ice
  real(wp) :: q_geo_ice_const
  character (len=256) :: q_geo_ice_file

  character (len=256) :: sed_file

  logical :: l_write_timer

  logical :: l_output_hires

contains

    subroutine geo_params_init

    implicit none

    call geo_par_load(trim(out_dir)//"/geo_par.nml")


    return

    end subroutine geo_params_init


subroutine geo_par_load(filename)

    implicit none

    character (len=*) :: filename

    integer :: n


    ! Read parameters from file
    write(*,*) "geo parameters ==========="
    call nml_read(filename,"geo_par","i_geo",i_geo)
    call nml_read(filename,"geo_par","l_visc_3d",l_visc_3d)
    call nml_read(filename,"geo_par","visc_1d_file",visc_1d_file)
    call nml_read(filename,"geo_par","visc_3d_file",visc_3d_file)
    call nml_read(filename,"geo_par","vilma_grid_file",vilma_grid_file)
    call nml_read(filename,"geo_par","f_visc_sd",f_visc_sd)
    call nml_read(filename,"geo_par","sigma_log10_visc",sigma_log10_visc)
    call nml_read(filename,"geo_par","visc_log10_min",visc_log10_min)
    call nml_read(filename,"geo_par","visc_log10_max",visc_log10_max)
    call nml_read(filename,"geo_par","f_crit",f_crit)
    call nml_read(filename,"geo_par","f_crit_eq",f_crit_eq)
    call nml_read(filename,"geo_par","l_ocn_below_shelf",l_ocn_below_shelf)
    call nml_read(filename,"geo_par","l_connect_ocn",l_connect_ocn)
    call nml_read(filename,"geo_par","l_close_panama",l_close_panama)
    call nml_read(filename,"geo_par","l_close_bering",l_close_bering)
    call nml_read(filename,"geo_par","l_close_hudson",l_close_hudson)
    call nml_read(filename,"geo_par","l_close_baltic",l_close_baltic)
    call nml_read(filename,"geo_par","l_close_custom",l_close_custom)
    i_close_custom(:) = 0
    j_close_custom(:) = 0
    call nml_read(filename,"geo_par","i_close_custom",i_close_custom)
    call nml_read(filename,"geo_par","j_close_custom",j_close_custom)
    call nml_read(filename,"geo_par","i_fix_cell_grl",i_fix_cell_grl)
    call nml_read(filename,"geo_par","h_ice_min",h_ice_min)
    call nml_read(filename,"geo_par","i_z_min_max",i_z_min_max)
    call nml_read(filename,"geo_par","sigma_filter",sigma_filter)
    call nml_read(filename,"geo_par","z_ocn_max_quant",z_ocn_max_quant)
    call nml_read(filename,"geo_par","i_equilibrium",i_equilibrium)
    call nml_read(filename,"geo_par","l_z_bed_ini_eq",l_z_bed_ini_eq)
    call nml_read(filename,"geo_par","dz_bed_ini",dz_bed_ini)
    call nml_read(filename,"geo_par","geo_eq_file",geo_eq_file)
    call nml_read(filename,"geo_par","geo_ref_file",geo_ref_file)
    call nml_read(filename,"geo_par","i_z_bed_std",i_z_bed_std)
    call nml_read(filename,"geo_par","z_bed_std_const",z_bed_std_const)
    call nml_read(filename,"geo_par","z_bed_std_file",z_bed_std_file)
    call nml_read(filename,"geo_par","l_use_z_bed_std_lowres",l_use_z_bed_std_lowres)
    call nml_read(filename,"geo_par","z_bed_rel_file",z_bed_rel_file)
    call nml_read(filename,"geo_par","i_lakes",i_lakes)
    call nml_read(filename,"geo_par","lake_area_crit",lake_area_crit)
    call nml_read(filename,"geo_par","lake_sea_z_crit",lake_sea_z_crit)
    call nml_read(filename,"geo_par","lon_ocn_origin",lon_ocn_origin)
    call nml_read(filename,"geo_par","lat_ocn_origin",lat_ocn_origin)
    call nml_read(filename,"geo_par","n_coast_cells",n_coast_cells)
    call nml_read(filename,"geo_par","gia_time_lag",gia_time_lag)
    call nml_read(filename,"geo_par","i_q_geo",i_q_geo)
    call nml_read(filename,"geo_par","q_geo_const",q_geo_const)
    call nml_read(filename,"geo_par","q_geo_file",q_geo_file)
    call nml_read(filename,"geo_par","i_q_geo_ice",i_q_geo_ice)
    call nml_read(filename,"geo_par","q_geo_ice_const",q_geo_ice_const)
    call nml_read(filename,"geo_par","q_geo_ice_file",q_geo_ice_file)
    call nml_read(filename,"geo_par","sed_file",sed_file)
    call nml_read(filename,"geo_par","l_write_timer",l_write_timer)
    call nml_read(filename,"geo_par","l_output_hires",l_output_hires)

    ! check user-specified grid cells to be closed
    n_close_custom = 0
    if (l_close_custom) then
      do n=1,n_close_custom_max
        if (i_close_custom(n).le.0 .or. j_close_custom(n).le.0) exit
        n_close_custom = n
      enddo
      if (count(i_close_custom.gt.0).ne.n_close_custom .or. count(j_close_custom.gt.0).ne.n_close_custom) then
        print *,'ERROR in geo_par: i_close_custom and j_close_custom must contain the same number of positive indices'
        stop
      endif
      do n=1,n_close_custom
        if (i_close_custom(n).gt.ni .or. j_close_custom(n).gt.nj) then
          print *,'ERROR in geo_par: grid cell to be closed outside of grid: ',i_close_custom(n),j_close_custom(n)
          stop
        endif
      enddo
      print *,'closing custom ocean grid cells (i,j):'
      do n=1,n_close_custom
        print *,i_close_custom(n),j_close_custom(n)
      enddo
    endif


   return

end subroutine geo_par_load


end module geo_params
