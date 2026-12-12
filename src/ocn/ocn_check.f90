!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : o c n _ c h e c k
!
!  Purpose : check velocity range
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
module ocn_check

  use precision, only : wp
  use timer, only : year, doy
  use ocn_grid, only : k1, maxi, maxj, maxk, dx, dy, dz, mask_u, mask_v, mask_w
  use ocn_params, only : dt, l_adaptive_substep, crit_CFL_upper, cfl_number_max

  implicit none

  private
  public :: check_vel

contains


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  c h e c k _ v e l
  !   Purpose    :  check velocity range 
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine check_vel(u, error)

    implicit none

    real(wp), dimension(1:,0:,0:,:), intent(in) :: u
    logical, intent(inout) :: error

    integer :: i, j, k
    real(wp), dimension(maxj) :: u_min_CFL
    real(wp), dimension(maxj) :: u_max_CFL
    real(wp) :: v_min_CFL
    real(wp) :: v_max_CFL
    real(wp), dimension(maxk) :: w_max_CFL, w_min_CFL
    real(wp) :: w_lim
    real(wp), parameter :: vlim = 1._wp ! m/s
    real(wp) :: cfl_number_u, cfl_number_v, cfl_number_w
    
    cfl_number_max = 0._wp

    do j=1,maxj
      !u_min_CFL(j) = max(-vlim,-dx(j)/dt)
      !u_max_CFL(j) = min( vlim, dx(j)/dt)
      u_min_CFL(j) = -dx(j)/dt
      u_max_CFL(j) =  dx(j)/dt
    enddo
    !v_min_CFL = max(-vlim,-dy/dt)
    !v_max_CFL = min( vlim, dy/dt)
    v_min_CFL = -dy/dt
    v_max_CFL =  dy/dt
    
    ! vertical: donor cell is k for upward (w>0) and k+1 for downward (w<0) flow
    do k=1,maxk-1
       w_max_CFL(k) =  dz(k)/dt
       w_min_CFL(k) = -dz(k+1)/dt
    enddo
    w_max_CFL(maxk) =  dz(maxk)/dt   ! not used (mask_w=0 at k=maxk)
    w_min_CFL(maxk) = -dz(maxk)/dt   ! not used

    
    ! check CFL stability
    ! column-independent read-only scan; error is only ever set .true., handled as an .or.
    ! reduction so the incoming value is preserved and there is no race on the shared flag
    ! maximum CFL number is computed using max reduction
    !$omp parallel do collapse(2) private(i,j,k,cfl_number_u,cfl_number_v,cfl_number_w,w_lim) &
    !$omp reduction(.or.:error) reduction(max:cfl_number_max)
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          if (mask_u(i,j,k).eq.1) then
            if (u(1,i,j,k).ne.u(1,i,j,k)) then
              print *
              print *,'NaN velocity in ocn!'
              print *,'(i,j,k)',i,j,k
              print *,'doy',doy
              print *,'u',u(1,i,j,k)
              error = .true.
            else
              if (l_adaptive_substep) then
                cfl_number_u = abs(u(1,i,j,k)/u_max_CFL(j))
                cfl_number_max = max(cfl_number_max, cfl_number_u)
              endif
              if (u(1,i,j,k).gt.u_max_CFL(j)) then
                print *
                print *,'WARNING: violation of CFL criterium!'
                print *,'(i,j,k)',i,j,k
                print *,'doy',doy
                print *,'u',u(1,i,j,k)
                print *,'CFL: ',abs(u(1,i,j,k))*dt/dx(j)
                print *,'Try reducing the ocean time step dt_day_ocn in control.nml'
                if ((year>1 .and. doy>1) .or. (abs(u(1,i,j,k))*dt/dx(j).gt.10._wp)) error = .true.
              endif
              if (u(1,i,j,k).lt.u_min_CFL(j)) then
                print *
                print *,'WARNING: violation of CFL criterium!'
                print *,'(i,j,k)',i,j,k
                print *,'doy',doy
                print *,'u',u(1,i,j,k)
                print *,'CFL: ',abs(u(1,i,j,k))*dt/dx(j)
                print *,'Try reducing the ocean time step dt_day_ocn in control.nml'
                if ((year>1 .and. doy>1) .or. (abs(u(1,i,j,k))*dt/dx(j).gt.10._wp)) error = .true.
              endif
            endif
          endif
          if (mask_v(i,j,k).eq.1) then
            if (u(2,i,j,k).ne.u(2,i,j,k)) then
              print *
              print *,'NaN velocity in ocn!'
              print *,'(i,j,k)',i,j,k
              print *,'doy',doy
              print *,'v',u(2,i,j,k)
              error = .true.
            else
              if (l_adaptive_substep) then
                cfl_number_v = abs(u(2,i,j,k)/v_max_CFL)
                cfl_number_max = max(cfl_number_max, cfl_number_v)
              endif
              if (u(2,i,j,k).gt.v_max_CFL) then
                print *
                print *,'WARNING: violation of CFL criterium!'
                print *,'(i,j,k)',i,j,k
                print *,'doy',doy
                print *,'v',u(2,i,j,k)
                print *,'CFL: ',abs(u(2,i,j,k))*dt/dy
                print *,'Try reducing the ocean time step dt_day_ocn in control.nml'
                if ((year>1 .and. doy>1) .or. (abs(u(2,i,j,k))*dt/dy.gt.10._wp)) error = .true.
              endif
              if (u(2,i,j,k).lt.v_min_CFL) then
                print *
                print *,'WARNING: violation of CFL criterium!'
                print *,'(i,j,k)',i,j,k
                print *,'doy',doy
                print *,'v',u(2,i,j,k)
                print *,'CFL: ',abs(u(2,i,j,k))*dt/dy
                print *,'Try reducing the ocean time step dt_day_ocn in control.nml'
                if ((year>1 .and. doy>1) .or. (abs(u(2,i,j,k))*dt/dy.gt.10._wp)) error = .true.
              endif
            endif
         endif
         if (mask_w(i,j,k).eq.1) then
            if (u(3,i,j,k).ne.u(3,i,j,k)) then
               print *
               print *,'NaN velocity in ocn!'
               print *,'(i,j,k)',i,j,k
               print *,'doy',doy
               print *,'w',u(3,i,j,k)
               error = .true.
            else
               ! CFL limit of the donor cell (k for w>0, k+1 for w<0)
               w_lim = merge(w_max_CFL(k), -w_min_CFL(k), u(3,i,j,k).ge.0._wp)
               if (l_adaptive_substep) then
                  cfl_number_w = abs(u(3,i,j,k))/w_lim
                  cfl_number_max = max(cfl_number_max, cfl_number_w)
               endif
               if (abs(u(3,i,j,k)).gt.w_lim) then
                  print *
                  print *,'WARNING: violation of CFL criterium!'
                  print *,'(i,j,k)',i,j,k
                  print *,'doy',doy
                  print *,'w',u(3,i,j,k)
                  print *,'CFL: ',abs(u(3,i,j,k))/w_lim
                  print *,'Try reducing the ocean time step dt_day_ocn in control.nml'
                  !if ((year>1 .and. doy>1) .or. (abs(u(3,i,j,k))*dt/dz(k).gt.10._wp)) error = .true.
               endif
            endif
         endif
        enddo
      enddo
    enddo
    !$omp end parallel do

    if (cfl_number_max.gt.crit_CFL_upper) then
       print*, "high maximum CFL number: cfl_number_max: ",cfl_number_max
    endif
    
    return

  end subroutine check_vel


end module ocn_check
