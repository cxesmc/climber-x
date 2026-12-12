!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : t r a n s p o r t _ s i c _ m o d
!
!  Purpose : sea ice transport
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
module transport_sic_mod

   use precision, only : wp
   use sic_grid, only : dx, dxv, dy, maxi, maxj
   use sic_params, only : dt, i_adv, cfl_adv_max
   use tridiag, only : tridiag_solve

   implicit none

   private
   public :: transport, transport_on_area

contains

  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  t r a n s p o r t
  !   Purpose    :  sea ice and snow on sea ice transport (advection)
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine transport(u, v, f_ocn, &
                      his, dh_dt_dyn, fax, fay)

    implicit none

    real(wp), dimension(:,:), intent(in) :: u   !! zonal sea ice drift velocity [m/s]
    real(wp), dimension(:,:), intent(in) :: v   !! meridional sea ice drift velocity [m/s]
    real(wp), dimension(:,:), intent(in) :: f_ocn   !! ocean fraction []

    real(wp), dimension(:,:), intent(inout) :: his  !! sea ice or snow thickness [m]
    real(wp), dimension(:,:), intent(out), optional :: dh_dt_dyn    !! sea ice or snow thickness change due to transport [m]
    real(wp), dimension(0:,:), intent(out), optional :: fax    !! zonal volume flux from advection [m3]
    real(wp), dimension(:,0:), intent(out), optional :: fay    !! meridional volume flux from advection [m3]

    logical :: is_sic_snow
    real(wp), dimension(maxi,maxj) :: his_old, his_tmp
    real(wp), dimension(0:maxi,maxj) :: fxl, afx
    real(wp), dimension(maxi,0:maxj) :: fyl, afy
    real(wp), dimension(maxi,maxj) :: adv_tendency
    real(wp) :: fxh, fyh
    real(wp), dimension(maxi,maxj) :: xa, xb, rp, rn
    integer :: i, j
    integer :: im1, ip1, ip2, jm1, jp1, jp2
    real(wp) :: uvel, vvel
    real(wp) :: pp, pm, qp, qm, qdp
    real(wp) :: xmax, xmin
    real(wp) :: cx, cy
    ! adaptive implicit advection (cfl_adv_max > 0)
    logical :: l_impl
    real(wp) :: vout, cout
    real(wp), dimension(maxi,maxj) :: alpha       ! explicit fraction of the outflow of each cell
    real(wp), dimension(0:maxi,maxj) :: ax, uxi   ! explicit fraction on zonal faces, implicit zonal volume per unit his [m3/(unit his)]
    real(wp), dimension(maxi,0:maxj) :: ay, vyi   ! explicit fraction on meridional faces, implicit meridional volume per unit his
    real(wp), dimension(0:maxi,maxj) :: fxi       ! zonal flux from the implicit part [m3]
    real(wp), dimension(maxi,0:maxj) :: fyi       ! meridional flux from the implicit part [m3]


    if (present(dh_dt_dyn)) then
      is_sic_snow = .true.
    else
      is_sic_snow = .false.
    endif

    his_old = his

    adv_tendency = 0._wp

    !--------------------------------------------------
    ! adaptive implicit advection (as for the ocean vertical advection, Shchepetkin 2015):
    ! where the total outflow Courant number of a cell (outflow volume per step / ocean area dx*dy*f_ocn)
    ! exceeds cfl_adv_max, only the fraction alpha = cfl_adv_max/C of its outflow is advected explicitly
    ! (upstream or FCT), the rest implicitly with upwind after the explicit step, as a zonal sweep followed
    ! by a meridional sweep. Each face takes the fraction of its donor cell. Each implicit sweep is an
    ! M-matrix system, so it is conservative and keeps his >= 0 at any Courant number.
    ! Identical to the explicit scheme wherever no cell exceeds cfl_adv_max (the velocities are then
    ! multiplied by exactly 1).
    !--------------------------------------------------
    alpha = 1._wp
    ax = 1._wp
    ay = 1._wp
    l_impl = .false.
    if (cfl_adv_max.gt.0._wp) then
      do j=1,maxj
        do i=1,maxi
          if (f_ocn(i,j).eq.0._wp) cycle
          ip1 = modulo(i,maxi)+1
          im1 = modulo(i-2,maxi)+1
          ! outflow volume per unit time and unit his, through faces that connect to ocean
          vout = 0._wp
          if (f_ocn(ip1,j).gt.0._wp) vout = vout + max(0._wp,u(i,j))*dy
          if (f_ocn(im1,j).gt.0._wp) vout = vout - min(0._wp,u(im1,j))*dy
          if (j.lt.maxj) then
            if (f_ocn(i,j+1).gt.0._wp) vout = vout + max(0._wp,v(i,j))*dxv(j)
          endif
          if (j.gt.1) then
            if (f_ocn(i,j-1).gt.0._wp) vout = vout - min(0._wp,v(i,j-1))*dxv(j-1)
          endif
          cout = vout*dt/(dx(j)*dy*f_ocn(i,j))
          if (cout.gt.cfl_adv_max) then
            alpha(i,j) = cfl_adv_max/cout
            l_impl = .true.
          endif
        enddo
      enddo
      if (l_impl) then
        ! each face takes the explicit fraction of its donor (upstream) cell
        do j=1,maxj
          do i=1,maxi
            ip1 = modulo(i,maxi)+1
            ax(i,j) = merge(alpha(i,j), alpha(ip1,j), u(i,j).gt.0._wp)
          enddo
        enddo
        ax(0,:) = ax(maxi,:)
        do j=1,maxj-1
          do i=1,maxi
            ay(i,j) = merge(alpha(i,j), alpha(i,j+1), v(i,j).gt.0._wp)
          enddo
        enddo
      endif
    endif


    if (i_adv.eq.1) then

      !--------------------------------------------------
      ! advection (upstream)
      !--------------------------------------------------

      ! volume flux calculation 

      ! X-direction
      do j=1,maxj
        do i=1,maxi
          if (i.lt.maxi) then
            ip1 = i+1
          else if (i.eq.maxi) then
            ip1 = 1
          endif
          if (f_ocn(i,j).eq.0._wp .or. f_ocn(ip1,j).eq.0._wp) then
            fxl(I,j)=0._wp
          else
            uvel = u(I,j)*ax(I,j)
            ! low order
            if (uvel.gt.0._wp) then
              fxl(I,j)=uvel*his(i,j)*dy*dt  ! m/s*m*m*s = m3
            else
              fxl(I,j)=uvel*his(ip1,j)*dy*dt
            endif
          endif
        enddo
      enddo
      ! periodic boundary conditions
      fxl(0,:) = fxl(maxI,:)

      ! Y-direction
      do j=1,maxj-1
        do i=1,maxi
          if (f_ocn(i,j).eq.0._wp .or. f_ocn(i,j+1).eq.0._wp) then
            fyl(i,J)=0._wp
          else
            vvel = v(i,J)*ay(i,J)
            ! low order
            if (vvel.gt.0._wp) then
              fyl(i,J)=vvel*his(i,j)*dxv(J)*dt  ! m/s*m*m*s = m3 
            else
              fyl(i,J)=vvel*his(i,j+1)*dxv(J)*dt  
            endif
          endif
        enddo
      enddo
      ! no meridional flux across South Pole and North Pole
      fyl(:,maxJ) = 0._wp
      fyl(:,0) = 0._wp

      do j=1,maxj
        do i=1,maxi
          if (f_ocn(i,j).gt.0._wp) then
            adv_tendency(i,j) = - (fxl(I,j)-fxl(I-1,j) + fyl(i,J)-fyl(i,J-1)) &
              / (dx(j)*dy*f_ocn(i,j)) & ! area of ocean in grid cell
              / dt
          endif
        enddo
      enddo

      if (present(fax)) then
        fax(0:,:) = fxl(0:,:)
        fay(:,0:) = fyl(:,0:)
      endif

    else if (i_adv.eq.2) then

      !--------------------------------------------------
      ! advection (FCT)
      !--------------------------------------------------

      ! volume flux calculation 
      ! for lower and high oder solutions

      ! X-direction
      do j=1,maxj
        do i=1,maxi
          if (i.lt.maxi) then
            ip1 = i+1
          else if (i.eq.maxi) then
            ip1 = 1
          endif
          if (f_ocn(i,j).eq.0._wp .or. f_ocn(ip1,j).eq.0._wp) then
            fxl(I,j)=0._wp
            afx(I,j)=0._wp
          else
            uvel = u(I,j)*ax(I,j)
            ! low order
            if (uvel.gt.0._wp) then
              fxl(I,j)=uvel*his(i,j)*dy*dt  ! m/s*m*m*s = m3
            else
              fxl(I,j)=uvel*his(ip1,j)*dy*dt
            endif
            ! high order
            fxh=0.5_wp*(his(i,j)+his(ip1,j))*uvel*dy*dt  ! m/s*m*m*s = m3
            ! high-low order
            afx(I,j)=fxh-fxl(I,j)
          endif
        enddo
      enddo
      ! periodic boundary conditions
      fxl(0,:) = fxl(maxI,:)
      afx(0,:) = afx(maxI,:)

      ! Y-direction
      do j=1,maxj-1
        do i=1,maxi
          if (f_ocn(i,j).eq.0._wp .or. f_ocn(i,j+1).eq.0._wp) then
            fyl(i,J)=0._wp
            afy(i,J)=0._wp
          else
            vvel = v(i,J)*ay(i,J)
            ! low order
            if (vvel.gt.0._wp) then
              fyl(i,J)=vvel*his(i,j)*dxv(J)*dt  ! m/s*m*m*s = m3 
            else
              fyl(i,J)=vvel*his(i,j+1)*dxv(J)*dt  
            endif
            ! high order
            fyh=0.5_wp*(his(i,j)+his(i,j+1))*vvel*dxv(J)*dt  ! m/s*m*m*s = m3
            ! high-low order
            afy(i,J)=fyh-fyl(i,J)
          endif
        enddo
      enddo
      ! no meridional flux across South Pole and North Pole
      fyl(:,maxJ) = 0._wp
      afy(:,maxJ) = 0._wp
      fyl(:,0) = 0._wp
      afy(:,0) = 0._wp

      ! STEP I: LOWER ORDER SOLUTION
      do j=1,maxj
        do i=1,maxi
          if (f_ocn(i,j).gt.0._wp) then
            his_tmp(i,j) = his(i,j)-(fxl(I,j)-fxl(I-1,j)+fyl(i,J)-fyl(i,J-1)) &
              / (dx(j)*dy*f_ocn(i,j)) ! ocean area in grid cell
          else
            his_tmp(i,j) = 0._wp
          endif
        enddo
      enddo

      !------------------------------------------------------
      ! 2D flux limiters
      !------------------------------------------------------

      ! apply eq. 14' of Zalesak 1979
      do j=1,maxj
        do i=1,maxi
          ip1=i+1
          if (ip1.eq.maxi+1) ip1=1
          im1=i-1
          if (im1.eq.0) im1=maxi
          ip2=i+2
          if (ip2.eq.maxi+1) ip2=1
          if (ip2.eq.maxi+2) ip2=2
          jm1=max(1,j-1)
          jp1=min(maxj,j+1)
          jp2=min(maxj,j+2)
          if (afx(I,j)*(his_tmp(ip1,j)-his_tmp(i,j)).lt.0._wp &
            .and. (afx(I,j)*(his_tmp(ip2,j)-his_tmp(ip1,j)).lt.0._wp .or. afx(I,j)*(his_tmp(i,j)-his_tmp(im1,j)).lt.0._wp)) then
            afx(I,j) = 0._wp
          endif
          if (afy(i,J)*(his_tmp(i,jp1)-his_tmp(i,j)).lt.0._wp &
            .and. (afy(i,J)*(his_tmp(i,jp2)-his_tmp(i,jp1)).lt.0._wp .or. afy(i,J)*(his_tmp(i,j)-his_tmp(i,jm1)).lt.0._wp)) then
            afy(i,J) = 0._wp
          endif
        enddo
      enddo
      afx(0,:) = afx(maxI,:)
    
      do j=1,maxj
        do i=1,maxi
          if (f_ocn(i,j).gt.0._wp) then
            xa(i,j)=max(his(i,j),his_tmp(i,j))
            xb(i,j)=min(his(i,j),his_tmp(i,j))
          else
            ! land cells must not bound the neighbouring ocean cells
            xa(i,j)=-1.e30_wp
            xb(i,j)=1.e30_wp
          endif
        enddo
      enddo
    
      do j=1,maxj
        do i=1,maxi
          im1=i-1
          if (im1.eq.0) im1=maxi
          ip1=i+1
          if (ip1.eq.maxi+1) ip1=1
          jm1=max(1,j-1)
          jp1=min(maxj,j+1)
          xmax = max(xa(im1,j),xa(ip1,j),xa(i,jm1),xa(i,jp1),xa(i,j))
          xmin = min(xb(im1,j),xb(ip1,j),xb(i,jm1),xb(i,jp1),xb(i,j))
          pp = max(0._wp,afx(Im1,j))-min(0._wp,afx(I,j))+max(0._wp,afy(i,Jm1))-min(0._wp,afy(i,J))
          pm = max(0._wp,afx(I,j))-min(0._wp,afx(Im1,j))+max(0._wp,afy(i,J))-min(0._wp,afy(i,Jm1))
          qp = (xmax-his_tmp(i,j))*(dx(j)*dy*f_ocn(i,j))
          qm = (his_tmp(i,j)-xmin)*(dx(j)*dy*f_ocn(i,j))
          if (pp.lt.1.e-3_wp) then
            rp(i,j) = 0._wp
          else
            qdp = qp/pp
            rp(i,j) = min(1._wp,qdp)
          endif
          if (pm.lt.1.e-3_wp) then
            rn(i,j) = 0._wp
          else
            qdp = qm/pm
            rn(i,j) = min(1._wp,qdp)
          endif
        enddo
      enddo
    
      do j=1,maxj
        do i=1,maxi
          ip1 = i+1
          if (ip1.eq.maxi+1) ip1=1
          if (f_ocn(i,j).eq.0._wp .or. f_ocn(ip1,j).eq.0._wp) then
            afx(I,j) = 0._wp
          else
            if (afx(I,j).ge.0._wp) then
              cx = min(rp(ip1,j),rn(i,j))
            else
              cx = min(rp(i,j),rn(ip1,j))
            endif
            afx(I,j) = cx*afx(I,j)
          endif
        enddo
      enddo
      afx(0,:) = afx(maxI,:)
      do j=1,maxj-1 ! afy(:,0) and afy(:,maxj) are already set =0 above
        do i=1,maxi
          if (f_ocn(i,j).eq.0._wp .or. f_ocn(i,j+1).eq.0._wp) then
            afy(i,J) = 0._wp
          else
            if (afy(i,J).ge.0._wp) then
              cy = min(rp(i,j+1),rn(i,j))
            else
              cy = min(rp(i,j),rn(i,j+1))
            endif
            afy(i,J) = cy*afy(i,J)
          endif
        enddo
      enddo
    
      ! STEP II: HIGH ORDER CORRECTION   
      do j=1,maxj
        do i=1,maxi
          if (f_ocn(i,j).gt.0._wp) then
            his_tmp(i,j) = his_tmp(i,j)-(afx(I,j)-afx(I-1,j)+afy(i,J)-afy(i,J-1)) &
              / (dx(j)*dy*f_ocn(i,j))  ! ocean area in grid cell
          endif
        enddo
      enddo
    
      ! calculate the overall advective fluxes
      do j=1,maxj
        do i=1,maxi
          if (f_ocn(i,j).gt.0._wp) then
            adv_tendency(i,j) = (his_tmp(i,j) - his(i,j)) / dt
          endif
        enddo
      enddo
    
      if (present(fax)) then
        fax(0:,:) = fxl(0:,:) + afx(0:,:)
        fay(:,0:) = fyl(:,0:) + afy(:,0:)
      endif

    endif

    !--------------------------------------------------
    ! time step
    !--------------------------------------------------

    do j=1,maxj
      do i=1,maxi
        if (f_ocn(i,j).gt.0._wp) then
          his(i,j) = his(i,j) + dt*adv_tendency(i,j)
        endif
      enddo
    enddo

    ! implicit part of the adaptive implicit advection
    if (l_impl) then
      uxi = 0._wp
      do j=1,maxj
        do i=1,maxi
          ip1 = modulo(i,maxi)+1
          if (f_ocn(i,j).gt.0._wp .and. f_ocn(ip1,j).gt.0._wp) uxi(i,j) = (1._wp-ax(i,j))*u(i,j)*dy*dt
        enddo
      enddo
      uxi(0,:) = uxi(maxi,:)
      vyi = 0._wp
      do j=1,maxj-1
        do i=1,maxi
          if (f_ocn(i,j).gt.0._wp .and. f_ocn(i,j+1).gt.0._wp) vyi(i,j) = (1._wp-ay(i,j))*v(i,j)*dxv(j)*dt
        enddo
      enddo
      call implicit_upwind(f_ocn, uxi, vyi, his, fxi, fyi)
      if (present(fax)) then
        fax(0:,:) = fax(0:,:) + fxi(0:,:)
        fay(:,0:) = fay(:,0:) + fyi(:,0:)
      endif
    endif

    do j=1,maxj
      do i=1,maxi
        if (f_ocn(i,j).gt.0._wp) then
          if(his(i,j).lt.-1.e-1_wp) then
            print *,'WARNING! prognostic sea ice variable < 0'
            print *,'his,his_old,i,j',his(i,j),his_old(i,j),i,j
            if (i_adv.eq.2) print *,'his_tmp',his_tmp(i,j)
            print *,'adv explicit',dt*adv_tendency(i,j)
            print *,'u,v,alpha',u(i,j),v(i,j),alpha(i,j)
            if (i_adv.eq.2) print *,'afx,afy',-(afx(I,j)-afx(I-1,j)),-(afy(i,J)-afy(i,J-1))
          endif
        endif
      enddo
    enddo

    if (is_sic_snow) then
      ! calculate dynamical component 
      ! this is purely diagnostic
      where (f_ocn.gt.0._wp)
        dh_dt_dyn = (his - his_old)/dt 
      elsewhere
        dh_dt_dyn = 0._wp
      endwhere
    endif


  return

  end subroutine transport


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  i m p l i c i t _ u p w i n d
  !   Purpose    :  implicit (backward Euler) upwind advection of his with the given
  !                 face volumes per unit his, as a zonal sweep (periodic) followed by
  !                 a meridional sweep. Each sweep solves a tridiagonal M-matrix system
  !                 (positive diagonal, non-positive off-diagonals, diagonally dominant
  !                 by columns), so it conserves his and keeps it >= 0 for any Courant number.
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine implicit_upwind(f_ocn, ux, vy, his, fxi, fyi)

    implicit none

    real(wp), dimension(:,:), intent(in) :: f_ocn   !! ocean fraction []
    real(wp), dimension(0:,:), intent(in) :: ux     !! implicit volume through the east face of each cell per unit his [m3/(unit his)]
    real(wp), dimension(:,0:), intent(in) :: vy     !! implicit volume through the north face of each cell per unit his [m3/(unit his)]
    real(wp), dimension(:,:), intent(inout) :: his  !! sea ice or snow thickness, or sea ice concentration
    real(wp), dimension(0:,:), intent(out) :: fxi   !! zonal flux from the implicit part [m3]
    real(wp), dimension(:,0:), intent(out) :: fyi   !! meridional flux from the implicit part [m3]

    real(wp), dimension(maxi) :: a, b, c, r, x
    real(wp), dimension(maxj) :: am, bm, cm, rm, xm
    real(wp) :: area, ul, ur, vs, vn
    integer :: i, j, n, i0, ii, im, ip


    fxi = 0._wp
    fyi = 0._wp

    ! zonal sweep, row by row (periodic in longitude)
    do j=1,maxj
      if (all(ux(1:maxi,j).eq.0._wp)) cycle
      ! start the row after a face without implicit flux, so that the periodic system is tridiagonal
      i0 = 0
      do i=1,maxi
        if (ux(i,j).eq.0._wp) then
          i0 = i
          exit
        endif
      enddo
      do n=1,maxi
        ii = modulo(i0+n-1,maxi)+1
        im = modulo(ii-2,maxi)+1
        if (f_ocn(ii,j).gt.0._wp) then
          area = dx(j)*dy*f_ocn(ii,j)
          ul = ux(im,j)   ! west face
          ur = ux(ii,j)   ! east face
          a(n) = -max(0._wp,ul)                          ! inflow from the west
          c(n) = min(0._wp,ur)                           ! inflow from the east
          b(n) = area + max(0._wp,ur) - min(0._wp,ul)    ! cell + outflow
          r(n) = area*his(ii,j)
        else
          a(n) = 0._wp
          b(n) = 1._wp
          c(n) = 0._wp
          r(n) = his(ii,j)
        endif
      enddo
      if (i0.gt.0) then
        ! a(1) and c(maxi) belong to face i0, which carries no implicit flux
        call tridiag_solve(a,b,c,r,x,maxi)
      else
        ! every face of the row is implicit: cyclic tridiagonal system
        call cyclic_tridiag_solve(a,b,c,r,x,maxi)
      endif
      do n=1,maxi
        ii = modulo(i0+n-1,maxi)+1
        his(ii,j) = x(n)
      enddo
      do i=1,maxi
        ip = modulo(i,maxi)+1
        fxi(i,j) = max(0._wp,ux(i,j))*his(i,j) + min(0._wp,ux(i,j))*his(ip,j)
      enddo
      fxi(0,j) = fxi(maxi,j)
    enddo

    ! meridional sweep, column by column (no flux across the poles)
    do i=1,maxi
      if (all(vy(i,1:maxj-1).eq.0._wp)) cycle
      do j=1,maxj
        if (f_ocn(i,j).gt.0._wp) then
          area = dx(j)*dy*f_ocn(i,j)
          vs = vy(i,j-1)   ! south face
          vn = vy(i,j)     ! north face
          am(j) = -max(0._wp,vs)                          ! inflow from the south
          cm(j) = min(0._wp,vn)                           ! inflow from the north
          bm(j) = area + max(0._wp,vn) - min(0._wp,vs)    ! cell + outflow
          rm(j) = area*his(i,j)
        else
          am(j) = 0._wp
          bm(j) = 1._wp
          cm(j) = 0._wp
          rm(j) = his(i,j)
        endif
      enddo
      call tridiag_solve(am,bm,cm,rm,xm,maxj)
      his(i,:) = xm
      do j=1,maxj-1
        fyi(i,j) = max(0._wp,vy(i,j))*his(i,j) + min(0._wp,vy(i,j))*his(i,j+1)
      enddo
    enddo

    return

  end subroutine implicit_upwind


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  c y c l i c _ t r i d i a g _ s o l v e
  !   Purpose    :  solve a cyclic tridiagonal system (Sherman-Morrison, Numerical Recipes):
  !                 a(1) is the coefficient of x(n) in row 1, c(n) that of x(1) in row n
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine cyclic_tridiag_solve(a,b,c,r,x,n)

    implicit none

    integer, intent(in) :: n
    real(wp), dimension(:), intent(in) :: a, b, c, r
    real(wp), dimension(:), intent(out) :: x

    real(wp), dimension(n) :: bb, u, z
    real(wp) :: alpha, beta, gamma, fact


    beta  = a(1)     ! top-right corner
    alpha = c(n)     ! bottom-left corner
    gamma = -b(1)
    bb = b(1:n)
    bb(1) = b(1) - gamma
    bb(n) = b(n) - alpha*beta/gamma
    call tridiag_solve(a,bb,c,r,x,n)
    u = 0._wp
    u(1) = gamma
    u(n) = alpha
    call tridiag_solve(a,bb,c,u,z,n)
    fact = (x(1) + beta*x(n)/gamma) / (1._wp + z(1) + beta*z(n)/gamma)
    x(1:n) = x(1:n) - fact*z

    return

  end subroutine cyclic_tridiag_solve

  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  t r a n s p o r t _ o n _ a r e a
  !   Purpose    :  sea ice or snow volume transport as a tracer on sea ice area:
  !                 the volume flux through each face is the sea ice area flux 
  !                 times the thickness per ice area of the donor cell, 
  !                 so that thickness per ice area stays bounded by the donor values
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine transport_on_area(f_ocn, f_sic_old, fax_f, fay_f, &
                      his, dh_dt_dyn, fax, fay)

    implicit none

    real(wp), dimension(:,:), intent(in) :: f_ocn   !! ocean fraction []
    real(wp), dimension(:,:), intent(in) :: f_sic_old   !! sea ice concentration before transport []
    real(wp), dimension(0:,:), intent(in) :: fax_f    !! zonal sea ice area flux from advection [m2]
    real(wp), dimension(:,0:), intent(in) :: fay_f    !! meridional sea ice area flux from advection [m2]
    real(wp), dimension(:,:), intent(inout) :: his  !! grid-mean sea ice or snow thickness [m]
    real(wp), dimension(:,:), intent(out) :: dh_dt_dyn    !! sea ice or snow thickness change due to transport [m/s]
    real(wp), dimension(0:,:), intent(out) :: fax    !! zonal volume flux from advection [m3]
    real(wp), dimension(:,0:), intent(out) :: fay    !! meridional volume flux from advection [m3]

    real(wp), dimension(maxi,maxj) :: his_old, r, f_out, s
    integer :: i, j, ip1


    his_old = his

    ! thickness per ice area
    where (f_ocn.gt.0._wp .and. f_sic_old.gt.0._wp)
      r = his/f_sic_old
    elsewhere
      r = 0._wp
    endwhere

    ! gross outgoing sea ice area from each cell
    f_out = 0._wp
    do j=1,maxj
      do i=1,maxi
        ip1 = i+1
        if (ip1.eq.maxi+1) ip1=1
        f_out(i,j)   = f_out(i,j)   + max(0._wp,fax_f(i,j))
        f_out(ip1,j) = f_out(ip1,j) - min(0._wp,fax_f(i,j))
      enddo
    enddo
    do j=1,maxj-1
      do i=1,maxi
        f_out(i,j)   = f_out(i,j)   + max(0._wp,fay_f(i,j))
        f_out(i,j+1) = f_out(i,j+1) - min(0._wp,fay_f(i,j))
      enddo
    enddo

    ! scale outgoing volume fluxes where the area outflow exceeds the ice area in the cell
    ! (possible with the antidiffusive FCT fluxes), so that the volume stays positive
    do j=1,maxj
      do i=1,maxi
        if (f_out(i,j).gt.f_sic_old(i,j)*dx(j)*dy*f_ocn(i,j)) then
          s(i,j) = f_sic_old(i,j)*dx(j)*dy*f_ocn(i,j)/f_out(i,j)
        else
          s(i,j) = 1._wp
        endif
      enddo
    enddo

    ! volume fluxes = area fluxes * donor thickness per ice area
    fax = 0._wp
    do j=1,maxj
      do i=1,maxi
        ip1 = i+1
        if (ip1.eq.maxi+1) ip1=1
        fax(i,j) = fax_f(i,j)*merge(r(i,j)*s(i,j), r(ip1,j)*s(ip1,j), fax_f(i,j).gt.0._wp)
      enddo
    enddo
    fax(0,:) = fax(maxi,:)
    fay = 0._wp
    do j=1,maxj-1
      do i=1,maxi
        fay(i,j) = fay_f(i,j)*merge(r(i,j)*s(i,j), r(i,j+1)*s(i,j+1), fay_f(i,j).gt.0._wp)
      enddo
    enddo

    ! time step
    do j=1,maxj
      do i=1,maxi
        if (f_ocn(i,j).gt.0._wp) then
          his(i,j) = his(i,j) - (fax(i,j)-fax(i-1,j) + fay(i,j)-fay(i,j-1)) &
                                / (dx(j)*dy*f_ocn(i,j))  ! ocean area in grid cell
        endif
      enddo
    enddo

    ! calculate dynamical component, purely diagnostic
    where (f_ocn.gt.0._wp)
      dh_dt_dyn = (his - his_old)/dt 
    elsewhere
      dh_dt_dyn = 0._wp
    endwhere


  return

  end subroutine transport_on_area

end module transport_sic_mod
