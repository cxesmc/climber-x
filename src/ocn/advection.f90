!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++  
!
!  Module : a d v e c t i o n _ m o d
!
!  Purpose : ocean tracer advection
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
module advection_mod

  use precision, only : wp
  use ocn_grid, only : maxi, maxj, maxk, k1, dx, dxv, dy, dz, mask_ocn, mask_c, mask_u, mask_v, mask_w
  use ocn_params , only : dt, cfl_adv_max

  implicit none

  private
  public :: advection_fct

contains

  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  a d v e c t i o n _ f c t
  !   Purpose    :  Flux-Correction Transport scheme (Zalesak 1979)
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine advection_fct(f_ocn,u,tracer,flx_sur,flx_bot, &
                          fax,fay,faz,tracer_tendency)

    !$ use omp_lib

    implicit none

    real(wp), dimension(:,:), intent(in) :: f_ocn
    real(wp), dimension(:,:,:,:), intent(in) :: u
    real(wp), dimension(:,:,:), intent(in) :: tracer
    real(wp), dimension(:,:), intent(in) :: flx_sur
    real(wp), dimension(:,:), intent(in) :: flx_bot
    real(wp), dimension(0:,0:,0:), intent(out) :: fax
    real(wp), dimension(0:,0:,0:), intent(out) :: fay
    real(wp), dimension(0:,0:,0:), intent(out) :: faz
    real(wp), dimension(:,:,:), intent(out) :: tracer_tendency

    ! work arrays: every element that is read is either overwritten in each call or a boundary plane that stays zero.
    ! When called serially (grid loops parallel), the saved arrays are allocated and zeroed once and reused.
    ! When called from inside a parallel region (parallel over tracers), each call allocates its own arrays.
    real(wp), allocatable, dimension(:,:,:), save :: tracer_tmp_s, xa_s, xb_s, rp_s, rn_s
    real(wp), allocatable, dimension(:,:,:), save :: fxl_s, fyl_s, fzl_s, afx_s, afy_s, afz_s
    real(wp), allocatable, dimension(:,:,:) :: tracer_tmp, xa, xb, rp, rn
    real(wp), allocatable, dimension(:,:,:) :: fxl, fyl, fzl, afx, afy, afz
    logical :: in_par


    in_par = .false.
    !$ in_par = omp_in_parallel()

    if (in_par) then
      allocate(tracer_tmp(maxi,maxj,maxk), source=0._wp)
      allocate(fxl(0:maxi,0:maxj,0:maxk), source=0._wp)
      allocate(fyl(0:maxi,0:maxj,0:maxk), source=0._wp)
      allocate(fzl(0:maxi,0:maxj,0:maxk), source=0._wp)
      allocate(afx(0:maxi,0:maxj,0:maxk), source=0._wp)
      allocate(afy(0:maxi,0:maxj,0:maxk), source=0._wp)
      allocate(afz(0:maxi,0:maxj,0:maxk), source=0._wp)
      allocate(xa(maxi,maxj,maxk), source=0._wp)
      allocate(xb(maxi,maxj,maxk), source=0._wp)
      allocate(rp(maxi,maxj,maxk), source=0._wp)
      allocate(rn(maxi,maxj,maxk), source=0._wp)
      call advection_fct_kernel(f_ocn,u,tracer,flx_sur,flx_bot,fax,fay,faz,tracer_tendency, &
        tracer_tmp,fxl,fyl,fzl,afx,afy,afz,xa,xb,rp,rn)
    else
      if (.not.allocated(tracer_tmp_s)) then
        allocate(tracer_tmp_s(maxi,maxj,maxk), source=0._wp)
        allocate(fxl_s(0:maxi,0:maxj,0:maxk), source=0._wp)
        allocate(fyl_s(0:maxi,0:maxj,0:maxk), source=0._wp)
        allocate(fzl_s(0:maxi,0:maxj,0:maxk), source=0._wp)
        allocate(afx_s(0:maxi,0:maxj,0:maxk), source=0._wp)
        allocate(afy_s(0:maxi,0:maxj,0:maxk), source=0._wp)
        allocate(afz_s(0:maxi,0:maxj,0:maxk), source=0._wp)
        allocate(xa_s(maxi,maxj,maxk), source=0._wp)
        allocate(xb_s(maxi,maxj,maxk), source=0._wp)
        allocate(rp_s(maxi,maxj,maxk), source=0._wp)
        allocate(rn_s(maxi,maxj,maxk), source=0._wp)
      endif
      call advection_fct_kernel(f_ocn,u,tracer,flx_sur,flx_bot,fax,fay,faz,tracer_tendency, &
        tracer_tmp_s,fxl_s,fyl_s,fzl_s,afx_s,afy_s,afz_s,xa_s,xb_s,rp_s,rn_s)
    endif

   return

  end subroutine advection_fct


  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  !   Subroutine :  a d v e c t i o n _ f c t _ k e r n e l
  !   Purpose    :  Flux-Correction Transport scheme (Zalesak 1979), with work arrays passed in
  ! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  subroutine advection_fct_kernel(f_ocn,u,tracer,flx_sur,flx_bot, &
                          fax,fay,faz,tracer_tendency, &
                          tracer_tmp,fxl,fyl,fzl,afx,afy,afz,xa,xb,rp,rn)

    implicit none

    real(wp), dimension(:,:), intent(in) :: f_ocn
    real(wp), dimension(:,:,:,:), intent(in) :: u
    real(wp), dimension(:,:,:), intent(in) :: tracer
    real(wp), dimension(:,:), intent(in) :: flx_sur
    real(wp), dimension(:,:), intent(in) :: flx_bot
    real(wp), dimension(0:,0:,0:), intent(out) :: fax
    real(wp), dimension(0:,0:,0:), intent(out) :: fay
    real(wp), dimension(0:,0:,0:), intent(out) :: faz
    real(wp), dimension(:,:,:), intent(out) :: tracer_tendency
    real(wp), dimension(maxi,maxj,maxk), intent(inout) :: tracer_tmp, xa, xb, rp, rn
    real(wp), dimension(0:maxi,0:maxj,0:maxk), intent(inout) :: fxl, fyl, fzl, afx, afy, afz

    real(wp) :: tracer_ijk
    real(wp) :: ti, tip1, tj, tjp1, tk, tkp1   ! scalar tracer values (replace array temporaries)
    real(wp) :: fxh, fyh, fzh
    integer :: i, j, k
    integer :: im1, ip1, ip2, jm1, jp1, jp2, km1, kp1, kp2
    integer :: ipw(maxi), imw(maxi), ip2w(maxi)   ! precomputed zonally-wrapped i indices
    real(wp) :: uvel, vvel, wvel
    real(wp) :: dy_dz, dx_dz
    real(wp) :: maskr, flux_low
    real(wp) :: fzl_int, fzl_surf, fzl_bot     ! Z-flux candidates for the 4-way branchless select
    logical :: is_int, is_surf, is_bot
    real(wp), parameter :: f_min = 1.e-30_wp   ! floor for f_ocn in branchless denominators (land f_ocn=0)
    real(wp) :: pp, pm, qp, qm, qdp, thr
    real(wp), parameter :: eps_fct = 1.e-12_wp  ! FCT limiter: relative threshold on antidiffusive flux sums
    real(wp) :: xmax, xmin
    real(wp) :: tracer_tmp1
    ! adaptive implicit vertical advection (cfl_adv_max > 0)
    real(wp), allocatable, dimension(:,:,:) :: fe_c    ! explicit fraction of the vertical outflow of each cell
    real(wp), allocatable, dimension(:,:,:) :: fe_w    ! explicit fraction of w on each w-face (from its donor cell)
    logical :: l_impl
    real(wp) :: vol, ch, cv, wtop, wbot
    integer :: kd

    ! precompute zonally-wrapped i indices once (hoist modulo out of the grid loops below)
    do i=1,maxi
      ipw(i)  = modulo(i,maxi) + 1     ! i+1, wrapping maxi -> 1
      imw(i)  = modulo(i-2,maxi) + 1   ! i-1, wrapping 1 -> maxi
      ip2w(i) = modulo(i+1,maxi) + 1   ! i+2, wrapped
    enddo


    ! volume flux calculation 
    ! for low and high oder solutions

    ! X-direction
    !$omp parallel do collapse(2) private(i,j,k,ip1,uvel,ti,tip1,dy_dz,flux_low,fxh,maskr)
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          ! branchless: mask (0 on land) multiplies the flux; u and tracer are finite everywhere
          ip1 = ipw(i)
          uvel = u(1,i,j,k)
          ti   = tracer(i,j,k)
          tip1 = tracer(ip1,j,k)
          dy_dz = dy*dz(k)
          flux_low = uvel * merge(ti, tip1, uvel > 0._wp) * dy_dz * dt  ! low order, upstream
          fxh      = 0.5_wp*(ti+tip1)*uvel*dy_dz*dt                     ! high order, centered
          maskr = real(mask_u(i,j,k),wp)
          fxl(i,j,k) = maskr * flux_low
          afx(i,j,k) = maskr * (fxh - flux_low)
        enddo
      enddo
    enddo
    !$omp end parallel do

    ! periodic boundary conditions
    fxl(0,:,:) = fxl(maxi,:,:)
    afx(0,:,:) = afx(maxi,:,:)

    ! Y-direction
    !$omp parallel do collapse(2) private(i,j,k,vvel,tj,tjp1,dx_dz,flux_low,fyh,maskr)
    do k=1,maxk
      do j=1,maxj-1
        do i=1,maxi
          ! branchless: mask (0 on land) multiplies the flux; u and tracer are finite everywhere
          vvel = u(2,i,j,k)
          tj   = tracer(i,j,k)
          tjp1 = tracer(i,j+1,k)
          dx_dz = dxv(j)*dz(k)
          flux_low = vvel * merge(tj, tjp1, vvel > 0._wp) * dx_dz * dt  ! low order, upstream
          fyh      = 0.5_wp*(tj+tjp1)*vvel*dx_dz*dt                     ! high order, centered
          maskr = real(mask_v(i,j,k),wp)
          fyl(i,j,k) = maskr * flux_low
          afy(i,j,k) = maskr * (fyh - flux_low)
        enddo
      enddo
    enddo
    !$omp end parallel do

    ! no meridional flux across South Pole and North Pole
    fyl(:,0,:) = 0._wp
    afy(:,0,:) = 0._wp
    fyl(:,maxj,:) = 0._wp
    afy(:,maxj,:) = 0._wp

    ! adaptive implicit vertical advection (Shchepetkin 2015): where the total outflow Courant number of a cell
    ! (outflow volume per step / cell volume dx*dy*dz*f_ocn, horizontal Ch + vertical Cv) exceeds cfl_adv_max,
    ! only the fraction (cfl_adv_max-Ch)/Cv of its vertical outflow is advected explicitly (FCT); the rest is
    ! advected implicitly with upwind after the explicit step. Each w-face takes the fraction of its donor cell.
    ! The total w is divergence-free, so the explicit and implicit divergences cancel and a constant tracer stays
    ! constant; the implicit matrix is an M-matrix, so the scheme stays bounded and conservative at any Courant number.
    ! Identical to the explicit scheme wherever no cell exceeds cfl_adv_max.
    l_impl = .false.
    if (cfl_adv_max.gt.0._wp) then
      allocate(fe_c(maxi,maxj,maxk), fe_w(maxi,maxj,0:maxk))
      fe_c = 1._wp
      fe_w = 1._wp
      !$omp parallel do collapse(2) private(i,j,k,im1,vol,ch,cv,wtop,wbot)
      do j=1,maxj
        do i=1,maxi
          do k=1,maxk
            if (mask_c(i,j,k).ne.1) cycle
            im1 = imw(i)
            vol = dx(j)*dy*dz(k)*f_ocn(i,j)
            ch = (max(0._wp,u(1,i,j,k)) - min(0._wp,u(1,im1,j,k)))*dy*dz(k)
            if (j.lt.maxj) ch = ch + max(0._wp,u(2,i,j,k))*dxv(j)*dz(k)
            if (j.gt.1)    ch = ch - min(0._wp,u(2,i,j-1,k))*dxv(j-1)*dz(k)
            wtop = 0._wp
            wbot = 0._wp
            if (mask_w(i,j,k).eq.1) wtop = u(3,i,j,k)
            if (k.gt.1) then
              if (mask_w(i,j,k-1).eq.1) wbot = u(3,i,j,k-1)
            endif
            cv = (max(0._wp,wtop) - min(0._wp,wbot))*dx(j)*dy
            ch = ch*dt/vol
            cv = cv*dt/vol
            if (ch+cv.gt.cfl_adv_max) fe_c(i,j,k) = max(0._wp, cfl_adv_max-ch)/cv
          enddo
        enddo
      enddo
      !$omp end parallel do
      do j=1,maxj
        do i=1,maxi
          do k=1,maxk-1
            if (mask_w(i,j,k).ne.1) cycle
            kd = merge(k, k+1, u(3,i,j,k).gt.0._wp)   ! donor cell of the w-face at the top of layer k
            fe_w(i,j,k) = fe_c(i,j,kd)
            if (fe_w(i,j,k).lt.1._wp) l_impl = .true.
          enddo
        enddo
      enddo
    endif

    ! Z-direction
    !$omp parallel do collapse(2) private(i,j,k,kp1,wvel,tk,tkp1,fzl_int,fzh,fzl_surf,fzl_bot,is_int,is_surf,is_bot)
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          ! branchless 4-way select (interior / surface flux / bottom flux / zero); priority via nested merge.
          ! clamp k+1 to maxk so the interior expression is always in-bounds (it is discarded where mask_w=0,
          ! which includes the surface k=maxk, so the clamped value is never selected).
          kp1 = min(k+1,maxk)
          wvel = u(3,i,j,k)
          if (l_impl) then
            if (fe_w(i,j,k).lt.1._wp) wvel = wvel*fe_w(i,j,k)   ! explicit part only
          endif
          tk   = tracer(i,j,k)
          tkp1 = tracer(i,j,kp1)
          fzl_int  = wvel * merge(tk, tkp1, wvel > 0._wp) * dx(j)*dy * dt   ! interior low-order flux
          fzh      = 0.5_wp*(tk+tkp1)*wvel*dx(j)*dy*dt                      ! interior high-order flux
          fzl_surf = flx_sur(i,j)*dx(j)*dy*f_ocn(i,j)*dt                    ! atmosphere-ocean flux (k=maxk)
          fzl_bot  = flx_bot(i,j)*dx(j)*dy*f_ocn(i,j)*dt                    ! bottom ocean flux (k=k1-1)
          is_int  = mask_w(i,j,k).eq.1
          is_surf = (k.eq.maxk) .and. (mask_ocn(i,j).eq.1)
          is_bot  = k.eq.(k1(i,j)-1)
          fzl(i,j,k) = merge(fzl_int, merge(fzl_surf, merge(fzl_bot, 0._wp, is_bot), is_surf), is_int)
          afz(i,j,k) = merge(fzh-fzl_int, 0._wp, is_int)
        enddo
      enddo
    enddo
    !$omp end parallel do
    fzl(:,:,0) = 0._wp
    afz(:,:,0) = 0._wp
    ! geothermal bottom flux for full-depth columns (k1=1): their bottom face is at index 0,
    ! which lies outside the k=1..maxk loop above and would otherwise be lost
    do j=1,maxj
      do i=1,maxi
        if (k1(i,j).eq.1) then
          fzl(i,j,0) = flx_bot(i,j)*dx(j)*dy*f_ocn(i,j)*dt  ! m/s * K * m2*s = m3*K
        endif
      enddo
    enddo

    ! STEP I: LOWER ORDER SOLUTION
    !$omp parallel do collapse(2) private(i,j,k,tracer_ijk)
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          tracer_ijk = tracer(i,j,k)
          ! branchless mask_c; guard f_ocn (=0 on land) in the denominator
          tracer_tmp(i,j,k) = real(mask_c(i,j,k),wp) &
            * (tracer_ijk-(fxl(i,j,k)-fxl(i-1,j,k)+fyl(i,j,k)-fyl(i,j-1,k)+fzl(i,j,k)-fzl(i,j,k-1)) &
              / (dx(j)*dy*dz(k)*max(f_ocn(i,j),f_min)))
          ! for fluxes limits; land and sub-bottom cells must not bound the neighbouring ocean cells
          xa(i,j,k)=merge(max(tracer_ijk,tracer_tmp(i,j,k)), -1.e30_wp, mask_c(i,j,k).eq.1)
          xb(i,j,k)=merge(min(tracer_ijk,tracer_tmp(i,j,k)),  1.e30_wp, mask_c(i,j,k).eq.1)
        enddo
      enddo
    enddo
    !$omp end parallel do

    ! flux limiters

    ! apply eq. 14' of Zalesak 1979
    !$omp parallel do collapse(2) private(i,j,k,ip1,im1,ip2,jm1,jp1,jp2,km1,kp1,kp2)
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          ip1 = ipw(i)
          im1 = imw(i)
          ip2 = ip2w(i)
          jm1=max(1,j-1)
          jp1=min(maxj,j+1)
          jp2=min(maxj,j+2)
          km1=max(1,k-1)
          kp1=min(maxk,k+1)
          kp2=min(maxk,k+2)
          afx(i,j,k) = merge(0._wp, afx(i,j,k), &
            afx(i,j,k)*(tracer_tmp(ip1,j,k)-tracer_tmp(i,j,k)).lt.0._wp &
            .and. (afx(i,j,k)*(tracer_tmp(ip2,j,k)-tracer_tmp(ip1,j,k)).lt.0._wp .or. afx(i,j,k)*(tracer_tmp(i,j,k)-tracer_tmp(im1,j,k)).lt.0._wp))
          afy(i,j,k) = merge(0._wp, afy(i,j,k), &
            afy(i,j,k)*(tracer_tmp(i,jp1,k)-tracer_tmp(i,j,k)).lt.0._wp &
            .and. (afy(i,j,k)*(tracer_tmp(i,jp2,k)-tracer_tmp(i,jp1,k)).lt.0._wp .or. afy(i,j,k)*(tracer_tmp(i,j,k)-tracer_tmp(i,jm1,k)).lt.0._wp))
          afz(i,j,k) = merge(0._wp, afz(i,j,k), &
            afz(i,j,k)*(tracer_tmp(i,j,kp1)-tracer_tmp(i,j,k)).lt.0._wp &
            .and. (afz(i,j,k)*(tracer_tmp(i,j,kp2)-tracer_tmp(i,j,kp1)).lt.0._wp .or. afz(i,j,k)*(tracer_tmp(i,j,k)-tracer_tmp(i,j,km1)).lt.0._wp))
        enddo
      enddo
    enddo
    !$omp end parallel do

    ! flux ratios rp/rn
    !$omp parallel do collapse(2) private(i,j,k,im1,ip1,jm1,jp1,km1,kp1,xmax,xmin,pp,pm,qp,qm,qdp,vol,thr)
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          im1 = imw(i)
          ip1 = ipw(i)
          jm1=max(1,j-1)
          jp1=min(maxj,j+1)
          km1=max(1,k-1)
          kp1=min(maxk,k+1)
          xmax = max(xa(im1,j,k),xa(ip1,j,k),xa(i,jm1,k),xa(i,jp1,k),xa(i,j,km1),xa(i,j,kp1),xa(i,j,k))
          xmin = min(xb(im1,j,k),xb(ip1,j,k),xb(i,jm1,k),xb(i,jp1,k),xb(i,j,km1),xb(i,j,kp1),xb(i,j,k))
          pp = max(0._wp,afx(im1,j,k))-min(0._wp,afx(i,j,k))+max(0._wp,afy(i,jm1,k))-min(0._wp,afy(i,j,k))+max(0._wp,afz(i,j,km1))-min(0._wp,afz(i,j,k))
          pm = max(0._wp,afx(i,j,k))-min(0._wp,afx(im1,j,k))+max(0._wp,afy(i,j,k))-min(0._wp,afy(i,jm1,k))+max(0._wp,afz(i,j,k))-min(0._wp,afz(i,j,km1))
          vol = dx(j)*dy*dz(k)*f_ocn(i,j)
          qp = (xmax-tracer_tmp(i,j,k))*vol
          qm = (tracer_tmp(i,j,k)-xmin)*vol
          ! R+ = min(1,Q+/P+), R- = min(1,Q-/P-) (Zalesak 1979); antidiffusive in/outflow smaller than a
          ! fraction eps_fct of the cell tracer content is treated as zero (threshold relative to the
          ! tracer itself, so independent of tracer units). min(1,Q/P) = Q/max(P,Q) for Q>=0 avoids
          ! overflow for tiny P.
          thr = eps_fct*vol*abs(tracer_tmp(i,j,k)) + tiny(1._wp)
          qdp = max(0._wp,qp) / max(pp, qp, thr)
          rp(i,j,k) = merge(qdp, 0._wp, pp > thr)
          qdp = max(0._wp,qm) / max(pm, qm, thr)
          rn(i,j,k) = merge(qdp, 0._wp, pm > thr)
        enddo
      enddo
    enddo
    !$omp end parallel do

    ! apply flux limiters
    !$omp parallel do collapse(2) private(i,j,k,ip1,jp1,kp1)
    do k=1,maxk
      do j=1,maxj
        do i=1,maxi
          ! branchless: af* are already zero where their mask is off, so the limiter factor is
          ! harmless there; clamp jp1/kp1 to stay in bounds (the clamped cells are zero-af* cells)
          ip1 = ipw(i)
          jp1 = min(j+1,maxj)
          kp1 = min(k+1,maxk)
          afx(i,j,k) = afx(i,j,k) * merge(min(rp(ip1,j,k),rn(i,j,k)), min(rp(i,j,k),rn(ip1,j,k)), afx(i,j,k) >= 0._wp)
          afy(i,j,k) = afy(i,j,k) * merge(min(rp(i,jp1,k),rn(i,j,k)), min(rp(i,j,k),rn(i,jp1,k)), afy(i,j,k) >= 0._wp)
          afz(i,j,k) = afz(i,j,k) * merge(min(rp(i,j,kp1),rn(i,j,k)), min(rp(i,j,k),rn(i,j,kp1)), afz(i,j,k) >= 0._wp)
        enddo
      enddo
    enddo
    !$omp end parallel do

    !periodic b.c.
    afx(0,:,:) = afx(maxi,:,:)


    ! STEP II: HIGH ORDER CORRECTION

    !$omp parallel do collapse(2) private(i,j,k,tracer_tmp1)
    do k=1,maxk
       do j=1,maxj
          do i=1,maxi
             ! branchless mask_c; guard f_ocn (=0 on land) in the denominator
             tracer_tmp1 = tracer_tmp(i,j,k)-(afx(i,j,k)-afx(i-1,j,k)+afy(i,j,k)-afy(i,j-1,k)+afz(i,j,k)-afz(i,j,k-1)) &
                         / (dx(j)*dy*dz(k)*max(f_ocn(i,j),f_min))
             ! calculate the overall tracer tendency due to advection (zero on land via mask)
             tracer_tendency(i,j,k) = real(mask_c(i,j,k),wp) * (tracer_tmp1 - tracer(i,j,k)) / dt
          enddo
       enddo
    enddo
    !$omp end parallel do

    fax(0:,:,:) = fxl(0:,:,:) + afx(0:,:,:)
    fay(:,0:,:) = fyl(:,0:,:) + afy(:,0:,:)
    faz(:,:,0:) = fzl(:,:,0:) + afz(:,:,0:)

    ! implicit upwind advection with the remaining vertical velocity (1-fe_w)*w, columns with an implicit part only
    if (l_impl) then
      !$omp parallel do collapse(2) private(i,j)
      do j=1,maxj
        do i=1,maxi
          if (mask_ocn(i,j).ne.1) cycle
          if (k1(i,j).ge.maxk) cycle
          if (all(fe_w(i,j,k1(i,j):maxk-1).ge.1._wp)) cycle
          call implicit_column(i,j)
        enddo
      enddo
      !$omp end parallel do
    endif
    if (allocated(fe_c)) deallocate(fe_c, fe_w)


   return

  contains

    ! tridiagonal implicit upwind step of column (i,j) with q = (1-fe_w)*w*dx*dy*dt on the w-faces;
    ! the start value is the explicit result tracer + dt*tracer_tendency, the implicit flux is added to faz
    subroutine implicit_column(i,j)

      integer, intent(in) :: i, j
      integer :: k, kb
      real(wp), dimension(maxk) :: a, b, d, r, c
      real(wp) :: q, vk, m

      kb = k1(i,j)
      do k=kb,maxk
        vk = dx(j)*dy*dz(k)*f_ocn(i,j)
        d(k) = vk
        a(k) = 0._wp
        b(k) = 0._wp
        r(k) = vk*(tracer(i,j,k) + dt*tracer_tendency(i,j,k))
      enddo
      do k=kb,maxk-1
        q = (1._wp-fe_w(i,j,k))*u(3,i,j,k)*dx(j)*dy*dt   ! m3, implicit volume flux through the top of layer k
        if (q.gt.0._wp) then
          d(k)   = d(k) + q          ! upward: leaves k with c(k)
          a(k+1) = a(k+1) - q        ! enters k+1 with c(k)
        elseif (q.lt.0._wp) then
          d(k+1) = d(k+1) - q        ! downward: leaves k+1 with c(k+1)
          b(k)   = b(k) + q          ! enters k with c(k+1)
        endif
      enddo
      ! Thomas algorithm (a: coefficient of c(k-1), b: of c(k+1))
      do k=kb+1,maxk
        m = a(k)/d(k-1)
        d(k) = d(k) - m*b(k-1)
        r(k) = r(k) - m*r(k-1)
      enddo
      c(maxk) = r(maxk)/d(maxk)
      do k=maxk-1,kb,-1
        c(k) = (r(k) - b(k)*c(k+1))/d(k)
      enddo
      do k=kb,maxk
        tracer_tendency(i,j,k) = (c(k) - tracer(i,j,k))/dt
      enddo
      do k=kb,maxk-1
        q = (1._wp-fe_w(i,j,k))*u(3,i,j,k)*dx(j)*dy*dt
        faz(i,j,k) = faz(i,j,k) + q*merge(c(k), c(k+1), q.gt.0._wp)
      enddo

    end subroutine implicit_column

  end subroutine advection_fct_kernel


end module advection_mod
