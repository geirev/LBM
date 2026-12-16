module m_advection_predictor_kernel
contains

#ifdef _CUDA
   attributes(global) &
#endif
   subroutine advection_predictor_kernel(tracerin, tracerstar, u, v, w, tau, n)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx, ny, nz
   implicit none

   integer, value    :: n
   real, intent(in)  :: tracerin  (n*(nx+2), 0:ny+1, 0:nz+1)
   real, intent(out) :: tracerstar(n*(nx+2), 0:ny+1, 0:nz+1)
   real, intent(in)  :: u(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: v(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: w(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: tau(0:nx+1, 0:ny+1, 0:nz+1)

   integer :: idx, i, j, k, idxp, idxm
   real :: uu, vv, ww, tt, dtx, dty, dtz, diff
   real :: t0, xm, xp, ym, yp, zm, zp, faces, edges, corners
   real, parameter :: kappa_mol = 1.0e-3

#ifdef _CUDA
   idx = threadIdx%x + (blockIdx%x - 1) * blockDim%x   ! flattened li index
   j   = threadIdx%y + (blockIdx%y - 1) * blockDim%y
   k   = threadIdx%z + (blockIdx%z - 1) * blockDim%z

   if (idx < n+1 .or. idx > n*(nx+1)) return
   if (j < 1 .or. j > ny) return
   if (k < 1 .or. k > nz) return
#else
!$OMP PARALLEL DO COLLAPSE(3) PRIVATE(idx,i,j,k,idxp,idxm,uu,vv,ww,tt,dtx,dty,dtz,diff) &
!$OMP& PRIVATE(t0,xm,xp,ym,yp,zm,zp,faces,edges,corners)
   do k = 1, nz
   do j = 1, ny
   do idx = n+1, n*(nx+1)
#endif

      i = (idx-1)/n

      uu = u(i,j,k)
      vv = v(i,j,k)
      ww = w(i,j,k)

      tt = (tau(i,j,k) - 0.5)/3.0
      tt = max(tt, 0.0)
      tt = min(tt, 0.16)
      tt = tt + kappa_mol

      ! Load the center and six face neighbors once.
      idxp = idx + n
      idxm = idx - n
      t0 = tracerin(idx,j,k)
      xm = tracerin(idxm,j,k)
      xp = tracerin(idxp,j,k)
      ym = tracerin(idx,j-1,k)
      yp = tracerin(idx,j+1,k)
      zm = tracerin(idx,j,k-1)
      zp = tracerin(idx,j,k+1)

      ! First-order upwind advection.
      dtx = merge(t0-xm, xp-t0, uu > 0.0)
      dty = merge(t0-ym, yp-t0, vv > 0.0)
      dtz = merge(t0-zm, zp-t0, ww > 0.0)

      ! Group the fixed 27-point diffusion stencil by weight.
      faces = xm + xp + ym + yp + zm + zp
      edges = tracerin(idx,j-1,k-1) + tracerin(idxm,j,k-1) + &
              tracerin(idxp,j,k-1) + tracerin(idx,j+1,k-1) + &
              tracerin(idxm,j-1,k) + tracerin(idxp,j-1,k) + &
              tracerin(idxm,j+1,k) + tracerin(idxp,j+1,k) + &
              tracerin(idx,j-1,k+1) + tracerin(idxm,j,k+1) + &
              tracerin(idxp,j,k+1) + tracerin(idx,j+1,k+1)
      corners = tracerin(idxm,j-1,k-1) + tracerin(idxp,j-1,k-1) + &
              tracerin(idxm,j+1,k-1) + tracerin(idxp,j+1,k-1) + &
              tracerin(idxm,j-1,k+1) + tracerin(idxp,j-1,k+1) + &
              tracerin(idxm,j+1,k+1) + tracerin(idxp,j+1,k+1)
      diff = faces + 0.25*edges + 0.125*corners - 10.0*t0

      tracerstar(idx,j,k) = t0                                        &
                          - (uu*dtx + vv*dty + ww*dtz)                 &
                          + tt*diff

#ifndef _CUDA
   end do
   end do
   end do
!$OMP END PARALLEL DO
#endif

   end subroutine advection_predictor_kernel

! Single scalar: direct spatial indexing, no runtime division.
#ifdef _CUDA
   attributes(global) &
#endif
   subroutine advection_predictor_scalar_kernel(tracerin, tracerstar, u, v, w, tau)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx, ny, nz
   implicit none

   real, intent(in)  :: tracerin  (0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(out) :: tracerstar(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: u(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: v(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: w(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: tau(0:nx+1, 0:ny+1, 0:nz+1)

   integer :: i, j, k, ip, im
   real :: uu, vv, ww, tt, dtx, dty, dtz, diff
   real :: t0, xm, xp, ym, yp, zm, zp, faces, edges, corners
   real, parameter :: kappa_mol = 1.0e-3

#ifdef _CUDA
   i   = threadIdx%x + (blockIdx%x - 1) * blockDim%x
   j   = threadIdx%y + (blockIdx%y - 1) * blockDim%y
   k   = threadIdx%z + (blockIdx%z - 1) * blockDim%z

   if (i < 1 .or. i > nx) return
   if (j < 1 .or. j > ny) return
   if (k < 1 .or. k > nz) return
#else
!$OMP PARALLEL DO COLLAPSE(3) PRIVATE(i,j,k,ip,im,uu,vv,ww,tt,dtx,dty,dtz,diff) &
!$OMP& PRIVATE(t0,xm,xp,ym,yp,zm,zp,faces,edges,corners)
   do k = 1, nz
   do j = 1, ny
   do i = 1, nx
#endif


      uu = u(i,j,k)
      vv = v(i,j,k)
      ww = w(i,j,k)

      tt = (tau(i,j,k) - 0.5)/3.0
      tt = max(tt, 0.0)
      tt = min(tt, 0.16)
      tt = tt + kappa_mol

      ! Load the center and six face neighbors once.
      ip = i + 1
      im = i - 1
      t0 = tracerin(i,j,k)
      xm = tracerin(im,j,k)
      xp = tracerin(ip,j,k)
      ym = tracerin(i,j-1,k)
      yp = tracerin(i,j+1,k)
      zm = tracerin(i,j,k-1)
      zp = tracerin(i,j,k+1)

      ! First-order upwind advection.
      dtx = merge(t0-xm, xp-t0, uu > 0.0)
      dty = merge(t0-ym, yp-t0, vv > 0.0)
      dtz = merge(t0-zm, zp-t0, ww > 0.0)

      ! Group the fixed 27-point diffusion stencil by weight.
      faces = xm + xp + ym + yp + zm + zp
      edges = tracerin(i,j-1,k-1) + tracerin(im,j,k-1) + &
              tracerin(ip,j,k-1) + tracerin(i,j+1,k-1) + &
              tracerin(im,j-1,k) + tracerin(ip,j-1,k) + &
              tracerin(im,j+1,k) + tracerin(ip,j+1,k) + &
              tracerin(i,j-1,k+1) + tracerin(im,j,k+1) + &
              tracerin(ip,j,k+1) + tracerin(i,j+1,k+1)
      corners = tracerin(im,j-1,k-1) + tracerin(ip,j-1,k-1) + &
              tracerin(im,j+1,k-1) + tracerin(ip,j+1,k-1) + &
              tracerin(im,j-1,k+1) + tracerin(ip,j-1,k+1) + &
              tracerin(im,j+1,k+1) + tracerin(ip,j+1,k+1)
      diff = faces + 0.25*edges + 0.125*corners - 10.0*t0

      tracerstar(i,j,k) = t0                                        &
                          - (uu*dtx + vv*dty + ww*dtz)                 &
                          + tt*diff

#ifndef _CUDA
   end do
   end do
   end do
!$OMP END PARALLEL DO
#endif

   end subroutine advection_predictor_scalar_kernel

end module m_advection_predictor_kernel
