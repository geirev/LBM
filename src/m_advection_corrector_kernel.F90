module m_advection_corrector_kernel
contains
#ifdef _CUDA
   attributes(global) &
#endif
   subroutine advection_corrector_kernel(tracerin, tracerstar, tracerout, u, v, w, tau, n)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx, ny, nz
   implicit none

   integer, value    :: n
   real, intent(in)  :: tracerin  (n*(nx+2), 0:ny+1, 0:nz+1)
   real, intent(in)  :: tracerstar(n*(nx+2), 0:ny+1, 0:nz+1)
   real, intent(out) :: tracerout (n*(nx+2), 0:ny+1, 0:nz+1)
   real, intent(in)  :: u(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: v(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: w(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: tau(0:nx+1, 0:ny+1, 0:nz+1)

   integer :: idx, i, j, k, idxp, idxm
   real :: uu, vv, ww, tt, dtx, dty, dtz, diff
   real :: t0, xm, xp, ym, yp, zm, zp, faces, edges, corners
   real, parameter :: kappa_mol = 1.0e-3

#ifdef _CUDA
   idx = threadIdx%x + (blockIdx%x - 1) * blockDim%x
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
      t0 = tracerstar(idx,j,k)
      xm = tracerstar(idxm,j,k)
      xp = tracerstar(idxp,j,k)
      ym = tracerstar(idx,j-1,k)
      yp = tracerstar(idx,j+1,k)
      zm = tracerstar(idx,j,k-1)
      zp = tracerstar(idx,j,k+1)

      ! First-order upwind advection.
      dtx = merge(t0-xm, xp-t0, uu > 0.0)
      dty = merge(t0-ym, yp-t0, vv > 0.0)
      dtz = merge(t0-zm, zp-t0, ww > 0.0)

      ! Group the fixed 27-point diffusion stencil by weight.
      faces = xm + xp + ym + yp + zm + zp
      edges = tracerstar(idx,j-1,k-1) + tracerstar(idxm,j,k-1) + &
              tracerstar(idxp,j,k-1) + tracerstar(idx,j+1,k-1) + &
              tracerstar(idxm,j-1,k) + tracerstar(idxp,j-1,k) + &
              tracerstar(idxm,j+1,k) + tracerstar(idxp,j+1,k) + &
              tracerstar(idx,j-1,k+1) + tracerstar(idxm,j,k+1) + &
              tracerstar(idxp,j,k+1) + tracerstar(idx,j+1,k+1)
      corners = tracerstar(idxm,j-1,k-1) + tracerstar(idxp,j-1,k-1) + &
              tracerstar(idxm,j+1,k-1) + tracerstar(idxp,j+1,k-1) + &
              tracerstar(idxm,j-1,k+1) + tracerstar(idxp,j-1,k+1) + &
              tracerstar(idxm,j+1,k+1) + tracerstar(idxp,j+1,k+1)
      diff = faces + 0.25*edges + 0.125*corners - 10.0*t0

      tracerout(idx,j,k) = 0.5*tracerin(idx,j,k)                       &
                         + 0.5*( t0                                    &
                         - (uu*dtx + vv*dty + ww*dtz)                  &
                         + tt*diff )

#ifndef _CUDA
   end do
   end do
   end do
!$OMP END PARALLEL DO
#endif

   end subroutine advection_corrector_kernel


! Single scalar: direct spatial indexing, no runtime division.
#ifdef _CUDA
   attributes(global) &
#endif
   subroutine advection_corrector_scalar_kernel(tracerin, tracerstar, tracerout, u, v, w, tau)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx, ny, nz
   implicit none

   real, intent(in)  :: tracerin  (0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(in)  :: tracerstar(0:nx+1, 0:ny+1, 0:nz+1)
   real, intent(out) :: tracerout (0:nx+1, 0:ny+1, 0:nz+1)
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
      t0 = tracerstar(i,j,k)
      xm = tracerstar(im,j,k)
      xp = tracerstar(ip,j,k)
      ym = tracerstar(i,j-1,k)
      yp = tracerstar(i,j+1,k)
      zm = tracerstar(i,j,k-1)
      zp = tracerstar(i,j,k+1)

      ! First-order upwind advection.
      dtx = merge(t0-xm, xp-t0, uu > 0.0)
      dty = merge(t0-ym, yp-t0, vv > 0.0)
      dtz = merge(t0-zm, zp-t0, ww > 0.0)

      ! Group the fixed 27-point diffusion stencil by weight.
      faces = xm + xp + ym + yp + zm + zp
      edges = tracerstar(i,j-1,k-1) + tracerstar(im,j,k-1) + &
              tracerstar(ip,j,k-1) + tracerstar(i,j+1,k-1) + &
              tracerstar(im,j-1,k) + tracerstar(ip,j-1,k) + &
              tracerstar(im,j+1,k) + tracerstar(ip,j+1,k) + &
              tracerstar(i,j-1,k+1) + tracerstar(im,j,k+1) + &
              tracerstar(ip,j,k+1) + tracerstar(i,j+1,k+1)
      corners = tracerstar(im,j-1,k-1) + tracerstar(ip,j-1,k-1) + &
              tracerstar(im,j+1,k-1) + tracerstar(ip,j+1,k-1) + &
              tracerstar(im,j-1,k+1) + tracerstar(ip,j-1,k+1) + &
              tracerstar(im,j+1,k+1) + tracerstar(ip,j+1,k+1)
      diff = faces + 0.25*edges + 0.125*corners - 10.0*t0

      tracerout(i,j,k) = 0.5*tracerin(i,j,k)                       &
                         + 0.5*( t0                                    &
                         - (uu*dtx + vv*dty + ww*dtz)                  &
                         + tt*diff )

#ifndef _CUDA
   end do
   end do
   end do
!$OMP END PARALLEL DO
#endif

   end subroutine advection_corrector_scalar_kernel

end module m_advection_corrector_kernel
