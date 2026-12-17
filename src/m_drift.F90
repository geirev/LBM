module m_drift
contains
subroutine drift(f,feq)
   ! f: output after drift
   ! feq: post-collision distributions used as input to drift
   use mod_dimensions
   use mod_D3Q27setup, only : nl
#ifdef _CUDA
   use m_readinfile,  only : ntx,nty,ntz
   use cudafor, only : dim3
#endif
   use m_wtime
   use m_drift_kernel
   implicit none

   real, intent(inout) :: f  (nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: feq(nl,0:nx+1,0:ny+1,0:nz+1)
#ifdef _CUDA
   attributes(device) :: f, feq
   integer :: tx, ty, tz, bx, by, bz
#endif
   integer, parameter :: icpu=31

   call cpustart(icpu)

#ifdef _CUDA
   ! Parallelise over flattened (l,i) index in x, and j,k as usual
   tx = ntx; bx = (nl*nx + tx - 1) / tx
   ty = nty; by = (ny    + ty - 1) / ty
   tz = ntz; bz = (nz    + tz - 1) / tz
#endif

   call drift_kernel &
#ifdef _CUDA
        <<<dim3(bx,by,bz), dim3(tx,ty,tz)>>> &
#endif
        (f,feq)

   call cpufinish(icpu)

end subroutine
end module

