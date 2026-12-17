module m_drift_macrovars
contains
subroutine drift_macrovars(f,feq,rho,u,v,w)
   use mod_dimensions, only : nx,ny,nz
   use mod_D3Q27setup, only : nl
#ifdef _CUDA
   use cudafor
   use m_readinfile,  only : ntx,nty,ntz
#endif
   use m_wtime
   use m_drift_macrovars_kernel, only : drift_macrovars_kernel
   implicit none
   real, intent(inout) :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: feq(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: w(0:nx+1,0:ny+1,0:nz+1)
#ifdef _CUDA
   attributes(device) :: f,feq,rho,u,v,w
   integer :: tx,ty,tz,bx,by,bz
#endif
   integer, parameter :: icpu=2 ! Combined drift and macrovars timing.
   call cpustart(icpu)
#ifdef _CUDA
   tx=ntx; bx=(nx+tx/32-1)/(tx/32)
   ty=nty; by=(ny+ty-1)/ty
   tz=ntz; bz=(nz+tz-1)/tz
#endif
   call drift_macrovars_kernel &
#ifdef _CUDA
        <<<dim3(bx,by,bz),dim3(tx,ty,tz)>>> &
#endif
        (f,feq,rho,u,v,w)
   call cpufinish(icpu)
end subroutine
end module
