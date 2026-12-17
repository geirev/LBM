module m_macrovars
contains
subroutine macrovars(rho,u,v,w,f)
   use mod_dimensions, only : nx,ny,nz
   use mod_D3Q27setup, only : nl
#ifdef _CUDA
   use cudafor
   use m_readinfile, only : ntx,nty,ntz
#endif
   use m_wtime
   use m_macrovars_kernel, only : macrovars_kernel
   implicit none
   real, intent(in) :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: w(0:nx+1,0:ny+1,0:nz+1)
#ifdef _CUDA
   attributes(device) :: f,rho,u,v,w
   integer :: tx,ty,tz,bx,by,bz
#endif
   integer, parameter :: icpu=32
   call cpustart(icpu)
#ifdef _CUDA
   tx=ntx; bx=(nx+tx-1)/tx
   ty=nty; by=(ny+ty-1)/ty
   tz=ntz; bz=(nz+tz-1)/tz
#endif
   call macrovars_kernel &
#ifdef _CUDA
        <<<dim3(bx,by,bz),dim3(tx,ty,tz)>>> &
#endif
        (f,rho,u,v,w)
   call cpufinish(icpu)
end subroutine
end module
