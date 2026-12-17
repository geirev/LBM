module m_coriolis_forcing
contains

subroutine coriolis_forcing(external_forcing,rho,u,v,uvel)

   use mod_dimensions, only : nx,ny,nz
   use m_readinfile, only : fcor,udir
   use m_coriolis_forcing_kernel
   use m_wtime

#ifdef _CUDA
   use cudafor
   use m_readinfile, only : ntx,nty,ntz
#endif

   implicit none

   real, intent(inout) :: external_forcing(3,0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    ::   u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    ::   v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    :: uvel(nz)

#ifdef _CUDA
   attributes(device) :: external_forcing
   attributes(device) :: rho,u,v,uvel

   integer :: tx,ty,tz,bx,by,bz
#endif

   real, parameter :: pi = 3.14159265358979323846
   integer, parameter :: icpu = 26

   real :: cosdir,sindir

   if (fcor == 0.0) return

   call cpustart(icpu)

   cosdir = cos(udir*pi/180.0)
   sindir = sin(udir*pi/180.0)

#ifdef _CUDA
   tx = ntx
   ty = nty
   tz = ntz

   bx = (nx+tx-1)/tx
   by = (ny+ty-1)/ty
   bz = (nz+tz-1)/tz
#endif

   call coriolis_forcing_kernel &
#ifdef _CUDA
      <<<dim3(bx,by,bz),dim3(tx,ty,tz)>>> &
#endif
      (external_forcing,rho,u,v,uvel,fcor,cosdir,sindir)

   call cpufinish(icpu)

end subroutine coriolis_forcing

end module m_coriolis_forcing
