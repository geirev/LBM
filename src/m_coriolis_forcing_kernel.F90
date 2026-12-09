module m_coriolis_forcing_kernel
contains

#ifdef _CUDA
   attributes(global) &
#endif
   subroutine coriolis_forcing_kernel(external_forcing, &
                                      rho,u,v,uvel, &
                                      fcor,cosdir,sindir)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx,ny,nz
   implicit none

   real, intent(inout) :: external_forcing(3,0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    ::   u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    ::   v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)    :: uvel(nz)

   real, value :: fcor
   real, value :: cosdir,sindir

   real :: uref,vref,fac
   integer :: i,j,k

#ifdef _CUDA
   i = threadIdx%x + (blockIdx%x-1)*blockDim%x
   j = threadIdx%y + (blockIdx%y-1)*blockDim%y
   k = threadIdx%z + (blockIdx%z-1)*blockDim%z

   if (i > nx .or. j > ny .or. k > nz) return
#else
!$OMP PARALLEL DO COLLAPSE(3) DEFAULT(NONE) &
!$OMP PRIVATE(i,j,k,uref,vref,fac) &
!$OMP SHARED(external_forcing,rho,u,v,uvel,fcor,cosdir,sindir)
   do k=1,nz
   do j=1,ny
   do i=1,nx
#endif

      ! Reference horizontal velocity at this height
      uref = uvel(k)*cosdir
      vref = uvel(k)*sindir

      fac = rho(i,j,k)*fcor

      ! Negative physical force, consistent with
      ! du = -Fx/rho in forcings_apply_kernel.

      external_forcing(1,i,j,k) = &
         external_forcing(1,i,j,k) - fac*(v(i,j,k)-vref)

      external_forcing(2,i,j,k) = &
         external_forcing(2,i,j,k) + fac*(u(i,j,k)-uref)

#ifndef _CUDA
   enddo
   enddo
   enddo
!$OMP END PARALLEL DO
#endif

   end subroutine coriolis_forcing_kernel

end module m_coriolis_forcing_kernel
