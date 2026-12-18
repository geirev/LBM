module m_averaging_full_kernel
   implicit none
contains
#ifdef _CUDA
   attributes(global)&
#endif
   subroutine averaging_full_kernel(u, v, w, uave, vave, wave, uave2, vave2, wave2, invn)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx,ny,nz
   implicit none
   real, intent(in)      ::   u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)      ::   v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)      ::   w(0:nx+1,0:ny+1,0:nz+1)


   real, intent(inout) ::  uave(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) ::  vave(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) ::  wave(0:nx+1,0:ny+1,0:nz+1)

   real, intent(inout) :: uave2(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: vave2(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: wave2(0:nx+1,0:ny+1,0:nz+1)

   real, value :: invn  ! 1 / number of samples, including the new sample
   real :: delta
   integer :: i, j, k

#ifdef _CUDA
   i = threadIdx%x + (blockIdx%x - 1) * blockDim%x
   j = threadIdx%y + (blockIdx%y - 1) * blockDim%y
   k = threadIdx%z + (blockIdx%z - 1) * blockDim%z
   if (k > nz) return
   if (j > ny) return
   if (i > nx) return
#else
!$OMP PARALLEL DO PRIVATE(i,j,k,delta) SHARED(uave,vave,wave,uave2,vave2,wave2,u,v,w,invn)
   do k=1,nz
   do j=1,ny
   do i=1,nx
#endif
      ! Welford recurrence: running mean and M2 (not the raw second moment).
      delta=u(i,j,k)-uave(i,j,k)
      uave(i,j,k)=uave(i,j,k)+delta*invn
      uave2(i,j,k)=uave2(i,j,k)+delta*(u(i,j,k)-uave(i,j,k))

      delta=v(i,j,k)-vave(i,j,k)
      vave(i,j,k)=vave(i,j,k)+delta*invn
      vave2(i,j,k)=vave2(i,j,k)+delta*(v(i,j,k)-vave(i,j,k))

      delta=w(i,j,k)-wave(i,j,k)
      wave(i,j,k)=wave(i,j,k)+delta*invn
      wave2(i,j,k)=wave2(i,j,k)+delta*(w(i,j,k)-wave(i,j,k))
#ifndef _CUDA
    enddo
    enddo
    enddo
!$OMP END PARALLEL DO
#endif

end subroutine
end module
