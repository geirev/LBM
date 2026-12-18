module m_averaging_full_kernelfin
   implicit none
contains
#ifdef _CUDA
   attributes(global)&
#endif
   subroutine averaging_full_kernelfin(uave, vave, wave, uave2, vave2, wave2, Ti, lblanking, invn, umin)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx,ny,nz
   implicit none
   real, value :: invn, umin
   logical, intent(in) :: lblanking(0:nx+1,0:ny+1,0:nz+1)

   real, intent(in) ::  uave(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) ::  vave(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) ::  wave(0:nx+1,0:ny+1,0:nz+1)

   real, intent(in) :: uave2(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: vave2(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: wave2(0:nx+1,0:ny+1,0:nz+1)

   real, intent(inout) ::    Ti(0:nx+1,0:ny+1,0:nz+1)
   real :: Ti2, Umean2

   integer :: i, j, k

#ifdef _CUDA
   i = threadIdx%x + (blockIdx%x - 1) * blockDim%x
   j = threadIdx%y + (blockIdx%y - 1) * blockDim%y
   k = threadIdx%z + (blockIdx%z - 1) * blockDim%z
   if (k > nz) return
   if (j > ny) return
   if (i > nx) return
#else
!$OMP PARALLEL DO PRIVATE(i,j,k,Ti2,Umean2) &
!$OMP& SHARED(uave,vave,wave,uave2,vave2,wave2,Ti,lblanking,invn,umin)
   do k=1,nz
   do j=1,ny
   do i=1,nx
#endif
      ! Means are already normalised; M2/N gives the population variance.
      ! Ti is dimensionless: RMS of the resolved three-component fluctuations
      ! divided by the local time-mean horizontal wind speed.
      Ti2=(max(uave2(i,j,k),0.0)+max(vave2(i,j,k),0.0)+ &
           max(wave2(i,j,k),0.0))*(invn/3.0)
      Umean2=uave(i,j,k)**2+vave(i,j,k)**2

      Ti(i,j,k)=0.0
      if (.not.lblanking(i,j,k) .and. Umean2 > umin**2) then
         Ti(i,j,k)=sqrt(Ti2/Umean2)
      endif

#ifndef _CUDA
    enddo
    enddo
    enddo
!$OMP END PARALLEL DO
#endif

end subroutine
end module
