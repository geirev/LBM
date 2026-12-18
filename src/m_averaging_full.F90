module m_averaging_full
   implicit none
   ! Running means and Welford M2 sums of squared deviations.
   real,    dimension(:,:,:), allocatable, private, save :: uave, vave, wave
   real,    dimension(:,:,:), allocatable, private, save :: uave2, vave2, wave2
   real,    dimension(:,:,:), allocatable, private, save :: Ti


#ifdef _CUDA
   attributes(device) uave, vave, wave
   attributes(device) uave2, vave2, wave2
   attributes(device) Ti
#endif

contains
subroutine averaging_full(u,v,w,rho,pottemp,tracer,lblanking,lfinal)
   use mod_dimensions
#ifdef _CUDA
   use m_readinfile, only : ntx,nty,ntz
#endif
   use m_readinfile, only : itecout, p2l
   use m_averaging_full_kernel
   use m_averaging_full_kernelfin
   use m_diag
#ifdef _CUDA
   use cudafor
#endif
   use m_wtime, only : cpustart, cpufinish
   implicit none
   integer, parameter :: icpu = 8
   real, intent(inout)      :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout)      ::   u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout)      ::   v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout)      ::   w(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout)      :: tracer(:,:,:,:)
   real, intent(inout)      :: pottemp(:,:,:)
   logical, intent(in) :: lblanking(0:nx+1,0:ny+1,0:nz+1)  ! solid-node mask
#ifdef _CUDA
   attributes(device) :: u
   attributes(device) :: v
   attributes(device) :: w
   attributes(device) :: lblanking,rho,tracer,pottemp
#endif
   logical, intent(in) :: lfinal

   integer, save :: ifirst=1
   integer, save :: iave=0
   ! Minimum horizontal mean wind speed [m/s] for a meaningful TI.
   real, parameter :: umin_phys = 0.1
   real :: invn, umin


#ifdef _CUDA
   integer :: tx, ty, tz, bx, by, bz
#endif

   call cpustart(icpu)
   if (ifirst == 1) then
      print '(a)','Starting averaging.'
      allocate(  uave(0:nx+1,0:ny+1,0:nz+1) )
      allocate(  vave(0:nx+1,0:ny+1,0:nz+1) )
      allocate(  wave(0:nx+1,0:ny+1,0:nz+1) )
      allocate( uave2(0:nx+1,0:ny+1,0:nz+1) )
      allocate( vave2(0:nx+1,0:ny+1,0:nz+1) )
      allocate( wave2(0:nx+1,0:ny+1,0:nz+1) )
      allocate(    Ti(0:nx+1,0:ny+1,0:nz+1) )

      uave  =0.0; vave  =0.0; wave  =0.0; uave2 =0.0; vave2 =0.0; wave2 =0.0; Ti=0.0
      ifirst=0
   endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   iave=iave+1
   invn=1.0/real(iave)
#ifdef _CUDA
   tx=ntx; bx=(nx+tx-1)/tx
   ty=nty; by=(ny+ty-1)/ty
   tz=ntz; bz=(nz+tz-1)/tz
#endif
   call averaging_full_kernel&
#ifdef _CUDA
          &<<<dim3(bx,by,bz), dim3(tx,ty,tz)>>>&
#endif
          &(u, v, w, uave, vave, wave, uave2, vave2, wave2, invn)


   if (lfinal) then
      ! p2l%vel converts lattice velocity to m/s.
      umin=umin_phys/p2l%vel
      call averaging_full_kernelfin&
#ifdef _CUDA
          &<<<dim3(bx,by,bz), dim3(tx,ty,tz)>>>&
#endif
          &(uave, vave, wave, uave2, vave2, wave2, Ti, lblanking, invn, umin)

      call cpufinish(icpu)
      call diag(itecout,0,rho,uave,vave,wave,pottemp,tracer,lblanking,Ti)

      call cpustart(icpu)
      deallocate( uave , vave , wave , uave2 , vave2 , wave2 , Ti)
      ifirst=1
      iave=0
      print '(a)','Done with averaging.'
   endif

   call cpufinish(icpu)
end subroutine

end module
