module m_fequil3
contains

subroutine fequil3(feq, rho, u, v, w)
   use mod_dimensions
   use mod_D3Q27setup
   use m_readinfile
   use m_readinfile, only : ibgk
#ifdef _CUDA
   use m_readinfile, only : ntx,nty,ntz
#endif
   use m_wtime
   use m_fequil3_kernel

   implicit none
   real, intent(in)      :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)      ::   u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)      ::   v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)      ::   w(0:nx+1,0:ny+1,0:nz+1)
   real, intent(out)     :: feq(nl,0:nx+1,0:ny+1,0:nz+1)
#ifdef _CUDA
   attributes(device) :: rho
   attributes(device) :: u
   attributes(device) :: v
   attributes(device) :: w
   attributes(device) :: feq
   integer :: tx, ty, tz, bx, by, bz
#endif


   real, parameter :: inv1cs2 = 1.0/(cs2)
   real, parameter :: inv2cs4 = 1.0/(2.0*cs4)
   real, parameter :: inv2cs6 = 1.0/(2.0*cs6)
   real, parameter :: inv6cs6 = 1.0/(6.0*cs6)
   integer, parameter :: icpu=35


   call cpustart(icpu)
#ifdef _CUDA
      tx=ntx; bx=(nx+tx-1)/tx
      ty=nty; by=(ny+ty-1)/ty
      tz=ntz; bz=(nz+tz-1)/tz
#endif
      call fequil3_kernel&
#ifdef _CUDA
        &<<<dim3(bx,by,bz), dim3(tx,ty,tz)>>>&
#endif
        &(feq, rho, u, v, w, H2, H3, cxs, cys, czs, cs2, weights, inv1cs2, inv2cs4, inv6cs6, ibgk)


   call cpufinish(icpu)

end subroutine
end module
