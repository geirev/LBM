module m_postcoll
contains
subroutine postcoll(f, tau, rho, u, v, w, external_forcing, apply_force)
   use mod_dimensions, only : nx,ny,nz
   use mod_D3Q27setup, only : nl,cs2,cs4,cs6
   use m_readinfile, only : ibgk,ihrr,ivreman,kinevisc,smagorinsky
   use m_mechanical_ablvisc, only : ablvisc
#ifdef _CUDA
   use cudafor
   use m_readinfile, only : ntx,nty,ntz
#endif
   use m_wtime
   use m_postcoll_kernel
   implicit none
   real, intent(in) :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: w(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: tau(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: external_forcing(3,0:nx+1,0:ny+1,0:nz+1)
   logical, intent(in) :: apply_force
   real :: const,eps,ablvisc_d(nz)
#ifdef _CUDA
   attributes(device) :: rho,u,v,w,f,tau,external_forcing,ablvisc_d
   integer :: tx,ty,tz,bx,by,bz
#endif
   real, parameter :: inv1cs2=1.0/cs2
   real, parameter :: inv2cs4=1.0/(2.0*cs4)
   real, parameter :: inv6cs6=1.0/(6.0*cs6)
   integer, parameter :: icpu=1
   const=2.5*smagorinsky**2
   eps=sqrt(tiny(1.0))
   ablvisc_d=ablvisc
   call cpustart(icpu)
#ifdef _CUDA
   tx=ntx; bx=(nx+tx-1)/tx
   ty=nty; by=(ny+ty-1)/ty
   tz=ntz; bz=(nz+tz-1)/tz
#endif
   call postcoll_kernel&
#ifdef _CUDA
      &<<<dim3(bx,by,bz),dim3(tx,ty,tz)>>>&
#endif
      &(f,tau,rho,u,v,w,inv1cs2,inv2cs4,inv6cs6,eps,kinevisc,const, &
        ibgk,ihrr,ivreman,ablvisc_d,external_forcing,apply_force)
   call cpufinish(icpu)
end subroutine
end module
