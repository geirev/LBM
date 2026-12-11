module m_forcings_apply_kernel
contains
#ifdef _CUDA
   attributes(global) &
#endif
   subroutine forcings_apply_kernel(f, rho, u, v, w, external_forcing, inv1cs2, inv2cs4, ratio, ibgk, &
                                    t_imin,t_imax,t_jmin,t_jmax,t_kmin,t_kmax)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx, ny, nz
   use mod_D3Q27setup, only : nl, cxs, cys, czs, weights, H2compact
   implicit none
   real, intent(inout) :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: w(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: external_forcing(3,0:nx+1,0:ny+1,0:nz+1)
   ! Retain unused arguments for compatibility with the existing caller.
   real, value :: inv1cs2, inv2cs4, ratio
   integer, value :: ibgk
   integer, value :: t_imin,t_imax,t_jmin,t_jmax,t_kmin,t_kmax
   integer :: i,j,k,l,m
   real :: rr, Fx,Fy,Fz, du,dv,dw, ux,uy,uz
   real :: gx,gy,gz, D2(6), df
#ifdef _CUDA
   i = (blockIdx%x-1)*blockDim%x+threadIdx%x
   j = (blockIdx%y-1)*blockDim%y+threadIdx%y
   k = (blockIdx%z-1)*blockDim%z+threadIdx%z
   if (i < 1 .or. i > nx) return
   if (j < 1 .or. j > ny) return
   if (k < 1 .or. k > nz) return
#else
   do k=1,nz
   do j=1,ny
   do i=1,nx
#endif
      Fx=external_forcing(1,i,j,k)
      Fy=external_forcing(2,i,j,k)
      Fz=external_forcing(3,i,j,k)
#ifdef _CUDA
      if (Fx==0.0 .and. Fy==0.0 .and. Fz==0.0) return
#else
      if (Fx==0.0 .and. Fy==0.0 .and. Fz==0.0) cycle
#endif
      rr=rho(i,j,k)
#ifdef _CUDA
      if (rr<=0.0) return
#else
      if (rr<=0.0) cycle
#endif
      ! Momentum increment is -F; velocity increment is -F/rho.
      du=-Fx/rr
      dv=-Fy/rr
      dw=-Fz/rr
      ! Midpoint velocity gives the exact quadratic equilibrium difference.
      ux=u(i,j,k)+0.5*du
      uy=v(i,j,k)+0.5*dv
      uz=w(i,j,k)+0.5*dw
      gx=-Fx*inv2cs4
      gy=-Fy*inv2cs4
      gz=-Fz*inv2cs4
      ! H2compact ordering: 11,22,33,12,13,23 (unweighted).
      ! Include off-diagonal multiplicities in the coefficients.
      D2(1)=2.0*ux*gx
      D2(2)=2.0*uy*gy
      D2(3)=2.0*uz*gz
      D2(4)=2.0*(ux*gy+uy*gx)
      D2(5)=2.0*(ux*gz+uz*gx)
      D2(6)=2.0*(uy*gz+uz*gy)
      gx=-Fx*inv1cs2
      gy=-Fy*inv1cs2
      gz=-Fz*inv1cs2
      do l=1,nl
         df=real(cxs(l))*gx+real(cys(l))*gy+real(czs(l))*gz
         do m=1,6
            df=df+H2compact(m,l)*D2(m)
         enddo
         f(l,i,j,k)=f(l,i,j,k)+weights(l)*df
      enddo
#ifndef _CUDA
   enddo
   enddo
   enddo
#endif
   end subroutine forcings_apply_kernel
end module m_forcings_apply_kernel
