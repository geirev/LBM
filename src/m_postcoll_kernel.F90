! Equilibrium distribution \citet{fen21a} Eq. (32) or jac18a eq (27)
module m_postcoll_kernel
contains
#ifdef _CUDA
   attributes(global)&
#endif
   subroutine postcoll_kernel(f, tau, rho, u, v, w, inv1cs2, inv2cs4, inv6cs6, eps, kinevisc, const, ibgk, ihrr, ivreman, &
                                ablvisc, external_forcing, apply_force)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx,ny,nz
   use mod_D3Q27setup, only : nl,cxs,cys,czs,cs2, weights, H2compact, H3compact
   implicit none
   real, intent(inout)  :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout)  :: tau(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)     :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)     ::   u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)     ::   v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)     ::   w(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in)     :: ablvisc(nz)
   real, intent(in)     :: external_forcing(3,0:nx+1,0:ny+1,0:nz+1)
   logical, value      :: apply_force
   real, value          :: inv1cs2
   real, value          :: inv2cs4
   real, value          :: inv6cs6
   integer, value       :: ibgk
   integer, value       :: ihrr
   integer, value       :: ivreman
   real, value, intent(in) :: eps
   real, value, intent(in) :: kinevisc
   real, value, intent(in) :: const


! fequil and regularization variables
! Compact order: 11,22,33,12,13,23.
   real :: A2(6)
   real :: A3(7)
   real :: vel(3)
   real :: ratio
   real :: cu
   real :: tmpeq(nl)
   real :: fneq
   real :: dens

! vreman variables
   real   :: alpha(6)
   real   :: alphamag
   real   :: beta(6)
   real   :: Bbeta
   real   :: eddyvisc
   real   :: tautmp

   real   :: fac
   real :: Fx,Fy,Fz,du,dv,dw,ux,uy,uz,gx,gy,gz,D2(6),df,fpost
   real :: D3(7), hx,hy,hz
   logical :: lforce

   integer :: i, j, k, l, m
#ifdef _CUDA
   i = threadIdx%x + (blockIdx%x - 1) * blockDim%x
   j = threadIdx%y + (blockIdx%y - 1) * blockDim%y
   k = threadIdx%z + (blockIdx%z - 1) * blockDim%z
   if (i > nx .or. j > ny .or. k > nz) return
   ratio = inv6cs6 / inv2cs4
#else
   ratio = inv6cs6 / inv2cs4
!$OMP PARALLEL DO collapse(3) DEFAULT(NONE) &
!$OMP  PRIVATE(i,j,k,l,m,vel,dens,cu,tmpeq,fneq,A2,A3, &
!$OMP          alpha,alphamag,beta,Bbeta,eddyvisc,tautmp,fac, &
!$OMP          Fx,Fy,Fz,du,dv,dw,ux,uy,uz,gx,gy,gz,D2,df,fpost,lforce) &
!$OMP  PRIVATE(D3,hx,hy,hz) &
!$OMP  SHARED(f,rho,u,v,w,H2compact,H3compact,cxs,cys,czs,weights, &
!$OMP         inv1cs2,inv2cs4,inv6cs6,ratio,ibgk,ihrr,ivreman,eps,kinevisc,const,tau,ablvisc,external_forcing,apply_force)
   do k=1,nz
   do j=1,ny
   do i=1,nx
#endif

! Copy u,v,w to vel(1:3)
      vel(1)=u(i,j,k)
      vel(2)=v(i,j,k)
      vel(3)=w(i,j,k)
      dens=rho(i,j,k)
! A2
      A2(1)=dens*vel(1)*vel(1)*inv2cs4
      A2(2)=dens*vel(2)*vel(2)*inv2cs4
      A2(3)=dens*vel(3)*vel(3)*inv2cs4
      A2(4)=dens*vel(1)*vel(2)*inv2cs4
      A2(5)=dens*vel(1)*vel(3)*inv2cs4
      A2(6)=dens*vel(2)*vel(3)*inv2cs4

     if (ibgk == 3) then
! Compact coefficients; multiplicities are included in H3compact.
         A3(1)=A2(1)*vel(2)*ratio
         A3(2)=A2(1)*vel(3)*ratio
         A3(3)=A2(2)*vel(1)*ratio
         A3(4)=A2(3)*vel(1)*ratio
         A3(5)=A2(2)*vel(3)*ratio
         A3(6)=A2(3)*vel(2)*ratio
         A3(7)=A2(4)*vel(3)*ratio
      endif


! Include off-diagonal multiplicity only for reconstruction.
      A2(4:6)=2.0*A2(4:6)

! 1. order
      do l=1,nl
         cu = real(cxs(l))*vel(1) + real(cys(l))*vel(2) + real(czs(l))*vel(3)
         tmpeq(l) = dens * (1.0 + cu*inv1cs2)

! 2nd order equilibrium distribution \citet{fen21a} Eq. (32) or jac18a eq (27)
         do m=1,6
            tmpeq(l)=tmpeq(l)+H2compact(m,l)*A2(m)
         enddo

         if (ibgk == 3 .and. l > 1) then
            do m=1,7
               tmpeq(l)=tmpeq(l)+H3compact(m,l)*A3(m)
            enddo
         endif
         tmpeq(l)=weights(l)*tmpeq(l)
      enddo


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Regulariation starts here

      if (ihrr==1) then
! computing A2
         A2(:)=0.0
         do l=1,nl
            fneq=f(l,i,j,k)-tmpeq(l)
            do m=1,6
               A2(m)=A2(m)+H2compact(m,l)*fneq
            enddo
         enddo

! RR preserves the unscaled second-order non-equilibrium moment.
         if (ivreman == 1) alpha(:)=A2(:)

! Recursive third-order coefficients from unscaled A2.
         A3(1)=(2.0*vel(1)*A2(4)+vel(2)*A2(1))*inv6cs6
         A3(2)=(2.0*vel(1)*A2(5)+vel(3)*A2(1))*inv6cs6
         A3(3)=(2.0*vel(2)*A2(4)+vel(1)*A2(2))*inv6cs6
         A3(4)=(2.0*vel(3)*A2(5)+vel(1)*A2(3))*inv6cs6
         A3(5)=(2.0*vel(2)*A2(6)+vel(3)*A2(2))*inv6cs6
         A3(6)=(2.0*vel(3)*A2(6)+vel(2)*A2(3))*inv6cs6
         A3(7)=(vel(1)*A2(6)+vel(2)*A2(5)+vel(3)*A2(4))*inv6cs6

! Scale second-order coefficients, including off-diagonal multiplicity.
         A2(1:3)=A2(1:3)*inv2cs4
         A2(4:6)=A2(4:6)*inv2cs4*2.0

      endif

! vreman stuff
! Eq (11) from Jacob 2018 is identical to the 33a from Feng (2021)
      if (ivreman == 1) then
! Reuse the moment from RR, or compute it directly without RR.
         if (ihrr /= 1) then
            alpha(:)=0.0
            do l=1,nl
               fneq=f(l,i,j,k)-tmpeq(l)
               do m=1,6
                  alpha(m)=alpha(m)+H2compact(m,l)*fneq
               enddo
            enddo
         endif

         alphamag = alpha(1)**2 + alpha(2)**2 + alpha(3)**2 + &
               2.0*(alpha(4)**2 + alpha(5)**2 + alpha(6)**2)
         alphamag = max(alphamag, tiny(alphamag))

! beta = del^2 * alpha' * alpha, stored in the same compact order.
         beta(1)=eps + &
            alpha(1)*alpha(1) + &
            alpha(4)*alpha(4) + &
            alpha(5)*alpha(5)
         beta(2)=eps + &
            alpha(4)*alpha(4) + &
            alpha(2)*alpha(2) + &
            alpha(6)*alpha(6)
         beta(3)=eps + &
            alpha(5)*alpha(5) + &
            alpha(6)*alpha(6) + &
            alpha(3)*alpha(3)
         beta(4)=eps + &
            alpha(1)*alpha(4) + &
            alpha(4)*alpha(2) + &
            alpha(5)*alpha(6)
         beta(5)=eps + &
            alpha(1)*alpha(5) + &
            alpha(4)*alpha(6) + &
            alpha(5)*alpha(3)
         beta(6)=eps + &
            alpha(4)*alpha(5) + &
            alpha(2)*alpha(6) + &
            alpha(6)*alpha(3)

         Bbeta=beta(1)*beta(2) - beta(4)**2 &
              +beta(1)*beta(3) - beta(5)**2 &
              +beta(2)*beta(3) - beta(6)**2

         tautmp=Bbeta/alphamag
         if (tautmp > eps) then
            eddyvisc=const*sqrt(tautmp)
         else
            eddyvisc=0.0
         endif




         tau(i,j,k) = 3.0*(kinevisc + eddyvisc + ablvisc(k)) + 0.5
      endif


      fac = 1.0 - 1.0/tau(i,j,k)
! Compute the exact second-order forcing difference after Vreman.
! The forcing order is consistent with the equilibrium order (ibgk).
! Do not access the force array when forcing is disabled.
      lforce=.false.
      if (apply_force .and. dens>0.0) then
         Fx=external_forcing(1,i,j,k)
         Fy=external_forcing(2,i,j,k)
         Fz=external_forcing(3,i,j,k)
         lforce=(Fx/=0.0 .or. Fy/=0.0 .or. Fz/=0.0)
      endif
      if (lforce) then
         ! Momentum increment is -F; velocity increment is -F/rho.
         du=-Fx/dens
         dv=-Fy/dens
         dw=-Fz/dens
         ! Midpoint velocity gives the exact quadratic equilibrium difference.
         ux=vel(1)+0.5*du
         uy=vel(2)+0.5*dv
         uz=vel(3)+0.5*dw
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
         ! Exact cubic difference using midpoint velocity and velocity increment.
         ! H3compact already includes permutation multiplicities (3 or 6).
         if (ibgk == 3) then
            hx=-Fx*inv6cs6
            hy=-Fy*inv6cs6
            hz=-Fz*inv6cs6
            D3(1)=2.0*ux*uy*hx+(ux*ux+0.25*du*du)*hy
            D3(2)=2.0*ux*uz*hx+(ux*ux+0.25*du*du)*hz
            D3(3)=2.0*ux*uy*hy+(uy*uy+0.25*dv*dv)*hx
            D3(4)=2.0*ux*uz*hz+(uz*uz+0.25*dw*dw)*hx
            D3(5)=2.0*uy*uz*hy+(uy*uy+0.25*dv*dv)*hz
            D3(6)=2.0*uy*uz*hz+(uz*uz+0.25*dw*dw)*hy
            D3(7)=uy*uz*hx+ux*uz*hy+(ux*uy+0.25*du*dv)*hz
         endif
         gx=-Fx*inv1cs2
         gy=-Fy*inv1cs2
         gz=-Fz*inv1cs2
      endif
! Reconstruct, collide and apply forcing before the single population write.
      if (ihrr == 1) then
         do l=1,nl
            fneq=0.0
            do m=1,6
               fneq=fneq+H2compact(m,l)*A2(m)
            enddo
            do m=1,7
               fneq=fneq+H3compact(m,l)*A3(m)
            enddo
            fneq=weights(l)*fneq
            fpost=tmpeq(l)+fac*fneq
            if (lforce) then
               df=real(cxs(l))*gx+real(cys(l))*gy+real(czs(l))*gz
               do m=1,6
                  df=df+H2compact(m,l)*D2(m)
               enddo
               if (ibgk == 3) then
                  do m=1,7
                     df=df+H3compact(m,l)*D3(m)
                  enddo
               endif
               fpost=fpost+weights(l)*df
            endif
            f(l,i,j,k)=fpost
         enddo
      else
         do l=1,nl
            fneq=f(l,i,j,k)-tmpeq(l)
            fpost=tmpeq(l)+fac*fneq
            if (lforce) then
               df=real(cxs(l))*gx+real(cys(l))*gy+real(czs(l))*gz
               do m=1,6
                  df=df+H2compact(m,l)*D2(m)
               enddo
               if (ibgk == 3) then
                  do m=1,7
                     df=df+H3compact(m,l)*D3(m)
                  enddo
               endif
               fpost=fpost+weights(l)*df
            endif
            f(l,i,j,k)=fpost
         enddo
      endif

#ifndef _CUDA
    enddo
    enddo
    enddo
!$OMP END PARALLEL DO
#endif

end subroutine
end module
