module m_drift_macrovars_kernel
contains
#ifdef _CUDA
   attributes(global) &
#endif
   subroutine drift_macrovars_kernel(f,feq,rho,u,v,w)
#ifdef _CUDA
   use cudafor
#endif
   use mod_dimensions, only : nx,ny,nz
   use mod_D3Q27setup, only : nl,cxs,cys,czs
   implicit none
   real, intent(inout) :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: feq(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: w(0:nx+1,0:ny+1,0:nz+1)
   integer :: i,j,k,l
   real :: tmpf,tmpr,tmpu,tmpv,tmpw,invrho
#ifdef _CUDA
   integer :: lane,offset
#endif
#ifdef _CUDA
   lane=mod(threadIdx%x-1,32)
   l=lane+1
   i=(blockIdx%x-1)*(blockDim%x/32)+(threadIdx%x-1)/32+1
   j=(blockIdx%y-1)*blockDim%y+threadIdx%y
   k=(blockIdx%z-1)*blockDim%z+threadIdx%z
   if (i>nx .or. j>ny .or. k>nz) return
   tmpr=0.0; tmpu=0.0; tmpv=0.0; tmpw=0.0
   if (l<=nl) then
      tmpf=feq(l,i-cxs(l),j-cys(l),k-czs(l))
      f(l,i,j,k)=tmpf
      tmpr=tmpf
      tmpu=cxs(l)*tmpf
      tmpv=cys(l)*tmpf
      tmpw=czs(l)*tmpf
   endif
! All 32 lanes participate in the reductions.
   offset=16
   do while (offset>0)
      tmpr=tmpr+__shfl_down(tmpr,offset)
      tmpu=tmpu+__shfl_down(tmpu,offset)
      tmpv=tmpv+__shfl_down(tmpv,offset)
      tmpw=tmpw+__shfl_down(tmpw,offset)
      offset=offset/2
   enddo
   if (lane==0) then
      invrho=1.0/tmpr
      rho(i,j,k)=tmpr
      u(i,j,k)=tmpu*invrho
      v(i,j,k)=tmpv*invrho
      w(i,j,k)=tmpw*invrho
   endif
#else
!$omp parallel do collapse(3) default(none) &
!$omp private(i,j,k,l,tmpf,tmpr,tmpu,tmpv,tmpw,invrho) &
!$omp shared(f,feq,rho,u,v,w,cxs,cys,czs)
   do k=1,nz
   do j=1,ny
   do i=1,nx
      tmpr=0.0; tmpu=0.0; tmpv=0.0; tmpw=0.0
      do l=1,nl
         tmpf=feq(l,i-cxs(l),j-cys(l),k-czs(l))
         f(l,i,j,k)=tmpf
         tmpr=tmpr+tmpf
         tmpu=tmpu+cxs(l)*tmpf
         tmpv=tmpv+cys(l)*tmpf
         tmpw=tmpw+czs(l)*tmpf
      enddo
      invrho=1.0/tmpr
      rho(i,j,k)=tmpr
      u(i,j,k)=tmpu*invrho
      v(i,j,k)=tmpv*invrho
      w(i,j,k)=tmpw*invrho
   enddo
   enddo
   enddo
!$omp end parallel do
#endif
   end subroutine
end module
