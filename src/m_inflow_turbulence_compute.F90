module m_inflow_turbulence_compute
contains
subroutine inflow_turbulence_compute(uu,vv,ww,ny_here,nz,nrturb,lfirst)
   use m_pseudo2D
#ifdef _OPENMP
   use omp_lib
#endif
   use m_tecfld
   use m_readinfile, only : p2l,uini
   implicit none
   integer, intent(in) :: ny_here,nz,nrturb
   logical, intent(in) :: lfirst
   real, intent(inout) :: uu(ny_here,nz,0:nrturb)
   real, intent(inout) :: vv(ny_here,nz,0:nrturb)
   real, intent(inout) :: ww(ny_here,nz,0:nrturb)
   real :: cor1, cor2
   real :: hub_speed, streamwise_length, timecor, innovation_weight
   real, parameter :: streamwise_cells=5.3
   real :: dx, dy, dir=0.0
   integer :: i,j,k
   real :: aveu,avev,avew,varu,varv,varw
   integer n1,n2
   integer n0,nn


   dx=p2l%length
   dy=p2l%length

! Divide the Gaussian variogram's practical range (5% correlation)
! by sqrt(3) to get the e-folding length expected by pseudo2D.
   cor1=10.0*dx/sqrt(3.0)
   cor2=10.0*dx/sqrt(3.0)

   ! readinfile converts the reference (hub-height) speed to lattice units.
   ! Choose a fixed streamwise e-folding length in grid cells.
   hub_speed=abs(uini)*p2l%vel
   streamwise_length=streamwise_cells*dx
   timecor=exp(-hub_speed*p2l%time/streamwise_length)
   innovation_weight=sqrt(1.0-timecor**2)

   if (cor1 < 3.0*dx .or. cor1 > 100.0*dx) then
      print *,'WARNING: turbulence correlation length poorly scaled'
      print *,'  cor1 = ',cor1
      print *,'  dx   = ',dx
      print *,'  cor1/dx = ',cor1/dx
   endif

   print *,'compute_turbulence_field: generating pseudo-2D inflow forcing'


   if (lfirst) then
      print '(a,f9.6,a,f9.3,a)', '   AR(1) timecor = ',timecor, &
         ' at reference wind speed ',hub_speed,' m/s'
      n0=0
      nn=1
   else
      ! The caller supplies the previous block's final slice as the AR(1) state.
      n0=1
      nn=0
      uu(:,:,0)=uu(:,:,nrturb)
      vv(:,:,0)=vv(:,:,nrturb)
      ww(:,:,0)=ww(:,:,nrturb)
   endif

   call pseudo2D_prepare(ny_here,nz,1)
   call pseudo2D_prepare(ny_here,nz,2)
   call pseudo2D_prepare(ny_here,nz,3)

!$omp parallel sections num_threads(3) default(shared) private(n1,n2)
!$omp section
#ifdef _OPENMP
   if (lfirst) print *, "pseudo2D OpenMP team size:", omp_get_num_threads()
#else
   if (lfirst) print *, "pseudo2D: OpenMP disabled"
#endif
   n1=ny_here; n2=nz
   call pseudo2D(uu(:,:,n0:nrturb),ny_here,nz,nrturb+nn, &
                 cor1,cor2,dx,dy,n1,n2,dir,verbose=lfirst,workspace=1)
!$omp section
   n1=ny_here; n2=nz
   call pseudo2D(vv(:,:,n0:nrturb),ny_here,nz,nrturb+nn, &
                 cor1,cor2,dx,dy,n1,n2,dir,verbose=.false.,workspace=2)
!$omp section
   n1=ny_here; n2=nz
   call pseudo2D(ww(:,:,n0:nrturb),ny_here,nz,nrturb+nn, &
                 cor1,cor2,dx,dy,n1,n2,dir,verbose=.false.,workspace=3)
!$omp end parallel sections

   do i=1,nrturb
      uu(:,:,i)=timecor*uu(:,:,i-1)+innovation_weight*uu(:,:,i)
      vv(:,:,i)=timecor*vv(:,:,i-1)+innovation_weight*vv(:,:,i)
      ww(:,:,i)=timecor*ww(:,:,i-1)+innovation_weight*ww(:,:,i)

      aveu=sum(uu(:,:,i))/real(ny_here*nz)
      avev=sum(vv(:,:,i))/real(ny_here*nz)
      avew=sum(ww(:,:,i))/real(ny_here*nz)

      uu(:,:,i)=uu(:,:,i)-aveu
      vv(:,:,i)=vv(:,:,i)-avev
      ww(:,:,i)=ww(:,:,i)-avew

      varu=sqrt(sum(uu(:,:,i)**2)/real(ny_here*nz-1))
      varv=sqrt(sum(vv(:,:,i)**2)/real(ny_here*nz-1))
      varw=sqrt(sum(ww(:,:,i)**2)/real(ny_here*nz-1))

      uu(:,:,i)=uu(:,:,i)/varu
      vv(:,:,i)=vv(:,:,i)/varv
      ww(:,:,i)=ww(:,:,i)/varw
   enddo
!   call tecfld('tec_turb',ny_here,nz,nrturb,uu)
end subroutine
end module

