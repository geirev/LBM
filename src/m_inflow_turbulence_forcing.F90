module m_inflow_turbulence_forcing
contains

subroutine inflow_turbulence_forcing( &
   external_forcing,rho,ampl,udir,it,nrturb)

   use mod_dimensions, only : nx,ny,nz,nyg
   use m_inflow_turbulence_init, only : &
      iturb_pos,nturb_perim,iturb_i,iturb_j,iturb_s,iturb_face,uu,vv,ww
#ifdef _CUDA
   use m_readinfile, only : nty,ntz
   use cudafor, only : dim3
#endif
   use m_readinfile, only : ibnd,jbnd,damp_oblique_inflow,spread_inflow_turbulence
   use m_inflow_turbulence_forcing_kernel
   use m_wtime

   implicit none

   integer, intent(in) :: nrturb,it
   real,    intent(in) :: ampl,udir

   real, intent(inout) :: &
      external_forcing(3,0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: rho(0:nx+1,0:ny+1,0:nz+1)

#ifdef _CUDA
   attributes(device) :: external_forcing,rho
#endif

   integer :: lit,nlayers,iface
   real, parameter :: pi=acos(-1.0)
   real :: angle,normal_x,normal_y,face_weight(4)

#ifdef _CUDA
   integer :: tx,ty,bx,by
#endif

   integer, parameter :: icpu=15

   if (nturb_perim == 0) return
   if (ibnd /= 1 .and. jbnd /= 1) return
   call cpustart(icpu)

   lit=mod(it,nrturb)
   if (lit == 0) lit=nrturb

#ifdef _CUDA
   tx=nty
   ty=ntz
   bx=(nturb_perim+tx-1)/tx
   by=(nz+ty-1)/ty
#endif

   angle=udir*pi/180.0
   normal_x=cos(angle)
   normal_y=sin(angle)
   face_weight=[normal_y,-normal_x,-normal_y,normal_x]
   if (ibnd /= 1) face_weight(2:4:2)=0.0
   if (jbnd /= 1) face_weight(1:3:2)=0.0
   where (face_weight <= 10.0*epsilon(1.0)) face_weight=0.0
   if (.not.damp_oblique_inflow) then
      where (face_weight > 0.0) face_weight=1.0
   endif

   nlayers=1
   if (spread_inflow_turbulence) then
      ! Fit opposing strips inside the perimeter and keep y-normal
      ! spreading within the outer MPI tile that owns the source points.
      nlayers=max(1,min(5,(nx-2*iturb_pos)/2,(nyg-2*iturb_pos)/2))
      if (jbnd == 1) nlayers=min(nlayers,max(1,ny-iturb_pos))
   endif

   ! Spread one face at a time so distinct threads never write the same
   ! cell. CUDA launches on the default stream are ordered.
   do iface=1,4
      if (face_weight(iface) <= 0.0) cycle
      call inflow_turbulence_forcing_kernel &
#ifdef _CUDA
         <<<dim3(bx,by,1),dim3(tx,ty,1)>>> &
#endif
         (external_forcing,rho,uu,vv,ww, &
          iturb_i,iturb_j,iturb_s,iturb_face,nturb_perim,nrturb, &
          ampl,lit,iface,nlayers,face_weight(1),face_weight(2), &
          face_weight(3),face_weight(4))
   enddo

   call cpufinish(icpu)

end subroutine inflow_turbulence_forcing

end module m_inflow_turbulence_forcing
