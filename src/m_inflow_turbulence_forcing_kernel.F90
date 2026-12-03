module m_inflow_turbulence_forcing_kernel
contains

#ifdef _CUDA
attributes(global) &
#endif
subroutine inflow_turbulence_forcing_kernel( &
   external_forcing,rho,uu,vv,ww,iturb_i,iturb_j,iturb_s,iturb_face, &
   nperim,nrturb,ampl,udir,lit,ibnd,jbnd,damp_oblique_inflow)

#ifdef _CUDA
   use cudafor
#endif

   use mod_dimensions, only : nx,ny,nz,nyg
   use m_inflow_turbulence_init, only : iturb_pos

   implicit none

   real, intent(inout) :: &
      external_forcing(3,0:nx+1,0:ny+1,0:nz+1)

   real, intent(in) :: rho(0:nx+1,0:ny+1,0:nz+1)

   integer, value :: nperim,nrturb
   integer, value :: ibnd,jbnd
   logical, value :: damp_oblique_inflow
   real, intent(in) :: uu(nperim,nz,0:nrturb)
   real, intent(in) :: vv(nperim,nz,0:nrturb)
   real, intent(in) :: ww(nperim,nz,0:nrturb)

   integer, intent(in) :: iturb_i(nperim)
   integer, intent(in) :: iturb_j(nperim)
   integer, intent(in) :: iturb_s(nperim)
   integer, intent(in) :: iturb_face(nperim)

   real,    value :: ampl,udir
   integer, value :: lit

   real, parameter :: pi=acos(-1.0)
   real, parameter :: blend_width=0.70

   integer, parameter :: nxp=nx-2*iturb_pos, nyp=nyg-2*iturb_pos
   integer, parameter :: ns=2*(nxp+nyp)-4
   integer, parameter :: corners(5)=[1,nxp,nxp+nyp-1,2*nxp+nyp-2,ns+1]
   integer, parameter :: corner_cells=4

   integer :: p,k,i,j,iface,s,previous_face,next_face,side
   real :: uxdir,uydir,x,activation,taper,start_weight,end_weight
   real :: normal(4),weight(4)
   real :: forcefac

#ifdef _CUDA
   p = threadIdx%x + (blockIdx%x-1)*blockDim%x
   k = threadIdx%y + (blockIdx%y-1)*blockDim%y

   if (p > nperim .or. k > nz) return
#else
!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) &
!$OMP PRIVATE(p,k,i,j,iface,s,previous_face,next_face,side,uxdir,uydir,x, &
!$OMP         activation,taper,start_weight,end_weight,normal,weight,forcefac) &
!$OMP SHARED(external_forcing,rho,uu,vv,ww,iturb_i,iturb_j,iturb_s,iturb_face, &
!$OMP        nperim,nrturb,ampl,udir,lit,ibnd,jbnd,damp_oblique_inflow)
   do k=1,nz
   do p=1,nperim
#endif

      i=iturb_i(p)
      j=iturb_j(p)
      iface=iturb_face(p)

      uxdir=cos(udir*pi/180.0)
      uydir=sin(udir*pi/180.0)

      ! Inward direction cosine on each open face, in perimeter order.
      normal=0.0
      if (jbnd == 1) then
         normal(1)=uydir
         normal(3)=-uydir
      endif
      if (ibnd == 1) then
         normal(2)=-uxdir
         normal(4)=uxdir
      endif

      ! A small tolerance keeps cardinal directions parallel in roundoff.
      weight=0.0
      do side=1,4
         if (normal(side) <= 10.0*epsilon(1.0)) cycle
         weight(side)=1.0
         if (damp_oblique_inflow) then
            x=min(1.0,normal(side)/blend_width)
            weight(side)=x*x*x*(10.0+x*(-15.0+6.0*x))
         endif
      enddo

      ! Adjacent faces share the smaller weight at their corner. Blend
      ! toward the face weight over four cells, shortened on small grids.
      ! Global perimeter distances also work at MPI seams and the wrap.
      s=iturb_s(p)
      previous_face=mod(iface+2,4)+1
      next_face=mod(iface,4)+1
      start_weight=min(weight(iface),weight(previous_face))
      end_weight=min(weight(iface),weight(next_face))
      taper=min(real(corner_cells),0.5*real(corners(iface+1)-corners(iface)))

      x=min(1.0,real(s-corners(iface))/taper)
      activation=start_weight+(weight(iface)-start_weight)*x*x*x*(10.0+x*(-15.0+6.0*x))
      x=min(1.0,real(corners(iface+1)-s)/taper)
      activation=min(activation,end_weight+(weight(iface)-end_weight)*x*x*x*(10.0+x*(-15.0+6.0*x)))

      if (activation > 0.0) then
         ! forcings_apply uses du=-Fx/rho.  Therefore the force stored
         ! here has the opposite sign of the desired turbulent increment.
         forcefac=-rho(i,j,k)*ampl*activation

         external_forcing(1,i,j,k)=external_forcing(1,i,j,k) &
                                  +forcefac*uu(p,k,lit)
         external_forcing(2,i,j,k)=external_forcing(2,i,j,k) &
                                  +forcefac*vv(p,k,lit)
         external_forcing(3,i,j,k)=external_forcing(3,i,j,k) &
                                  +forcefac*ww(p,k,lit)
      endif

#ifndef _CUDA
   enddo
   enddo
!$OMP END PARALLEL DO
#endif

end subroutine inflow_turbulence_forcing_kernel

end module m_inflow_turbulence_forcing_kernel
