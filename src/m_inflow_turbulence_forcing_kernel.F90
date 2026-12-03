module m_inflow_turbulence_forcing_kernel
contains

#ifdef _CUDA
attributes(global) &
#endif
subroutine inflow_turbulence_forcing_kernel( &
   external_forcing,rho,uu,vv,ww,iturb_i,iturb_j,iturb_s,iturb_face, &
   nperim,nrturb,ampl,lit,iface,nlayers,w1,w2,w3,w4)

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
   integer, value :: iface,nlayers
   real, intent(in) :: uu(nperim,nz,0:nrturb)
   real, intent(in) :: vv(nperim,nz,0:nrturb)
   real, intent(in) :: ww(nperim,nz,0:nrturb)

   integer, intent(in) :: iturb_i(nperim)
   integer, intent(in) :: iturb_j(nperim)
   integer, intent(in) :: iturb_s(nperim)
   integer, intent(in) :: iturb_face(nperim)

   real,    value :: ampl,w1,w2,w3,w4
   integer, value :: lit

   integer, parameter :: imin=1+iturb_pos, imax=nx-iturb_pos
   integer, parameter :: jmin=1+iturb_pos, jmax=nyg-iturb_pos
   integer, parameter :: di(4)=[0,-1,0,1], dj(4)=[1,0,-1,0]

   integer, parameter :: nxp=nx-2*iturb_pos, nyp=nyg-2*iturb_pos
   integer, parameter :: ns=2*(nxp+nyp)-4
   integer, parameter :: corners(5)=[1,nxp,nxp+nyp-1,2*nxp+nyp-2,ns+1]
   integer, parameter :: corner_cells=4

   integer :: p,k,i,j,ig,jg,jglobal,s,previous_face,next_face
   integer :: layer,side,dist(4)
   logical :: intersects(4)
   real :: x,activation,taper,start_weight,end_weight
   real :: weight(4),gaussian(0:4),center,profile,overlap,forcefac

#ifdef _CUDA
   p = threadIdx%x + (blockIdx%x-1)*blockDim%x
   k = threadIdx%y + (blockIdx%y-1)*blockDim%y

   if (p > nperim .or. k > nz) return
#else
!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) &
!$OMP PRIVATE(p,k,i,j,ig,jg,jglobal,s,previous_face,next_face,layer,side,dist,intersects, &
!$OMP         x,activation,taper,start_weight,end_weight,weight,gaussian,center,profile,overlap,forcefac) &
!$OMP SHARED(external_forcing,rho,uu,vv,ww,iturb_i,iturb_j,iturb_s,iturb_face, &
!$OMP        nperim,nrturb,ampl,lit,iface,nlayers,w1,w2,w3,w4)
   do k=1,nz
   do p=1,nperim
#endif

#ifdef _CUDA
      if (iturb_face(p) /= iface) return
#else
      if (iturb_face(p) /= iface) cycle
#endif
      weight=[w1,w2,w3,w4]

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
         ! Same realization at every depth, with unit-sum Gaussian
         ! weights and a standard deviation of one cell.
         center=0.5*real(nlayers-1)
         do layer=0,nlayers-1
            gaussian(layer)=exp(-0.5*((real(layer)-center)/0.7)**2)
         enddo
         gaussian(0:nlayers-1)=gaussian(0:nlayers-1)/sum(gaussian(0:nlayers-1))

         select case(iface)
         case(1)
            jglobal=jmin
         case(2)
            jglobal=jmin+s-corners(2)
         case(3)
            jglobal=jmax
         case(4)
            jglobal=jmax-(s-corners(4))
         end select

         do layer=0,nlayers-1
            i=iturb_i(p)+di(iface)*layer
            j=iturb_j(p)+dj(iface)*layer
            profile=gaussian(layer)

            if (nlayers > 1) then
               ig=i
               jg=jglobal+dj(iface)*layer
               dist=[jg-jmin,imax-ig,jmax-jg,ig-imin]
               ! Match the tangential extents and corner ownership in init.
               intersects=[ig>=imin.and.ig<=imax, jg>jmin.and.jg<=jmax, &
                           ig>=imin.and.ig<imax, jg>jmin.and.jg<jmax]
               overlap=profile
               do side=1,4
                  if (side == iface .or. weight(side) <= 0.0) cycle
                  if (.not.intersects(side)) cycle
                  if (dist(side) < 0 .or. dist(side) >= nlayers) cycle
                  overlap=overlap+gaussian(dist(side))
               enddo
               ! Blend active strips in overlaps using their Gaussian profiles.
               profile=profile*(profile/overlap)
            endif

            ! forcings_apply uses du=-Fx/rho.
            forcefac=-rho(i,j,k)*ampl*activation*profile
            external_forcing(1,i,j,k)=external_forcing(1,i,j,k)+forcefac*uu(p,k,lit)
            external_forcing(2,i,j,k)=external_forcing(2,i,j,k)+forcefac*vv(p,k,lit)
            external_forcing(3,i,j,k)=external_forcing(3,i,j,k)+forcefac*ww(p,k,lit)
         enddo
      endif

#ifndef _CUDA
   enddo
   enddo
!$OMP END PARALLEL DO
#endif

end subroutine inflow_turbulence_forcing_kernel

end module m_inflow_turbulence_forcing_kernel
