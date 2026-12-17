module m_mpi_halo_exchange_macros
   implicit none
   private
   public :: mpi_halo_exchange_macros

contains

subroutine mpi_halo_exchange_macros(rho,u,v,w)
   use mod_dimensions, only : nx,ny,nz,nyg
#ifdef MPI
   use mpi
   use m_mpi_decomp_init, only : north,south,mpi_nprocs, &
                                j_start,j_end
   use m_mpi_halo_buffers, only : snd_south,rcv_north
   use m_mpi_halo_exchange_j, only : mpi_halo_exchange_j
   use m_wtime
#endif
#ifdef _CUDA
   use cudafor
#endif
   implicit none

   real, intent(inout) :: rho(0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: u  (0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: v  (0:nx+1,0:ny+1,0:nz+1)
   real, intent(inout) :: w  (0:nx+1,0:ny+1,0:nz+1)

#ifdef _CUDA
   attributes(device) :: rho,u,v,w
#endif

#ifdef MPI
   integer, parameter :: icpu=9
   integer, parameter :: count_macro=4*nx*nz

   integer :: dest,source,ierr,abort_ierr,mpi_rtype
#ifdef _CUDA
   integer :: istat
   integer, parameter :: tx=128
   integer, parameter :: bx=(nx*nz+tx-1)/tx
#endif

   if (mpi_nprocs == 1) return

   ! A one-plane tile may also require its south halo.
   ! Retain the original exchange in this special case.
   if (ny < 2) then
      call mpi_halo_exchange_j(rho,1)
      call mpi_halo_exchange_j(u,1)
      call mpi_halo_exchange_j(v,1)
      call mpi_halo_exchange_j(w,1)
      return
   endif

   call cpustart(icpu)

   dest=south
   source=north

   ! Turbine interpolation clamps at the physical domain
   ! boundaries, even if the flow itself is periodic.
   if (j_start == 1)   dest=MPI_PROC_NULL
   if (j_end   == nyg) source=MPI_PROC_NULL

   if (dest /= MPI_PROC_NULL) then
      call macro_plane &
#ifdef _CUDA
         &<<<bx,tx>>>&
#endif
         &(rho,u,v,w,snd_south,1,.false.)
   endif

#ifdef _CUDA
   istat=cudaDeviceSynchronize()
   if (istat /= 0) &
      call MPI_Abort(MPI_COMM_WORLD,istat,abort_ierr)
#endif

   mpi_rtype=MPI_REAL
   if (kind(1.0) == kind(1.0d0)) &
      mpi_rtype=MPI_DOUBLE_PRECISION

   call MPI_Sendrecv( &
      snd_south,count_macro,mpi_rtype,dest,222, &
      rcv_north,count_macro,mpi_rtype,source,222, &
      MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)

   if (ierr /= MPI_SUCCESS) &
      call MPI_Abort(MPI_COMM_WORLD,ierr,abort_ierr)

#ifdef _CUDA
   istat=cudaDeviceSynchronize()
   if (istat /= 0) &
      call MPI_Abort(MPI_COMM_WORLD,istat,abort_ierr)
#endif

   if (source /= MPI_PROC_NULL) then
      call macro_plane &
#ifdef _CUDA
         &<<<bx,tx>>>&
#endif
         &(rho,u,v,w,rcv_north,ny+1,.true.)
   endif

   call cpufinish(icpu)
#endif

end subroutine mpi_halo_exchange_macros


#ifdef MPI

#ifdef _CUDA
attributes(global) &
#endif
subroutine macro_plane(rho,u,v,w,buf,jplane,unpack)
   use mod_dimensions, only : nx,ny,nz
   implicit none

   integer, value :: jplane
   logical, value :: unpack

   real :: rho(0:nx+1,0:ny+1,0:nz+1)
   real :: u  (0:nx+1,0:ny+1,0:nz+1)
   real :: v  (0:nx+1,0:ny+1,0:nz+1)
   real :: w  (0:nx+1,0:ny+1,0:nz+1)
   real :: buf(4*nx*nz)

#ifdef _CUDA
   attributes(device) :: rho,u,v,w,buf
#endif

   integer :: idx,i,k,m

#ifdef _CUDA
   idx=threadIdx%x+(blockIdx%x-1)*blockDim%x
   if (idx > nx*nz) return
#else
   do idx=1,nx*nz
#endif

      i=mod(idx-1,nx)+1
      k=(idx-1)/nx+1
      m=4*(idx-1)

      if (unpack) then
         rho(i,jplane,k)=buf(m+1)
         u  (i,jplane,k)=buf(m+2)
         v  (i,jplane,k)=buf(m+3)
         w  (i,jplane,k)=buf(m+4)
      else
         buf(m+1)=rho(i,jplane,k)
         buf(m+2)=u  (i,jplane,k)
         buf(m+3)=v  (i,jplane,k)
         buf(m+4)=w  (i,jplane,k)
      endif

#ifndef _CUDA
   enddo
#endif

end subroutine macro_plane

#endif

end module m_mpi_halo_exchange_macros
