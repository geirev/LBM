module m_mpi_halo_exchange_walls
   implicit none
   private
   public :: mpi_halo_exchange_walls

contains

subroutine mpi_halo_exchange_walls(f,nl)
   use mod_dimensions, only : nx,ny,nz
#ifdef MPI
   use mpi
   use m_mpi_decomp_init, only : north,south,mpi_nprocs
   use m_mpi_halo_buffers, only : snd_south,snd_north, &
                                  rcv_south,rcv_north
   use m_mpi_halo_exchange_j, only : mpi_halo_exchange_j
   use m_wtime
#endif
#ifdef _CUDA
   use cudafor
#endif
   implicit none

   integer, intent(in) :: nl
   real, intent(inout) :: f(nl,0:nx+1,0:ny+1,0:nz+1)

#ifdef _CUDA
   attributes(device) :: f
#endif

#ifdef MPI
   integer, parameter :: icpu=9
   integer, parameter :: count_wall=6*(nx+2)
   integer :: ierr,abort_ierr,req(4),mpi_rtype
#ifdef _CUDA
   integer :: istat
   integer, parameter :: tx=128
   integer, parameter :: bx=(nx+2+tx-1)/tx
#endif

   if (mpi_nprocs == 1) return

   ! Specialized packing is for D3Q27.
   if (nl /= 27) then
      call mpi_halo_exchange_j(f,nl)
      return
   endif

   call cpustart(icpu)

   ! Pack populations traveling south.
   if (south /= MPI_PROC_NULL) then
      call wall_plane &
#ifdef _CUDA
         &<<<bx,tx>>>&
#endif
         &(f,snd_south,nl,1,-1,.false.)
   endif

   ! Pack populations traveling north.
   if (north /= MPI_PROC_NULL) then
      call wall_plane &
#ifdef _CUDA
         &<<<bx,tx>>>&
#endif
         &(f,snd_north,nl,ny,1,.false.)
   endif

#ifdef _CUDA
   istat=cudaDeviceSynchronize()
   if (istat /= 0) &
      call MPI_Abort(MPI_COMM_WORLD,istat,abort_ierr)
#endif

   mpi_rtype=MPI_REAL
   if (kind(1.0) == kind(1.0d0)) &
      mpi_rtype=MPI_DOUBLE_PRECISION

   call MPI_Irecv(rcv_south,count_wall,mpi_rtype, &
                  south,220,MPI_COMM_WORLD,req(1),ierr)

   call MPI_Irecv(rcv_north,count_wall,mpi_rtype, &
                  north,221,MPI_COMM_WORLD,req(2),ierr)

   call MPI_Isend(snd_south,count_wall,mpi_rtype, &
                  south,221,MPI_COMM_WORLD,req(3),ierr)

   call MPI_Isend(snd_north,count_wall,mpi_rtype, &
                  north,220,MPI_COMM_WORLD,req(4),ierr)

   call MPI_Waitall(4,req,MPI_STATUSES_IGNORE,ierr)

   if (ierr /= MPI_SUCCESS) &
      call MPI_Abort(MPI_COMM_WORLD,ierr,abort_ierr)

#ifdef _CUDA
   istat=cudaDeviceSynchronize()
   if (istat /= 0) &
      call MPI_Abort(MPI_COMM_WORLD,istat,abort_ierr)
#endif

   ! Unpack the south halo.
   if (south /= MPI_PROC_NULL) then
      call wall_plane &
#ifdef _CUDA
         &<<<bx,tx>>>&
#endif
         &(f,rcv_south,nl,0,1,.true.)
   endif

   ! Unpack the north halo.
   if (north /= MPI_PROC_NULL) then
      call wall_plane &
#ifdef _CUDA
         &<<<bx,tx>>>&
#endif
         &(f,rcv_north,nl,ny+1,-1,.true.)
   endif

   call cpufinish(icpu)
#endif

end subroutine mpi_halo_exchange_walls


#ifdef MPI

#ifdef _CUDA
attributes(global) &
#endif
subroutine wall_plane(f,buf,nl,jplane,direction,unpack)
   use mod_dimensions, only : nx,ny,nz
   use mod_D3Q27setup, only : cys,czs
   implicit none

   integer, value :: nl,jplane,direction
   logical, value :: unpack

   real :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real :: buf(6*(nx+2))

#ifdef _CUDA
   attributes(device) :: f,buf
#endif

   integer :: i,k,l,idx

#ifdef _CUDA
   i=threadIdx%x+(blockIdx%x-1)*blockDim%x-1
   if (i > nx+1) return
#else
   do i=0,nx+1
#endif

      idx=6*i

      do l=1,nl
         if (cys(l) /= direction) cycle
         if (czs(l) == 0) cycle

         ! Select the physical wall source plane.
         if (czs(l) < 0) then
            k=1
         else
            k=nz
         endif

         idx=idx+1

         if (unpack) then
            f(l,i,jplane,k)=buf(idx)
         else
            buf(idx)=f(l,i,jplane,k)
         endif
      enddo

#ifndef _CUDA
   enddo
#endif

end subroutine wall_plane

#endif

end module m_mpi_halo_exchange_walls
