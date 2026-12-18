module m_printdefines
   implicit none
contains
subroutine printdefines()
   use, intrinsic :: iso_fortran_env, only : compiler_version, compiler_options
#ifdef OPEN_MP
   use omp_lib, only : omp_get_max_threads, omp_get_num_threads, omp_get_num_procs, omp_get_dynamic
#endif
#ifdef MPI
   use mpi, only : MPI_COMM_WORLD, MPI_SUCCESS, MPI_MAX_LIBRARY_VERSION_STRING, &
                  MPI_Comm_size, MPI_Get_library_version
#endif
   implicit none

   integer :: nranks, nthreads
#ifdef MPI
   integer :: ierr, version_len
   character(len=MPI_MAX_LIBRARY_VERSION_STRING) :: mpi_version
#endif

! Execution mode
#ifdef _CUDA
   print*, "Running GPU version!"
#elif defined(OPEN_MP)
   print*, "Running OPEN_MP version!"
#elif defined(MPI)
   print*, "Running MPI CPU version!"
#else
   print*, "Running single CPU version!"
#endif

#ifdef D3Q19
   print*, "D3Q19 lattice"
#else
   print*, "D3Q27 lattice"
#endif

#ifdef DOUBLE_PRECISION
   print*, "Double precision code"
#else
   print*, "Single precision code"
#endif

#ifdef NETCDF
   print*, "Netcdf libraries included"
#else
   print*, "No Netcdf"
#endif

! Build information (options used to compile this module).
   write(*,'(a)') 'Compiler          : '//trim(compiler_version())
   write(*,'(a)') 'Compiler options  : '//trim(compiler_options())
#ifdef CASE
   write(*,'(a,i0)') 'CASE              : ', CASE
#endif

! Called on rank 0 after MPI_Init, before mpi_decomp_init.
! MPI_Comm_size is noncollective, so no other rank needs to call this routine.
   nranks=1
#ifdef MPI
   call MPI_Comm_size(MPI_COMM_WORLD, nranks, ierr)
   if (ierr /= MPI_SUCCESS) then
      write(*,'(a)') 'MPI ranks         : unavailable'
   else
      write(*,'(a,i0)') 'MPI ranks         : ', nranks
   endif
   version_len=0
   call MPI_Get_library_version(mpi_version, version_len, ierr)
   if (ierr == MPI_SUCCESS .and. version_len > 0) then
      write(*,'(a)') 'MPI library       : '//trim(mpi_version(:version_len))
   endif
#else
   write(*,'(a)') 'MPI               : disabled'
   write(*,'(a,i0)') 'MPI ranks         : ', nranks
#endif

! OpenMP information applies to the reporting process (rank 0).
! The default team is sampled only for CPU builds; CUDA helper routines
! may request their own team sizes (e.g., pseudo2D).
#ifdef OPEN_MP
   write(*,'(a)') 'OpenMP            : enabled'
   write(*,'(a,i0)') 'OpenMP max threads: ', omp_get_max_threads()
   write(*,'(a,i0)') 'Available CPUs    : ', omp_get_num_procs()
   write(*,'(a,l1)') 'OpenMP dynamic    : ', omp_get_dynamic()
#ifndef _CUDA
   nthreads=1
!$omp parallel default(none) shared(nthreads)
!$omp single
   nthreads=omp_get_num_threads()
!$omp end single
!$omp end parallel
   write(*,'(a,i0)') 'OpenMP team size  : ', nthreads
#endif
#else
   write(*,'(a)') 'OpenMP            : disabled'
   write(*,'(a,i0)') 'OpenMP threads    : ', 1
#endif

end subroutine printdefines
end module m_printdefines
