module m_testing
   implicit none
   private
   public :: testing
contains

subroutine testing(it,f,feq)
   use iso_fortran_env, only : int32, int64, real32, real64, file_storage_size
   use mod_dimensions, only : nx, ny, nyg, nz
   use mod_D3Q27setup, only : nl
   use m_readinfile, only : ltesting
#ifdef MPI
   use mpi
   use m_mpi_decomp_init, only : mpi_rank, mpi_nprocs, j_start, j_end
#endif
   implicit none
   integer, intent(in) :: it
   real, intent(in)    :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   ! Keep the existing calling sequence. No GPU reference allocation is needed.
   real, intent(inout) :: feq(nl,0:nx+1,0:ny+1,0:nz+1)
#ifdef _CUDA
   attributes(device) :: f, feq
#endif

   ! Version 1: eight int32 values followed by real32 populations in
   ! Fortran order (nl,nx,nyg,nz), without any ghost cells.
   integer(int32), parameter :: magic = int(z'4C424D54',int32) ! LBMT
   integer(int32), parameter :: version = 1_int32
   integer(int64), parameter :: header_bytes = 32_int64
   integer(int64), parameter :: real_bytes = 4_int64
   integer(int64), parameter :: ntot = int(nl,int64)*nx*nyg*nz
   integer(int64), parameter :: global_bytes = header_bytes + real_bytes*ntot
   integer(int64), parameter :: legacy_bytes = real_bytes*int(nl,int64)* &
                                               (nx+2)*(nyg+2)*(nz+2)
   integer(int32) :: header(8), expected(8)
   integer, parameter :: create_global=0, read_global=1, read_legacy=2
   integer :: mode, ir, nranks, j0, iunit, ios, cmdstat, exitstat
   integer :: i,j,k,l, ilo, ihi, count
   integer(int64) :: file_bytes, offset, count64
   real, allocatable :: f_h(:,:,:)
   real(real32), allocatable :: ref(:,:,:)
   ! Each global j-plane has a single owning rank. Reduce these small
   ! diagnostic arrays to rank zero, not the full population field.
   integer(int64), parameter :: nplane = int(nl,int64)*nx*nz
   real(real64) :: diff, psum, pmax, gsum, gmax
   real(real64) :: j_sum(nyg), j_max(nyg), g_j_sum(nyg), g_j_max(nyg)
   integer :: j_peak(3,nyg), g_j_peak(3,nyg) ! (i,k,l) of peak on each j-plane
   integer :: jg, jgmax, peak(3), idiag
   logical :: ex
   character(len=24) :: cit
   character(len=160) :: fname, oldname, path, tempname
   character(len=256) :: msg
#ifdef MPI
   integer :: fh, ierr, status(MPI_STATUS_SIZE), actual_count, amode
#endif

   if (.not. ltesting) return

   ir=0
   nranks=1
   j0=1
#ifdef MPI
   ir=mpi_rank
   nranks=mpi_nprocs
   j0=j_start
   if (j_end /= j0+ny-1) call fail('Inconsistent local j-range')
#endif
   if (int(ny,int64)*nranks /= nyg .or. j0 < 1 .or. j0+ny-1 > nyg) &
      call fail('Inconsistent global and local dimensions')
   if (file_storage_size /= 8 .or. storage_size(0.0_real32) /= 32) &
      call fail('The reference format requires 8-bit bytes and real32')
   if (it < 1) call fail('Invalid iteration number')

   write(cit,'(i0.6)') it-1
   fname='testing/testing_global_'//trim(cit)//'.uf'
   oldname='testing/testing_0000_'//trim(cit)//'.uf'
   tempname=trim(fname)//'.tmp'
   expected=[magic,version,int(nl,int32),int(nx,int32),int(nyg,int32), &
             int(nz,int32),int(it-1,int32),32_int32]

   ! Only rank zero decides whether to create or read a reference.
   ! A legacy serial reference is accepted if its exact size matches
   ! the whole global domain with ghost layers.
   mode=create_global
   if (ir == 0) then
      inquire(file=trim(fname),exist=ex,size=file_bytes,iostat=ios,iomsg=msg)
      if (ios /= 0) call fail('INQUIRE: '//trim(msg))
      if (ex) then
         if (file_bytes /= global_bytes) &
            call fail('Global reference has incorrect size: '//trim(fname))
         mode=read_global
      else
         inquire(file=trim(oldname),exist=ex,size=file_bytes,iostat=ios,iomsg=msg)
         if (ios /= 0) call fail('INQUIRE: '//trim(msg))
         if (ex) then
            if (file_bytes /= legacy_bytes) then
               call fail('Legacy reference is not a full serial domain. '// &
                         'Move the old rank files aside, then create a global reference.')
            endif
            mode=read_legacy
         else
            call execute_command_line('mkdir -p testing',exitstat=exitstat,cmdstat=cmdstat)
            if (cmdstat /= 0) call fail('Cannot execute mkdir')
            if (exitstat /= 0) call fail('Cannot create testing directory')
         endif
      endif
   endif
#ifdef MPI
   call MPI_Bcast(mode,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
   call mpi_check(ierr,'Broadcast reference mode')
#endif

   ! Keep only one local z-plane in host memory. For a given k, all
   ! populations belonging to this tile's interior j-range are contiguous
   ! in the global file. A legacy file also contains x/y/z ghost layers.
   ilo=1
   ihi=nx
   path=fname
   select case(mode)
   case(create_global)
      path=tempname
   case(read_legacy)
      ilo=0
      ihi=nx+1
      path=oldname
   end select
   count64=int(nl,int64)*(ihi-ilo+1)*ny
   if (count64 > int(huge(0),int64)) call fail('Local plane exceeds MPI count limit')
   count=int(count64)
   allocate(f_h(nl,0:nx+1,0:ny+1),ref(nl,ilo:ihi,ny),stat=ios)
   if (ios /= 0) call fail('Cannot allocate local testing planes')

   ! The identical file layout is used by MPI-IO and serial stream I/O.
   ! Write into a temporary file so an interrupted write cannot publish
   ! an incomplete reference. Remove a stale .tmp before retrying.
#ifdef MPI
   if (mode == create_global) then
      amode=ior(ior(MPI_MODE_WRONLY,MPI_MODE_CREATE),MPI_MODE_EXCL)
   else
      amode=MPI_MODE_RDONLY
   endif
   call MPI_File_open(MPI_COMM_WORLD,trim(path),amode,MPI_INFO_NULL,fh,ierr)
   call mpi_check(ierr,'Open '//trim(path))
#else
   if (mode == create_global) then
      open(newunit=iunit,file=trim(path),form='unformatted',access='stream', &
           status='new',action='write',iostat=ios,iomsg=msg)
   else
      open(newunit=iunit,file=trim(path),form='unformatted',access='stream', &
           status='old',action='read',iostat=ios,iomsg=msg)
   endif
   if (ios /= 0) call fail('Open '//trim(path)//': '//trim(msg))
#endif

   if (mode == create_global) then
      if (ir == 0) then
         print '(a,a)','Writing new global reference: ',trim(fname)
#ifdef MPI
         call MPI_File_write_at(fh,0_MPI_OFFSET_KIND,expected,8,MPI_INTEGER4,status,ierr)
         call mpi_check(ierr,'Write reference header')
         call MPI_Get_count(status,MPI_INTEGER4,actual_count,ierr)
         call mpi_check(ierr,'Count reference header')
         if (actual_count /= 8) call fail('Incomplete reference header write')
#else
         write(iunit,pos=1_int64,iostat=ios,iomsg=msg) expected
         if (ios /= 0) call fail('Write reference header: '//trim(msg))
#endif
      endif
   else if (mode == read_global) then
      if (ir == 0) then
         print '(a,a)','Reading global reference: ',trim(fname)
#ifdef MPI
         call MPI_File_read_at(fh,0_MPI_OFFSET_KIND,header,8,MPI_INTEGER4,status,ierr)
         call mpi_check(ierr,'Read reference header')
         call MPI_Get_count(status,MPI_INTEGER4,actual_count,ierr)
         call mpi_check(ierr,'Count reference header')
         if (actual_count /= 8) call fail('Incomplete reference header')
#else
         read(iunit,pos=1_int64,iostat=ios,iomsg=msg) header
         if (ios /= 0) call fail('Read reference header: '//trim(msg))
#endif
         if (any(header /= expected)) then
            print *, 'Reference header: ',header
            print *, 'Expected header : ',expected
            call fail('Incompatible reference format, dimensions or iteration')
         endif
      endif
   else
      if (ir == 0) print '(a,a)','Reading legacy serial reference: ',trim(oldname)
   endif

   j_sum=0.0_real64
   j_max=0.0_real64
   j_peak=0
   ! A zero-error plane still has a valid maximum location.
   j_peak(:,j0:j0+ny-1)=1
   do k=1,nz
      ! This contiguous device-to-host plane copy also works in CPU builds.
      f_h=f(:,:,:,k)
      if (mode == read_legacy) then
         offset=real_bytes*int(nl,int64)*(nx+2)*(int(k,int64)*(nyg+2)+j0)
      else
         offset=header_bytes+real_bytes*int(nl,int64)*nx*(int(k-1,int64)*nyg+j0-1)
      endif

      if (mode == create_global) then
         ref(:,:,:)=real(f_h(:,1:nx,1:ny),real32)
#ifdef MPI
         call MPI_File_write_at_all(fh,int(offset,MPI_OFFSET_KIND),ref,count,MPI_REAL4,status,ierr)
         call mpi_check(ierr,'Write reference plane')
#else
         write(iunit,pos=offset+1_int64,iostat=ios,iomsg=msg) ref
         if (ios /= 0) call fail('Write reference plane: '//trim(msg))
#endif
      else
#ifdef MPI
         call MPI_File_read_at_all(fh,int(offset,MPI_OFFSET_KIND),ref,count,MPI_REAL4,status,ierr)
         call mpi_check(ierr,'Read reference plane')
#else
         read(iunit,pos=offset+1_int64,iostat=ios,iomsg=msg) ref
         if (ios /= 0) call fail('Read reference plane: '//trim(msg))
#endif
      endif
#ifdef MPI
      call MPI_Get_count(status,MPI_REAL4,actual_count,ierr)
      call mpi_check(ierr,'Count reference plane')
      if (actual_count /= count) call fail('Incomplete reference plane transfer')
#endif
      if (mode /= create_global) then
         do j=1,ny
            jg=j0+j-1
            psum=j_sum(jg)
            pmax=j_max(jg)
            peak=j_peak(:,jg)
            do i=1,nx
            do l=1,nl
               diff=abs(real(f_h(l,i,j),real64)-real(ref(l,i,j),real64))
               psum=psum+diff
               if (diff > pmax) then
                  pmax=diff
                  peak=[i,k,l]
               endif
            enddo
            enddo
            j_sum(jg)=psum
            j_max(jg)=pmax
            j_peak(:,jg)=peak
         enddo
      endif
   enddo

#ifdef MPI
   call MPI_File_close(fh,ierr)
   call mpi_check(ierr,'Close reference file')
#else
   close(iunit,iostat=ios,iomsg=msg)
   if (ios /= 0) call fail('Close reference file: '//trim(msg))
#endif

   if (mode == create_global) then
      if (ir == 0) then
         inquire(file=trim(tempname),size=file_bytes,iostat=ios,iomsg=msg)
         if (ios /= 0) call fail('Check temporary reference: '//trim(msg))
         if (file_bytes /= global_bytes) call fail('Incomplete global reference')
         ! Both names are in the same directory on the shared filesystem.
         call execute_command_line('mv -- '//trim(tempname)//' '//trim(fname), &
                                   exitstat=exitstat,cmdstat=cmdstat)
         if (cmdstat /= 0) call fail('Cannot execute mv')
         if (exitstat /= 0) call fail('Cannot publish global reference')
      endif
#ifdef MPI
      call MPI_Barrier(MPI_COMM_WORLD,ierr)
      call mpi_check(ierr,'Publish global reference')
#endif
   else
#ifdef MPI
      call MPI_Reduce(j_sum,g_j_sum,nyg,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      call mpi_check(ierr,'Reduce j-plane absolute-error sums')
      call MPI_Reduce(j_max,g_j_max,nyg,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
      call mpi_check(ierr,'Reduce j-plane maximum absolute errors')
      ! Each global j-plane is owned by exactly one rank. Only that
      ! rank contributes nonzero (i,k,l) coordinates for that plane.
      call MPI_Reduce(j_peak,g_j_peak,3*nyg,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      call mpi_check(ierr,'Reduce j-plane peak coordinates')
#else
      g_j_sum=j_sum
      g_j_max=j_max
      g_j_peak=j_peak
#endif
      if (ir == 0) then
         gsum=sum(g_j_sum)/real(ntot,real64)
         jgmax=maxloc(g_j_max,dim=1)
         gmax=g_j_max(jgmax)
         print '(a,g12.5,a,g12.5)', &
            'Total misfit (global): Mean abs error=',gsum,' max error=',gmax
         print '(a,4(1x,i0))','Maximum error location (i,j,k,l):', &
            g_j_peak(1,jgmax),jgmax,g_j_peak(2,jgmax),g_j_peak(3,jgmax)

         ! One row per GLOBAL interior j-plane, sorted by j.
         ! Mean is over all nl*nx*nz populations in that plane.
         ! The last three columns locate its largest absolute error.
         open(newunit=idiag,file='testing_misfit.dat',status='replace', &
              form='formatted',action='write',iostat=ios,iomsg=msg)
         if (ios /= 0) call fail('Open testing_misfit.dat: '//trim(msg))
         write(idiag,'(a,i0)',iostat=ios,iomsg=msg) '# iteration = ',it-1
         if (ios /= 0) call fail('Write misfit header: '//trim(msg))
         write(idiag,'(a,a)',iostat=ios,iomsg=msg) '# reference = ',trim(path)
         if (ios /= 0) call fail('Write misfit header: '//trim(msg))
         write(idiag,'(a,4(1x,i0))',iostat=ios,iomsg=msg) '# nx nyg nz nl =',nx,nyg,nz,nl
         if (ios /= 0) call fail('Write misfit header: '//trim(msg))
         write(idiag,'(a)',iostat=ios,iomsg=msg) '# j   mean_abs_error   max_abs_error   i_max   k_max   l_max'
         if (ios /= 0) call fail('Write misfit header: '//trim(msg))
         do jg=1,nyg
            write(idiag,'(i0,2(1x,es18.10),3(1x,i0))',iostat=ios,iomsg=msg) &
               jg,g_j_sum(jg)/real(nplane,real64),g_j_max(jg),g_j_peak(:,jg)
            if (ios /= 0) call fail('Write testing_misfit.dat: '//trim(msg))
         enddo
         close(idiag,iostat=ios,iomsg=msg)
         if (ios /= 0) call fail('Close testing_misfit.dat: '//trim(msg))
         print '(a)','Global j-plane misfits written to testing_misfit.dat'
      endif
   endif

   deallocate(f_h,ref)

contains

   subroutine fail(message)
      character(len=*), intent(in) :: message
#ifdef MPI
      integer :: abort_ierr
#endif
      write(*,'(a,i0,2a)') 'ERROR testing rank ',ir,': ',trim(message)
#ifdef MPI
      call MPI_Abort(MPI_COMM_WORLD,1,abort_ierr)
#endif
      error stop 1
   end subroutine fail

#ifdef MPI
   subroutine mpi_check(code,operation)
      integer, intent(in) :: code
      character(len=*), intent(in) :: operation
      character(len=MPI_MAX_ERROR_STRING) :: errstr
      integer :: nerr, errcode
      if (code == MPI_SUCCESS) return
      call MPI_Error_string(code,errstr,nerr,errcode)
      if (errcode == MPI_SUCCESS) then
         call fail(trim(operation)//': '//errstr(:nerr))
      else
         call fail(trim(operation)//': MPI error')
      endif
   end subroutine mpi_check
#endif

end subroutine testing
end module m_testing
