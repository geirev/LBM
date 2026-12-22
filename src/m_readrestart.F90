module m_readrestart
   implicit none
   private
   public :: readrestart

contains

subroutine ioserror(ios,ir,message,fname,iomsg,iunit)

   implicit none

   integer,          intent(in) :: ios
   integer,          intent(in) :: ir
   character(len=*), intent(in) :: message
   character(len=*), intent(in) :: fname
   character(len=*), intent(in) :: iomsg
   integer, optional,intent(in) :: iunit

   if (ios == 0) return

   print *
   print *, '============================================================'
   print *, 'readrestart: I/O error'
   print *, 'operation : ', trim(message)
   print *, 'rank      : ', ir
   print *, 'file      : ', trim(fname)
   print *, 'iostat    : ', ios
   print *, 'message   : ', trim(iomsg)
   print *, '============================================================'
   print *

   if (present(iunit)) close(iunit)

   error stop

end subroutine ioserror


subroutine allocerror(istat,ir,message,errmsg)

   implicit none

   integer,          intent(in) :: istat
   integer,          intent(in) :: ir
   character(len=*), intent(in) :: message
   character(len=*), intent(in) :: errmsg

   if (istat == 0) return

   print *
   print *, '============================================================'
   print *, 'readrestart: allocation error'
   print *, 'operation : ', trim(message)
   print *, 'rank      : ', ir
   print *, 'stat      : ', istat
   print *, 'message   : ', trim(errmsg)
   print *, '============================================================'
   print *

   error stop

end subroutine allocerror


subroutine readrestart(it,f,uu,vv,ww,pottemp,tracer)

   use, intrinsic :: iso_fortran_env, only : int8, int32, int64, file_storage_size
   use m_inflow_turbulence_init, only : nturb_perim, iturb_pos
   use mod_dimensions
   use mod_D3Q27setup, only : nl
   use m_readinfile, only : inflowturbulence, nturbines, nrturb, iablvisc
   use mod_turbines, only : turbines

#ifdef MPI
   use m_mpi_decomp_init, only : mpi_rank
#endif

   implicit none

   integer, intent(in) :: it

   real, intent(out) :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real, intent(out) :: uu(nturb_perim,nz,0:nrturb)
   real, intent(out) :: vv(nturb_perim,nz,0:nrturb)
   real, intent(out) :: ww(nturb_perim,nz,0:nrturb)
   real, intent(out) :: tracer(:,:,:,:)
   real, intent(out) :: pottemp(:,:,:)

#ifdef _CUDA
   attributes(device) :: f
   attributes(device) :: uu
   attributes(device) :: vv
   attributes(device) :: ww
   attributes(device) :: tracer
   attributes(device) :: pottemp

   real, allocatable :: f_h(:,:,:)
   real, allocatable :: uu_h(:,:,:)
   real, allocatable :: vv_h(:,:,:)
   real, allocatable :: ww_h(:,:,:)
   real, allocatable :: tracer_h(:,:,:,:)
   real, allocatable :: pottemp_h(:,:,:)
#endif

   logical :: ex

   integer :: i,j,k,l,n
   integer, parameter :: turbulence_format = -20261202
   integer(int32), parameter :: restart_format = -20261222_int32
   integer(int32) :: restart_header(9), expected_header(9)
   integer(int32) :: magic, last_marker, legacy_header(4)
   integer(int8), allocatable :: legacy_plane(:)
   integer(int64) :: plane_elements, plane_bytes, payload_bytes
   integer(int64) :: file_bytes, header_bytes, expected_bytes
   integer(int64) :: marker_pos, data_pos, remaining
   integer :: legacy_mode
   integer :: turbulence_header(9), file_header(9)
   integer :: iunit
   integer :: ir
   integer :: ios
   integer :: istat

   character(len=6)   :: cit
   character(len=4)   :: ctile
   character(len=3)   :: ext
   character(len=10)  :: prefix
   character(len=10)  :: directory
   character(len=100) :: fname
   character(len=256) :: iomsg
   character(len=256) :: errmsg


!-----------------------------------------------------------------------
! MPI tile and iteration
!-----------------------------------------------------------------------

   ir = 0

#ifdef MPI
   ir = mpi_rank
#endif

   write(ctile,'(i4.4)') ir

   ext = '.uf'
   write(cit,'(i6.6)') it

   print '(4a)', ' readrestart: tile=', trim(ctile), &
                  ' iteration=', trim(cit)

   directory = 'restart/'


!=======================================================================
! Inflow turbulence
!
! record 1 : format tag, tile perimeter size, nz, nrturb, grid, offset, precision
! record 2 : uu, vv, ww
!=======================================================================

   if (inflowturbulence) then

      turbulence_header = [turbulence_format,nturb_perim,nz,nrturb, &
                           nx,ny,nyg,iturb_pos,storage_size(0.0)]

      prefix = 'turbulence'

      fname = trim(directory) // trim(prefix) // '_' // &
              trim(ctile) // '_' // trim(cit) // trim(ext)

      print '(3a)', 'reading: ', trim(fname)

      inquire(file=trim(fname),exist=ex)

      if (.not. ex) then
         print *, 'readrestart: turbulence restart file does not exist'
         print *, 'rank = ', ir
         print *, 'file = ', trim(fname)
         error stop
      endif

      open(newunit=iunit,file=trim(fname),form='unformatted', &
           status='old',action='read',iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'opening turbulence restart',fname,iomsg)

      read(iunit,iostat=ios,iomsg=iomsg) file_header

      if (ios /= 0) &
         call ioserror(ios,ir,'reading perimeter turbulence header (legacy files are incompatible)', &
                       fname,iomsg,iunit)

      if (any(file_header /= turbulence_header)) then
         print *
         print *, '============================================================'
         print *, 'readrestart: incompatible turbulence restart dimensions'
         print *, 'rank      : ', ir
         print *, 'file      : ', trim(fname)
         print *, 'file      : ', file_header
         print *, 'current   : ', turbulence_header
         print *, '============================================================'
         print *
         close(iunit)
         error stop
      endif

#ifdef _CUDA

      allocate(uu_h(nturb_perim,nz,0:nrturb),stat=istat,errmsg=errmsg)
      if (istat /= 0) &
         call allocerror(istat,ir,'allocating uu_h',errmsg)

      allocate(vv_h(nturb_perim,nz,0:nrturb),stat=istat,errmsg=errmsg)
      if (istat /= 0) &
         call allocerror(istat,ir,'allocating vv_h',errmsg)

      allocate(ww_h(nturb_perim,nz,0:nrturb),stat=istat,errmsg=errmsg)
      if (istat /= 0) &
         call allocerror(istat,ir,'allocating ww_h',errmsg)

      read(iunit,iostat=ios,iomsg=iomsg) uu_h,vv_h,ww_h

      if (ios /= 0) &
         call ioserror(ios,ir,'reading turbulence fields', &
                       fname,iomsg,iunit)

      uu = uu_h
      vv = vv_h
      ww = ww_h

      deallocate(uu_h,vv_h,ww_h)

#else

      read(iunit,iostat=ios,iomsg=iomsg) uu,vv,ww

      if (ios /= 0) &
         call ioserror(ios,ir,'reading turbulence fields', &
                       fname,iomsg,iunit)

#endif

      close(iunit,iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'closing turbulence restart',fname,iomsg)

   endif


!=======================================================================
! Tracer
!
! record 1 : ntracer
! record 2 : tracer
!=======================================================================

   if (ntracer > 0) then

      prefix = 'tracer'

      fname = trim(directory) // trim(prefix) // '_' // &
              trim(ctile) // '_' // trim(cit) // trim(ext)

      print '(3a)', 'reading: ', trim(fname)

      inquire(file=trim(fname),exist=ex)

      if (.not. ex) then
         print *, 'readrestart: tracer restart file does not exist'
         print *, 'rank = ', ir
         print *, 'file = ', trim(fname)
         error stop
      endif

      open(newunit=iunit,file=trim(fname),form='unformatted', &
           status='old',action='read',iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'opening tracer restart',fname,iomsg)

      read(iunit,iostat=ios,iomsg=iomsg) n

      if (ios /= 0) &
         call ioserror(ios,ir,'reading tracer header', &
                       fname,iomsg,iunit)

      if (n /= ntracer) then
         print *
         print *, '============================================================'
         print *, 'readrestart: incompatible tracer restart'
         print *, 'rank             : ', ir
         print *, 'file             : ', trim(fname)
         print *, 'file ntracer     : ', n
         print *, 'current ntracer  : ', ntracer
         print *, '============================================================'
         print *
         close(iunit)
         error stop
      endif

#ifdef _CUDA

      allocate(tracer_h(ntracer,0:nx+1,0:ny+1,0:nz+1), &
               stat=istat,errmsg=errmsg)

      if (istat /= 0) &
         call allocerror(istat,ir,'allocating tracer_h',errmsg)

      read(iunit,iostat=ios,iomsg=iomsg) tracer_h

      if (ios /= 0) &
         call ioserror(ios,ir,'reading tracer fields', &
                       fname,iomsg,iunit)

      tracer = tracer_h

      deallocate(tracer_h)

#else

      read(iunit,iostat=ios,iomsg=iomsg) tracer

      if (ios /= 0) &
         call ioserror(ios,ir,'reading tracer fields', &
                       fname,iomsg,iunit)

#endif

      close(iunit,iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'closing tracer restart',fname,iomsg)

   endif


!=======================================================================
! Potential temperature
!
! record 1 : nx, ny, nz
! record 2 : pottemp
!=======================================================================

   if (iablvisc == 2) then

      prefix = 'pottemp'

      fname = trim(directory) // trim(prefix) // '_' // &
              trim(ctile) // '_' // trim(cit) // trim(ext)

      print '(3a)', 'reading: ', trim(fname)

      inquire(file=trim(fname),exist=ex)

      if (.not. ex) then
         print *, 'readrestart: pottemp restart file does not exist'
         print *, 'rank = ', ir
         print *, 'file = ', trim(fname)
         error stop
      endif

      open(newunit=iunit,file=trim(fname),form='unformatted', &
           status='old',action='read',iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'opening pottemp restart',fname,iomsg)

      read(iunit,iostat=ios,iomsg=iomsg) i,j,k

      if (ios /= 0) &
         call ioserror(ios,ir,'reading pottemp header', &
                       fname,iomsg,iunit)

      if ((i /= nx) .or. (j /= ny) .or. (k /= nz)) then
         print *
         print *, '============================================================'
         print *, 'readrestart: incompatible pottemp restart dimensions'
         print *, 'rank      : ', ir
         print *, 'file      : ', trim(fname)
         print *, 'file      : ', i,j,k
         print *, 'current   : ', nx,ny,nz
         print *, '============================================================'
         print *
         close(iunit)
         error stop
      endif

#ifdef _CUDA

      allocate(pottemp_h(0:nx+1,0:ny+1,0:nz+1), &
               stat=istat,errmsg=errmsg)

      if (istat /= 0) &
         call allocerror(istat,ir,'allocating pottemp_h',errmsg)

      read(iunit,iostat=ios,iomsg=iomsg) pottemp_h

      if (ios /= 0) &
         call ioserror(ios,ir,'reading potential temperature', &
                       fname,iomsg,iunit)

      pottemp = pottemp_h

      deallocate(pottemp_h)

#else

      read(iunit,iostat=ios,iomsg=iomsg) pottemp

      if (ios /= 0) &
         call ioserror(ios,ir,'reading potential temperature', &
                       fname,iomsg,iunit)

#endif

      close(iunit,iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'closing pottemp restart',fname,iomsg)

   endif


!=======================================================================
! Turbines
!
! record 1 : nturbines
! record 2 : turbines
!=======================================================================

   if (nturbines > 0) then

      prefix = 'turbines'

      fname = trim(directory) // trim(prefix) // '_' // &
              trim(ctile) // '_' // trim(cit) // trim(ext)

      print '(3a)', 'reading: ', trim(fname)

      inquire(file=trim(fname),exist=ex)

      if (.not. ex) then
         print *, 'readrestart: turbine restart file does not exist'
         print *, 'rank = ', ir
         print *, 'file = ', trim(fname)
         error stop
      endif

      open(newunit=iunit,file=trim(fname),form='unformatted', &
           status='old',action='read',iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'opening turbine restart',fname,iomsg)

      read(iunit,iostat=ios,iomsg=iomsg) n

      if (ios /= 0) &
         call ioserror(ios,ir,'reading turbine header', &
                       fname,iomsg,iunit)

      if (n /= nturbines) then
         print *
         print *, '============================================================'
         print *, 'readrestart: incompatible turbine restart'
         print *, 'rank               : ', ir
         print *, 'file               : ', trim(fname)
         print *, 'file nturbines     : ', n
         print *, 'current nturbines  : ', nturbines
         print *, '============================================================'
         print *
         close(iunit)
         error stop
      endif

      read(iunit,iostat=ios,iomsg=iomsg) turbines

      if (ios /= 0) &
         call ioserror(ios,ir,'reading turbine data', &
                       fname,iomsg,iunit)

      close(iunit,iostat=ios,iomsg=iomsg)

      if (ios /= 0) &
         call ioserror(ios,ir,'closing turbine restart',fname,iomsg)

   endif


!=======================================================================
! Main LBM restart: native-endian unformatted STREAM (no record markers).
!
! Header: format, nx, ny, nz, nl, nyg, iteration, rank, REAL storage bits.
! Data: f(:,:,:,k), k=0,...,nz+1, including all ghost layers.
!
! A legacy sequential file (4-byte record markers) can also be read via
! validated byte ranges, including GNU/PGI large-record continuations.
! Never allocate a full host copy of f.
!=======================================================================

   prefix = 'restart'

   fname = trim(directory) // trim(prefix) // '_' // &
           trim(ctile) // '_' // trim(cit) // trim(ext)

   print '(3a)', 'reading: ', trim(fname)

   inquire(file=trim(fname),exist=ex)

   if (.not. ex) then
      print *, 'readrestart: restart file does not exist'
      print *, 'rank = ', ir
      print *, 'file = ', trim(fname)
      error stop
   endif

   open(newunit=iunit,file=trim(fname),form='unformatted',access='stream', &
        status='old',action='read',iostat=ios,iomsg=iomsg)

   if (ios /= 0) &
      call ioserror(ios,ir,'opening restart file',fname,iomsg)

   ! For the native Linux formats used here, Fortran file storage units
   ! are bytes. Every size calculation uses 64-bit integers.
   if (file_storage_size /= 8) then
      call ioserror(1,ir,'checking stream format',fname, &
                    'Expected 8-bit file storage units',iunit)
   endif
   plane_elements = int(nl,int64)*int(nx+2,int64)*int(ny+2,int64)
   plane_bytes = plane_elements*int(storage_size(0.0)/8,int64)
   payload_bytes = plane_bytes*int(nz+2,int64)

   inquire(unit=iunit,size=file_bytes,iostat=ios,iomsg=iomsg)
   if (ios /= 0) &
      call ioserror(ios,ir,'inquiring restart file size',fname,iomsg,iunit)

   read(iunit,pos=1_int64,iostat=ios,iomsg=iomsg) magic

   if (ios /= 0) &
      call ioserror(ios,ir,'reading restart format',fname,iomsg,iunit)

   legacy_mode = 0

   if (magic == restart_format) then

      read(iunit,pos=1_int64,iostat=ios,iomsg=iomsg) restart_header
      if (ios /= 0) &
         call ioserror(ios,ir,'reading stream restart header',fname,iomsg,iunit)

      expected_header(1) = restart_format
      expected_header(2:9) = int([nx,ny,nz,nl,nyg,it,ir,storage_size(0.0)],int32)

      if (any(restart_header /= expected_header)) then
         print *, 'readrestart: incompatible stream restart header, rank=',ir
         print *, 'header order: format,nx,ny,nz,nl,nyg,iteration,rank,real_bits'
         print *, 'file:    ',restart_header
         print *, 'current: ',expected_header
         call ioserror(1,ir,'validating stream restart header',fname, &
                       'Restart grid, iteration, rank or precision differs',iunit)
      endif

      header_bytes = int(size(restart_header),int64)*int(storage_size(0_int32)/8,int64)
      expected_bytes = header_bytes + payload_bytes

      if (file_bytes /= expected_bytes) then
         print *, 'file bytes:     ',file_bytes
         print *, 'expected bytes: ',expected_bytes
         call ioserror(1,ir,'validating stream restart size',fname, &
                       'Truncated or unexpected main restart length',iunit)
      endif

      ! The successful header read has positioned the stream at the data.
      print '(a)', '   Stream restart format'

   else if (magic == 16_int32) then

      ! The old file starts with a 16-byte sequential header record
      ! containing four default (32-bit) integers.
      read(iunit,pos=1_int64,iostat=ios,iomsg=iomsg) magic,legacy_header,last_marker
      if (ios /= 0) &
         call ioserror(ios,ir,'reading legacy restart header',fname,iomsg,iunit)

      if (last_marker /= 16_int32) &
         call ioserror(1,ir,'validating legacy restart header',fname, &
                       'Invalid trailing legacy header marker',iunit)

      if (any(legacy_header /= int([nx,ny,nz,nl],int32))) then
         print *, 'readrestart: incompatible legacy restart dimensions, rank=',ir
         print *, 'file:    ',legacy_header
         print *, 'current: ',nx,ny,nz,nl
         call ioserror(1,ir,'validating legacy restart dimensions',fname, &
                       'Legacy restart grid differs',iunit)
      endif

      ! Validate the entire marker chain before copying any distributions.
      ! The four-int header occupies 24 bytes including both markers;
      ! the distribution record begins at byte position 25.
      if (legacy_records_valid(iunit,file_bytes,payload_bytes,1)) then
         legacy_mode = 1
      else if (legacy_records_valid(iunit,file_bytes,payload_bytes,2)) then
         legacy_mode = 2
      else
         print *, 'file bytes:             ',file_bytes
         print *, 'expected payload bytes: ',payload_bytes
         call ioserror(1,ir,'validating legacy distribution record',fname, &
                       'Invalid, incomplete or unsupported legacy record markers or precision',iunit)
      endif

      print '(a)', '   Legacy sequential restart detected; reading validated payload as a stream'

      ! Legacy subrecords need not end on a REAL boundary. Gather one
      ! plane of bytes, skipping markers, and then reconstruct its values.
      if (plane_elements > int(huge(0),int64)) &
         call ioserror(1,ir,'allocating legacy plane',fname, &
                       'Plane element count exceeds TRANSFER size range',iunit)

      allocate(legacy_plane(plane_bytes),stat=istat,errmsg=errmsg)
      if (istat /= 0) &
         call allocerror(istat,ir,'allocating legacy byte plane',errmsg)

      marker_pos = 25_int64
      data_pos = 0_int64
      remaining = 0_int64

   else

      call ioserror(1,ir,'reading restart format',fname, &
                    'Unrecognized restart format (or incompatible endianness/record markers)',iunit)

   endif

#ifdef _CUDA
   allocate(f_h(nl,0:nx+1,0:ny+1),stat=istat,errmsg=errmsg)

   if (istat /= 0) &
      call allocerror(istat,ir,'allocating distribution plane f_h',errmsg)
#endif

   do k=0,nz+1

      if (legacy_mode /= 0) then

         call read_legacy_plane(iunit,legacy_mode,legacy_plane,marker_pos,data_pos,remaining,ios,iomsg)
         if (ios /= 0) then
            print '(a,i0)', '   Distribution plane k=',k
            call ioserror(ios,ir,'reading legacy distribution functions',fname,iomsg,iunit)
         endif

#ifdef _CUDA
         f_h = reshape(transfer(legacy_plane,0.0,size=int(plane_elements)),shape(f_h))
#else
         f(:,:,:,k) = reshape(transfer(legacy_plane,0.0,size=int(plane_elements)),[nl,nx+2,ny+2])
#endif

      else

#ifdef _CUDA
         read(iunit,iostat=ios,iomsg=iomsg) f_h
#else
         read(iunit,iostat=ios,iomsg=iomsg) f(:,:,:,k)
#endif
         if (ios /= 0) then
            print '(a,i0)', '   Distribution plane k=',k
            call ioserror(ios,ir,'reading distribution functions',fname,iomsg,iunit)
         endif

      endif

#ifdef _CUDA
      f(:,:,:,k) = f_h
#endif

   enddo

#ifdef _CUDA
   deallocate(f_h)
#endif
   if (allocated(legacy_plane)) deallocate(legacy_plane)

   close(iunit,iostat=ios,iomsg=iomsg)

   if (ios /= 0) &
      call ioserror(ios,ir,'closing restart file',fname,iomsg)

   print *, 'readrestart: completed, rank=',ir


end subroutine readrestart

!-----------------------------------------------------------------------
! 4-byte record-marker formats used by common legacy runtimes.
!   mode 1: GNU signed-length markers (negative = continuation).
!   mode 2: PGI/NVHPC high-bit continuation markers.
! Interpret lengths in INT64 to avoid signed 32-bit overflow.
!-----------------------------------------------------------------------
pure function legacy_marker_length(marker,mode) result(nbytes)
   use, intrinsic :: iso_fortran_env, only : int32, int64
   integer(int32), intent(in) :: marker
   integer, intent(in) :: mode
   integer(int64) :: nbytes

   if (mode == 1) then
      nbytes = abs(int(marker,int64))
   else
      nbytes = int(iand(marker,huge(0_int32)),int64)
   endif
end function legacy_marker_length


!-----------------------------------------------------------------------
! Check all leading/trailing markers, total payload and final file size.
! Do not load the distribution data during this pass. The legacy header
! has already been validated. Only native-endian four-byte markers are
! supported; unknown or partial files are not guessed at.
!-----------------------------------------------------------------------
logical function legacy_records_valid(iunit,file_bytes,expected_bytes,mode) result(valid)
   use, intrinsic :: iso_fortran_env, only : int32, int64
   integer, intent(in) :: iunit, mode
   integer(int64), intent(in) :: file_bytes, expected_bytes
   integer(int32) :: first, last
   integer(int64) :: pos, nbytes, total
   integer :: ios

   valid = .false.
   if (expected_bytes <= 0_int64) return
   pos = 25_int64
   total = 0_int64

   do while (total < expected_bytes)

      ! At least two markers and one payload byte must remain.
      if (pos > file_bytes-8_int64) return
      read(iunit,pos=pos,iostat=ios) first
      if (ios /= 0) return

      nbytes = legacy_marker_length(first,mode)
      if (nbytes <= 0_int64) return
      if (nbytes > expected_bytes-total) return
      if (nbytes > file_bytes-pos-7_int64) return

      read(iunit,pos=pos+4_int64+nbytes,iostat=ios) last
      if (ios /= 0) return
      if (legacy_marker_length(last,mode) /= nbytes) return

      ! A negative leading marker must have a following subrecord.
      if ((first < 0_int32) .neqv. (total+nbytes < expected_bytes)) return
      if (mode == 1) then
         ! GNU trailing sign indicates a preceding subrecord.
         if ((last < 0_int32) .neqv. (total > 0_int64)) return
      endif

      total = total + nbytes
      pos = pos + 8_int64 + nbytes

   enddo

   valid = total == expected_bytes .and. pos == file_bytes+1_int64
end function legacy_records_valid


!-----------------------------------------------------------------------
! Fill one plane from the validated distribution record. Skip record
! markers even when a subrecord ends in the middle of a REAL value.
!-----------------------------------------------------------------------
subroutine read_legacy_plane(iunit,mode,bytes,marker_pos,data_pos,remaining,ios,iomsg)
   use, intrinsic :: iso_fortran_env, only : int8, int32, int64
   integer, intent(in) :: iunit, mode
   integer(int8), intent(out) :: bytes(:)
   integer(int64), intent(inout) :: marker_pos, data_pos, remaining
   integer, intent(out) :: ios
   character(len=*), intent(out) :: iomsg

   integer(int32) :: marker
   integer(int64) :: copied, length, ncopy

   copied = 0_int64
   length = size(bytes,kind=int64)
   ios = 0
   iomsg = ''

   do while (copied < length)

      if (remaining == 0_int64) then
         read(iunit,pos=marker_pos,iostat=ios,iomsg=iomsg) marker
         if (ios /= 0) return
         remaining = legacy_marker_length(marker,mode)
         if (remaining <= 0_int64) then
            ios = 1
            iomsg = 'Invalid legacy subrecord length'
            return
         endif
         data_pos = marker_pos+4_int64
         marker_pos = data_pos+remaining+4_int64
      endif

      ncopy = min(remaining,length-copied)
      read(iunit,pos=data_pos,iostat=ios,iomsg=iomsg) bytes(copied+1_int64:copied+ncopy)
      if (ios /= 0) return
      copied = copied+ncopy
      data_pos = data_pos+ncopy
      remaining = remaining-ncopy

   enddo
end subroutine read_legacy_plane

end module m_readrestart
