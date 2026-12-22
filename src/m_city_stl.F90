! Read STL topography and rasterise ground-connected solids on the LBM grid.
! The STL coordinates are assumed to be in metres unless scale is specified.
! Blank a cell if its centre lies between z=0 and the highest STL surface
! at its (x,y) position. This works for open urban surface meshes as well
! as closed buildings resting on the ground. It is NOT a general 3-D
! inside/outside test: bridges, tunnels and overhangs are filled downward.
module m_city_stl
   use, intrinsic :: iso_fortran_env, only : int8, int32, int64, real32, real64, iostat_end, file_storage_size
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
   implicit none
   private

   public :: stl_mesh, read_stl, voxelize_stl, city_stl
   public :: stl_grid_layout, compute_stl_grid_layout, print_stl_grid_layout
   public :: stl_grid_config_filename, read_stl_grid_config, write_stl_grid_config
   public :: stl_case_filename, preflight_stl_case

   type :: stl_grid_layout
      real(real64) :: raw_min(3), raw_max(3)
      real(real64) :: city_min(3), city_max(3), offset(3)
      real(real64) :: domain_m(3), dx, scale
      real(real64) :: buffer_min_m(3), buffer_max_m(3)
      integer(int64) :: ncells(3)
   end type stl_grid_layout

   type :: stl_mesh
      real(real64), allocatable :: vertex(:,:,:) ! (xyz, vertex 1:3, triangle)
      logical :: binary = .false.
   end type stl_mesh

   ! Increment the format version whenever rasterisation or cache semantics
   ! change. The cache is global and independent of the number of MPI tiles.
   character(len=*), parameter :: elevation_file = 'elevation.uf'
   integer(int32), parameter :: elevation_version = -20261222_int32
   type :: elevation_key
      integer(int32) :: grid(3)
      integer(int64) :: settings(7), source(2)
   end type elevation_key
   type(elevation_key), save :: prepared_key
   logical, save :: prepared_key_valid = .false.
   integer(int32), allocatable, save :: prepared_top(:,:)

   ! Rank 0 prepares one mesh before the LBM allocates its flow arrays.
   ! The subsequent city_stl call consumes this geometry.
   type(stl_mesh), save :: prepared_mesh
   type(stl_grid_layout), save :: prepared_layout
   character(len=:), allocatable, save :: prepared_filename

   ! Small tolerance in lattice units (for grid-centre comparisons).
   real(real64), parameter :: tol = 1.0e-9_real64

contains

!-----------------------------------------------------------------------
! Interpret the experiment name as an STL filename when its extension is
! .stl (case insensitive). Retain the old city_stl alias for existing runs.
!-----------------------------------------------------------------------
function stl_case_filename(experiment) result(filename)
   character(len=*), intent(in) :: experiment
   character(len=:), allocatable :: filename
   integer :: n

   filename = ''
   if (trim(experiment) == 'city_stl') then
      filename = 'city.stl'
      return
   endif
   n = len_trim(experiment)
   if (n <= 4) return
   if (lower(experiment(n-3:n)) == '.stl') filename = trim(experiment)
end function stl_case_filename

! paris.stl -> paris_stl.in; preserve the basename and any directory.
function stl_grid_config_filename(filename) result(path)
   character(len=*), intent(in) :: filename
   character(len=:), allocatable :: path
   integer :: n

   path = ''
   n = len_trim(filename)
   if (n <= 4) return
   if (lower(filename(n-3:n)) /= '.stl') return
   path = filename(:n-4)//'_stl.in'
end function stl_grid_config_filename

!-----------------------------------------------------------------------
! Call on MPI rank 0 only, after successful input reading and BEFORE
! numerical array allocations. Status: 0=continue, 1=configuration
! template created (normal stop), 2=error/undersized grid (error stop).
! The caller broadcasts status and handles orderly MPI termination.
! On success, retain the cached elevation or checked mesh for city_stl.
!-----------------------------------------------------------------------
subroutine preflight_stl_case(experiment,dx,nx,nyg,nz,ntiles,status,message)
   character(len=*), intent(in) :: experiment
   real(real64), intent(in) :: dx
   integer, intent(in) :: nx, nyg, nz, ntiles
   integer, intent(out) :: status
   character(len=*), intent(out) :: message

   character(len=:), allocatable :: filename, path
   type(stl_mesh) :: mesh
   type(stl_grid_layout) :: layout
   real(real64) :: buffer_min_m(3), buffer_max_m(3)
   integer :: ierr
   integer(int64) :: ny_min, nyg_min, tiles
   logical :: found, cache_hit

   ! Drop any earlier preparation if the caller starts a new setup.
   prepared_key_valid = .false.
   if (allocated(prepared_top)) deallocate(prepared_top)
   if (allocated(prepared_filename)) deallocate(prepared_filename)
   if (allocated(prepared_mesh%vertex)) deallocate(prepared_mesh%vertex)
   status = 0
   message = ''
   filename = stl_case_filename(experiment)
   if (len(filename) == 0) return

   status = 2
   path = stl_grid_config_filename(filename)
   if (ntiles < 1) then
      message = 'Invalid number of STL grid tiles'
      return
   endif
   call read_stl_grid_config(buffer_min_m,buffer_max_m,ierr,message,path,found=found)
   if (ierr /= 0) return

   ! A missing configuration must still follow the normal template path.
   ! With an existing configuration, test the cached global elevation
   ! before parsing any STL triangles or allocating the mesh.
   if (found) then
      call elevation_cache_key(filename,dx,[nx,nyg,nz],buffer_min_m,buffer_max_m, &
                               prepared_key,prepared_key_valid)
      if (prepared_key_valid) then
         call read_elevation_cache(prepared_key,prepared_top,cache_hit)
         if (cache_hit) then
            prepared_filename = filename
            prepared_layout%dx = dx
            write(*,'(a)') 'STL city: '//filename//' (validated elevation.uf)'
            write(*,'(a)') '   Configuration: '//path
            write(*,'(a,3(1x,i0))') '   Interior grid (nx,nyg,nz): ',nx,nyg,nz
            write(*,'(a,f14.6)') '   Grid spacing [m]: ',dx
            write(*,'(a,3(1x,f12.3))') '   Low-side buffers xyz [m]: ',buffer_min_m
            write(*,'(a,3(1x,f12.3))') '   High-side buffers xyz [m]: ',buffer_max_m
            status = 0
            return
         endif
      endif
   endif
   call read_stl(filename,mesh,ierr,message)
   if (ierr /= 0) return
   call compute_stl_grid_layout(mesh,dx,buffer_min_m,buffer_max_m,layout,ierr,message)
   if (ierr /= 0) return

   write(*,'(a)') 'STL city: '//filename
   write(*,'(a)') '   Configuration: '//path
   if (mesh%binary) then
      write(*,'(a)') '   STL format: binary'
   else
      write(*,'(a)') '   STL format: ASCII'
   endif
   write(*,'(a,i0)') '   Triangles: ',size(mesh%vertex,3)
   call print_stl_grid_layout(layout)

   ! Round the global y extent up for the existing equal-tile MPI layout.
   tiles = int(ntiles,int64)
   ny_min = (layout%ncells(2)+tiles-1_int64)/tiles
   nyg_min = ny_min*tiles
   if (nyg_min > int(huge(0)-2,int64)) then
      message = 'MPI-rounded STL grid exceeds supported integer range'
      return
   endif
   write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0)') &
      '   Suggested grid: nx=',layout%ncells(1),', ny=',ny_min,', nz=',layout%ncells(3), &
      ', ntiles=',ntiles,', nyg=',nyg_min
   write(*,'(a,3(1x,i0))') '   Compiled interior grid (nx,nyg,nz): ',nx,nyg,nz

   if (.not. found) then
      ! STATUS=NEW prevents overwriting a configuration created meanwhile.
      call write_stl_grid_config(buffer_min_m,buffer_max_m,ierr,message,path,create_only=.true.)
      if (ierr /= 0) return
      status = 1
      message = 'Created '//path//' with zero buffers. Edit it, configure the grid, and relaunch.'
      return
   endif

   if (any(int([nx,nyg,nz],int64)<layout%ncells)) then
      message = 'STL grid too small: update mod_dimensions using the suggested grid above and recompile.'
      return
   endif

   ! Reuse the exact checked geometry and translation in solid_objects_init.
   call move_alloc(mesh%vertex,prepared_mesh%vertex)
   prepared_mesh%binary = mesh%binary
   prepared_layout = layout
   prepared_filename = filename
   status = 0
end subroutine preflight_stl_case

!-----------------------------------------------------------------------
! Convenience entry point for m_solid_objects_init. The caller owns the
! host mask, including one ghost layer on each side. Existing true
! entries are preserved. All STL storage is released on return.
! By default read <basename>_stl.in and translate the horizontal STL minima
! to the requested buffer. An explicit offset retains manual placement.
!-----------------------------------------------------------------------
subroutine city_stl(blanking, filename, dx, ierr, message, scale, offset, config_file)
   logical, intent(inout) :: blanking(0:,0:,0:)
   character(len=*), intent(in) :: filename
   real(real64), intent(in) :: dx
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message
   real(real64), optional, intent(in) :: scale, offset(3)
   character(len=*), optional, intent(in) :: config_file

   type(stl_mesh) :: mesh
   type(stl_grid_layout) :: layout
   character(len=:), allocatable :: path
   integer(int64) :: nsolid, ncolumns, actual_cells(3)
   real(real64) :: fac, shift(3), lo(3), hi(3), buffer_min_m(3), buffer_max_m(3)
   integer :: d
   logical :: cached, normal_case, key_valid, cache_hit, found, config_ready
   type(elevation_key) :: key
   integer(int32), allocatable :: top(:,:)

   actual_cells = int(shape(blanking)-2,int64)
   normal_case = .not. present(scale) .and. .not. present(offset) .and. .not. present(config_file)
   key_valid = .false.
   config_ready = .false.

   ! A normal LBM run consumes the mesh already read by preflight_stl_case.
   ! Explicit options take the independent, original path.
   cached = .false.
   if (allocated(prepared_filename)) then
      cached = trim(filename)==prepared_filename .and. dx==prepared_layout%dx .and. normal_case
   endif

   if (cached) then
      if (prepared_key_valid) then
         key = prepared_key
         key_valid = all(int(key%grid,int64) == actual_cells)
      endif
      if (allocated(prepared_top)) then
         if (key_valid) then
            call use_cached_elevation(prepared_top,blanking,dx,ierr,message)
            deallocate(prepared_top,prepared_filename)
            prepared_key_valid = .false.
            return
         endif
         ! The caller changed the grid after preflight: do not use the cache.
         deallocate(prepared_top,prepared_filename)
         prepared_key_valid = .false.
         cached = .false.
      endif
   endif

   ! Also support callers that do not perform the optional LBM preflight.
   ! Explicit scale, offset or configuration arguments remain uncached.
   if (.not. cached .and. normal_case) then
      path = stl_grid_config_filename(filename)
      if (len(path) > 0) then
         call read_stl_grid_config(buffer_min_m,buffer_max_m,ierr,message,path,found=found)
         if (ierr /= 0) return
         config_ready = .true.
         if (found) then
            call elevation_cache_key(filename,dx,shape(blanking)-2,buffer_min_m,buffer_max_m,key,key_valid)
            if (key_valid) then
               call read_elevation_cache(key,top,cache_hit)
               if (cache_hit) then
                  call use_cached_elevation(top,blanking,dx,ierr,message)
                  return
               endif
            endif
         endif
      endif
   endif

   if (cached) then
      call move_alloc(prepared_mesh%vertex,mesh%vertex)
      mesh%binary = prepared_mesh%binary
      layout = prepared_layout
      deallocate(prepared_filename)
      prepared_key_valid = .false.
      fac = layout%scale
      shift = layout%offset
      write(*,'(a)') 'Rasterising prepared STL: '//trim(filename)
   else
      call read_stl(filename,mesh,ierr,message)
      if (ierr /= 0) return
      fac = 1.0_real64
      if (present(scale)) fac = scale

      write(*,'(a)') 'STL city: '//trim(filename)
      if (mesh%binary) then
         write(*,'(a)') '   STL format: binary'
      else
         write(*,'(a)') '   STL format: ASCII'
      endif
      write(*,'(a,i0)') '   Triangles: ',size(mesh%vertex,3)

      if (present(offset)) then
         ! Preserve explicit manual placement; no shared buffer configuration.
         shift = offset
      else
         path = stl_grid_config_filename(filename)
         if (present(config_file)) path = config_file
         if (len(path) == 0) then
            ierr = 1
            message = 'Cannot derive STL configuration filename from '//trim(filename)
            return
         endif
         if (.not. config_ready) then
            call read_stl_grid_config(buffer_min_m,buffer_max_m,ierr,message,path)
            if (ierr /= 0) return
         endif
         call compute_stl_grid_layout(mesh,dx,buffer_min_m,buffer_max_m,layout,ierr,message,fac)
         if (ierr /= 0) return
         call print_stl_grid_layout(layout)
         shift = layout%offset
      endif
   endif

   if (.not. present(offset)) then
      actual_cells = int(shape(blanking)-2,int64)
      write(*,'(a,3(1x,i0))') '   Actual interior grid: ',actual_cells
      if (any(actual_cells < layout%ncells)) then
         ierr = 1
         message = 'STL grid too small: increase nx, nyg or nz to minimum dimensions printed above.'
         return
      endif
   endif

   call voxelize_stl(mesh,blanking,dx,ierr,message,nsolid,ncolumns,fac,shift,top)
   if (ierr /= 0) return

   do d=1,3
      lo(d) = fac*minval(mesh%vertex(d,:,:)) + shift(d)
      hi(d) = fac*maxval(mesh%vertex(d,:,:)) + shift(d)
   enddo
   write(*,'(a,3(1x,es13.5))') '   Minimum xyz [m]:',lo
   write(*,'(a,3(1x,es13.5))') '   Maximum xyz [m]:',hi
   write(*,'(a,es13.5)') '   Grid spacing [m]: ',dx
   write(*,'(a,i0)') '   Solid columns: ',ncolumns
   write(*,'(a,i0)') '   Solid cells from STL: ',nsolid
   write(*,'(a,es13.5)') '   Discrete solid volume [m3]: ', real(nsolid,real64)*dx**3
   if (any(lo < -tol*dx) .or. any(hi > dx*real(shape(blanking)-2,real64)+tol*dx)) then
      write(*,'(a)') '   WARNING: STL extends outside the interior domain; geometry is clipped.'
   endif
   if (nsolid == 0_int64) then
      ierr = 1
      message = 'STL produced no solid cells: check scale, offset, grid spacing and domain.'
      return
   endif
   if (key_valid) call write_elevation_cache(key,top)
end subroutine city_stl

!-----------------------------------------------------------------------
! Shared configuration for stl_info and the LBM initialization.
! Missing file: zero buffers on all six sides.
! All distances are physical metres, independent of lattice resolution.
!-----------------------------------------------------------------------
subroutine read_stl_grid_config(buffer_min_m,buffer_max_m,ierr,message,filename,found)
   real(real64), intent(out) :: buffer_min_m(3), buffer_max_m(3)
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message
   character(len=*), optional, intent(in) :: filename
   logical, optional, intent(out) :: found
   character(len=:), allocatable :: path
   logical :: exists
   integer :: u, ios
   namelist /stl_grid/ buffer_min_m, buffer_max_m

   path = stl_grid_config_filename('city.stl')
   if (present(filename)) path = filename
   buffer_min_m = 0.0_real64
   buffer_max_m = 0.0_real64
   ierr = 1
   message = ''
   if (present(found)) found = .false.
   inquire(file=path,exist=exists,iostat=ios)
   if (ios /= 0) then
      message = 'Cannot inquire about '//path
      return
   endif
   if (.not. exists) then
      write(*,'(a)') '   No STL grid configuration '//path//'; using zero buffers.'
      ierr = 0
      return
   endif
   if (present(found)) found = .true.
   open(newunit=u,file=path,status='old',action='read',iostat=ios)
   if (ios /= 0) then
      message = 'Cannot open '//path
      return
   endif
   read(u,nml=stl_grid,iostat=ios)
   close(u)
   if (ios /= 0) then
      message = 'Invalid STL grid namelist in '//path
      return
   endif
   call check_stl_buffers(buffer_min_m,buffer_max_m,ierr,message)
end subroutine read_stl_grid_config

subroutine write_stl_grid_config(buffer_min_m,buffer_max_m,ierr,message,filename,create_only)
   real(real64), intent(in) :: buffer_min_m(3), buffer_max_m(3)
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message
   character(len=*), optional, intent(in) :: filename
   logical, optional, intent(in) :: create_only
   character(len=7) :: file_status
   character(len=:), allocatable :: path
   integer :: u, ios, close_ios

   call check_stl_buffers(buffer_min_m,buffer_max_m,ierr,message)
   if (ierr /= 0) return
   ierr = 1
   path = stl_grid_config_filename('city.stl')
   if (present(filename)) path = filename
   file_status = 'replace'
   if (present(create_only)) then
      if (create_only) file_status = 'new'
   endif
   open(newunit=u,file=path,status=file_status,action='write',iostat=ios)
   if (ios /= 0) then
      message = 'Cannot write '//path
      return
   endif
   ! Use an explicit format so the namelist is readable and editable.
   write(u,'(a)',iostat=ios) '&stl_grid'
   if (ios == 0) write(u,'(a)',iostat=ios) ' ! component order: x, y, z [m]'
   if (ios == 0) write(u,'(a,es24.16,2(a,es24.16))',iostat=ios) &
      ' buffer_min_m = ',buffer_min_m(1),', ',buffer_min_m(2),', ',buffer_min_m(3)
   if (ios == 0) write(u,'(a,es24.16,2(a,es24.16))',iostat=ios) &
      ' buffer_max_m = ',buffer_max_m(1),', ',buffer_max_m(2),', ',buffer_max_m(3)
   if (ios == 0) write(u,'(a)',iostat=ios) '/'
   close(u,iostat=close_ios)
   if (ios /= 0 .or. close_ios /= 0) then
      message = 'Error writing '//path
      return
   endif
   ierr = 0
   message = ''
end subroutine write_stl_grid_config

subroutine check_stl_buffers(buffer_min_m,buffer_max_m,ierr,message)
   real(real64), intent(in) :: buffer_min_m(3), buffer_max_m(3)
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message

   ierr = 1
   message = ''
   if (.not. all(ieee_is_finite(buffer_min_m)) .or. .not. all(ieee_is_finite(buffer_max_m))) then
      message = 'STL buffers must be finite'
      return
   endif
   if (any(buffer_min_m < 0.0_real64) .or. any(buffer_max_m < 0.0_real64)) then
      message = 'STL buffers must be nonnegative'
      return
   endif
   ierr = 0
end subroutine check_stl_buffers

!-----------------------------------------------------------------------
! Compute the common layout; this is the ONLY routine that computes the
! automatic translation and the minimum padded grid dimensions.
!
!     x_model = scale*x_stl + buffer_min_m(1) - scale*xmin_stl
!     y_model = scale*y_stl + buffer_min_m(2) - scale*ymin_stl
!     z_model = scale*z_stl + buffer_min_m(3)
!
! Horizontal low-side buffers are measured from the STL bounding box.
! The lower Z parameter shifts the ground datum, not the lowest STL
! triangle (which could be a roof). It does NOT make an air gap beneath
! ground-connected solids. Leave it zero for normal urban LES.
! Ceiling rounds the grid up; high-side margins are at least as large
! as requested. Extra MPI padding may increase them further.
!-----------------------------------------------------------------------
subroutine compute_stl_grid_layout(mesh,dx,buffer_min_m,buffer_max_m,layout,ierr,message,scale)
   type(stl_mesh), intent(in) :: mesh
   real(real64), intent(in) :: dx, buffer_min_m(3), buffer_max_m(3)
   type(stl_grid_layout), intent(out) :: layout
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message
   real(real64), optional, intent(in) :: scale

   real(real64) :: fac, ratio(3)
   integer :: d

   call check_stl_buffers(buffer_min_m,buffer_max_m,ierr,message)
   if (ierr /= 0) return
   ierr = 1
   if (.not. ieee_is_finite(dx) .or. dx <= 0.0_real64) then
      message = 'STL grid spacing must be finite and positive'
      return
   endif
   fac = 1.0_real64
   if (present(scale)) fac = scale
   if (.not. ieee_is_finite(fac) .or. fac <= 0.0_real64) then
      message = 'STL scale must be finite and positive'
      return
   endif
   if (.not. allocated(mesh%vertex)) then
      message = 'STL triangle array is not allocated'
      return
   endif
   if (size(mesh%vertex,1)/=3 .or. size(mesh%vertex,2)/=3 .or. size(mesh%vertex,3)<1) then
      message = 'Invalid STL triangle array shape'
      return
   endif

   do d=1,3
      layout%raw_min(d) = minval(mesh%vertex(d,:,:))
      layout%raw_max(d) = maxval(mesh%vertex(d,:,:))
   enddo
   if (.not. all(ieee_is_finite(layout%raw_min)) .or. .not. all(ieee_is_finite(layout%raw_max))) then
      message = 'Non-finite STL bounds'
      return
   endif

   layout%dx = dx
   layout%buffer_min_m = buffer_min_m
   layout%buffer_max_m = buffer_max_m
   layout%scale = fac
   layout%offset(1:2) = buffer_min_m(1:2) - fac*layout%raw_min(1:2)
   layout%offset(3) = buffer_min_m(3)
   layout%city_min = fac*layout%raw_min + layout%offset
   layout%city_max = fac*layout%raw_max + layout%offset
   ! Use the span directly for the horizontal dimensions, avoiding
   ! unnecessary cancellation when the original coordinates are large.
   layout%domain_m(1:2) = fac*(layout%raw_max(1:2)-layout%raw_min(1:2)) + &
                          buffer_min_m(1:2) + buffer_max_m(1:2)
   layout%domain_m(3) = layout%city_max(3) + buffer_max_m(3)
   if (.not. all(ieee_is_finite(layout%domain_m)) .or. .not. all(ieee_is_finite(layout%offset)) .or. &
       .not. all(ieee_is_finite(layout%city_min)) .or. .not. all(ieee_is_finite(layout%city_max))) then
      message = 'Non-finite translated STL domain'
      return
   endif
   if (any(layout%domain_m <= 0.0_real64) .or. layout%city_max(3)<=0.0_real64) then
      message = 'STL must have a nonzero horizontal extent/domain and positive maximum height'
      return
   endif

   ratio = layout%domain_m/dx
   ! LBM uses default INTEGER dimensions, with two additional ghost cells.
   if (.not. all(ieee_is_finite(ratio)) .or. any(ratio > real(huge(0)-2,real64))) then
      message = 'Required STL grid dimensions exceed supported integer range'
      return
   endif
   layout%ncells = max(1_int64,ceiling(ratio,kind=int64))
   ierr = 0
   message = ''
end subroutine compute_stl_grid_layout

!-----------------------------------------------------------------------
! Identical layout diagnostics in the command-line tool and the LBM.
! The required domain is continuous; the grid extent includes rounding.
!-----------------------------------------------------------------------
subroutine print_stl_grid_layout(layout)
   type(stl_grid_layout), intent(in) :: layout
   character(len=1), parameter :: axis(3) = ['X','Y','Z']
   integer :: d

   write(*,'(a,3(1x,f12.3))') '   Low-side buffers xyz [m]: ',layout%buffer_min_m
   write(*,'(a,3(1x,f12.3))') '   High-side buffers xyz [m]:',layout%buffer_max_m
   if (layout%buffer_min_m(3) > 0.0_real64) then
      write(*,'(a)') '   NOTE: Nonzero lower Z raises the STL datum; it is not a fluid gap.'
   endif
   write(*,'(a,f14.6)') '   Grid spacing [m]:               ',layout%dx
   write(*,'(a,3(1x,es15.7))') '   Translation xyz [m]:',layout%offset
   write(*,'(a)') 'Axis    Original min    Original max    Model min [m]    Model max [m]'
   do d=1,3
      write(*,'(a,4f16.3)') axis(d),layout%raw_min(d),layout%raw_max(d),layout%city_min(d),layout%city_max(d)
   enddo

   write(*,'(a)') 'Axis   City [km]    Domain [km]   Grid [km]      Interior cells'
   do d=1,3
      write(*,'(a,3f13.4,i20)') axis(d), &
         layout%scale*(layout%raw_max(d)-layout%raw_min(d))/1000.0_real64, &
         layout%domain_m(d)/1000.0_real64, real(layout%ncells(d),real64)*layout%dx/1000.0_real64, &
         layout%ncells(d)
   enddo
   if (layout%buffer_max_m(3) == 0.0_real64) then
      write(*,'(a)') '   NOTE: Nz is a geometric minimum; add atmospheric clearance for LES.'
   endif
   write(*,'(a,i0,a,i0,a,i0)') '   Minimum dimensions: nx=',layout%ncells(1), &
      ', nyg=',layout%ncells(2),', nz=',layout%ncells(3)
end subroutine print_stl_grid_layout

!-----------------------------------------------------------------------
! Detect binary STL by its 84+50*n byte layout, NOT by the word "solid"
! (a binary STL header may also start with that word).
! Binary STL is little endian; decode bytes explicitly, avoiding compiler-
! specific endian options. ASCII STL is parsed in two passes.
!-----------------------------------------------------------------------
subroutine read_stl(filename, mesh, ierr, message)
   character(len=*), intent(in) :: filename
   type(stl_mesh), intent(out) :: mesh
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message

   integer :: u, ios, t, v, d, p, nt, nread
   integer(int64) :: nbytes, n64
   integer(int8) :: header(84), record(50)
   integer(int32) :: bits
   real(real32) :: value
   logical :: binary

   ierr = 1
   message = 'Cannot open STL file: '//trim(filename)
   open(newunit=u,file=filename,status='old',action='read',access='stream', &
        form='unformatted',iostat=ios)
   if (ios /= 0) return

   inquire(unit=u,size=nbytes,iostat=ios)
   if (ios /= 0) then
      message = 'Cannot determine STL file size'
      close(u)
      return
   endif

   binary = .false.
   n64 = 0_int64
   if (nbytes >= 84_int64) then
      read(u,iostat=ios) header
      if (ios == 0) then
         ! The binary count is an unsigned 32-bit little-endian integer.
         do d=1,4
            n64 = n64 + ishft(iand(int(header(80+d),int64),255_int64),8*(d-1))
         enddo
         binary = (nbytes == 84_int64 + 50_int64*n64)
      endif
   endif

   if (binary) then
      if (n64 < 1_int64 .or. n64 > int(huge(nt),int64)) then
         message = 'Invalid or unsupported binary STL triangle count'
         close(u)
         return
      endif
      nt = int(n64)
      allocate(mesh%vertex(3,3,nt),stat=ios)
      if (ios /= 0) then
         message = 'Cannot allocate STL triangle array'
         close(u)
         return
      endif
      do t=1,nt
         read(u,iostat=ios) record
         if (ios /= 0) then
            message = 'Incomplete binary STL triangle record'
            exit
         endif
         ! Bytes 1:12 are the supplied normal, and 49:50 the attributes.
         ! Only the actual vertices are needed; normals may be unreliable.
         do v=1,3
            do d=1,3
               p = 13 + 4*((v-1)*3+d-1)
               bits = le_int32(record(p:p+3))
               value = transfer(bits,0.0_real32)
               mesh%vertex(d,v,t) = real(value,real64)
            enddo
         enddo
         if (.not. all(ieee_is_finite(mesh%vertex(:,:,t)))) then
            message = 'Non-finite vertex in binary STL'
            ios = 1
            exit
         endif
      enddo
      close(u)
      if (ios /= 0) then
         deallocate(mesh%vertex)
         return
      endif
      mesh%binary = .true.
   else
      close(u)
      open(newunit=u,file=filename,status='old',action='read',form='formatted',iostat=ios)
      if (ios /= 0) return

      call ascii_pass(u,mesh,.false.,nt,ios,message)
      if (ios /= 0) then
         close(u)
         return
      endif
      allocate(mesh%vertex(3,3,nt),stat=ios)
      if (ios /= 0) then
         message = 'Cannot allocate ASCII STL triangle array'
         close(u)
         return
      endif
      rewind(u,iostat=ios)
      if (ios /= 0) then
         message = 'Cannot rewind ASCII STL file'
         close(u)
         deallocate(mesh%vertex)
         return
      endif
      call ascii_pass(u,mesh,.true.,nread,ios,message)
      close(u)
      if (ios /= 0 .or. nread /= nt) then
         if (ios == 0) message = 'ASCII STL changed between reading passes'
         deallocate(mesh%vertex)
         return
      endif
      mesh%binary = .false.
   endif

   ierr = 0
   message = ''
end subroutine read_stl

pure function le_int32(b) result(bits)
   integer(int8), intent(in) :: b(4)
   integer(int32) :: bits
   integer :: q
   bits = 0_int32
   do q=1,4
      bits = ior(bits,ishft(iand(int(b(q),int32),255_int32),8*(q-1)))
   enddo
end function le_int32

!-----------------------------------------------------------------------
! Standard ASCII STL records, with blank lines, case-insensitive keywords
! and multiple solid/endsolid sections supported. Count in pass 1; load
! vertices in pass 2. Malformed facet sequences are rejected.
!-----------------------------------------------------------------------
subroutine ascii_pass(u,mesh,fill,nt,ierr,message)
   integer, intent(in) :: u
   type(stl_mesh), intent(inout) :: mesh
   logical, intent(in) :: fill
   integer, intent(out) :: nt, ierr
   character(len=*), intent(out) :: message

   integer :: ios, state, i, line_no
   character(len=2048) :: line, rest, keyword, subkeyword
   character(len=32) :: line_id
   real(real64) :: vec(3), vertices(3,3)

   nt = 0
   ierr = 1
   state = 0
   line_no = 0

   do
      read(u,'(a)',iostat=ios) line
      if (ios == iostat_end) exit
      line_no = line_no + 1
      if (ios /= 0) goto 900
      do i=1,len_trim(line)
         if (line(i:i)==achar(9) .or. line(i:i)==achar(13)) line(i:i)=' '
      enddo
      line = adjustl(line)
      if (len_trim(line)==0) cycle
      call split_word(line,keyword,rest)

      select case(state)
      case(0)
         if (keyword /= 'solid') goto 900
         state = 1
      case(1)
         if (keyword == 'endsolid') then
            state = 0
         else if (keyword == 'facet') then
            call split_word(rest,subkeyword,line)
            if (subkeyword /= 'normal') goto 900
            vec = ieee_value(0.0_real64,ieee_quiet_nan)
            read(line,*,iostat=ios) vec
            if (ios /= 0) goto 900
            if (.not. all(ieee_is_finite(vec))) goto 900
            state = 2
         else
            goto 900
         endif
      case(2)
         if (keyword /= 'outer' .or. lower(rest) /= 'loop') goto 900
         state = 3
      case(3:5)
         if (keyword /= 'vertex') goto 900
         vec = ieee_value(0.0_real64,ieee_quiet_nan)
         read(rest,*,iostat=ios) vec
         if (ios /= 0) goto 900
         if (.not. all(ieee_is_finite(vec))) goto 900
         vertices(:,state-2) = vec
         state = state + 1
      case(6)
         if (keyword /= 'endloop' .or. len_trim(rest)/=0) goto 900
         state = 7
      case(7)
         if (keyword /= 'endfacet' .or. len_trim(rest)/=0) goto 900
         if (nt == huge(nt)) goto 900
         nt = nt + 1
         if (fill) then
            if (nt > size(mesh%vertex,3)) goto 900
            mesh%vertex(:,:,nt) = vertices
         endif
         state = 1
      end select
   enddo

   if (state /= 0 .or. nt == 0) goto 900
   ierr = 0
   message = ''
   return

900 continue
   write(line_id,'(i0)') line_no
   message = 'Invalid ASCII STL or incorrect binary STL size near line '//trim(line_id)
end subroutine ascii_pass

pure subroutine split_word(line,word,rest)
   character(len=*), intent(in) :: line
   character(len=*), intent(out) :: word, rest
   integer :: p
   p = index(trim(line),' ')
   if (p == 0) then
      word = lower(trim(line))
      rest = ''
   else
      word = lower(line(:p-1))
      rest = adjustl(line(p+1:))
   endif
end subroutine split_word

pure function lower(s) result(out)
   character(len=*), intent(in) :: s
   character(len=len(s)) :: out
   integer :: i, n
   out = s
   do i=1,len(s)
      n = iachar(s(i:i))
      if (n >= iachar('A') .and. n <= iachar('Z')) out(i:i) = achar(n+32)
   enddo
end function lower

!-----------------------------------------------------------------------
! Rasterise in lattice units. For each nonvertical triangle, consider only
! cell centres in its projected xy bounding box. Barycentric weights give
! the surface height (also for pitched roofs). Keep the maximum solid k
! in each column. Ground triangles at z=0 produce k=0 and blank nothing.
!
! Coordinate convention:
!   x(i)=(i-0.5)*dx; y(j)=(j-0.5)*dx; z(k)=(k-0.5)*dx
! with i,j,k=1,...,interior extent. Mask indices 0 and n+1 are untouched.
!
! Physical geometry = scale * STL coordinates + offset(1:3), with
! scale=1 and offset=0 by default. Offset is in metres. No automatic
! rescaling, shifting or tiling is applied. For a global mask use global
! coordinates; the existing LBM initializer distributes the result.
!-----------------------------------------------------------------------
subroutine voxelize_stl(mesh,blanking,dx,ierr,message,nsolid,ncolumns,scale,offset,column_top)
   type(stl_mesh), intent(in) :: mesh
   logical, intent(inout) :: blanking(0:,0:,0:)
   real(real64), intent(in) :: dx
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message
   integer(int64), intent(out) :: nsolid, ncolumns
   real(real64), optional, intent(in) :: scale, offset(3)

   integer(int32), allocatable, optional, intent(out) :: column_top(:,:)
   integer(int32), allocatable :: top(:,:)
   integer :: nx, ny, nz, t, i, j, i1, i2, j1, j2, ktop, ios
   real(real64) :: v(3,3), a(2), b(2), det, edgelen2
   real(real64) :: fac, shift(3), xmin, xmax, ymin, ymax
   real(real64) :: x, y, w1, w2, w3, z, rx, ry, orient
   logical :: include1, include2, include3

   ierr = 1
   message = ''
   nsolid = 0_int64
   ncolumns = 0_int64
   nx = size(blanking,1)-2
   ny = size(blanking,2)-2
   nz = size(blanking,3)-2

   if (min(nx,ny,nz) < 1) then
      message = 'Invalid mask dimensions (must include ghost layers)'
      return
   endif
   if (.not. allocated(mesh%vertex)) then
      message = 'STL triangle array is not allocated'
      return
   endif
   if (size(mesh%vertex,1)/=3 .or. size(mesh%vertex,2)/=3 .or. size(mesh%vertex,3)<1) then
      message = 'Invalid STL triangle array shape'
      return
   endif
   if (.not. ieee_is_finite(dx) .or. dx <= 0.0_real64) then
      message = 'STL grid spacing must be finite and positive'
      return
   endif
   fac = 1.0_real64
   shift = 0.0_real64
   if (present(scale)) fac = scale
   if (present(offset)) shift = offset
   if (.not. ieee_is_finite(fac) .or. fac <= 0.0_real64 .or. .not. all(ieee_is_finite(shift))) then
      message = 'STL scale must be positive and scale/offset must be finite'
      return
   endif

   allocate(top(nx,ny),stat=ios)
   if (ios /= 0) then
      message = 'Cannot allocate STL column-height array'
      return
   endif
   top = 0

   do t=1,size(mesh%vertex,3)
      do i=1,3
         v(:,i) = (fac*mesh%vertex(:,i,t)+shift)/dx
      enddo
      if (.not. all(ieee_is_finite(v))) then
         message = 'Invalid transformed STL vertex'
         return
      endif

      ! Ground or subsurface facets need no work.
      if (maxval(v(3,:)) < 0.5_real64-tol) cycle

      xmin = minval(v(1,:)); xmax = maxval(v(1,:))
      ymin = minval(v(2,:)); ymax = maxval(v(2,:))
      if (xmax < 0.5_real64-tol .or. xmin > real(nx,real64)-0.5_real64+tol) cycle
      if (ymax < 0.5_real64-tol .or. ymin > real(ny,real64)-0.5_real64+tol) cycle

      ! The signed projected area vanishes for vertical or degenerate
      ! triangles. Compute barycentric coordinates independently of
      ! winding order and the supplied STL normals.
      a = v(1:2,2)-v(1:2,1)
      b = v(1:2,3)-v(1:2,1)
      det = a(1)*b(2)-a(2)*b(1)
      edgelen2 = max(sum(a*a),sum(b*b))
      if (abs(det) <= 32.0_real64*epsilon(det)*edgelen2) cycle

      ! Half-open edge rule: neighbouring projected triangles include a
      ! shared edge only once. At an exact exterior edge, choose one side
      ! consistently (rather than including both ends of a building).
      ! Orient all three edges counterclockwise before applying the rule.
      orient = sign(1.0_real64,det)
      include1 = inclusive_edge(orient*(b-a))
      include2 = inclusive_edge(-orient*b)
      include3 = inclusive_edge(orient*a)

      ! Clip BEFORE converting to integer (the STL may be georeferenced).
      i1 = ceiling(max(0.5_real64,xmin-tol)+0.5_real64)
      i2 = floor(min(real(nx,real64)-0.5_real64,xmax+tol)+0.5_real64)
      j1 = ceiling(max(0.5_real64,ymin-tol)+0.5_real64)
      j2 = floor(min(real(ny,real64)-0.5_real64,ymax+tol)+0.5_real64)

      do j=j1,j2
         y = real(j,real64)-0.5_real64
         ry = y-v(2,1)
         do i=i1,i2
            x = real(i,real64)-0.5_real64
            rx = x-v(1,1)
            w2 = (rx*b(2)-ry*b(1))/det
            w3 = (a(1)*ry-a(2)*rx)/det
            w1 = 1.0_real64-w2-w3
            if (.not. inside_edge(w1,include1)) cycle
            if (.not. inside_edge(w2,include2)) cycle
            if (.not. inside_edge(w3,include3)) cycle

            z = w1*v(3,1)+w2*v(3,2)+w3*v(3,3)
            ! k-0.5 <= z; include a centre on the roof and clip to nz.
            ktop = floor(max(0.0_real64,min(real(nz,real64),z+0.5_real64+tol)))
            top(i,j) = max(top(i,j),int(ktop,int32))
         enddo
      enddo
   enddo

   ! Mark the solid interior of each column. Nothing outside the interior
   ! is written, and no whole 3-D work array is allocated here.
   call apply_elevation(top,blanking,nsolid,ncolumns)
   if (present(column_top)) call move_alloc(top,column_top)

   ierr = 0
end subroutine voxelize_stl

!-----------------------------------------------------------------------
! A global elevation cache stores the highest blanked cell index k at
! each interior (i,j), not the full 3-D logical mask. The key includes
! exact grid dimensions, dx, six physical buffers and STL contents.
!-----------------------------------------------------------------------
subroutine elevation_cache_key(filename,dx,grid,bmin,bmax,key,ok)
   character(len=*), intent(in) :: filename
   real(real64), intent(in) :: dx, bmin(3), bmax(3)
   integer, intent(in) :: grid(3)
   type(elevation_key), intent(out) :: key
   logical, intent(out) :: ok

   integer(int64), parameter :: polynomial = int(z'C96C5795D7870F42',int64)
   integer(int64) :: table(0:255), crc, remaining
   integer(int8) :: bytes(65536)
   integer :: u, ios, close_ios, i, j, n, idx

   ok = .false.
   if (file_storage_size /= 8 .or. any(grid < 1)) return
   key%grid = int(grid,int32)
   ! Compare bit patterns rather than floating-point values from disk.
   key%settings = transfer([dx,bmin,bmax],0_int64,size=7)
   open(newunit=u,file=filename,status='old',action='read',access='stream', &
        form='unformatted',iostat=ios)
   if (ios /= 0) return
   inquire(unit=u,size=key%source(1),iostat=ios)
   if (ios /= 0) then
      close(u)
      return
   endif

   ! CRC-64 of the original file, using only bit operations (no integer
   ! overflow). Chunked reads avoid parsing or allocating the STL mesh.
   do i=0,255
      crc = int(i,int64)
      do j=1,8
         if (btest(crc,0)) then
            crc = ieor(shiftr(crc,1),polynomial)
         else
            crc = shiftr(crc,1)
         endif
      enddo
      table(i) = crc
   enddo
   crc = not(0_int64)
   remaining = key%source(1)
   do while (remaining > 0_int64)
      n = int(min(remaining,int(size(bytes),int64)))
      read(u,iostat=ios) bytes(:n)
      if (ios /= 0) exit
      do i=1,n
         idx = int(iand(ieor(crc,int(bytes(i),int64)),255_int64))
         crc = ieor(shiftr(crc,8),table(idx))
      enddo
      remaining = remaining-int(n,int64)
   enddo
   close(u,iostat=close_ios)
   if (ios /= 0 .or. close_ios /= 0 .or. remaining /= 0_int64) return
   key%source(2) = not(crc)
   ok = .true.
end subroutine elevation_cache_key

!-----------------------------------------------------------------------
! The native unformatted stream contains:
!   version (INT32), nx/nyg/nz (INT32),
!   dx and six buffers (REAL64 bit patterns), STL size and CRC (INT64),
!   top(nx,nyg) (INT32), with 0 = no solid, nz = full column.
! Reject incompatible, incomplete or out-of-range caches.
!-----------------------------------------------------------------------
subroutine read_elevation_cache(key,top,ok)
   type(elevation_key), intent(in) :: key
   integer(int32), allocatable, intent(out) :: top(:,:)
   logical, intent(out) :: ok

   type(elevation_key) :: stored
   integer(int32) :: version
   integer :: u, ios, close_ios, header_bytes
   integer(int64) :: nbytes, expected_bytes
   logical :: exists

   ok = .false.
   inquire(file=elevation_file,exist=exists,iostat=ios)
   if (ios /= 0) return
   if (.not. exists) return
   open(newunit=u,file=elevation_file,status='old',action='read', &
        access='stream',form='unformatted',iostat=ios)
   if (ios /= 0) return
   inquire(unit=u,size=nbytes,iostat=ios)
   if (ios /= 0) goto 900
   inquire(iolength=header_bytes) version,stored%grid,stored%settings,stored%source
   expected_bytes = int(header_bytes,int64) + &
      int(key%grid(1),int64)*int(key%grid(2),int64)*int(storage_size(0_int32)/8,int64)
   if (nbytes /= expected_bytes) goto 900

   read(u,iostat=ios) version,stored%grid,stored%settings,stored%source
   if (ios /= 0) goto 900
   if (version /= elevation_version) goto 900
   if (any(stored%grid /= key%grid)) goto 900
   if (any(stored%settings /= key%settings)) goto 900
   if (any(stored%source /= key%source)) goto 900
   allocate(top(key%grid(1),key%grid(2)),stat=ios)
   if (ios /= 0) goto 900
   read(u,iostat=ios) top
   if (ios /= 0) goto 900
   if (any(top < 0_int32) .or. any(top > key%grid(3))) goto 900
   if (.not. any(top > 0_int32)) goto 900
   close(u,iostat=close_ios)
   if (close_ios /= 0) then
      deallocate(top)
      return
   endif
   ok = .true.
   return

900 continue
   close(u)
   if (allocated(top)) deallocate(top)
   write(*,'(a)') '   elevation.uf does not match the current STL/grid; regenerating.'
end subroutine read_elevation_cache

subroutine write_elevation_cache(key,top)
   type(elevation_key), intent(in) :: key
   integer(int32), intent(in) :: top(:,:)
   integer :: u, ios, close_ios

   open(newunit=u,file=elevation_file,status='replace',action='write', &
        access='stream',form='unformatted',iostat=ios)
   if (ios /= 0) then
      write(*,'(a)') '   WARNING: could not create elevation.uf; continuing without cache.'
      return
   endif
   write(u,iostat=ios) elevation_version,key%grid,key%settings,key%source
   if (ios == 0) write(u,iostat=ios) top
   if (ios /= 0) then
      close(u,status='delete',iostat=close_ios)
      write(*,'(a)') '   WARNING: could not write elevation.uf; continuing without cache.'
      return
   endif
   close(u,iostat=close_ios)
   if (close_ios /= 0) then
      write(*,'(a)') '   WARNING: could not close elevation.uf; continuing without cache.'
   else
      write(*,'(a)') '   Saved global elevation to elevation.uf'
   endif
end subroutine write_elevation_cache

! Both fresh and cached geometry use exactly the same mask construction.
subroutine apply_elevation(top,blanking,nsolid,ncolumns)
   integer(int32), intent(in) :: top(:,:)
   logical, intent(inout) :: blanking(0:,0:,0:)
   integer(int64), intent(out) :: nsolid, ncolumns
   integer :: i, j, ktop

   nsolid = 0_int64
   ncolumns = 0_int64
   do j=1,size(top,2)
      do i=1,size(top,1)
         ktop = int(top(i,j))
         if (ktop == 0) cycle
         blanking(i,j,1:ktop) = .true.
         nsolid = nsolid + int(ktop,int64)
         ncolumns = ncolumns + 1_int64
      enddo
   enddo
end subroutine apply_elevation

subroutine use_cached_elevation(top,blanking,dx,ierr,message)
   integer(int32), intent(in) :: top(:,:)
   logical, intent(inout) :: blanking(0:,0:,0:)
   real(real64), intent(in) :: dx
   integer, intent(out) :: ierr
   character(len=*), intent(out) :: message
   integer(int64) :: nsolid, ncolumns

   call apply_elevation(top,blanking,nsolid,ncolumns)
   write(*,'(a)') '   Restored global elevation from elevation.uf'
   write(*,'(a,3(1x,i0))') '   Actual interior grid: ',shape(blanking)-2
   write(*,'(a,es13.5)') '   Grid spacing [m]: ',dx
   write(*,'(a,i0)') '   Solid columns: ',ncolumns
   write(*,'(a,i0)') '   Solid cells from STL: ',nsolid
   write(*,'(a,es13.5)') '   Discrete solid volume [m3]: ',real(nsolid,real64)*dx**3
   ierr = 0
   message = ''
end subroutine use_cached_elevation

pure logical function inclusive_edge(edge)
   real(real64), intent(in) :: edge(2)
   inclusive_edge = edge(2)>0.0_real64 .or. (edge(2)==0.0_real64 .and. edge(1)<0.0_real64)
end function inclusive_edge

pure logical function inside_edge(weight,include_boundary)
   real(real64), intent(in) :: weight
   logical, intent(in) :: include_boundary
   inside_edge = weight>tol .or. (weight>=-tol .and. include_boundary)
end function inside_edge

end module m_city_stl
