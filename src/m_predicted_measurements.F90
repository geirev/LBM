module m_predicted_measurements
type measurement
   character(len=1)c
   integer i,j,k
   real d
end type
contains
subroutine predicted_measurements(u,v,w,it)
   use mod_dimensions
   use iso_fortran_env, only : iostat_end
   use m_wtime, only : cpustart, cpufinish
   implicit none
   integer, parameter :: icpu = 28
   real, intent(in) :: u(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: v(0:nx+1,0:ny+1,0:nz+1)
   real, intent(in) :: w(0:nx+1,0:ny+1,0:nz+1)
#ifdef _CUDA
   attributes(device) u,v,w
#endif
   integer, intent(in) :: it
   integer :: nrobs,iunit,m,ios,i,j,k
   type(measurement), allocatable :: obs(:)
   character(len=100) :: fname
   character(len=6) :: cit
   character(len=1) :: c
   logical :: ex
   call cpustart(icpu)
   inquire(file='measurement_loc.in',exist=ex)
   if (.not.ex) then
      print *,'The file measurement_loc.in does not exist'
      print *,'Are you sure measurements should be enabled in infile.in?'
      print *,'Saving a template file measurement_loc.temp'
      open(newunit=iunit,file='measurement_loc.temp')
      write(iunit,*)' 10 10 1 u'
      write(iunit,*)' 10 10 2 v'
      close(iunit)
      error stop 1
   endif
   open(newunit=iunit,file='measurement_loc.in',status='old',action='read')
   nrobs=0
   do
      read(iunit,*,iostat=ios)i,j,k,c
      if (ios==iostat_end) exit
      if (ios/=0) then
         print *,'Invalid measurement record ',nrobs+1
         error stop 1
      endif
      nrobs=nrobs+1
   enddo
   print *,'Number of measurements per time is ',nrobs
   allocate(obs(nrobs))
   rewind(iunit)
   do m=1,nrobs
      read(iunit,*,iostat=ios)i,j,k,c
      if (ios/=0) error stop 'Error reading measurement_loc.in'
      if (i<1.or.i>nx.or.j<1.or.j>ny.or.k<1.or.k>nz) then
         print *,'Measurement ',m,' outside interior domain: ',i,j,k
         print *,'Valid upper bounds: ',nx,ny,nz
         error stop 1
      endif
      if (c/='u'.and.c/='v') then
         print *,'Invalid variable identifier at measurement ',m,': ',c
         error stop 1
      endif
      obs(m)%i=i; obs(m)%j=j; obs(m)%k=k; obs(m)%c=c
   enddo
   close(iunit)
   do m=1,nrobs
      i=obs(m)%i; j=obs(m)%j; k=obs(m)%k
      if (obs(m)%c=='u') then
         obs(m)%d=u(i,j,k)
      else
         obs(m)%d=v(i,j,k)
      endif
   enddo
   write(cit,'(i6.6)')it
   fname='measurements_'//cit//'.dat'
   open(newunit=iunit,file=trim(fname),status='unknown',action='write')
   do m=1,nrobs
      write(iunit,'(i5,tr1,a1,3i4,f10.5)')m,obs(m)%c,obs(m)%i,obs(m)%j,obs(m)%k,obs(m)%d
   enddo
   close(iunit)
   fname='measurement_locations.dat'
   open(newunit=iunit,file=trim(fname),status='unknown',action='write')
   write(iunit,'(a)')'TITLE = "Measurement locations"'
   write(iunit,'(a)')'VARIABLES = "num" "i" "j" "k" "value"'
   write(iunit,'(a,i8,a)')' ZONE  F=POINT, I= ',nrobs,' J=  1, K=1'
   do m=1,nrobs
      write(iunit,'(i5,tr1,3i4,f10.5)')m,obs(m)%i,obs(m)%j,obs(m)%k,obs(m)%d
   enddo
   close(iunit)
   call cpufinish(icpu)
end subroutine
end module
