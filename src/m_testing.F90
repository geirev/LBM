module m_testing
contains
subroutine testing(it,f,feq)
   use iso_fortran_env, only : int64
   use mod_dimensions, only : nx,ny,nz
   use mod_D3Q27setup, only : nl
   use m_readinfile,   only : ltesting
#ifdef MPI
   use m_mpi_decomp_init, only : mpi_rank
#endif
   implicit none
   integer, intent(in)  :: it
   integer(int64), parameter :: ntot = int(nl,int64)*(nx+2)*(ny+2)*(nz+2)
   real,    intent(in)  :: f(nl,0:nx+1,0:ny+1,0:nz+1)
   real,    intent(out) :: feq(nl,0:nx+1,0:ny+1,0:nz+1)
#ifdef _CUDA
   attributes(device) :: f
   attributes(device) :: feq
#endif
   real(kind=4), allocatable :: f_h(:,:,:,:)
   logical ex
   integer iunit,i,j,k,l
   real(kind=8) fsum
   real fmax,eps,diff
   integer ir
   character(len=4) ctile
   character(len=6) cit
   character(len=3) ext
   character(len=10) prefix
   character(len=10)  directory
   character(len=100) fname

   if (.not. ltesting) return
   allocate(f_h(nl,0:nx+1,0:ny+1,0:nz+1))
! File names
   ir=0
#ifdef MPI
   ir=mpi_rank
#endif
   write(ctile,'(i4.4)') ir
   ext='.uf'
   write(cit,'(i6.6)')it-1

   eps = sqrt(tiny(1.0))

   directory='testing/'
   call system('mkdir -p '//trim(directory))
   prefix='testing'

   fname = trim(directory) // trim(prefix) // '_' // trim(ctile) // '_' // trim(cit) // trim(ext)
   inquire(file=trim(fname),exist=ex)
   if (ex) then
      open(newunit=iunit, file=trim(fname), form='unformatted', access='stream', status='old')
      read(iunit)f_h
      close(iunit)
      feq=f_h
#ifdef _CUDA
!$cuf kernel do(1) <<<*,*>>>
#endif
     fsum=0.0
     fmax=0.0
     do k=0,nz+1
     do j=0,ny+1
     do i=0,nx+1
     do l=1,nl
        diff=abs(f(l,i,j,k)-feq(l,i,j,k))
!        if (diff > 1.0E-5) then
!           print *,l,i,j,k,diff
!        endif
        fsum=fsum+real(diff,kind=8)
        fmax=max(diff,fmax)
     enddo
     enddo
     enddo
     enddo
     fsum=fsum/real(ntot,kind=8)
     print '(a,i4,a,g12.5,a,g12.5)','Total misfit ',ir,': Mean abs error=',fsum,' max error=',fmax
   else
      open(newunit=iunit, file=trim(fname), form='unformatted', access='stream', status='replace')
         print '(a,a)','Writing new:',trim(fname)
         f_h=f
         write(iunit)f_h
      close(iunit)
   endif

   deallocate(f_h)

end subroutine
end module

