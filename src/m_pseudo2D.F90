module m_pseudo2D
   use mod_fftw3
   implicit none
   private
   public :: pseudo2D, pseudo2D_finalize

   type :: fft_workspace
      integer(kind=8) :: plan=0
      integer :: cached_n1=0, cached_n2=0
      real, allocatable :: ampl(:,:), phi(:,:), y(:,:)
      real, allocatable :: phases(:,:,:)
      complex, allocatable :: x(:,:)
   end type
   type(fft_workspace), save :: work(0:3)
   public :: pseudo2D_prepare, pseudo2D_prepare_phases, pseudo2D_prepare_fast
contains

! Generate complete phase blocks on the calling thread, in component order.
! Preserve the original random_number array shape, including both Nyquist rows.
subroutine pseudo2D_prepare_phases(nx,ny,lde,slot)
   use m_wtime, only: wtime, cpuadd
   use m_readinfile, only: ltiming
   integer, intent(in) :: nx,ny,lde,slot
   integer, parameter :: icpu = 40
   integer :: j,n1,n2
   real(kind(1.0D+00)) :: tlocal
   if (slot < 1 .or. slot > 3 .or. lde < 1) error stop 'pseudo2D: invalid phase block'
   call pseudo2D_prepare(nx,ny,slot)
   associate(w=>work(slot))
   n1=w%cached_n1
   n2=w%cached_n2
   if (allocated(w%phases)) then
      if (size(w%phases,3) /= lde) deallocate(w%phases)
   endif
   if (.not.allocated(w%phases)) allocate(w%phases(0:n1/2,-n2/2:n2/2,lde))
   if (ltiming) tlocal=wtime()
   do j=1,lde
      call random_number(w%phases(:,:,j))
   enddo
   if (ltiming) call cpuadd(icpu,wtime()-tlocal)
   end associate
end subroutine pseudo2D_prepare_phases

! Prepare a workspace without retaining a full phase block.
subroutine pseudo2D_prepare_fast(nx,ny,slot)
   integer, intent(in) :: nx,ny,slot
   call pseudo2D_prepare(nx,ny,slot)
   if (allocated(work(slot)%phases)) deallocate(work(slot)%phases)
end subroutine

! Call preparation and finalization only outside parallel regions.
subroutine release_workspace(w)
   type(fft_workspace), intent(inout) :: w
   if (w%plan /= 0) then
#ifdef DOUBLE_PRECISION
      call dfftw_destroy_plan(w%plan)
#else
      call sfftw_destroy_plan(w%plan)
#endif
      w%plan=0
   endif
   if (allocated(w%x)) deallocate(w%x,w%y,w%phi,w%ampl)
   if (allocated(w%phases)) deallocate(w%phases)
   w%cached_n1=0
   w%cached_n2=0
end subroutine

subroutine pseudo2D_finalize()
   integer :: slot
   do slot=0,3
      call release_workspace(work(slot))
   enddo
end subroutine

subroutine pseudo2D_prepare(nx,ny,slot)
   integer, intent(in) :: nx,ny,slot
   integer :: n1,n2
   if (slot < 0 .or. slot > 3) error stop 'pseudo2D: invalid workspace slot'
   if (min(nx,ny)<1) error stop 'pseudo2D: invalid FFT dimensions'
   n1=nx+mod(nx,2)
   n2=ny+mod(ny,2)
   associate(w=>work(slot))
   if (w%plan == 0 .or. n1 /= w%cached_n1 .or. n2 /= w%cached_n2) then
      call release_workspace(w)
      allocate(w%x(0:n1/2,0:n2-1),w%y(0:n1-1,0:n2-1))
      allocate(w%phi(0:n1/2,-n2/2:n2/2),w%ampl(0:n1/2,0:n2-1))
#ifdef DOUBLE_PRECISION
      call dfftw_plan_dft_c2r_2d(w%plan,n1,n2,w%x,w%y,FFTW_ESTIMATE)
#else
      call sfftw_plan_dft_c2r_2d(w%plan,n1,n2,w%x,w%y,FFTW_MEASURE)
#endif
      if (w%plan == 0) error stop 'pseudo2D: FFTW plan failed'
      w%cached_n1=n1
      w%cached_n2=n2
   endif
   end associate
end subroutine

recursive subroutine pseudo2D(Amat,nx,ny,lde,rx,ry,dx,dy,n1,n2,theta,verbose,lmean,workspace)
! This routine calculates the pseudo random filds using
! the procedure outlined in Evensen (1994,2009).
! But with analytic solution for r1 and r2 (Evensen, 2020).

! n1 should visely be selected as n1=nx*rx/dx unless periodic fields
! For periodic fields n1=nx. If rx=n*dx and n > 0.1*nx there is a risk for negative
! long range correlations.  Likewise for n2.

! Setting lmean=.false. generates random fields with mean approx equal zero for each realization
! by setting the first fourier amplitude equal to zero.

   use, intrinsic :: iso_fortran_env, only : output_unit
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_fftw3
   use m_wtime, only : wtime, cpuadd
   use m_readinfile, only : ltiming
   implicit none
   logical, intent(in) :: verbose
   integer, intent(in) :: nx,ny           ! horizontal dimensions
   integer, intent(in) :: lde             ! number of fields stored at the time
   real, intent(out)   :: Amat(nx,ny,lde) ! generated random fields
   real, intent(in)    :: rx,ry           ! Horizontal decorrelation lengths (rx in dir theta)
   real, intent(in)    :: dx,dy           ! grid spacing
   real, intent(in)    :: theta           ! rotation angle in deg (theta=0 is east, rotation anticlocwise)
   integer, intent(inout) :: n1,n2           ! horizontal dimensions in fft grid (even numbers)
   logical, intent(in), optional :: lmean ! random mean

   integer, optional, intent(in) :: workspace
   integer, parameter :: icpu_fft=38, icpu_copy=39, icpu_phase=40, icpu_spectrum=41
   integer :: slot, itimer
   real(kind(1.0D+00)) :: local_times(icpu_fft:icpu_spectrum)
   real r1,r2,c


   integer l,p,j,m,i,q
   real kappa2,lambda2,kappa,lambda
   real pi2,deltak,summ
   real a11tmp,a22tmp,a11,a22,a12,torad
  
   real, parameter :: pi=acos(-1.0)
   logical lm, precomputed
   real angle, dkroot
   real(kind(1.0D+00)) :: tlocal

   if (verbose) then
      print *,'pseudo2D: nx,ny,n1,n2,lde = ',nx,ny,n1,n2,lde
      print *,'pseudo2D: rx,ry,dx,dy,theta = ',rx,ry,dx,dy,theta
      flush(output_unit)
   endif

   if (min(nx,ny,n1,n2) < 1) error stop 'pseudo2D: nonpositive grid dimension'
   if (.not. all(ieee_is_finite([rx,ry,dx,dy,theta]))) &
      error stop 'pseudo2D: nonfinite correlation length, grid spacing, or angle'

   if (lde < 1)    stop 'pseudo2D: error lde < 1'
   if (rx <= 0.0)  stop 'pseudo2D: error, rx <= 0.0'
   if (ry <= 0.0)  stop 'pseudo2D: error, ry <= 0.0'
   if (dx <= 0.0)  stop 'pseudo2D: error, dx <= 0.0'
   if (dy <= 0.0)  stop 'pseudo2D: error, dy <= 0.0'
   if (n1 < nx)    stop 'pseudo2D: n1 < nx'
   if (n2 < ny)    stop 'pseudo2D: n2 < ny'

   if (mod(n1,2) /= 0) n1=2*int(real(n1+1)/2.0) ! make n1 even
   if (mod(n2,2) /= 0) n2=2*int(real(n2+1)/2.0) ! make n2 even

   if (present(lmean)) then
      lm=lmean    ! optional override or confirm default
   else
      lm=.true.   ! default is true
   endif

   pi2=2.0*pi
   deltak=pi2**2/((real(n1)*real(n2))*dx*dy)
   kappa=pi2/(real(n1)*dx)
   kappa2=kappa**2
   lambda=pi2/(real(n2)*dy)
   lambda2=lambda**2

! computing the coefficients r1, r2, and c
   r1 = sqrt(8.0) / rx
   r2 = sqrt(8.0) / ry

   if (min(r1**2,r2**2) <= tiny(1.0)) &
      error stop 'pseudo2D: degenerate inverse correlation scale'

   summ=0.0
   do p=-n2/2+1,n2/2
   do l=-n1/2+1,n1/2
      if (.not.lm .and. l == 0 .and. p == 0) cycle
      summ=summ+exp(-2.0*(kappa2*real(l)**2/r1**2 + lambda2*real(p)**2/r2**2))
   enddo
   enddo

   if (.not. ieee_is_finite(summ) .or. .not. ieee_is_finite(deltak)) &
      error stop 'pseudo2D: nonfinite spectral normalization'
   if (deltak*summ <= tiny(1.0)) error stop 'pseudo2D: zero spectral normalization'

   c=sqrt(1.0/(deltak*summ))

   if (verbose) then
      print *,'pseudo2D: r1=  ',r1
      print *,'pseudo2D: r2=  ',r2
      print *,'pseudo2D:  c=  ',c
   end if

! Rotation to angle theta
   a11tmp=1.0/r1**2
   a22tmp=1.0/r2**2
   torad=-pi/180.0
   a11=a11tmp*cos(theta*torad)**2 + a22tmp*sin(theta*torad)**2
   a22=a11tmp*sin(theta*torad)**2 + a22tmp*cos(theta*torad)**2
   a12=(a22tmp-a11tmp)*cos(theta*torad)*sin(theta*torad)


   slot=0
   if (present(workspace)) slot=workspace
   if (slot < 0 .or. slot > 3) error stop 'pseudo2D: invalid workspace slot'
   if (slot == 0) then
      call pseudo2D_prepare(n1,n2,slot)
   else
      if (work(slot)%plan == 0 .or. work(slot)%cached_n1 /= n1 .or. &
          work(slot)%cached_n2 /= n2) error stop 'pseudo2D: prepare workspace before parallel region'
   endif
   precomputed=allocated(work(slot)%phases)
   if (precomputed) then
      if (size(work(slot)%phases,3) /= lde) error stop 'pseudo2D: phase block size mismatch'
   endif
   local_times=0.0d0
   associate(plan=>work(slot)%plan,x=>work(slot)%x,y=>work(slot)%y, &
             phi=>work(slot)%phi,ampl=>work(slot)%ampl)

   ! Precompute the spectrum in FFT ordering, including the negative Nyquist row.
   dkroot=sqrt(deltak)
   do p=0,n2-1
      q=p
      if (p >= n2/2) q=p-n2
      do l=0,n1/2
         ampl(l,p)=exp(-(a11*kappa2*real(l)**2 &
                    +2.0*a12*kappa*lambda*real(l)*real(q) &
                    +a22*lambda2*real(q)**2))*dkroot*c
      enddo
   enddo

   do j=1,lde
      if (precomputed) then
         if (ltiming) tlocal=wtime()
         phi=work(slot)%phases(:,:,j)
         if (ltiming) local_times(icpu_spectrum)=local_times(icpu_spectrum)+wtime()-tlocal
      else
         if (ltiming) tlocal=wtime()
!$omp critical(pseudo2d_rng)
         call random_number(phi)
!$omp end critical(pseudo2d_rng)
         if (ltiming) local_times(icpu_phase)=local_times(icpu_phase)+wtime()-tlocal
      endif
      if (ltiming) tlocal=wtime()

      ! Construct the complex FFT input directly from the random phases.
      do p=0,n2-1
         q=p
         if (p >= n2/2) q=p-n2
         do l=0,n1/2
            angle=pi2*phi(l,q)
            x(l,p)=cmplx(ampl(l,p)*cos(angle), &
                         ampl(l,p)*sin(angle),kind=kind(x))
         enddo
      enddo
      if (.not.lm) x(0,0)=cmplx(0.0,0.0,kind=kind(x))
      x(0,0)=cmplx(real(x(0,0)),0.0,kind=kind(x))
      if (ltiming) then
         local_times(icpu_spectrum)=local_times(icpu_spectrum)+wtime()-tlocal
         tlocal=wtime()
      endif

#ifdef DOUBLE_PRECISION
      call dfftw_execute_dft_c2r(plan,x,y)
#else
      call sfftw_execute_dft_c2r(plan,x,y)
#endif
      if (ltiming) then
         local_times(icpu_fft)=local_times(icpu_fft)+wtime()-tlocal
         tlocal=wtime()
      endif
      do m=1,ny
      do i=1,nx
         Amat(i,m,j)=y(i-1,m-1)
      enddo
      enddo
      if (ltiming) local_times(icpu_copy)=local_times(icpu_copy)+wtime()-tlocal

   enddo

   end associate
   if (ltiming) then
      do itimer=icpu_fft,icpu_spectrum
         call cpuadd(itimer,local_times(itimer))
      enddo
   endif
end subroutine pseudo2D
end module m_pseudo2D
