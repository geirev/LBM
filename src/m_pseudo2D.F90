module m_pseudo2D
contains
subroutine pseudo2D(Amat,nx,ny,lde,rx,ry,dx,dy,n1,n2,theta,verbose,lmean)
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

   real r1,r2,c

   integer(kind=8) plan

   integer l,p,j,m,i
   real kappa2,lambda2,kappa,lambda
   real pi2,deltak,summ
   real a11tmp,a22tmp,a11,a22,a12,torad
  
   real, allocatable    :: fampl(:,:,:)
   real, allocatable    :: phi(:,:)
   real, allocatable    :: y(:,:)   ! Physical field
   complex, allocatable :: x(:,:)   ! Fourier amplitudes

   real, parameter :: pi=acos(-1.0)
   logical lm
   real e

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


   allocate(x(0:n1/2,0:n2-1))
   allocate(y(0:n1-1,0:n2-1))
   plan=0
#ifdef DOUBLE_PRECISION
   call dfftw_plan_dft_c2r_2d(plan,n1,n2,x,y,FFTW_ESTIMATE)
#else
   call sfftw_plan_dft_c2r_2d(plan,n1,n2,x,y,FFTW_ESTIMATE)
#endif
   if (plan == 0) error stop 'pseudo2D: FFTW could not create an inverse transform plan'

   allocate(fampl(2,0:n1/2,-n2/2:n2/2))
   allocate(phi(0:n1/2,-n2/2:n2/2))

   do j=1,lde
      ! Calculating the random wave phases
      call random_number(phi)
      phi=pi2*phi



      ! Calculating the wave amplitues
      do p=-n2/2,n2/2
      do l=0,n1/2
!         e=exp(-(kappa2*real(l)**2/r1**2+lambda2*real(p)**2/r2**2))
         e=exp(-( a11*kappa2*real(l)**2 + 2.0*a12*kappa*lambda*real(l)*real(p) + a22*lambda2*real(p)**2 ))
         fampl(1,l,p)=e*cos(phi(l,p))*sqrt(deltak)*c
         fampl(2,l,p)=e*sin(phi(l,p))*sqrt(deltak)*c
      enddo
      enddo
      if (.not.lm) fampl(1,0,0)=0.0
      fampl(2,0,0)=0.0

      do p=0,n2/2-1
         x(:,p)=cmplx(fampl(1,:,p),fampl(2,:,p))
      enddo

      do p=n2/2,n2-1
         x(:,p)=cmplx(fampl(1,:,-n2+p),fampl(2,:,-n2+p))
      enddo

#ifdef DOUBLE_PRECISION
      call dfftw_execute_dft_c2r(plan,x,y)
#else
      call sfftw_execute_dft_c2r(plan,x,y)
#endif
      do m=1,ny
      do i=1,nx
         Amat(i,m,j)=y(i-1,m-1)
      enddo
      enddo

   enddo

#ifdef DOUBLE_PRECISION
   call dfftw_destroy_plan(plan)
#else
   call sfftw_destroy_plan(plan)
#endif

   deallocate(fampl, phi, y, x)

end subroutine
end module
