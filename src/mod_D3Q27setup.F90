module mod_D3Q27setup
#ifdef _CUDA
   use cudafor
#endif
   implicit none

#ifdef D3Q19
   integer, parameter :: nl = 19             ! number of components of D3Q19
#else
   integer, parameter :: nl = 27             ! number of components of D3Q27
#endif


   real, parameter :: cs2=1.0/3.0
   real, parameter :: cs4=1.0/9.0
   real, parameter :: cs6=1.0/27.0

#ifdef D2Q9
! D2Q9 weights: [rest, 4 faces, 4 diagonals]
   integer, parameter :: cxs_h(1:nl)     = [0, 1,-1, 0, 0, 1,-1, 1,-1]
   integer, parameter :: cys_h(1:nl)     = [0, 0, 0, 1,-1, 1, 1,-1,-1]
   integer, parameter :: bounce_h(1:nl)  = [1, 3, 2, 5, 4, 9, 8, 7, 6]
   real,    parameter :: weights_h(1:nl) = [4.0/9.0, &
                                            1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, &
                                            1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0]
#elif defined(D3Q19)
! D3Q19 weights: [rest, 6 faces, 12 edges]
   integer, parameter :: cxs_h(1:nl)     = [0, 1,-1, 0, 0, 0, 0, 1,-1, 1,-1,-1, 1, 0, 0,-1, 1, 0, 0]
   integer, parameter :: cys_h(1:nl)     = [0, 0, 0, 1,-1, 0, 0, 1,-1,-1, 1, 0, 0, 1,-1, 0, 0,-1, 1]
   integer, parameter :: czs_h(1:nl)     = [0, 0, 0, 0, 0,-1, 1, 0, 0, 0, 0,-1, 1, 1,-1, 1,-1, 1,-1]
   integer, parameter :: bounce_h(1:nl)  = [1, 3, 2, 5, 4, 7, 6, 9, 8,11,10,13,12,15,14,17,16,19,18]
   real,    parameter :: weights_h(1:nl) = [1.0/3.0, &
                                            1.0/18.0, 1.0/18.0, 1.0/18.0, 1.0/18.0, 1.0/18.0, 1.0/18.0, &
                                            1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, &
                                            1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0 ]

#else
! Define velocity vectors
!                                           1  2  3  4  5  6  7  8  9  0  1  2  3  4  5  6  7  8  9  0  1  2  3  4  5  6  7
   integer, parameter :: cxs_h(1:nl)     = [0, 1,-1, 0, 0, 0, 0, 1,-1, 1,-1,-1, 1, 0, 0,-1, 1, 0, 0,-1, 1,-1, 1, 1,-1,-1, 1]
   integer, parameter :: cys_h(1:nl)     = [0, 0, 0, 1,-1, 0, 0, 1,-1,-1, 1, 0, 0, 1,-1, 0, 0,-1, 1, 1,-1,-1, 1, 1,-1, 1,-1]
   integer, parameter :: czs_h(1:nl)     = [0, 0, 0, 0, 0,-1, 1, 0, 0, 0, 0,-1, 1, 1,-1, 1,-1, 1,-1, 1,-1,-1, 1,-1, 1,-1, 1]
   integer, parameter :: bounce_h(1:nl)  = [1, 3, 2, 5, 4, 7, 6, 9, 8,11,10,13,12,15,14,17,16,19,18,21,20,23,22,25,24,27,26]
   real,    parameter :: weights_h(1:nl) = [8.0/27.0, &
                                            2.0/27.0, 2.0/27.0, 2.0/27.0, 2.0/27.0, 2.0/27.0, 2.0/27.0, &
                                            1.0/54.0, 1.0/54.0, 1.0/54.0, 1.0/54.0, 1.0/54.0, 1.0/54.0, &
                                            1.0/54.0, 1.0/54.0, 1.0/54.0, 1.0/54.0, 1.0/54.0, 1.0/54.0, &
                                            1.0/216.0, 1.0/216.0, 1.0/216.0, 1.0/216.0, 1.0/216.0, 1.0/216.0, 1.0/216.0, 1.0/216.0]
#endif


   integer, allocatable :: cxs(:)
   integer, allocatable :: cys(:)
   integer, allocatable :: czs(:)
   integer, allocatable :: bounce(:)
   real,  dimension(:)      , allocatable :: weights
   real,  dimension(:,:,:)  , allocatable :: H2
   real,  dimension(:,:,:,:), allocatable :: H3
   real :: H2compact(6,nl)
   real :: H3compact(7,nl)
#ifdef _CUDA
   attributes(device) :: cxs
   attributes(device) :: cys
   attributes(device) :: czs
   attributes(device) :: bounce
   attributes(device) :: weights
   attributes(device) :: H2
   attributes(device) :: H3
   attributes(device) :: H2compact
   attributes(device) :: H3compact
#endif

contains

subroutine hermite_polynomials()
!   use mod_dimensions
!   use mod_D3Q27setup
#ifdef _CUDA
   use cudafor
#endif
   implicit none
   integer :: l, p, q, r
   real :: c_h(3,nl)
   real :: delta_h(3,3)

   real, allocatable :: c(:,:)
   real, allocatable :: delta(:,:)
#ifdef _CUDA
   attributes(device) :: c
   attributes(device) :: delta
#endif


   allocate(cxs(nl))
   allocate(cys(nl))
   allocate(czs(nl))
   allocate(bounce(nl))
   allocate(weights(1:nl))

    cxs=cxs_h
    cys=cys_h
    czs=czs_h
    bounce=bounce_h
    weights=weights_h


! Build lattice velocity matrix
   allocate(c(3,nl))
   c_h(1,:) = real(cxs_h(:))
   c_h(2,:) = real(cys_h(:))
   c_h(3,:) = real(czs_h(:))
#ifdef _CUDA
   ! ierr = cudaMemcpy(c, c_h, 3*nl*sz, cudaMemcpyHostToDevice)
#endif
   c=c_h

! Kronecker delta
   allocate(delta(3,3))
   delta_h = 0.0
   delta_h(1,1) = 1.0
   delta_h(2,2) = 1.0
   delta_h(3,3) = 1.0
   delta=delta_h

   allocate(H2(3,3,1:nl))
   allocate(H3(3,3,3,1:nl))
! Compute second-order Hermite polynomials
#ifdef _CUDA
!$cuf kernel do(1) <<<*,*>>>
#endif
   do l = 1, nl
      do p = 1, 3
         do q = 1, 3
            H2(p,q,l) = c(p,l)*c(q,l) - cs2 * delta(p,q)
         enddo
      enddo
      H2compact(1,l) = H2(1,1,l)
      H2compact(2,l) = H2(2,2,l)
      H2compact(3,l) = H2(3,3,l)
      H2compact(4,l) = H2(1,2,l)
      H2compact(5,l) = H2(1,3,l)
      H2compact(6,l) = H2(2,3,l)
   enddo

   ! Compute third-order Hermite polynomials
#ifdef _CUDA
!$cuf kernel do(1) <<<*,*>>>
#endif
   do l = 1, nl
      do p = 1, 3
         do q = 1, 3
            do r = 1, 3
               H3(p,q,r,l) = c(p,l)*c(q,l)*c(r,l) - cs2 * ( &
                               c(p,l)*delta(q,r) + &
                               c(q,l)*delta(p,r) + &
                               c(r,l)*delta(p,q))
            enddo
         enddo
      enddo
      H3compact(1,l) = 3.0*H3(1,1,2,l)
      H3compact(2,l) = 3.0*H3(1,1,3,l)
      H3compact(3,l) = 3.0*H3(1,2,2,l)
      H3compact(4,l) = 3.0*H3(1,3,3,l)
      H3compact(5,l) = 3.0*H3(2,2,3,l)
      H3compact(6,l) = 3.0*H3(2,3,3,l)
      H3compact(7,l) = 6.0*H3(1,2,3,l)
   enddo


#ifndef _CUDA
!   open(10,file='H2n.dat')
!       do l=1,nl
!          write(10,'(i3,a,9f10.5)')l,':',H2(:,:,l)
!       enddo
!   close(10)
!
!
!   open(10,file='H3n.dat')
!      do l=1,nl
!         write(10,'(i3,a,27g12.5)')l,':',H3(:,:,:,l)
!      enddo
!   close(10)
#endif


end subroutine

end module
