module m_turbine_deposit
contains
!--------------------------------------------------------------
!    Deposit global point forces Fvec_global onto the
!    tile-local forcing field F_turb using a Gaussian stencil.
!--------------------------------------------------------------
subroutine turbine_deposit(F_turb, points_global, Fvec_global, np)
   use mod_turbines, only : point_t
   use m_readinfile, only : epsilon
   use mod_dimensions, only : nx, ny, nz, nyg
#ifdef MPI
   use m_mpi_decomp_init, only : j_start, j_end, mpi_rank
#endif
   implicit none
   real,          intent(inout) :: F_turb(3,0:nx+1,0:ny+1,0:nz+1)
   integer,       intent(in)    :: np
   type(point_t), intent(in)    :: points_global(np)
   real,          intent(in)    :: Fvec_global(3, np)

   integer :: p, i0, j0, k0
   integer :: ii, jj, kk
   integer :: ii1, ii2, jj1g, jj2g, kk1, kk2
   integer :: jj_local, jj1l, jj2l
   real    :: dx, dy, dz, weight, sumW, invSumW, inv2sigma2
   real, allocatable :: wx(:), wy(:), wz(:)
   real    :: sx, sy, sz, sigma2
   real    :: sigma
   real    :: xg, yg, zg
   real    :: Fp(3)
   integer :: krad

   sigma   = epsilon / sqrt(2.0)
   ! Match CUDA: full 3-sigma support, not an 11-cell hard cap.
   krad    = ceiling(3.0*sigma)
   sigma2  = sigma*sigma
   allocate(wx(min(nx,2*krad+1)),wy(min(nyg,2*krad+1)),wz(min(nz,2*krad+1)))

   inv2sigma2 = 1.0/(2.0*sigma2)

   do p = 1, np
      xg = points_global(p)%xg
      yg = points_global(p)%yg
      zg = points_global(p)%zg

      Fp(:) = Fvec_global(:,p)
      if (Fp(1) == 0.0 .and. Fp(2) == 0.0 .and. Fp(3) == 0.0) cycle

      i0 = floor(xg)
      j0 = floor(yg)
      k0 = floor(zg)

      ii1  = max(1,   i0 - krad)
      ii2  = min(nx,  i0 + krad)
      jj1g = max(1,   j0 - krad)
      jj2g = min(nyg, j0 + krad)
      kk1  = max(1,   k0 - krad)
      kk2  = min(nz,  k0 + krad)

      ! Restrict deposition to the local interior, but normalise globally.
#ifdef MPI
      jj1l = max(jj1g, j_start)
      jj2l = min(jj2g, j_end, j_start + ny - 1)
#else
      jj1l = jj1g
      jj2l = min(jj2g, ny)
#endif
      if (ii2 < ii1 .or. jj2l < jj1l .or. kk2 < kk1) cycle

      sx = 0.0; sy = 0.0; sz = 0.0
      do ii = ii1, ii2
         dx = real(ii) - xg
         wx(ii-ii1+1) = exp(-dx*dx*inv2sigma2)
         sx = sx + wx(ii-ii1+1)
      end do
      do jj = jj1g, jj2g
         dy = real(jj) - yg
         wy(jj-jj1g+1) = exp(-dy*dy*inv2sigma2)
         sy = sy + wy(jj-jj1g+1)
      end do
      do kk = kk1, kk2
         dz = real(kk) - zg
         wz(kk-kk1+1) = exp(-dz*dz*inv2sigma2)
         sz = sz + wz(kk-kk1+1)
      end do
      sumW = sx*sy*sz
      if (sumW < 1.0e-6) cycle
      invSumW = 1.0/sumW

      do kk = kk1, kk2
         do jj = jj1l, jj2l
#ifdef MPI
            jj_local = jj - j_start + 1
#else
            jj_local = jj
#endif

            do ii = ii1, ii2
               weight = wx(ii-ii1+1)*wy(jj-jj1g+1)*wz(kk-kk1+1)
               ! Match the CUDA kernel's negligible-tail cutoff.
               if (weight < 1.8048514e-35) weight = 0.0
               weight = weight*invSumW

               F_turb(1,ii,jj_local,kk) = F_turb(1,ii,jj_local,kk) + weight*Fp(1)
               F_turb(2,ii,jj_local,kk) = F_turb(2,ii,jj_local,kk) + weight*Fp(2)
               F_turb(3,ii,jj_local,kk) = F_turb(3,ii,jj_local,kk) + weight*Fp(3)
            end do
         end do
      end do
   end do
end subroutine turbine_deposit

end module m_turbine_deposit
