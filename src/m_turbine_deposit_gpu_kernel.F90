module m_turbine_deposit_gpu_kernel
contains
#ifdef _CUDA
attributes(global) &
#endif
subroutine turbine_deposit_gpu_kernel( F_turb, xg, yg, zg, Fvec, np, nx, ny, nz, nyg, j_start, j_end, krad, sigma2)
  implicit none
#ifdef _CUDA
  ! Dynamic shared memory is sized by the launching wrapper.
#endif
  integer, value :: np, nx, ny, nz, nyg, j_start, j_end, krad
  real,    value :: sigma2

#ifdef _CUDA
  real, device :: F_turb(3,0:nx+1,0:ny+1,0:nz+1)
  real, device :: xg(np), yg(np), zg(np)
  real, device :: Fvec(3,np)
#else
  real :: F_turb(3,0:nx+1,0:ny+1,0:nz+1)
  real :: xg(np), yg(np), zg(np)
  real :: Fvec(3,np)
#endif

  integer :: p, tid, idx, stride
  integer :: i0, j0, k0
  integer :: ii1, ii2, jj1g, jj2g, kk1, kk2
  integer :: ni, nj, nk, nweights
  integer :: ii, jj, kk, dj, di, dk
  integer :: jj_local, jj1l, jj2l, nj_local, nTot_local
  real    :: xgp, ygp, zgp
  real    :: fp1, fp2, fp3
  real    :: d, w, inv2sigma2
  real    :: sx, sy, sz, sumW, invSumW
  real    :: old
#ifdef _CUDA
  real, shared :: weights(*)
  real, shared :: normalisation

  p   = blockIdx%x
  tid = threadIdx%x
  if (p < 1 .or. p > np) return


  fp1 = Fvec(1,p); fp2 = Fvec(2,p); fp3 = Fvec(3,p)
  if (fp1 == 0.0 .and. fp2 == 0.0 .and. fp3 == 0.0) return

  xgp = xg(p); ygp = yg(p); zgp = zg(p)

  i0 = int(floor(xgp))
  j0 = int(floor(ygp))
  k0 = int(floor(zgp))

  ii1  = max(1,   i0 - krad);  ii2  = min(nx,  i0 + krad)
  jj1g = max(1,   j0 - krad);  jj2g = min(nyg, j0 + krad)
  kk1  = max(1,   k0 - krad);  kk2  = min(nz,  k0 + krad)

  ! Block-uniform rejection before any shared-memory synchronisation.
  jj1l = max(jj1g, j_start)
  jj2l = min(jj2g, j_end, j_start + ny - 1)
  if (ii2 < ii1 .or. jj2l < jj1l .or. kk2 < kk1) return

  ni = ii2 - ii1 + 1
  nj = jj2g - jj1g + 1
  nk = kk2 - kk1 + 1
  ! Store the three global 1-D stencils consecutively in shared memory.
  nweights = ni + nj + nk
  inv2sigma2 = 1.0/(2.0*sigma2)
  stride = blockDim%x
  do idx = tid, nweights, stride
     if (idx <= ni) then
        d = real(ii1 + idx - 1) - xgp
     else if (idx <= ni + nj) then
        d = real(jj1g + idx - ni - 1) - ygp
     else
        d = real(kk1 + idx - ni - nj - 1) - zgp
     end if
     weights(idx) = exp(-d*d*inv2sigma2)
  end do
  call syncthreads()

  ! Short 1-D sums: no block-wide tree reduction is needed.
  if (tid == 1) then
     sx = 0.0; sy = 0.0; sz = 0.0
     do idx = 1, ni
        sx = sx + weights(idx)
     end do
     do idx = ni+1, ni+nj
        sy = sy + weights(idx)
     end do
     do idx = ni+nj+1, nweights
        sz = sz + weights(idx)
     end do
     normalisation = sx*sy*sz
  end if
  call syncthreads()
  sumW = normalisation
  if (sumW < 1.0e-6) return
  invSumW = 1.0/sumW

  ! Pass 2: deposit only the local part of the globally normalised stencil.
  nj_local = jj2l - jj1l + 1
  nTot_local = ni*nj_local*nk
  idx = tid - 1
  do while (idx < nTot_local)
     di = mod(idx, ni)
     dj = mod(idx/ni, nj_local)
     dk = idx/(ni*nj_local)
     ii = ii1 + di
     jj = jj1l + dj
     kk = kk1 + dk
     jj_local = jj - j_start + 1

     w = weights(di+1)*weights(ni+jj-jj1g+1)*weights(ni+nj+dk+1)
     ! Preserve the original negligible-tail cutoff (arg > 80).
     if (w < 1.8048514e-35) w = 0.0
     w = w*invSumW

     old = atomicAdd(F_turb(1,ii,jj_local,kk), w * fp1)
     old = atomicAdd(F_turb(2,ii,jj_local,kk), w * fp2)
     old = atomicAdd(F_turb(3,ii,jj_local,kk), w * fp3)
     idx = idx + stride
  end do
#endif

end subroutine
end module

