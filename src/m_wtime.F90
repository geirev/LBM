module m_wtime
   use iso_fortran_env, only : int64, real64
#ifdef _CUDA
   use cudafor
#endif
   implicit none

   integer, parameter :: nrtimes = 34
   integer, parameter, private :: nmain_times = 30

   real(real64) :: walltime(nrtimes) = 0.0_real64

   integer(int64), private :: tstart = 0_int64
   integer(int64), private :: clock_max
   integer(int64), private :: clock_rate

contains

subroutine cpustart()
   use m_readinfile, only : ltiming
   implicit none

   if (.not.ltiming) return

   tstart = clock_ticks()
end subroutine cpustart


subroutine cpufinish(icpu)
   use m_readinfile, only : ltiming
   implicit none

   integer, intent(in) :: icpu
   integer(int64) :: tend
   integer(int64) :: elapsed

   if (.not.ltiming) return

   if (icpu < 1 .or. icpu > nrtimes) then
      print *, 'Error: Invalid timer index icpu = ', icpu
      error stop
   endif

   tend = clock_ticks()

   if (tend >= tstart) then
      elapsed = tend - tstart
   else
      elapsed = clock_max - tstart + tend + 1_int64
   endif

   walltime(icpu) = walltime(icpu) + &
                   real(elapsed, real64) / real(clock_rate, real64)

end subroutine cpufinish


subroutine cpuprint()
   use m_readinfile, only : ltiming
   implicit none

   integer :: i
   real(real64) :: total
   real(real64) :: total_ts

   character(len=24), parameter :: labels(nrtimes) = &
      [character(len=24) :: &
       'initialization',      & !  1
       'turbine forcing',     & !  2
       'turbulence forcing',  & !  3
       'equil',               & !  4
       'regularization',      & !  5
       'vreman',              & !  6
       'forcings_apply',      & !  7
       'buoyancy forcing',    & !  8
       'applyturbulence',     & !  9
       'solids',              & ! 10
       'boundarycond',        & ! 11
       'drift_macovars',      & ! 12
       'macrovars',           & ! 13
       'diag',                & ! 14
       'averaging and turb',  & ! 15
       'final stuff',         & ! 16
       'compute_f(neq)',      & ! 17
       'post coll',           & ! 18
       'compute turbulence',  & ! 19
       '---------',           & ! 20
       'turbine_distribute',  & ! 21
       'turbine_point_forc',  & ! 22
       'turbine aerodynamics',& ! 23
       'turbine_deposit',     & ! 24
       'MPI halo communication', & ! 25
       'Sponge tau',          & ! 26
       'Coriolis forcing',    & ! 27
       'buoyancy force',      & ! 28
       '---------',           & ! 29
       'tracer',              & ! 30
       'pseudo2DA',           & ! 31
       'pseudo2DB',           & ! 32
       'pseudo2DC (FFT)',     & ! 33
       'pseudo2DD (copy)']      ! 34

   if (.not.ltiming) return

   ! Subtimers 31–34 are already included in the parent timers.
   total = sum(walltime(1:nmain_times))

   total_ts = total - walltime(1)  &
                    - walltime(14) &
                    - walltime(16)

   do i = 1, nrtimes
      print '(i4,tr1,a24,a,f13.5)',i, labels(i), ' time = ', walltime(i)
   enddo

   print '(a24,a,f13.5)', 'Total accumulated', ' time = ', total
   print '(a24,a,f13.5)', 'Total TS routines',  ' time = ', total_ts

end subroutine cpuprint


! Unsynchronized host clock for nested CPU-only timing.
function wtime() result(seconds)
   implicit none
   real(real64) :: seconds
   integer(int64) :: ticks, rate

   call system_clock(ticks, rate)
   if (rate <= 0_int64) error stop 'System clock unavailable'
   seconds = real(ticks, real64) / real(rate, real64)
end function wtime


function clock_ticks() result(ticks)
   implicit none

   integer(int64) :: ticks

#ifdef _CUDA
   integer :: loc_istat

   loc_istat = cudaDeviceSynchronize()

   if (loc_istat /= cudaSuccess) then
      print *, 'CUDA synchronization error: ', loc_istat
      error stop
   endif
#endif

   call system_clock(ticks, clock_rate, clock_max)

   if (clock_rate <= 0_int64) then
      error stop 'System clock unavailable'
   endif

end function clock_ticks

end module m_wtime
