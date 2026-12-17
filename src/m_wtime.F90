module m_wtime
   use iso_fortran_env, only : int64, real64
#ifdef _CUDA
   use cudafor
#endif
   implicit none
   private
   public :: real64, cpustart, cpufinish, cpuadd, cpureset, cpusnapshot, cpuprint, wtime, timing_now
   integer, parameter :: nrtimes=45, nmain_times=37
   real(real64) :: walltime(nrtimes)=0, ts_times(nrtimes)=0, tstart(nrtimes)=0
   logical :: active(nrtimes)=.false., synchronized(nrtimes)=.true.
contains
subroutine cpustart(icpu,sync)
   use m_readinfile, only : ltiming
   integer, intent(in) :: icpu
   logical, optional, intent(in) :: sync
   if (.not.ltiming) return
   call check_id(icpu)
   if (active(icpu)) error stop 'Timer already active'
   synchronized(icpu)=.true.
   if (present(sync)) synchronized(icpu)=sync
   if (synchronized(icpu)) call synchronize_gpu()
   tstart(icpu)=wtime()
   active(icpu)=.true.
end subroutine
subroutine cpufinish(icpu)
   use m_readinfile, only : ltiming
   integer, intent(in) :: icpu
   if (.not.ltiming) return
   call check_id(icpu)
   if (.not.active(icpu)) error stop 'Timer not active'
   if (synchronized(icpu)) call synchronize_gpu()
   call cpuadd(icpu,wtime()-tstart(icpu))
   active(icpu)=.false.
end subroutine
subroutine check_id(icpu)
   integer, intent(in) :: icpu
   if (icpu<1.or.icpu>nrtimes) error stop 'Invalid timer ID'
end subroutine
subroutine cpuadd(icpu,elapsed)
   use m_readinfile, only : ltiming
   integer, intent(in) :: icpu
   real(real64), intent(in) :: elapsed
   if (.not.ltiming) return
   call check_id(icpu)
!$omp atomic update
   walltime(icpu)=walltime(icpu)+elapsed
end subroutine
subroutine cpureset()
   if (any(active)) error stop 'Active timer at reset'
   walltime=0
   ts_times=0
end subroutine
subroutine cpusnapshot()
   if (any(active)) error stop 'Active timer at snapshot'
   ts_times=walltime
end subroutine
subroutine synchronize_gpu()
#ifdef _CUDA
   integer :: ierr
   ierr=cudaDeviceSynchronize()
   if (ierr/=cudaSuccess) error stop 'CUDA timing synchronization failed'
#endif
end subroutine
function wtime() result(seconds)
   real(real64) :: seconds
   integer(int64) :: ticks,rate
   call system_clock(ticks,rate)
   if (rate<=0) error stop 'System clock unavailable'
   seconds=real(ticks,real64)/real(rate,real64)
end function
function timing_now() result(seconds)
   use m_readinfile, only : ltiming
   real(real64) :: seconds
   if (ltiming) call synchronize_gpu()
   seconds=wtime()
end function
subroutine cpuprint(init,ts,final,total)
   use m_readinfile, only : ltiming
#ifdef MPI
   use mpi
#endif
   real(real64), intent(in) :: init,ts,final,total
   real(real64) :: vals(nrtimes), avg(nrtimes), mx(nrtimes), accounted, residual
   integer :: i,rank,nprocs,ierr
   character(len=36), parameter :: labels(nrtimes)=[character(len=36) :: &
      'Postcollision and forcing', &
      'Drift and macrovariables', &
      'Inflow turbulence update', &
      'Population boundary conditions', &
      'Tracer corrector', &
      'Buoyancy forcing', &
      'Tracer predictor', &
      'Averaging and statistics', &
      'MPI halo exchange', &
      'Field diagnostics', &
      'Forcing initialization', &
      'Restart output', &
      'Scalar boundary conditions', &
      'Turbine aerodynamics', &
      'Inflow turbulence forcing', &
      'Wall-model forcing', &
      'Turbine deposition', &
      'Turbine point kinematics', &
      'Turbine controller', &
      'Turbine distribution', &
      'Turbine MPI communication', &
      'Turbine controller feedback', &
      'Turbine diagnostics', &
      'Heat-flux boundary conditions', &
      'Solid bounce-back', &
      'Coriolis forcing', &
      'Sponge tau', &
      'Predicted measurements', &
      'Velocity-field output', &
      'Boundary mass monitoring', &
      'Standalone drift', &
      'Standalone macrovariables', &
      'Standalone forcing application', &
      'Regularization', &
      'Equilibrium', &
      'Compute f', &
      'Compute fneq', &
      'Turbulence FFT', &
      'Turbulence output copy', &
      'Turbulence random phases', &
      'Turbulence spectrum assembly', &
      'Initialization elapsed', &
      'Time-stepping elapsed', &
      'Finalization elapsed', &
      'Total simulation elapsed']
   if (.not.ltiming) return
   vals=ts_times
   vals(42:45)=[init,ts,final,total]
   rank=0
   nprocs=1
   avg=vals
   mx=vals
#ifdef MPI
   call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
   call MPI_Comm_size(MPI_COMM_WORLD,nprocs,ierr)
   call MPI_Reduce(vals,avg,nrtimes,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
   call MPI_Reduce(vals,mx,nrtimes,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
#endif
   if (rank/=0) return
   avg=avg/real(nprocs,real64)
   print '(a)', 'Timing: time-stepping routines only (seconds); rank 0 / mean / max'
   do i=1,nrtimes
      if (i==38) print '(a)', 'Overlapping turbulence subtimers (excluded from totals)'
      if (i==42) print '(a)', 'Inclusive phase elapsed times'
      if (mx(i)==0 .and. i<42) cycle
      print '(i4,1x,a36,3f14.5)',i,labels(i),vals(i),avg(i),mx(i)
   enddo
   accounted=sum(vals(1:nmain_times))
   residual=ts-accounted
   print '(a,f14.5)', 'Accounted TS time (rank 0): ',accounted
   print '(a,f14.5)', 'Unaccounted TS time (rank 0): ',residual
   print '(a,f14.5)', 'Finalization routine time (rank 0): ',sum(walltime(1:nmain_times)-ts_times(1:nmain_times))
end subroutine
end module m_wtime
