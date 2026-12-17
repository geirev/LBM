program LatticeBoltzmann
#ifdef _CUDA
   use cudafor
#endif
   use m_mechanical_ablvisc
   use m_abl_initialize
   use m_advection_predictor
   use m_atmospheric_grid
   use m_advection_corrector
   use m_heatflux
   use m_buoyancy_forcing
   use m_coriolis_forcing
   use m_airfoil
   use m_testing
   use m_postcoll
   use m_printdefines
   use m_averaging_full
   use m_fillghosts
   use m_boundary_mass_monitor
   use m_boundarycond
   use m_boundarycond_tracer
   use m_boundarycond_pottemp
   use m_compute_f
   use m_compute_fneq
   use m_cube
   use m_cylinder
   use m_diag
   use m_drift
   use m_drift_macrovars, only : drift_macrovars
   use m_dump_elevation
   use m_fequil3
   use m_gpu_meminfo
   use m_inflow_turbulence_update
   use m_inflow_turbulence_forcing
   use m_inflow_turbulence_init
   use mod_turbines
   use m_turbine_initialize
   use m_turbine_forcing
   use m_forcings_apply
   use m_inipert
   use m_macrovars
   use m_predicted_measurements
   use m_readinfile
   use m_readrestart
   use m_regularization
   use m_rhotest
   use m_saverestart
   use m_save_uvw
   use m_seedmanagement
   use m_solids
   use m_solid_objects_init
   use m_sphere
   use m_sponge_tau
   use m_tecfld
   use m_inflow
   use m_wtime
   use m_wall_forcing
   use mod_D3Q27setup
   use mod_dimensions
   use mod_turbine_def
   use mod_shapiro
   use, intrinsic :: omp_lib

#ifdef MPI
   use mpi
   use m_mpi_decomp_init
   use m_mpi_halo_buffers
   use m_mpi_halo_exchange_j
   use m_mpi_halo_exchange_macros, only : mpi_halo_exchange_macros
   use m_mpi_decomp_finalize
#endif

   implicit none

!   integer, parameter :: nshapiro=4
!   real sh(0:nshapiro)

! Main variables
   real, target, allocatable  ::     fA( :,:,:,:) ! density function
   real, target, allocatable  ::     fB( :,:,:,:) ! equilibrium density function
   real,         allocatable  ::       tau(:,:,:) ! relaxation time scale
   logical,      allocatable  :: lblanking(:,:,:) ! blanking solids grid points
   real,         allocatable  ::         u(:,:,:) ! x component of fluid velocity
   real,         allocatable  ::         v(:,:,:) ! y component of fluid velocity
   real,         allocatable  ::         w(:,:,:) ! z component of fluid velocity
   real,         allocatable  ::       rho(:,:,:) ! fluid density
   real,         allocatable  ::      uvel(:)     ! actual vertical u inflow velocity on device
   real,         allocatable  ::      uvel_shear(:) ! normalized vertical u-velocity profile on device
   real,         allocatable  ::      uvel_time(:)  ! normalized time variability of inflow velocity
   real,         allocatable  ::      udir_time(:)  ! normalized time variability of inflow velocity direction
   real,         allocatable  ::       u_h(:,:,:) ! x component of fluid velocity
   real,         allocatable  ::       v_h(:,:,:) ! y component of fluid velocity
   real,         allocatable  ::       w_h(:,:,:) ! z component of fluid velocity
   real,         allocatable  ::     rho_h(:,:,:) ! fluid density

   real, target, allocatable  :: tracerA(:,:,:,:)
   real, target, allocatable  :: tracerS(:,:,:,:)
   real, target, allocatable  :: tracerB(:,:,:,:)

   real, target, allocatable  :: pottempA(:,:,:)
   real, target, allocatable  :: pottempS(:,:,:)
   real, target, allocatable  :: pottempB(:,:,:)

   real,         allocatable  :: external_forcing(:,:,:,:)

   real, pointer:: f1(:,:,:,:), f2(:,:,:,:), tmp(:,:,:,:)
   real, pointer:: t1(:,:,:,:), t2(:,:,:,:), tr_tmp(:,:,:,:)
   real, pointer:: p1(:,:,:), p2(:,:,:), pt_tmp(:,:,:)

#ifdef _CUDA
   attributes(device) :: f1
   attributes(device) :: f2
   attributes(device) :: tmp
   attributes(device) :: fA
   attributes(device) :: fB
   attributes(device) :: tau
   attributes(device) :: lblanking
   attributes(device) :: u
   attributes(device) :: v
   attributes(device) :: w
   attributes(device) :: rho
   attributes(device) :: uvel

   attributes(device) :: tracerA,tracerS,tracerB,t1,t2,tr_tmp
   attributes(device) :: pottempA,pottempS,pottempB,p1,p2,pt_tmp
   attributes(device) :: external_forcing
#endif

   integer, parameter :: icpu_forcing=11
   real(real64) :: phase_start, total_start, init_elapsed, ts_elapsed, final_elapsed
   integer :: it,ir,i
   logical :: lsolids=.false.

#ifdef MPI
   logical periodic_j_bc
   integer :: mpi_ierr
#endif


#ifdef MPI
   call MPI_Init(mpi_ierr)
   call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, mpi_ierr)
   if (mpi_rank == 0) call printdefines()
#else
   call printdefines()
#endif
   total_start = wtime()
   phase_start = total_start

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Reading all input parameters
   call readinfile()

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Initialize domain decomposition after reading the boundary conditions
   ir=0
#ifdef MPI
   periodic_j_bc = (jbnd == 0)
   call mpi_decomp_init(periodic_j_bc)
   ir=mpi_rank
   call mpi_halo_buffers_alloc(nl)
#endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! allocations
   allocate(    fA(nl,0:nx+1,0:ny+1,0:nz+1))
   allocate(    fB(nl,0:nx+1,0:ny+1,0:nz+1))
   allocate(      tau(0:nx+1,0:ny+1,0:nz+1))
   allocate(lblanking(0:nx+1,0:ny+1,0:nz+1))
   allocate(        u(0:nx+1,0:ny+1,0:nz+1))
   allocate(        v(0:nx+1,0:ny+1,0:nz+1))
   allocate(        w(0:nx+1,0:ny+1,0:nz+1))
   allocate(      rho(0:nx+1,0:ny+1,0:nz+1))
   allocate(     uvel(nz)                  )
   allocate(     uvel_shear(nz)            )
   allocate(     uvel_time(nt0:nt1)        )
   allocate(     udir_time(nt0:nt1)        )
   allocate(      u_h(0:nx+1,0:ny+1,0:nz+1))
   allocate(      v_h(0:nx+1,0:ny+1,0:nz+1))
   allocate(      w_h(0:nx+1,0:ny+1,0:nz+1))
   allocate(    rho_h(0:nx+1,0:ny+1,0:nz+1))

   if (ntracer > 0) then
      allocate(tracerA(ntracer,0:nx+1,0:ny+1,0:nz+1))
      allocate(tracerS(ntracer,0:nx+1,0:ny+1,0:nz+1))
      allocate(tracerB(ntracer,0:nx+1,0:ny+1,0:nz+1))
   endif

   if (iablvisc == 2) then
      allocate(pottempA(0:nx+1,0:ny+1,0:nz+1))
      allocate(pottempS(0:nx+1,0:ny+1,0:nz+1))
      allocate(pottempB(0:nx+1,0:ny+1,0:nz+1))
   endif

   allocate(external_forcing(3,0:nx+1,0:ny+1,0:nz+1))


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Some initialization
   call hermite_polynomials()
   if (nturbines > 0) then
      call turbine_def(trim(turbname))
      call turbine_initialize()
   endif
   if (inflowturbulence) then
      call inflow_turbulence_init()
   else
      allocate(uu(0,nz,0:nrturb),vv(0,nz,0:nrturb))
      allocate(ww(0,nz,0:nrturb))
   endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Including solid bodies like cylinder and urban city as blanking of grid cells
   call solid_objects_init(lblanking, lsolids, trim(experiment), ir)
   if (lsolids) call dump_elevation(lblanking)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Save grid geometry and blanking
   call diag(1,0,rho,u,v,w,pottempA,tracerA,lblanking)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! setting seed to seed.orig if file exist and nt0=0, otherwise generate new seed
   call seedmanagement(nt0,ir)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! setting shapiro factors (not used)
!   call shfact(nshapiro,sh)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Initialization requires specification of u,v,w, and rho to compute feq

! Inflow velocity shear profile is read from file and stored in uvel_shear
   call inflow(uvel_shear,uvel_time,udir_time,nt0,nt1)
   uvel(:) = uvel_time(nt0)*uvel_shear(:)
   udir = udir_time(nt0)

   if (nt0 == 0) then
! Intialization of macro variables
      call inipert(rho,u,v,w,uvel,ir)

! tracer initialization
      if (ntracer >= 1) then
            tracerA(1,0:nx+1,0:ny+1,0:nz+1)=1.0
            tracerA(1,100:110,110:120,0:nz+1)=2.0
            tracerA(1,150:160,50:60,0:nz+1)=2.0
      endif

! Initialization of mechanical or full atmospheric boundary layer
      call mechanical_ablvisc(ir)
      if (iablvisc == 2) then
         call abl_initialize(pottempA,ir)
      endif

#ifdef MPI
      if (ntracer > 0) then
         call mpi_halo_exchange_j(tracerA,ntracer)
      endif
      if (iablvisc == 2) then
         call mpi_halo_exchange_j(pottempA,1)
      endif
#endif

! Initial diagnostics
      call diag(itecout,0,rho,u,v,w,pottempA,tracerA,lblanking)

      print *,'finsihed diag',ir
! Inititialization with equilibrium distribution from u,v,w, and rho
      call fequil3(fB,rho,u,v,w)
      call fillghosts(fB)
      fA=fB
      call boundarycond(fB,fA,uvel)
      call boundarycond(fA,fB,uvel)

      if (ntracer > 0) then
         call boundarycond_tracer(tracerA)
         tracerB=tracerA
         tracerS=tracerA
      endif

      if (iablvisc == 2) then
         call boundarycond_pottemp(pottempA)
         pottempB=pottempA
         pottempS=pottempA
      endif

! Generate turbulence forcing fields
      if (inflowturbulence) call inflow_turbulence_update(uu,vv,ww,nrturb,.true.)
   else
! Restart from restart file
      call readrestart(nt0,fA,uu,vv,ww,pottempA,tracerA)
      call macrovars(rho,u,v,w,fA)
! To ensure we have values in the boundary points first time we call boundarycond.
      fB=fA
      if (ntracer > 0) then
         tracerB=tracerA
         tracerS=tracerA
      endif
      if (iablvisc == 2) then
         pottempB=pottempA
         pottempS=pottempA
      endif
   endif
   tau = 3.0*kinevisc + 0.5 ! static and constant tau also for ghost zones in case they are used



#ifdef _CUDA
   if (ir == 0) call gpu_meminfo('time stepping')
#endif

! initialize pointers
   f1 => fA
   f2 => fB
   p1 => pottempA
   p2 => pottempB
   t1 => tracerA
   t2 => tracerB



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   if (ir == 0) print *,'Start timestepping loop'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   init_elapsed = timing_now() - phase_start
   call cpureset()
   phase_start = wtime()
   do it = nt0+1, nt1
      if ((mod(it, 10) == 0) .or. it == nt1) then
         if (ir==0) write(*,'(a,i6,a,f10.2,a)')'Iteration: ',it,' Time: ',real(it)*p2l%time,' s.'
         !call boundary_mass_monitor(rho,u,v,it)
      endif

! start time step with f1,rho,u,v,w given

! External forcing
      call cpustart(icpu_forcing)
      external_forcing=0.0
      uvel(:)=uvel_time(it)*uvel_shear(:)
      udir=udir_time(it)
      call cpufinish(icpu_forcing)

      if (nturbines > 0) then
#ifdef MPI
         call mpi_halo_exchange_macros(rho,u,v,w)
#endif
         call turbine_forcing(external_forcing,turbines,rho,u,v,w,it)
      endif

      if (nturbines < 0) then
#ifdef MPI
         call mpi_halo_exchange_j(rho,1)
         call mpi_halo_exchange_j(u,1)
         call mpi_halo_exchange_j(v,1)
         call mpi_halo_exchange_j(w,1)
#endif
         call turbine_forcing(external_forcing,turbines,rho,u,v,w,it)
      endif

      if (iablvisc == 2) &
         call buoyancy_forcing(external_forcing,p1)

      if (wall_model) &
         call wall_forcing(external_forcing,rho,u,v)

      if (inflowturbulence) &
         call inflow_turbulence_forcing(external_forcing,rho,turbulence_ampl,udir,it,nrturb)

      if (lcoriolis) &
         call coriolis_forcing(external_forcing,rho,u,v,uvel)

! [f1,tau = post collision(f1,rho,u,v,w] (returns post collision density and tau for forcing)
!      call postcoll(f1,tau,rho,u,v,w)
!       Combined collision and external forcing
      call postcoll(f1,tau,rho,u,v,w,external_forcing, &
         nturbines > 0 .or. iablvisc == 2 .or. &
         wall_model .or. inflowturbulence .or. lcoriolis)

      !if (lsponge) call sponge_tau(tau, tau_max, nsponge_i, nsponge_j)

! [f1 = f1 + external forcing]
!      if (nturbines > 0 .or. iablvisc == 2 .or. &
!          wall_model .or. inflowturbulence .or. lcoriolis) &
!         call forcings_apply(f1,external_forcing,rho,u,v,w)

! Bounce back boundary on fixed walls within the fluid
      if (lsolids) call solids(f1,lblanking)

! [f1 and f2 updated with boundary conditions]
      call boundarycond(f1,f2,uvel)

#ifdef MPI
      call mpi_halo_exchange_j(f1,nl)
#endif

! Stream populations from f1 into f2 and compute macroscopic variables.
      call drift_macrovars(f2,f1,rho,u,v,w)

! Drift of f1 returned in f2
!      call drift(f2,f1)

! Swap population arrays for the next timestep.
      tmp => f1
      f1  => f2
      f2  => tmp

!      call macrovars(rho,u,v,w,f1)

! pottemp advection returns updated potential temperature in p2
      if (iablvisc == 2) then
         ! p1 is old potential temperature field
         call boundarycond_pottemp(p1)
         call heatflux(p1)
#ifdef MPI
         call mpi_halo_exchange_j(p1,1)
#endif
         ! pottempS is predictor field
         call advection_predictor(pottempS,p1,u,v,w,tau,1)

         ! Predictor ghost cells must be valid before corrector
         call boundarycond_pottemp(pottempS)
         call heatflux(pottempS)
#ifdef MPI
         call mpi_halo_exchange_j(pottempS,1)
#endif
         ! p2 is updated potential temperature (corrector) field
         call advection_corrector(p2,pottempS,p1,u,v,w,tau,1)

         ! swap for next time step making p1 current
         pt_tmp => p1
         p1 => p2
         p2 => pt_tmp
      endif

! tracer advection returns updated tracer in t2
      if (ntracer > 0) then
         call boundarycond_tracer(t1)
#ifdef MPI
         call mpi_halo_exchange_j(t1,ntracer)
#endif
         call advection_predictor(tracerS,t1,u,v,w,tau,ntracer)

         call boundarycond_tracer(tracerS)
#ifdef MPI
         call mpi_halo_exchange_j(tracerS,ntracer)
#endif
         call advection_corrector(t2,tracerS,t1,u,v,w,tau,ntracer)
         tr_tmp => t1
         t1 => t2
         t2 => tr_tmp
      endif

      call diag(itecout,it,rho,u,v,w,p1,t1,lblanking)

! Averaging for diagnostics
      if (laveraging) then
         if (avestart < it .and. it < avesave) call averaging_full(u,v,w,rho,p1,t1,lblanking,.false.)
         if (it == avesave)                    call averaging_full(u,v,w,rho,p1,t1,lblanking,.true.)
      endif


! Updating input turbulence matrix
      if (inflowturbulence) then
         if (mod(it,nrturb) == 0) call inflow_turbulence_update(uu,vv,ww,nrturb,.false.)
      endif

! Save restart file
      if (mod(it,irestart) == 0)            call saverestart(it,f1,uu,vv,ww,p1,t1)

      if (lmeasurements .and. mod(it,1000)==0) then
         call predicted_measurements(u,v,w,it)
         call save_uvw(it,u,v,w)
      endif

   enddo


   ts_elapsed = timing_now() - phase_start
   call cpusnapshot()
   phase_start = wtime()
   call saverestart(it-1,f1,uu,vv,ww,p1,t1)


   if (allocated(uu       ))  deallocate(uu            )
   if (allocated(vv       ))  deallocate(vv            )
   if (allocated(ww       ))  deallocate(ww            )
   if (allocated(tracerA  ))  deallocate(tracerA       )
   if (allocated(tracerB  ))  deallocate(tracerB       )

   call testing(it,f1,f2)
   final_elapsed = timing_now() - phase_start
   call cpuprint(init_elapsed,ts_elapsed,final_elapsed,timing_now()-total_start)

#ifdef MPI
   call mpi_decomp_finalize()
   call mpi_halo_buffers_free()
#endif
end program LatticeBoltzmann

