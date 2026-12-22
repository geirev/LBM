module m_readinfile

   use mod_dimensions, only : nx, nyg, nz

   implicit none

!===============================================================================
!  Simulation parameters
!===============================================================================

   integer  nt0             ! First timestep
   integer  nt1             ! Last timestep
   integer  iout            ! Number of steps between outputs: 0, iout, ...
   integer  iprt1           ! Start of high-frequency output interval
   integer  iprt2           ! End of high-frequency output interval
   integer  dprt            ! High-frequency output interval
   logical  ltesting        ! Write minimal Tecplot files if true
   logical :: reproducible_turbulence = .false. ! becomes true when ltesting=.true.
   integer  irestart        ! Number of steps between restart files
   integer  itecout         ! Tecplot output format:
                            !   0 = full files
                            !   2 = solution variables only

!===============================================================================
!  Boundary conditions
!===============================================================================

   integer  ibnd            ! Boundary-condition type in i-direction
   integer  jbnd            ! Boundary-condition type in j-direction
   integer  kbnd            ! Boundary-condition type in k-direction

   logical  lsponge         ! Add sponge layer along open boundaries
   real     tau_max         ! Maximum tau in sponge layer
   integer  nsponge_i       ! Sponge-layer thickness in i-direction
   integer  nsponge_j       ! Sponge-layer thickness in j-direction

!===============================================================================
!  Inflow
!===============================================================================

   logical  damp_oblique_inflow
   logical  spread_inflow_turbulence
   logical  inflowturbulence   ! Add smooth pseudo-random inflow perturbations
   integer  nrturb             ! Number of precomputed turbulence batches
   real     turbulence_ampl    ! Amplitude of inflow turbulence

   real     uini               ! Initial absolute velocity
   real     udir               ! Initial velocity direction [degrees]
   real     zref               ! Reference/hub height [m]
   real     z0                 ! Surface roughness length [m]
   logical  wind_profile       ! Apply vertical wind profile
   logical  wall_model         ! Apply a wall model on the lower boundary

!===============================================================================
!  Physical and numerical parameters
!===============================================================================

   real     rho0               ! Reference density
   real     tauin              ! Collision timescale
   real     kinevisc           ! Kinematic viscosity
   real     machnr             ! Mach number

   character(len=256) experiment  ! Experiment name or STL filename

   type physconv
      real rho
      real length
      real time
      real vel
      real visc
   end type physconv

   type(physconv) p2l


!===============================================================================
!  GPU configuration
!===============================================================================
   integer  ntx              ! Threads per block in x-direction
   integer  nty              ! Threads per block in y-direction
   integer  ntz              ! Threads per block in z-direction

!===============================================================================
!  Averaging and diagnostics
!===============================================================================

   logical  laveraging       ! Compute full-grid averages (memory demanding)
   integer  avestart         ! Iteration at which averaging starts
   integer  avesave          ! Iteration at which averages are saved

   logical  ldump            ! Dump diagnostic files to disk
   logical  lmeasurements    ! Used in data-assimilation experiments
   logical :: ltiming = .false. ! Enable kernel timing; false avoids synchronizations

!===============================================================================
!  Turbines
!===============================================================================

   character(len=20) turbname       ! Turbine definition identifier
   integer           nturbines      ! Number of turbines
   integer           actuator_model ! 0 = actuator line, 1 = actuator disk
   integer           nazim          ! Number of azimuthal points per radius
   integer           localwind      ! 1 = local wind, 2 = external udir, otherwise use infile yaw
   integer           irotorcontrol  ! 0=dynamic, 1=fixed RPM, 2=local TSR, 3=inflow TSR
   logical           use_smearing   ! Applies the tip loss smearing method by Meyer Forsting et al
   logical           use_prandtl    ! Applies a simple tip loss by Prandtl

   real     filter_time       ! Time filter for local upstream wind [s]
   real     dtcontrol         ! Yaw-controller update interval [s]
   real     yawrate_max       ! Maximum yaw rate [deg/s]
   real     yaw_deadband      ! Yaw-controller deadband [deg]
   real     pitchangle        ! Imposed pitch angle [deg]
   real     turbrpm           ! Imposed turbine speed [rpm]
   real     tipspeedratio     ! Imposed tip-speed ratio
   real     powerloss         ! Turbine drivetrain/generator power-loss factor
   real :: epsilon = 0.0            ! Gaussian width in lattice units

   real, allocatable :: xpos(:), ypos(:), zpos(:)
   real, allocatable :: yaw(:), tilt(:)
   character(len=10), allocatable :: turbinename(:)

!===============================================================================
!  Collision, SGS and atmospheric boundary layer
!===============================================================================

   integer  ihrr             ! 1 = regularized R(fneq) scheme
   integer  ibgk             ! 2/3 = second/third-order BGK equilibrium
   integer  ivreman          ! 1 = Vreman SGS model
   integer  iablvisc         ! 0 = none, 1 = mechanical, 2 = buoyancy
   real     ablheight        ! Atmospheric boundary-layer height [m]
   integer  istable          ! -1 = unstable, 0 = neutral, 1 = stable
   real     smagorinsky      ! Smagorinsky constant
   integer  iturb
   logical :: lcoriolis = .false. ! Perturbation Coriolis forcing
   real    :: latitude  = 53.0    ! Latitude [degrees]
   real    :: fcor      = 0.0     ! Coriolis parameter [lattice units]


contains


subroutine readinfile()

   use m_mkinfile
   use, intrinsic :: iso_fortran_env, only : real64
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_dimensions, only : ntiles
   use m_city_stl, only : preflight_stl_case
#ifdef MPI
   use mpi
   use m_mpi_decomp_init, only : mpi_rank
#endif

   implicit none

   character(len=1) :: ver
   real :: epsilon_m
   character(len=512) :: input_error
   logical          :: ex, report_input, input_open
   integer          :: input_status, all_status
   integer          :: copy_status, command_status
#ifdef MPI
   integer          :: mpi_ierr
#endif
   real             :: gridrn
   integer          :: n


!===============================================================================
!  Check the run directory and generate a template on rank 0 if needed.
!===============================================================================

   report_input = .true.
#ifdef MPI
   report_input = mpi_rank == 0
#endif

   input_status = 0
   if (report_input) then
      inquire(file='main.F90',exist=ex)
      if (ex) then
         print '(a)','You are executing boltzmann in the src/ directory'
         input_status = 2
      else
         inquire(file='infile.in',exist=ex)
         if (.not.ex) then
            print '(a)','Did not find input file infile.in'
            print '(a)','Generating new template infile.in.....'
            call mkinfile()
            print '(a)','Please edit infile.in and relaunch boltzmann'
            input_status = 1
         endif
      endif
   endif
#ifdef MPI
   call MPI_Bcast(input_status, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_ierr)
#endif
   if (input_status /= 0) call finish_input(input_status == 2)

   if (report_input) print '(a)', &
      '--------------------------------------------------------------------------------'

   input_error = 'ERROR while reading infile.in'
   open(10,file='infile.in',status='old',action='read',iostat=input_status)
   input_open = input_status == 0
   if (.not. input_open) then
      input_error = 'ERROR: could not open infile.in'
      goto 100
   endif

!-------------------------------------------------------------------------------
!  Diagnostics and GPU configuration
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) ltiming
   if (report_input) print '(a,tr7,l1)', &
      'ltiming           = ',ltiming

   read(10,*,err=105,end=105) ltesting
   if (report_input) print '(a,tr7,l1)', &
      'ltesting          = ',ltesting
   reproducible_turbulence = ltesting

   read(10,*,err=105,end=105) ldump
   if (report_input) print '(a,tr7,l1)', &
      'ldump             = ',ldump

   read(10,*,err=105,end=105) ntx,nty,ntz
   if (report_input) print '(a,3i4)', &
      'threads per block = ',ntx,nty,ntz

   read(10,*,err=105,end=105) lmeasurements
   if (report_input) print '(a,tr7,l1)', &
      'lmeasurements     = ',lmeasurements


!-------------------------------------------------------------------------------
!  Numerical model
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) experiment
   if (report_input) print '(a,a)', &
      'experiment        = ',trim(experiment)

   read(10,*,err=105,end=105) ibgk
   if (report_input) print '(a,i1)', &
      'BGK order of feq  = ',ibgk

   read(10,*,err=105,end=105) ihrr
   if (report_input) print '(a,i1)', &
      'HRR regularization= ',ihrr

   read(10,*,err=105,end=105) ivreman,smagorinsky
   if (report_input) print '(a,i1,a,f10.4)', &
      'Vreman mixing     = ',ivreman, &
      ' Smagorinsky=',smagorinsky


!-------------------------------------------------------------------------------
!  Atmospheric boundary layer
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) iablvisc
   if (report_input) print '(a,i1)', &
      'ABL: iablvisc     = ',iablvisc

   read(10,*,err=105,end=105) ablheight
   if (report_input) print '(a,f10.4)', &
      'ABL: ablheight    = ',ablheight

   read(10,*,err=105,end=105) istable
   if (report_input) print '(a,i3)', &
      'ABL: stability    = ',istable

   read(10,*,err=100,end=100) lcoriolis,latitude
   if (.not. ieee_is_finite(latitude) .or. &
       abs(latitude) > 90.0) then
      input_error = 'ERROR: latitude must be between -90 and 90 degrees'
      goto 100
   endif
   if (report_input) print '(a,l1,a,f8.3)', &
      'ABL: Coriolis     = ',lcoriolis, &
      ' Latitude = ',latitude


!-------------------------------------------------------------------------------
!  Timestepping and output
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) nt0
   if (report_input) print '(a,i8)', &
      'nt0               = ',nt0

   read(10,*,err=105,end=105) nt1
   if (report_input) print '(a,i8)', &
      'nt1               = ',nt1

   if (nt1 <= nt0) then
      input_error = 'ERROR: nt1 must exceed nt0'
      goto 100
   endif

   read(10,*,err=105,end=105) iout
   if (report_input) print '(a,i8)', &
      'iout              = ',iout

   read(10,*,err=105,end=105) irestart
   if (report_input) print '(a,i8)', &
      'irestart          = ',irestart

   read(10,*,err=105,end=105) iprt1,iprt2,dprt
   if (report_input) print '(a,3i8)', &
      'iprt1, iprt2, dprt= ',iprt1,iprt2,dprt

   read(10,*,err=105,end=105) itecout
   if (report_input) print '(a,i8)', &
      'itecout           = ',itecout


!-------------------------------------------------------------------------------
!  Boundary conditions
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) ibnd
   if (report_input) print '(a,i8)', &
      'ibnd              = ',ibnd

   read(10,*,err=105,end=105) jbnd
   if (report_input) print '(a,i8)', &
      'jbnd              = ',jbnd

   read(10,*,err=105,end=105) kbnd
   if (report_input) print '(a,i8)', &
      'kbnd              = ',kbnd

   lsponge   = .false.
   tau_max   = 0.7
   nsponge_i = 15
   nsponge_j = 15


!-------------------------------------------------------------------------------
!  Inflow
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) uini,udir
   if (report_input) print '(a,2(f8.3,a))', &
      'inflow (uini,udir)= ',uini,' [m/s]',udir,' [degrees]'

   read(10,*,err=105,end=105) wind_profile,wall_model,zref,z0
   if (report_input) print '(a,tr7,2l1,tr2,f10.2,f10.6)', &
      'wind profile, wallmodel, zref,z0 = ',wind_profile,wall_model,zref,z0

   read(10,*,err=105,end=105) &
      inflowturbulence,turbulence_ampl,nrturb,damp_oblique_inflow,spread_inflow_turbulence
   if (inflowturbulence .and. nrturb <= 0) then
      input_error = 'ERROR: nrturb must be positive when inflow turbulence is enabled'
      goto 100
   endif
   if (report_input) print '(a,tr7,l1,tr2,g13.5,tr2,i5,2(tr2,l1))', &
      'inflowturbulence, amplitude, nrturb, oblique damping, Gaussian spreading = ', &
      inflowturbulence,turbulence_ampl,nrturb,damp_oblique_inflow,spread_inflow_turbulence


!-------------------------------------------------------------------------------
!  Physical scaling
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) kinevisc
   if (report_input) print '(a,f8.3,a)', &
      'Kinematic viscos  = ',kinevisc,' [m^2/s]'

   read(10,*,err=105,end=105) p2l%rho
   if (report_input) print '(a,f8.3,a)', &
      'air density       = ',p2l%rho,' [kg/m^3]'

   read(10,*,err=105,end=105) p2l%length
   if (.not. ieee_is_finite(p2l%length) .or. p2l%length <= 0.0) then
      input_error = 'ERROR: grid cell size must be finite and positive'
      goto 100
   endif
   if (report_input) print '(a,f8.3,a)', &
      'grid cell size    = ',p2l%length,' [m]'

   read(10,*,err=105,end=105) p2l%vel
   if (report_input) print '(a,f8.3,a)', &
      'wind velocity     = ',p2l%vel,' [m/s]'

   ! Convert dimensional inflow velocity to lattice units.
   uini = uini/p2l%vel

   if (report_input) print '(a,f8.3,a)', &
      'Non-dim uinflow   = ',uini,' [] Should be less than 0.2'


!-------------------------------------------------------------------------------
!  Averaging
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,'(1x,l1)',err=105,end=105) laveraging
   if (report_input) print '(a,tr7,l1)', &
      'laveraging        = ',laveraging

   read(10,*,err=105,end=105) avestart
   if (report_input) print '(a,i8)', &
      'avestart iteration= ',avestart

   read(10,*,err=105,end=105) avesave
   if (report_input) print '(a,i8)', &
      'avesave iteration = ',avesave


!-------------------------------------------------------------------------------
!  Turbines
!-------------------------------------------------------------------------------

   read(10,'(a)',err=105,end=105) ver

   read(10,*,err=105,end=105) nturbines
   if (report_input) print '(a,i8)', &
      'Num of turbines   = ',nturbines

   if (nturbines > 0) then

      allocate( &
         xpos(nturbines), &
         ypos(nturbines), &
         zpos(nturbines), &
         yaw(nturbines),  &
         tilt(nturbines), &
         turbinename(nturbines))

      read(10,*,err=105,end=105) turbname
      if (report_input) print '(a,a)', &
         'Turbine type      = ',trim(turbname)

      read(10,*,err=105,end=105) actuator_model
      if (report_input) print '(a,i8)', &
         'Actuator model    = ',actuator_model

      read(10,*,err=105,end=105) nazim
      if (report_input) print '(a,i8)', &
         'nazim in ADM      = ',nazim

      read(10,*,err=105,end=105) irotorcontrol
      if (irotorcontrol < 0 .or. irotorcontrol > 3) then
         input_error = 'ERROR: irotorcontrol must be 0, 1, 2 or 3'
         goto 100
      endif
      if (report_input) print '(a,i8)', 'Rotor control mode = ',irotorcontrol

      read(10,*,err=105,end=105) localwind
      if (report_input) print '(a,i8)', &
         'localwind         = ',localwind

      read(10,*,err=105,end=105) dtcontrol
      if (report_input) print '(a,f8.3,a)', &
         'dtcontrol         = ',dtcontrol,' [s]'

      read(10,*,err=105,end=105) yawrate_max
      if (report_input) print '(a,f8.3,a)', &
         'yawrate_max       = ',yawrate_max,' [deg/s]'

      read(10,*,err=105,end=105) yaw_deadband
      if (report_input) print '(a,f8.3,a)', &
         'yaw_deadband      = ',yaw_deadband,' [deg]'

      read(10,*,err=105,end=105) filter_time
      if (report_input) print '(a,f8.3,a)', &
         'filter_time       = ',filter_time,' [s]'

      read(10,*,err=105,end=105) pitchangle
      if (report_input) print '(a,f8.3,a)', &
         'Pitch angle       = ',pitchangle,' [deg]'

      read(10,*,err=105,end=105) turbrpm
      if (report_input) print '(a,f8.3,a)', &
         'RPM for act.line  = ',turbrpm,' [rotations/min]'

      read(10,*,err=105,end=105) tipspeedratio
      if (report_input) print '(a,f8.3,a)', &
         'Tipspeed ratio    = ',tipspeedratio,' []'

      if (turbrpm < 0.0) then
         input_error = 'ERROR: turbrpm must be nonnegative'
         goto 100
      endif
      if (irotorcontrol >= 2 .and. tipspeedratio <= 0.0) then
         input_error = 'ERROR: positive tipspeedratio required for rotor modes 2 and 3'
         goto 100
      endif

      read(10,*,err=105,end=105) powerloss
      if (report_input) print '(a,f8.3,a)', &
         'Powerloss factor  = ',powerloss,' []'

      epsilon_m = 0.0
      input_error = 'ERROR: expected use_smearing, use_prandtl and Gaussian width [m]'
      read(10,*,err=105,end=105) use_smearing, use_prandtl, epsilon_m
      input_error = 'ERROR while reading infile.in'
      if (actuator_model == 1 .and. use_smearing) then
         input_error = 'ERROR: set use_smearing=F for the rotating actuator disk'
         goto 100
      endif
      if (.not. ieee_is_finite(epsilon_m) .or. epsilon_m <= 0.0) then
         input_error = 'ERROR: Gaussian width must be finite and positive'
         goto 100
      endif
      epsilon = epsilon_m/p2l%length
      if (report_input) print '(2(a,l1))', &
         'Meyer Forsting smearing = ',use_smearing,' Prandtl tiploss=',use_prandtl
      if (report_input) print '(a,f10.4,a,f10.4,a)', &
         'Gaussian width    = ',epsilon_m,' [m], ',epsilon,' [lattice units]'

      if (report_input .and. epsilon_m < p2l%length) then
         print '(a)','WARNING: Gaussian width is smaller than one grid cell'
      endif

      read(10,'(a)',err=105,end=105) ver

      do n=1,nturbines

         read(10,*,err=105,end=105) &
            iturb,turbinename(n), &
            xpos(n),ypos(n),zpos(n),yaw(n),tilt(n)

         if (report_input) print '(a,x,i4,x,3a,x,5f10.2)', &
            'Turbine',iturb, &
            '(',trim(turbinename(n)),'):', &
            xpos(n),ypos(n),zpos(n),yaw(n),tilt(n)

         if (xpos(n) < 0.0 .or. &
             xpos(n) > real(nx )*p2l%length .or. &
             ypos(n) < 0.0 .or. &
             ypos(n) > real(nyg)*p2l%length .or. &
             zpos(n) < 0.0 .or. &
             zpos(n) > real(nz )*p2l%length) then

            if (report_input) write(*,*)
            if (report_input) write(*,*) 'ERROR: turbine hub lies outside model domain'

            if (report_input) write(*,'(a,i5,2x,a)') &
               'Turbine : ',n,trim(turbinename(n))

            if (report_input) write(*,'(a,3f12.3,a)') &
               'Hub     : ',xpos(n),ypos(n),zpos(n),' [m]'

            if (report_input) write(*,'(a,2f12.3,a)') &
               'x-range : ',0.0,real(nx)*p2l%length,' [m]'

            if (report_input) write(*,'(a,2f12.3,a)') &
               'y-range : ',0.0,real(nyg)*p2l%length,' [m]'

            if (report_input) write(*,'(a,2f12.3,a)') &
               'z-range : ',0.0,real(nz)*p2l%length,' [m]'

            input_error = ''
            goto 100

         endif

      enddo

   else

      if (report_input) print '(a)','Running without wind turbines'

   endif

   goto 110

100 input_status = 2
   goto 106

105 input_status = 1

106 if (report_input .and. len_trim(input_error) > 0) print '(a)',trim(input_error)

110 if (input_open) close(10)

   all_status = input_status
#ifdef MPI
   call MPI_Allreduce(input_status, all_status, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, mpi_ierr)
#endif
   if (all_status /= 0) then
      if (report_input .and. input_status == 0) then
         print '(a)','ERROR: another MPI rank could not read or validate infile.in'
      endif
      if (report_input .and. all_status == 1) then
         print '(a)','Backing up infile.in to infile.orig.....'
         copy_status = 1
         call execute_command_line('cp -- infile.in infile.orig', &
            exitstat=copy_status,cmdstat=command_status)
         if (command_status == 0 .and. copy_status == 0) then
            print '(a)','Generating new template infile.in.....'
            call mkinfile()
            print '(a)','Please edit infile.in and relaunch boltzmann'
         else
            print '(a)','ERROR: backup failed; infile.in has not been replaced'
         endif
      endif
      call finish_input(.true.)
   endif


!===============================================================================
!  STL experiment setup, before any LBM grid arrays are allocated.
!  Only rank 0 reads the geometry and creates a missing configuration.
!  All ranks make the same continue/stop decision.
!===============================================================================

   input_status = 0
   if (report_input) then
      call preflight_stl_case(trim(experiment),real(p2l%length,real64), &
                             nx,nyg,nz,ntiles,input_status,input_error)
      if (input_status /= 0) print '(a)',trim(input_error)
   endif
#ifdef MPI
   call MPI_Bcast(input_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_ierr)
#endif
   if (input_status /= 0) call finish_input(input_status == 2)


!===============================================================================
!  Conversion factors
!===============================================================================

   if (report_input) print *
   if (report_input) print '(a)','Conversion factors:'

   if (report_input) print '(a,f12.6,a)', &
      'p2l%length = ',p2l%length,' [m]'

   p2l%time = p2l%length/p2l%vel

   if (report_input) print '(a,f12.6,a)', &
      'p2l%time   = ',p2l%time,' [s]'

   if (report_input) print '(a,f12.6,a)', &
      'p2l%vel    = ',p2l%vel,' [m/s]'

   if (report_input) print '(a,f12.6,a)', &
      'p2l%rho    = ',p2l%rho,' [kg/m^3]'

   p2l%visc = p2l%length**2/p2l%time

   if (report_input) print '(a,f12.4,a)', &
      'p2l%visc   = ',p2l%visc,' [m^2/s]'

   fcor = 0.0
   if (lcoriolis) then
      fcor = 2.0*7.292115e-5 * &
             sin(latitude*acos(-1.0)/180.0)
      if (report_input) print '(a,es14.6,a)', &
         'Coriolis parameter = ',fcor,' [1/s]'
      fcor = fcor*p2l%time
      if (report_input) print '(a,es14.6,a)', &
         'Coriolis parameter = ',fcor,' [lattice units]'
   endif

   if (report_input) print *


!===============================================================================
!  Compute nondimensional tau from dimensional kinematic viscosity
!===============================================================================

   if (report_input) print '(a,g13.6,a)', &
      'Kinematic visc       = ',kinevisc,' [m^2/s]'

   tauin = 0.5 + 3.0*kinevisc/p2l%visc

   if (report_input) print '(a,g13.6,a)', &
      'tau from kinevisc    = ',tauin,' [ ]'


!===============================================================================
!  Nondimensional kinematic viscosity used in fequil
!===============================================================================

   kinevisc = kinevisc/p2l%visc

   if (report_input) print '(a,g13.6,a)', &
      'Non-dim kinevisc     = ',kinevisc,' [ ]'


!===============================================================================
!  Grid-cell Reynolds number
!===============================================================================

   gridrn = p2l%length*uini*p2l%vel / &
            (kinevisc*p2l%visc)

   if (report_input) print '(a,i12,a)', &
      'cell-Reynolds num    = ',nint(gridrn),' [ ]'


!===============================================================================
!  Lattice Boltzmann Mach number
!===============================================================================

   machnr = sqrt(3.0)*abs(uini)

   if (report_input) print '(a,f8.3,a)', &
      'LBM Mach number      = ',machnr,' [ ]'

   if (report_input) print '(a,f8.3,a)', &
      'LBM speed of sound   = ',p2l%vel/sqrt(3.0),' [m/s]'


!===============================================================================
!  Error estimates
!===============================================================================

   if (report_input) print *
   if (report_input) print '(a)','Error terms:'

   if (report_input) print '(a,g12.4)', &
      'Spatial discretization errors proportional to dx^2       :', &
      p2l%length**2

   if (report_input) print '(a,g12.4)', &
      'Time    discretization errors proportional to dt^2       :', &
      p2l%time**2

   if (report_input) print '(a,g12.4)', &
      'Compressibility        errors proportional to dt^2/dx**2 :', &
      p2l%time**2/p2l%length**2

   if (report_input) print '(a,g12.4)', &
      'BGK truncation       errors proportional to (tauin-0.5)^2:', &
      (tauin-0.5)**2


!===============================================================================
!  Reference density
!===============================================================================

   rho0 = 1.0

   return


contains

   subroutine finish_input(failed)
      logical, intent(in) :: failed

#ifdef MPI
      call MPI_Finalize(mpi_ierr)
#endif
      if (failed .and. report_input) stop 1
      stop
   end subroutine finish_input

end subroutine readinfile

end module m_readinfile
