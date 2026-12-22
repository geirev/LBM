! Select a configuration with -DCASE=<number> (e.g. make CASE=12).
! Default: CASE=12 (city2).
#ifndef CASE
#define CASE 12
#endif

module mod_dimensions
   implicit none
   ! ny is the local tile extent in the northward (y) direction.
   ! nyg is the global y extent, equal to ntiles*ny.

#if CASE == 1
   ! Dudgeon, dx=4 m: 3440 x 1880 (470 per tile) x 104
   integer, parameter :: nx=3440, ny=470, ntiles=4, nz=104
   integer, parameter :: ntracer=0
#elif CASE == 2
   ! Dudgeon, dx=5 m: 3152 x 1904 (238 per tile) x 80
   integer, parameter :: nx=3152, ny=238, ntiles=8, nz=80
   integer, parameter :: ntracer=0
#elif CASE == 3
   ! Dudgeon, dx=15 m: 1051 x 636 x 28
   integer, parameter :: nx=1051, ny=636, ntiles=1, nz=28
   integer, parameter :: ntracer=0
#elif CASE == 4
   ! Dudgeon, dx=8 m: 1720 x 940 (235 per tile) x 52
   integer, parameter :: nx=1720, ny=235, ntiles=4, nz=52
   integer, parameter :: ntracer=0
#elif CASE == 5
   ! Dudgeon, dx=20 m: 789 x 477(477 per tile) x 20
   integer, parameter :: nx=789, ny=477, ntiles=1, nz=20
   integer, parameter :: ntracer=0
#elif CASE == 6
   ! Dudgeon, dx=10 m: 1577 x 954(477 per tile) x 40
   integer, parameter :: nx=1577, ny=954, ntiles=1, nz=40
   integer, parameter :: ntracer=0
#elif CASE == 7
   ! Dudgeon, dx=15 m: 1051 x 636(318 per tile) x 28
   integer, parameter :: nx=1051, ny=318, ntiles=2, nz=28
   integer, parameter :: ntracer=0
#elif CASE == 8
   ! Windfarm big, D=32
   integer, parameter :: nx=928, ny=200, ntiles=1, nz=121
   integer, parameter :: ntracer=0
#elif CASE == 9
   ! Turbine smearing test
   integer, parameter :: nx=460, ny=240, ntiles=1, nz=240
   integer, parameter :: ntracer=0
#elif CASE == 10
   ! Wind turbine yaw test, 4 m: 240 x 240(120 per tile) x 60
   integer, parameter :: nx=240, ny=120, ntiles=2, nz=60
   integer, parameter :: ntracer=0
#elif CASE == 11
   ! City (original source did not specify ntiles or ntracer)
   integer, parameter :: nx=200, ny=96, ntiles=1, nz=96
   integer, parameter :: ntracer=0
#elif CASE == 12
   ! City2 -- DEFAULT
   integer, parameter :: nx=200, ny=120, ntiles=1, nz=2
   integer, parameter :: ntracer=0
#elif CASE == 13
   ! City3
   integer, parameter :: nx=52, ny=31, ntiles=1, nz=20
   integer, parameter :: ntracer=0
#elif CASE == 14
   ! Cylinder and airfoil
   integer, parameter :: nx=400, ny=50, ntiles=2, nz=5
   integer, parameter :: ntracer=0
#elif CASE == 15
   ! Mini (original source did not specify ntiles or ntracer)
   integer, parameter :: nx=3, ny=3, ntiles=1, nz=3
   integer, parameter :: ntracer=0
#elif CASE == 16
   ! Barcelona, dx=4 m
   integer, parameter :: nx=327, ny=319, ntiles=1, nz=65
   integer, parameter :: ntracer=0
#elif CASE == 17
   ! Barcelona, dx=2 m
   integer, parameter :: nx=453, ny=437, ntiles=1, nz=67
   integer, parameter :: ntracer=0
#elif CASE == 18
   ! Dudgeon, dx=15 m: 1051 x 266 x 28
   integer, parameter :: nx=1051, ny=266, ntiles=1, nz=28
   integer, parameter :: ntracer=0
#elif CASE == 19
   ! Dudgeon, dx=10 m: 1577 x 400 x 40
   integer, parameter :: nx=1577, ny=400, ntiles=1, nz=40
   integer, parameter :: ntracer=0
#elif CASE == 20
   ! Paris, dx=4 m: 907 x 812 x 76
   integer, parameter :: nx=907, ny=812, ntiles=1, nz=76
   integer, parameter :: ntracer=0
#else
#error "Unknown CASE: choose an integer from 1 through 17"
#endif

   integer, parameter :: nyg=ntiles*ny
end module mod_dimensions
