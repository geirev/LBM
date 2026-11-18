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
   ! Dudgeon, dx=6 m: 2294 x 1256 (314 per tile) x 68
   integer, parameter :: nx=2294, ny=314, ntiles=4, nz=68
   integer, parameter :: ntracer=0
#elif CASE == 4
   ! Dudgeon, dx=8 m: 1720 x 940 (235 per tile) x 52
   integer, parameter :: nx=1720, ny=235, ntiles=4, nz=52
   integer, parameter :: ntracer=0
#elif CASE == 5
   ! Dudgeon, dx=9 m: 1529 x 836 (209 per tile) x 44
   integer, parameter :: nx=1529, ny=209, ntiles=4, nz=44
   integer, parameter :: ntracer=0
#elif CASE == 6
   ! Dudgeon, dx=10 m: 1377 x 756 (189 per tile) x 40
   integer, parameter :: nx=1377, ny=189, ntiles=4, nz=40
   integer, parameter :: ntracer=0
#elif CASE == 7
   ! Dudgeon, dx=16 m: 861 x 472 (118 per tile) x 25
   integer, parameter :: nx=861, ny=118, ntiles=4, nz=25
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
   ! Wind turbine yaw test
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
   integer, parameter :: nx=226, ny=218, ntiles=1, nz=33
   integer, parameter :: ntracer=0
#elif CASE == 17
   ! Barcelona, dx=2 m
   integer, parameter :: nx=453, ny=437, ntiles=1, nz=67
   integer, parameter :: ntracer=0
#else
#error "Unknown CASE: choose an integer from 1 through 17"
#endif

   integer, parameter :: nyg=ntiles*ny
end module mod_dimensions
