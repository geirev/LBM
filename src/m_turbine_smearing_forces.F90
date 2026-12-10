module m_turbine_smearing_forces
   use m_turbine_smearing_correction, only : turbine_smear_init, &
        turbine_smear_correct_blade, turbine_smear_reset
#ifdef _CUDA
   use m_turbine_smearing_correction_gpu, only : smear_gpu_batch
#endif
   implicit none
   logical, save :: smear_initialized=.false.
   integer, parameter :: SMEAR_EXPLICIT=0, SMEAR_ITERATIVE_CPU=1
   integer, save :: active_method=-1
   public :: SMEAR_EXPLICIT, SMEAR_ITERATIVE_CPU
   private :: turbine_smear_correct_all

contains

subroutine turbine_smearing_forces(turbines,points,kin,Fvec,np,dx,uconv,dt,itimestep, &
                                    use_smearing,use_prandtl,smearing_method)
   use mod_turbines, only : turbine_t,point_t,pi
   use mod_turbine_def, only : radiusnd
   use m_readinfile, only : actuator_model
   use m_liftdrag, only : liftdrag_host
   use m_turbine_compute_bladeforce, only : turbine_compute_bladeforce
   implicit none
   type(turbine_t), intent(in) :: turbines(:)
   type(point_t), intent(in) :: points(:)
   integer, intent(in) :: np,itimestep
   real, intent(in) :: kin(3,np),dx,uconv,dt
   logical, intent(in) :: use_smearing,use_prandtl
   integer, intent(in), optional :: smearing_method
   real, intent(out) :: Fvec(3,np)
   real :: uac(np),utc(np),phi,cl,cd
   integer :: p

   Fvec=0.0
   uac=kin(1,:)
   utc=kin(2,:)

   ! Near-wake correction applies only to the actuator-line model.
   if (use_smearing .and. actuator_model==0) then
      call turbine_smear_correct_all(turbines,points,kin,np,dx,uconv,dt, &
           itimestep,uac,utc,smearing_method)
   endif

   ! Common aerodynamic force calculation, using LBM units.
   do p=1,np
      if (points(p)%foil<1) then
         write(*,*) 'ERROR foil index: it,ib,ic,p,foil = ', &
              points(p)%iturb,points(p)%iblade,points(p)%ichord,p,points(p)%foil
         error stop 'turbine_smearing_forces: invalid foil index'
      endif
      phi=atan2(uac(p),utc(p))
      call liftdrag_host(cl,cd,phi*180.0/pi-points(p)%twist-points(p)%pitch, &
           points(p)%foil)
      call turbine_compute_bladeforce(Fvec(:,p),points(p), &
           uac(p),utc(p),kin(3,p),cl,cd,radiusnd,use_prandtl)
      Fvec(:,p)=Fvec(:,p)*points(p)%force_scale
   enddo
end subroutine turbine_smearing_forces

! Pack all blades in SI units, select the solver once, and return LBM velocities.
subroutine turbine_smear_correct_all(turbines,points,kin,np,dx,uconv,dt, &
                                     itimestep,uac,utc,smearing_method)
   use mod_turbines, only : turbine_t,point_t
   use mod_turbine_def, only : nrchords,relm,chord,nblades
   use m_readinfile, only : epsilon
   implicit none
   type(turbine_t), intent(in) :: turbines(:)
   type(point_t), intent(in) :: points(:)
   integer, intent(in) :: np,itimestep
   real, intent(in) :: kin(3,np),dx,uconv,dt
   real, intent(out) :: uac(np),utc(np)
   integer, intent(in), optional :: smearing_method
   integer :: method,nbatch,it,ib,ic,b,p,p0
   logical :: use_gpu
   real :: eps_si,r_si(nrchords),c_si(nrchords)
   real :: ua_all(nrchords,size(turbines)*nblades),ut_all(nrchords,size(turbines)*nblades)
   real :: tw_all(nrchords,size(turbines)*nblades),pit_all(size(turbines)*nblades)
   integer :: foil_all(nrchords,size(turbines)*nblades)
   real :: uac_all(nrchords,size(turbines)*nblades),utc_all(nrchords,size(turbines)*nblades)
   integer :: nit_all(size(turbines)*nblades)
   real :: res_all(size(turbines)*nblades)

   method=SMEAR_EXPLICIT
   if (present(smearing_method)) method=smearing_method
   if (method/=SMEAR_EXPLICIT .and. method/=SMEAR_ITERATIVE_CPU) &
      error stop 'turbine_smearing_forces: invalid smearing_method (0 or 1)'
   if (active_method>=0 .and. method/=active_method) &
      error stop 'turbine_smearing_forces: cannot switch smearing method mid-run'
   active_method=method
   use_gpu=method==SMEAR_EXPLICIT .and. cuda_smearing_available()

   nbatch=size(turbines)*nblades
   if (np/=nbatch*nrchords .or. size(points)<np) &
      error stop 'turbine_smear_correct_all: inconsistent point count'
   if (nbatch==0) return
   eps_si=epsilon*dx
   r_si=relm*dx
   c_si=chord*dx

   do it=1,size(turbines)
      do ib=1,nblades
         b=(it-1)*nblades+ib
         p0=(b-1)*nrchords+1
         do ic=1,nrchords
            p=p0+ic-1
            if (points(p)%iturb/=it .or. points(p)%iblade/=ib .or. points(p)%ichord/=ic) &
               error stop 'turbine_smear_correct_all: points must be ordered turbine/blade/section'
            ua_all(ic,b)=kin(1,p)*uconv
            ut_all(ic,b)=kin(2,p)*uconv
            tw_all(ic,b)=points(p)%twist
            foil_all(ic,b)=points(p)%foil
            if (foil_all(ic,b)<1) error stop 'turbine_smear_correct_all: invalid foil index'
         enddo
         pit_all(b)=turbines(it)%pitchangle
      enddo
   enddo

#ifdef _CUDA
   if (use_gpu) then
      call smear_gpu_batch(nrchords,nbatch,dt,eps_si,r_si,c_si,ua_all,ut_all, &
           tw_all,foil_all,pit_all,uac_all,utc_all,nit_all,res_all)
   else
#endif
      if (.not.smear_initialized) then
         call turbine_smear_init(size(turbines),nblades,nrchords,r_si,eps_si)
         smear_initialized=.true.
      endif
      do it=1,size(turbines)
         do ib=1,nblades
            b=(it-1)*nblades+ib
            nit_all(b)=0
            res_all(b)=0.0
            call turbine_smear_correct_blade(it,ib,dt,eps_si,r_si,c_si, &
                 tw_all(:,b),pit_all(b),foil_all(:,b),ua_all(:,b),ut_all(:,b), &
                 uac_all(:,b),utc_all(:,b),nit_all(b),res_all(b))
         enddo
      enddo
#ifdef _CUDA
   endif
#endif

   do b=1,nbatch
      p0=(b-1)*nrchords+1
      uac(p0:p0+nrchords-1)=uac_all(:,b)/uconv
      utc(p0:p0+nrchords-1)=utc_all(:,b)/uconv
   enddo

   if (itimestep==1) then
      if (use_gpu) then
         write(*,'(a,f8.3,a,i4)') &
              'NW explicit GPU: epsilon=',eps_si,' m, passes=',nit_all(1)
      else
         write(*,'(a,f8.3,a,i5,a,es12.4)') &
              'NW iterative CPU: epsilon=',eps_si,' m, iterations=',nit_all(1), &
              ', residual=',res_all(1)
      endif
   endif
end subroutine turbine_smear_correct_all

logical function cuda_smearing_available()
#ifdef _CUDA
   cuda_smearing_available=.true.
#else
   cuda_smearing_available=.false.
#endif
end function cuda_smearing_available

end module m_turbine_smearing_forces
