!     Last change:  R    25 May 2008    5:55 pm
!***********************************************************************
!                            MAIN PROGRAM                              *
!----------------------------------------------------------------------*
!        file: EL1D1.for                                               *
!     created: August 2001                                             *
!    includes: EL1D2.for, SOLVER.for                                   *
!       input: none                                                    *
!       notes: 1d, neutral stratification with E-epsiolon-tau closure  *
!----------------------------------------------------------------------*
!             psi(j,1) = u (j) mean velocity                           *
!             psi(j,2) = v (j) mean velocity                           *
!             psi(j,3) = t (j) potential temperature                   *
!             psi(j,4) = q (j) specific humidity                       *
!             psi(j,5) = qi(j) icewater mixing ratio                   *
!             psi(j,6) = e (j) turbulent kinetic energy (TKE)          *
!----------------------------------------------------------------------*
!  ni   -  number of vertical grid points for soil temperature model   *
!  nj   -  number of vertical grid points for PBL model                *
!  nv   -  number of variables                                         *
!  zm(j)-  mean varable nodes coordinates (u, v, t, q & qi)            *
!  zt(j)-  turbulent quantities (e, ep, uw, vw, wt, wq, wqi, km & kh)  *
!***********************************************************************

PROGRAM ABL

  use omp_lib
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_io
  use surface_flux_tiling, only: integrate_surface_mosaic, prescribed_ice_pulse
  use physics_vars, only: ztop, rlb, ct_atmos
  use wind_nudging, only: bl_relative_ugvg, canonical_tile_fractions, max_active_bl, &
      era5_sample, hydrostatic_profile, stress_bl_height, era5_reference_pressure, mean_active_bl, &
      filtered_forcing_height, default_nudge_in_bl_hours, default_nudge_above_bl_hours, q2m_tau_seconds

  !-------------! Inputs needed are:
  !.  albedo - Surface albedo
  !. t850    - Temperature at 850hPa for nudging the top of the ABL [K]
  !.  Ug     - U wind speed at top of ABL model (850hPa) taken from ERA5 [m/s]
  !.  Vg     - V wind speed at top of ABL model (850hPa) taken from ERA5 [m/s]
  !.  lw     - Net Longwave at the surface, taken from ERA5
  !.  sw     - Net Shortwave at the surface, taken from ERA5
  !.  slon   - Solar longitude [Degrees] - I don't know how you count this in NeXtSIM - (day_number/365.25)*360? 
  !.  semis  - Surface emissivity 
  !.  rlat   - latitude [degrees]
  !     z0   - Roughness length for momentum [m]
  !.    taur - Aerosol Optical Depth at the surface 
  !     p0   - Surface pressure [hPa]
  !.    q0   - Initial surface specific humidity [kg/kg]
  !.    t0   - Initial 2m air temperature [K]
  !.    ds   - Length of time step [s]
  !     ha   - Hour angle in radians (See commented-out calculation of this below)
  !.    jd   - Julian day - this is used to calculate the TOA solar radiation
  !------------------------------------------------------------
  ! + nj,nv,dedzm,dedzt,zm,zt,u,v,t,q,qi,e,ep,uw,vw,wt,wq,wqi,km,kh,ustar from the initialisation files
  !------------------------------------------------------------

  IMPLICIT none
  INTEGER nj,nv,ni,ncat,n_surf_cat
  PARAMETER(nj=31,nv=6) !,ni=15) !,n_surf_cat=3) n_surf_cat now set in namelist, as is ni
!  PARAMETER(nj=31,nv=6,ni=11)

  INTEGER, PARAMETER :: dbl=8

  INTEGER :: tid

  ! integer :: time_start, time_finish, count_rate
  ! real :: time_elapsed
  ! TODO: Read nj in from namelist

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Time information
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  type(datetime) :: time, next_time, time0, time1, ERA_time
  type(timedelta) :: dt, merge_dt

  ! Variables for the three dimensional model
  ! Grid points of the model are in a 2D array
  ! Everything here's allocatable as we read in the grid description and
  ! then decide the size.

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Grid information
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  INTEGER :: ngr, mgr, igr, jgr, land_value
  INTEGER :: ngr, mgr, land_value
  INTEGER, DIMENSION(:,:), ALLOCATABLE :: mask
  REAL, DIMENSION(:,:), ALLOCATABLE :: rlat, rlon
  REAL, DIMENSION(nj) :: zm, zt, dedzm, dedzt

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Inputs from forcing files
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! First are nudging values at 850 hPA
  TYPE(input_var) :: u850_now,v850_now,t850_now,sdlw_now,sdsw_now, q2m_now, d2m_now
!  TYPE(input_var) :: ntlw_now,ntsw_now,mslhf_now,msshf_now
  TYPE(input_var) :: u850_next,v850_next,t850_next,sdlw_next,sdsw_next, q2m_next, d2m_next
!  TYPE(input_var) :: ntlw_next,ntsw_next,mslhf_next,msshf_next
  TYPE(input_var) :: sic_now,sit_now, snt_now, sic_next,sit_next, snt_next ! From nextsim
  TYPE(input_var) :: sst_now,sst_next
  TYPE(input_var) :: sic_init, sit_init, snt_init, sic2_init, sit2_init, snt2_init ! Currently from nextsim or ERA5
!  REAL :: u850, v850, t850, sdlw, sdsw, q2m, q1, q2 !, ntlw, ntsw,mslhf,msshf
  REAL :: sdlw, sdsw, q2m, q1, q2 !, ntlw, ntsw,mslhf,msshf
  REAL, DIMENSION(:,:,:), ALLOCATABLE :: sic, sit, snt !for conductive heat flux
!  REAL, DIMENSION(:,:), ALLOCATABLE :: Tsurf, sst !for conductive heat flux
  REAL, DIMENSION(:,:), ALLOCATABLE :: sst !for conductive heat flux
  TYPE(input_var) :: u700_now, u750_now, u775_now, u800_now, u825_now, u875_now
  TYPE(input_var) :: u900_now, u925_now, u950_now, u975_now, u1000_now
  TYPE(input_var) :: v700_now, v750_now, v775_now, v800_now, v825_now, v875_now
  TYPE(input_var) :: v900_now, v925_now, v950_now, v975_now, v1000_now
  TYPE(input_var) :: t700_now, t750_now, t775_now, t800_now, t825_now, t875_now
  TYPE(input_var) :: t900_now, t925_now, t950_now, t975_now, t1000_now
  TYPE(input_var) :: u700_next, u750_next, u775_next, u800_next, u825_next, u875_next
  TYPE(input_var) :: u900_next, u925_next, u950_next, u975_next, u1000_next
  TYPE(input_var) :: v700_next, v750_next, v775_next, v800_next, v825_next, v875_next
  TYPE(input_var) :: v900_next, v925_next, v950_next, v975_next, v1000_next
  TYPE(input_var) :: t700_next, t750_next, t775_next, t800_next, t825_next, t875_next
  TYPE(input_var) :: t900_next, t925_next, t950_next, t975_next, t1000_next
!  REAL :: u700, u750, u775, u800, u825, u875, u900, u925, u950, u975, u1000
!  REAL :: v700, v750, v775, v800, v825, v875, v900, v925, v950, v975, v1000
!  REAL :: t700, t750, t775, t800, t825, t875, t900, t925, t950, t975, t1000
  ! Then surface fields: Mean surface downward long-wave radiation
  ! flux; Mean surface downward short-wave radiation flux, surface
  ! pressure, specific humidity at surface, and temperature at surface
  TYPE(input_var) :: p0, p0_next, q0, t0, d0
  CHARACTER(len=4) :: pressure_year
  CHARACTER(len=3) :: pressure_var
  LOGICAL :: sp_exists
  REAL :: ps_forcing, ps_init, q_init_rh, fnqs, sampled, init_u, init_v, best_dist, surface_qsat
  REAL :: p_initial(nj)
  INTEGER :: k_init
  EXTERNAL fnqs,surface_qsat
  ! REAL :: u850_init_HR, v850_init_HR, t850_init_HR, sdlw_init_HR, sdsw_init_HR

  ! u, v and t at the following pressure levels:
  ! 700,750,775,800,825,850,875,900,925,950,975,1000
  REAL, DIMENSION(:,:,:), ALLOCATABLE:: u_hPa, v_hPa, t_hPa
  INTEGER nplev !,np, Location
  PARAMETER(nplev=12)
!  REAL hPa(nplev)
  REAL, DIMENSION(:,:,:,:), ALLOCATABLE:: dedzs,tsoil,zsoil
  REAL, DIMENSION(:,:,:), ALLOCATABLE:: dzeta, ct_ice, z0, albedo, semis
  REAL, DIMENSION(:), ALLOCATABLE:: const_z0 ! a) set to a number definitely bigger than ncat! b) This might change to an input file if mxn
  REAL, DIMENSION(:,:,:), ALLOCATABLE:: gflux, lw_net, sw_net, h0, e0
  REAL, DIMENSION(nplev) :: zp 

  REAL, DIMENSION(:,:,:), ALLOCATABLE:: u_Pa_to_z, v_Pa_to_z
  REAL, DIMENSION(:,:), ALLOCATABLE :: u_era_tile, v_era_tile

  INTEGER :: repeat_forcing, loaded_already, mooring_or_superice
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Prognostic variables
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Full column
  ! REAL(KIND=4), DIMENSION(:,:,:), ALLOCATABLE :: &
  REAL, DIMENSION(:,:,:), ALLOCATABLE :: &
    u, v, t, q, qi, e, ep, uw, vw, wt, wq, wqi, km, kh, p, tld, qold, qiold, theta

  ! Surface only
  ! REAL(KIND=4), DIMENSION(:,:), ALLOCATABLE :: albedo, ustar, semis, z0, taur
  REAL, DIMENSION(:,:), ALLOCATABLE :: ustar,taur,blht,rif_blht,blht_max

  REAL, DIMENSION(:,:,:,:), ALLOCATABLE :: &
   u_each_cat,v_each_cat,t_each_cat,q_each_cat,qi_each_cat,e_each_cat,ep_each_cat,uw_each_cat,vw_each_cat,wt_each_cat, &
    wq_each_cat, wqi_each_cat, km_each_cat, kh_each_cat, p_each_cat,tld_each_cat
  REAL, DIMENSION(:,:,:), ALLOCATABLE :: blht_each_cat, rif_blht_each_cat, ustar_each_cat, ice_snow_thick
  REAL, DIMENSION(:), ALLOCATABLE :: &
   u_sum_cat,v_sum_cat,t_sum_cat,q_sum_cat,qi_sum_cat,e_sum_cat,ep_sum_cat,uw_sum_cat,vw_sum_cat,wt_sum_cat, &
    wq_sum_cat, wqi_sum_cat, km_sum_cat, kh_sum_cat, p_sum_cat,tld_sum_cat
  REAL :: blht_sum_cat, rif_blht_sum_cat, ustar_sum_cat
  REAL :: area_conc
  REAL, ALLOCATABLE :: tile_fraction(:)
  LOGICAL :: fractions_ok
  INTEGER :: do_merge_columns, do_tiling, merge_seconds, do_si_coupling, use_d2m, do_si_ics, nudge_q2m, nudge_level, read_sst
  INTEGER :: surface_tiling_mode, tile_first, tile_last
  REAL, ALLOCATABLE :: mosaic_fraction(:)
  REAL :: nudge_above_bl, nudge_in_bl, fac_perc_per_min, fac_to_increment
  REAL :: wind_transition_m, blht_raw
  REAL :: ug_ref_offset_m, ug_column, vg_column
  REAL :: ug_p_ref, ug_z_ref, z_extra
  LOGICAL :: reference_ok
  INTEGER :: ug_proxy_status
  REAL, PARAMETER :: era5_plev(12) = &
    [1000.,975.,950.,925.,900.,875.,850.,825.,800.,775.,750.,700.]
  REAL, DIMENSION(:,:), ALLOCATABLE :: ug_proxy_out, vg_proxy_out
  REAL, DIMENSION(:,:), ALLOCATABLE :: ug_ref_z_out, ug_ref_p_out, ug_status_out
  REAL, DIMENSION(:), ALLOCATABLE :: p_proxy
  REAL, ALLOCATABLE :: t_era_tile(:,:), rate_uv_tile(:,:), rate_t_tile(:,:), rate_v_tile(:,:)
  REAL, ALLOCATABLE :: du_tile(:,:), dv_tile(:,:), dt_tile(:,:), wind_constraint_tile(:,:), constraint_v_tile(:,:)
  REAL, ALLOCATABLE :: t_era_out(:,:,:), rate_uv_out(:,:,:), rate_t_out(:,:,:), rate_v_out(:,:,:), p_ref_out(:,:,:)
  REAL, ALLOCATABLE :: du_out(:,:,:), dv_out(:,:,:), dt_out(:,:,:), wind_constraint_out(:,:,:), constraint_v_out(:,:,:)
  REAL, ALLOCATABLE :: bl_used(:,:), trans_used(:,:), tke_bl_out(:,:)
  REAL, ALLOCATABLE :: tke_bl_tile(:)
  REAL, ALLOCATABLE :: stress_bl_out(:,:)
  REAL, ALLOCATABLE :: tke_bl_by_cat(:,:,:), ri_bl_by_cat(:,:,:), stress_bl_by_cat(:,:,:)
  REAL, ALLOCATABLE :: tke_bl_max_out(:,:), ri_bl_max_out(:,:), stress_bl_max_out(:,:)
  CHARACTER(len=1) :: bl_cat_id
  INTEGER :: nudge_grad
  INTEGER :: print_out
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Output files
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  type(output_file) :: init_cond, srfv_all, Turb, Met, Met_SI1, Met_SI2, Met_SI3, srfv_balance, ice_layers, ERA_vals

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Misc internal variables
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  INTEGER :: jm, jh, jd, hr_out, mnt_out, m, n, nmts, n_si, n_si2
  INTEGER :: mnt_out_ds
  INTEGER :: ds
  INTEGER :: merge_ds, merge_cnt
  CHARACTER(LEN=256) :: fname, lon_name, lat_name, mask_name
  CHARACTER(LEN=256) :: si_ics_ftype, seaice_ics_dir, forcing_dir
  REAL :: ha, tint
!  INTEGER, PARAMETER :: hoursec = 86400
  INTEGER, PARAMETER :: hoursec = 3600
  REAL, PARAMETER :: pi=4.*ATAN(1.)
  REAL(KIND=4) :: slon

  INTEGER :: s_year,s_month,s_day,s_hour,e_year, e_month, e_day,e_hour, timestep
  REAL, DIMENSION(:), ALLOCATABLE :: const_sic_init, const_sit_init, const_snt_init, const_ct_ice
  REAL, DIMENSION(:), ALLOCATABLE :: const_albedo, const_semis, sic_before

  REAL :: q0_val

  INTEGER :: time_c, time_cr, time_cm, elapsed_days

!  REAL :: height_hPa
 
  ! Read basic namelist
  namelist /grid_info/ fname, lon_name, lat_name, mask_name, land_value 
  namelist /time_info/ s_year, s_month, s_day, s_hour, e_year, e_month, e_day, e_hour, timestep, mnt_out, hr_out 
  namelist /merge_info/ do_tiling, merge_seconds, n_surf_cat, surface_tiling_mode
  namelist /seaice_info/ ni, do_si_coupling, do_si_ics, seaice_ics_dir, si_ics_ftype, read_sst 
  namelist /forcing_info/ forcing_dir, repeat_forcing, use_d2m, nudge_q2m, nudge_level, &
          nudge_above_bl, nudge_in_bl, nudge_grad, &
          wind_transition_m, ug_ref_offset_m
  namelist /constants_info/ ztop, rlb, ct_atmos, const_ct_ice, const_z0, &
          const_sic_init, const_sit_init, const_snt_init, const_albedo, const_semis
  namelist /debug_info/ print_out

  ! Defaults apply when the namelist omits these entries.
  surface_tiling_mode=0 ! 0=legacy, 1=common ABL, 2=matched independent ABLs
  nudge_in_bl=default_nudge_in_bl_hours
  nudge_above_bl=default_nudge_above_bl_hours
  wind_transition_m = 400.0
  ug_ref_offset_m = 200.0
  open(unit=10, file='setup_info.nml', status='old')
  read(10, nml=grid_info)
  read(10, nml=time_info)
  read(10, nml=merge_info)
  read(10, nml=seaice_info)
  read(10, nml=forcing_info)

  if (n_surf_cat < 1 .or. n_surf_cat > 3) error stop 'Supported category count is 1 to 3'
  ALLOCATE(const_z0(n_surf_cat))
  ALLOCATE(const_ct_ice(n_surf_cat))
  ALLOCATE(const_sic_init(n_surf_cat))
  ALLOCATE(const_sit_init(n_surf_cat))
  ALLOCATE(const_snt_init(n_surf_cat))
  ALLOCATE(const_albedo(n_surf_cat))
  ALLOCATE(const_semis(n_surf_cat))

  read(10, nml=constants_info)
  read(10, nml=debug_info)

  close(10)
  if (.not.ieee_is_finite(nudge_in_bl) .or. .not.ieee_is_finite(nudge_above_bl)) &
    error stop 'Invalid relaxation times'
  if (nudge_above_bl.le.0. .or. nudge_in_bl.le.0. .or. &
      wind_transition_m.le.0. .or. ug_ref_offset_m.le.0.) &
    stop 'Relaxation times, transition width and UG offset must be positive'
  if (nudge_in_bl < nudge_above_bl) error stop 'BL relaxation must be weaker than aloft'
  print *, 'U/V/T relaxation times (hours), ABL/free atmosphere:',nudge_in_bl,nudge_above_bl
  if (nudge_q2m==1) print *, 'Separate q2m relaxation time (hours):',q2m_tau_seconds/3600.
  if (timestep <= 0 .or. timestep > 3600) error stop 'Invalid timestep'
  if (mnt_out <= 0 .or. hr_out <= 0) error stop 'Invalid output interval'
  if (mod(mnt_out*60,timestep) /= 0) error stop 'Output interval must be a multiple of timestep'
  if (ni < 3 .or. nj < 4 .or. ztop <= 0. .or. rlb <= 0. .or. ct_atmos <= 0.) &
    error stop 'Invalid vertical grid'
  if (any(.not.ieee_is_finite(const_sic_init)) .or. any(const_sic_init < 0.) .or. &
      any(const_sic_init > 1.)) error stop 'Invalid prescribed SIC'
  if (any(.not.ieee_is_finite(const_sit_init)) .or. any(.not.ieee_is_finite(const_snt_init)) .or. &
      any(const_sit_init < 0.) .or. any(const_snt_init < 0.)) error stop 'Invalid ice/snow thickness'
  if (any(const_z0 <= 0.) .or. any(const_ct_ice <= 0.)) error stop 'Invalid roughness/grid stretching'
  if (do_tiling /= 0 .and. n_surf_cat < 2) error stop 'Tiling requires ice and water categories'
  if (do_tiling == 0 .and. do_si_ics /= 1) error stop 'Single-column mode requires prescribed surface (do_si_ics=1)'
  if (surface_tiling_mode<0 .or. surface_tiling_mode>2) error stop 'Invalid surface_tiling_mode (0,1,2)'
  if (surface_tiling_mode/=0) then
    if ((do_tiling/=0 .and. do_tiling/=1) .or. merge_seconds/=-1) &
      error stop 'Flux-first modes require do_tiling=0 or 1 and merge_seconds=-1'
    if (do_tiling==0 .and. n_surf_cat/=1) &
      error stop 'Flux-first single-column mode requires n_surf_cat=1'
    if (do_si_coupling/=-1 .or. do_si_ics<1 .or. do_si_ics>3) &
      error stop 'Flux-first modes require prescribed thickness: do_si_coupling=-1, do_si_ics=1, 2 or 3'
    if (do_si_ics==3) then
      if (abs(sum(const_sic_init)-1.)>1.e-6) error stop 'Experiment 3 fractions must sum to one'
      if (const_sic_init(1)+const_sic_init(n_surf_cat)>0. .and. &
          const_sit_init(1)+const_snt_init(1)<=1.e-8) &
        error stop 'Experiment 3 requires positive ice thickness in category 1'
    endif
  endif
  select case(surface_tiling_mode)
  case(0)
    print *, 'Atmosphere configuration: LEGACY (merge_seconds=',merge_seconds,')'
  case(1)
    print *, 'Atmosphere configuration: CONVENTIONAL_TILING (one common ABL, aggregated surface fluxes)'
  case(2)
    print *, 'Atmosphere configuration: MATCHED_INDEPENDENT (one ABL per active tile, same flux coupling)'
  end select
  ! Shared mutable legacy physics state: do not allow unsafe multithreading.
  call omp_set_dynamic(.false.)
  call omp_set_num_threads(1)

  ! Initialization parameters (for compatibility with REAL*8 in function)
  !REAL(KIND=dbl) :: u_in, v_in, p_in, q_in, t_in
  !! Now read in namelist
  ! mnt_out = 10 !5
  ! hr_out = 1

  ! do_tiling = 0 ! This is for if we want to tile the output or not

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Initialise the grid
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! TODO: These four parameters should be read from a namelist
  !fname = "/cluster/projects/nn9878k/hregan/ABL/data/grid.nc"
  !lon_name = "plon"
  !lat_name = "plat"
  !mask_name = "mask"

  ! CALL system_clock(time_c, time_cr, time_cm)
  ! print *, "HCR time start: ",time_c, time_cr, time_cm
  CALL read_grid(fname, lon_name, lat_name, mask_name, mgr, ngr, rlon, rlat, mask)

  ! CALL system_clock(time_c, time_cr, time_cm)
  ! print *, "HCR time after read grid: ", time_c, time_cr, time_cm

  print *, "Read ", fname
  print *, "mgr = ", mgr
  print *, "ngr = ", ngr

  print *, "maxval(rlon) = ", maxval(rlon), "minval(rlon) = ", minval(rlon)
  print *, "maxval(rlat) = ", maxval(rlat), "minval(rlat) = ", minval(rlat)

  ! TODO: Time information from namelist
  ! time0 = datetime(2007,01,01)
  ! time1 = datetime(2007,01,01)
  ! dt = timedelta(seconds=10)
  time0 = datetime(s_year,s_month,s_day,s_hour)
  time1 = datetime(e_year,e_month,e_day,e_hour)
  dt = timedelta(seconds=timestep)
  ds = dt%getSeconds()
  nmts = hoursec/ds
  print *, "eventually will have this number of minutes run ",nmts
  if ( mod(hoursec,ds) .ne. 0 ) then
    stop "There must be an integer number of time steps in the hour."
  endif
  time = time0
  ERA_time = time0
  print *, "start and end:",s_year,"-",e_month,"-",s_day,"h",s_hour," to ",e_year,"-",e_month,"-",e_day,"h",e_hour

  if (merge_seconds.gt.0) then
    merge_dt=timedelta(seconds=merge_seconds)
    merge_ds=merge_dt%getSeconds()
  else
    merge_ds=merge_seconds ! This means it will never be equal to merge_cnt, since merge_cnt is positive
  endif
  merge_cnt=0
  
  if (do_tiling.eq.0) then
    ncat = 1 ! check this works...
  else
    ncat = n_surf_cat
  endif

  if (print_out.eq.1) then
      print *, "about to allocate arrays"
  endif

  !===================Allocate arrays
  ALLOCATE(ustar(mgr,ngr))
  ALLOCATE(taur, blht, rif_blht, blht_max, sst, mold = ustar)
  ALLOCATE(ug_proxy_out,vg_proxy_out,ug_ref_z_out,ug_ref_p_out, &
           ug_status_out,mold=ustar)
  ug_proxy_out=-9999.
  vg_proxy_out=-9999.
  ug_ref_z_out=-9999.
  ug_ref_p_out=-9999.
  ug_status_out=-9999.
  ALLOCATE(z0(mgr,ngr,ncat)) !! NEW
  ALLOCATE(albedo, semis, ct_ice, dzeta, sit, sic, snt, mold = z0) !! NEW
  ALLOCATE(tld(mgr,ngr,nj))
  ALLOCATE(u, v, t, q, qi, e, ep, uw, vw, wt, wq, wqi, km, kh, p, qold, qiold, &
    theta, mold = tld)

  ALLOCATE(u_each_cat(mgr,ngr,nj,ncat))
  ALLOCATE(v_each_cat,t_each_cat,q_each_cat,qi_each_cat,e_each_cat,ep_each_cat,uw_each_cat,vw_each_cat,wt_each_cat, &
    wq_each_cat, wqi_each_cat, km_each_cat, kh_each_cat, p_each_cat,tld_each_cat, mold = u_each_cat)
  ALLOCATE(u_sum_cat(nj))
  ALLOCATE(v_sum_cat,t_sum_cat,q_sum_cat,qi_sum_cat,e_sum_cat,ep_sum_cat,uw_sum_cat,vw_sum_cat, &
    wt_sum_cat,wq_sum_cat,wqi_sum_cat,km_sum_cat,kh_sum_cat,p_sum_cat,tld_sum_cat,mold=u_sum_cat)
  ALLOCATE(blht_each_cat(mgr,ngr,ncat))
  ALLOCATE(rif_blht_each_cat,ustar_each_cat,ice_snow_thick,mold=blht_each_cat)
  ALLOCATE(tke_bl_by_cat,ri_bl_by_cat,stress_bl_by_cat,mold=blht_each_cat)
  blht_each_cat = -1.; rif_blht_each_cat=-1.
  tke_bl_by_cat=-9999.; ri_bl_by_cat=-9999.; stress_bl_by_cat=-9999.

  ALLOCATE(t_hPa(mgr,ngr,nplev))
  ALLOCATE(u_hPa,v_hPa,mold=t_hPa)

  ALLOCATE(u_Pa_to_z(mgr,ngr,nj))
  ALLOCATE(v_Pa_to_z,t_era_out,rate_uv_out,rate_t_out,du_out,dv_out,dt_out,wind_constraint_out, &
           rate_v_out,constraint_v_out,p_ref_out,mold=u_Pa_to_z)
  ALLOCATE(bl_used,trans_used,tke_bl_out,stress_bl_out,mold=ustar)
  ALLOCATE(tke_bl_max_out,ri_bl_max_out,stress_bl_max_out,mold=ustar)
  tke_bl_max_out=-9999.; ri_bl_max_out=-9999.; stress_bl_max_out=-9999.
  blht=-9999.; rif_blht=-9999.
  t_era_out=-9999.; rate_uv_out=0.; rate_t_out=0.; wind_constraint_out=0.
  rate_v_out=0.; constraint_v_out=0.; p_ref_out=-9999.
  du_out=0.; dv_out=0.; dt_out=0.
  bl_used=-9999.; trans_used=-9999.; tke_bl_out=-9999.; stress_bl_out=-9999.

  ALLOCATE(dedzs(mgr,ngr,ni,ncat))
  ALLOCATE(tsoil,zsoil,mold=dedzs)

  ALLOCATE(gflux(mgr,ngr,ncat))
  ALLOCATE(lw_net,sw_net,h0,e0,mold=gflux)
  gflux=-9999.; lw_net=-9999.; sw_net=-9999.; h0=-9999.; e0=-9999.

  ALLOCATE(sic_before(ncat),tile_fraction(ncat))

  if (print_out.eq.1) then
      print *, "allocated arrays"
  endif

  ! Initialise input files and read initial field
  ! example code for p0
  ! Initial conditions
  write(pressure_year,'(I4.4)') s_year
  inquire(file=trim(forcing_dir)//'/ERA5_sp_y'//pressure_year//'.nc',exist=sp_exists)
  pressure_var='msl'
  if (sp_exists) pressure_var='sp'
  print *, 'Surface pressure forcing variable: ',trim(pressure_var)
  if (.not.sp_exists) print *, 'Using MSL as surface pressure approximation over ocean'
  call p0%init(trim(pressure_var),forcing_dir, rlon, rlat, time0, "ERA")
  call p0_next%init(trim(pressure_var),forcing_dir, rlon, rlat, time0, "ERA")
  call t0%init("t2m",forcing_dir, rlon, rlat, time0, "ERA")
  if (use_d2m.eq.1) then
      call d0%init("d2m",forcing_dir, rlon, rlat, time0, "ERA")
  else
      call q0%init("q2m",forcing_dir, rlon, rlat, time0, "ERA")
  endif

  if (print_out.eq.1) then
      print *, "initial conditions p0, t0, d0 done"
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
  endif

!  hPa(1)=700.
!  hPa(2)=750.
!  hPa(3)=775.
!  hPa(4)=800.
!  hPa(5)=825.
!  hPa(6)=850.
!  hPa(7)=875.
!  hPa(8)=900.
!  hPa(9)=925.
!  hPa(10)=950.
!  hPa(11)=975.
!  hPa(12)=1000.

  zp = (/ 1000.,975.,950.,925.,900.,875.,850.,825.,800.,775.,750.,700. /)

  ! Time dependent forcing
  if (print_out.eq.1) then
      print *, "about to read in ERA5 pressure levels"
  endif
  call u850_now%init("u850", forcing_dir, rlon, rlat, time0, "ERA")
  if (print_out.eq.1) then
      print *, "u850 now done"
  endif
  call u850_next%init("u850", forcing_dir, rlon, rlat, time0, "ERA")
  if (print_out.eq.1) then
      print *, "u850 next done"
  endif

  call v850_now%init("v850", forcing_dir, rlon, rlat, time0, "ERA")
  call v850_next%init("v850", forcing_dir, rlon, rlat, time0, "ERA")

  call t850_now%init("t850", forcing_dir, rlon, rlat, time0, "ERA")
  call t850_next%init("t850", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 700"
  endif
  call u700_now%init("u700", forcing_dir, rlon, rlat, time0, "ERA")
  call u700_next%init("u700", forcing_dir, rlon, rlat, time0, "ERA")
  call v700_now%init("v700", forcing_dir, rlon, rlat, time0, "ERA")
  call v700_next%init("v700", forcing_dir, rlon, rlat, time0, "ERA")
  call t700_now%init("t700", forcing_dir, rlon, rlat, time0, "ERA")
  call t700_next%init("t700", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 750"
  endif
  call u750_now%init("u750", forcing_dir, rlon, rlat, time0, "ERA")
  call u750_next%init("u750", forcing_dir, rlon, rlat, time0, "ERA")
  call v750_now%init("v750", forcing_dir, rlon, rlat, time0, "ERA")
  call v750_next%init("v750", forcing_dir, rlon, rlat, time0, "ERA")
  call t750_now%init("t750", forcing_dir, rlon, rlat, time0, "ERA")
  call t750_next%init("t750", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 775"
  endif
  call u775_now%init("u775", forcing_dir, rlon, rlat, time0, "ERA")
  call u775_next%init("u775", forcing_dir, rlon, rlat, time0, "ERA")
  call v775_now%init("v775", forcing_dir, rlon, rlat, time0, "ERA")
  call v775_next%init("v775", forcing_dir, rlon, rlat, time0, "ERA")
  call t775_now%init("t775", forcing_dir, rlon, rlat, time0, "ERA")
  call t775_next%init("t775", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 800"
  endif
  call u800_now%init("u800", forcing_dir, rlon, rlat, time0, "ERA")
  call u800_next%init("u800", forcing_dir, rlon, rlat, time0, "ERA")
  call v800_now%init("v800", forcing_dir, rlon, rlat, time0, "ERA")
  call v800_next%init("v800", forcing_dir, rlon, rlat, time0, "ERA")
  call t800_now%init("t800", forcing_dir, rlon, rlat, time0, "ERA")
  call t800_next%init("t800", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 825"
  endif
  call u825_now%init("u825", forcing_dir, rlon, rlat, time0, "ERA")
  call u825_next%init("u825", forcing_dir, rlon, rlat, time0, "ERA")
  call v825_now%init("v825", forcing_dir, rlon, rlat, time0, "ERA")
  call v825_next%init("v825", forcing_dir, rlon, rlat, time0, "ERA")
  call t825_now%init("t825", forcing_dir, rlon, rlat, time0, "ERA")
  call t825_next%init("t825", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 875"
  endif
  call u875_now%init("u875", forcing_dir, rlon, rlat, time0, "ERA")
  call u875_next%init("u875", forcing_dir, rlon, rlat, time0, "ERA")
  call v875_now%init("v875", forcing_dir, rlon, rlat, time0, "ERA")
  call v875_next%init("v875", forcing_dir, rlon, rlat, time0, "ERA")
  call t875_now%init("t875", forcing_dir, rlon, rlat, time0, "ERA")
  call t875_next%init("t875", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 900"
  endif
  call u900_now%init("u900", forcing_dir, rlon, rlat, time0, "ERA")
  call u900_next%init("u900", forcing_dir, rlon, rlat, time0, "ERA")
  call v900_now%init("v900", forcing_dir, rlon, rlat, time0, "ERA")
  call v900_next%init("v900", forcing_dir, rlon, rlat, time0, "ERA")
  call t900_now%init("t900", forcing_dir, rlon, rlat, time0, "ERA")
  call t900_next%init("t900", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 925"
  endif
  call u925_now%init("u925", forcing_dir, rlon, rlat, time0, "ERA")
  call u925_next%init("u925", forcing_dir, rlon, rlat, time0, "ERA")
  call v925_now%init("v925", forcing_dir, rlon, rlat, time0, "ERA")
  call v925_next%init("v925", forcing_dir, rlon, rlat, time0, "ERA")
  call t925_now%init("t925", forcing_dir, rlon, rlat, time0, "ERA")
  call t925_next%init("t925", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 950"
  endif
  call u950_now%init("u950", forcing_dir, rlon, rlat, time0, "ERA")
  call u950_next%init("u950", forcing_dir, rlon, rlat, time0, "ERA")
  call v950_now%init("v950", forcing_dir, rlon, rlat, time0, "ERA")
  call v950_next%init("v950", forcing_dir, rlon, rlat, time0, "ERA")
  call t950_now%init("t950", forcing_dir, rlon, rlat, time0, "ERA")
  call t950_next%init("t950", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 975"
  endif
  call u975_now%init("u975", forcing_dir, rlon, rlat, time0, "ERA")
  call u975_next%init("u975", forcing_dir, rlon, rlat, time0, "ERA")
  call v975_now%init("v975", forcing_dir, rlon, rlat, time0, "ERA")
  call v975_next%init("v975", forcing_dir, rlon, rlat, time0, "ERA")
  call t975_now%init("t975", forcing_dir, rlon, rlat, time0, "ERA")
  call t975_next%init("t975", forcing_dir, rlon, rlat, time0, "ERA")

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 pressure levels 1000"
  endif
  call u1000_now%init("u1000", forcing_dir, rlon, rlat, time0, "ERA")
  call u1000_next%init("u1000", forcing_dir, rlon, rlat, time0, "ERA")
  call v1000_now%init("v1000", forcing_dir, rlon, rlat, time0, "ERA")
  call v1000_next%init("v1000", forcing_dir, rlon, rlat, time0, "ERA")
  call t1000_now%init("t1000", forcing_dir, rlon, rlat, time0, "ERA")
  call t1000_next%init("t1000", forcing_dir, rlon, rlat, time0, "ERA")

  !! Added by HCR
  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in ERA5 srf"
  endif
  call sdlw_now%init("msdwlwrf", forcing_dir, rlon, rlat, time0, "ERA")
  call sdlw_next%init("msdwlwrf", forcing_dir, rlon, rlat, time0, "ERA")

  call sdsw_now%init("msdwswrf", forcing_dir, rlon, rlat, time0, "ERA")
  call sdsw_next%init("msdwswrf", forcing_dir, rlon, rlat, time0, "ERA")

  if (use_d2m.eq.1) then
      call d2m_now%init("d2m", forcing_dir, rlon, rlat, time0, "ERA")
      call d2m_next%init("d2m", forcing_dir, rlon, rlat, time0, "ERA")
  else
      call q2m_now%init("q2m", forcing_dir, rlon, rlat, time0, "ERA")
      call q2m_next%init("q2m", forcing_dir, rlon, rlat, time0, "ERA")
  endif

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "about to read in init seaice"
  endif
  ! The new offline modes only need the geometry actually selected below.
  ! Preserve the legacy driver's initialization path for mode 0.
  if (surface_tiling_mode==0) then
  call sic_now%init("sic",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  call sit_now%init("sit",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  call snt_now%init("snt",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  call sic_next%init("sic",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  call sit_next%init("sit",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  call snt_next%init("snt",seaice_ics_dir, rlon, rlat, time0,"Moorings")

  call sst_now%init("sst",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  call sst_next%init("sst",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  elseif (do_si_ics==2 .and. read_sst==1) then
    call sst_now%init("sst",seaice_ics_dir, rlon, rlat, time0,"Moorings")
  endif

  if (print_out.eq.1) then
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
      print *, "set up forcings"
  endif

  if (si_ics_ftype == "Moorings") then
      mooring_or_superice = 1
  elseif (si_ics_ftype == "Superice") then
      mooring_or_superice = 1
  else
      mooring_or_superice = 0
  endif
   
  if (do_si_ics.eq.2) then
      if ( mooring_or_superice.eq.1 ) then
          print *, "seaice dir ",seaice_ics_dir
          call sic_init%init("sic",seaice_ics_dir, rlon, rlat, time0,"Moorings")
          call sic_init%read_input(time0, "Moorings")
          print *, "reading sic_init"
          call sit_init%init("sit",seaice_ics_dir, rlon, rlat, time0,"Moorings")
          call sit_init%read_input(time0, "Moorings")
          call snt_init%init("snt",seaice_ics_dir, rlon, rlat, time0,"Moorings")
          call snt_init%read_input(time0, "Moorings")
          if (n_surf_cat.gt.2) then
              if (print_out.eq.1) then
                  print *, "in_surf_cat > 2: reading sic2_init"
              endif
              call sic2_init%init("sic_young",seaice_ics_dir, rlon, rlat, time0,"Moorings")
              call sic2_init%read_input(time0, "Moorings")
              call sit2_init%init("sit_young",seaice_ics_dir, rlon, rlat, time0,"Moorings")
              call sit2_init%read_input(time0, "Moorings")
              call snt2_init%init("snt",seaice_ics_dir, rlon, rlat, time0,"Moorings")
              call snt2_init%read_input(time0, "Moorings")
          endif
      else
          call sic_init%init("siconc", seaice_ics_dir, rlon, rlat, time0, "ERA")
          call sic_init%read_input(time0, "ERA")
          ! WHAT TO DO FOR SNOW???
      endif
  endif

  if (print_out.eq.1) then
      print *, "initialised some"
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
  endif

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Initialisation
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (print_out.eq.1) then
      print *, "reading sic_now"
  endif
  if (surface_tiling_mode==0) then
  call sic_now%read_input(time0, "Moorings")
  if (print_out.eq.1) then
      print *, "read_input some a1"
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
  endif
  call sit_now%read_input(time0, "Moorings")
  if (print_out.eq.1) then
      print *, "read_input some a2"
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
  endif
  call snt_now%read_input(time0, "Moorings")
  if (print_out.eq.1) then
      print *, "read_input some a3"
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
  endif
  endif ! legacy geometry read
  if (read_sst.eq.1 .and. (surface_tiling_mode==0 .or. do_si_ics==2)) then
      call sst_now%read_input(time0, "Moorings")
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
  endif

  slon = (time%yearday()/365.2425)*360
  call p0%read_input(time0, "ERA")
  call t0%read_input(time0, "ERA")
  if (use_d2m.eq.1) then
      call d0%read_input(time0, "ERA")
  else
      call q0%read_input(time0, "ERA")
  endif
  call u1000_now%read_input(time0, "ERA")
  call v1000_now%read_input(time0, "ERA")
  call t1000_now%read_input(time0, "ERA")
  call u975_now%read_input(time0, "ERA")
  call v975_now%read_input(time0, "ERA")
  call t975_now%read_input(time0, "ERA")
  call u950_now%read_input(time0, "ERA")
  call v950_now%read_input(time0, "ERA")
  call t950_now%read_input(time0, "ERA")
  call u925_now%read_input(time0, "ERA")
  call v925_now%read_input(time0, "ERA")
  call t925_now%read_input(time0, "ERA")
  call u900_now%read_input(time0, "ERA")
  call v900_now%read_input(time0, "ERA")
  call t900_now%read_input(time0, "ERA")
  call u875_now%read_input(time0, "ERA")
  call v875_now%read_input(time0, "ERA")
  call t875_now%read_input(time0, "ERA")
  call u850_now%read_input(time0, "ERA")
  call v850_now%read_input(time0, "ERA")
  call t850_now%read_input(time0, "ERA")
  call u825_now%read_input(time0, "ERA")
  call v825_now%read_input(time0, "ERA")
  call t825_now%read_input(time0, "ERA")
  call u800_now%read_input(time0, "ERA")
  call v800_now%read_input(time0, "ERA")
  call t800_now%read_input(time0, "ERA")
  call u775_now%read_input(time0, "ERA")
  call v775_now%read_input(time0, "ERA")
  call t775_now%read_input(time0, "ERA")
  call u750_now%read_input(time0, "ERA")
  call v750_now%read_input(time0, "ERA")
  call t750_now%read_input(time0, "ERA")
  call u700_now%read_input(time0, "ERA")
  call v700_now%read_input(time0, "ERA")
  call t700_now%read_input(time0, "ERA")

  if (print_out.eq.1) then
      print *, "read_inputs before loop begins "
      CALL system_clock(time_c, time_cr, time_cm)
      print *, "HCR time: ", time_c, time_cr, time_cm
  endif

  ! SOILTDM uses the ni value from setup_info.nml.
  ! Do not force ni=3 here; that setting belongs only to a 3-layer scheme.

  ! HCRadd Try initialising all cells of zsoil and tsoil as mask first
  tsoil(:,:,:,:) = land_value
  zsoil(:,:,:,:) = land_value

  do m = 1, mgr
   do n = 1, ngr

    ! Skip the land points
    ! print *, "HCR how is mask here",mask(m,n),m,n    
    if ( mask(m,n) .ne. land_value ) then ! continue

       t_hPa(m,n,1) = t1000_now%get_point(m,n)
       t_hPa(m,n,2) = t975_now%get_point(m,n)
       t_hPa(m,n,3) = t950_now%get_point(m,n)
       t_hPa(m,n,4) = t925_now%get_point(m,n)
       t_hPa(m,n,5) = t900_now%get_point(m,n)
       t_hPa(m,n,6) = t875_now%get_point(m,n)
       t_hPa(m,n,7) = t850_now%get_point(m,n)
       t_hPa(m,n,8) = t825_now%get_point(m,n)
       t_hPa(m,n,9) = t800_now%get_point(m,n)
       t_hPa(m,n,10) = t775_now%get_point(m,n)
       t_hPa(m,n,11) = t750_now%get_point(m,n)
       t_hPa(m,n,12) = t700_now%get_point(m,n)

       u_hPa(m,n,12) = u700_now%get_point(m,n)
       u_hPa(m,n,11) = u750_now%get_point(m,n)
       u_hPa(m,n,10) = u775_now%get_point(m,n)
       u_hPa(m,n,9) = u800_now%get_point(m,n)
       u_hPa(m,n,8) = u825_now%get_point(m,n)
       u_hPa(m,n,7) = u850_now%get_point(m,n)
       u_hPa(m,n,6) = u875_now%get_point(m,n)
       u_hPa(m,n,5) = u900_now%get_point(m,n)
       u_hPa(m,n,4) = u925_now%get_point(m,n)
       u_hPa(m,n,3) = u950_now%get_point(m,n)
       u_hPa(m,n,2) = u975_now%get_point(m,n)
       u_hPa(m,n,1) = u1000_now%get_point(m,n)

       v_hPa(m,n,12) = v700_now%get_point(m,n)
       v_hPa(m,n,11) = v750_now%get_point(m,n)
       v_hPa(m,n,10) = v775_now%get_point(m,n)
       v_hPa(m,n,9) = v800_now%get_point(m,n)
       v_hPa(m,n,8) = v825_now%get_point(m,n)
       v_hPa(m,n,7) = v850_now%get_point(m,n)
       v_hPa(m,n,6) = v875_now%get_point(m,n)
       v_hPa(m,n,5) = v900_now%get_point(m,n)
       v_hPa(m,n,4) = v925_now%get_point(m,n)
       v_hPa(m,n,3) = v950_now%get_point(m,n)
       v_hPa(m,n,2) = v975_now%get_point(m,n)
       v_hPa(m,n,1) = v1000_now%get_point(m,n)

      ! Should this albedo ultimately be affected by the snow?
      ! print *, "future consideration is to include snow albedo"
      ! albedo = frac_sn*albs + frac_pnd*alb_pnd + (1.-frac_sn-frac_pnd)*albi;
      if (ncat.gt.1) then
        do n_si = 1,ncat-1
          albedo(m,n,n_si) = const_albedo(n_si) !0.63 ! Albedo for thick ice (nextsim default)
          semis(m,n,n_si) = const_semis(n_si) !0.996 ! Emissivity of ice, as in nextsim
        enddo
        albedo(m,n,ncat) = const_albedo(ncat) !0.07 ! Albedo for ocean (nextsim default)
        semis(m,n,ncat) = const_semis(ncat) !0.95 ! Emissivity of ocean (J.R.Garratt book: The atmospheric boundary layer, p292)
      else
        albedo(m,n,1) = const_albedo(1) !0.63 ! Albedo for thick ice (nextsim default)
        semis(m,n,1) = const_semis(1) !0.996 ! Emissivity of ice, as in nextsim
      endif

      !!! Hack for now
      do n_si = 1,ncat
        z0(m,n,n_si) = const_z0(n_si) ! this is the surface roughness I believe
      enddo
      ! Now read in sea ice ICs if we want
      if (do_si_ics.eq.1) then
        sst(m,n) = 273.15 + 2. !set to 2 degrees above freezing point
        do n_si = 1,ncat
            sic(m,n,n_si) = const_sic_init(n_si)
            if (ncat.eq.1 .or. n_si.lt.ncat) then
                sit(m,n,n_si) = const_sit_init(n_si)
                snt(m,n,n_si) = const_snt_init(n_si)
            else
                sit(m,n,n_si) = 0.
                snt(m,n,n_si) = 0.
            endif
            ice_snow_thick(m,n,n_si) = sit(m,n,n_si) + snt(m,n,n_si)
        enddo
      elseif (do_si_ics.eq.2) then
        ! If we want to read in ICs from data, need to be more careful. This is quite hard-coded for now!
        ! Quickly set up open water 
        sic(m,n,ncat) = 1. ! Even though we have a list of 3 in the setup file, do this here to make sure that it adds up to 1
        sit(m,n,ncat) = 0.
        snt(m,n,ncat) = 0.
        ice_snow_thick(m,n,ncat) = 0.
        ! Now for the sea ice categories
        sic(m,n,1) = sic_init%get_point(m,n)
        ! First, check that the sea ice concentration is between zero and one (i.e. a value). 
        ! Hack to allow for weird values in smoothing... ONLY FOR NOW!
        if (si_ics_ftype=="Superice") then
          print *, "adjusting sic in case it is out of range: this is for SuperIce only..."
          if ( (sic(m,n,1).lt.0) .AND. (sic(m,n,1).gt.-1) ) then
            sic(m,n,1) = 0
          elseif ( (sic(m,n,1).gt.1) .AND. (sic(m,n,1).lt.2) ) then
            sic(m,n,1) = 1
          endif
        endif

        !!!!!!!!!!!!!!!!!!!!!
        ! HCRadd added a buffer for the interpolation - i.e. correct if weirdish
        ! if ( (m.eq.1).AND.(n.eq.8) ) then
        !     print *, "HCRadd what are sics",sic(m,n,:)
        !     print *, "HCRadd what are sits",sit(m,n,:)
        !     print *, "HCRadd what are snts",snt(m,n,:)
        ! endif
        do n_si = 1,ncat-1
          if ( (sic(m,n,n_si) .gt. 1.0) .AND. (sic(m,n,n_si) .lt. 1.2) ) then
             ! print *, "HCRadd range check max b4",m,n,n_si, sic(m,n,:)
             ! added a buffer for the interpolation
             sic(m,n,n_si) = 1.
             do n_si2 = 1,ncat-1
                 if (n_si.ne.n_si2) then
                     sic(m,n,n_si2) = 0.
                 endif
             enddo
             ! print *, "HCRadd range check max af",m,n,n_si, sic(m,n,:)
          endif
        enddo
        do n_si = 1,ncat-1
          if ( (sic(m,n,n_si) .lt. 0.) .AND. (sic(m,n,n_si) .gt. -0.2) ) then
             ! print *, "HCRadd range check max b4",m,n,n_si, sic(m,n,:)
             ! added a buffer for the interpolation
             sic(m,n,n_si) = 0. !don't worry about not summing to 1 - last ncat takes care of that below
             ! print *, "HCRadd range check max af",m,n,n_si, sic(m,n,:)
          endif
        enddo
        !!!!!!!!!!!!!!!!

        ! scaling. If not, it is land and we don't compute it      
        if ( (sic(m,n,1).ge.0) .AND. (sic(m,n,1).le.1)) then       
          if ( mooring_or_superice.eq.1 ) then
            if (read_sst.eq.1) then
                sst(m,n) = sst_now%get_point(m,n) + 273.15 ! convert from C to K 
            else
                sst(m,n) = 273.15 + 2. !set to 2degrees above freezing point
            endif
            ! Situation 1: one category of sea ice, one of open water
            if (ncat.lt.3) then ! does this apply to one category too? Shouldn't only have ice, there's always an open water
                ! option... but if we want to do the merged category by only running one category, we still treat nextsim input like
                ! this
                if (sic(m,n,1).gt.0) then
                    if (si_ics_ftype=="Superice") then
                      sit(m,n,1) = sit_init%get_point(m,n)
                      snt(m,n,1) = snt_init%get_point(m,n)
                    else
                      sit(m,n,1) = sit_init%get_point(m,n)/sic_init%get_point(m,n)
                      snt(m,n,1) = snt_init%get_point(m,n)/sic_init%get_point(m,n)
                    endif
                else
                    sit(m,n,1) = 0.
                    snt(m,n,1) = 0.
                endif
                ice_snow_thick(m,n,1) = sit(m,n,1) + snt(m,n,1)
                sic(m,n,ncat) = sic(m,n,ncat) - sic(m,n,1)
            elseif (ncat.gt.2) then
                sic(m,n,2) = sic2_init%get_point(m,n)
                sic(m,n,1) = sic_init%get_point(m,n) - sic(m,n,2) ! Important! Remember in nextsim sic = thick plus thin
                if (sic(m,n,1).gt.0) then
                    ! nextsim-specific handling where divide by sic
                    ! For thick category:
                    sit(m,n,1)=(sit_init%get_point(m,n)-sit2_init%get_point(m,n))/(sic_init%get_point(m,n)-sic2_init%get_point(m,n))
                    snt(m,n,1) = snt_init%get_point(m,n)/sic_init%get_point(m,n) ! for now, make same thickness as on thick ice
                    ! open water conc
                    sic(m,n,ncat) = sic(m,n,ncat) - sic(m,n,1)
                else ! there is no thick ice
                    sit(m,n,1) = 0.
                    snt(m,n,1) = 0.
                endif
                if (sic(m,n,2).gt.0) then ! there is young (thin) ice
                    ! For young category:
                    sit(m,n,2) = sit2_init%get_point(m,n)/sic2_init%get_point(m,n)
                    snt(m,n,2) = snt_init%get_point(m,n)/sic_init%get_point(m,n) ! for now, make same thickness as on thick ice
                    ! open water conc
                    sic(m,n,ncat) = sic(m,n,ncat) - sic(m,n,2)
                else
                    sit(m,n,2) = 0.
                    snt(m,n,2) = 0.
                endif
                ice_snow_thick(m,n,1) = sit(m,n,1) + snt(m,n,1)
                ice_snow_thick(m,n,2) = sit(m,n,2) + snt(m,n,2)
                ! print *, "HCR thick1",m,n,sit(m,n,1),snt(m,n,1),ice_snow_thick(m,n,1)
                ! print *, "HCR thick2",m,n,sit(m,n,2),snt(m,n,2),ice_snow_thick(m,n,2)
            elseif (ncat.gt.3) then
                ! in this situation, just loop over remaining categories for inputs from the constants (if any categories left)
                do n_si = 3,ncat-1
                    sit(m,n,n_si) = const_sit_init(n_si)
                    snt(m,n,n_si) = const_snt_init(n_si)
                    sic(m,n,ncat) = sic(m,n,ncat) - sic(m,n,n_si)
                enddo
            endif
          elseif (si_ics_ftype=="ERA") then
            ! In ERA, we only have thickness of 1.5m in reanalysis computation, and no variable output. Use constants set in setup
            sit(m,n,1) = const_sit_init(1)
            snt(m,n,1) = const_snt_init(1)
            ice_snow_thick(m,n,1) = sit(m,n,1) + snt(m,n,1)
            sic(m,n,ncat) = sic(m,n,ncat) - sic(m,n,1)
            if (read_sst.eq.1) then
                sst(m,n) = sst_now%get_point(m,n) + 273.15 ! convert from C to K. This sst is taken from Moorings... 
            else
                sst(m,n) = 273.15 + 2.  !set to two degrees above freezing point for open water
            endif
            if (ncat.gt.2) then
                ! In ERA, we only have one ice category. If we want others, we need nonzero conc in constants and read from there
                do n_si = 2,ncat-1
                    sic(m,n,n_si) = MIN(const_sic_init(n_si),sic(m,n,ncat)) ! Any remaining category conc is limited by OW conc
                    sit(m,n,n_si) = const_sit_init(n_si) 
                    snt(m,n,n_si) = const_snt_init(n_si)
                    ice_snow_thick(m,n,n_si) = sit(m,n,n_si) + snt(m,n,n_si)
                    sic(m,n,ncat) = MAX(0.,MIN(sic(m,n,ncat) - sic(m,n,n_si),1.))
                enddo
            endif
          endif
        else
          mask(m,n) = land_value ! this is in response to the original: if ( (sic(m,n,1).ge.0) .AND. (sic(m,n,1).le.1)) then       
          ! so it means that our sea ice input does not think there is data...
          ! print *, "HCR where mask modified",m,n,sic(m,n,1)
          do n_si = 1,ncat
            sic(m,n,n_si) = land_value
            sit(m,n,n_si) = land_value
            snt(m,n,n_si) = land_value
            tsoil(m,n,:,n_si) = land_value
            zsoil(m,n,:,n_si) = land_value
          enddo      
        endif
      elseif (do_si_ics.eq.3) then
        ! This is a particular case for the paper. Run for 5 days at SIC=100, 1 day at SIC=80, last days at SIC=100  
        ! So do same as for ==1, but correct the sic
        sst(m,n) = 273.15 + 2. !set to 2 degrees above freezing point
        do n_si = 1,ncat
            sic(m,n,n_si) = const_sic_init(n_si)
            if (ncat.eq.1 .or. n_si.lt.ncat) then
                sit(m,n,n_si) = const_sit_init(n_si)
                snt(m,n,n_si) = const_snt_init(n_si)
            else
                sit(m,n,n_si) = 0.
                snt(m,n,n_si) = 0.
            endif
            ice_snow_thick(m,n,n_si) = sit(m,n,n_si) + snt(m,n,n_si)
        enddo
        ! Now, for the EXPERIMENT 03 modification: 
        !    we want columns that are not the first or last to remain the same
        !    we want the last column (open water) to be put in the first column
        if (surface_tiling_mode/=0) then
          call prescribed_ice_pulse(const_sic_init,0,0,sic(m,n,:))
        else
          sic(m,n,1) = MIN(sic(m,n,1) + const_sic_init(ncat),1.)
          sic(m,n,ncat) = 0.
        endif
      endif

      print *, "initialised seaice"
      print *, "sic ",sic(m,n,:) 
      print *, "sit ",sit(m,n,:) 
      print *, "snt ",snt(m,n,:) 
      print *, "mask ",mask(m,n) 
!!    Settings for "soil" code
      ct_ice(m,n,:) = const_ct_ice(:)        ! for now, use same ct_ice as z0 via setup_info
     
      ! Do some initialising
      dedzs(m,n,:,:) = 0.
      print *, "HCR initialising tsoil ",m,n
      ! tsoil(m,n,:,:) = -4. + 273.15 ! t0%get_point(m,n) ! Initialise to this so that we don't have zeros in tsoil
      tsoil(m,n,:,:) = MIN(t0%get_point(m,n),273.15) ! Kelvin: cap initial snow/ice temperature at melting
      if (ncat > 1 .or. sit(m,n,1)+snt(m,n,1) <= 0.) tsoil(m,n,:,ncat)=sst(m,n)
      zsoil(m,n,:,:) = 0.

      ! Prescribed categories in the new modes retain their thickness even
      ! when inactive; do not silently move area or erase ice properties.
      ! File-derived ice retains the legacy geometry sanitization.
      if (ncat > 1 .and. (surface_tiling_mode==0 .or. do_si_ics==2)) &
        call check_seaice_values(sic(m,n,:),sit(m,n,:),snt(m,n,:),ncat)
      call canonical_tile_fractions(sic(m,n,:),do_tiling.ne.0,tile_fraction,fractions_ok)
      if (.not. fractions_ok) error stop 'Invalid initial tile fractions'
      sic(m,n,:)=tile_fraction
      if (surface_tiling_mode/=0 .and. ncat>1) then
        if (any(tile_fraction(:ncat-1)>0. .and. &
                sit(m,n,:ncat-1)+snt(m,n,:ncat-1)<=1.e-8)) &
          error stop 'Active ice category has zero ice/snow thickness'
      endif
      ice_snow_thick(m,n,:)=sit(m,n,:)+snt(m,n,:)
      ps_init=p0%get_point(m,n)
      if (.not.ieee_is_finite(ps_init) .or. ps_init<50000. .or. ps_init>110000.) &
        error stop 'Invalid initial surface pressure'
      if (.not.ieee_is_finite(t0%get_point(m,n)) .or. t0%get_point(m,n)<150. .or. &
          t0%get_point(m,n)>350.) error stop 'Invalid initial air temperature'
      best_dist=huge(1.)
      init_u=0.; init_v=0.
      do k_init=1,size(era5_plev)
        if (.not.ieee_is_finite(u_hPa(m,n,k_init)) .or. .not.ieee_is_finite(v_hPa(m,n,k_init))) cycle
        if (abs(u_hPa(m,n,k_init))>200. .or. abs(v_hPa(m,n,k_init))>200.) cycle
        if (abs(era5_plev(k_init)-850.)<best_dist) then
          best_dist=abs(era5_plev(k_init)-850.)
          init_u=u_hPa(m,n,k_init); init_v=v_hPa(m,n,k_init)
        endif
      enddo
      if (best_dist==huge(1.)) error stop 'No valid initial ERA5 wind pair'

      do n_si = 1,ncat
          if (print_out.eq.1) then
              print *, "about to initialise for ", m, n, ncat
          endif
    !     HCRadd QUESTION: do we need to include effects of model SIT and SNT here?
          if (use_d2m.eq.1) then
              call SpecHum_from_d2m(d0%get_point(m,n), p0%get_point(m,n), q0_val)
          else
              q0_val = q0%get_point(m,n)
          endif
          if (.not.ieee_is_finite(q0_val) .or. q0_val<0. .or. q0_val>=0.05) &
            q0_val=0.7*fnqs(ps_init,t0%get_point(m,n))
          call Initialize_NeXtSIM_ABL( &
!            albedo(m,n,n_si),                                                    & ! Internal or from coupler?
            init_u, init_v,                                                     & ! Valid ERA5 wind seed
!            slon,                                                           & ! See above
!            semis(m,n,1),                                                     & ! Internal or from coupler?
            rlat(m,n),                                                      &
            z0(m,n,n_si),                                                         & ! category-specific roughness
            ct_ice(m,n,n_si),                                                     & ! category-specific ice-grid stretching
            taur(m,n),                                                      & ! Internal variable
            p0%get_point(m,n), q0_val,                    & ! From file
            ! 263.15,                                          & ! TEST - INITIALISE ICE TEMPERATURE SURFACE TO BE -10 deg C REGARDLESS OF AIR TEMP
            t0%get_point(m,n), & ! 263.15,                                          & ! TEST - INITIALISE ICE TEMPERATURE SURFACE TO BE -10 deg C REGARDLESS OF AIR TEMP
            nj,                                                             & ! Number of vertical grid points
            nv,                                                             & ! Always 6?
            dedzm,dedzt,zm,zt,                                              & ! Output grid definitions?
            u_each_cat(m,n,:,n_si), v_each_cat(m,n,:,n_si), t_each_cat(m,n,:,n_si),      & ! prognostics
            q_each_cat(m,n,:,n_si), qi_each_cat(m,n,:,n_si),                             & ! prognostics
            e_each_cat(m,n,:,n_si), ep_each_cat(m,n,:,n_si), uw_each_cat(m,n,:,n_si),    & 
            vw_each_cat(m,n,:,n_si), wt_each_cat(m,n,:,n_si),                            & ! prognostics
            wq_each_cat(m,n,:,n_si), wqi_each_cat(m,n,:,n_si), km_each_cat(m,n,:,n_si),  &
            kh_each_cat(m,n,:,n_si), ustar_each_cat(m,n,n_si),                           & ! prognostics
            p_each_cat(m,n,:,n_si), tld_each_cat(m,n,:,n_si), ni,                        & ! prognostics
            dedzs(m,n,:,n_si),tsoil(m,n,:,n_si),zsoil(m,n,:,n_si),                       &
            dzeta(m,n,n_si),ice_snow_thick(m,n,n_si) )           ! for "soil" temperatures !!! CHECK THIS IS RIGHT!
          ps_init=p0%get_point(m,n)
          if (.not.ieee_is_finite(ps_init) .or. ps_init<50000. .or. ps_init>110000.) &
            error stop 'Invalid initial surface pressure'
          q_init_rh=0.7
          if (ieee_is_finite(q0_val) .and. q0_val>=0. .and. q0_val<0.05) &
            q_init_rh=max(0.,min(1.,q0_val/max(1.e-8,fnqs(ps_init,t0%get_point(m,n)))))
          call era5_reference_pressure(ps_init,zm,era5_plev,t_hPa(m,n,:),p_initial,reference_ok)
          if (.not.reference_ok) error stop 'Invalid initial ERA5 pressure-height mapping'
          do k_init=2,nj
            sampled=era5_sample(p_initial(k_init)/100.,era5_plev,t_hPa(m,n,:),150.,350.)
            if (sampled>0.) t_each_cat(m,n,k_init,n_si)=sampled
            sampled=era5_sample(p_initial(k_init)/100.,era5_plev,u_hPa(m,n,:),-200.,200.)
            if (sampled>-9999.) u_each_cat(m,n,k_init,n_si)=sampled
            sampled=era5_sample(p_initial(k_init)/100.,era5_plev,v_hPa(m,n,:),-200.,200.)
            if (sampled>-9999.) v_each_cat(m,n,k_init,n_si)=sampled
            q_each_cat(m,n,k_init,n_si)=q_init_rh*fnqs(p_initial(k_init),t_each_cat(m,n,k_init,n_si))
          enddo
          if (sit(m,n,n_si)+snt(m,n,n_si)<=0.) then
            t_each_cat(m,n,1,n_si)=sst(m,n)
          else
            t_each_cat(m,n,1,n_si)=tsoil(m,n,1,n_si)
          endif
          q_each_cat(m,n,1,n_si)=surface_qsat(ps_init,t_each_cat(m,n,1,n_si), &
                                            sit(m,n,n_si)+snt(m,n,n_si))
          call hydrostatic_profile(ps_init,zm,t_each_cat(m,n,:,n_si),q_each_cat(m,n,:,n_si), &
                                   p_each_cat(m,n,:,n_si))
          if (n_si==1) theta(m,n,:)=t_each_cat(m,n,:,1)*(ps_init/p_each_cat(m,n,:,1))**(287./1010.)
          if (print_out.eq.1) then
              print *, "initialised for ", m, n, ncat
              CALL system_clock(time_c, time_cr, time_cm)
              print *, "HCR timeAF: ",time_c,time_cr,time_cm,m,n,ncat
          endif
      enddo
 
      blht_max(m,n) = zm(nj) ! Initial all-weak forcing; relax smoothly to diagnosed depth.

    endif 
   enddo
  enddo

  if (print_out.eq.1) then
      print *, "about to initialise output files "
  endif

  ! Initialise output files
  call srfv_all%init('SRFV-ALL.nc', mgr, ngr, mask, rlon, rlat)
  call srfv_all%add_var("dummy")
  call srfv_all%add_var("E0",long_name="Turbulent kinetic energy at first stress level",units="m2 s-2")
  call srfv_all%add_var("u*",units="m s-1")
  call srfv_all%add_var("uw",units="m2 s-2")
  call srfv_all%add_var("vw",units="m2 s-2")
  call srfv_all%add_var("wt",units="K m s-1")
  call srfv_all%add_var("km",units="m2 s-1")
  call srfv_all%add_var("kh",units="m2 s-1")
! call srfv_all%add_var("1/LO")
  call srfv_all%add_var("T0",units="K")
  call srfv_all%add_var("blht",units="m",long_name="Area mean surface-connected TKE BL depth",missing_value=-9999.)
  call srfv_all%add_var("blht_nudge",long_name="BL threshold actually used in current solve",units="m")
  call srfv_all%add_var("blht_next",long_name="Filtered BL threshold for next solve",units="m")
  call srfv_all%add_var("transition_width",units="m")
  call srfv_all%add_var("blht_tke",long_name="Area mean surface-connected TKE BL depth",units="m",missing_value=-9999.)
  call srfv_all%add_var("blht_ri",long_name="Area mean bulk Richardson BL depth (Ri=0.25)",units="m",missing_value=-9999.)
  call srfv_all%add_var("blht_tke_max",long_name="Raw maximum active TKE BL depth",units="m",missing_value=-9999.)
  call srfv_all%add_var("blht_ri_max",long_name="Raw maximum active bulk Richardson BL depth",units="m",missing_value=-9999.)
  call srfv_all%add_var("blht_stress_max",long_name="Raw maximum active stress BL depth",units="m",missing_value=-9999.)
  call srfv_all%add_var("ug_proxy",units="m s-1")
  call srfv_all%add_var("vg_proxy",units="m s-1")
  call srfv_all%add_var("ug_ref_z",units="m")
  call srfv_all%add_var("ug_ref_p_hpa",units="hPa")
  call srfv_all%add_var("ug_proxy_status")
  do n_si=1,ncat
    write(bl_cat_id,'(I1)') n_si
    call srfv_all%add_var("blht_col"//bl_cat_id,units="m",long_name="Primary TKE BL depth",missing_value=-9999.)
    call srfv_all%add_var("blht_tke_col"//bl_cat_id,units="m",long_name="TKE BL depth",missing_value=-9999.)
    call srfv_all%add_var("blht_ri_col"//bl_cat_id,units="m",long_name="Bulk Ri BL depth (Ri=0.25)",missing_value=-9999.)
    call srfv_all%add_var("blht_stress_col"//bl_cat_id,units="m",long_name="5 percent stress BL depth",missing_value=-9999.)
  enddo
  call srfv_all%add_var("rif_blht",units="m",long_name="Alias of blht_ri (bulk Ri=0.25)",missing_value=-9999.)
  call srfv_all%add_var("blht_stress",units="m",long_name="Area mean 5 percent stress BL height",missing_value=-9999.)
!  print *, "Initialised srfv "

  call Turb%init('Turb.nc', mgr, ngr, mask, rlon, rlat, zt=zt)
  call Turb%add_var("dummy", "zt")
  call Turb%add_var("e", "zt")
  call Turb%add_var("uw", "zt")
  call Turb%add_var("vw", "zt")
  call Turb%add_var("tld", "zt")
  call Turb%add_var("ep", "zt")
  call Turb%add_var("km", "zt")
  call Turb%add_var("kh", "zt")
  call Turb%add_var("wq", "zt")
  call Turb%add_var("wqi", "zt")
! call Turb%add_var("rnet", "zt")
  call Turb%add_var("wt", "zt")
  call Turb%add_var("e_col1", "zt")
  call Turb%add_var("wt_col1", "zt")
  call Turb%add_var("uw_col1", "zt")
  call Turb%add_var("vw_col1", "zt")
  if (ncat.gt.1) then
      call Turb%add_var("e_col2", "zt")
      call Turb%add_var("wt_col2", "zt")
      call Turb%add_var("uw_col2", "zt")
      call Turb%add_var("vw_col2", "zt")
      if (ncat.gt.2) then
          call Turb%add_var("e_col3", "zt")
          call Turb%add_var("wt_col3", "zt")
          call Turb%add_var("uw_col3", "zt")
          call Turb%add_var("vw_col3", "zt")
      endif
  endif


  call Met%init('Met.nc', mgr, ngr, mask, rlon, rlat, zm=zm)
  call Met%add_var("dummy", "zm")
  call Met%add_var("u", "zm",units="m s-1")
  call Met%add_var("v", "zm",units="m s-1")
  call Met%add_var("t", "zm",units="K")
  call Met%add_var("p", "zm",units="Pa")
  call Met%add_var("q", "zm",units="kg kg-1")
  call Met%add_var("qi", "zm",units="kg kg-1")
  call Met%add_var("u_from_ERA", "zm",units="m s-1",missing_value=-9999.)
  call Met%add_var("v_from_ERA", "zm",units="m s-1",missing_value=-9999.)
  call Met%add_var("t_from_ERA","zm",units="K",missing_value=-9999.)
  call Met%add_var("lambda_uv","zm",units="s-1",long_name="Actual finite U relaxation rate (legacy name)")
  call Met%add_var("lambda_v","zm",units="s-1",long_name="Finite V relaxation component")
  call Met%add_var("wind_constraint_v","zm",units="1",long_name="V upper boundary blend weight; zero in interior")
  call Met%add_var("p_from_ERA","zm",units="Pa",long_name="ERA5 hydrostatic reference pressure")
  call Met%add_var("wind_constraint","zm",units="1",long_name="U upper boundary blend weight; zero in interior")
  call Met%add_var("lambda_t","zm",units="s-1",long_name="Implicit temperature relaxation rate")
  call Met%add_var("nudge_du","zm",units="m s-2")
  call Met%add_var("nudge_dv","zm",units="m s-2")
  call Met%add_var("nudge_dt","zm",units="K s-1")

  ! Whether ncat > 1 or not, we create this. This is so that if ncat = 1, we can check Met_SI1 = Met (validation)
  call Met_SI1%init('Met_SI1.nc', mgr, ngr, mask, rlon, rlat, zm=zm)
  call Met_SI1%add_var("dummy", "zm")
  call Met_SI1%add_var("u", "zm",units="m s-1")
  call Met_SI1%add_var("v", "zm",units="m s-1")
  call Met_SI1%add_var("t", "zm",units="K")
  call Met_SI1%add_var("p", "zm",units="Pa")
  call Met_SI1%add_var("q", "zm",units="kg kg-1")
  call Met_SI1%add_var("qi", "zm",units="kg kg-1")

  if (ncat.gt.1) then
      call Met_SI2%init('Met_SI2.nc', mgr, ngr, mask, rlon, rlat, zm=zm)
      call Met_SI2%add_var("dummy", "zm")
      call Met_SI2%add_var("u", "zm",units="m s-1")
      call Met_SI2%add_var("v", "zm",units="m s-1")
      call Met_SI2%add_var("t", "zm",units="K")
      call Met_SI2%add_var("p", "zm",units="Pa")
      call Met_SI2%add_var("q", "zm",units="kg kg-1")
      call Met_SI2%add_var("qi", "zm",units="kg kg-1")
    
      if (ncat.gt.2) then
          call Met_SI3%init('Met_SI3.nc', mgr, ngr, mask, rlon, rlat, zm=zm)
          call Met_SI3%add_var("dummy", "zm")
          call Met_SI3%add_var("u", "zm",units="m s-1")
          call Met_SI3%add_var("v", "zm",units="m s-1")
          call Met_SI3%add_var("t", "zm",units="K")
          call Met_SI3%add_var("p", "zm",units="Pa")
          call Met_SI3%add_var("q", "zm",units="kg kg-1")
          call Met_SI3%add_var("qi", "zm",units="kg kg-1")
      endif
  endif

  print *, "zm",zm
  print *, "zp",zp

  call ERA_vals%init('ERA_values.nc', mgr, ngr, mask, rlon, rlat, zp=zp)
  call ERA_vals%add_var("dummy","zp")
  call ERA_vals%add_var("ERA_t","zp") 
  call ERA_vals%add_var("ERA_u","zp") 
  call ERA_vals%add_var("ERA_v","zp") 

  call srfv_balance%init('SRFV-BALANCE.nc', mgr, ngr, mask, rlon, rlat)
  call srfv_balance%add_var("dummy")
  call srfv_balance%add_var("gflux1")
  call srfv_balance%add_var("lw_net1")
  call srfv_balance%add_var("sw_net1")
  call srfv_balance%add_var("h01")
  call srfv_balance%add_var("e01")
  if (ncat.gt.1) then
  call srfv_balance%add_var("gflux2")
  call srfv_balance%add_var("lw_net2")
  call srfv_balance%add_var("sw_net2")
  call srfv_balance%add_var("h02")
  call srfv_balance%add_var("e02")
  endif
  if (ncat.gt.2) then
    call srfv_balance%add_var("gflux3")
    call srfv_balance%add_var("lw_net3")
    call srfv_balance%add_var("sw_net3")
    call srfv_balance%add_var("h03")
    call srfv_balance%add_var("e03")
  endif

  call ice_layers%init('ice_layers.nc', mgr, ngr, mask, rlon, rlat, nz=ni)
  call ice_layers%add_var("dummy","nz")
  call ice_layers%add_var("tsoil1","nz")
  call ice_layers%add_var("zsoil1","nz")
  call ice_layers%add_var("tsoil2","nz")
  call ice_layers%add_var("zsoil2","nz")
  call ice_layers%add_var("tsoil3","nz")
  call ice_layers%add_var("zsoil3","nz")
  call ice_layers%add_var("ice_snow_thick1")
  call ice_layers%add_var("ice_snow_thick2")
  call ice_layers%add_var("ice_snow_thick3")
  call ice_layers%add_var("ice_conc1")
  call ice_layers%add_var("ice_conc2")
  call ice_layers%add_var("ice_conc3")

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Output initial conditions
  call init_cond%init('INIT_COND.nc', mgr, ngr, mask, rlon, rlat, zm=zm, zt=zt,nz=ni)

  call init_cond%add_var("U", "zm")
  call init_cond%add_var("V", "zm")
  call init_cond%add_var("Theta", "zm")
  call init_cond%add_var("T", "zm")
  call init_cond%add_var("P", "zm")
  call init_cond%add_var("Q", "zm")
  call init_cond%add_var("QI", "zm")

  call init_cond%add_var("E", "zt")
  call init_cond%add_var("uw", "zt")
  call init_cond%add_var("vw", "zt")
  call init_cond%add_var("ep", "zt")
  call init_cond%add_var("wt", "zt")
  call init_cond%add_var("wq", "zt")
  call init_cond%add_var("wqi", "zt")
  call init_cond%add_var("km", "zt")
  call init_cond%add_var("kh", "zt")
  call init_cond%add_var("tld", "zt")

  call init_cond%add_var("tsoil1","nz")
  call init_cond%add_var("zsoil1","nz")

  call init_cond%append_time(time0)

  ! Here we'r appending the first profile of each category
  call init_cond%append_var("U", u_each_cat(:,:,:,1))
  call init_cond%append_var("V", v_each_cat(:,:,:,1))
  call init_cond%append_var("Theta", theta)
  call init_cond%append_var("T", t_each_cat(:,:,:,1))
  call init_cond%append_var("P", p_each_cat(:,:,:,1))
  call init_cond%append_var("Q", q_each_cat(:,:,:,1))
  call init_cond%append_var("QI", qi_each_cat(:,:,:,1))

  call init_cond%append_var("E", e_each_cat(:,:,:,1))
  call init_cond%append_var("uw", uw_each_cat(:,:,:,1))
  call init_cond%append_var("vw", vw_each_cat(:,:,:,1))
  call init_cond%append_var("ep", ep_each_cat(:,:,:,1))
  call init_cond%append_var("wt", wt_each_cat(:,:,:,1))
  call init_cond%append_var("wq", wq_each_cat(:,:,:,1))
  call init_cond%append_var("wqi", wqi_each_cat(:,:,:,1))
  call init_cond%append_var("km", km_each_cat(:,:,:,1))
  call init_cond%append_var("kh", kh_each_cat(:,:,:,1))
  call init_cond%append_var("tld", tld_each_cat(:,:,:,1))
  call init_cond%append_var("tsoil1", tsoil(:,:,:,1)) ! first category
  call init_cond%append_var("zsoil1", zsoil(:,:,:,1))

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Time stepping
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  if (repeat_forcing.eq.-1) then
      ! ERA_time remains as t0
      next_time = ERA_time ! ERA_time is set
  else
      ! This is also relevant for the daily repeat
      ERA_time = time    
      next_time = time + timedelta(hours=1)
  endif

  print *, "initialising done: starting main loop"
  
  loaded_already = 0

  elapsed_days = -1

!$OMP PARALLEL DEFAULT (SHARED) &
! $OMP& PRIVATE(tint, sdlw, sdsw, ntlw, ntsw, mslhf, msshf) &
!$OMP& PRIVATE(tint, sdlw, sdsw, q2m) &
!$OMP& PRIVATE(u_sum_cat, v_sum_cat, t_sum_cat, q_sum_cat, qi_sum_cat, e_sum_cat, ep_sum_cat) &
!$OMP& PRIVATE(uw_sum_cat, vw_sum_cat, km_sum_cat, kh_sum_cat, ustar_sum_cat, p_sum_cat) &
!$OMP& PRIVATE(tld_sum_cat, blht_sum_cat, rif_blht_sum_cat) &
!$OMP& PRIVATE(u_era_tile, v_era_tile, blht_raw, p_proxy) &
!$OMP& PRIVATE(t_era_tile, rate_uv_tile, rate_t_tile, du_tile, dv_tile, dt_tile, tke_bl_tile, ps_forcing) &
!$OMP& PRIVATE(wind_constraint_tile, constraint_v_tile, rate_v_tile, reference_ok, z_extra) &
!$OMP& PRIVATE(ug_column, vg_column, ug_p_ref, ug_z_ref) &
!$OMP& PRIVATE(tile_fraction, fractions_ok, ug_proxy_status, sic_before) &
!$OMP& PRIVATE(mosaic_fraction, tile_first, tile_last) &
!$OMP& PRIVATE(area_conc, slon, jd, ha, do_merge_columns) &
!$OMP& FIRSTPRIVATE(time, merge_cnt, loaded_already)

  allocate(mosaic_fraction(ncat))
  allocate(u_era_tile(nj,ncat), v_era_tile(nj,ncat), p_proxy(nj+1))
  allocate(rate_v_tile(nj,ncat),constraint_v_tile(nj,ncat))
  allocate(t_era_tile(nj,ncat),rate_uv_tile(nj,ncat),rate_t_tile(nj,ncat), &
           du_tile(nj,ncat),dv_tile(nj,ncat),dt_tile(nj,ncat),tke_bl_tile(ncat),wind_constraint_tile(nj,ncat))
  tid = omp_get_thread_num()

  !$OMP CRITICAL
    print *, "hello from thread", tid
  !$OMP END CRITICAL

  print *, "about to start"
  do while ( time <= time1 )
    print *, "starting"
    slon = (time%yearday()/365.2425)*360
    jd = time%getDay()
    elapsed_days = elapsed_days + 1
    do jh = 1, 24

!$OMP MASTER
      ! Load ERA5 data every hour
      if (repeat_forcing.eq.-1) then
          ! ERA_time remains as t0
          next_time = ERA_time ! ERA_time is set
      elseif (repeat_forcing.eq.1) then
          if (surface_tiling_mode/=0) then
              ! Repeat the first 24 elapsed hours, including starts
              ! at nonzero UTC hours. Wrap exactly at the day boundary.
              ERA_time = time0 + timedelta(hours=jh-1)
              if (jh==24) then
                  next_time = time0
              else
                  next_time = ERA_time + timedelta(hours=1)
              endif
          else
              ! Keep the historical day-repeat indexing in mode 0.
              ERA_time = time0 + timedelta(hours=time%getHour())
              if (time%getHour().eq.23) then
                  next_time = time0
              else
                  next_time = ERA_time + timedelta(hours=1)
              endif
          endif
      else
          ERA_time = time    
          next_time = time + timedelta(hours=1)
      endif
      ! If repeat timestep forcing, only need to do this once...
      if (loaded_already.eq.0) then
          call p0%read_input(ERA_time, "ERA")
           call p0_next%read_input(next_time, "ERA")
           call t850_now%read_input(ERA_time, "ERA")
          call u850_now%read_input(ERA_time, "ERA")
          call v850_now%read_input(ERA_time, "ERA")
          call sdlw_now%read_input(ERA_time, "ERA")
          call sdsw_now%read_input(ERA_time, "ERA")
          if (use_d2m.eq.1) then
              call d2m_now%read_input(ERA_time, "ERA")
          else
              call q2m_now%read_input(ERA_time, "ERA")
          endif
    !      call sic_now%read_input(time, "Moorings")
    !      call sit_now%read_input(time, "Moorings")
    !      call snt_now%read_input(time, "Moorings")
    
          call t850_next%read_input(next_time, "ERA")
          call u850_next%read_input(next_time, "ERA")
          call v850_next%read_input(next_time, "ERA")
          call sdlw_next%read_input(next_time, "ERA")
          call sdsw_next%read_input(next_time, "ERA")
          if (use_d2m.eq.1) then
              call d2m_next%read_input(next_time, "ERA")
          else
              call q2m_next%read_input(next_time, "ERA")
          endif
    !      call sic_next%read_input(next_time, "Moorings")
    !      call sit_next%read_input(next_time, "Moorings")
    !      call snt_next%read_input(next_time, "Moorings")
    
          call t700_now%read_input(ERA_time, "ERA")
          call u700_now%read_input(ERA_time, "ERA")
          call v700_now%read_input(ERA_time, "ERA")
          call t700_next%read_input(next_time, "ERA")
          call u700_next%read_input(next_time, "ERA")
          call v700_next%read_input(next_time, "ERA")
    
          call t750_now%read_input(ERA_time, "ERA")
          call u750_now%read_input(ERA_time, "ERA")
          call v750_now%read_input(ERA_time, "ERA")
          call t750_next%read_input(next_time, "ERA")
          call u750_next%read_input(next_time, "ERA")
          call v750_next%read_input(next_time, "ERA")
    
          call t775_now%read_input(ERA_time, "ERA")
          call u775_now%read_input(ERA_time, "ERA")
          call v775_now%read_input(ERA_time, "ERA")
          call t775_next%read_input(next_time, "ERA")
          call u775_next%read_input(next_time, "ERA")
          call v775_next%read_input(next_time, "ERA")
    
          call t800_now%read_input(ERA_time, "ERA")
          call u800_now%read_input(ERA_time, "ERA")
          call v800_now%read_input(ERA_time, "ERA")
          call t800_next%read_input(next_time, "ERA")
          call u800_next%read_input(next_time, "ERA")
          call v800_next%read_input(next_time, "ERA")
    
          call t825_now%read_input(ERA_time, "ERA")
          call u825_now%read_input(ERA_time, "ERA")
          call v825_now%read_input(ERA_time, "ERA")
          call t825_next%read_input(next_time, "ERA")
          call u825_next%read_input(next_time, "ERA")
          call v825_next%read_input(next_time, "ERA")
    
          call t875_now%read_input(ERA_time, "ERA")
          call u875_now%read_input(ERA_time, "ERA")
          call v875_now%read_input(ERA_time, "ERA")
          call t875_next%read_input(next_time, "ERA")
          call u875_next%read_input(next_time, "ERA")
          call v875_next%read_input(next_time, "ERA")
    
          call t900_now%read_input(ERA_time, "ERA")
          call u900_now%read_input(ERA_time, "ERA")
          call v900_now%read_input(ERA_time, "ERA")
          call t900_next%read_input(next_time, "ERA")
          call u900_next%read_input(next_time, "ERA")
          call v900_next%read_input(next_time, "ERA")
    
          call t925_now%read_input(ERA_time, "ERA")
          call u925_now%read_input(ERA_time, "ERA")
          call v925_now%read_input(ERA_time, "ERA")
          call t925_next%read_input(next_time, "ERA")
          call u925_next%read_input(next_time, "ERA")
          call v925_next%read_input(next_time, "ERA")
    
          call t950_now%read_input(ERA_time, "ERA")
          call u950_now%read_input(ERA_time, "ERA")
          call v950_now%read_input(ERA_time, "ERA")
          call t950_next%read_input(next_time, "ERA")
          call u950_next%read_input(next_time, "ERA")
          call v950_next%read_input(next_time, "ERA")
    
          call t975_now%read_input(ERA_time, "ERA")
          call u975_now%read_input(ERA_time, "ERA")
          call v975_now%read_input(ERA_time, "ERA")
          call t975_next%read_input(next_time, "ERA")
          call u975_next%read_input(next_time, "ERA")
          call v975_next%read_input(next_time, "ERA")
    
          call t1000_now%read_input(ERA_time, "ERA")
          call u1000_now%read_input(ERA_time, "ERA")
          call v1000_now%read_input(ERA_time, "ERA")
          call t1000_next%read_input(next_time, "ERA")
          call u1000_next%read_input(next_time, "ERA")
          call v1000_next%read_input(next_time, "ERA")
      endif

!$OMP END MASTER
!$OMP BARRIER

      do jm = 1, nmts
        ha = (1.*jm/nmts+jh-1.)/24.*2.*pi-pi     ! Hour angle in radians

        if (merge_cnt.eq.merge_ds) then
          do_merge_columns = 1 ! ULTIMATELY, THIS NEEDS TO UPDATE BASED ON COUPLING 
          merge_cnt = 0.
        else
          do_merge_columns = 0
        endif

!$OMP DO
        do m = 1, mgr
         do n = 1, ngr

          ! Skip the land points
          if ( mask(m,n) .eq. land_value ) then ! reassert mask
            do n_si=1,ncat
              sic(m,n,n_si) = land_value ! sic(m,n,n_si)*mask(m,n)
              sit(m,n,n_si) = land_value ! sit(m,n,n_si)*mask(m,n)
              snt(m,n,n_si) = land_value ! snt(m,n,n_si)*mask(m,n) 
              ice_snow_thick(m,n,n_si) = land_value !ice_snow_thick(m,n,n_si)*mask(m,n)
            enddo
          elseif ( mask(m,n) .ne. land_value ) then ! continue
            ! if ( mask(m,n) .eq. 0 ) continue

            ! Time integration
            tint = real(jm-1)/real(nmts)
            if (repeat_forcing.eq.-1) tint=0.
            ps_forcing=hourint(tint,p0%get_point(m,n),p0_next%get_point(m,n))
            if (.not.ieee_is_finite(ps_forcing) .or. ps_forcing<50000. .or. ps_forcing>110000.) &
              error stop 'Invalid ERA5 surface pressure'
            sdlw = hourint(tint, sdlw_now%get_point(m,n), sdlw_next%get_point(m,n))
            sdsw = hourint(tint, sdsw_now%get_point(m,n), sdsw_next%get_point(m,n))
            if (.not.ieee_is_finite(sdlw) .or. .not.ieee_is_finite(sdsw) .or. &
                sdlw<0. .or. sdsw<0.) error stop 'Invalid ERA5 downward radiation'
            if (use_d2m.eq.1) then
              call SpecHum_from_d2m(d2m_now%get_point(m,n), ps_forcing, q1)
              call SpecHum_from_d2m(d2m_next%get_point(m,n), ps_forcing, q2)
              q2m = hourint(tint, q1, q2)
            else
              q2m = hourint(tint, q2m_now%get_point(m,n), q2m_next%get_point(m,n))
            endif

            call canonical_tile_fractions(sic(m,n,:),do_tiling.ne.0,tile_fraction,fractions_ok)
            if (.not. fractions_ok) then
              print *, 'Invalid tile fractions at m,n=',m,n,sic(m,n,:)
              error stop 'Invalid tile fractions'
            endif
            sic(m,n,:)=tile_fraction
            ! Keep track of the same canonical fractions before area changes.
            sic_before = tile_fraction

            if (do_si_ics.eq.3 .and. surface_tiling_mode/=0) then
                ! Evaluate the prescribed pulse from elapsed time, not by
                ! accumulating increments; preserve all intermediate tiles.
                call prescribed_ice_pulse(const_sic_init,elapsed_days,(jh-1)*3600+jm*ds,sic(m,n,:))
            elseif (do_si_ics.eq.3) then
                ! Legacy pulse for reproducibility.
                fac_perc_per_min = 1. ! percent per minute to adapt expt3 concentration
                fac_to_increment = (fac_perc_per_min/100.)/(60./ds)
                if (elapsed_days.eq.5) then
                    sic(m,n,1) = MAX(sic(m,n,1)-fac_to_increment,const_sic_init(1)) ! restore to ICs
                    sic(m,n,ncat) = MIN(sic(m,n,ncat)+fac_to_increment,const_sic_init(ncat)) ! restore to ICs
                elseif (elapsed_days.eq.6) then
                    sic(m,n,1) = MIN(sic(m,n,1)+fac_to_increment,MIN(const_sic_init(1) + const_sic_init(ncat),1.))
                    sic(m,n,ncat) = MAX(sic(m,n,ncat)-fac_to_increment,0.)
                else
                    sic(m,n,1) = MIN(const_sic_init(1) + const_sic_init(ncat),1.)
                    sic(m,n,ncat) = 0.
                endif
            endif
            ! print *, "HCREXP3",elapsed_days,sic(m,n,:)

!!!!!!!!!!!!!!! HERE WE WILL READ IN SI VALUES FROM COUPLER
!           QUESTION: do we want to do this interpolation for sic, sit and snt
!           too??? At the moment, do that...
!           ANSWER: ultimately, these will be at the coupling timestep. Quicker
!           to read in every m,n each timestep? Or store as a 2d array each
!           coupling timestep?
!            if (do_merge_columns.eq.1) then
!              sit = sit_now%get_point(m,n)
!              snt = snt_now%get_point(m,n)
!              sic = sic_now%get_point(m,n)
!            endif
!            snt = hourint(tint, snt_now%get_point(m,n), snt_next%get_point(m,n))
!            sic = hourint(tint, sic_now%get_point(m,n), sic_next%get_point(m,n))
!            sit = hourint(tint, sit_now%get_point(m,n), sit_next%get_point(m,n))

!            !!!!!! INITIALISE SEA ICE GRID !!!!!
!            !! Note: this may need to move based on where we do the nextsim coupling
!            ! dzeta=-4./200 !alog(.2/z0+1.)/(ni-1.)
!            do n_si = 1,ncat
!              call subsoilt_dedzs(dedzs(m,n,:,n_si),zsoil(m,n,:,n_si),dzeta(m,n,n_si),ct_ice(m,n,n_si),ni)
!            enddo
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            call canonical_tile_fractions(sic(m,n,:),do_tiling.ne.0,tile_fraction,fractions_ok)
            if (.not. fractions_ok) then
              print *, 'Invalid tile fractions at m,n=',m,n,sic(m,n,:)
              error stop 'Invalid tile fractions'
            endif
            sic(m,n,:)=tile_fraction
            call reinitialize_columns(sic_before,sic(m,n,:),ncat,nj,ni,tsoil(m,n,:,:),                 &
                u_each_cat(m,n,:,:),v_each_cat(m,n,:,:),t_each_cat(m,n,:,:),q_each_cat(m,n,:,:),       &
                qi_each_cat(m,n,:,:),e_each_cat(m,n,:,:),ep_each_cat(m,n,:,:),uw_each_cat(m,n,:,:),    &
                vw_each_cat(m,n,:,:),wt_each_cat(m,n,:,:),wq_each_cat(m,n,:,:),wqi_each_cat(m,n,:,:),  &
                km_each_cat(m,n,:,:),kh_each_cat(m,n,:,:),ustar_each_cat(m,n,:),p_each_cat(m,n,:,:),   &
                tld_each_cat(m,n,:,:),blht_each_cat(m,n,:),rif_blht_each_cat(m,n,:),gflux(m,n,:),      &
                h0(m,n,:),e0(m,n,:),zsoil(m,n,:,:),dedzs(m,n,:,:),dzeta(m,n,:), &
                ct_ice(m,n,:),sit(m,n,:),snt(m,n,:),sst(m,n))
            ice_snow_thick(m,n,:)=sit(m,n,:)+snt(m,n,:)
            ! The remapped atmosphere already has a valid initial state.
            ! New modes retain the previous filtered forcing height through
            ! activation, then relax toward the next active-column diagnosis.
            if (surface_tiling_mode==0 .and. any(sic_before<=0. .and. tile_fraction>0.)) blht_max(m,n)=zm(nj)

            if (loaded_already.eq.0) then
                t_hPa(m,n,12) = hourint(tint, t700_now%get_point(m,n), t700_next%get_point(m,n))
                t_hPa(m,n,11) = hourint(tint, t750_now%get_point(m,n), t750_next%get_point(m,n))
                t_hPa(m,n,10) = hourint(tint, t775_now%get_point(m,n), t775_next%get_point(m,n))
                t_hPa(m,n,9) = hourint(tint, t800_now%get_point(m,n), t800_next%get_point(m,n))
                t_hPa(m,n,8) = hourint(tint, t825_now%get_point(m,n), t825_next%get_point(m,n))
                t_hPa(m,n,7) = hourint(tint, t850_now%get_point(m,n), t850_next%get_point(m,n))
                t_hPa(m,n,6) = hourint(tint, t875_now%get_point(m,n), t875_next%get_point(m,n))
                t_hPa(m,n,5) = hourint(tint, t900_now%get_point(m,n), t900_next%get_point(m,n))
                t_hPa(m,n,4) = hourint(tint, t925_now%get_point(m,n), t925_next%get_point(m,n))
                t_hPa(m,n,3) = hourint(tint, t950_now%get_point(m,n), t950_next%get_point(m,n))
                t_hPa(m,n,2) = hourint(tint, t975_now%get_point(m,n), t975_next%get_point(m,n))
                t_hPa(m,n,1) = hourint(tint, t1000_now%get_point(m,n), t1000_next%get_point(m,n))
      
                u_hPa(m,n,12) = hourint(tint, u700_now%get_point(m,n), u700_next%get_point(m,n))
                u_hPa(m,n,11) = hourint(tint, u750_now%get_point(m,n), u750_next%get_point(m,n))
                u_hPa(m,n,10) = hourint(tint, u775_now%get_point(m,n), u775_next%get_point(m,n))
                u_hPa(m,n,9) = hourint(tint, u800_now%get_point(m,n), u800_next%get_point(m,n))
                u_hPa(m,n,8) = hourint(tint, u825_now%get_point(m,n), u825_next%get_point(m,n))
                u_hPa(m,n,7) = hourint(tint, u850_now%get_point(m,n), u850_next%get_point(m,n))
                u_hPa(m,n,6) = hourint(tint, u875_now%get_point(m,n), u875_next%get_point(m,n))
                u_hPa(m,n,5) = hourint(tint, u900_now%get_point(m,n), u900_next%get_point(m,n))
                u_hPa(m,n,4) = hourint(tint, u925_now%get_point(m,n), u925_next%get_point(m,n))
                u_hPa(m,n,3) = hourint(tint, u950_now%get_point(m,n), u950_next%get_point(m,n))
                u_hPa(m,n,2) = hourint(tint, u975_now%get_point(m,n), u975_next%get_point(m,n))
                u_hPa(m,n,1) = hourint(tint, u1000_now%get_point(m,n), u1000_next%get_point(m,n))
    
                v_hPa(m,n,12) = hourint(tint, v700_now%get_point(m,n), v700_next%get_point(m,n))
                v_hPa(m,n,11) = hourint(tint, v750_now%get_point(m,n), v750_next%get_point(m,n))
                v_hPa(m,n,10) = hourint(tint, v775_now%get_point(m,n), v775_next%get_point(m,n))
                v_hPa(m,n,9) = hourint(tint, v800_now%get_point(m,n), v800_next%get_point(m,n))
                v_hPa(m,n,8) = hourint(tint, v825_now%get_point(m,n), v825_next%get_point(m,n))
                v_hPa(m,n,7) = hourint(tint, v850_now%get_point(m,n), v850_next%get_point(m,n))
                v_hPa(m,n,6) = hourint(tint, v875_now%get_point(m,n), v875_next%get_point(m,n))
                v_hPa(m,n,5) = hourint(tint, v900_now%get_point(m,n), v900_next%get_point(m,n))
                v_hPa(m,n,4) = hourint(tint, v925_now%get_point(m,n), v925_next%get_point(m,n))
                v_hPa(m,n,3) = hourint(tint, v950_now%get_point(m,n), v950_next%get_point(m,n))
                v_hPa(m,n,2) = hourint(tint, v975_now%get_point(m,n), v975_next%get_point(m,n))
                v_hPa(m,n,1) = hourint(tint, v1000_now%get_point(m,n), v1000_next%get_point(m,n))

                ! U and V validity is checked independently at interpolation.

            endif

            ! ERA5-based height mapping independent of the modified ice state.
            ! Extend the reference coordinate beyond the atmospheric model
            ! top, avoiding a sudden 850 hPa fallback when Hmax+offset>ztop.
            ug_z_ref=-1.
            if (blht_max(m,n)>=0.) ug_z_ref=blht_max(m,n)+ug_ref_offset_m
            z_extra=max(zm(nj)+1.,ug_z_ref)
            call era5_reference_pressure(ps_forcing,[zm,z_extra],era5_plev,t_hPa(m,n,:),p_proxy,reference_ok)
            if (.not.reference_ok) error stop 'Cannot construct ERA5 reference pressure-height mapping'
            p_ref_out(m,n,:)=p_proxy(:nj)
            call bl_relative_ugvg(ug_z_ref,[zm,z_extra],p_proxy,era5_plev, &
                  u_hPa(m,n,:),v_hPa(m,n,:),ug_column,vg_column, &
                  ug_p_ref,ug_proxy_status)
            if (ug_proxy_status.lt.0) then
              print *, 'Invalid ERA5 U/V forcing at m,n=',m,n
              error stop 'No valid BL-relative or 850 hPa wind'
            endif
            ug_proxy_out(m,n)=ug_column
            vg_proxy_out(m,n)=vg_column
            ug_ref_z_out(m,n)=ug_z_ref
            ug_ref_p_out(m,n)=ug_p_ref
            ug_status_out(m,n)=real(ug_proxy_status)

            if (surface_tiling_mode/=0) then
              ! A conventional mosaic combines tile flux laws before the
              ! solver. The matched independent control calls the very
              ! same routine for one tile at a time (unit internal area).
              ! A skipped inactive independent tile has no current surface
              ! flux; clear these outputs rather than retaining its last step.
              where (tile_fraction<=0.)
                gflux(m,n,:)=0.
                lw_net(m,n,:)=0.
                sw_net(m,n,:)=0.
                h0(m,n,:)=0.
                e0(m,n,:)=0.
              endwhere
              do tile_first=1,ncat
                if (surface_tiling_mode==1) then
                  if (tile_first>1) exit
                  tile_last=ncat
                  mosaic_fraction=tile_fraction
                else
                  if (tile_fraction(tile_first)<=0.) cycle
                  tile_last=tile_first
                  mosaic_fraction=1.
                endif
!$OMP CRITICAL(ABL_PHYSICS_STATE)
                call integrate_surface_mosaic(nj,nv,ni,tile_last-tile_first+1, &
                  mosaic_fraction(tile_first:tile_last), albedo(m,n,tile_first:tile_last), &
                  semis(m,n,tile_first:tile_last), z0(m,n,tile_first:tile_last), &
                  t_hPa(m,n,:),u_hPa(m,n,:),v_hPa(m,n,:),ug_column,vg_column, &
                  sdlw,sdsw,slon,rlat(m,n),ha,ps_forcing,ds,dedzm,dedzt,zm,zt, &
                  sit(m,n,tile_first:tile_last),snt(m,n,tile_first:tile_last),sst(m,n), &
                  ct_ice(m,n,tile_first:tile_last),dedzs(m,n,:,tile_first:tile_last), &
                  tsoil(m,n,:,tile_first:tile_last),zsoil(m,n,:,tile_first:tile_last), &
                  dzeta(m,n,tile_first:tile_last), &
                  u_each_cat(m,n,:,tile_first:tile_last),v_each_cat(m,n,:,tile_first:tile_last), &
                  t_each_cat(m,n,:,tile_first:tile_last),q_each_cat(m,n,:,tile_first:tile_last), &
                  qi_each_cat(m,n,:,tile_first:tile_last),e_each_cat(m,n,:,tile_first:tile_last), &
                  ep_each_cat(m,n,:,tile_first:tile_last),uw_each_cat(m,n,:,tile_first:tile_last), &
                  vw_each_cat(m,n,:,tile_first:tile_last),wt_each_cat(m,n,:,tile_first:tile_last), &
                  wq_each_cat(m,n,:,tile_first:tile_last),wqi_each_cat(m,n,:,tile_first:tile_last), &
                  km_each_cat(m,n,:,tile_first:tile_last),kh_each_cat(m,n,:,tile_first:tile_last), &
                  ustar_each_cat(m,n,tile_first:tile_last),p_each_cat(m,n,:,tile_first:tile_last), &
                  tld_each_cat(m,n,:,tile_first:tile_last),blht_each_cat(m,n,tile_first:tile_last), &
                  rif_blht_each_cat(m,n,tile_first:tile_last),blht_max(m,n),nudge_level, &
                  nudge_above_bl,nudge_in_bl,wind_transition_m,p_proxy(:nj),q2m,nudge_q2m, &
                  gflux(m,n,tile_first:tile_last),lw_net(m,n,tile_first:tile_last), &
                  sw_net(m,n,tile_first:tile_last),h0(m,n,tile_first:tile_last), &
                  e0(m,n,tile_first:tile_last),u_era_tile(:,tile_first:tile_last), &
                  v_era_tile(:,tile_first:tile_last),t_era_tile(:,tile_first:tile_last), &
                  rate_uv_tile(:,tile_first:tile_last),rate_v_tile(:,tile_first:tile_last), &
                  rate_t_tile(:,tile_first:tile_last),du_tile(:,tile_first:tile_last), &
                  dv_tile(:,tile_first:tile_last),dt_tile(:,tile_first:tile_last), &
                  wind_constraint_tile(:,tile_first:tile_last),constraint_v_tile(:,tile_first:tile_last), &
                  bl_used(m,n),trans_used(m,n),tke_bl_tile(tile_first:tile_last))
!$OMP END CRITICAL(ABL_PHYSICS_STATE)
              enddo
              ice_snow_thick(m,n,:)=sit(m,n,:)+snt(m,n,:)
            else
            do n_si = 1, ncat
                ! In fixed-thickness experiments an inactive tile cannot
                ! acquire area within this step. Interactive melt modes
                ! retain the old integration path until coupling is revised.
                if (tile_fraction(n_si)<=0. .and. do_si_coupling==-1) cycle

                ! q2m is an atmospheric reference, not a skin boundary.

                ! SOILTDM must see the OLD zsoil/tsoil grid so it can remap
                ! temperatures if sit+snt changes. Other legacy schemes retain
                ! their previous grid-regeneration behaviour.
                if (abs(do_si_coupling) /= 1) then
                    call compute_dzeta(ice_snow_thick(m,n,n_si), ct_ice(m,n,n_si), dzeta(m,n,n_si), ni)
                    call subsoilt_dedzs(dedzs(m,n,:,n_si),zsoil(m,n,:,n_si),dzeta(m,n,n_si),ct_ice(m,n,n_si),ni)
                endif

                ! print *, "TRACK MAIN u:A ",u_each_cat(m,n,31,n_si)

                ! Diagnostic safety: physics_vars holds shared column state.
!$OMP CRITICAL(ABL_PHYSICS_STATE)
                call Integrate_NeXtSIM_ABL( &
                  albedo(m,n,n_si),                                         & ! Internal or from coupler?
                  t_hPa(m,n,:), u_hPa(m,n,:), v_hPa(m,n,:),                 &
                  ug_column,vg_column,                                       &
                  sdlw, sdsw,                                               & ! From file
                  slon,                                                     & ! See above
                  semis(m,n,n_si),                                          & ! Internal or from coupler?
                  rlat(m,n),                                                &
                  z0(m,n,n_si),                                                    & ! constant z0 for now...Internal or from coupler?
!                  ct_ice(m,n,n_si),  &
    !              z0(m,n),                                                  & ! Internal or from coupler?
!                  taur(m,n),                                                & ! Internal variable
                  ps_forcing,                                               & ! ERA5 surface pressure
                  ds, ha, jd,                                               &
                  nj,                                                       & ! Number of vertical grid points
                  nv,                                                       & ! Always 6?
                  dedzm,dedzt,zm,zt,                                        & ! Output grid definitions?
!                  sic(m,n,n_si), 
                  sit(m,n,n_si), snt(m,n,n_si),sst(m,n),   & ! used for conductive heat flux !!! WILL NEED THESE TO BE MULTIDIMENSIONAL
                  u_each_cat(m,n,:,n_si), v_each_cat(m,n,:,n_si), t_each_cat(m,n,:,n_si), &
                  q_each_cat(m,n,:,n_si), qi_each_cat(m,n,:,n_si),        & ! prognostics
                  e_each_cat(m,n,:,n_si), ep_each_cat(m,n,:,n_si), uw_each_cat(m,n,:,n_si), &
                  vw_each_cat(m,n,:,n_si), wt_each_cat(m,n,:,n_si),     & ! prognostics
                  wq_each_cat(m,n,:,n_si), wqi_each_cat(m,n,:,n_si), km_each_cat(m,n,:,n_si), &
                  kh_each_cat(m,n,:,n_si), ustar_each_cat(m,n,n_si),  & ! prognostics
                  p_each_cat(m,n,:,n_si), tld_each_cat(m,n,:,n_si), & 
                  blht_each_cat(m,n,n_si), rif_blht_each_cat(m,n,n_si),blht_max(m,n),           &  ! prognostics
                  ni,                                                       &
                  dedzs(m,n,:,n_si),tsoil(m,n,:,n_si),zsoil(m,n,:,n_si),dzeta(m,n,n_si),         &    ! for "soil" temperatures
                  ct_ice(m,n,n_si), &
                  do_si_coupling, nudge_level, nudge_above_bl, nudge_in_bl, nudge_grad, &
                  wind_transition_m, &
                  gflux(m,n,n_si), lw_net(m,n,n_si), sw_net(m,n,n_si), h0(m,n,n_si), e0(m,n,n_si), &
                  u_era_tile(:,n_si), v_era_tile(:,n_si), p_proxy(:nj), q2m, nudge_q2m, &
                  t_era_tile(:,n_si),rate_uv_tile(:,n_si),rate_t_tile(:,n_si), &
                  du_tile(:,n_si),dv_tile(:,n_si),dt_tile(:,n_si), &
                  bl_used(m,n),trans_used(m,n),tke_bl_tile(n_si),wind_constraint_tile(:,n_si), &
                  rate_v_tile(:,n_si),constraint_v_tile(:,n_si))
!$OMP END CRITICAL(ABL_PHYSICS_STATE)
             
                ! Keep the derived total thickness synchronized with sit/snt.
                ! In interactive SOILTDM mode these may have changed through melt.
                ice_snow_thick(m,n,n_si) = sit(m,n,n_si) + snt(m,n,n_si)

                ! If a SOILTDM ice category melts completely, transfer its
                ! area fraction to the open-water category (ncat). Partial melt
                ! changes thickness only; concentration remains unchanged.
                if (do_si_coupling == 1 .and. n_si < ncat) then
                    if (ice_snow_thick(m,n,n_si) <= 1.e-8) then
                        sic(m,n,ncat) = min(1., sic(m,n,ncat) + sic(m,n,n_si))
                        sic(m,n,n_si) = 0.
                    endif
                endif

                ! print *, "TRACK MAIN u:B ",u_each_cat(m,n,31,n_si)
 
            enddo
            endif ! surface_tiling_mode

            !! After each loop, make sure we update the main arrays with a
            !merged column. BUT only use this merged array to force the next
            !timestep if it is a nextsim coupling timestep and we have new ice
            !inputs
            u_sum_cat(:) = 0
            v_sum_cat(:) = 0
            u_Pa_to_z(m,n,:) = 0.
            v_Pa_to_z(m,n,:) = 0.
            t_era_out(m,n,:)=0.; rate_uv_out(m,n,:)=0.; rate_t_out(m,n,:)=0.
            wind_constraint_out(m,n,:)=0.; rate_v_out(m,n,:)=0.; constraint_v_out(m,n,:)=0.
            du_out(m,n,:)=0.; dv_out(m,n,:)=0.; dt_out(m,n,:)=0.; tke_bl_out(m,n)=0.
            t_sum_cat(:) = 0
            q_sum_cat(:) = 0
            qi_sum_cat(:) = 0
            e_sum_cat(:) = 0
            ep_sum_cat(:) = 0
            uw_sum_cat(:) = 0
            vw_sum_cat(:) = 0
            wt_sum_cat(:) = 0
            wq_sum_cat(:) = 0
            wqi_sum_cat(:) = 0
            km_sum_cat(:) = 0
            kh_sum_cat(:) = 0
            ustar_sum_cat = 0
            p_sum_cat(:) = 0
            tld_sum_cat(:) = 0
            blht_sum_cat = 0
            rif_blht_sum_cat = 0
            tke_bl_by_cat(m,n,:)=-9999.
            ri_bl_by_cat(m,n,:)=-9999.
            stress_bl_by_cat(m,n,:)=-9999.

            ! Refresh after any interactive melting changed the areas.
            call canonical_tile_fractions(sic(m,n,:),do_tiling.ne.0,tile_fraction,fractions_ok)
            if (.not. fractions_ok) then
              print *, 'Invalid tile fractions at m,n=',m,n,sic(m,n,:)
              error stop 'Invalid tile fractions'
            endif
            sic(m,n,:)=tile_fraction
            do n_si = 1, ncat
              area_conc=tile_fraction(n_si)
              if (area_conc <= 0.) cycle
              u_sum_cat = u_sum_cat + u_each_cat(m,n,:,n_si)*area_conc
              v_sum_cat = v_sum_cat + v_each_cat(m,n,:,n_si)*area_conc
              ! Use identical tile weights for ERA5 comparison profiles.
              u_Pa_to_z(m,n,:)=u_era_tile(:,n_si)
              v_Pa_to_z(m,n,:)=v_era_tile(:,n_si)
              t_era_out(m,n,:)=t_era_tile(:,n_si)
              rate_uv_out(m,n,:)=rate_uv_out(m,n,:)+area_conc*rate_uv_tile(:,n_si)
              wind_constraint_out(m,n,:)=wind_constraint_tile(:,n_si)
              rate_v_out(m,n,:)=rate_v_tile(:,n_si)
              constraint_v_out(m,n,:)=constraint_v_tile(:,n_si)
              rate_t_out(m,n,:)=rate_t_out(m,n,:)+area_conc*rate_t_tile(:,n_si)
              du_out(m,n,:)=du_out(m,n,:)+area_conc*du_tile(:,n_si)
              dv_out(m,n,:)=dv_out(m,n,:)+area_conc*dv_tile(:,n_si)
              dt_out(m,n,:)=dt_out(m,n,:)+area_conc*dt_tile(:,n_si)
              ! Snapshot each diagnostic before the merged experiment
              ! overwrites column fields. Inactive/invalid tiles stay missing.
              if (blht_each_cat(m,n,n_si)>=0.) tke_bl_by_cat(m,n,n_si)=blht_each_cat(m,n,n_si)
              if (rif_blht_each_cat(m,n,n_si)>=0.) ri_bl_by_cat(m,n,n_si)=rif_blht_each_cat(m,n,n_si)
              stress_bl_by_cat(m,n,n_si)=min(zm(nj), &
                stress_bl_height(zt,uw_each_cat(m,n,:,n_si),vw_each_cat(m,n,:,n_si)))
              if (stress_bl_by_cat(m,n,n_si)<0.) stress_bl_by_cat(m,n,n_si)=-9999.
              t_sum_cat = t_sum_cat + t_each_cat(m,n,:,n_si)*area_conc
              q_sum_cat = q_sum_cat + q_each_cat(m,n,:,n_si)*area_conc
              qi_sum_cat = qi_sum_cat + qi_each_cat(m,n,:,n_si)*area_conc
              e_sum_cat = e_sum_cat + e_each_cat(m,n,:,n_si)*area_conc
              ep_sum_cat = ep_sum_cat + ep_each_cat(m,n,:,n_si)*area_conc
              uw_sum_cat = uw_sum_cat + uw_each_cat(m,n,:,n_si)*area_conc
              vw_sum_cat = vw_sum_cat + vw_each_cat(m,n,:,n_si)*area_conc
              wt_sum_cat = wt_sum_cat + wt_each_cat(m,n,:,n_si)*area_conc
              wq_sum_cat = wq_sum_cat + wq_each_cat(m,n,:,n_si)*area_conc
              wqi_sum_cat = wqi_sum_cat + wqi_each_cat(m,n,:,n_si)*area_conc
              km_sum_cat = km_sum_cat + km_each_cat(m,n,:,n_si)*area_conc
              kh_sum_cat = kh_sum_cat + kh_each_cat(m,n,:,n_si)*area_conc
              ustar_sum_cat = ustar_sum_cat + ustar_each_cat(m,n,n_si)*area_conc
              p_sum_cat = p_sum_cat + p_each_cat(m,n,:,n_si)*area_conc
              tld_sum_cat = tld_sum_cat + tld_each_cat(m,n,:,n_si)*area_conc
              ! BL depths are aggregated below using validity-aware weights.
            enddo
      
            ! In common-ABL mode stress depth and friction velocity
            ! belong to the single common atmosphere. The first face
            ! retains each tile's applied flux in category outputs.
            if (surface_tiling_mode==1) then
              ustar_sum_cat=(uw_sum_cat(1)**2+vw_sum_cat(1)**2)**.25
              do n_si=1,ncat
                if (tile_fraction(n_si)<=0.) cycle
                stress_bl_by_cat(m,n,n_si)=min(zm(nj),stress_bl_height(zt,uw_sum_cat,vw_sum_cat))
                if (stress_bl_by_cat(m,n,n_si)<0.) stress_bl_by_cat(m,n,n_si)=-9999.
              enddo
            endif
            ! Each definition is evaluated for the same active tiles.
            tke_bl_out(m,n)=mean_active_bl(tile_fraction,tke_bl_by_cat(m,n,:))
            rif_blht_sum_cat=mean_active_bl(tile_fraction,ri_bl_by_cat(m,n,:))
            stress_bl_out(m,n)=mean_active_bl(tile_fraction,stress_bl_by_cat(m,n,:))
            blht_sum_cat=tke_bl_out(m,n)
            ! TKE alone controls nudging and the UG/VG sampling height.
            blht_raw=max_active_bl(tile_fraction,tke_bl_by_cat(m,n,:))
            tke_bl_max_out(m,n)=blht_raw
            ri_bl_max_out(m,n)=max_active_bl(tile_fraction,ri_bl_by_cat(m,n,:))
            stress_bl_max_out(m,n)=max_active_bl(tile_fraction,stress_bl_by_cat(m,n,:))
            if (tke_bl_max_out(m,n)<0.) tke_bl_max_out(m,n)=-9999.
            if (ri_bl_max_out(m,n)<0.) ri_bl_max_out(m,n)=-9999.
            if (stress_bl_max_out(m,n)<0.) stress_bl_max_out(m,n)=-9999.
            ! Filter the forcing height only, in both directions.
            blht_max(m,n)=filtered_forcing_height(blht_max(m,n),blht_raw,zm(nj),real(ds))

            ! now, add the new averaged arrays back to those to be carried
            ! forward
            u(m,n,:) = u_sum_cat
            v(m,n,:) = v_sum_cat
            t(m,n,:) = t_sum_cat
            q(m,n,:) = q_sum_cat 
            qi(m,n,:) = qi_sum_cat 
            e(m,n,:) = e_sum_cat  
            ep(m,n,:) = ep_sum_cat 
            uw(m,n,:) = uw_sum_cat 
            vw(m,n,:) = vw_sum_cat 
            wt(m,n,:) = wt_sum_cat 
            wq(m,n,:) = wq_sum_cat 
            wqi(m,n,:) = wqi_sum_cat 
            km(m,n,:) = km_sum_cat 
            kh(m,n,:) = kh_sum_cat 
            ustar(m,n) = ustar_sum_cat 
            p(m,n,:) = p_sum_cat 
            tld(m,n,:) = tld_sum_cat 
            blht(m,n) = blht_sum_cat 
            rif_blht(m,n) = rif_blht_sum_cat 

          endif
         enddo
        enddo
!$OMP END DO

        time = time + dt;
        merge_cnt = merge_cnt + ds

        if (repeat_forcing.eq.-1) then
            loaded_already = 1
        endif
        ! print *, "iteration done: merge_cnt is now ",merge_cnt
!$OMP MASTER
        ! Outputing surface values
        ! surface variable every mnt_out _minutes_
        mnt_out_ds = int(mnt_out*60./ds)
        IF(MOD(jm,mnt_out_ds).eq.0) then 
          ! mnt_out to number timesteps HCR
          call srfv_all%append_time(time)
          call srfv_all%append_var("E0", e(:,:,1))
          call srfv_all%append_var("u*", ustar)
          call srfv_all%append_var("uw", uw(:,:,1))
          call srfv_all%append_var("vw", vw(:,:,1))
          call srfv_all%append_var("wt", wt(:,:,1))
          call srfv_all%append_var("km", km(:,:,1))
          call srfv_all%append_var("kh", kh(:,:,1))
    !        call srfv_all%append_var("1/LO", wlo)
          call srfv_all%append_var("T0", t(:,:,1))
          call srfv_all%append_var("blht", blht)
          call srfv_all%append_var("blht_nudge", bl_used)
          call srfv_all%append_var("blht_next", blht_max)
          call srfv_all%append_var("transition_width", trans_used)
          call srfv_all%append_var("blht_tke", tke_bl_out)
          call srfv_all%append_var("blht_ri", rif_blht)
          call srfv_all%append_var("blht_tke_max",tke_bl_max_out)
          call srfv_all%append_var("blht_ri_max",ri_bl_max_out)
          call srfv_all%append_var("blht_stress_max",stress_bl_max_out)
          call srfv_all%append_var("ug_proxy", ug_proxy_out)
          call srfv_all%append_var("vg_proxy", vg_proxy_out)
          call srfv_all%append_var("ug_ref_z", ug_ref_z_out)
          call srfv_all%append_var("ug_ref_p_hpa", ug_ref_p_out)
          call srfv_all%append_var("ug_proxy_status", ug_status_out)
          do n_si=1,ncat
              write(bl_cat_id,'(I1)') n_si
              call srfv_all%append_var("blht_col"//bl_cat_id,tke_bl_by_cat(:,:,n_si))
              call srfv_all%append_var("blht_tke_col"//bl_cat_id,tke_bl_by_cat(:,:,n_si))
              call srfv_all%append_var("blht_ri_col"//bl_cat_id,ri_bl_by_cat(:,:,n_si))
              call srfv_all%append_var("blht_stress_col"//bl_cat_id,stress_bl_by_cat(:,:,n_si))
          enddo
          call srfv_all%append_var("rif_blht", rif_blht)
          call srfv_all%append_var("blht_stress", stress_bl_out)

          call srfv_balance%append_time(time)
          call srfv_balance%append_var("gflux1",gflux(:,:,1))
          call srfv_balance%append_var("lw_net1",lw_net(:,:,1))
          call srfv_balance%append_var("sw_net1",sw_net(:,:,1))
          call srfv_balance%append_var("h01",h0(:,:,1))
          call srfv_balance%append_var("e01",e0(:,:,1))
          if (ncat.gt.1) then
          call srfv_balance%append_var("gflux2",gflux(:,:,2))
          call srfv_balance%append_var("lw_net2",lw_net(:,:,2))
          call srfv_balance%append_var("sw_net2",sw_net(:,:,2))
          call srfv_balance%append_var("h02",h0(:,:,2))
          call srfv_balance%append_var("e02",e0(:,:,2))
          endif
          if (ncat.gt.2) then
            call srfv_balance%append_var("gflux3",gflux(:,:,3))
            call srfv_balance%append_var("lw_net3",lw_net(:,:,3))
            call srfv_balance%append_var("sw_net3",sw_net(:,:,3))
            call srfv_balance%append_var("h03",h0(:,:,3))
            call srfv_balance%append_var("e03",e0(:,:,3))
          endif
          call ERA_vals%append_time(time)
          call ERA_vals%append_var("ERA_t",t_hPa)
          call ERA_vals%append_var("ERA_u",u_hPa)
          call ERA_vals%append_var("ERA_v",v_hPa)

          ! Heather moved to here so we have more frequent output
          call Met%append_time(time)
          call Met%append_var("u", u)
          call Met%append_var("v", v)
          call Met%append_var("t", t)
          call Met%append_var("p", p)
          call Met%append_var("q", q)
          call Met%append_var("qi", qi)
          call Met%append_var("u_from_ERA", u_Pa_to_z)
          call Met%append_var("v_from_ERA", v_Pa_to_z)
          call Met%append_var("t_from_ERA", t_era_out)
          call Met%append_var("lambda_uv",rate_uv_out)
          call Met%append_var("wind_constraint",wind_constraint_out)
          call Met%append_var("lambda_v",rate_v_out)
          call Met%append_var("wind_constraint_v",constraint_v_out)
          call Met%append_var("p_from_ERA",p_ref_out)
          call Met%append_var("lambda_t",rate_t_out)
          call Met%append_var("nudge_du",du_out)
          call Met%append_var("nudge_dv",dv_out)
          call Met%append_var("nudge_dt",dt_out)
          print *, "Should have appended... HCR2026"

          call Met_SI1%append_time(time)
          call Met_SI1%append_var("u", u_each_cat(:,:,:,1))
          call Met_SI1%append_var("v", v_each_cat(:,:,:,1))
          call Met_SI1%append_var("t", t_each_cat(:,:,:,1))
          call Met_SI1%append_var("p", p_each_cat(:,:,:,1))
          call Met_SI1%append_var("q", q_each_cat(:,:,:,1))
          call Met_SI1%append_var("qi", qi_each_cat(:,:,:,1))

          call ice_layers%append_time(time)
          call ice_layers%append_var("tsoil1",tsoil(:,:,:,1))
          call ice_layers%append_var("zsoil1",zsoil(:,:,:,1))
          call ice_layers%append_var("ice_snow_thick1",ice_snow_thick(:,:,1))
          call ice_layers%append_var("ice_conc1",sic(:,:,1))

          if (ncat.gt.1) then 
              call Met_SI2%append_time(time)
              call Met_SI2%append_var("u", u_each_cat(:,:,:,2))
              call Met_SI2%append_var("v", v_each_cat(:,:,:,2))
              call Met_SI2%append_var("t", t_each_cat(:,:,:,2))
              call Met_SI2%append_var("p", p_each_cat(:,:,:,2))
              call Met_SI2%append_var("q", q_each_cat(:,:,:,2))
              call Met_SI2%append_var("qi", qi_each_cat(:,:,:,2))

              call ice_layers%append_var("tsoil2",tsoil(:,:,:,2))
              call ice_layers%append_var("zsoil2",zsoil(:,:,:,2))
              call ice_layers%append_var("ice_snow_thick2",ice_snow_thick(:,:,2))
              call ice_layers%append_var("ice_conc2",sic(:,:,2))

              if (ncat.gt.2) then      
                  call Met_SI3%append_time(time)
                  call Met_SI3%append_var("u", u_each_cat(:,:,:,3))
                  call Met_SI3%append_var("v", v_each_cat(:,:,:,3))
                  call Met_SI3%append_var("t", t_each_cat(:,:,:,3))
                  call Met_SI3%append_var("p", p_each_cat(:,:,:,3))
                  call Met_SI3%append_var("q", q_each_cat(:,:,:,3))
                  call Met_SI3%append_var("qi", qi_each_cat(:,:,:,3))

                  call ice_layers%append_var("tsoil3",tsoil(:,:,:,3))
                  call ice_layers%append_var("zsoil3",zsoil(:,:,:,3))
                  call ice_layers%append_var("ice_snow_thick3",ice_snow_thick(:,:,3))
                  call ice_layers%append_var("ice_conc3",sic(:,:,3))
              endif
          endif

        ENDIF
!$OMP END MASTER

        ! I am doing this here rather than in the previous loop because otherwise Met_SI* are not output correctly
        if (do_tiling.eq.1 .and. surface_tiling_mode==0) then
!$OMP DO
          do m = 1, mgr
            do n = 1, ngr
              if (do_merge_columns.eq.1) then
                do n_si = 1,ncat
                  ! Now reinitialise
                  u_each_cat(m,n,:,n_si) = u(m,n,:)*1.
                  v_each_cat(m,n,:,n_si) = v(m,n,:)*1.
                  t_each_cat(m,n,:,n_si) = t(m,n,:)*1.
                  q_each_cat(m,n,:,n_si) = q(m,n,:)*1.
                  qi_each_cat(m,n,:,n_si) = qi(m,n,:)*1.
                  e_each_cat(m,n,:,n_si) = e(m,n,:)*1.
                  ep_each_cat(m,n,:,n_si) = ep(m,n,:)*1.
                  uw_each_cat(m,n,:,n_si) = uw(m,n,:)*1.
                  vw_each_cat(m,n,:,n_si) = vw(m,n,:)*1.
                  wt_each_cat(m,n,:,n_si) = wt(m,n,:)*1.
                  wq_each_cat(m,n,:,n_si) = wq(m,n,:)*1.
                  wqi_each_cat(m,n,:,n_si) = wqi(m,n,:)*1.
                  km_each_cat(m,n,:,n_si) = km(m,n,:)*1.
                  kh_each_cat(m,n,:,n_si) = kh(m,n,:)*1.
                  ustar_each_cat(m,n,n_si) = ustar(m,n)*1.
                  p_each_cat(m,n,:,n_si) = p(m,n,:)*1.
                  tld_each_cat(m,n,:,n_si) = tld(m,n,:)*1.
                  blht_each_cat(m,n,n_si) = blht(m,n)*1.
                  rif_blht_each_cat(m,n,n_si) = rif_blht(m,n)*1.
                enddo
              endif 
            enddo
          enddo
!$OMP END DO
        endif

      enddo

!$OMP MASTER
      IF(MOD(jh,hr_out).eq.0) then
        call Turb%append_time(time)
        call Turb%append_var("e", e)
        call Turb%append_var("uw",uw )
        call Turb%append_var("vw", vw)
        call Turb%append_var("tld", tld)
        call Turb%append_var("ep", ep)
        call Turb%append_var("km", km)
        call Turb%append_var("kh", kh)
        call Turb%append_var("wq", wq)
        call Turb%append_var("wqi", wqi)
  !      call Turb%append_var("rnet", rnet)
        call Turb%append_var("wt", wt)
        call Turb%append_var("e_col1",e_each_cat(:,:,:,1))
        call Turb%append_var("wt_col1",wt_each_cat(:,:,:,1))
        call Turb%append_var("uw_col1",uw_each_cat(:,:,:,1))
        call Turb%append_var("vw_col1",vw_each_cat(:,:,:,1))
        if (ncat.gt.1) then
            call Turb%append_var("e_col2",e_each_cat(:,:,:,2))
            call Turb%append_var("wt_col2",wt_each_cat(:,:,:,2))
            call Turb%append_var("uw_col2",uw_each_cat(:,:,:,2))
            call Turb%append_var("vw_col2",vw_each_cat(:,:,:,2))
            if (ncat.gt.2) then
                call Turb%append_var("e_col3",e_each_cat(:,:,:,3))
                call Turb%append_var("wt_col3",wt_each_cat(:,:,:,3))
                call Turb%append_var("uw_col3",uw_each_cat(:,:,:,3))
                call Turb%append_var("vw_col3",vw_each_cat(:,:,:,3))
            endif
        endif

      ENDIF
!$OMP END MASTER

    enddo
  enddo
  deallocate(u_era_tile, v_era_tile, p_proxy,t_era_tile,rate_uv_tile,rate_t_tile, &
             du_tile,dv_tile,dt_tile,tke_bl_tile,wind_constraint_tile,rate_v_tile,constraint_v_tile)
!$OMP END PARALLEL

  CONTAINS

    REAL FUNCTION hourint(t, val0, val1) RESULT(output)

      REAL, INTENT(IN) :: t, val0, val1

      output=-9999.
    if (t <= 0.) then
      if (ieee_is_finite(val0) .and. val0 > -9999. .and. abs(val0)<1.e19) output=val0
    elseif (t >= 1.) then
      if (ieee_is_finite(val1) .and. val1 > -9999. .and. abs(val1)<1.e19) output=val1
    elseif (ieee_is_finite(val0) .and. ieee_is_finite(val1)) then
      if (min(val0,val1)>-9999. .and. max(abs(val0),abs(val1))<1.e19) output=(1.-t)*val0+t*val1
    endif
!      output = t*val0 + (1.-t)*val1

    END FUNCTION hourint

    !    write(*,*) "error: unable to open the file", filename
    !    stop
    !  endif
   
    !  read(unitN,*) out_merge_timestep

    !  close(unitN)

    !END FUNCTION read_merge_timestep


END PROGRAM ABL
