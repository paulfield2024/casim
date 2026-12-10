module homogeneous
  use variable_precision, only: wp
  use passive_fields, only: rho, pressure, w, exner
  use mphys_switches, only: i_qv, i_ql, i_qi, i_ni, i_th , hydro_complexity, i_am6, i_an2, l_2mi, l_2ms, l_2mg &
       , i_ns, i_ng, iopt_inuc, i_am7, i_an6, i_am9 , i_m3r, i_m3g, i_qr, i_qg, i_nr, i_ng, i_nl          &
       , isol, i_am4, i_am8, active_ice, l_process, l_prf_cfrac                                         &
       , i_am1, i_an1, i_am2, i_an2, i_am3, i_an3, aero_index, l_ukca_casim
  use process_routines, only: process_rate, i_homr, i_homc, i_dhomc, i_dhomr, i_homa, i_dhoma
  use mphys_parameters, only: rain_params, graupel_params, cloud_params, ice_params, T_hom_freeze, &
       nucleated_ice_mass
  use mphys_constants, only:  Ls, cp, Mw, g, Rd, Ru, Lv, Lf, Dv, Rv, rhow
  use qsat_funs, only: qsaturation, qisaturation
  use thresholds, only: thresh_small, thresh_tidy
  use aerosol_routines, only: aerosol_phys, aerosol_chem, aerosol_active, upperpartial_moment_logn
  use distributions, only: dist_lambda, dist_mu, dist_n0
  use special, only: GammaFunc, pi
  use m3_incs, only: m3_inc_type2, m3_inc_type4

  implicit none

  character(len=*), parameter, private :: ModuleName='HOMOGENEOUS'

contains

  !> Calculates immersion freezing of rain drops
  !> See Bigg 1953
  subroutine ihom_rain(ixy_inner, dt, nz, l_Tcold, qfields, l_sigevap, aeroact, dustliq,  &
                      procs, aerosol_procs)

    USE yomhook, ONLY: lhook, dr_hook
    USE parkind1, ONLY: jprb, jpim

    implicit none

    integer, intent(in) :: ixy_inner
    real(wp), intent(in) :: dt
    integer, intent(in) :: nz
    logical, intent(in) :: l_Tcold(:)
    real(wp), intent(in), target :: qfields(:,:)
    type(aerosol_active), intent(in) :: aeroact(:), dustliq(:)
    type(process_rate), intent(inout), target :: procs(:,:)

    ! optional aerosol fields to be processed
    type(process_rate), intent(inout), target :: aerosol_procs(:,:)

    logical, intent(in) :: l_sigevap(:) ! logical to determine significant evaporation

    real(wp) :: dmass, dnumber, dmac, coef, dmadl
!    real(wp) :: dm1, dm2, dm3, dm3_g, m1, m2, m3
    real(wp) :: n0, lam, mu

    real(wp) :: th
    real(wp) :: qr, nr

    real(wp) :: Tc

    real(wp), parameter :: A_bigg = 0.66, B_bigg = 100.0

    logical :: l_condition, l_freezeall
    logical :: l_ziegler=.true.

    integer :: k

    character(len=*), parameter :: RoutineName='IHOM_RAIN'

    INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
    INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
    REAL(KIND=jprb)               :: zhook_handle

    !--------------------------------------------------------------------------
    ! End of header, no more declarations beyond here
    !--------------------------------------------------------------------------
    IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

    do k = 1, nz
       if (l_Tcold(k)) then 
          th = qfields(k, i_th)
          Tc = th*exner(k,ixy_inner) - 273.15
          qr = qfields(k, i_qr)
          if (rain_params%l_2m)then
             nr = qfields(k, i_nr)
          else
             nr = 1000. ! PRAGMATIC SM HACK
          end if
          
          l_condition=(Tc < -4.0 .and. qr > thresh_small(i_qr) .and. .not. l_sigevap(k))
          l_freezeall=.false.
          if (l_condition) then
             
             n0 = dist_n0(k,rain_params%id)
             mu = dist_mu(k,rain_params%id)
             lam = dist_lambda(k,rain_params%id)
             
             if (l_ziegler) then
                dnumber = B_bigg*(exp(-A_bigg*Tc)-1.0)*rho(k,ixy_inner)*qr/rain_params%density
                dnumber = min(dnumber, nr/dt)
                dmass = (qr/nr)*dnumber
             else
                coef = B_bigg*(pi/6.0)*(exp(-A_bigg*Tc)-1.0)/rho(k,ixy_inner)               &
                     * n0 /(lam*lam*lam)/GammaFunc(1.0 + mu)
                
                dmass = coef * rain_params%c_x * lam**(-rain_params%d_x)          &
                     * GammaFunc(4.0 + mu + rain_params%d_x)
                
                dnumber = coef                                                    &
                     * GammaFunc(4.0 + mu)
                
             end if
             
             ! PRAGMATIC HACK - FIX ME
             ! If most of the drops are frozen, do all of them
             if (dmass*dt >0.95*qr .or. dnumber*dt > 0.95*nr) then
                dmass=qr/dt
                dnumber=nr/dt
                l_freezeall=.true.
             end if

             procs(i_qr, i_homr%id)%column_data(k) = -dmass
             procs(i_qg, i_homr%id)%column_data(k) = dmass
             
             if (rain_params%l_2m) then
                procs(i_nr, i_homr%id)%column_data(k) = -dnumber
             end if
             if (graupel_params%l_2m) then
                procs(i_ng, i_homr%id)%column_data(k) = dnumber
             end if
             ! 3-moment code is commented for future implementation
             ! if (rain_params%l_3m) then
             !   if (l_freezeall) then
             !     dm3=-qfields(k,i_m3r)/dt
             !   else
             !     m1=qr/rain_params%c_x
             !     m2=qfields(k,i_nr)
             !     m3=qfields(k,i_m3r)
             
             !     dm1=-dt*dmass/rain_params%c_x
             !     dm2=-dt*dnumber
             
             !     call m3_inc_type2(m1, m2, m3, rain_params%p1, rain_params%p2, rain_params%p3, dm1, dm2, dm3)
             !     dm3=dm3/dt
             !   end if
             !   procs(i_m3r, i_homr%id)%column_data(k) = dm3
             ! end if
             
             ! if (graupel_params%l_3m) then
             !   if (rain_params%l_3m) then
             !     call m3_inc_type4(dm3, graupel_params%c_x, rain_params%c_x, rain_params%p3, dm3_g)
             !   else
             !     m1=qfields(k,i_qg)/graupel_params%c_x
             !     m2=qfields(k,i_ng)
             !     m3=qfields(k,i_m3g)
             
             !     dm1=-dt*dmass/graupel_params%c_x
             !     dm2=-dt*dnumber
             !     call m3_inc_type2(m1, m2, m3, graupel_params%p1, graupel_params%p2, graupel_params%p3, dm1, dm2, dm3_g)
             !     dm3_g=dm3_g/dt
             !   end if
             !   procs(i_m3g, i_homr%id)%column_data(k) = dm3_g
             ! end if

             if (l_process) then
                dmac = dnumber*aeroact(k)%mact2_mean

                aerosol_procs(i_am8, i_dhomr%id)%column_data(k) = dmac
                aerosol_procs(i_am4, i_dhomr%id)%column_data(k) = -dmac
                
                ! Dust already in the liquid phase
                dmadl = dnumber*dustliq(k)%mact2_mean*dustliq(k)%nratio2
                if (dmadl /=0.0) then
                   aerosol_procs(i_am9, i_dhomr%id)%column_data(k) = -dmadl
                   aerosol_procs(i_am7, i_dhomr%id)%column_data(k) = dmadl
                end if
             end if
          end if
       end if
    enddo

    IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

  end subroutine ihom_rain

  !> Calculates homogeneous freezing of cloud drops
  !> See Wisener 1972
  subroutine ihom_droplets(ixy_inner, dt, nz, l_Tcold, qfields, aeroact, dustliq, procs, aerosol_procs)

    USE yomhook, ONLY: lhook, dr_hook
    USE parkind1, ONLY: jprb, jpim

    implicit none

    integer, intent(in) :: ixy_inner
    real(wp), intent(in) :: dt
    integer, intent(in) :: nz
    logical, intent(in) :: l_Tcold(:) 
    real(wp), intent(in), target :: qfields(:,:)
    ! aerosol fields
    type(aerosol_active), intent(in) :: aeroact(:), dustliq(:)

    type(process_rate), intent(inout), target :: procs(:,:)
    type(process_rate), intent(inout), target :: aerosol_procs(:,:)

    real(wp) :: dmass, dnumber, dmac, dmadl
!    real(wp) :: m1, m2, m3

    real(wp) :: th
    real(wp) :: qv, ql

    real(wp) :: Tc

    real(wp) :: Tk, cap, rhoi, Ei, Ew, bm, Ai, B0, Bis, aw, dnumberi, &
                ka, min_homog_ni, dniraw, d0_homog
    logical :: l_use_critical_w = .False.  !ni controlled by w and environmental conditions
    logical :: l_use_ni_limit = .False.   !ni limited to max per timestep
    real(wp) :: min_w = 0.0
    
    logical :: l_condition

    integer :: k

    character(len=*), parameter :: RoutineName='IHOM_DROPLETS'


    INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
    INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
    REAL(KIND=jprb)               :: zhook_handle

    !--------------------------------------------------------------------------
    ! End of header, no more declarations beyond here
    !--------------------------------------------------------------------------
    IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

    do k = 1, nz
       if (l_Tcold(k)) then
          th = qfields(k, i_th)
          Tc = th*exner(k,ixy_inner) - 273.15
          ql = qfields(k, i_ql) 
          
          l_condition=(Tc < T_hom_freeze .and. ql > thresh_tidy(i_ql))
          if (l_condition) then
             dmass=min(ql, cp*(T_hom_freeze - Tc)/Lf)/dt    
             if (cloud_params%l_2m) then    
                dnumber=dmass*(qfields(k, i_nl))/ql   
                dnumberi=dnumber ! this will be overwritten if l_use_critical_W is used   
                
                !limit production to 1/cc in timestep - do this properly with KL but need to adapt for droplets
                if (l_use_ni_limit) then
                   dnumberi=min(dnumber, 1e2)
                   dmass=qfields(k, i_ql)*dnumberi/qfields(k, i_nl)
                endif
                
                if (l_use_critical_w) then
                   !! alternative limiter based on w - this is explicit w. Will overwrite dnumber
                   !! Method is based on derivation for sink of vapour to ice defined on Field et al, 2014, 
                   !! Mixed-phase clouds in a turbulent environment. Part 2: Analytic treatment, 
                   !! https://rmets.onlinelibrary.wiley.com/doi/full/10.1002/qj.2175
                   qv = qfields(k, i_qv)
                   Tk = th*exner(k,ixy_inner)
                   ka=((5.69+0.017*(Tk-273.15))*1e-5) * 418.6 
                   
                   cap=1.0 !assume spheres and radius used
                   rhoi=200.0
                   min_homog_ni=1e2 !kg-1
                   d0_homog=50e-6 !m
                   
                   Ei=qisaturation(Tk,pressure(k,ixy_inner)/100.)*pressure(k,ixy_inner)/ &
                        (qisaturation(Tk,pressure(k,ixy_inner)/100.)+0.62198) !vap press over ice [Pa]
                   Ew=qsaturation(Tk,pressure(k,ixy_inner)/100.)*pressure(k,ixy_inner)/ &
                        (qsaturation(Tk,pressure(k,ixy_inner)/100.)+0.62198) !vap press over liq [Pa]
                   
                   bm=1.0/(qv)+Lv*Lf/(cp*Rv*Tk**2)
                   Ai=1.0/(rhoi*Lf**2/(ka*Rv*Tk**2)+rhoi*Rv*Tk/(Ei*Dv))
                   B0=4.0*pi*cap*rhoi*Ai/rho(k,ixy_inner)
                   Bis=bm*B0*(Ew/Ei-1.0)
                   aw=g/(Rd*Tk)*(Lv*Rd/(cp*Rv*Tk)-1.0)
                   
                   dnumberi=max(w(k,ixy_inner),min_w)*(aw/Bis)/d0_homog  / dt  !convert to a rate
                   dniraw=dnumberi
                   !make max just below limit
                   dnumberi=min(dnumber*0.90, max(min_homog_ni, dnumberi))
                endif
             endif


             procs(i_ql, i_homc%id)%column_data(k)=-dmass  
             procs(i_qi, i_homc%id)%column_data(k)=dmass   
             
             if (cloud_params%l_2m) then
                procs(i_nl, i_homc%id)%column_data(k)=-dnumber   
                if (ice_params%l_2m) then
                   procs(i_ni, i_homc%id)%column_data(k)=dnumberi   
                   ! if l_use_critical_w or l_limit_ni is true then 
                   ! dnumber not necessarily equal to dnumberi 
                end if
             end if
             
             
!!!NB if we keep l_use_critical_w approach need to deal with dnumber=/=dnumberi for processing!!

             if (l_process) then
                dmac=dnumber*aeroact(k)%mact1_mean
                
                aerosol_procs(i_am8, i_dhomc%id)%column_data(k)=dmac
                aerosol_procs(i_am4, i_dhomc%id)%column_data(k)=-dmac
                
                ! Dust already in the liquid phase
                dmadl=dnumber*dustliq(k)%mact1_mean*dustliq(k)%nratio1
                if (dmadl /=0.0) then
                   aerosol_procs(i_am9, i_dhomc%id)%column_data(k)=-dmadl
                   aerosol_procs(i_am7, i_dhomc%id)%column_data(k)=dmadl
                end if
             end if
          end if
       end if
    enddo

    IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

  end subroutine ihom_droplets

  !> Homogeneous freezing of soluble (haze) aerosol (Aitken, accumulation and
  !> coarse soluble modes) following:
  !>   Karcher and Lohmann (2002a), JGR, 107(D2), 4010, doi:10.1029/2001JD000470
  !>   Karcher and Lohmann (2002b), JGR, 107(D23), 4698, doi:10.1029/2001JD001429
  !> The polydisperse solution of KL02b (eqs 6, 10a, 11b) is used, with the
  !> freezing threshold Scr (eq 4) and d(lnJ)/dT (eq 5) from KL02a.
  !> Ice forms from vapour on haze droplets when the ice saturation ratio
  !> reaches Scr. Pre-existing ice number is subtracted from the predicted
  !> number, so ice is only added if KL predicts more than already exists.
  subroutine ihom_aerosol(ixy_inner, dt, nz, l_Tcold, qfields, aerophys, aerochem, &
       procs, aerosol_procs)

    USE yomhook, ONLY: lhook, dr_hook
    USE parkind1, ONLY: jprb, jpim

    implicit none

    integer, intent(in) :: ixy_inner
    real(wp), intent(in) :: dt
    integer, intent(in) :: nz
    logical, intent(in) :: l_Tcold(:)
    real(wp), intent(in), target :: qfields(:,:)
    type(aerosol_phys), intent(in) :: aerophys(:)
    type(aerosol_chem), intent(in) :: aerochem(:)
    type(process_rate), intent(inout), target :: procs(:,:)
    type(process_rate), intent(inout), target :: aerosol_procs(:,:)

    integer, parameter :: nbin = 100                ! bins used to integrate KL02b eq 10a
    real(wp), parameter :: kl_kB = 1.380649e-23_wp  ! Boltzmann constant (J/K)
    real(wp), parameter :: kl_NA = 6.02214076e23_wp ! Avogadro constant (1/mol)
    real(wp), parameter :: kl_Ma = 0.02897_wp       ! molar mass of dry air (kg/mol)
    real(wp), parameter :: kl_rhoi = 925.0_wp       ! ice density used by KL02a (kg/m3)
    real(wp), parameter :: kl_alpha = 0.5_wp        ! deposition coefficient (KL02a/b)
    real(wp), parameter :: kl_c = 50.0_wp           ! freezing timescale fit parameter (KL02b eq 4)
    real(wp), parameter :: kl_eps = 0.62198_wp      ! Mw/Ma
    real(wp), parameter :: aw_max = 0.99_wp         ! cap on water activity for haze growth
    real(wp), parameter :: sigma_min = 1.0001_wp    ! avoid log(sigma)=0
    real(wp), parameter :: n_min = 1.0_wp           ! minimum mode number to consider (/m3)
    real(wp), parameter :: frac_aero_max = 0.99_wp  ! max fraction of a mode that can freeze
    ! Max fraction of the vapour excess over ice saturation that nucleation
    ! may take; the remainder is left for explicit deposition in this step
    real(wp), parameter :: frac_vap_max = 0.5_wp

    integer :: k, im, j, nmodes
    logical :: l_found
    real(wp) :: Tk, Tc, wk, p, rhoa, qv, e, esi, esw, qis, Si, Scr
    real(wp) :: m_h2o, vmol, nsat, a1, a2, a3, vth, Dvap, b1, b2, tau, lhs
    real(wp) :: aw, bk, rlo, rhi, dl, rb_lo, rb_hi, rc, rbin, cum, f, rs, sq2
    real(wp) :: ni_new, ni_old, dni, scale, dmass, ri_hat, delta, kap, dmac_tot
    real(wp), allocatable :: nvol(:), rwet(:), gf(:), lnsig(:), dN(:), nfrz(:), dn_kg(:), dmac(:)
    logical, allocatable :: use_mode(:)

    character(len=*), parameter :: RoutineName='IHOM_AEROSOL'

    INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
    INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
    REAL(KIND=jprb)               :: zhook_handle

    !--------------------------------------------------------------------------
    ! End of header, no more declarations beyond here
    !--------------------------------------------------------------------------
    IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

    nmodes = aero_index%nccn
    if (nmodes > 0) then

    allocate(nvol(nmodes), rwet(nmodes), gf(nmodes), lnsig(nmodes), dN(nmodes), &
         nfrz(nmodes), dn_kg(nmodes), dmac(nmodes), use_mode(nmodes))

    m_h2o = Mw/kl_NA      ! mass of one water molecule (kg)
    vmol = m_h2o/kl_rhoi
    sq2 = sqrt(2.0_wp)

    do k = 1, nz
      if (.not. l_Tcold(k)) cycle

      Tk = qfields(k, i_th)*exner(k,ixy_inner)
      Tc = Tk - 273.15_wp
      wk = w(k,ixy_inner)
      if (Tc >= T_hom_freeze .or. wk <= 0.0_wp) cycle

      p = pressure(k,ixy_inner)
      rhoa = rho(k,ixy_inner)
      qv = qfields(k, i_qv)
      e = qv*p/(kl_eps + qv)
      esi = esat_ice_mk(Tk)
      esw = esat_liq_mk(Tk)
      Si = e/esi

      ! Freezing threshold (KL02a eq 4, valid 190-240 K)
      Scr = 2.583_wp - Tk/207.83_wp
      if (Si < Scr) cycle

      ! Soluble modes with significant number (converted to /m3)
      do im = 1, nmodes
        use_mode(im) = aerophys(k)%N(im)*rhoa > n_min .and. aerophys(k)%rd(im) > 0.0_wp
      end do
      if (.not. any(use_mode)) cycle

      ! Thermodynamic coefficients at the freezing point (KL02a eqs 1 and 7)
      nsat = esi/(kl_kB*Tk)
      a1 = Ls*Mw*g/(cp*Ru*Tk*Tk) - kl_Ma*g/(Ru*Tk)
      a2 = 1.0_wp/nsat
      a3 = Ls*Ls*Mw*m_h2o/(cp*p*Tk*kl_Ma)
      vth = sqrt(8.0_wp*kl_kB*Tk/(pi*m_h2o))
      Dvap = 0.211e-4_wp*(Tk/273.15_wp)**1.94_wp*(101325.0_wp/p)
      b1 = vmol*kl_alpha*vth*nsat*(Scr - 1.0_wp)/4.0_wp
      b2 = kl_alpha*vth/(4.0_wp*Dvap)

      ! Freezing timescale (KL02b eq 4 with KL02a eq 5), dry adiabatic cooling
      tau = 1.0_wp/(kl_c*abs(4.37_wp - 0.03_wp*Tk)*g*wk/cp)

      ! Left-hand side of KL02b eq 10a (/m3/s)
      lhs = a1*Scr*wk/(a2 + a3*Scr)

      ! Haze droplet (wet) radii at the freezing point: equilibrium growth at
      ! water activity aw = Scr*esi/esw (Kelvin term neglected)
      aw = min(aw_max, Scr*esi/esw)
      rlo = huge(1.0_wp)
      rhi = 0.0_wp
      do im = 1, nmodes
        if (.not. use_mode(im)) cycle
        if (l_ukca_casim) then
          bk = aerochem(k)%bk(im)*aerochem(k)%epsv(im)
        else
          bk = aerochem(k)%vantHoff(im)*aerochem(k)%epsv(im)*aerochem(k)%density(im)*Mw &
               /(rhow*aerochem(k)%massMole(im))
        end if
        gf(im) = (1.0_wp + bk*aw/(1.0_wp - aw))**(1.0_wp/3.0_wp)
        rwet(im) = gf(im)*aerophys(k)%rd(im)
        lnsig(im) = log(max(aerophys(k)%sigma(im), sigma_min))
        nvol(im) = aerophys(k)%N(im)*rhoa
        rlo = min(rlo, rwet(im)*exp(-5.0_wp*lnsig(im)))
        rhi = max(rhi, rwet(im)*exp(5.0_wp*lnsig(im)))
      end do

      ! Integrate KL02b eq 10a from the largest particles downwards until the
      ! vapour sink balances the supersaturation source; rs is the smallest
      ! haze droplet that freezes
      dl = log(rhi/rlo)/real(nbin, wp)
      cum = 0.0_wp
      nfrz = 0.0_wp
      l_found = .false.
      rs = rlo
      do j = nbin, 1, -1
        rb_lo = rlo*exp(real(j-1, wp)*dl)
        rb_hi = rlo*exp(real(j, wp)*dl)
        rc = sqrt(rb_lo*rb_hi)
        dN = 0.0_wp
        do im = 1, nmodes
          if (.not. use_mode(im)) cycle
          dN(im) = 0.5_wp*nvol(im)*(erfc(log(rb_lo/rwet(im))/(sq2*lnsig(im))) &
               - erfc(log(rb_hi/rwet(im))/(sq2*lnsig(im))))
        end do
        rbin = ri_mono(rc, b1, b2, tau, vmol)*sum(dN)
        if (rbin > 0.0_wp .and. cum + rbin >= lhs) then
          f = (lhs - cum)/rbin
          nfrz = nfrz + f*dN
          rs = rb_hi*(rb_lo/rb_hi)**f
          l_found = .true.
          exit
        end if
        cum = cum + rbin
        nfrz = nfrz + dN
      end do
      ! If the whole spectrum cannot balance the source, all aerosol freezes
      if (.not. l_found) then
        where (use_mode)
          nfrz = nvol
        elsewhere
          nfrz = 0.0_wp
        end where
      end if

      ! Convert to /kg and remove ice already present
      ni_new = sum(nfrz)/rhoa
      if (ni_new <= 0.0_wp) cycle
      ni_old = 0.0_wp
      if (l_2mi) ni_old = qfields(k, i_ni)
      dni = ni_new - ni_old
      if (dni <= thresh_tidy(i_ni)) cycle
      scale = dni/ni_new

      ! Clamp: cannot freeze more than a fraction of each mode
      do im = 1, nmodes
        dn_kg(im) = 0.0_wp
        if (use_mode(im)) dn_kg(im) = min(nfrz(im)/rhoa*scale, frac_aero_max*aerophys(k)%N(im))
      end do
      dni = sum(dn_kg)
      if (dni <= 0.0_wp) cycle

      ! Ice mass at peak supersaturation from the mean radius (KL02b eq 12b).
      ! Subsequent growth is left to the explicit deposition scheme.
      delta = b2*rs
      kap = 2.0_wp*b1*b2*tau/(1.0_wp + delta)**2
      ri_hat = ((1.0_wp + delta)*(1.0_wp + 0.5_wp*sqrt(pi*kap)*erfc_scaled(1.0_wp/sqrt(kap))) &
           - 1.0_wp)/b2
      dmass = dni*max(4.0_wp/3.0_wp*pi*kl_rhoi*ri_hat**3, nucleated_ice_mass)

      ! Clamp: take at most a fraction of the vapour excess over ice
      ! saturation, using the same qisaturation as ensure_saturated
      qis = qisaturation(Tk, p/100.0_wp)
      dmass = min(dmass, frac_vap_max*max(qv - qis, 0.0_wp))
      if (dmass <= 0.0_wp) cycle

      procs(i_qv, i_homa%id)%column_data(k) = -dmass/dt
      procs(i_qi, i_homa%id)%column_data(k) = dmass/dt
      if (l_2mi) procs(i_ni, i_homa%id)%column_data(k) = dni/dt

      if (l_process) then
        ! Soluble mass frozen in each mode: particles with dry radius above
        ! rs/gf (or the whole mode if everything froze)
        dmac = 0.0_wp
        do im = 1, nmodes
          if (.not. use_mode(im) .or. dn_kg(im) <= 0.0_wp) cycle
          if (l_found) then
            dmac(im) = scale*4.0_wp/3.0_wp*pi*aerochem(k)%density(im) &
                 *upperpartial_moment_logn(aerophys(k)%N(im), aerophys(k)%rd(im), &
                 exp(lnsig(im)), 3.0_wp, rs/gf(im))
          else
            dmac(im) = scale*aerophys(k)%M(im)
          end if
          ! Clamp: cannot freeze more than a fraction of each mode's mass
          dmac(im) = min(dmac(im), frac_aero_max*aerophys(k)%M(im))
        end do

        dmac_tot = 0.0_wp
        if (aero_index%i_aitken > 0) then
          im = aero_index%i_aitken
          if (i_an1 > 0) aerosol_procs(i_an1, i_dhoma%id)%column_data(k) = -dn_kg(im)/dt
          if (i_am1 > 0) then
            aerosol_procs(i_am1, i_dhoma%id)%column_data(k) = -dmac(im)/dt
            dmac_tot = dmac_tot + dmac(im)
          end if
        end if
        if (aero_index%i_accum > 0) then
          im = aero_index%i_accum
          if (i_an2 > 0) aerosol_procs(i_an2, i_dhoma%id)%column_data(k) = -dn_kg(im)/dt
          if (i_am2 > 0) then
            aerosol_procs(i_am2, i_dhoma%id)%column_data(k) = -dmac(im)/dt
            dmac_tot = dmac_tot + dmac(im)
          end if
        end if
        if (aero_index%i_coarse > 0) then
          im = aero_index%i_coarse
          if (i_an3 > 0) aerosol_procs(i_an3, i_dhoma%id)%column_data(k) = -dn_kg(im)/dt
          if (i_am3 > 0) then
            aerosol_procs(i_am3, i_dhoma%id)%column_data(k) = -dmac(im)/dt
            dmac_tot = dmac_tot + dmac(im)
          end if
        end if
        ! Frozen soluble mass is carried in the ice
        if (i_am8 > 0) aerosol_procs(i_am8, i_dhoma%id)%column_data(k) = dmac_tot/dt
      end if
    end do

    deallocate(nvol, rwet, gf, lnsig, dN, nfrz, dn_kg, dmac, use_mode)

    end if ! nmodes > 0

    IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

  end subroutine ihom_aerosol

  !> Monodisperse freezing/growth integral R_i,m (KL02b eq 11b), rewritten as
  !> delta**2 + (1+delta)**2*(Ia-1) + (Ib-1) to avoid cancellation, where
  !> Ia = int exp(-x)*sqrt(1+kap*x) dx and Ib = int exp(-x)/sqrt(1+kap*x) dx
  pure function ri_mono(r0, b1, b2, tau, vmol) result(rim)

    implicit none

    real(wp), intent(in) :: r0, b1, b2, tau, vmol
    real(wp) :: rim
    real(wp) :: delta, kap, sk, ee, ia1, ib1

    delta = b2*r0
    kap = 2.0_wp*b1*b2*tau/(1.0_wp + delta)**2
    if (kap < 1.0e-3_wp) then
      ! Small-kappa expansion (slow growth limit)
      ia1 = 0.5_wp*kap - 0.25_wp*kap**2 + 0.375_wp*kap**3
      ib1 = -0.5_wp*kap + 0.75_wp*kap**2 - 1.875_wp*kap**3
    else
      sk = sqrt(kap)
      ee = sqrt(pi)*erfc_scaled(1.0_wp/sk)
      ia1 = 0.5_wp*sk*ee
      ib1 = ee/sk - 1.0_wp
    end if
    rim = 4.0_wp*pi*b1/(vmol*b2*b2*(1.0_wp + delta)) &
         *(delta*delta + (1.0_wp + delta)**2*ia1 + ib1)

  end function ri_mono

  !> Saturation vapour pressure over ice (Pa), Murphy and Koop (2005)
  pure function esat_ice_mk(T) result(es)

    implicit none

    real(wp), intent(in) :: T
    real(wp) :: es

    es = exp(9.550426_wp - 5723.265_wp/T + 3.53068_wp*log(T) - 0.00728332_wp*T)

  end function esat_ice_mk

  !> Saturation vapour pressure over supercooled liquid water (Pa),
  !> Murphy and Koop (2005)
  pure function esat_liq_mk(T) result(es)

    implicit none

    real(wp), intent(in) :: T
    real(wp) :: es

    es = exp(54.842763_wp - 6763.22_wp/T - 4.210_wp*log(T) + 0.000367_wp*T  &
         + tanh(0.0415_wp*(T - 218.8_wp))*(53.878_wp - 1331.22_wp/T          &
         - 9.44523_wp*log(T) + 0.014025_wp*T))

  end function esat_liq_mk
end module homogeneous
