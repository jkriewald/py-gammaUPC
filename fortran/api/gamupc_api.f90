MODULE gamupc_api
  USE ElasticPhotonPhotonFlux
  USE OpticalGlauber_Geometry
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: gamupc_get_nuclear_info
  PUBLIC :: gamupc_set_beams
  PUBLIC :: gamupc_get_beams
  PUBLIC :: gamupc_set_alphaem_elasticphoton
  PUBLIC :: gamupc_set_neutron_tagging
  PUBLIC :: gamupc_set_glauber_mc
  PUBLIC :: gamupc_set_proton_FF_correction
  PUBLIC :: gamupc_set_charge_formfactor
  PUBLIC :: gamupc_flux_pp
  PUBLIC :: gamupc_flux_pp_vec
  PUBLIC :: gamupc_flux_pa_hardsphere
  PUBLIC :: gamupc_flux_pa_hardsphere_vec
  PUBLIC :: gamupc_flux_pa_woodssaxon
  PUBLIC :: gamupc_flux_pa_woodssaxon_vec
  PUBLIC :: gamupc_flux_ab_hardsphere
  PUBLIC :: gamupc_flux_ab_hardsphere_vec
  PUBLIC :: gamupc_flux_ab_woodssaxon
  PUBLIC :: gamupc_flux_ab_woodssaxon_vec
  PUBLIC :: gamupc_deltab_pp_at_x1x2
  PUBLIC :: gamupc_deltab_pp_at_x1x2_vec
  PUBLIC :: gamupc_deltab_ab_at_x1x2
  PUBLIC :: gamupc_deltab_ab_at_x1x2_vec
  PUBLIC :: gamupc_deltab_pa_at_x1x2
  PUBLIC :: gamupc_deltab_pa_at_x1x2_vec
  PUBLIC :: gamupc_deltab_upc_at_w
  PUBLIC :: gamupc_deltab_upc_at_w_vec
  PUBLIC :: gamupc_lgammagamma_upc
  PUBLIC :: gamupc_lgammagamma_upc_vec
  PUBLIC :: gamupc_dlgammagammadw_upc
  PUBLIC :: gamupc_dlgammagammadw_upc_vec
  PUBLIC :: gamupc_generate_proton_Q2
  PUBLIC :: gamupc_generate_proton_Q2_N
  PUBLIC :: gamupc_generate_proton_Q2_vec
  PUBLIC :: gamupc_generate_proton_Q2_N_vec

  PUBLIC :: gamupc_generate_ion_Q2
  PUBLIC :: gamupc_generate_ion_Q2_N
  PUBLIC :: gamupc_generate_ion_Q2_vec
  PUBLIC :: gamupc_generate_ion_Q2_N_vec

  PUBLIC :: gamupc_pnd_proton_edff
  PUBLIC :: gamupc_pnd_proton_edff_vec
  PUBLIC :: gamupc_pnd_proton_chff
  PUBLIC :: gamupc_pnd_proton_chff_vec

  PUBLIC :: gamupc_pnd_ion_chff
  PUBLIC :: gamupc_pnd_ion_chff_vec

  PUBLIC :: gamupc_pflux_proton_EDFF
  PUBLIC :: gamupc_pflux_proton_EDFF_vec
  PUBLIC :: gamupc_pflux_proton_ChFF
  PUBLIC :: gamupc_pflux_proton_ChFF_vec
  PUBLIC :: gamupc_pflux_ion_EDFF
  PUBLIC :: gamupc_pflux_ion_EDFF_vec
  PUBLIC :: gamupc_pflux_ion_ChFF
  PUBLIC :: gamupc_pflux_ion_ChFF_vec




!   REAL(KIND(1d0)),PUBLIC :: EBEAM1, EBEAM2
!   INTEGER, PUBLIC :: A1, Z1, A2, Z2


CONTAINS

  SUBROUTINE gamupc_get_nuclear_info(name,A,Z,R,aa,w)
    IMPLICIT NONE
    CHARACTER(len=7),INTENT(IN)::name
    REAL(KIND(1d0)),INTENT(OUT)::A,Z,R,aa,w
    CALL GetNuclearInfo(name,A,Z,R,aa,w)
  END SUBROUTINE gamupc_get_nuclear_info

  SUBROUTINE gamupc_set_charge_formfactor(flag)
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: flag
    USE_CHARGEFORMFACTOR4PHOTON = flag
  END SUBROUTINE gamupc_set_charge_formfactor

  SUBROUTINE gamupc_set_alphaem_elasticphoton(alphaem)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: alphaem
    alphaem_elasticphoton = alphaem
  END SUBROUTINE gamupc_set_alphaem_elasticphoton

  SUBROUTINE gamupc_set_neutron_tagging(tag1, tag2, conj_sum, sigma)
!   WORKS ONLY FOR p-LEAD or LEAD_LEAD COLLISIONS
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: tag1, tag2
    LOGICAL, INTENT(IN) :: conj_sum
    REAL(KIND(1d0)), INTENT(IN) :: sigma
    
    neutron_tagging(1) = tag1
    neutron_tagging(2) = tag2
    neutron_conj_sum = conj_sum
    NEUTRON_XSIGMA = sigma

  END SUBROUTINE gamupc_set_neutron_tagging

  SUBROUTINE gamupc_set_glauber_mc(flag)
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: flag
    use_MC_Glauber = flag
  END SUBROUTINE gamupc_set_glauber_mc

  SUBROUTINE gamupc_set_proton_FF_correction(flag)
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: flag
    proton_FF_correction = flag
  END SUBROUTINE gamupc_set_proton_FF_correction

  SUBROUTINE gamupc_set_beams(ebeam1, ebeam2, a1, z1, a2, z2)
    IMPLICIT NONE
    INCLUDE 'run90.inc'

    REAL(KIND(1d0)), INTENT(IN) :: ebeam1, ebeam2
    INTEGER, INTENT(IN) :: a1, z1, a2, z2

    ebeamMG5(1) = ebeam1*a1
    ebeamMG5(2) = ebeam2*a2

   !  EBEAM1 = ebeam1
   !  EBEAM2 = ebeam2

   !  A1 = a1
   !  Z1 = z1
   !  A2 = a2
   !  Z2 = z2

   !  nuclearA_beam1 = a1
   !  nuclearZ_beam1 = z1
   !  nuclearA_beam2 = a2
   !  nuclearZ_beam2 = z2

    nb_proton(1) = z1
    nb_proton(2) = z2
    nb_neutron(1) = a1 - z1
    nb_neutron(2) = a2 - z2

  END SUBROUTINE gamupc_set_beams

  SUBROUTINE gamupc_get_beams(ebeam1, ebeam2, a1, z1, a2, z2)
    IMPLICIT NONE
    INCLUDE 'run90.inc'

    REAL(KIND(1d0)), INTENT(OUT) :: ebeam1, ebeam2
    INTEGER, INTENT(OUT) :: a1, z1, a2, z2

    ebeam1 = ebeamMG5(1)/(nb_proton(1) + nb_neutron(1))
    ebeam2 = ebeamMG5(2)/(nb_proton(2) + nb_neutron(2))

    a1 = nb_neutron(1) + nb_proton(1)
    z1 = nb_proton(1)
    a2 = nb_neutron(2) + nb_proton(2)
    z2 = nb_proton(2)
    
  END SUBROUTINE gamupc_get_beams


  REAL(KIND(1d0)) FUNCTION gamupc_flux_pp(x1, x2, force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_flux_pp = PhotonPhotonFlux_pp(x1, x2, .TRUE.)
    ELSE
       gamupc_flux_pp = PhotonPhotonFlux_pp(x1, x2)
    ENDIF
  END FUNCTION gamupc_flux_pp

  SUBROUTINE gamupc_flux_pp_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = PhotonPhotonFlux_pp(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = PhotonPhotonFlux_pp(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_flux_pp_vec

  REAL(KIND(1d0)) FUNCTION gamupc_flux_pa_hardsphere(x1, x2, force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_flux_pa_hardsphere = PhotonPhotonFlux_pA_hardsphere(x1, x2, .TRUE.)
    ELSE
       gamupc_flux_pa_hardsphere = PhotonPhotonFlux_pA_hardsphere(x1, x2)
    ENDIF
  END FUNCTION gamupc_flux_pa_hardsphere

  SUBROUTINE gamupc_flux_pa_hardsphere_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = PhotonPhotonFlux_pA_hardsphere(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = PhotonPhotonFlux_pA_hardsphere(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_flux_pa_hardsphere_vec


  REAL(KIND(1d0)) FUNCTION gamupc_flux_pa_woodssaxon(x1, x2, force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_flux_pa_woodssaxon = PhotonPhotonFlux_pA_WoodsSaxon(x1, x2, .TRUE.)
    ELSE
       gamupc_flux_pa_woodssaxon = PhotonPhotonFlux_pA_WoodsSaxon(x1, x2)
    ENDIF
  END FUNCTION gamupc_flux_pa_woodssaxon

  SUBROUTINE gamupc_flux_pa_woodssaxon_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = PhotonPhotonFlux_pA_WoodsSaxon(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = PhotonPhotonFlux_pA_WoodsSaxon(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_flux_pa_woodssaxon_vec


  REAL(KIND(1d0)) FUNCTION gamupc_flux_ab_hardsphere(x1, x2, force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_flux_ab_hardsphere = PhotonPhotonFlux_AB_hardsphere(x1, x2, .TRUE.)
    ELSE
       gamupc_flux_ab_hardsphere = PhotonPhotonFlux_AB_hardsphere(x1, x2)
    ENDIF
  END FUNCTION gamupc_flux_ab_hardsphere


  SUBROUTINE gamupc_flux_ab_hardsphere_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = PhotonPhotonFlux_AB_hardsphere(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = PhotonPhotonFlux_AB_hardsphere(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_flux_ab_hardsphere_vec


  REAL(KIND(1d0)) FUNCTION gamupc_flux_ab_woodssaxon(x1, x2, force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_flux_ab_woodssaxon = PhotonPhotonFlux_AB_WoodsSaxon(x1, x2, .TRUE.)
    ELSE
       gamupc_flux_ab_woodssaxon = PhotonPhotonFlux_AB_WoodsSaxon(x1, x2)
    ENDIF
  END FUNCTION gamupc_flux_ab_woodssaxon


  SUBROUTINE gamupc_flux_ab_woodssaxon_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = PhotonPhotonFlux_AB_WoodsSaxon(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = PhotonPhotonFlux_AB_WoodsSaxon(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_flux_ab_woodssaxon_vec

  REAL(KIND(1d0)) FUNCTION gamupc_deltab_pp_at_x1x2(x1,x2,force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_deltab_pp_at_x1x2 = DeltaB_pp_at_x1x2(x1, x2, .TRUE.)
    ELSE
       gamupc_deltab_pp_at_x1x2 = DeltaB_pp_at_x1x2(x1, x2)
    ENDIF
  END FUNCTION gamupc_deltab_pp_at_x1x2

  SUBROUTINE gamupc_deltab_pp_at_x1x2_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = DeltaB_pp_at_x1x2(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = DeltaB_pp_at_x1x2(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_deltab_pp_at_x1x2_vec

  REAL(KIND(1d0)) FUNCTION gamupc_deltab_pa_at_x1x2(x1,x2,force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_deltab_pa_at_x1x2 = DeltaB_pa_at_x1x2(x1, x2, .TRUE.)
    ELSE
       gamupc_deltab_pa_at_x1x2 = DeltaB_pa_at_x1x2(x1, x2)
    ENDIF
  END FUNCTION gamupc_deltab_pa_at_x1x2

  SUBROUTINE gamupc_deltab_pa_at_x1x2_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = DeltaB_pa_at_x1x2(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = DeltaB_pa_at_x1x2(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_deltab_pa_at_x1x2_vec

  REAL(KIND(1d0)) FUNCTION gamupc_deltab_ab_at_x1x2(x1,x2,force_pnohad1)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x1, x2
    LOGICAL, INTENT(IN) :: force_pnohad1

    IF (force_pnohad1) THEN
       gamupc_deltab_ab_at_x1x2 = DeltaB_ab_at_x1x2(x1, x2, .TRUE.)
    ELSE
       gamupc_deltab_ab_at_x1x2 = DeltaB_ab_at_x1x2(x1, x2)
    ENDIF
  END FUNCTION gamupc_deltab_ab_at_x1x2

  SUBROUTINE gamupc_deltab_ab_at_x1x2_vec(n, x1, x2, force_pnohad1, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x1(n), x2(n)
    LOGICAL, INTENT(IN) :: force_pnohad1
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       IF (force_pnohad1) THEN
          out(i) = DeltaB_ab_at_x1x2(x1(i), x2(i), .TRUE.)
       ELSE
          out(i) = DeltaB_ab_at_x1x2(x1(i), x2(i))
       ENDIF
    ENDDO
  END SUBROUTINE gamupc_deltab_ab_at_x1x2_vec


  REAL(KIND(1d0)) FUNCTION gamupc_lgammagamma_upc(scale, icoll, iprofile)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: scale
    INTEGER, INTENT(IN) :: icoll, iprofile

    gamupc_lgammagamma_upc = Lgammagamma_UPC(scale, icoll, iprofile)
  END FUNCTION gamupc_lgammagamma_upc

  SUBROUTINE gamupc_lgammagamma_upc_vec(n, scale, icoll, iprofile, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: scale(n)
    INTEGER, INTENT(IN) :: icoll, iprofile
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i

    DO i = 1, n
       out(i) = Lgammagamma_UPC(scale(i), icoll, iprofile)
    ENDDO
  END SUBROUTINE gamupc_lgammagamma_upc_vec


  REAL(KIND(1d0)) FUNCTION gamupc_dlgammagammadw_upc(scale, icoll, iprofile)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: scale
    INTEGER, INTENT(IN) :: icoll, iprofile

    gamupc_dlgammagammadw_upc = dLgammagammadW_UPC(scale, icoll, iprofile)
  END FUNCTION gamupc_dlgammagammadw_upc

  SUBROUTINE gamupc_dlgammagammadw_upc_vec(n, scale, icoll, iprofile, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: scale(n)
    INTEGER, INTENT(IN) :: icoll, iprofile
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
       out(i) = dLgammagammadW_UPC(scale(i), icoll, iprofile)
    ENDDO
  END SUBROUTINE gamupc_dlgammagammadw_upc_vec

  REAL(KIND(1d0)) FUNCTION gamupc_deltab_upc_at_w(scale,icoll,iprofile)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: scale
    INTEGER, INTENT(IN) :: icoll, iprofile

    gamupc_deltab_upc_at_w = DeltaB_UPC_at_W(scale, icoll, iprofile)
  END FUNCTION gamupc_deltab_upc_at_w

  SUBROUTINE gamupc_deltab_upc_at_w_vec(n, scale, icoll, iprofile, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: scale(n)
    INTEGER, INTENT(IN) :: icoll, iprofile
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
       out(i) = DeltaB_UPC_at_W(scale(i), icoll, iprofile)
    ENDDO
  END SUBROUTINE gamupc_deltab_upc_at_w_vec

  SUBROUTINE gamupc_generate_proton_Q2(x, Q2max, Q2)
    IMPLICIT NONE
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(OUT) :: Q2
    CALL generate_Q2_epa_proton_iWW(x, Q2max, Q2)
  END SUBROUTINE gamupc_generate_proton_Q2

  SUBROUTINE gamupc_generate_proton_Q2_N(n, x, Q2max, Q2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(OUT) :: Q2(n)
    INTEGER :: i
    DO i = 1, n
       CALL generate_Q2_epa_proton_iWW(x, Q2max, Q2(i))
    ENDDO
  END SUBROUTINE gamupc_generate_proton_Q2_N

  SUBROUTINE gamupc_generate_proton_Q2_vec(n, x, Q2max, Q2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x(n)
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(OUT) :: Q2(n)
    INTEGER :: i
    DO i = 1, n
       CALL generate_Q2_epa_proton_iWW(x(i), Q2max, Q2(i))
    ENDDO
  END SUBROUTINE gamupc_generate_proton_Q2_vec

  SUBROUTINE gamupc_generate_proton_Q2_N_vec(n, m, x, Q2max, Q2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, m
    REAL(KIND(1d0)), INTENT(IN) :: x(m)
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(OUT) :: Q2(m,n)
    INTEGER :: i,j
    DO i = 1, m
      DO j = 1, n
        CALL generate_Q2_epa_proton_iWW(x(i), Q2max, Q2(i,j))
      ENDDO
    ENDDO
  END SUBROUTINE gamupc_generate_proton_Q2_N_vec

  SUBROUTINE gamupc_generate_ion_Q2(ibeam, x, Q2max, RA, aA, wA, Q2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ibeam
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)), INTENT(IN) :: aA
    REAL(KIND(1d0)), INTENT(IN) :: wA
    REAL(KIND(1d0)), INTENT(OUT) :: Q2
    CALL generate_Q2_epa_ion_ChFF(2, ibeam, x, Q2max, RA, aA, wA, Q2)
  END SUBROUTINE gamupc_generate_ion_Q2

  SUBROUTINE gamupc_generate_ion_Q2_N(n, ibeam, x, Q2max, RA, aA, wA, Q2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(IN) :: ibeam
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)), INTENT(IN) :: aA
    REAL(KIND(1d0)), INTENT(IN) :: wA
    REAL(KIND(1d0)), INTENT(OUT) :: Q2(n)
    INTEGER :: i
    DO i = 1, n
       CALL generate_Q2_epa_ion_ChFF(2, ibeam, x, Q2max, RA, aA, wA, Q2(i))
    ENDDO
  END SUBROUTINE gamupc_generate_ion_Q2_N

  SUBROUTINE gamupc_generate_ion_Q2_vec(n, ibeam, x, Q2max, RA, aA, wA, Q2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(IN) :: ibeam
    REAL(KIND(1d0)), INTENT(IN) :: x(n)
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)), INTENT(IN) :: aA
    REAL(KIND(1d0)), INTENT(IN) :: wA
    REAL(KIND(1d0)), INTENT(OUT) :: Q2(n)
    INTEGER :: i
    DO i = 1, n
       CALL generate_Q2_epa_ion_ChFF(2, ibeam, x(i), Q2max, RA, aA, wA, Q2(i))
    ENDDO
  END SUBROUTINE gamupc_generate_ion_Q2_vec

  SUBROUTINE gamupc_generate_ion_Q2_N_vec(n, m, ibeam, x, Q2max, RA, aA, wA, Q2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, m
    INTEGER, INTENT(IN) :: ibeam
    REAL(KIND(1d0)), INTENT(IN) :: x(m)
    REAL(KIND(1d0)), INTENT(IN) :: Q2max
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)), INTENT(IN) :: aA
    REAL(KIND(1d0)), INTENT(IN) :: wA
    REAL(KIND(1d0)), INTENT(OUT) :: Q2(m,n)
    INTEGER :: i,j
    DO i = 1, m
      DO j = 1, n
        CALL generate_Q2_epa_ion_ChFF(2, ibeam, x(i), Q2max, RA, aA, wA, Q2(i,j))
      ENDDO
    ENDDO
  END SUBROUTINE gamupc_generate_ion_Q2_N_vec


  FUNCTION gamupc_pnd_proton_edff(b, Ega, Ebeam)
    IMPLICIT NONE
    REAL(KIND(1d0))::gamupc_pnd_proton_edff
    REAL(KIND(1d0)), INTENT(IN) :: b
    REAL(KIND(1d0)), INTENT(IN) :: Ega
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)) :: gamma
    REAL(KIND(1d0)),PARAMETER :: mproton = 0.938272081d0

    gamma = Ebeam/mproton

    gamupc_pnd_proton_edff = PhotonNumberDensity(b,Ega,gamma)
  END FUNCTION gamupc_pnd_proton_edff

  SUBROUTINE gamupc_pnd_proton_edff_vec(n, b, Ega, Ebeam, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: b(n)
    REAL(KIND(1d0)), INTENT(IN) :: Ega
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
       out(i) = gamupc_pnd_proton_edff(b(i),Ega,Ebeam)
    ENDDO
  END SUBROUTINE gamupc_pnd_proton_edff_vec

  FUNCTION gamupc_pnd_proton_chff(b, Ega, Ebeam, corr)
    IMPLICIT NONE
    REAL(KIND(1d0))::gamupc_pnd_proton_chff
    REAL(KIND(1d0)), INTENT(IN) :: b
    REAL(KIND(1d0)), INTENT(IN) :: Ega
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    LOGICAL,INTENT(IN) :: corr
    REAL(KIND(1d0)) :: gamma
    REAL(KIND(1d0)),PARAMETER :: mproton = 0.938272081d0

    gamma = Ebeam/mproton
    gamupc_pnd_proton_chff = PhotonNumberDensity_ChargeFormFactor_proton(b,Ega,gamma,corr,.FALSE.)
    

  END FUNCTION gamupc_pnd_proton_chff

  SUBROUTINE gamupc_pnd_proton_chff_vec(n, b, Ega, Ebeam, corr, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: b(n)
    REAL(KIND(1d0)), INTENT(IN) :: Ega
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    LOGICAL,INTENT(IN) :: corr
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
      out(i) = gamupc_pnd_proton_chff(b(i),Ega,Ebeam,corr)
    ENDDO
  END SUBROUTINE gamupc_pnd_proton_chff_vec

  FUNCTION gamupc_pnd_ion_chff(b,Ega,Ebeam,RR,w,aa,ibeam)
    IMPLICIT NONE
    REAL(KIND(1d0))::gamupc_pnd_ion_chff
    REAL(KIND(1d0)), INTENT(IN) :: b
    REAL(KIND(1d0)), INTENT(IN) :: Ega
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam 
    REAL(KIND(1d0)), INTENT(IN) :: RR
    REAL(KIND(1d0)), INTENT(IN) :: w
    REAL(KIND(1d0)), INTENT(IN) :: aa
    INTEGER, INTENT(IN) :: ibeam ! for caching
    REAL(KIND(1d0)) :: gamma
    REAL(KIND(1d0)),PARAMETER :: mN = 0.9315d0 ! average nucleon mass in nuclei (GeV)
    REAL(KIND(1d0)),PARAMETER :: bcut = 3d0 ! default from original gamma-UPC
    REAL(KIND(1d0)),PARAMETER :: btilcut = 0.7d0 ! default from original gamma-UPC
    INTEGER,PARAMETER :: integral_method = -1 ! direct trapezoid integration


    gamma = Ebeam/mN
    gamupc_pnd_ion_chff = PhotonNumberDensity_ChargeFormFactor_WS(b,Ega,gamma,RR,w,aa,bcut,btilcut,ibeam,integral_method)

  END FUNCTION gamupc_pnd_ion_chff

  SUBROUTINE gamupc_pnd_ion_chff_vec(n, b, Ega, Ebeam, RR, w, aa, ibeam, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: b(n)
    REAL(KIND(1d0)), INTENT(IN) :: Ega
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam 
    REAL(KIND(1d0)), INTENT(IN) :: RR
    REAL(KIND(1d0)), INTENT(IN) :: w
    REAL(KIND(1d0)), INTENT(IN) :: aa
    INTEGER, INTENT(IN) :: ibeam ! for caching
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
      out(i) = gamupc_pnd_ion_chff(b(i),Ega,Ebeam,RR,w,aa,ibeam)
    ENDDO
  END SUBROUTINE gamupc_pnd_ion_chff_vec

  FUNCTION gamupc_pflux_proton_EDFF(x,Ebeam)
    IMPLICIT NONE
    REAL(KIND(1d0))::gamupc_pflux_proton_EDFF
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)) :: gamma
    REAL(KIND(1d0)),PARAMETER :: mproton = 0.938272081d0

    gamma = Ebeam/mproton

    gamupc_pflux_proton_EDFF = PhotonFlux_proton_EDFF_nob(x,gamma)
  END FUNCTION gamupc_pflux_proton_EDFF

  SUBROUTINE gamupc_pflux_proton_EDFF_vec(n, x, Ebeam, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x(n)
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
      out(i) = gamupc_pflux_proton_EDFF(x(i),Ebeam)
    ENDDO
  END SUBROUTINE gamupc_pflux_proton_EDFF_vec

  FUNCTION gamupc_pflux_proton_ChFF(x,Ebeam,corr)
    IMPLICIT NONE
    REAL(KIND(1d0))::gamupc_pflux_proton_ChFF
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    LOGICAL,INTENT(IN) :: corr
    REAL(KIND(1d0)) :: gamma
    REAL(KIND(1d0)),PARAMETER :: mproton = 0.938272081d0

    gamma = Ebeam/mproton

    gamupc_pflux_proton_ChFF = PhotonFlux_proton_ChFF_nob(x,gamma,corr)
  END FUNCTION gamupc_pflux_proton_ChFF

  SUBROUTINE gamupc_pflux_proton_ChFF_vec(n, x, Ebeam, corr, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x(n)
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    LOGICAL,INTENT(IN) :: corr
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
      out(i) = gamupc_pflux_proton_ChFF(x(i),Ebeam,corr)
    ENDDO
  END SUBROUTINE gamupc_pflux_proton_ChFF_vec

  FUNCTION gamupc_pflux_ion_EDFF(x,Ebeam,Z,RA)
    IMPLICIT NONE
    REAL(KIND(1d0))::gamupc_pflux_ion_EDFF
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)), INTENT(IN) :: Z
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)) :: gamma 
    REAL(KIND(1d0)),PARAMETER :: mN = 0.9315d0 ! average nucleon mass in nuclei (GeV)

    gamma = Ebeam/mN

    gamupc_pflux_ion_EDFF = PhotonFlux_nucleus_EDFF_nob(x,gamma,Z,RA)
  END FUNCTION gamupc_pflux_ion_EDFF

  SUBROUTINE gamupc_pflux_ion_EDFF_vec(n, x, Ebeam, Z, RA, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x(n)
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)), INTENT(IN) :: Z
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
      out(i) = gamupc_pflux_ion_EDFF(x(i),Ebeam,Z,RA)
    ENDDO
  END SUBROUTINE gamupc_pflux_ion_EDFF_vec

  FUNCTION gamupc_pflux_ion_ChFF(x,Ebeam,Z,RA,wA,aA,ibeam)
    IMPLICIT NONE
    REAL(KIND(1d0))::gamupc_pflux_ion_ChFF
    REAL(KIND(1d0)), INTENT(IN) :: x
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)), INTENT(IN) :: Z
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)), INTENT(IN) :: wA
    REAL(KIND(1d0)), INTENT(IN) :: aA
    INTEGER, INTENT(IN) :: ibeam
    REAL(KIND(1d0)) :: gamma 
    REAL(KIND(1d0)),PARAMETER :: mN = 0.9315d0 ! average nucleon mass in nuclei (GeV)

    gamma = Ebeam/mN

    gamupc_pflux_ion_ChFF = PhotonFlux_nucleus_ChFF_nob(ibeam,x,gamma,Z,RA,wA,aA)
  END FUNCTION gamupc_pflux_ion_ChFF

  SUBROUTINE gamupc_pflux_ion_ChFF_vec(n, x, Ebeam, Z, RA, wA, aA, ibeam, out)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(KIND(1d0)), INTENT(IN) :: x(n)
    REAL(KIND(1d0)), INTENT(IN) :: Ebeam
    REAL(KIND(1d0)), INTENT(IN) :: Z
    REAL(KIND(1d0)), INTENT(IN) :: RA
    REAL(KIND(1d0)), INTENT(IN) :: wA
    REAL(KIND(1d0)), INTENT(IN) :: aA
    INTEGER, INTENT(IN) :: ibeam
    REAL(KIND(1d0)), INTENT(OUT) :: out(n)
    INTEGER :: i
    DO i = 1, n
      out(i) = gamupc_pflux_ion_ChFF(x(i),Ebeam,Z,RA,wA,aA,ibeam)
    ENDDO
  END SUBROUTINE gamupc_pflux_ion_ChFF_vec


END MODULE gamupc_api