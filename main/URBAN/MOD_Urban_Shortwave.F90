#include <define.h>

MODULE MOD_Urban_Shortwave

   USE MOD_Precision
   USE MOD_LandUrban
   USE MOD_Vars_Global
   USE MOD_3DCanopyRadiation, only: tee, phi
   USE MOD_SPMD_Task
   USE MOD_Namelist, only: DEF_URBAN_HEIGHT_DIST

   IMPLICIT NONE
   SAVE
   PRIVATE

   PUBLIC :: UrbanOnlyShortwave      !Radiation transfer for shortwave radiation without trees
   PUBLIC :: UrbanVegShortwave       !Radiation transfer for shortwave radiation with trees

   PUBLIC :: MatrixInverse           !Inverse of radiation transfer matrix for multiple reflections
   PUBLIC :: ShadowWall_dir          !Shadow of wall for direct radiation
   PUBLIC :: ShadowWall_dif          !Shadow of wall for diffuse radiation
   PUBLIC :: ShadowTree              !Shadow of trees

CONTAINS


   SUBROUTINE UrbanOnlyShortwave ( theta, HL, fb, fgper, H, H_std, H_max, &
        aroof, awall, agimp, agper, fwsun, sroof, swsun, swsha, sgimp, sgper, albu)

!-----------------------------------------------------------------------
!                Sun
!                 \\\
!                  \\\
!                         ______
!                        |++++++|              roof
!                        |++++++|             ______
!                        |++++++|            |++++++|
!                    ______+++++|            |++++++|
!                   |++++++|++++|            |++++++|
!            sunlit |[]++[]|++++|            |++++++| shaded
!             wall  |++++++|                 |++++++|  wall
!                   |[]++[]|                 |++++++|
!                   |++++++|  impervious/pervious ground
!         __________|++++++|____________________________________
!
!
! !DESCRIPTION:
!
!  Calculate the ground shadow area, the area of the sunny and shady
!  walls taking into account mutual shading between buildings;
!  calculate the visibility factor F between the sky, walls, and
!  ground; calculate the initial radiation reaching each component
!  surface, considering multiple scattering processes, and establish
!  the radiation transfer balance equation for both incident direct
!  and diffuse radiation cases for solving.
!  Building height variance is represented by two equal-area roof halves:
!  the lower roof takes part in the canyon radiation transfer matrix,
!  while the upper roof only exchanges radiation with the sky.
!
!  Created by Hua Yuan, 09/2021
!
! !REVISIONS:
!
!  12/2026, Hua Yuan: Add building height standard deviation and
!           two-level roof decomposition for shortwave radiation transfer.
!
!-----------------------------------------------------------------------

   IMPLICIT NONE

!-------------------------- Dummy Arguments ----------------------------
   real(r8), intent(in) :: &
        theta,      &! Sun zenith angle [radian]
        HL,         &! Ratio of building height to their side length [-]
        fb,         &! Fraction of building area [-]
        fgper,      &! Fraction of impervious ground [-]
        H,          &! Building average height [m]
        H_std,      &! Building height standard deviation [m]
        H_max        ! Maximum building height [m]

   real(r8), intent(in) :: &
        aroof,      &! albedo of roof [-]
        awall,      &! albedo of walls [-]
        agimp,      &! albedo of impervious road [-]
        agper        ! albedo of pervious road [-]

   real(r8), intent(out) :: &
        fwsun,      &! Fraction of sunlit wall [-]
        sroof(2),   &! Urban building roof absorption [-]
        swsun(2),   &! Urban sunlit wall absorption [-]
        swsha(2),   &! Urban shaded wall absorption [-]
        sgimp(2),   &! Urban impervious ground absorption [-]
        sgper(2),   &! Urban pervious ground absorption [-]
        albu(2)      ! Urban overall albedo [-]

!-------------------------- Local Variables ----------------------------
   real(r8) ::    &
        W,          &! Urban ground average width [m]
        L,          &! Urban building average length [m]
        HW,         &! Ratio of H to W, H/W [-]
        fg,         &! Fraction of ground [-]
        fgimp,      &! Weight of pervious ground [-]
        dh_mean,    &! Mean |h'-h| of two buildings / H_std [-]
        Hstd,       &! Effective building height standard deviation [m]
        cv,         &! Coefficient of variation of building height [-]
        fb_, fg_,   &! Lower roof half area and remaining area [-]

        Fsw,        &! View factor from sky to wall [-]
        Fsg,        &! View factor from sky to ground [-]
        Fgw,        &! View factor from ground to wall [-]
        Fgs,        &! View factor from ground to sky [-]
        Fww,        &! View factor from wall to wall [-]
        Fwg,        &! View factor from wall to ground [-]
        Fws,        &! View factor from wall to sky [-]
        Fsw1,       &! Sky obstruction of the lower level [-]
        Fsw2,       &! Sky obstruction of the higher level [-]
        Frs,        &! View factor from lower roof to sky [-]
        Frw,        &! View factor from lower roof to wall [-]
        Fwr,        &! View factor from wall to lower roof [-]

        Sw,         &! Shadow of wall [-]
        Sw1,        &! Direct shadow of the lower level [-]
        Sw2,        &! Direct shadow of the higher level [-]
        fwsha,      &! Fraction of shaded wall [-]
        Eroof,      &! Incident radiation on lower roof [-]
        Ewsun,      &! Incident radiation on sunlit wall [-]
        Ewsha,      &! Incident radiation on shaded wall [-]
        Eg,         &! Incident radiation on ground [-]
        Egimp,      &! Incident radiation on impervious ground [-]
        Egper,      &! Incident radiation on pervious ground [-]

        A(0:4,0:4),    &! Radiation transfer matrix
        Ainv(0:4,0:4), &! Inverse of Radiation transfer matrix
        B(0:4),        &! Vectors of incident radiation on each surface
        X(0:4)          ! Radiation emit from each surface in balance condition

   ! Temporal
   real(r8) :: fac1, fac2, eb

!-----------------------------------------------------------------------

      ! Calculate urban structure parameters
      !-------------------------------------------------
      !W  = H/HW
      !L  = W*sqrt(fb)/(1-sqrt(fb))
      !HL = H/L !NOTE: Same as: HL = HW*(1-sqrt(fb))/sqrt(fb)
      L  = H/HL
      fg = 1. - fb

      fgimp = 1. - fgper

      ! Building height variance parameters
      Hstd = max(H_std, 0._r8)
      IF (H > 0._r8) THEN
         cv = Hstd/H
         IF (cv > 1._r8) THEN
            cv = 1._r8
            Hstd = H
         ENDIF
      ELSE
         Hstd = 0._r8
      ENDIF
      dh_mean = MeanHeightDiff(H, Hstd)
      fb_     = 0.5_r8*fb
      fg_     = 1._r8 - fb_

      ! Calculate view factors
      !-------------------------------------------------

      ! View factor from sky to wall(sunlit+shaded) and ground
      Fsw = ShadowWall_dif(fb/fg, HL)
      Fsg = 1 - Fsw

      ! View factor from ground to walls and sky
      Fgw = Fsw
      Fgs = Fsg

      ! View factor from wall to wall, sky and ground
      !   Fws*4*H*L/L/L = Fws*4H/L*fb = Fsw*fg
      !   Fws*4HL*fb = Fsw*fg
      !   Fws = Fsw*fg/(4HL*fb)
      ! Adjusted as below:
      Fws = Fsw*fg/fb/(2*HL)*0.75
      Fwg = Fsw*fg/fb/(2*HL)*0.25
      Fww = 1 - Fws - Fwg

      ! Two-level (half-roof) decomposition of the height variance.
      ! The higher and lower levels stand at H +- 0.5*dh_mean*Hstd, so the
      ! remaining area (upper roof half + streets, area fg_ = 1-fb_) sees a
      ! level contrast of dh_mean*Hstd = E|h'-h|:
      !   Fsw2 : sky obstruction of the higher level over that area;
      !   Fsw1 : obstruction seen by the lower level (height
      !            H-0.5*dh_mean*Hstd), applied only to the fraction that
      !            survives the higher level, (1-Fsw2), and scaled by the
      !            street fraction fg/fg_.
      ! Both vanish as Hstd -> 0, recovering the uniform-height case.
      Fsw2 = ShadowWall_dif(fb_/fg_, dh_mean*Hstd/L)
      Fsw1 = ShadowWall_dif(fb/fg, (H-0.5_r8*dh_mean*Hstd)/L) &
             *(1._r8-Fsw2)*(1._r8-fb_/fg_)

      ! View factor from lower roof to wall and sky
      Frw = Fsw2
      Frs = 1._r8 - Fsw2

      ! View factor from wall to lower roof.
      ! Reciprocity with the lower roof row of the transfer matrix requires
      !    A_wall*Fwr = A_roof*Frw
      ! where A_wall = 4*(H+0.5*dh_mean*Hstd)/L * 0.5fb and
      ! A_roof = 0.5fb (lower roof half), so
      !    Fwr = Fsw2*L/(4*(H+0.5*dh_mean*Hstd)).
      Fwr = Fsw2*L/4._r8/(H+0.5_r8*dh_mean*Hstd)

      ! The lower roof blocks a fraction Fwr of the wall's view of the
      ! opposite wall (Fww), so only Fww is reduced. The wall's views of
      ! the sky (Fws) and of the ground (Fwg) are left unchanged: a lower
      ! roof in front of the wall does not obstruct the sky above it or
      ! the ground below it.
      ! Together with the lower roof row of the transfer matrix (A(0,:))
      ! this conserves energy, because the roof receives exactly Fwr of the
      ! wall emission:
      !    Fws + Fwg + (Fww - Fwr) + Fwr = 1
      ! NOTE: this must stay AFTER 'Fww = 1 - Fws - Fwg' above.
      Fww = Fww - Fwr

      ! Calculate sunlit wall fraction
      !-------------------------------------------------

      ! Direct-beam counterpart of Fsw2/Fsw1 (see above). The sunlit
      ! ground fraction is then (1-Sw2)*(1-Sw1), and the beam
      ! intercepted by the walls is (Sw2+Sw1)*fg_ per unit ground area.
      Sw2 = ShadowWall_dir(fb_/fg_, dh_mean*Hstd/L, theta)
      Sw1 = ShadowWall_dir(fb/fg, (H-0.5_r8*dh_mean*Hstd)/L, theta) &
            *(1._r8-Sw2)*(1._r8-fb_/fg_)

      ! Sunlit/shaded wall fraction
      fwsun = 0.5_r8*((Sw2+Sw1)*fg_ + fb)/(4._r8/PI*fb*HL*tan(theta) + fb)
      fwsha = 1._r8 - fwsun

      ! Calculate radiation transfer matrix
      !   AX = B
      ! o A: radiation transfer matrix
      ! o B: incident radiation on each surface
      ! o X: radiation emit from each surface
      !-------------------------------------------------
      A(0,:) = (/1._r8, -Fwr*aroof, -Fwr*aroof, 0._r8, 0._r8/)
      A(1,:) = (/ -Frw*fwsun*awall, 1-Fww*fwsun*awall,  -Fww*fwsun*awall, &
                  -Fgw*fwsun*awall,  -Fgw*fwsun*awall/)
      A(2,:) = (/ -Frw*fwsha*awall,  -Fww*fwsha*awall, 1-Fww*fwsha*awall, &
                  -Fgw*fwsha*awall,  -Fgw*fwsha*awall/)
      A(3,:) = (/ 0._r8, -Fwg*fgimp*agimp, -Fwg*fgimp*agimp, 1._r8, 0._r8/)
      A(4,:) = (/ 0._r8, -Fwg*fgper*agper, -Fwg*fgper*agper, 0._r8, 1._r8/)

      ! Inverse of matrix A
      Ainv = MatrixInverse(A)

      ! Radiation transfer for incident direct case
      !-------------------------------------------------

      ! Incident radiation on lower roof, sunlit/shaded wall and
      ! impervious/pervious ground
      Eroof = fb_/fg*(1._r8-Sw2)
      Ewsun = (Sw1+Sw2)*fg_/fg
      Ewsha = 0._r8
      Eg    = 1._r8 + fb_/fg - Ewsun - Eroof
      Egimp = Eg*fgimp
      Egper = Eg*fgper

      ! Vector of first scattering radiation on each surface
      B(:) = (/Eroof*aroof, Ewsun*awall, Ewsha*awall, Egimp*agimp, Egper*agper/)

      ! Matrix computing to resolve multiple reflections
      X = matmul(Ainv, B)

      !-------------------------------------------------
      ! SAVE results for output
      !-------------------------------------------------

      ! Radiation absorption by each surface
      ! NOTE: sroof is the lower roof half absorption per unit ground area
      !       here; the upper roof half is added in the final conversion.
      sroof(1) = X(0)/aroof*(1._r8-aroof)
      swsun(1) = X(1)/awall*(1._r8-awall)
      swsha(1) = X(2)/awall*(1._r8-awall)
      sgimp(1) = X(3)/agimp*(1._r8-agimp)
      sgper(1) = X(4)/agper*(1._r8-agper)

      ! albedo of the active urban surfaces excluding the upper roof half
      albu(1) = X(0)*Frs + X(1)*Fws + X(2)*Fws + X(3)*Fgs + X(4)*Fgs

      ! Energy balance check, including the upper roof half
      eb = (sroof(1) + swsun(1) + swsha(1) + sgimp(1) + sgper(1) + albu(1))*fg &
         + 0.5_r8*fb
      IF (abs(eb-1._r8) > 1e-6_r8) THEN
         print *, "Direct - Energy Balance Check error!", eb-1._r8
      ENDIF

      ! Radiation transfer for incident diffuse case
      !-------------------------------------------------

      ! Incident radiation on lower roof, sunlit/shaded wall and
      ! impervious/pervious ground
      Eroof = fb_/fg*(1._r8-Fsw2)
      Ewsun = (Fsw1+Fsw2)*fwsun*fg_/fg
      Ewsha = (Fsw1+Fsw2)*fwsha*fg_/fg
      Eg    = 1._r8 + fb_/fg - Ewsun - Ewsha - Eroof
      Egimp = Eg*fgimp
      Egper = Eg*fgper

      ! Vector of first scattering radiation on each surface
      B(:) = (/Eroof*aroof, Ewsun*awall, Ewsha*awall, Egimp*agimp, Egper*agper/)

      ! Equation solve
      X = matmul(Ainv, B)

      ! Radiation absorption by each surface
      ! NOTE: sroof is the lower roof half absorption per unit ground area
      !       here; the upper roof half is added in the final conversion.
      sroof(2) = X(0)/aroof*(1._r8-aroof)
      swsun(2) = X(1)/awall*(1._r8-awall)
      swsha(2) = X(2)/awall*(1._r8-awall)
      sgimp(2) = X(3)/agimp*(1._r8-agimp)
      sgper(2) = X(4)/agper*(1._r8-agper)

      ! albedo of the active urban surfaces excluding the upper roof half
      albu(2) = X(0)*Frs + X(1)*Fws + X(2)*Fws + X(3)*Fgs + X(4)*Fgs

      ! Energy balance check, including the upper roof half
      eb = (sroof(2) + swsun(2) + swsha(2) + sgimp(2) + sgper(2) + albu(2))*fg &
         + 0.5_r8*fb
      IF (abs(eb-1._r8) > 1e-6_r8) THEN
         print *, "Diffuse - Energy Balance Check error!", eb-1._r8
      ENDIF

      ! convert to per unit area absorption, including both roof halves
      IF (fb > 0._r8) THEN
         swsun = swsun/(4._r8*fwsun*HL*fb)*fg
         swsha = swsha/(4._r8*fwsha*HL*fb)*fg
         sroof = (sroof*fg + 0.5_r8*fb*(1._r8-aroof))/fb
      ELSE
         sroof = 1._r8 - aroof
      ENDIF
      IF (fgimp > 0._r8) sgimp = sgimp/fgimp
      IF (fgper > 0._r8) sgper = sgper/fgper

      ! albedo includes both roof halves and urban wall/ground
      albu = albu*fg + 0.5_r8*fb*aroof

   END SUBROUTINE UrbanOnlyShortwave


   SUBROUTINE UrbanVegShortwave ( theta, HL, fb, fgper, H, H_std, H_max, &
         aroof, awall, agimp, agper, lai, sai, fv, hv, rho, tau, &
         fwsun, sroof, swsun, swsha, sgimp, sgper, sveg, albu )

!-----------------------------------------------------------------------
!                Sun
!                 \\\
!                  \\\
!                         ______
!                        |++++++|              roof
!                        |++++++|             ______
!                        |++++++|    ___     |++++++|
!                    ______+++++|   |||||    |++++++|
!                   |++++++|++++|  |||||||   |++++++|
!            sunlit |[]++[]|++++|   |||||    |++++++| shaded
!             wall  |++++++|          | tree |++++++|  wall
!                   |[]++[]|          |      |++++++|
!                   |++++++|  impervious/pervious ground
!         __________|++++++|____________________________________
!
!
! !DESCRIPTION:
!
!  The process of shortwave radiation transfer in a city considering
!  vegetation (trees only) is based on the radiation transfer without
!  vegetation (UrbanOnlyShortwave), taking into account the visibility
!  factors F between the various components including the vegetation, in
!  order to calculate the radiation transfer matrix during radiation
!  balance. A similar method is used to solve the radiation absorption
!  of walls, ground, and vegetation. The additional part compared to
!  urban radiation transfer without vegetation (UrbanOnlyShortwave) is
!  the consideration of the visibility factors and shadow area
!  calculation including the vegetation.
!  Building height variance is represented by two equal-area roof halves:
!  the lower roof takes part in the transfer matrix, while the upper roof
!  only exchanges radiation with the sky.
!
!  Created by Hua Yuan, 09/2021
!
! !REVISIONS:
!
!  12/2026, Hua Yuan: Add building height standard deviation and
!           two-level roof decomposition for shortwave radiation transfer.
!
!-----------------------------------------------------------------------

   IMPLICIT NONE

!-------------------------- Dummy Arguments ----------------------------
   real(r8), intent(in) :: &
        theta,      &! Sun zenith angle [radian]
        HL,         &! Ratio of building height to their side length [-]
        fb,         &! Fraction of building area [-]
        fgper,      &! Fraction of impervious ground [-]
        H,          &! Building average height [m]
        H_std,      &! Building height standard deviation [m]
        H_max        ! Maximum building height [m]

   real(r8), intent(in) :: &
        aroof,      &! albedo of roof [-]
        awall,      &! albedo of walls [-]
        agimp,      &! albedo of impervious road [-]
        agper        ! albedo of pervious road [-]

   real(r8), intent(in) :: &
        lai,        &! leaf area index
        sai,        &! stem area index
        fv,         &! Fraction of tree cover [-]
        hv,         &! Central height of vegetation crown
        rho,        &! effective rho (lai + sai)
        tau          ! effective tau (lai + sai)

   real(r8), intent(out) :: &
        fwsun,      &! Fraction of sunlit wall [-]
        sroof(2),   &! Urban building roof absorption [-]
        swsun(2),   &! Urban sunlit wall absorption [-]
        swsha(2),   &! Urban shaded wall absorption [-]
        sgimp(2),   &! Urban impervious ground absorption [-]
        sgper(2),   &! Urban pervious ground absorption [-]
        sveg(2),    &! Urban building tree absorption [-]
        albu(2)      ! Urban overall albedo [-]

!-------------------------- Local Variables ----------------------------
   real(r16),parameter :: DD1=1.0_r16 !quad accuracy real number

   real(r8) :: &
        W,          &! Urban ground average width
        L,          &! Urban building average length
        HW,         &! Ratio of H to W, H/W [-]
        fg,         &! Fraction of ground [-]
        fgimp,      &! Weight of pervious ground [-]
        dh_mean,    &! Mean |h'-h| of two buildings / H_std [-]
        Hstd,       &! Effective building height standard deviation [m]
        cv,         &! Coefficient of variation of building height [-]
        fb_, fg_,   &! Lower roof half area and remaining area [-]

        Fsw,        &! View factor from sky to wall [-]
        Fsg,        &! View factor from sky to ground [-]
        Fgw,        &! View factor from ground to wall [-]
        Fgs,        &! View factor from ground to sky [-]
        Fww,        &! View factor from wall to wall [-]
        Fwg,        &! View factor from wall to ground [-]
        Fws,        &! View factor from wall to sky [-]
        Fsw1,       &! Sky obstruction of the lower level [-]
        Fsw2,       &! Sky obstruction of the higher level [-]
        Fsw_tot,    &! Two-level sky-to-wall view factor [-]
        Frs,        &! View factor from lower roof to sky [-]
        Frw,        &! View factor from lower roof to wall [-]
        Fwr,        &! View factor from wall to lower roof [-]

        Fvg,        &! View factor from tree to ground [-]
        Fvs,        &! View factor from tree to sky [-]
        Fvw,        &! View factor from tree to walls (sunlit+shaded) [-]
        Fwv,        &! View factor from wall to tree [-]
        Fgv,        &! View factor from ground to tree [-]
        Fsv,        &! View factor from sky to tree [-]

        Fgvs,       &! View factor from ground->|tree|-> to sky [-]
        Fgvw,       &! View factor from ground->|tree|-> to walls [-]
        Fsvg,       &! View factor from sky->|tree|-> to ground [-]
        Fsvw,       &! View factor from sky->|tree|-> to walls [-]
        Fwvw,       &! View factor from walls->|tree|-> to walls [-]
        Fwvs,       &! View factor from walls->|tree|-> to sky [-]
        Fwvg,       &! View factor from walls->|tree|-> to ground [-]

        Fsw_,       &! Fsw - Fsvw + Fsvw*Td [-]
        Fsg_,       &! Fsg - Fsvg + Fsvg*Td [-]
        Fgw_,       &! Fgw - Fgvw + Fgvw*Td [-]
        Fgs_,       &! Fgs - Fgvs + Fgvs*Td [-]
        Fwg_,       &! Fwg - Fwvg + Fwvg*Td [-]
        Fww_,       &! Fww - Fwvw + Fwvw*Td [-]
        Fws_,       &! Fws - Fwvs + Fwvs*Td [-]

        Sw,         &! Shadow of wall [-]
        Sw1,        &! Direct shadow of the lower level [-]
        Sw2,        &! Direct shadow of the higher level [-]
        Sw_tot,     &! Two-level building shadow [-]
        Sw_,        &! Shadow of wall [-]
        Sv,         &! Shadow of trees [-]
        Svw,        &! Overlapped shadow between wall and trees [-]
        fv_,        &! Fraction of trees [-]
        Td,         &! Transmission of tree [-]
        av,         &! albedo of tree [-]
        fwsha,      &! Fraction of shaded wall [-]
        Eroof,      &! Incident radiation on lower roof [-]
        Ewsun,      &! Incident radiation on sunlit wall [-]
        Ewsha,      &! Incident radiation on shaded wall [-]
        Eg,         &! Incident radiation on ground [-]
        Egimp,      &! Incident radiation on impervious ground [-]
        Egper,      &! Incident radiation on pervious ground [-]
        Ev           ! Incident radiation on trees [-]

   ! Radiation transfer matrix and vectors
   !-------------------------------------------------
   real(r8) :: A(0:5,0:5)    !Radiation transfer matrix
   real(r8) :: Ainv(0:5,0:5) !Inverse of Radiation transfer matrix
   real(r8) :: B(0:5)        !Vectors of incident radiation on each surface
   real(r8) :: X(0:5)        !Radiation emit from each surface in balance condition

   ! Temporal
   real(r8) :: fac1, fac2, eb, sumw, ws, wg, ww

   real(r8) :: phi_tot    !albedo of a single tree
   real(r8) :: phi_dif    !Temporal
   real(r8) :: pa2        !Temporal
   real(r8) :: lsai       !lai+sai
!-----------------------------------------------------------------------

      ! Calculate urban structure parameters
      !-------------------------------------------------
      !W  = H/HW
      !L  = W*sqrt(fb)/(1-sqrt(fb))
      !HL = H/L !NOTE: Same as: HL = HW*(1-sqrt(fb))/sqrt(fb)
      L  = H/HL
      fg = 1. - fb

      fgimp = 1. - fgper

      ! Building height variance parameters
      Hstd = max(H_std, 0._r8)
      IF (H > 0._r8) THEN
         cv = Hstd/H
         IF (cv > 1._r8) THEN
            cv = 1._r8
            Hstd = H
         ENDIF
      ELSE
         Hstd = 0._r8
      ENDIF
      dh_mean = MeanHeightDiff(H, Hstd)
      fb_     = 0.5_r8*fb
      fg_     = 1._r8 - fb_

      ! Calculate transmission and albedo of tree
      !-------------------------------------------------
      lsai = (lai+sai)*fv/cos(PI/3)/ShadowTree(fv, PI/3)
      Td = tee(DD1*3/8.*lsai)
      CALL phi(.true., 3/8.*lsai, tau+rho, tau, rho, phi_tot, phi_dif, pa2)
      av = phi_tot

      ! Calculate view factors
      !-------------------------------------------------

      ! View factor from sky to wall(sunlit+shaded) and ground
      Fsw = ShadowWall_dif(fb/fg, HL)
      Fsg = 1 - Fsw

      ! View factor from ground to walls and sky
      Fgw = Fsw
      Fgs = Fsg

      ! View factor from wall to wall, sky and ground
      ! Fws*4*H*L*L/L = Fws*4H/L*fb = Fsw*fg
      ! Fws*4HL*fb = Fsw*fg
      ! Fws = Fsw*fg/(4HL*fb)
      ! adjusted as below:
      Fws = Fsw*fg/fb/(2*HL)*0.75
      Fwg = Fsw*fg/fb/(2*HL)*0.25
      Fww = 1 - Fws - Fwg

      ! View factor from the sky to the higher part of the wall (two-level
      ! height-difference decomposition, same as UrbanOnlyShortwave).
      ! The lower roof takes part in the transfer matrix, but it does not
      ! exchange radiation with the tree canopy: the canopy is assumed to
      ! stay below the lower roof level H - 0.5*dh_mean*Hstd, so
      ! A(0,5) = A(5,0) = 0.
      Fsw2 = ShadowWall_dif(fb_/fg_, dh_mean*Hstd/L)
      Fsw1 = ShadowWall_dif(fb/fg, (H-0.5_r8*dh_mean*Hstd)/L) &
             *(1._r8-Fsw2)*(1._r8-fb_/fg_)

      ! View factor from lower roof to wall and sky
      Frw = Fsw2
      Frs = 1._r8 - Fsw2

      ! View factor from wall to lower roof (reciprocity with the lower
      ! roof half)
      Fwr = Fsw2*L/4._r8/(H+0.5_r8*dh_mean*Hstd)

      ! View factor from tree to walls, ground and sky
      !-------------------------------------------------

      Sw  = ShadowWall_dif(fb/fg, HL)
      Sw_ = ShadowWall_dif(fb/fg, (H-hv)/L)

      !NOTE: fg*(fv/fg - fv/fg * Sw_)
      fv_ = fv - fv*Sw_
      Sv  = ShadowTree(fv_, PI/3)

      ! Overlapped shadow between tree and building
      ! (to ground only)
      Svw = Sv * (Sw-Sw_)

      ! convert Sv to ground ratio
      Sv  = min(1., Sv/fg)

      ! robust check
      IF (Sv+Sw-Svw > 1) THEN
         Svw = Sv+Sw-1
      ENDIF

      ! Calibrated building ground shadow
      Fsv  = Sv
      Fsvw = Svw
      Fsvg = Fsv - Fsvw

      ! View factor from veg to sky and walls above canopy
      Fvs = 0.5*(1-Sw_)
      Fvw = 0.5*Sw_

      Sw_ = ShadowWall_dif(fb/fg, hv/L)
      fv_ = fv - fv*Sw_
      Sv  = ShadowTree(fv_, PI/3)

      ! Overlapped shadow between tree and building
      ! (to ground only)
      Svw = Sv * (Sw-Sw_)

      ! convert Sv to ground ratio
      Sv  = min(1., Sv/fg)

      ! robust check
      IF (Sv+Sw-Svw > 1) THEN
         Svw = Sv+Sw-1
      ENDIF

      ! Calibrated building ground shadow
      Fgv  = Sv
      Fgvw = Svw
      Fgvs = Fgv - Fgvw

      ! View factor from veg to sky and walls below+above canopy
      Fvg = 0.5*(1-Sw_)
      Fvw = 0.5*Sw_ + Fvw

      Fvw = 1 - Fvs - Fvg

      !Fvs = Fsv*fg/min(4*fv,2*fg)
      !Fvg = Fgv*fg/min(4*fv,2*fg)
      !Fvw = 1 - Fvs - Fvg

      !ws  = (phi_tot - phi_dif)/2
      !wg  = (phi_tot + phi_dif)/2
      !ww  = (phi_tot + phi_dif)/2
      !sumw = Fvs*ws + Fvg*wg + Fvw*ww
      !Fvs = Fvs*ws/sumw
      !Fvg = Fvg*wg/sumw
      !Fvw = Fvw*ww/sumw

      ! Canopy mode:
      Fwv = max(fv,0.5*(Fsv+Fgv))*2*fg*Fvw/(4*HL*fb)
      Fwv = min(0.8, Fwv)

      fac1 = 1.*hv/H
      fac2 = 1.*(H-hv)/H
      Fwvw = Fwv/(1 + Fws*fac1/Fww + Fwg*fac2/Fww)
      Fwvs = Fws*fac1/Fww*Fwvw
      Fwvg = Fwg*fac2/Fww*Fwvw

      ! set upper limit
      Fwvw = min(Fww, Fwvw)
      Fwvs = min(Fws, Fwvs)
      Fwvg = min(Fwg, Fwvg)

      Fwv = Fwvw + Fwvs + Fwvg

      ! View factors with trees
      !---------------------------------------------------------
      ! Two-level sky-to-wall view factor with the canopy screening: the
      ! height variance enters through Fsw2/Fsw1, the crowns through Fsvw.
      Fsw_tot = (Fsw2 + Fsw1)*fg_/fg
      Fsw_ = Fsw_tot - Fsvw + Fsvw*Td
      Fsg_ = Fsg - Fsvg + Fsvg*Td
      Fgw_ = Fgw - Fgvw + Fgvw*Td
      Fgs_ = Fgs - Fgvs + Fgvs*Td
      Fwg_ = Fwg - Fwvg + Fwvg*Td
      Fww_ = Fww - Fwvw + Fwvw*Td
      Fws_ = Fws - Fwvs + Fwvs*Td

      ! The lower roof blocks a fraction Fwr of the wall view of the opposite
      ! wall. The tree-related view factors above are kept at the mean-height
      ! geometry (canopy below the lower roof), so only Fww_ is reduced.
      Fww_ = Fww_ - Fwr

      ! Calculate sunlit wall fraction
      !-------------------------------------------------

      ! Building wall shadow
      Sw = ShadowWall_dir(fb/fg, HL, theta)

      Sw_ = Sw; fv_ = fv;

      Sw_ = ShadowWall_dir(fb/fg, (H-hv)/L, theta)
      fv_ = fv - fv*Sw_

      ! Tree shadow (to all area)
      Sv = ShadowTree(fv_, theta)

      ! Overlapped shadow between tree and building
      ! (to ground only)
      Svw = (Sw-Sw_) * Sv

      ! convert Sv to ground ratio
      Sv = min(1., Sv/fg)

      ! robust check
      IF (Sv+Sw-Svw > 1) THEN
         Svw = Sv+Sw-1
      ENDIF

      ! Direct-beam two-level shadows (same decomposition as
      ! UrbanOnlyShortwave)
      Sw2 = ShadowWall_dir(fb_/fg_, dh_mean*Hstd/L, theta)
      Sw1 = ShadowWall_dir(fb/fg, (H-0.5_r8*dh_mean*Hstd)/L, theta) &
            *(1._r8-Sw2)*(1._r8-fb_/fg_)

      ! Two-level building shadow replaces the mean-height one (per unit
      ! ground area); the tree overlap Svw is kept as computed above.
      Sw_tot = (Sw1 + Sw2)*fg_/fg

      ! Sunlit/shaded wall fraction
      fwsun = 0.5_r8*((Sw1+Sw2)*fg_ - Svw*fg + fb) &
              /(4._r8/PI*fb*HL*tan(theta) + fb)
      fwsha = 1._r8 - fwsun

      ! Calculate radiation transfer matrix
      !   AX = B
      !-------------------------------------------------
      A(0,:) = (/1._r8, -Fwr*aroof, -Fwr*aroof, 0._r8, 0._r8, 0._r8/)

      A(1,:) = (/ -Frw *fwsun*awall, 1-Fww_*fwsun*awall,  -Fww_*fwsun*awall, &
                  -Fgw_*fwsun*awall,  -Fgw_*fwsun*awall,  -Fvw *fwsun*awall/)

      A(2,:) = (/ -Frw *fwsha*awall,  -Fww_*fwsha*awall, 1-Fww_*fwsha*awall, &
                  -Fgw_*fwsha*awall,  -Fgw_*fwsha*awall,  -Fvw *fwsha*awall/)

      A(3,:) = (/ 0._r8, -Fwg_*fgimp*agimp, -Fwg_*fgimp*agimp, &
                  1._r8, 0._r8, -Fvg*fgimp*agimp/)

      A(4,:) = (/ 0._r8, -Fwg_*fgper*agper, -Fwg_*fgper*agper, &
                  0._r8, 1._r8, -Fvg*fgper*agper/)

      A(5,:) = (/ 0._r8, -Fwv*av, -Fwv*av, -Fgv*av, -Fgv*av, 1._r8/)

      ! Inverse of matrix A
      Ainv = MatrixInverse(A)

      ! Radiation transfer for incident direct case
      !-------------------------------------------------

      ! Incident radiation on lower roof, sunlit/shaded wall and
      ! impervious/pervious ground
      Eroof = fb_/fg*(1._r8-Sw2)
      Ewsun = Sw_tot - Svw
      Ewsha = Svw*Td
      Eg    = 1._r8 + fb_/fg - Eroof - Ewsun - Sv + (Sv-Svw)*Td
      Egimp = Eg*fgimp
      Egper = Eg*fgper
      Ev    = Sv

      ! Vector of first scattering radiation on each surface
      B(:) = (/Eroof*aroof, Ewsun*awall, Ewsha*awall, &
               Egimp*agimp, Egper*agper, Ev*av/)

      ! Matrix computing to resolve multiple reflections
      X = matmul(Ainv, B)

      !-------------------------------------------------
      ! SAVE results for output
      !-------------------------------------------------

      ! Radiation absorption by each surface
      ! NOTE: sroof is the lower roof half absorption per unit ground area
      !       here; the upper roof half is added in the final conversion.
      sroof(1) = X(0)/aroof*(1._r8-aroof)
      swsun(1) = X(1)/awall*(1._r8-awall)
      swsha(1) = X(2)/awall*(1._r8-awall)
      sgimp(1) = X(3)/agimp*(1._r8-agimp)
      sgper(1) = X(4)/agper*(1._r8-agper)
      sveg (1) = X(5)/av*(1._r8-av-Td)

      ! albedo of the active urban surfaces excluding the upper roof half
      albu(1) = X(0)*Frs + X(1)*Fws_+ X(2)*Fws_ &
              + X(3)*Fgs_+ X(4)*Fgs_+ X(5)*Fvs

      ! Energy balance check, including the upper roof half
      eb = (sroof(1) + swsun(1) + swsha(1) + sgimp(1) + sgper(1) &
            + sveg(1) + albu(1))*fg + 0.5_r8*fb
      IF (abs(eb-1._r8) > 1e-6_r8) THEN
         print *, "Direct tree - Energy Balance Check error!", eb-1._r8
      ENDIF

      ! Radiation transfer for incident diffuse case
      !-------------------------------------------------

      ! Incident radiation on lower roof, sunlit/shaded wall and
      ! impervious/pervious ground
      Eroof = fb_/fg*(1._r8-Fsw2)
      Ewsun = Fsw_*fwsun
      Ewsha = Fsw_*fwsha
      Eg    = 1._r8 + fb_/fg - Eroof - Fsw_tot - Fsvg + Fsvg*Td
      Egimp = Eg*fgimp
      Egper = Eg*fgper
      Ev    = Fsv

      ! Vector of first scattering radiation on each surface
      B(:) = (/Eroof*aroof, Ewsun*awall, Ewsha*awall, &
               Egimp*agimp, Egper*agper, Ev*av/)

      ! Equation solve
      X = matmul(Ainv, B)

      ! Radiation absorption by each surface
      ! NOTE: sroof is the lower roof half absorption per unit ground area
      !       here; the upper roof half is added in the final conversion.
      sroof(2) = X(0)/aroof*(1._r8-aroof)
      swsun(2) = X(1)/awall*(1._r8-awall)
      swsha(2) = X(2)/awall*(1._r8-awall)
      sgimp(2) = X(3)/agimp*(1._r8-agimp)
      sgper(2) = X(4)/agper*(1._r8-agper)
      sveg (2) = X(5)/av*(1._r8-av-Td)

      ! albedo of the active urban surfaces excluding the upper roof half
      albu(2) = X(0)*Frs + X(1)*Fws_+ X(2)*Fws_ &
              + X(3)*Fgs_+ X(4)*Fgs_+ X(5)*Fvs

      ! Energy balance check, including the upper roof half
      eb = (sroof(2) + swsun(2) + swsha(2) + sgimp(2) + sgper(2) &
            + sveg(2) + albu(2))*fg + 0.5_r8*fb
      IF (abs(eb-1._r8) > 1e-6_r8) THEN
         print *, "Diffuse tree - Energy Balance Check error!", eb-1._r8
      ENDIF

      ! convert to per unit area absorption, including both roof halves
      IF (fb > 0._r8) THEN
         swsun = swsun/(4._r8*fwsun*HL*fb)*fg
         swsha = swsha/(4._r8*fwsha*HL*fb)*fg
         sroof = (sroof*fg + 0.5_r8*fb*(1._r8-aroof))/fb
      ELSE
         sroof = 1._r8 - aroof
      ENDIF
      IF (fgimp > 0._r8) sgimp = sgimp/fgimp
      IF (fgper > 0._r8) sgper = sgper/fgper
      IF (   fv > 0._r8) sveg  =  sveg/fv*fg

      ! albedo includes both roof halves and urban wall/ground
      albu = albu*fg + 0.5_r8*fb*aroof

   END SUBROUTINE UrbanVegShortwave


   !-------------------------------------------------
   ! calculate shadow of wall for incident direct radiation
   FUNCTION ShadowWall_dir(f, HL, theta) result(Sw)

   IMPLICIT NONE

   real(r8), intent(in) :: f
   real(r8), intent(in) :: HL
   real(r8), intent(in) :: theta

   real(r8) :: Sw

      Sw = 1 - exp( -4/PI*f*HL*tan(theta) )

   END FUNCTION ShadowWall_dir


   !-------------------------------------------------
   ! calculate shadow of wall for incident diffuse radiation
   FUNCTION ShadowWall_dif(f, HL) result(Sw)

   IMPLICIT NONE

   real(r8), intent(in) :: f
   real(r8), intent(in) :: HL

   real(r8) :: Sw

      Sw = 1 - exp( -4/PI*f*HL*tan( (53-sqrt(f*HL*100))/180*PI ) )

   END FUNCTION ShadowWall_dif


   !-------------------------------------------------
   ! calculate shadow of tree
   FUNCTION ShadowTree(f, theta) result(Sv)

   IMPLICIT NONE

   real(r8), intent(in) :: f
   real(r8), intent(in) :: theta

   real(r8) :: mu
   real(r8) :: Sv

      mu = cos(theta)
      Sv = max( f, (1.-exp(-f/mu))/(1.-f*exp(-1./mu)) )

   END FUNCTION ShadowTree


   !-------------------------------------------------
   ! Mean absolute height difference of two buildings, E|h'-h|, expressed
   ! in units of H_std. The two levels are placed at
   !    H +- 0.5*dh_mean*Hstd,
   ! so their contrast 2*0.5*dh_mean*Hstd equals E|h'-h|.
   ! For two independent heights drawn from the same distribution
   ! (mean H, cv = H_std/H):
   !   0: Gaussian N(H, H_std^2):
   !        E|h'-h| = 2*H_std/sqrt(pi)
   !   1: log-normal:
   !        E|h'-h| = 2*H*erf(0.5*sqrt(ln(1+cv^2)))/cv
   !   2: exponential shifted to mean H and std H_std:
   !        E|h'-h| = H_std
   !   3: uniform on [H-sqrt(3)*H_std, H+sqrt(3)*H_std]:
   !        E|h'-h| = 2*sqrt(3)/3*H_std
   !   4: Gamma with shape k = 1/cv^2 and scale H*cv^2:
   !        E|h'-h| = 2*H_std*cv*Gamma(k+1/2)/(sqrt(pi)*Gamma(k))
   ! Log-normal and Gamma reduce to 2*H_std/sqrt(pi) as cv -> 0.
   FUNCTION MeanHeightDiff(H, H_std) result(dh_mean)

   IMPLICIT NONE

   real(r8), intent(in) :: H
   real(r8), intent(in) :: H_std

   real(r8) :: cv
   real(r8) :: k
   real(r8) :: dh_mean

      cv = 0._r8
      IF (H > 0._r8) cv = H_std/H

      SELECT CASE (DEF_URBAN_HEIGHT_DIST)
      CASE (0)
         dh_mean = 2._r8/sqrt(PI)
      CASE (1)
         IF (cv < 1.e-6_r8) THEN
            dh_mean = 2._r8/sqrt(PI)
         ELSE
            dh_mean = 2._r8*erf(0.5_r8*sqrt(log(1._r8+cv*cv)))/cv
         ENDIF
      CASE (2)
         dh_mean = 1._r8
      CASE (3)
         dh_mean = 2._r8/sqrt(3._r8)
      CASE (4)
         IF (cv < 1.e-6_r8) THEN
            dh_mean = 2._r8/sqrt(PI)
         ELSE
            k = 1._r8/(cv*cv)
            dh_mean = 2._r8*cv*exp(ln_gamma(k+0.5_r8)-ln_gamma(k))/sqrt(PI)
         ENDIF
      CASE DEFAULT
         CALL CoLM_stop('Invalid DEF_URBAN_HEIGHT_DIST!')
      END SELECT

   END FUNCTION MeanHeightDiff


   !-------------------------------------------------
   ! log(Gamma(x)) for x > 0 (Lanczos approximation, g = 7, 9 terms)
   real(r8) RECURSIVE FUNCTION ln_gamma(x0) result(res)

   IMPLICIT NONE

   real(r8), intent(in) :: x0

   real(r8) :: x, t, ser
   integer  :: j
   real(r8), parameter :: cof(9) = (/ &
      0.99999999999980993_r8,  676.5203681218851_r8,     &
      -1259.1392167224028_r8,  771.32342877765313_r8,    &
      -176.61502916214059_r8,  12.507343278686905_r8,    &
      -0.13857109526572012_r8, 9.9843695780195716e-6_r8, &
      1.5056327351493116e-7_r8 /)

      IF (x0 < 0.5_r8) THEN
         res = log(abs(PI/sin(PI*x0))) - ln_gamma(1._r8-x0)
         RETURN
      ENDIF

      x = x0 - 1._r8
      ser = cof(1)
      DO j = 2, 9
         ser = ser + cof(j)/(x + real(j-1,r8))
      ENDDO
      t = x + 7.5_r8
      res = 0.5_r8*log(2._r8*PI) + (x+0.5_r8)*log(t) - t + log(ser)

   END FUNCTION ln_gamma


   !-------------------------------------------------
   ! Returns the inverse of a matrix calculated by finding the LU
   ! decomposition. Depends on LAPACK.
   FUNCTION MatrixInverse(A) result(Ainv)

   IMPLICIT NONE

   real(r8), dimension(:,:), intent(in) :: A
   real(r8), dimension(size(A,1),size(A,2)) :: Ainv
   real(r8), dimension(size(A,1)) :: work !work array for LAPACK
   integer,  dimension(size(A,1)) :: ipiv !pivot indices
   integer :: n, info

   ! External procedures defined in LAPACK
   external DGETRF
   external DGETRI

      ! Store A in Ainv to prevent it from being overwritten by LAPACK
      Ainv = A
      n = size(A,1)

      ! DGETRF computes an LU factorization of a general M-by-N matrix A
      ! using partial pivoting with row interchanges.
      CALL DGETRF(n, n, Ainv, n, ipiv, info)
      IF (info /= 0) THEN
         CALL CoLM_stop('Matrix is numerically singular!')
      ENDIF

      ! DGETRI computes the inverse of a matrix using the LU factorization
      ! computed by DGETRF.
      CALL DGETRI(n, Ainv, n, ipiv, work, n, info)
      IF (info /= 0) THEN
         CALL CoLM_stop('Matrix inversion failed!')
      ENDIF

   END FUNCTION MatrixInverse

END MODULE MOD_Urban_Shortwave
! ---------- EOP ------------
