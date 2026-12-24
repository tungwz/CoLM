#include <define.h>

MODULE MOD_SnicarData
 !-----------------------------------------------------------------------
 ! DESCRIPTION:
 ! This module read in Snicar data.

   USE MOD_Grid
   USE MOD_SpatialMapping
   IMPLICIT NONE

   ! !PUBLIC MEMBER FUNCTIONS:
   PUBLIC :: init_snicar_data_monthly
   PUBLIC :: update_snicar_data_monthly

   character(len=256)         :: file_snicar_data
   type(grid_type)            :: grid_snicar
   type(spatial_mapping_type) :: mg2p_snicar
   type(block_data_real8_2d)  :: f_xy_snicar

CONTAINS

   ! ----------
SUBROUTINE init_snicar_data_monthly()
   !----------------------
   ! DESCRIPTION:
   ! Open Snicar netcdf file from DEF_dir_runtime, read latitude and longitude info.
   ! Initialize Snicar data read-in.

   USE MOD_Namelist
   USE MOD_NetCDFSerial
   USE MOD_LandPatch
   IMPLICIT NONE

   real(r8), allocatable :: lat(:), lon(:)

   file_snicar_data = '/stu01/guosy23/SNICAR_ADv4_updating/GrIS_grid_bareiceproperties_v2.nc'

   CALL ncio_read_bcast_serial(file_snicar_data, 'lat', lat)
   CALL ncio_read_bcast_serial(file_snicar_data, 'lon', lon)

   CALL grid_snicar%define_by_center(lat, lon)

   CALL allocate_block_data  (grid_snicar, f_xy_snicar)

   CALL mg2p_snicar%build_arealweighted(grid_snicar, landpatch)

END SUBROUTINE init_snicar_data_monthly

   ! ----------
   SUBROUTINE update_snicar_data_monthly (idate)
   !----------------------
   ! DESCRIPTION:
   !
   ! REFERENCE:

   USE MOD_SPMD_Task
   USE MOD_DataType
   USE MOD_NetCDFBlock
   USE MOD_LandPatch
   USE MOD_Vars_TimeInvariants
   USE MOD_RangeCheck
   USE MOD_Vars_1DForcing
   USE MOD_TimeManager
   IMPLICIT NONE

   integer, intent(in) :: idate(3)
   integer :: itime, year, month, mday

   year = idate(1)
   CALL julian2monthday (idate(1), idate(2), month, mday)

   ! map year/month to record index in GrIS_grid_bareiceproperties_v2.nc (276 records).
   ! The file spans 1998-2020: 1998-1999 hold the year-2000 values (padding, to keep
   ! the 2000-onward simulation stable), 2000-2020 are year-varying, and only
   ! May-Sep contain data (winter is -999, later clamped to defaults 436/753/240).
   ! Reads use itime-1..itime+1 (3-month slots), hence the clamp to [2,275].
      itime = (max(min(year,2020),1998) - 1998)*12 + month

      IF (itime == 1) THEN
          itime = 2
      ENDIF

      IF (itime == 276) THEN
         itime = itime - 1
      ENDIF

      ! 1) Read in 'snicaradv4_bbl_effrad'
      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_bbl_effrad', grid_snicar, itime-1, f_xy_snicar)
      ENDIF
      CALL mg2p_snicar%grid2pset (f_xy_snicar, bbl_eff_rad_initial(1,:))

      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_bbl_effrad', grid_snicar, itime, f_xy_snicar)
      ENDIF
      CALL mg2p_snicar%grid2pset (f_xy_snicar, bbl_eff_rad_initial(2,:))

      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_bbl_effrad', grid_snicar, itime+1, f_xy_snicar)
      ENDIF
      CALL mg2p_snicar%grid2pset (f_xy_snicar, bbl_eff_rad_initial(3,:))

      ! 2) Read in 'snicaradv4_ice_rho'
      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_ice_rho', grid_snicar, itime-1, f_xy_snicar)
      ENDIF
      CALL mg2p_snicar%grid2pset (f_xy_snicar, ice_density_initial(1,:))

      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_ice_rho', grid_snicar, itime, f_xy_snicar)
      ENDIF
      CALL mg2p_snicar%grid2pset (f_xy_snicar, ice_density_initial(2,:))

      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_ice_rho', grid_snicar, itime+1, f_xy_snicar)
      ENDIF
      CALL mg2p_snicar%grid2pset (f_xy_snicar, ice_density_initial(3,:))

      ! 3) Read in 'snicaradv4_bc_conc'
      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_bc_conc', grid_snicar, itime-1, f_xy_snicar)
      ENDIF

      CALL mg2p_snicar%grid2pset (f_xy_snicar, lnd_ice_bc_initial(1,:))

      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_bc_conc', grid_snicar, itime, f_xy_snicar)
      ENDIF

      CALL mg2p_snicar%grid2pset (f_xy_snicar, lnd_ice_bc_initial(2,:))

      IF (p_is_io) THEN
         CALL ncio_read_block_time (file_snicar_data, 'snicaradv4_bc_conc', grid_snicar, itime+1, f_xy_snicar)
      ENDIF

      CALL mg2p_snicar%grid2pset (f_xy_snicar, lnd_ice_bc_initial(3,:))

#ifdef RangeCheck
      CALL check_vector_data ('bbl_eff_rad_initial', bbl_eff_rad_initial)
      CALL check_vector_data ('ice_density_initial', ice_density_initial)
      CALL check_vector_data ('lnd_ice_bc_initial' , lnd_ice_bc_initial )
#endif

   END SUBROUTINE update_snicar_data_monthly

END MODULE MOD_SnicarData
