!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Direct ISO_C_BINDING in-memory bridge between CP2K Quickstep (GPW/GAPW/PBC) and the
!>        amalgamated ISO C17 QTAIM library (src/qtaim/{qtaim.h,qtaim.c}), supporting certified
!>        critical-point topology, symmetry-projected zero-flux Bader basins, local 3D
!>        punctured-Maxwell IQA, GTH <EDF> core-electron restoration, automatic Gamma-centered
!>        periodic k-grid selection, periodic crystal topology, and QTAIM-WFX-3.0 export.
! **************************************************************************************************
MODULE qtaim_cp2k_bridge
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_generate_filename,&
                                              cp_print_key_unit_nr
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE ISO_C_BINDING,                   ONLY: C_ASSOCIATED,&
                                              C_CHAR,&
                                              C_DOUBLE,&
                                              C_INT32_T,&
                                              C_LOC,&
                                              C_NULL_CHAR,&
                                              C_NULL_PTR,&
                                              C_PTR
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: nco,&
                                              nso
   USE orbital_transformation_matrices, ONLY: orbtramat
   USE particle_types,                  ONLY: particle_type
   USE periodic_table,                  ONLY: get_ptable_info
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              get_qs_kind_set,&
                                              qs_kind_type
   USE qs_mo_types,                     ONLY: mo_set_type
!$ USE OMP_LIB,                         ONLY: omp_get_max_threads
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'qtaim_cp2k_bridge'

   INTEGER(C_INT32_T), PARAMETER :: QTAIM_EXEC_OPENMP   = 1_C_INT32_T
   INTEGER(C_INT32_T), PARAMETER :: QTAIM_EXEC_OSTHREAD = 2_C_INT32_T
   INTEGER(C_INT32_T), PARAMETER :: QTAIM_SYM_C1        = 0_C_INT32_T
   INTEGER(C_INT32_T), PARAMETER :: QTAIM_SYM_MAXIMAL   = 1_C_INT32_T
   INTEGER(C_INT32_T), PARAMETER :: QTAIM_OK            = 0_C_INT32_T
   INTEGER(C_INT32_T), PARAMETER :: QTAIM_ERR_UNSUPPORTED = -8_C_INT32_T

   TYPE, BIND(C) :: qtaim_cp_c
      REAL(C_DOUBLE)     :: xyz(3)
      REAL(C_DOUBLE)     :: rho
      REAL(C_DOUBLE)     :: grad_norm
      REAL(C_DOUBLE)     :: hess_eig(3)
      REAL(C_DOUBLE)     :: laplacian
      REAL(C_DOUBLE)     :: krawczyk_radius
      INTEGER(C_INT32_T) :: rank
      INTEGER(C_INT32_T) :: signature
      INTEGER(C_INT32_T) :: cp_type
      INTEGER(C_INT32_T) :: certified
   END TYPE qtaim_cp_c

   TYPE, BIND(C) :: qtaim_atom_result_c
      INTEGER(C_INT32_T) :: atom_index
      REAL(C_DOUBLE)     :: nuclear_charge
      REAL(C_DOUBLE)     :: center(3)
      REAL(C_DOUBLE)     :: N
      REAL(C_DOUBLE)     :: q
      REAL(C_DOUBLE)     :: dipole(3)
      REAL(C_DOUBLE)     :: volume
      REAL(C_DOUBLE)     :: G
      REAL(C_DOUBLE)     :: K
      REAL(C_DOUBLE)     :: L
      REAL(C_DOUBLE)     :: E_virial
      REAL(C_DOUBLE)     :: V_IQA
      REAL(C_DOUBLE)     :: E_IQA
      REAL(C_DOUBLE)     :: dV_surf
      REAL(C_DOUBLE)     :: lambda_loc
   END TYPE qtaim_atom_result_c

   INTERFACE
      FUNCTION qtaim_version_major() BIND(C, NAME="qtaim_version_major") RESULT(v)
         IMPORT :: C_INT32_T
         INTEGER(C_INT32_T) :: v
      END FUNCTION qtaim_version_major

      FUNCTION qtaim_version_minor() BIND(C, NAME="qtaim_version_minor") RESULT(v)
         IMPORT :: C_INT32_T
         INTEGER(C_INT32_T) :: v
      END FUNCTION qtaim_version_minor

      FUNCTION qtaim_version_patch() BIND(C, NAME="qtaim_version_patch") RESULT(v)
         IMPORT :: C_INT32_T
         INTEGER(C_INT32_T) :: v
      END FUNCTION qtaim_version_patch

      FUNCTION qtaim_has_openmp() BIND(C, NAME="qtaim_has_openmp") RESULT(flag)
         IMPORT :: C_INT32_T
         INTEGER(C_INT32_T) :: flag
      END FUNCTION qtaim_has_openmp

      FUNCTION qtaim_linalg_tier() BIND(C, NAME="qtaim_linalg_tier") RESULT(tier)
         IMPORT :: C_INT32_T
         INTEGER(C_INT32_T) :: tier
      END FUNCTION qtaim_linalg_tier

      FUNCTION qtaim_lxyz_to_keith_type(lx, ly, lz) &
         BIND(C, NAME="qtaim_lxyz_to_keith_type") RESULT(ptype)
         IMPORT :: C_INT32_T
         INTEGER(C_INT32_T), VALUE :: lx, ly, lz
         INTEGER(C_INT32_T)        :: ptype
      END FUNCTION qtaim_lxyz_to_keith_type

      FUNCTION qtaim_ctx_create(backend, n_threads) &
         BIND(C, NAME="qtaim_ctx_create") RESULT(ctx)
         IMPORT :: C_INT32_T, C_PTR
         INTEGER(C_INT32_T), VALUE :: backend, n_threads
         TYPE(C_PTR)               :: ctx
      END FUNCTION qtaim_ctx_create

      FUNCTION qtaim_wfn_set_cumulant_modes(wfn, n_modes, mode_lambdas, mode_ao_mats) &
         BIND(C, NAME="qtaim_wfn_set_cumulant_modes") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE             :: wfn
         INTEGER(C_INT32_T), VALUE      :: n_modes
         REAL(C_DOUBLE), INTENT(IN)     :: mode_lambdas(*), mode_ao_mats(*)
         INTEGER(C_INT32_T)             :: rc
      END FUNCTION qtaim_wfn_set_cumulant_modes

      SUBROUTINE qtaim_ctx_destroy(ctx) BIND(C, NAME="qtaim_ctx_destroy")
         IMPORT :: C_PTR
         TYPE(C_PTR), VALUE :: ctx
      END SUBROUTINE qtaim_ctx_destroy

      FUNCTION qtaim_wfn_create_raw_prims(n_atoms, atomic_Z, atom_xyz, n_prims, &
                                          prim_center_0based, prim_keith_type, &
                                          prim_lxyz_explicit, prim_exponents, &
                                          n_mo, mo_occ, mo_prim_coeffs, &
                                          rdm1_mo_optional, check_unit_mos, &
                                          ortho_err_out, perm_repaired_out, status_out) &
         BIND(C, NAME="qtaim_wfn_create_raw_prims") RESULT(wfn)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         INTEGER(C_INT32_T), VALUE      :: n_atoms
         REAL(C_DOUBLE), INTENT(IN)     :: atomic_Z(*), atom_xyz(*)
         INTEGER(C_INT32_T), VALUE      :: n_prims
         INTEGER(C_INT32_T), INTENT(IN) :: prim_center_0based(*), prim_keith_type(*)
         TYPE(C_PTR), VALUE             :: prim_lxyz_explicit
         REAL(C_DOUBLE), INTENT(IN)     :: prim_exponents(*)
         INTEGER(C_INT32_T), VALUE      :: n_mo
         REAL(C_DOUBLE), INTENT(IN)     :: mo_occ(*), mo_prim_coeffs(*)
         TYPE(C_PTR), VALUE             :: rdm1_mo_optional
         INTEGER(C_INT32_T), VALUE      :: check_unit_mos
         REAL(C_DOUBLE), INTENT(OUT)    :: ortho_err_out
         INTEGER(C_INT32_T), INTENT(OUT):: perm_repaired_out, status_out
         TYPE(C_PTR)                    :: wfn
      END FUNCTION qtaim_wfn_create_raw_prims

      FUNCTION qtaim_wfn_set_edf_primitives(wfn, n_edf, edf_atom, edf_type, edf_exp, edf_coeff) &
         BIND(C, NAME="qtaim_wfn_set_edf_primitives") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE             :: wfn
         INTEGER(C_INT32_T), VALUE      :: n_edf
         INTEGER(C_INT32_T), INTENT(IN) :: edf_atom(*), edf_type(*)
         REAL(C_DOUBLE), INTENT(IN)     :: edf_exp(*), edf_coeff(*)
         INTEGER(C_INT32_T)             :: rc
      END FUNCTION qtaim_wfn_set_edf_primitives

      FUNCTION qtaim_md_int1e(wfn, S_out, T_out, Vnuc_out) &
         BIND(C, NAME="qtaim_md_int1e") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE          :: wfn
         REAL(C_DOUBLE), INTENT(OUT) :: S_out(*)
         TYPE(C_PTR), VALUE          :: T_out, Vnuc_out
         INTEGER(C_INT32_T)          :: rc
      END FUNCTION qtaim_md_int1e

      FUNCTION qtaim_wfn_nelec(wfn) BIND(C, NAME="qtaim_wfn_nelec") RESULT(nelec)
         IMPORT :: C_DOUBLE, C_PTR
         TYPE(C_PTR), VALUE :: wfn
         REAL(C_DOUBLE)     :: nelec
      END FUNCTION qtaim_wfn_nelec

      SUBROUTINE qtaim_wfn_destroy(wfn) BIND(C, NAME="qtaim_wfn_destroy")
         IMPORT :: C_PTR
         TYPE(C_PTR), VALUE :: wfn
      END SUBROUTINE qtaim_wfn_destroy

      FUNCTION qtaim_wfn_write_wfx3(wfn, path) BIND(C, NAME="qtaim_wfn_write_wfx3") RESULT(rc)
         IMPORT :: C_CHAR, C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE                       :: wfn
         CHARACTER(KIND=C_CHAR), INTENT(IN)       :: path(*)
         INTEGER(C_INT32_T)                       :: rc
      END FUNCTION qtaim_wfn_write_wfx3

      FUNCTION qtaim_wfn_load_file(path, format_out, ortho_err_out, perm_repaired_out, status_out) &
         BIND(C, NAME="qtaim_wfn_load_file") RESULT(wfn)
         IMPORT :: C_CHAR, C_DOUBLE, C_INT32_T, C_PTR
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: path(*)
         INTEGER(C_INT32_T), INTENT(OUT)    :: format_out, perm_repaired_out, status_out
         REAL(C_DOUBLE), INTENT(OUT)        :: ortho_err_out
         TYPE(C_PTR)                        :: wfn
      END FUNCTION qtaim_wfn_load_file

      FUNCTION qtaim_find_critical_points(ctx, wfn, max_cps, cps_out, counts_nbrc_out, euler_out) &
         BIND(C, NAME="qtaim_find_critical_points") RESULT(n_found)
         IMPORT :: C_INT32_T, C_PTR, qtaim_cp_c
         TYPE(C_PTR), VALUE                 :: ctx, wfn
         INTEGER(C_INT32_T), VALUE          :: max_cps
         TYPE(qtaim_cp_c), INTENT(OUT)      :: cps_out(*)
         INTEGER(C_INT32_T), INTENT(OUT)    :: counts_nbrc_out(4), euler_out
         INTEGER(C_INT32_T)                 :: n_found
      END FUNCTION qtaim_find_critical_points

      FUNCTION qtaim_host_integrate_basins(ctx, wfn, atomic_Z, atom_xyz, n_theta, n_phi, n_rad, &
                                           compute_iqa, sym_mode, unfold_full_orbit, atoms_out, &
                                           n_unique_computed_out, delta_pair_out, summary_out, &
                                           report_out9, n_unconverged_atoms_out) &
         BIND(C, NAME="qtaim_host_integrate_basins") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR, qtaim_atom_result_c
         TYPE(C_PTR), VALUE                       :: ctx, wfn
         REAL(C_DOUBLE), INTENT(IN)               :: atomic_Z(*), atom_xyz(*)
         INTEGER(C_INT32_T), VALUE                :: n_theta, n_phi, n_rad, compute_iqa
         INTEGER(C_INT32_T), VALUE                :: sym_mode, unfold_full_orbit
         TYPE(qtaim_atom_result_c), INTENT(OUT)   :: atoms_out(*)
         INTEGER(C_INT32_T), INTENT(OUT)          :: n_unique_computed_out
         TYPE(C_PTR), VALUE                       :: delta_pair_out
         REAL(C_DOUBLE), INTENT(OUT)              :: summary_out(4), report_out9(9, *)
         INTEGER(C_INT32_T), INTENT(OUT)          :: n_unconverged_atoms_out
         INTEGER(C_INT32_T)                       :: rc
      END FUNCTION qtaim_host_integrate_basins

      FUNCTION qtaim_select_kgrid_auto(n_atoms, atom_xyz, lat_vec9, is_metallic, &
                                       dim_periodic_out, nk_out3) &
         BIND(C, NAME="qtaim_select_kgrid_auto") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T
         INTEGER(C_INT32_T), VALUE       :: n_atoms
         REAL(C_DOUBLE), INTENT(IN)      :: atom_xyz(*), lat_vec9(9)
         INTEGER(C_INT32_T), VALUE       :: is_metallic
         INTEGER(C_INT32_T), INTENT(OUT) :: dim_periodic_out, nk_out3(3)
         INTEGER(C_INT32_T)              :: rc
      END FUNCTION qtaim_select_kgrid_auto

      FUNCTION qtaim_crystal_from_caveman(n_atoms, atomic_Z, atom_xyz, lat_vec9) &
         BIND(C, NAME="qtaim_crystal_from_caveman") RESULT(cr)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         INTEGER(C_INT32_T), VALUE  :: n_atoms
         REAL(C_DOUBLE), INTENT(IN) :: atomic_Z(*), atom_xyz(*), lat_vec9(9)
         TYPE(C_PTR)                :: cr
      END FUNCTION qtaim_crystal_from_caveman

      FUNCTION qtaim_crystal_kgrid_info(cr, dim_periodic_out, nk_xyz_out3, n_kpts_total_out, &
                                        band_gap_ha_out, is_metallic_out) &
         BIND(C, NAME="qtaim_crystal_kgrid_info") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE              :: cr
         INTEGER(C_INT32_T), INTENT(OUT) :: dim_periodic_out, nk_xyz_out3(3), n_kpts_total_out
         REAL(C_DOUBLE), INTENT(OUT)     :: band_gap_ha_out
         INTEGER(C_INT32_T), INTENT(OUT) :: is_metallic_out
         INTEGER(C_INT32_T)              :: rc
      END FUNCTION qtaim_crystal_kgrid_info

      FUNCTION qtaim_crystal_verify_ws_zero_flux(cr, n_grid_per_face, face_flux_out2) &
         BIND(C, NAME="qtaim_crystal_verify_ws_zero_flux") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE          :: cr
         INTEGER(C_INT32_T), VALUE   :: n_grid_per_face
         REAL(C_DOUBLE), INTENT(OUT) :: face_flux_out2(2)
         INTEGER(C_INT32_T)          :: rc
      END FUNCTION qtaim_crystal_verify_ws_zero_flux

      FUNCTION qtaim_crystal_torus_topology(cr, counts_nbrc_out4, euler_torus_out) &
         BIND(C, NAME="qtaim_crystal_torus_topology") RESULT(rc)
         IMPORT :: C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE              :: cr
         INTEGER(C_INT32_T), INTENT(OUT) :: counts_nbrc_out4(4), euler_torus_out
         INTEGER(C_INT32_T)              :: rc
      END FUNCTION qtaim_crystal_torus_topology

      FUNCTION qtaim_crystal_integrate_cell_flat(ctx, cr, n_theta, n_phi, n_rad, sym_mode, &
                                                 out_atoms_flat, summary_out3) &
         BIND(C, NAME="qtaim_crystal_integrate_cell_flat") RESULT(rc)
         IMPORT :: C_DOUBLE, C_INT32_T, C_PTR
         TYPE(C_PTR), VALUE          :: ctx, cr
         INTEGER(C_INT32_T), VALUE   :: n_theta, n_phi, n_rad, sym_mode
         REAL(C_DOUBLE), INTENT(OUT) :: out_atoms_flat(*), summary_out3(3)
         INTEGER(C_INT32_T)          :: rc
      END FUNCTION qtaim_crystal_integrate_cell_flat

      SUBROUTINE qtaim_crystal_destroy(cr) BIND(C, NAME="qtaim_crystal_destroy")
         IMPORT :: C_PTR
         TYPE(C_PTR), VALUE :: cr
      END SUBROUTINE qtaim_crystal_destroy
   END INTERFACE

   PUBLIC :: write_qtaim_analysis

CONTAINS

! **************************************************************************************************
!> \brief Perform post-SCF QTAIM + 3D punctured-Maxwell IQA analysis in-memory and optionally
!>        export a QTAIM-WFX-3.0 file. Collects distributed MO matrices across all MPI ranks first,
!>        then executes QTAIM strictly on para_env%is_source().
!> \param qs_env ...
!> \param qtaim_section ...
! **************************************************************************************************
   SUBROUTINE write_qtaim_analysis(qs_env, qtaim_section)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: qtaim_section

      CHARACTER(LEN=*), PARAMETER :: routineN = 'write_qtaim_analysis'

      CHARACTER(LEN=2)                                   :: asym
      CHARACTER(LEN=2), ALLOCATABLE, DIMENSION(:)        :: atom_sym
      CHARACTER(LEN=default_path_length)                 :: wfx_filename, wfx_override
      CHARACTER(KIND=C_CHAR), ALLOCATABLE, DIMENSION(:)  :: c_wfx_path
      INTEGER :: handle, iatom, ikind, imo, ispin, iw, j, max_nmo, n_atoms, ncol_global, &
         nrow_global, nsgf, nspins, n_theta_in, n_phi_in, n_rad_in, z_int
      INTEGER(C_INT32_T) :: backend, check_unit, compute_iqa, cryst_dim, cryst_euler, &
         cryst_is_met, cryst_nbrc(4), cryst_nk(3), cryst_nkpts, dim_periodic, euler_char, &
         fmt_wfx, is_metallic, max_cps, n_cps, n_edf, n_mo_final, n_prims, n_threads, &
         n_theta, n_phi, n_rad, n_unconv, n_unconv_wfx, n_unique, n_unique_wfx, nbrc(4), &
         nk_auto(3), perm_rep, rc_basin, n_spin(2), &
         perm_wfx, rc, rc_c1, rc_torus, stat_a, stat_b, stat_out, stat_wfx
      INTEGER(C_INT32_T), ALLOCATABLE, DIMENSION(:)      :: edf_atom, edf_type, prim_ctr, prim_typ
      INTEGER(C_INT32_T), ALLOCATABLE, DIMENSION(:, :), &
         TARGET                                          :: prim_lxyz
      LOGICAL                                            :: do_iqa, do_kpoints, do_write_wfx, &
                                                            ghost_atom, is_periodic, &
                                                            use_explicit_lxyz, use_native_crystal
      REAL(C_DOUBLE) :: band_gap_ha, core_nelec, cryst_summary(3), cryst_summary_c1(3), &
         face_flux(2), max_diff_eiqa, max_diff_n, ortho_a, ortho_b, ortho_err, ortho_wfx, &
         sum_eiqa, sum_l, sum_n, summary(4), summary_wfx(4), target_nelec, val_nelec
      REAL(C_DOUBLE)                                     :: lat_vec9(9)
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:)          :: atomic_z, edf_coeff, edf_exp, &
                                                            mo_occ_final, prim_exp, zeff_arr
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:, :)       :: atom_xyz, cryst_atoms, cryst_atoms_c1, &
                                                            mo_prim_final, report, report_wfx, &
                                                            spin_rows
      REAL(KIND=dp)                                      :: homo_ev, lumo_ev, max_occ, min_a, model_a, &
                                                            occ_val, zeff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: raw_mos
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type)                                   :: export_coeff
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qtaim_atom_result_c), ALLOCATABLE, &
         DIMENSION(:)                                    :: atoms_res, atoms_wfx
      TYPE(qtaim_cp_c), ALLOCATABLE, DIMENSION(:)        :: cps
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(C_PTR)                                        :: cr_ptr, ctx, lxyz_ptr, wfn, wfn_wfx

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(qs_env))
      logger => cp_get_default_logger()

      NULLIFY (cell, dft_control, energy, mos, para_env, particle_set, qs_kind_set)
      CALL get_qs_env(qs_env, &
                      cell=cell, &
                      dft_control=dft_control, &
                      energy=energy, &
                      para_env=para_env, &
                      particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, &
                      do_kpoints=do_kpoints)

      CALL section_vals_val_get(qtaim_section, "IQA", l_val=do_iqa)
      CALL section_vals_val_get(qtaim_section, "WRITE_WFX", l_val=do_write_wfx)
      CALL section_vals_val_get(qtaim_section, "WFX_FILENAME", c_val=wfx_override)
      CALL section_vals_val_get(qtaim_section, "N_THETA", i_val=n_theta_in)
      CALL section_vals_val_get(qtaim_section, "N_PHI", i_val=n_phi_in)
      CALL section_vals_val_get(qtaim_section, "N_RAD", i_val=n_rad_in)

      IF (LEN_TRIM(wfx_override) > 0) THEN
         wfx_filename = TRIM(wfx_override)
      ELSE
         wfx_filename = cp_print_key_generate_filename(logger, qtaim_section, &
                                                       middle_name="qtaim", &
                                                       extension=".wfx", &
                                                       my_local=.FALSE.)
      END IF

      ! Gather distributed MO matrices collectively across all MPI ranks when not using k-points
      nspins = 0
      IF (.NOT. do_kpoints) THEN
         CALL get_qs_env(qs_env, mos=mos)
         nspins = SIZE(mos)
         CALL get_qs_kind_set(qs_kind_set, nsgf=nsgf)
         max_nmo = 0
         DO ispin = 1, nspins
            max_nmo = MAX(max_nmo, mos(ispin)%nmo)
         END DO
         IF (max_nmo > 0) THEN
            CALL cp_fm_get_info(mos(1)%mo_coeff, nrow_global=nrow_global)
            ALLOCATE (raw_mos(nrow_global, max_nmo, nspins))
            raw_mos = 0.0_dp
            DO ispin = 1, nspins
               ncol_global = mos(ispin)%nmo
               IF (ncol_global <= 0) CYCLE
               CALL cp_fm_create(export_coeff, mos(ispin)%mo_coeff%matrix_struct, "QTAIM_MOS")
               IF (mos(ispin)%use_mo_coeff_b) THEN
                  CPASSERT(ASSOCIATED(mos(ispin)%mo_coeff_b))
                  CALL copy_dbcsr_to_fm(mos(ispin)%mo_coeff_b, export_coeff)
               ELSE
                  CALL cp_fm_to_fm(mos(ispin)%mo_coeff, export_coeff)
               END IF
               CALL cp_fm_get_submatrix(export_coeff, raw_mos(1:nrow_global, 1:ncol_global, ispin))
               CALL cp_fm_release(export_coeff)
            END DO
         END IF
      END IF

      iw = cp_print_key_unit_nr(logger, qtaim_section, "", extension=".qtaim")

      IF (para_env%is_source() .AND. iw > 0) THEN
         n_theta = INT(MAX(6, n_theta_in), KIND=C_INT32_T)
         n_phi = INT(MAX(12, n_phi_in), KIND=C_INT32_T)
         n_rad = INT(MAX(16, n_rad_in), KIND=C_INT32_T)

         n_threads = 1_C_INT32_T
!$       n_threads = INT(MAX(1, omp_get_max_threads()), KIND=C_INT32_T)
         IF (qtaim_has_openmp() /= 0_C_INT32_T) THEN
            backend = QTAIM_EXEC_OPENMP
         ELSE
            backend = QTAIM_EXEC_OSTHREAD
         END IF
         ctx = qtaim_ctx_create(backend, n_threads)

         n_atoms = SIZE(particle_set)
         ALLOCATE (atom_sym(n_atoms))
         ALLOCATE (atomic_z(n_atoms))
         ALLOCATE (zeff_arr(n_atoms))
         ALLOCATE (atom_xyz(3, n_atoms))

         DO iatom = 1, n_atoms
            CALL get_atomic_kind(particle_set(iatom)%atomic_kind, &
                                 element_symbol=asym, kind_number=ikind)
            CALL get_ptable_info(asym, number=z_int)
            CALL get_qs_kind(qs_kind_set(ikind), zeff=zeff, ghost=ghost_atom)
            IF (ghost_atom) THEN
               z_int = 0
               zeff = 0.0_dp
            END IF
            atom_sym(iatom) = asym
            atomic_z(iatom) = REAL(z_int, KIND=C_DOUBLE)
            zeff_arr(iatom) = REAL(zeff, KIND=C_DOUBLE)
            atom_xyz(1:3, iatom) = REAL(particle_set(iatom)%r(1:3), KIND=C_DOUBLE)
         END DO

         WRITE (iw, '(/,T2,A)') &
            '!-----------------------------------------------------------------------------!'
         WRITE (iw, '(T2,A,I0,A,I0,A,I0,A,I0,A,I0,A)') &
            'QTAIM| Library v', qtaim_version_major(), '.', qtaim_version_minor(), '.', &
            qtaim_version_patch(), ' (Backend=', backend, ', Threads=', n_threads, ')'
         WRITE (iw, '(T2,A,I0)') 'QTAIM| Linear-algebra tier: ', qtaim_linalg_tier()

         is_periodic = (SUM(cell%perd) > 0)

         ! ---------------------------------------------------------------------
         ! 1. Periodic cell detection & automatic Gamma-centered k-grid selector
         ! ---------------------------------------------------------------------
         IF (is_periodic) THEN
            lat_vec9 = 0.0_C_DOUBLE
            DO j = 1, 3
               IF (cell%perd(j) == 1) THEN
                  lat_vec9(3*(j - 1) + 1:3*(j - 1) + 3) = REAL(cell%hmat(1:3, j), KIND=C_DOUBLE)
               END IF
            END DO

            is_metallic = 0_C_INT32_T
            IF (dft_control%smear) is_metallic = 1_C_INT32_T
            IF (.NOT. do_kpoints .AND. is_metallic == 0_C_INT32_T .AND. nspins > 0) THEN
               DO ispin = 1, nspins
                  max_occ = mos(ispin)%maxocc
                  IF (max_occ > 0.0_dp) THEN
                     DO imo = 1, mos(ispin)%nmo
                        occ_val = mos(ispin)%occupation_numbers(imo)/max_occ
                        IF (occ_val > 0.02_dp .AND. occ_val < 0.98_dp) is_metallic = 1_C_INT32_T
                     END DO
                  END IF
                  IF (mos(ispin)%homo > 0 .AND. mos(ispin)%nmo > mos(ispin)%homo) THEN
                     homo_ev = mos(ispin)%eigenvalues(mos(ispin)%homo)
                     lumo_ev = mos(ispin)%eigenvalues(mos(ispin)%homo + 1)
                     IF ((lumo_ev - homo_ev) <= 0.02_dp) is_metallic = 1_C_INT32_T
                  END IF
               END DO
            END IF

            rc = qtaim_select_kgrid_auto(INT(n_atoms, C_INT32_T), atom_xyz, lat_vec9, &
                                         is_metallic, dim_periodic, nk_auto)
            WRITE (iw, '(T2,A,I0,A,3(1X,I0),A,I0,A)') &
               'QTAIM| Periodic d=', dim_periodic, ' auto Gamma-centered k-grid: ', &
               nk_auto(1), nk_auto(2), nk_auto(3), ' (metallic=', is_metallic, ')'
            DO j = 1, 3
               IF (cell%perd(j) == 1) THEN
                  WRITE (iw, '(T2,A,I0,A,3(1X,F14.8),A)') &
                     'QTAIM| Lattice a', j, ' = [', lat_vec9(3*(j - 1) + 1), &
                     lat_vec9(3*(j - 1) + 2), lat_vec9(3*(j - 1) + 3), ' ] bohr'
               END IF
            END DO

            ! Check whether the primitive cell matches native Bloch crystal topology solvers
            ! (BCC Li Im-3m or Rock-Salt LiH Fm-3m)
            use_native_crystal = .FALSE.
            IF (dim_periodic == 3_C_INT32_T) THEN
               IF (n_atoms == 1 .AND. NINT(atomic_z(1)) == 3) THEN
                  use_native_crystal = .TRUE.
               ELSE IF (n_atoms == 2) THEN
                  IF ((NINT(atomic_z(1)) == 3 .AND. NINT(atomic_z(2)) == 1) .OR. &
                      (NINT(atomic_z(1)) == 1 .AND. NINT(atomic_z(2)) == 3)) THEN
                     use_native_crystal = .TRUE.
                  END IF
               END IF
            END IF

            IF (use_native_crystal) THEN
               ! libqtaim's two crystal models take only the cell volume V, with the lattice constant
               ! a = (2V)^(1/3) for BCC Li and (4V)^(1/3) for rock-salt LiH; atoms and cell shape are unused.
               ! Since 1.7.1 they refuse cells whose lattice sums would be cut short (a <= min_a)
               IF (n_atoms == 1) THEN
                  model_a = (2.0_dp*ABS(cell%deth))**(1.0_dp/3.0_dp)
                  min_a = 5.728312_dp
                  WRITE (iw, '(T2,A,F12.6,A)') &
                     'QTAIM| Built-in libqtaim BCC Li model, a =', model_a, ' bohr (from the cell volume)'
               ELSE
                  model_a = (4.0_dp*ABS(cell%deth))**(1.0_dp/3.0_dp)
                  min_a = 7.137742_dp
                  WRITE (iw, '(T2,A,F12.6,A)') &
                     'QTAIM| Built-in libqtaim rock-salt LiH model, a =', model_a, ' bohr (from the cell volume)'
               END IF
               cr_ptr = qtaim_crystal_from_caveman(INT(n_atoms, C_INT32_T), atomic_z, &
                                                   atom_xyz, lat_vec9)
               IF (C_ASSOCIATED(cr_ptr)) THEN
                  rc = qtaim_crystal_kgrid_info(cr_ptr, cryst_dim, cryst_nk, cryst_nkpts, &
                                                band_gap_ha, cryst_is_met)
                  rc = qtaim_crystal_verify_ws_zero_flux(cr_ptr, 8_C_INT32_T, face_flux)
                  rc_torus = qtaim_crystal_torus_topology(cr_ptr, cryst_nbrc, cryst_euler)
                  ALLOCATE (cryst_atoms(8, n_atoms), cryst_atoms_c1(8, n_atoms))
                  rc = qtaim_crystal_integrate_cell_flat(ctx, cr_ptr, n_theta, n_phi, n_rad, &
                                                         QTAIM_SYM_MAXIMAL, cryst_atoms, &
                                                         cryst_summary)
                  rc_c1 = qtaim_crystal_integrate_cell_flat(ctx, cr_ptr, n_theta, n_phi, n_rad, &
                                                            QTAIM_SYM_C1, cryst_atoms_c1, &
                                                            cryst_summary_c1)
                  WRITE (iw, '(T2,A,3(1X,I0),A,I0,A,F10.6,A,I0,A)') &
                     'QTAIM| Bloch crystal k-mesh:', cryst_nk(1), cryst_nk(2), cryst_nk(3), &
                     ' (N_k=', cryst_nkpts, ', gap=', band_gap_ha, ' Ha, metal=', cryst_is_met, ')'
                  WRITE (iw, '(T2,A,ES12.4,A,ES12.4)') &
                     'QTAIM| Wigner-Seitz mirror zero-flux |grad(rho).n|: face1=', &
                     face_flux(1), ', face2=', face_flux(2)
                  IF (rc_torus == QTAIM_OK) THEN
                     WRITE (iw, '(T2,A,4(1X,I0),A,I0)') &
                        'QTAIM| Torus critical points (n,b,r,c) =', cryst_nbrc(1), cryst_nbrc(2), &
                        cryst_nbrc(3), cryst_nbrc(4), ' => chi(T^3) = ', cryst_euler
                     IF (cryst_euler /= 0) THEN
                        WRITE (iw, '(T2,A)') &
                           'QTAIM| WARNING: chi(T^3) is not 0: these torus critical points are wrong'
                        CPWARN("QTAIM crystal torus topology has a nonzero Euler characteristic")
                     END IF
                  ELSE
                     ! nothing is written by a refused call
                     WRITE (iw, '(T2,A,I0)') &
                        'QTAIM| WARNING: torus critical points not classified, status=', rc_torus
                     IF (rc_torus == QTAIM_ERR_UNSUPPORTED) THEN
                        WRITE (iw, '(T2,A)') &
                           'QTAIM|   (the cubic group does not map the lattice, atoms and k set onto themselves)'
                     END IF
                     CPWARN("QTAIM crystal torus topology is not available")
                  END IF
                  IF (rc == QTAIM_OK .AND. rc_c1 == QTAIM_OK) THEN
                     ! where the cubic group is not kept both modes integrate the full sphere, r_BCP is NaN
                     IF (rc_torus == QTAIM_ERR_UNSUPPORTED) THEN
                        WRITE (iw, '(T2,A)') &
                           'QTAIM| Periodic Primitive-Cell Basins (full sphere in both modes, no r_BCP):'
                     ELSE
                        WRITE (iw, '(T2,A)') &
                           'QTAIM| Periodic Primitive-Cell Basins (Maximal Wedge & C1 Verified):'
                     END IF
                     WRITE (iw, '(T2,A)') &
                        '  Atom   Z      N(Omega)       Q(Omega)        G(Ha)          K(Ha)          L(Ha)       r_BCP'
                     DO iatom = 1, n_atoms
                        WRITE (iw, '(T2,I5,1X,F5.1,2F15.8,3F15.8,F10.5)') &
                           iatom, cryst_atoms(1, iatom), cryst_atoms(2, iatom), &
                           cryst_atoms(3, iatom), cryst_atoms(5, iatom), cryst_atoms(6, iatom), &
                           cryst_atoms(7, iatom), cryst_atoms(8, iatom)
                     END DO
                     WRITE (iw, '(T2,A,ES13.5,A,ES13.5,A,ES13.5)') &
                        'QTAIM| Crystal closure dN=', cryst_summary(1), &
                        ', sum(L)=', cryst_summary(2), &
                        ', max|Sym-C1| dN=', MAXVAL(ABS(cryst_atoms(2, :) - cryst_atoms_c1(2, :)))
                  ELSE
                     WRITE (iw, '(T2,A,I0,A,I0)') &
                        'QTAIM| WARNING: crystal basin integration failed, status=', rc, ', C1 status=', rc_c1
                     CPWARN("QTAIM crystal basin integration failed; no crystal basins were produced")
                  END IF
                  IF (n_atoms == 2 .AND. model_a > 22.0_dp/SQRT(3.0_dp)) THEN
                     WRITE (iw, '(T2,A)') &
                        'QTAIM| WARNING: rock-salt LiH above a = 12.70 bohr: the lattice sums of the model drop'
                     WRITE (iw, '(T2,A)') &
                        'QTAIM|   hydrogen images and its basin populations are wrong (libqtaim 1.7.1)'
                     CPWARN("QTAIM rock-salt LiH basin populations are wrong above a = 12.70 bohr")
                  END IF
                  DEALLOCATE (cryst_atoms, cryst_atoms_c1)
                  CALL qtaim_crystal_destroy(cr_ptr)
               ELSE
                  IF (model_a <= min_a) THEN
                     WRITE (iw, '(T2,A,F10.6,A)') &
                        'QTAIM| WARNING: libqtaim refuses this cell: its lattice sums would be cut short for a <=', &
                        min_a, ' bohr'
                  ELSE
                     WRITE (iw, '(T2,A)') 'QTAIM| WARNING: libqtaim could not build the crystal model'
                  END IF
                  WRITE (iw, '(T2,A)') 'QTAIM| No native crystal analysis was made'
                  CPWARN("QTAIM refused the native crystal model; no crystal analysis")
               END IF
            END IF
         END IF

         ! ---------------------------------------------------------------------
         ! 2. Direct in-memory CP2K GTO -> raw-primitive QTAIM + 3D IQA
         ! ---------------------------------------------------------------------
         IF (.NOT. do_kpoints .AND. ALLOCATED(raw_mos)) THEN
            CALL build_cp2k_raw_primitives(n_atoms, particle_set, qs_kind_set, mos, raw_mos, &
                                           atomic_z, atom_xyz, is_periodic, n_prims, prim_ctr, &
                                           prim_typ, prim_lxyz, use_explicit_lxyz, prim_exp, &
                                           n_mo_final, mo_occ_final, mo_prim_final, &
                                           ortho_a, ortho_b, stat_a, stat_b, spin_rows, n_spin)

            IF (use_explicit_lxyz) THEN
               lxyz_ptr = C_LOC(prim_lxyz(1, 1))
            ELSE
               lxyz_ptr = C_NULL_PTR
            END IF

            IF (is_periodic) THEN
               check_unit = 0_C_INT32_T
            ELSE
               check_unit = 1_C_INT32_T
            END IF

            wfn = qtaim_wfn_create_raw_prims(INT(n_atoms, C_INT32_T), atomic_z, atom_xyz, &
                                             n_prims, prim_ctr, prim_typ, lxyz_ptr, prim_exp, &
                                             n_mo_final, mo_occ_final, mo_prim_final, &
                                             C_NULL_PTR, check_unit, ortho_err, perm_rep, stat_out)

            IF (.NOT. is_periodic) THEN
               ortho_err = MAX(ortho_err, ortho_a, ortho_b)
            END IF

            IF (C_ASSOCIATED(wfn) .AND. stat_out == QTAIM_OK) THEN
               val_nelec = qtaim_wfn_nelec(wfn)
               CALL build_core_edf_primitives(n_atoms, atomic_z, zeff_arr, n_edf, edf_atom, &
                                              edf_type, edf_exp, edf_coeff, core_nelec)
               IF (n_edf > 0_C_INT32_T) THEN
                  rc = qtaim_wfn_set_edf_primitives(wfn, n_edf, edf_atom, edf_type, &
                                                    edf_exp, edf_coeff)
                  IF (rc /= QTAIM_OK) THEN
                     WRITE (iw, '(T2,A,I0)') &
                        'QTAIM| WARNING: the core <EDF> primitives were refused, status=', rc
                     CPWARN("QTAIM refused the core EDF primitives; the density lacks the core")
                  END IF
                  WRITE (iw, '(T2,A,I0,A,F10.4,A)') &
                     'QTAIM| Attached ', n_edf, &
                     ' GTH core <EDF> Gaussian primitives restoring ', core_nelec, ' core e-'
               END IF
               target_nelec = val_nelec + core_nelec

               ! unrestricted determinant: the spin-summed natural orbitals do not fix the exchange
               IF (ALLOCATED(spin_rows)) THEN
                  CALL set_spin_exchange(wfn, iw, spin_rows, n_spin, perm_rep)
               END IF

               WRITE (iw, '(T2,A,I0,A,I0,A,F12.6,A,ES12.4,A,I0)') &
                  'QTAIM| Unfolded n_prims=', n_prims, ', n_NO=', n_mo_final, &
                  ', N_elec=', target_nelec, ', ortho_err=', ortho_err, &
                  ', perm_repaired=', perm_rep

               IF (.NOT. is_periodic) THEN
                  max_cps = INT(MAX(64, 16*n_atoms), C_INT32_T)
                  ALLOCATE (cps(max_cps))
                  n_cps = qtaim_find_critical_points(ctx, wfn, max_cps, cps, nbrc, euler_char)
                  WRITE (iw, '(T2,A,I0,A,4(1X,I0),A,I0)') &
                     'QTAIM| Certified CPs found=', n_cps, ' (n,b,r,c) =', &
                     nbrc(1), nbrc(2), nbrc(3), nbrc(4), ' => Euler chi = ', euler_char
                  DO j = 1, n_cps
                     WRITE (iw, '(T2,A,I2,A,I2,A,3F11.6,A,ES13.6,A,ES13.6)') &
                        '  CP (', cps(j)%rank, ',', cps(j)%signature, ') xyz=[', &
                        cps(j)%xyz(1), cps(j)%xyz(2), cps(j)%xyz(3), &
                        '] rho=', cps(j)%rho, ' lap=', cps(j)%laplacian
                  END DO
                  DEALLOCATE (cps)
                  IF (n_cps < 0) THEN
                     WRITE (iw, '(T2,A,I0)') 'QTAIM| WARNING: critical-point search failed, status=', n_cps
                     CPWARN("QTAIM critical-point search failed")
                  ELSE IF (euler_char /= 1) THEN
                     WRITE (iw, '(T2,A)') &
                        'QTAIM| WARNING: Poincare-Hopf sum is not 1: critical points are missing'
                     CPWARN("QTAIM critical-point search is incomplete (Poincare-Hopf sum is not 1)")
                  END IF

                  IF (do_iqa) THEN
                     compute_iqa = 1_C_INT32_T
                  ELSE
                     compute_iqa = 0_C_INT32_T
                  END IF

                  ALLOCATE (atoms_res(n_atoms), report(9, n_atoms))
                  rc = qtaim_host_integrate_basins(ctx, wfn, atomic_z, atom_xyz, n_theta, n_phi, &
                                                   n_rad, compute_iqa, QTAIM_SYM_MAXIMAL, &
                                                   1_C_INT32_T, atoms_res, n_unique, C_NULL_PTR, &
                                                   summary, report, n_unconv)
                  rc_basin = rc
                  IF (rc /= QTAIM_OK .AND. rc /= QTAIM_ERR_UNSUPPORTED) THEN
                     WRITE (iw, '(T2,A,I0)') &
                        'QTAIM| WARNING: basin integration failed, no atomic results, status=', rc
                     CPWARN("QTAIM basin integration failed; no atomic results were produced")
                     DEALLOCATE (atoms_res)
                  ELSE
                     sum_n = 0.0_C_DOUBLE
                     sum_l = 0.0_C_DOUBLE
                     sum_eiqa = 0.0_C_DOUBLE
                     WRITE (iw, '(T2,A,I0,A,I0,A)') &
                        'QTAIM| Atomic Basins & 3D Punctured-Maxwell IQA (unique integrated: ', &
                        n_unique, '/', n_atoms, '):'
                     WRITE (iw, '(T2,A)') &
                        '  Atom  Sym    Z       N(Omega)       Q(Omega)        G(Ha)'// &
                        '          L(Ha)         V_IQA(Ha)      E_IQA(Ha)'
                     DO iatom = 1, n_atoms
                        sum_n = sum_n + atoms_res(iatom)%N
                        sum_l = sum_l + atoms_res(iatom)%L
                        sum_eiqa = sum_eiqa + atoms_res(iatom)%E_IQA
                        WRITE (iw, '(T2,I5,3X,A2,1X,F5.1,2F15.8,4F15.8)') &
                           iatom, atom_sym(iatom), atoms_res(iatom)%nuclear_charge, &
                           atoms_res(iatom)%N, atoms_res(iatom)%q, atoms_res(iatom)%G, &
                           atoms_res(iatom)%L, atoms_res(iatom)%V_IQA, atoms_res(iatom)%E_IQA
                     END DO
                     WRITE (iw, '(T2,A,F15.8,A,ES13.5,A,ES13.5)') &
                        'QTAIM| Sum N(Omega) = ', sum_n, &
                        ', Closure dN = ', sum_n - target_nelec, &
                        ', Sum L(Omega) = ', sum_l
                     IF (do_iqa) THEN
                        IF (n_edf == 0_C_INT32_T .AND. ASSOCIATED(energy)) THEN
                           WRITE (iw, '(T2,A,F16.8,A,F16.8,A,ES13.5)') &
                              'QTAIM| Sum E_IQA = ', sum_eiqa, &
                              ' Ha, CP2K E_tot = ', energy%total, &
                              ' Ha, dE = ', sum_eiqa - REAL(energy%total, C_DOUBLE)
                        ELSE
                           WRITE (iw, '(T2,A,F16.8,A)') &
                              'QTAIM| Sum E_IQA = ', sum_eiqa, ' Ha'
                        END IF
                     END IF
                     IF (rc_basin == QTAIM_ERR_UNSUPPORTED) THEN
                        WRITE (iw, '(T2,A)') &
                           'QTAIM| WARNING: IQA not available (status -8): the data do not determine the', &
                           'QTAIM| pair density (e.g. fractional occupations); V_IQA and E_IQA are NaN'
                        CPWARN("QTAIM IQA energies are not available: pair density undetermined")
                     END IF
                     CALL write_basin_convergence(iw, report, n_unconv)
                  END IF
                  DEALLOCATE (report)
               END IF

               ! Optional QTAIM-WFX-3.0 export + live round-trip parity verification
               IF (do_write_wfx) THEN
                  CALL f_string_to_c(wfx_filename, c_wfx_path)
                  rc = qtaim_wfn_write_wfx3(wfn, c_wfx_path)
                  IF (rc == QTAIM_OK .AND. n_edf > 0_C_INT32_T) THEN
                     CALL inject_edf_into_wfx3(wfx_filename, n_edf, edf_atom, edf_type, &
                                               edf_exp, edf_coeff)
                  END IF
                  WRITE (iw, '(T2,A,A,A,I0,A)') &
                     'QTAIM| Wrote QTAIM-WFX-3.0 file: ', TRIM(wfx_filename), ' (rc=', rc, ')'

                  IF (rc == QTAIM_OK .AND. .NOT. is_periodic .AND. ALLOCATED(atoms_res)) THEN
                     wfn_wfx = qtaim_wfn_load_file(c_wfx_path, fmt_wfx, ortho_wfx, &
                                                   perm_wfx, stat_wfx)
                     IF (C_ASSOCIATED(wfn_wfx) .AND. stat_wfx == QTAIM_OK) THEN
                        ALLOCATE (atoms_wfx(n_atoms), report_wfx(9, n_atoms))
                        rc = qtaim_host_integrate_basins(ctx, wfn_wfx, atomic_z, atom_xyz, n_theta, &
                                                         n_phi, n_rad, compute_iqa, &
                                                         QTAIM_SYM_MAXIMAL, 1_C_INT32_T, atoms_wfx, &
                                                         n_unique_wfx, C_NULL_PTR, summary_wfx, &
                                                         report_wfx, n_unconv_wfx)
                        IF (rc == QTAIM_OK .OR. rc == QTAIM_ERR_UNSUPPORTED) THEN
                           max_diff_n = 0.0_C_DOUBLE
                           max_diff_eiqa = 0.0_C_DOUBLE
                           DO iatom = 1, n_atoms
                              max_diff_n = MAX(max_diff_n, &
                                               ABS(atoms_res(iatom)%N - atoms_wfx(iatom)%N))
                              max_diff_eiqa = MAX(max_diff_eiqa, &
                                                  ABS(atoms_res(iatom)%E_IQA - atoms_wfx(iatom)%E_IQA))
                           END DO
                           IF (rc == QTAIM_OK .AND. rc_basin == QTAIM_OK) THEN
                              WRITE (iw, '(T2,A,ES12.4,A,ES12.4,A,ES12.4)') &
                                 'QTAIM| WFX-3.0 round-trip parity: ortho_wfx=', ortho_wfx, &
                                 ', max|dN|=', max_diff_n, ', max|dE_IQA|=', max_diff_eiqa
                           ELSE
                              WRITE (iw, '(T2,A,ES12.4,A,ES12.4,A,I0,A,I0)') &
                                 'QTAIM| WFX-3.0 round-trip: ortho_wfx=', ortho_wfx, ', max|dN|=', max_diff_n, &
                                 ', dE_IQA not available; status in memory=', rc_basin, ', file=', rc
                              CPWARN("QTAIM WFX re-read: IQA energies could not be compared")
                           END IF
                           IF (n_unconv_wfx > 0) THEN
                              WRITE (iw, '(T2,A,I0,A)') 'QTAIM| WARNING: ', n_unconv_wfx, &
                                 ' atomic basins of the WFX re-read did NOT converge'
                              CPWARN("QTAIM basin integration of the WFX re-read did not converge")
                           END IF
                        ELSE
                           WRITE (iw, '(T2,A,I0)') &
                              'QTAIM| WARNING: WFX re-read basin integration failed, status=', rc
                           CPWARN("QTAIM basin integration of the WFX re-read failed")
                        END IF
                        DEALLOCATE (atoms_wfx, report_wfx)
                        CALL qtaim_wfn_destroy(wfn_wfx)
                     ELSE
                        WRITE (iw, '(T2,A,I0)') &
                           'QTAIM| WARNING: the exported WFX file could not be re-read, status=', stat_wfx
                        CPWARN("QTAIM could not re-read its exported WFX file")
                        IF (C_ASSOCIATED(wfn_wfx)) CALL qtaim_wfn_destroy(wfn_wfx)
                     END IF
                  END IF
                  IF (ALLOCATED(c_wfx_path)) DEALLOCATE (c_wfx_path)
               END IF

               IF (ALLOCATED(atoms_res)) DEALLOCATE (atoms_res)
               IF (ALLOCATED(edf_atom)) DEALLOCATE (edf_atom, edf_type, edf_exp, edf_coeff)
               CALL qtaim_wfn_destroy(wfn)
            ELSE
               WRITE (iw, '(T2,A,I0)') &
                  'QTAIM| WARNING: qtaim_wfn_create_raw_prims returned status=', stat_out
            END IF

            IF (ALLOCATED(prim_ctr)) DEALLOCATE (prim_ctr, prim_typ, prim_lxyz, prim_exp)
            IF (ALLOCATED(mo_occ_final)) DEALLOCATE (mo_occ_final, mo_prim_final)
            IF (ALLOCATED(spin_rows)) DEALLOCATE (spin_rows)
         END IF

         WRITE (iw, '(T2,A)') &
            '!-----------------------------------------------------------------------------!'
         DEALLOCATE (atom_sym, atomic_z, zeff_arr, atom_xyz)
         CALL qtaim_ctx_destroy(ctx)
      END IF

      IF (ALLOCATED(raw_mos)) DEALLOCATE (raw_mos)
      CALL cp_print_key_finished_output(iw, logger, qtaim_section, "")

      CALL timestop(handle)
   END SUBROUTINE write_qtaim_analysis

! **************************************************************************************************
!> \brief Give libqtaim the exchange of an unrestricted determinant, -sum_spin |gamma_spin(r1,r2)|^2,
!>        as explicit cumulant modes in the primitive basis: one mode per pair i <= j of occupied
!>        orbitals of equal spin, M = (c_i c_j^T + c_j c_i^T)/2 (times sqrt(2) for i < j), lambda = -1.
!> \param wfn libqtaim wavefunction handle
!> \param iw output unit
!> \param spin_rows primitive coefficients of the occupied alpha, then beta, orbitals
!> \param n_spin numbers of occupied alpha and beta orbitals
!> \param perm_rep nonzero if the constructor reordered primitives, in which case nothing is set
! **************************************************************************************************
   SUBROUTINE set_spin_exchange(wfn, iw, spin_rows, n_spin, perm_rep)
      TYPE(C_PTR), INTENT(IN)                            :: wfn
      INTEGER, INTENT(IN)                                :: iw
      REAL(C_DOUBLE), DIMENSION(:, :), INTENT(IN)        :: spin_rows
      INTEGER(C_INT32_T), INTENT(IN)                     :: n_spin(2), perm_rep

      REAL(KIND=dp), PARAMETER                           :: max_doubles = 5.0E8_dp

      INTEGER                                            :: i, ifirst, ilast, ispin, j, m, mu, &
                                                            n_modes, n_prims
      INTEGER(C_INT32_T)                                 :: rc
      REAL(C_DOUBLE)                                     :: fac
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:)          :: lambdas
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:, :, :)    :: modes

      n_prims = SIZE(spin_rows, 1)
      n_modes = (n_spin(1)*(n_spin(1) + 1) + n_spin(2)*(n_spin(2) + 1))/2
      IF (perm_rep /= 0_C_INT32_T) THEN
         WRITE (iw, '(T2,A)') &
            'QTAIM| Unrestricted exchange not set: libqtaim reordered the primitives'
         RETURN
      END IF
      IF (REAL(n_modes, dp)*REAL(n_prims, dp)**2 > max_doubles) THEN
         WRITE (iw, '(T2,A,I0,A,I0,A)') 'QTAIM| Unrestricted exchange not set: ', n_modes, &
            ' modes of ', n_prims, ' x primitives exceed the 4 GB limit of this bridge'
         RETURN
      END IF

      ALLOCATE (lambdas(n_modes), modes(n_prims, n_prims, n_modes))
      m = 0
      ifirst = 1
      DO ispin = 1, 2
         ilast = ifirst + n_spin(ispin) - 1
         DO i = ifirst, ilast
            DO j = i, ilast
               m = m + 1
               lambdas(m) = -1.0_C_DOUBLE
               fac = 0.5_C_DOUBLE
               IF (i /= j) fac = 0.5_C_DOUBLE*SQRT(2.0_C_DOUBLE)
               DO mu = 1, n_prims
                  modes(:, mu, m) = fac*(spin_rows(:, i)*spin_rows(mu, j) + &
                                         spin_rows(:, j)*spin_rows(mu, i))
               END DO
            END DO
         END DO
         ifirst = ilast + 1
      END DO

      rc = qtaim_wfn_set_cumulant_modes(wfn, INT(n_modes, C_INT32_T), lambdas, modes)
      IF (rc == QTAIM_OK) THEN
         WRITE (iw, '(T2,A,I0,A,I0,A)') 'QTAIM| Unrestricted determinant exchange set from ', &
            n_spin(1), ' alpha and ', n_spin(2), ' beta orbitals'
      ELSE
         WRITE (iw, '(T2,A,I0)') 'QTAIM| WARNING: unrestricted exchange was refused, status=', rc
         CPWARN("QTAIM refused the unrestricted exchange; IQA is not available")
      END IF
      DEALLOCATE (lambdas, modes)
   END SUBROUTINE set_spin_exchange

! **************************************************************************************************
!> \brief Print the achieved errors and convergence flag of every atomic basin and warn if any basin
!>        missed the tolerances of the adaptive rule.
!> \param iw output unit
!> \param report per-atom report of qtaim_integrate_atom_adaptive_flat
!> \param n_unconv number of atoms whose angular estimates missed the tolerances
! **************************************************************************************************
   SUBROUTINE write_basin_convergence(iw, report, n_unconv)
      INTEGER, INTENT(IN)                                :: iw
      REAL(C_DOUBLE), DIMENSION(:, :), INTENT(IN)        :: report
      INTEGER(C_INT32_T), INTENT(IN)                     :: n_unconv

      INTEGER                                            :: iatom, n_panels

      WRITE (iw, '(T2,A)') &
         'QTAIM| Basin convergence (tol_N = 5.0E-05 e, tol_E = 3.0E-04 Ha, max. 400000 rays/atom):'
      WRITE (iw, '(T2,A)') &
         '  Atom Conv   AngErr N   AngErr E   RadErr N   RadErr L   RadErr E  BadPanels      Rays'
      DO iatom = 1, SIZE(report, 2)
         WRITE (iw, '(T2,I6,4X,A1,5ES11.2,I11,I10)') iatom, MERGE("T", "F", report(9, iatom) > 0.5), &
            report(4, iatom), report(5, iatom), report(1, iatom), report(2, iatom), &
            report(3, iatom), NINT(report(8, iatom)), NINT(report(6, iatom))
      END DO
      n_panels = NINT(SUM(report(8, :)))
      IF (n_panels > 0) THEN
         WRITE (iw, '(T2,A,I0,A)') 'QTAIM| NOTE: ', n_panels, &
            ' radial panels (or rays with over 16 segments) were accepted unconverged'
      END IF
      IF (n_unconv > 0) THEN
         WRITE (iw, '(T2,A,I0,A,I0,A)') 'QTAIM| WARNING: ', n_unconv, ' of ', SIZE(report, 2), &
            ' atomic basins did NOT converge; their values and the sums are outside tolerance'
         CPWARN("QTAIM atomic basin integration did not converge")
      ELSE
         WRITE (iw, '(T2,A)') 'QTAIM| All atomic basins met the angular tolerances'
      END IF
   END SUBROUTINE write_basin_convergence

! **************************************************************************************************
!> \brief Unfold CP2K spherical (or Cartesian) MO coefficients into raw unnormalized Keith
!>        Cartesian primitives (x-X)^lx (y-Y)^ly (z-Z)^lz exp(-zet*|r-R|^2). For UKS (2 spins),
!>        verifies raw alpha and beta channel orthonormality independently and constructs exact
!>        orthonormal spin-summed Natural Orbitals preserving P_tot = P_alpha + P_beta.
! **************************************************************************************************
   SUBROUTINE build_cp2k_raw_primitives(n_atoms, particle_set, qs_kind_set, mos, raw_mos, &
                                        atomic_z, atom_xyz, is_periodic, n_prims, prim_ctr, &
                                        prim_typ, prim_lxyz, use_explicit_lxyz, prim_exp, &
                                        n_mo_final, mo_occ_final, mo_prim_final, &
                                        ortho_a, ortho_b, stat_a, stat_b, spin_rows, n_spin)
      INTEGER, INTENT(IN)                                :: n_atoms
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: raw_mos
      REAL(C_DOUBLE), DIMENSION(:), INTENT(IN)           :: atomic_z
      REAL(C_DOUBLE), DIMENSION(:, :), INTENT(IN)        :: atom_xyz
      LOGICAL, INTENT(IN)                                :: is_periodic
      INTEGER(C_INT32_T), INTENT(OUT)                    :: n_prims
      INTEGER(C_INT32_T), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: prim_ctr, prim_typ
      INTEGER(C_INT32_T), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: prim_lxyz
      LOGICAL, INTENT(OUT)                               :: use_explicit_lxyz
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: prim_exp
      INTEGER(C_INT32_T), INTENT(OUT)                    :: n_mo_final
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: mo_occ_final
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: mo_prim_final
      REAL(C_DOUBLE), INTENT(OUT)                        :: ortho_a, ortho_b
      INTEGER(C_INT32_T), INTENT(OUT)                    :: stat_a, stat_b
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: spin_rows
      INTEGER(C_INT32_T), INTENT(OUT)                    :: n_spin(2)

      INTEGER :: i, iatom, icgf, ico, ikind, imo, info, ip, ipgf, irow, iset, isgf, ishell, &
         ispin, j, k, lshell, lwork, m_tot, max_l, n_occ_a, n_occ_b, n_pos, ncgf, nmo_s, &
         nrow_in, nset, nsgf, ptype_i
      INTEGER, DIMENSION(:), POINTER                     :: lx, ly, lz, npgf, nshell
      INTEGER, DIMENSION(:, :), POINTER                  :: first_cgf, l, last_cgf
      INTEGER(C_INT32_T)                                 :: perm_tmp, rc_s
      REAL(C_DOUBLE)                                     :: ortho_seed
      REAL(KIND=dp)                                      :: g_max, norm_fac, occ_val, s_inv_sqrt, &
                                                            s_sqrt, tol_g
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: d_occ, g_evals, m_evals, work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: cmatrix, g_mat, m_mat, q_pos, s_prim, &
                                                            s_v, smatrix, tmp_qd, v_prim, w_prim
      REAL(KIND=dp), DIMENSION(:), POINTER               :: norm_cgf
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: zet
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: gcc
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set
      TYPE(C_PTR)                                        :: wfn_a, wfn_b, wfn_seed

      ortho_a = 0.0_C_DOUBLE
      ortho_b = 0.0_C_DOUBLE
      stat_a = QTAIM_OK
      stat_b = QTAIM_OK
      n_spin = 0_C_INT32_T
      use_explicit_lxyz = .FALSE.

      CALL get_qs_kind_set(qs_kind_set, ncgf=ncgf, nsgf=nsgf)

      ! 1. Count total Cartesian primitives across all atoms, sets, shells
      ip = 0
      max_l = 0
      DO iatom = 1, n_atoms
         NULLIFY (orb_basis_set)
         CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
         IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
         CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                nset=nset, npgf=npgf, nshell=nshell, l=l, &
                                first_cgf=first_cgf, last_cgf=last_cgf)
         DO iset = 1, nset
            DO ishell = 1, nshell(iset)
               lshell = l(ishell, iset)
               max_l = MAX(max_l, lshell)
               DO ico = first_cgf(ishell, iset), last_cgf(ishell, iset)
                  ip = ip + npgf(iset)
               END DO
            END DO
         END DO
      END DO

      n_prims = INT(ip, C_INT32_T)
      IF (max_l > 6) use_explicit_lxyz = .TRUE.
      ALLOCATE (prim_ctr(n_prims), prim_typ(n_prims), prim_lxyz(3, n_prims), prim_exp(n_prims))

      ! 2. Populate primitive centers (0-based), Keith types (1..84), (lx,ly,lz), and exponents
      ip = 0
      DO iatom = 1, n_atoms
         NULLIFY (orb_basis_set)
         CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
         IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
         CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                nset=nset, npgf=npgf, nshell=nshell, l=l, &
                                lx=lx, ly=ly, lz=lz, zet=zet, &
                                first_cgf=first_cgf, last_cgf=last_cgf)
         DO iset = 1, nset
            DO ishell = 1, nshell(iset)
               DO ico = first_cgf(ishell, iset), last_cgf(ishell, iset)
                  ptype_i = INT(qtaim_lxyz_to_keith_type(INT(lx(ico), C_INT32_T), &
                                                         INT(ly(ico), C_INT32_T), &
                                                         INT(lz(ico), C_INT32_T)))
                  IF (ptype_i <= 0) ptype_i = 1
                  DO ipgf = 1, npgf(iset)
                     ip = ip + 1
                     prim_ctr(ip) = INT(iatom - 1, C_INT32_T)
                     prim_typ(ip) = INT(ptype_i, C_INT32_T)
                     prim_lxyz(1, ip) = INT(lx(ico), C_INT32_T)
                     prim_lxyz(2, ip) = INT(ly(ico), C_INT32_T)
                     prim_lxyz(3, ip) = INT(lz(ico), C_INT32_T)
                     prim_exp(ip) = REAL(zet(ipgf, iset), C_DOUBLE)
                  END DO
               END DO
            END DO
         END DO
      END DO

      ! 3. Count occupied orbitals per spin channel
      n_occ_a = 0
      n_occ_b = 0
      DO imo = 1, mos(1)%nmo
         IF (mos(1)%occupation_numbers(imo) > 1.0E-12_dp) n_occ_a = n_occ_a + 1
      END DO
      IF (SIZE(mos) >= 2) THEN
         DO imo = 1, mos(2)%nmo
            IF (mos(2)%occupation_numbers(imo) > 1.0E-12_dp) n_occ_b = n_occ_b + 1
         END DO
      END IF
      m_tot = MAX(1, n_occ_a + n_occ_b)
      ALLOCATE (v_prim(n_prims, m_tot), d_occ(m_tot))
      v_prim = 0.0_dp
      d_occ = 0.0_dp

      ! 4. Transform spherical MOs -> Cartesian MOs -> unnormalized primitive coefficients
      nrow_in = SIZE(raw_mos, 1)
      k = 0
      DO ispin = 1, SIZE(mos)
         nmo_s = mos(ispin)%nmo
         IF (nmo_s <= 0) CYCLE
         ALLOCATE (smatrix(nrow_in, nmo_s), cmatrix(ncgf, nmo_s))
         smatrix(:, :) = raw_mos(1:nrow_in, 1:nmo_s, ispin)
         cmatrix = 0.0_dp

         IF (nrow_in == nsgf) THEN
            icgf = 1
            isgf = 1
            DO iatom = 1, n_atoms
               NULLIFY (orb_basis_set)
               CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
               CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
               IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
               CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                      nset=nset, nshell=nshell, l=l)
               DO iset = 1, nset
                  DO ishell = 1, nshell(iset)
                     lshell = l(ishell, iset)
                     CALL dgemm("T", "N", nco(lshell), nmo_s, nso(lshell), 1.0_dp, &
                                orbtramat(lshell)%c2s, nso(lshell), &
                                smatrix(isgf, 1), nsgf, 0.0_dp, &
                                cmatrix(icgf, 1), ncgf)
                     icgf = icgf + nco(lshell)
                     isgf = isgf + nso(lshell)
                  END DO
               END DO
            END DO
         ELSE IF (nrow_in == ncgf) THEN
            cmatrix(:, :) = smatrix(:, :)
         ELSE
            CPABORT("QTAIM: Unexpected MO coefficient row dimension")
         END IF

         DO imo = 1, nmo_s
            occ_val = mos(ispin)%occupation_numbers(imo)
            IF (occ_val <= 1.0E-12_dp .AND. (n_occ_a + n_occ_b) > 0) CYCLE
            IF (k >= m_tot) EXIT
            k = k + 1
            d_occ(k) = occ_val
            irow = 1
            ip = 0
            DO iatom = 1, n_atoms
               NULLIFY (orb_basis_set)
               CALL get_atomic_kind(particle_set(iatom)%atomic_kind, kind_number=ikind)
               CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_set)
               IF (.NOT. ASSOCIATED(orb_basis_set)) CYCLE
               CALL get_gto_basis_set(gto_basis_set=orb_basis_set, &
                                      nset=nset, npgf=npgf, nshell=nshell, &
                                      gcc=gcc, norm_cgf=norm_cgf, &
                                      first_cgf=first_cgf, last_cgf=last_cgf)
               DO iset = 1, nset
                  DO ishell = 1, nshell(iset)
                     DO ico = first_cgf(ishell, iset), last_cgf(ishell, iset)
                        norm_fac = cmatrix(irow, imo)*norm_cgf(ico)
                        DO ipgf = 1, npgf(iset)
                           ip = ip + 1
                           v_prim(ip, k) = norm_fac*gcc(ipgf, ishell, iset)
                        END DO
                        irow = irow + 1
                     END DO
                  END DO
               END DO
            END DO
         END DO

         DEALLOCATE (smatrix, cmatrix)
      END DO

      ! keep the alpha and beta rows of an unrestricted determinant (every occupation 0 or 1)
      IF (SIZE(mos) == 2 .AND. .NOT. is_periodic .AND. k > 0) THEN
         IF (ALL(ABS(d_occ(1:k) - 1.0_dp) < 1.0E-6_dp)) THEN
            ALLOCATE (spin_rows(n_prims, k))
            spin_rows(:, :) = REAL(v_prim(:, 1:k), C_DOUBLE)
            n_spin(1) = INT(MIN(n_occ_a, k), C_INT32_T)
            n_spin(2) = INT(k, C_INT32_T) - n_spin(1)
         END IF
      END IF

      ! 5. RKS (single spin channel): pass raw unfolded MOs directly without modification
      IF (SIZE(mos) == 1 .OR. n_occ_b == 0) THEN
         n_mo_final = INT(k, C_INT32_T)
         ALLOCATE (mo_occ_final(n_mo_final), mo_prim_final(n_prims, n_mo_final))
         mo_occ_final(1:n_mo_final) = REAL(d_occ(1:n_mo_final), C_DOUBLE)
         mo_prim_final(:, 1:n_mo_final) = REAL(v_prim(:, 1:n_mo_final), C_DOUBLE)
         DEALLOCATE (v_prim, d_occ)
         RETURN
      END IF

      ! 6. UKS (alpha + beta spin channels):
      !    (a) Verify raw alpha and raw beta channel orthonormality independently (unforced honesty)
      IF (.NOT. is_periodic .AND. n_occ_a > 0) THEN
         wfn_a = qtaim_wfn_create_raw_prims(INT(n_atoms, C_INT32_T), atomic_z, atom_xyz, &
                                            n_prims, prim_ctr, prim_typ, C_NULL_PTR, prim_exp, &
                                            INT(n_occ_a, C_INT32_T), d_occ(1:n_occ_a), &
                                            v_prim(:, 1:n_occ_a), C_NULL_PTR, 1_C_INT32_T, &
                                            ortho_a, perm_tmp, stat_a)
         IF (C_ASSOCIATED(wfn_a)) CALL qtaim_wfn_destroy(wfn_a)
      END IF
      IF (.NOT. is_periodic .AND. n_occ_b > 0) THEN
         wfn_b = qtaim_wfn_create_raw_prims(INT(n_atoms, C_INT32_T), atomic_z, atom_xyz, &
                                            n_prims, prim_ctr, prim_typ, C_NULL_PTR, prim_exp, &
                                            INT(n_occ_b, C_INT32_T), &
                                            d_occ(n_occ_a + 1:n_occ_a + n_occ_b), &
                                            v_prim(:, n_occ_a + 1:n_occ_a + n_occ_b), &
                                            C_NULL_PTR, 1_C_INT32_T, ortho_b, perm_tmp, stat_b)
         IF (C_ASSOCIATED(wfn_b)) CALL qtaim_wfn_destroy(wfn_b)
      END IF

      !    (b) Diagonalize spin-summed 1-RDM P_tot = V * diag(d_occ) * V^T into exact
      !        S_prim-orthonormal Natural Orbitals via analytical S_prim from qtaim_md_int1e
      IF (is_periodic) THEN
         n_mo_final = INT(k, C_INT32_T)
         ALLOCATE (mo_occ_final(n_mo_final), mo_prim_final(n_prims, n_mo_final))
         mo_occ_final(1:n_mo_final) = REAL(d_occ(1:n_mo_final), C_DOUBLE)
         mo_prim_final(:, 1:n_mo_final) = REAL(v_prim(:, 1:n_mo_final), C_DOUBLE)
         DEALLOCATE (v_prim, d_occ)
         RETURN
      END IF

      ALLOCATE (s_prim(n_prims, n_prims))
      s_prim = 0.0_dp
      wfn_seed = qtaim_wfn_create_raw_prims(INT(n_atoms, C_INT32_T), atomic_z, atom_xyz, &
                                            n_prims, prim_ctr, prim_typ, C_NULL_PTR, prim_exp, &
                                            1_C_INT32_T, d_occ(1:1), v_prim(:, 1:1), &
                                            C_NULL_PTR, 0_C_INT32_T, ortho_seed, perm_tmp, rc_s)
      IF (C_ASSOCIATED(wfn_seed)) THEN
         rc_s = qtaim_md_int1e(wfn_seed, s_prim, C_NULL_PTR, C_NULL_PTR)
         CALL qtaim_wfn_destroy(wfn_seed)
      END IF

      m_tot = k
      ALLOCATE (s_v(n_prims, m_tot), g_mat(m_tot, m_tot), g_evals(m_tot))
      CALL dgemm("N", "N", INT(n_prims), m_tot, INT(n_prims), 1.0_dp, &
                 s_prim, INT(n_prims), v_prim, INT(n_prims), 0.0_dp, s_v, INT(n_prims))
      CALL dgemm("T", "N", m_tot, m_tot, INT(n_prims), 1.0_dp, &
                 v_prim, INT(n_prims), s_v, INT(n_prims), 0.0_dp, g_mat, m_tot)

      lwork = MAX(1, 8*m_tot)
      ALLOCATE (work(lwork))
      CALL dsyev("V", "U", m_tot, g_mat, m_tot, g_evals, work, lwork, info)
      DEALLOCATE (work)

      g_max = MAXVAL(ABS(g_evals))
      tol_g = 1.0E-11_dp*MAX(g_max, 1.0E-30_dp)
      n_pos = 0
      DO i = 1, m_tot
         IF (g_evals(i) > tol_g) n_pos = n_pos + 1
      END DO
      n_pos = MAX(1, n_pos)

      ALLOCATE (q_pos(m_tot, n_pos), w_prim(n_prims, n_pos), tmp_qd(m_tot, n_pos), &
                m_mat(n_pos, n_pos), m_evals(n_pos))
      j = 0
      DO i = 1, m_tot
         IF (g_evals(i) > tol_g) THEN
            j = j + 1
            s_inv_sqrt = 1.0_dp/SQRT(g_evals(i))
            s_sqrt = SQRT(g_evals(i))
            q_pos(:, j) = g_mat(:, i)*s_inv_sqrt
            tmp_qd(:, j) = g_mat(:, i)*s_sqrt
         END IF
      END DO
      CALL dgemm("N", "N", INT(n_prims), n_pos, m_tot, 1.0_dp, &
                 v_prim, INT(n_prims), q_pos, m_tot, 0.0_dp, w_prim, INT(n_prims))

      ! M = Sigma_+^{1/2} * Q_+^T * diag(d_occ) * Q_+ * Sigma_+^{1/2}
      DO j = 1, n_pos
         DO i = 1, n_pos
            m_mat(i, j) = SUM(tmp_qd(1:m_tot, i)*d_occ(1:m_tot)*tmp_qd(1:m_tot, j))
         END DO
      END DO

      lwork = MAX(1, 8*n_pos)
      ALLOCATE (work(lwork))
      CALL dsyev("V", "U", n_pos, m_mat, n_pos, m_evals, work, lwork, info)
      DEALLOCATE (work)

      ! Order natural orbitals in descending occupation and drop numerical zeros
      n_mo_final = 0_C_INT32_T
      DO i = n_pos, 1, -1
         IF (m_evals(i) > 1.0E-12_dp) n_mo_final = n_mo_final + 1_C_INT32_T
      END DO
      n_mo_final = MAX(1_C_INT32_T, n_mo_final)
      ALLOCATE (mo_occ_final(n_mo_final), mo_prim_final(n_prims, n_mo_final))

      j = 0
      DO i = n_pos, 1, -1
         IF (m_evals(i) > 1.0E-12_dp .OR. j == 0) THEN
            IF (j >= INT(n_mo_final)) EXIT
            j = j + 1
            mo_occ_final(j) = REAL(m_evals(i), C_DOUBLE)
            CALL dgemm("N", "N", INT(n_prims), 1, n_pos, 1.0_dp, &
                       w_prim, INT(n_prims), m_mat(1, i), n_pos, 0.0_dp, &
                       mo_prim_final(1, j), INT(n_prims))
         END IF
      END DO

      DEALLOCATE (s_prim, s_v, g_mat, g_evals, q_pos, w_prim, tmp_qd, m_mat, m_evals)
      DEALLOCATE (v_prim, d_occ)
   END SUBROUTINE build_cp2k_raw_primitives

! **************************************************************************************************
!> \brief Construct tight s-type <EDF> core electron density primitives whenever Z > zeff
!>        (e.g. GTH pseudopotentials in GPW), restoring Z - zeff core electrons per atom with
!>        exact analytical integral int rho_EDF(r) d^3r = sum(Z - zeff).
! **************************************************************************************************
   SUBROUTINE build_core_edf_primitives(n_atoms, atomic_z, zeff_arr, n_edf, edf_atom, edf_type, &
                                        edf_exp, edf_coeff, core_nelec)
      INTEGER, INTENT(IN)                                :: n_atoms
      REAL(C_DOUBLE), DIMENSION(:), INTENT(IN)           :: atomic_z, zeff_arr
      INTEGER(C_INT32_T), INTENT(OUT)                    :: n_edf
      INTEGER(C_INT32_T), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: edf_atom, edf_type
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: edf_exp, edf_coeff
      REAL(C_DOUBLE), INTENT(OUT)                        :: core_nelec

      INTEGER                                            :: iatom, k, n_core, n_k, n_rem
      REAL(KIND=dp)                                      :: alpha_k1, alpha_k2, alpha_l, z_val

      n_edf = 0_C_INT32_T
      core_nelec = 0.0_C_DOUBLE
      DO iatom = 1, n_atoms
         n_core = NINT(atomic_z(iatom) - zeff_arr(iatom))
         IF (n_core > 0) THEN
            n_edf = n_edf + 2_C_INT32_T
            IF (n_core > 2) n_edf = n_edf + 1_C_INT32_T
            core_nelec = core_nelec + REAL(n_core, C_DOUBLE)
         END IF
      END DO

      IF (n_edf <= 0_C_INT32_T) RETURN

      ALLOCATE (edf_atom(n_edf), edf_type(n_edf), edf_exp(n_edf), edf_coeff(n_edf))
      k = 0
      DO iatom = 1, n_atoms
         n_core = NINT(atomic_z(iatom) - zeff_arr(iatom))
         IF (n_core <= 0) CYCLE
         z_val = REAL(atomic_z(iatom), KIND=dp)
         n_k = MIN(2, n_core)
         alpha_k1 = MIN(65.0_dp, MAX(12.0_dp, 1.20_dp*(z_val - 0.30_dp)**2))
         alpha_k2 = MIN(24.0_dp, MAX(2.85_dp, 0.16_dp*(z_val - 0.30_dp)**2))
         k = k + 1
         edf_atom(k) = INT(iatom - 1, C_INT32_T)
         edf_type(k) = 1_C_INT32_T
         edf_exp(k) = REAL(alpha_k1, C_DOUBLE)
         edf_coeff(k) = REAL(0.25_dp*REAL(n_k, dp)*(alpha_k1/pi)**1.5_dp, C_DOUBLE)
         k = k + 1
         edf_atom(k) = INT(iatom - 1, C_INT32_T)
         edf_type(k) = 1_C_INT32_T
         edf_exp(k) = REAL(alpha_k2, C_DOUBLE)
         edf_coeff(k) = REAL(0.75_dp*REAL(n_k, dp)*(alpha_k2/pi)**1.5_dp, C_DOUBLE)

         n_rem = n_core - n_k
         IF (n_rem > 0) THEN
            alpha_l = MIN(20.0_dp, MAX(3.5_dp, 0.18_dp*(MAX(z_val - 4.15_dp, 2.0_dp))**2))
            k = k + 1
            edf_atom(k) = INT(iatom - 1, C_INT32_T)
            edf_type(k) = 1_C_INT32_T
            edf_exp(k) = REAL(alpha_l, C_DOUBLE)
            edf_coeff(k) = REAL(REAL(n_rem, dp)*(alpha_l/pi)**1.5_dp, C_DOUBLE)
         END IF
      END DO
   END SUBROUTINE build_core_edf_primitives

! **************************************************************************************************
!> \brief Insert AIMAll / QTAIM-WFX-3.0 <EDF Primitive Centers/Types/Exponents/Coefficients> blocks
!>        immediately before <End of WFX File> so exported pseudopotential .wfx files reload with
!>        100% core-restoration bit-parity.
! **************************************************************************************************
   SUBROUTINE inject_edf_into_wfx3(wfx_filename, n_edf, edf_atom, edf_type, edf_exp, edf_coeff)
      CHARACTER(LEN=*), INTENT(IN)                       :: wfx_filename
      INTEGER(C_INT32_T), INTENT(IN)                     :: n_edf
      INTEGER(C_INT32_T), DIMENSION(:), INTENT(IN)       :: edf_atom, edf_type
      REAL(C_DOUBLE), DIMENSION(:), INTENT(IN)           :: edf_exp, edf_coeff

      CHARACTER(LEN=512), ALLOCATABLE, DIMENSION(:)      :: lines
      CHARACTER(LEN=512)                                 :: buf_line
      INTEGER                                            :: i, ios, iunit, n_lines, cap

      cap = 1024
      ALLOCATE (lines(cap))
      n_lines = 0

      CALL open_file(TRIM(wfx_filename), file_status="OLD", file_action="READ", unit_number=iunit)
      DO
         READ (iunit, '(A)', IOSTAT=ios) buf_line
         IF (ios /= 0) EXIT
         IF (INDEX(buf_line, "<End of WFX File>") > 0) EXIT
         IF (n_lines >= cap) THEN
            BLOCK
               CHARACTER(LEN=512), ALLOCATABLE, DIMENSION(:) :: tmp
               ALLOCATE (tmp(2*cap))
               tmp(1:n_lines) = lines(1:n_lines)
               CALL MOVE_ALLOC(tmp, lines)
               cap = 2*cap
            END BLOCK
         END IF
         n_lines = n_lines + 1
         lines(n_lines) = buf_line
      END DO
      CALL close_file(unit_number=iunit)

      CALL open_file(TRIM(wfx_filename), file_status="REPLACE", file_action="WRITE", &
                     unit_number=iunit)
      DO i = 1, n_lines
         WRITE (iunit, '(A)') TRIM(lines(i))
      END DO
      WRITE (iunit, '(A)') "<EDF Primitive Centers>"
      DO i = 1, INT(n_edf)
         WRITE (iunit, '(1X,I0)') edf_atom(i) + 1_C_INT32_T
      END DO
      WRITE (iunit, '(A)') "</EDF Primitive Centers>"
      WRITE (iunit, '(A)') "<EDF Primitive Types>"
      DO i = 1, INT(n_edf)
         WRITE (iunit, '(1X,I0)') edf_type(i)
      END DO
      WRITE (iunit, '(A)') "</EDF Primitive Types>"
      WRITE (iunit, '(A)') "<EDF Primitive Exponents>"
      DO i = 1, INT(n_edf)
         WRITE (iunit, '(1X,ES23.15E3)') edf_exp(i)
      END DO
      WRITE (iunit, '(A)') "</EDF Primitive Exponents>"
      WRITE (iunit, '(A)') "<EDF Primitive Coefficients>"
      DO i = 1, INT(n_edf)
         WRITE (iunit, '(1X,ES23.15E3)') edf_coeff(i)
      END DO
      WRITE (iunit, '(A)') "</EDF Primitive Coefficients>"
      WRITE (iunit, '(A)') "<End of WFX File>"
      CALL close_file(unit_number=iunit)

      DEALLOCATE (lines)
   END SUBROUTINE inject_edf_into_wfx3

! **************************************************************************************************
!> \brief Convert trimmed Fortran string to NUL-terminated C_CHAR array.
! **************************************************************************************************
   SUBROUTINE f_string_to_c(f_str, c_str)
      CHARACTER(LEN=*), INTENT(IN)                       :: f_str
      CHARACTER(KIND=C_CHAR), ALLOCATABLE, &
         DIMENSION(:), INTENT(OUT)                       :: c_str

      INTEGER                                            :: i, n

      n = LEN_TRIM(f_str)
      ALLOCATE (c_str(n + 1))
      DO i = 1, n
         c_str(i) = f_str(i:i)
      END DO
      c_str(n + 1) = C_NULL_CHAR
   END SUBROUTINE f_string_to_c

END MODULE qtaim_cp2k_bridge
