#!/usr/bin/env bash
# Run the FloodA5 CI test set headlessly. Usage (from repo root):
#   bash ci/run_tests.sh [julia-project-dir]      # default: ci
# Runs every test file even if one fails, then reports and exits non-zero
# if any failed.
set -u
PROJECT="${1:-ci}"
export FLOODA5_NO_VIS=1
export JULIA_NUM_THREADS="${JULIA_NUM_THREADS:-2}"

TESTS=(
  test/test_version.jl
  test/test_wp0_regressions.jl
  test/test_pya5_compat.jl
  test/test_a5grid.jl
  test/test_mesh_families.jl
  test/test_cartesian_nodata.jl
  test/test_sridharan2021.jl
  test/test_scale_invariance.jl
  test/test_dt_floor.jl
  test/test_dt_source.jl
  test/test_source_order.jl
  test/test_dggs_meshes.jl
  test/test_dem_registration.jl
  test/test_raster_cells.jl
  test/test_crs_ops.jl
  test/test_crs_eval.jl
  test/test_sgs_general.jl
  test/test_sgs_pixels.jl
  test/test_sgs_momentum.jl
  test/test_default_scheme.jl
  test/test_qcentre.jl
  test/test_wp4_equivalence.jl
  test/test_diamond_vertex_order.jl
  test/test_wp4_stage2.jl
  test/test_limiter_stats.jl
  test/test_eta_filter.jl
  test/test_info_steps.jl
  test/test_start_time.jl
  test/test_source_footprint.jl
  test/test_momentum_damping.jl
  test/test_swe_reference.jl
  test/test_backend.jl
  test/test_precision.jl
  test/test_checkpoint.jl
  test/test_checkpoint_file.jl
  test/test_checkpoint_cli.jl
  test/test_restart.jl
  test/test_wp1_vector_friction.jl
  test/test_wp2_momentum_limiters.jl
  test/test_edge_geometry.jl
  test/test_vertex_match.jl
  test/test_noc_correction.jl
  test/test_sgs_unit.jl
  test/test_sgs_edge_ra_tables.jl
  test/test_sgs_connectivity.jl
  test/test_sgs_path_level.jl
  test/test_inflow_point.jl
  test/test_bdy_load.jl
  test/test_bci_edges.jl
  test/test_rainfall_dynamic.jl
  test/test_rain_inert.jl
  test/test_mirror_symmetry.jl
  test/test_cell_momentum.jl
  test/test_gradient_direction.jl
  test/test_face_gradient_families.jl
  test/test_frozen_isotropy_families.jl
  test/test_conservation_families.jl
  test/test_reduction_bates.jl
  test/test_planar_front.jl
  test/test_mesh_families_n3.jl
  test/test_open_boundary.jl
  test/test_audit_ef.jl
  test/test_startup_equivalence.jl
  test/test_prepare_mesh.jl
  test/test_prepared_file.jl
  test/test_warm_mesh.jl
  test/test_mesh_io.jl
  test/test_output_format.jl
  test/test_inputs_output.jl
  test/test_start_depth.jl
  test/test_friction.jl
  test/test_analysis.jl
  test/test_replay.jl
  test/test_vis_server.jl
  test/test_vis_buildings.jl
  test/test_vis_osm.jl
  test/test_vis_live_pacing.jl
  test/test_keys.jl
  test/test_vis_live.jl
  test/test_vis_local.jl
  test/test_run_statistics.jl
  test/test_plots.jl
  test/test_cases.jl
  test/test_notebooks.jl
)

# test_*.jl files that are not run here, and why: they analyse the outputs of
# runs made by hand, or need data or packages that CI does not have. Every
# other test/test_*.jl (and test/<dir>/test_*.jl outside test/analysis/, which
# test/test_analysis.jl runs) must be in TESTS: checked below.
NOT_IN_CI=(
  test/test_analytical_gradient_threeway.jl   # diagnostic on a generated A5 mesh (test/square/*.parquet, git-ignored)
  test/test_flat_rainpoint.jl                 # a manual --gen / run / --analyse workflow
  test/test_octagonal_anisotropy.jl           # CLI over a run's HDF5 output
  test/test_planar_slope.jl                   # CLI over two runs' outputs (metrics tested in test/analysis/test_shape.jl)
  test/test_planar_symmetry.jl                # CLI over two runs' outputs (likewise)
  test/test_point_spread.jl                   # CLI over two runs' outputs (likewise)
  test/test_plots_render.jl                   # needs CairoMakie (full project); test/test_plots.jl is its CI part
  test/synthetic_dem/test_sgs_synthetic.jl    # needs a generated DEM and meshes (git-ignored)
)

failed=()

# Test layout: a new test file must be added to TESTS (or, with a reason, to NOT_IN_CI)
listed=" ${TESTS[*]} ${NOT_IN_CI[*]} "
for f in test/test_*.jl test/*/test_*.jl; do
  [ -e "$f" ] || continue
  case "$f" in test/analysis/*) continue ;; esac
  case "$listed" in
    *" $f "*) ;;
    *) echo "::error file=$f::not in ci/run_tests.sh (add it to TESTS, or to NOT_IN_CI with the reason)"
       failed+=("$f (not listed in ci/run_tests.sh)") ;;
  esac
done
for t in "${TESTS[@]}"; do
  echo "::group::$t"
  start=$(date +%s)
  if julia --project="$PROJECT" --color=yes "$t"; then
    echo "PASS  $t  ($(( $(date +%s) - start ))s)"
  else
    echo "::error file=$t::FAILED"
    failed+=("$t")
  fi
  echo "::endgroup::"
done

# The web viewer's JavaScript (protocol, geometry, colour maps): Node's own
# test runner, no npm packages. Skipped where Node is not installed.
total=${#TESTS[@]}
if command -v node >/dev/null 2>&1; then
  total=$((total + 1))
  echo "::group::visualisation/viewer-common (node --test)"
  if (cd visualisation/viewer-common && node --test test/*.test.js); then   # file list: Node 20 takes no directory
    echo "PASS  visualisation/viewer-common/test"
  else
    echo "::error file=visualisation/viewer-common/test::FAILED"
    failed+=("visualisation/viewer-common/test (node)")
  fi
  echo "::endgroup::"
else
  echo "SKIP  visualisation/viewer-common/test (node not found)"
fi

echo
if [ ${#failed[@]} -eq 0 ]; then
  echo "All $total test files passed."
else
  echo "${#failed[@]} of $total test files FAILED:"
  printf '  %s\n' "${failed[@]}"
  exit 1
fi
