//! The published numbers: `AGENTS.md` ("Correctness gate"), `docs/agents/records` and the 2020
//! reports. They belong to datasets which are not in git, so these checks run only where
//! `data/` has them; every other test makes its data in code.
//!
//! A check without its data is skipped, which cargo counts as passed. What is skipped is
//! printed, with a count, and `VFM_REQUIRE_DATA=1 cargo test --release` makes it an error.

#[path = "../common/mod.rs"]
mod common;

mod command_line;
mod displacement;
mod hill;
mod identification;
mod stress;

/// A test for every line, which runs the function of that name if the data are there.
macro_rules! checks {
    ($($module:ident :: $name:ident needs $($data:literal),+;)+) => {
        const CHECKS: &[(&str, &[&str])] = &[$((stringify!($name), &[$($data),+])),+];
        $(
            #[test]
            fn $name() {
                if common::data::available(stringify!($name), &[$($data),+]) {
                    $module::$name();
                }
            }
        )+
    };
}

checks! {
    stress::fe_stress_of_exact_linear needs "exact_linear";
    stress::scalar_reference_on_exact_linear needs "exact_linear";
    stress::scalar_reference_on_full_data needs "full_data";
    stress::yld2000_against_the_scalar_reference_on_full_data needs "full_data";
    stress::hencky_strain_agrees_with_the_stored_one needs "full_data";
    identification::exact_linear_gives_the_true_parameters needs "exact_linear";
    identification::full_data_with_small_strain needs "full_data";
    identification::full_data_with_the_scalar_optimiser needs "full_data";
    identification::full_data_with_large_deformation needs "full_data";
    identification::force_ratio_at_the_true_parameters needs "full_data";
    identification::sensitivity_fields_match_the_python_version needs "full_data";
    identification::exact_linear_with_sensitivity_fields needs "exact_linear";
    identification::full_data_with_sensitivity_fields needs "full_data";
    identification::holding_the_stress_reduces_the_bias_from_noise needs "exact_linear";
    identification::calculix_data_give_the_flow_curve_which_made_them needs "fe_ludwik_exact";
    identification::displacements_of_clean_images needs "image_clean";
    identification::displacements_of_noisy_images needs "image_noise1pc";
    identification::formulation_and_page_of_the_datasets needs "exact_linear", "full_data";
    identification::local_fits_of_clean_images needs "image_clean";
    identification::local_fits_of_noisy_images needs "image_noise1pc";
    displacement::exported_coordinates_are_those_of_the_prepared_data needs "full_data", "full_data_displacement";
    displacement::matlab_settings_reproduce_the_stored_gradient needs "full_data", "full_data_displacement";
    displacement::spacing_per_axis_and_edge_differences_are_small needs "full_data", "full_data_displacement";
    displacement::centred_window_differs_by_the_half_point_shift needs "full_data", "full_data_displacement";
    displacement::identification_from_displacements needs "full_data", "full_data_displacement";
    displacement::areas_agree_with_the_stored_ones needs "full_data", "full_data_displacement";
    displacement::identification_from_displacements_coordinates_force_and_thickness needs "full_data", "full_data_displacement";
    hill::one_test_determines_three_combinations_of_parameters needs "full_data";
    hill::three_of_five_parameters_have_a_second_minimum needs "full_data";
    command_line::matchid_displacements needs "full_data_displacement";
    command_line::clean_images needs "image_clean";
    command_line::noisy_images needs "image_noise1pc";
    command_line::new_defaults_with_clean_images needs "image_clean";
    command_line::new_defaults_with_full_data needs "full_data";
    command_line::truth_of_exact_linear_with_ludwik needs "exact_linear";
    command_line::truth_of_fe_ludwik_with_swift needs "fe_ludwik";
    command_line::truth_of_fe_ludwik_exact needs "fe_ludwik_exact";
}

#[test]
fn count_of_skipped_checks() {
    common::data::report_skipped(CHECKS);
}
