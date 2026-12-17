// Keep the NLO acceptances in one harness to share executable optimization and linking.

#[path = "test_nlo_acceptance/cool_qm_eos.rs"]
mod cool_qm_eos;

#[path = "test_nlo_acceptance/epem_a_ddx.rs"]
mod epem_a_ddx;

#[path = "test_nlo_acceptance/epem_a_ttx.rs"]
mod epem_a_ttx;

#[path = "test_nlo_acceptance/epem_az_ttx_axial_scheme.rs"]
mod epem_az_ttx_axial_scheme;

#[path = "test_nlo_acceptance/gamma_star_ddx.rs"]
mod gamma_star_ddx;

#[path = "test_nlo_acceptance/gamma_star_ttx.rs"]
mod gamma_star_ttx;

#[path = "test_nlo_acceptance/roles.rs"]
mod roles;

#[path = "test_nlo_acceptance/z_bbx_singlet_larin.rs"]
mod z_bbx_singlet_larin;

#[path = "test_nlo_acceptance/z_gg_larin_current_correction.rs"]
mod z_gg_larin_current_correction;
