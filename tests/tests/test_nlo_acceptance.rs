// Keep the NLO acceptances in one harness to share executable optimization and linking.

#[path = "test_nlo_acceptance/cool_qm_eos.rs"]
mod cool_qm_eos;

#[path = "test_nlo_acceptance/epem_a_ddx.rs"]
mod epem_a_ddx;

#[path = "test_nlo_acceptance/epem_a_ttx.rs"]
mod epem_a_ttx;

#[path = "test_nlo_acceptance/epem_az_ttx_afb.rs"]
mod epem_az_ttx_afb;

#[path = "test_nlo_acceptance/epem_z_bbx_smooth_moments.rs"]
mod epem_z_bbx_smooth_moments;

#[path = "test_nlo_acceptance/gamma_star_ddx.rs"]
mod gamma_star_ddx;

#[path = "test_nlo_acceptance/gamma_star_ttx.rs"]
mod gamma_star_ttx;

#[path = "test_nlo_acceptance/massive_quark_pair.rs"]
mod massive_quark_pair;

#[path = "test_nlo_acceptance/roles.rs"]
mod roles;
