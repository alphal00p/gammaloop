//! NLO generation settings and supergraph lookup shared by the `e+ e- -> V* -> Q Q~`
//! acceptances with a massive quark `Q` and neutral vector bosons `V`.

use std::array;
use std::collections::BTreeMap;
use std::path::Path;

use color_eyre::Result;
use color_eyre::eyre::eyre;
use gammaloop_api::state::ProcessRef;
use gammaloop_integration_tests::{CLIState, get_example_cli};
use gammalooprs::integrands::process::ProcessIntegrand;
use gammalooprs::settings::global::VectorPolarizationSumGauge;
use gammalooprs::uv::lorentz::UvLorentzScheme;
use gammalooprs::uv::settings::{ApproximationType, FinalIntegrandDimension};
use gammalooprs::uv::uv_graph::UVE;
use gammalooprs::uv::{CTIdentifier, CTRenormalizationRule};
use linnet::half_edge::involution::HedgePair;
use which::which;

const GLUON_PDG: isize = 21;

/// The NLO generation settings shared with `gamma_star_ttx`'s pole-mass route:
/// MUV local UV counterterms, the OS self-energy of the quark `quark_pdg`, threshold
/// subtraction and Feynman-gauge polarization sums, with the requested Lorentz scheme.
/// The SM model is imported with the common `set_model_parameters` block.
pub(crate) fn nlo_cli(
    test_root: &Path,
    quark_pdg: isize,
    scheme: UvLorentzScheme,
) -> Result<CLIState> {
    let mut cli = get_example_cli(
        "epem_a_ddx/NLO/epem_a_ddx_NLO.toml",
        &[],
        Some(test_root.join("state")),
        None,
        true,
    )?;
    {
        let generation = &mut cli.cli_settings.global.generation;
        generation.orientation_pattern = Default::default();
        generation.explicit_orientation_sum_only = true;
        generation
            .tropical_subgraph_table
            .disable_tropical_generation = true;
        generation.threshold_subtraction.enable_thresholds = true;
        generation.threshold_subtraction.disable_integrated_ct = false;
        generation.vector_polarization_sum_gauge = VectorPolarizationSumGauge::Feynman;
        let uv = &mut generation.uv;
        uv.softct = false;
        uv.generate_integrated = true;
        uv.subtract_uv = true;
        uv.final_integrand = FinalIntegrandDimension::ThreeD;
        uv.local_uv_cts_from_expanded_4d_integrands = false;
        uv.renormalization_prescription.log_divergent = ApproximationType::MUV;
        uv.renormalization_prescription.massive_power_divergent = ApproximationType::MUV;
        uv.renormalization_prescription.massless_power_divergent = ApproximationType::MUV;
        uv.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
            CTIdentifier::new(
                [-quark_pdg, quark_pdg].into_iter().collect(),
                Some([quark_pdg, GLUON_PDG].into_iter().collect()),
            ),
            ApproximationType::OS,
        )];
        uv.vakint.normalization = "MSbar".to_string();
        uv.vakint.additional_normalization = "1".to_string();
        uv.vakint.form_exe_path = which("form")?.display().to_string();
        uv.lorentz_scheme = scheme;
    }
    cli.default_runtime_settings
        .subtraction
        .disable_threshold_subtraction = false;
    cli.run_command("import model sm-default.json")?;
    cli.run_command("run set_model_parameters")?;
    Ok(cli)
}

/// Generation and runtime settings that subtract the thresholds coinciding with physical cuts.
///
/// On the vertex-correction supergraphs each two-body `Q Q~` cut carries a `Q Q~` threshold of
/// its one-loop side. Without its counterterm, the threshold's `1/(|q| - |p|)` pole cancels
/// between the two cuts only in inclusive observables. The counterterm can become pinched by the
/// soft gluon, so its local part is damped there; this keeps the subtraction exact.
pub(crate) fn subtract_cut_thresholds(cli: &mut CLIState) {
    cli.cli_settings
        .global
        .generation
        .threshold_subtraction
        .skip_thresholds_that_are_cuts = false;
    cli.default_runtime_settings
        .subtraction
        .local_ct_settings
        .soft_pinch_damping
        .enabled = true;
}

/// The vertex-correction double triangle with the same neutral boson on both sides of its
/// two-body cuts, identified by its structure so that graph renumbering does not retarget it.
pub(crate) struct DoubleTriangle {
    pub(crate) graph_id: usize,
    /// Cut IDs of the two `Q Q~` cuts, through the quarks of momentum `p` and `q`.
    pub(crate) two_body_cuts: [u64; 2],
    /// Loop signatures of a quark on each two-body cut, oriented so that the gluon
    /// carries their difference.
    quark_signatures: [[f64; 2]; 2],
}

impl DoubleTriangle {
    /// The unique supergraph of the NLO integrand of `process` with four `quark_pdg` edges,
    /// one gluon that is not a self-energy insertion and two `boson_pdg` edges.
    pub(crate) fn resolve(
        cli: &CLIState,
        process: &str,
        quark_pdg: isize,
        boson_pdg: isize,
    ) -> Result<Self> {
        let (process_id, name) = cli.state.find_integrand_ref(
            Some(&ProcessRef::Unqualified(process.to_string())),
            Some(&"NLO".to_string()),
        )?;
        let resolved = cli.state.process_list.get_integrand(process_id, &name)?;
        let ProcessIntegrand::CrossSection(integrand) = resolved.require_generated()? else {
            return Err(eyre!("{process} must be a cross section"));
        };
        let mut matches = Vec::new();
        for (graph_id, term) in integrand.data.graph_terms.iter().enumerate() {
            let mut edges = BTreeMap::<isize, Vec<_>>::new();
            for (pair, edge, data) in term.graph.underlying.iter_edges() {
                let HedgePair::Paired { source, sink } = pair else {
                    continue;
                };
                let pdg = data
                    .data
                    .particle_pdg_code(&term.graph.model)
                    .ok_or_else(|| eyre!("edge {edge} has no PDG code"))?;
                let mut ends = [source, sink].map(|hedge| term.graph.underlying.node_id(hedge));
                ends.sort();
                edges.entry(pdg.abs()).or_default().push((edge, ends));
            }
            let count = |pdg| edges.get(&pdg).map_or(0, Vec::len);
            if (count(quark_pdg), count(GLUON_PDG), count(boson_pdg)) != (4, 1, 2) {
                continue;
            }
            let (gluon, gluon_ends) = edges[&GLUON_PDG][0];
            // A quark parallel to the gluon is a self-energy insertion.
            if edges[&quark_pdg]
                .iter()
                .any(|(_, ends)| *ends == gluon_ends)
            {
                continue;
            }
            let loops = |edge| {
                term.graph.loop_momentum_basis.edge_signatures[edge]
                    .internal
                    .iter()
                    .map(|sign| f64::from(*sign as i8))
                    .collect::<Vec<_>>()
            };
            let two_body = term
                .cut_esurface
                .iter()
                .enumerate()
                .filter(|(_, surface)| surface.energies.len() == 2)
                .map(|(cut, surface)| (cut as u64, loops(surface.energies[0])))
                .collect::<Vec<_>>();
            let [(p_cut, p), (q_cut, q)] = two_body.as_slice() else {
                return Err(eyre!("expected two quark pair cuts, found {two_body:?}"));
            };
            let gluon = loops(gluon);
            let p = [p[0], p[1]];
            let q = [1.0, -1.0]
                .map(|sign| [sign * q[0], sign * q[1]])
                .into_iter()
                .find(|q| {
                    [1.0, -1.0]
                        .iter()
                        .any(|sign| (0..2).all(|i| gluon[i] == sign * (q[i] - p[i])))
                })
                .ok_or_else(|| eyre!("the gluon must carry the difference of the quarks"))?;
            matches.push(Self {
                graph_id,
                two_body_cuts: [*p_cut, *q_cut],
                quark_signatures: [p, q],
            });
        }
        let found = matches.len();
        match matches.pop() {
            Some(triangle) if found == 1 => Ok(triangle),
            _ => Err(eyre!(
                "{process} has {found} double triangles of PDG {boson_pdg}"
            )),
        }
    }

    /// Loop momenta at which the quarks of the two cuts carry `p` and `q`.
    pub(crate) fn loop_momenta(&self, p: [f64; 3], q: [f64; 3]) -> Vec<f64> {
        let [a, b] = self.quark_signatures;
        let determinant = a[0] * b[1] - a[1] * b[0];
        let first = array::from_fn::<_, 3, _>(|i| (b[1] * p[i] - a[1] * q[i]) / determinant);
        let second = array::from_fn::<_, 3, _>(|i| (a[0] * q[i] - b[0] * p[i]) / determinant);
        [first, second].concat()
    }
}
