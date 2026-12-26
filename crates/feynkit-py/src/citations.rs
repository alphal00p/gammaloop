//! Cumulative attribution for FeynKit operations in the community binding.
//!
//! Each Python-facing subsystem records its own flag, so the FeynKit citation lists
//! a reason for every subsystem a session used. Tensor reduction additionally
//! cites the method papers of `crates/feynkit-tensor/README.md`.

use std::sync::atomic::{AtomicU16, Ordering};

use spynso3::SpensoModule;
use symbolica::api::python::Citation;

pub(crate) static USED: CitationUsage = CitationUsage::new();

/// A FeynKit subsystem whose use is credited in the FeynKit citation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u16)]
pub(crate) enum Usage {
    /// FeynKit functionality used without a more specific subsystem.
    General = 1,
    Model = 2,
    Ufo = 4,
    Diagram = 8,
    Amplitude = 16,
    Kinematics = 32,
    Observables = 64,
    Cff = 128,
    Integrals = 256,
    Tensor = 512,
}

impl Usage {
    /// Subsystems in the order their reasons are listed.
    const SUBSYSTEMS: [Self; 9] = [
        Self::Model,
        Self::Ufo,
        Self::Diagram,
        Self::Amplitude,
        Self::Kinematics,
        Self::Observables,
        Self::Cff,
        Self::Integrals,
        Self::Tensor,
    ];

    const fn bit(self) -> u16 {
        self as u16
    }

    fn reason(self) -> &'static str {
        match self {
            Self::General => "FeynKit functionality used through this community module.",
            Self::Model => "Particle-physics model definitions and parameters.",
            Self::Ufo => "UFO model loading and normalization.",
            Self::Diagram => "Diagram generation, graph topologies, and loop-momentum bases.",
            Self::Amplitude => {
                "Symbolic amplitudes, conjugation, external-state sums, and cross sections."
            }
            Self::Kinematics => {
                "Relativistic kinematics, Lorentz transformations, and jet clustering."
            }
            Self::Observables => "Event quantities, selectors, and histograms.",
            Self::Cff => "Cross-Free Family and LTD energy representations.",
            Self::Integrals => {
                "Loop-integral families, propagator reduction, and scalar-product bases."
            }
            Self::Tensor => "Symmetry-aware covariant tensor reduction.",
        }
    }
}

/// Flags are monotonic: reporting neither resets usage nor loses concurrent calls.
#[derive(Debug, Default)]
pub(crate) struct CitationUsage(AtomicU16);

impl CitationUsage {
    const fn new() -> Self {
        Self(AtomicU16::new(0))
    }

    fn record(&self, usage: Usage) {
        let bit = usage.bit();
        // After first use this is only a relaxed read. No data is published by
        // these flags, so no acquire/release synchronization is required.
        if self.0.load(Ordering::Relaxed) & bit == 0 {
            self.0.fetch_or(bit, Ordering::Relaxed);
        }
    }

    pub(crate) fn get_citations(&self) -> Vec<Citation> {
        let used = self.0.load(Ordering::Relaxed);
        if used == 0 {
            return Vec::new();
        }
        let mut reasons: Vec<String> = Usage::SUBSYSTEMS
            .iter()
            .filter(|usage| used & usage.bit() != 0)
            .map(|usage| usage.reason().to_owned())
            .collect();
        if reasons.is_empty() {
            reasons.push(Usage::General.reason().to_owned());
        }
        let mut citations = vec![feynkit_citation(reasons)];
        if used & Usage::Tensor.bit() != 0 {
            citations.extend(tensor_method_citations());
        }
        citations
    }
}

/// Record that a FeynKit subsystem performed an operation.
#[inline]
pub(crate) fn record(usage: Usage) {
    USED.record(usage);
    #[cfg(test)]
    THREAD_USED.with(|used| used.set(used.get() | usage.bit()));
}

#[cfg(test)]
thread_local! {
    /// The usage this thread recorded since `recorded_by` last reset it. Tests
    /// read it instead of the process-wide flags, which other tests also set.
    static THREAD_USED: std::cell::Cell<u16> = const { std::cell::Cell::new(0) };
}

/// Run `operation` and return the subsystems it recorded on the calling thread.
#[cfg(test)]
pub(crate) fn recorded_by<R>(operation: impl FnOnce() -> R) -> (R, Vec<Usage>) {
    THREAD_USED.with(|used| used.set(0));
    let result = operation();
    let used = THREAD_USED.with(std::cell::Cell::get);
    let usages = [Usage::General]
        .into_iter()
        .chain(Usage::SUBSYSTEMS)
        .filter(|usage| used & usage.bit() != 0)
        .collect();
    (result, usages)
}

// `spenso_macros::track_usage` calls a function path without arguments, so every
// instrumented subsystem has a named recorder.

#[inline]
pub(crate) fn record_general() {
    record(Usage::General);
}

#[inline]
pub(crate) fn record_model() {
    record(Usage::Model);
}

#[cfg(feature = "ufo")]
#[inline]
pub(crate) fn record_ufo() {
    record(Usage::Ufo);
}

#[inline]
pub(crate) fn record_diagram() {
    record(Usage::Diagram);
}

#[inline]
pub(crate) fn record_amplitude() {
    record(Usage::Amplitude);
}

#[inline]
pub(crate) fn record_kinematics() {
    record(Usage::Kinematics);
}

#[inline]
pub(crate) fn record_observables() {
    record(Usage::Observables);
}

#[inline]
pub(crate) fn record_cff() {
    record(Usage::Cff);
}

#[inline]
pub(crate) fn record_integrals() {
    record(Usage::Integrals);
}

/// Record tensor reduction, whose results are Spenso tensors.
#[inline]
pub(crate) fn record_tensor() {
    record(Usage::Tensor);
    SpensoModule::record_usage();
}

// Authorship is maintained in docs/products/registry.toml.
fn feynkit_citation(reasons: Vec<String>) -> Citation {
    Citation {
        id: "https://github.com/alphal00p/gammaloop#feynkit".into(),
        url: "https://github.com/alphal00p/gammaloop#feynkit".into(),
        reference: "Lucien Huber, Ben Ruijl, Valentin Hirschi. FeynKit (2026).".into(),
        bibtex: r#"@software{feynkit,
  author = {Lucien Huber and Ben Ruijl and Valentin Hirschi},
  title = {FeynKit},
  year = {2026},
  url = {https://github.com/alphal00p/gammaloop}
}"#
        .into(),
        reasons,
        description: "Feynman-diagram models, generation, amplitudes, kinematics, energy \
                      representations, loop integrals, and tensor reduction."
            .into(),
        relevance: None,
    }
}

fn tensor_method_citations() -> [Citation; 5] {
    [
        Citation {
            id: "arXiv:0903.5143".into(),
            url: "https://arxiv.org/abs/0903.5143".into(),
            reference: "Benoît Collins and Sho Matsumoto. On some properties of orthogonal Weingarten functions (2009).".into(),
            bibtex: r#"@article{feynkit_0903.5143,
  author = {Benoît Collins and Sho Matsumoto},
  title = {{On some properties of orthogonal Weingarten functions}},
  year = {2009},
  eprint = {0903.5143},
  archivePrefix = {arXiv}
}"#.into(),
            reasons: vec!["Orthogonal Weingarten functions used by FeynKit tensor reduction.".into()],
            description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
            relevance: None,
        },
        Citation {
            id: "arXiv:1701.04493".into(),
            url: "https://arxiv.org/abs/1701.04493".into(),
            reference: "Benoît Collins and Sho Matsumoto. Weingarten calculus via orthogonality relations: new applications (2017).".into(),
            bibtex: r#"@article{feynkit_1701.04493,
  author = {Benoît Collins and Sho Matsumoto},
  title = {{Weingarten calculus via orthogonality relations: new applications}},
  year = {2017},
  eprint = {1701.04493},
  archivePrefix = {arXiv}
}"#.into(),
            reasons: vec!["Orthogonality relations underlying FeynKit tensor projectors.".into()],
            description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
            relevance: None,
        },
        Citation {
            id: "arXiv:1801.06084".into(),
            url: "https://arxiv.org/abs/1801.06084".into(),
            reference: "B. Ruijl and F. Herzog and T. Ueda and J. A. M. Vermaseren and A. Vogt. R*-operation and five-loop calculations (2018).".into(),
            bibtex: r#"@article{feynkit_1801.06084,
  author = {B. Ruijl and F. Herzog and T. Ueda and J. A. M. Vermaseren and A. Vogt},
  title = {{R*-operation and five-loop calculations}},
  year = {2018},
  eprint = {1801.06084},
  archivePrefix = {arXiv}
}"#.into(),
            reasons: vec!["Symmetry-reduced tensor projectors in the R* operation.".into()],
            description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
            relevance: None,
        },
        Citation {
            id: "arXiv:2408.05137".into(),
            url: "https://arxiv.org/abs/2408.05137".into(),
            reference: "Jae Goode and Franz Herzog and Anthony Kennedy and Sam Teale and Jos Vermaseren. Tensor Reduction for Feynman Integrals with Lorentz and Spinor Indices (2024).".into(),
            bibtex: r#"@article{feynkit_2408.05137,
  author = {Jae Goode and Franz Herzog and Anthony Kennedy and Sam Teale and Jos Vermaseren},
  title = {{Tensor Reduction for Feynman Integrals with Lorentz and Spinor Indices}},
  year = {2024},
  eprint = {2408.05137},
  archivePrefix = {arXiv}
}"#.into(),
            reasons: vec!["Orbit-partition formulation and high-rank tensor projectors.".into()],
            description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
            relevance: None,
        },
        Citation {
            id: "arXiv:2411.02233".into(),
            url: "https://arxiv.org/abs/2411.02233".into(),
            reference: "Jae Goode and Franz Herzog and Sam Teale. OPITeR: A program for tensor reduction of multi-loop Feynman Integrals (2024).".into(),
            bibtex: r#"@article{feynkit_2411.02233,
  author = {Jae Goode and Franz Herzog and Sam Teale},
  title = {{OPITeR: A program for tensor reduction of multi-loop Feynman Integrals}},
  year = {2024},
  eprint = {2411.02233},
  archivePrefix = {arXiv}
}"#.into(),
            reasons: vec!["Method reference for integrand-symmetry-aware tensor reduction.".into()],
            description: "Method and validation source listed in crates/feynkit-tensor/README.md.".into(),
            relevance: None,
        },
    ]
}

#[cfg(test)]
mod entry_points;

#[cfg(test)]
mod tests {
    use std::thread;

    use super::*;

    const PRODUCT_REGISTRY: &str = include_str!("../../../docs/products/registry.toml");
    const TENSOR_PAPERS: [&str; 5] = [
        "arXiv:0903.5143",
        "arXiv:1701.04493",
        "arXiv:1801.06084",
        "arXiv:2408.05137",
        "arXiv:2411.02233",
    ];

    fn reasons(usages: &[Usage]) -> Vec<String> {
        usages
            .iter()
            .map(|usage| usage.reason().to_owned())
            .collect()
    }

    fn ids(citations: &[Citation]) -> Vec<&str> {
        citations
            .iter()
            .map(|citation| citation.id.as_str())
            .collect()
    }

    /// The `creators` of a product's inline `citation` table in the product registry.
    fn registry_creators(product: &str) -> Vec<&'static str> {
        let id_line = format!("\nid = \"{product}\"\n");
        let section = PRODUCT_REGISTRY
            .split("[[product]]")
            .find(|section| section.contains(&id_line))
            .unwrap();
        let citation = section
            .lines()
            .find(|line| line.starts_with("citation = "))
            .unwrap();
        let (_, creators) = citation.split_once("creators = [").unwrap();
        let (creators, _) = creators.split_once(']').unwrap();
        creators
            .split(',')
            .map(|creator| creator.trim().trim_matches('"'))
            .collect()
    }

    #[test]
    fn nothing_is_cited_before_use() {
        assert!(CitationUsage::new().get_citations().is_empty());
    }

    #[test]
    fn general_usage_alone_gives_the_general_reason() {
        let usage = CitationUsage::new();
        usage.record(Usage::General);
        usage.record(Usage::General);
        let citations = usage.get_citations();
        assert_eq!(
            ids(&citations),
            ["https://github.com/alphal00p/gammaloop#feynkit"]
        );
        assert_eq!(citations[0].reasons, reasons(&[Usage::General]));
    }

    #[test]
    fn subsystem_reasons_accumulate_without_conflation() {
        let usage = CitationUsage::new();
        usage.record(Usage::Kinematics);
        usage.record(Usage::Model);
        usage.record(Usage::Kinematics);
        let citations = usage.get_citations();
        assert_eq!(citations.len(), 1);
        assert_eq!(
            citations[0].reasons,
            reasons(&[Usage::Model, Usage::Kinematics])
        );

        // A generic record adds nothing once a subsystem is credited.
        usage.record(Usage::General);
        usage.record(Usage::Cff);
        usage.record(Usage::Diagram);
        assert_eq!(
            usage.get_citations()[0].reasons,
            reasons(&[Usage::Model, Usage::Diagram, Usage::Kinematics, Usage::Cff])
        );
        // Reporting is repeatable and never clears flags.
        assert_eq!(usage.get_citations()[0].reasons.len(), 4);
    }

    #[test]
    fn every_subsystem_has_a_distinct_reason() {
        let usage = CitationUsage::new();
        for subsystem in Usage::SUBSYSTEMS {
            usage.record(subsystem);
        }
        let listed = &usage.get_citations()[0].reasons;
        assert_eq!(*listed, reasons(&Usage::SUBSYSTEMS));
        let mut distinct = listed.clone();
        distinct.sort();
        distinct.dedup();
        assert_eq!(distinct.len(), Usage::SUBSYSTEMS.len());
        assert!(!listed.contains(&Usage::General.reason().to_owned()));
    }

    #[test]
    fn tensor_method_papers_require_tensor_usage() {
        let usage = CitationUsage::new();
        for subsystem in Usage::SUBSYSTEMS {
            if subsystem != Usage::Tensor {
                usage.record(subsystem);
            }
        }
        usage.record(Usage::General);
        assert_eq!(usage.get_citations().len(), 1);

        usage.record(Usage::Tensor);
        let citations = usage.get_citations();
        assert_eq!(ids(&citations[1..]), TENSOR_PAPERS);
        assert_eq!(
            citations[0].reasons.last().map(String::as_str),
            Some(Usage::Tensor.reason())
        );
        for citation in &citations[1..] {
            let eprint = citation.id.strip_prefix("arXiv:").unwrap();
            assert!(citation.bibtex.contains(&format!("eprint = {{{eprint}}}")));
            assert_eq!(citation.reasons.len(), 1);
        }
        for citation in &citations {
            assert!(!citation.description.is_empty());
            assert_eq!(citation.to_bibtex(), citation.bibtex);
            assert!(citation.to_markdown(false).contains(&citation.reasons[0]));
        }
    }

    #[test]
    fn authors_match_the_product_registry() {
        let creators = registry_creators("feynkit");
        assert_eq!(creators, ["Lucien Huber", "Ben Ruijl", "Valentin Hirschi"]);
        let usage = CitationUsage::new();
        usage.record(Usage::General);
        let citation = &usage.get_citations()[0];
        assert_eq!(
            citation.reference,
            format!("{}. FeynKit (2026).", creators.join(", "))
        );
        assert!(
            citation
                .bibtex
                .contains(&format!("author = {{{}}}", creators.join(" and ")))
        );
    }

    #[test]
    fn concurrent_operations_preserve_all_reasons() {
        let usage = CitationUsage::new();
        thread::scope(|scope| {
            for subsystem in Usage::SUBSYSTEMS {
                let usage = &usage;
                scope.spawn(move || usage.record(subsystem));
            }
        });
        let citations = usage.get_citations();
        assert_eq!(citations[0].reasons.len(), Usage::SUBSYSTEMS.len());
        assert_eq!(citations.len(), 1 + TENSOR_PAPERS.len());
    }
}
