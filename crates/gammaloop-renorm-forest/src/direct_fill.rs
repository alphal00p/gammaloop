//! THE gate's evidence fill of a DIRECT run. On a would-be `/3` pass the gate writes the two attestations:
//! `direct_records` (the attestation of the direct records) and `direct_run_evidence` (the direct closing's typed
//! [`DirectRunEvidence`], written by its own `to_json`). Every section is COMPUTED from what the gate read and
//! hash-verified, never assumed. A section that cannot be filled refuses the pass by name
//! ([`DIRECT_EVIDENCE_UNFILLED`]), naming the section.
//!
//! Sections and their sources:
//! - `run` and `direct_records`: the verified settings' option, the gate's own binding (the plan's, the barrier's
//!   and the outputs' sha256), and the run directory's name (the verdict's `run_id`).
//! - `raw_graphs`: the plan's graphs (planned) and the distinct raw records the receipt checks hashed (covered).
//! - `coloured_elements`: per contracted line (lines), its admitted stamp's `coloured_elements_clean` (clean or
//!   unclean). A line without an admitted stamp is not measured.
//! - `constants`: the admitted raw records whose constant is `complete`, by their stamp's `constant_flagged_groups`
//!   (`direct_readers::tally_constant`, the engine's own counter, renormalize.rs:1297-1299). It must EQUAL the sum of
//!   their journals' `finished.direct_constants`, else the section is unfilled.
//! - `unresolved_groups`: the raw records whose stamp is `unresolved`, by class and id.
//! - `erased_groups`: one entry per element of a removal ARRAY of the raw records the receipt checks hashed, each
//!   record once by id. The arrays are the record's `removed_by_exact_reduction` and each element's two (one per mass
//!   state). Each group is named `<record id>|<record or element index>|<mass state>|<the entry's text>` and listed
//!   with an EMPTY deciders map, because the gate reads no decider outcome. direct-step admits them only with
//!   `provisional`. The schema has no `erased_groups_count` key (its reader refuses an unknown key), so the list's
//!   length is the count.
//! - `receipts`: `null`. The gate reads no writer receipt; direct-step decides.
//! - `option_c`: `null` on option A. On option C, option C's counters over the admitted raw records of option C
//!   (`direct_readers::tally_option_c`): `fallbacks` and the eight `root_channels` summed, the four orders as maxima.
//!   A run of option C with no such record, or with one whose fields do not read, is unfilled.
//! - `eligibility`: per graph, from the frozen networks' `occurrences[].rule` through the run model's vertex rules
//!   (FeynKit's loader, schema version 2 required), by `direct_closing::graph_eligibility` (no second rule).
//! - `ghost_one_external_space`: [`ghost_one_space`].
//! - `publication_manifest_sha256`: the verified settings' value, `null` when they state none.
//!
//! A contracted line that carries `erased_groups` (the contraction's two-decider erasure, `--second-verdicts`) resolves
//! its raw `unresolved` record. The raw-vs-journal check of `constants` stays as it is; AFTER it, `constants` and
//! `unresolved_groups` are the post-contraction ones (`resolved` moved from `unresolved` to `flagged_all_resolved`),
//! and `erased_groups` holds, after the removal-array entries (unchanged), one entry per erased group with the deciders
//! and the identity the line states. Coverage is RE-DERIVED from the raw record's retained groups by content, never
//! taken from the line's word.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::Arc;

use feynkit_model::{Model, SchemaVersion, VertexRole};
use feynkit_renorm::direct::{D_DIMENSIONAL, FOUR_DIMENSIONAL};
use feynkit_renorm::direct_admission::{DirectOptionLabel, FlaggedGroups};
use feynkit_renorm::direct_closing::graph_eligibility;
use feynkit_renorm::mu_ladder::binding::{
    ColouredElements, ConstantCategories, Coverage, DIRECT_RUN_EVIDENCE_SCHEMA, DirectRunEvidence, ErasedGroup,
    GraphEligibility, OptionCCounters, RunBindings, Sha256Hex,
};
use serde_json::{Value, json};

use crate::direct_readers::{DirectChunkFacts, LineErasure, merge_option_c};
use feynkit_renorm::direct_admission::RetainedContent;
use crate::groups_gate::NetworkFacts;

/// The refusal of a would-be `/3` pass whose evidence the gate cannot fill (one name; the detail names the
/// sections).
pub const DIRECT_EVIDENCE_UNFILLED: &str = "DirectEvidenceUnfilled";

/// The run model of the eligibility rows, read by FeynKit's loader (`feynkit_model::Model::from_json`, as
/// [`crate::groups::load_generator`] reads it) and checked by [`eligibility_schema`].
///
/// # Errors
///
/// Why the model cannot give the rows.
pub fn eligibility_model(path: &Path) -> Result<Arc<Model>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("the run model {}: {e}", path.display()))?;
    let model = Model::from_json(&text).map_err(|e| format!("FeynKit does not load the run model: {e}"))?;
    eligibility_schema(&model)?;
    Ok(Arc::new(model))
}

/// A model whose `schema_version` is not 2 gives no eligibility row (a version-1 parse sets every `loop_order` to
/// 0, which is exactly this input).
///
/// # Errors
///
/// The model's version.
pub fn eligibility_schema(model: &Model) -> Result<(), String> {
    if model.schema_version() == SchemaVersion::V2 {
        return Ok(());
    }
    Err(format!(
        "the run model is of schema_version {}: version 2 is required (a version-1 parse sets every loop_order to 0)",
        model.schema_version().get()
    ))
}

/// The eligibility row of one graph: its rules' operators, role counts and loop orders, as the run model's
/// vertex rules state them. `eligible` and `refusal` come from `direct_closing::graph_eligibility`.
///
/// # Errors
///
/// A rule the model does not know, or one without its operator.
pub fn graph_row(
    model: &Model,
    (class, graph, ghost): (&str, &str, u8),
    loops: u32,
    rules: &[String],
    l: u32,
) -> Result<GraphEligibility, String> {
    let mut operators: BTreeMap<String, u32> = BTreeMap::new();
    let (mut breaking, mut ct_singular, mut orders) = (0u32, 0u32, 0u32);
    for r in rules {
        let rule = model.vertex_rule(r).map_err(|e| format!("rule {r}: {e}"))?;
        let id = rule.operator.ok_or_else(|| format!("rule {r} has no operator in the run model"))?;
        let op = model.operator_by_id(id).map_err(|e| format!("rule {r}: {e}"))?;
        *operators.entry(op.name.clone()).or_default() += 1;
        match rule.role {
            VertexRole::Breaking => breaking += 1,
            VertexRole::CtSingular => ct_singular += 1,
            _ => {}
        }
        orders += rule.loop_order;
    }
    let mut row = GraphEligibility {
        class: class.to_owned(),
        graph: graph.to_owned(),
        ghost,
        loops,
        operators,
        breaking,
        ct_singular,
        vertex_loop_orders: orders,
        eligible: false,
        refusal: None,
    };
    match graph_eligibility(&row, l) {
        Ok(()) => row.eligible = true,
        Err(why) => row.refusal = Some(why),
    }
    Ok(row)
}

/// What the `/3` gate tallies over the run for the fill. `unread` holds, per section, why it cannot be filled.
#[derive(Debug, Default, Clone)]
pub struct DirectTally {
    pub contracted_lines: u64,
    pub clean: u64,
    pub unclean: u64,
    pub raw_flagged: BTreeMap<String, u64>,
    pub journal: BTreeMap<String, u64>,
    pub unresolved: Vec<String>,
    pub erased: Vec<String>,
    /// The `external_space` values the ghost-one classes' raw records state.
    pub external_spaces: BTreeSet<String>,
    /// Of a run under a vertex cut the ghost-one classes without graphs in the plan's stage scope, and whether the plan
    /// proves it; `None`: a run without a cut.
    pub empty_ghost_one: Option<BTreeMap<String, bool>>,
    pub eligibility: Vec<GraphEligibility>,
    /// Option C's counters over the admitted raw records of option C (`None`: no such record read).
    pub option_c: Option<OptionCCounters>,
    pub unread: BTreeMap<&'static str, Vec<String>>,
    /// The retained groups' contents of the raw `unresolved` complete records, by `<class>: <id>` (the key
    /// of [`DirectTally::unresolved`]).
    pub raw_retained: BTreeMap<String, Result<BTreeSet<RetainedContent>, String>>,
    /// The contracted lines that carry `erased_groups`, by `<class>: <id>`.
    pub line_erasures: BTreeMap<String, LineErasure>,
    /// The run's pinned side file of the second decider, its sha256 as SEALED (the frozen `second_verdicts_sha256`,
    /// set by the gate); every erasure the fill admits names it ([`reconcile_erasures`]).
    pub second_verdicts_sha256: Option<String>,
    /// For a run frozen with a `seed_source`, its `run_dir` and the frozen `engine_commit` as SEALED (set by
    /// the gate): the evidence's `replayed_from`.
    pub replayed_from: Option<feynkit_renorm::mu_ladder::binding::ReplayedFrom>,
}

impl DirectTally {
    fn unread(&mut self, section: &'static str, why: String) {
        self.unread.entry(section).or_default().push(why);
    }

    /// Adds one class's chunks as the direct reader read them (`None`: a chunk the reader did not read).
    pub fn add_chunks(&mut self, class: &str, ghost: u64, chunks: &[Option<DirectChunkFacts>]) {
        for (k, chunk) in chunks.iter().enumerate() {
            let Some(f) = chunk else {
                self.unread("coloured_elements", format!("{class} chunk {k}: not read by the direct reader"));
                continue;
            };
            let lines = f.contracted_lines as u64;
            let clean = f.stamps.iter().filter(|s| s.elements_clean).count() as u64;
            let unclean = f.stamps.len() as u64 - clean;
            if clean + unclean > lines {
                let stamps = clean + unclean;
                self.unread("coloured_elements", format!("{class} chunk {k}: {stamps} stamps for {lines} lines"));
            }
            self.contracted_lines += lines;
            self.clean += clean;
            self.unclean += unclean;
            for (label, n) in &f.raw_flagged {
                *self.raw_flagged.entry(label.clone()).or_default() += n;
            }
            match journal_counts(f.journal_constants.as_ref()) {
                Ok(counts) => counts.into_iter().for_each(|(label, n)| *self.journal.entry(label).or_default() += n),
                Err(e) => self.unread("constants", format!("{class} chunk {k}: the journal's direct_constants {e}")),
            }
            self.unresolved.extend(f.unresolved.iter().map(|id| format!("{class}: {id}")));
            // Keyed as `unresolved`
            for (id, contents) in &f.raw_retained {
                if self.raw_retained.insert(format!("{class}: {id}"), contents.clone()).is_some() {
                    self.unread("constants", format!("{class}: the raw record {id} in two chunks"));
                }
            }
            for (id, line) in &f.line_erasures {
                if self.line_erasures.insert(format!("{class}: {id}"), line.clone()).is_some() {
                    self.unread("constants", format!("{class}: the contracted line {id} in two chunks"));
                }
            }
            // The group is named by the record id itself (no class prefix)
            self.erased.extend(f.erased.iter().cloned());
            for e in &f.erased_unread {
                self.unread("erased_groups", format!("{class}: {e}"));
            }
            if let Some(c) = &f.option_c {
                merge_option_c(&mut self.option_c, c);
            }
            for e in &f.option_c_unread {
                self.unread("option_c", format!("{class}: {e}"));
            }
            if ghost == 1 {
                self.external_spaces.extend(f.external_spaces.iter().cloned());
            }
        }
    }

    /// Adds one class's eligibility rows from its frozen networks (`None`: the file was not read) and the run model.
    pub fn add_rows(
        &mut self,
        class: &str,
        ghost: u64,
        networks: Option<&NetworkFacts>,
        model: &Result<Arc<Model>, String>,
        l: u32,
    ) {
        let model = match model {
            Ok(m) => m,
            Err(e) => {
                if !self.unread.get("eligibility").is_some_and(|w| w.contains(e)) {
                    self.unread("eligibility", e.clone());
                }
                return;
            }
        };
        let Some(n) = networks else {
            self.unread("eligibility", format!("{class}: networks.jsonl not read"));
            return;
        };
        let Ok(ghost) = u8::try_from(ghost) else {
            self.unread("eligibility", format!("{class}: ghost number {ghost}"));
            return;
        };
        for (graph, stated) in &n.occurrences {
            let row = match stated.iter().collect::<Vec<_>>().as_slice() {
                [Ok((loops, rules))] => graph_row(model, (class, graph, ghost), *loops, rules, l),
                [Err(e)] => Err(e.clone()),
                more => Err(format!("its lines state {} different occurrence sets", more.len())),
            };
            match row {
                Ok(r) => self.eligibility.push(r),
                Err(e) => self.unread("eligibility", format!("{class} graph {graph}: {e}")),
            }
        }
    }
}

/// The journal's `finished.direct_constants`: an object of the three flagged-group labels, each a
/// count.
fn journal_counts(v: Option<&Value>) -> Result<BTreeMap<String, u64>, String> {
    let o = v.and_then(Value::as_object).ok_or_else(|| format!("{} is not an object", v.unwrap_or(&Value::Null)))?;
    let labels: BTreeSet<&str> = FlaggedGroups::ALL.iter().map(|g| g.label()).collect();
    o.iter()
        .map(|(k, n)| match (labels.contains(k.as_str()), n.as_u64()) {
            (true, Some(n)) => Ok((k.clone(), n)),
            _ => Err(format!("has {k}: {n}")),
        })
        .collect()
}

/// The run-level ghost-one space. The raw records of the ghost-one classes give it, all of them one value (direct-step
/// compares it with the class records). A record stating no `external_space` counts as `d_dimensional`
/// ([`crate::direct_readers`]): the engine's settings select the space (`BmhvSchemeSettings::external_space` inside
/// `BmhvDirectSettings::bmhv`, default `d_dimensional`), and its record writer
/// (gammaloop-api/src/commands/renormalize.rs) states it only when it is `four_dimensional`. So a run whose ghost-one
/// records mix the two spaces is refused here, and a run with no ghost-one record is `d_dimensional`; but under a
/// vertex cut (`empty`: [`DirectTally::empty_ghost_one`]), whose ghost-one classes are four-dimensional by the plan
/// ([`crate::multiplet::space_of_class`]), a run without such a record is `four_dimensional` as its other half is, if
/// the plan proves every ghost-one class of its stage scope empty or has none in it.
///
/// # Errors
///
/// The ghost-one records state more than one value (a record stating none counting as `d_dimensional`); under a cut there
/// is no such record, and a ghost-one class without graphs is not proved empty.
pub fn ghost_one_space(stated: &BTreeSet<String>, empty: Option<&BTreeMap<String, bool>>) -> Result<String, String> {
    match stated.iter().collect::<Vec<_>>().as_slice() {
        [] => {
            let Some(empty) = empty else { return Ok(D_DIMENSIONAL.to_owned()) };
            let open: Vec<&String> = empty.iter().filter(|(_, proved)| !**proved).map(|(class, _)| class).collect();
            if !open.is_empty() {
                return Err(format!("no ghost-one raw record, and the plan does not prove empty {open:?}"));
            }
            Ok(FOUR_DIMENSIONAL.to_owned())
        }
        [one] => Ok((*one).clone()),
        more => Err(format!("the ghost-one raw records state the spaces {more:?}")),
    }
}

/// The post-contraction reading of the sections (seam 1; [`reconcile_erasures`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Reconciled {
    /// `constants` after the erasures: `resolved` moved from `unresolved` to `flagged_all_resolved`.
    pub constants: ConstantCategories,
    /// `unresolved_groups` without the resolved records.
    pub unresolved_groups: Vec<String>,
    /// The two-decider entries, as the lines state them (deciders, terms' sha256, identity), in the lines' order.
    pub erased: Vec<ErasedGroup>,
    /// The resolved records, `<class>: <id>`.
    pub resolved: BTreeSet<String>,
}

/// Seam 1: the categories after the contraction's two-decider erasures. `resolved` = the raw `unresolved` complete
/// records (`raw.unresolved` counts them) whose contracted line carries `erased_groups` with `constant_flagged_groups`
/// `flagged_all_resolved` and COVERAGE RE-DERIVED from the RAW record: every entry a complete two-decider erasure
/// ([`ErasedGroup::complete_erasure`]), and the set of the contents the entries name ([`RetainedContent::of_erased`])
/// EQUAL to the set of the raw record's retained groups, its own and its elements'
/// ([`crate::direct_readers::retained_contents`]). Then `unresolved` = raw unresolved - resolved and
/// `flagged_all_resolved` = raw flagged_all_resolved + resolved. With no line carrying `erased_groups`, `raw` and the
/// raw `unresolved_groups` unchanged and no entry. Every entry's `identity.side_file_sha256` must be the run's sealed
/// pin ([`DirectTally::second_verdicts_sha256`], seam 3): an erasure of a run that pins no side file, or of another
/// side file, resolves nothing.
///
/// # Errors
///
/// Unless {resolved} = {lines carrying `erased_groups`}: the first line that does not resolve its record, and why.
pub fn reconcile_erasures(raw: &ConstantCategories, t: &DirectTally) -> Result<Reconciled, String> {
    let mut resolved = BTreeSet::new();
    let mut erased = Vec::new();
    for (key, line) in &t.line_erasures {
        // THE coverage re-derived from the RAW record (one place: the reader's twins' lift calls it too)
        let entries = crate::direct_readers::line_resolves_raw(key, line, t.raw_retained.get(key))?;
        for entry in entries {
            let side = entry.identity.as_ref().map(|i| i.side_file_sha256.as_str());
            if side.is_none() || side != t.second_verdicts_sha256.as_deref() {
                return Err(format!(
                    "the contracted line {key}: the erased group {} names the side file {side:?}, the run pins {:?} \
                     (second_verdicts_sha256, sealed)",
                    entry.group, t.second_verdicts_sha256
                ));
            }
        }
        resolved.insert(key.clone());
        erased.extend(entries.iter().cloned());
    }
    let moved = resolved.len() as u64;
    let unresolved = raw.unresolved.checked_sub(moved).ok_or_else(|| {
        format!("{moved} resolved records of {} unresolved complete records", raw.unresolved)
    })?;
    Ok(Reconciled {
        constants: ConstantCategories {
            no_flagged_group: raw.no_flagged_group,
            flagged_all_resolved: raw.flagged_all_resolved + moved,
            unresolved,
        },
        unresolved_groups: t.unresolved.iter().filter(|key| !resolved.contains(*key)).cloned().collect(),
        erased,
        resolved,
    })
}

/// The sources of the fill besides the tally.
pub struct FillSources<'a> {
    /// The verified settings' option.
    pub option: DirectOptionLabel,
    /// The run directory's name (the verdict's `run_id`).
    pub run_id: Option<&'a str>,
    /// The gate's binding: the plan's, the barrier's and the outputs' sha256.
    pub binding: &'a (Option<String>, Option<String>, Option<String>),
    /// The plan's graphs.
    pub graphs_planned: u64,
    /// The distinct raw records the receipt checks hashed.
    pub graphs_counted: u64,
    /// The verified settings' `publication_manifest_sha256` (`None`: they could not be read again).
    pub publication: Option<Option<String>>,
}

/// THE fill (module documentation): `(direct_records, direct_run_evidence)`.
///
/// # Errors
///
/// Every section that cannot be filled, each with why.
pub fn direct_fill(s: &FillSources<'_>, t: &DirectTally) -> Result<(Value, Value), Vec<String>> {
    let mut unfilled: Vec<String> =
        t.unread.iter().map(|(section, why)| format!("{section}: {}", why.join("; "))).collect();
    let digest = |what: &str, v: &Option<String>| -> Result<Sha256Hex, String> {
        let text = v.as_deref().ok_or_else(|| format!("run: no {what}"))?;
        Sha256Hex::parse(text).map_err(|e| format!("run: {what}: {e}"))
    };
    let run = (|| -> Result<RunBindings, String> {
        Ok(RunBindings {
            option: s.option,
            plan_sha256: digest("plan_sha256", &s.binding.0)?,
            barrier_sha256: digest("barrier_sha256", &s.binding.1)?,
            outputs_digest: digest("outputs_digest", &s.binding.2)?,
            run_id: s.run_id.filter(|r| !r.is_empty()).ok_or("run: no run_id")?.to_owned(),
        })
    })();
    let run = run.map_err(|e| unfilled.push(e)).ok();
    let count = |label: FlaggedGroups, m: &BTreeMap<String, u64>| m.get(label.label()).copied().unwrap_or(0);
    let foreign: Vec<&String> =
        t.raw_flagged.keys().filter(|k| FlaggedGroups::from_label(k).is_none()).collect();
    if !foreign.is_empty() {
        unfilled.push(format!("constants: raw records of the categories {foreign:?}"));
    }
    let constants = ConstantCategories {
        no_flagged_group: count(FlaggedGroups::NoFlaggedGroup, &t.raw_flagged),
        flagged_all_resolved: count(FlaggedGroups::FlaggedAllResolved, &t.raw_flagged),
        unresolved: count(FlaggedGroups::Unresolved, &t.raw_flagged),
    };
    let journal = ConstantCategories {
        no_flagged_group: count(FlaggedGroups::NoFlaggedGroup, &t.journal),
        flagged_all_resolved: count(FlaggedGroups::FlaggedAllResolved, &t.journal),
        unresolved: count(FlaggedGroups::Unresolved, &t.journal),
    };
    if constants != journal {
        unfilled.push(format!(
            "constants: the raw records' categories {constants:?} differ from their journals' direct_constants \
             {journal:?}"
        ));
    }
    // AFTER the raw-vs-journal check, the post-contraction categories
    let (constants, unresolved_groups, two_decider) = match reconcile_erasures(&constants, t) {
        Ok(r) => (r.constants, r.unresolved_groups, r.erased),
        Err(e) => {
            unfilled.push(format!("constants: {e}"));
            (constants, t.unresolved.clone(), Vec::new())
        }
    };
    // option C's counters: `None` on option A, as before
    let option_c = match s.option {
        DirectOptionLabel::A => None,
        DirectOptionLabel::C => {
            if t.option_c.is_none() {
                unfilled.push("option_c: no admitted raw record of option C".into());
            }
            t.option_c.clone()
        }
    };
    let ghost_one = ghost_one_space(&t.external_spaces, t.empty_ghost_one.as_ref())
        .map_err(|e| unfilled.push(format!("ghost_one_external_space: {e}")));
    let publication = match &s.publication {
        None => Err("publication_manifest_sha256: the verified settings could not be read again".to_owned()),
        Some(None) => Ok(None),
        Some(Some(text)) => Sha256Hex::parse(text).map(Some).map_err(|e| format!("publication_manifest_sha256: {e}")),
    };
    let publication = publication.map_err(|e| unfilled.push(e));
    let (Some(run), Ok(ghost_one), Ok(publication), true) = (run, ghost_one, publication, unfilled.is_empty()) else {
        return Err(unfilled);
    };
    let evidence = DirectRunEvidence {
        schema: DIRECT_RUN_EVIDENCE_SCHEMA.to_owned(),
        run: Some(run.clone()),
        raw_graphs: Some(Coverage { planned: s.graphs_planned, covered: s.graphs_counted }),
        coloured_elements: Some(ColouredElements {
            lines: t.contracted_lines,
            clean: t.clean,
            unclean: t.unclean,
            not_measured: t.contracted_lines.saturating_sub(t.clean + t.unclean),
        }),
        constants: Some(constants),
        unresolved_groups: Some(unresolved_groups),
        // the removal-array entries as before (empty deciders), then the two-decider entries the lines state
        erased_groups: Some(
            t.erased
                .iter()
                .map(|g| ErasedGroup { group: g.clone(), ..ErasedGroup::default() })
                .chain(two_decider)
                .collect(),
        ),
        receipts: None,
        option_c,
        eligibility: Some(t.eligibility.clone()),
        ghost_one_external_space: Some(ghost_one),
        publication_manifest_sha256: publication,
        // "records replayed from <source run> (engine <engine_commit>)", only for a seeded run
        replayed_from: t.replayed_from.clone(),
    };
    let records = json!({
        "direct_option": run.option.label(),
        "plan_sha256": run.plan_sha256.as_str(),
        "barrier_sha256": run.barrier_sha256.as_str(),
        "outputs_digest": run.outputs_digest.as_str(),
        "run_id": run.run_id,
    });
    Ok((records, evidence.to_json()))
}
