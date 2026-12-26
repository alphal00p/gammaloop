//! The second campaign of an order that was computed in two.
//!
//! Campaign A holds the graphs whose vertices all have loop order 0 and ran on its own model file; campaign B holds
//! every other graph and ran on the final model ([`crate::group_plan::vertex_cut`]). The step's main inputs are then
//! B's. A comes beside them as a [`JoinedCampaign`], with the proof that the two are one order
//! ([`crate::campaign_join::Join`]), pinned by its sha256.
//!
//! - Each campaign is read under its own verdict, with every check of a single one. A verdict must state its campaign's
//!   cut, and every graph of its evidence must lie inside it.
//! - A campaign of packs has no verdict of a single run. Its class verdict ([`crate::class_verdict`]) stands there,
//!   with the rule for C1 ([`admit_class_verdict`]).
//! - The proof must be of exactly the files read here: both verdicts, plans, model files and class bases, and per class
//!   both numbers of graphs and the basis of both records.
//! - Then the two records of a class are added exactly, element by element of their one basis, before anything is
//!   evaluated ([`StepRecords`]). A class with graphs in one campaign only takes that sum, because the other plan PROVES
//!   the class empty there. A missing record is refused by its own campaign's plan and never read as zero. The sum is
//!   that of the class's document ([`crate::forest_keys::class_records::Half`]), whose digest the report has.
//!
//! Without a second campaign [`StepRecords`] is the one source it holds.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use serde_json::{Value, json};
use symbolica::atom::Atom;

use super::f1::PinnedFile;
use super::step::{
    Carrier, DirectStepInputs, Evidence, RecordForm, RunGraphs, RunRecords, admit_evidence_with, admit_forms, declared_fields,
    direct_binding, evidence_refusal, read_class_bases_with, read_run_records, space_from_declaration, space_from_run_evidence,
};
use super::{DirectClosingError as E, Res};
use crate::campaign_join::{Join, NOT_AN_INPUT};
use crate::class_verdict::{ClassVerdict, Gate, List};
use crate::direct::ExternalSpace;
use crate::direct_admission::{RECORD_LOCATION, RetainedContent};
use crate::fingerprint::{Fingerprinter, Samples};
use crate::forest_keys::KeyError;
use crate::forest_keys::class_records::{ClassRecordSource, Half, JOINED_CLASS_SCHEMA, KeyAtoms};
use crate::functional::Leg;
use crate::group_graphs::sha256_hex;
use crate::group_plan::plan3::Plan3;
use crate::group_plan::vertex_cut::VertexCut;
use crate::laurent_data::{LaurentSource, ParametricLaurent};
use crate::matching::MatchingError;
use crate::mu_ladder::binding::{BindingInput, BoundRecords, DirectRunEvidence, ErasedGroup, Verified, VerifiedBinding, read_verified};
use crate::mu_ladder::order_l::{self, Settled};

/// Campaign A of a joined order and the proof of the join (module documentation).
pub struct JoinedCampaign<'a> {
    /// A's verdict and its pin: that of the gate of a run, or the class verdict of a campaign of packs.
    pub binding: BindingInput<'a>,
    /// A's plan `/3`.
    pub plan_file: &'a Path,
    /// A's model file.
    pub model_file: &'a Path,
    /// The directory of A's class records.
    pub classes_dir: &'a Path,
    /// A's `class_bases.jsonl`.
    pub class_bases: &'a Path,
    /// The proof of the join and its pin.
    pub proof: PinnedFile<'a>,
}

/// The part of the main campaign's reading that the second one is held against.
pub(super) struct Main<'r, 'm> {
    pub(super) plan: &'r Plan3,
    pub(super) plan_sha256: &'r str,
    pub(super) bound: &'r BoundRecords<'m>,
}

/// The second campaign, read and admitted (its records beside it).
pub(super) struct Second {
    pub(super) plan: Plan3,
    pub(super) plan_sha256: String,
    pub(super) forms: Vec<RecordForm>,
    settled: Settled,
    /// The documented limits its reading took.
    pub(super) limits: Vec<String>,
    /// What was read (the step report's `campaign_a`).
    pub(super) report: Value,
    records: Vec<(String, String)>,
    /// The primes of A's class bases, as far as they could be read; its refusal is the producer fields' (step 4b).
    bases: Res<(BTreeMap<String, Option<Vec<u64>>>, Option<&'static str>)>,
}

/// The cut the step's main verdict must state: B's beside a second campaign, none without.
pub(super) fn main_cut(inp: &DirectStepInputs<'_>) -> VertexCut {
    if inp.joined.is_some() { VertexCut::Counterterms } else { VertexCut::Uncut }
}

/// Reads campaign A under its own verdict and holds the proof against both campaigns (module documentation).
///
/// # Errors
///
/// Every refusal of a single campaign's reading by its name; `JoinedCampaignsDiffer`, `JoinProofNotOfThisStep`.
pub(super) fn read<'m>(
    inp: &DirectStepInputs<'m>,
    j: &JoinedCampaign<'_>,
    main: &Main<'_, 'm>,
    every: [&[Vec<String>]; 2],
) -> Res<(Second, BoundRecords<'m>)> {
    let (model, l, option) = (inp.model, inp.order, inp.option);
    let binding = VerifiedBinding::admit_typed_cut(&j.binding, l, VertexCut::LoopOrderZero).map_err(E::Binding)?;
    // a class verdict states no option: that of its records is compared with the step's below (`admit_forms`)
    if binding.class_verdict().is_none() {
        direct_binding(&binding, option)?;
    }
    let order_l::Chain { binding, plan, plan_sha256, model_text, inputs } =
        order_l::read_chain_admitted(binding, j.plan_file, j.model_file, l).map_err(E::Layer)?;
    let scope = plan.header.stage_scope;
    if binding.stage_scope() != scope || main.plan.header.stage_scope != scope {
        return Err(E::JoinedCampaignsDiffer(format!(
            "stage scope: campaign A's plan {scope}, its verdict {}, campaign B's plan {} (refused)",
            binding.stage_scope(),
            main.plan.header.stage_scope
        )));
    }
    let rows = binding.check_plan_rows(&plan).map_err(E::Layer)?;
    let proofs = order_l::verify_plan_proofs(&plan, model, &model_text).map_err(E::Layer)?;
    let RunRecords { records, bound, mut forms, graphs, nontrivial } =
        read_run_records(inp, &binding, &model_text, j.classes_dir)?;
    let run_evidence = || binding.run_evidence().map_err(evidence_refusal);
    let space_limit = match binding.class_verdict() {
        None => space_from_run_evidence(&mut forms, run_evidence, inp.provisional)?,
        // a run of packs computes ghost number one in the physical space, and its gate compared what each record says of
        // it: a class of ghost number one that states none is refused
        Some(_) => space_from_declaration(&mut forms, || Ok(ExternalSpace::FourDimensional), inp.provisional)?,
    };
    let ghost_one = admit_forms(&forms, option, Carrier::Reader)?.ghost_one;
    let have: BTreeSet<Vec<String>> = bound.classes_in_given_order().iter().cloned().collect();
    let settled = order_l::settle_classes_in(every, &have, &plan, scope).map_err(E::Layer)?;
    let (evidence, mut limits) = if let Some(verdict) = binding.class_verdict() {
        (admit_class_verdict(verdict, &graphs)?, Vec::new())
    } else {
        let stated = run_evidence()?;
        let Evidence { report, limits, .. } = admit_evidence_with(
            &stated,
            binding.direct_records(),
            option,
            l,
            ghost_one,
            Carrier::Reader,
            &graphs,
            inp.provisional,
        )?;
        in_campaign(&stated, VertexCut::LoopOrderZero, l)?;
        (report, limits)
    };
    let (proof, not_checked) = admit_proof(j, binding.class_verdict(), &plan, &plan_sha256, &bound, inp, main)?;
    limits.extend(not_checked);
    let bases = read_class_bases_with(j.class_bases, plan.header.class_bases_sha256.as_deref(), inp.provisional);
    let basis_limit = bases.as_ref().ok().and_then(|(_, limit)| *limit);
    limits.extend(space_limit.into_iter().chain(basis_limit).map(str::to_owned));
    let report = json!({
        "binding": {"kind": binding.kind().as_str(), "pin": j.binding.pin}, "inputs": inputs,
        "plan": {"sha256": plan_sha256, "proofs_re_run": proofs, "rows_against_the_plan": rows},
        "class_records": {"read_and_verified": records.len(), "named_by_the_binding": binding.digests().len(), "with_keys": nontrivial},
        "run_evidence": evidence, "proof": proof,
    });
    Ok((Second { plan, plan_sha256, forms, settled, limits, report, records, bases }, bound))
}

/// What stands for the evidence of a run in a campaign of packs: its class verdict, by which every class passed,
/// against the records read. C1 (every coloured element clean) holds for every graph but those that the class verdict
/// names: the gate's clean graphs and the named ones are all graphs of the seal ([`Gate::read`]). Here these numbers
/// and names are held against the records: the class, its ghost number and its graphs; the groups that a record carries
/// as erased are erased by both deciders, as many of each named graph as the gate found, in its own constant only where
/// the gate found one there, and none of another graph.
///
/// # Errors
///
/// `Layer` with the names of [`crate::class_verdict`]; `ForeignSource`; `FlaggedConstant`.
pub(super) fn admit_class_verdict(verdict: &ClassVerdict, graphs: &RunGraphs) -> Res<Value> {
    let layer = |(name, why): (&str, String)| E::Layer(format!("{name}: {why}"));
    let list = List::read(verdict).map_err(layer)?;
    let gate = Gate::read(verdict, &list).map_err(layer)?;
    let mut bad = Vec::new();
    let judged = verdict.document().classes.iter().filter(|(_, c)| c.graphs > 0);
    if !judged.clone().map(|(id, _)| id).eq(graphs.0.keys()) {
        bad.push("its classes with graphs are not those of the records".to_owned());
    }
    for (id, c) in judged {
        let Some((ghost, ids)) = graphs.0.get(id) else { continue };
        let of = &gate.graphs[id];
        let absent: Vec<&String> = of.named().map(|(graph, _)| graph).filter(|g| !ids.contains(*g)).collect();
        if *ghost != c.ghost_number || ids.len() != c.graphs || !absent.is_empty() {
            bad.push(format!(
                "{id}: ghost number {} and {} graphs, in the record {ghost} and {}; named and not in the record: {absent:?}",
                c.ghost_number, c.graphs, ids.len()
            ));
        }
    }
    // by graph: the erased groups of its record, those in its own constant first
    let mut erased: BTreeMap<String, [usize; 2]> = BTreeMap::new();
    for (text, times) in &graphs.1 {
        let group: Value = serde_json::from_str(text).map_err(|e| E::Layer(format!("an erased group: {e}")))?;
        let group = ErasedGroup::read(&group, "an erased group of a class record").map_err(E::Layer)?;
        group.complete_erasure().map_err(|e| E::FlaggedConstant(format!("{e} (refused)")))?;
        let of = RetainedContent::of_erased(&group).map_err(E::Layer)?;
        if *times > 1 {
            bad.push(format!("the erased group {} is stated {times} times", group.group));
        }
        erased.entry(of.graph).or_default()[usize::from(of.location != RECORD_LOCATION)] += 1;
    }
    let mut differ = Vec::new();
    for of in gate.graphs.values() {
        for (graph, groups) in of.named() {
            let [own, elements] = erased.remove(graph).unwrap_or_default();
            if own + elements != *groups || (own > 0) != of.own_constant.contains_key(graph) {
                differ.push(format!("{graph}: {groups} retained groups by the gate, erased {own} in the own constant and {elements} in elements"));
            }
        }
    }
    differ.extend(erased.into_keys().map(|graph| format!("{graph}: erased groups, but the class verdict does not name it")));
    if !differ.is_empty() {
        bad.push(format!("{} graphs with other groups in the records than by the gate: {:?}", differ.len(), &differ[..differ.len().min(10)]));
    }
    if bad.is_empty() {
        let d = verdict.document();
        return Ok(json!({"class_verdict_list": d.list, "schema": d.schema, "graphs": gate.report(), "equal_after_identities": d.equal_after_identities(), "taken_over": d.taken_over}));
    }
    Err(E::ForeignSource(format!("the class verdict is not of the records read: {} (refused)", bad.join("; "))))
}

/// Every graph of a campaign's evidence lies inside its cut, by its number of loops (that the vertices' loop orders
/// make up the rest of the order is [`super::step::graph_eligibility`]'s).
pub(super) fn in_campaign(ev: &DirectRunEvidence, cut: VertexCut, l: u32) -> Res<()> {
    let loops = cut.loops(l as usize);
    let outside: Vec<String> = ev
        .eligibility
        .iter()
        .flatten()
        .filter(|g| !loops.contains(&(g.loops as usize)))
        .map(|g| format!("{} in class {} ({} loops)", g.graph, g.class, g.loops))
        .collect();
    if outside.is_empty() {
        return Ok(());
    }
    Err(E::ForeignSource(format!(
        "{} graphs outside the campaign's cut ({}, loops {loops:?}): {:?} (refused)",
        outside.len(),
        cut.describe(),
        &outside[..outside.len().min(10)]
    )))
}

/// The digests the store of a joined order keeps (its provenance's `join`): both campaigns' verdicts and the proof.
/// `None`: one campaign, and the store says nothing of a join.
pub(super) fn digests(inp: &DirectStepInputs<'_>) -> Option<Value> {
    inp.joined.as_ref().map(|j| {
        json!({"campaign_a_verdict_sha256": j.binding.pin, "campaign_b_verdict_sha256": inp.binding.pin, "proof_sha256": j.proof.pin})
    })
}

/// The documented limit that the missing checks of campaign B are to a step, which must then be a provisional one.
fn trial(not_checked: &BTreeSet<String>, provisional: bool) -> Result<Option<String>, String> {
    let limit = (!not_checked.is_empty())
        .then(|| format!("a trial: these checks of campaign B's records are missing, so no value of it counts: {not_checked:?}"));
    if provisional { Ok(limit) } else { limit.map_or(Ok(None), Err) }
}

/// The proof, read against its pin and held against the files both campaigns were read from, class by class. Returns
/// what the report says of it, and the documented limit of a trial: the checks of campaign B that are missing. A step
/// that is not provisional refuses such a proof.
fn admit_proof(
    j: &JoinedCampaign<'_>,
    class_verdict_a: Option<&ClassVerdict>,
    plan_a: &Plan3,
    plan_a_sha256: &str,
    bound_a: &BoundRecords<'_>,
    inp: &DirectStepInputs<'_>,
    main: &Main<'_, '_>,
) -> Res<(Value, Option<String>)> {
    let refuse = |t: String| E::JoinProofNotOfThisStep(format!("{t} (refused)"));
    let names = Verified {
        missing: "JoinProofUnreadable",
        mismatch: "JoinProofNotThePin",
        what: "the proof of the join",
        stated_by: "the pin given with it",
    };
    let bytes = read_verified(j.proof.path, j.proof.pin, &names).map_err(E::JoinProofNotOfThisStep)?;
    let text = String::from_utf8(bytes).map_err(|e| refuse(format!("the proof is not UTF-8: {e}")))?;
    let proof = Join::read(&text).map_err(E::JoinProofNotOfThisStep)?;
    let not_checked = trial(&proof.not_checked, inp.provisional).map_err(refuse)?;
    let none = "none stated".to_owned();
    let mut bad = Vec::new();
    // a campaign of packs: the proof is of its sealed graphs, and says that it computes without the rank table
    let of_packs = class_verdict_a.iter().flat_map(|v| [("graphs_a", v.document().scope.chunk_table_sha256.as_str()), ("rank_table_a", NOT_AN_INPUT)]);
    for (name, read) in of_packs.chain([
        ("verdict_a", j.binding.pin),
        ("verdict_b", inp.binding.pin),
        ("plan_a", plan_a_sha256),
        ("plan_b", main.plan_sha256),
        ("model_a", plan_a.header.model_sha256.as_str()),
        ("model_final", main.plan.header.model_sha256.as_str()),
        ("class_bases_a", plan_a.header.class_bases_sha256.as_ref().unwrap_or(&none)),
        ("class_bases_b", main.plan.header.class_bases_sha256.as_ref().unwrap_or(&none)),
    ]) {
        let of_proof = proof.inputs.get(name).map_or("", String::as_str);
        if of_proof != read {
            bad.push(format!("{name}: the proof is of {of_proof}, the step reads {read}"));
        }
    }
    // per class: both numbers of graphs, and the one basis of both records
    let mut read: BTreeMap<&str, [usize; 2]> = BTreeMap::new();
    for (side, bound) in [(0, bound_a), (1, main.bound)] {
        for class in bound.classes_in_given_order() {
            let Some(r) = bound.source().record(class) else { continue };
            let id = r.header.class.as_str();
            read.entry(id).or_default()[side] = r.graphs.len();
            let basis = r.basis.content_sha256();
            if proof.class_bases.get(id) != Some(&basis) {
                bad.push(format!("{id}: the record of campaign {} is in the basis {basis}, not the proof's", ["A", "B"][side]));
            }
        }
    }
    let proved: BTreeMap<&str, [usize; 2]> =
        proof.graphs.iter().filter(|r| r.a + r.b > 0).map(|r| (r.class.as_str(), [r.a, r.b])).collect();
    for id in read.keys().chain(proved.keys()).collect::<BTreeSet<_>>() {
        let (r, p) = (read.get(*id).copied().unwrap_or_default(), proved.get(*id).copied().unwrap_or_default());
        if r != p {
            bad.push(format!("{id}: the records hold {r:?} graphs of campaigns A and B, the proof {p:?}"));
        }
    }
    if !bad.is_empty() {
        return Err(refuse(format!("the proof {} is not of this step: {}", j.proof.pin, bad.join("; "))));
    }
    let both = proved.values().filter(|n| n[0] > 0 && n[1] > 0).count();
    let sum = |side: usize| proved.values().map(|n| n[side]).sum::<usize>();
    let report = json!({"sha256": j.proof.pin, "path": j.proof.path.display().to_string(), "tool_commit": proof.tool_commit,
        "classes": proved.len(), "classes_of_both": both, "graphs": {"campaign_a": sum(0), "campaign_b": sum(1)},
        "engine": proof.engine, "not_checked": proof.not_checked});
    Ok((report, not_checked))
}

impl Second {
    /// The settled classes of the order: to fit, those with a record in either campaign; empty, those both plans prove
    /// empty.
    pub(super) fn settled_with(&self, main: Settled, every: [&[Vec<String>]; 2]) -> Settled {
        let mut out = Settled { out_of_scope: main.out_of_scope, ..Settled::default() };
        for g in 0..2 {
            let kept = |c: &&Vec<String>| main.kept[g].contains(*c) || self.settled.kept[g].contains(*c);
            out.kept[g] = every[g].iter().filter(kept).cloned().collect();
        }
        let empty_in_a = |c: &(Vec<String>, String)| self.settled.proved_empty.iter().any(|(a, _)| *a == c.0);
        out.proved_empty = main.proved_empty.into_iter().filter(empty_in_a).collect();
        out
    }

    /// Step 4b of both campaigns: the primes the main one declared and A's, and the report of both.
    pub(super) fn declared_with(&self, context: &[u64], main: Res<(Vec<u64>, Value)>) -> Res<(Vec<u64>, Value)> {
        let (mut fields, mut report) = main?;
        let (bases, _) = self.bases.as_ref().map_err(Clone::clone)?;
        let (more, of_a) = declared_fields(context, &self.records, bases)?;
        fields.extend(more);
        fields.sort_unstable();
        fields.dedup();
        report["declared"] = json!(fields);
        report["campaign_a"] = of_a;
        Ok((fields, report))
    }
}

/// The class records of a step as its fit data: one campaign's, or the exact sums of two (module documentation).
pub(crate) struct StepRecords<'m> {
    main: BoundRecords<'m>,
    /// Campaign A's records, and the sum of every class with graphs in both.
    joined: Option<(BoundRecords<'m>, ClassRecordSource<'m>)>,
}

impl<'m> StepRecords<'m> {
    /// One campaign, or two, `second` with its plan and digest and `main` those of the step. Beside them the digests of
    /// the documents of the joined classes, for the report.
    pub(super) fn new(
        bound: BoundRecords<'m>,
        main: (&Plan3, &str),
        second: Option<(BoundRecords<'m>, &Second)>,
    ) -> Res<(Self, Option<Value>)> {
        let Some((of_a, a)) = second else { return Ok((Self { main: bound, joined: None }, None)) };
        let mut sums = bound.source().without_records();
        let mut documents = BTreeMap::new();
        let classes: BTreeSet<&Vec<String>> =
            of_a.classes_in_given_order().iter().chain(bound.classes_in_given_order()).collect();
        for class in classes {
            let header = of_a.source().header(class).or(bound.source().header(class));
            let id = header.map_or("", |h| h.class.as_str());
            let halves = Half::of_plan(of_a.source(), (&a.plan, &a.plan_sha256), id)
                .and_then(|a| Ok([a, Half::of_plan(bound.source(), main, id)?]));
            let text = halves.and_then(|h| sums.add_joined(class, h)).map_err(|e| E::Layer(e.to_string()))?;
            documents.insert(id.to_owned(), sha256_hex(text.as_bytes()));
        }
        let report = json!({"schema": JOINED_CLASS_SCHEMA, "sha256": documents});
        Ok((Self { main: bound, joined: Some((of_a, sums)) }, Some(report)))
    }

    /// Where the class is read. One without a record goes to the main source, which refuses it by name.
    fn source_of(&self, class: &[String]) -> &ClassRecordSource<'m> {
        let main = self.main.source();
        let Some((of_a, sums)) = &self.joined else { return main };
        [sums, main, of_a.source()].into_iter().find(|s| s.header(class).is_some()).unwrap_or(main)
    }
}

impl KeyAtoms for StepRecords<'_> {
    fn key_atoms(&self, class: &[String], legs: &[Leg]) -> Result<(u32, BTreeMap<(i32, i32), Atom>), KeyError> {
        self.source_of(class).class_atoms(class, legs)
    }
}

impl LaurentSource for StepRecords<'_> {
    fn has_key_text(&self) -> bool {
        self.main.has_key_text()
    }

    /// One form for both: the step admitted the records of both campaigns against each other (`admit_forms`).
    fn form(&self) -> Result<crate::direct::DataForm, MatchingError> {
        match &self.joined {
            Some((of_a, _)) if self.main.classes_in_given_order().is_empty() => of_a.form(),
            _ => self.main.form(),
        }
    }

    fn classes(&self) -> Vec<Vec<String>> {
        let mut all: BTreeSet<Vec<String>> = self.main.classes().into_iter().collect();
        all.extend(self.joined.iter().flat_map(|(of_a, _)| of_a.classes()));
        all.into_iter().collect()
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        self.source_of(class).laurent_of(class, fp, names, samples)
    }
}

#[cfg(test)]
mod tests;
