//! Compact metadata inspectors. Native radio inputs keep slot selection usable
//! in notebook HTML without scripts, frames, or a widget runtime.
use std::sync::atomic::{AtomicU64, Ordering};

use spenso::structure::TensorStructure;
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::PartialIndex;
use spenso::structure::representation::{ExtendibleReps, LibraryRep, Representation};
use spenso::structure::slot::Slot;

use crate::display;
use crate::display::DisplaySettings;
use crate::metadata::{SpensoRepresentationName, SpensoTensorStructure};
use idenso::display::IndexAliases;
use idenso::tensor::composition;
use pyo3::{PyResult, Python};
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::partial::PartialSlot;
use spenso::structure::representation::RepName;
use spenso::structure::slot::IsAbstractSlot;
use symbolica::atom::{Atom, FunctionBuilder};

const STYLE: &str = include_str!("../../typst/metadata.css");
static NEXT_INSPECTOR: AtomicU64 = AtomicU64::new(0);

fn card(kind: &str, body: &str) -> String {
    format!(
        "<style>{STYLE}</style><div data-spenso-metadata><div class=\"sm-type\"><code>{kind}</code></div>{body}</div>"
    )
}

pub(crate) fn representation_name(name: &SpensoRepresentationName) -> String {
    card(
        "RepresentationName",
        &format!(
            "<code class=\"sm-name\">{}</code><div class=\"sm-info\">{} · metric {}</div>",
            display::escape_html(name.rep.symbol().get_stripped_name()),
            name.duality(),
            name.metric_rule(),
        ),
    )
}

pub(super) fn metric(rep: Representation<LibraryRep>) -> String {
    let name = SpensoRepresentationName { rep: rep.rep };
    if !rep.rep.is_self_dual() {
        return "dual pairing".into();
    }
    // A slice reads the signs of its root coordinates. An inline metric on a
    // slice with a symbolic offset leaves them unknown.
    if rep.try_is_neg(0).is_err() {
        return UNRESOLVED_SIGNATURE.into();
    }
    let Ok(dimension) = usize::try_from(rep.dim) else {
        return symbolic_length_metric(rep, &name);
    };
    let Ok(mut signs) = (0..dimension.min(16))
        .map(|i| {
            rep.try_is_neg(i)
                .map(|negative| if negative { "−" } else { "+" })
        })
        .collect::<Result<Vec<_>, _>>()
    else {
        return UNRESOLVED_SIGNATURE.into();
    };
    if dimension > 16 {
        signs.push("…");
    }
    format!("({})", signs.join(", "))
}

const UNRESOLVED_SIGNATURE: &str = "signature unresolved (symbolic offset)";

/// The signature of a space of symbolic length at a concrete offset: the root
/// rule, except that a Minkowski slice past the time coordinate is spacelike.
fn symbolic_length_metric(
    rep: Representation<LibraryRep>,
    name: &SpensoRepresentationName,
) -> String {
    let spacelike = rep.rep == ExtendibleReps::MINKOWSKI
        && matches!(rep.dim.offset(), Dimension::Concrete(offset) if offset >= 1);
    if spacelike {
        "(−, −, …)".into()
    } else {
        name.metric_rule().into()
    }
}

pub(crate) fn representation(rep: Representation<LibraryRep>) -> String {
    let name = SpensoRepresentationName { rep: rep.rep };
    card(
        "Representation",
        &format!(
            "<div class=\"sm-row\"><code class=\"sm-name\">{}</code><span>Dimension {}</span></div><div class=\"sm-info\">{} · {}</div>",
            display::escape_html(name.rep.symbol().get_stripped_name()),
            display::escape_html(&rep.dim.to_string()),
            name.duality(),
            metric(rep),
        ),
    )
}

/// Complete HTML for one port label, shared by slot and structure inspectors.
pub(super) fn port_html(
    py: Python<'_>,
    aliases: &IndexAliases,
    slot: PartialSlot,
    settings: &DisplaySettings,
) -> PyResult<String> {
    if matches!(slot.aind, PartialIndex::Open(_)) {
        return Ok("?".into());
    }
    let (index, display) = aliases.port_display(slot);
    if let Some(body) = display.and_then(|display| display.to_mathml()) {
        return Ok(format!(
            "<math xmlns=\"http://www.w3.org/1998/Math/MathML\">{body}</math>"
        ));
    }
    display::atom_to_html(py, &index, settings, None)
}

pub(crate) fn slot(
    py: Python<'_>,
    slot: Slot<LibraryRep>,
    settings: &DisplaySettings,
) -> PyResult<String> {
    let atom = slot.to_atom();
    let aliases = IndexAliases::for_atom(&atom, &settings.inner.index_style);
    let label = port_html(
        py,
        &aliases,
        slot.rep().slot(PartialIndex::Explicit(slot.aind)),
        settings,
    )?;
    Ok(card(
        "Slot",
        &format!(
            "<div class=\"sm-row\"><span class=\"sm-index\">{}</span><code>{}</code></div><div class=\"sm-info\">Index <code>{}</code></div>",
            label,
            display::escape_html(&slot.rep().to_symbolic([]).to_string()),
            display::escape_html(&Atom::from(slot.aind).to_string()),
        ),
    ))
}

pub(crate) fn structure(
    py: Python<'_>,
    structure: &SpensoTensorStructure,
    settings: &DisplaySettings,
) -> PyResult<String> {
    let id = NEXT_INSPECTOR.fetch_add(1, Ordering::Relaxed);
    let selector = format!("[data-spenso-structure=\"{id}\"]");
    let slots = structure.interface.external_structure();
    let mut bundle = FunctionBuilder::new(AIND_SYMBOLS.aind);
    for slot in &slots {
        bundle = bundle.add_arg(composition::port_atom(*slot));
    }
    let aliases = IndexAliases::for_atom(&bundle.finish(), &settings.inner.index_style);
    let mut tiles = String::new();
    let mut details = String::new();
    let mut rules = String::new();
    let mut count = 0;
    let mut add_tile = |caption: &str, preview: String, description: &str, detail: String| {
        rules.push_str(&format!("{selector}:has(input[value=\"{count}\"]:checked) .sm-detail[data-choice=\"{count}\"]{{display:block}}"));
        tiles.push_str(&format!(
            "<label class=\"sm-tile\"><input type=\"radio\" name=\"spenso-structure-{id}\" value=\"{count}\" aria-label=\"{}\" {}><span>{}</span><span class=\"sm-index\">{preview}</span><code>{}</code></label>",
            display::escape_html(caption), if count == 0 { "checked" } else { "" }, display::escape_html(caption), display::escape_html(description),
        ));
        details.push_str(&format!(
            "<div class=\"sm-detail\" data-choice=\"{count}\">{detail}</div>"
        ));
        count += 1;
    };
    for (position, slot) in slots.iter().enumerate() {
        let (kind, index) = match slot.aind {
            PartialIndex::Explicit(index) => (
                "Slot",
                format!(
                    "Index <code>{}</code>",
                    display::escape_html(&Atom::from(index).to_string())
                ),
            ),
            PartialIndex::Open(_) => ("Representation", "Unresolved index".to_owned()),
        };
        add_tile(
            &format!("{kind} {position}"),
            port_html(py, &aliases, *slot, settings)?,
            &slot.rep().to_symbolic([]).to_string(),
            format!("<span class=\"sm-field\">{kind} {position}</span>{index}"),
        );
    }
    if count == 0 {
        tiles.push_str("<span class=\"sm-info\">Scalar · no external slots</span>");
    }
    let shape = slots
        .iter()
        .map(|slot| slot.rep().dim.to_string())
        .collect::<Vec<_>>()
        .join(" × ");
    Ok(format!(
        "<style>{STYLE}{rules}</style><div data-spenso-metadata data-spenso-structure=\"{id}\"><div class=\"sm-type\"><code>TensorStructure</code><span>Rank {}{}</span></div><div class=\"sm-ports\">{tiles}</div>{details}</div>",
        structure.interface.order(),
        if shape.is_empty() {
            String::new()
        } else {
            format!(" · {}", display::escape_html(&shape))
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::symbol;

    #[test]
    fn slice_metric_reports_only_resolved_signs() {
        let d = Dimension::from(symbol!("metadata_metric_test::d"));
        let dh = Dimension::from(symbol!("metadata_metric_test::dh"));
        let offset = Dimension::from(symbol!("metadata_metric_test::off"));
        let mink = ExtendibleReps::MINKOWSKI.new_rep(d);

        assert_eq!(metric(mink), "(+, −, …)");
        assert_eq!(metric(mink.slice(0, 4).unwrap()), "(+, −, −, −)");
        assert_eq!(metric(mink.slice(0, dh).unwrap()), "(+, −, …)");
        assert_eq!(metric(mink.slice(4, dh).unwrap()), "(−, −, …)");
        assert_eq!(metric(mink.slice(offset, 3).unwrap()), UNRESOLVED_SIGNATURE);
        assert_eq!(
            metric(mink.slice(offset, dh).unwrap()),
            UNRESOLVED_SIGNATURE
        );
    }
}
