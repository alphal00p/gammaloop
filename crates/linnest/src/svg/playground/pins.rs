//! Solver sessions that take over the pins of a previous drawing.
use linnet::half_edge::NodeIndex;
use serde_json::Value;

use super::Result;
use crate::streaming::{ImpredStream, SteeredLayoutStream};
use crate::{Constraint, TypstGraph};

/// Drag steps granted to each vertex on its way to an authored position.
const WALK_STEPS: usize = 80;
/// Closer than this, a walking vertex has arrived.
const ARRIVED: f64 = 1e-6;
/// Farther than this from where the reader pinned it, a vertex is no longer
/// where it was shown and its pin lapses.
const HELD: f64 = 1e-2;
/// Closer than this on both axes, a carried pin stands where the reader saw it:
/// half the last of the four decimals a displayed frame keeps, with slack for
/// the floating-point rounding of that frame, and short of the next displayed
/// value. A pin any farther off was moved there, and its vertex walks to it.
const DISPLAYED: f64 = 5.5e-5;

/// A vertex pinned in a previous drawing, at its displayed position.
pub(super) type CarriedPin = (usize, [f64; 2]);

/// Open an ImPrEd session that respects the authored positions, and holds the
/// vertices in `held` at their displayed positions as if dragged there.
///
/// ImPrEd refuses to start when moving the vertices of its planar embedding to
/// their pins would add crossings. Such graphs start unpinned instead: each
/// vertex is dragged as close to its position as the edges allow and pinned
/// there. Those vertices move from `fixed` to `pinned`. A `held` vertex is
/// pinned only if it reaches its position. The pin of one that the edges stop
/// short of lapses instead of holding it elsewhere, and the session starts
/// again without it, since its walk moved the rest of the drawing too.
///
/// # Errors
/// Fails if the graph has no embedding or the solver breaks down.
pub(super) fn open_impred(
    graph: TypstGraph,
    layout: &Value,
    fixed: &mut [bool],
    pinned: &mut [bool],
    held: &[CarriedPin],
) -> Result<ImpredStream> {
    let authored = fixed.to_vec();
    let mut held = held.to_vec();
    loop {
        let (stream, reached) = start_impred(graph.clone(), layout, fixed, pinned, &held)?;
        if !reached.contains(&false) {
            return Ok(stream);
        }
        // Each round drops at least one pin, so this ends.
        fixed.copy_from_slice(&authored);
        pinned.fill(false);
        let mut reached = reached.into_iter();
        held.retain(|_| reached.next() == Some(true));
    }
}

/// One attempt of [`open_impred`], which also reports which `held` vertices
/// reached their positions.
fn start_impred(
    mut graph: TypstGraph,
    layout: &Value,
    fixed: &mut [bool],
    pinned: &mut [bool],
    held: &[CarriedPin],
) -> Result<(ImpredStream, Vec<bool>)> {
    let mut authored = Vec::new();
    let mut stream = if !fixed.contains(&true) {
        ImpredStream::from_graph(graph, layout)?
    } else if let Ok(stream) = ImpredStream::from_graph(graph.clone(), layout) {
        stream
    } else {
        for (node, fixed) in fixed.iter_mut().enumerate().filter(|(_, fixed)| **fixed) {
            *fixed = false;
            let data = &mut graph.graph[NodeIndex(node)];
            authored.push((node, [data.pos.x, data.pos.y]));
            data.constraints.x = Constraint::Free;
            data.constraints.y = Constraint::Free;
        }
        ImpredStream::from_graph(graph, layout)?
    };
    if authored.is_empty() && held.is_empty() {
        return Ok((stream, Vec::new()));
    }
    for &(node, target) in &authored {
        walk(&mut stream, node, target, ARRIVED)?;
        stream.set_pinned(node, true)?;
        pinned[node] = true;
    }
    let mut reached = Vec::with_capacity(held.len());
    for &(node, target) in held {
        // A vertex still where the reader saw it pinned, up to the rounding of
        // the displayed frame, is pinned where it stands; any other walks there
        // and holds if it comes as close as a pin may lapse.
        let arrived = walk(&mut stream, node, target, DISPLAYED)? < HELD;
        pinned[node] = arrived && stream.set_pinned(node, true).is_ok();
        reached.push(arrived);
    }
    // Pins whose vertices already stood at their positions took no step, and
    // leave the session's schedule, and a continued drawing, untouched.
    if stream.frame().iteration > 0 {
        stream.reheat(0.0);
    }
    Ok((stream, reached))
}

/// Drag `node` as close to `target` as the edges allow, and return how far
/// from it the vertex stopped. A vertex within `still` of it on both axes
/// already takes no step, so the rest of the drawing stays where it is too.
fn walk(stream: &mut ImpredStream, node: usize, [x, y]: [f64; 2], still: f64) -> Result<f64> {
    let position = &stream.frame().nodes[node];
    let mut gap = (position.x - x).hypot(position.y - y);
    if (position.x - x).abs() <= still && (position.y - y).abs() <= still {
        return Ok(gap);
    }
    for _ in 0..WALK_STEPS {
        stream.set_drag(node, x, y);
        let position = &stream.step(1)?.nodes[node];
        gap = (position.x - x).hypot(position.y - y);
        if gap < ARRIVED {
            break;
        }
    }
    stream.clear_drag();
    Ok(gap)
}

/// Hold the `held` vertices of a force or annealing session at their displayed positions,
/// marking them in `pinned`. A vertex grouped with other points cannot be held
/// alone, and one with a fixed axis may not reach its position; such pins lapse
/// and leave the vertex where the start put it.
///
/// # Errors
/// Fails if a vertex that was just held cannot be moved back and released.
pub(super) fn hold_steered(
    stream: &mut SteeredLayoutStream,
    pinned: &mut [bool],
    held: &[CarriedPin],
) -> Result<()> {
    for &(node, [x, y]) in held {
        let start = &stream.frame().nodes[node];
        let start = [start.x, start.y];
        if stream.hold_at(node, x, y).is_err() {
            continue;
        }
        let position = &stream.frame().nodes[node];
        if (position.x - x).hypot(position.y - y) < HELD {
            pinned[node] = true;
        } else {
            stream.hold_at(node, start[0], start[1])?;
            stream.set_pinned(node, false)?;
        }
    }
    Ok(())
}
