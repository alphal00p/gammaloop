//! Browser-callable WebAssembly ABI of the documentation playground.
//!
//! Compiled with `--target wasm32-unknown-unknown --no-default-features
//! --features browser-playground`; see `docs/assets/README.md` for the command.
//! This module only moves JSON through linear memory. The drawing itself is
//! `svg::playground`, which native tests cover.
//!
//! Functions that produce text store it in one shared buffer and return its
//! byte length, or `-1` for a dead handle; read it at `pg_out_ptr` before the
//! next call. JSON replies carry `ok`, and `error` when `ok` is false.

#![cfg(all(target_arch = "wasm32", feature = "browser-playground"))]

use std::alloc::{alloc, dealloc, Layout};
use std::cell::RefCell;
use std::slice;

use serde::Serialize;
use serde_json::json;

use crate::svg::playground::{
    catalog, Description, Frame, Outline, Playground, PlaygroundError, Positions, SvgOptions,
};

thread_local! {
    static SESSIONS: RefCell<Vec<Option<Playground>>> = const { RefCell::new(Vec::new()) };
    static OUTPUT: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// A successful reply: `ok` beside the fields of the value.
#[derive(Serialize)]
struct Reply<T: Serialize> {
    ok: bool,
    #[serde(flatten)]
    value: T,
}

/// The reply of `pg_create`.
#[derive(Serialize)]
struct Created<'a> {
    handle: u32,
    #[serde(flatten)]
    description: Description<'a>,
    frame: Frame,
}

/// The reply of a failed `pg_create`, with the graphs of its source.
#[derive(Serialize)]
struct Refused {
    ok: bool,
    error: String,
    #[serde(flatten)]
    outline: Option<Outline>,
}

fn write_output(bytes: Vec<u8>) -> i32 {
    let length = i32::try_from(bytes.len()).unwrap_or(-1);
    OUTPUT.with_borrow_mut(|output| *output = bytes);
    length
}

fn write_json(value: &impl Serialize) -> i32 {
    serde_json::to_vec(value).map_or(-1, write_output)
}

fn write_error(error: &PlaygroundError) -> i32 {
    write_json(&json!({ "ok": false, "error": error.to_string() }))
}

fn write_reply<T: Serialize>(result: Result<T, PlaygroundError>) -> i32 {
    match result {
        Ok(value) => write_json(&Reply { ok: true, value }),
        Err(error) => write_error(&error),
    }
}

/// Run `action` on a live session; dead handles give `None`.
fn with_session<T>(handle: u32, action: impl FnOnce(&mut Playground) -> T) -> Option<T> {
    let index = (handle as usize).checked_sub(1)?;
    SESSIONS.with_borrow_mut(|sessions| sessions.get_mut(index)?.as_mut().map(action))
}

/// Allocate `length` bytes for a request. Release them with [`pg_free`].
#[no_mangle]
pub extern "C" fn pg_alloc(length: usize) -> *mut u8 {
    let Ok(layout) = Layout::array::<u8>(length.max(1)) else {
        return std::ptr::null_mut();
    };
    // SAFETY: the layout has a nonzero size.
    unsafe { alloc(layout) }
}

/// Release a buffer from [`pg_alloc`].
///
/// # Safety
/// `pointer` must come from [`pg_alloc`] with the same `length`, and must not
/// be used afterwards.
#[no_mangle]
pub unsafe extern "C" fn pg_free(pointer: *mut u8, length: usize) {
    if pointer.is_null() {
        return;
    }
    if let Ok(layout) = Layout::array::<u8>(length.max(1)) {
        // SAFETY: the caller passes a live `pg_alloc` buffer of this length,
        // which was allocated with the same layout.
        unsafe { dealloc(pointer, layout) }
    }
}

/// Address of the text written by the latest call.
#[no_mangle]
pub extern "C" fn pg_out_ptr() -> *const u8 {
    OUTPUT.with_borrow(Vec::as_ptr)
}

/// Write the presets, solver defaults and shared stylesheet as JSON.
#[no_mangle]
pub extern "C" fn pg_catalog() -> i32 {
    write_json(&catalog())
}

/// Open a drawing from `{"dot", "graph", "solver", "options", "pins"}` JSON.
///
/// The reply holds a nonzero `handle`, the drawing's description and its
/// initial frame, or a message for the editor. A failed reply still lists
/// the graphs of the source, where it has any, so the reader can switch away
/// from one that cannot be drawn.
///
/// # Safety
/// `pointer` must address `length` initialized bytes.
#[no_mangle]
pub unsafe extern "C" fn pg_create(pointer: *const u8, length: usize) -> i32 {
    let request = if pointer.is_null() {
        &[]
    } else {
        // SAFETY: the caller passes `length` initialized bytes, which nothing
        // changes during this call.
        unsafe { slice::from_raw_parts(pointer, length) }
    };
    let opened = Playground::from_json(request).and_then(|mut playground| {
        let frame = playground.frame()?;
        Ok((playground, frame))
    });
    let (playground, frame) = match opened {
        Ok(opened) => opened,
        Err(error) => {
            return write_json(&Refused {
                ok: false,
                error: error.to_string(),
                outline: Outline::of_request(request),
            })
        }
    };
    SESSIONS.with_borrow_mut(|sessions| {
        let index = sessions
            .iter()
            .position(Option::is_none)
            .unwrap_or_else(|| {
                sessions.push(None);
                sessions.len() - 1
            });
        let playground = sessions[index].insert(playground);
        write_json(&Reply {
            ok: true,
            value: Created {
                handle: index as u32 + 1,
                description: playground.describe(),
                frame,
            },
        })
    })
}

/// Write the current frame without advancing the solver.
#[no_mangle]
pub extern "C" fn pg_frame(handle: u32) -> i32 {
    with_session(handle, |playground| write_reply(playground.frame())).unwrap_or(-1)
}

/// Advance the solver and write the new frame.
#[no_mangle]
pub extern "C" fn pg_step(handle: u32, iterations: u32) -> i32 {
    with_session(handle, |playground| {
        write_reply(playground.step(iterations as usize))
    })
    .unwrap_or(-1)
}

/// Roll the strip from flat (`0`) to its closed annulus (`1`).
#[no_mangle]
pub extern "C" fn pg_set_roll(handle: u32, roll: f64) {
    with_session(handle, |playground| playground.set_roll(roll));
}

/// Pull a vertex toward displayed coordinates.
#[no_mangle]
pub extern "C" fn pg_set_drag_node(handle: u32, node: u32, x: f64, y: f64) {
    with_session(handle, |playground| {
        playground.drag_node(node as usize, [x, y]);
    });
}

/// Pull an edge's middle or a dangling tip toward displayed coordinates.
#[no_mangle]
pub extern "C" fn pg_set_drag_edge(handle: u32, edge: u32, x: f64, y: f64) {
    with_session(handle, |playground| {
        playground.drag_edge(edge as usize, [x, y]);
    });
}

/// Pull both copies of an initial-state leg to one height.
#[no_mangle]
pub extern "C" fn pg_set_drag_seam_pair(handle: u32, left: u32, right: u32, x: f64, y: f64) {
    with_session(handle, |playground| {
        playground.drag_seam_pair(left as usize, right as usize, [x, y]);
    });
}

/// Let go of the dragged vertex or edge.
#[no_mangle]
pub extern "C" fn pg_clear_drag(handle: u32) {
    with_session(handle, Playground::clear_drag);
}

/// Pin (`pinned != 0`) or release a vertex; the reply explains a refusal.
#[no_mangle]
pub extern "C" fn pg_set_pinned(handle: u32, node: u32, pinned: u32) -> i32 {
    with_session(handle, |playground| {
        write_reply(
            playground
                .set_pinned(node as usize, pinned != 0)
                .map(|()| json!({})),
        )
    })
    .unwrap_or(-1)
}

/// Write the pinned vertices as `pins`, which `pg_create` keeps in a new drawing
/// of the same graph.
#[no_mangle]
pub extern "C" fn pg_pins(handle: u32) -> i32 {
    with_session(handle, |playground| {
        write_reply(Ok(json!({ "pins": playground.pins() })))
    })
    .unwrap_or(-1)
}

/// Release every pinned vertex.
#[no_mangle]
pub extern "C" fn pg_clear_pins(handle: u32) -> i32 {
    with_session(handle, |playground| {
        write_reply(playground.clear_pins().map(|()| json!({})))
    })
    .unwrap_or(-1)
}

/// Resume ImPrEd's cooling schedule at a fraction in `[0, 1)`.
#[no_mangle]
pub extern "C" fn pg_reheat(handle: u32, progress: f64) {
    with_session(handle, |playground| playground.reheat(progress));
}

/// Render the current geometry; the reply's `svg` is a complete document.
#[no_mangle]
pub extern "C" fn pg_render_svg(handle: u32, annulus: u32, interactive: u32) -> i32 {
    let options = SvgOptions {
        annulus: annulus != 0,
        interactive: interactive != 0,
    };
    with_session(handle, |playground| {
        write_reply(
            playground
                .render_svg(options)
                .map(|svg| json!({ "svg": svg })),
        )
    })
    .unwrap_or(-1)
}

/// Write a Typst document that draws the same graph, as the reply's `text`.
#[no_mangle]
pub extern "C" fn pg_export_typst(handle: u32, annulus: u32) -> i32 {
    with_session(handle, |playground| {
        write_reply(
            playground
                .export_typst(annulus != 0)
                .map(|text| json!({ "text": text })),
        )
    })
    .unwrap_or(-1)
}

/// Write the DOT source with pinned (`all == 0`) or all positions as `text`.
#[no_mangle]
pub extern "C" fn pg_export_dot(handle: u32, all: u32) -> i32 {
    let positions = if all == 0 {
        Positions::Pinned
    } else {
        Positions::All
    };
    with_session(handle, |playground| {
        write_reply(
            playground
                .export_dot(positions)
                .map(|text| json!({ "text": text })),
        )
    })
    .unwrap_or(-1)
}

/// Close a drawing. Its handle may be reused.
#[no_mangle]
pub extern "C" fn pg_drop(handle: u32) {
    let Some(index) = (handle as usize).checked_sub(1) else {
        return;
    };
    SESSIONS.with_borrow_mut(|sessions| {
        if let Some(session) = sessions.get_mut(index) {
            *session = None;
        }
    });
}
