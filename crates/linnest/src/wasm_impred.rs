//! Minimal browser-callable WebAssembly ABI for live interactive
//! [`linnet::half_edge::layout::impred::ImpredLayoutSession`].
//!
//! Compiled with `--target wasm32-unknown-unknown --no-default-features --features browser-impred`.
//! LLD dead-code-eliminates everything outside `ImpredLayoutSession` and `serde_json`,
//! keeping the gzipped browser kernel small enough to embed directly in standalone HTML.

#![cfg(all(target_arch = "wasm32", feature = "browser-impred"))]

use std::cell::RefCell;

use linnet::half_edge::layout::impred::{ImpredConfig, ImpredLayout, ImpredLayoutSession};
use serde::{Deserialize, Serialize};

#[derive(Deserialize)]
struct InitPayload {
    layout: ImpredLayout,
    config: ImpredConfig,
}

#[derive(Serialize)]
#[serde(rename_all = "kebab-case")]
struct FramePayload {
    nodes: Vec<[f64; 2]>,
    routes: Vec<Vec<[f64; 2]>>,
    iteration: usize,
    done: bool,
    max_movement: f64,
}

thread_local! {
    static SESSIONS: RefCell<Vec<Option<ImpredLayoutSession>>> = const { RefCell::new(Vec::new()) };
    static OUT_BUF: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

fn round3(v: f64) -> f64 {
    (v * 1000.0).round() / 1000.0
}

fn write_frame(session: &ImpredLayoutSession) -> i32 {
    let nodes = session
        .node_positions()
        .into_iter()
        .map(|[x, y]| [round3(x), round3(y)])
        .collect();
    let routes = session
        .route_polylines()
        .into_iter()
        .map(|r| r.into_iter().map(|[x, y]| [round3(x), round3(y)]).collect())
        .collect();
    let payload = FramePayload {
        nodes,
        routes,
        iteration: session.iterations(),
        done: session.done(),
        max_movement: round3(session.max_movement()),
    };
    let Ok(bytes) = serde_json::to_vec(&payload) else {
        return -1;
    };
    let len = bytes.len() as i32;
    OUT_BUF.with(|buf| {
        *buf.borrow_mut() = bytes;
    });
    len
}

/// Allocate `len` bytes in WASM linear memory for host-to-guest JSON input.
#[no_mangle]
pub extern "C" fn impred_alloc(len: usize) -> *mut u8 {
    let mut buf = Vec::<u8>::with_capacity(len);
    let ptr = buf.as_mut_ptr();
    std::mem::forget(buf);
    ptr
}

/// Free a buffer previously allocated by [`impred_alloc`].
#[no_mangle]
pub unsafe extern "C" fn impred_free(ptr: *mut u8, len: usize) {
    if !ptr.is_null() && len > 0 {
        drop(Vec::from_raw_parts(ptr, 0, len));
    }
}

/// Pointer to the latest JSON frame written by [`impred_frame`] or [`impred_step`].
#[no_mangle]
pub extern "C" fn impred_out_ptr() -> *const u8 {
    OUT_BUF.with(|buf| buf.borrow().as_ptr())
}

/// Create a live [`ImpredLayoutSession`] from JSON `{ "layout": ..., "config": ... }`.
/// Returns a 1-based session handle (`> 0`), or `0` on error.
#[no_mangle]
pub unsafe extern "C" fn impred_create(ptr: *const u8, len: usize) -> u32 {
    if ptr.is_null() || len == 0 {
        return 0;
    }
    let slice = std::slice::from_raw_parts(ptr, len);
    let Ok(payload) = serde_json::from_slice::<InitPayload>(slice) else {
        return 0;
    };
    let Ok(mut session) = ImpredLayoutSession::new(payload.layout, payload.config) else {
        return 0;
    };
    session.set_settled();
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some((idx, slot)) = list.iter_mut().enumerate().find(|(_, s)| s.is_none()) {
            *slot = Some(session);
            return (idx + 1) as u32;
        }
        list.push(Some(session));
        list.len() as u32
    })
}

/// Write the current geometry frame into the output buffer; returns byte length or `-1`.
#[no_mangle]
pub extern "C" fn impred_frame(handle: u32) -> i32 {
    if handle == 0 {
        return -1;
    }
    SESSIONS.with(|list| {
        let list = list.borrow();
        match list.get((handle - 1) as usize).and_then(Option::as_ref) {
            Some(session) => write_frame(session),
            None => -1,
        }
    })
}

/// Advance the live ImPrEd session by `iterations` crossing-free steps and write the frame.
#[no_mangle]
pub extern "C" fn impred_step(handle: u32, iterations: u32) -> i32 {
    if handle == 0 {
        return -1;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) else {
            return -1;
        };
        if session.step(iterations as usize).is_err() {
            return -1;
        }
        write_frame(session)
    })
}

/// Pull vertex `node` toward `(x, y)` under ImPrEd's crossing-free constraints.
#[no_mangle]
pub extern "C" fn impred_set_drag(handle: u32, node: u32, x: f64, y: f64) {
    if handle == 0 {
        return;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) {
            session.set_drag(node as usize, x, y);
        }
    });
}

/// Pull an internal edge midpoint or dangling half-edge tip toward `(x, y)`.
#[no_mangle]
pub extern "C" fn impred_set_drag_edge(handle: u32, edge: u32, x: f64, y: f64) {
    if handle == 0 {
        return;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) {
            session.set_drag_edge(edge as usize, x, y);
        }
    });
}

/// Pull a glued pair of left/right seam half-edges together to strip height `y`.
#[no_mangle]
pub extern "C" fn impred_set_drag_seam_pair(handle: u32, left_edge: u32, right_edge: u32, y: f64) {
    if handle == 0 {
        return;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) {
            session.set_drag_seam_pair(left_edge as usize, right_edge as usize, y);
        }
    });
}

/// Stop dragging and leave a warm relaxation tail.
#[no_mangle]
pub extern "C" fn impred_clear_drag(handle: u32) {
    if handle == 0 {
        return;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) {
            session.clear_drag();
        }
    });
}

/// Pin (`pinned != 0`) or unpin (`pinned == 0`) vertex `node`. Returns `1` on success, `0` on failure.
#[no_mangle]
pub extern "C" fn impred_set_pinned(handle: u32, node: u32, pinned: u32) -> u32 {
    if handle == 0 {
        return 0;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) else {
            return 0;
        };
        u32::from(session.set_pinned(node as usize, pinned != 0).is_ok())
    })
}

/// Clear all user-applied vertex pins.
#[no_mangle]
pub extern "C" fn impred_clear_pins(handle: u32) {
    if handle == 0 {
        return;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) {
            let _ = session.clear_pins();
        }
    });
}

/// Reheat the cooling schedule to `warm_u` in `[0, 1)`.
#[no_mangle]
pub extern "C" fn impred_reheat(handle: u32, warm_u: f64) {
    if handle == 0 {
        return;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some(session) = list.get_mut((handle - 1) as usize).and_then(Option::as_mut) {
            session.reheat(warm_u);
        }
    });
}

/// Release a live session handle.
#[no_mangle]
pub extern "C" fn impred_drop(handle: u32) {
    if handle == 0 {
        return;
    }
    SESSIONS.with(|list| {
        let mut list = list.borrow_mut();
        if let Some(slot) = list.get_mut((handle - 1) as usize) {
            *slot = None;
        }
    });
}
