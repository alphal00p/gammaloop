import { a as e } from "./rolldown-runtime-Cb76FRpK.js";
import { f as t, g as n, h as r, m as i, p as a, u as o } from "./button-DdXAm8iz.js";
import { t as s } from "./react-ofJbxM4x.js";
import { t as c } from "./compiler-runtime-Cj8ZWiNS.js";
import { c as l, d as u, g as d, l as f, s as p, u as m } from "./tooltip-qB8NlSqV.js";
import { t as h } from "./check-B7cIK6gb.js";
import { A as g, M as _, O as v, _ as y, f as b, g as x, h as S, j as C, k as w, m as T, p as E, v as D, y as O } from "./select-C6plhmZr.js";
import { t as k } from "./clsx-CoeGtWvn.js";
import { t as A } from "./react-dom-BUgJ-ab_.js";
import { t as j } from "./jsx-runtime-DgDPJV9S.js";
import { Ct as M, Et as N, K as P, Q as F, Tt as I, X as L, Y as ee, bt as te, ft as ne, gt as re, lt as ie, mt as ae, pt as oe, ut as se, vt as R, wt as ce, xt as le, yt as ue } from "./use-restore-focus-D5D9xEjZ.js";
import { i as de, n as fe, r as pe, s as me } from "./label-BslhXqL6.js";
import { t as he } from "./debounce-C3jyATpc.js";
import { A as ge } from "./useTheme-DzXmYZ5V.js";
import { t as _e } from "./once-BtE-wKRL.js";
var ve = d("chevron-right", [["path", {
	d: "m9 18 6-6-6-6",
	key: "mthhwq"
}]]), ye = d("circle", [["circle", {
	cx: "12",
	cy: "12",
	r: "10",
	key: "1mglay"
}]]), be = d("search", [["path", {
	d: "m21 21-4.34-4.34",
	key: "14j7rj"
}], ["circle", {
	cx: "11",
	cy: "11",
	r: "8",
	key: "4ej97u"
}]]), z = /* @__PURE__ */ e(s(), 1), B = j(), xe = "rovingFocusGroup.onEntryFocus", Se = {
	bubbles: !1,
	cancelable: !0
}, Ce = "RovingFocusGroup", [we, Te, Ee] = w(Ce), [De, Oe] = ce(Ce, [Ee]), [ke, Ae] = De(Ce), je = z.forwardRef((e, t) => /* @__PURE__ */ (0, B.jsx)(we.Provider, {
	scope: e.__scopeRovingFocusGroup,
	children: /* @__PURE__ */ (0, B.jsx)(we.Slot, {
		scope: e.__scopeRovingFocusGroup,
		children: /* @__PURE__ */ (0, B.jsx)(Me, {
			...e,
			ref: t
		})
	})
}));
je.displayName = Ce;
var Me = z.forwardRef((e, t) => {
	let { __scopeRovingFocusGroup: n, orientation: r, loop: i = !1, dir: o, currentTabStopId: s, defaultCurrentTabStopId: c, onCurrentTabStopIdChange: l, onEntryFocus: u, preventScrollOnEntryFocus: d = !1, ...f } = e, p = z.useRef(null), m = a(t, p), h = v(o), [g, _] = le({
		prop: s,
		defaultProp: c ?? null,
		onChange: l,
		caller: Ce
	}), [y, b] = z.useState(!1), x = R(u), S = Te(n), C = z.useRef(!1), [w, T] = z.useState(0);
	return z.useEffect(() => {
		let e = p.current;
		if (e) return e.addEventListener(xe, x), () => e.removeEventListener(xe, x);
	}, [x]), /* @__PURE__ */ (0, B.jsx)(ke, {
		scope: n,
		orientation: r,
		dir: h,
		loop: i,
		currentTabStopId: g,
		onItemFocus: z.useCallback((e) => _(e), [_]),
		onItemShiftTab: z.useCallback(() => b(!0), []),
		onFocusableItemAdd: z.useCallback(() => T((e) => e + 1), []),
		onFocusableItemRemove: z.useCallback(() => T((e) => e - 1), []),
		children: /* @__PURE__ */ (0, B.jsx)(I.div, {
			tabIndex: y || w === 0 ? -1 : 0,
			"data-orientation": r,
			...f,
			ref: m,
			style: {
				outline: "none",
				...e.style
			},
			onMouseDown: M(e.onMouseDown, () => {
				C.current = !0;
			}),
			onFocus: M(e.onFocus, (e) => {
				let t = !C.current;
				if (e.target === e.currentTarget && t && !y) {
					let t = new CustomEvent(xe, Se);
					if (e.currentTarget.dispatchEvent(t), !t.defaultPrevented) {
						let e = S().filter((e) => e.focusable);
						Re([
							e.find((e) => e.active),
							e.find((e) => e.id === g),
							...e
						].filter(Boolean).map((e) => e.ref.current), d);
					}
				}
				C.current = !1;
			}),
			onBlur: M(e.onBlur, () => b(!1))
		})
	});
}), Ne = "RovingFocusGroupItem", Pe = z.forwardRef((e, t) => {
	let { __scopeRovingFocusGroup: n, focusable: r = !0, active: i = !1, tabStopId: a, children: o, ...s } = e, c = ue(), l = a || c, u = Ae(Ne, n), d = u.currentTabStopId === l, f = Te(n), { onFocusableItemAdd: p, onFocusableItemRemove: m, currentTabStopId: h } = u;
	return z.useEffect(() => {
		if (r) return p(), () => m();
	}, [
		r,
		p,
		m
	]), /* @__PURE__ */ (0, B.jsx)(we.ItemSlot, {
		scope: n,
		id: l,
		focusable: r,
		active: i,
		children: /* @__PURE__ */ (0, B.jsx)(I.span, {
			tabIndex: d ? 0 : -1,
			"data-orientation": u.orientation,
			...s,
			ref: t,
			onMouseDown: M(e.onMouseDown, (e) => {
				r ? u.onItemFocus(l) : e.preventDefault();
			}),
			onFocus: M(e.onFocus, () => u.onItemFocus(l)),
			onKeyDown: M(e.onKeyDown, (e) => {
				if (e.key === "Tab" && e.shiftKey) {
					u.onItemShiftTab();
					return;
				}
				if (e.target !== e.currentTarget) return;
				let t = Le(e, u.orientation, u.dir);
				if (t !== void 0) {
					if (e.metaKey || e.ctrlKey || e.altKey || e.shiftKey) return;
					e.preventDefault();
					let n = f().filter((e) => e.focusable).map((e) => e.ref.current);
					if (t === "last") n.reverse();
					else if (t === "prev" || t === "next") {
						t === "prev" && n.reverse();
						let r = n.indexOf(e.currentTarget);
						n = u.loop ? ze(n, r + 1) : n.slice(r + 1);
					}
					setTimeout(() => Re(n));
				}
			}),
			children: typeof o == "function" ? o({
				isCurrentTabStop: d,
				hasTabStop: h != null
			}) : o
		})
	});
});
Pe.displayName = Ne;
var Fe = {
	ArrowLeft: "prev",
	ArrowUp: "prev",
	ArrowRight: "next",
	ArrowDown: "next",
	PageUp: "first",
	Home: "first",
	PageDown: "last",
	End: "last"
};
function Ie(e, t) {
	return t === "rtl" ? e === "ArrowLeft" ? "ArrowRight" : e === "ArrowRight" ? "ArrowLeft" : e : e;
}
function Le(e, t, n) {
	let r = Ie(e.key, n);
	if (!(t === "vertical" && ["ArrowLeft", "ArrowRight"].includes(r)) && !(t === "horizontal" && ["ArrowUp", "ArrowDown"].includes(r))) return Fe[r];
}
function Re(e, t = !1) {
	let n = document.activeElement;
	for (let r of e) if (r === n || (r.focus({ preventScroll: t }), document.activeElement !== n)) return;
}
function ze(e, t) {
	return e.map((n, r) => e[(t + r) % e.length]);
}
var Be = je, Ve = Pe, He = ["Enter", " "], Ue = [
	"ArrowDown",
	"PageUp",
	"Home"
], We = [
	"ArrowUp",
	"PageDown",
	"End"
], Ge = [...Ue, ...We], Ke = {
	ltr: [...He, "ArrowRight"],
	rtl: [...He, "ArrowLeft"]
}, qe = {
	ltr: ["ArrowLeft"],
	rtl: ["ArrowRight"]
}, Je = "Menu", [Ye, Xe, Ze] = w(Je), [Qe, $e] = ce(Je, [
	Ze,
	u,
	Oe
]), et = u(), tt = Oe(), [nt, rt] = Qe(Je), [it, at] = Qe(Je), ot = (e) => {
	let { __scopeMenu: t, open: n = !1, children: r, dir: i, onOpenChange: a, modal: o = !0 } = e, s = et(t), [c, l] = z.useState(null), u = z.useRef(!1), d = R(a), f = v(i);
	return z.useEffect(() => {
		let e = () => {
			u.current = !0, document.addEventListener("pointerdown", t, {
				capture: !0,
				once: !0
			}), document.addEventListener("pointermove", t, {
				capture: !0,
				once: !0
			});
		}, t = () => u.current = !1;
		return document.addEventListener("keydown", e, { capture: !0 }), () => {
			document.removeEventListener("keydown", e, { capture: !0 }), document.removeEventListener("pointerdown", t, { capture: !0 }), document.removeEventListener("pointermove", t, { capture: !0 });
		};
	}, []), /* @__PURE__ */ (0, B.jsx)(m, {
		...s,
		children: /* @__PURE__ */ (0, B.jsx)(nt, {
			scope: t,
			open: n,
			onOpenChange: d,
			content: c,
			onContentChange: l,
			children: /* @__PURE__ */ (0, B.jsx)(it, {
				scope: t,
				onClose: z.useCallback(() => d(!1), [d]),
				isUsingKeyboardRef: u,
				dir: f,
				modal: o,
				children: r
			})
		})
	});
};
ot.displayName = Je;
var st = "MenuAnchor", ct = z.forwardRef((e, t) => {
	let { __scopeMenu: n, ...r } = e, i = et(n);
	return /* @__PURE__ */ (0, B.jsx)(p, {
		...i,
		...r,
		ref: t
	});
});
ct.displayName = st;
var lt = "MenuPortal", [ut, dt] = Qe(lt, { forceMount: void 0 }), ft = (e) => {
	let { __scopeMenu: t, forceMount: n, children: r, container: i } = e, a = rt(lt, t);
	return /* @__PURE__ */ (0, B.jsx)(ut, {
		scope: t,
		forceMount: n,
		children: /* @__PURE__ */ (0, B.jsx)(te, {
			present: n || a.open,
			children: /* @__PURE__ */ (0, B.jsx)(oe, {
				asChild: !0,
				container: i,
				children: r
			})
		})
	});
};
ft.displayName = lt;
var V = "MenuContent", [pt, mt] = Qe(V), ht = z.forwardRef((e, t) => {
	let n = dt(V, e.__scopeMenu), { forceMount: r = n.forceMount, ...i } = e, a = rt(V, e.__scopeMenu), o = at(V, e.__scopeMenu);
	return /* @__PURE__ */ (0, B.jsx)(Ye.Provider, {
		scope: e.__scopeMenu,
		children: /* @__PURE__ */ (0, B.jsx)(te, {
			present: r || a.open,
			children: /* @__PURE__ */ (0, B.jsx)(Ye.Slot, {
				scope: e.__scopeMenu,
				children: o.modal ? /* @__PURE__ */ (0, B.jsx)(gt, {
					...i,
					ref: t
				}) : /* @__PURE__ */ (0, B.jsx)(_t, {
					...i,
					ref: t
				})
			})
		})
	});
}), gt = z.forwardRef((e, t) => {
	let n = rt(V, e.__scopeMenu), r = z.useRef(null), i = a(t, r);
	return z.useEffect(() => {
		let e = r.current;
		if (e) return ie(e);
	}, []), /* @__PURE__ */ (0, B.jsx)(yt, {
		...e,
		ref: i,
		trapFocus: n.open,
		disableOutsidePointerEvents: n.open,
		disableOutsideScroll: !0,
		onFocusOutside: M(e.onFocusOutside, (e) => e.preventDefault(), { checkForDefaultPrevented: !1 }),
		onDismiss: () => n.onOpenChange(!1)
	});
}), _t = z.forwardRef((e, t) => {
	let n = rt(V, e.__scopeMenu);
	return /* @__PURE__ */ (0, B.jsx)(yt, {
		...e,
		ref: t,
		trapFocus: !1,
		disableOutsidePointerEvents: !1,
		disableOutsideScroll: !1,
		onDismiss: () => n.onOpenChange(!1)
	});
}), vt = o("MenuContent.ScrollLock"), yt = z.forwardRef((e, t) => {
	let { __scopeMenu: n, loop: r = !1, trapFocus: i, onOpenAutoFocus: o, onCloseAutoFocus: s, disableOutsidePointerEvents: c, onEntryFocus: l, onEscapeKeyDown: u, onPointerDownOutside: d, onFocusOutside: p, onInteractOutside: m, onDismiss: h, disableOutsideScroll: g, ..._ } = e, v = rt(V, n), y = at(V, n), b = et(n), x = tt(n), S = Xe(n), [C, w] = z.useState(null), T = z.useRef(null), E = a(t, T, v.onContentChange), D = z.useRef(0), O = z.useRef(""), k = z.useRef(0), A = z.useRef(null), j = z.useRef("right"), N = z.useRef(0), P = g ? se : z.Fragment, F = g ? {
		as: vt,
		allowPinchZoom: !0
	} : void 0, I = (e) => {
		let t = O.current + e, n = S().filter((e) => !e.disabled), r = document.activeElement, i = n.find((e) => e.ref.current === r)?.textValue, a = rn(n.map((e) => e.textValue), t, i), o = n.find((e) => e.textValue === a)?.ref.current;
		(function e(t) {
			O.current = t, window.clearTimeout(D.current), t !== "" && (D.current = window.setTimeout(() => e(""), 1e3));
		})(t), o && setTimeout(() => o.focus());
	};
	z.useEffect(() => () => window.clearTimeout(D.current), []), ne();
	let L = z.useCallback((e) => j.current === A.current?.side && on(e, A.current?.area), []);
	return /* @__PURE__ */ (0, B.jsx)(pt, {
		scope: n,
		searchRef: O,
		onItemEnter: z.useCallback((e) => {
			L(e) && e.preventDefault();
		}, [L]),
		onItemLeave: z.useCallback((e) => {
			L(e) || (T.current?.focus(), w(null));
		}, [L]),
		onTriggerLeave: z.useCallback((e) => {
			L(e) && e.preventDefault();
		}, [L]),
		pointerGraceTimerRef: k,
		onPointerGraceIntentChange: z.useCallback((e) => {
			A.current = e;
		}, []),
		children: /* @__PURE__ */ (0, B.jsx)(P, {
			...F,
			children: /* @__PURE__ */ (0, B.jsx)(ae, {
				asChild: !0,
				trapped: i,
				onMountAutoFocus: M(o, (e) => {
					e.preventDefault(), T.current?.focus({ preventScroll: !0 });
				}),
				onUnmountAutoFocus: s,
				children: /* @__PURE__ */ (0, B.jsx)(re, {
					asChild: !0,
					disableOutsidePointerEvents: c,
					onEscapeKeyDown: u,
					onPointerDownOutside: d,
					onFocusOutside: p,
					onInteractOutside: m,
					onDismiss: h,
					children: /* @__PURE__ */ (0, B.jsx)(Be, {
						asChild: !0,
						...x,
						dir: y.dir,
						orientation: "vertical",
						loop: r,
						currentTabStopId: C,
						onCurrentTabStopIdChange: w,
						onEntryFocus: M(l, (e) => {
							y.isUsingKeyboardRef.current || e.preventDefault();
						}),
						preventScrollOnEntryFocus: !0,
						children: /* @__PURE__ */ (0, B.jsx)(f, {
							role: "menu",
							"aria-orientation": "vertical",
							"data-state": Qt(v.open),
							"data-radix-menu-content": "",
							dir: y.dir,
							...b,
							..._,
							ref: E,
							style: {
								outline: "none",
								..._.style
							},
							onKeyDown: M(_.onKeyDown, (e) => {
								let t = e.target.closest("[data-radix-menu-content]") === e.currentTarget, n = e.ctrlKey || e.altKey || e.metaKey, r = e.key.length === 1;
								t && (e.key === "Tab" && e.preventDefault(), !n && r && I(e.key));
								let i = T.current;
								if (e.target !== i || !Ge.includes(e.key)) return;
								e.preventDefault();
								let a = S().filter((e) => !e.disabled).map((e) => e.ref.current);
								We.includes(e.key) && a.reverse(), tn(a);
							}),
							onBlur: M(e.onBlur, (e) => {
								e.currentTarget.contains(e.target) || (window.clearTimeout(D.current), O.current = "");
							}),
							onPointerMove: M(e.onPointerMove, sn((e) => {
								let t = e.target, n = N.current !== e.clientX;
								if (e.currentTarget.contains(t) && n) {
									let t = e.clientX > N.current ? "right" : "left";
									j.current = t, N.current = e.clientX;
								}
							}))
						})
					})
				})
			})
		})
	});
});
ht.displayName = V;
var bt = "MenuGroup", xt = z.forwardRef((e, t) => {
	let { __scopeMenu: n, ...r } = e;
	return /* @__PURE__ */ (0, B.jsx)(I.div, {
		role: "group",
		...r,
		ref: t
	});
});
xt.displayName = bt;
var St = "MenuLabel", Ct = z.forwardRef((e, t) => {
	let { __scopeMenu: n, ...r } = e;
	return /* @__PURE__ */ (0, B.jsx)(I.div, {
		...r,
		ref: t
	});
});
Ct.displayName = St;
var wt = "MenuItem", Tt = "menu.itemSelect", Et = z.forwardRef((e, t) => {
	let { disabled: n = !1, onSelect: r, ...i } = e, o = z.useRef(null), s = at(wt, e.__scopeMenu), c = mt(wt, e.__scopeMenu), l = a(t, o), u = z.useRef(!1), d = () => {
		let e = o.current;
		if (!n && e) {
			let t = new CustomEvent(Tt, {
				bubbles: !0,
				cancelable: !0
			});
			e.addEventListener(Tt, (e) => r?.(e), { once: !0 }), N(e, t), t.defaultPrevented ? u.current = !1 : s.onClose();
		}
	};
	return /* @__PURE__ */ (0, B.jsx)(Dt, {
		...i,
		ref: l,
		disabled: n,
		onClick: M(e.onClick, d),
		onPointerDown: (t) => {
			e.onPointerDown?.(t), u.current = !0;
		},
		onPointerUp: M(e.onPointerUp, (e) => {
			u.current || e.currentTarget?.click();
		}),
		onKeyDown: M(e.onKeyDown, (e) => {
			let t = c.searchRef.current !== "";
			n || t && e.key === " " || He.includes(e.key) && (e.currentTarget.click(), e.preventDefault());
		})
	});
});
Et.displayName = wt;
var Dt = z.forwardRef((e, t) => {
	let { __scopeMenu: n, disabled: r = !1, textValue: i, ...o } = e, s = mt(wt, n), c = tt(n), l = z.useRef(null), u = a(t, l), [d, f] = z.useState(!1), [p, m] = z.useState("");
	return z.useEffect(() => {
		let e = l.current;
		e && m((e.textContent ?? "").trim());
	}, [o.children]), /* @__PURE__ */ (0, B.jsx)(Ye.ItemSlot, {
		scope: n,
		disabled: r,
		textValue: i ?? p,
		children: /* @__PURE__ */ (0, B.jsx)(Ve, {
			asChild: !0,
			...c,
			focusable: !r,
			children: /* @__PURE__ */ (0, B.jsx)(I.div, {
				role: "menuitem",
				"data-highlighted": d ? "" : void 0,
				"aria-disabled": r || void 0,
				"data-disabled": r ? "" : void 0,
				...o,
				ref: u,
				onPointerMove: M(e.onPointerMove, sn((e) => {
					r ? s.onItemLeave(e) : (s.onItemEnter(e), e.defaultPrevented || e.currentTarget.focus({ preventScroll: !0 }));
				})),
				onPointerLeave: M(e.onPointerLeave, sn((e) => s.onItemLeave(e))),
				onFocus: M(e.onFocus, () => f(!0)),
				onBlur: M(e.onBlur, () => f(!1))
			})
		})
	});
}), Ot = "MenuCheckboxItem", kt = z.forwardRef((e, t) => {
	let { checked: n = !1, onCheckedChange: r, ...i } = e;
	return /* @__PURE__ */ (0, B.jsx)(Lt, {
		scope: e.__scopeMenu,
		checked: n,
		children: /* @__PURE__ */ (0, B.jsx)(Et, {
			role: "menuitemcheckbox",
			"aria-checked": $t(n) ? "mixed" : n,
			...i,
			ref: t,
			"data-state": en(n),
			onSelect: M(i.onSelect, () => r?.($t(n) ? !0 : !n), { checkForDefaultPrevented: !1 })
		})
	});
});
kt.displayName = Ot;
var At = "MenuRadioGroup", [jt, Mt] = Qe(At, {
	value: void 0,
	onValueChange: () => {}
}), Nt = z.forwardRef((e, t) => {
	let { value: n, onValueChange: r, ...i } = e, a = R(r);
	return /* @__PURE__ */ (0, B.jsx)(jt, {
		scope: e.__scopeMenu,
		value: n,
		onValueChange: a,
		children: /* @__PURE__ */ (0, B.jsx)(xt, {
			...i,
			ref: t
		})
	});
});
Nt.displayName = At;
var Pt = "MenuRadioItem", Ft = z.forwardRef((e, t) => {
	let { value: n, ...r } = e, i = Mt(Pt, e.__scopeMenu), a = n === i.value;
	return /* @__PURE__ */ (0, B.jsx)(Lt, {
		scope: e.__scopeMenu,
		checked: a,
		children: /* @__PURE__ */ (0, B.jsx)(Et, {
			role: "menuitemradio",
			"aria-checked": a,
			...r,
			ref: t,
			"data-state": en(a),
			onSelect: M(r.onSelect, () => i.onValueChange?.(n), { checkForDefaultPrevented: !1 })
		})
	});
});
Ft.displayName = Pt;
var It = "MenuItemIndicator", [Lt, Rt] = Qe(It, { checked: !1 }), zt = z.forwardRef((e, t) => {
	let { __scopeMenu: n, forceMount: r, ...i } = e, a = Rt(It, n);
	return /* @__PURE__ */ (0, B.jsx)(te, {
		present: r || $t(a.checked) || a.checked === !0,
		children: /* @__PURE__ */ (0, B.jsx)(I.span, {
			...i,
			ref: t,
			"data-state": en(a.checked)
		})
	});
});
zt.displayName = It;
var Bt = "MenuSeparator", Vt = z.forwardRef((e, t) => {
	let { __scopeMenu: n, ...r } = e;
	return /* @__PURE__ */ (0, B.jsx)(I.div, {
		role: "separator",
		"aria-orientation": "horizontal",
		...r,
		ref: t
	});
});
Vt.displayName = Bt;
var Ht = "MenuArrow", Ut = z.forwardRef((e, t) => {
	let { __scopeMenu: n, ...r } = e, i = et(n);
	return /* @__PURE__ */ (0, B.jsx)(l, {
		...i,
		...r,
		ref: t
	});
});
Ut.displayName = Ht;
var Wt = "MenuSub", [Gt, Kt] = Qe(Wt), qt = (e) => {
	let { __scopeMenu: t, children: n, open: r = !1, onOpenChange: i } = e, a = rt(Wt, t), o = et(t), [s, c] = z.useState(null), [l, u] = z.useState(null), d = R(i);
	return z.useEffect(() => (a.open === !1 && d(!1), () => d(!1)), [a.open, d]), /* @__PURE__ */ (0, B.jsx)(m, {
		...o,
		children: /* @__PURE__ */ (0, B.jsx)(nt, {
			scope: t,
			open: r,
			onOpenChange: d,
			content: l,
			onContentChange: u,
			children: /* @__PURE__ */ (0, B.jsx)(Gt, {
				scope: t,
				contentId: ue(),
				triggerId: ue(),
				trigger: s,
				onTriggerChange: c,
				children: n
			})
		})
	});
};
qt.displayName = Wt;
var Jt = "MenuSubTrigger", Yt = z.forwardRef((e, n) => {
	let r = rt(Jt, e.__scopeMenu), i = at(Jt, e.__scopeMenu), a = Kt(Jt, e.__scopeMenu), o = mt(Jt, e.__scopeMenu), s = z.useRef(null), { pointerGraceTimerRef: c, onPointerGraceIntentChange: l } = o, u = { __scopeMenu: e.__scopeMenu }, d = z.useCallback(() => {
		s.current && window.clearTimeout(s.current), s.current = null;
	}, []);
	return z.useEffect(() => d, [d]), z.useEffect(() => {
		let e = c.current;
		return () => {
			window.clearTimeout(e), l(null);
		};
	}, [c, l]), /* @__PURE__ */ (0, B.jsx)(ct, {
		asChild: !0,
		...u,
		children: /* @__PURE__ */ (0, B.jsx)(Dt, {
			id: a.triggerId,
			"aria-haspopup": "menu",
			"aria-expanded": r.open,
			"aria-controls": a.contentId,
			"data-state": Qt(r.open),
			...e,
			ref: t(n, a.onTriggerChange),
			onClick: (t) => {
				e.onClick?.(t), !(e.disabled || t.defaultPrevented) && (t.currentTarget.focus(), r.open || r.onOpenChange(!0));
			},
			onPointerMove: M(e.onPointerMove, sn((t) => {
				o.onItemEnter(t), !t.defaultPrevented && !e.disabled && !r.open && !s.current && (o.onPointerGraceIntentChange(null), s.current = window.setTimeout(() => {
					r.onOpenChange(!0), d();
				}, 100));
			})),
			onPointerLeave: M(e.onPointerLeave, sn((e) => {
				d();
				let t = r.content?.getBoundingClientRect();
				if (t) {
					let n = r.content?.dataset.side, i = n === "right", a = i ? -5 : 5, s = t[i ? "left" : "right"], l = t[i ? "right" : "left"];
					o.onPointerGraceIntentChange({
						area: [
							{
								x: e.clientX + a,
								y: e.clientY
							},
							{
								x: s,
								y: t.top
							},
							{
								x: l,
								y: t.top
							},
							{
								x: l,
								y: t.bottom
							},
							{
								x: s,
								y: t.bottom
							}
						],
						side: n
					}), window.clearTimeout(c.current), c.current = window.setTimeout(() => o.onPointerGraceIntentChange(null), 300);
				} else {
					if (o.onTriggerLeave(e), e.defaultPrevented) return;
					o.onPointerGraceIntentChange(null);
				}
			})),
			onKeyDown: M(e.onKeyDown, (t) => {
				let n = o.searchRef.current !== "";
				e.disabled || n && t.key === " " || Ke[i.dir].includes(t.key) && (r.onOpenChange(!0), r.content?.focus(), t.preventDefault());
			})
		})
	});
});
Yt.displayName = Jt;
var Xt = "MenuSubContent", Zt = z.forwardRef((e, t) => {
	let n = dt(V, e.__scopeMenu), { forceMount: r = n.forceMount, ...i } = e, o = rt(V, e.__scopeMenu), s = at(V, e.__scopeMenu), c = Kt(Xt, e.__scopeMenu), l = z.useRef(null), u = a(t, l);
	return /* @__PURE__ */ (0, B.jsx)(Ye.Provider, {
		scope: e.__scopeMenu,
		children: /* @__PURE__ */ (0, B.jsx)(te, {
			present: r || o.open,
			children: /* @__PURE__ */ (0, B.jsx)(Ye.Slot, {
				scope: e.__scopeMenu,
				children: /* @__PURE__ */ (0, B.jsx)(yt, {
					id: c.contentId,
					"aria-labelledby": c.triggerId,
					...i,
					ref: u,
					align: "start",
					side: s.dir === "rtl" ? "left" : "right",
					disableOutsidePointerEvents: !1,
					disableOutsideScroll: !1,
					trapFocus: !1,
					onOpenAutoFocus: (e) => {
						s.isUsingKeyboardRef.current && l.current?.focus(), e.preventDefault();
					},
					onCloseAutoFocus: (e) => e.preventDefault(),
					onFocusOutside: M(e.onFocusOutside, (e) => {
						e.target !== c.trigger && o.onOpenChange(!1);
					}),
					onEscapeKeyDown: M(e.onEscapeKeyDown, (e) => {
						s.onClose(), e.preventDefault();
					}),
					onKeyDown: M(e.onKeyDown, (e) => {
						let t = e.currentTarget.contains(e.target), n = qe[s.dir].includes(e.key);
						t && n && (o.onOpenChange(!1), c.trigger?.focus(), e.preventDefault());
					})
				})
			})
		})
	});
});
Zt.displayName = Xt;
function Qt(e) {
	return e ? "open" : "closed";
}
function $t(e) {
	return e === "indeterminate";
}
function en(e) {
	return $t(e) ? "indeterminate" : e ? "checked" : "unchecked";
}
function tn(e) {
	let t = document.activeElement;
	for (let n of e) if (n === t || (n.focus(), document.activeElement !== t)) return;
}
function nn(e, t) {
	return e.map((n, r) => e[(t + r) % e.length]);
}
function rn(e, t, n) {
	let r = t.length > 1 && Array.from(t).every((e) => e === t[0]) ? t[0] : t, i = n ? e.indexOf(n) : -1, a = nn(e, Math.max(i, 0));
	r.length === 1 && (a = a.filter((e) => e !== n));
	let o = a.find((e) => e.toLowerCase().startsWith(r.toLowerCase()));
	return o === n ? void 0 : o;
}
function an(e, t) {
	let { x: n, y: r } = e, i = !1;
	for (let e = 0, a = t.length - 1; e < t.length; a = e++) {
		let o = t[e], s = t[a], c = o.x, l = o.y, u = s.x, d = s.y;
		l > r != d > r && n < (u - c) * (r - l) / (d - l) + c && (i = !i);
	}
	return i;
}
function on(e, t) {
	return t ? an({
		x: e.clientX,
		y: e.clientY
	}, t) : !1;
}
function sn(e) {
	return (t) => t.pointerType === "mouse" ? e(t) : void 0;
}
var cn = ot, ln = ct, un = ft, dn = ht, fn = xt, pn = Ct, mn = Et, hn = kt, gn = Nt, _n = Ft, vn = zt, yn = Vt, bn = Ut, xn = qt, Sn = Yt, Cn = Zt, wn = "DropdownMenu", [Tn, En] = ce(wn, [$e]), H = $e(), [Dn, On] = Tn(wn), kn = (e) => {
	let { __scopeDropdownMenu: t, children: n, dir: r, open: i, defaultOpen: a, onOpenChange: o, modal: s = !0 } = e, c = H(t), l = z.useRef(null), [u, d] = le({
		prop: i,
		defaultProp: a ?? !1,
		onChange: o,
		caller: wn
	});
	return /* @__PURE__ */ (0, B.jsx)(Dn, {
		scope: t,
		triggerId: ue(),
		triggerRef: l,
		contentId: ue(),
		open: u,
		onOpenChange: d,
		onOpenToggle: z.useCallback(() => d((e) => !e), [d]),
		modal: s,
		children: /* @__PURE__ */ (0, B.jsx)(cn, {
			...c,
			open: u,
			onOpenChange: d,
			dir: r,
			modal: s,
			children: n
		})
	});
};
kn.displayName = wn;
var An = "DropdownMenuTrigger", jn = z.forwardRef((e, n) => {
	let { __scopeDropdownMenu: r, disabled: i = !1, ...a } = e, o = On(An, r), s = H(r);
	return /* @__PURE__ */ (0, B.jsx)(ln, {
		asChild: !0,
		...s,
		children: /* @__PURE__ */ (0, B.jsx)(I.button, {
			type: "button",
			id: o.triggerId,
			"aria-haspopup": "menu",
			"aria-expanded": o.open,
			"aria-controls": o.open ? o.contentId : void 0,
			"data-state": o.open ? "open" : "closed",
			"data-disabled": i ? "" : void 0,
			disabled: i,
			...a,
			ref: t(n, o.triggerRef),
			onPointerDown: M(e.onPointerDown, (e) => {
				!i && e.button === 0 && e.ctrlKey === !1 && (o.onOpenToggle(), o.open || e.preventDefault());
			}),
			onKeyDown: M(e.onKeyDown, (e) => {
				i || (["Enter", " "].includes(e.key) && o.onOpenToggle(), e.key === "ArrowDown" && o.onOpenChange(!0), [
					"Enter",
					" ",
					"ArrowDown"
				].includes(e.key) && e.preventDefault());
			})
		})
	});
});
jn.displayName = An;
var Mn = "DropdownMenuPortal", Nn = (e) => {
	let { __scopeDropdownMenu: t, ...n } = e, r = H(t);
	return /* @__PURE__ */ (0, B.jsx)(un, {
		...r,
		...n
	});
};
Nn.displayName = Mn;
var Pn = "DropdownMenuContent", Fn = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = On(Pn, n), a = H(n), o = z.useRef(!1);
	return /* @__PURE__ */ (0, B.jsx)(dn, {
		id: i.contentId,
		"aria-labelledby": i.triggerId,
		...a,
		...r,
		ref: t,
		onCloseAutoFocus: M(e.onCloseAutoFocus, (e) => {
			o.current || i.triggerRef.current?.focus(), o.current = !1, e.preventDefault();
		}),
		onInteractOutside: M(e.onInteractOutside, (e) => {
			let t = e.detail.originalEvent, n = t.button === 0 && t.ctrlKey === !0, r = t.button === 2 || n;
			(!i.modal || r) && (o.current = !0);
		}),
		style: {
			...e.style,
			"--radix-dropdown-menu-content-transform-origin": "var(--radix-popper-transform-origin)",
			"--radix-dropdown-menu-content-available-width": "var(--radix-popper-available-width)",
			"--radix-dropdown-menu-content-available-height": "var(--radix-popper-available-height)",
			"--radix-dropdown-menu-trigger-width": "var(--radix-popper-anchor-width)",
			"--radix-dropdown-menu-trigger-height": "var(--radix-popper-anchor-height)"
		}
	});
});
Fn.displayName = Pn;
var In = "DropdownMenuGroup", Ln = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(fn, {
		...i,
		...r,
		ref: t
	});
});
Ln.displayName = In;
var Rn = "DropdownMenuLabel", zn = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(pn, {
		...i,
		...r,
		ref: t
	});
});
zn.displayName = Rn;
var Bn = "DropdownMenuItem", Vn = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(mn, {
		...i,
		...r,
		ref: t
	});
});
Vn.displayName = Bn;
var Hn = "DropdownMenuCheckboxItem", Un = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(hn, {
		...i,
		...r,
		ref: t
	});
});
Un.displayName = Hn;
var Wn = "DropdownMenuRadioGroup", Gn = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(gn, {
		...i,
		...r,
		ref: t
	});
});
Gn.displayName = Wn;
var Kn = "DropdownMenuRadioItem", qn = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(_n, {
		...i,
		...r,
		ref: t
	});
});
qn.displayName = Kn;
var Jn = "DropdownMenuItemIndicator", Yn = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(vn, {
		...i,
		...r,
		ref: t
	});
});
Yn.displayName = Jn;
var Xn = "DropdownMenuSeparator", Zn = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(yn, {
		...i,
		...r,
		ref: t
	});
});
Zn.displayName = Xn;
var Qn = "DropdownMenuArrow", $n = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(bn, {
		...i,
		...r,
		ref: t
	});
});
$n.displayName = Qn;
var er = (e) => {
	let { __scopeDropdownMenu: t, children: n, open: r, onOpenChange: i, defaultOpen: a } = e, o = H(t), [s, c] = le({
		prop: r,
		defaultProp: a ?? !1,
		onChange: i,
		caller: "DropdownMenuSub"
	});
	return /* @__PURE__ */ (0, B.jsx)(xn, {
		...o,
		open: s,
		onOpenChange: c,
		children: n
	});
}, tr = "DropdownMenuSubTrigger", nr = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(Sn, {
		...i,
		...r,
		ref: t
	});
});
nr.displayName = tr;
var rr = "DropdownMenuSubContent", ir = z.forwardRef((e, t) => {
	let { __scopeDropdownMenu: n, ...r } = e, i = H(n);
	return /* @__PURE__ */ (0, B.jsx)(Cn, {
		...i,
		...r,
		ref: t,
		style: {
			...e.style,
			"--radix-dropdown-menu-content-transform-origin": "var(--radix-popper-transform-origin)",
			"--radix-dropdown-menu-content-available-width": "var(--radix-popper-available-width)",
			"--radix-dropdown-menu-content-available-height": "var(--radix-popper-available-height)",
			"--radix-dropdown-menu-trigger-width": "var(--radix-popper-anchor-width)",
			"--radix-dropdown-menu-trigger-height": "var(--radix-popper-anchor-height)"
		}
	});
});
ir.displayName = rr;
var ar = kn, or = jn, sr = Nn, cr = Fn, lr = Ln, ur = zn, dr = Vn, fr = Un, pr = qn, mr = Yn, hr = Zn, gr = er, _r = nr, vr = ir, U = typeof document < "u" ? z.useLayoutEffect : () => {};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useValueEffect.mjs
function yr(e) {
	let [t, n] = (0, z.useState)(e), r = (0, z.useRef)(t), i = (0, z.useRef)(null), a = (0, z.useRef)(() => {
		if (!i.current) return;
		let e = i.current.next();
		if (e.done) {
			i.current = null;
			return;
		}
		r.current === e.value ? a.current() : n(e.value);
	});
	return U(() => {
		r.current = t, i.current && a.current();
	}), [t, (0, z.useCallback)((e) => {
		i.current = e(r.current), a.current();
	}, [a])];
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useId.mjs
var br = !!(typeof window < "u" && window.document && window.document.createElement), xr = /* @__PURE__ */ new Map(), Sr;
typeof FinalizationRegistry < "u" && (Sr = new FinalizationRegistry((e) => {
	xr.delete(e);
}));
function W(e) {
	let [t, n] = (0, z.useState)(e), r = (0, z.useRef)(null), i = me(t), a = (0, z.useRef)(null);
	if (Sr && Sr.register(a, i), br) {
		let e = xr.get(i);
		e && !e.includes(r) ? e.push(r) : xr.set(i, [r]);
	}
	return U(() => {
		let e = i;
		return () => {
			Sr && Sr.unregister(a), xr.delete(e);
		};
	}, [i]), (0, z.useEffect)(() => {
		let e = r.current;
		return e && n(e), () => {
			e && (r.current = null);
		};
	}), i;
}
function Cr(e, t) {
	if (e === t) return e;
	let n = xr.get(e);
	if (n) return n.forEach((e) => e.current = t), t;
	let r = xr.get(t);
	return r ? (r.forEach((t) => t.current = e), e) : t;
}
function wr(e = []) {
	let t = W(), [n, r] = yr(t), i = (0, z.useCallback)(() => {
		r(function* () {
			yield t, yield document.getElementById(t) ? t : void 0;
		});
	}, [t, r]);
	return U(i, [
		t,
		i,
		...e
	]), n;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/chain.mjs
function Tr(...e) {
	return (...t) => {
		for (let n of e) typeof n == "function" && n(...t);
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/domHelpers.mjs
var G = (e) => e?.ownerDocument ?? document, K = (e) => e && "window" in e && e.window === e ? e : G(e).defaultView || window;
function Er(e) {
	return typeof e == "object" && !!e && "nodeType" in e && typeof e.nodeType == "number";
}
function Dr(e) {
	return Er(e) && e.nodeType === Node.DOCUMENT_FRAGMENT_NODE && "host" in e;
}
//#endregion
//#region ../node_modules/.pnpm/@react-stately+flags@3.1.2/node_modules/@react-stately/flags/dist/import.mjs
var Or = !1;
function kr() {
	return Or;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/DOMFunctions.mjs
function q(e, t) {
	if (!kr()) return t && e ? e.contains(t) : !1;
	if (!e || !t) return !1;
	let n = t;
	for (; n !== null;) {
		if (n === e) return !0;
		n = n.tagName === "SLOT" && n.assignedSlot ? n.assignedSlot.parentNode : Dr(n) ? n.host : n.parentNode;
	}
	return !1;
}
var J = (e = document) => {
	if (!kr()) return e.activeElement;
	let t = e.activeElement;
	for (; t && "shadowRoot" in t && t.shadowRoot?.activeElement;) t = t.shadowRoot.activeElement;
	return t;
};
function Y(e) {
	if (kr() && e.target instanceof Element && e.target.shadowRoot) {
		if ("composedPath" in e) return e.composedPath()[0] ?? null;
		if ("composedPath" in e.nativeEvent) return e.nativeEvent.composedPath()[0] ?? null;
	}
	return e.target;
}
function Ar(e) {
	if (!e) return !1;
	let t = e.getRootNode(), n = K(e);
	if (!(t instanceof n.Document || t instanceof n.ShadowRoot)) return !1;
	let r = t.activeElement;
	return r != null && e.contains(r);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/mergeRefs.mjs
function jr(...e) {
	return e.length === 1 && e[0] ? e[0] : (t) => {
		let n = !1, r = e.map((e) => {
			let r = Mr(e, t);
			return n ||= typeof r == "function", r;
		});
		if (n) return () => {
			r.forEach((t, n) => {
				typeof t == "function" ? t() : Mr(e[n], null);
			});
		};
	};
}
function Mr(e, t) {
	if (typeof e == "function") return e(t);
	e != null && (e.current = t);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/mergeProps.mjs
function X(...e) {
	let t = { ...e[0] };
	for (let n = 1; n < e.length; n++) {
		let r = e[n];
		for (let e in r) {
			let n = t[e], i = r[e];
			typeof n == "function" && typeof i == "function" && e[0] === "o" && e[1] === "n" && e.charCodeAt(2) >= 65 && e.charCodeAt(2) <= 90 ? t[e] = Tr(n, i) : (e === "className" || e === "UNSAFE_className") && typeof n == "string" && typeof i == "string" ? t[e] = k(n, i) : e === "id" && n && i ? t.id = Cr(n, i) : e === "ref" && n && i ? t.ref = jr(n, i) : t[e] = i === void 0 ? n : i;
		}
	}
	return t;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/filterDOMProps.mjs
var Nr = /* @__PURE__ */ new Set(["id"]), Pr = /* @__PURE__ */ new Set([
	"aria-label",
	"aria-labelledby",
	"aria-describedby",
	"aria-details"
]), Fr = /* @__PURE__ */ new Set([
	"href",
	"hrefLang",
	"target",
	"rel",
	"download",
	"ping",
	"referrerPolicy"
]), Ir = /* @__PURE__ */ new Set([
	"dir",
	"lang",
	"hidden",
	"inert",
	"translate"
]), Lr = /* @__PURE__ */ new Set(/* @__PURE__ */ "onClick.onAuxClick.onContextMenu.onDoubleClick.onMouseDown.onMouseEnter.onMouseLeave.onMouseMove.onMouseOut.onMouseOver.onMouseUp.onTouchCancel.onTouchEnd.onTouchMove.onTouchStart.onPointerDown.onPointerMove.onPointerUp.onPointerCancel.onPointerEnter.onPointerLeave.onPointerOver.onPointerOut.onGotPointerCapture.onLostPointerCapture.onScroll.onWheel.onAnimationStart.onAnimationEnd.onAnimationIteration.onTransitionCancel.onTransitionEnd.onTransitionRun.onTransitionStart".split(".")), Rr = /^(data-.*)$/;
function zr(e, t = {}) {
	let { labelable: n, isLink: r, global: i, events: a = i, propNames: o } = t, s = {};
	for (let t in e) Object.prototype.hasOwnProperty.call(e, t) && (Nr.has(t) || n && Pr.has(t) || r && Fr.has(t) || i && Ir.has(t) || a && (Lr.has(t) || t.endsWith("Capture") && Lr.has(t.slice(0, -7))) || o?.has(t) || Rr.test(t)) && (s[t] = e[t]);
	return s;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/focusWithoutScrolling.mjs
function Br(e) {
	if (Hr()) e.focus({ preventScroll: !0 });
	else {
		let t = Ur(e);
		e.focus(), Wr(t);
	}
}
var Vr = null;
function Hr() {
	if (Vr == null) {
		Vr = !1;
		try {
			document.createElement("div").focus({ get preventScroll() {
				return Vr = !0, !0;
			} });
		} catch {}
	}
	return Vr;
}
function Ur(e) {
	let t = e.parentNode, n = [], r = document.scrollingElement || document.documentElement;
	for (; t instanceof HTMLElement && t !== r;) (t.offsetHeight < t.scrollHeight || t.offsetWidth < t.scrollWidth) && n.push({
		element: t,
		scrollTop: t.scrollTop,
		scrollLeft: t.scrollLeft
	}), t = t.parentNode;
	return r instanceof HTMLElement && n.push({
		element: r,
		scrollTop: r.scrollTop,
		scrollLeft: r.scrollLeft
	}), n;
}
function Wr(e) {
	for (let { element: t, scrollTop: n, scrollLeft: r } of e) t.scrollTop = n, t.scrollLeft = r;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/platform.mjs
function Gr(e) {
	if (typeof window > "u" || window.navigator == null) return !1;
	let t = window.navigator.userAgentData?.brands;
	return Array.isArray(t) && t.some((t) => e.test(t.brand)) || e.test(window.navigator.userAgent);
}
function Kr(e) {
	return typeof window < "u" && window.navigator != null && e.test(window.navigator.userAgentData?.platform || window.navigator.platform);
}
function qr(e) {
	let t = null;
	return () => (t ??= e(), t);
}
var Jr = qr(function() {
	return Kr(/^Mac/i);
}), Yr = qr(function() {
	return Kr(/^iPhone/i);
}), Xr = qr(function() {
	return Kr(/^iPad/i) || Jr() && navigator.maxTouchPoints > 1;
}), Zr = qr(function() {
	return Yr() || Xr();
}), Qr = qr(function() {
	return Gr(/AppleWebKit/i) && !$r();
}), $r = qr(function() {
	return Gr(/Chrome/i);
}), ei = qr(function() {
	return Gr(/Android/i);
}), ti = qr(function() {
	return Gr(/Firefox/i);
});
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/openLink.mjs
function ni(e, t, n = !0) {
	var r;
	let { metaKey: i, ctrlKey: a, altKey: o, shiftKey: s } = t;
	ti() && (r = window.event) != null && r.type?.startsWith("key") && e.target === "_blank" && (Jr() ? i = !0 : a = !0);
	let c = Qr() && Jr() && !Xr() ? new KeyboardEvent("keydown", {
		keyIdentifier: "Enter",
		metaKey: i,
		ctrlKey: a,
		altKey: o,
		shiftKey: s
	}) : new MouseEvent("click", {
		metaKey: i,
		ctrlKey: a,
		altKey: o,
		shiftKey: s,
		detail: 1,
		bubbles: !0,
		cancelable: !0
	});
	ni.isOpening = n, Br(e), e.dispatchEvent(c), ni.isOpening = !1;
}
ni.isOpening = !1;
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/runAfterTransition.mjs
var ri = /* @__PURE__ */ new Map(), ii = /* @__PURE__ */ new Set();
function ai() {
	if (typeof window > "u") return;
	function e(e) {
		return "propertyName" in e;
	}
	let t = (t) => {
		let r = Y(t);
		if (!e(t) || !r) return;
		let i = ri.get(r);
		i || (i = /* @__PURE__ */ new Set(), ri.set(r, i), r.addEventListener("transitioncancel", n, { once: !0 })), i.add(t.propertyName);
	}, n = (t) => {
		let r = Y(t);
		if (!e(t) || !r) return;
		let i = ri.get(r);
		if (i && (i.delete(t.propertyName), i.size === 0 && (r.removeEventListener("transitioncancel", n), ri.delete(r)), ri.size === 0)) {
			for (let e of ii) e();
			ii.clear();
		}
	};
	document.body.addEventListener("transitionrun", t), document.body.addEventListener("transitionend", n);
}
typeof document < "u" && (document.readyState === "loading" ? document.addEventListener("DOMContentLoaded", ai) : ai());
function oi() {
	for (let [e] of ri) "isConnected" in e && !e.isConnected && ri.delete(e);
}
function si(e) {
	requestAnimationFrame(() => {
		oi(), ri.size === 0 ? e() : ii.add(e);
	});
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useGlobalListeners.mjs
function ci() {
	let e = (0, z.useRef)(/* @__PURE__ */ new Map()), t = (0, z.useCallback)((t, n, r, i) => {
		let a = i?.once ? (...t) => {
			e.current.delete(r), r(...t);
		} : r;
		e.current.set(r, {
			type: n,
			eventTarget: t,
			fn: a,
			options: i
		}), t.addEventListener(n, a, i);
	}, []), n = (0, z.useCallback)((t, n, r, i) => {
		let a = e.current.get(r)?.fn || r;
		t.removeEventListener(n, a, i), e.current.delete(r);
	}, []), r = (0, z.useCallback)(() => {
		e.current.forEach((e, t) => {
			n(e.eventTarget, e.type, t, e.options);
		});
	}, [n]);
	return (0, z.useEffect)(() => r, [r]), {
		addGlobalListener: t,
		removeGlobalListener: n,
		removeAllGlobalListeners: r
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useLabels.mjs
function li(e, t) {
	let { id: n, "aria-label": r, "aria-labelledby": i } = e;
	return n = W(n), i && r ? i = [.../* @__PURE__ */ new Set([n, ...i.trim().split(/\s+/)])].join(" ") : i &&= i.trim().split(/\s+/).join(" "), !r && !i && t && (r = t), {
		id: n,
		"aria-label": r,
		"aria-labelledby": i
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useObjectRef.mjs
function ui(e) {
	let t = (0, z.useRef)(null), n = (0, z.useRef)(void 0), r = (0, z.useCallback)((t) => {
		if (typeof e == "function") {
			let n = e, r = n(t);
			return () => {
				typeof r == "function" ? r() : n(null);
			};
		}
		if (e) return e.current = t, () => {
			e.current = null;
		};
	}, [e]);
	return (0, z.useMemo)(() => ({
		get current() {
			return t.current;
		},
		set current(e) {
			t.current = e, n.current &&= (n.current(), void 0), e != null && (n.current = r(e));
		}
	}), [r]);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useEffectEvent.mjs
var di = z.useInsertionEffect ?? U;
function Z(e) {
	let t = (0, z.useRef)(null);
	return di(() => {
		t.current = e;
	}, [e]), (0, z.useCallback)((...e) => {
		let n = t.current;
		return n?.(...e);
	}, []);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useSyncRef.mjs
function fi(e, t) {
	U(() => {
		if (e && e.ref && t) return e.ref.current = t.current, () => {
			e.ref && (e.ref.current = null);
		};
	});
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useEvent.mjs
function pi(e, t, n, r) {
	let i = Z(n), a = n == null;
	(0, z.useEffect)(() => {
		if (a || !e.current) return;
		let n = e.current;
		return n.addEventListener(t, i, r), () => {
			n.removeEventListener(t, i, r);
		};
	}, [
		e,
		t,
		r,
		a
	]);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/isVirtualEvent.mjs
function mi(e) {
	return e.pointerType === "" && e.isTrusted ? !0 : ei() && e.pointerType ? e.type === "click" && e.buttons === 1 : e.detail === 0 && !e.pointerType;
}
function hi(e) {
	return !ei() && e.width === 0 && e.height === 0 || e.width === 1 && e.height === 1 && e.pressure === 0 && e.detail === 0 && e.pointerType === "mouse";
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/useFormReset.mjs
function gi(e, t, n) {
	let r = Z(() => {
		n && n(t);
	});
	(0, z.useEffect)(() => {
		let t = e?.current?.form;
		return t?.addEventListener("reset", r), () => {
			t?.removeEventListener("reset", r);
		};
	}, [e]);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/isElementVisible.mjs
var _i = typeof Element < "u" && "checkVisibility" in Element.prototype;
function vi(e) {
	let t = K(e);
	if (!(e instanceof t.HTMLElement) && !(e instanceof t.SVGElement)) return !1;
	let { display: n, visibility: r } = e.style, i = n !== "none" && r !== "hidden" && r !== "collapse";
	if (i) {
		let { getComputedStyle: t } = e.ownerDocument.defaultView, { display: n, visibility: r } = t(e);
		i = n !== "none" && r !== "hidden" && r !== "collapse";
	}
	return i;
}
function yi(e, t) {
	return !e.hasAttribute("hidden") && !e.hasAttribute("data-react-aria-prevent-focus") && (e.nodeName === "DETAILS" && t && t.nodeName !== "SUMMARY" ? e.hasAttribute("open") : !0);
}
function bi(e, t) {
	return _i ? e.checkVisibility({ visibilityProperty: !0 }) && !e.closest("[data-react-aria-prevent-focus]") : e.nodeName !== "#comment" && vi(e) && yi(e, t) && (!e.parentElement || bi(e.parentElement, e));
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+utils@3.33.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/utils/dist/isFocusable.mjs
var xi = [
	"input:not([disabled]):not([type=hidden])",
	"select:not([disabled])",
	"textarea:not([disabled])",
	"button:not([disabled])",
	"a[href]",
	"area[href]",
	"summary",
	"iframe",
	"object",
	"embed",
	"audio[controls]",
	"video[controls]",
	"[contenteditable]:not([contenteditable^=\"false\"])",
	"permission"
], Si = xi.join(":not([hidden]),") + ",[tabindex]:not([disabled]):not([hidden])";
xi.push("[tabindex]:not([tabindex=\"-1\"]):not([disabled])");
var Ci = xi.join(":not([hidden]):not([tabindex=\"-1\"]),");
function wi(e) {
	return e.matches(Si) && bi(e) && !Ei(e);
}
function Ti(e) {
	return e.matches(Ci) && bi(e) && !Ei(e);
}
function Ei(e) {
	let t = e;
	for (; t != null;) {
		if (t instanceof t.ownerDocument.defaultView.HTMLElement && t.inert) return !0;
		t = t.parentElement;
	}
	return !1;
}
//#endregion
//#region ../node_modules/.pnpm/@react-stately+utils@3.11.0_react@19.2.8/node_modules/@react-stately/utils/dist/useControlledState.mjs
var Di = typeof document < "u" ? z.useInsertionEffect ?? z.useLayoutEffect : () => {};
function Oi(e, t, n) {
	let [r, i] = (0, z.useState)(e || t), a = (0, z.useRef)(r), o = (0, z.useRef)(e !== void 0), s = e !== void 0;
	(0, z.useEffect)(() => {
		o.current, o.current = s;
	}, [s]);
	let c = s ? e : r;
	Di(() => {
		a.current = c;
	});
	let [, l] = (0, z.useReducer)(() => ({}), {});
	return [c, (0, z.useCallback)((e, ...t) => {
		let r = typeof e == "function" ? e(a.current) : e;
		Object.is(a.current, r) || (a.current = r, i(r), l(), n?.(r, ...t));
	}, [n])];
}
//#endregion
//#region ../node_modules/.pnpm/@react-stately+utils@3.11.0_react@19.2.8/node_modules/@react-stately/utils/dist/number.mjs
function ki(e, t = -Infinity, n = Infinity) {
	return Math.min(Math.max(e, t), n);
}
function Ai(e, t) {
	let n = e, r = 0, i = t.toString(), a = i.toLowerCase().indexOf("e-");
	if (a > 0) r = Math.abs(Math.floor(Math.log10(Math.abs(t)))) + a;
	else {
		let e = i.indexOf(".");
		e >= 0 && (r = i.length - e);
	}
	if (r > 0) {
		let e = 10 ** r;
		n = Math.round(n * e) / e;
	}
	return n;
}
function Q(e, t, n, r) {
	t = Number(t), n = Number(n);
	let i = (e - (isNaN(t) ? 0 : t)) % r, a = Ai(Math.abs(i) * 2 >= r ? e + Math.sign(i) * (r - Math.abs(i)) : e - i, r);
	return isNaN(t) ? !isNaN(n) && a > n && (a = Math.floor(Ai(n / r, r)) * r) : a < t ? a = t : !isNaN(n) && a > n && (a = t + Math.floor(Ai((n - t) / r, r)) * r), a = Ai(a, r), a;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/utils.mjs
function ji(e) {
	let t = e;
	return t.nativeEvent = e, t.isDefaultPrevented = () => t.defaultPrevented, t.isPropagationStopped = () => t.cancelBubble, t.persist = () => {}, t;
}
function Mi(e, t) {
	Object.defineProperty(e, "target", { value: t }), Object.defineProperty(e, "currentTarget", { value: t });
}
function Ni(e) {
	let t = (0, z.useRef)({
		isFocused: !1,
		observer: null
	});
	return U(() => {
		let e = t.current;
		return () => {
			e.observer &&= (e.observer.disconnect(), null);
		};
	}, []), (0, z.useCallback)((n) => {
		let r = Y(n);
		if (r instanceof HTMLButtonElement || r instanceof HTMLInputElement || r instanceof HTMLTextAreaElement || r instanceof HTMLSelectElement) {
			t.current.isFocused = !0;
			let n = r;
			n.addEventListener("focusout", (r) => {
				if (t.current.isFocused = !1, n.disabled) {
					let t = ji(r);
					e?.(t);
				}
				t.current.observer && (t.current.observer.disconnect(), t.current.observer = null);
			}, { once: !0 }), t.current.observer = new MutationObserver(() => {
				if (t.current.isFocused && n.disabled) {
					var e;
					(e = t.current.observer) == null || e.disconnect();
					let r = n === J() ? null : J();
					n.dispatchEvent(new FocusEvent("blur", { relatedTarget: r })), n.dispatchEvent(new FocusEvent("focusout", {
						bubbles: !0,
						relatedTarget: r
					}));
				}
			}), t.current.observer.observe(n, {
				attributes: !0,
				attributeFilter: ["disabled"]
			});
		}
	}, [e]);
}
var Pi = !1;
function Fi(e) {
	for (; e && !wi(e);) e = e.parentElement;
	let t = K(e), n = t.document.activeElement;
	if (!n || n === e) return;
	Pi = !0;
	let r = !1, i = (e) => {
		(Y(e) === n || r) && e.stopImmediatePropagation();
	}, a = (t) => {
		(Y(t) === n || r) && (t.stopImmediatePropagation(), !e && !r && (r = !0, Br(n), c()));
	}, o = (t) => {
		(Y(t) === e || r) && t.stopImmediatePropagation();
	}, s = (t) => {
		(Y(t) === e || r) && (t.stopImmediatePropagation(), r || (r = !0, Br(n), c()));
	};
	t.addEventListener("blur", i, !0), t.addEventListener("focusout", a, !0), t.addEventListener("focusin", s, !0), t.addEventListener("focus", o, !0);
	let c = () => {
		cancelAnimationFrame(l), t.removeEventListener("blur", i, !0), t.removeEventListener("focusout", a, !0), t.removeEventListener("focusin", s, !0), t.removeEventListener("focus", o, !0), Pi = !1, r = !1;
	}, l = requestAnimationFrame(c);
	return c;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/textSelection.mjs
var Ii = "default", Li = "", Ri = /* @__PURE__ */ new WeakMap();
function zi(e) {
	if (Zr()) {
		if (Ii === "default") {
			let t = G(e);
			Li = t.documentElement.style.webkitUserSelect, t.documentElement.style.webkitUserSelect = "none";
		}
		Ii = "disabled";
	} else if (e instanceof HTMLElement || e instanceof SVGElement) {
		let t = "userSelect" in e.style ? "userSelect" : "webkitUserSelect";
		Ri.set(e, e.style[t]), e.style[t] = "none";
	}
}
function Bi(e) {
	if (Zr()) {
		if (Ii !== "disabled") return;
		Ii = "restoring", setTimeout(() => {
			si(() => {
				if (Ii === "restoring") {
					let t = G(e);
					t.documentElement.style.webkitUserSelect === "none" && (t.documentElement.style.webkitUserSelect = Li || ""), Li = "", Ii = "default";
				}
			});
		}, 300);
	} else if ((e instanceof HTMLElement || e instanceof SVGElement) && e && Ri.has(e)) {
		let t = Ri.get(e), n = "userSelect" in e.style ? "userSelect" : "webkitUserSelect";
		e.style[n] === "none" && (e.style[n] = t), e.getAttribute("style") === "" && e.removeAttribute("style"), Ri.delete(e);
	}
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/context.mjs
var Vi = z.createContext({ register: () => {} });
Vi.displayName = "PressResponderContext";
//#endregion
//#region ../node_modules/.pnpm/@swc+helpers@0.5.17/node_modules/@swc/helpers/esm/_class_apply_descriptor_get.js
function Hi(e, t) {
	return t.get ? t.get.call(e) : t.value;
}
//#endregion
//#region ../node_modules/.pnpm/@swc+helpers@0.5.17/node_modules/@swc/helpers/esm/_class_extract_field_descriptor.js
function Ui(e, t, n) {
	if (!t.has(e)) throw TypeError("attempted to " + n + " private field on non-instance");
	return t.get(e);
}
//#endregion
//#region ../node_modules/.pnpm/@swc+helpers@0.5.17/node_modules/@swc/helpers/esm/_class_private_field_get.js
function Wi(e, t) {
	return Hi(e, Ui(e, t, "get"));
}
//#endregion
//#region ../node_modules/.pnpm/@swc+helpers@0.5.17/node_modules/@swc/helpers/esm/_check_private_redeclaration.js
function Gi(e, t) {
	if (t.has(e)) throw TypeError("Cannot initialize the same private elements twice on an object");
}
//#endregion
//#region ../node_modules/.pnpm/@swc+helpers@0.5.17/node_modules/@swc/helpers/esm/_class_private_field_init.js
function Ki(e, t, n) {
	Gi(e, t), t.set(e, n);
}
//#endregion
//#region ../node_modules/.pnpm/@swc+helpers@0.5.17/node_modules/@swc/helpers/esm/_class_apply_descriptor_set.js
function qi(e, t, n) {
	if (t.set) t.set.call(e, n);
	else {
		if (!t.writable) throw TypeError("attempted to set read only private field");
		t.value = n;
	}
}
//#endregion
//#region ../node_modules/.pnpm/@swc+helpers@0.5.17/node_modules/@swc/helpers/esm/_class_private_field_set.js
function Ji(e, t, n) {
	return qi(e, Ui(e, t, "set"), n), n;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/usePress.mjs
var Yi = /* @__PURE__ */ e(A(), 1);
function Xi(e) {
	let t = (0, z.useContext)(Vi);
	if (t) {
		let { register: n, ref: r, ...i } = t;
		e = X(i, e), n();
	}
	return fi(t, e.ref), e;
}
var Zi = /*#__PURE__*/ new WeakMap(), Qi = class {
	continuePropagation() {
		Ji(this, Zi, !1);
	}
	get shouldStopPropagation() {
		return Wi(this, Zi);
	}
	constructor(e, t, n, r) {
		Ki(this, Zi, {
			writable: !0,
			value: void 0
		}), Ji(this, Zi, !0);
		let i = (r?.target ?? n.currentTarget)?.getBoundingClientRect(), a, o = 0, s, c = null;
		n.clientX != null && n.clientY != null && (s = n.clientX, c = n.clientY), i && (s != null && c != null ? (a = s - i.left, o = c - i.top) : (a = i.width / 2, o = i.height / 2)), this.type = e, this.pointerType = t, this.target = n.currentTarget, this.shiftKey = n.shiftKey, this.metaKey = n.metaKey, this.ctrlKey = n.ctrlKey, this.altKey = n.altKey, this.x = a, this.y = o, this.key = n.key;
	}
}, $i = Symbol("linkClicked"), ea = "react-aria-pressable-style", ta = "data-react-aria-pressable";
function na(e) {
	let { onPress: t, onPressChange: n, onPressStart: r, onPressEnd: i, onPressUp: a, onClick: o, isDisabled: s, isPressed: c, preventFocusOnPress: l, shouldCancelOnPointerExit: u, allowTextSelectionOnPress: d, ref: f, ...p } = Xi(e), [m, h] = (0, z.useState)(!1), g = (0, z.useRef)({
		isPressed: !1,
		ignoreEmulatedMouseEvents: !1,
		didFirePressStart: !1,
		isTriggeringEvent: !1,
		activePointerId: null,
		target: null,
		isOverTarget: !1,
		pointerType: null,
		disposables: []
	}), { addGlobalListener: _, removeAllGlobalListeners: v, removeGlobalListener: y } = ci(), b = (0, z.useCallback)((e, t) => {
		let i = g.current;
		if (s || i.didFirePressStart) return !1;
		let a = !0;
		if (i.isTriggeringEvent = !0, r) {
			let n = new Qi("pressstart", t, e);
			r(n), a = n.shouldStopPropagation;
		}
		return n && n(!0), i.isTriggeringEvent = !1, i.didFirePressStart = !0, h(!0), a;
	}, [
		s,
		r,
		n
	]), x = (0, z.useCallback)((e, r, a = !0) => {
		let o = g.current;
		if (!o.didFirePressStart) return !1;
		o.didFirePressStart = !1, o.isTriggeringEvent = !0;
		let c = !0;
		if (i) {
			let t = new Qi("pressend", r, e);
			i(t), c = t.shouldStopPropagation;
		}
		if (n && n(!1), h(!1), t && a && !s) {
			let n = new Qi("press", r, e);
			t(n), c &&= n.shouldStopPropagation;
		}
		return o.isTriggeringEvent = !1, c;
	}, [
		s,
		i,
		n,
		t
	]), S = Z(x), C = (0, z.useCallback)((e, t) => {
		let n = g.current;
		if (s) return !1;
		if (a) {
			n.isTriggeringEvent = !0;
			let r = new Qi("pressup", t, e);
			return a(r), n.isTriggeringEvent = !1, r.shouldStopPropagation;
		}
		return !0;
	}, [s, a]), w = Z(C), T = (0, z.useCallback)((e) => {
		let t = g.current;
		if (t.isPressed && t.target) {
			t.didFirePressStart && t.pointerType != null && x(aa(t.target, e), t.pointerType, !1), t.isPressed = !1, P(null), t.isOverTarget = !1, t.activePointerId = null, t.pointerType = null, v(), d || Bi(t.target);
			for (let e of t.disposables) e();
			t.disposables = [];
		}
	}, [
		d,
		v,
		x
	]), E = Z(T), D = (0, z.useCallback)((e) => {
		u && T(e);
	}, [u, T]), O = (0, z.useCallback)((e) => {
		s || o?.(e);
	}, [s, o]), k = (0, z.useCallback)((e, t) => {
		if (!s && o) {
			let n = new MouseEvent("click", e);
			Mi(n, t), o(ji(n));
		}
	}, [s, o]), A = Z(k), [j, M] = (0, z.useState)(!1);
	U(() => {
		let e = g.current;
		if (j) {
			let t = (t) => {
				if (e.isPressed && e.target && ia(t, e.target)) {
					var n;
					sa(Y(t), t.key) && t.preventDefault();
					let r = Y(t), i = q(e.target, r);
					S(aa(e.target, t), "keyboard", i), i && A(t, e.target), v(), t.key !== "Enter" && ra(e.target) && q(e.target, r) && !t[$i] && (t[$i] = !0, ni(e.target, t, !1)), e.isPressed = !1, M(!1), (n = e.metaKeyEvents) == null || n.delete(t.key);
				} else if (t.key === "Meta" && e.metaKeyEvents?.size) {
					var r;
					let t = e.metaKeyEvents;
					e.metaKeyEvents = void 0;
					for (let n of t.values()) (r = e.target) == null || r.dispatchEvent(new KeyboardEvent("keyup", n));
				}
			}, n = e.target, r = Tr((t) => {
				n && ia(t, n) && !t.repeat && q(n, Y(t)) && e.target && w(aa(e.target, t), "keyboard");
			}, t);
			return _(G(e.target), "keyup", r, !0), () => {
				y(G(e.target), "keyup", r, !0);
			};
		}
	}, [
		j,
		_,
		v,
		y
	]);
	let [N, P] = (0, z.useState)(null);
	U(() => {
		let e = g.current;
		if (N === "pointer") {
			let t = (t) => {
				if (t.pointerId === e.activePointerId && e.isPressed && t.button === 0 && e.target) {
					if (q(e.target, Y(t)) && e.pointerType != null) {
						let n = !1, r = setTimeout(() => {
							e.isPressed && e.target instanceof HTMLElement && (n ? E(t) : (Br(e.target), e.target.click()));
						}, 80);
						t.currentTarget && _(t.currentTarget, "click", () => n = !0, !0), e.disposables.push(() => clearTimeout(r));
					} else E(t);
					e.isOverTarget = !1;
				}
			}, n = (e) => {
				E(e);
			};
			return _(G(e.target), "pointerup", t, !1), _(G(e.target), "pointercancel", n, !1), () => {
				y(G(e.target), "pointerup", t, !1), y(G(e.target), "pointercancel", n, !1);
			};
		}
	}, [
		N,
		_,
		y
	]);
	let F = (0, z.useMemo)(() => {
		let e = g.current, t = {
			onKeyDown(t) {
				if (ia(t.nativeEvent, t.currentTarget) && q(t.currentTarget, Y(t))) {
					var n;
					sa(Y(t), t.key) && t.preventDefault();
					let r = !0;
					!e.isPressed && !t.repeat && (e.target = t.currentTarget, e.isPressed = !0, M(!0), e.pointerType = "keyboard", r = b(t, "keyboard")), r && t.stopPropagation(), t.metaKey && Jr() && ((n = e.metaKeyEvents) == null || n.set(t.key, t.nativeEvent));
				} else t.key === "Meta" && (e.metaKeyEvents = /* @__PURE__ */ new Map());
			},
			onClick(t) {
				if (!(t && !q(t.currentTarget, Y(t))) && t && t.button === 0 && !e.isTriggeringEvent && !ni.isOpening) {
					let n = !0;
					if (s && t.preventDefault(), !e.ignoreEmulatedMouseEvents && !e.isPressed && (e.pointerType === "virtual" || mi(t.nativeEvent))) {
						let e = b(t, "virtual"), r = C(t, "virtual"), i = x(t, "virtual");
						O(t), n = e && r && i;
					} else if (e.isPressed && e.pointerType !== "keyboard") {
						let r = e.pointerType || t.nativeEvent.pointerType || "virtual", i = C(aa(t.currentTarget, t), r), a = x(aa(t.currentTarget, t), r, !0);
						n = i && a, e.isOverTarget = !1, O(t), T(t);
					}
					e.ignoreEmulatedMouseEvents = !1, n && t.stopPropagation();
				}
			}
		};
		return typeof PointerEvent < "u" && (t.onPointerDown = (t) => {
			if (t.button !== 0 || !q(t.currentTarget, Y(t))) return;
			if (hi(t.nativeEvent)) {
				e.pointerType = "virtual";
				return;
			}
			e.pointerType = t.pointerType;
			let n = !0;
			if (!e.isPressed) {
				e.isPressed = !0, P("pointer"), e.isOverTarget = !0, e.activePointerId = t.pointerId, e.target = t.currentTarget, d || zi(e.target), n = b(t, e.pointerType);
				let r = Y(t);
				"releasePointerCapture" in r && ("hasPointerCapture" in r ? r.hasPointerCapture(t.pointerId) && r.releasePointerCapture(t.pointerId) : r.releasePointerCapture(t.pointerId));
			}
			n && t.stopPropagation();
		}, t.onMouseDown = (t) => {
			if (q(t.currentTarget, Y(t)) && t.button === 0) {
				if (l) {
					let n = Fi(t.target);
					n && e.disposables.push(n);
				}
				t.stopPropagation();
			}
		}, t.onPointerUp = (t) => {
			!q(t.currentTarget, Y(t)) || e.pointerType === "virtual" || t.button === 0 && !e.isPressed && C(t, e.pointerType || t.pointerType);
		}, t.onPointerEnter = (t) => {
			t.pointerId === e.activePointerId && e.target && !e.isOverTarget && e.pointerType != null && (e.isOverTarget = !0, b(aa(e.target, t), e.pointerType));
		}, t.onPointerLeave = (t) => {
			t.pointerId === e.activePointerId && e.target && e.isOverTarget && e.pointerType != null && (e.isOverTarget = !1, x(aa(e.target, t), e.pointerType, !1), D(t));
		}, t.onDragStart = (e) => {
			q(e.currentTarget, Y(e)) && T(e);
		}), t;
	}, [
		s,
		l,
		v,
		d,
		T,
		D,
		x,
		b,
		C,
		O,
		k
	]);
	return (0, z.useEffect)(() => {
		if (!f) return;
		let e = G(f.current);
		if (!e || !e.head || e.getElementById(ea)) return;
		let t = e.createElement("style");
		t.id = ea, t.textContent = `
@layer {
  [${ta}] {
    touch-action: pan-x pan-y pinch-zoom;
  }
}
    `.trim(), e.head.prepend(t);
	}, [f]), (0, z.useEffect)(() => {
		let e = g.current;
		return () => {
			d || Bi(e.target ?? void 0);
			for (let t of e.disposables) t();
			e.disposables = [];
		};
	}, [d]), {
		isPressed: c || m,
		pressProps: X(p, F, { [ta]: !0 })
	};
}
function ra(e) {
	return e.tagName === "A" && e.hasAttribute("href");
}
function ia(e, t) {
	let { key: n, code: r } = e, i = t, a = i.getAttribute("role");
	return (n === "Enter" || n === " " || n === "Spacebar" || r === "Space") && !(i instanceof K(i).HTMLInputElement && !la(i, n) || i instanceof K(i).HTMLTextAreaElement || i.isContentEditable) && !((a === "link" || !a && ra(i)) && n !== "Enter");
}
function aa(e, t) {
	let n = t.clientX, r = t.clientY;
	return {
		currentTarget: e,
		shiftKey: t.shiftKey,
		ctrlKey: t.ctrlKey,
		metaKey: t.metaKey,
		altKey: t.altKey,
		clientX: n,
		clientY: r,
		key: t.key
	};
}
function oa(e) {
	return e instanceof HTMLInputElement ? !1 : e instanceof HTMLButtonElement ? e.type !== "submit" && e.type !== "reset" : !ra(e);
}
function sa(e, t) {
	return e instanceof HTMLInputElement ? !la(e, t) : oa(e);
}
var ca = /* @__PURE__ */ new Set([
	"checkbox",
	"radio",
	"range",
	"color",
	"file",
	"image",
	"button",
	"submit",
	"reset"
]);
function la(e, t) {
	return e.type === "checkbox" || e.type === "radio" ? t === " " : ca.has(e.type);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/useFocusVisible.mjs
var ua = null, da = /* @__PURE__ */ new Set(), fa = /* @__PURE__ */ new Map(), pa = !1, ma = !1, ha = {
	Tab: !0,
	Escape: !0
};
function ga(e, t) {
	for (let n of da) n(e, t);
}
function _a(e) {
	return !(e.metaKey || !Jr() && e.altKey || e.ctrlKey || e.key === "Control" || e.key === "Shift" || e.key === "Meta");
}
function va(e) {
	pa = !0, !ni.isOpening && _a(e) && (ua = "keyboard", ga("keyboard", e));
}
function ya(e) {
	ua = "pointer", "pointerType" in e && e.pointerType, (e.type === "mousedown" || e.type === "pointerdown") && (pa = !0, ga("pointer", e));
}
function ba(e) {
	!ni.isOpening && mi(e) && (pa = !0, ua = "virtual");
}
function xa(e) {
	Y(e) === window || Y(e) === document || Pi || !e.isTrusted || (!pa && !ma && (ua = "virtual", ga("virtual", e)), pa = !1, ma = !1);
}
function Sa() {
	Pi || (pa = !1, ma = !0);
}
function Ca(e) {
	if (typeof window > "u" || typeof document > "u" || fa.get(K(e))) return;
	let t = K(e), n = G(e), r = t.HTMLElement.prototype.focus;
	t.HTMLElement.prototype.focus = function() {
		pa = !0, r.apply(this, arguments);
	}, n.addEventListener("keydown", va, !0), n.addEventListener("keyup", va, !0), n.addEventListener("click", ba, !0), t.addEventListener("focus", xa, !0), t.addEventListener("blur", Sa, !1), typeof PointerEvent < "u" && (n.addEventListener("pointerdown", ya, !0), n.addEventListener("pointermove", ya, !0), n.addEventListener("pointerup", ya, !0)), t.addEventListener("beforeunload", () => {
		wa(e);
	}, { once: !0 }), fa.set(t, { focus: r });
}
var wa = (e, t) => {
	let n = K(e), r = G(e);
	t && r.removeEventListener("DOMContentLoaded", t), fa.has(n) && (n.HTMLElement.prototype.focus = fa.get(n).focus, r.removeEventListener("keydown", va, !0), r.removeEventListener("keyup", va, !0), r.removeEventListener("click", ba, !0), n.removeEventListener("focus", xa, !0), n.removeEventListener("blur", Sa, !1), typeof PointerEvent < "u" && (r.removeEventListener("pointerdown", ya, !0), r.removeEventListener("pointermove", ya, !0), r.removeEventListener("pointerup", ya, !0)), fa.delete(n));
};
function Ta(e) {
	let t = G(e), n;
	return t.readyState === "loading" ? (n = () => {
		Ca(e);
	}, t.addEventListener("DOMContentLoaded", n)) : Ca(e), () => wa(e, n);
}
typeof document < "u" && Ta();
function Ea() {
	return ua !== "pointer";
}
function Da() {
	return ua;
}
function Oa(e) {
	ua = e, ga(e, null);
}
var ka = /* @__PURE__ */ new Set([
	"checkbox",
	"radio",
	"range",
	"color",
	"file",
	"image",
	"button",
	"submit",
	"reset"
]);
function Aa(e, t, n) {
	let r = G(n ? Y(n) : void 0), i = n ? Y(n) : void 0, a = typeof window < "u" ? K(i).HTMLInputElement : HTMLInputElement, o = typeof window < "u" ? K(i).HTMLTextAreaElement : HTMLTextAreaElement, s = typeof window < "u" ? K(i).HTMLElement : HTMLElement, c = typeof window < "u" ? K(i).KeyboardEvent : KeyboardEvent, l = J(r);
	return e = e || l instanceof a && !ka.has(l.type) || l instanceof o || l instanceof s && l.isContentEditable, !(e && t === "keyboard" && n instanceof c && !ha[n.key]);
}
function ja(e, t, n) {
	Ca(), (0, z.useEffect)(() => {
		if (n?.enabled === !1) return;
		let t = (t, r) => {
			Aa(!!n?.isTextInput, t, r) && e(Ea());
		};
		return da.add(t), () => {
			da.delete(t);
		};
	}, t);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/focusSafely.mjs
function Ma(e) {
	if (!e.isConnected) return;
	let t = G(e);
	if (Da() === "virtual") {
		let n = J(t);
		si(() => {
			let r = J(t);
			(r === n || r === t.body) && e.isConnected && Br(e);
		});
	} else Br(e);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/useFocus.mjs
function Na(e) {
	let { isDisabled: t, onFocus: n, onBlur: r, onFocusChange: i } = e, a = (0, z.useCallback)((e) => {
		if (Y(e) === e.currentTarget) return r && r(e), i && i(!1), !0;
	}, [r, i]), o = Ni(a), s = (0, z.useCallback)((e) => {
		let t = Y(e), r = G(t), a = r ? J(r) : J();
		t === e.currentTarget && t === a && (n && n(e), i && i(!0), o(e));
	}, [
		i,
		n,
		o
	]);
	return { focusProps: {
		onFocus: !t && (n || i || r) ? s : void 0,
		onBlur: !t && (r || i) ? a : void 0
	} };
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/createEventHandler.mjs
function Pa(e) {
	if (!e) return;
	let t = !0;
	return (n) => {
		e({
			...n,
			preventDefault() {
				n.preventDefault();
			},
			isDefaultPrevented() {
				return n.isDefaultPrevented();
			},
			stopPropagation() {
				t = !0;
			},
			continuePropagation() {
				t = !1;
			},
			isPropagationStopped() {
				return t;
			}
		}), t && n.stopPropagation();
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/useKeyboard.mjs
function Fa(e) {
	return { keyboardProps: e.isDisabled ? {} : {
		onKeyDown: Pa(e.onKeyDown),
		onKeyUp: Pa(e.onKeyUp)
	} };
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/useFocusable.mjs
var Ia = /*#__PURE__*/ z.createContext(null);
function La(e) {
	let t = (0, z.useContext)(Ia) || {};
	fi(t, e);
	let { ref: n, ...r } = t;
	return r;
}
function Ra(e, t) {
	let { focusProps: n } = Na(e), { keyboardProps: r } = Fa(e), i = X(n, r), a = La(t), o = e.isDisabled ? {} : a, s = (0, z.useRef)(e.autoFocus);
	(0, z.useEffect)(() => {
		s.current && t.current && Ma(t.current), s.current = !1;
	}, [t]);
	let c = e.excludeFromTabOrder ? -1 : 0;
	return e.isDisabled && (c = void 0), { focusableProps: X({
		...i,
		tabIndex: c
	}, o) };
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/useFocusWithin.mjs
function za(e) {
	let { isDisabled: t, onBlurWithin: n, onFocusWithin: r, onFocusWithinChange: i } = e, a = (0, z.useRef)({ isFocusWithin: !1 }), { addGlobalListener: o, removeAllGlobalListeners: s } = ci(), c = (0, z.useCallback)((e) => {
		q(e.currentTarget, Y(e)) && a.current.isFocusWithin && !q(e.currentTarget, e.relatedTarget) && (a.current.isFocusWithin = !1, s(), n && n(e), i && i(!1));
	}, [
		n,
		i,
		a,
		s
	]), l = Ni(c), u = (0, z.useCallback)((e) => {
		if (!q(e.currentTarget, Y(e))) return;
		let t = Y(e), n = G(t), s = J(n);
		if (!a.current.isFocusWithin && s === t) {
			r && r(e), i && i(!0), a.current.isFocusWithin = !0, l(e);
			let t = e.currentTarget;
			o(n, "focus", (e) => {
				let r = Y(e);
				if (a.current.isFocusWithin && !q(t, r)) {
					let e = new n.defaultView.FocusEvent("blur", { relatedTarget: r });
					Mi(e, t);
					let i = ji(e);
					c(i);
				}
			}, { capture: !0 });
		}
	}, [
		r,
		i,
		l,
		o,
		c
	]);
	return t ? { focusWithinProps: {
		onFocus: void 0,
		onBlur: void 0
	} } : { focusWithinProps: {
		onFocus: u,
		onBlur: c
	} };
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/useHover.mjs
var Ba = !1, Va = 0;
function Ha() {
	Ba = !0, setTimeout(() => {
		Ba = !1;
	}, 50);
}
function Ua(e) {
	e.pointerType === "touch" && Ha();
}
function Wa() {
	if (!(typeof document > "u")) return Va === 0 && typeof PointerEvent < "u" && document.addEventListener("pointerup", Ua), Va++, () => {
		Va--, !(Va > 0) && typeof PointerEvent < "u" && document.removeEventListener("pointerup", Ua);
	};
}
function Ga(e) {
	let { onHoverStart: t, onHoverChange: n, onHoverEnd: r, isDisabled: i } = e, [a, o] = (0, z.useState)(!1), s = (0, z.useRef)({
		isHovered: !1,
		ignoreEmulatedMouseEvents: !1,
		pointerType: "",
		target: null
	}).current;
	(0, z.useEffect)(Wa, []);
	let { addGlobalListener: c, removeAllGlobalListeners: l } = ci(), { hoverProps: u, triggerHoverEnd: d } = (0, z.useMemo)(() => {
		let e = (e, r) => {
			if (s.pointerType = r, i || r === "touch" || s.isHovered || !q(e.currentTarget, Y(e))) return;
			s.isHovered = !0;
			let l = e.currentTarget;
			s.target = l, c(G(Y(e)), "pointerover", (e) => {
				s.isHovered && s.target && !q(s.target, Y(e)) && a(e, e.pointerType);
			}, { capture: !0 }), t && t({
				type: "hoverstart",
				target: l,
				pointerType: r
			}), n && n(!0), o(!0);
		}, a = (e, t) => {
			let i = s.target;
			s.pointerType = "", s.target = null, !(t === "touch" || !s.isHovered || !i) && (s.isHovered = !1, l(), r && r({
				type: "hoverend",
				target: i,
				pointerType: t
			}), n && n(!1), o(!1));
		}, u = {};
		return typeof PointerEvent < "u" && (u.onPointerEnter = (t) => {
			Ba && t.pointerType === "mouse" || e(t, t.pointerType);
		}, u.onPointerLeave = (e) => {
			!i && q(e.currentTarget, Y(e)) && a(e, e.pointerType);
		}), {
			hoverProps: u,
			triggerHoverEnd: a
		};
	}, [
		t,
		n,
		r,
		i,
		s,
		c,
		l
	]);
	return (0, z.useEffect)(() => {
		i && d({ currentTarget: s.target }, s.pointerType);
	}, [i]), {
		hoverProps: u,
		isHovered: a
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+interactions@3.27.1_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/interactions/dist/useScrollWheel.mjs
function Ka(e, t) {
	let { onScroll: n, isDisabled: r } = e, i = (0, z.useCallback)((e) => {
		e.ctrlKey || (e.preventDefault(), e.stopPropagation(), n && n({
			deltaX: e.deltaX,
			deltaY: e.deltaY
		}));
	}, [n]);
	pi(t, "wheel", r ? void 0 : i);
}
//#endregion
//#region ../node_modules/.pnpm/@internationalized+string@3.2.7/node_modules/@internationalized/string/dist/LocalizedStringDictionary.mjs
var qa = Symbol.for("react-aria.i18n.locale"), Ja = Symbol.for("react-aria.i18n.strings"), Ya = void 0, Xa = class e {
	getStringForLocale(e, t) {
		let n = this.getStringsForLocale(t)[e];
		if (!n) throw Error(`Could not find intl message ${e} in ${t} locale`);
		return n;
	}
	getStringsForLocale(e) {
		let t = this.strings[e];
		return t || (t = Za(e, this.strings, this.defaultLocale), this.strings[e] = t), t;
	}
	static getGlobalDictionaryForPackage(t) {
		if (typeof window > "u") return null;
		let n = window[qa];
		if (Ya === void 0) {
			let t = window[Ja];
			if (!t) return null;
			Ya = {};
			for (let r in t) Ya[r] = new e({ [n]: t[r] }, n);
		}
		let r = Ya?.[t];
		if (!r) throw Error(`Strings for package "${t}" were not included by LocalizedStringProvider. Please add it to the list passed to createLocalizedStringDictionary.`);
		return r;
	}
	constructor(e, t = "en-US") {
		this.strings = Object.fromEntries(Object.entries(e).filter(([, e]) => e)), this.defaultLocale = t;
	}
};
function Za(e, t, n = "en-US") {
	if (t[e]) return t[e];
	let r = Qa(e);
	if (t[r]) return t[r];
	for (let e in t) if (e.startsWith(r + "-")) return t[e];
	return t[n];
}
function Qa(e) {
	return Intl.Locale ? new Intl.Locale(e).language : e.split("-")[0];
}
//#endregion
//#region ../node_modules/.pnpm/@internationalized+string@3.2.7/node_modules/@internationalized/string/dist/LocalizedStringFormatter.mjs
var $a = /* @__PURE__ */ new Map(), eo = /* @__PURE__ */ new Map(), to = class {
	format(e, t) {
		let n = this.strings.getStringForLocale(e, this.locale);
		return typeof n == "function" ? n(t, this) : n;
	}
	plural(e, t, n = "cardinal") {
		let r = t["=" + e];
		if (r) return typeof r == "function" ? r() : r;
		let i = this.locale + ":" + n, a = $a.get(i);
		return a || (a = new Intl.PluralRules(this.locale, { type: n }), $a.set(i, a)), r = t[a.select(e)] || t.other, typeof r == "function" ? r() : r;
	}
	number(e) {
		let t = eo.get(this.locale);
		return t || (t = new Intl.NumberFormat(this.locale), eo.set(this.locale, t)), t.format(e);
	}
	select(e, t) {
		let n = e[t] || e.other;
		return typeof n == "function" ? n() : n;
	}
	constructor(e, t) {
		this.locale = e, this.strings = t;
	}
}, no = /* @__PURE__ */ new WeakMap();
function ro(e) {
	let t = no.get(e);
	return t || (t = new Xa(e), no.set(e, t)), t;
}
function io(e, t) {
	return t && Xa.getGlobalDictionaryForPackage(t) || ro(e);
}
function ao(e, t) {
	let { locale: n } = de(), r = io(e, t);
	return (0, z.useMemo)(() => new to(n, r), [n, r]);
}
//#endregion
//#region ../node_modules/.pnpm/@internationalized+number@3.6.5/node_modules/@internationalized/number/dist/NumberParser.mjs
var oo = /* @__PURE__ */ RegExp("^.*\\(.*\\).*$"), so = [
	"latn",
	"arab",
	"hanidec",
	"deva",
	"beng",
	"fullwide"
], co = class {
	parse(e) {
		return uo(this.locale, this.options, e).parse(e);
	}
	isValidPartialNumber(e, t, n) {
		return uo(this.locale, this.options, e).isValidPartialNumber(e, t, n);
	}
	getNumberingSystem(e) {
		return uo(this.locale, this.options, e).options.numberingSystem;
	}
	constructor(e, t = {}) {
		this.locale = e, this.options = t;
	}
}, lo = /* @__PURE__ */ new Map();
function uo(e, t, n) {
	let r = fo(e, t);
	if (!e.includes("-nu-") && !r.isValidPartialNumber(n)) {
		for (let i of so) if (i !== r.options.numberingSystem) {
			let r = fo(e + (e.includes("-u-") ? "-nu-" : "-u-nu-") + i, t);
			if (r.isValidPartialNumber(n)) return r;
		}
	}
	return r;
}
function fo(e, t) {
	let n = e + (t ? Object.entries(t).sort((e, t) => e[0] < t[0] ? -1 : 1).join() : ""), r = lo.get(n);
	return r || (r = new po(e, t), lo.set(n, r)), r;
}
var po = class {
	parse(e) {
		let t = this.sanitize(e);
		if (this.symbols.group && (t = _o(t, this.symbols.group, "")), this.symbols.decimal && (t = t.replace(this.symbols.decimal, ".")), this.symbols.minusSign && (t = t.replace(this.symbols.minusSign, "-")), t = t.replace(this.symbols.numeral, this.symbols.index), this.options.style === "percent") {
			let e = t.indexOf("-");
			t = t.replace("-", ""), t = t.replace("+", "");
			let n = t.indexOf(".");
			n === -1 && (n = t.length), t = t.replace(".", ""), t = n - 2 == 0 ? `0.${t}` : n - 2 == -1 ? `0.0${t}` : n - 2 == -2 ? "0.00" : `${t.slice(0, n - 2)}.${t.slice(n - 2)}`, e > -1 && (t = `-${t}`);
		}
		let n = t ? +t : NaN;
		if (isNaN(n)) return NaN;
		if (this.options.style === "percent") {
			let e = {
				...this.options,
				style: "decimal",
				minimumFractionDigits: Math.min((this.options.minimumFractionDigits ?? 0) + 2, 20),
				maximumFractionDigits: Math.min((this.options.maximumFractionDigits ?? 0) + 2, 20)
			};
			return new co(this.locale, e).parse(new pe(this.locale, e).format(n));
		}
		return this.options.currencySign === "accounting" && oo.test(e) && (n = -1 * n), n;
	}
	sanitize(e) {
		return e = e.replace(this.symbols.literals, ""), this.symbols.minusSign && (e = e.replace("-", this.symbols.minusSign)), this.options.numberingSystem === "arab" && (this.symbols.decimal && (e = e.replace(",", this.symbols.decimal), e = e.replace("،", this.symbols.decimal)), this.symbols.group && (e = _o(e, ".", this.symbols.group))), this.symbols.group === "’" && e.includes("'") && (e = _o(e, "'", this.symbols.group)), this.options.locale === "fr-FR" && this.symbols.group && (e = _o(e, " ", this.symbols.group), e = _o(e, /\u00A0/g, this.symbols.group)), e;
	}
	isValidPartialNumber(e, t = -Infinity, n = Infinity) {
		return e = this.sanitize(e), this.symbols.minusSign && e.startsWith(this.symbols.minusSign) && t < 0 ? e = e.slice(this.symbols.minusSign.length) : this.symbols.plusSign && e.startsWith(this.symbols.plusSign) && n > 0 && (e = e.slice(this.symbols.plusSign.length)), this.symbols.group && e.startsWith(this.symbols.group) || this.symbols.decimal && e.indexOf(this.symbols.decimal) > -1 && this.options.maximumFractionDigits === 0 ? !1 : (this.symbols.group && (e = _o(e, this.symbols.group, "")), e = e.replace(this.symbols.numeral, ""), this.symbols.decimal && (e = e.replace(this.symbols.decimal, "")), e.length === 0);
	}
	constructor(e, t = {}) {
		this.locale = e, t.roundingIncrement !== 1 && t.roundingIncrement != null && (t.maximumFractionDigits == null && t.minimumFractionDigits == null ? (t.maximumFractionDigits = 0, t.minimumFractionDigits = 0) : t.maximumFractionDigits == null ? t.maximumFractionDigits = t.minimumFractionDigits : t.minimumFractionDigits ??= t.maximumFractionDigits), this.formatter = new Intl.NumberFormat(e, t), this.options = this.formatter.resolvedOptions(), this.symbols = go(e, this.formatter, this.options, t), this.options.style === "percent" && ((this.options.minimumFractionDigits ?? 0) > 18 || (this.options.maximumFractionDigits ?? 0) > 18) && console.warn("NumberParser cannot handle percentages with greater than 18 decimal places, please reduce the number in your options.");
	}
}, mo = /* @__PURE__ */ new Set([
	"decimal",
	"fraction",
	"integer",
	"minusSign",
	"plusSign",
	"group"
]), ho = [
	0,
	4,
	2,
	1,
	11,
	20,
	3,
	7,
	100,
	21,
	.1,
	1.1
];
function go(e, t, n, r) {
	let i = new Intl.NumberFormat(e, {
		...n,
		minimumSignificantDigits: 1,
		maximumSignificantDigits: 21,
		roundingIncrement: 1,
		roundingPriority: "auto",
		roundingMode: "halfExpand"
	}), a = i.formatToParts(-10000.111), o = i.formatToParts(10000.111), s = ho.map((e) => i.formatToParts(e)), c = a.find((e) => e.type === "minusSign")?.value ?? "-", l = o.find((e) => e.type === "plusSign")?.value;
	!l && (r?.signDisplay === "exceptZero" || r?.signDisplay === "always") && (l = "+");
	let u = new Intl.NumberFormat(e, {
		...n,
		minimumFractionDigits: 2,
		maximumFractionDigits: 2
	}).formatToParts(.001).find((e) => e.type === "decimal")?.value, d = a.find((e) => e.type === "group")?.value, f = a.filter((e) => !mo.has(e.type)).map((e) => vo(e.value)), p = s.flatMap((e) => e.filter((e) => !mo.has(e.type)).map((e) => vo(e.value))), m = [.../* @__PURE__ */ new Set([...f, ...p])].sort((e, t) => t.length - e.length), h = m.length === 0 ? /* @__PURE__ */ RegExp("[\\p{White_Space}]", "gu") : RegExp(`${m.join("|")}|[\\p{White_Space}]`, "gu"), g = [...new Intl.NumberFormat(n.locale, { useGrouping: !1 }).format(9876543210)].reverse(), _ = new Map(g.map((e, t) => [e, t])), v = RegExp(`[${g.join("")}]`, "g");
	return {
		minusSign: c,
		plusSign: l,
		decimal: u,
		group: d,
		literals: h,
		numeral: v,
		index: (e) => String(_.get(e))
	};
}
function _o(e, t, n) {
	return e.replaceAll ? e.replaceAll(t, n) : e.split(t).join(n);
}
function vo(e) {
	return e.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+button@3.14.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/button/dist/useButton.mjs
function yo(e, t) {
	let { elementType: n = "button", isDisabled: r, onPress: i, onPressStart: a, onPressEnd: o, onPressUp: s, onPressChange: c, preventFocusOnPress: l, allowFocusWhenDisabled: u, onClick: d, href: f, target: p, rel: m, type: h = "button" } = e, g;
	g = n === "button" ? {
		type: h,
		disabled: r,
		form: e.form,
		formAction: e.formAction,
		formEncType: e.formEncType,
		formMethod: e.formMethod,
		formNoValidate: e.formNoValidate,
		formTarget: e.formTarget,
		name: e.name,
		value: e.value
	} : {
		role: "button",
		href: n === "a" && !r ? f : void 0,
		target: n === "a" ? p : void 0,
		type: n === "input" ? h : void 0,
		disabled: n === "input" ? r : void 0,
		"aria-disabled": !r || n === "input" ? void 0 : r,
		rel: n === "a" ? m : void 0
	};
	let { pressProps: _, isPressed: v } = na({
		onPressStart: a,
		onPressEnd: o,
		onPressChange: c,
		onPress: i,
		onPressUp: s,
		onClick: d,
		isDisabled: r,
		preventFocusOnPress: l,
		ref: t
	}), { focusableProps: y } = Ra(e, t);
	u && (y.tabIndex = r ? -1 : y.tabIndex);
	let b = X(y, _, zr(e, { labelable: !0 }));
	return {
		isPressed: v,
		buttonProps: X(g, b, {
			"aria-haspopup": e["aria-haspopup"],
			"aria-expanded": e["aria-expanded"],
			"aria-controls": e["aria-controls"],
			"aria-pressed": e["aria-pressed"],
			"aria-current": e["aria-current"],
			"aria-disabled": e["aria-disabled"]
		})
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+focus@3.21.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/focus/dist/useFocusRing.mjs
function bo(e = {}) {
	let { autoFocus: t = !1, isTextInput: n, within: r } = e, i = (0, z.useRef)({
		isFocused: !1,
		isFocusVisible: t || Ea()
	}), [a, o] = (0, z.useState)(!1), [s, c] = (0, z.useState)(() => i.current.isFocused && i.current.isFocusVisible), l = (0, z.useCallback)(() => c(i.current.isFocused && i.current.isFocusVisible), []), u = (0, z.useCallback)((e) => {
		i.current.isFocused = e, i.current.isFocusVisible = Ea(), o(e), l();
	}, [l]);
	ja((e) => {
		i.current.isFocusVisible = e, l();
	}, [n, a], {
		enabled: a,
		isTextInput: n
	});
	let { focusProps: d } = Na({
		isDisabled: r,
		onFocusChange: u
	}), { focusWithinProps: f } = za({
		isDisabled: !r,
		onFocusWithinChange: u
	});
	return {
		isFocused: a,
		isFocusVisible: s,
		focusProps: r ? f : d
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+live-announcer@3.4.4/node_modules/@react-aria/live-announcer/dist/LiveAnnouncer.mjs
var xo = 7e3, So = null;
function Co(e, t = "assertive", n = xo) {
	So ? So.announce(e, t, n) : (So = new To(), (typeof IS_REACT_ACT_ENVIRONMENT == "boolean" ? IS_REACT_ACT_ENVIRONMENT : typeof jest < "u") ? So.announce(e, t, n) : setTimeout(() => {
		So?.isAttached() && So?.announce(e, t, n);
	}, 100));
}
function wo(e) {
	So && So.clear(e);
}
var To = class {
	isAttached() {
		return this.node?.isConnected;
	}
	createLog(e) {
		let t = document.createElement("div");
		return t.setAttribute("role", "log"), t.setAttribute("aria-live", e), t.setAttribute("aria-relevant", "additions"), t;
	}
	destroy() {
		this.node &&= (document.body.removeChild(this.node), null);
	}
	announce(e, t = "assertive", n = xo) {
		var r, i;
		if (!this.node) return;
		let a = document.createElement("div");
		typeof e == "object" ? (a.setAttribute("role", "img"), a.setAttribute("aria-labelledby", e["aria-labelledby"])) : a.textContent = e, t === "assertive" ? (r = this.assertiveLog) == null || r.appendChild(a) : (i = this.politeLog) == null || i.appendChild(a), e !== "" && setTimeout(() => {
			a.remove();
		}, n);
	}
	clear(e) {
		this.node && ((!e || e === "assertive") && this.assertiveLog && (this.assertiveLog.innerHTML = ""), (!e || e === "polite") && this.politeLog && (this.politeLog.innerHTML = ""));
	}
	constructor() {
		this.node = null, this.assertiveLog = null, this.politeLog = null, typeof document < "u" && (this.node = document.createElement("div"), this.node.dataset.liveAnnouncer = "true", Object.assign(this.node.style, {
			border: 0,
			clip: "rect(0 0 0 0)",
			clipPath: "inset(50%)",
			height: "1px",
			margin: "-1px",
			overflow: "hidden",
			padding: 0,
			position: "absolute",
			width: "1px",
			whiteSpace: "nowrap"
		}), this.assertiveLog = this.createLog("assertive"), this.node.appendChild(this.assertiveLog), this.politeLog = this.createLog("polite"), this.node.appendChild(this.politeLog), document.body.prepend(this.node));
	}
}, Eo = {
	badInput: !1,
	customError: !1,
	patternMismatch: !1,
	rangeOverflow: !1,
	rangeUnderflow: !1,
	stepMismatch: !1,
	tooLong: !1,
	tooShort: !1,
	typeMismatch: !1,
	valueMissing: !1,
	valid: !0
}, Do = {
	...Eo,
	customError: !0,
	valid: !1
}, Oo = {
	isInvalid: !1,
	validationDetails: Eo,
	validationErrors: []
}, ko = (0, z.createContext)({}), Ao = "__formValidationState" + Date.now();
function jo(e) {
	if (e[Ao]) {
		let { realtimeValidation: t, displayValidation: n, updateValidation: r, resetValidation: i, commitValidation: a } = e[Ao];
		return {
			realtimeValidation: t,
			displayValidation: n,
			updateValidation: r,
			resetValidation: i,
			commitValidation: a
		};
	}
	return Mo(e);
}
function Mo(e) {
	let { isInvalid: t, validationState: n, name: r, value: i, builtinValidation: a, validate: o, validationBehavior: s = "aria" } = e;
	n && (t ||= n === "invalid");
	let c = t === void 0 ? null : {
		isInvalid: t,
		validationErrors: [],
		validationDetails: Do
	}, l = (0, z.useMemo)(() => !o || i == null ? null : Fo(Po(o, i)), [o, i]);
	a?.validationDetails.valid && (a = void 0);
	let u = (0, z.useContext)(ko), d = (0, z.useMemo)(() => r ? Array.isArray(r) ? r.flatMap((e) => No(u[e])) : No(u[r]) : [], [u, r]), [f, p] = (0, z.useState)(u), [m, h] = (0, z.useState)(!1);
	u !== f && (p(u), h(!1));
	let g = (0, z.useMemo)(() => Fo(m ? [] : d), [m, d]), _ = (0, z.useRef)(Oo), [v, y] = (0, z.useState)(Oo), b = (0, z.useRef)(Oo), x = () => {
		if (!S) return;
		C(!1);
		let e = l || a || _.current;
		Io(e, b.current) || (b.current = e, y(e));
	}, [S, C] = (0, z.useState)(!1);
	return (0, z.useEffect)(x), {
		realtimeValidation: c || g || l || a || Oo,
		displayValidation: s === "native" ? c || g || v : c || g || l || a || v,
		updateValidation(e) {
			s === "aria" && !Io(v, e) ? y(e) : _.current = e;
		},
		resetValidation() {
			let e = Oo;
			Io(e, b.current) || (b.current = e, y(e)), s === "native" && C(!1), h(!0);
		},
		commitValidation() {
			s === "native" && C(!0), h(!0);
		}
	};
}
function No(e) {
	return e ? Array.isArray(e) ? e : [e] : [];
}
function Po(e, t) {
	if (typeof e == "function") {
		let n = e(t);
		if (n && typeof n != "boolean") return No(n);
	}
	return [];
}
function Fo(e) {
	return e.length ? {
		isInvalid: !0,
		validationErrors: e,
		validationDetails: Do
	} : null;
}
function Io(e, t) {
	return e === t || !!e && !!t && e.isInvalid === t.isInvalid && e.validationErrors.length === t.validationErrors.length && e.validationErrors.every((e, n) => e === t.validationErrors[n]) && Object.entries(e.validationDetails).every(([e, n]) => t.validationDetails[e] === n);
}
function Lo(...e) {
	let t = /* @__PURE__ */ new Set(), n = !1, r = { ...Eo };
	for (let o of e) {
		var i, a;
		for (let e of o.validationErrors) t.add(e);
		n ||= o.isInvalid;
		for (let e in r) (i = r)[a = e] || (i[a] = o.validationDetails[e]);
	}
	return r.valid = !n, {
		isInvalid: n,
		validationErrors: [...t],
		validationDetails: r
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+form@3.1.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/form/dist/useFormValidation.mjs
function Ro(e, t, n) {
	let { validationBehavior: r, focus: i } = e;
	U(() => {
		if (r === "native" && n?.current && !n.current.disabled) {
			let e = t.realtimeValidation.isInvalid ? t.realtimeValidation.validationErrors.join(" ") || "Invalid value." : "";
			n.current.setCustomValidity(e), n.current.hasAttribute("title") || (n.current.title = ""), t.realtimeValidation.isInvalid || t.updateValidation(Bo(n.current));
		}
	});
	let a = (0, z.useRef)(!1), o = Z(() => {
		a.current || t.resetValidation();
	}), s = Z((e) => {
		t.displayValidation.isInvalid || t.commitValidation();
		let r = n?.current?.form;
		if (!e.defaultPrevented && n && r && Vo(r) === n.current) {
			var a;
			i ? i() : (a = n.current) == null || a.focus(), Oa("keyboard");
		}
		e.preventDefault();
	}), c = Z(() => {
		t.commitValidation();
	});
	(0, z.useEffect)(() => {
		let e = n?.current;
		if (!e) return;
		let t = e.form, r = t?.reset;
		return t && (t.reset = () => {
			a.current = !window.event || window.event.type === "message" && Y(window.event) instanceof MessagePort, r?.call(t), a.current = !1;
		}), e.addEventListener("invalid", s), e.addEventListener("change", c), t?.addEventListener("reset", o), () => {
			e.removeEventListener("invalid", s), e.removeEventListener("change", c), t?.removeEventListener("reset", o), t && (t.reset = r);
		};
	}, [n, r]);
}
function zo(e) {
	let t = e.validity;
	return {
		badInput: t.badInput,
		customError: t.customError,
		patternMismatch: t.patternMismatch,
		rangeOverflow: t.rangeOverflow,
		rangeUnderflow: t.rangeUnderflow,
		stepMismatch: t.stepMismatch,
		tooLong: t.tooLong,
		tooShort: t.tooShort,
		typeMismatch: t.typeMismatch,
		valueMissing: t.valueMissing,
		valid: t.valid
	};
}
function Bo(e) {
	return {
		isInvalid: !e.validity.valid,
		validationDetails: zo(e),
		validationErrors: e.validationMessage ? [e.validationMessage] : []
	};
}
function Vo(e) {
	for (let t = 0; t < e.elements.length; t++) {
		let n = e.elements[t];
		if (n.validity?.valid === !1) return n;
	}
	return null;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+label@3.7.25_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/label/dist/useLabel.mjs
function Ho(e) {
	let { id: t, label: n, "aria-labelledby": r, "aria-label": i, labelElementType: a = "label" } = e;
	t = W(t);
	let o = W(), s = {};
	n && (r = r ? `${o} ${r}` : o, s = {
		id: o,
		htmlFor: a === "label" ? t : void 0
	});
	let c = li({
		id: t,
		"aria-label": i,
		"aria-labelledby": r
	});
	return {
		labelProps: s,
		fieldProps: c
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+label@3.7.25_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/label/dist/useField.mjs
function Uo(e) {
	let { description: t, errorMessage: n, isInvalid: r, validationState: i } = e, { labelProps: a, fieldProps: o } = Ho(e), s = wr([
		!!t,
		!!n,
		r,
		i
	]), c = wr([
		!!t,
		!!n,
		r,
		i
	]);
	return o = X(o, { "aria-describedby": [
		s,
		c,
		e["aria-describedby"]
	].filter(Boolean).join(" ") || void 0 }), {
		labelProps: a,
		fieldProps: o,
		descriptionProps: { id: s },
		errorMessageProps: { id: c }
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-stately+numberfield@3.11.0_react@19.2.8/node_modules/@react-stately/numberfield/dist/useNumberFieldState.mjs
function Wo(e) {
	let { minValue: t, maxValue: n, step: r, formatOptions: i, value: a, defaultValue: o = NaN, onChange: s, locale: c, isDisabled: l, isReadOnly: u } = e;
	a === null && (a = NaN), a !== void 0 && !isNaN(a) && (a = r !== void 0 && !isNaN(r) ? Q(a, t, n, r) : ki(a, t, n)), isNaN(o) || (o = r !== void 0 && !isNaN(r) ? Q(o, t, n, r) : ki(o, t, n));
	let [d, f] = Oi(a, isNaN(o) ? NaN : o, s), [p] = (0, z.useState)(d), [m, h] = (0, z.useState)(() => isNaN(d) ? "" : new pe(c, i).format(d)), g = (0, z.useMemo)(() => new co(c, i), [c, i]), _ = (0, z.useMemo)(() => g.getNumberingSystem(m), [g, m]), v = (0, z.useMemo)(() => new pe(c, {
		...i,
		numberingSystem: _
	}), [
		c,
		i,
		_
	]), y = (0, z.useMemo)(() => v.resolvedOptions(), [v]), b = (0, z.useCallback)((e) => isNaN(e) || e === null ? "" : v.format(e), [v]), x = jo({
		...e,
		value: d
	}), S = r !== void 0 && !isNaN(r) ? r : 1;
	y.style === "percent" && (r === void 0 || isNaN(r)) && (S = .01);
	let [C, w] = (0, z.useState)(d), [T, E] = (0, z.useState)(c), [D, O] = (0, z.useState)(i);
	(!Object.is(d, C) || c !== T || i !== D) && (h(b(d)), w(d), E(c), O(i));
	let k = (0, z.useMemo)(() => g.parse(m), [g, m]), A = (e) => {
		let i = e === void 0 ? m : e, o = k;
		if (e !== void 0 && (o = g.parse(i)), !i.length) {
			f(NaN), h(a === void 0 ? "" : b(d));
			return;
		}
		if (isNaN(o)) {
			h(b(d));
			return;
		}
		let s;
		s = r === void 0 || isNaN(r) ? ki(o, t, n) : Q(o, t, n, r), s = g.parse(b(s)), f(s), h(b(a === void 0 ? s : d)), x.commitValidation();
	}, j = (e, r = 0) => {
		let i = k;
		if (isNaN(i)) return Q(isNaN(r) ? 0 : r, t, n, S);
		{
			let r = Q(i, t, n, S);
			return e === "+" && r > i || e === "-" && r < i ? r : Q(Go(e, i, S), t, n, S);
		}
	}, M = () => {
		let e = j("+", t);
		e === d && h(b(e)), f(e), x.commitValidation();
	}, N = () => {
		let e = j("-", n);
		e === d && h(b(e)), f(e), x.commitValidation();
	}, P = () => {
		n != null && (f(Q(n, t, n, S)), x.commitValidation());
	}, F = () => {
		t != null && (f(t), x.commitValidation());
	}, I = (0, z.useMemo)(() => !l && !u && (isNaN(k) || n === void 0 || isNaN(n) || Q(k, t, n, S) > k || Go("+", k, S) <= n), [
		l,
		u,
		t,
		n,
		S,
		k
	]), L = (0, z.useMemo)(() => !l && !u && (isNaN(k) || t === void 0 || isNaN(t) || Q(k, t, n, S) < k || Go("-", k, S) >= t), [
		l,
		u,
		t,
		n,
		S,
		k
	]), ee = (e) => g.isValidPartialNumber(e, t, n);
	return {
		...x,
		validate: ee,
		increment: M,
		incrementToMax: P,
		decrement: N,
		decrementToMin: F,
		canIncrement: I,
		canDecrement: L,
		minValue: t,
		maxValue: n,
		numberValue: k,
		defaultNumberValue: isNaN(o) ? p : o,
		setNumberValue: f,
		setInputValue: h,
		inputValue: m,
		commit: A
	};
}
function Go(e, t, n) {
	let r = e === "+" ? t + n : t - n;
	if (t % 1 != 0 || n % 1 != 0) {
		let i = t.toString().split("."), a = n.toString().split("."), o = i[1] && i[1].length || 0, s = a[1] && a[1].length || 0, c = 10 ** Math.max(o, s);
		t = Math.round(t * c), n = Math.round(n * c), r = e === "+" ? t + n : t - n, r /= c;
	}
	return r;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+textfield@3.18.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/textfield/dist/useTextField.mjs
function Ko(e, t) {
	let { inputElementType: n = "input", isDisabled: r = !1, isRequired: i = !1, isReadOnly: a = !1, type: o = "text", validationBehavior: s = "aria" } = e, [c, l] = Oi(e.value, e.defaultValue || "", e.onChange), { focusableProps: u } = Ra(e, t), d = jo({
		...e,
		value: c
	}), { isInvalid: f, validationErrors: p, validationDetails: m } = d.displayValidation, { labelProps: h, fieldProps: g, descriptionProps: _, errorMessageProps: v } = Uo({
		...e,
		isInvalid: f,
		errorMessage: e.errorMessage || p
	}), y = zr(e, { labelable: !0 }), b = {
		type: o,
		pattern: e.pattern
	}, [x] = (0, z.useState)(c);
	return gi(t, e.defaultValue ?? x, l), Ro(e, d, t), {
		labelProps: h,
		inputProps: X(y, n === "input" ? b : void 0, {
			disabled: r,
			readOnly: a,
			required: i && s === "native",
			"aria-required": i && s === "aria" || void 0,
			"aria-invalid": f || void 0,
			"aria-errormessage": e["aria-errormessage"],
			"aria-activedescendant": e["aria-activedescendant"],
			"aria-autocomplete": e["aria-autocomplete"],
			"aria-haspopup": e["aria-haspopup"],
			"aria-controls": e["aria-controls"],
			value: c,
			onChange: (e) => l(Y(e).value),
			autoComplete: e.autoComplete,
			autoCapitalize: e.autoCapitalize,
			maxLength: e.maxLength,
			minLength: e.minLength,
			name: e.name,
			form: e.form,
			placeholder: e.placeholder,
			inputMode: e.inputMode,
			autoCorrect: e.autoCorrect,
			spellCheck: e.spellCheck,
			enterKeyHint: e.enterKeyHint,
			onCopy: e.onCopy,
			onCut: e.onCut,
			onPaste: e.onPaste,
			onCompositionEnd: e.onCompositionEnd,
			onCompositionStart: e.onCompositionStart,
			onCompositionUpdate: e.onCompositionUpdate,
			onSelect: e.onSelect,
			onBeforeInput: e.onBeforeInput,
			onInput: e.onInput,
			...u,
			...g
		}),
		descriptionProps: _,
		errorMessageProps: v,
		isInvalid: f,
		validationErrors: p,
		validationDetails: m
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+textfield@3.18.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/textfield/dist/useFormattedTextField.mjs
function qo() {
	return typeof window < "u" && window.InputEvent && typeof InputEvent.prototype.getTargetRanges == "function";
}
function Jo(e, t, n) {
	let r = Z((e) => {
		let r = n.current;
		if (!r) return;
		let i = null;
		switch (e.inputType) {
			case "historyUndo":
			case "historyRedo": return;
			case "insertLineBreak": return;
			case "deleteContent":
			case "deleteByCut":
			case "deleteByDrag":
				i = r.value.slice(0, r.selectionStart) + r.value.slice(r.selectionEnd);
				break;
			case "deleteContentForward":
				i = r.selectionEnd === r.selectionStart ? r.value.slice(0, r.selectionStart) + r.value.slice(r.selectionEnd + 1) : r.value.slice(0, r.selectionStart) + r.value.slice(r.selectionEnd);
				break;
			case "deleteContentBackward":
				i = r.selectionEnd === r.selectionStart ? r.value.slice(0, r.selectionStart - 1) + r.value.slice(r.selectionStart) : r.value.slice(0, r.selectionStart) + r.value.slice(r.selectionEnd);
				break;
			case "deleteSoftLineBackward":
			case "deleteHardLineBackward":
				i = r.value.slice(r.selectionStart);
				break;
			default: e.data != null && (i = r.value.slice(0, r.selectionStart) + e.data + r.value.slice(r.selectionEnd));
		}
		(i == null || !t.validate(i)) && e.preventDefault();
	});
	(0, z.useEffect)(() => {
		if (!qo() || !n.current) return;
		let e = n.current;
		return e.addEventListener("beforeinput", r, !1), () => {
			e.removeEventListener("beforeinput", r, !1);
		};
	}, [n]);
	let i = qo() ? null : (e) => {
		let n = Y(e).value.slice(0, Y(e).selectionStart) + e.data + Y(e).value.slice(Y(e).selectionEnd);
		t.validate(n) || e.preventDefault();
	}, { labelProps: a, inputProps: o, descriptionProps: s, errorMessageProps: c, ...l } = Ko(e, n), u = (0, z.useRef)(null);
	return {
		inputProps: X(o, {
			onBeforeInput: i,
			onCompositionStart() {
				let { value: e, selectionStart: t, selectionEnd: r } = n.current;
				u.current = {
					value: e,
					selectionStart: t,
					selectionEnd: r
				};
			},
			onCompositionEnd() {
				if (n.current && !t.validate(n.current.value)) {
					let { value: e, selectionStart: r, selectionEnd: i } = u.current;
					n.current.value = e, n.current.setSelectionRange(r, i), t.setInputValue(e);
				}
			}
		}),
		labelProps: a,
		descriptionProps: s,
		errorMessageProps: c,
		...l
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/ar-AE.mjs
var Yo = {};
Yo = { Empty: "فارغ" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/bg-BG.mjs
var Xo = {};
Xo = { Empty: "Изпразни" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/cs-CZ.mjs
var Zo = {};
Zo = { Empty: "Prázdné" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/da-DK.mjs
var Qo = {};
Qo = { Empty: "Tom" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/de-DE.mjs
var $o = {};
$o = { Empty: "Leer" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/el-GR.mjs
var es = {};
es = { Empty: "Άδειο" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/en-US.mjs
var ts = {};
ts = { Empty: "Empty" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/es-ES.mjs
var ns = {};
ns = { Empty: "Vacío" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/et-EE.mjs
var rs = {};
rs = { Empty: "Tühjenda" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/fi-FI.mjs
var is = {};
is = { Empty: "Tyhjä" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/fr-FR.mjs
var as = {};
as = { Empty: "Vide" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/he-IL.mjs
var os = {};
os = { Empty: "ריק" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/hr-HR.mjs
var ss = {};
ss = { Empty: "Prazno" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/hu-HU.mjs
var cs = {};
cs = { Empty: "Üres" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/it-IT.mjs
var ls = {};
ls = { Empty: "Vuoto" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/ja-JP.mjs
var us = {};
us = { Empty: "空" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/ko-KR.mjs
var ds = {};
ds = { Empty: "비어 있음" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/lt-LT.mjs
var fs = {};
fs = { Empty: "Tuščias" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/lv-LV.mjs
var ps = {};
ps = { Empty: "Tukšs" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/nb-NO.mjs
var ms = {};
ms = { Empty: "Tom" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/nl-NL.mjs
var hs = {};
hs = { Empty: "Leeg" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/pl-PL.mjs
var gs = {};
gs = { Empty: "Pusty" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/pt-BR.mjs
var _s = {};
_s = { Empty: "Vazio" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/pt-PT.mjs
var vs = {};
vs = { Empty: "Vazio" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/ro-RO.mjs
var ys = {};
ys = { Empty: "Gol" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/ru-RU.mjs
var bs = {};
bs = { Empty: "Не заполнено" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/sk-SK.mjs
var xs = {};
xs = { Empty: "Prázdne" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/sl-SI.mjs
var Ss = {};
Ss = { Empty: "Prazen" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/sr-SP.mjs
var Cs = {};
Cs = { Empty: "Prazno" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/sv-SE.mjs
var ws = {};
ws = { Empty: "Tomt" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/tr-TR.mjs
var Ts = {};
Ts = { Empty: "Boş" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/uk-UA.mjs
var Es = {};
Es = { Empty: "Пусто" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/zh-CN.mjs
var Ds = {};
Ds = { Empty: "空" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/zh-TW.mjs
var Os = {};
Os = { Empty: "空白" };
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/intlStrings.mjs
var ks = {};
ks = {
	"ar-AE": Yo,
	"bg-BG": Xo,
	"cs-CZ": Zo,
	"da-DK": Qo,
	"de-DE": $o,
	"el-GR": es,
	"en-US": ts,
	"es-ES": ns,
	"et-EE": rs,
	"fi-FI": is,
	"fr-FR": as,
	"he-IL": os,
	"hr-HR": ss,
	"hu-HU": cs,
	"it-IT": ls,
	"ja-JP": us,
	"ko-KR": ds,
	"lt-LT": fs,
	"lv-LV": ps,
	"nb-NO": ms,
	"nl-NL": hs,
	"pl-PL": gs,
	"pt-BR": _s,
	"pt-PT": vs,
	"ro-RO": ys,
	"ru-RU": bs,
	"sk-SK": xs,
	"sl-SI": Ss,
	"sr-SP": Cs,
	"sv-SE": ws,
	"tr-TR": Ts,
	"uk-UA": Es,
	"zh-CN": Ds,
	"zh-TW": Os
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+spinbutton@3.7.2_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/spinbutton/dist/useSpinButton.mjs
function As(e) {
	return e && e.__esModule ? e.default : e;
}
var js = () => {};
function Ms(e) {
	let t = (0, z.useRef)(void 0), { value: n, textValue: r, minValue: i, maxValue: a, isDisabled: o, isReadOnly: s, isRequired: c, onIncrement: l, onIncrementPage: u, onDecrement: d, onDecrementPage: f, onDecrementToMin: p, onIncrementToMax: m } = e, h = ao(As(ks), "@react-aria/spinbutton"), g = (0, z.useRef)(!1), _ = (0, z.useCallback)(() => {
		clearTimeout(t.current), g.current = !1;
	}, []), v = Z(() => {
		_();
	});
	(0, z.useEffect)(() => () => v(), []);
	let y = (e) => {
		if (!(e.ctrlKey || e.metaKey || e.shiftKey || e.altKey || s || e.nativeEvent.isComposing)) switch (e.key) {
			case "PageUp": if (u) {
				e.preventDefault(), u?.();
				break;
			}
			case "ArrowUp":
			case "Up":
				l && (e.preventDefault(), l?.());
				break;
			case "PageDown": if (f) {
				e.preventDefault(), f?.();
				break;
			}
			case "ArrowDown":
			case "Down":
				d && (e.preventDefault(), d?.());
				break;
			case "Home":
				p && (e.preventDefault(), p?.());
				break;
			case "End": m && (e.preventDefault(), m?.());
		}
	}, b = (0, z.useRef)(!1), x = () => {
		b.current = !0;
	}, S = () => {
		b.current = !1;
	}, C = r === "" ? h.format("Empty") : (r || `${n}`).replace("-", "−");
	(0, z.useEffect)(() => {
		b.current && (wo("assertive"), Co(C, "assertive"));
	}, [C]);
	let w = (0, z.useCallback)(() => {
		_();
	}, [_]), T = Z(l ?? js), E = Z(d ?? js), D = Z(() => {
		(a === void 0 || isNaN(a) || n === void 0 || isNaN(n) || n < a) && (T(), O(60));
	}), O = Z((e) => {
		v(), g.current = !0, t.current = window.setTimeout(D, e);
	}), k = Z(() => {
		(i === void 0 || isNaN(i) || n === void 0 || isNaN(n) || n > i) && (E(), A(60));
	}), A = Z((e) => {
		v(), g.current = !0, t.current = window.setTimeout(k, e);
	}), j = (e) => {
		e.preventDefault();
	}, { addGlobalListener: M, removeAllGlobalListeners: N } = ci(), P = (0, z.useRef)(!1), [F, I] = (0, z.useState)(null);
	(0, z.useEffect)(() => {
		F === "touch" ? O(600) : F && O(400);
	}, [F]);
	let [L, ee] = (0, z.useState)(null);
	return (0, z.useEffect)(() => {
		L === "touch" ? A(600) : L && A(400);
	}, [L]), {
		spinButtonProps: {
			role: "spinbutton",
			"aria-valuenow": n !== void 0 && !isNaN(n) ? n : void 0,
			"aria-valuetext": C,
			"aria-valuemin": i,
			"aria-valuemax": a,
			"aria-disabled": o || void 0,
			"aria-readonly": s || void 0,
			"aria-required": c || void 0,
			onKeyDown: y,
			onFocus: x,
			onBlur: S
		},
		incrementButtonProps: {
			onPressStart: (e) => {
				_(), e.pointerType === "touch" ? (M(window, "pointercancel", w, { capture: !0 }), P.current = !1, I("touch")) : (l?.(), I("mouse")), M(window, "contextmenu", j);
			},
			onPressUp: (e) => {
				_(), e.pointerType === "touch" && (P.current = !0), N(), I(null);
			},
			onPressEnd: (e) => {
				_(), e.pointerType === "touch" && !g.current && P.current && l?.(), P.current = !1, I(null);
			},
			onFocus: x,
			onBlur: S
		},
		decrementButtonProps: {
			onPressStart: (e) => {
				_(), e.pointerType === "touch" ? (M(window, "pointercancel", w, { capture: !0 }), P.current = !1, ee("touch")) : (d?.(), ee("mouse"));
			},
			onPressUp: (e) => {
				_(), e.pointerType === "touch" && (P.current = !0), N(), ee(null);
			},
			onPressEnd: (e) => {
				_(), e.pointerType === "touch" && !g.current && P.current && d?.(), P.current = !1, ee(null);
			},
			onFocus: x,
			onBlur: S
		}
	};
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/ar-AE.mjs
var Ns = {};
Ns = {
	decrease: (e) => `\u{62E}\u{641}\u{636} ${e.fieldLabel}`,
	increase: (e) => `\u{632}\u{64A}\u{627}\u{62F}\u{629} ${e.fieldLabel}`,
	numberField: "حقل رقمي"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/bg-BG.mjs
var Ps = {};
Ps = {
	decrease: (e) => `\u{41D}\u{430}\u{43C}\u{430}\u{43B}\u{44F}\u{432}\u{430}\u{43D}\u{435} ${e.fieldLabel}`,
	increase: (e) => `\u{423}\u{441}\u{438}\u{43B}\u{432}\u{430}\u{43D}\u{435} ${e.fieldLabel}`,
	numberField: "Номер на полето"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/cs-CZ.mjs
var Fs = {};
Fs = {
	decrease: (e) => `Sn\xed\u{17E}it ${e.fieldLabel}`,
	increase: (e) => `Zv\xfd\u{161}it ${e.fieldLabel}`,
	numberField: "Číselné pole"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/da-DK.mjs
var Is = {};
Is = {
	decrease: (e) => `Reducer ${e.fieldLabel}`,
	increase: (e) => `\xd8g ${e.fieldLabel}`,
	numberField: "Talfelt"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/de-DE.mjs
var Ls = {};
Ls = {
	decrease: (e) => `${e.fieldLabel} verringern`,
	increase: (e) => `${e.fieldLabel} erh\xf6hen`,
	numberField: "Nummernfeld"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/el-GR.mjs
var Rs = {};
Rs = {
	decrease: (e) => `\u{39C}\u{3B5}\u{3AF}\u{3C9}\u{3C3}\u{3B7} ${e.fieldLabel}`,
	increase: (e) => `\u{391}\u{3CD}\u{3BE}\u{3B7}\u{3C3}\u{3B7} ${e.fieldLabel}`,
	numberField: "Πεδίο αριθμού"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/en-US.mjs
var zs = {};
zs = {
	decrease: (e) => `Decrease ${e.fieldLabel}`,
	increase: (e) => `Increase ${e.fieldLabel}`,
	numberField: "Number field"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/es-ES.mjs
var Bs = {};
Bs = {
	decrease: (e) => `Reducir ${e.fieldLabel}`,
	increase: (e) => `Aumentar ${e.fieldLabel}`,
	numberField: "Campo de número"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/et-EE.mjs
var Vs = {};
Vs = {
	decrease: (e) => `V\xe4henda ${e.fieldLabel}`,
	increase: (e) => `Suurenda ${e.fieldLabel}`,
	numberField: "Numbri väli"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/fi-FI.mjs
var Hs = {};
Hs = {
	decrease: (e) => `V\xe4henn\xe4 ${e.fieldLabel}`,
	increase: (e) => `Lis\xe4\xe4 ${e.fieldLabel}`,
	numberField: "Numerokenttä"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/fr-FR.mjs
var Us = {};
Us = {
	decrease: (e) => `Diminuer ${e.fieldLabel}`,
	increase: (e) => `Augmenter ${e.fieldLabel}`,
	numberField: "Champ de nombre"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/he-IL.mjs
var Ws = {};
Ws = {
	decrease: (e) => `\u{5D4}\u{5E7}\u{5D8}\u{5DF} ${e.fieldLabel}`,
	increase: (e) => `\u{5D4}\u{5D2}\u{5D3}\u{5DC} ${e.fieldLabel}`,
	numberField: "שדה מספר"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/hr-HR.mjs
var Gs = {};
Gs = {
	decrease: (e) => `Smanji ${e.fieldLabel}`,
	increase: (e) => `Pove\u{107}aj ${e.fieldLabel}`,
	numberField: "Polje broja"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/hu-HU.mjs
var Ks = {};
Ks = {
	decrease: (e) => `${e.fieldLabel} cs\xf6kkent\xe9se`,
	increase: (e) => `${e.fieldLabel} n\xf6vel\xe9se`,
	numberField: "Számmező"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/it-IT.mjs
var qs = {};
qs = {
	decrease: (e) => `Riduci ${e.fieldLabel}`,
	increase: (e) => `Aumenta ${e.fieldLabel}`,
	numberField: "Campo numero"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/ja-JP.mjs
var Js = {};
Js = {
	decrease: (e) => `${e.fieldLabel}\u{3092}\u{7E2E}\u{5C0F}`,
	increase: (e) => `${e.fieldLabel}\u{3092}\u{62E1}\u{5927}`,
	numberField: "数値フィールド"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/ko-KR.mjs
var Ys = {};
Ys = {
	decrease: (e) => `${e.fieldLabel} \u{AC10}\u{C18C}`,
	increase: (e) => `${e.fieldLabel} \u{C99D}\u{AC00}`,
	numberField: "번호 필드"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/lt-LT.mjs
var Xs = {};
Xs = {
	decrease: (e) => `Suma\u{17E}inti ${e.fieldLabel}`,
	increase: (e) => `Padidinti ${e.fieldLabel}`,
	numberField: "Numerio laukas"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/lv-LV.mjs
var Zs = {};
Zs = {
	decrease: (e) => `Samazin\u{101}\u{161}ana ${e.fieldLabel}`,
	increase: (e) => `Palielin\u{101}\u{161}ana ${e.fieldLabel}`,
	numberField: "Skaitļu lauks"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/nb-NO.mjs
var Qs = {};
Qs = {
	decrease: (e) => `Reduser ${e.fieldLabel}`,
	increase: (e) => `\xd8k ${e.fieldLabel}`,
	numberField: "Tallfelt"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/nl-NL.mjs
var $s = {};
$s = {
	decrease: (e) => `${e.fieldLabel} verlagen`,
	increase: (e) => `${e.fieldLabel} verhogen`,
	numberField: "Getalveld"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/pl-PL.mjs
var ec = {};
ec = {
	decrease: (e) => `Zmniejsz ${e.fieldLabel}`,
	increase: (e) => `Zwi\u{119}ksz ${e.fieldLabel}`,
	numberField: "Pole numeru"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/pt-BR.mjs
var tc = {};
tc = {
	decrease: (e) => `Diminuir ${e.fieldLabel}`,
	increase: (e) => `Aumentar ${e.fieldLabel}`,
	numberField: "Campo de número"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/pt-PT.mjs
var nc = {};
nc = {
	decrease: (e) => `Diminuir ${e.fieldLabel}`,
	increase: (e) => `Aumentar ${e.fieldLabel}`,
	numberField: "Campo numérico"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/ro-RO.mjs
var rc = {};
rc = {
	decrease: (e) => `Sc\u{103}dere ${e.fieldLabel}`,
	increase: (e) => `Cre\u{219}tere ${e.fieldLabel}`,
	numberField: "Câmp numeric"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/ru-RU.mjs
var ic = {};
ic = {
	decrease: (e) => `\u{423}\u{43C}\u{435}\u{43D}\u{44C}\u{448}\u{435}\u{43D}\u{438}\u{435} ${e.fieldLabel}`,
	increase: (e) => `\u{423}\u{432}\u{435}\u{43B}\u{438}\u{447}\u{435}\u{43D}\u{438}\u{435} ${e.fieldLabel}`,
	numberField: "Числовое поле"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/sk-SK.mjs
var ac = {};
ac = {
	decrease: (e) => `Zn\xed\u{17E}i\u{165} ${e.fieldLabel}`,
	increase: (e) => `Zv\xfd\u{161}i\u{165} ${e.fieldLabel}`,
	numberField: "Číselné pole"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/sl-SI.mjs
var oc = {};
oc = {
	decrease: (e) => `Upadati ${e.fieldLabel}`,
	increase: (e) => `Pove\u{10D}ajte ${e.fieldLabel}`,
	numberField: "Številčno polje"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/sr-SP.mjs
var sc = {};
sc = {
	decrease: (e) => `Smanji ${e.fieldLabel}`,
	increase: (e) => `Pove\u{107}aj ${e.fieldLabel}`,
	numberField: "Polje broja"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/sv-SE.mjs
var cc = {};
cc = {
	decrease: (e) => `Minska ${e.fieldLabel}`,
	increase: (e) => `\xd6ka ${e.fieldLabel}`,
	numberField: "Nummerfält"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/tr-TR.mjs
var lc = {};
lc = {
	decrease: (e) => `${e.fieldLabel} azalt`,
	increase: (e) => `${e.fieldLabel} artt\u{131}r`,
	numberField: "Sayı alanı"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/uk-UA.mjs
var uc = {};
uc = {
	decrease: (e) => `\u{417}\u{43C}\u{435}\u{43D}\u{448}\u{438}\u{442}\u{438} ${e.fieldLabel}`,
	increase: (e) => `\u{417}\u{431}\u{456}\u{43B}\u{44C}\u{448}\u{438}\u{442}\u{438} ${e.fieldLabel}`,
	numberField: "Поле номера"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/zh-CN.mjs
var dc = {};
dc = {
	decrease: (e) => `\u{964D}\u{4F4E} ${e.fieldLabel}`,
	increase: (e) => `\u{63D0}\u{9AD8} ${e.fieldLabel}`,
	numberField: "数字字段"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/zh-TW.mjs
var fc = {};
fc = {
	decrease: (e) => `\u{7E2E}\u{5C0F} ${e.fieldLabel}`,
	increase: (e) => `\u{653E}\u{5927} ${e.fieldLabel}`,
	numberField: "數字欄位"
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/intlStrings.mjs
var pc = {};
pc = {
	"ar-AE": Ns,
	"bg-BG": Ps,
	"cs-CZ": Fs,
	"da-DK": Is,
	"de-DE": Ls,
	"el-GR": Rs,
	"en-US": zs,
	"es-ES": Bs,
	"et-EE": Vs,
	"fi-FI": Hs,
	"fr-FR": Us,
	"he-IL": Ws,
	"hr-HR": Gs,
	"hu-HU": Ks,
	"it-IT": qs,
	"ja-JP": Js,
	"ko-KR": Ys,
	"lt-LT": Xs,
	"lv-LV": Zs,
	"nb-NO": Qs,
	"nl-NL": $s,
	"pl-PL": ec,
	"pt-BR": tc,
	"pt-PT": nc,
	"ro-RO": rc,
	"ru-RU": ic,
	"sk-SK": ac,
	"sl-SI": oc,
	"sr-SP": sc,
	"sv-SE": cc,
	"tr-TR": lc,
	"uk-UA": uc,
	"zh-CN": dc,
	"zh-TW": fc
};
//#endregion
//#region ../node_modules/.pnpm/@react-aria+numberfield@3.12.5_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/numberfield/dist/useNumberField.mjs
function mc(e) {
	return e && e.__esModule ? e.default : e;
}
function hc(e, t, n) {
	let { id: r, decrementAriaLabel: i, incrementAriaLabel: a, isDisabled: o, isReadOnly: s, isRequired: c, minValue: l, maxValue: u, autoFocus: d, label: f, formatOptions: p, onBlur: m = () => {}, onFocus: h, onFocusChange: g, onKeyDown: _, onKeyUp: v, description: y, errorMessage: b, isWheelDisabled: x, ...S } = e, { increment: C, incrementToMax: w, decrement: T, decrementToMin: E, numberValue: D, inputValue: O, commit: k, commitValidation: A } = t, j = ao(mc(pc), "@react-aria/numberfield"), M = (0, z.useCallback)(() => {
		let e = n.current?.value ?? "";
		(0, Yi.flushSync)(() => {
			k();
		}), n.current?.value !== e && Co(n.current?.value ?? "", "assertive");
	}, [k, n]), N = W(r), { focusProps: P } = Na({ onBlur() {
		M();
	} }), F = fe(p), I = (0, z.useMemo)(() => F.resolvedOptions(), [F]), L = fe({
		...p,
		currencySign: void 0
	}), { spinButtonProps: ee, incrementButtonProps: te, decrementButtonProps: ne } = Ms({
		isDisabled: o,
		isReadOnly: s,
		isRequired: c,
		maxValue: u,
		minValue: l,
		onIncrement: C,
		onIncrementToMax: w,
		onDecrement: T,
		onDecrementToMin: E,
		value: D,
		textValue: (0, z.useMemo)(() => isNaN(D) ? "" : L.format(D), [L, D])
	}), [re, ie] = (0, z.useState)(!1), { focusWithinProps: ae } = za({
		isDisabled: o,
		onFocusWithinChange: ie
	});
	Ka({
		onScroll: (0, z.useCallback)((e) => {
			Math.abs(e.deltaY) <= Math.abs(e.deltaX) || (e.deltaY > 0 ? C() : e.deltaY < 0 && T());
		}, [T, C]),
		isDisabled: x || o || s || !re
	}, n);
	let oe = (I.maximumFractionDigits ?? 0) > 0, se = t.minValue === void 0 || isNaN(t.minValue) || t.minValue < 0, R = "numeric";
	Yr() ? se ? R = "text" : oe && (R = "decimal") : ei() && (se ? R = "numeric" : oe && (R = "decimal"));
	let ce = (e) => {
		t.validate(e) && t.setInputValue(e);
	}, le = (t) => {
		var n;
		(n = e.onPaste) == null || n.call(e, t);
		let r = Y(t);
		if (r && (r.selectionEnd ?? -1) - (r.selectionStart ?? 0) === r.value.length) {
			var i, a;
			t.preventDefault(), k(((a = t.clipboardData) == null || (i = a.getData) == null ? void 0 : i.call(a, "text/plain")?.trim()) ?? "");
		}
	}, ue = zr(e), de = (0, z.useCallback)((e) => {
		e.nativeEvent.isComposing || (e.key === "Enter" ? (k(), A()) : e.continuePropagation());
	}, [k, A]), { isInvalid: pe, validationErrors: me, validationDetails: he } = t.displayValidation, { labelProps: ge, inputProps: _e, descriptionProps: ve, errorMessageProps: ye } = Jo({
		...S,
		...ue,
		name: void 0,
		form: void 0,
		label: f,
		autoFocus: d,
		isDisabled: o,
		isReadOnly: s,
		isRequired: c,
		validate: void 0,
		[Ao]: t,
		value: O,
		defaultValue: "!",
		autoComplete: "off",
		"aria-label": e["aria-label"] || void 0,
		"aria-labelledby": e["aria-labelledby"] || void 0,
		id: N,
		type: "text",
		inputMode: R,
		onChange: ce,
		onBlur: m,
		onFocus: h,
		onFocusChange: g,
		onKeyDown: (0, z.useMemo)(() => Tr(de, _), [de, _]),
		onKeyUp: v,
		onPaste: le,
		description: y,
		errorMessage: b
	}, t, n);
	gi(n, t.defaultNumberValue, t.setNumberValue);
	let be = X(ee, P, _e, {
		role: null,
		"aria-roledescription": Zr() ? null : j.format("numberField"),
		"aria-valuemax": null,
		"aria-valuemin": null,
		"aria-valuenow": null,
		"aria-valuetext": null,
		autoCorrect: "off",
		spellCheck: "false"
	});
	e.validationBehavior === "native" && (be["aria-required"] = void 0);
	let B = (e) => {
		var t;
		J() !== n.current && (e.pointerType === "mouse" ? (t = n.current) == null || t.focus() : e.target.focus());
	}, xe = e["aria-label"] || (typeof e.label == "string" ? e.label : ""), Se;
	xe || (Se = e.label == null ? e["aria-labelledby"] : ge.id);
	let Ce = W(), we = W(), Te = X(te, {
		"aria-label": a || j.format("increase", { fieldLabel: xe }).trim(),
		id: Se && !a ? Ce : null,
		"aria-labelledby": Se && !a ? `${Ce} ${Se}` : null,
		"aria-controls": N,
		excludeFromTabOrder: !0,
		preventFocusOnPress: !0,
		allowFocusWhenDisabled: !0,
		isDisabled: !t.canIncrement,
		onPressStart: B
	}), Ee = X(ne, {
		"aria-label": i || j.format("decrease", { fieldLabel: xe }).trim(),
		id: Se && !i ? we : null,
		"aria-labelledby": Se && !i ? `${we} ${Se}` : null,
		"aria-controls": N,
		excludeFromTabOrder: !0,
		preventFocusOnPress: !0,
		allowFocusWhenDisabled: !0,
		isDisabled: !t.canDecrement,
		onPressStart: B
	});
	return {
		groupProps: {
			...ae,
			role: "group",
			"aria-disabled": o,
			"aria-invalid": pe ? "true" : void 0
		},
		labelProps: ge,
		inputProps: be,
		incrementButtonProps: Te,
		decrementButtonProps: Ee,
		errorMessageProps: ye,
		descriptionProps: ve,
		isInvalid: pe,
		validationErrors: me,
		validationDetails: he
	};
}
//#endregion
//#region src/hooks/useDebounce.ts
var $ = c();
function gc(e, t) {
	let n = (0, $.c)(4), [r, i] = (0, z.useState)(e), a, o;
	return n[0] !== t || n[1] !== e ? (a = () => {
		let n = setTimeout(() => i(e), t);
		return () => {
			clearTimeout(n);
		};
	}, o = [e, t], n[0] = t, n[1] = e, n[2] = a, n[3] = o) : (a = n[2], o = n[3]), (0, z.useEffect)(a, o), r;
}
function _c(e) {
	let t = (0, $.c)(18), { initialValue: n, onChange: r, delay: i, disabled: a } = e, [o, s] = (0, z.useState)(n), c = gc(o, i || 200), l = ge(r), u, d;
	t[0] === n ? (u = t[1], d = t[2]) : (u = () => {
		s(n);
	}, d = [n], t[0] = n, t[1] = u, t[2] = d), (0, z.useEffect)(u, d);
	let f;
	t[3] !== c || t[4] !== a || t[5] !== n || t[6] !== l ? (f = () => {
		a || c !== n && l(c);
	}, t[3] = c, t[4] = a, t[5] = n, t[6] = l, t[7] = f) : f = t[7];
	let p;
	if (t[8] !== c || t[9] !== a || t[10] !== l ? (p = [
		c,
		a,
		l
	], t[8] = c, t[9] = a, t[10] = l, t[11] = p) : p = t[11], (0, z.useEffect)(f, p), a) {
		let e;
		return t[12] !== o || t[13] !== r ? (e = {
			value: o,
			debouncedValue: o,
			onChange: r
		}, t[12] = o, t[13] = r, t[14] = e) : e = t[14], e;
	}
	let m;
	return t[15] !== c || t[16] !== o ? (m = {
		value: o,
		debouncedValue: c,
		onChange: s
	}, t[15] = c, t[16] = o, t[17] = m) : m = t[17], m;
}
function vc(e, t) {
	let n = (0, $.c)(3), r = ge(e), i;
	return n[0] !== t || n[1] !== r ? (i = he(r, t), n[0] = t, n[1] = r, n[2] = i) : i = n[2], i;
}
//#endregion
//#region ../node_modules/.pnpm/react-aria-components@1.16.0_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/react-aria-components/dist/utils.mjs
var yc = Symbol("default");
function bc({ values: e, children: t }) {
	for (let [n, r] of e) t = /*#__PURE__*/ z.createElement(n.Provider, { value: r }, t);
	return t;
}
function xc(e) {
	let { className: t, style: n, children: r, defaultClassName: i, defaultChildren: a, defaultStyle: o, values: s, render: c } = e;
	return (0, z.useMemo)(() => {
		let e, l, u;
		return e = typeof t == "function" ? t({
			...s,
			defaultClassName: i
		}) : t, l = typeof n == "function" ? n({
			...s,
			defaultStyle: o || {}
		}) : n, u = typeof r == "function" ? r({
			...s,
			defaultChildren: a
		}) : r ?? a, {
			className: e ?? i,
			style: l || o ? {
				...o,
				...l
			} : void 0,
			children: u ?? a,
			"data-rac": "",
			render: c ? (e) => c(e, s) : void 0
		};
	}, [
		t,
		n,
		r,
		i,
		a,
		o,
		s,
		c
	]);
}
function Sc(e, t) {
	return (n) => t(typeof e == "function" ? e(n) : e, n);
}
function Cc(e, t) {
	let n = (0, z.useContext)(e);
	if (t === null) return null;
	if (n && typeof n == "object" && "slots" in n && n.slots) {
		let e = t || yc;
		if (!n.slots[e]) {
			let e = new Intl.ListFormat().format(Object.keys(n.slots).map((e) => `"${e}"`)), r = t ? `Invalid slot "${t}".` : "A slot prop is required.";
			throw Error(`${r} Valid slot names are ${e}.`);
		}
		return n.slots[e];
	}
	return n;
}
function wc(e, t, n) {
	let { ref: r, ...i } = Cc(n, e.slot) || {}, a = ui((0, z.useMemo)(() => jr(t, r), [t, r])), o = X(i, e);
	return "style" in i && i.style && "style" in e && e.style && (o.style = typeof i.style == "function" || typeof e.style == "function" ? (t) => {
		let n = typeof i.style == "function" ? i.style(t) : i.style, r = {
			...t.defaultStyle,
			...n
		}, a = typeof e.style == "function" ? e.style({
			...t,
			defaultStyle: r
		}) : e.style;
		return {
			...r,
			...a
		};
	} : {
		...i.style,
		...e.style
	}), [o, a];
}
function Tc(e = !0) {
	let [t, n] = (0, z.useState)(e), r = (0, z.useRef)(!1), i = (0, z.useCallback)((e) => {
		r.current = !0, n(!!e);
	}, []);
	return U(() => {
		r.current || n(!1);
	}, []), [i, t];
}
function Ec(e) {
	let t = /^(data-.*)$/, n = {};
	for (let r in e) t.test(r) || (n[r] = e[r]);
	return n;
}
function Dc(e, t, n) {
	let { render: r, ...i } = t, a = (0, z.useRef)(null), o = (0, z.useMemo)(() => jr(n, a), [n, a]);
	U(() => {}, [e, r]);
	let s = {
		...i,
		ref: o
	};
	return r ? r(s, void 0) : /*#__PURE__*/ z.createElement(e, s);
}
var Oc = {}, kc = new Proxy({}, { get(e, t) {
	if (typeof t != "string") return;
	let n = Oc[t];
	return n || (n = /*#__PURE__*/ (0, z.forwardRef)(Dc.bind(null, t)), Oc[t] = n), n;
} });
//#endregion
//#region ../node_modules/.pnpm/@react-aria+collections@3.0.3_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/collections/dist/Hidden.mjs
typeof HTMLTemplateElement < "u" && (Object.defineProperty(HTMLTemplateElement.prototype, "firstChild", {
	configurable: !0,
	enumerable: !0,
	get: function() {
		return this.content.firstChild;
	}
}), Object.defineProperty(HTMLTemplateElement.prototype, "appendChild", {
	configurable: !0,
	enumerable: !0,
	value: function(e) {
		return this.content.appendChild(e);
	}
}), Object.defineProperty(HTMLTemplateElement.prototype, "removeChild", {
	configurable: !0,
	enumerable: !0,
	value: function(e) {
		return this.content.removeChild(e);
	}
}), Object.defineProperty(HTMLTemplateElement.prototype, "insertBefore", {
	configurable: !0,
	enumerable: !0,
	value: function(e, t) {
		return this.content.insertBefore(e, t);
	}
}));
var Ac = /*#__PURE__*/ (0, z.createContext)(!1);
function jc(e) {
	let t = (t, n) => (0, z.useContext)(Ac) ? null : e(t, n);
	return t.displayName = e.displayName || e.name, (0, z.forwardRef)(t);
}
function Mc() {
	return (0, z.useContext)(Ac);
}
//#endregion
//#region ../node_modules/.pnpm/react-aria-components@1.16.0_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/react-aria-components/dist/Label.mjs
var Nc = /*#__PURE__*/ (0, z.createContext)({}), Pc = /*#__PURE__*/ jc(function(e, t) {
	[e, t] = wc(e, t, Nc);
	let { elementType: n = "label", ...r } = e, i = kc[n];
	return /*#__PURE__*/ z.createElement(i, {
		className: "react-aria-Label",
		...r,
		ref: t
	});
}), Fc = /*#__PURE__*/ (0, z.createContext)(null), Ic = /*#__PURE__*/ (0, z.createContext)({}), Lc = /*#__PURE__*/ jc(function(e, t) {
	[e, t] = wc(e, t, Ic);
	let n = e, { isPending: r } = n, { buttonProps: i, isPressed: a } = yo(e, t);
	i = zc(i, r);
	let { focusProps: o, isFocused: s, isFocusVisible: c } = bo(e), { hoverProps: l, isHovered: u } = Ga({
		...e,
		isDisabled: e.isDisabled || r
	}), d = {
		isHovered: u,
		isPressed: (n.isPressed || a) && !r,
		isFocused: s,
		isFocusVisible: c,
		isDisabled: e.isDisabled || !1,
		isPending: r ?? !1
	}, f = xc({
		...e,
		values: d,
		defaultClassName: "react-aria-Button"
	}), p = W(i.id), m = W(), h = i["aria-labelledby"];
	r && (h ? h = `${h} ${m}` : i["aria-label"] && (h = `${p} ${m}`));
	let g = (0, z.useRef)(r);
	(0, z.useEffect)(() => {
		let e = { "aria-labelledby": h || p };
		(!g.current && s && r || g.current && s && !r) && Co(e, "assertive"), g.current = r;
	}, [
		r,
		s,
		h,
		p
	]);
	let _ = zr(e, { global: !0 });
	return delete _.onClick, /*#__PURE__*/ z.createElement(kc.button, {
		...X(_, f, i, o, l),
		type: i.type === "submit" && r ? "button" : i.type,
		id: p,
		ref: t,
		"aria-labelledby": h,
		slot: e.slot || void 0,
		"aria-disabled": r ? "true" : i["aria-disabled"],
		"data-disabled": e.isDisabled || void 0,
		"data-pressed": d.isPressed || void 0,
		"data-hovered": u || void 0,
		"data-focused": s || void 0,
		"data-pending": r || void 0,
		"data-focus-visible": c || void 0
	}, /*#__PURE__*/ z.createElement(Fc.Provider, { value: { id: m } }, f.children));
}), Rc = /Focus|Blur|Hover|Pointer(Enter|Leave|Over|Out)|Mouse(Enter|Leave|Over|Out)/;
function zc(e, t) {
	if (t) {
		for (let t in e) t.startsWith("on") && !Rc.test(t) && (e[t] = void 0);
		e.href = void 0, e.target = void 0;
	}
	return e;
}
//#endregion
//#region ../node_modules/.pnpm/react-aria-components@1.16.0_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/react-aria-components/dist/Text.mjs
var Bc = /*#__PURE__*/ (0, z.createContext)({}), Vc = /*#__PURE__*/ (0, z.forwardRef)(function(e, t) {
	[e, t] = wc(e, t, Bc);
	let { elementType: n = "span", ...r } = e, i = kc[n];
	return /*#__PURE__*/ z.createElement(i, {
		className: "react-aria-Text",
		...r,
		ref: t
	});
}), Hc = /*#__PURE__*/ (0, z.createContext)(null), Uc = /*#__PURE__*/ (0, z.forwardRef)(function(e, t) {
	return (0, z.useContext)(Hc)?.isInvalid ? /*#__PURE__*/ z.createElement(Wc, {
		...e,
		ref: t
	}) : null;
}), Wc = /*#__PURE__*/ (0, z.forwardRef)((e, t) => {
	let n = (0, z.useContext)(Hc), r = zr(e, { global: !0 }), i = xc({
		...e,
		defaultClassName: "react-aria-FieldError",
		defaultChildren: n.validationErrors.length === 0 ? void 0 : n.validationErrors.join(" "),
		values: n
	});
	return i.children == null ? null : /*#__PURE__*/ z.createElement(Vc, {
		slot: "errorMessage",
		...r,
		...i,
		ref: t
	});
}), Gc = /*#__PURE__*/ (0, z.createContext)(null), Kc = /*#__PURE__*/ (0, z.createContext)({}), qc = /*#__PURE__*/ (0, z.forwardRef)(function(e, t) {
	[e, t] = wc(e, t, Kc);
	let { isDisabled: n, isInvalid: r, isReadOnly: i, onHoverStart: a, onHoverChange: o, onHoverEnd: s, ...c } = e;
	n ??= !!e["aria-disabled"] && e["aria-disabled"] !== "false", r ??= !!e["aria-invalid"] && e["aria-invalid"] !== "false";
	let { hoverProps: l, isHovered: u } = Ga({
		onHoverStart: a,
		onHoverChange: o,
		onHoverEnd: s,
		isDisabled: n
	}), { isFocused: d, isFocusVisible: f, focusProps: p } = bo({ within: !0 }), m = xc({
		...e,
		values: {
			isHovered: u,
			isFocusWithin: d,
			isFocusVisible: f,
			isDisabled: n,
			isInvalid: r
		},
		defaultClassName: "react-aria-Group"
	});
	return /*#__PURE__*/ z.createElement(kc.div, {
		...X(c, p, l),
		...m,
		ref: t,
		role: e.role ?? "group",
		slot: e.slot ?? void 0,
		"data-focus-within": d || void 0,
		"data-hovered": u || void 0,
		"data-focus-visible": f || void 0,
		"data-disabled": n || void 0,
		"data-invalid": r || void 0,
		"data-readonly": i || void 0
	}, m.children);
}), Jc = /*#__PURE__*/ (0, z.createContext)({}), Yc = (e) => {
	let { onHoverStart: t, onHoverChange: n, onHoverEnd: r, ...i } = e;
	return i;
}, Xc = /*#__PURE__*/ jc(function(e, t) {
	[e, t] = wc(e, t, Jc);
	let { hoverProps: n, isHovered: r } = Ga({
		...e,
		isDisabled: e.disabled
	}), { isFocused: i, isFocusVisible: a, focusProps: o } = bo({
		isTextInput: !0,
		autoFocus: e.autoFocus
	}), s = !!e["aria-invalid"] && e["aria-invalid"] !== "false", c = xc({
		...e,
		values: {
			isHovered: r,
			isFocused: i,
			isFocusVisible: a,
			isDisabled: e.disabled || !1,
			isInvalid: s
		},
		defaultClassName: "react-aria-Input"
	});
	return /*#__PURE__*/ z.createElement(kc.input, {
		...X(Yc(e), o, n),
		...c,
		ref: t,
		"data-focused": i || void 0,
		"data-disabled": e.disabled || void 0,
		"data-hovered": r || void 0,
		"data-focus-visible": a || void 0,
		"data-invalid": s || void 0
	});
}), Zc = /*#__PURE__*/ (0, z.createContext)(null), Qc = /*#__PURE__*/ (0, z.createContext)(null), $c = /*#__PURE__*/ (0, z.forwardRef)(function(e, t) {
	[e, t] = wc(e, t, Zc);
	let { validationBehavior: n } = Cc(Gc) || {}, r = e.validationBehavior ?? n ?? "native", { locale: i } = de(), a = Wo({
		...e,
		locale: i,
		validationBehavior: r
	}), o = (0, z.useRef)(null), [s, c] = Tc(!e["aria-label"] && !e["aria-labelledby"]), { labelProps: l, groupProps: u, inputProps: d, incrementButtonProps: f, decrementButtonProps: p, descriptionProps: m, errorMessageProps: h, ...g } = hc({
		...Ec(e),
		label: c,
		validationBehavior: r
	}, a, o), _ = xc({
		...e,
		values: {
			state: a,
			isDisabled: e.isDisabled || !1,
			isInvalid: g.isInvalid || !1,
			isRequired: e.isRequired || !1
		},
		defaultClassName: "react-aria-NumberField"
	}), v = zr(e, { global: !0 });
	return delete v.id, /*#__PURE__*/ z.createElement(bc, { values: [
		[Qc, a],
		[Kc, u],
		[Jc, {
			...d,
			ref: o
		}],
		[Nc, {
			...l,
			ref: s
		}],
		[Ic, { slots: {
			increment: f,
			decrement: p
		} }],
		[Bc, { slots: {
			description: m,
			errorMessage: h
		} }],
		[Hc, g]
	] }, /*#__PURE__*/ z.createElement(kc.div, {
		...v,
		..._,
		ref: t,
		slot: e.slot || void 0,
		"data-disabled": e.isDisabled || void 0,
		"data-required": e.isRequired || void 0,
		"data-invalid": g.isInvalid || void 0
	}), e.name && /*#__PURE__*/ z.createElement("input", {
		type: "hidden",
		name: e.name,
		form: e.form,
		value: isNaN(a.numberValue) ? "" : a.numberValue,
		disabled: e.isDisabled || void 0
	}));
}), el = _e((e) => {
	for (let t of [
		100,
		20,
		2,
		0
	]) try {
		return new Intl.NumberFormat(e, {
			minimumFractionDigits: 0,
			maximumFractionDigits: t
		}).format(1), t;
	} catch (e) {
		n.error(e);
	}
	return 0;
});
function tl(e) {
	if (!Number.isFinite(e) || e === 0) return 0;
	let t = e.toFixed(12).replace(/\.?0+$/, ""), n = t.indexOf(".");
	return n === -1 ? 0 : t.length - n - 1;
}
function nl(e, t) {
	let n = tl(t);
	for (let t of e) n = Math.max(n, tl(t));
	return n;
}
function rl(e, t) {
	return Number(e.toFixed(t));
}
function il(e, t) {
	return e == null ? "" : Array.isArray(e) ? String(e) : typeof e == "string" ? e : typeof e == "boolean" ? String(e) : typeof e == "number" || typeof e == "bigint" ? e.toLocaleString(t, {
		minimumFractionDigits: 0,
		maximumFractionDigits: 2
	}) : String(e);
}
function al(e) {
	return e === 0 ? "0" : Number.isNaN(e) ? "NaN" : Number.isFinite(e) ? null : e > 0 ? "Infinity" : "-Infinity";
}
function ol(e, t) {
	let n = al(e);
	if (n !== null) return n;
	let r = Math.abs(e);
	if (r < .01 || r >= 1e6) return new Intl.NumberFormat(t.locale, {
		minimumFractionDigits: 1,
		maximumFractionDigits: 1,
		notation: "scientific"
	}).format(e).toLowerCase();
	let { shouldRound: i, locale: a } = t;
	return i ? new Intl.NumberFormat(a, {
		minimumFractionDigits: 0,
		maximumFractionDigits: 2
	}).format(e) : e.toLocaleString(a, {
		minimumFractionDigits: 0,
		maximumFractionDigits: el(a)
	});
}
var sl = {
	24: "Y",
	21: "Z",
	18: "E",
	15: "P",
	12: "T",
	9: "G",
	6: "M",
	3: "k",
	0: "",
	"-3": "m",
	"-6": "µ",
	"-9": "n",
	"-12": "p",
	"-15": "f",
	"-18": "a",
	"-21": "z",
	"-24": "y"
};
function cl(e, t) {
	let n = al(e);
	if (n !== null) return n;
	let [r, i] = new Intl.NumberFormat(t, {
		notation: "engineering",
		maximumSignificantDigits: 3
	}).format(e).split("E");
	return i in sl ? r + sl[i] : `${r}E${i}`;
}
//#endregion
//#region src/components/ui/number-field.tsx
var ll = z.forwardRef((e, t) => {
	let n = (0, $.c)(53), i, a, o, s, c;
	n[0] === e ? (i = n[1], a = n[2], o = n[3], s = n[4], c = n[5]) : ({placeholder: o, variant: c, onInputText: a, formatOptions: i, ...s} = e, n[0] = e, n[1] = i, n[2] = a, n[3] = o, n[4] = s, n[5] = c);
	let l = c === void 0 ? "default" : c, { locale: u } = de(), d;
	n[6] === u ? d = n[7] : (d = el(u), n[6] = u, n[7] = d);
	let f;
	n[8] !== i || n[9] !== d ? (f = {
		minimumFractionDigits: 0,
		maximumFractionDigits: d,
		...i
	}, n[8] = i, n[9] = d, n[10] = f) : f = n[10];
	let p = l === "default" ? "h-6 w-full mb-1" : "h-4 w-full mb-0.5", m = l === "xs" && "text-xs", h;
	n[11] !== s.className || n[12] !== p || n[13] !== m ? (h = r("shadow-xs-solid hover:shadow-sm-solid hover:focus-within:shadow-md-solid", "flex overflow-hidden rounded-sm border border-input bg-background text-sm font-code ring-offset-background", "disabled:cursor-not-allowed disabled:opacity-50 disabled:shadow-xs-solid", "focus-within:shadow-md-solid focus-within:outline-hidden focus-within:ring-1 focus-within:ring-ring focus-within:border-primary", p, m, s.className), n[11] = s.className, n[12] = p, n[13] = m, n[14] = h) : h = n[14];
	let g = s.isDisabled, v;
	n[15] === a ? v = n[16] : (v = a ? (e) => a(e.currentTarget.value) : void 0, n[15] = a, n[16] = v);
	let y = l === "default" ? "px-1.5" : "px-1", b;
	n[17] === y ? b = n[18] : (b = r("flex-1", "w-full", "placeholder:text-muted-foreground", "outline-hidden", "disabled:cursor-not-allowed disabled:opacity-50", y), n[17] = y, n[18] = b);
	let x;
	n[19] !== o || n[20] !== s.isDisabled || n[21] !== t || n[22] !== b || n[23] !== v ? (x = /* @__PURE__ */ (0, B.jsx)(Xc, {
		ref: t,
		disabled: g,
		placeholder: o,
		onKeyDown: dl,
		onInput: v,
		className: b
	}), n[19] = o, n[20] = s.isDisabled, n[21] = t, n[22] = b, n[23] = v, n[24] = x) : x = n[24];
	let S = s.isDisabled, w = l === "xs" && "w-2 h-2", T;
	n[25] === w ? T = n[26] : (T = r("w-3 h-3 -mb-px", w), n[25] = w, n[26] = T);
	let E;
	n[27] === T ? E = n[28] : (E = /* @__PURE__ */ (0, B.jsx)(C, {
		"aria-hidden": !0,
		className: T
	}), n[27] = T, n[28] = E);
	let D;
	n[29] !== s.isDisabled || n[30] !== E || n[31] !== l ? (D = /* @__PURE__ */ (0, B.jsx)(ul, {
		slot: "increment",
		isDisabled: S,
		variant: l,
		excludeFromTabOrder: !0,
		children: E
	}), n[29] = s.isDisabled, n[30] = E, n[31] = l, n[32] = D) : D = n[32];
	let O;
	n[33] === Symbol.for("react.memo_cache_sentinel") ? (O = /* @__PURE__ */ (0, B.jsx)("div", { className: "h-px shrink-0 divider bg-border z-10" }), n[33] = O) : O = n[33];
	let k = s.isDisabled, A = l === "xs" && "w-2 h-2", j;
	n[34] === A ? j = n[35] : (j = r("w-3 h-3 -mt-px", A), n[34] = A, n[35] = j);
	let M;
	n[36] === j ? M = n[37] : (M = /* @__PURE__ */ (0, B.jsx)(_, {
		"aria-hidden": !0,
		className: j
	}), n[36] = j, n[37] = M);
	let N;
	n[38] !== s.isDisabled || n[39] !== M || n[40] !== l ? (N = /* @__PURE__ */ (0, B.jsx)(ul, {
		slot: "decrement",
		isDisabled: k,
		variant: l,
		excludeFromTabOrder: !0,
		children: M
	}), n[38] = s.isDisabled, n[39] = M, n[40] = l, n[41] = N) : N = n[41];
	let P;
	n[42] !== D || n[43] !== N ? (P = /* @__PURE__ */ (0, B.jsxs)("div", {
		className: "flex flex-col border-s-2",
		children: [
			D,
			O,
			N
		]
	}), n[42] = D, n[43] = N, n[44] = P) : P = n[44];
	let F;
	n[45] !== x || n[46] !== P || n[47] !== h ? (F = /* @__PURE__ */ (0, B.jsxs)("div", {
		className: h,
		children: [x, P]
	}), n[45] = x, n[46] = P, n[47] = h, n[48] = F) : F = n[48];
	let I;
	return n[49] !== s || n[50] !== F || n[51] !== f ? (I = /* @__PURE__ */ (0, B.jsx)($c, {
		...s,
		formatOptions: f,
		children: F
	}), n[49] = s, n[50] = F, n[51] = f, n[52] = I) : I = n[52], I;
});
ll.displayName = "NumberField";
var ul = (e) => {
	let t = (0, $.c)(6), n = !e.isDisabled && "hover:text-primary hover:bg-muted", i = e.variant === "default" ? "px-0.5" : "px-0.25", a;
	t[0] !== n || t[1] !== i ? (a = r("cursor-default text-muted-foreground pressed:bg-muted-foreground group-disabled:text-disabled-foreground outline-hidden focus-visible:text-primary", "disabled:cursor-not-allowed disabled:opacity-50", n, i), t[0] = n, t[1] = i, t[2] = a) : a = t[2];
	let o;
	return t[3] !== e || t[4] !== a ? (o = /* @__PURE__ */ (0, B.jsx)(Lc, {
		...e,
		className: a
	}), t[3] = e, t[4] = a, t[5] = o) : o = t[5], o;
};
function dl(e) {
	(e.key === "ArrowUp" || e.key === "ArrowDown") && e.stopPropagation();
}
//#endregion
//#region src/components/ui/input.tsx
var fl = /* @__PURE__ */ (0, B.jsx)(be, { className: "mr-2 h-4 w-4 shrink-0 opacity-50" }), pl = z.forwardRef((e, t) => {
	let n = (0, $.c)(29), a, o, s, c;
	n[0] === e ? (a = n[1], o = n[2], s = n[3], c = n[4]) : ({className: a, type: c, endAdornment: o, ...s} = e, n[0] = e, n[1] = a, n[2] = o, n[3] = s, n[4] = c);
	let l = s.icon;
	if (c === "hidden") {
		let e;
		return n[5] !== s || n[6] !== t ? (e = /* @__PURE__ */ (0, B.jsx)("input", {
			type: "hidden",
			ref: t,
			...s
		}), n[5] = s, n[6] = t, n[7] = e) : e = n[7], e;
	}
	let u;
	n[8] === s.rootClassName ? u = n[9] : (u = r("relative", s.rootClassName), n[8] = s.rootClassName, n[9] = u);
	let d;
	n[10] === l ? d = n[11] : (d = l && /* @__PURE__ */ (0, B.jsx)("div", {
		className: "absolute inset-y-0 left-0 flex items-center pl-[6px] pointer-events-none text-muted-foreground",
		children: l
	}), n[10] = l, n[11] = d);
	let f = l && "pl-7", p = o && "pr-10", m;
	n[12] !== a || n[13] !== f || n[14] !== p ? (m = r("shadow-xs-solid hover:shadow-sm-solid disabled:shadow-xs-solid focus-visible:shadow-md-solid", "flex h-6 w-full mb-1 rounded-sm border border-input bg-background px-1.5 py-1 text-sm font-code ring-offset-background file:border-0 file:bg-transparent file:text-sm file:font-medium placeholder:text-muted-foreground focus-visible:outline-hidden focus-visible:ring-1 focus-visible:ring-ring focus-visible:border-primary disabled:cursor-not-allowed disabled:opacity-50", f, p, a), n[12] = a, n[13] = f, n[14] = p, n[15] = m) : m = n[15];
	let h;
	n[16] === Symbol.for("react.memo_cache_sentinel") ? (h = i.stopPropagation(), n[16] = h) : h = n[16];
	let g;
	n[17] !== s || n[18] !== t || n[19] !== m || n[20] !== c ? (g = /* @__PURE__ */ (0, B.jsx)("input", {
		type: c,
		className: m,
		ref: t,
		onClick: h,
		...s
	}), n[17] = s, n[18] = t, n[19] = m, n[20] = c, n[21] = g) : g = n[21];
	let _;
	n[22] === o ? _ = n[23] : (_ = o && /* @__PURE__ */ (0, B.jsx)("div", {
		className: "absolute inset-y-0 right-0 flex items-center pr-[6px] text-muted-foreground h-6",
		children: o
	}), n[22] = o, n[23] = _);
	let v;
	return n[24] !== u || n[25] !== d || n[26] !== g || n[27] !== _ ? (v = /* @__PURE__ */ (0, B.jsxs)("div", {
		className: u,
		children: [
			d,
			g,
			_
		]
	}), n[24] = u, n[25] = d, n[26] = g, n[27] = _, n[28] = v) : v = n[28], v;
});
pl.displayName = "Input";
var ml = z.forwardRef((e, t) => {
	let n = (0, $.c)(16), r, i, a;
	n[0] === e ? (r = n[1], i = n[2], a = n[3]) : ({className: r, onValueChange: i, ...a} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a);
	let o;
	n[4] !== i || n[5] !== a.delay || n[6] !== a.value ? (o = {
		initialValue: a.value,
		delay: a.delay,
		onChange: i
	}, n[4] = i, n[5] = a.delay, n[6] = a.value, n[7] = o) : o = n[7];
	let { value: s, onChange: c } = _c(o), l;
	n[8] === c ? l = n[9] : (l = (e) => c(e.target.value), n[8] = c, n[9] = l);
	let u;
	return n[10] !== r || n[11] !== a || n[12] !== t || n[13] !== l || n[14] !== s ? (u = /* @__PURE__ */ (0, B.jsx)(pl, {
		ref: t,
		className: r,
		...a,
		onChange: l,
		value: s
	}), n[10] = r, n[11] = a, n[12] = t, n[13] = l, n[14] = s, n[15] = u) : u = n[15], u;
});
ml.displayName = "DebouncedInput";
var hl = z.forwardRef((e, t) => {
	let n = (0, $.c)(13), r, i, a;
	n[0] === e ? (r = n[1], i = n[2], a = n[3]) : ({className: r, onValueChange: i, ...a} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a);
	let o;
	n[4] !== i || n[5] !== a.value ? (o = {
		initialValue: a.value,
		delay: 200,
		onChange: i
	}, n[4] = i, n[5] = a.value, n[6] = o) : o = n[6];
	let { value: s, onChange: c } = _c(o), l;
	return n[7] !== r || n[8] !== c || n[9] !== a || n[10] !== t || n[11] !== s ? (l = /* @__PURE__ */ (0, B.jsx)(ll, {
		ref: t,
		className: r,
		...a,
		onChange: c,
		value: s
	}), n[7] = r, n[8] = c, n[9] = a, n[10] = t, n[11] = s, n[12] = l) : l = n[12], l;
});
hl.displayName = "DebouncedNumberInput";
var gl = z.forwardRef((e, t) => {
	let n = (0, $.c)(24), i, a, o, s, c;
	n[0] === e ? (i = n[1], a = n[2], o = n[3], s = n[4], c = n[5]) : ({className: i, rootClassName: o, icon: s, clearable: c, ...a} = e, n[0] = e, n[1] = i, n[2] = a, n[3] = o, n[4] = s, n[5] = c);
	let l = s === void 0 ? fl : s, u = c === void 0 || c, d = z.useId(), f = a.id || d, p;
	n[6] === o ? p = n[7] : (p = r("flex items-center border-b px-3", o), n[6] = o, n[7] = p);
	let m;
	n[8] === i ? m = n[9] : (m = r("placeholder:text-foreground-muted flex h-7 m-1 w-full rounded-md bg-transparent py-3 text-sm outline-hidden disabled:cursor-not-allowed disabled:opacity-50", i), n[8] = i, n[9] = m);
	let h;
	n[10] !== f || n[11] !== a || n[12] !== t || n[13] !== m ? (h = /* @__PURE__ */ (0, B.jsx)("input", {
		id: f,
		ref: t,
		className: m,
		...a
	}), n[10] = f, n[11] = a, n[12] = t, n[13] = m, n[14] = h) : h = n[14];
	let _;
	n[15] !== u || n[16] !== f || n[17] !== a ? (_ = u && a.value && /* @__PURE__ */ (0, B.jsx)("span", {
		onPointerDown: (e) => {
			e.preventDefault(), e.stopPropagation();
			let t = document.getElementById(f);
			t && t instanceof HTMLInputElement && (t.focus(), t.value = "", a.onChange?.({
				...e,
				target: t,
				currentTarget: t,
				type: "change"
			}));
		},
		children: /* @__PURE__ */ (0, B.jsx)(g, { className: "h-4 w-4 opacity-50 hover:opacity-90 cursor-pointer" })
	}), n[15] = u, n[16] = f, n[17] = a, n[18] = _) : _ = n[18];
	let v;
	return n[19] !== l || n[20] !== p || n[21] !== h || n[22] !== _ ? (v = /* @__PURE__ */ (0, B.jsxs)("div", {
		className: p,
		children: [
			l,
			h,
			_
		]
	}), n[19] = l, n[20] = p, n[21] = h, n[22] = _, n[23] = v) : v = n[23], v;
});
gl.displayName = "SearchInput";
var _l = z.forwardRef((e, t) => {
	let n = (0, $.c)(23), r, i, a;
	n[0] === e ? (r = n[1], i = n[2], a = n[3]) : ({className: r, onValueChange: i, ...a} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a);
	let [o, s] = z.useState(a.value), c;
	n[4] !== o || n[5] !== i || n[6] !== a.value ? (c = {
		prop: a.value,
		defaultProp: o,
		onChange: i
	}, n[4] = o, n[5] = i, n[6] = a.value, n[7] = c) : c = n[7];
	let [l, u] = le(c), d, f;
	n[8] === l ? (d = n[9], f = n[10]) : (d = () => {
		s(l || "");
	}, f = [l], n[8] = l, n[9] = d, n[10] = f), z.useEffect(d, f);
	let p;
	n[11] === Symbol.for("react.memo_cache_sentinel") ? (p = (e) => s(e.target.value), n[11] = p) : p = n[11];
	let m, h;
	n[12] !== o || n[13] !== u ? (m = () => u(o || ""), h = (e) => {
		e.key !== "Enter" || e.shiftKey || u(o || "");
	}, n[12] = o, n[13] = u, n[14] = m, n[15] = h) : (m = n[14], h = n[15]);
	let g;
	return n[16] !== r || n[17] !== o || n[18] !== a || n[19] !== t || n[20] !== m || n[21] !== h ? (g = /* @__PURE__ */ (0, B.jsx)(pl, {
		ref: t,
		className: r,
		...a,
		value: o,
		onChange: p,
		onBlur: m,
		onKeyDown: h
	}), n[16] = r, n[17] = o, n[18] = a, n[19] = t, n[20] = m, n[21] = h, n[22] = g) : g = n[22], g;
});
_l.displayName = "OnBlurredInput";
//#endregion
//#region src/components/ui/dropdown-menu.tsx
var vl = ar, yl = or, bl = lr, xl = ee(sr), Sl = L(cr), Cl = L(vr), wl = gr, Tl = z.forwardRef((e, t) => {
	let n = (0, $.c)(17), r, i, a, o, s;
	n[0] === e ? (r = n[1], i = n[2], a = n[3], o = n[4], s = n[5]) : ({className: i, inset: a, showChevron: s, children: r, ...o} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a, n[4] = o, n[5] = s);
	let c = s === void 0 || s, l;
	n[6] !== i || n[7] !== a ? (l = O({
		className: i,
		inset: a
	}), n[6] = i, n[7] = a, n[8] = l) : l = n[8];
	let u;
	n[9] === c ? u = n[10] : (u = c && /* @__PURE__ */ (0, B.jsx)(ve, { className: "ml-auto h-4 w-4" }), n[9] = c, n[10] = u);
	let d;
	return n[11] !== r || n[12] !== o || n[13] !== t || n[14] !== l || n[15] !== u ? (d = /* @__PURE__ */ (0, B.jsxs)(_r, {
		ref: t,
		className: l,
		...o,
		children: [r, u]
	}), n[11] = r, n[12] = o, n[13] = t, n[14] = l, n[15] = u, n[16] = d) : d = n[16], d;
});
Tl.displayName = _r.displayName;
var El = z.forwardRef((e, t) => {
	let n = (0, $.c)(9), i, a;
	n[0] === e ? (i = n[1], a = n[2]) : ({className: i, ...a} = e, n[0] = e, n[1] = i, n[2] = a);
	let o;
	n[3] === i ? o = n[4] : (o = r(E({ subcontent: !0 }), "animate-in data-[side=bottom]:slide-in-from-top-1 data-[side=left]:slide-in-from-right-1 data-[side=right]:slide-in-from-left-1 data-[side=top]:slide-in-from-bottom-1", i), n[3] = i, n[4] = o);
	let s;
	return n[5] !== a || n[6] !== t || n[7] !== o ? (s = /* @__PURE__ */ (0, B.jsx)(Cl, {
		ref: t,
		className: o,
		...a
	}), n[5] = a, n[6] = t, n[7] = o, n[8] = s) : s = n[8], s;
});
El.displayName = vr.displayName;
var Dl = z.forwardRef((e, t) => {
	let n = (0, $.c)(17), i, a, o, s;
	n[0] === e ? (i = n[1], a = n[2], o = n[3], s = n[4]) : ({className: i, scrollable: o, sideOffset: s, ...a} = e, n[0] = e, n[1] = i, n[2] = a, n[3] = o, n[4] = s);
	let c = o === void 0 || o, l = s === void 0 ? 4 : s, u;
	n[5] !== i || n[6] !== c ? (u = r(E(), "animate-in data-[side=bottom]:slide-in-from-top-2 data-[side=left]:slide-in-from-right-2 data-[side=right]:slide-in-from-left-2 data-[side=top]:slide-in-from-bottom-2 print:hidden", c && "overflow-auto", i), n[5] = i, n[6] = c, n[7] = u) : u = n[7];
	let d = c ? `calc(var(--radix-dropdown-menu-content-available-height) - ${P}px)` : void 0, f;
	n[8] !== a.style || n[9] !== d ? (f = {
		...a.style,
		maxHeight: d
	}, n[8] = a.style, n[9] = d, n[10] = f) : f = n[10];
	let p;
	return n[11] !== a || n[12] !== t || n[13] !== l || n[14] !== u || n[15] !== f ? (p = /* @__PURE__ */ (0, B.jsx)(xl, { children: /* @__PURE__ */ (0, B.jsx)(F, { children: /* @__PURE__ */ (0, B.jsx)(Sl, {
		ref: t,
		sideOffset: l,
		className: u,
		style: f,
		...a
	}) }) }), n[11] = a, n[12] = t, n[13] = l, n[14] = u, n[15] = f, n[16] = p) : p = n[16], p;
});
Dl.displayName = cr.displayName;
var Ol = z.forwardRef((e, t) => {
	let n = (0, $.c)(13), r, i, a, o;
	n[0] === e ? (r = n[1], i = n[2], a = n[3], o = n[4]) : ({className: r, inset: i, variant: o, ...a} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a, n[4] = o);
	let s;
	n[5] !== r || n[6] !== i || n[7] !== o ? (s = x({
		className: r,
		inset: i,
		variant: o
	}), n[5] = r, n[6] = i, n[7] = o, n[8] = s) : s = n[8];
	let c;
	return n[9] !== a || n[10] !== t || n[11] !== s ? (c = /* @__PURE__ */ (0, B.jsx)(dr, {
		ref: t,
		className: s,
		...a
	}), n[9] = a, n[10] = t, n[11] = s, n[12] = c) : c = n[12], c;
});
Ol.displayName = dr.displayName;
var kl = z.forwardRef((e, t) => {
	let n = (0, $.c)(15), r, i, a, o;
	n[0] === e ? (r = n[1], i = n[2], a = n[3], o = n[4]) : ({className: a, children: i, checked: r, ...o} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a, n[4] = o);
	let s;
	n[5] === a ? s = n[6] : (s = S({ className: a }), n[5] = a, n[6] = s);
	let c;
	n[7] === Symbol.for("react.memo_cache_sentinel") ? (c = T(), n[7] = c) : c = n[7];
	let l;
	n[8] === Symbol.for("react.memo_cache_sentinel") ? (l = /* @__PURE__ */ (0, B.jsx)("span", {
		className: c,
		children: /* @__PURE__ */ (0, B.jsx)(mr, { children: /* @__PURE__ */ (0, B.jsx)(h, { className: "h-4 w-4" }) })
	}), n[8] = l) : l = n[8];
	let u;
	return n[9] !== r || n[10] !== i || n[11] !== o || n[12] !== t || n[13] !== s ? (u = /* @__PURE__ */ (0, B.jsxs)(fr, {
		ref: t,
		className: s,
		checked: r,
		...o,
		children: [l, i]
	}), n[9] = r, n[10] = i, n[11] = o, n[12] = t, n[13] = s, n[14] = u) : u = n[14], u;
});
kl.displayName = fr.displayName;
var Al = z.forwardRef((e, t) => {
	let n = (0, $.c)(13), r, i, a;
	n[0] === e ? (r = n[1], i = n[2], a = n[3]) : ({className: i, children: r, ...a} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a);
	let o;
	n[4] === i ? o = n[5] : (o = S({ className: i }), n[4] = i, n[5] = o);
	let s;
	n[6] === Symbol.for("react.memo_cache_sentinel") ? (s = T(), n[6] = s) : s = n[6];
	let c;
	n[7] === Symbol.for("react.memo_cache_sentinel") ? (c = /* @__PURE__ */ (0, B.jsx)("span", {
		className: s,
		children: /* @__PURE__ */ (0, B.jsx)(mr, { children: /* @__PURE__ */ (0, B.jsx)(ye, { className: "h-2 w-2 fill-current" }) })
	}), n[7] = c) : c = n[7];
	let l;
	return n[8] !== r || n[9] !== a || n[10] !== t || n[11] !== o ? (l = /* @__PURE__ */ (0, B.jsxs)(pr, {
		ref: t,
		className: o,
		...a,
		children: [c, r]
	}), n[8] = r, n[9] = a, n[10] = t, n[11] = o, n[12] = l) : l = n[12], l;
});
Al.displayName = pr.displayName;
var jl = z.forwardRef((e, t) => {
	let n = (0, $.c)(11), r, i, a;
	n[0] === e ? (r = n[1], i = n[2], a = n[3]) : ({className: r, inset: i, ...a} = e, n[0] = e, n[1] = r, n[2] = i, n[3] = a);
	let o;
	n[4] !== r || n[5] !== i ? (o = y({
		className: r,
		inset: i
	}), n[4] = r, n[5] = i, n[6] = o) : o = n[6];
	let s;
	return n[7] !== a || n[8] !== t || n[9] !== o ? (s = /* @__PURE__ */ (0, B.jsx)(ur, {
		ref: t,
		className: o,
		...a
	}), n[7] = a, n[8] = t, n[9] = o, n[10] = s) : s = n[10], s;
});
jl.displayName = ur.displayName;
var Ml = z.forwardRef((e, t) => {
	let n = (0, $.c)(9), r, i;
	n[0] === e ? (r = n[1], i = n[2]) : ({className: r, ...i} = e, n[0] = e, n[1] = r, n[2] = i);
	let a;
	n[3] === r ? a = n[4] : (a = D({ className: r }), n[3] = r, n[4] = a);
	let o;
	return n[5] !== i || n[6] !== t || n[7] !== a ? (o = /* @__PURE__ */ (0, B.jsx)(hr, {
		ref: t,
		className: a,
		...i
	}), n[5] = i, n[6] = t, n[7] = a, n[8] = o) : o = n[8], o;
});
Ml.displayName = hr.displayName;
var Nl = b;
//#endregion
export { Ao as $, un as $t, Hc as A, Zr as At, xc as B, K as Bt, rl as C, Z as Ct, Kc as D, Qr as Dt, qc as E, $r as Et, Nc as F, Ar as Ft, Ec as G, ln as Gt, Sc as H, wr as Ht, Pc as I, J as It, vc as J, dn as Jt, Cc as K, bn as Kt, Mc as L, Y as Lt, Bc as M, zr as Mt, Ic as N, X as Nt, Gc as O, Jr as Ot, Lc as P, q as Pt, Lo as Q, pn as Qt, bc as R, kr as Rt, ol as S, pi as St, Xc as T, li as Tt, yc as U, W as Ut, Tc as V, Tr as Vt, kc as W, U as Wt, Uo as X, mn as Xt, Ms as Y, fn as Yt, Ro as Z, vn as Zt, ll as _, ki as _t, jl as a, Cn as an, yo as at, cl as b, Ti as bt, Nl as c, Ve as cn, ao as ct, Tl as d, be as dn, Ga as dt, gn as en, Eo as et, yl as f, ye as fn, za as ft, _l as g, Vi as gt, pl as h, na as ht, Ol as i, xn as in, bo as it, Vc as j, Br as jt, Uc as k, ei as kt, wl as l, Be as ln, to as lt, hl as m, Da as mt, Dl as n, cn as nn, jo as nt, xl as o, Sn as on, co as ot, ml as p, ve as pn, Ma as pt, _c as q, hn as qt, bl as r, yn as rn, Co as rt, Ml as s, $e as sn, io as st, vl as t, _n as tn, Oo as tt, El as u, Oe as un, Xa as ut, nl as v, Oi as vt, Jc as w, ui as wt, il as x, gi as xt, el as y, wi as yt, wc as z, G as zt };
