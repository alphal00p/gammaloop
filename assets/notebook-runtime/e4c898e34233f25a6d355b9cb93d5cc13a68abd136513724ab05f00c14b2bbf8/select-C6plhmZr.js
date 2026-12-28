import { a as e } from "./rolldown-runtime-Cb76FRpK.js";
import { g as t, h as n, m as r, p as i, r as a, u as o } from "./button-DdXAm8iz.js";
import { t as s } from "./react-ofJbxM4x.js";
import { t as c } from "./compiler-runtime-Cj8ZWiNS.js";
import { c as l, d as u, g as d, l as f, m as p, s as m, u as h } from "./tooltip-qB8NlSqV.js";
import { t as g } from "./check-B7cIK6gb.js";
import { t as _ } from "./react-dom-BUgJ-ab_.js";
import { t as v } from "./jsx-runtime-DgDPJV9S.js";
import { Ct as y, Q as b, St as x, Tt as S, X as C, Y as w, ft as T, gt as E, lt as ee, mt as D, pt as O, ut as k, vt as A, wt as j, xt as te, yt as M } from "./use-restore-focus-D5D9xEjZ.js";
import { t as N } from "./invariant-DLmrl-hA.js";
var P = d("chevron-down", [["path", {
	d: "m6 9 6 6 6-6",
	key: "qrunsl"
}]]), ne = d("chevron-up", [["path", {
	d: "m18 15-6-6-6 6",
	key: "153udz"
}]]), F = d("x", [["path", {
	d: "M18 6 6 18",
	key: "1bl5f8"
}], ["path", {
	d: "m6 6 12 12",
	key: "d8bk6v"
}]]), I = /* @__PURE__ */ e(_(), 1), L = /* @__PURE__ */ e(s(), 1), R = v();
function z(e) {
	let t = e + "CollectionProvider", [n, r] = j(t), [a, s] = n(t, {
		collectionRef: { current: null },
		itemMap: /* @__PURE__ */ new Map()
	}), c = (e) => {
		let { scope: t, children: n } = e, r = L.useRef(null), i = L.useRef(/* @__PURE__ */ new Map()).current;
		return /* @__PURE__ */ (0, R.jsx)(a, {
			scope: t,
			itemMap: i,
			collectionRef: r,
			children: n
		});
	};
	c.displayName = t;
	let l = e + "CollectionSlot", u = o(l), d = L.forwardRef((e, t) => {
		let { scope: n, children: r } = e, a = s(l, n), o = i(t, a.collectionRef);
		return /* @__PURE__ */ (0, R.jsx)(u, {
			ref: o,
			children: r
		});
	});
	d.displayName = l;
	let f = e + "CollectionItemSlot", p = "data-radix-collection-item", m = o(f), h = L.forwardRef((e, t) => {
		let { scope: n, children: r, ...a } = e, o = L.useRef(null), c = i(t, o), l = s(f, n);
		return L.useEffect(() => (l.itemMap.set(o, {
			ref: o,
			...a
		}), () => void l.itemMap.delete(o))), /* @__PURE__ */ (0, R.jsx)(m, {
			[p]: "",
			ref: c,
			children: r
		});
	});
	h.displayName = f;
	function g(t) {
		let n = s(e + "CollectionConsumer", t);
		return L.useCallback(() => {
			let e = n.collectionRef.current;
			if (!e) return [];
			let t = Array.from(e.querySelectorAll(`[${p}]`));
			return Array.from(n.itemMap.values()).sort((e, n) => t.indexOf(e.ref.current) - t.indexOf(n.ref.current));
		}, [n.collectionRef, n.itemMap]);
	}
	return [
		{
			Provider: c,
			Slot: d,
			ItemSlot: h
		},
		g,
		r
	];
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-direction@1.1.1_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-direction/dist/index.mjs
var B = L.createContext(void 0);
function V(e) {
	let t = L.useContext(B);
	return e || t || "ltr";
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-use-previous@1.1.1_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-use-previous/dist/index.mjs
function re(e) {
	let t = L.useRef({
		value: e,
		previous: e
	});
	return L.useMemo(() => (t.current.value !== e && (t.current.previous = t.current.value, t.current.value = e), t.current.previous), [e]);
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+number@1.1.1/node_modules/@radix-ui/number/dist/index.mjs
function H(e, [t, n]) {
	return Math.min(n, Math.max(t, e));
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-select@2.2.6_@types+react-dom@19.2.5_@types+react@19.2.18__@types+react_222b751141b68a72c9a1f832b1f1e3a6/node_modules/@radix-ui/react-select/dist/index.mjs
var ie = [
	" ",
	"Enter",
	"ArrowUp",
	"ArrowDown"
], ae = [" ", "Enter"], U = "Select", [W, G, oe] = z(U), [K, se] = j(U, [oe, u]), q = u(), [ce, J] = K(U), [le, ue] = K(U), de = (e) => {
	let { __scopeSelect: t, children: n, open: r, defaultOpen: i, onOpenChange: a, value: o, defaultValue: s, onValueChange: c, dir: l, name: u, autoComplete: d, disabled: f, required: p, form: m } = e, g = q(t), [_, v] = L.useState(null), [y, b] = L.useState(null), [x, S] = L.useState(!1), C = V(l), [w, T] = te({
		prop: r,
		defaultProp: i ?? !1,
		onChange: a,
		caller: U
	}), [E, ee] = te({
		prop: o,
		defaultProp: s,
		onChange: c,
		caller: U
	}), D = L.useRef(null), O = !_ || m || !!_.closest("form"), [k, A] = L.useState(/* @__PURE__ */ new Set()), j = Array.from(k).map((e) => e.props.value).join(";");
	return /* @__PURE__ */ (0, R.jsx)(h, {
		...g,
		children: /* @__PURE__ */ (0, R.jsxs)(ce, {
			required: p,
			scope: t,
			trigger: _,
			onTriggerChange: v,
			valueNode: y,
			onValueNodeChange: b,
			valueNodeHasChildren: x,
			onValueNodeHasChildrenChange: S,
			contentId: M(),
			value: E,
			onValueChange: ee,
			open: w,
			onOpenChange: T,
			dir: C,
			triggerPointerDownPosRef: D,
			disabled: f,
			children: [/* @__PURE__ */ (0, R.jsx)(W.Provider, {
				scope: t,
				children: /* @__PURE__ */ (0, R.jsx)(le, {
					scope: e.__scopeSelect,
					onNativeOptionAdd: L.useCallback((e) => {
						A((t) => new Set(t).add(e));
					}, []),
					onNativeOptionRemove: L.useCallback((e) => {
						A((t) => {
							let n = new Set(t);
							return n.delete(e), n;
						});
					}, []),
					children: n
				})
			}), O ? /* @__PURE__ */ (0, R.jsxs)(nt, {
				"aria-hidden": !0,
				required: p,
				tabIndex: -1,
				name: u,
				autoComplete: d,
				value: E,
				onChange: (e) => ee(e.target.value),
				disabled: f,
				form: m,
				children: [E === void 0 ? /* @__PURE__ */ (0, R.jsx)("option", { value: "" }) : null, Array.from(k)]
			}, j) : null]
		})
	});
};
de.displayName = U;
var fe = "SelectTrigger", pe = L.forwardRef((e, t) => {
	let { __scopeSelect: n, disabled: r = !1, ...a } = e, o = q(n), s = J(fe, n), c = s.disabled || r, l = i(t, s.onTriggerChange), u = G(n), d = L.useRef("touch"), [f, p, h] = it((e) => {
		let t = u().filter((e) => !e.disabled), n = at(t, e, t.find((e) => e.value === s.value));
		n !== void 0 && s.onValueChange(n.value);
	}), g = (e) => {
		c || (s.onOpenChange(!0), h()), e && (s.triggerPointerDownPosRef.current = {
			x: Math.round(e.pageX),
			y: Math.round(e.pageY)
		});
	};
	return /* @__PURE__ */ (0, R.jsx)(m, {
		asChild: !0,
		...o,
		children: /* @__PURE__ */ (0, R.jsx)(S.button, {
			type: "button",
			role: "combobox",
			"aria-controls": s.contentId,
			"aria-expanded": s.open,
			"aria-required": s.required,
			"aria-autocomplete": "none",
			dir: s.dir,
			"data-state": s.open ? "open" : "closed",
			disabled: c,
			"data-disabled": c ? "" : void 0,
			"data-placeholder": rt(s.value) ? "" : void 0,
			...a,
			ref: l,
			onClick: y(a.onClick, (e) => {
				e.currentTarget.focus(), d.current !== "mouse" && g(e);
			}),
			onPointerDown: y(a.onPointerDown, (e) => {
				d.current = e.pointerType;
				let t = e.target;
				t.hasPointerCapture(e.pointerId) && t.releasePointerCapture(e.pointerId), e.button === 0 && e.ctrlKey === !1 && e.pointerType === "mouse" && (g(e), e.preventDefault());
			}),
			onKeyDown: y(a.onKeyDown, (e) => {
				let t = f.current !== "";
				!(e.ctrlKey || e.altKey || e.metaKey) && e.key.length === 1 && p(e.key), !(t && e.key === " ") && ie.includes(e.key) && (g(), e.preventDefault());
			})
		})
	});
});
pe.displayName = fe;
var me = "SelectValue", he = L.forwardRef((e, t) => {
	let { __scopeSelect: n, className: r, style: a, children: o, placeholder: s = "", ...c } = e, l = J(me, n), { onValueNodeHasChildrenChange: u } = l, d = o !== void 0, f = i(t, l.onValueNodeChange);
	return x(() => {
		u(d);
	}, [u, d]), /* @__PURE__ */ (0, R.jsx)(S.span, {
		...c,
		ref: f,
		style: { pointerEvents: "none" },
		children: rt(l.value) ? /* @__PURE__ */ (0, R.jsx)(R.Fragment, { children: s }) : o
	});
});
he.displayName = me;
var ge = "SelectIcon", _e = L.forwardRef((e, t) => {
	let { __scopeSelect: n, children: r, ...i } = e;
	return /* @__PURE__ */ (0, R.jsx)(S.span, {
		"aria-hidden": !0,
		...i,
		ref: t,
		children: r || "▼"
	});
});
_e.displayName = ge;
var ve = "SelectPortal", ye = (e) => /* @__PURE__ */ (0, R.jsx)(O, {
	asChild: !0,
	...e
});
ye.displayName = ve;
var Y = "SelectContent", be = L.forwardRef((e, t) => {
	let n = J(Y, e.__scopeSelect), [r, i] = L.useState();
	if (x(() => {
		i(new DocumentFragment());
	}, []), !n.open) {
		let t = r;
		return t ? I.createPortal(/* @__PURE__ */ (0, R.jsx)(xe, {
			scope: e.__scopeSelect,
			children: /* @__PURE__ */ (0, R.jsx)(W.Slot, {
				scope: e.__scopeSelect,
				children: /* @__PURE__ */ (0, R.jsx)("div", { children: e.children })
			})
		}), t) : null;
	}
	return /* @__PURE__ */ (0, R.jsx)(we, {
		...e,
		ref: t
	});
});
be.displayName = Y;
var X = 10, [xe, Z] = K(Y), Se = "SelectContentImpl", Ce = o("SelectContent.RemoveScroll"), we = L.forwardRef((e, t) => {
	let { __scopeSelect: n, position: r = "item-aligned", onCloseAutoFocus: a, onEscapeKeyDown: o, onPointerDownOutside: s, side: c, sideOffset: l, align: u, alignOffset: d, arrowPadding: f, collisionBoundary: p, collisionPadding: m, sticky: h, hideWhenDetached: g, avoidCollisions: _, ...v } = e, b = J(Y, n), [x, S] = L.useState(null), [C, w] = L.useState(null), O = i(t, (e) => S(e)), [A, j] = L.useState(null), [te, M] = L.useState(null), N = G(n), [P, ne] = L.useState(!1), F = L.useRef(!1);
	L.useEffect(() => {
		if (x) return ee(x);
	}, [x]), T();
	let I = L.useCallback((e) => {
		let [t, ...n] = N().map((e) => e.ref.current), [r] = n.slice(-1), i = document.activeElement;
		for (let n of e) if (n === i || (n?.scrollIntoView({ block: "nearest" }), n === t && C && (C.scrollTop = 0), n === r && C && (C.scrollTop = C.scrollHeight), n?.focus(), document.activeElement !== i)) return;
	}, [N, C]), z = L.useCallback(() => I([A, x]), [
		I,
		A,
		x
	]);
	L.useEffect(() => {
		P && z();
	}, [P, z]);
	let { onOpenChange: B, triggerPointerDownPosRef: V } = b;
	L.useEffect(() => {
		if (x) {
			let e = {
				x: 0,
				y: 0
			}, t = (t) => {
				e = {
					x: Math.abs(Math.round(t.pageX) - (V.current?.x ?? 0)),
					y: Math.abs(Math.round(t.pageY) - (V.current?.y ?? 0))
				};
			}, n = (n) => {
				e.x <= 10 && e.y <= 10 ? n.preventDefault() : x.contains(n.target) || B(!1), document.removeEventListener("pointermove", t), V.current = null;
			};
			return V.current !== null && (document.addEventListener("pointermove", t), document.addEventListener("pointerup", n, {
				capture: !0,
				once: !0
			})), () => {
				document.removeEventListener("pointermove", t), document.removeEventListener("pointerup", n, { capture: !0 });
			};
		}
	}, [
		x,
		B,
		V
	]), L.useEffect(() => {
		let e = () => B(!1);
		return window.addEventListener("blur", e), window.addEventListener("resize", e), () => {
			window.removeEventListener("blur", e), window.removeEventListener("resize", e);
		};
	}, [B]);
	let [re, H] = it((e) => {
		let t = N().filter((e) => !e.disabled), n = at(t, e, t.find((e) => e.ref.current === document.activeElement));
		n && setTimeout(() => n.ref.current.focus());
	}), ie = L.useCallback((e, t, n) => {
		let r = !F.current && !n;
		(b.value !== void 0 && b.value === t || r) && (j(e), r && (F.current = !0));
	}, [b.value]), ae = L.useCallback(() => x?.focus(), [x]), U = L.useCallback((e, t, n) => {
		let r = !F.current && !n;
		(b.value !== void 0 && b.value === t || r) && M(e);
	}, [b.value]), W = r === "popper" ? Oe : Ee, oe = W === Oe ? {
		side: c,
		sideOffset: l,
		align: u,
		alignOffset: d,
		arrowPadding: f,
		collisionBoundary: p,
		collisionPadding: m,
		sticky: h,
		hideWhenDetached: g,
		avoidCollisions: _
	} : {};
	return /* @__PURE__ */ (0, R.jsx)(xe, {
		scope: n,
		content: x,
		viewport: C,
		onViewportChange: w,
		itemRefCallback: ie,
		selectedItem: A,
		onItemLeave: ae,
		itemTextRefCallback: U,
		focusSelectedItem: z,
		selectedItemText: te,
		position: r,
		isPositioned: P,
		searchRef: re,
		children: /* @__PURE__ */ (0, R.jsx)(k, {
			as: Ce,
			allowPinchZoom: !0,
			children: /* @__PURE__ */ (0, R.jsx)(D, {
				asChild: !0,
				trapped: b.open,
				onMountAutoFocus: (e) => {
					e.preventDefault();
				},
				onUnmountAutoFocus: y(a, (e) => {
					b.trigger?.focus({ preventScroll: !0 }), e.preventDefault();
				}),
				children: /* @__PURE__ */ (0, R.jsx)(E, {
					asChild: !0,
					disableOutsidePointerEvents: !0,
					onEscapeKeyDown: o,
					onPointerDownOutside: s,
					onFocusOutside: (e) => e.preventDefault(),
					onDismiss: () => b.onOpenChange(!1),
					children: /* @__PURE__ */ (0, R.jsx)(W, {
						role: "listbox",
						id: b.contentId,
						"data-state": b.open ? "open" : "closed",
						dir: b.dir,
						onContextMenu: (e) => e.preventDefault(),
						...v,
						...oe,
						onPlaced: () => ne(!0),
						ref: O,
						style: {
							display: "flex",
							flexDirection: "column",
							outline: "none",
							...v.style
						},
						onKeyDown: y(v.onKeyDown, (e) => {
							let t = e.ctrlKey || e.altKey || e.metaKey;
							if (e.key === "Tab" && e.preventDefault(), !t && e.key.length === 1 && H(e.key), [
								"ArrowUp",
								"ArrowDown",
								"Home",
								"End"
							].includes(e.key)) {
								let t = N().filter((e) => !e.disabled).map((e) => e.ref.current);
								if (["ArrowUp", "End"].includes(e.key) && (t = t.slice().reverse()), ["ArrowUp", "ArrowDown"].includes(e.key)) {
									let n = e.target, r = t.indexOf(n);
									t = t.slice(r + 1);
								}
								setTimeout(() => I(t)), e.preventDefault();
							}
						})
					})
				})
			})
		})
	});
});
we.displayName = Se;
var Te = "SelectItemAlignedPosition", Ee = L.forwardRef((e, t) => {
	let { __scopeSelect: n, onPlaced: r, ...a } = e, o = J(Y, n), s = Z(Y, n), [c, l] = L.useState(null), [u, d] = L.useState(null), f = i(t, (e) => d(e)), p = G(n), m = L.useRef(!1), h = L.useRef(!0), { viewport: g, selectedItem: _, selectedItemText: v, focusSelectedItem: y } = s, b = L.useCallback(() => {
		if (o.trigger && o.valueNode && c && u && g && _ && v) {
			let e = o.trigger.getBoundingClientRect(), t = u.getBoundingClientRect(), n = o.valueNode.getBoundingClientRect(), i = v.getBoundingClientRect();
			if (o.dir !== "rtl") {
				let r = i.left - t.left, a = n.left - r, o = e.left - a, s = e.width + o, l = Math.max(s, t.width), u = window.innerWidth - X, d = H(a, [X, Math.max(X, u - l)]);
				c.style.minWidth = s + "px", c.style.left = d + "px";
			} else {
				let r = t.right - i.right, a = window.innerWidth - n.right - r, o = window.innerWidth - e.right - a, s = e.width + o, l = Math.max(s, t.width), u = window.innerWidth - X, d = H(a, [X, Math.max(X, u - l)]);
				c.style.minWidth = s + "px", c.style.right = d + "px";
			}
			let a = p(), s = window.innerHeight - X * 2, l = g.scrollHeight, d = window.getComputedStyle(u), f = parseInt(d.borderTopWidth, 10), h = parseInt(d.paddingTop, 10), y = parseInt(d.borderBottomWidth, 10), b = parseInt(d.paddingBottom, 10), x = f + h + l + b + y, S = Math.min(_.offsetHeight * 5, x), C = window.getComputedStyle(g), w = parseInt(C.paddingTop, 10), T = parseInt(C.paddingBottom, 10), E = e.top + e.height / 2 - X, ee = s - E, D = _.offsetHeight / 2, O = _.offsetTop + D, k = f + h + O, A = x - k;
			if (k <= E) {
				let e = a.length > 0 && _ === a[a.length - 1].ref.current;
				c.style.bottom = "0px";
				let t = u.clientHeight - g.offsetTop - g.offsetHeight, n = k + Math.max(ee, D + (e ? T : 0) + t + y);
				c.style.height = n + "px";
			} else {
				let e = a.length > 0 && _ === a[0].ref.current;
				c.style.top = "0px";
				let t = Math.max(E, f + g.offsetTop + (e ? w : 0) + D) + A;
				c.style.height = t + "px", g.scrollTop = k - E + g.offsetTop;
			}
			c.style.margin = `${X}px 0`, c.style.minHeight = S + "px", c.style.maxHeight = s + "px", r?.(), requestAnimationFrame(() => m.current = !0);
		}
	}, [
		p,
		o.trigger,
		o.valueNode,
		c,
		u,
		g,
		_,
		v,
		o.dir,
		r
	]);
	x(() => b(), [b]);
	let [C, w] = L.useState();
	x(() => {
		u && w(window.getComputedStyle(u).zIndex);
	}, [u]);
	let T = L.useCallback((e) => {
		e && h.current === !0 && (b(), y?.(), h.current = !1);
	}, [b, y]);
	return /* @__PURE__ */ (0, R.jsx)(ke, {
		scope: n,
		contentWrapper: c,
		shouldExpandOnScrollRef: m,
		onScrollButtonChange: T,
		children: /* @__PURE__ */ (0, R.jsx)("div", {
			ref: l,
			style: {
				display: "flex",
				flexDirection: "column",
				position: "fixed",
				zIndex: C
			},
			children: /* @__PURE__ */ (0, R.jsx)(S.div, {
				...a,
				ref: f,
				style: {
					boxSizing: "border-box",
					maxHeight: "100%",
					...a.style
				}
			})
		})
	});
});
Ee.displayName = Te;
var De = "SelectPopperPosition", Oe = L.forwardRef((e, t) => {
	let { __scopeSelect: n, align: r = "start", collisionPadding: i = X, ...a } = e, o = q(n);
	return /* @__PURE__ */ (0, R.jsx)(f, {
		...o,
		...a,
		ref: t,
		align: r,
		collisionPadding: i,
		style: {
			boxSizing: "border-box",
			...a.style,
			"--radix-select-content-transform-origin": "var(--radix-popper-transform-origin)",
			"--radix-select-content-available-width": "var(--radix-popper-available-width)",
			"--radix-select-content-available-height": "var(--radix-popper-available-height)",
			"--radix-select-trigger-width": "var(--radix-popper-anchor-width)",
			"--radix-select-trigger-height": "var(--radix-popper-anchor-height)"
		}
	});
});
Oe.displayName = De;
var [ke, Ae] = K(Y, {}), je = "SelectViewport", Me = L.forwardRef((e, t) => {
	let { __scopeSelect: n, nonce: r, ...a } = e, o = Z(je, n), s = Ae(je, n), c = i(t, o.onViewportChange), l = L.useRef(0);
	return /* @__PURE__ */ (0, R.jsxs)(R.Fragment, { children: [/* @__PURE__ */ (0, R.jsx)("style", {
		dangerouslySetInnerHTML: { __html: "[data-radix-select-viewport]{scrollbar-width:none;-ms-overflow-style:none;-webkit-overflow-scrolling:touch;}[data-radix-select-viewport]::-webkit-scrollbar{display:none}" },
		nonce: r
	}), /* @__PURE__ */ (0, R.jsx)(W.Slot, {
		scope: n,
		children: /* @__PURE__ */ (0, R.jsx)(S.div, {
			"data-radix-select-viewport": "",
			role: "presentation",
			...a,
			ref: c,
			style: {
				position: "relative",
				flex: 1,
				overflow: "hidden auto",
				...a.style
			},
			onScroll: y(a.onScroll, (e) => {
				let t = e.currentTarget, { contentWrapper: n, shouldExpandOnScrollRef: r } = s;
				if (r?.current && n) {
					let e = Math.abs(l.current - t.scrollTop);
					if (e > 0) {
						let r = window.innerHeight - X * 2, i = parseFloat(n.style.minHeight), a = parseFloat(n.style.height), o = Math.max(i, a);
						if (o < r) {
							let i = o + e, a = Math.min(r, i), s = i - a;
							n.style.height = a + "px", n.style.bottom === "0px" && (t.scrollTop = s > 0 ? s : 0, n.style.justifyContent = "flex-end");
						}
					}
				}
				l.current = t.scrollTop;
			})
		})
	})] });
});
Me.displayName = je;
var Ne = "SelectGroup", [Pe, Fe] = K(Ne), Ie = L.forwardRef((e, t) => {
	let { __scopeSelect: n, ...r } = e, i = M();
	return /* @__PURE__ */ (0, R.jsx)(Pe, {
		scope: n,
		id: i,
		children: /* @__PURE__ */ (0, R.jsx)(S.div, {
			role: "group",
			"aria-labelledby": i,
			...r,
			ref: t
		})
	});
});
Ie.displayName = Ne;
var Le = "SelectLabel", Re = L.forwardRef((e, t) => {
	let { __scopeSelect: n, ...r } = e, i = Fe(Le, n);
	return /* @__PURE__ */ (0, R.jsx)(S.div, {
		id: i.id,
		...r,
		ref: t
	});
});
Re.displayName = Le;
var ze = "SelectItem", [Be, Ve] = K(ze), He = L.forwardRef((e, t) => {
	let { __scopeSelect: n, value: r, disabled: a = !1, textValue: o, ...s } = e, c = J(ze, n), l = Z(ze, n), u = c.value === r, [d, f] = L.useState(o ?? ""), [p, m] = L.useState(!1), h = i(t, (e) => l.itemRefCallback?.(e, r, a)), g = M(), _ = L.useRef("touch"), v = () => {
		a || (c.onValueChange(r), c.onOpenChange(!1));
	};
	if (r === "") throw Error("A <Select.Item /> must have a value prop that is not an empty string. This is because the Select value can be set to an empty string to clear the selection and show the placeholder.");
	return /* @__PURE__ */ (0, R.jsx)(Be, {
		scope: n,
		value: r,
		disabled: a,
		textId: g,
		isSelected: u,
		onItemTextChange: L.useCallback((e) => {
			f((t) => t || (e?.textContent ?? "").trim());
		}, []),
		children: /* @__PURE__ */ (0, R.jsx)(W.ItemSlot, {
			scope: n,
			value: r,
			disabled: a,
			textValue: d,
			children: /* @__PURE__ */ (0, R.jsx)(S.div, {
				role: "option",
				"aria-labelledby": g,
				"data-highlighted": p ? "" : void 0,
				"aria-selected": u && p,
				"data-state": u ? "checked" : "unchecked",
				"aria-disabled": a || void 0,
				"data-disabled": a ? "" : void 0,
				tabIndex: a ? void 0 : -1,
				...s,
				ref: h,
				onFocus: y(s.onFocus, () => m(!0)),
				onBlur: y(s.onBlur, () => m(!1)),
				onClick: y(s.onClick, () => {
					_.current !== "mouse" && v();
				}),
				onPointerUp: y(s.onPointerUp, () => {
					_.current === "mouse" && v();
				}),
				onPointerDown: y(s.onPointerDown, (e) => {
					_.current = e.pointerType;
				}),
				onPointerMove: y(s.onPointerMove, (e) => {
					_.current = e.pointerType, a ? l.onItemLeave?.() : _.current === "mouse" && e.currentTarget.focus({ preventScroll: !0 });
				}),
				onPointerLeave: y(s.onPointerLeave, (e) => {
					e.currentTarget === document.activeElement && l.onItemLeave?.();
				}),
				onKeyDown: y(s.onKeyDown, (e) => {
					(l.searchRef?.current === "" || e.key !== " ") && (ae.includes(e.key) && v(), e.key === " " && e.preventDefault());
				})
			})
		})
	});
});
He.displayName = ze;
var Q = "SelectItemText", Ue = L.forwardRef((e, t) => {
	let { __scopeSelect: n, className: r, style: a, ...o } = e, s = J(Q, n), c = Z(Q, n), l = Ve(Q, n), u = ue(Q, n), [d, f] = L.useState(null), p = i(t, (e) => f(e), l.onItemTextChange, (e) => c.itemTextRefCallback?.(e, l.value, l.disabled)), m = d?.textContent, h = L.useMemo(() => /* @__PURE__ */ (0, R.jsx)("option", {
		value: l.value,
		disabled: l.disabled,
		children: m
	}, l.value), [
		l.disabled,
		l.value,
		m
	]), { onNativeOptionAdd: g, onNativeOptionRemove: _ } = u;
	return x(() => (g(h), () => _(h)), [
		g,
		_,
		h
	]), /* @__PURE__ */ (0, R.jsxs)(R.Fragment, { children: [/* @__PURE__ */ (0, R.jsx)(S.span, {
		id: l.textId,
		...o,
		ref: p
	}), l.isSelected && s.valueNode && !s.valueNodeHasChildren ? I.createPortal(o.children, s.valueNode) : null] });
});
Ue.displayName = Q;
var We = "SelectItemIndicator", Ge = L.forwardRef((e, t) => {
	let { __scopeSelect: n, ...r } = e;
	return Ve(We, n).isSelected ? /* @__PURE__ */ (0, R.jsx)(S.span, {
		"aria-hidden": !0,
		...r,
		ref: t
	}) : null;
});
Ge.displayName = We;
var Ke = "SelectScrollUpButton", qe = L.forwardRef((e, t) => {
	let n = Z(Ke, e.__scopeSelect), r = Ae(Ke, e.__scopeSelect), [a, o] = L.useState(!1), s = i(t, r.onScrollButtonChange);
	return x(() => {
		if (n.viewport && n.isPositioned) {
			let e = function() {
				let e = t.scrollTop > 0;
				o(e);
			}, t = n.viewport;
			return e(), t.addEventListener("scroll", e), () => t.removeEventListener("scroll", e);
		}
	}, [n.viewport, n.isPositioned]), a ? /* @__PURE__ */ (0, R.jsx)(Xe, {
		...e,
		ref: s,
		onAutoScroll: () => {
			let { viewport: e, selectedItem: t } = n;
			e && t && (e.scrollTop -= t.offsetHeight);
		}
	}) : null;
});
qe.displayName = Ke;
var Je = "SelectScrollDownButton", Ye = L.forwardRef((e, t) => {
	let n = Z(Je, e.__scopeSelect), r = Ae(Je, e.__scopeSelect), [a, o] = L.useState(!1), s = i(t, r.onScrollButtonChange);
	return x(() => {
		if (n.viewport && n.isPositioned) {
			let e = function() {
				let e = t.scrollHeight - t.clientHeight, n = Math.ceil(t.scrollTop) < e;
				o(n);
			}, t = n.viewport;
			return e(), t.addEventListener("scroll", e), () => t.removeEventListener("scroll", e);
		}
	}, [n.viewport, n.isPositioned]), a ? /* @__PURE__ */ (0, R.jsx)(Xe, {
		...e,
		ref: s,
		onAutoScroll: () => {
			let { viewport: e, selectedItem: t } = n;
			e && t && (e.scrollTop += t.offsetHeight);
		}
	}) : null;
});
Ye.displayName = Je;
var Xe = L.forwardRef((e, t) => {
	let { __scopeSelect: n, onAutoScroll: r, ...i } = e, a = Z("SelectScrollButton", n), o = L.useRef(null), s = G(n), c = L.useCallback(() => {
		o.current !== null && (window.clearInterval(o.current), o.current = null);
	}, []);
	return L.useEffect(() => () => c(), [c]), x(() => {
		s().find((e) => e.ref.current === document.activeElement)?.ref.current?.scrollIntoView({ block: "nearest" });
	}, [s]), /* @__PURE__ */ (0, R.jsx)(S.div, {
		"aria-hidden": !0,
		...i,
		ref: t,
		style: {
			flexShrink: 0,
			...i.style
		},
		onPointerDown: y(i.onPointerDown, () => {
			o.current === null && (o.current = window.setInterval(r, 50));
		}),
		onPointerMove: y(i.onPointerMove, () => {
			a.onItemLeave?.(), o.current === null && (o.current = window.setInterval(r, 50));
		}),
		onPointerLeave: y(i.onPointerLeave, () => {
			c();
		})
	});
}), Ze = "SelectSeparator", Qe = L.forwardRef((e, t) => {
	let { __scopeSelect: n, ...r } = e;
	return /* @__PURE__ */ (0, R.jsx)(S.div, {
		"aria-hidden": !0,
		...r,
		ref: t
	});
});
Qe.displayName = Ze;
var $e = "SelectArrow", et = L.forwardRef((e, t) => {
	let { __scopeSelect: n, ...r } = e, i = q(n), a = J($e, n), o = Z($e, n);
	return a.open && o.position === "popper" ? /* @__PURE__ */ (0, R.jsx)(l, {
		...i,
		...r,
		ref: t
	}) : null;
});
et.displayName = $e;
var tt = "SelectBubbleInput", nt = L.forwardRef(({ __scopeSelect: e, value: t, ...n }, r) => {
	let a = L.useRef(null), o = i(r, a), s = re(t);
	return L.useEffect(() => {
		let e = a.current;
		if (!e) return;
		let n = window.HTMLSelectElement.prototype, r = Object.getOwnPropertyDescriptor(n, "value").set;
		if (s !== t && r) {
			let n = new Event("change", { bubbles: !0 });
			r.call(e, t), e.dispatchEvent(n);
		}
	}, [s, t]), /* @__PURE__ */ (0, R.jsx)(S.select, {
		...n,
		style: {
			...p,
			...n.style
		},
		ref: o,
		defaultValue: t
	});
});
nt.displayName = tt;
function rt(e) {
	return e === "" || e === void 0;
}
function it(e) {
	let t = A(e), n = L.useRef(""), r = L.useRef(0), i = L.useCallback((e) => {
		let i = n.current + e;
		t(i), (function e(t) {
			n.current = t, window.clearTimeout(r.current), t !== "" && (r.current = window.setTimeout(() => e(""), 1e3));
		})(i);
	}, [t]), a = L.useCallback(() => {
		n.current = "", window.clearTimeout(r.current);
	}, []);
	return L.useEffect(() => () => window.clearTimeout(r.current), []), [
		n,
		i,
		a
	];
}
function at(e, t, n) {
	let r = t.length > 1 && Array.from(t).every((e) => e === t[0]) ? t[0] : t, i = n ? e.indexOf(n) : -1, a = ot(e, Math.max(i, 0));
	r.length === 1 && (a = a.filter((e) => e !== n));
	let o = a.find((e) => e.textValue.toLowerCase().startsWith(r.toLowerCase()));
	return o === n ? void 0 : o;
}
function ot(e, t) {
	return e.map((n, r) => e[(t + r) % e.length]);
}
var st = de, ct = pe, lt = he, ut = _e, dt = ye, ft = be, pt = Me, mt = Ie, ht = Re, gt = He, _t = Ue, vt = Ge, yt = qe, bt = Ye, xt = Qe;
//#endregion
//#region src/utils/assertNever.ts
function St(e) {
	N(!1, `Unexpected object: ${e}`);
}
function Ct(e) {
	return t.warn(`Unexpected object: ${JSON.stringify(e)}`), e;
}
//#endregion
//#region src/utils/strings.ts
function wt(e) {
	return e ? e.charAt(0).toUpperCase() + e.slice(1) : "";
}
function Tt(e) {
	if (!e) return "";
	if (typeof e != "string") throw t.error(e), TypeError(`Expected string, got ${typeof e}`);
	return /[A-Za-z]/.test(e) ? e.replaceAll(/([\da-z])([A-Z])/g, "$1 $2").replaceAll(/([A-Z]+)([A-Z][a-z])/g, "$1 $2").replaceAll(/[\s_-]+/g, " ").trim().split(" ").map(wt).join(" ") : e;
}
var Et = {
	startCase: Tt,
	htmlEscape: (e) => e && e.replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;").replaceAll("\"", "&quot;").replaceAll("'", "&#039;").replaceAll("\n", " "),
	withTrailingSlash(e) {
		return e.endsWith("/") ? e : `${e}/`;
	},
	withoutTrailingSlash(e) {
		return e.endsWith("/") ? e.slice(0, -1) : e;
	},
	withoutLeadingSlash(e) {
		return e.startsWith("/") ? e.slice(1) : e;
	},
	asString: (e) => {
		if (typeof e == "string") return e;
		try {
			return JSON.stringify(e);
		} catch {
			return String(e);
		}
	}
}, $ = c(), Dt = a("z-50 min-w-32 overflow-hidden rounded-md border bg-popover p-1 text-popover-foreground shadow-md forced-color-adjust-none forced-colors:border-[CanvasText] forced-colors:bg-[Canvas] forced-colors:text-[CanvasText]", { variants: { subcontent: { true: "shadow-lg" } } }), Ot = a("flex cursor-default select-none items-center rounded-sm px-2 py-1.5 text-sm outline-hidden data-[highlighted]:bg-accent data-[highlighted]:text-accent-foreground data-[state=open]:bg-accent data-[state=open]:text-accent-foreground forced-color-adjust-none forced-colors:data-[highlighted]:bg-[Highlight] forced-colors:data-[highlighted]:text-[HighlightText] forced-colors:data-[state=open]:bg-[Highlight] forced-colors:data-[state=open]:text-[HighlightText]", { variants: { inset: { true: "pl-8" } } }), kt = "data-disabled:pointer-events-none data-disabled:opacity-50 forced-colors:data-disabled:text-[GrayText]", At = a(n("relative flex cursor-default select-none items-center rounded-sm py-1.5 pl-8 pr-2 text-sm outline-hidden transition-colors data-[highlighted]:bg-accent data-[highlighted]:text-accent-foreground forced-color-adjust-none forced-colors:data-[highlighted]:bg-[Highlight] forced-colors:data-[highlighted]:text-[HighlightText]", kt), { variants: {} }), jt = a("absolute left-2 flex h-3.5 w-3.5 items-center justify-center", { variants: {} }), Mt = a("px-2 py-1.5 text-sm font-semibold", { variants: { inset: { true: "pl-8" } } }), Nt = a(n("menu-item relative flex cursor-default select-none items-center rounded-sm px-2 py-1.5 text-sm outline-hidden forced-color-adjust-none forced-colors:data-[highlighted]:bg-[Highlight] forced-colors:data-[highlighted]:text-[HighlightText] forced-colors:aria-selected:bg-[Highlight] forced-colors:aria-selected:text-[HighlightText]", kt), {
	variants: {
		inset: { true: "pl-8" },
		variant: {
			default: "data-[highlighted]:bg-accent data-[highlighted]:text-accent-foreground aria-selected:bg-accent aria-selected:text-accent-foreground",
			danger: "data-[highlighted]:bg-(--red-5) data-[highlighted]:text-(--red-12) aria-selected:bg-(--red-5) aria-selected:text-(--red-12)",
			muted: "data-[highlighted]:bg-muted/70 data-[highlighted]:text-muted-foreground aria-selected:bg-muted/70 aria-selected:text-muted-foreground",
			success: "data-[highlighted]:bg-(--grass-3) data-[highlighted]:text-(--grass-11) aria-selected:bg-(--grass-3) aria-selected:text-(--grass-11)",
			disabled: "text-muted-foreground"
		}
	},
	defaultVariants: { variant: "default" }
}), Pt = a("-mx-1 my-1 h-px bg-border last:hidden", { variants: {} }), Ft = (e) => {
	let t = (0, $.c)(8), r, i;
	t[0] === e ? (r = t[1], i = t[2]) : ({className: r, ...i} = e, t[0] = e, t[1] = r, t[2] = i);
	let a;
	t[3] === r ? a = t[4] : (a = n("ml-auto text-xs tracking-widest opacity-60", r), t[3] = r, t[4] = a);
	let o;
	return t[5] !== i || t[6] !== a ? (o = /* @__PURE__ */ (0, R.jsx)("span", {
		className: a,
		...i
	}), t[5] = i, t[6] = a, t[7] = o) : o = t[7], o;
};
Ft.displayName = "MenuShortcut";
//#endregion
//#region src/components/ui/native-select.tsx
var It = a("flex h-6 w-fit mb-1 items-center justify-between rounded-sm bg-background px-2 text-sm font-prose ring-offset-background placeholder:text-muted-foreground focus-visible:outline-hidden focus-visible:ring-1 focus-visible:ring-ring disabled:cursor-not-allowed disabled:opacity-50 cursor-pointer forced-color-adjust-none forced-colors:bg-[ButtonFace] forced-colors:text-[ButtonText] forced-colors:disabled:text-[GrayText]", {
	variants: { variant: {
		default: "shadow-xs-solid border border-input hover:shadow-sm-solid focus-visible:border-primary focus-visible:shadow-md-solid disabled:hover:shadow-xs-solid forced-colors:border-[ButtonText] forced-colors:disabled:border-[GrayText]",
		ghost: "opacity-70 hover:opacity-100 focus:opacity-100"
	} },
	defaultVariants: { variant: "default" }
}), Lt = L.forwardRef((e, t) => {
	let i = (0, $.c)(12), a, o, s;
	i[0] === e ? (a = i[1], o = i[2], s = i[3]) : ({className: o, children: a, ...s} = e, i[0] = e, i[1] = a, i[2] = o, i[3] = s);
	let c;
	i[4] === Symbol.for("react.memo_cache_sentinel") ? (c = r.stopPropagation(), i[4] = c) : c = i[4];
	let l;
	i[5] === o ? l = i[6] : (l = n(It({}), o), i[5] = o, i[6] = l);
	let u;
	return i[7] !== a || i[8] !== s || i[9] !== t || i[10] !== l ? (u = /* @__PURE__ */ (0, R.jsx)("select", {
		ref: t,
		onClick: c,
		className: l,
		...s,
		children: a
	}), i[7] = a, i[8] = s, i[9] = t, i[10] = l, i[11] = u) : u = i[11], u;
});
Lt.displayName = "NativeSelect";
//#endregion
//#region src/components/ui/select.tsx
var Rt = st, zt = mt, Bt = w(dt), Vt = lt, Ht = L.forwardRef((e, t) => {
	let r = (0, $.c)(21), i, a, o, s, c, l;
	r[0] === e ? (i = r[1], a = r[2], o = r[3], s = r[4], c = r[5], l = r[6]) : ({className: a, children: i, onClear: o, variant: l, hideChevron: c, ...s} = e, r[0] = e, r[1] = i, r[2] = a, r[3] = o, r[4] = s, r[5] = c, r[6] = l);
	let u = c !== void 0 && c, d;
	r[7] !== a || r[8] !== l ? (d = n(It({ variant: l }), "mb-0", a), r[7] = a, r[8] = l, r[9] = d) : d = r[9];
	let f;
	r[10] !== u || r[11] !== o ? (f = o ? /* @__PURE__ */ (0, R.jsx)("span", {
		onPointerDown: (e) => {
			e.preventDefault(), e.stopPropagation(), o();
		},
		children: /* @__PURE__ */ (0, R.jsx)(F, { className: "h-4 w-4 opacity-50 hover:opacity-90" })
	}) : !u && /* @__PURE__ */ (0, R.jsx)(P, { className: "h-4 w-4 opacity-50" }), r[10] = u, r[11] = o, r[12] = f) : f = r[12];
	let p;
	r[13] === f ? p = r[14] : (p = /* @__PURE__ */ (0, R.jsx)(ut, {
		asChild: !0,
		children: f
	}), r[13] = f, r[14] = p);
	let m;
	return r[15] !== i || r[16] !== s || r[17] !== t || r[18] !== d || r[19] !== p ? (m = /* @__PURE__ */ (0, R.jsxs)(ct, {
		ref: t,
		className: d,
		...s,
		children: [i, p]
	}), r[15] = i, r[16] = s, r[17] = t, r[18] = d, r[19] = p, r[20] = m) : m = r[20], m;
});
Ht.displayName = ct.displayName;
var Ut = C(ft), Wt = L.forwardRef((e, t) => {
	let r = (0, $.c)(21), i, a, o, s;
	r[0] === e ? (i = r[1], a = r[2], o = r[3], s = r[4]) : ({className: a, children: i, position: s, ...o} = e, r[0] = e, r[1] = i, r[2] = a, r[3] = o, r[4] = s);
	let c = s === void 0 ? "popper" : s, l = c === "popper" && "data-[side=bottom]:translate-y-1 data-[side=left]:-translate-x-1 data-[side=right]:translate-x-1 data-[side=top]:-translate-y-1", u;
	r[5] !== a || r[6] !== l ? (u = n("max-h-[300px] relative z-50 min-w-32 overflow-hidden rounded-md border bg-popover text-popover-foreground shadow-md data-[state=open]:animate-in data-[state=closed]:animate-out data-[state=closed]:fade-out-0 data-[state=open]:fade-in-0 data-[state=closed]:zoom-out-95 data-[state=open]:zoom-in-95 data-[side=bottom]:slide-in-from-top-2 data-[side=left]:slide-in-from-right-2 data-[side=right]:slide-in-from-left-2 data-[side=top]:slide-in-from-bottom-2", l, a), r[5] = a, r[6] = l, r[7] = u) : u = r[7];
	let d;
	r[8] === Symbol.for("react.memo_cache_sentinel") ? (d = /* @__PURE__ */ (0, R.jsx)(yt, {
		className: "flex items-center justify-center h-[20px] bg-background text-muted-foreground cursor-default",
		children: /* @__PURE__ */ (0, R.jsx)(ne, { className: "h-4 w-4" })
	}), r[8] = d) : d = r[8];
	let f = c === "popper" && "h-(--radix-select-trigger-height) w-full min-w-(--radix-select-trigger-width)", p;
	r[9] === f ? p = r[10] : (p = n("p-1", f), r[9] = f, r[10] = p);
	let m;
	r[11] !== i || r[12] !== p ? (m = /* @__PURE__ */ (0, R.jsx)(pt, {
		className: p,
		children: i
	}), r[11] = i, r[12] = p, r[13] = m) : m = r[13];
	let h;
	r[14] === Symbol.for("react.memo_cache_sentinel") ? (h = /* @__PURE__ */ (0, R.jsx)(bt, {
		className: "flex items-center justify-center h-[20px] bg-background text-muted-foreground cursor-default",
		children: /* @__PURE__ */ (0, R.jsx)(P, { className: "h-4 w-4 opacity-50" })
	}), r[14] = h) : h = r[14];
	let g;
	return r[15] !== c || r[16] !== o || r[17] !== t || r[18] !== u || r[19] !== m ? (g = /* @__PURE__ */ (0, R.jsx)(Bt, { children: /* @__PURE__ */ (0, R.jsx)(b, { children: /* @__PURE__ */ (0, R.jsxs)(Ut, {
		ref: t,
		className: u,
		position: c,
		...o,
		children: [
			d,
			m,
			h
		]
	}) }) }), r[15] = c, r[16] = o, r[17] = t, r[18] = u, r[19] = m, r[20] = g) : g = r[20], g;
});
Wt.displayName = ft.displayName;
var Gt = L.forwardRef((e, t) => {
	let r = (0, $.c)(9), i, a;
	r[0] === e ? (i = r[1], a = r[2]) : ({className: i, ...a} = e, r[0] = e, r[1] = i, r[2] = a);
	let o;
	r[3] === i ? o = r[4] : (o = n("px-2 py-1.5 text-sm font-semibold", i), r[3] = i, r[4] = o);
	let s;
	return r[5] !== a || r[6] !== t || r[7] !== o ? (s = /* @__PURE__ */ (0, R.jsx)(ht, {
		ref: t,
		className: o,
		...a
	}), r[5] = a, r[6] = t, r[7] = o, r[8] = s) : s = r[8], s;
});
Gt.displayName = ht.displayName;
var Kt = L.forwardRef((e, t) => {
	let r = (0, $.c)(17), i, a, o, s;
	r[0] === e ? (i = r[1], a = r[2], o = r[3], s = r[4]) : ({className: a, children: i, subtitle: s, ...o} = e, r[0] = e, r[1] = i, r[2] = a, r[3] = o, r[4] = s);
	let c;
	r[5] === a ? c = r[6] : (c = n("relative flex w-full cursor-default select-none items-center rounded-sm py-1.5 pl-2 pr-8 text-sm outline-hidden data-[highlighted]:bg-accent data-[highlighted]:text-accent-foreground forced-colors:data-[highlighted]:bg-[Highlight] forced-colors:data-[highlighted]:text-[HighlightText]", kt, a), r[5] = a, r[6] = c);
	let l;
	r[7] === Symbol.for("react.memo_cache_sentinel") ? (l = /* @__PURE__ */ (0, R.jsx)("span", {
		className: "absolute right-2 flex h-3.5 w-3.5 items-center justify-center",
		children: /* @__PURE__ */ (0, R.jsx)(vt, { children: /* @__PURE__ */ (0, R.jsx)(g, { className: "h-3 w-3" }) })
	}), r[7] = l) : l = r[7];
	let u = typeof i != "string" || void 0, d;
	r[8] !== i || r[9] !== u ? (d = /* @__PURE__ */ (0, R.jsx)(_t, {
		asChild: u,
		className: "flex w-full flex-1",
		children: i
	}), r[8] = i, r[9] = u, r[10] = d) : d = r[10];
	let f;
	return r[11] !== o || r[12] !== t || r[13] !== s || r[14] !== c || r[15] !== d ? (f = /* @__PURE__ */ (0, R.jsxs)(gt, {
		ref: t,
		className: c,
		...o,
		children: [
			l,
			d,
			s
		]
	}), r[11] = o, r[12] = t, r[13] = s, r[14] = c, r[15] = d, r[16] = f) : f = r[16], f;
});
Kt.displayName = gt.displayName;
var qt = L.forwardRef((e, t) => {
	let r = (0, $.c)(9), i, a;
	r[0] === e ? (i = r[1], a = r[2]) : ({className: i, ...a} = e, r[0] = e, r[1] = i, r[2] = a);
	let o;
	r[3] === i ? o = r[4] : (o = n("-mx-1 my-1 h-px bg-muted", i), r[3] = i, r[4] = o);
	let s;
	return r[5] !== a || r[6] !== t || r[7] !== o ? (s = /* @__PURE__ */ (0, R.jsx)(xt, {
		ref: t,
		className: o,
		...a
	}), r[5] = a, r[6] = t, r[7] = o, r[8] = s) : s = r[8], s;
});
qt.displayName = xt.displayName;
//#endregion
export { F as A, Ct as C, re as D, H as E, P as M, V as O, St as S, ct as T, Mt as _, Gt as a, Et as b, Vt as c, kt as d, Ft as f, Nt as g, At as h, Kt as i, ne as j, z as k, Lt as l, jt as m, Wt as n, qt as o, Dt as p, zt as r, Ht as s, Rt as t, It as u, Pt as v, ut as w, wt as x, Ot as y };
