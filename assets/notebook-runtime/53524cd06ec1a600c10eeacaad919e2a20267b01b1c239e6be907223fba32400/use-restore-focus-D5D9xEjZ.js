import { a as e } from "./rolldown-runtime-Cb76FRpK.js";
import { c as t, p as n, u as r } from "./button-DdXAm8iz.js";
import { t as i } from "./react-ofJbxM4x.js";
import { t as a } from "./compiler-runtime-Cj8ZWiNS.js";
import { t as o } from "./react-dom-BUgJ-ab_.js";
import { t as s } from "./jsx-runtime-DgDPJV9S.js";
//#region ../node_modules/.pnpm/@radix-ui+react-primitive@2.1.3_@types+react-dom@19.2.5_@types+react@19.2.18__@types+re_c2e1b4cb9eb4c111f13db40b2d128fe9/node_modules/@radix-ui/react-primitive/dist/index.mjs
var c = /* @__PURE__ */ e(i(), 1), l = /* @__PURE__ */ e(o(), 1), u = s(), d = [
	"a",
	"button",
	"div",
	"form",
	"h2",
	"h3",
	"img",
	"input",
	"label",
	"li",
	"nav",
	"ol",
	"p",
	"select",
	"span",
	"svg",
	"ul"
].reduce((e, t) => {
	let n = r(`Primitive.${t}`), i = c.forwardRef((e, r) => {
		let { asChild: i, ...a } = e, o = i ? n : t;
		return typeof window < "u" && (window[Symbol.for("radix-ui")] = !0), /* @__PURE__ */ (0, u.jsx)(o, {
			...a,
			ref: r
		});
	});
	return i.displayName = `Primitive.${t}`, {
		...e,
		[t]: i
	};
}, {});
function f(e, t) {
	e && l.flushSync(() => e.dispatchEvent(t));
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-context@1.1.2_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-context/dist/index.mjs
function p(e, t) {
	let n = c.createContext(t), r = (e) => {
		let { children: t, ...r } = e, i = c.useMemo(() => r, Object.values(r));
		return /* @__PURE__ */ (0, u.jsx)(n.Provider, {
			value: i,
			children: t
		});
	};
	r.displayName = e + "Provider";
	function i(r) {
		let i = c.useContext(n);
		if (i) return i;
		if (t !== void 0) return t;
		throw Error(`\`${r}\` must be used within \`${e}\``);
	}
	return [r, i];
}
function m(e, t = []) {
	let n = [];
	function r(t, r) {
		let i = c.createContext(r), a = n.length;
		n = [...n, r];
		let o = (t) => {
			let { scope: n, children: r, ...o } = t, s = n?.[e]?.[a] || i, l = c.useMemo(() => o, Object.values(o));
			return /* @__PURE__ */ (0, u.jsx)(s.Provider, {
				value: l,
				children: r
			});
		};
		o.displayName = t + "Provider";
		function s(n, o) {
			let s = o?.[e]?.[a] || i, l = c.useContext(s);
			if (l) return l;
			if (r !== void 0) return r;
			throw Error(`\`${n}\` must be used within \`${t}\``);
		}
		return [o, s];
	}
	let i = () => {
		let t = n.map((e) => c.createContext(e));
		return function(n) {
			let r = n?.[e] || t;
			return c.useMemo(() => ({ [`__scope${e}`]: {
				...n,
				[e]: r
			} }), [n, r]);
		};
	};
	return i.scopeName = e, [r, h(i, ...t)];
}
function h(...e) {
	let t = e[0];
	if (e.length === 1) return t;
	let n = () => {
		let n = e.map((e) => ({
			useScope: e(),
			scopeName: e.scopeName
		}));
		return function(e) {
			let r = n.reduce((t, { useScope: n, scopeName: r }) => {
				let i = n(e)[`__scope${r}`];
				return {
					...t,
					...i
				};
			}, {});
			return c.useMemo(() => ({ [`__scope${t.scopeName}`]: r }), [r]);
		};
	};
	return n.scopeName = t.scopeName, n;
}
typeof window < "u" && window.document && window.document.createElement;
function g(e, t, { checkForDefaultPrevented: n = !0 } = {}) {
	return function(r) {
		if (e?.(r), n === !1 || !r.defaultPrevented) return t?.(r);
	};
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-use-layout-effect@1.1.1_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-use-layout-effect/dist/index.mjs
var _ = globalThis?.document ? c.useLayoutEffect : () => {}, ee = c.useInsertionEffect || _;
function te({ prop: e, defaultProp: t, onChange: n = () => {}, caller: r }) {
	let [i, a, o] = ne({
		defaultProp: t,
		onChange: n
	}), s = e !== void 0, l = s ? e : i;
	{
		let t = c.useRef(e !== void 0);
		c.useEffect(() => {
			let e = t.current;
			e !== s && console.warn(`${r} is changing from ${e ? "controlled" : "uncontrolled"} to ${s ? "controlled" : "uncontrolled"}. Components should not switch from controlled to uncontrolled (or vice versa). Decide between using a controlled or uncontrolled value for the lifetime of the component.`), t.current = s;
		}, [s, r]);
	}
	return [l, c.useCallback((t) => {
		if (s) {
			let n = re(t) ? t(e) : t;
			n !== e && o.current?.(n);
		} else a(t);
	}, [
		s,
		e,
		a,
		o
	])];
}
function ne({ defaultProp: e, onChange: t }) {
	let [n, r] = c.useState(e), i = c.useRef(n), a = c.useRef(t);
	return ee(() => {
		a.current = t;
	}, [t]), c.useEffect(() => {
		i.current !== n && (a.current?.(n), i.current = n);
	}, [n, i]), [
		n,
		r,
		a
	];
}
function re(e) {
	return typeof e == "function";
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-presence@1.1.5_@types+react-dom@19.2.5_@types+react@19.2.18__@types+rea_16e8027674b3bbf88d18d63bf6b17c03/node_modules/@radix-ui/react-presence/dist/index.mjs
function ie(e, t) {
	return c.useReducer((e, n) => t[e][n] ?? e, e);
}
var v = (e) => {
	let { present: t, children: r } = e, i = ae(t), a = typeof r == "function" ? r({ present: i.isPresent }) : c.Children.only(r), o = n(i.ref, oe(a));
	return typeof r == "function" || i.isPresent ? c.cloneElement(a, { ref: o }) : null;
};
v.displayName = "Presence";
function ae(e) {
	let [t, n] = c.useState(), r = c.useRef(null), i = c.useRef(e), a = c.useRef("none"), [o, s] = ie(e ? "mounted" : "unmounted", {
		mounted: {
			UNMOUNT: "unmounted",
			ANIMATION_OUT: "unmountSuspended"
		},
		unmountSuspended: {
			MOUNT: "mounted",
			ANIMATION_END: "unmounted"
		},
		unmounted: { MOUNT: "mounted" }
	});
	return c.useEffect(() => {
		let e = y(r.current);
		a.current = o === "mounted" ? e : "none";
	}, [o]), _(() => {
		let t = r.current, n = i.current;
		if (n !== e) {
			let r = a.current, o = y(t);
			e ? s("MOUNT") : o === "none" || t?.display === "none" ? s("UNMOUNT") : s(n && r !== o ? "ANIMATION_OUT" : "UNMOUNT"), i.current = e;
		}
	}, [e, s]), _(() => {
		if (t) {
			let e, n = t.ownerDocument.defaultView ?? window, o = (a) => {
				let o = y(r.current).includes(CSS.escape(a.animationName));
				if (a.target === t && o && (s("ANIMATION_END"), !i.current)) {
					let r = t.style.animationFillMode;
					t.style.animationFillMode = "forwards", e = n.setTimeout(() => {
						t.style.animationFillMode === "forwards" && (t.style.animationFillMode = r);
					});
				}
			}, c = (e) => {
				e.target === t && (a.current = y(r.current));
			};
			return t.addEventListener("animationstart", c), t.addEventListener("animationcancel", o), t.addEventListener("animationend", o), () => {
				n.clearTimeout(e), t.removeEventListener("animationstart", c), t.removeEventListener("animationcancel", o), t.removeEventListener("animationend", o);
			};
		}
		s("ANIMATION_END");
	}, [t, s]), {
		isPresent: ["mounted", "unmountSuspended"].includes(o),
		ref: c.useCallback((e) => {
			r.current = e ? getComputedStyle(e) : null, n(e);
		}, [])
	};
}
function y(e) {
	return e?.animationName || "none";
}
function oe(e) {
	let t = Object.getOwnPropertyDescriptor(e.props, "ref")?.get, n = t && "isReactWarning" in t && t.isReactWarning;
	return n ? e.ref : (t = Object.getOwnPropertyDescriptor(e, "ref")?.get, n = t && "isReactWarning" in t && t.isReactWarning, n ? e.props.ref : e.props.ref || e.ref);
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-id@1.1.1_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-id/dist/index.mjs
var se = c.useId || (() => void 0), ce = 0;
function le(e) {
	let [t, n] = c.useState(se());
	return _(() => {
		e || n((e) => e ?? String(ce++));
	}, [e]), e || (t ? `radix-${t}` : "");
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-use-callback-ref@1.1.1_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-use-callback-ref/dist/index.mjs
function b(e) {
	let t = c.useRef(e);
	return c.useEffect(() => {
		t.current = e;
	}), c.useMemo(() => (...e) => t.current?.(...e), []);
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-use-escape-keydown@1.1.1_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-use-escape-keydown/dist/index.mjs
function ue(e, t = globalThis?.document) {
	let n = b(e);
	c.useEffect(() => {
		let e = (e) => {
			e.key === "Escape" && n(e);
		};
		return t.addEventListener("keydown", e, { capture: !0 }), () => t.removeEventListener("keydown", e, { capture: !0 });
	}, [n, t]);
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-dismissable-layer@1.1.11_@types+react-dom@19.2.5_@types+react@19.2.18___3285dc75281f7e56dfe91ea964896fef/node_modules/@radix-ui/react-dismissable-layer/dist/index.mjs
var de = "DismissableLayer", fe = "dismissableLayer.update", pe = "dismissableLayer.pointerDownOutside", me = "dismissableLayer.focusOutside", he, ge = c.createContext({
	layers: /* @__PURE__ */ new Set(),
	layersWithOutsidePointerEventsDisabled: /* @__PURE__ */ new Set(),
	branches: /* @__PURE__ */ new Set()
}), _e = c.forwardRef((e, t) => {
	let { disableOutsidePointerEvents: r = !1, onEscapeKeyDown: i, onPointerDownOutside: a, onFocusOutside: o, onInteractOutside: s, onDismiss: l, ...f } = e, p = c.useContext(ge), [m, h] = c.useState(null), _ = m?.ownerDocument ?? globalThis?.document, [, ee] = c.useState({}), te = n(t, (e) => h(e)), ne = Array.from(p.layers), [re] = [...p.layersWithOutsidePointerEventsDisabled].slice(-1), ie = ne.indexOf(re), v = m ? ne.indexOf(m) : -1, ae = p.layersWithOutsidePointerEventsDisabled.size > 0, y = v >= ie, oe = be((e) => {
		let t = e.target, n = [...p.branches].some((e) => e.contains(t));
		!y || n || (a?.(e), s?.(e), e.defaultPrevented || l?.());
	}, _), se = xe((e) => {
		let t = e.target;
		[...p.branches].some((e) => e.contains(t)) || (o?.(e), s?.(e), e.defaultPrevented || l?.());
	}, _);
	return ue((e) => {
		v === p.layers.size - 1 && (i?.(e), !e.defaultPrevented && l && (e.preventDefault(), l()));
	}, _), c.useEffect(() => {
		if (m) return r && (p.layersWithOutsidePointerEventsDisabled.size === 0 && (he = _.body.style.pointerEvents, _.body.style.pointerEvents = "none"), p.layersWithOutsidePointerEventsDisabled.add(m)), p.layers.add(m), Se(), () => {
			r && p.layersWithOutsidePointerEventsDisabled.size === 1 && (_.body.style.pointerEvents = he);
		};
	}, [
		m,
		_,
		r,
		p
	]), c.useEffect(() => () => {
		m && (p.layers.delete(m), p.layersWithOutsidePointerEventsDisabled.delete(m), Se());
	}, [m, p]), c.useEffect(() => {
		let e = () => ee({});
		return document.addEventListener(fe, e), () => document.removeEventListener(fe, e);
	}, []), /* @__PURE__ */ (0, u.jsx)(d.div, {
		...f,
		ref: te,
		style: {
			pointerEvents: ae ? y ? "auto" : "none" : void 0,
			...e.style
		},
		onFocusCapture: g(e.onFocusCapture, se.onFocusCapture),
		onBlurCapture: g(e.onBlurCapture, se.onBlurCapture),
		onPointerDownCapture: g(e.onPointerDownCapture, oe.onPointerDownCapture)
	});
});
_e.displayName = de;
var ve = "DismissableLayerBranch", ye = c.forwardRef((e, t) => {
	let r = c.useContext(ge), i = c.useRef(null), a = n(t, i);
	return c.useEffect(() => {
		let e = i.current;
		if (e) return r.branches.add(e), () => {
			r.branches.delete(e);
		};
	}, [r.branches]), /* @__PURE__ */ (0, u.jsx)(d.div, {
		...e,
		ref: a
	});
});
ye.displayName = ve;
function be(e, t = globalThis?.document) {
	let n = b(e), r = c.useRef(!1), i = c.useRef(() => {});
	return c.useEffect(() => {
		let e = (e) => {
			if (e.target && !r.current) {
				let r = function() {
					Ce(pe, n, a, { discrete: !0 });
				}, a = { originalEvent: e };
				e.pointerType === "touch" ? (t.removeEventListener("click", i.current), i.current = r, t.addEventListener("click", i.current, { once: !0 })) : r();
			} else t.removeEventListener("click", i.current);
			r.current = !1;
		}, a = window.setTimeout(() => {
			t.addEventListener("pointerdown", e);
		}, 0);
		return () => {
			window.clearTimeout(a), t.removeEventListener("pointerdown", e), t.removeEventListener("click", i.current);
		};
	}, [t, n]), { onPointerDownCapture: () => r.current = !0 };
}
function xe(e, t = globalThis?.document) {
	let n = b(e), r = c.useRef(!1);
	return c.useEffect(() => {
		let e = (e) => {
			e.target && !r.current && Ce(me, n, { originalEvent: e }, { discrete: !1 });
		};
		return t.addEventListener("focusin", e), () => t.removeEventListener("focusin", e);
	}, [t, n]), {
		onFocusCapture: () => r.current = !0,
		onBlurCapture: () => r.current = !1
	};
}
function Se() {
	let e = new CustomEvent(fe);
	document.dispatchEvent(e);
}
function Ce(e, t, n, { discrete: r }) {
	let i = n.originalEvent.target, a = new CustomEvent(e, {
		bubbles: !1,
		cancelable: !0,
		detail: n
	});
	t && i.addEventListener(e, t, { once: !0 }), r ? f(i, a) : i.dispatchEvent(a);
}
var we = _e, Te = ye, Ee = "focusScope.autoFocusOnMount", De = "focusScope.autoFocusOnUnmount", Oe = {
	bubbles: !1,
	cancelable: !0
}, ke = "FocusScope", Ae = c.forwardRef((e, t) => {
	let { loop: r = !1, trapped: i = !1, onMountAutoFocus: a, onUnmountAutoFocus: o, ...s } = e, [l, f] = c.useState(null), p = b(a), m = b(o), h = c.useRef(null), g = n(t, (e) => f(e)), _ = c.useRef({
		paused: !1,
		pause() {
			this.paused = !0;
		},
		resume() {
			this.paused = !1;
		}
	}).current;
	c.useEffect(() => {
		if (i) {
			let e = function(e) {
				if (_.paused || !l) return;
				let t = e.target;
				l.contains(t) ? h.current = t : x(h.current, { select: !0 });
			}, t = function(e) {
				if (_.paused || !l) return;
				let t = e.relatedTarget;
				t !== null && (l.contains(t) || x(h.current, { select: !0 }));
			}, n = function(e) {
				if (document.activeElement === document.body) for (let t of e) t.removedNodes.length > 0 && x(l);
			};
			document.addEventListener("focusin", e), document.addEventListener("focusout", t);
			let r = new MutationObserver(n);
			return l && r.observe(l, {
				childList: !0,
				subtree: !0
			}), () => {
				document.removeEventListener("focusin", e), document.removeEventListener("focusout", t), r.disconnect();
			};
		}
	}, [
		i,
		l,
		_.paused
	]), c.useEffect(() => {
		if (l) {
			Le.add(_);
			let e = document.activeElement;
			if (!l.contains(e)) {
				let t = new CustomEvent(Ee, Oe);
				l.addEventListener(Ee, p), l.dispatchEvent(t), t.defaultPrevented || (je(Be(Ne(l)), { select: !0 }), document.activeElement === e && x(l));
			}
			return () => {
				l.removeEventListener(Ee, p), setTimeout(() => {
					let t = new CustomEvent(De, Oe);
					l.addEventListener(De, m), l.dispatchEvent(t), t.defaultPrevented || x(e ?? document.body, { select: !0 }), l.removeEventListener(De, m), Le.remove(_);
				}, 0);
			};
		}
	}, [
		l,
		p,
		m,
		_
	]);
	let ee = c.useCallback((e) => {
		if (!r && !i || _.paused) return;
		let t = e.key === "Tab" && !e.altKey && !e.ctrlKey && !e.metaKey, n = document.activeElement;
		if (t && n) {
			let t = e.currentTarget, [i, a] = Me(t);
			i && a ? !e.shiftKey && n === a ? (e.preventDefault(), r && x(i, { select: !0 })) : e.shiftKey && n === i && (e.preventDefault(), r && x(a, { select: !0 })) : n === t && e.preventDefault();
		}
	}, [
		r,
		i,
		_.paused
	]);
	return /* @__PURE__ */ (0, u.jsx)(d.div, {
		tabIndex: -1,
		...s,
		ref: g,
		onKeyDown: ee
	});
});
Ae.displayName = ke;
function je(e, { select: t = !1 } = {}) {
	let n = document.activeElement;
	for (let r of e) if (x(r, { select: t }), document.activeElement !== n) return;
}
function Me(e) {
	let t = Ne(e);
	return [Pe(t, e), Pe(t.reverse(), e)];
}
function Ne(e) {
	let t = [], n = document.createTreeWalker(e, NodeFilter.SHOW_ELEMENT, { acceptNode: (e) => {
		let t = e.tagName === "INPUT" && e.type === "hidden";
		return e.disabled || e.hidden || t ? NodeFilter.FILTER_SKIP : e.tabIndex >= 0 ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_SKIP;
	} });
	for (; n.nextNode();) t.push(n.currentNode);
	return t;
}
function Pe(e, t) {
	for (let n of e) if (!Fe(n, { upTo: t })) return n;
}
function Fe(e, { upTo: t }) {
	if (getComputedStyle(e).visibility === "hidden") return !0;
	for (; e;) {
		if (t !== void 0 && e === t) return !1;
		if (getComputedStyle(e).display === "none") return !0;
		e = e.parentElement;
	}
	return !1;
}
function Ie(e) {
	return e instanceof HTMLInputElement && "select" in e;
}
function x(e, { select: t = !1 } = {}) {
	if (e && e.focus) {
		let n = document.activeElement;
		e.focus({ preventScroll: !0 }), e !== n && Ie(e) && t && e.select();
	}
}
var Le = Re();
function Re() {
	let e = [];
	return {
		add(t) {
			let n = e[0];
			t !== n && n?.pause(), e = ze(e, t), e.unshift(t);
		},
		remove(t) {
			e = ze(e, t), e[0]?.resume();
		}
	};
}
function ze(e, t) {
	let n = [...e], r = n.indexOf(t);
	return r !== -1 && n.splice(r, 1), n;
}
function Be(e) {
	return e.filter((e) => e.tagName !== "A");
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-portal@1.1.9_@types+react-dom@19.2.5_@types+react@19.2.18__@types+react_8986e86139db328df33833143b25cf9c/node_modules/@radix-ui/react-portal/dist/index.mjs
var Ve = "Portal", He = c.forwardRef((e, t) => {
	let { container: n, ...r } = e, [i, a] = c.useState(!1);
	_(() => a(!0), []);
	let o = n || i && globalThis?.document?.body;
	return o ? l.createPortal(/* @__PURE__ */ (0, u.jsx)(d.div, {
		...r,
		ref: t
	}), o) : null;
});
He.displayName = Ve;
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-focus-guards@1.1.3_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-focus-guards/dist/index.mjs
var Ue = 0;
function We() {
	c.useEffect(() => {
		let e = document.querySelectorAll("[data-radix-focus-guard]");
		return document.body.insertAdjacentElement("afterbegin", e[0] ?? Ge()), document.body.insertAdjacentElement("beforeend", e[1] ?? Ge()), Ue++, () => {
			Ue === 1 && document.querySelectorAll("[data-radix-focus-guard]").forEach((e) => e.remove()), Ue--;
		};
	}, []);
}
function Ge() {
	let e = document.createElement("span");
	return e.setAttribute("data-radix-focus-guard", ""), e.tabIndex = 0, e.style.outline = "none", e.style.opacity = "0", e.style.position = "fixed", e.style.pointerEvents = "none", e;
}
//#endregion
//#region ../node_modules/.pnpm/tslib@2.8.1/node_modules/tslib/tslib.es6.mjs
var S = function() {
	return S = Object.assign || function(e) {
		for (var t, n = 1, r = arguments.length; n < r; n++) for (var i in t = arguments[n], t) Object.prototype.hasOwnProperty.call(t, i) && (e[i] = t[i]);
		return e;
	}, S.apply(this, arguments);
};
function Ke(e, t) {
	var n = {};
	for (var r in e) Object.prototype.hasOwnProperty.call(e, r) && t.indexOf(r) < 0 && (n[r] = e[r]);
	if (e != null && typeof Object.getOwnPropertySymbols == "function") for (var i = 0, r = Object.getOwnPropertySymbols(e); i < r.length; i++) t.indexOf(r[i]) < 0 && Object.prototype.propertyIsEnumerable.call(e, r[i]) && (n[r[i]] = e[r[i]]);
	return n;
}
function qe(e, t, n, r) {
	function i(e) {
		return e instanceof n ? e : new n(function(t) {
			t(e);
		});
	}
	return new (n ||= Promise)(function(n, a) {
		function o(e) {
			try {
				c(r.next(e));
			} catch (e) {
				a(e);
			}
		}
		function s(e) {
			try {
				c(r.throw(e));
			} catch (e) {
				a(e);
			}
		}
		function c(e) {
			e.done ? n(e.value) : i(e.value).then(o, s);
		}
		c((r = r.apply(e, t || [])).next());
	});
}
function Je(e, t, n) {
	if (n || arguments.length === 2) for (var r = 0, i = t.length, a; r < i; r++) (a || !(r in t)) && (a ||= Array.prototype.slice.call(t, 0, r), a[r] = t[r]);
	return e.concat(a || Array.prototype.slice.call(t));
}
//#endregion
//#region ../node_modules/.pnpm/react-remove-scroll-bar@2.3.8_@types+react@19.2.18_react@19.2.8/node_modules/react-remove-scroll-bar/dist/es2015/constants.js
var Ye = "right-scroll-bar-position", Xe = "width-before-scroll-bar", Ze = "with-scroll-bars-hidden", Qe = "--removed-body-scroll-bar-size";
//#endregion
//#region ../node_modules/.pnpm/use-callback-ref@1.3.3_@types+react@19.2.18_react@19.2.8/node_modules/use-callback-ref/dist/es2015/assignRef.js
function $e(e, t) {
	return typeof e == "function" ? e(t) : e && (e.current = t), e;
}
//#endregion
//#region ../node_modules/.pnpm/use-callback-ref@1.3.3_@types+react@19.2.18_react@19.2.8/node_modules/use-callback-ref/dist/es2015/useRef.js
function et(e, t) {
	var n = (0, c.useState)(function() {
		return {
			value: e,
			callback: t,
			facade: {
				get current() {
					return n.value;
				},
				set current(e) {
					var t = n.value;
					t !== e && (n.value = e, n.callback(e, t));
				}
			}
		};
	})[0];
	return n.callback = t, n.facade;
}
//#endregion
//#region ../node_modules/.pnpm/use-callback-ref@1.3.3_@types+react@19.2.18_react@19.2.8/node_modules/use-callback-ref/dist/es2015/useMergeRef.js
var tt = typeof window < "u" ? c.useLayoutEffect : c.useEffect, nt = /* @__PURE__ */ new WeakMap();
function rt(e, t) {
	var n = et(t || null, function(t) {
		return e.forEach(function(e) {
			return $e(e, t);
		});
	});
	return tt(function() {
		var t = nt.get(n);
		if (t) {
			var r = new Set(t), i = new Set(e), a = n.current;
			r.forEach(function(e) {
				i.has(e) || $e(e, null);
			}), i.forEach(function(e) {
				r.has(e) || $e(e, a);
			});
		}
		nt.set(n, e);
	}, [e]), n;
}
//#endregion
//#region ../node_modules/.pnpm/use-sidecar@1.1.3_@types+react@19.2.18_react@19.2.8/node_modules/use-sidecar/dist/es2015/medium.js
function it(e) {
	return e;
}
function at(e, t) {
	t === void 0 && (t = it);
	var n = [], r = !1;
	return {
		read: function() {
			if (r) throw Error("Sidecar: could not `read` from an `assigned` medium. `read` could be used only with `useMedium`.");
			return n.length ? n[n.length - 1] : e;
		},
		useMedium: function(e) {
			var i = t(e, r);
			return n.push(i), function() {
				n = n.filter(function(e) {
					return e !== i;
				});
			};
		},
		assignSyncMedium: function(e) {
			for (r = !0; n.length;) {
				var t = n;
				n = [], t.forEach(e);
			}
			n = {
				push: function(t) {
					return e(t);
				},
				filter: function() {
					return n;
				}
			};
		},
		assignMedium: function(e) {
			r = !0;
			var t = [];
			if (n.length) {
				var i = n;
				n = [], i.forEach(e), t = n;
			}
			var a = function() {
				var n = t;
				t = [], n.forEach(e);
			}, o = function() {
				return Promise.resolve().then(a);
			};
			o(), n = {
				push: function(e) {
					t.push(e), o();
				},
				filter: function(e) {
					return t = t.filter(e), n;
				}
			};
		}
	};
}
function ot(e) {
	e === void 0 && (e = {});
	var t = at(null);
	return t.options = S({
		async: !0,
		ssr: !1
	}, e), t;
}
//#endregion
//#region ../node_modules/.pnpm/use-sidecar@1.1.3_@types+react@19.2.18_react@19.2.8/node_modules/use-sidecar/dist/es2015/exports.js
var st = function(e) {
	var t = e.sideCar, n = Ke(e, ["sideCar"]);
	if (!t) throw Error("Sidecar: please provide `sideCar` property to import the right car");
	var r = t.read();
	if (!r) throw Error("Sidecar medium not found");
	return c.createElement(r, S({}, n));
};
st.isSideCarExport = !0;
function ct(e, t) {
	return e.useMedium(t), st;
}
//#endregion
//#region ../node_modules/.pnpm/react-remove-scroll@2.7.1_@types+react@19.2.18_react@19.2.8/node_modules/react-remove-scroll/dist/es2015/medium.js
var lt = ot(), ut = function() {}, dt = c.forwardRef(function(e, t) {
	var n = c.useRef(null), r = c.useState({
		onScrollCapture: ut,
		onWheelCapture: ut,
		onTouchMoveCapture: ut
	}), i = r[0], a = r[1], o = e.forwardProps, s = e.children, l = e.className, u = e.removeScrollBar, d = e.enabled, f = e.shards, p = e.sideCar, m = e.noRelative, h = e.noIsolation, g = e.inert, _ = e.allowPinchZoom, ee = e.as, te = ee === void 0 ? "div" : ee, ne = e.gapMode, re = Ke(e, [
		"forwardProps",
		"children",
		"className",
		"removeScrollBar",
		"enabled",
		"shards",
		"sideCar",
		"noRelative",
		"noIsolation",
		"inert",
		"allowPinchZoom",
		"as",
		"gapMode"
	]), ie = p, v = rt([n, t]), ae = S(S({}, re), i);
	return c.createElement(c.Fragment, null, d && c.createElement(ie, {
		sideCar: lt,
		removeScrollBar: u,
		shards: f,
		noRelative: m,
		noIsolation: h,
		inert: g,
		setCallbacks: a,
		allowPinchZoom: !!_,
		lockRef: n,
		gapMode: ne
	}), o ? c.cloneElement(c.Children.only(s), S(S({}, ae), { ref: v })) : c.createElement(te, S({}, ae, {
		className: l,
		ref: v
	}), s));
});
dt.defaultProps = {
	enabled: !0,
	removeScrollBar: !0,
	inert: !1
}, dt.classNames = {
	fullWidth: Xe,
	zeroRight: Ye
};
//#endregion
//#region ../node_modules/.pnpm/get-nonce@1.0.1/node_modules/get-nonce/dist/es2015/index.js
var ft = function() {
	if (typeof __webpack_nonce__ < "u") return __webpack_nonce__;
};
//#endregion
//#region ../node_modules/.pnpm/react-style-singleton@2.2.3_@types+react@19.2.18_react@19.2.8/node_modules/react-style-singleton/dist/es2015/singleton.js
function pt() {
	if (!document) return null;
	var e = document.createElement("style");
	e.type = "text/css";
	var t = ft();
	return t && e.setAttribute("nonce", t), e;
}
function mt(e, t) {
	e.styleSheet ? e.styleSheet.cssText = t : e.appendChild(document.createTextNode(t));
}
function ht(e) {
	(document.head || document.getElementsByTagName("head")[0]).appendChild(e);
}
var gt = function() {
	var e = 0, t = null;
	return {
		add: function(n) {
			e == 0 && (t = pt()) && (mt(t, n), ht(t)), e++;
		},
		remove: function() {
			e--, !e && t && (t.parentNode && t.parentNode.removeChild(t), t = null);
		}
	};
}, _t = function() {
	var e = gt();
	return function(t, n) {
		c.useEffect(function() {
			return e.add(t), function() {
				e.remove();
			};
		}, [t && n]);
	};
}, vt = function() {
	var e = _t();
	return function(t) {
		var n = t.styles, r = t.dynamic;
		return e(n, r), null;
	};
}, yt = {
	left: 0,
	top: 0,
	right: 0,
	gap: 0
}, bt = function(e) {
	return parseInt(e || "", 10) || 0;
}, xt = function(e) {
	var t = window.getComputedStyle(document.body), n = t[e === "padding" ? "paddingLeft" : "marginLeft"], r = t[e === "padding" ? "paddingTop" : "marginTop"], i = t[e === "padding" ? "paddingRight" : "marginRight"];
	return [
		bt(n),
		bt(r),
		bt(i)
	];
}, St = function(e) {
	if (e === void 0 && (e = "margin"), typeof window > "u") return yt;
	var t = xt(e), n = document.documentElement.clientWidth, r = window.innerWidth;
	return {
		left: t[0],
		top: t[1],
		right: t[2],
		gap: Math.max(0, r - n + t[2] - t[0])
	};
}, Ct = vt(), wt = "data-scroll-locked", Tt = function(e, t, n, r) {
	var i = e.left, a = e.top, o = e.right, s = e.gap;
	return n === void 0 && (n = "margin"), `
  .${Ze} {
   overflow: hidden ${r};
   padding-right: ${s}px ${r};
  }
  body[${wt}] {
    overflow: hidden ${r};
    overscroll-behavior: contain;
    ${[
		t && `position: relative ${r};`,
		n === "margin" && `
    padding-left: ${i}px;
    padding-top: ${a}px;
    padding-right: ${o}px;
    margin-left:0;
    margin-top:0;
    margin-right: ${s}px ${r};
    `,
		n === "padding" && `padding-right: ${s}px ${r};`
	].filter(Boolean).join("")}
  }
  
  .${Ye} {
    right: ${s}px ${r};
  }
  
  .${Xe} {
    margin-right: ${s}px ${r};
  }
  
  .${Ye} .${Ye} {
    right: 0 ${r};
  }
  
  .${Xe} .${Xe} {
    margin-right: 0 ${r};
  }
  
  body[${wt}] {
    ${Qe}: ${s}px;
  }
`;
}, Et = function() {
	var e = parseInt(document.body.getAttribute("data-scroll-locked") || "0", 10);
	return isFinite(e) ? e : 0;
}, Dt = function() {
	c.useEffect(function() {
		return document.body.setAttribute(wt, (Et() + 1).toString()), function() {
			var e = Et() - 1;
			e <= 0 ? document.body.removeAttribute(wt) : document.body.setAttribute(wt, e.toString());
		};
	}, []);
}, Ot = function(e) {
	var t = e.noRelative, n = e.noImportant, r = e.gapMode, i = r === void 0 ? "margin" : r;
	Dt();
	var a = c.useMemo(function() {
		return St(i);
	}, [i]);
	return c.createElement(Ct, { styles: Tt(a, !t, i, n ? "" : "!important") });
}, kt = !1;
if (typeof window < "u") try {
	var At = Object.defineProperty({}, "passive", { get: function() {
		return kt = !0, !0;
	} });
	window.addEventListener("test", At, At), window.removeEventListener("test", At, At);
} catch {
	kt = !1;
}
var C = kt ? { passive: !1 } : !1, jt = function(e) {
	return e.tagName === "TEXTAREA";
}, Mt = function(e, t) {
	if (!(e instanceof Element)) return !1;
	var n = window.getComputedStyle(e);
	return n[t] !== "hidden" && !(n.overflowY === n.overflowX && !jt(e) && n[t] === "visible");
}, Nt = function(e) {
	return Mt(e, "overflowY");
}, Pt = function(e) {
	return Mt(e, "overflowX");
}, Ft = function(e, t) {
	var n = t.ownerDocument, r = t;
	do {
		if (typeof ShadowRoot < "u" && r instanceof ShadowRoot && (r = r.host), Rt(e, r)) {
			var i = zt(e, r);
			if (i[1] > i[2]) return !0;
		}
		r = r.parentNode;
	} while (r && r !== n.body);
	return !1;
}, It = function(e) {
	return [
		e.scrollTop,
		e.scrollHeight,
		e.clientHeight
	];
}, Lt = function(e) {
	return [
		e.scrollLeft,
		e.scrollWidth,
		e.clientWidth
	];
}, Rt = function(e, t) {
	return e === "v" ? Nt(t) : Pt(t);
}, zt = function(e, t) {
	return e === "v" ? It(t) : Lt(t);
}, Bt = function(e, t) {
	return e === "h" && t === "rtl" ? -1 : 1;
}, Vt = function(e, t, n, r, i) {
	var a = Bt(e, window.getComputedStyle(t).direction), o = a * r, s = n.target, c = t.contains(s), l = !1, u = o > 0, d = 0, f = 0;
	do {
		if (!s) break;
		var p = zt(e, s), m = p[0], h = p[1] - p[2] - a * m;
		(m || h) && Rt(e, s) && (d += h, f += m);
		var g = s.parentNode;
		s = g && g.nodeType === Node.DOCUMENT_FRAGMENT_NODE ? g.host : g;
	} while (!c && s !== document.body || c && (t.contains(s) || t === s));
	return (u && (i && Math.abs(d) < 1 || !i && o > d) || !u && (i && Math.abs(f) < 1 || !i && -o > f)) && (l = !0), l;
}, Ht = function(e) {
	return "changedTouches" in e ? [e.changedTouches[0].clientX, e.changedTouches[0].clientY] : [0, 0];
}, Ut = function(e) {
	return [e.deltaX, e.deltaY];
}, Wt = function(e) {
	return e && "current" in e ? e.current : e;
}, Gt = function(e, t) {
	return e[0] === t[0] && e[1] === t[1];
}, Kt = function(e) {
	return `
  .block-interactivity-${e} {pointer-events: none;}
  .allow-interactivity-${e} {pointer-events: all;}
`;
}, qt = 0, w = [];
function Jt(e) {
	var t = c.useRef([]), n = c.useRef([0, 0]), r = c.useRef(), i = c.useState(qt++)[0], a = c.useState(vt)[0], o = c.useRef(e);
	c.useEffect(function() {
		o.current = e;
	}, [e]), c.useEffect(function() {
		if (e.inert) {
			document.body.classList.add(`block-interactivity-${i}`);
			var t = Je([e.lockRef.current], (e.shards || []).map(Wt), !0).filter(Boolean);
			return t.forEach(function(e) {
				return e.classList.add(`allow-interactivity-${i}`);
			}), function() {
				document.body.classList.remove(`block-interactivity-${i}`), t.forEach(function(e) {
					return e.classList.remove(`allow-interactivity-${i}`);
				});
			};
		}
	}, [
		e.inert,
		e.lockRef.current,
		e.shards
	]);
	var s = c.useCallback(function(e, t) {
		if ("touches" in e && e.touches.length === 2 || e.type === "wheel" && e.ctrlKey) return !o.current.allowPinchZoom;
		var i = Ht(e), a = n.current, s = "deltaX" in e ? e.deltaX : a[0] - i[0], c = "deltaY" in e ? e.deltaY : a[1] - i[1], l, u = e.target, d = Math.abs(s) > Math.abs(c) ? "h" : "v";
		if ("touches" in e && d === "h" && u.type === "range") return !1;
		var f = Ft(d, u);
		if (!f) return !0;
		if (f ? l = d : (l = d === "v" ? "h" : "v", f = Ft(d, u)), !f) return !1;
		if (!r.current && "changedTouches" in e && (s || c) && (r.current = l), !l) return !0;
		var p = r.current || l;
		return Vt(p, t, e, p === "h" ? s : c, !0);
	}, []), l = c.useCallback(function(e) {
		var n = e;
		if (!(!w.length || w[w.length - 1] !== a)) {
			var r = "deltaY" in n ? Ut(n) : Ht(n), i = t.current.filter(function(e) {
				return e.name === n.type && (e.target === n.target || n.target === e.shadowParent) && Gt(e.delta, r);
			})[0];
			if (i && i.should) {
				n.cancelable && n.preventDefault();
				return;
			}
			if (!i) {
				var c = (o.current.shards || []).map(Wt).filter(Boolean).filter(function(e) {
					return e.contains(n.target);
				});
				(c.length > 0 ? s(n, c[0]) : !o.current.noIsolation) && n.cancelable && n.preventDefault();
			}
		}
	}, []), u = c.useCallback(function(e, n, r, i) {
		var a = {
			name: e,
			delta: n,
			target: r,
			should: i,
			shadowParent: Yt(r)
		};
		t.current.push(a), setTimeout(function() {
			t.current = t.current.filter(function(e) {
				return e !== a;
			});
		}, 1);
	}, []), d = c.useCallback(function(e) {
		n.current = Ht(e), r.current = void 0;
	}, []), f = c.useCallback(function(t) {
		u(t.type, Ut(t), t.target, s(t, e.lockRef.current));
	}, []), p = c.useCallback(function(t) {
		u(t.type, Ht(t), t.target, s(t, e.lockRef.current));
	}, []);
	c.useEffect(function() {
		return w.push(a), e.setCallbacks({
			onScrollCapture: f,
			onWheelCapture: f,
			onTouchMoveCapture: p
		}), document.addEventListener("wheel", l, C), document.addEventListener("touchmove", l, C), document.addEventListener("touchstart", d, C), function() {
			w = w.filter(function(e) {
				return e !== a;
			}), document.removeEventListener("wheel", l, C), document.removeEventListener("touchmove", l, C), document.removeEventListener("touchstart", d, C);
		};
	}, []);
	var m = e.removeScrollBar, h = e.inert;
	return c.createElement(c.Fragment, null, h ? c.createElement(a, { styles: Kt(i) }) : null, m ? c.createElement(Ot, {
		noRelative: e.noRelative,
		gapMode: e.gapMode
	}) : null);
}
function Yt(e) {
	for (var t = null; e !== null;) e instanceof ShadowRoot && (t = e.host, e = e.host), e = e.parentNode;
	return t;
}
//#endregion
//#region ../node_modules/.pnpm/react-remove-scroll@2.7.1_@types+react@19.2.18_react@19.2.8/node_modules/react-remove-scroll/dist/es2015/sidecar.js
var Xt = ct(lt, Jt), Zt = c.forwardRef(function(e, t) {
	return c.createElement(dt, S({}, e, {
		ref: t,
		sideCar: Xt
	}));
});
Zt.classNames = dt.classNames;
//#endregion
//#region ../node_modules/.pnpm/aria-hidden@1.2.6/node_modules/aria-hidden/dist/es2015/index.js
var Qt = function(e) {
	return typeof document > "u" ? null : (Array.isArray(e) ? e[0] : e).ownerDocument.body;
}, T = /* @__PURE__ */ new WeakMap(), $t = /* @__PURE__ */ new WeakMap(), en = {}, tn = 0, nn = function(e) {
	return e && (e.host || nn(e.parentNode));
}, rn = function(e, t) {
	return t.map(function(t) {
		if (e.contains(t)) return t;
		var n = nn(t);
		return n && e.contains(n) ? n : (console.error("aria-hidden", t, "in not contained inside", e, ". Doing nothing"), null);
	}).filter(function(e) {
		return !!e;
	});
}, an = function(e, t, n, r) {
	var i = rn(t, Array.isArray(e) ? e : [e]);
	en[n] || (en[n] = /* @__PURE__ */ new WeakMap());
	var a = en[n], o = [], s = /* @__PURE__ */ new Set(), c = new Set(i), l = function(e) {
		!e || s.has(e) || (s.add(e), l(e.parentNode));
	};
	i.forEach(l);
	var u = function(e) {
		!e || c.has(e) || Array.prototype.forEach.call(e.children, function(e) {
			if (s.has(e)) u(e);
			else try {
				var t = e.getAttribute(r), i = t !== null && t !== "false", c = (T.get(e) || 0) + 1, l = (a.get(e) || 0) + 1;
				T.set(e, c), a.set(e, l), o.push(e), c === 1 && i && $t.set(e, !0), l === 1 && e.setAttribute(n, "true"), i || e.setAttribute(r, "true");
			} catch (t) {
				console.error("aria-hidden: cannot operate on ", e, t);
			}
		});
	};
	return u(t), s.clear(), tn++, function() {
		o.forEach(function(e) {
			var t = T.get(e) - 1, i = a.get(e) - 1;
			T.set(e, t), a.set(e, i), t || ($t.has(e) || e.removeAttribute(r), $t.delete(e)), i || e.removeAttribute(n);
		}), tn--, tn || (T = /* @__PURE__ */ new WeakMap(), T = /* @__PURE__ */ new WeakMap(), $t = /* @__PURE__ */ new WeakMap(), en = {});
	};
}, on = function(e, t, n) {
	n === void 0 && (n = "data-aria-hidden");
	var r = Array.from(Array.isArray(e) ? e : [e]), i = t || Qt(e);
	return i ? (r.push.apply(r, Array.from(i.querySelectorAll("[aria-live], script"))), an(r, i, n, "aria-hidden")) : function() {
		return null;
	};
}, sn = "Dialog", [cn, ln] = m(sn), [un, E] = cn(sn), dn = (e) => {
	let { __scopeDialog: t, children: n, open: r, defaultOpen: i, onOpenChange: a, modal: o = !0 } = e, s = c.useRef(null), l = c.useRef(null), [d, f] = te({
		prop: r,
		defaultProp: i ?? !1,
		onChange: a,
		caller: sn
	});
	return /* @__PURE__ */ (0, u.jsx)(un, {
		scope: t,
		triggerRef: s,
		contentRef: l,
		contentId: le(),
		titleId: le(),
		descriptionId: le(),
		open: d,
		onOpenChange: f,
		onOpenToggle: c.useCallback(() => f((e) => !e), [f]),
		modal: o,
		children: n
	});
};
dn.displayName = sn;
var fn = "DialogTrigger", pn = c.forwardRef((e, t) => {
	let { __scopeDialog: r, ...i } = e, a = E(fn, r), o = n(t, a.triggerRef);
	return /* @__PURE__ */ (0, u.jsx)(d.button, {
		type: "button",
		"aria-haspopup": "dialog",
		"aria-expanded": a.open,
		"aria-controls": a.contentId,
		"data-state": Mn(a.open),
		...i,
		ref: o,
		onClick: g(e.onClick, a.onOpenToggle)
	});
});
pn.displayName = fn;
var mn = "DialogPortal", [hn, gn] = cn(mn, { forceMount: void 0 }), _n = (e) => {
	let { __scopeDialog: t, forceMount: n, children: r, container: i } = e, a = E(mn, t);
	return /* @__PURE__ */ (0, u.jsx)(hn, {
		scope: t,
		forceMount: n,
		children: c.Children.map(r, (e) => /* @__PURE__ */ (0, u.jsx)(v, {
			present: n || a.open,
			children: /* @__PURE__ */ (0, u.jsx)(He, {
				asChild: !0,
				container: i,
				children: e
			})
		}))
	});
};
_n.displayName = mn;
var vn = "DialogOverlay", yn = c.forwardRef((e, t) => {
	let n = gn(vn, e.__scopeDialog), { forceMount: r = n.forceMount, ...i } = e, a = E(vn, e.__scopeDialog);
	return a.modal ? /* @__PURE__ */ (0, u.jsx)(v, {
		present: r || a.open,
		children: /* @__PURE__ */ (0, u.jsx)(xn, {
			...i,
			ref: t
		})
	}) : null;
});
yn.displayName = vn;
var bn = r("DialogOverlay.RemoveScroll"), xn = c.forwardRef((e, t) => {
	let { __scopeDialog: n, ...r } = e, i = E(vn, n);
	return /* @__PURE__ */ (0, u.jsx)(Zt, {
		as: bn,
		allowPinchZoom: !0,
		shards: [i.contentRef],
		children: /* @__PURE__ */ (0, u.jsx)(d.div, {
			"data-state": Mn(i.open),
			...r,
			ref: t,
			style: {
				pointerEvents: "auto",
				...r.style
			}
		})
	});
}), D = "DialogContent", Sn = c.forwardRef((e, t) => {
	let n = gn(D, e.__scopeDialog), { forceMount: r = n.forceMount, ...i } = e, a = E(D, e.__scopeDialog);
	return /* @__PURE__ */ (0, u.jsx)(v, {
		present: r || a.open,
		children: a.modal ? /* @__PURE__ */ (0, u.jsx)(Cn, {
			...i,
			ref: t
		}) : /* @__PURE__ */ (0, u.jsx)(wn, {
			...i,
			ref: t
		})
	});
});
Sn.displayName = D;
var Cn = c.forwardRef((e, t) => {
	let r = E(D, e.__scopeDialog), i = c.useRef(null), a = n(t, r.contentRef, i);
	return c.useEffect(() => {
		let e = i.current;
		if (e) return on(e);
	}, []), /* @__PURE__ */ (0, u.jsx)(Tn, {
		...e,
		ref: a,
		trapFocus: r.open,
		disableOutsidePointerEvents: !0,
		onCloseAutoFocus: g(e.onCloseAutoFocus, (e) => {
			e.preventDefault(), r.triggerRef.current?.focus();
		}),
		onPointerDownOutside: g(e.onPointerDownOutside, (e) => {
			let t = e.detail.originalEvent, n = t.button === 0 && t.ctrlKey === !0;
			(t.button === 2 || n) && e.preventDefault();
		}),
		onFocusOutside: g(e.onFocusOutside, (e) => e.preventDefault())
	});
}), wn = c.forwardRef((e, t) => {
	let n = E(D, e.__scopeDialog), r = c.useRef(!1), i = c.useRef(!1);
	return /* @__PURE__ */ (0, u.jsx)(Tn, {
		...e,
		ref: t,
		trapFocus: !1,
		disableOutsidePointerEvents: !1,
		onCloseAutoFocus: (t) => {
			e.onCloseAutoFocus?.(t), t.defaultPrevented || (r.current || n.triggerRef.current?.focus(), t.preventDefault()), r.current = !1, i.current = !1;
		},
		onInteractOutside: (t) => {
			e.onInteractOutside?.(t), t.defaultPrevented || (r.current = !0, t.detail.originalEvent.type === "pointerdown" && (i.current = !0));
			let a = t.target;
			n.triggerRef.current?.contains(a) && t.preventDefault(), t.detail.originalEvent.type === "focusin" && i.current && t.preventDefault();
		}
	});
}), Tn = c.forwardRef((e, t) => {
	let { __scopeDialog: r, trapFocus: i, onOpenAutoFocus: a, onCloseAutoFocus: o, ...s } = e, l = E(D, r), d = c.useRef(null), f = n(t, d);
	return We(), /* @__PURE__ */ (0, u.jsxs)(u.Fragment, { children: [/* @__PURE__ */ (0, u.jsx)(Ae, {
		asChild: !0,
		loop: !0,
		trapped: i,
		onMountAutoFocus: a,
		onUnmountAutoFocus: o,
		children: /* @__PURE__ */ (0, u.jsx)(_e, {
			role: "dialog",
			id: l.contentId,
			"aria-describedby": l.descriptionId,
			"aria-labelledby": l.titleId,
			"data-state": Mn(l.open),
			...s,
			ref: f,
			onDismiss: () => l.onOpenChange(!1)
		})
	}), /* @__PURE__ */ (0, u.jsxs)(u.Fragment, { children: [/* @__PURE__ */ (0, u.jsx)(In, { titleId: l.titleId }), /* @__PURE__ */ (0, u.jsx)(Rn, {
		contentRef: d,
		descriptionId: l.descriptionId
	})] })] });
}), En = "DialogTitle", Dn = c.forwardRef((e, t) => {
	let { __scopeDialog: n, ...r } = e, i = E(En, n);
	return /* @__PURE__ */ (0, u.jsx)(d.h2, {
		id: i.titleId,
		...r,
		ref: t
	});
});
Dn.displayName = En;
var On = "DialogDescription", kn = c.forwardRef((e, t) => {
	let { __scopeDialog: n, ...r } = e, i = E(On, n);
	return /* @__PURE__ */ (0, u.jsx)(d.p, {
		id: i.descriptionId,
		...r,
		ref: t
	});
});
kn.displayName = On;
var An = "DialogClose", jn = c.forwardRef((e, t) => {
	let { __scopeDialog: n, ...r } = e, i = E(An, n);
	return /* @__PURE__ */ (0, u.jsx)(d.button, {
		type: "button",
		...r,
		ref: t,
		onClick: g(e.onClick, () => i.onOpenChange(!1))
	});
});
jn.displayName = An;
function Mn(e) {
	return e ? "open" : "closed";
}
var Nn = "DialogTitleWarning", [Pn, Fn] = p(Nn, {
	contentName: D,
	titleName: En,
	docsSlug: "dialog"
}), In = ({ titleId: e }) => {
	let t = Fn(Nn), n = `\`${t.contentName}\` requires a \`${t.titleName}\` for the component to be accessible for screen reader users.

If you want to hide the \`${t.titleName}\`, you can wrap it with our VisuallyHidden component.

For more information, see https://radix-ui.com/primitives/docs/components/${t.docsSlug}`;
	return c.useEffect(() => {
		e && (document.getElementById(e) || console.error(n));
	}, [n, e]), null;
}, Ln = "DialogDescriptionWarning", Rn = ({ contentRef: e, descriptionId: t }) => {
	let n = `Warning: Missing \`Description\` or \`aria-describedby={undefined}\` for {${Fn(Ln).contentName}}.`;
	return c.useEffect(() => {
		let r = e.current?.getAttribute("aria-describedby");
		t && r && (document.getElementById(t) || console.warn(n));
	}, [
		n,
		e,
		t
	]), null;
}, zn = dn, Bn = pn, Vn = _n, Hn = yn, Un = Sn, Wn = Dn, Gn = kn, Kn = jn, O = a(), qn = { display: "contents" }, Jn = c.forwardRef((e, t) => {
	let n = (0, O.c)(3), { children: r } = e, i;
	return n[0] !== r || n[1] !== t ? (i = /* @__PURE__ */ (0, u.jsx)("div", {
		ref: t,
		className: "marimo",
		style: qn,
		children: r
	}), n[0] = r, n[1] = t, n[2] = i) : i = n[2], i;
});
Jn.displayName = "StyleNamespace";
//#endregion
//#region src/core/vscode/is-in-vscode.ts
function Yn() {
	return document.querySelector("[data-vscode-theme-kind]") !== null;
}
//#endregion
//#region src/components/ui/fullscreen.tsx
var Xn = "[data-vscode-output-container]", Zn = Yn() ? 0 : 30;
function Qn() {
	let e = (0, O.c)(1), [n, r] = (0, c.useState)(document.fullscreenElement), i;
	return e[0] === Symbol.for("react.memo_cache_sentinel") ? (i = () => {
		r(document.fullscreenElement);
	}, e[0] = i) : i = e[0], t(document, "fullscreenchange", i), n;
}
var $n = /* @__PURE__ */ new Set();
function er() {
	for (let e of $n) e();
}
function tr(e) {
	return $n.size === 0 && document.addEventListener("fullscreenchange", er), $n.add(e), () => {
		$n.delete(e), $n.size === 0 && document.removeEventListener("fullscreenchange", er);
	};
}
function nr(e) {
	let t = (0, O.c)(2), n;
	return t[0] === e ? n = t[1] : (n = () => {
		let t = document.fullscreenElement;
		return t !== null && t === e.current;
	}, t[0] = e, t[1] = n), (0, c.useSyncExternalStore)(tr, n);
}
function rr(e) {
	let t = (t) => {
		let n = (0, O.c)(6), [r, i] = c.useState(null), a = c.useRef(null), o, s;
		n[0] === Symbol.for("react.memo_cache_sentinel") ? (o = () => {
			if (!a.current) return;
			let e = ar(a.current, Xn);
			i(e);
		}, s = [], n[0] = o, n[1] = s) : (o = n[0], s = n[1]), c.useLayoutEffect(o, s);
		let l;
		n[2] === Symbol.for("react.memo_cache_sentinel") ? (l = /* @__PURE__ */ (0, u.jsx)("div", {
			ref: a,
			className: "contents invisible"
		}), n[2] = l) : l = n[2];
		let d;
		return n[3] !== r || n[4] !== t ? (d = /* @__PURE__ */ (0, u.jsxs)(u.Fragment, { children: [l, /* @__PURE__ */ (0, u.jsx)(e, {
			...t,
			container: r
		})] }), n[3] = r, n[4] = t, n[5] = d) : d = n[5], d;
	}, n = (n) => {
		let r = (0, O.c)(7), i = Qn();
		if (Yn()) {
			let e;
			return r[0] === n ? e = r[1] : (e = /* @__PURE__ */ (0, u.jsx)(t, { ...n }), r[0] = n, r[1] = e), e;
		}
		if (!i) {
			let t;
			return r[2] === n ? t = r[3] : (t = /* @__PURE__ */ (0, u.jsx)(e, { ...n }), r[2] = n, r[3] = t), t;
		}
		let a;
		return r[4] !== i || r[5] !== n ? (a = /* @__PURE__ */ (0, u.jsx)(e, {
			...n,
			container: i
		}), r[4] = i, r[5] = n, r[6] = a) : a = r[6], a;
	};
	return n.displayName = e.displayName, n;
}
function ir(e) {
	let t = (t) => {
		let n = (0, O.c)(6), [r, i] = c.useState(null), a = c.useRef(null), o, s;
		n[0] === Symbol.for("react.memo_cache_sentinel") ? (o = () => {
			if (!a.current) return;
			let e = ar(a.current, Xn);
			i(e);
		}, s = [], n[0] = o, n[1] = s) : (o = n[0], s = n[1]), c.useLayoutEffect(o, s);
		let l;
		n[2] === Symbol.for("react.memo_cache_sentinel") ? (l = /* @__PURE__ */ (0, u.jsx)("div", {
			ref: a,
			className: "contents invisible"
		}), n[2] = l) : l = n[2];
		let d;
		return n[3] !== r || n[4] !== t ? (d = /* @__PURE__ */ (0, u.jsxs)(u.Fragment, { children: [l, /* @__PURE__ */ (0, u.jsx)(e, {
			...t,
			collisionBoundary: r
		})] }), n[3] = r, n[4] = t, n[5] = d) : d = n[5], d;
	}, n = (n) => {
		let r = (0, O.c)(4);
		if (Yn()) {
			let e;
			return r[0] === n ? e = r[1] : (e = /* @__PURE__ */ (0, u.jsx)(t, { ...n }), r[0] = n, r[1] = e), e;
		}
		let i;
		return r[2] === n ? i = r[3] : (i = /* @__PURE__ */ (0, u.jsx)(e, { ...n }), r[2] = n, r[3] = i), i;
	};
	return n.displayName = e.displayName, n;
}
function ar(e, t) {
	let n = e;
	for (; n;) {
		let e = n.closest(t);
		if (e) return e;
		let r = n.getRootNode();
		if (n = r instanceof ShadowRoot ? r.host : n.parentElement, n === r) break;
	}
	return null;
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/util.js
function or(e) {
	let t = Object.values(e).filter((e) => typeof e == "number");
	return Object.entries(e).filter(([e, n]) => t.indexOf(+e) === -1).map(([e, t]) => t);
}
function sr(e, t = "|") {
	return e.map((e) => Sr(e)).join(t);
}
function cr(e, t) {
	return typeof t == "bigint" ? t.toString() : t;
}
function lr(e) {
	return { get value() {
		{
			let t = e();
			return Object.defineProperty(this, "value", { value: t }), t;
		}
	} };
}
function ur(e) {
	return e == null;
}
function dr(e) {
	let t = +!!e.startsWith("^"), n = e.endsWith("$") ? e.length - 1 : e.length;
	return e.slice(t, n);
}
function fr(e, t) {
	let n = e / t, r = Math.round(n), i = 4 * 2 ** -52 * Math.max(Math.abs(n), 1);
	return Math.abs(n - r) < i ? 0 : n - r;
}
var pr = /* @__PURE__*/ Symbol("evaluating");
function mr(e, t, n) {
	let r;
	Object.defineProperty(e, t, {
		get() {
			if (r !== pr) return r === void 0 && (r = pr, r = n()), r;
		},
		set(n) {
			Object.defineProperty(e, t, { value: n });
		},
		configurable: !0
	});
}
function k(e, t, n) {
	Object.defineProperty(e, t, {
		value: n,
		writable: !0,
		enumerable: !0,
		configurable: !0
	});
}
function A(...e) {
	let t = {};
	for (let n of e) {
		let e = Object.getOwnPropertyDescriptors(n);
		Object.assign(t, e);
	}
	return Object.defineProperties({}, t);
}
function hr(e) {
	return JSON.stringify(e);
}
function gr(e) {
	return e.toLowerCase().trim().replace(/[^\w\s-]/g, "").replace(/[\s_-]+/g, "-").replace(/^-+|-+$/g, "");
}
var _r = "captureStackTrace" in Error ? Error.captureStackTrace : (...e) => {};
function vr(e) {
	return typeof e == "object" && !!e && !Array.isArray(e);
}
var yr = /* @__PURE__*/ lr(() => {
	if (U.jitless || typeof navigator < "u" && navigator?.userAgent?.includes("Cloudflare")) return !1;
	try {
		return Function(""), !0;
	} catch {
		return !1;
	}
});
function j(e) {
	if (vr(e) === !1) return !1;
	let t = e.constructor;
	if (t === void 0 || typeof t != "function") return !0;
	let n = t.prototype;
	return vr(n) !== !1 && Object.prototype.hasOwnProperty.call(n, "isPrototypeOf") !== !1;
}
function br(e) {
	return j(e) ? { ...e } : Array.isArray(e) ? [...e] : e instanceof Map ? new Map(e) : e instanceof Set ? new Set(e) : e;
}
var xr = /* @__PURE__*/ new Set([
	"string",
	"number",
	"symbol"
]);
function M(e) {
	return e.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
}
function N(e, t, n) {
	let r = new e._zod.constr(t ?? e._zod.def);
	return (!t || n?.parent) && (r._zod.parent = e), r;
}
function P(e) {
	let t = e;
	if (!t) return {};
	if (typeof t == "string") return { error: () => t };
	if (t?.message !== void 0) {
		if (t?.error !== void 0) throw Error("Cannot specify both `message` and `error` params");
		t.error = t.message;
	}
	return delete t.message, typeof t.error == "string" ? {
		...t,
		error: () => t.error
	} : t;
}
function Sr(e) {
	return typeof e == "bigint" ? e.toString() + "n" : typeof e == "string" ? `"${e}"` : `${e}`;
}
function Cr(e) {
	return Object.keys(e).filter((t) => e[t]._zod.optin !== void 0 && e[t]._zod.optout === "optional");
}
var wr = {
	safeint: [-(2 ** 53 - 1), 2 ** 53 - 1],
	int32: [-2147483648, 2147483647],
	uint32: [0, 4294967295],
	float32: [-34028234663852886e22, 34028234663852886e22],
	float64: [-Number.MAX_VALUE, Number.MAX_VALUE]
};
function Tr(e, t) {
	let n = e._zod.def, r = n.checks;
	if (r && r.length > 0) throw Error(".pick() cannot be used on object schemas containing refinements");
	return N(e, A(e._zod.def, {
		get shape() {
			let e = {};
			for (let r of Reflect.ownKeys(t)) {
				if (!Object.prototype.hasOwnProperty.call(n.shape, r)) throw Error(`Unrecognized key: "${String(r)}"`);
				t[r] && k(e, r, n.shape[r]);
			}
			return k(this, "shape", e), e;
		},
		checks: []
	}));
}
function Er(e, t) {
	let n = e._zod.def, r = n.checks;
	if (r && r.length > 0) throw Error(".omit() cannot be used on object schemas containing refinements");
	return N(e, A(e._zod.def, {
		get shape() {
			let r = { ...e._zod.def.shape };
			for (let e of Reflect.ownKeys(t)) {
				if (!Object.prototype.hasOwnProperty.call(n.shape, e)) throw Error(`Unrecognized key: "${String(e)}"`);
				t[e] && delete r[e];
			}
			return k(this, "shape", r), r;
		},
		checks: []
	}));
}
function Dr(e, t) {
	if (!j(t)) throw Error("Invalid input to extend: expected a plain object");
	let n = e._zod.def.checks;
	if (n && n.length > 0) {
		let n = e._zod.def.shape;
		for (let e of Reflect.ownKeys(t)) if (Object.getOwnPropertyDescriptor(n, e) !== void 0) throw Error("Cannot overwrite keys on object schemas containing refinements. Use `.safeExtend()` instead.");
	}
	return N(e, A(e._zod.def, { get shape() {
		let n = {
			...e._zod.def.shape,
			...t
		};
		return k(this, "shape", n), n;
	} }));
}
function Or(e, t) {
	if (!j(t)) throw Error("Invalid input to safeExtend: expected a plain object");
	return N(e, A(e._zod.def, { get shape() {
		let n = {
			...e._zod.def.shape,
			...t
		};
		return k(this, "shape", n), n;
	} }));
}
function kr(e, t) {
	if (!t?._zod?.def) throw Error("Invalid input to merge: expected an object schema. To merge a plain shape, use `.extend()`.");
	if (e._zod.def.checks?.length) throw Error(".merge() cannot be used on object schemas containing refinements. Use .safeExtend() instead.");
	return N(e, A(e._zod.def, {
		get shape() {
			let n = {
				...e._zod.def.shape,
				...t._zod.def.shape
			};
			return k(this, "shape", n), n;
		},
		get catchall() {
			return t._zod.def.catchall;
		},
		checks: t._zod.def.checks ?? []
	}));
}
function Ar(e, t, n, r = "partial") {
	let i = t._zod.def.checks;
	if (i && i.length > 0) throw Error(`.${r}() cannot be used on object schemas containing refinements`);
	return N(t, A(t._zod.def, {
		get shape() {
			let r = t._zod.def.shape, i = { ...r };
			if (n) for (let t of Reflect.ownKeys(n)) {
				if (!Object.prototype.hasOwnProperty.call(r, t)) throw Error(`Unrecognized key: "${String(t)}"`);
				n[t] && (i[t] = e ? new e({
					type: "optional",
					innerType: r[t]
				}) : r[t]);
			}
			else for (let t of Reflect.ownKeys(r)) i[t] = e ? new e({
				type: "optional",
				innerType: r[t]
			}) : r[t];
			return k(this, "shape", i), i;
		},
		checks: []
	}));
}
function jr(e, t, n) {
	return N(t, A(t._zod.def, { get shape() {
		let r = t._zod.def.shape, i = { ...r };
		if (n) for (let t of Reflect.ownKeys(n)) {
			if (!Object.prototype.hasOwnProperty.call(i, t)) throw Error(`Unrecognized key: "${String(t)}"`);
			n[t] && (i[t] = new e({
				type: "nonoptional",
				innerType: r[t]
			}));
		}
		else for (let t of Reflect.ownKeys(r)) i[t] = new e({
			type: "nonoptional",
			innerType: r[t]
		});
		return k(this, "shape", i), i;
	} }));
}
function F(e, t = 0) {
	if (e.aborted === !0) return !0;
	for (let n = t; n < e.issues.length; n++) if (e.issues[n]?.continue !== !0) return !0;
	return !1;
}
function Mr(e, t = 0) {
	if (e.aborted === !0) return !0;
	for (let n = t; n < e.issues.length; n++) if (e.issues[n]?.continue === !1) return !0;
	return !1;
}
function I(e, t) {
	return t.map((t) => {
		var n;
		return (n = t).path ?? (n.path = []), t.path.unshift(e), t;
	});
}
function Nr(e) {
	return typeof e == "string" ? e : e?.message;
}
function Pr(e, t, n) {
	var r;
	for (let i = t; i < e.length; i++) (r = e[i]).schema ?? (r.schema = n);
}
function L(e, t, n) {
	var r;
	let i = e.inst?._zod?.traits;
	i?.has("$ZodType") && (i.has("$ZodCheck") ? (r = e).schema ?? (r.schema = e.inst) : e.schema = e.inst);
	let a = e.schema === e.inst ? void 0 : e.schema?._zod.def?.error, o = e.message ? e.message : Nr(e.inst?._zod.def?.error?.(e)) ?? Nr(a?.(e)) ?? Nr(t?.error?.(e)) ?? Nr(n.customError?.(e)) ?? Nr(n.localeError?.(e)) ?? "Invalid input", { inst: s, schema: c, continue: l, input: u, ...d } = e;
	return d.path ??= [], d.message = o, t?.reportInput && (d.input = u), d;
}
var Fr = /[\uD800-\uDBFF]/;
function Ir(e) {
	let t = e.length;
	if (!Fr.test(e)) return t;
	let n = t;
	for (let r = 0; r < t - 1; r++) (e.charCodeAt(r) & 64512) == 55296 && (e.charCodeAt(r + 1) & 64512) == 56320 && (n--, r++);
	return n;
}
function Lr(e) {
	return Array.isArray(e) ? "array" : typeof e == "string" ? "string" : "unknown";
}
function Rr(e) {
	let t = typeof e;
	switch (t) {
		case "number": return Number.isNaN(e) ? "nan" : "number";
		case "object": {
			if (e === null) return "null";
			if (Array.isArray(e)) return "array";
			let t = e;
			if (t && Object.getPrototypeOf(t) !== Object.prototype && "constructor" in t && t.constructor) return t.constructor.name;
		}
	}
	return t;
}
function zr(...e) {
	let [t, n, r] = e;
	return typeof t == "string" ? {
		message: t,
		code: "custom",
		input: n,
		inst: r
	} : { ...t };
}
function Br(e, t) {
	for (let n in t) {
		let r = Object.getOwnPropertyDescriptor(t, n);
		r.get ? Object.defineProperty(e, n, {
			...r,
			enumerable: !1
		}) : Hr(e, n, r.value);
	}
}
function R(e, t, n, r = !0) {
	return Object.defineProperty(e, t, {
		configurable: !0,
		writable: !0,
		enumerable: r,
		value: n
	}), n;
}
function Vr(e, t, n) {
	return R(e, t, n, !1);
}
function Hr(e, t, n) {
	Object.defineProperty(e, t, {
		configurable: !0,
		get() {
			return this == null ? n : R(this, t, n.bind(this));
		},
		set(e) {
			R(this, t, e);
		}
	});
}
function Ur(e, t) {
	let n = Object.getPrototypeOf(e);
	return t in n ? void 0 : n;
}
var Wr, z = !1, Gr = {
	configurable: !0,
	get() {
		z = !0;
	}
};
function B(e, t, n) {
	let r = Object.getPrototypeOf(e._zod);
	if (t in r && Wr !== e._zod) {
		Wr = void 0;
		return;
	}
	Wr = e._zod, Object.defineProperty(r, t, {
		configurable: !0,
		get() {
			Object.defineProperty(this, t, Gr);
			let e = z;
			z = !1;
			try {
				let r = n(this);
				return z ? delete this[t] : Object.defineProperty(this, t, {
					configurable: !0,
					writable: !0,
					value: r
				}), z ||= e, r;
			} catch (n) {
				throw delete this[t], z ||= e, n;
			}
		},
		set(e) {
			Object.defineProperty(this, t, {
				configurable: !0,
				writable: !0,
				value: e
			});
		}
	});
}
function Kr(e, t, n, r) {
	let i = Ur(e, t);
	i && Object.defineProperty(i, t, {
		configurable: !0,
		get() {
			let e = {
				configurable: !0,
				writable: !0,
				enumerable: r,
				value: void 0
			};
			return Object.defineProperty(this, t, e), e.value = n(this), Object.defineProperty(this, t, e), e.value;
		},
		set(e) {
			Object.defineProperty(this, t, {
				configurable: !0,
				writable: !0,
				enumerable: r,
				value: e
			});
		}
	});
}
var qr = "~constantCatch";
function Jr(e) {
	let t = () => e;
	return t[qr] = !0, t;
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/core.js
var Yr, Xr = {
	value: void 0,
	enumerable: !1
}, Zr = "captureStackTrace" in Error ? Error : null;
function Qr(e) {
	let t = Zr;
	if (t) {
		let n = t.stackTraceLimit;
		if (typeof n == "number") {
			try {
				t.stackTraceLimit = 0;
			} catch {
				return Zr = null, new e();
			}
			try {
				return new e();
			} finally {
				t.stackTraceLimit = n;
			}
		}
	}
	return new e();
}
function V(e, t, n, r) {
	let i = {};
	function a(e) {
		this.def = e, this.constr = d, this.traits = /* @__PURE__ */ new Set();
	}
	a.prototype = i;
	let o = n, s = o && /* @__PURE__ */ new WeakSet();
	function c(n, r) {
		if (!n._zod) {
			Xr.value = new a(r);
			try {
				Object.defineProperty(n, "_zod", Xr);
			} finally {
				Xr.value = void 0;
			}
		}
		if (n._zod.traits.has(e)) return;
		if (n._zod.traits.add(e), t(n, r), s) {
			let e = Object.getPrototypeOf(n), t = n._zod.constr.prototype, r = e;
			for (; r && r !== t;) r = Object.getPrototypeOf(r);
			let i = r ?? e;
			s.has(i) || (s.add(i), Br(i, o));
		}
		let i = d.prototype;
		for (let e in i) Object.prototype.hasOwnProperty.call(i, e) && (e in n || (n[e] = i[e].bind(n)));
	}
	let l = r?.Parent ?? Object;
	class u extends l {}
	Object.defineProperty(u, "name", { value: e });
	function d(e) {
		let t = r?.Parent ? Qr(u) : this;
		c(t, e);
		let n = t._zod.deferred;
		if (n) {
			for (let e of n) e();
			t._zod.deferred = void 0;
		}
		let i = globalThis.__zod_globalConfig?.postProcessor;
		return i && i(t), t;
	}
	return Object.defineProperty(d, "init", { value: c }), Object.defineProperty(d, Symbol.hasInstance, { value: (t) => r?.Parent && t instanceof r.Parent ? !0 : t?._zod?.traits?.has(e) }), Object.defineProperty(d, "name", { value: e }), d;
}
var H = class extends Error {
	constructor() {
		super("Encountered Promise during synchronous parse. Use .parseAsync() instead.");
	}
}, $r = class extends Error {
	constructor(e) {
		super(`Encountered unidirectional transform during encode: ${e}`), this.name = "ZodEncodeError";
	}
};
(Yr = globalThis).__zod_globalConfig ?? (Yr.__zod_globalConfig = {});
var U = globalThis.__zod_globalConfig;
function W(e) {
	return e && Object.assign(U, e), U;
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/errors.js
function ei() {
	let e = this._zod;
	return e.message ??= JSON.stringify(e.def, cr, 2), e.message;
}
function ti(e) {
	this._zod.message = e;
}
var ni = {
	get: ei,
	set: ti,
	enumerable: !0,
	configurable: !0
}, ri = {
	value: void 0,
	enumerable: !1
}, ii = {
	value: void 0,
	enumerable: !1
}, ai = /* @__PURE__ */ new WeakSet([Object.prototype, Error.prototype]), oi = (e, t) => {
	e.name = "$ZodError", ri.value = e._zod, Object.defineProperty(e, "_zod", ri), ii.value = t, Object.defineProperty(e, "issues", ii), ri.value = void 0, ii.value = void 0, Object.defineProperty(e, "message", ni);
	let n = Object.getPrototypeOf(e);
	ai.has(n) || (ai.add(n), Object.defineProperty(n, "toString", {
		configurable: !0,
		enumerable: !1,
		get() {
			let e = () => this.message;
			return Object.defineProperty(this, "toString", {
				value: e,
				configurable: !0,
				writable: !0
			}), e;
		},
		set(e) {
			Object.defineProperty(this, "toString", {
				value: e,
				configurable: !0,
				writable: !0
			});
		}
	}));
}, si = V("$ZodError", oi), ci = V("$ZodError", oi, void 0, { Parent: Error });
function li(e, t, n) {
	return Object.prototype.hasOwnProperty.call(e, t) || (t === "__proto__" ? Object.defineProperty(e, t, {
		value: n(),
		writable: !0,
		enumerable: !0,
		configurable: !0
	}) : e[t] = n()), e[t];
}
function ui(e, t = (e) => e.message) {
	let n = {}, r = [];
	for (let i of e.issues) i.path.length > 0 ? li(n, i.path[0], () => []).push(t(i)) : r.push(t(i));
	return {
		formErrors: r,
		fieldErrors: n
	};
}
function di(e, t = (e) => e.message) {
	let n = { _errors: [] }, r = (e, i = []) => {
		for (let a of e.issues) if (a.code === "invalid_union" && a.errors.length) a.errors.map((e) => r({ issues: e }, [...i, ...a.path]));
		else if (a.code === "invalid_key") r({ issues: a.issues }, [...i, ...a.path]);
		else if (a.code === "invalid_element") r({ issues: a.issues }, [...i, ...a.path]);
		else {
			let e = [...i, ...a.path];
			if (e.length === 0) n._errors.push(t(a));
			else {
				let r = n, i = 0;
				for (; i < e.length;) {
					let n = e[i], o = i === e.length - 1;
					if (n === "_errors") {
						o && r._errors.push(t(a)), i++;
						continue;
					}
					Object.prototype.hasOwnProperty.call(r, n) || Object.defineProperty(r, n, {
						value: { _errors: [] },
						enumerable: !0,
						writable: !0,
						configurable: !0
					});
					let s = r[n];
					o && s._errors.push(t(a)), r = s, i++;
				}
			}
		}
	};
	return r(e), n;
}
function fi(e) {
	let t = [], n = e.map((e) => typeof e == "object" ? e.key : e);
	for (let e of n) typeof e == "number" ? t.push(`[${e}]`) : typeof e == "symbol" ? t.push(`[${JSON.stringify(String(e))}]`) : /[^\w$]/.test(e) ? t.push(`[${JSON.stringify(e)}]`) : (t.length && t.push("."), t.push(e));
	return t.join("");
}
function pi(e) {
	let t = [], n = [...e.issues].sort((e, t) => (e.path ?? []).length - (t.path ?? []).length);
	for (let e of n) t.push(`✖ ${e.message}`), e.path?.length && t.push(`  → at ${fi(e.path)}`);
	return t.join("\n");
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/parse.js
function mi(e, t) {
	return {
		callee: t?.callee ?? e,
		Err: t?.Err
	};
}
var hi = (e) => {
	let t = (n, r, i, a) => {
		let o = i ? {
			...i,
			async: !1
		} : { async: !1 }, s = n._zod.run({
			value: r,
			issues: []
		}, o);
		if (s instanceof Promise) throw new H();
		if (s.issues.length) {
			let n = new ((a?.Err) ?? e)(s.issues.map((e) => L(e, o, W())));
			throw _r(n, a?.callee ?? t), n;
		}
		return s.value;
	};
	return t;
}, gi = (e) => {
	let t = async (n, r, i, a) => {
		let o = i ? {
			...i,
			async: !0
		} : { async: !0 }, s = n._zod.run({
			value: r,
			issues: []
		}, o);
		if (s instanceof Promise && (s = await s), s.issues.length) {
			let n = new ((a?.Err) ?? e)(s.issues.map((e) => L(e, o, W())));
			throw _r(n, a?.callee ?? t), n;
		}
		return s.value;
	};
	return t;
}, _i = (e) => (t, n, r) => {
	let i = r ? {
		...r,
		async: !1
	} : { async: !1 }, a = t._zod.run({
		value: n,
		issues: []
	}, i);
	if (a instanceof Promise) throw new H();
	return a.issues.length ? {
		success: !1,
		error: new (e ?? si)(a.issues.map((e) => L(e, i, W())))
	} : {
		success: !0,
		data: a.value
	};
}, vi = /* @__PURE__*/ _i(ci), yi = (e) => async (t, n, r) => {
	let i = r ? {
		...r,
		async: !0
	} : { async: !0 }, a = t._zod.run({
		value: n,
		issues: []
	}, i);
	return a instanceof Promise && (a = await a), a.issues.length ? {
		success: !1,
		error: new e(a.issues.map((e) => L(e, i, W())))
	} : {
		success: !0,
		data: a.value
	};
}, bi = /* @__PURE__*/ yi(ci), xi = (e) => {
	let t = hi(e), n = (e, r, i, a) => {
		let o = i ? {
			...i,
			direction: "backward"
		} : { direction: "backward" };
		return t(e, r, o, mi(n, a));
	};
	return n;
}, Si = (e) => {
	let t = hi(e), n = (e, r, i, a) => t(e, r, i, mi(n, a));
	return n;
}, Ci = (e) => {
	let t = gi(e), n = async (e, r, i, a) => {
		let o = i ? {
			...i,
			direction: "backward"
		} : { direction: "backward" };
		return await t(e, r, o, mi(n, a));
	};
	return n;
}, wi = (e) => {
	let t = gi(e), n = async (e, r, i, a) => await t(e, r, i, mi(n, a));
	return n;
}, Ti = (e) => (t, n, r) => {
	let i = r ? {
		...r,
		direction: "backward"
	} : { direction: "backward" };
	return _i(e)(t, n, i);
}, Ei = (e) => (t, n, r) => _i(e)(t, n, r), Di = (e) => async (t, n, r) => {
	let i = r ? {
		...r,
		direction: "backward"
	} : { direction: "backward" };
	return yi(e)(t, n, i);
}, Oi = (e) => async (t, n, r) => yi(e)(t, n, r), ki = /^[cC][0-9a-z]{6,}$/, Ai = /^[0-9a-z]+$/, ji = /^[0-7][0-9A-HJKMNP-TV-Za-hjkmnp-tv-z]{25}$/, Mi = /^[0-9a-vA-V]{20}$/, Ni = /^[A-Za-z0-9]{27}$/, Pi = /^[a-zA-Z0-9_-]{21}$/;
function Fi(e) {
	return RegExp(`^[a-zA-Z0-9_-]{${e}}$`);
}
var Ii = /^P(?:(\d+W)|(?!.*W)(?=\d|T\d)(\d+Y)?(\d+M)?(\d+D)?(T(?=\d)(\d+H)?(\d+M)?(\d+([.,]\d+)?S)?)?)$/, Li = /^([0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{12})$/, Ri = (e) => e ? RegExp(`^([0-9a-fA-F]{8}-[0-9a-fA-F]{4}-${e}[0-9a-fA-F]{3}-[89abAB][0-9a-fA-F]{3}-[0-9a-fA-F]{12})$`) : /^([0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[1-8][0-9a-fA-F]{3}-[89abAB][0-9a-fA-F]{3}-[0-9a-fA-F]{12}|00000000-0000-0000-0000-000000000000|ffffffff-ffff-ffff-ffff-ffffffffffff)$/, zi = /^(?!\.)(?!.*\.\.)([A-Za-z0-9_'+\-\.]*)[A-Za-z0-9_+-]@([A-Za-z0-9][A-Za-z0-9\-]*\.)+[A-Za-z]{2,}$/, Bi = "^[\\p{Extended_Pictographic}\\p{Emoji_Component}]+$";
function Vi() {
	return new RegExp(Bi, "u");
}
var Hi = /^(?:(?:25[0-5]|2[0-4][0-9]|1[0-9][0-9]|[1-9][0-9]|[0-9])\.){3}(?:25[0-5]|2[0-4][0-9]|1[0-9][0-9]|[1-9][0-9]|[0-9])$/, Ui = /^(([0-9a-fA-F]{1,4}:){7}[0-9a-fA-F]{1,4}|([0-9a-fA-F]{1,4}:){1,7}:|([0-9a-fA-F]{1,4}:){1,6}:[0-9a-fA-F]{1,4}|([0-9a-fA-F]{1,4}:){1,5}(:[0-9a-fA-F]{1,4}){1,2}|([0-9a-fA-F]{1,4}:){1,4}(:[0-9a-fA-F]{1,4}){1,3}|([0-9a-fA-F]{1,4}:){1,3}(:[0-9a-fA-F]{1,4}){1,4}|([0-9a-fA-F]{1,4}:){1,2}(:[0-9a-fA-F]{1,4}){1,5}|[0-9a-fA-F]{1,4}:((:[0-9a-fA-F]{1,4}){1,6})|:((:[0-9a-fA-F]{1,4}){1,7}|:))$/, Wi = /^((25[0-5]|2[0-4][0-9]|1[0-9][0-9]|[1-9][0-9]|[0-9])\.){3}(25[0-5]|2[0-4][0-9]|1[0-9][0-9]|[1-9][0-9]|[0-9])\/([0-9]|[1-2][0-9]|3[0-2])$/, Gi = /^(([0-9a-fA-F]{1,4}:){7}[0-9a-fA-F]{1,4}|([0-9a-fA-F]{1,4}:){1,7}:|([0-9a-fA-F]{1,4}:){1,6}:[0-9a-fA-F]{1,4}|([0-9a-fA-F]{1,4}:){1,5}(:[0-9a-fA-F]{1,4}){1,2}|([0-9a-fA-F]{1,4}:){1,4}(:[0-9a-fA-F]{1,4}){1,3}|([0-9a-fA-F]{1,4}:){1,3}(:[0-9a-fA-F]{1,4}){1,4}|([0-9a-fA-F]{1,4}:){1,2}(:[0-9a-fA-F]{1,4}){1,5}|[0-9a-fA-F]{1,4}:((:[0-9a-fA-F]{1,4}){1,6})|:((:[0-9a-fA-F]{1,4}){1,7}|:))\/(12[0-8]|1[01][0-9]|[1-9]?[0-9])$/, Ki = /^$|^(?:[0-9a-zA-Z+/]{4})*(?:(?:[0-9a-zA-Z+/]{2}==)|(?:[0-9a-zA-Z+/]{3}=))?$/, qi = /^[A-Za-z0-9_-]*$/, Ji = /^https?$/, Yi = /^\+[1-9]\d{6,14}$/, Xi = "(?:(?:\\d\\d[2468][048]|\\d\\d[13579][26]|\\d\\d0[48]|[02468][048]00|[13579][26]00)-02-29|\\d{4}-(?:(?:0[13578]|1[02])-(?:0[1-9]|[12]\\d|3[01])|(?:0[469]|11)-(?:0[1-9]|[12]\\d|30)|(?:02)-(?:0[1-9]|1\\d|2[0-8])))";
function Zi(e) {
	return RegExp(`^${e}$`);
}
var Qi = /*@__PURE__*/ Zi(Xi);
function $i(e) {
	let t = "(?:[01]\\d|2[0-3]):[0-5]\\d";
	return typeof e.precision == "number" ? e.precision === -1 ? `${t}` : e.precision === 0 ? `${t}:[0-5]\\d` : `${t}:[0-5]\\d\\.\\d{${e.precision}}` : e.seconds ? `${t}:[0-5]\\d(?:\\.\\d+)?` : `${t}(?::[0-5]\\d(?:\\.\\d+)?)?`;
}
function ea(e) {
	return RegExp(`^${$i(e)}$`);
}
function ta(e) {
	let t = ["Z"];
	e.offset && t.push("([+-](?:[01]\\d|2[0-3]):[0-5]\\d)");
	let n = `${$i({
		precision: e.precision,
		seconds: !0
	})}(?:${t.join("|")})`, r = e.local ? `${n}|${$i({ precision: e.precision })}` : n;
	return RegExp(`^${Xi}T(?:${r})$`);
}
var na = (e) => {
	let t = e ? `[\\s\\S]{${e?.minimum ?? 0},${e?.maximum ?? ""}}` : "[\\s\\S]*";
	return RegExp(`^${t}$`);
}, ra = /^-?\d+$/, ia = /^-?\d+(?:\.\d+)?$/, aa = /^(?:true|false)$/i, oa = /^null$/i, sa = /^[^A-Z]*$/, ca = /^[^a-z]*$/, G = /*@__PURE__*/ V("$ZodCheck", (e, t) => {
	var n;
	e._zod ??= {}, e._zod.def = t, (n = e._zod).onattach ?? (n.onattach = []);
}), la = (e) => {
	let t = e.value;
	return !ur(t) && t.length !== void 0;
}, ua = {
	number: "number",
	bigint: "bigint",
	object: "date"
}, da = /*@__PURE__*/ V("$ZodCheckLessThan", (e, t) => {
	G.init(e, t);
	let n = ua[typeof t.value];
	e._zod.onattach.push((e) => {
		let n = e._zod.bag, r = (t.inclusive ? n.maximum : n.exclusiveMaximum) ?? Infinity;
		t.value < r && (t.inclusive ? n.maximum = t.value : n.exclusiveMaximum = t.value);
	}), e._zod.check = (r) => {
		(t.inclusive ? r.value <= t.value : r.value < t.value) || r.issues.push({
			origin: ua[typeof r.value] ?? n,
			code: "too_big",
			maximum: typeof t.value == "object" ? t.value.getTime() : t.value,
			input: r.value,
			inclusive: t.inclusive,
			inst: e,
			continue: !t.abort
		});
	};
}), fa = /*@__PURE__*/ V("$ZodCheckGreaterThan", (e, t) => {
	G.init(e, t);
	let n = ua[typeof t.value];
	e._zod.onattach.push((e) => {
		let n = e._zod.bag, r = (t.inclusive ? n.minimum : n.exclusiveMinimum) ?? -Infinity;
		t.value > r && (t.inclusive ? n.minimum = t.value : n.exclusiveMinimum = t.value);
	}), e._zod.check = (r) => {
		(t.inclusive ? r.value >= t.value : r.value > t.value) || r.issues.push({
			origin: ua[typeof r.value] ?? n,
			code: "too_small",
			minimum: typeof t.value == "object" ? t.value.getTime() : t.value,
			input: r.value,
			inclusive: t.inclusive,
			inst: e,
			continue: !t.abort
		});
	};
}), pa = /*@__PURE__*/ V("$ZodCheckMultipleOf", (e, t) => {
	G.init(e, t), e._zod.onattach.push((e) => {
		var n;
		(n = e._zod.bag).multipleOf ?? (n.multipleOf = t.value);
	}), e._zod.check = (n) => {
		if (typeof n.value != typeof t.value) throw Error("Cannot mix number and bigint in multiple_of check.");
		(typeof n.value == "bigint" ? t.value !== BigInt(0) && n.value % t.value === BigInt(0) : fr(n.value, t.value) === 0) || n.issues.push({
			origin: typeof n.value,
			code: "not_multiple_of",
			divisor: t.value,
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), ma = /*@__PURE__*/ V("$ZodCheckNumberFormat", (e, t) => {
	G.init(e, t), t.format = t.format || "float64";
	let n = t.format?.includes("int"), r = n ? "int" : "number", [i, a] = wr[t.format];
	e._zod.onattach.push((e) => {
		let r = e._zod.bag;
		r.format = t.format, r.minimum = i, r.maximum = a, n && (r.pattern = ra);
	}), e._zod.check = (o) => {
		let s = o.value;
		if (n) {
			if (!Number.isInteger(s)) {
				o.issues.push({
					expected: r,
					format: t.format,
					code: "invalid_type",
					continue: !1,
					input: s,
					inst: e
				});
				return;
			}
			if (!Number.isSafeInteger(s)) {
				s > 0 ? o.issues.push({
					input: s,
					code: "too_big",
					maximum: 2 ** 53 - 1,
					note: "Integers must be within the safe integer range.",
					inst: e,
					origin: r,
					inclusive: !0,
					continue: !t.abort
				}) : o.issues.push({
					input: s,
					code: "too_small",
					minimum: -(2 ** 53 - 1),
					note: "Integers must be within the safe integer range.",
					inst: e,
					origin: r,
					inclusive: !0,
					continue: !t.abort
				});
				return;
			}
		}
		s < i && o.issues.push({
			origin: "number",
			input: s,
			code: "too_small",
			minimum: i,
			inclusive: !0,
			inst: e,
			continue: !t.abort
		}), s > a && o.issues.push({
			origin: "number",
			input: s,
			code: "too_big",
			maximum: a,
			inclusive: !0,
			inst: e,
			continue: !t.abort
		});
	};
}), ha = /*@__PURE__*/ V("$ZodCheckMaxLength", (e, t) => {
	var n;
	G.init(e, t), (n = e._zod.def).when ?? (n.when = la), e._zod.onattach.push((e) => {
		let n = e._zod.bag.maximum ?? Infinity;
		t.maximum < n && (e._zod.bag.maximum = t.maximum);
	}), e._zod.check = (n) => {
		let r = n.value, i = r.length;
		if ((typeof r == "string" && i > t.maximum ? Ir(r) : i) <= t.maximum) return;
		let a = Lr(r);
		n.issues.push({
			origin: a,
			code: "too_big",
			maximum: t.maximum,
			inclusive: !0,
			input: r,
			inst: e,
			continue: !t.abort
		});
	};
}), ga = /*@__PURE__*/ V("$ZodCheckMinLength", (e, t) => {
	var n;
	G.init(e, t), (n = e._zod.def).when ?? (n.when = la), e._zod.onattach.push((e) => {
		let n = e._zod.bag.minimum ?? -Infinity;
		t.minimum > n && (e._zod.bag.minimum = t.minimum);
	}), e._zod.check = (n) => {
		let r = n.value, i = r.length;
		if ((typeof r == "string" && i >= t.minimum && i < t.minimum * 2 ? Ir(r) : i) >= t.minimum) return;
		let a = Lr(r);
		n.issues.push({
			origin: a,
			code: "too_small",
			minimum: t.minimum,
			inclusive: !0,
			input: r,
			inst: e,
			continue: !t.abort
		});
	};
}), _a = /*@__PURE__*/ V("$ZodCheckLengthEquals", (e, t) => {
	var n;
	G.init(e, t), (n = e._zod.def).when ?? (n.when = la), e._zod.onattach.push((e) => {
		let n = e._zod.bag;
		n.minimum = t.length, n.maximum = t.length, n.length = t.length;
	}), e._zod.check = (n) => {
		let r = n.value, i = r.length, a = typeof r == "string" && i >= t.length && i <= t.length * 2 ? Ir(r) : i;
		if (a === t.length) return;
		let o = Lr(r), s = a > t.length;
		n.issues.push({
			origin: o,
			...s ? {
				code: "too_big",
				maximum: t.length
			} : {
				code: "too_small",
				minimum: t.length
			},
			inclusive: !0,
			exact: !0,
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), va = /*@__PURE__*/ V("$ZodCheckStringFormat", (e, t) => {
	var n, r;
	G.init(e, t), e._zod.onattach.push((e) => {
		let n = e._zod.bag;
		n.format = t.format, t.pattern && (n.patterns ??= /* @__PURE__ */ new Set(), n.patterns.add(t.pattern));
	}), t.pattern ? (n = e._zod).check ?? (n.check = (n) => {
		t.pattern.lastIndex = 0, !t.pattern.test(n.value) && n.issues.push({
			origin: "string",
			code: "invalid_format",
			format: t.format,
			input: n.value,
			...t.pattern ? { pattern: t.pattern.toString() } : {},
			inst: e,
			continue: !t.abort
		});
	}) : (r = e._zod).check ?? (r.check = () => {});
}), ya = /*@__PURE__*/ V("$ZodCheckRegex", (e, t) => {
	va.init(e, t), e._zod.check = (n) => {
		t.pattern.lastIndex = 0, !t.pattern.test(n.value) && n.issues.push({
			origin: "string",
			code: "invalid_format",
			format: "regex",
			input: n.value,
			pattern: t.pattern.toString(),
			inst: e,
			continue: !t.abort
		});
	};
}), ba = /*@__PURE__*/ V("$ZodCheckLowerCase", (e, t) => {
	t.pattern ??= sa, va.init(e, t);
}), xa = /*@__PURE__*/ V("$ZodCheckUpperCase", (e, t) => {
	t.pattern ??= ca, va.init(e, t);
}), Sa = /*@__PURE__*/ V("$ZodCheckIncludes", (e, t) => {
	G.init(e, t);
	let n = M(t.includes), r = new RegExp(typeof t.position == "number" ? `^.{${t.position},}${n}` : n);
	t.pattern = r, e._zod.onattach.push((e) => {
		let t = e._zod.bag;
		t.patterns ??= /* @__PURE__ */ new Set(), t.patterns.add(r);
	}), e._zod.check = (n) => {
		n.value.includes(t.includes, t.position) || n.issues.push({
			origin: "string",
			code: "invalid_format",
			format: "includes",
			includes: t.includes,
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), Ca = /*@__PURE__*/ V("$ZodCheckStartsWith", (e, t) => {
	G.init(e, t);
	let n = RegExp(`^${M(t.prefix)}.*`);
	t.pattern ??= n, e._zod.onattach.push((e) => {
		let t = e._zod.bag;
		t.patterns ??= /* @__PURE__ */ new Set(), t.patterns.add(n);
	}), e._zod.check = (n) => {
		n.value.startsWith(t.prefix) || n.issues.push({
			origin: "string",
			code: "invalid_format",
			format: "starts_with",
			prefix: t.prefix,
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), wa = /*@__PURE__*/ V("$ZodCheckEndsWith", (e, t) => {
	G.init(e, t);
	let n = RegExp(`.*${M(t.suffix)}$`);
	t.pattern ??= n, e._zod.onattach.push((e) => {
		let t = e._zod.bag;
		t.patterns ??= /* @__PURE__ */ new Set(), t.patterns.add(n);
	}), e._zod.check = (n) => {
		n.value.endsWith(t.suffix) || n.issues.push({
			origin: "string",
			code: "invalid_format",
			format: "ends_with",
			suffix: t.suffix,
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), Ta = /*@__PURE__*/ V("$ZodCheckOverwrite", (e, t) => {
	G.init(e, t), e._zod.check = (e) => {
		e.value = t.tx(e.value);
	};
}), Ea = class {
	constructor(e = [], t = {}) {
		this.content = [], this.indent = 0, this.args = e, this.closed = t;
	}
	indented(e) {
		this.indent += 1, e(this), --this.indent;
	}
	write(e) {
		if (typeof e == "function") {
			e(this, { execution: "sync" }), e(this, { execution: "async" });
			return;
		}
		let t = e.split("\n").filter((e) => e), n = Math.min(...t.map((e) => e.length - e.trimStart().length)), r = t.map((e) => e.slice(n)).map((e) => " ".repeat(this.indent * 2) + e);
		for (let e of r) this.content.push(e);
	}
	compile() {
		let e = Function, t = this?.content ?? [""];
		return new e(...Object.keys(this.closed), `return function (${this.args.join(", ")}) {\n${t.join("\n")}\n};`)(...Object.values(this.closed));
	}
}, Da = {
	major: 4,
	minor: 5,
	patch: 4
}, K = /*@__PURE__*/ V("$ZodType", (e, t) => {
	var n;
	e ??= {}, e._zod.def = t, e._zod.bag = e._zod.bag || {}, e._zod.version = Da;
	let r = e._zod.def.checks, i = e._zod.traits.has("$ZodCheck") ? [e, ...r ?? []] : r?.length ? [...r] : [];
	for (let t of i) for (let n of t._zod.onattach) n(e);
	if (i.length === 0) (n = e._zod).deferred ?? (n.deferred = []), e._zod.deferred?.push(() => {
		e._zod.run = e._zod.parse;
	});
	else {
		let t = (t, n, r) => {
			if (t.memo) return t;
			let i = F(t), a;
			for (let o of n) {
				if (o._zod.def.when) {
					if (Mr(t) || !o._zod.def.when(t)) continue;
				} else if (i) continue;
				let n = t.issues.length, s = o._zod.check(t);
				if (s instanceof Promise && r?.async === !1) throw new H();
				if (a || s instanceof Promise) a = (a ?? Promise.resolve()).then(async () => {
					await s, t.issues.length !== n && (Pr(t.issues, n, e), i ||= F(t, n));
				});
				else {
					if (t.issues.length === n) continue;
					Pr(t.issues, n, e), i ||= F(t, n);
				}
			}
			return a ? a.then(() => t) : t;
		}, n = (n, r, a) => {
			if (F(n)) return n.aborted = !0, n;
			let o = t(r, i, a);
			if (o instanceof Promise) {
				if (a.async === !1) throw new H();
				return o.then((t) => e._zod.parse(t, a));
			}
			return e._zod.parse(o, a);
		};
		e._zod.run = (r, a) => {
			if (a.skipChecks) return e._zod.parse(r, a);
			if (a.direction === "backward") {
				let t = e._zod.parse({
					value: r.value,
					issues: []
				}, {
					...a,
					skipChecks: !0
				});
				return t instanceof Promise ? t.then((e) => n(e, r, a)) : n(t, r, a);
			}
			let o = e._zod.parse(r, a);
			if (o instanceof Promise) {
				if (a.async === !1) throw new H();
				return o.then((e) => t(e, i, a));
			}
			return t(o, i, a);
		};
	}
}, {
	get "~standard"() {
		return Vr(this, "~standard", ka(this));
	},
	set "~standard"(e) {
		R(this, "~standard", e);
	}
}), Oa = (e) => e.success ? { value: e.data } : { issues: e.error?.issues };
function ka(e) {
	return {
		validate: (t) => {
			try {
				return Oa(vi(e, t));
			} catch {
				return bi(e, t).then(Oa);
			}
		},
		vendor: "zod",
		version: 1
	};
}
var Aa = /*@__PURE__*/ V("$ZodString", (e, t) => {
	K.init(e, t), e._zod.pattern = [...e?._zod.bag?.patterns ?? []].pop() ?? na(e._zod.bag), e._zod.parse = (n, r) => {
		if (t.coerce) try {
			n.value = String(n.value);
		} catch {}
		return typeof n.value == "string" || n.issues.push({
			expected: "string",
			code: "invalid_type",
			input: n.value,
			inst: e
		}), n;
	};
}), q = /*@__PURE__*/ V("$ZodStringFormat", (e, t) => {
	va.init(e, t), Aa.init(e, t);
}), ja = /*@__PURE__*/ V("$ZodGUID", (e, t) => {
	t.pattern ??= Li, q.init(e, t);
}), Ma = /*@__PURE__*/ V("$ZodUUID", (e, t) => {
	if (t.version) {
		let e = {
			v1: 1,
			v2: 2,
			v3: 3,
			v4: 4,
			v5: 5,
			v6: 6,
			v7: 7,
			v8: 8
		}[t.version];
		if (e === void 0) throw Error(`Invalid UUID version: "${t.version}"`);
		t.pattern ??= Ri(e);
	} else t.pattern ??= Ri();
	q.init(e, t);
}), Na = /*@__PURE__*/ V("$ZodEmail", (e, t) => {
	t.pattern ??= zi, q.init(e, t);
});
function Pa(e, t) {
	if (!t.normalize && t.protocol?.source === Ji.source && !/^https?:\/\//i.test(e)) return 1;
	try {
		return new URL(e);
	} catch {
		return 2;
	}
}
var Fa = /[\t\n\r]/g;
function Ia(e) {
	return e.replace(Fa, "");
}
function La(e, t) {
	return t.lastIndex = 0, t.test(e.hostname);
}
function Ra(e, t) {
	return t.lastIndex = 0, t.test(e.protocol.endsWith(":") ? e.protocol.slice(0, -1) : e.protocol);
}
var za = /*@__PURE__*/ V("$ZodURL", (e, t) => {
	q.init(e, t), e._zod.check = (n) => {
		try {
			let r = n.value.trim(), i = Pa(r, t);
			if (i === 1) {
				n.issues.push({
					code: "invalid_format",
					format: "url",
					note: "Invalid URL format",
					input: n.value,
					inst: e,
					continue: !t.abort
				});
				return;
			}
			if (i === 2) {
				n.issues.push({
					code: "invalid_format",
					format: "url",
					input: n.value,
					inst: e,
					continue: !t.abort
				});
				return;
			}
			t.hostname && !La(i, t.hostname) && n.issues.push({
				code: "invalid_format",
				format: "url",
				note: "Invalid hostname",
				pattern: t.hostname.source,
				input: n.value,
				inst: e,
				continue: !t.abort
			}), t.protocol && !Ra(i, t.protocol) && n.issues.push({
				code: "invalid_format",
				format: "url",
				note: "Invalid protocol",
				pattern: t.protocol.source,
				input: n.value,
				inst: e,
				continue: !t.abort
			}), n.value = t.normalize ? i.href : Ia(r);
			return;
		} catch {
			n.issues.push({
				code: "invalid_format",
				format: "url",
				input: n.value,
				inst: e,
				continue: !t.abort
			});
		}
	};
}), Ba = /*@__PURE__*/ V("$ZodEmoji", (e, t) => {
	t.pattern ??= Vi(), q.init(e, t);
}), Va = /*@__PURE__*/ V("$ZodNanoID", (e, t) => {
	if (t.length !== void 0 && (!Number.isInteger(t.length) || t.length < 1)) throw Error(`Invalid nanoid length: ${t.length}`);
	t.pattern ??= t.length === void 0 ? Pi : Fi(t.length), q.init(e, t);
}), Ha = /*@__PURE__*/ V("$ZodCUID", (e, t) => {
	t.pattern ??= ki, q.init(e, t);
}), Ua = /*@__PURE__*/ V("$ZodCUID2", (e, t) => {
	t.pattern ??= Ai, q.init(e, t);
}), Wa = /*@__PURE__*/ V("$ZodULID", (e, t) => {
	t.pattern ??= ji, q.init(e, t);
}), Ga = /*@__PURE__*/ V("$ZodXID", (e, t) => {
	t.pattern ??= Mi, q.init(e, t);
}), Ka = /*@__PURE__*/ V("$ZodKSUID", (e, t) => {
	t.pattern ??= Ni, q.init(e, t);
}), qa = /*@__PURE__*/ V("$ZodISODateTime", (e, t) => {
	t.pattern ??= ta(t), q.init(e, t), (t.local || t.precision === -1) && (e._zod.bag.laxFormat = !0, e._zod.onattach.push((e) => {
		e._zod.bag.laxFormat = !0;
	}));
}), Ja = /*@__PURE__*/ V("$ZodISODate", (e, t) => {
	t.pattern ??= Qi, q.init(e, t);
}), Ya = /*@__PURE__*/ V("$ZodISOTime", (e, t) => {
	t.pattern ??= ea(t), q.init(e, t);
}), Xa = /*@__PURE__*/ V("$ZodISODuration", (e, t) => {
	t.pattern ??= Ii, q.init(e, t);
}), Za = /*@__PURE__*/ V("$ZodIPv4", (e, t) => {
	t.pattern ??= Hi, q.init(e, t), e._zod.bag.format = "ipv4";
}), Qa = /^[0-9a-fA-F:.]+$/;
function $a(e) {
	if (!Qa.test(e)) return !1;
	try {
		return new URL(`http://[${e}]`), !0;
	} catch {
		return !1;
	}
}
var eo = /*@__PURE__*/ V("$ZodIPv6", (e, t) => {
	t.pattern ??= Ui, q.init(e, t), e._zod.bag.format = "ipv6", e._zod.check = (n) => {
		$a(n.value) || n.issues.push({
			code: "invalid_format",
			format: "ipv6",
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), to = /*@__PURE__*/ V("$ZodCIDRv4", (e, t) => {
	t.pattern ??= Wi, q.init(e, t);
});
function no(e) {
	let t = e.split("/");
	if (t.length !== 2) return !1;
	let [n, r] = t;
	if (!r) return !1;
	let i = Number(r);
	return `${i}` !== r || i < 0 || i > 128 ? !1 : $a(n);
}
var ro = /*@__PURE__*/ V("$ZodCIDRv6", (e, t) => {
	t.pattern ??= Gi, q.init(e, t), e._zod.check = (n) => {
		no(n.value) || n.issues.push({
			code: "invalid_format",
			format: "cidrv6",
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
});
function io(e) {
	if (e === "") return !0;
	if (/\s/.test(e) || e.length % 4 != 0) return !1;
	try {
		return atob(e), !0;
	} catch {
		return !1;
	}
}
var ao = /*@__PURE__*/ V("$ZodBase64", (e, t) => {
	t.pattern ??= Ki, q.init(e, t), e._zod.bag.contentEncoding = "base64", e._zod.check = (n) => {
		io(n.value) || n.issues.push({
			code: "invalid_format",
			format: "base64",
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
});
function oo(e) {
	if (!qi.test(e)) return !1;
	let t = e.replace(/[-_]/g, (e) => e === "-" ? "+" : "/");
	return io(t.padEnd(Math.ceil(t.length / 4) * 4, "="));
}
var so = /*@__PURE__*/ V("$ZodBase64URL", (e, t) => {
	t.pattern ??= qi, q.init(e, t), e._zod.bag.contentEncoding = "base64url", e._zod.check = (n) => {
		oo(n.value) || n.issues.push({
			code: "invalid_format",
			format: "base64url",
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), co = /*@__PURE__*/ V("$ZodE164", (e, t) => {
	t.pattern ??= Yi, q.init(e, t);
});
function lo(e, t = null) {
	try {
		let n = e.split(".");
		if (n.length !== 3) return !1;
		let [r] = n;
		if (!r) return !1;
		let i = JSON.parse(atob(r));
		return !("typ" in i && i?.typ !== "JWT" || !i.alg || t && (!("alg" in i) || i.alg !== t));
	} catch {
		return !1;
	}
}
var uo = /*@__PURE__*/ V("$ZodJWT", (e, t) => {
	q.init(e, t), e._zod.check = (n) => {
		lo(n.value, t.alg) || n.issues.push({
			code: "invalid_format",
			format: "jwt",
			input: n.value,
			inst: e,
			continue: !t.abort
		});
	};
}), fo = /*@__PURE__*/ V("$ZodNumber", (e, t) => {
	K.init(e, t), e._zod.pattern = e._zod.bag.pattern ?? ia, e._zod.parse = (n, r) => {
		if (t.coerce) try {
			n.value = Number(n.value);
		} catch {}
		let i = n.value;
		if (typeof i == "number" && !Number.isNaN(i) && Number.isFinite(i)) return n;
		let a = typeof i == "number" ? Number.isNaN(i) ? "NaN" : Number.isFinite(i) ? void 0 : String(i) : void 0;
		return n.issues.push({
			expected: "number",
			code: "invalid_type",
			input: i,
			inst: e,
			...a ? { received: a } : {}
		}), n;
	};
}), po = /*@__PURE__*/ V("$ZodNumberFormat", (e, t) => {
	ma.init(e, t), fo.init(e, t);
}), mo = /*@__PURE__*/ V("$ZodBoolean", (e, t) => {
	K.init(e, t), e._zod.pattern = aa, e._zod.parse = (n, r) => {
		if (t.coerce) try {
			n.value = !!n.value;
		} catch {}
		let i = n.value;
		return typeof i == "boolean" || n.issues.push({
			expected: "boolean",
			code: "invalid_type",
			input: i,
			inst: e
		}), n;
	};
}), ho = /*@__PURE__*/ V("$ZodNull", (e, t) => {
	K.init(e, t), e._zod.pattern = oa, e._zod.values = /* @__PURE__ */ new Set([null]), e._zod.parse = (t, n) => {
		let r = t.value;
		return r === null || t.issues.push({
			expected: "null",
			code: "invalid_type",
			input: r,
			inst: e
		}), t;
	};
}), go = /*@__PURE__*/ V("$ZodAny", (e, t) => {
	K.init(e, t), e._zod.parse = (e) => e;
}), _o = /*@__PURE__*/ V("$ZodUnknown", (e, t) => {
	K.init(e, t), e._zod.parse = (e) => e;
}), vo = /*@__PURE__*/ V("$ZodNever", (e, t) => {
	K.init(e, t), e._zod.parse = (t, n) => (t.issues.push({
		expected: "never",
		code: "invalid_type",
		input: t.value,
		inst: e
	}), t);
}), yo = /*@__PURE__*/ V("$ZodDate", (e, t) => {
	K.init(e, t), e._zod.parse = (n, r) => {
		if (t.coerce) try {
			n.value = new Date(n.value);
		} catch {}
		let i = n.value, a = i instanceof Date;
		return a && !Number.isNaN(i.getTime()) || n.issues.push({
			expected: "date",
			code: "invalid_type",
			input: i,
			...a ? { received: "Invalid Date" } : {},
			inst: e
		}), n;
	};
});
function bo(e, t, n) {
	e.issues.length && t.issues.push(...I(n, e.issues)), t.value[n] = e.value;
}
var xo = /*@__PURE__*/ V("$ZodArray", (e, t) => {
	K.init(e, t);
	let n = U.memoizer;
	n?.attach(e), e._zod.parse = (r, i) => {
		let a = r.value;
		if (!Array.isArray(a)) return r.issues.push({
			expected: "array",
			code: "invalid_type",
			input: a,
			inst: e
		}), r;
		r.value = n ? n.alloc(e, r, Array(a.length), i) : Array(a.length);
		let o = [];
		for (let e = 0; e < a.length; e++) {
			let n = a[e], s = t.element._zod.run({
				value: n,
				issues: []
			}, i);
			s instanceof Promise ? o.push(s.then((t) => bo(t, r, e))) : bo(s, r, e);
		}
		return o.length ? Promise.all(o).then(() => r) : r;
	};
});
function So(e, t, n, r, i, a) {
	let o = n in r, s = a === "optional";
	if (!(!o && s && i === "optional")) {
		if (e.issues.length) {
			if (i !== void 0 && s && !o) return;
			t.issues.push(...I(n, e.issues));
		}
		if (!o && i === void 0) {
			e.issues.length || t.issues.push({
				code: "invalid_type",
				expected: "nonoptional",
				input: void 0,
				path: [n]
			});
			return;
		}
		e.value === void 0 ? o && (t.value[n] = void 0) : t.value[n] = e.value;
	}
}
var Co = [];
function wo(e) {
	let t = Object.keys(e.shape), n = Object.getOwnPropertySymbols(e.shape), r = n.length ? n : Co, i = r.length ? [...t, ...r] : t;
	for (let t of i) if (!e.shape?.[t]?._zod?.traits?.has("$ZodType")) throw Error(`Invalid element at key "${String(t)}": expected a Zod schema`);
	let a = Cr(e.shape);
	return {
		...e,
		allKeys: i,
		symbolKeys: r,
		keySet: new Set(t),
		numKeys: t.length,
		optionalKeys: new Set(a)
	};
}
function To(e, t, n, r, i, a) {
	let o = [], s = i.keySet, c = i.catchall._zod, l = c.def.type, u = c.optin, d = c.optout;
	for (let i in t) {
		if (s.has(i)) continue;
		if (i === "__proto__") {
			l === "never" && o.push(i);
			continue;
		}
		if (l === "never") {
			o.push(i);
			continue;
		}
		let a = c.run({
			value: t[i],
			issues: []
		}, r);
		a instanceof Promise ? e.push(a.then((e) => So(e, n, i, t, u, d))) : So(a, n, i, t, u, d);
	}
	return o.length && n.issues.push({
		code: "unrecognized_keys",
		keys: o,
		input: t,
		inst: a,
		continue: !0
	}), e.length ? Promise.all(e).then(() => n) : n;
}
var Eo = /* @__PURE__ */ new WeakMap(), Do = /*@__PURE__*/ V("$ZodObject", (e, t) => {
	if (K.init(e, t), !Object.getOwnPropertyDescriptor(t, "shape")?.get) {
		let e = t.shape;
		Eo.set(t, e), Object.defineProperty(t, "shape", { get: () => {
			let n = { ...e };
			return Object.defineProperty(t, "shape", { value: n }), Eo.set(t, n), n;
		} });
	}
	let n = lr(() => wo(t));
	B(e, "propValues", (e) => {
		let t = e.def.shape, n = {};
		for (let e in t) {
			let r = t[e]._zod;
			if (r.values) {
				Object.prototype.hasOwnProperty.call(n, e) || k(n, e, /* @__PURE__ */ new Set());
				for (let t of r.values) n[e].add(t);
				r.optin !== void 0 && n[e].add(void 0);
			}
		}
		return n;
	});
	let r = vr, i = t.catchall, a, o = U.memoizer;
	o?.attach(e), e._zod.parse = (t, s) => {
		a ??= n.value;
		let c = t.value;
		if (!r(c)) return t.issues.push({
			expected: "object",
			code: "invalid_type",
			input: c,
			inst: e
		}), t;
		t.value = o ? o.alloc(e, t, {}, s) : {};
		let l = [], u = a.shape;
		for (let e of a.allKeys) {
			if (e === "__proto__") continue;
			let n = u[e], r = n._zod.optin, i = n._zod.optout, a = n._zod.run({
				value: c[e],
				issues: []
			}, s);
			a instanceof Promise ? l.push(a.then((n) => So(n, t, e, c, r, i))) : So(a, t, e, c, r, i);
		}
		return i ? To(l, c, t, s, n.value, e) : l.length ? Promise.all(l).then(() => t) : t;
	};
}), Oo = /*@__PURE__*/ V("$ZodObjectJIT", (e, t) => {
	Do.init(e, t);
	let n = e._zod.parse, r = lr(() => wo(t)), i = U.memoizer, a = (t) => {
		let n = r.value, a = n.symbolKeys, o = new Ea(["payload", "ctx"], {
			shape: t,
			inst: e,
			memo: i,
			syms: a
		}), s = (e) => `shape[${e}]._zod.run({ value: input[${e}], issues: [] }, ctx)`, c = (e, t) => `
          for (let i = 0; i < ${e}.issues.length; i++) {
            const iss = ${e}.issues[i];
            iss.path = iss.path ? [${t}, ...iss.path] : [${t}];
            payload.issues.push(iss);
          }`;
		o.write("const input = payload.value;");
		let l = Object.create(null), u = 0;
		for (let e of n.allKeys) l[e] = `key_${u++}`;
		o.write(i ? "const newResult = memo.alloc(inst, payload, {}, ctx);" : "const newResult = {};");
		for (let e of n.allKeys) {
			if (e === "__proto__") continue;
			let n = l[e], r = typeof e == "symbol" ? `syms[${a.indexOf(e)}]` : hr(e), i = `${r} in input`, u = t[e], d = u?._zod?.optin, f = d !== void 0, p = u?._zod?.optout === "optional";
			if (o.write(`const ${n} = ${s(r)};`), f && p) {
				let e = d === "optional" ? `${n}_present` : `${n}.value !== undefined || ${n}_present`;
				o.write(`
        const ${n}_present = ${i};
        if (!${n}.issues.length || ${n}_present) {
          if (${n}.issues.length) {${c(n, r)}
          }

          if (${e}) {
            newResult[${r}] = ${n}.value;
          }
        }

      `);
			} else f ? o.write(`
        if (${n}.issues.length) {${c(n, r)}
        }
        
        if (${n}.value === undefined) {
          if (${i}) {
            newResult[${r}] = undefined;
          }
        } else {
          newResult[${r}] = ${n}.value;
        }

      `) : o.write(`
        const ${n}_present = ${i};
        if (${n}.issues.length) {${c(n, r)}
        }
        if (!${n}_present && !${n}.issues.length) {
          payload.issues.push({
            code: "invalid_type",
            expected: "nonoptional",
            input: undefined,
            path: [${r}]
          });
        }

        if (${n}_present) {
          newResult[${r}] = ${n}.value;
        }

      `);
		}
		return o.write("payload.value = newResult;"), o.write("return payload;"), o.compile();
	}, o, s = vr, c = !U.jitless, l = c && yr.value, u = t.catchall, d;
	e._zod.parse = (i, f) => {
		d ??= r.value;
		let p = i.value;
		return s(p) ? c && l && f?.async === !1 && f.jitless !== !0 ? (o ||= a(t.shape), i = o(i, f), u ? To([], p, i, f, d, e) : i) : n(i, f) : (i.issues.push({
			expected: "object",
			code: "invalid_type",
			input: p,
			inst: e
		}), i);
	};
});
function ko(e, t, n, r) {
	for (let n of e) if (n.issues.length === 0) return t.value = n.value, t;
	let i = e.filter((e) => !F(e));
	return i.length === 1 ? (t.value = i[0].value, i[0]) : (t.issues.push({
		code: "invalid_union",
		input: t.value,
		inst: n,
		errors: e.map((e) => e.issues.map((e) => L(e, r, W())))
	}), t);
}
var Ao = /*@__PURE__*/ V("$ZodUnion", (e, t) => {
	K.init(e, t), B(e, "optin", (e) => e.def.options.some((e) => e._zod.optin === "defaulted") ? "defaulted" : e.def.options.some((e) => e._zod.optin !== void 0) ? "optional" : void 0), B(e, "optout", (e) => e.def.options.some((e) => e._zod.optout === "optional") ? "optional" : void 0), B(e, "values", (e) => {
		if (e.def.options.every((e) => e._zod.values)) return new Set(e.def.options.flatMap((e) => Array.from(e._zod.values)));
	}), B(e, "pattern", (e) => {
		if (e.def.options.every((e) => e._zod.pattern)) {
			let t = e.def.options.map((e) => e._zod.pattern);
			return RegExp(`^(${t.map((e) => dr(e.source)).join("|")})$`);
		}
	});
	let n = t.options.length === 1 ? t.options[0]._zod.run : null;
	e._zod.parse = (r, i) => {
		if (n) return n(r, i);
		let a = !1, o = [];
		for (let e of t.options) {
			let t = e._zod.run({
				value: r.value,
				issues: []
			}, i);
			if (t instanceof Promise) o.push(t), a = !0;
			else {
				if (t.issues.length === 0) return t;
				o.push(t);
			}
		}
		return a ? Promise.all(o).then((t) => ko(t, r, e, i)) : ko(o, r, e, i);
	};
}), jo = /*@__PURE__*/ V("$ZodDiscriminatedUnion", (e, t) => {
	t.inclusive = !1, Ao.init(e, t);
	let n = e._zod.parse;
	B(e, "propValues", (e) => {
		let t = {};
		for (let n of e.def.options) {
			let r = n._zod.propValues;
			if (!r || Object.keys(r).length === 0) throw Error(`Invalid discriminated union option at index "${e.def.options.indexOf(n)}"`);
			for (let [e, n] of Object.entries(r)) {
				Object.prototype.hasOwnProperty.call(t, e) || k(t, e, /* @__PURE__ */ new Set());
				for (let r of n) t[e].add(r);
			}
		}
		return t;
	}), t.options.forEach((e, n) => {
		let r = Eo.get(e._zod.def);
		if (r && !Object.prototype.hasOwnProperty.call(r, t.discriminator)) throw Error(`Invalid discriminated union option at index "${n}"`);
	});
	let r = lr(() => {
		let e = t.options, n = /* @__PURE__ */ new Map();
		for (let r of e) {
			let e = r._zod.propValues?.[t.discriminator];
			if (!e || e.size === 0) throw Error(`Invalid discriminated union option at index "${t.options.indexOf(r)}"`);
			for (let t of e) {
				if (n.has(t)) throw Error(`Duplicate discriminator value "${String(t)}"`);
				n.set(t, r);
			}
		}
		return n;
	});
	e._zod.parse = (i, a) => {
		let o = i.value;
		if (!vr(o)) return i.issues.push({
			code: "invalid_type",
			expected: "object",
			input: o,
			inst: e
		}), i;
		let s = r.value.get(o?.[t.discriminator]);
		return s ? s._zod.run(i, a) : t.unionFallback || a.direction === "backward" ? n(i, a) : (i.issues.push({
			code: "invalid_union",
			errors: [],
			note: "No matching discriminator",
			discriminator: t.discriminator,
			options: Array.from(r.value.keys()),
			input: o,
			path: [t.discriminator],
			inst: e
		}), i);
	};
}), Mo = /*@__PURE__*/ V("$ZodIntersection", (e, t) => {
	K.init(e, t), e._zod.parse = (e, n) => {
		let r = e.value, i = t.left._zod.run({
			value: r,
			issues: []
		}, n), a = t.right._zod.run({
			value: r,
			issues: []
		}, n);
		return i instanceof Promise || a instanceof Promise ? Promise.all([i, a]).then(([t, n]) => Po(e, t, n)) : Po(e, i, a);
	};
});
function No(e, t) {
	if (e === t || e instanceof Date && t instanceof Date && +e == +t) return {
		valid: !0,
		data: e
	};
	if (j(e) && j(t)) {
		let n = Object.keys(t), r = Object.keys(e).filter((e) => n.indexOf(e) !== -1), i = {
			...e,
			...t
		};
		Object.prototype.hasOwnProperty.call(i, "__proto__") && delete i.__proto__;
		for (let n of r) {
			if (n === "__proto__") continue;
			let r = No(e[n], t[n]);
			if (!r.valid) return {
				valid: !1,
				mergeErrorPath: [n, ...r.mergeErrorPath]
			};
			i[n] = r.data;
		}
		return {
			valid: !0,
			data: i
		};
	}
	if (Array.isArray(e) && Array.isArray(t)) {
		if (e.length !== t.length) return {
			valid: !1,
			mergeErrorPath: []
		};
		let n = [];
		for (let r = 0; r < e.length; r++) {
			let i = e[r], a = t[r], o = No(i, a);
			if (!o.valid) return {
				valid: !1,
				mergeErrorPath: [r, ...o.mergeErrorPath]
			};
			n.push(o.data);
		}
		return {
			valid: !0,
			data: n
		};
	}
	return {
		valid: !1,
		mergeErrorPath: []
	};
}
function Po(e, t, n) {
	let r = /* @__PURE__ */ new Map(), i, a = /* @__PURE__ */ new Map(), o = (e, t) => {
		let n;
		if (e.code === "unrecognized_keys" && !e.path?.length) i ??= e, n = e.keys;
		else if (e.code === "invalid_key" && e.origin === "record" && e.path?.length === 1) {
			let t = String(e.path[0]);
			a.has(t) || a.set(t, e), n = [t];
		} else return !1;
		for (let e of n) r.has(e) || r.set(e, {}), r.get(e)[t] = !0;
		return !0;
	};
	for (let n of t.issues) o(n, "l") || e.issues.push(n);
	for (let t of n.issues) o(t, "r") || e.issues.push(t);
	let s = [...r].filter(([, e]) => e.l && e.r).map(([e]) => e);
	if (s.length) {
		let t = i ? s.filter((e) => i.keys.includes(e)) : [];
		t.length && e.issues.push({
			...i,
			keys: t
		});
		for (let n of s) !t.includes(n) && a.has(n) && e.issues.push(a.get(n));
	}
	let c = No(t.value, n.value);
	if (!c.valid) {
		if (F(e)) return e;
		throw Error(`Unmergable intersection. Error path: ${JSON.stringify(c.mergeErrorPath)}`);
	}
	return e.value = c.data, e;
}
var Fo = /*@__PURE__*/ V("$ZodTuple", (e, t) => {
	K.init(e, t);
	let n = t.items, r = U.memoizer;
	r?.attach(e), e._zod.parse = (i, a) => {
		let o = i.value;
		if (!Array.isArray(o)) return i.issues.push({
			input: o,
			inst: e,
			expected: "tuple",
			code: "invalid_type"
		}), i;
		i.value = r ? r.alloc(e, i, [], a) : [];
		let s = [], c = Io(n, "optin"), l = Io(n, "optout");
		if (!t.rest) {
			if (o.length < c) return i.issues.push({
				code: "too_small",
				minimum: c,
				inclusive: !0,
				input: o,
				inst: e,
				origin: "array"
			}), i;
			o.length > n.length && i.issues.push({
				code: "too_big",
				maximum: n.length,
				inclusive: !0,
				input: o,
				inst: e,
				origin: "array"
			});
		}
		let u = Array(n.length);
		for (let e = 0; e < n.length; e++) {
			let t = n[e]._zod.run({
				value: o[e],
				issues: []
			}, a);
			t instanceof Promise ? s.push(t.then((t) => {
				u[e] = t;
			})) : u[e] = t;
		}
		if (t.rest) {
			let e = n.length - 1, r = o.slice(n.length);
			for (let n of r) {
				e++;
				let r = t.rest._zod.run({
					value: n,
					issues: []
				}, a);
				r instanceof Promise ? s.push(r.then((t) => Lo(t, i, e))) : Lo(r, i, e);
			}
		}
		return s.length ? Promise.all(s).then(() => Ro(u, i, n, o, l)) : Ro(u, i, n, o, l);
	};
});
function Io(e, t) {
	for (let n = e.length - 1; n >= 0; n--) if (!(t === "optin" ? e[n]._zod.optin !== void 0 : e[n]._zod.optout === "optional")) return n + 1;
	return 0;
}
function Lo(e, t, n) {
	e.issues.length && t.issues.push(...I(n, e.issues)), t.value[n] = e.value;
}
function Ro(e, t, n, r, i) {
	for (let a = 0; a < n.length; a++) {
		let o = e[a], s = a < r.length;
		if (!s && a >= i && n[a]._zod.optin === "optional") {
			t.value.length = a;
			break;
		}
		if (o.issues.length) {
			if (!s && a >= i) {
				t.value.length = a;
				break;
			}
			t.issues.push(...I(a, o.issues));
		}
		t.value[a] = o.value;
	}
	for (let e = t.value.length - 1; e >= r.length && n[e]._zod.optout === "optional" && t.value[e] === void 0; e--) t.value.length = e;
	return t;
}
var zo = /*@__PURE__*/ V("$ZodRecord", (e, t) => {
	K.init(e, t);
	let n = U.memoizer;
	n?.attach(e), e._zod.parse = (r, i) => {
		let a = r.value;
		if (!j(a)) return r.issues.push({
			expected: "record",
			code: "invalid_type",
			input: a,
			inst: e
		}), r;
		let o = [], s = t.keyType._zod.values;
		if (s && !t.partial) {
			r.value = n ? n.alloc(e, r, {}, i) : {};
			let c = /* @__PURE__ */ new Set();
			for (let n of s) if (typeof n == "string" || typeof n == "number" || typeof n == "symbol") {
				if (c.add(typeof n == "number" ? n.toString() : n), n === "__proto__") continue;
				let s = t.keyType._zod.run({
					value: n,
					issues: []
				}, i);
				if (s instanceof Promise) throw Error("Async schemas not supported in object keys currently");
				if (s.issues.length) {
					r.issues.push({
						code: "invalid_key",
						origin: "record",
						issues: s.issues.map((e) => L(e, i, W())),
						input: n,
						path: [n],
						inst: e
					});
					continue;
				}
				let l = s.value;
				if (l === "__proto__") continue;
				let u = t.valueType._zod.run({
					value: a[n],
					issues: []
				}, i);
				u instanceof Promise ? o.push(u.then((e) => {
					e.issues.length && r.issues.push(...I(n, e.issues)), r.value[l] = e.value;
				})) : (u.issues.length && r.issues.push(...I(n, u.issues)), r.value[l] = u.value);
			}
			let l;
			for (let e in a) if (!c.has(e)) {
				if (t.mode === "loose") {
					if (e === "__proto__") continue;
					r.value[e] = a[e];
				} else l ??= [], l.push(e);
			}
			l && l.length > 0 && r.issues.push({
				code: "unrecognized_keys",
				input: a,
				inst: e,
				keys: l,
				continue: !0
			});
		} else {
			r.value = n ? n.alloc(e, r, {}, i) : {};
			let c;
			for (let n of Reflect.ownKeys(a)) {
				if (n === "__proto__" || !Object.prototype.propertyIsEnumerable.call(a, n)) continue;
				let l = t.keyType._zod.run({
					value: n,
					issues: []
				}, i);
				if (l instanceof Promise) throw Error("Async schemas not supported in object keys currently");
				if (typeof n == "string" && ia.test(n) && l.issues.length) {
					let e = t.keyType._zod.run({
						value: Number(n),
						issues: []
					}, i);
					if (e instanceof Promise) throw Error("Async schemas not supported in object keys currently");
					e.issues.length === 0 && (l = e);
				}
				if (l.issues.length) {
					t.mode === "loose" ? r.value[n] = a[n] : s ? (c ??= [], c.push(n)) : r.issues.push({
						code: "invalid_key",
						origin: "record",
						issues: l.issues.map((e) => L(e, i, W())),
						input: n,
						path: [n],
						inst: e
					});
					continue;
				}
				let u = l.value;
				if (u === "__proto__") continue;
				let d = t.valueType._zod.run({
					value: a[n],
					issues: []
				}, i);
				d instanceof Promise ? o.push(d.then((e) => {
					e.issues.length && r.issues.push(...I(n, e.issues)), r.value[u] = e.value;
				})) : (d.issues.length && r.issues.push(...I(n, d.issues)), r.value[u] = d.value);
			}
			c && c.length > 0 && r.issues.push({
				code: "unrecognized_keys",
				input: a,
				inst: e,
				keys: c,
				continue: !0
			});
		}
		return o.length ? Promise.all(o).then(() => r) : r;
	};
}), Bo = /*@__PURE__*/ V("$ZodEnum", (e, t) => {
	K.init(e, t);
	let n = or(t.entries), r = new Set(n);
	e._zod.values = r;
	let i = n.filter((e) => xr.has(typeof e));
	e._zod.pattern = RegExp(i.length ? `^(${i.map((e) => M(e.toString())).join("|")})$` : "^[^\\s\\S]$"), e._zod.parse = (t, i) => {
		let a = t.value;
		return r.has(a) || t.issues.push({
			code: "invalid_value",
			values: n,
			input: a,
			inst: e
		}), t;
	};
}), Vo = /*@__PURE__*/ V("$ZodLiteral", (e, t) => {
	K.init(e, t);
	let n = new Set(t.values);
	e._zod.values = n, e._zod.pattern = RegExp(t.values.length ? `^(${t.values.map((e) => typeof e == "string" ? M(e) : e ? M(e.toString()) : String(e)).join("|")})$` : "^[^\\s\\S]$"), e._zod.parse = (r, i) => {
		let a = r.value;
		return n.has(a) || r.issues.push({
			code: "invalid_value",
			values: t.values,
			input: a,
			inst: e
		}), r;
	};
}), Ho = /*@__PURE__*/ V("$ZodTransform", (e, t) => {
	K.init(e, t), e._zod.optin = "optional", U.memoizer?.guard(e), e._zod.parse = (n, r) => {
		if (r.direction === "backward") throw new $r(e.constructor.name);
		let i = t.transform(n.value, n);
		if (r.async) return (i instanceof Promise ? i : Promise.resolve(i)).then((e) => (n.value = e, n));
		if (i instanceof Promise) throw new H();
		return n.value = i, n;
	};
});
function Uo(e, t) {
	return e.value = t.issues.length ? void 0 : t.value, e;
}
var Wo = /*@__PURE__*/ V("$ZodOptional", (e, t) => {
	K.init(e, t), B(e, "optin", (e) => e.def.innerType._zod.optin === "defaulted" ? "defaulted" : "optional"), e._zod.optout = "optional", B(e, "values", (e) => {
		let t = e.def.innerType._zod.values;
		return t ? /* @__PURE__ */ new Set([...t, void 0]) : void 0;
	}), B(e, "pattern", (e) => {
		let t = e.def.innerType._zod.pattern;
		return t ? RegExp(`^(${dr(t.source)})?$`) : void 0;
	}), e._zod.parse = (e, n) => {
		if (e.value === void 0) {
			if (t.innerType._zod.optin !== "defaulted") return e;
			let r = t.innerType._zod.run({
				value: e.value,
				issues: []
			}, n);
			return r instanceof Promise ? r.then((t) => Uo(e, t)) : Uo(e, r);
		}
		return t.innerType._zod.run(e, n);
	};
}), Go = /*@__PURE__*/ V("$ZodExactOptional", (e, t) => {
	Wo.init(e, t), B(e, "values", (e) => e.def.innerType._zod.values), B(e, "pattern", (e) => e.def.innerType._zod.pattern), e._zod.parse = (e, n) => t.innerType._zod.run(e, n);
}), Ko = /*@__PURE__*/ V("$ZodNullable", (e, t) => {
	K.init(e, t), B(e, "optin", (e) => e.def.innerType._zod.optin), B(e, "optout", (e) => e.def.innerType._zod.optout), B(e, "pattern", (e) => {
		let t = e.def.innerType._zod.pattern;
		return t ? RegExp(`^(${dr(t.source)}|null)$`) : void 0;
	}), B(e, "values", (e) => e.def.innerType._zod.values ? /* @__PURE__ */ new Set([...e.def.innerType._zod.values, null]) : void 0), e._zod.parse = (e, n) => e.value === null ? e : t.innerType._zod.run(e, n);
}), qo = /*@__PURE__*/ V("$ZodDefault", (e, t) => {
	K.init(e, t), e._zod.optin = "defaulted", B(e, "values", (e) => e.def.innerType._zod.values), e._zod.parse = (e, n) => {
		if (n.direction === "backward") return t.innerType._zod.run(e, n);
		if (e.value === void 0) return e.value = t.defaultValue, e;
		let r = t.innerType._zod.run(e, n);
		return r instanceof Promise ? r.then((e) => Jo(e, t)) : Jo(r, t);
	};
});
function Jo(e, t) {
	return e.value === void 0 && (e.value = t.defaultValue), e;
}
var Yo = /*@__PURE__*/ V("$ZodPrefault", (e, t) => {
	K.init(e, t), e._zod.optin = "defaulted", B(e, "values", (e) => e.def.innerType._zod.values), e._zod.parse = (e, n) => (n.direction === "backward" || e.value === void 0 && (e.value = t.defaultValue), t.innerType._zod.run(e, n));
}), Xo = /*@__PURE__*/ V("$ZodNonOptional", (e, t) => {
	K.init(e, t), B(e, "values", (e) => {
		let t = e.def.innerType._zod.values;
		return t ? new Set([...t].filter((e) => e !== void 0)) : void 0;
	}), e._zod.parse = (n, r) => {
		let i = t.innerType._zod.run(n, r);
		return i instanceof Promise ? i.then((t) => Zo(t, e)) : Zo(i, e);
	};
});
function Zo(e, t) {
	return !e.issues.length && e.value === void 0 && e.issues.push({
		code: "invalid_type",
		expected: "nonoptional",
		input: e.value,
		inst: t
	}), e;
}
function Qo(e, t, n, r) {
	return t.issues.length ? (e.value = n.catchValue({
		...t,
		value: e.value,
		error: { issues: t.issues.map((e) => L(e, r, W())) },
		input: e.value
	}), e) : (e.value = t.value, t.memo && (e.memo = !0), e);
}
var $o = /*@__PURE__*/ V("$ZodCatch", (e, t) => {
	K.init(e, t), B(e, "optin", (e) => e.def.innerType._zod.optin === "defaulted" ? "defaulted" : "optional"), B(e, "optout", (e) => e.def.innerType._zod.optout), B(e, "values", (e) => e.def.innerType._zod.values), e._zod.parse = (e, n) => {
		if (n.direction === "backward") return t.innerType._zod.run(e, n);
		let r = t.innerType._zod.run({
			value: e.value,
			issues: []
		}, n);
		return r instanceof Promise ? r.then((r) => Qo(e, r, t, n)) : Qo(e, r, t, n);
	};
}), es = /*@__PURE__*/ V("$ZodNaN", (e, t) => {
	K.init(e, t), e._zod.parse = (t, n) => ((typeof t.value != "number" || !Number.isNaN(t.value)) && t.issues.push({
		input: t.value,
		inst: e,
		expected: "nan",
		code: "invalid_type"
	}), t);
}), ts = /*@__PURE__*/ V("$ZodPipe", (e, t) => {
	K.init(e, t), B(e, "values", (e) => e.def.in._zod.values), B(e, "optin", (e) => e.def.in._zod.optin), B(e, "optout", (e) => e.def.out._zod.optout), B(e, "propValues", (e) => e.def.in._zod.propValues), e._zod.parse = (e, n) => {
		if (n.direction === "backward") {
			let r = t.out._zod.run(e, n);
			return r instanceof Promise ? r.then((e) => ns(e, t.in, n)) : ns(r, t.in, n);
		}
		let r = t.in._zod.run(e, n);
		return r instanceof Promise ? r.then((e) => ns(e, t.out, n)) : ns(r, t.out, n);
	};
});
function ns(e, t, n) {
	return e.issues.some((e) => e.code !== "unrecognized_keys") ? (e.aborted = !0, e) : t._zod.run({
		value: e.value,
		issues: e.issues
	}, n);
}
var rs = /*@__PURE__*/ V("$ZodReadonly", (e, t) => {
	K.init(e, t), B(e, "propValues", (e) => e.def.innerType._zod.propValues), B(e, "values", (e) => e.def.innerType._zod.values), B(e, "optin", (e) => e.def.innerType?._zod?.optin), B(e, "optout", (e) => e.def.innerType?._zod?.optout), e._zod.parse = (e, n) => {
		if (n.direction === "backward") return t.innerType._zod.run(e, n);
		let r = t.innerType._zod.run(e, n);
		return r instanceof Promise ? r.then(is) : is(r);
	};
});
function is(e) {
	return e.memo || (e.value = Object.freeze(e.value)), e;
}
var as = /*@__PURE__*/ V("$ZodLazy", (e, t) => {
	K.init(e, t), mr(e._zod, "innerType", () => {
		let e = t;
		return e._cachedInner ||= t.getter(), e._cachedInner;
	}), B(e, "pattern", (e) => e.innerType?._zod?.pattern), B(e, "propValues", (e) => e.innerType?._zod?.propValues), B(e, "optin", (e) => e.innerType?._zod?.optin ?? void 0), B(e, "optout", (e) => e.innerType?._zod?.optout ?? void 0), e._zod.parse = (t, n) => e._zod.innerType._zod.run(t, n);
}), os = /*@__PURE__*/ V("$ZodCustom", (e, t) => {
	G.init(e, t), K.init(e, t), e._zod.parse = (e, t) => e, e._zod.check = (n) => {
		let r = n.value, i = t.fn(r);
		if (i instanceof Promise) return i.then((t) => ss(t, n, r, e));
		ss(i, n, r, e);
	};
});
function ss(e, t, n, r) {
	if (!e) {
		let e = {
			code: "custom",
			input: n,
			inst: r,
			path: [...r._zod.def.path ?? []],
			continue: !r._zod.def.abort
		};
		r._zod.def.params && (e.params = r._zod.def.params), t.issues.push(zr(e));
	}
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/memoizer.js
var cs = class extends Error {
	constructor() {
		super("Cannot parse a reference cycle that closes through a transform"), this.name = "ZodCyclicError";
	}
}, ls = "~memo", us = [];
function ds(e) {
	return e.map((e) => e.path ? {
		...e,
		path: e.path.slice()
	} : { ...e });
}
var fs = /*@__PURE__*/ new WeakMap();
function ps(e, t) {
	let n = fs.get(e);
	if (n !== void 0) return n;
	if (t.has(e)) return !0;
	t.add(e);
	let r = !1, i = (e) => {
		!r && e?._zod && ps(e, t) && (r = !0);
	}, a = e._zod.def;
	switch (a.type) {
		case "object":
			for (let e of Reflect.ownKeys(a.shape)) i(a.shape[e]);
			i(a.catchall);
			break;
		case "array":
			i(a.element);
			break;
		case "tuple":
			for (let e of a.items) i(e);
			i(a.rest);
			break;
		case "record":
		case "map":
			i(a.keyType), i(a.valueType);
			break;
		case "set":
			i(a.valueType);
			break;
		case "union":
			for (let e of a.options) i(e);
			break;
		case "intersection":
			i(a.left), i(a.right);
			break;
		case "optional":
		case "nullable":
		case "default":
		case "prefault":
		case "catch":
		case "readonly":
		case "nonoptional":
		case "promise":
		case "success":
			i(a.innerType);
			break;
		case "pipe":
			i(a.in), i(a.out);
			break;
		case "function":
			i(a.input), i(a.output);
			break;
		case "lazy":
			i(e._zod.innerType);
			break;
		case "template_literal":
		case "string":
		case "number":
		case "int":
		case "boolean":
		case "bigint":
		case "symbol":
		case "undefined":
		case "null":
		case "void":
		case "never":
		case "any":
		case "unknown":
		case "date":
		case "nan":
		case "enum":
		case "literal":
		case "file":
		case "transform":
		case "custom": break;
		default: for (let e in a) {
			let t = Object.getOwnPropertyDescriptor(a, e);
			if (!t || t.get) continue;
			let n = t.value;
			if (!(!n || typeof n != "object")) {
				if (n._zod) i(n);
				else if (Array.isArray(n)) for (let e of n) i(e);
			}
		}
	}
	return t.delete(e), fs.set(e, r), r;
}
function ms(e, t) {
	let n = e.buckets.get(t);
	return n || (n = /* @__PURE__ */ new Map(), e.buckets.set(t, n)), n;
}
var hs, gs = [], _s = {
	alloc(e, t, n) {
		let r = hs;
		if (!r) return n;
		hs = void 0;
		let i = {
			value: n,
			issues: null
		};
		return r.set(t.value, i), gs.push(i), n;
	},
	guard(e) {
		var t;
		(t = e._zod).deferred ?? (t.deferred = []), e._zod.deferred.push(() => {
			let t = e._zod.parse, n = (e, n) => {
				if (n.direction !== "backward" && ys(n, e.value)) throw new cs();
				return t(e, n);
			};
			e._zod.parse = n, e._zod.run === t && (e._zod.run = n);
		});
	},
	attach(e) {
		var t;
		let n, r, i;
		(t = e._zod).deferred ?? (t.deferred = []), e._zod.deferred.push(() => {
			let t = e._zod.parse, a = (o, s) => {
				if (n === void 0 && (n = ps(e, /* @__PURE__ */ new Set()), !n)) return e._zod.parse = t, e._zod.run === a && (e._zod.run = t), t(o, s);
				let c = o.value;
				if (typeof c != "object" || !c) return t(o, s);
				let l = s[ls];
				l || (l = {
					buckets: /* @__PURE__ */ new Map(),
					backEdges: void 0
				}, s[ls] = l);
				let u;
				r === s ? u = i : (u = ms(l, e), r = s, i = u);
				let d = u.get(c);
				if (d) return o.value = d.value, d.issues ? d.issues.length && o.issues.push(...ds(d.issues)) : (o.memo = !0, l.backEdges ?? (l.backEdges = /* @__PURE__ */ new Set()), l.backEdges.add(d.value)), o;
				hs = u;
				let f = gs.length, p = t(o, s);
				hs = void 0;
				let m = gs.length > f ? gs.pop() : void 0;
				return p instanceof Promise ? p.then((e) => (m && (m.issues = e.issues.length ? ds(e.issues) : us), e)) : (m && (m.issues = p.issues.length ? ds(p.issues) : us), p);
			};
			e._zod.parse = a, e._zod.run === t && (e._zod.run = a);
		});
	}
};
function vs() {
	return _s;
}
function ys(e, t) {
	let n = e[ls]?.backEdges;
	return n !== void 0 && typeof t == "object" && !!t && n.has(t);
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/locales/en.js
var bs = () => {
	let e = {
		string: {
			unit: "characters",
			verb: "to have"
		},
		file: {
			unit: "bytes",
			verb: "to have"
		},
		array: {
			unit: "items",
			verb: "to have"
		},
		set: {
			unit: "items",
			verb: "to have"
		},
		map: {
			unit: "entries",
			verb: "to have"
		}
	};
	function t(t) {
		return e[t] ?? null;
	}
	let n = {
		regex: "input",
		email: "email address",
		url: "URL",
		emoji: "emoji",
		uuid: "UUID",
		uuidv4: "UUIDv4",
		uuidv6: "UUIDv6",
		nanoid: "nanoid",
		guid: "GUID",
		cuid: "cuid",
		cuid2: "cuid2",
		ulid: "ULID",
		xid: "XID",
		ksuid: "KSUID",
		datetime: "ISO datetime",
		date: "ISO date",
		time: "ISO time",
		duration: "ISO duration",
		ipv4: "IPv4 address",
		ipv6: "IPv6 address",
		mac: "MAC address",
		cidrv4: "IPv4 range",
		cidrv6: "IPv6 range",
		base64: "base64-encoded string",
		base64url: "base64url-encoded string",
		json_string: "JSON string",
		e164: "E.164 number",
		credit_card: "credit card number",
		jwt: "JWT",
		template_literal: "input"
	}, r = { nan: "NaN" };
	function i(e, t) {
		return e === "number" && typeof t == "number" && !Number.isFinite(t) ? String(t) : r[e] ?? e;
	}
	return (e) => {
		switch (e.code) {
			case "invalid_type": return `Invalid input: expected ${i(e.expected)}, received ${i(Rr(e.input), e.input)}`;
			case "invalid_value": return e.values.length === 1 ? `Invalid input: expected ${Sr(e.values[0])}` : `Invalid option: expected one of ${sr(e.values, "|")}`;
			case "too_big": {
				let n = e.exact ? "exactly " : e.inclusive ? "<=" : "<", r = t(e.origin);
				return r ? `Too big: expected ${e.origin ?? "value"} to have ${n}${e.maximum.toString()} ${r.unit ?? "elements"}` : `Too big: expected ${e.origin ?? "value"} to be ${n}${e.maximum.toString()}`;
			}
			case "too_small": {
				let n = e.exact ? "exactly " : e.inclusive ? ">=" : ">", r = t(e.origin);
				return r ? `Too small: expected ${e.origin} to have ${n}${e.minimum.toString()} ${r.unit}` : `Too small: expected ${e.origin} to be ${n}${e.minimum.toString()}`;
			}
			case "invalid_format": {
				let t = e;
				return t.format === "starts_with" ? `Invalid string: must start with "${t.prefix}"` : t.format === "ends_with" ? `Invalid string: must end with "${t.suffix}"` : t.format === "includes" ? `Invalid string: must include "${t.includes}"` : t.format === "regex" ? `Invalid string: must match pattern ${t.pattern}` : `Invalid ${n[t.format] ?? e.format}`;
			}
			case "not_multiple_of": return `Invalid number: must be a multiple of ${e.divisor}`;
			case "unrecognized_keys": return `Unrecognized key${e.keys.length > 1 ? "s" : ""}: ${sr(e.keys, ", ")}`;
			case "invalid_key": return `Invalid key in ${e.origin}`;
			case "invalid_union": return e.options && Array.isArray(e.options) && e.options.length > 0 ? `Invalid discriminator value. Expected ${e.options.map((e) => `'${e}'`).join(" | ")}` : e.inclusive === !1 ? "Invalid input: more than one option matched" : "Invalid input";
			case "invalid_element": return `Invalid value in ${e.origin}`;
			default: return "Invalid input";
		}
	};
};
function xs() {
	return { localeError: bs() };
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/registries.js
var Ss, Cs = class {
	constructor() {
		this._map = /* @__PURE__ */ new WeakMap(), this._idmap = /* @__PURE__ */ new Map();
	}
	add(e, ...t) {
		let n = t[0];
		return this._map.set(e, n), n && typeof n == "object" && "id" in n && this._idmap.set(n.id, e), this;
	}
	clear() {
		return this._map = /* @__PURE__ */ new WeakMap(), this._idmap = /* @__PURE__ */ new Map(), this;
	}
	remove(e) {
		let t = this._map.get(e);
		return t && typeof t == "object" && "id" in t && this._idmap.delete(t.id), this._map.delete(e), this;
	}
	get(e) {
		let t = e._zod.parent;
		if (t) {
			let n = { ...this.get(t) ?? {} };
			delete n.id;
			let r = {
				...n,
				...this._map.get(e)
			};
			return Object.keys(r).length ? r : void 0;
		}
		return this._map.get(e);
	}
	has(e) {
		return this._map.has(e);
	}
};
function ws() {
	return new Cs();
}
(Ss = globalThis).__zod_globalRegistry ?? (Ss.__zod_globalRegistry = ws());
var Ts = globalThis.__zod_globalRegistry;
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/api.js
// @__NO_SIDE_EFFECTS__
function Es(e, t) {
	return new e({
		type: "string",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ds(e, t) {
	return new e({
		type: "string",
		coerce: !0,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Os(e, t) {
	return new e({
		type: "string",
		format: "email",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function ks(e, t) {
	return new e({
		type: "string",
		format: "guid",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function As(e, t) {
	return new e({
		type: "string",
		format: "uuid",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function js(e, t) {
	return new e({
		type: "string",
		format: "uuid",
		check: "string_format",
		abort: !1,
		version: "v4",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ms(e, t) {
	return new e({
		type: "string",
		format: "uuid",
		check: "string_format",
		abort: !1,
		version: "v6",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ns(e, t) {
	return new e({
		type: "string",
		format: "uuid",
		check: "string_format",
		abort: !1,
		version: "v7",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ps(e, t) {
	return new e({
		type: "string",
		format: "url",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Fs(e, t) {
	return new e({
		type: "string",
		format: "emoji",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Is(e, t) {
	return new e({
		type: "string",
		format: "nanoid",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ls(e, t) {
	return new e({
		type: "string",
		format: "cuid",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Rs(e, t) {
	return new e({
		type: "string",
		format: "cuid2",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function zs(e, t) {
	return new e({
		type: "string",
		format: "ulid",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Bs(e, t) {
	return new e({
		type: "string",
		format: "xid",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Vs(e, t) {
	return new e({
		type: "string",
		format: "ksuid",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Hs(e, t) {
	return new e({
		type: "string",
		format: "ipv4",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Us(e, t) {
	return new e({
		type: "string",
		format: "ipv6",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ws(e, t) {
	return new e({
		type: "string",
		format: "cidrv4",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Gs(e, t) {
	return new e({
		type: "string",
		format: "cidrv6",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ks(e, t) {
	return new e({
		type: "string",
		format: "base64",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function qs(e, t) {
	return new e({
		type: "string",
		format: "base64url",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Js(e, t) {
	return new e({
		type: "string",
		format: "e164",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Ys(e, t) {
	return new e({
		type: "string",
		format: "jwt",
		check: "string_format",
		abort: !1,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Xs(e, t) {
	return new e({
		type: "string",
		format: "datetime",
		check: "string_format",
		offset: !1,
		local: !1,
		precision: null,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Zs(e, t) {
	return new e({
		type: "string",
		format: "date",
		check: "string_format",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function Qs(e, t) {
	return new e({
		type: "string",
		format: "time",
		check: "string_format",
		precision: null,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function $s(e, t) {
	return new e({
		type: "string",
		format: "duration",
		check: "string_format",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function ec(e, t) {
	return new e({
		type: "number",
		checks: [],
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function tc(e, t) {
	return new e({
		type: "number",
		coerce: !0,
		checks: [],
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function nc(e, t) {
	return new e({
		type: "number",
		check: "number_format",
		abort: !1,
		format: "safeint",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function rc(e, t) {
	return new e({
		type: "boolean",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function ic(e, t) {
	return new e({
		type: "null",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function ac(e) {
	return new e({ type: "any" });
}
// @__NO_SIDE_EFFECTS__
function oc(e) {
	return new e({ type: "unknown" });
}
// @__NO_SIDE_EFFECTS__
function sc(e, t) {
	return new e({
		type: "never",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function cc(e, t) {
	return new e({
		type: "date",
		coerce: !0,
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function lc(e, t) {
	return new e({
		type: "nan",
		...P(t)
	});
}
// @__NO_SIDE_EFFECTS__
function uc(e, t) {
	return new da({
		check: "less_than",
		...P(t),
		value: e,
		inclusive: !1
	});
}
// @__NO_SIDE_EFFECTS__
function dc(e, t) {
	return new da({
		check: "less_than",
		...P(t),
		value: e,
		inclusive: !0
	});
}
// @__NO_SIDE_EFFECTS__
function fc(e, t) {
	return new fa({
		check: "greater_than",
		...P(t),
		value: e,
		inclusive: !1
	});
}
// @__NO_SIDE_EFFECTS__
function pc(e, t) {
	return new fa({
		check: "greater_than",
		...P(t),
		value: e,
		inclusive: !0
	});
}
// @__NO_SIDE_EFFECTS__
function mc(e, t) {
	return new pa({
		check: "multiple_of",
		...P(t),
		value: e
	});
}
// @__NO_SIDE_EFFECTS__
function hc(e, t) {
	return new ha({
		check: "max_length",
		...P(t),
		maximum: e
	});
}
// @__NO_SIDE_EFFECTS__
function gc(e, t) {
	return new ga({
		check: "min_length",
		...P(t),
		minimum: e
	});
}
// @__NO_SIDE_EFFECTS__
function _c(e, t) {
	return new _a({
		check: "length_equals",
		...P(t),
		length: e
	});
}
// @__NO_SIDE_EFFECTS__
function vc(e, t) {
	return new ya({
		check: "string_format",
		format: "regex",
		...P(t),
		pattern: e
	});
}
// @__NO_SIDE_EFFECTS__
function yc(e) {
	return new ba({
		check: "string_format",
		format: "lowercase",
		...P(e)
	});
}
// @__NO_SIDE_EFFECTS__
function bc(e) {
	return new xa({
		check: "string_format",
		format: "uppercase",
		...P(e)
	});
}
// @__NO_SIDE_EFFECTS__
function xc(e, t) {
	return new Sa({
		check: "string_format",
		format: "includes",
		...P(t),
		includes: e
	});
}
// @__NO_SIDE_EFFECTS__
function Sc(e, t) {
	return new Ca({
		check: "string_format",
		format: "starts_with",
		...P(t),
		prefix: e
	});
}
// @__NO_SIDE_EFFECTS__
function Cc(e, t) {
	return new wa({
		check: "string_format",
		format: "ends_with",
		...P(t),
		suffix: e
	});
}
// @__NO_SIDE_EFFECTS__
function wc(e) {
	return new Ta({
		check: "overwrite",
		tx: e
	});
}
// @__NO_SIDE_EFFECTS__
function Tc(e) {
	return /* @__PURE__ */ wc((t) => t.normalize(e));
}
// @__NO_SIDE_EFFECTS__
function Ec() {
	return /* @__PURE__ */ wc((e) => e.trim());
}
// @__NO_SIDE_EFFECTS__
function Dc() {
	return /* @__PURE__ */ wc((e) => e.toLowerCase());
}
// @__NO_SIDE_EFFECTS__
function Oc() {
	return /* @__PURE__ */ wc((e) => e.toUpperCase());
}
// @__NO_SIDE_EFFECTS__
function kc() {
	return /* @__PURE__ */ wc((e) => gr(e));
}
// @__NO_SIDE_EFFECTS__
function Ac(e, t, n) {
	return new e({
		type: "array",
		element: t,
		...P(n)
	});
}
// @__NO_SIDE_EFFECTS__
function jc(e, t, n) {
	let r = P(n);
	return r.abort ??= !0, new e({
		type: "custom",
		check: "custom",
		fn: t,
		...r
	});
}
// @__NO_SIDE_EFFECTS__
function Mc(e, t, n) {
	return new e({
		type: "custom",
		check: "custom",
		fn: t,
		...P(n)
	});
}
// @__NO_SIDE_EFFECTS__
function Nc(e, t) {
	let n = /* @__PURE__ */ Pc((t) => (t.addIssue = (e) => {
		if (typeof e == "string") t.issues.push(zr(e, t.value, n._zod.def));
		else {
			let r = e;
			r.fatal && (r.continue = !1), r.code ??= "custom", "input" in r || (r.input = t.value), r.inst ??= n, r.continue ??= !n._zod.def.abort, t.issues.push(zr(r));
		}
	}, e(t.value, t)), t);
	return n;
}
// @__NO_SIDE_EFFECTS__
function Pc(e, t) {
	let n = new G({
		check: "custom",
		...P(t)
	});
	return n._zod.check = e, n;
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/core/to-json-schema.js
function Fc(e, ...t) {
	for (let n of t) for (let t of Reflect.ownKeys(n)) Object.prototype.propertyIsEnumerable.call(n, t) && k(e, t, n[t]);
	return e;
}
function Ic(e) {
	let t = e?.target ?? "draft-2020-12";
	return t === "draft-4" && (t = "draft-04"), t === "draft-7" && (t = "draft-07"), {
		processors: e.processors ?? {},
		metadataRegistry: e?.metadata ?? Ts,
		target: t,
		unrepresentable: e?.unrepresentable ?? "throw",
		override: e?.override ?? (() => {}),
		io: e?.io ?? "output",
		counter: 0,
		seen: /* @__PURE__ */ new Map(),
		sharedDefsExtractedFor: void 0,
		sharedEmitDoneFor: void 0,
		cycles: e?.cycles ?? "ref",
		reused: e?.reused ?? "inline",
		intersections: [],
		deferred: [],
		external: e?.external ?? void 0
	};
}
function J(e, t, n, r, i) {
	let a = typeof t.unrepresentable == "function" ? t.unrepresentable({
		zodSchema: e,
		path: r.path,
		message: i
	}) : t.unrepresentable;
	if (a === "any") return !1;
	if (a === void 0 || a === "throw") throw Error(i);
	return Object.assign(n, a), !0;
}
function Y(e, t, n = {
	path: [],
	schemaPath: []
}) {
	var r;
	let i = e._zod.def, a = t.seen.get(e);
	if (a) return a.count++, n.schemaPath.includes(e) && (a.cycle = n.path), a.schema;
	let o = {
		schema: {},
		count: 1,
		cycle: void 0,
		path: n.path
	};
	t.seen.set(e, o), t.sharedDefsExtractedFor = void 0, t.sharedEmitDoneFor = void 0;
	let s = e._zod.toJSONSchema?.();
	if (s) o.schema = s;
	else {
		let r = {
			...n,
			schemaPath: [...n.schemaPath, e],
			path: n.path
		};
		if (e._zod.processJSONSchema) e._zod.processJSONSchema(t, o.schema, r);
		else {
			let n = o.schema, a = t.processors[i.type];
			if (!a) throw Error(`[toJSONSchema]: Non-representable type encountered: ${i.type}`);
			a(e, t, n, r);
		}
		let a = e._zod.parent;
		a && (o.ref ||= a, Y(a, t, r), t.seen.get(a).isParent = !0);
	}
	let c = t.metadataRegistry.get(e);
	return c && Fc(o.schema, c), t.io === "input" && X(e) && (delete o.schema.examples, delete o.schema.default), t.io === "input" && "_prefault" in o.schema && ((r = o.schema).default ?? (r.default = o.schema._prefault)), delete o.schema._prefault, t.seen.get(e).schema;
}
function Lc(e) {
	return e.replace(/~/g, "~0").replace(/\//g, "~1");
}
function Rc(e, t) {
	let n = e.seen.get(t);
	if (!n) throw Error("Unprocessed schema. This is a bug in Zod.");
	if (e.external && e.sharedDefsExtractedFor === e.external) return;
	let r = /* @__PURE__ */ new Map();
	for (let t of e.seen.entries()) {
		let n = e.metadataRegistry.get(t[0])?.id;
		if (n) {
			let e = r.get(n);
			if (e && e !== t[0]) throw Error(`Duplicate schema id "${n}" detected during JSON Schema conversion. Two different schemas cannot share the same id when converted together.`);
			r.set(n, t[0]);
		}
	}
	let i = (t) => {
		let r = e.target === "draft-2020-12" ? "$defs" : "definitions";
		if (e.external) {
			let n = e.external.registry.get(t[0])?.id, i = e.external.uri ?? ((e) => e);
			if (n) return { ref: i(n) };
			let a = t[1].defId ?? t[1].schema.id ?? `schema${e.counter++}`;
			return t[1].defId = a, {
				defId: a,
				ref: `${i("__shared")}#/${r}/${Lc(a)}`
			};
		}
		let i = `#/${r}/`;
		if (t[1] === n && !t[1].schema.id) return { ref: "#" };
		let a = t[1].schema.id ?? `__schema${e.counter++}`;
		return {
			defId: a,
			ref: i + Lc(a)
		};
	}, a = (e) => {
		if (e[1].schema.$ref) return;
		let t = e[1], { ref: n, defId: r } = i(e);
		t.def = { ...t.schema }, r && (t.defId = r);
		let a = t.schema;
		for (let e in a) delete a[e];
		a.$ref = n;
	};
	if (e.cycles === "throw") for (let t of e.seen.entries()) {
		let e = t[1];
		if (e.cycle) throw Error(`Cycle detected: #/${e.cycle?.join("/")}/<root>

Set the \`cycles\` parameter to \`"ref"\` to resolve cyclical schemas with defs.`);
	}
	for (let n of e.seen.entries()) {
		let r = n[1];
		if (t === n[0]) {
			a(n);
			continue;
		}
		if (e.external) {
			let r = e.external.registry.get(n[0])?.id;
			if (t !== n[0] && r) {
				a(n);
				continue;
			}
		}
		if (e.metadataRegistry.get(n[0])?.id) {
			a(n);
			continue;
		}
		if (r.cycle) {
			a(n);
			continue;
		}
		if (r.count > 1 && e.reused === "ref") {
			a(n);
			continue;
		}
	}
	e.external && (e.sharedDefsExtractedFor = e.external);
}
function zc(e) {
	let t = e.anyOf;
	if (!Array.isArray(t) || t.length === 0 || e.type !== void 0) return;
	let n = [];
	for (let e of t) {
		if (!e || typeof e != "object") return;
		zc(e);
		let t = Object.keys(e);
		if (t.length !== 1 || t[0] !== "type") return;
		let r = e.type;
		for (let e of Array.isArray(r) ? r : [r]) {
			if (typeof e != "string") return;
			n.includes(e) || n.push(e);
		}
	}
	delete e.anyOf, e.type = n.length === 1 ? n[0] : n;
}
var Bc = /* @__PURE__ */ new Set([
	"type",
	"properties",
	"required",
	"additionalProperties"
]), Vc = ["oneOf", "anyOf"];
function Hc(e) {
	let t = e.additionalProperties;
	return t === void 0 || t === !1 || typeof t != "object" || !t ? null : Object.keys(t).length ? t : null;
}
function Uc(e) {
	let t = [];
	for (let n of e) {
		if (typeof n != "object" || n.type !== "object") return null;
		for (let e in n) if (!Bc.has(e)) return null;
		t.push(n);
	}
	let n = {}, r = /* @__PURE__ */ new Set();
	for (let e of t) {
		for (let r in e.properties) {
			if (Object.prototype.hasOwnProperty.call(n, r)) continue;
			let e = [];
			for (let n of t) {
				let t = n.properties?.[r] ?? Hc(n);
				t != null && (e.some((e) => JSON.stringify(e) === JSON.stringify(t)) || e.push(t));
			}
			k(n, r, e.length === 1 ? e[0] : Uc(e) ?? { allOf: e });
		}
		for (let t of e.required ?? []) r.add(t);
	}
	let i = {
		type: "object",
		properties: n
	};
	if (r.size && (i.required = [...r]), t.every((e) => e.additionalProperties === !1)) i.additionalProperties = !1;
	else {
		let e = [];
		for (let n of t) {
			let t = Hc(n);
			t && !e.some((e) => JSON.stringify(e) === JSON.stringify(t)) && e.push(t);
		}
		e.length === 1 ? i.additionalProperties = e[0] : e.length > 1 && (i.additionalProperties = { allOf: e });
	}
	return i;
}
function Wc(e) {
	let t = e.allOf;
	if (!Array.isArray(t) || t.length < 2) return;
	for (let t of Bc) if (t in e) return;
	let n = t.filter((e) => Vc.some((t) => Array.isArray(e[t]))), r = null;
	if (!n.length) r = Uc(t);
	else {
		let e = n[0], i = Vc.find((t) => Array.isArray(e[t]));
		if (Object.keys(e).length !== 1) return;
		let a = t.filter((t) => t !== e), o = e[i].map((e) => Uc([...a, e]));
		if (o.some((e) => !e)) return;
		r = { [i]: o };
	}
	r && (delete e.allOf, Fc(e, r));
}
function Gc(e, t) {
	let n = e.seen.get(t);
	if (!n) throw Error("Unprocessed schema. This is a bug in Zod.");
	let r = (t) => {
		let n = e.seen.get(t);
		if (n.ref === null) return;
		let i = n.def ?? n.schema, a = { ...i }, o = n.ref;
		if (n.ref = null, o) {
			r(o);
			let n = e.seen.get(o), s = n.schema;
			if (s.$ref && (e.target === "draft-07" || e.target === "draft-04" || e.target === "openapi-3.0") ? (i.allOf = i.allOf ?? [], i.allOf.push(s)) : Fc(i, s), Fc(i, a), t._zod.parent === o) for (let e in i) e !== "$ref" && e !== "allOf" && (e in a || delete i[e]);
			if (s.$ref && n.def) for (let e in i) e !== "$ref" && e !== "allOf" && e in n.def && JSON.stringify(i[e]) === JSON.stringify(n.def[e]) && delete i[e];
		}
		let s = t._zod.parent;
		if (s && s !== o) {
			r(s);
			let t = e.seen.get(s);
			if (t?.schema.$ref && (i.$ref = t.schema.$ref, t.def)) for (let e in i) e !== "$ref" && e !== "allOf" && e in t.def && JSON.stringify(i[e]) === JSON.stringify(t.def[e]) && delete i[e];
		}
		e.override({
			zodSchema: t,
			jsonSchema: i,
			path: n.path ?? []
		});
	};
	if (!e.external || e.sharedEmitDoneFor !== e.external) {
		for (let t of [...e.seen.entries()].reverse()) r(t[0]);
		if (e.target !== "openapi-3.0") for (let t of e.seen.entries()) zc(t[1].def ?? t[1].schema);
		for (let t of e.deferred) t();
		if (e.intersections.length) {
			let t = /* @__PURE__ */ new Map();
			for (let n of e.seen.values()) for (let e of [n.schema, n.def]) {
				let n = e?.allOf;
				if (!Array.isArray(n)) continue;
				let r = t.get(n);
				r ? r.push(e) : t.set(n, [e]);
			}
			for (let n of e.intersections) for (let e of t.get(n) ?? []) Wc(e);
		}
	}
	let i = {};
	if (e.target === "draft-2020-12" ? i.$schema = "https://json-schema.org/draft/2020-12/schema" : e.target === "draft-07" ? i.$schema = "http://json-schema.org/draft-07/schema#" : e.target === "draft-04" ? i.$schema = "http://json-schema.org/draft-04/schema#" : e.target, e.external?.uri) {
		let n = e.external.registry.get(t)?.id;
		if (!n) throw Error("Schema is missing an `id` property");
		i.$id = e.external.uri(n);
	}
	Fc(i, n.defId ? n.schema : n.def ?? n.schema);
	let a = e.metadataRegistry.get(t)?.id;
	a !== void 0 && i.id === a && delete i.id;
	let o = e.external?.defs ?? {};
	if (!e.external || e.sharedEmitDoneFor !== e.external) for (let t of e.seen.entries()) {
		let e = t[1];
		e.def && e.defId && (e.def.id === e.defId && delete e.def.id, k(o, e.defId, e.def));
	}
	e.external && (e.sharedEmitDoneFor = e.external), e.external || Object.keys(o).length > 0 && (e.target === "draft-2020-12" ? i.$defs = o : i.definitions = o);
	try {
		let n = JSON.parse(JSON.stringify(i));
		return Object.defineProperty(n, "~standard", {
			value: {
				...t["~standard"],
				jsonSchema: {
					input: qc(t, "input", e.processors),
					output: qc(t, "output", e.processors)
				}
			},
			enumerable: !1,
			writable: !1
		}), n;
	} catch {
		throw Error("Error converting schema to JSON.");
	}
}
function X(e, t) {
	let n = t ?? { seen: /* @__PURE__ */ new Set() };
	if (n.seen.has(e)) return !1;
	n.seen.add(e);
	let r = e._zod.def;
	if (r.type === "transform") return !0;
	if (r.type === "array") return X(r.element, n);
	if (r.type === "set") return X(r.valueType, n);
	if (r.type === "lazy") return X(r.getter(), n);
	if (r.type === "promise" || r.type === "optional" || r.type === "nonoptional" || r.type === "nullable" || r.type === "readonly" || r.type === "default" || r.type === "prefault" || r.type === "catch") return X(r.innerType, n);
	if (r.type === "intersection") return X(r.left, n) || X(r.right, n);
	if (r.type === "record" || r.type === "map") return X(r.keyType, n) || X(r.valueType, n);
	if (r.type === "pipe") return e._zod.traits.has("$ZodCodec") ? !0 : X(r.in, n) || X(r.out, n);
	if (r.type === "object") {
		for (let e in r.shape) if (X(r.shape[e], n)) return !0;
		return !1;
	}
	if (r.type === "union") {
		for (let e of r.options) if (X(e, n)) return !0;
		return !1;
	}
	if (r.type === "tuple") {
		for (let e of r.items) if (X(e, n)) return !0;
		return !!(r.rest && X(r.rest, n));
	}
	return !1;
}
var Kc = (e, t = {}) => (n) => {
	let r = Ic({
		...n,
		processors: t
	});
	return Y(e, r), Rc(r, e), Gc(r, e);
}, qc = (e, t, n = {}) => (r) => {
	let { libraryOptions: i, target: a } = r ?? {}, o = Ic({
		...i ?? {},
		target: a,
		io: t,
		processors: n
	});
	return Y(e, o), Rc(o, e), Gc(o, e);
}, Jc = {
	guid: "uuid",
	url: "uri",
	datetime: "date-time",
	json_string: "json-string",
	regex: ""
}, Yc = (e, t, n, r) => {
	let i = n;
	i.type = "string";
	let { minimum: a, maximum: o, format: s, patterns: c, contentEncoding: l, laxFormat: u } = e._zod.bag;
	if (typeof a == "number" && (i.minLength = a), typeof o == "number" && (i.maxLength = o), s && (i.format = Jc[s] ?? s, i.format === "" && delete i.format, (s === "time" || u) && delete i.format), l && (i.contentEncoding = l), c && c.size > 0) {
		let e = [...c];
		e.length === 1 ? i.pattern = e[0].source : e.length > 1 && (i.allOf = [...e.map((e) => ({
			...t.target === "draft-07" || t.target === "draft-04" || t.target === "openapi-3.0" ? { type: "string" } : {},
			pattern: e.source
		}))]);
	}
}, Xc = (e, t, n, r) => {
	let i = n, { minimum: a, maximum: o, format: s, multipleOf: c, exclusiveMaximum: l, exclusiveMinimum: u } = e._zod.bag;
	i.type = typeof s == "string" && s.includes("int") ? "integer" : "number";
	let d = typeof u == "number" && u >= (a ?? -Infinity), f = typeof l == "number" && l <= (o ?? Infinity), p = t.target === "draft-04" || t.target === "openapi-3.0";
	d ? p ? (i.minimum = u, i.exclusiveMinimum = !0) : i.exclusiveMinimum = u : typeof a == "number" && (i.minimum = a), f ? p ? (i.maximum = l, i.exclusiveMaximum = !0) : i.exclusiveMaximum = l : typeof o == "number" && (i.maximum = o), typeof c == "number" && (Number.isFinite(c) && c !== 0 ? i.multipleOf = Math.abs(c) : J(e, t, i, r, `A multipleOf divisor of ${c} cannot be represented in JSON Schema`));
}, Zc = (e, t, n, r) => {
	n.type = "boolean";
}, Qc = (e, t, n, r) => {
	J(e, t, n, r, "BigInt cannot be represented in JSON Schema");
}, $c = (e, t, n, r) => {
	J(e, t, n, r, "Symbols cannot be represented in JSON Schema");
}, el = (e, t, n, r) => {
	t.target === "openapi-3.0" ? (n.type = "string", n.nullable = !0, n.enum = [null]) : n.type = "null";
}, tl = (e, t, n, r) => {
	J(e, t, n, r, "Undefined cannot be represented in JSON Schema");
}, nl = (e, t, n, r) => {
	J(e, t, n, r, "Void cannot be represented in JSON Schema");
}, rl = (e, t, n, r) => {
	n.not = {};
}, il = (e, t, n, r) => {}, al = (e, t, n, r) => {}, ol = (e, t, n, r) => {
	J(e, t, n, r, "Date cannot be represented in JSON Schema");
}, sl = (e, t, n, r) => {
	let i = e._zod.def, a = or(i.entries);
	if (a.length === 0) {
		n.not = {};
		return;
	}
	a.every((e) => typeof e == "number") && (n.type = "number"), a.every((e) => typeof e == "string") && (n.type = "string"), n.enum = a;
}, cl = (e, t, n, r) => {
	let i = e._zod.def;
	if (i.values.length === 0) {
		n.not = {};
		return;
	}
	let a = [];
	for (let o of i.values) if (o === void 0) {
		if (J(e, t, n, r, "Literal `undefined` cannot be represented in JSON Schema")) return;
	} else if (typeof o == "bigint") {
		if (J(e, t, n, r, "BigInt literals cannot be represented in JSON Schema")) return;
		a.push(Number(o));
	} else a.push(o);
	if (a.length !== 0) {
		if (a.length === 1) {
			let e = a[0];
			n.type = e === null ? "null" : typeof e, t.target === "draft-04" || t.target === "openapi-3.0" ? n.enum = [e] : n.const = e;
		} else a.every((e) => typeof e == "number") && (n.type = "number"), a.every((e) => typeof e == "string") && (n.type = "string"), a.every((e) => typeof e == "boolean") && (n.type = "boolean"), a.every((e) => e === null) && (n.type = "null"), n.enum = a;
	}
}, ll = (e, t, n, r) => {
	J(e, t, n, r, "NaN cannot be represented in JSON Schema");
}, ul = (e, t, n, r) => {
	let i = n, a = e._zod.pattern;
	if (!a) throw Error("Pattern not found in template literal");
	i.type = "string", i.pattern = a.source;
}, dl = (e, t, n, r) => {
	let i = n, a = {
		type: "string",
		format: "binary",
		contentEncoding: "binary"
	}, { minimum: o, maximum: s, mime: c } = e._zod.bag;
	o !== void 0 && (a.minLength = o), s !== void 0 && (a.maxLength = s), c ? c.length === 1 ? (a.contentMediaType = c[0], Object.assign(i, a)) : (Object.assign(i, a), i.anyOf = c.map((e) => ({ contentMediaType: e }))) : Object.assign(i, a);
}, fl = (e, t, n, r) => {
	n.type = "boolean";
}, pl = (e, t, n, r) => {
	J(e, t, n, r, "Custom types cannot be represented in JSON Schema");
}, ml = (e, t, n, r) => {
	J(e, t, n, r, "Function types cannot be represented in JSON Schema");
}, hl = (e, t, n, r) => {
	J(e, t, n, r, "Transforms cannot be represented in JSON Schema");
}, gl = (e, t, n, r) => {
	J(e, t, n, r, "Map cannot be represented in JSON Schema");
}, _l = (e, t, n, r) => {
	J(e, t, n, r, "Set cannot be represented in JSON Schema");
}, vl = (e, t, n, r) => {
	let i = n, a = e._zod.def, { minimum: o, maximum: s } = e._zod.bag;
	typeof o == "number" && (i.minItems = o), typeof s == "number" && (i.maxItems = s), i.type = "array", i.items = Y(a.element, t, {
		...r,
		path: [...r.path, "items"]
	});
};
function yl(e) {
	let t = e._zod.def;
	return t.type === "pipe" && t.in._zod.traits.has("$ZodTransform") ? yl(t.out) : t.type === "catch" ? yl(t.innerType) : e._zod.optin;
}
var bl = (e, t, n, r) => {
	let i = n, a = e._zod.def, o = a.shape;
	if (Object.getOwnPropertySymbols(o).length && J(e, t, i, r, "Symbol keys cannot be represented in JSON Schema")) return;
	i.type = "object", i.properties = {};
	for (let e in o) k(i.properties, e, Y(o[e], t, {
		...r,
		path: [
			...r.path,
			"properties",
			e
		]
	}));
	let s = new Set(Object.keys(o)), c = new Set([...s].filter((e) => {
		let n = a.shape[e];
		return t.io === "input" ? yl(n) === void 0 : n._zod.optout === void 0;
	}));
	c.size > 0 && (i.required = Array.from(c)), a.catchall?._zod.def.type === "never" ? i.additionalProperties = !1 : a.catchall ? a.catchall && (i.additionalProperties = Y(a.catchall, t, {
		...r,
		path: [...r.path, "additionalProperties"]
	})) : t.io === "output" && (i.additionalProperties = !1);
}, xl = (e, t, n, r) => {
	let i = e._zod.def, a = i.inclusive === !1, o = i.options.map((e, n) => Y(e, t, {
		...r,
		path: [
			...r.path,
			a ? "oneOf" : "anyOf",
			n
		]
	}));
	a ? n.oneOf = o : n.anyOf = o;
}, Sl = (e, t, n, r) => {
	let i = e._zod.def, a = Y(i.left, t, {
		...r,
		path: [
			...r.path,
			"allOf",
			0
		]
	}), o = Y(i.right, t, {
		...r,
		path: [
			...r.path,
			"allOf",
			1
		]
	}), s = (e) => "allOf" in e && Object.keys(e).length === 1, c = [...s(a) ? a.allOf : [a], ...s(o) ? o.allOf : [o]];
	n.allOf = c, t.intersections.push(c);
}, Cl = (e, t, n, r) => {
	let i = n, a = e._zod.def;
	i.type = "array";
	let o = t.target === "draft-2020-12" ? "prefixItems" : "items", s = t.target === "draft-2020-12" || t.target === "openapi-3.0" ? "items" : "additionalItems", c = a.items.map((e, n) => Y(e, t, {
		...r,
		path: [
			...r.path,
			o,
			n
		]
	})), l = a.rest ? Y(a.rest, t, {
		...r,
		path: [
			...r.path,
			s,
			...t.target === "openapi-3.0" ? [a.items.length] : []
		]
	}) : null, u = a.items.length;
	for (; u > 0;) {
		let e = a.items[u - 1];
		if (!(t.io === "input" ? yl(e) !== void 0 : e._zod.optout === "optional")) break;
		u--;
	}
	let d = a.items.length, f = !a.rest;
	t.target === "draft-2020-12" ? (i.prefixItems = c, f ? i.items = !1 : l && (i.items = l), u > 0 && (i.minItems = u), f && (i.maxItems = d)) : t.target === "openapi-3.0" ? (i.items = { anyOf: c }, l && i.items.anyOf.push(l), u > 0 && (i.minItems = u), f && (i.maxItems = d)) : (i.items = c, f ? i.additionalItems = !1 : l && (i.additionalItems = l), u > 0 && (i.minItems = u), f && (i.maxItems = d));
	let { minimum: p, maximum: m } = e._zod.bag;
	typeof p == "number" && (i.minItems = p), typeof m == "number" && (i.maxItems = m);
};
function wl(e, t, n) {
	if (t.$ref) {
		if (n.has(t)) return t;
		n.add(t);
		let r = e.get(t)?.def;
		if (!r) return t;
		let i = wl(e, r, n);
		return i === r ? t : i;
	}
	for (let r of ["anyOf", "oneOf"]) {
		let i = t[r];
		if (!Array.isArray(i)) continue;
		let a = i.map((t) => wl(e, t, n));
		a.some((e, t) => e !== i[t]) && (t = {
			...t,
			[r]: a
		});
	}
	let r = Array.isArray(t.type) ? t.type : [t.type], i = !r.includes("string") && r.some((e) => e === "number" || e === "integer"), a = t.enum ?? (t.const === void 0 ? void 0 : [t.const]);
	if (!i && !a?.some((e) => typeof e == "number")) return t;
	let { minimum: o, maximum: s, exclusiveMinimum: c, exclusiveMaximum: l, multipleOf: u, format: d, id: f, ...p } = t;
	return p.enum ? p.enum = p.enum.map((e) => typeof e == "number" ? String(e) : e) : typeof p.const == "number" && (p.const = String(p.const)), i ? (p.type = "string", a || (p.pattern = (r.includes("number") ? ia : ra).source), p) : p;
}
var Tl = /* @__PURE__ */ new WeakMap();
function El(e) {
	let t = /* @__PURE__ */ new Map();
	for (let n of e.seen.values()) n.def && !t.has(n.schema) && t.set(n.schema, n);
	let n = /* @__PURE__ */ new Map();
	for (let r of Tl.get(e) ?? []) {
		let i = e.seen.get(r), a = (i?.def ?? i?.schema)?.propertyNames;
		if (!a || a === !0 || n.has(a)) continue;
		let o = wl(t, a, /* @__PURE__ */ new Set());
		o !== a && n.set(a, o);
	}
	if (n.size) for (let t of e.seen.values()) for (let e of [t.schema, t.def]) {
		let t = e && n.get(e.propertyNames);
		t && (e.propertyNames = t);
	}
}
var Dl = (e, t, n, r) => {
	let i = n, a = e._zod.def;
	i.type = "object";
	let o = a.keyType, s = o._zod.bag?.patterns;
	if (a.mode === "loose" && s && s.size > 0) {
		let e = Y(a.valueType, t, {
			...r,
			path: [
				...r.path,
				"patternProperties",
				"*"
			]
		});
		i.patternProperties = {};
		for (let t of s) k(i.patternProperties, t.source, e);
	} else {
		if (t.target === "draft-07" || t.target === "draft-2020-12") {
			i.propertyNames = Y(a.keyType, t, {
				...r,
				path: [...r.path, "propertyNames"]
			});
			let n = Tl.get(t);
			n || (n = [], Tl.set(t, n), t.deferred.push(() => El(t))), n.push(e);
		}
		i.additionalProperties = Y(a.valueType, t, {
			...r,
			path: [...r.path, "additionalProperties"]
		});
	}
	let c = o._zod.values, l = t.io === "input" && yl(a.valueType) !== void 0;
	if (c && !a.partial && !l) {
		let e = [...c].filter((e) => typeof e == "string" || typeof e == "number");
		e.length > 0 && (i.required = e.map(String));
	}
}, Ol = (e, t, n, r) => {
	let i = e._zod.def, a = Y(i.innerType, t, r), o = t.seen.get(e);
	t.target === "openapi-3.0" ? (o.ref = i.innerType, n.nullable = !0) : n.anyOf = [a, { type: "null" }];
}, kl = (e, t, n, r) => {
	let i = e._zod.def;
	Y(i.innerType, t, r);
	let a = t.seen.get(e);
	a.ref = i.innerType;
}, Al = Symbol();
function jl(e, t, n, r, i) {
	let a = !1, o = JSON.stringify(e, (e, t) => typeof t == "bigint" ? (a = !0, null) : t);
	return a ? (J(t, n, r, i, "BigInt defaults cannot be represented in JSON Schema"), Al) : JSON.parse(o);
}
var Ml = (e, t, n, r) => {
	let i = e._zod.def;
	Y(i.innerType, t, r);
	let a = t.seen.get(e);
	a.ref = i.innerType;
	let o = jl(i.defaultValue, e, t, n, r);
	o !== Al && (n.default = o);
}, Nl = (e, t, n, r) => {
	let i = e._zod.def;
	Y(i.innerType, t, r);
	let a = t.seen.get(e);
	if (a.ref = i.innerType, t.io !== "input") return;
	let o = jl(i.defaultValue, e, t, n, r);
	o !== Al && (n._prefault = o);
}, Pl = (e, t, n, r) => {
	let i = e._zod.def;
	Y(i.innerType, t, r);
	let a = t.seen.get(e);
	a.ref = i.innerType;
	let o;
	try {
		o = i.catchValue(void 0);
	} catch {
		J(e, t, n, r, "Dynamic catch values are not supported in JSON Schema");
		return;
	}
	n.default = o;
}, Fl = (e, t, n, r) => {
	let i = e._zod.def, a = i.in._zod.traits.has("$ZodTransform"), o = t.io === "input" ? a ? i.out : i.in : i.out;
	Y(o, t, r);
	let s = t.seen.get(e);
	s.ref = o;
}, Il = (e, t, n, r) => {
	let i = e._zod.def;
	Y(i.innerType, t, r);
	let a = t.seen.get(e);
	a.ref = i.innerType, n.readOnly = !0;
}, Ll = (e, t, n, r) => {
	let i = e._zod.def;
	Y(i.innerType, t, r);
	let a = t.seen.get(e);
	a.ref = i.innerType;
}, Rl = (e, t, n, r) => {
	let i = e._zod.def;
	Y(i.innerType, t, r);
	let a = t.seen.get(e);
	a.ref = i.innerType;
}, zl = (e, t, n, r) => {
	let i = e._zod.innerType;
	Y(i, t, r);
	let a = t.seen.get(e);
	a.ref = i;
}, Bl = {
	string: Yc,
	number: Xc,
	boolean: Zc,
	bigint: Qc,
	symbol: $c,
	null: el,
	undefined: tl,
	void: nl,
	never: rl,
	any: il,
	unknown: al,
	date: ol,
	enum: sl,
	literal: cl,
	nan: ll,
	template_literal: ul,
	file: dl,
	success: fl,
	custom: pl,
	function: ml,
	transform: hl,
	map: gl,
	set: _l,
	array: vl,
	object: bl,
	union: xl,
	intersection: Sl,
	tuple: Cl,
	record: Dl,
	nullable: Ol,
	nonoptional: kl,
	default: Ml,
	prefault: Nl,
	catch: Pl,
	pipe: Fl,
	readonly: Il,
	promise: Ll,
	optional: Rl,
	lazy: zl
};
function Vl(e, t) {
	if ("_idmap" in e) {
		let n = e, r = Ic({
			...t,
			processors: Bl
		}), i = {};
		for (let e of n._idmap.entries()) {
			let [t, n] = e;
			Y(n, r);
		}
		let a = {};
		r.external = {
			registry: n,
			uri: t?.uri,
			defs: i
		};
		for (let e of n._idmap.entries()) {
			let [t, n] = e;
			Rc(r, n), k(a, t, Gc(r, n));
		}
		return Object.keys(i).length > 0 && (a.__shared = { [r.target === "draft-2020-12" ? "$defs" : "definitions"]: i }), { schemas: a };
	}
	let n = Ic({
		...t,
		processors: Bl
	});
	return Y(e, n), Rc(n, e), Gc(n, e);
}
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/classic/errors.js
var Hl = /* @__PURE__ */ new WeakSet([Object.prototype, Error.prototype]);
function Ul(e, t, n) {
	Object.defineProperty(e, t, {
		configurable: !0,
		enumerable: !1,
		get() {
			let e = n(this);
			return Object.defineProperty(this, t, {
				value: e,
				configurable: !0,
				writable: !0
			}), e;
		},
		set(e) {
			Object.defineProperty(this, t, {
				value: e,
				configurable: !0,
				writable: !0
			});
		}
	});
}
var Wl = (e, t) => {
	si.init(e, t), e.name = "ZodError";
	let n = Object.getPrototypeOf(e);
	Hl.has(n) || (Hl.add(n), Ul(n, "format", (e) => (t) => di(e, t)), Ul(n, "flatten", (e) => (t) => ui(e, t)), Ul(n, "addIssue", (e) => (t) => {
		e.issues.push(t), e.message = JSON.stringify(e.issues, cr, 2);
	}), Ul(n, "addIssues", (e) => (t) => {
		e.issues.push(...t), e.message = JSON.stringify(e.issues, cr, 2);
	}), Object.defineProperty(n, "isEmpty", {
		configurable: !0,
		enumerable: !1,
		get() {
			return this.issues.length === 0;
		}
	}));
}, Gl = /*@__PURE__*/ V("ZodError", Wl), Z = /*@__PURE__*/ V("ZodError", Wl, void 0, { Parent: Error }), Kl = /* @__PURE__ */ hi(Z), ql = /* @__PURE__ */ gi(Z), Jl = /* @__PURE__ */ _i(Z), Yl = /* @__PURE__ */ yi(Z), Xl = /* @__PURE__ */ xi(Z), Zl = /* @__PURE__ */ Si(Z), Ql = /* @__PURE__ */ Ci(Z), $l = /* @__PURE__ */ wi(Z), eu = /* @__PURE__ */ Ti(Z), tu = /* @__PURE__ */ Ei(Z), nu = /* @__PURE__ */ Di(Z), ru = /* @__PURE__ */ Oi(Z);
//#endregion
//#region ../node_modules/.pnpm/zod@4.5.4/node_modules/zod/v4/classic/schemas.js
function iu() {
	U.localeError || W(xs());
}
function au() {
	U.memoizer || W({ memoizer: vs() });
}
var Q = /*@__PURE__*/ V("ZodType", (e, t) => (iu(), K.init(e, t), e.def = t, e.type = t.type, e), {
	check(...e) {
		let t = this.def;
		return this.clone(A(t, { checks: [...t.checks ?? [], ...e.map((e) => typeof e == "function" ? { _zod: {
			check: e,
			def: { check: "custom" },
			onattach: []
		} } : e)] }), { parent: !0 });
	},
	with(...e) {
		return this.check(...e);
	},
	clone(e, t) {
		return N(this, e, t);
	},
	brand() {
		return this;
	},
	register(e, t) {
		return e.add(this, t), this;
	},
	refine(e, t) {
		return this.check(Rd(e, t));
	},
	superRefine(e, t) {
		return this.check(zd(e, t));
	},
	overwrite(e) {
		return this.check(/* @__PURE__ */ wc(e));
	},
	optional() {
		return hd(this);
	},
	exactOptional() {
		return _d(this);
	},
	nullable() {
		return yd(this);
	},
	nullish() {
		return hd(yd(this));
	},
	nonoptional(e) {
		return Td(this, e);
	},
	array() {
		return Ju(this);
	},
	or(e) {
		return $u([this, e]);
	},
	and(e) {
		return rd(this, e);
	},
	transform(e) {
		return jd(this, pd(e));
	},
	default(e) {
		return xd(this, e);
	},
	prefault(e) {
		return Cd(this, e);
	},
	catch(e) {
		return Dd(this, e);
	},
	pipe(e) {
		return jd(this, e);
	},
	readonly() {
		return Nd(this);
	},
	describe(e) {
		let t = this.clone();
		return Ts.add(t, { description: e }), t;
	},
	meta(...e) {
		if (e.length === 0) return Ts.get(this);
		let t = this.clone();
		return Ts.add(t, e[0]), t;
	},
	isOptional() {
		return this.safeParse(void 0).success;
	},
	isNullable() {
		return this.safeParse(null).success;
	},
	apply(e, ...t) {
		return t.length === 0 ? e(this) : e(this, ...t);
	},
	get "~standard"() {
		return Vr(this, "~standard", {
			...ka(this),
			jsonSchema: {
				input: qc(this, "input"),
				output: qc(this, "output")
			}
		});
	},
	set "~standard"(e) {
		R(this, "~standard", e);
	},
	parse: function e(t, n) {
		return Kl(this, t, n, { callee: e });
	},
	parseAsync: async function e(t, n) {
		return await ql(this, t, n, { callee: e });
	},
	safeParse(e, t) {
		return Jl(this, e, t);
	},
	async safeParseAsync(e, t) {
		return Yl(this, e, t);
	},
	get spa() {
		return this?.safeParseAsync;
	},
	set spa(e) {
		R(this, "spa", e);
	},
	encode: function e(t, n) {
		return Xl(this, t, n, { callee: e });
	},
	decode: function e(t, n) {
		return Zl(this, t, n, { callee: e });
	},
	encodeAsync: async function e(t, n) {
		return await Ql(this, t, n, { callee: e });
	},
	decodeAsync: async function e(t, n) {
		return await $l(this, t, n, { callee: e });
	},
	safeEncode(e, t) {
		return eu(this, e, t);
	},
	safeDecode(e, t) {
		return tu(this, e, t);
	},
	async safeEncodeAsync(e, t) {
		return nu(this, e, t);
	},
	async safeDecodeAsync(e, t) {
		return ru(this, e, t);
	},
	toJSONSchema(e) {
		return Kc(this, {})(e);
	},
	get description() {
		return Ts.get(this)?.description;
	},
	get _def() {
		return this._zod.def;
	}
}), ou = /*@__PURE__*/ V("_ZodString", (e, t) => {
	Aa.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Yc(e, t, n, r);
	let n = e._zod.bag;
	e.format = n.format ?? null, e.minLength = n.minimum ?? null, e.maxLength = n.maximum ?? null;
}, {
	regex(...e) {
		return this.check(/* @__PURE__ */ vc(...e));
	},
	includes(...e) {
		return this.check(/* @__PURE__ */ xc(...e));
	},
	startsWith(...e) {
		return this.check(/* @__PURE__ */ Sc(...e));
	},
	endsWith(...e) {
		return this.check(/* @__PURE__ */ Cc(...e));
	},
	min(...e) {
		return this.check(/* @__PURE__ */ gc(...e));
	},
	max(...e) {
		return this.check(/* @__PURE__ */ hc(...e));
	},
	length(...e) {
		return this.check(/* @__PURE__ */ _c(...e));
	},
	nonempty(...e) {
		return this.check(/* @__PURE__ */ gc(1, ...e));
	},
	lowercase(e) {
		return this.check(/* @__PURE__ */ yc(e));
	},
	uppercase(e) {
		return this.check(/* @__PURE__ */ bc(e));
	},
	trim() {
		return this.check(/* @__PURE__ */ Ec());
	},
	normalize(...e) {
		return this.check(/* @__PURE__ */ Tc(...e));
	},
	toLowerCase() {
		return this.check(/* @__PURE__ */ Dc());
	},
	toUpperCase() {
		return this.check(/* @__PURE__ */ Oc());
	},
	slugify() {
		return this.check(/* @__PURE__ */ kc());
	}
}), su = /*@__PURE__*/ V("ZodString", (e, t) => {
	Aa.init(e, t), ou.init(e, t);
}, {
	email(e) {
		return this.check(/* @__PURE__ */ Os(pu, e));
	},
	url(e) {
		return this.check(/* @__PURE__ */ Ps(gu, e));
	},
	jwt(e) {
		return this.check(/* @__PURE__ */ Ys(ju, e));
	},
	emoji(e) {
		return this.check(/* @__PURE__ */ Fs(_u, e));
	},
	guid(e) {
		return this.check(/* @__PURE__ */ ks(mu, e));
	},
	uuid(e) {
		return this.check(/* @__PURE__ */ As(hu, e));
	},
	uuidv4(e) {
		return this.check(/* @__PURE__ */ js(hu, e));
	},
	uuidv6(e) {
		return this.check(/* @__PURE__ */ Ms(hu, e));
	},
	uuidv7(e) {
		return this.check(/* @__PURE__ */ Ns(hu, e));
	},
	nanoid(e) {
		return this.check(/* @__PURE__ */ Is(vu, e));
	},
	cuid(e) {
		return this.check(/* @__PURE__ */ Ls(yu, e));
	},
	cuid2(e) {
		return this.check(/* @__PURE__ */ Rs(bu, e));
	},
	ulid(e) {
		return this.check(/* @__PURE__ */ zs(xu, e));
	},
	base64(e) {
		return this.check(/* @__PURE__ */ Ks(Ou, e));
	},
	base64url(e) {
		return this.check(/* @__PURE__ */ qs(ku, e));
	},
	xid(e) {
		return this.check(/* @__PURE__ */ Bs(Su, e));
	},
	ksuid(e) {
		return this.check(/* @__PURE__ */ Vs(Cu, e));
	},
	ipv4(e) {
		return this.check(/* @__PURE__ */ Hs(wu, e));
	},
	ipv6(e) {
		return this.check(/* @__PURE__ */ Us(Tu, e));
	},
	cidrv4(e) {
		return this.check(/* @__PURE__ */ Ws(Eu, e));
	},
	cidrv6(e) {
		return this.check(/* @__PURE__ */ Gs(Du, e));
	},
	e164(e) {
		return this.check(/* @__PURE__ */ Js(Au, e));
	},
	datetime(e) {
		return this.check(/* @__PURE__ */ Xs(lu, e));
	},
	date(e) {
		return this.check(/* @__PURE__ */ Zs(uu, e));
	},
	time(e) {
		return this.check(/* @__PURE__ */ Qs(du, e));
	},
	duration(e) {
		return this.check(/* @__PURE__ */ $s(fu, e));
	}
});
function cu(e) {
	return /* @__PURE__ */ Es(su, e);
}
var $ = /*@__PURE__*/ V("ZodStringFormat", (e, t) => {
	q.init(e, t), ou.init(e, t);
}), lu = /*@__PURE__*/ V("ZodISODateTime", (e, t) => {
	qa.init(e, t), $.init(e, t);
}), uu = /*@__PURE__*/ V("ZodISODate", (e, t) => {
	Ja.init(e, t), $.init(e, t);
}), du = /*@__PURE__*/ V("ZodISOTime", (e, t) => {
	Ya.init(e, t), $.init(e, t);
}), fu = /*@__PURE__*/ V("ZodISODuration", (e, t) => {
	Xa.init(e, t), $.init(e, t);
}), pu = /*@__PURE__*/ V("ZodEmail", (e, t) => {
	Na.init(e, t), $.init(e, t);
}), mu = /*@__PURE__*/ V("ZodGUID", (e, t) => {
	ja.init(e, t), $.init(e, t);
}), hu = /*@__PURE__*/ V("ZodUUID", (e, t) => {
	Ma.init(e, t), $.init(e, t);
}), gu = /*@__PURE__*/ V("ZodURL", (e, t) => {
	za.init(e, t), $.init(e, t);
}), _u = /*@__PURE__*/ V("ZodEmoji", (e, t) => {
	Ba.init(e, t), $.init(e, t);
}), vu = /*@__PURE__*/ V("ZodNanoID", (e, t) => {
	Va.init(e, t), $.init(e, t);
}), yu = /*@__PURE__*/ V("ZodCUID", (e, t) => {
	Ha.init(e, t), $.init(e, t);
}), bu = /*@__PURE__*/ V("ZodCUID2", (e, t) => {
	Ua.init(e, t), $.init(e, t);
}), xu = /*@__PURE__*/ V("ZodULID", (e, t) => {
	Wa.init(e, t), $.init(e, t);
}), Su = /*@__PURE__*/ V("ZodXID", (e, t) => {
	Ga.init(e, t), $.init(e, t);
}), Cu = /*@__PURE__*/ V("ZodKSUID", (e, t) => {
	Ka.init(e, t), $.init(e, t);
}), wu = /*@__PURE__*/ V("ZodIPv4", (e, t) => {
	Za.init(e, t), $.init(e, t);
}), Tu = /*@__PURE__*/ V("ZodIPv6", (e, t) => {
	eo.init(e, t), $.init(e, t);
}), Eu = /*@__PURE__*/ V("ZodCIDRv4", (e, t) => {
	to.init(e, t), $.init(e, t);
}), Du = /*@__PURE__*/ V("ZodCIDRv6", (e, t) => {
	ro.init(e, t), $.init(e, t);
}), Ou = /*@__PURE__*/ V("ZodBase64", (e, t) => {
	ao.init(e, t), $.init(e, t);
}), ku = /*@__PURE__*/ V("ZodBase64URL", (e, t) => {
	so.init(e, t), $.init(e, t);
}), Au = /*@__PURE__*/ V("ZodE164", (e, t) => {
	co.init(e, t), $.init(e, t);
}), ju = /*@__PURE__*/ V("ZodJWT", (e, t) => {
	uo.init(e, t), $.init(e, t);
}), Mu = /*@__PURE__*/ V("ZodNumber", (e, t) => {
	fo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Xc(e, t, n, r);
	let n = e._zod.bag;
	e.minValue = Math.max(n.minimum ?? -Infinity, n.exclusiveMinimum ?? -Infinity) ?? null, e.maxValue = Math.min(n.maximum ?? Infinity, n.exclusiveMaximum ?? Infinity) ?? null, e.isInt = (n.format ?? "").includes("int") || Number.isSafeInteger(n.multipleOf ?? .5), e.isFinite = !0, e.format = n.format ?? null;
}, {
	gt(e, t) {
		return this.check(/* @__PURE__ */ fc(e, t));
	},
	gte(e, t) {
		return this.check(/* @__PURE__ */ pc(e, t));
	},
	min(e, t) {
		return this.check(/* @__PURE__ */ pc(e, t));
	},
	lt(e, t) {
		return this.check(/* @__PURE__ */ uc(e, t));
	},
	lte(e, t) {
		return this.check(/* @__PURE__ */ dc(e, t));
	},
	max(e, t) {
		return this.check(/* @__PURE__ */ dc(e, t));
	},
	int(e) {
		return this.check(Fu(e));
	},
	safe(e) {
		return this.check(Fu(e));
	},
	positive(e) {
		return this.check(/* @__PURE__ */ fc(0, e));
	},
	nonnegative(e) {
		return this.check(/* @__PURE__ */ pc(0, e));
	},
	negative(e) {
		return this.check(/* @__PURE__ */ uc(0, e));
	},
	nonpositive(e) {
		return this.check(/* @__PURE__ */ dc(0, e));
	},
	multipleOf(e, t) {
		return this.check(/* @__PURE__ */ mc(e, t));
	},
	step(e, t) {
		return this.check(/* @__PURE__ */ mc(e, t));
	},
	finite() {
		return this;
	}
});
function Nu(e) {
	return /* @__PURE__ */ ec(Mu, e);
}
var Pu = /*@__PURE__*/ V("ZodNumberFormat", (e, t) => {
	po.init(e, t), Mu.init(e, t);
});
function Fu(e) {
	return /* @__PURE__ */ nc(Pu, e);
}
var Iu = /*@__PURE__*/ V("ZodBoolean", (e, t) => {
	mo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Zc(e, t, n, r);
});
function Lu(e) {
	return /* @__PURE__ */ rc(Iu, e);
}
var Ru = /*@__PURE__*/ V("ZodNull", (e, t) => {
	ho.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => el(e, t, n, r);
});
function zu(e) {
	return /* @__PURE__ */ ic(Ru, e);
}
var Bu = /*@__PURE__*/ V("ZodAny", (e, t) => {
	go.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (e, t, n) => void 0;
});
function Vu() {
	return /* @__PURE__ */ ac(Bu);
}
var Hu = /*@__PURE__*/ V("ZodUnknown", (e, t) => {
	_o.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (e, t, n) => void 0;
});
function Uu() {
	return /* @__PURE__ */ oc(Hu);
}
var Wu = /*@__PURE__*/ V("ZodNever", (e, t) => {
	vo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => rl(e, t, n, r);
});
function Gu(e) {
	return /* @__PURE__ */ sc(Wu, e);
}
var Ku = /*@__PURE__*/ V("ZodDate", (e, t) => {
	yo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => ol(e, t, n, r), e.min = (t, n) => e.check(/* @__PURE__ */ pc(t, n)), e.max = (t, n) => e.check(/* @__PURE__ */ dc(t, n));
	let n = e._zod.bag;
	e.minDate = n.minimum ? new Date(n.minimum) : null, e.maxDate = n.maximum ? new Date(n.maximum) : null;
}), qu = /*@__PURE__*/ V("ZodArray", (e, t) => {
	au(), xo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => vl(e, t, n, r), e.element = t.element;
}, {
	min(e, t) {
		return this.check(/* @__PURE__ */ gc(e, t));
	},
	nonempty(e) {
		return this.check(/* @__PURE__ */ gc(1, e));
	},
	max(e, t) {
		return this.check(/* @__PURE__ */ hc(e, t));
	},
	length(e, t) {
		return this.check(/* @__PURE__ */ _c(e, t));
	},
	unwrap() {
		return this.element;
	}
});
function Ju(e, t) {
	return /* @__PURE__ */ Ac(qu, e, t);
}
var Yu = /*@__PURE__*/ V("ZodObject", (e, t) => {
	au(), Oo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => bl(e, t, n, r), Kr(e, "shape", (e) => e._zod.def.shape, !1);
}, {
	keyof() {
		return ld(Object.keys(this._zod.def.shape));
	},
	catchall(e) {
		return this.clone({
			...this._zod.def,
			catchall: e
		});
	},
	passthrough() {
		return this.clone({
			...this._zod.def,
			catchall: Uu()
		});
	},
	loose() {
		return this.clone({
			...this._zod.def,
			catchall: Uu()
		});
	},
	strict() {
		return this.clone({
			...this._zod.def,
			catchall: Gu()
		});
	},
	strip() {
		return this.clone({
			...this._zod.def,
			catchall: void 0
		});
	},
	extend(e) {
		return Dr(this, e);
	},
	safeExtend(e) {
		return Or(this, e);
	},
	merge(e) {
		return kr(this, e);
	},
	pick(e) {
		return Tr(this, e);
	},
	omit(e) {
		return Er(this, e);
	},
	partial(...e) {
		return Ar(md, this, e[0]);
	},
	exactPartial(...e) {
		return Ar(gd, this, e[0], "exactPartial");
	},
	required(...e) {
		return jr(wd, this, e[0]);
	}
});
function Xu(e, t) {
	return new Yu({
		type: "object",
		shape: e ?? {},
		...P(t)
	});
}
function Zu(e, t) {
	return new Yu({
		type: "object",
		shape: e,
		catchall: Uu(),
		...P(t)
	});
}
var Qu = /*@__PURE__*/ V("ZodUnion", (e, t) => {
	Ao.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => xl(e, t, n, r), e.options = t.options;
});
function $u(e, t) {
	return new Qu({
		type: "union",
		options: e,
		...P(t)
	});
}
var ed = /*@__PURE__*/ V("ZodDiscriminatedUnion", (e, t) => {
	Qu.init(e, t), jo.init(e, t);
});
function td(e, t, n) {
	return new ed({
		type: "union",
		options: t,
		discriminator: e,
		...P(n)
	});
}
var nd = /*@__PURE__*/ V("ZodIntersection", (e, t) => {
	Mo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Sl(e, t, n, r);
});
function rd(e, t) {
	return new nd({
		type: "intersection",
		left: e,
		right: t
	});
}
var id = /*@__PURE__*/ V("ZodTuple", (e, t) => {
	au(), Fo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Cl(e, t, n, r);
}, {
	rest(e) {
		return this.clone({
			...this._zod.def,
			rest: e
		});
	},
	partial() {
		let e = this._zod.def;
		if (e.checks?.length) throw Error(".partial() cannot be used on tuple schemas containing refinements");
		return this.clone({
			...e,
			items: e.items.map((e) => new md({
				type: "optional",
				innerType: e
			}))
		});
	}
});
function ad(e, t, n) {
	let r = t instanceof K;
	return new id({
		type: "tuple",
		items: e,
		rest: r ? t : null,
		...P(r ? n : t)
	});
}
var od = /*@__PURE__*/ V("ZodRecord", (e, t) => {
	au(), zo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Dl(e, t, n, r), e.keyType = t.keyType, e.valueType = t.valueType;
});
function sd(e, t, n) {
	return !t || !t._zod ? new od({
		type: "record",
		keyType: cu(),
		valueType: e,
		...P(t)
	}) : new od({
		type: "record",
		keyType: e,
		valueType: t,
		...P(n)
	});
}
var cd = /*@__PURE__*/ V("ZodEnum", (e, t) => {
	Bo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => sl(e, t, n, r), e.enum = t.entries, e.options = Object.values(t.entries);
	let n = new Set(Object.keys(t.entries));
	e.extract = (e, r) => {
		let i = {};
		for (let r of e) if (n.has(r)) i[r] = t.entries[r];
		else throw Error(`Key ${r} not found in enum`);
		return new cd({
			...t,
			checks: [],
			...P(r),
			entries: i
		});
	}, e.exclude = (e, r) => {
		let i = { ...t.entries };
		for (let t of e) if (n.has(t)) delete i[t];
		else throw Error(`Key ${t} not found in enum`);
		return new cd({
			...t,
			checks: [],
			...P(r),
			entries: i
		});
	};
});
function ld(e, t) {
	return new cd({
		type: "enum",
		entries: Array.isArray(e) ? Object.fromEntries(e.map((e) => [e, e])) : e,
		...P(t)
	});
}
var ud = /*@__PURE__*/ V("ZodLiteral", (e, t) => {
	Vo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => cl(e, t, n, r), e.values = new Set(t.values), Object.defineProperty(e, "value", { get() {
		if (t.values.length > 1) throw Error("This schema contains multiple valid literal values. Use `.values` instead.");
		return t.values[0];
	} });
});
function dd(e, t) {
	return new ud({
		type: "literal",
		values: Array.isArray(e) ? e : [e],
		...P(t)
	});
}
var fd = /*@__PURE__*/ V("ZodTransform", (e, t) => {
	au(), Ho.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => hl(e, t, n, r), e._zod.parse = (n, r) => {
		if (r.direction === "backward") throw new $r(e.constructor.name);
		n.addIssue = (r) => {
			if (typeof r == "string") n.issues.push(zr(r, n.value, t));
			else {
				let t = r;
				t.fatal && (t.continue = !1), t.code ??= "custom", "input" in t || (t.input = n.value), t.inst ??= e, n.issues.push(zr(t));
			}
		};
		let i = t.transform(n.value, n);
		return i instanceof Promise ? i.then((e) => (n.value = e, n)) : (n.value = i, n);
	};
});
function pd(e) {
	return new fd({
		type: "transform",
		transform: e
	});
}
var md = /*@__PURE__*/ V("ZodOptional", (e, t) => {
	Wo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Rl(e, t, n, r), e.unwrap = () => e._zod.def.innerType;
});
function hd(e) {
	return new md({
		type: "optional",
		innerType: e
	});
}
var gd = /*@__PURE__*/ V("ZodExactOptional", (e, t) => {
	Go.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Rl(e, t, n, r), e.unwrap = () => e._zod.def.innerType;
});
function _d(e) {
	return new gd({
		type: "optional",
		innerType: e
	});
}
var vd = /*@__PURE__*/ V("ZodNullable", (e, t) => {
	Ko.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Ol(e, t, n, r), e.unwrap = () => e._zod.def.innerType;
});
function yd(e) {
	return new vd({
		type: "nullable",
		innerType: e
	});
}
var bd = /*@__PURE__*/ V("ZodDefault", (e, t) => {
	qo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Ml(e, t, n, r), e.unwrap = () => e._zod.def.innerType, e.removeDefault = e.unwrap;
});
function xd(e, t) {
	return new bd({
		type: "default",
		innerType: e,
		get defaultValue() {
			return typeof t == "function" ? t() : br(t);
		}
	});
}
var Sd = /*@__PURE__*/ V("ZodPrefault", (e, t) => {
	Yo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Nl(e, t, n, r), e.unwrap = () => e._zod.def.innerType;
});
function Cd(e, t) {
	return new Sd({
		type: "prefault",
		innerType: e,
		get defaultValue() {
			return typeof t == "function" ? t() : br(t);
		}
	});
}
var wd = /*@__PURE__*/ V("ZodNonOptional", (e, t) => {
	Xo.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => kl(e, t, n, r), e.unwrap = () => e._zod.def.innerType;
});
function Td(e, t) {
	return new wd({
		type: "nonoptional",
		innerType: e,
		...P(t)
	});
}
var Ed = /*@__PURE__*/ V("ZodCatch", (e, t) => {
	$o.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Pl(e, t, n, r), e.unwrap = () => e._zod.def.innerType, e.removeCatch = e.unwrap;
});
function Dd(e, t) {
	return new Ed({
		type: "catch",
		innerType: e,
		catchValue: typeof t == "function" ? t : Jr(t)
	});
}
var Od = /*@__PURE__*/ V("ZodNaN", (e, t) => {
	es.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => ll(e, t, n, r);
});
function kd(e) {
	return /* @__PURE__ */ lc(Od, e);
}
var Ad = /*@__PURE__*/ V("ZodPipe", (e, t) => {
	ts.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Fl(e, t, n, r), e.in = t.in, e.out = t.out;
});
function jd(e, t) {
	return new Ad({
		type: "pipe",
		in: e,
		out: t
	});
}
var Md = /*@__PURE__*/ V("ZodReadonly", (e, t) => {
	rs.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => Il(e, t, n, r), e.unwrap = () => e._zod.def.innerType;
});
function Nd(e) {
	return new Md({
		type: "readonly",
		innerType: e
	});
}
var Pd = /*@__PURE__*/ V("ZodLazy", (e, t) => {
	as.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => zl(e, t, n, r), e.unwrap = () => e._zod.def.getter();
});
function Fd(e) {
	return new Pd({
		type: "lazy",
		getter: e
	});
}
var Id = /*@__PURE__*/ V("ZodCustom", (e, t) => {
	os.init(e, t), Q.init(e, t), e._zod.processJSONSchema = (t, n, r) => pl(e, t, n, r);
});
function Ld(e, t) {
	return /* @__PURE__ */ jc(Id, e ?? (() => !0), t);
}
function Rd(e, t = {}) {
	return /* @__PURE__ */ Mc(Id, e, t);
}
function zd(e, t) {
	return /* @__PURE__ */ Nc(e, t);
}
function Bd(e, t = {}) {
	let n = new Id({
		type: "custom",
		check: "custom",
		fn: (t) => t instanceof e,
		abort: !0,
		...P(t)
	});
	return n._zod.bag.Class = e, n._zod.check = (t) => {
		t.value instanceof e || t.issues.push({
			code: "invalid_type",
			expected: e.name,
			input: t.value,
			inst: n,
			path: [...n._zod.def.path ?? []]
		});
	}, n;
}
//#endregion
//#region src/components/ui/use-restore-focus.ts
function Vd() {
	let e = (0, O.c)(3), [t, n] = (0, c.useState)(null), r;
	e[0] === Symbol.for("react.memo_cache_sentinel") ? (r = () => {
		n(document.activeElement);
	}, e[0] = r) : r = e[0];
	let i = r, a;
	return e[1] === t ? a = e[2] : (a = {
		onOpenAutoFocus: i,
		onCloseAutoFocus: (e) => {
			document.activeElement === document.body && (t instanceof HTMLElement && t.focus(), e.preventDefault());
		}
	}, e[1] = t, e[2] = a), a;
}
//#endregion
export { Kn as $, Gu as A, Gl as B, Lu as C, g as Ct, dd as D, Fd as E, f as Et, cu as F, pi as G, cc as H, ad as I, nr as J, Zn as K, $u as L, Xu as M, hd as N, Zu as O, sd as P, Jn as Q, Uu as R, Ju as S, _ as St, td as T, d as Tt, tc as U, Vl as V, Ds as W, ir as X, rr as Y, Yn as Z, Qu as _, we as _t, Ku as a, Wn as at, zu as b, v as bt, cd as c, ln as ct, Yu as d, qe as dt, Un as et, md as f, We as ft, Q as g, _e as gt, id as h, Te as ht, Iu as i, zn as it, Nu as j, kd as k, ud as l, on as lt, su as m, Ae as mt, Bu as n, Hn as nt, bd as o, Bn as ot, Ad as p, He as pt, Qn as q, qu as r, Vn as rt, ed as s, Pn as st, Vd as t, Gn as tt, Mu as u, Zt as ut, ld as v, b as vt, Ld as w, m as wt, Vu as x, te as xt, Bd as y, le as yt, Yl as z };
