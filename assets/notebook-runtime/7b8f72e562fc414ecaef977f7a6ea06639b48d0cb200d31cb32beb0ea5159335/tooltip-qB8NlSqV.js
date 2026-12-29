import { a as e } from "./rolldown-runtime-Cb76FRpK.js";
import { d as t, h as n, p as r } from "./button-DdXAm8iz.js";
import { t as i } from "./react-ofJbxM4x.js";
import { t as a } from "./compiler-runtime-Cj8ZWiNS.js";
import { t as o } from "./react-dom-BUgJ-ab_.js";
import { t as s } from "./jsx-runtime-DgDPJV9S.js";
import { Ct as c, Q as l, St as u, Tt as d, X as f, Y as p, bt as m, gt as h, pt as g, vt as _, wt as v, xt as y, yt as b } from "./use-restore-focus-D5D9xEjZ.js";
//#region ../node_modules/.pnpm/lucide-react@0.577.0_react@19.2.8/node_modules/lucide-react/dist/esm/shared/src/utils/mergeClasses.js
var x = /* @__PURE__ */ e(i()), S = (...e) => e.filter((e, t, n) => !!e && e.trim() !== "" && n.indexOf(e) === t).join(" ").trim(), C = (e) => e.replace(/([a-z0-9])([A-Z])/g, "$1-$2").toLowerCase(), w = (e) => e.replace(/^([A-Z])|[\s-_]+(\w)/g, (e, t, n) => n ? n.toUpperCase() : t.toLowerCase()), T = (e) => {
	let t = w(e);
	return t.charAt(0).toUpperCase() + t.slice(1);
}, ee = {
	xmlns: "http://www.w3.org/2000/svg",
	width: 24,
	height: 24,
	viewBox: "0 0 24 24",
	fill: "none",
	stroke: "currentColor",
	strokeWidth: 2,
	strokeLinecap: "round",
	strokeLinejoin: "round"
}, E = (e) => {
	for (let t in e) if (t.startsWith("aria-") || t === "role" || t === "title") return !0;
	return !1;
}, D = (0, x.forwardRef)(({ color: e = "currentColor", size: t = 24, strokeWidth: n = 2, absoluteStrokeWidth: r, className: i = "", children: a, iconNode: o, ...s }, c) => (0, x.createElement)("svg", {
	ref: c,
	...ee,
	width: t,
	height: t,
	stroke: e,
	strokeWidth: r ? Number(n) * 24 / Number(t) : n,
	className: S("lucide", i),
	...!a && !E(s) && { "aria-hidden": "true" },
	...s
}, [...o.map(([e, t]) => (0, x.createElement)(e, t)), ...Array.isArray(a) ? a : [a]])), O = (e, t) => {
	let n = (0, x.forwardRef)(({ className: n, ...r }, i) => (0, x.createElement)(D, {
		ref: i,
		iconNode: t,
		className: S(`lucide-${C(T(e))}`, `lucide-${e}`, n),
		...r
	}));
	return n.displayName = T(e), n;
}, k = /* @__PURE__ */ e(o(), 1), A = s(), j = Object.freeze({
	position: "absolute",
	border: 0,
	width: 1,
	height: 1,
	padding: 0,
	margin: -1,
	overflow: "hidden",
	clip: "rect(0, 0, 0, 0)",
	whiteSpace: "nowrap",
	wordWrap: "normal"
}), M = "VisuallyHidden", N = x.forwardRef((e, t) => /* @__PURE__ */ (0, A.jsx)(d.span, {
	...e,
	ref: t,
	style: {
		...j,
		...e.style
	}
}));
N.displayName = M;
var P = N;
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-use-size@1.1.1_@types+react@19.2.18_react@19.2.8/node_modules/@radix-ui/react-use-size/dist/index.mjs
function te(e) {
	let [t, n] = x.useState(void 0);
	return u(() => {
		if (e) {
			n({
				width: e.offsetWidth,
				height: e.offsetHeight
			});
			let t = new ResizeObserver((t) => {
				if (!Array.isArray(t) || !t.length) return;
				let r = t[0], i, a;
				if ("borderBoxSize" in r) {
					let e = r.borderBoxSize, t = Array.isArray(e) ? e[0] : e;
					i = t.inlineSize, a = t.blockSize;
				} else i = e.offsetWidth, a = e.offsetHeight;
				n({
					width: i,
					height: a
				});
			});
			return t.observe(e, { box: "border-box" }), () => t.unobserve(e);
		}
		n(void 0);
	}, [e]), t;
}
//#endregion
//#region ../node_modules/.pnpm/@floating-ui+utils@0.2.10/node_modules/@floating-ui/utils/dist/floating-ui.utils.mjs
var ne = [
	"top",
	"right",
	"bottom",
	"left"
], F = Math.min, I = Math.max, L = Math.round, R = Math.floor, z = (e) => ({
	x: e,
	y: e
}), re = {
	left: "right",
	right: "left",
	bottom: "top",
	top: "bottom"
}, ie = {
	start: "end",
	end: "start"
};
function ae(e, t, n) {
	return I(e, F(t, n));
}
function B(e, t) {
	return typeof e == "function" ? e(t) : e;
}
function V(e) {
	return e.split("-")[0];
}
function H(e) {
	return e.split("-")[1];
}
function oe(e) {
	return e === "x" ? "y" : "x";
}
function se(e) {
	return e === "y" ? "height" : "width";
}
var ce = /*#__PURE__*/ new Set(["top", "bottom"]);
function U(e) {
	return ce.has(V(e)) ? "y" : "x";
}
function le(e) {
	return oe(U(e));
}
function ue(e, t, n) {
	n === void 0 && (n = !1);
	let r = H(e), i = le(e), a = se(i), o = i === "x" ? r === (n ? "end" : "start") ? "right" : "left" : r === "start" ? "bottom" : "top";
	return t.reference[a] > t.floating[a] && (o = ye(o)), [o, ye(o)];
}
function de(e) {
	let t = ye(e);
	return [
		fe(e),
		t,
		fe(t)
	];
}
function fe(e) {
	return e.replace(/start|end/g, (e) => ie[e]);
}
var pe = ["left", "right"], me = ["right", "left"], he = ["top", "bottom"], ge = ["bottom", "top"];
function _e(e, t, n) {
	switch (e) {
		case "top":
		case "bottom": return n ? t ? me : pe : t ? pe : me;
		case "left":
		case "right": return t ? he : ge;
		default: return [];
	}
}
function ve(e, t, n, r) {
	let i = H(e), a = _e(V(e), n === "start", r);
	return i && (a = a.map((e) => e + "-" + i), t && (a = a.concat(a.map(fe)))), a;
}
function ye(e) {
	return e.replace(/left|right|bottom|top/g, (e) => re[e]);
}
function be(e) {
	return {
		top: 0,
		right: 0,
		bottom: 0,
		left: 0,
		...e
	};
}
function xe(e) {
	return typeof e == "number" ? {
		top: e,
		right: e,
		bottom: e,
		left: e
	} : be(e);
}
function Se(e) {
	let { x: t, y: n, width: r, height: i } = e;
	return {
		width: r,
		height: i,
		top: n,
		left: t,
		right: t + r,
		bottom: n + i,
		x: t,
		y: n
	};
}
//#endregion
//#region ../node_modules/.pnpm/@floating-ui+core@1.7.2/node_modules/@floating-ui/core/dist/floating-ui.core.mjs
function Ce(e, t, n) {
	let { reference: r, floating: i } = e, a = U(t), o = le(t), s = se(o), c = V(t), l = a === "y", u = r.x + r.width / 2 - i.width / 2, d = r.y + r.height / 2 - i.height / 2, f = r[s] / 2 - i[s] / 2, p;
	switch (c) {
		case "top":
			p = {
				x: u,
				y: r.y - i.height
			};
			break;
		case "bottom":
			p = {
				x: u,
				y: r.y + r.height
			};
			break;
		case "right":
			p = {
				x: r.x + r.width,
				y: d
			};
			break;
		case "left":
			p = {
				x: r.x - i.width,
				y: d
			};
			break;
		default: p = {
			x: r.x,
			y: r.y
		};
	}
	switch (H(t)) {
		case "start":
			p[o] -= f * (n && l ? -1 : 1);
			break;
		case "end": p[o] += f * (n && l ? -1 : 1);
	}
	return p;
}
var we = async (e, t, n) => {
	let { placement: r = "bottom", strategy: i = "absolute", middleware: a = [], platform: o } = n, s = a.filter(Boolean), c = await (o.isRTL == null ? void 0 : o.isRTL(t)), l = await o.getElementRects({
		reference: e,
		floating: t,
		strategy: i
	}), { x: u, y: d } = Ce(l, r, c), f = r, p = {}, m = 0;
	for (let n = 0; n < s.length; n++) {
		let { name: a, fn: h } = s[n], { x: g, y: _, data: v, reset: y } = await h({
			x: u,
			y: d,
			initialPlacement: r,
			placement: f,
			strategy: i,
			middlewareData: p,
			rects: l,
			platform: o,
			elements: {
				reference: e,
				floating: t
			}
		});
		u = g ?? u, d = _ ?? d, p = {
			...p,
			[a]: {
				...p[a],
				...v
			}
		}, y && m <= 50 && (m++, typeof y == "object" && (y.placement && (f = y.placement), y.rects && (l = y.rects === !0 ? await o.getElementRects({
			reference: e,
			floating: t,
			strategy: i
		}) : y.rects), {x: u, y: d} = Ce(l, f, c)), n = -1);
	}
	return {
		x: u,
		y: d,
		placement: f,
		strategy: i,
		middlewareData: p
	};
};
async function Te(e, t) {
	t === void 0 && (t = {});
	let { x: n, y: r, platform: i, rects: a, elements: o, strategy: s } = e, { boundary: c = "clippingAncestors", rootBoundary: l = "viewport", elementContext: u = "floating", altBoundary: d = !1, padding: f = 0 } = B(t, e), p = xe(f), m = o[d ? u === "floating" ? "reference" : "floating" : u], h = Se(await i.getClippingRect({
		element: await (i.isElement == null ? void 0 : i.isElement(m)) ?? !0 ? m : m.contextElement || await (i.getDocumentElement == null ? void 0 : i.getDocumentElement(o.floating)),
		boundary: c,
		rootBoundary: l,
		strategy: s
	})), g = u === "floating" ? {
		x: n,
		y: r,
		width: a.floating.width,
		height: a.floating.height
	} : a.reference, _ = await (i.getOffsetParent == null ? void 0 : i.getOffsetParent(o.floating)), v = await (i.isElement == null ? void 0 : i.isElement(_)) && await (i.getScale == null ? void 0 : i.getScale(_)) || {
		x: 1,
		y: 1
	}, y = Se(i.convertOffsetParentRelativeRectToViewportRelativeRect ? await i.convertOffsetParentRelativeRectToViewportRelativeRect({
		elements: o,
		rect: g,
		offsetParent: _,
		strategy: s
	}) : g);
	return {
		top: (h.top - y.top + p.top) / v.y,
		bottom: (y.bottom - h.bottom + p.bottom) / v.y,
		left: (h.left - y.left + p.left) / v.x,
		right: (y.right - h.right + p.right) / v.x
	};
}
var Ee = (e) => ({
	name: "arrow",
	options: e,
	async fn(t) {
		let { x: n, y: r, placement: i, rects: a, platform: o, elements: s, middlewareData: c } = t, { element: l, padding: u = 0 } = B(e, t) || {};
		if (l == null) return {};
		let d = xe(u), f = {
			x: n,
			y: r
		}, p = le(i), m = se(p), h = await o.getDimensions(l), g = p === "y", _ = g ? "top" : "left", v = g ? "bottom" : "right", y = g ? "clientHeight" : "clientWidth", b = a.reference[m] + a.reference[p] - f[p] - a.floating[m], x = f[p] - a.reference[p], S = await (o.getOffsetParent == null ? void 0 : o.getOffsetParent(l)), C = S ? S[y] : 0;
		(!C || !await (o.isElement == null ? void 0 : o.isElement(S))) && (C = s.floating[y] || a.floating[m]);
		let w = b / 2 - x / 2, T = C / 2 - h[m] / 2 - 1, ee = F(d[_], T), E = F(d[v], T), D = ee, O = C - h[m] - E, k = C / 2 - h[m] / 2 + w, A = ae(D, k, O), j = !c.arrow && H(i) != null && k !== A && a.reference[m] / 2 - (k < D ? ee : E) - h[m] / 2 < 0, M = j ? k < D ? k - D : k - O : 0;
		return {
			[p]: f[p] + M,
			data: {
				[p]: A,
				centerOffset: k - A - M,
				...j && { alignmentOffset: M }
			},
			reset: j
		};
	}
}), De = function(e) {
	return e === void 0 && (e = {}), {
		name: "flip",
		options: e,
		async fn(t) {
			var n;
			let { placement: r, middlewareData: i, rects: a, initialPlacement: o, platform: s, elements: c } = t, { mainAxis: l = !0, crossAxis: u = !0, fallbackPlacements: d, fallbackStrategy: f = "bestFit", fallbackAxisSideDirection: p = "none", flipAlignment: m = !0, ...h } = B(e, t);
			if ((n = i.arrow) != null && n.alignmentOffset) return {};
			let g = V(r), _ = U(o), v = V(o) === o, y = await (s.isRTL == null ? void 0 : s.isRTL(c.floating)), b = d || (v || !m ? [ye(o)] : de(o)), x = p !== "none";
			!d && x && b.push(...ve(o, m, p, y));
			let S = [o, ...b], C = await Te(t, h), w = [], T = i.flip?.overflows || [];
			if (l && w.push(C[g]), u) {
				let e = ue(r, a, y);
				w.push(C[e[0]], C[e[1]]);
			}
			if (T = [...T, {
				placement: r,
				overflows: w
			}], !w.every((e) => e <= 0)) {
				let e = (i.flip?.index || 0) + 1, t = S[e];
				if (t && (u !== "alignment" || _ === U(t) || T.every((e) => e.overflows[0] > 0 && U(e.placement) === _))) return {
					data: {
						index: e,
						overflows: T
					},
					reset: { placement: t }
				};
				let n = T.filter((e) => e.overflows[0] <= 0).sort((e, t) => e.overflows[1] - t.overflows[1])[0]?.placement;
				if (!n) switch (f) {
					case "bestFit": {
						let e = T.filter((e) => {
							if (x) {
								let t = U(e.placement);
								return t === _ || t === "y";
							}
							return !0;
						}).map((e) => [e.placement, e.overflows.filter((e) => e > 0).reduce((e, t) => e + t, 0)]).sort((e, t) => e[1] - t[1])[0]?.[0];
						e && (n = e);
						break;
					}
					case "initialPlacement": n = o;
				}
				if (r !== n) return { reset: { placement: n } };
			}
			return {};
		}
	};
};
function Oe(e, t) {
	return {
		top: e.top - t.height,
		right: e.right - t.width,
		bottom: e.bottom - t.height,
		left: e.left - t.width
	};
}
function ke(e) {
	return ne.some((t) => e[t] >= 0);
}
var Ae = function(e) {
	return e === void 0 && (e = {}), {
		name: "hide",
		options: e,
		async fn(t) {
			let { rects: n } = t, { strategy: r = "referenceHidden", ...i } = B(e, t);
			switch (r) {
				case "referenceHidden": {
					let e = Oe(await Te(t, {
						...i,
						elementContext: "reference"
					}), n.reference);
					return { data: {
						referenceHiddenOffsets: e,
						referenceHidden: ke(e)
					} };
				}
				case "escaped": {
					let e = Oe(await Te(t, {
						...i,
						altBoundary: !0
					}), n.floating);
					return { data: {
						escapedOffsets: e,
						escaped: ke(e)
					} };
				}
				default: return {};
			}
		}
	};
}, je = /*#__PURE__*/ new Set(["left", "top"]);
async function Me(e, t) {
	let { placement: n, platform: r, elements: i } = e, a = await (r.isRTL == null ? void 0 : r.isRTL(i.floating)), o = V(n), s = H(n), c = U(n) === "y", l = je.has(o) ? -1 : 1, u = a && c ? -1 : 1, d = B(t, e), { mainAxis: f, crossAxis: p, alignmentAxis: m } = typeof d == "number" ? {
		mainAxis: d,
		crossAxis: 0,
		alignmentAxis: null
	} : {
		mainAxis: d.mainAxis || 0,
		crossAxis: d.crossAxis || 0,
		alignmentAxis: d.alignmentAxis
	};
	return s && typeof m == "number" && (p = s === "end" ? m * -1 : m), c ? {
		x: p * u,
		y: f * l
	} : {
		x: f * l,
		y: p * u
	};
}
var Ne = function(e) {
	return e === void 0 && (e = 0), {
		name: "offset",
		options: e,
		async fn(t) {
			var n;
			let { x: r, y: i, placement: a, middlewareData: o } = t, s = await Me(t, e);
			return a === o.offset?.placement && (n = o.arrow) != null && n.alignmentOffset ? {} : {
				x: r + s.x,
				y: i + s.y,
				data: {
					...s,
					placement: a
				}
			};
		}
	};
}, Pe = function(e) {
	return e === void 0 && (e = {}), {
		name: "shift",
		options: e,
		async fn(t) {
			let { x: n, y: r, placement: i } = t, { mainAxis: a = !0, crossAxis: o = !1, limiter: s = { fn: (e) => {
				let { x: t, y: n } = e;
				return {
					x: t,
					y: n
				};
			} }, ...c } = B(e, t), l = {
				x: n,
				y: r
			}, u = await Te(t, c), d = U(V(i)), f = oe(d), p = l[f], m = l[d];
			if (a) {
				let e = f === "y" ? "top" : "left", t = f === "y" ? "bottom" : "right", n = p + u[e], r = p - u[t];
				p = ae(n, p, r);
			}
			if (o) {
				let e = d === "y" ? "top" : "left", t = d === "y" ? "bottom" : "right", n = m + u[e], r = m - u[t];
				m = ae(n, m, r);
			}
			let h = s.fn({
				...t,
				[f]: p,
				[d]: m
			});
			return {
				...h,
				data: {
					x: h.x - n,
					y: h.y - r,
					enabled: {
						[f]: a,
						[d]: o
					}
				}
			};
		}
	};
}, Fe = function(e) {
	return e === void 0 && (e = {}), {
		options: e,
		fn(t) {
			let { x: n, y: r, placement: i, rects: a, middlewareData: o } = t, { offset: s = 0, mainAxis: c = !0, crossAxis: l = !0 } = B(e, t), u = {
				x: n,
				y: r
			}, d = U(i), f = oe(d), p = u[f], m = u[d], h = B(s, t), g = typeof h == "number" ? {
				mainAxis: h,
				crossAxis: 0
			} : {
				mainAxis: 0,
				crossAxis: 0,
				...h
			};
			if (c) {
				let e = f === "y" ? "height" : "width", t = a.reference[f] - a.floating[e] + g.mainAxis, n = a.reference[f] + a.reference[e] - g.mainAxis;
				p < t ? p = t : p > n && (p = n);
			}
			if (l) {
				let e = f === "y" ? "width" : "height", t = je.has(V(i)), n = a.reference[d] - a.floating[e] + (t && o.offset?.[d] || 0) + (t ? 0 : g.crossAxis), r = a.reference[d] + a.reference[e] + (t ? 0 : o.offset?.[d] || 0) - (t ? g.crossAxis : 0);
				m < n ? m = n : m > r && (m = r);
			}
			return {
				[f]: p,
				[d]: m
			};
		}
	};
}, Ie = function(e) {
	return e === void 0 && (e = {}), {
		name: "size",
		options: e,
		async fn(t) {
			var n, r;
			let { placement: i, rects: a, platform: o, elements: s } = t, { apply: c = () => {}, ...l } = B(e, t), u = await Te(t, l), d = V(i), f = H(i), p = U(i) === "y", { width: m, height: h } = a.floating, g, _;
			d === "top" || d === "bottom" ? (g = d, _ = f === (await (o.isRTL == null ? void 0 : o.isRTL(s.floating)) ? "start" : "end") ? "left" : "right") : (_ = d, g = f === "end" ? "top" : "bottom");
			let v = h - u.top - u.bottom, y = m - u.left - u.right, b = F(h - u[g], v), x = F(m - u[_], y), S = !t.middlewareData.shift, C = b, w = x;
			if ((n = t.middlewareData.shift) != null && n.enabled.x && (w = y), (r = t.middlewareData.shift) != null && r.enabled.y && (C = v), S && !f) {
				let e = I(u.left, 0), t = I(u.right, 0), n = I(u.top, 0), r = I(u.bottom, 0);
				p ? w = m - 2 * (e !== 0 || t !== 0 ? e + t : I(u.left, u.right)) : C = h - 2 * (n !== 0 || r !== 0 ? n + r : I(u.top, u.bottom));
			}
			await c({
				...t,
				availableWidth: w,
				availableHeight: C
			});
			let T = await o.getDimensions(s.floating);
			return m !== T.width || h !== T.height ? { reset: { rects: !0 } } : {};
		}
	};
};
//#endregion
//#region ../node_modules/.pnpm/@floating-ui+utils@0.2.10/node_modules/@floating-ui/utils/dist/floating-ui.utils.dom.mjs
function Le() {
	return typeof window < "u";
}
function W(e) {
	return Re(e) ? (e.nodeName || "").toLowerCase() : "#document";
}
function G(e) {
	var t;
	return (e == null || (t = e.ownerDocument) == null ? void 0 : t.defaultView) || window;
}
function K(e) {
	return ((Re(e) ? e.ownerDocument : e.document) || window.document)?.documentElement;
}
function Re(e) {
	return Le() ? e instanceof Node || e instanceof G(e).Node : !1;
}
function q(e) {
	return Le() ? e instanceof Element || e instanceof G(e).Element : !1;
}
function J(e) {
	return Le() ? e instanceof HTMLElement || e instanceof G(e).HTMLElement : !1;
}
function ze(e) {
	return !Le() || typeof ShadowRoot > "u" ? !1 : e instanceof ShadowRoot || e instanceof G(e).ShadowRoot;
}
var Be = /*#__PURE__*/ new Set(["inline", "contents"]);
function Ve(e) {
	let { overflow: t, overflowX: n, overflowY: r, display: i } = X(e);
	return /auto|scroll|overlay|hidden|clip/.test(t + r + n) && !Be.has(i);
}
var He = /*#__PURE__*/ new Set([
	"table",
	"td",
	"th"
]);
function Ue(e) {
	return He.has(W(e));
}
var We = [":popover-open", ":modal"];
function Ge(e) {
	return We.some((t) => {
		try {
			return e.matches(t);
		} catch {
			return !1;
		}
	});
}
var Ke = [
	"transform",
	"translate",
	"scale",
	"rotate",
	"perspective"
], qe = [
	"transform",
	"translate",
	"scale",
	"rotate",
	"perspective",
	"filter"
], Je = [
	"paint",
	"layout",
	"strict",
	"content"
];
function Ye(e) {
	let t = Ze(), n = q(e) ? X(e) : e;
	return Ke.some((e) => n[e] ? n[e] !== "none" : !1) || (n.containerType ? n.containerType !== "normal" : !1) || !t && (n.backdropFilter ? n.backdropFilter !== "none" : !1) || !t && (n.filter ? n.filter !== "none" : !1) || qe.some((e) => (n.willChange || "").includes(e)) || Je.some((e) => (n.contain || "").includes(e));
}
function Xe(e) {
	let t = Z(e);
	for (; J(t) && !Y(t);) {
		if (Ye(t)) return t;
		if (Ge(t)) return null;
		t = Z(t);
	}
	return null;
}
function Ze() {
	return typeof CSS > "u" || !CSS.supports ? !1 : CSS.supports("-webkit-backdrop-filter", "none");
}
var Qe = /*#__PURE__*/ new Set([
	"html",
	"body",
	"#document"
]);
function Y(e) {
	return Qe.has(W(e));
}
function X(e) {
	return G(e).getComputedStyle(e);
}
function $e(e) {
	return q(e) ? {
		scrollLeft: e.scrollLeft,
		scrollTop: e.scrollTop
	} : {
		scrollLeft: e.scrollX,
		scrollTop: e.scrollY
	};
}
function Z(e) {
	if (W(e) === "html") return e;
	let t = e.assignedSlot || e.parentNode || ze(e) && e.host || K(e);
	return ze(t) ? t.host : t;
}
function et(e) {
	let t = Z(e);
	return Y(t) ? e.ownerDocument ? e.ownerDocument.body : e.body : J(t) && Ve(t) ? t : et(t);
}
function tt(e, t, n) {
	t === void 0 && (t = []), n === void 0 && (n = !0);
	let r = et(e), i = r === e.ownerDocument?.body, a = G(r);
	if (i) {
		let e = nt(a);
		return t.concat(a, a.visualViewport || [], Ve(r) ? r : [], e && n ? tt(e) : []);
	}
	return t.concat(r, tt(r, [], n));
}
function nt(e) {
	return e.parent && Object.getPrototypeOf(e.parent) ? e.frameElement : null;
}
//#endregion
//#region ../node_modules/.pnpm/@floating-ui+dom@1.7.2/node_modules/@floating-ui/dom/dist/floating-ui.dom.mjs
function rt(e) {
	let t = X(e), n = parseFloat(t.width) || 0, r = parseFloat(t.height) || 0, i = J(e), a = i ? e.offsetWidth : n, o = i ? e.offsetHeight : r, s = L(n) !== a || L(r) !== o;
	return s && (n = a, r = o), {
		width: n,
		height: r,
		$: s
	};
}
function it(e) {
	return q(e) ? e : e.contextElement;
}
function Q(e) {
	let t = it(e);
	if (!J(t)) return z(1);
	let n = t.getBoundingClientRect(), { width: r, height: i, $: a } = rt(t), o = (a ? L(n.width) : n.width) / r, s = (a ? L(n.height) : n.height) / i;
	return (!o || !Number.isFinite(o)) && (o = 1), (!s || !Number.isFinite(s)) && (s = 1), {
		x: o,
		y: s
	};
}
var at = /*#__PURE__*/ z(0);
function ot(e) {
	let t = G(e);
	return !Ze() || !t.visualViewport ? at : {
		x: t.visualViewport.offsetLeft,
		y: t.visualViewport.offsetTop
	};
}
function st(e, t, n) {
	return t === void 0 && (t = !1), !n || t && n !== G(e) ? !1 : t;
}
function $(e, t, n, r) {
	t === void 0 && (t = !1), n === void 0 && (n = !1);
	let i = e.getBoundingClientRect(), a = it(e), o = z(1);
	t && (r ? q(r) && (o = Q(r)) : o = Q(e));
	let s = st(a, n, r) ? ot(a) : z(0), c = (i.left + s.x) / o.x, l = (i.top + s.y) / o.y, u = i.width / o.x, d = i.height / o.y;
	if (a) {
		let e = G(a), t = r && q(r) ? G(r) : r, n = e, i = nt(n);
		for (; i && r && t !== n;) {
			let e = Q(i), t = i.getBoundingClientRect(), r = X(i), a = t.left + (i.clientLeft + parseFloat(r.paddingLeft)) * e.x, o = t.top + (i.clientTop + parseFloat(r.paddingTop)) * e.y;
			c *= e.x, l *= e.y, u *= e.x, d *= e.y, c += a, l += o, n = G(i), i = nt(n);
		}
	}
	return Se({
		width: u,
		height: d,
		x: c,
		y: l
	});
}
function ct(e, t) {
	let n = $e(e).scrollLeft;
	return t ? t.left + n : $(K(e)).left + n;
}
function lt(e, t, n) {
	n === void 0 && (n = !1);
	let r = e.getBoundingClientRect();
	return {
		x: r.left + t.scrollLeft - (n ? 0 : ct(e, r)),
		y: r.top + t.scrollTop
	};
}
function ut(e) {
	let { elements: t, rect: n, offsetParent: r, strategy: i } = e, a = i === "fixed", o = K(r), s = t ? Ge(t.floating) : !1;
	if (r === o || s && a) return n;
	let c = {
		scrollLeft: 0,
		scrollTop: 0
	}, l = z(1), u = z(0), d = J(r);
	if ((d || !d && !a) && ((W(r) !== "body" || Ve(o)) && (c = $e(r)), J(r))) {
		let e = $(r);
		l = Q(r), u.x = e.x + r.clientLeft, u.y = e.y + r.clientTop;
	}
	let f = o && !d && !a ? lt(o, c, !0) : z(0);
	return {
		width: n.width * l.x,
		height: n.height * l.y,
		x: n.x * l.x - c.scrollLeft * l.x + u.x + f.x,
		y: n.y * l.y - c.scrollTop * l.y + u.y + f.y
	};
}
function dt(e) {
	return Array.from(e.getClientRects());
}
function ft(e) {
	let t = K(e), n = $e(e), r = e.ownerDocument.body, i = I(t.scrollWidth, t.clientWidth, r.scrollWidth, r.clientWidth), a = I(t.scrollHeight, t.clientHeight, r.scrollHeight, r.clientHeight), o = -n.scrollLeft + ct(e), s = -n.scrollTop;
	return X(r).direction === "rtl" && (o += I(t.clientWidth, r.clientWidth) - i), {
		width: i,
		height: a,
		x: o,
		y: s
	};
}
function pt(e, t) {
	let n = G(e), r = K(e), i = n.visualViewport, a = r.clientWidth, o = r.clientHeight, s = 0, c = 0;
	if (i) {
		a = i.width, o = i.height;
		let e = Ze();
		(!e || e && t === "fixed") && (s = i.offsetLeft, c = i.offsetTop);
	}
	return {
		width: a,
		height: o,
		x: s,
		y: c
	};
}
var mt = /*#__PURE__*/ new Set(["absolute", "fixed"]);
function ht(e, t) {
	let n = $(e, !0, t === "fixed"), r = n.top + e.clientTop, i = n.left + e.clientLeft, a = J(e) ? Q(e) : z(1);
	return {
		width: e.clientWidth * a.x,
		height: e.clientHeight * a.y,
		x: i * a.x,
		y: r * a.y
	};
}
function gt(e, t, n) {
	let r;
	if (t === "viewport") r = pt(e, n);
	else if (t === "document") r = ft(K(e));
	else if (q(t)) r = ht(t, n);
	else {
		let n = ot(e);
		r = {
			x: t.x - n.x,
			y: t.y - n.y,
			width: t.width,
			height: t.height
		};
	}
	return Se(r);
}
function _t(e, t) {
	let n = Z(e);
	return n === t || !q(n) || Y(n) ? !1 : X(n).position === "fixed" || _t(n, t);
}
function vt(e, t) {
	let n = t.get(e);
	if (n) return n;
	let r = tt(e, [], !1).filter((e) => q(e) && W(e) !== "body"), i = null, a = X(e).position === "fixed", o = a ? Z(e) : e;
	for (; q(o) && !Y(o);) {
		let t = X(o), n = Ye(o);
		!n && t.position === "fixed" && (i = null), (a ? !n && !i : !n && t.position === "static" && i && mt.has(i.position) || Ve(o) && !n && _t(e, o)) ? r = r.filter((e) => e !== o) : i = t, o = Z(o);
	}
	return t.set(e, r), r;
}
function yt(e) {
	let { element: t, boundary: n, rootBoundary: r, strategy: i } = e, a = [...n === "clippingAncestors" ? Ge(t) ? [] : vt(t, this._c) : [].concat(n), r], o = a[0], s = a.reduce((e, n) => {
		let r = gt(t, n, i);
		return e.top = I(r.top, e.top), e.right = F(r.right, e.right), e.bottom = F(r.bottom, e.bottom), e.left = I(r.left, e.left), e;
	}, gt(t, o, i));
	return {
		width: s.right - s.left,
		height: s.bottom - s.top,
		x: s.left,
		y: s.top
	};
}
function bt(e) {
	let { width: t, height: n } = rt(e);
	return {
		width: t,
		height: n
	};
}
function xt(e, t, n) {
	let r = J(t), i = K(t), a = n === "fixed", o = $(e, !0, a, t), s = {
		scrollLeft: 0,
		scrollTop: 0
	}, c = z(0);
	function l() {
		c.x = ct(i);
	}
	if (r || !r && !a) {
		if ((W(t) !== "body" || Ve(i)) && (s = $e(t)), r) {
			let e = $(t, !0, a, t);
			c.x = e.x + t.clientLeft, c.y = e.y + t.clientTop;
		} else i && l();
	}
	a && !r && i && l();
	let u = i && !r && !a ? lt(i, s) : z(0);
	return {
		x: o.left + s.scrollLeft - c.x - u.x,
		y: o.top + s.scrollTop - c.y - u.y,
		width: o.width,
		height: o.height
	};
}
function St(e) {
	return X(e).position === "static";
}
function Ct(e, t) {
	if (!J(e) || X(e).position === "fixed") return null;
	if (t) return t(e);
	let n = e.offsetParent;
	return K(e) === n && (n = n.ownerDocument.body), n;
}
function wt(e, t) {
	let n = G(e);
	if (Ge(e)) return n;
	if (!J(e)) {
		let t = Z(e);
		for (; t && !Y(t);) {
			if (q(t) && !St(t)) return t;
			t = Z(t);
		}
		return n;
	}
	let r = Ct(e, t);
	for (; r && Ue(r) && St(r);) r = Ct(r, t);
	return r && Y(r) && St(r) && !Ye(r) ? n : r || Xe(e) || n;
}
var Tt = async function(e) {
	let t = this.getOffsetParent || wt, n = this.getDimensions, r = await n(e.floating);
	return {
		reference: xt(e.reference, await t(e.floating), e.strategy),
		floating: {
			x: 0,
			y: 0,
			width: r.width,
			height: r.height
		}
	};
};
function Et(e) {
	return X(e).direction === "rtl";
}
var Dt = {
	convertOffsetParentRelativeRectToViewportRelativeRect: ut,
	getDocumentElement: K,
	getClippingRect: yt,
	getOffsetParent: wt,
	getElementRects: Tt,
	getClientRects: dt,
	getDimensions: bt,
	getScale: Q,
	isElement: q,
	isRTL: Et
};
function Ot(e, t) {
	return e.x === t.x && e.y === t.y && e.width === t.width && e.height === t.height;
}
function kt(e, t) {
	let n = null, r, i = K(e);
	function a() {
		var e;
		clearTimeout(r), (e = n) == null || e.disconnect(), n = null;
	}
	function o(s, c) {
		s === void 0 && (s = !1), c === void 0 && (c = 1), a();
		let l = e.getBoundingClientRect(), { left: u, top: d, width: f, height: p } = l;
		if (s || t(), !f || !p) return;
		let m = R(d), h = R(i.clientWidth - (u + f)), g = R(i.clientHeight - (d + p)), _ = R(u), v = {
			rootMargin: -m + "px " + -h + "px " + -g + "px " + -_ + "px",
			threshold: I(0, F(1, c)) || 1
		}, y = !0;
		function b(t) {
			let n = t[0].intersectionRatio;
			if (n !== c) {
				if (!y) return o();
				n ? o(!1, n) : r = setTimeout(() => {
					o(!1, 1e-7);
				}, 1e3);
			}
			n === 1 && !Ot(l, e.getBoundingClientRect()) && o(), y = !1;
		}
		try {
			n = new IntersectionObserver(b, {
				...v,
				root: i.ownerDocument
			});
		} catch {
			n = new IntersectionObserver(b, v);
		}
		n.observe(e);
	}
	return o(!0), a;
}
function At(e, t, n, r) {
	r === void 0 && (r = {});
	let { ancestorScroll: i = !0, ancestorResize: a = !0, elementResize: o = typeof ResizeObserver == "function", layoutShift: s = typeof IntersectionObserver == "function", animationFrame: c = !1 } = r, l = it(e), u = i || a ? [...l ? tt(l) : [], ...tt(t)] : [];
	u.forEach((e) => {
		i && e.addEventListener("scroll", n, { passive: !0 }), a && e.addEventListener("resize", n);
	});
	let d = l && s ? kt(l, n) : null, f = -1, p = null;
	o && (p = new ResizeObserver((e) => {
		let [r] = e;
		r && r.target === l && p && (p.unobserve(t), cancelAnimationFrame(f), f = requestAnimationFrame(() => {
			var e;
			(e = p) == null || e.observe(t);
		})), n();
	}), l && !c && p.observe(l), p.observe(t));
	let m, h = c ? $(e) : null;
	c && g();
	function g() {
		let t = $(e);
		h && !Ot(h, t) && n(), h = t, m = requestAnimationFrame(g);
	}
	return n(), () => {
		var e;
		u.forEach((e) => {
			i && e.removeEventListener("scroll", n), a && e.removeEventListener("resize", n);
		}), d?.(), (e = p) == null || e.disconnect(), p = null, c && cancelAnimationFrame(m);
	};
}
var jt = Ne, Mt = Pe, Nt = De, Pt = Ie, Ft = Ae, It = Ee, Lt = Fe, Rt = (e, t, n) => {
	let r = /* @__PURE__ */ new Map(), i = {
		platform: Dt,
		...n
	}, a = {
		...i.platform,
		_c: r
	};
	return we(e, t, {
		...i,
		platform: a
	});
}, zt = typeof document < "u" ? x.useLayoutEffect : function() {};
function Bt(e, t) {
	if (e === t) return !0;
	if (typeof e != typeof t) return !1;
	if (typeof e == "function" && e.toString() === t.toString()) return !0;
	let n, r, i;
	if (e && t && typeof e == "object") {
		if (Array.isArray(e)) {
			if (n = e.length, n !== t.length) return !1;
			for (r = n; r-- !== 0;) if (!Bt(e[r], t[r])) return !1;
			return !0;
		}
		if (i = Object.keys(e), n = i.length, n !== Object.keys(t).length) return !1;
		for (r = n; r-- !== 0;) if (!{}.hasOwnProperty.call(t, i[r])) return !1;
		for (r = n; r-- !== 0;) {
			let n = i[r];
			if (!(n === "_owner" && e.$$typeof) && !Bt(e[n], t[n])) return !1;
		}
		return !0;
	}
	return e !== e && t !== t;
}
function Vt(e) {
	return typeof window > "u" ? 1 : (e.ownerDocument.defaultView || window).devicePixelRatio || 1;
}
function Ht(e, t) {
	let n = Vt(e);
	return Math.round(t * n) / n;
}
function Ut(e) {
	let t = x.useRef(e);
	return zt(() => {
		t.current = e;
	}), t;
}
function Wt(e) {
	e === void 0 && (e = {});
	let { placement: t = "bottom", strategy: n = "absolute", middleware: r = [], platform: i, elements: { reference: a, floating: o } = {}, transform: s = !0, whileElementsMounted: c, open: l } = e, [u, d] = x.useState({
		x: 0,
		y: 0,
		strategy: n,
		placement: t,
		middlewareData: {},
		isPositioned: !1
	}), [f, p] = x.useState(r);
	Bt(f, r) || p(r);
	let [m, h] = x.useState(null), [g, _] = x.useState(null), v = x.useCallback((e) => {
		e !== C.current && (C.current = e, h(e));
	}, []), y = x.useCallback((e) => {
		e !== w.current && (w.current = e, _(e));
	}, []), b = a || m, S = o || g, C = x.useRef(null), w = x.useRef(null), T = x.useRef(u), ee = c != null, E = Ut(c), D = Ut(i), O = Ut(l), A = x.useCallback(() => {
		if (!C.current || !w.current) return;
		let e = {
			placement: t,
			strategy: n,
			middleware: f
		};
		D.current && (e.platform = D.current), Rt(C.current, w.current, e).then((e) => {
			let t = {
				...e,
				isPositioned: O.current !== !1
			};
			j.current && !Bt(T.current, t) && (T.current = t, k.flushSync(() => {
				d(t);
			}));
		});
	}, [
		f,
		t,
		n,
		D,
		O
	]);
	zt(() => {
		l === !1 && T.current.isPositioned && (T.current.isPositioned = !1, d((e) => ({
			...e,
			isPositioned: !1
		})));
	}, [l]);
	let j = x.useRef(!1);
	zt(() => (j.current = !0, () => {
		j.current = !1;
	}), []), zt(() => {
		if (b && (C.current = b), S && (w.current = S), b && S) {
			if (E.current) return E.current(b, S, A);
			A();
		}
	}, [
		b,
		S,
		A,
		E,
		ee
	]);
	let M = x.useMemo(() => ({
		reference: C,
		floating: w,
		setReference: v,
		setFloating: y
	}), [v, y]), N = x.useMemo(() => ({
		reference: b,
		floating: S
	}), [b, S]), P = x.useMemo(() => {
		let e = {
			position: n,
			left: 0,
			top: 0
		};
		if (!N.floating) return e;
		let t = Ht(N.floating, u.x), r = Ht(N.floating, u.y);
		return s ? {
			...e,
			transform: "translate(" + t + "px, " + r + "px)",
			...Vt(N.floating) >= 1.5 && { willChange: "transform" }
		} : {
			position: n,
			left: t,
			top: r
		};
	}, [
		n,
		s,
		N.floating,
		u.x,
		u.y
	]);
	return x.useMemo(() => ({
		...u,
		update: A,
		refs: M,
		elements: N,
		floatingStyles: P
	}), [
		u,
		A,
		M,
		N,
		P
	]);
}
var Gt = (e) => {
	function t(e) {
		return {}.hasOwnProperty.call(e, "current");
	}
	return {
		name: "arrow",
		options: e,
		fn(n) {
			let { element: r, padding: i } = typeof e == "function" ? e(n) : e;
			return r && t(r) ? r.current == null ? {} : It({
				element: r.current,
				padding: i
			}).fn(n) : r ? It({
				element: r,
				padding: i
			}).fn(n) : {};
		}
	};
}, Kt = (e, t) => ({
	...jt(e),
	options: [e, t]
}), qt = (e, t) => ({
	...Mt(e),
	options: [e, t]
}), Jt = (e, t) => ({
	...Lt(e),
	options: [e, t]
}), Yt = (e, t) => ({
	...Nt(e),
	options: [e, t]
}), Xt = (e, t) => ({
	...Pt(e),
	options: [e, t]
}), Zt = (e, t) => ({
	...Ft(e),
	options: [e, t]
}), Qt = (e, t) => ({
	...Gt(e),
	options: [e, t]
}), $t = "Arrow", en = x.forwardRef((e, t) => {
	let { children: n, width: r = 10, height: i = 5, ...a } = e;
	return /* @__PURE__ */ (0, A.jsx)(d.svg, {
		...a,
		ref: t,
		width: r,
		height: i,
		viewBox: "0 0 30 10",
		preserveAspectRatio: "none",
		children: e.asChild ? n : /* @__PURE__ */ (0, A.jsx)("polygon", { points: "0,0 30,0 15,10" })
	});
});
en.displayName = $t;
var tn = en, nn = "Popper", [rn, an] = v(nn), [on, sn] = rn(nn), cn = (e) => {
	let { __scopePopper: t, children: n } = e, [r, i] = x.useState(null);
	return /* @__PURE__ */ (0, A.jsx)(on, {
		scope: t,
		anchor: r,
		onAnchorChange: i,
		children: n
	});
};
cn.displayName = nn;
var ln = "PopperAnchor", un = x.forwardRef((e, t) => {
	let { __scopePopper: n, virtualRef: i, ...a } = e, o = sn(ln, n), s = x.useRef(null), c = r(t, s), l = x.useRef(null);
	return x.useEffect(() => {
		let e = l.current;
		l.current = i?.current || s.current, e !== l.current && o.onAnchorChange(l.current);
	}), i ? null : /* @__PURE__ */ (0, A.jsx)(d.div, {
		...a,
		ref: c
	});
});
un.displayName = ln;
var dn = "PopperContent", [fn, pn] = rn(dn), mn = x.forwardRef((e, t) => {
	let { __scopePopper: n, side: i = "bottom", sideOffset: a = 0, align: o = "center", alignOffset: s = 0, arrowPadding: c = 0, avoidCollisions: l = !0, collisionBoundary: f = [], collisionPadding: p = 0, sticky: m = "partial", hideWhenDetached: h = !1, updatePositionStrategy: g = "optimized", onPlaced: v, ...y } = e, b = sn(dn, n), [S, C] = x.useState(null), w = r(t, (e) => C(e)), [T, ee] = x.useState(null), E = te(T), D = E?.width ?? 0, O = E?.height ?? 0, k = i + (o === "center" ? "" : "-" + o), j = typeof p == "number" ? p : {
		top: 0,
		right: 0,
		bottom: 0,
		left: 0,
		...p
	}, M = Array.isArray(f) ? f : [f], N = M.length > 0, P = {
		padding: j,
		boundary: M.filter(vn),
		altBoundary: N
	}, { refs: ne, floatingStyles: F, placement: I, isPositioned: L, middlewareData: R } = Wt({
		strategy: "fixed",
		placement: k,
		whileElementsMounted: (...e) => At(...e, { animationFrame: g === "always" }),
		elements: { reference: b.anchor },
		middleware: [
			Kt({
				mainAxis: a + O,
				alignmentAxis: s
			}),
			l && qt({
				mainAxis: !0,
				crossAxis: !1,
				limiter: m === "partial" ? Jt() : void 0,
				...P
			}),
			l && Yt({ ...P }),
			Xt({
				...P,
				apply: ({ elements: e, rects: t, availableWidth: n, availableHeight: r }) => {
					let { width: i, height: a } = t.reference, o = e.floating.style;
					o.setProperty("--radix-popper-available-width", `${n}px`), o.setProperty("--radix-popper-available-height", `${r}px`), o.setProperty("--radix-popper-anchor-width", `${i}px`), o.setProperty("--radix-popper-anchor-height", `${a}px`);
				}
			}),
			T && Qt({
				element: T,
				padding: c
			}),
			yn({
				arrowWidth: D,
				arrowHeight: O
			}),
			h && Zt({
				strategy: "referenceHidden",
				...P
			})
		]
	}), [z, re] = bn(I), ie = _(v);
	u(() => {
		L && ie?.();
	}, [L, ie]);
	let ae = R.arrow?.x, B = R.arrow?.y, V = R.arrow?.centerOffset !== 0, [H, oe] = x.useState();
	return u(() => {
		S && oe(window.getComputedStyle(S).zIndex);
	}, [S]), /* @__PURE__ */ (0, A.jsx)("div", {
		ref: ne.setFloating,
		"data-radix-popper-content-wrapper": "",
		style: {
			...F,
			transform: L ? F.transform : "translate(0, -200%)",
			minWidth: "max-content",
			zIndex: H,
			"--radix-popper-transform-origin": [R.transformOrigin?.x, R.transformOrigin?.y].join(" "),
			...R.hide?.referenceHidden && {
				visibility: "hidden",
				pointerEvents: "none"
			}
		},
		dir: e.dir,
		children: /* @__PURE__ */ (0, A.jsx)(fn, {
			scope: n,
			placedSide: z,
			onArrowChange: ee,
			arrowX: ae,
			arrowY: B,
			shouldHideArrow: V,
			children: /* @__PURE__ */ (0, A.jsx)(d.div, {
				"data-side": z,
				"data-align": re,
				...y,
				ref: w,
				style: {
					...y.style,
					animation: L ? void 0 : "none"
				}
			})
		})
	});
});
mn.displayName = dn;
var hn = "PopperArrow", gn = {
	top: "bottom",
	right: "left",
	bottom: "top",
	left: "right"
}, _n = x.forwardRef(function(e, t) {
	let { __scopePopper: n, ...r } = e, i = pn(hn, n), a = gn[i.placedSide];
	return /* @__PURE__ */ (0, A.jsx)("span", {
		ref: i.onArrowChange,
		style: {
			position: "absolute",
			left: i.arrowX,
			top: i.arrowY,
			[a]: 0,
			transformOrigin: {
				top: "",
				right: "0 0",
				bottom: "center 0",
				left: "100% 0"
			}[i.placedSide],
			transform: {
				top: "translateY(100%)",
				right: "translateY(50%) rotate(90deg) translateX(-50%)",
				bottom: "rotate(180deg)",
				left: "translateY(50%) rotate(-90deg) translateX(50%)"
			}[i.placedSide],
			visibility: i.shouldHideArrow ? "hidden" : void 0
		},
		children: /* @__PURE__ */ (0, A.jsx)(tn, {
			...r,
			ref: t,
			style: {
				...r.style,
				display: "block"
			}
		})
	});
});
_n.displayName = hn;
function vn(e) {
	return e !== null;
}
var yn = (e) => ({
	name: "transformOrigin",
	options: e,
	fn(t) {
		let { placement: n, rects: r, middlewareData: i } = t, a = i.arrow?.centerOffset !== 0, o = a ? 0 : e.arrowWidth, s = a ? 0 : e.arrowHeight, [c, l] = bn(n), u = {
			start: "0%",
			center: "50%",
			end: "100%"
		}[l], d = (i.arrow?.x ?? 0) + o / 2, f = (i.arrow?.y ?? 0) + s / 2, p = "", m = "";
		return c === "bottom" ? (p = a ? u : `${d}px`, m = `${-s}px`) : c === "top" ? (p = a ? u : `${d}px`, m = `${r.floating.height + s}px`) : c === "right" ? (p = `${-s}px`, m = a ? u : `${f}px`) : c === "left" && (p = `${r.floating.width + s}px`, m = a ? u : `${f}px`), { data: {
			x: p,
			y: m
		} };
	}
});
function bn(e) {
	let [t, n = "center"] = e.split("-");
	return [t, n];
}
var xn = cn, Sn = un, Cn = mn, wn = _n, [Tn, En] = v("Tooltip", [an]), Dn = an(), On = "TooltipProvider", kn = 700, An = "tooltip.open", [jn, Mn] = Tn(On), Nn = (e) => {
	let { __scopeTooltip: t, delayDuration: n = kn, skipDelayDuration: r = 300, disableHoverableContent: i = !1, children: a } = e, o = x.useRef(!0), s = x.useRef(!1), c = x.useRef(0);
	return x.useEffect(() => {
		let e = c.current;
		return () => window.clearTimeout(e);
	}, []), /* @__PURE__ */ (0, A.jsx)(jn, {
		scope: t,
		isOpenDelayedRef: o,
		delayDuration: n,
		onOpen: x.useCallback(() => {
			window.clearTimeout(c.current), o.current = !1;
		}, []),
		onClose: x.useCallback(() => {
			window.clearTimeout(c.current), c.current = window.setTimeout(() => o.current = !0, r);
		}, [r]),
		isPointerInTransitRef: s,
		onPointerInTransitChange: x.useCallback((e) => {
			s.current = e;
		}, []),
		disableHoverableContent: i,
		children: a
	});
};
Nn.displayName = On;
var Pn = "Tooltip", [Fn, In] = Tn(Pn), Ln = (e) => {
	let { __scopeTooltip: t, children: n, open: r, defaultOpen: i, onOpenChange: a, disableHoverableContent: o, delayDuration: s } = e, c = Mn(Pn, e.__scopeTooltip), l = Dn(t), [u, d] = x.useState(null), f = b(), p = x.useRef(0), m = o ?? c.disableHoverableContent, h = s ?? c.delayDuration, g = x.useRef(!1), [_, v] = y({
		prop: r,
		defaultProp: i ?? !1,
		onChange: (e) => {
			e ? (c.onOpen(), document.dispatchEvent(new CustomEvent(An))) : c.onClose(), a?.(e);
		},
		caller: Pn
	}), S = x.useMemo(() => _ ? g.current ? "delayed-open" : "instant-open" : "closed", [_]), C = x.useCallback(() => {
		window.clearTimeout(p.current), p.current = 0, g.current = !1, v(!0);
	}, [v]), w = x.useCallback(() => {
		window.clearTimeout(p.current), p.current = 0, v(!1);
	}, [v]), T = x.useCallback(() => {
		window.clearTimeout(p.current), p.current = window.setTimeout(() => {
			g.current = !0, v(!0), p.current = 0;
		}, h);
	}, [h, v]);
	return x.useEffect(() => () => {
		p.current &&= (window.clearTimeout(p.current), 0);
	}, []), /* @__PURE__ */ (0, A.jsx)(xn, {
		...l,
		children: /* @__PURE__ */ (0, A.jsx)(Fn, {
			scope: t,
			contentId: f,
			open: _,
			stateAttribute: S,
			trigger: u,
			onTriggerChange: d,
			onTriggerEnter: x.useCallback(() => {
				c.isOpenDelayedRef.current ? T() : C();
			}, [
				c.isOpenDelayedRef,
				T,
				C
			]),
			onTriggerLeave: x.useCallback(() => {
				m ? w() : (window.clearTimeout(p.current), p.current = 0);
			}, [w, m]),
			onOpen: C,
			onClose: w,
			disableHoverableContent: m,
			children: n
		})
	});
};
Ln.displayName = Pn;
var Rn = "TooltipTrigger", zn = x.forwardRef((e, t) => {
	let { __scopeTooltip: n, ...i } = e, a = In(Rn, n), o = Mn(Rn, n), s = Dn(n), l = x.useRef(null), u = r(t, l, a.onTriggerChange), f = x.useRef(!1), p = x.useRef(!1), m = x.useCallback(() => f.current = !1, []);
	return x.useEffect(() => () => document.removeEventListener("pointerup", m), [m]), /* @__PURE__ */ (0, A.jsx)(Sn, {
		asChild: !0,
		...s,
		children: /* @__PURE__ */ (0, A.jsx)(d.button, {
			"aria-describedby": a.open ? a.contentId : void 0,
			"data-state": a.stateAttribute,
			...i,
			ref: u,
			onPointerMove: c(e.onPointerMove, (e) => {
				e.pointerType !== "touch" && !p.current && !o.isPointerInTransitRef.current && (a.onTriggerEnter(), p.current = !0);
			}),
			onPointerLeave: c(e.onPointerLeave, () => {
				a.onTriggerLeave(), p.current = !1;
			}),
			onPointerDown: c(e.onPointerDown, () => {
				a.open && a.onClose(), f.current = !0, document.addEventListener("pointerup", m, { once: !0 });
			}),
			onFocus: c(e.onFocus, () => {
				f.current || a.onOpen();
			}),
			onBlur: c(e.onBlur, a.onClose),
			onClick: c(e.onClick, a.onClose)
		})
	});
});
zn.displayName = Rn;
var Bn = "TooltipPortal", [Vn, Hn] = Tn(Bn, { forceMount: void 0 }), Un = (e) => {
	let { __scopeTooltip: t, forceMount: n, children: r, container: i } = e, a = In(Bn, t);
	return /* @__PURE__ */ (0, A.jsx)(Vn, {
		scope: t,
		forceMount: n,
		children: /* @__PURE__ */ (0, A.jsx)(m, {
			present: n || a.open,
			children: /* @__PURE__ */ (0, A.jsx)(g, {
				asChild: !0,
				container: i,
				children: r
			})
		})
	});
};
Un.displayName = Bn;
var Wn = "TooltipContent", Gn = x.forwardRef((e, t) => {
	let n = Hn(Wn, e.__scopeTooltip), { forceMount: r = n.forceMount, side: i = "top", ...a } = e, o = In(Wn, e.__scopeTooltip);
	return /* @__PURE__ */ (0, A.jsx)(m, {
		present: r || o.open,
		children: o.disableHoverableContent ? /* @__PURE__ */ (0, A.jsx)(Xn, {
			side: i,
			...a,
			ref: t
		}) : /* @__PURE__ */ (0, A.jsx)(Kn, {
			side: i,
			...a,
			ref: t
		})
	});
}), Kn = x.forwardRef((e, t) => {
	let n = In(Wn, e.__scopeTooltip), i = Mn(Wn, e.__scopeTooltip), a = x.useRef(null), o = r(t, a), [s, c] = x.useState(null), { trigger: l, onClose: u } = n, d = a.current, { onPointerInTransitChange: f } = i, p = x.useCallback(() => {
		c(null), f(!1);
	}, [f]), m = x.useCallback((e, t) => {
		let n = e.currentTarget, r = {
			x: e.clientX,
			y: e.clientY
		}, i = er(r, $n(r, n.getBoundingClientRect())), a = tr(t.getBoundingClientRect()), o = rr([...i, ...a]);
		c(o), f(!0);
	}, [f]);
	return x.useEffect(() => () => p(), [p]), x.useEffect(() => {
		if (l && d) {
			let e = (e) => m(e, d), t = (e) => m(e, l);
			return l.addEventListener("pointerleave", e), d.addEventListener("pointerleave", t), () => {
				l.removeEventListener("pointerleave", e), d.removeEventListener("pointerleave", t);
			};
		}
	}, [
		l,
		d,
		m,
		p
	]), x.useEffect(() => {
		if (s) {
			let e = (e) => {
				let t = e.target, n = {
					x: e.clientX,
					y: e.clientY
				}, r = l?.contains(t) || d?.contains(t), i = !nr(n, s);
				r ? p() : i && (p(), u());
			};
			return document.addEventListener("pointermove", e), () => document.removeEventListener("pointermove", e);
		}
	}, [
		l,
		d,
		s,
		u,
		p
	]), /* @__PURE__ */ (0, A.jsx)(Xn, {
		...e,
		ref: o
	});
}), [qn, Jn] = Tn(Pn, { isInside: !1 }), Yn = t("TooltipContent"), Xn = x.forwardRef((e, t) => {
	let { __scopeTooltip: n, children: r, "aria-label": i, onEscapeKeyDown: a, onPointerDownOutside: o, ...s } = e, c = In(Wn, n), l = Dn(n), { onClose: u } = c;
	return x.useEffect(() => (document.addEventListener(An, u), () => document.removeEventListener(An, u)), [u]), x.useEffect(() => {
		if (c.trigger) {
			let e = (e) => {
				e.target?.contains(c.trigger) && u();
			};
			return window.addEventListener("scroll", e, { capture: !0 }), () => window.removeEventListener("scroll", e, { capture: !0 });
		}
	}, [c.trigger, u]), /* @__PURE__ */ (0, A.jsx)(h, {
		asChild: !0,
		disableOutsidePointerEvents: !1,
		onEscapeKeyDown: a,
		onPointerDownOutside: o,
		onFocusOutside: (e) => e.preventDefault(),
		onDismiss: u,
		children: /* @__PURE__ */ (0, A.jsxs)(Cn, {
			"data-state": c.stateAttribute,
			...l,
			...s,
			ref: t,
			style: {
				...s.style,
				"--radix-tooltip-content-transform-origin": "var(--radix-popper-transform-origin)",
				"--radix-tooltip-content-available-width": "var(--radix-popper-available-width)",
				"--radix-tooltip-content-available-height": "var(--radix-popper-available-height)",
				"--radix-tooltip-trigger-width": "var(--radix-popper-anchor-width)",
				"--radix-tooltip-trigger-height": "var(--radix-popper-anchor-height)"
			},
			children: [/* @__PURE__ */ (0, A.jsx)(Yn, { children: r }), /* @__PURE__ */ (0, A.jsx)(qn, {
				scope: n,
				isInside: !0,
				children: /* @__PURE__ */ (0, A.jsx)(P, {
					id: c.contentId,
					role: "tooltip",
					children: i || r
				})
			})]
		})
	});
});
Gn.displayName = Wn;
var Zn = "TooltipArrow", Qn = x.forwardRef((e, t) => {
	let { __scopeTooltip: n, ...r } = e, i = Dn(n);
	return Jn(Zn, n).isInside ? null : /* @__PURE__ */ (0, A.jsx)(wn, {
		...i,
		...r,
		ref: t
	});
});
Qn.displayName = Zn;
function $n(e, t) {
	let n = Math.abs(t.top - e.y), r = Math.abs(t.bottom - e.y), i = Math.abs(t.right - e.x), a = Math.abs(t.left - e.x);
	switch (Math.min(n, r, i, a)) {
		case a: return "left";
		case i: return "right";
		case n: return "top";
		case r: return "bottom";
		default: throw Error("unreachable");
	}
}
function er(e, t, n = 5) {
	let r = [];
	switch (t) {
		case "top":
			r.push({
				x: e.x - n,
				y: e.y + n
			}, {
				x: e.x + n,
				y: e.y + n
			});
			break;
		case "bottom":
			r.push({
				x: e.x - n,
				y: e.y - n
			}, {
				x: e.x + n,
				y: e.y - n
			});
			break;
		case "left":
			r.push({
				x: e.x + n,
				y: e.y - n
			}, {
				x: e.x + n,
				y: e.y + n
			});
			break;
		case "right": r.push({
			x: e.x - n,
			y: e.y - n
		}, {
			x: e.x - n,
			y: e.y + n
		});
	}
	return r;
}
function tr(e) {
	let { top: t, right: n, bottom: r, left: i } = e;
	return [
		{
			x: i,
			y: t
		},
		{
			x: n,
			y: t
		},
		{
			x: n,
			y: r
		},
		{
			x: i,
			y: r
		}
	];
}
function nr(e, t) {
	let { x: n, y: r } = e, i = !1;
	for (let e = 0, a = t.length - 1; e < t.length; a = e++) {
		let o = t[e], s = t[a], c = o.x, l = o.y, u = s.x, d = s.y;
		l > r != d > r && n < (u - c) * (r - l) / (d - l) + c && (i = !i);
	}
	return i;
}
function rr(e) {
	let t = e.slice();
	return t.sort((e, t) => e.x < t.x ? -1 : e.x > t.x ? 1 : e.y < t.y ? -1 : +(e.y > t.y)), ir(t);
}
function ir(e) {
	if (e.length <= 1) return e.slice();
	let t = [];
	for (let n = 0; n < e.length; n++) {
		let r = e[n];
		for (; t.length >= 2;) {
			let e = t[t.length - 1], n = t[t.length - 2];
			if ((e.x - n.x) * (r.y - n.y) >= (e.y - n.y) * (r.x - n.x)) t.pop();
			else break;
		}
		t.push(r);
	}
	t.pop();
	let n = [];
	for (let t = e.length - 1; t >= 0; t--) {
		let r = e[t];
		for (; n.length >= 2;) {
			let e = n[n.length - 1], t = n[n.length - 2];
			if ((e.x - t.x) * (r.y - t.y) >= (e.y - t.y) * (r.x - t.x)) n.pop();
			else break;
		}
		n.push(r);
	}
	return n.pop(), t.length === 1 && n.length === 1 && t[0].x === n[0].x && t[0].y === n[0].y ? t : t.concat(n);
}
var ar = Nn, or = Ln, sr = zn, cr = Un, lr = Gn, ur = a(), dr = (e) => {
	let t = (0, ur.c)(6), n, r;
	t[0] === e ? (n = t[1], r = t[2]) : ({delayDuration: r, ...n} = e, t[0] = e, t[1] = n, t[2] = r);
	let i = r === void 0 ? 400 : r, a;
	return t[3] !== i || t[4] !== n ? (a = /* @__PURE__ */ (0, A.jsx)(ar, {
		delayDuration: i,
		...n
	}), t[3] = i, t[4] = n, t[5] = a) : a = t[5], a;
}, fr = p(cr), pr = or, mr = f(lr), hr = sr, gr = x.forwardRef((e, t) => {
	let r = (0, ur.c)(11), i, a, o;
	r[0] === e ? (i = r[1], a = r[2], o = r[3]) : ({className: i, sideOffset: o, ...a} = e, r[0] = e, r[1] = i, r[2] = a, r[3] = o);
	let s = o === void 0 ? 4 : o, c;
	r[4] === i ? c = r[5] : (c = n("z-50 overflow-hidden rounded-md border bg-popover px-3 py-1.5 text-sm text-popover-foreground shadow-xs data-[side=bottom]:slide-in-from-top-1 data-[side=left]:slide-in-from-right-1 data-[side=right]:slide-in-from-left-1 data-[side=top]:slide-in-from-bottom-1", i), r[4] = i, r[5] = c);
	let u;
	return r[6] !== a || r[7] !== t || r[8] !== s || r[9] !== c ? (u = /* @__PURE__ */ (0, A.jsx)(l, { children: /* @__PURE__ */ (0, A.jsx)(mr, {
		ref: t,
		sideOffset: s,
		className: c,
		...a
	}) }), r[6] = a, r[7] = t, r[8] = s, r[9] = c, r[10] = u) : u = r[10], u;
});
gr.displayName = lr.displayName;
var _r = (e) => {
	let t = (0, ur.c)(22), n, r, i, a, o, s, c, l;
	t[0] === e ? (n = t[1], r = t[2], i = t[3], a = t[4], o = t[5], s = t[6], c = t[7], l = t[8]) : ({content: i, children: r, usePortal: s, asChild: c, tabIndex: l, side: o, align: n, ...a} = e, t[0] = e, t[1] = n, t[2] = r, t[3] = i, t[4] = a, t[5] = o, t[6] = s, t[7] = c, t[8] = l);
	let u = s === void 0 || s, d = c === void 0 || c;
	if (i == null || i === "") return r;
	let f;
	t[9] !== d || t[10] !== r || t[11] !== l ? (f = /* @__PURE__ */ (0, A.jsx)(hr, {
		asChild: d,
		tabIndex: l,
		children: r
	}), t[9] = d, t[10] = r, t[11] = l, t[12] = f) : f = t[12];
	let p;
	t[13] !== n || t[14] !== i || t[15] !== o || t[16] !== u ? (p = u ? /* @__PURE__ */ (0, A.jsx)(fr, { children: /* @__PURE__ */ (0, A.jsx)(gr, {
		side: o,
		align: n,
		children: i
	}) }) : /* @__PURE__ */ (0, A.jsx)(gr, {
		side: o,
		align: n,
		children: i
	}), t[13] = n, t[14] = i, t[15] = o, t[16] = u, t[17] = p) : p = t[17];
	let m;
	return t[18] !== a || t[19] !== f || t[20] !== p ? (m = /* @__PURE__ */ (0, A.jsxs)(pr, {
		disableHoverableContent: !0,
		...a,
		children: [f, p]
	}), t[18] = a, t[19] = f, t[20] = p, t[21] = m) : m = t[21], m;
};
//#endregion
export { pr as a, wn as c, an as d, te as f, O as g, N as h, dr as i, Cn as l, j as m, gr as n, hr as o, P as p, fr as r, Sn as s, _r as t, xn as u };
