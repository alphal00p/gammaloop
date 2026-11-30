import { a as e } from "./rolldown-runtime-Cb76FRpK.js";
import { h as t, r as n } from "./button-DdXAm8iz.js";
import { t as r } from "./react-ofJbxM4x.js";
import { t as i } from "./compiler-runtime-Cj8ZWiNS.js";
import { t as a } from "./jsx-runtime-DgDPJV9S.js";
import { Tt as o } from "./use-restore-focus-D5D9xEjZ.js";
//#region ../node_modules/.pnpm/@radix-ui+react-label@2.1.7_@types+react-dom@19.2.5_@types+react@19.2.18__@types+react@_81412ca2c9e8ab48c66df9560ce8a98f/node_modules/@radix-ui/react-label/dist/index.mjs
var s = /* @__PURE__ */ e(r(), 1), c = a(), l = "Label", u = s.forwardRef((e, t) => /* @__PURE__ */ (0, c.jsx)(o.label, {
	...e,
	ref: t,
	onMouseDown: (t) => {
		t.target.closest("button, input, select, textarea") || (e.onMouseDown?.(t), !t.defaultPrevented && t.detail > 1 && t.preventDefault());
	}
}));
u.displayName = l;
var d = u, f = {
	prefix: String(Math.round(Math.random() * 1e10)),
	current: 0
}, p = /*#__PURE__*/ s.createContext(f), m = /*#__PURE__*/ s.createContext(!1);
typeof window < "u" && window.document && window.document.createElement;
var h = /* @__PURE__ */ new WeakMap();
function g(e = !1) {
	let t = (0, s.useContext)(p), n = (0, s.useRef)(null);
	if (n.current === null && !e) {
		let e = s.default.__SECRET_INTERNALS_DO_NOT_USE_OR_YOU_WILL_BE_FIRED?.ReactCurrentOwner?.current;
		if (e) {
			let n = h.get(e);
			n == null ? h.set(e, {
				id: t.current,
				state: e.memoizedState
			}) : e.memoizedState !== n.state && (t.current = n.id, h.delete(e));
		}
		n.current = ++t.current;
	}
	return n.current;
}
function _(e) {
	let t = (0, s.useContext)(p), n = g(!!e), r = `react-aria${t.prefix}`;
	return e || `${r}-${n}`;
}
function v(e) {
	let t = s.useId(), [n] = (0, s.useState)(C()), r = n ? "react-aria" : `react-aria${f.prefix}`;
	return e || `${r}-${t}`;
}
var y = typeof s.useId == "function" ? v : _;
function b() {
	return !1;
}
function x() {
	return !0;
}
function S(e) {
	return () => {};
}
function C() {
	return typeof s.useSyncExternalStore == "function" ? s.useSyncExternalStore(S, b, x) : (0, s.useContext)(m);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+i18n@3.12.16_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/i18n/dist/utils.mjs
var w = /* @__PURE__ */ new Set([
	"Arab",
	"Syrc",
	"Samr",
	"Mand",
	"Thaa",
	"Mend",
	"Nkoo",
	"Adlm",
	"Rohg",
	"Hebr"
]), T = /* @__PURE__ */ new Set([
	"ae",
	"ar",
	"arc",
	"bcc",
	"bqi",
	"ckb",
	"dv",
	"fa",
	"glk",
	"he",
	"ku",
	"mzn",
	"nqo",
	"pnb",
	"ps",
	"sd",
	"ug",
	"ur",
	"yi"
]);
function E(e) {
	if (Intl.Locale) {
		let t = new Intl.Locale(e).maximize(), n = typeof t.getTextInfo == "function" ? t.getTextInfo() : t.textInfo;
		if (n) return n.direction === "rtl";
		if (t.script) return w.has(t.script);
	}
	let t = e.split("-")[0];
	return T.has(t);
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+i18n@3.12.16_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/i18n/dist/useDefaultLocale.mjs
var D = Symbol.for("react-aria.i18n.locale");
function O() {
	let e = typeof window < "u" && window[D] || typeof navigator < "u" && (navigator.language || navigator.userLanguage) || "en-US";
	try {
		Intl.DateTimeFormat.supportedLocalesOf([e]);
	} catch {
		e = "en-US";
	}
	return {
		locale: e,
		direction: E(e) ? "rtl" : "ltr"
	};
}
var k = O(), A = /* @__PURE__ */ new Set();
function j() {
	k = O();
	for (let e of A) e(k);
}
function M() {
	let e = C(), [t, n] = (0, s.useState)(k);
	return (0, s.useEffect)(() => (A.size === 0 && window.addEventListener("languagechange", j), A.add(n), () => {
		A.delete(n), A.size === 0 && window.removeEventListener("languagechange", j);
	}), []), e ? {
		locale: typeof window < "u" && window[D] || "en-US",
		direction: "ltr"
	} : t;
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+i18n@3.12.16_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/i18n/dist/context.mjs
var N = /*#__PURE__*/ s.createContext(null);
function P(e) {
	let { locale: t, children: n } = e, r = s.useMemo(() => ({
		locale: t,
		direction: E(t) ? "rtl" : "ltr"
	}), [t]);
	return /*#__PURE__*/ s.createElement(N.Provider, { value: r }, n);
}
function F(e) {
	let { children: t } = e, n = M();
	return /*#__PURE__*/ s.createElement(N.Provider, { value: n }, t);
}
function I(e) {
	let { locale: t, children: n } = e;
	return t ? /*#__PURE__*/ s.createElement(P, {
		locale: t,
		children: n
	}) : /*#__PURE__*/ s.createElement(F, { children: n });
}
function L() {
	let e = M();
	return (0, s.useContext)(N) || e;
}
//#endregion
//#region ../node_modules/.pnpm/@internationalized+number@3.6.5/node_modules/@internationalized/number/dist/NumberFormatter.mjs
var R = /* @__PURE__ */ new Map(), z = !1;
try {
	z = new Intl.NumberFormat("de-DE", { signDisplay: "exceptZero" }).resolvedOptions().signDisplay === "exceptZero";
} catch {}
var B = !1;
try {
	B = new Intl.NumberFormat("de-DE", {
		style: "unit",
		unit: "degree"
	}).resolvedOptions().style === "unit";
} catch {}
var V = { degree: { narrow: {
	default: "°",
	"ja-JP": " 度",
	"zh-TW": "度",
	"sl-SI": " °"
} } }, H = class {
	format(e) {
		let t = "";
		if (t = !z && this.options.signDisplay != null ? W(this.numberFormatter, this.options.signDisplay, e) : this.numberFormatter.format(e), this.options.style === "unit" && !B) {
			let { unit: e, unitDisplay: n = "short", locale: r } = this.resolvedOptions();
			if (!e) return t;
			let i = V[e]?.[n];
			t += i[r] || i.default;
		}
		return t;
	}
	formatToParts(e) {
		return this.numberFormatter.formatToParts(e);
	}
	formatRange(e, t) {
		if (typeof this.numberFormatter.formatRange == "function") return this.numberFormatter.formatRange(e, t);
		if (t < e) throw RangeError("End date must be >= start date");
		return `${this.format(e)} \u{2013} ${this.format(t)}`;
	}
	formatRangeToParts(e, t) {
		if (typeof this.numberFormatter.formatRangeToParts == "function") return this.numberFormatter.formatRangeToParts(e, t);
		if (t < e) throw RangeError("End date must be >= start date");
		let n = this.numberFormatter.formatToParts(e), r = this.numberFormatter.formatToParts(t);
		return [
			...n.map((e) => ({
				...e,
				source: "startRange"
			})),
			{
				type: "literal",
				value: " – ",
				source: "shared"
			},
			...r.map((e) => ({
				...e,
				source: "endRange"
			}))
		];
	}
	resolvedOptions() {
		let e = this.numberFormatter.resolvedOptions();
		return !z && this.options.signDisplay != null && (e = {
			...e,
			signDisplay: this.options.signDisplay
		}), !B && this.options.style === "unit" && (e = {
			...e,
			style: "unit",
			unit: this.options.unit,
			unitDisplay: this.options.unitDisplay
		}), e;
	}
	constructor(e, t = {}) {
		this.numberFormatter = U(e, t), this.options = t;
	}
};
function U(e, t = {}) {
	let { numberingSystem: n } = t;
	if (n && e.includes("-nu-") && (e.includes("-u-") || (e += "-u-"), e += `-nu-${n}`), t.style === "unit" && !B) {
		let { unit: e, unitDisplay: n = "short" } = t;
		if (!e) throw Error("unit option must be provided with style: \"unit\"");
		if (!V[e]?.[n]) throw Error(`Unsupported unit ${e} with unitDisplay = ${n}`);
		t = {
			...t,
			style: "decimal"
		};
	}
	let r = e + (t ? Object.entries(t).sort((e, t) => e[0] < t[0] ? -1 : 1).join() : "");
	if (R.has(r)) return R.get(r);
	let i = new Intl.NumberFormat(e, t);
	return R.set(r, i), i;
}
function W(e, t, n) {
	if (t === "auto") return e.format(n);
	if (t === "never") return e.format(Math.abs(n));
	{
		let r = !1;
		if (t === "always" ? r = n > 0 || Object.is(n, 0) : t === "exceptZero" && (Object.is(n, -0) || Object.is(n, 0) ? n = Math.abs(n) : r = n > 0), r) {
			let t = e.format(-n), r = e.format(n), i = t.replace(r, "").replace(/\u200e|\u061C/, "");
			return [...i].length !== 1 && console.warn("@react-aria/i18n polyfill for NumberFormat signDisplay: Unsupported case"), t.replace(r, "!!!").replace(i, "+").replace("!!!", r);
		}
		return e.format(n);
	}
}
//#endregion
//#region ../node_modules/.pnpm/@react-aria+i18n@3.12.16_react-dom@19.2.8_react@19.2.8__react@19.2.8/node_modules/@react-aria/i18n/dist/useNumberFormatter.mjs
function G(e = {}) {
	let { locale: t } = L();
	return (0, s.useMemo)(() => new H(t, e), [t, e]);
}
//#endregion
//#region src/components/ui/label.tsx
var K = i(), q = n("text-sm font-medium leading-none peer-disabled:cursor-not-allowed peer-disabled:opacity-70"), J = s.forwardRef((e, n) => {
	let r = (0, K.c)(9), i, a;
	r[0] === e ? (i = r[1], a = r[2]) : ({className: i, ...a} = e, r[0] = e, r[1] = i, r[2] = a);
	let o;
	r[3] === i ? o = r[4] : (o = t(q(), i), r[3] = i, r[4] = o);
	let s;
	return r[5] !== a || r[6] !== n || r[7] !== o ? (s = /* @__PURE__ */ (0, c.jsx)(d, {
		ref: n,
		className: o,
		...a
	}), r[5] = a, r[6] = n, r[7] = o, r[8] = s) : s = r[8], s;
});
J.displayName = d.displayName;
//#endregion
export { I as a, L as i, G as n, C as o, H as r, y as s, J as t };
