import { a as e } from "./rolldown-runtime-Cb76FRpK.js";
import { d as t, g as n, h as r, n as i, p as a, r as o } from "./button-DdXAm8iz.js";
import { t as s } from "./react-ofJbxM4x.js";
import { t as c } from "./compiler-runtime-Cj8ZWiNS.js";
import { t as l } from "./jsx-runtime-DgDPJV9S.js";
import { $ as u, Ct as d, F as f, M as p, Q as m, Y as h, at as g, ct as _, et as v, it as y, nt as ee, ot as te, rt as ne, st as re, t as ie, tt as ae, wt as oe } from "./use-restore-focus-D5D9xEjZ.js";
//#region ../node_modules/.pnpm/@radix-ui+react-alert-dialog@1.1.15_@types+react-dom@19.2.5_@types+react@19.2.18__@type_36e0b4da7f89163cc490cb4818f5dcd8/node_modules/@radix-ui/react-alert-dialog/dist/index.mjs
var b = /* @__PURE__ */ e(s(), 1), x = l(), S = "AlertDialog", [se, ce] = oe(S, [_]), C = _(), w = (e) => {
	let { __scopeAlertDialog: t, ...n } = e, r = C(t);
	return /* @__PURE__ */ (0, x.jsx)(y, {
		...r,
		...n,
		modal: !0
	});
};
w.displayName = S;
var le = "AlertDialogTrigger", ue = b.forwardRef((e, t) => {
	let { __scopeAlertDialog: n, ...r } = e, i = C(n);
	return /* @__PURE__ */ (0, x.jsx)(te, {
		...i,
		...r,
		ref: t
	});
});
ue.displayName = le;
var de = "AlertDialogPortal", T = (e) => {
	let { __scopeAlertDialog: t, ...n } = e, r = C(t);
	return /* @__PURE__ */ (0, x.jsx)(ne, {
		...r,
		...n
	});
};
T.displayName = de;
var fe = "AlertDialogOverlay", E = b.forwardRef((e, t) => {
	let { __scopeAlertDialog: n, ...r } = e, i = C(n);
	return /* @__PURE__ */ (0, x.jsx)(ee, {
		...i,
		...r,
		ref: t
	});
});
E.displayName = fe;
var D = "AlertDialogContent", [pe, me] = se(D), he = t("AlertDialogContent"), O = b.forwardRef((e, t) => {
	let { __scopeAlertDialog: n, children: r, ...i } = e, o = C(n), s = b.useRef(null), c = a(t, s), l = b.useRef(null);
	return /* @__PURE__ */ (0, x.jsx)(re, {
		contentName: D,
		titleName: k,
		docsSlug: "alert-dialog",
		children: /* @__PURE__ */ (0, x.jsx)(pe, {
			scope: n,
			cancelRef: l,
			children: /* @__PURE__ */ (0, x.jsxs)(v, {
				role: "alertdialog",
				...o,
				...i,
				ref: c,
				onOpenAutoFocus: d(i.onOpenAutoFocus, (e) => {
					e.preventDefault(), l.current?.focus({ preventScroll: !0 });
				}),
				onPointerDownOutside: (e) => e.preventDefault(),
				onInteractOutside: (e) => e.preventDefault(),
				children: [/* @__PURE__ */ (0, x.jsx)(he, { children: r }), /* @__PURE__ */ (0, x.jsx)(ve, { contentRef: s })]
			})
		})
	});
});
O.displayName = D;
var k = "AlertDialogTitle", A = b.forwardRef((e, t) => {
	let { __scopeAlertDialog: n, ...r } = e, i = C(n);
	return /* @__PURE__ */ (0, x.jsx)(g, {
		...i,
		...r,
		ref: t
	});
});
A.displayName = k;
var ge = "AlertDialogDescription", j = b.forwardRef((e, t) => {
	let { __scopeAlertDialog: n, ...r } = e, i = C(n);
	return /* @__PURE__ */ (0, x.jsx)(ae, {
		...i,
		...r,
		ref: t
	});
});
j.displayName = ge;
var _e = "AlertDialogAction", M = b.forwardRef((e, t) => {
	let { __scopeAlertDialog: n, ...r } = e, i = C(n);
	return /* @__PURE__ */ (0, x.jsx)(u, {
		...i,
		...r,
		ref: t
	});
});
M.displayName = _e;
var N = "AlertDialogCancel", P = b.forwardRef((e, t) => {
	let { __scopeAlertDialog: n, ...r } = e, { cancelRef: i } = me(N, n), o = C(n), s = a(t, i);
	return /* @__PURE__ */ (0, x.jsx)(u, {
		...o,
		...r,
		ref: s
	});
});
P.displayName = N;
var ve = ({ contentRef: e }) => {
	let t = `\`${D}\` requires a description for the component to be accessible for screen reader users.

You can add a description to the \`${D}\` by passing a \`${ge}\` component as a child, which also benefits sighted users by adding visible context to the dialog.

Alternatively, you can use your own component as a description by assigning it an \`id\` and passing the same value to the \`aria-describedby\` prop in \`${D}\`. If the description is confusing or duplicative for sighted users, you can use the \`@radix-ui/react-visually-hidden\` primitive as a wrapper around your description component.

For more information, see https://radix-ui.com/primitives/docs/components/alert-dialog`;
	return b.useEffect(() => {
		document.getElementById(e.current?.getAttribute("aria-describedby")) || console.warn(t);
	}, [t, e]), null;
}, ye = w, F = T, I = E, L = O, R = M, z = P, B = A, V = j, H = c(), U = ye, W = h(({ children: e, ...t }) => /* @__PURE__ */ (0, x.jsx)(F, {
	...t,
	children: /* @__PURE__ */ (0, x.jsx)(m, { children: /* @__PURE__ */ (0, x.jsx)("div", {
		className: "fixed inset-0 z-50 flex items-end justify-center sm:items-start sm:top-[15%]",
		children: e
	}) })
}));
W.displayName = F.displayName;
var G = b.forwardRef((e, t) => {
	let n = (0, H.c)(9), i, a;
	if (n[0] !== e) {
		let { className: t, children: r, ...o } = e;
		i = t, a = o, n[0] = e, n[1] = i, n[2] = a;
	} else i = n[1], a = n[2];
	let o;
	n[3] === i ? o = n[4] : (o = r("fixed inset-0 z-50 bg-background/80 backdrop-blur-xs transition-opacity animate-in fade-in", i), n[3] = i, n[4] = o);
	let s;
	return n[5] !== a || n[6] !== t || n[7] !== o ? (s = /* @__PURE__ */ (0, x.jsx)(I, {
		className: o,
		...a,
		ref: t
	}), n[5] = a, n[6] = t, n[7] = o, n[8] = s) : s = n[8], s;
});
G.displayName = I.displayName;
var K = b.forwardRef((e, t) => {
	let n = (0, H.c)(11), i, a;
	n[0] === e ? (i = n[1], a = n[2]) : ({className: i, ...a} = e, n[0] = e, n[1] = i, n[2] = a);
	let o = ie(), s;
	n[3] === Symbol.for("react.memo_cache_sentinel") ? (s = /* @__PURE__ */ (0, x.jsx)(G, {}), n[3] = s) : s = n[3];
	let c;
	n[4] === i ? c = n[5] : (c = r("fixed z-50 grid w-full max-w-2xl scale-100 gap-4 border bg-background p-6 opacity-100 shadow-sm animate-in fade-in-90 slide-in-from-bottom-10 sm:rounded-lg sm:zoom-in-90 sm:slide-in-from-bottom-0 md:w-full", i), n[4] = i, n[5] = c);
	let l;
	return n[6] !== a || n[7] !== t || n[8] !== o || n[9] !== c ? (l = /* @__PURE__ */ (0, x.jsxs)(W, { children: [s, /* @__PURE__ */ (0, x.jsx)(L, {
		ref: t,
		className: c,
		...o,
		...a
	})] }), n[6] = a, n[7] = t, n[8] = o, n[9] = c, n[10] = l) : l = n[10], l;
});
K.displayName = L.displayName;
var q = (e) => {
	let t = (0, H.c)(8), n, i;
	t[0] === e ? (n = t[1], i = t[2]) : ({className: n, ...i} = e, t[0] = e, t[1] = n, t[2] = i);
	let a;
	t[3] === n ? a = t[4] : (a = r("flex flex-col space-y-2 text-center sm:text-left", n), t[3] = n, t[4] = a);
	let o;
	return t[5] !== i || t[6] !== a ? (o = /* @__PURE__ */ (0, x.jsx)("div", {
		className: a,
		...i
	}), t[5] = i, t[6] = a, t[7] = o) : o = t[7], o;
};
q.displayName = "AlertDialogHeader";
var J = (e) => {
	let t = (0, H.c)(8), n, i;
	t[0] === e ? (n = t[1], i = t[2]) : ({className: n, ...i} = e, t[0] = e, t[1] = n, t[2] = i);
	let a;
	t[3] === n ? a = t[4] : (a = r("flex flex-col-reverse sm:flex-row sm:justify-end sm:space-x-2", n), t[3] = n, t[4] = a);
	let o;
	return t[5] !== i || t[6] !== a ? (o = /* @__PURE__ */ (0, x.jsx)("div", {
		className: a,
		...i
	}), t[5] = i, t[6] = a, t[7] = o) : o = t[7], o;
};
J.displayName = "AlertDialogFooter";
var Y = b.forwardRef((e, t) => {
	let n = (0, H.c)(9), i, a;
	n[0] === e ? (i = n[1], a = n[2]) : ({className: i, ...a} = e, n[0] = e, n[1] = i, n[2] = a);
	let o;
	n[3] === i ? o = n[4] : (o = r("text-lg font-semibold", i), n[3] = i, n[4] = o);
	let s;
	return n[5] !== a || n[6] !== t || n[7] !== o ? (s = /* @__PURE__ */ (0, x.jsx)(B, {
		ref: t,
		className: o,
		...a
	}), n[5] = a, n[6] = t, n[7] = o, n[8] = s) : s = n[8], s;
});
Y.displayName = B.displayName;
var X = b.forwardRef((e, t) => {
	let n = (0, H.c)(9), i, a;
	n[0] === e ? (i = n[1], a = n[2]) : ({className: i, ...a} = e, n[0] = e, n[1] = i, n[2] = a);
	let o;
	n[3] === i ? o = n[4] : (o = r("text-muted-foreground", i), n[3] = i, n[4] = o);
	let s;
	return n[5] !== a || n[6] !== t || n[7] !== o ? (s = /* @__PURE__ */ (0, x.jsx)(V, {
		ref: t,
		className: o,
		...a
	}), n[5] = a, n[6] = t, n[7] = o, n[8] = s) : s = n[8], s;
});
X.displayName = V.displayName;
var Z = b.forwardRef((e, t) => {
	let n = (0, H.c)(9), a, o;
	n[0] === e ? (a = n[1], o = n[2]) : ({className: a, ...o} = e, n[0] = e, n[1] = a, n[2] = o);
	let s;
	n[3] === a ? s = n[4] : (s = r(i(), a), n[3] = a, n[4] = s);
	let c;
	return n[5] !== o || n[6] !== t || n[7] !== s ? (c = /* @__PURE__ */ (0, x.jsx)(R, {
		ref: t,
		className: s,
		...o
	}), n[5] = o, n[6] = t, n[7] = s, n[8] = c) : c = n[8], c;
});
Z.displayName = R.displayName;
var Q = b.forwardRef((e, t) => {
	let n = (0, H.c)(9), a, o;
	n[0] === e ? (a = n[1], o = n[2]) : ({className: a, ...o} = e, n[0] = e, n[1] = a, n[2] = o);
	let s;
	n[3] === a ? s = n[4] : (s = r(i({ variant: "destructive" }), a), n[3] = a, n[4] = s);
	let c;
	return n[5] !== o || n[6] !== t || n[7] !== s ? (c = /* @__PURE__ */ (0, x.jsx)(R, {
		ref: t,
		className: s,
		...o
	}), n[5] = o, n[6] = t, n[7] = s, n[8] = c) : c = n[8], c;
});
Q.displayName = "AlertDialogDestructiveAction";
var be = b.forwardRef((e, t) => {
	let n = (0, H.c)(9), a, o;
	n[0] === e ? (a = n[1], o = n[2]) : ({className: a, ...o} = e, n[0] = e, n[1] = a, n[2] = o);
	let s;
	n[3] === a ? s = n[4] : (s = r(i({ variant: "secondary" }), "mt-2 sm:mt-0", a), n[3] = a, n[4] = s);
	let c;
	return n[5] !== o || n[6] !== t || n[7] !== s ? (c = /* @__PURE__ */ (0, x.jsx)(z, {
		ref: t,
		className: s,
		...o
	}), n[5] = o, n[6] = t, n[7] = s, n[8] = c) : c = n[8], c;
});
be.displayName = z.displayName;
//#endregion
//#region src/utils/errors.ts
var $ = p({ detail: f() }), xe = p({ error: f() });
function Se(e) {
	if (!e) return "Unknown error";
	if (e instanceof Error) {
		let t = $.safeParse(e.cause);
		return t.success ? t.data.detail : Ce(e.message);
	}
	if (typeof e == "object") {
		let t = $.safeParse(e);
		if (t.success) return t.data.detail;
		let n = xe.safeParse(e);
		if (n.success) return n.data.error;
	}
	try {
		return JSON.stringify(e);
	} catch {
		return String(e);
	}
}
function Ce(e) {
	let t = we(e);
	if (!t) return e;
	let n = $.safeParse(t);
	if (n.success) return n.data.detail;
	let r = xe.safeParse(t);
	return r.success ? r.data.error : e;
}
function we(e) {
	try {
		return JSON.parse(e);
	} catch {
		return e;
	}
}
var Te = class extends Error {
	constructor(e = "The cell containing this UI element has not been run yet. Please run the cell first.") {
		super(e), this.name = "CellNotInitializedError";
	}
}, Ee = class extends Error {
	constructor(e = "This UI element could not reach its function on the kernel. Try re-running the cell.") {
		super(e), this.name = "FunctionNotFoundError";
	}
}, De = (e) => {
	let t = (0, H.c)(23), { error: r, className: i, action: a } = e, [o, s] = (0, b.useState)(!1);
	if (!r) return null;
	n.error(r);
	let c;
	t[0] === r ? c = t[1] : (c = Se(r), t[0] = r, t[1] = c);
	let l = c, u;
	t[2] === Symbol.for("react.memo_cache_sentinel") ? (u = () => s(!0), t[2] = u) : u = t[2];
	let d;
	t[3] === l ? d = t[4] : (d = /* @__PURE__ */ (0, x.jsx)("span", {
		className: "line-clamp-4",
		children: l
	}), t[3] = l, t[4] = d);
	let f;
	t[5] === a ? f = t[6] : (f = a && /* @__PURE__ */ (0, x.jsx)("div", {
		className: "flex justify-end",
		children: a
	}), t[5] = a, t[6] = f);
	let p;
	t[7] !== i || t[8] !== d || t[9] !== f ? (p = /* @__PURE__ */ (0, x.jsxs)(ke, {
		kind: "danger",
		className: i,
		clickable: !0,
		onClick: u,
		children: [d, f]
	}), t[7] = i, t[8] = d, t[9] = f, t[10] = p) : p = t[10];
	let m;
	t[11] === Symbol.for("react.memo_cache_sentinel") ? (m = /* @__PURE__ */ (0, x.jsx)(q, { children: /* @__PURE__ */ (0, x.jsx)(Y, {
		className: "text-error",
		children: "Error"
	}) }), t[11] = m) : m = t[11];
	let h;
	t[12] === l ? h = t[13] : (h = /* @__PURE__ */ (0, x.jsx)(X, {
		asChild: !0,
		className: "text-error text-sm p-2 font-mono overflow-auto whitespace-pre-wrap",
		children: /* @__PURE__ */ (0, x.jsx)("pre", { children: l })
	}), t[12] = l, t[13] = h);
	let g;
	t[14] === Symbol.for("react.memo_cache_sentinel") ? (g = /* @__PURE__ */ (0, x.jsx)(J, { children: /* @__PURE__ */ (0, x.jsx)(Z, {
		autoFocus: !0,
		onClick: () => s(!1),
		children: "Ok"
	}) }), t[14] = g) : g = t[14];
	let _;
	t[15] === h ? _ = t[16] : (_ = /* @__PURE__ */ (0, x.jsxs)(K, {
		className: "max-w-[80%] max-h-[80%] overflow-hidden flex flex-col",
		children: [
			m,
			h,
			g
		]
	}), t[15] = h, t[16] = _);
	let v;
	t[17] !== o || t[18] !== _ ? (v = /* @__PURE__ */ (0, x.jsx)(U, {
		open: o,
		onOpenChange: s,
		children: _
	}), t[17] = o, t[18] = _, t[19] = v) : v = t[19];
	let y;
	return t[20] !== v || t[21] !== p ? (y = /* @__PURE__ */ (0, x.jsxs)(x.Fragment, { children: [p, v] }), t[20] = v, t[21] = p, t[22] = y) : y = t[22], y;
}, Oe = o("text-sm p-2 border whitespace-pre-wrap overflow-hidden", {
	variants: {
		kind: {
			danger: "text-error border-(--red-6) shadow-md-solid shadow-error bg-(--red-1)",
			info: "text-primary border-(--blue-6) shadow-md-solid shadow-accent bg-(--blue-1)",
			warn: "border-(--yellow-6) bg-(--yellow-2) dark:bg-(--yellow-4) text-(--yellow-11) dark:text-(--yellow-12)"
		},
		clickable: { true: "cursor-pointer" }
	},
	compoundVariants: [
		{
			clickable: !0,
			kind: "danger",
			className: "hover:bg-(--red-3)"
		},
		{
			clickable: !0,
			kind: "info",
			className: "hover:bg-(--blue-3)"
		},
		{
			clickable: !0,
			kind: "warn",
			className: "hover:bg-(--yellow-3)"
		}
	],
	defaultVariants: { kind: "info" }
}), ke = (e) => {
	let t = (0, H.c)(14), n, i, a, o, s;
	t[0] === e ? (n = t[1], i = t[2], a = t[3], o = t[4], s = t[5]) : ({kind: o, clickable: a, className: i, children: n, ...s} = e, t[0] = e, t[1] = n, t[2] = i, t[3] = a, t[4] = o, t[5] = s);
	let c;
	t[6] !== i || t[7] !== a || t[8] !== o ? (c = r(Oe({
		kind: o,
		clickable: a
	}), i), t[6] = i, t[7] = a, t[8] = o, t[9] = c) : c = t[9];
	let l;
	return t[10] !== n || t[11] !== s || t[12] !== c ? (l = /* @__PURE__ */ (0, x.jsx)("div", {
		className: c,
		...s,
		children: n
	}), t[10] = n, t[11] = s, t[12] = c, t[13] = l) : l = t[13], l;
};
//#endregion
export { Se as a, be as c, Q as d, J as f, Ee as i, K as l, Y as m, De as n, U as o, q as p, Te as r, Z as s, ke as t, X as u };
