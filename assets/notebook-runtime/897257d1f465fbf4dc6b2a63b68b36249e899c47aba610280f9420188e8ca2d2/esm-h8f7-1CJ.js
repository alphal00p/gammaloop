import { a as e } from "./rolldown-runtime-Cb76FRpK.js";
import { t } from "./react-ofJbxM4x.js";
import { t as n } from "./jsx-runtime-DgDPJV9S.js";
import { $ as r, At as i, C as a, Ct as o, Dt as s, F as c, Ft as l, Gt as u, H as d, Ht as f, Kt as p, Lt as m, Nt as h, Rt as g, Ut as _, Vt as v, Z as y, _t as ee, a as te, at as b, bt as x, dt as S, ft as C, g as w, ht as T, it as E, j as D, jt as O, k, kt as A, mt as j, ot as M, p as ne, st as N, tt as re, ut as P, vt as ie, wt as F, x as ae, xt as oe, yt as I } from "./dist-Kxgjxakw.js";
import { a as L, c as R, l as z, n as B, o as V } from "./dist-CO1AwwG_.js";
import { a as H, c as se, i as ce, r as le } from "./dist-B1vYLK28.js";
import { n as U, t as ue } from "./objectWithoutPropertiesLoose-BRDcTsfB.js";
//#region ../node_modules/.pnpm/@codemirror+search@6.7.1/node_modules/@codemirror/search/dist/index.js
var W = /* @__PURE__ */ e(t()), de = typeof String.prototype.normalize == "function" ? (e) => e.normalize("NFKD") : (e) => e, G = class {
	constructor(e, t, n = 0, r = e.length, i, a) {
		this.test = a, this.value = {
			from: 0,
			to: 0,
			precise: !1
		}, this.done = !1, this.matches = [], this.buffer = "", this.bufferPos = 0, this.iter = e.iterRange(n, r), this.bufferStart = n, this.normalize = i ? (e) => i(de(e)) : de, this.query = this.normalize(t);
	}
	peek() {
		if (this.bufferPos == this.buffer.length) {
			if (this.bufferStart += this.buffer.length, this.iter.next(), this.iter.done) return -1;
			this.bufferPos = 0, this.buffer = this.iter.value;
		}
		return v(this.buffer, this.bufferPos);
	}
	next() {
		for (; this.matches.length;) this.matches.pop();
		return this.nextOverlapping();
	}
	nextOverlapping() {
		for (;;) {
			let e = this.peek();
			if (e < 0) return this.done = !0, this;
			let t = p(e), n = this.bufferStart + this.bufferPos;
			this.bufferPos += f(e);
			let r = this.normalize(t);
			if (r.length) for (let e = 0, i = n, a = !0;; e++) {
				let n = r.charCodeAt(e), o = this.match(n, i, a, this.bufferPos + this.bufferStart, e == r.length - 1);
				if (o) return this.value = o, this;
				if (e == r.length - 1) break;
				a && e < t.length && t.charCodeAt(e) == n ? i++ : a = !1;
			}
		}
	}
	match(e, t, n, r, i) {
		let a = null;
		for (let t = 0; t < this.matches.length;) {
			let n = this.matches[t], o = !1;
			this.query.charCodeAt(n.index) == e && (n.index == this.query.length - 1 ? a = {
				from: n.from,
				to: r,
				precise: i && n.precise
			} : (n.index++, o = !0)), o ? t++ : this.matches.splice(t, 1);
		}
		return this.query.charCodeAt(0) == e && (this.query.length == 1 ? a = {
			from: t,
			to: r,
			precise: n && i
		} : this.matches.push({
			from: t,
			index: 1,
			precise: n
		})), a && this.test && !this.test(a.from, a.to, this.buffer, this.bufferStart) && (a = null), a;
	}
};
typeof Symbol < "u" && (G.prototype[Symbol.iterator] = function() {
	return this;
});
var fe = {
	from: -1,
	to: -1,
	match: /*@__PURE__*/ /.*/.exec(""),
	precise: !0
}, pe = "gm" + (/x/.unicode == null ? "" : "u"), me = class {
	constructor(e, t, n, r = 0, i = e.length) {
		if (this.text = e, this.to = i, this.curLine = "", this.done = !1, this.value = fe, /\\[sWDnr]|\n|\r|\[\^/.test(t)) return new _e(e, t, n, r, i);
		this.re = new RegExp(t, pe + (n?.ignoreCase ? "i" : "")), this.test = n?.test, this.iter = e.iter();
		let a = e.lineAt(r);
		this.curLineStart = a.from, this.matchPos = K(e, r), this.getLine(this.curLineStart);
	}
	getLine(e) {
		this.iter.next(e), this.iter.lineBreak ? this.curLine = "" : (this.curLine = this.iter.value, this.curLineStart + this.curLine.length > this.to && (this.curLine = this.curLine.slice(0, this.to - this.curLineStart)), this.iter.next());
	}
	nextLine() {
		this.curLineStart = this.curLineStart + this.curLine.length + 1, this.curLineStart > this.to ? this.curLine = "" : this.getLine(0);
	}
	next() {
		for (let e = this.matchPos - this.curLineStart;;) {
			this.re.lastIndex = e;
			let t = this.matchPos <= this.to && this.re.exec(this.curLine);
			if (t) {
				let n = this.curLineStart + t.index, r = n + t[0].length;
				if (this.matchPos = K(this.text, r + +(n == r)), n == this.curLineStart + this.curLine.length && this.nextLine(), (n < r || n > this.value.to) && (!this.test || this.test(n, r, t))) return this.value = {
					from: n,
					to: r,
					precise: !0,
					match: t
				}, this;
				e = this.matchPos - this.curLineStart;
			} else if (this.curLineStart + this.curLine.length < this.to) this.nextLine(), e = 0;
			else return this.done = !0, this;
		}
	}
}, he = /*@__PURE__*/ new WeakMap(), ge = class e {
	constructor(e, t) {
		this.from = e, this.text = t;
	}
	get to() {
		return this.from + this.text.length;
	}
	static get(t, n, r) {
		let i = he.get(t);
		if (!i || i.from >= r || i.to <= n) {
			let i = new e(n, t.sliceString(n, r));
			return he.set(t, i), i;
		}
		if (i.from == n && i.to == r) return i;
		let { text: a, from: o } = i;
		return o > n && (a = t.sliceString(n, o) + a, o = n), i.to < r && (a += t.sliceString(i.to, r)), he.set(t, new e(o, a)), new e(n, a.slice(n - o, r - o));
	}
}, _e = class {
	constructor(e, t, n, r, i) {
		this.text = e, this.to = i, this.done = !1, this.value = fe, this.matchPos = K(e, r), this.re = new RegExp(t, pe + (n?.ignoreCase ? "i" : "")), this.test = n?.test, this.flat = ge.get(e, r, this.chunkEnd(r + 5e3));
	}
	chunkEnd(e) {
		return e >= this.to ? this.to : this.text.lineAt(e).to;
	}
	next() {
		for (;;) {
			let e = this.re.lastIndex = this.matchPos - this.flat.from, t = this.re.exec(this.flat.text);
			if (t && !t[0] && t.index == e && (this.re.lastIndex = e + 1, t = this.re.exec(this.flat.text)), t) {
				let e = this.flat.from + t.index, n = e + t[0].length;
				if ((this.flat.to >= this.to || t.index + t[0].length <= this.flat.text.length - 10) && (!this.test || this.test(e, n, t))) return this.value = {
					from: e,
					to: n,
					precise: !0,
					match: t
				}, this.matchPos = K(this.text, n + +(e == n)), this;
			}
			if (this.flat.to == this.to) return this.done = !0, this;
			this.flat = ge.get(this.text, this.flat.from, this.chunkEnd(this.flat.from + this.flat.text.length * 2));
		}
	}
};
typeof Symbol < "u" && (me.prototype[Symbol.iterator] = _e.prototype[Symbol.iterator] = function() {
	return this;
});
function ve(e) {
	try {
		return new RegExp(e, pe), !0;
	} catch {
		return !1;
	}
}
function K(e, t) {
	if (t >= e.length) return t;
	let n = e.lineAt(t), r;
	for (; t < n.to && (r = n.text.charCodeAt(t - n.from)) >= 56320 && r < 57344;) t++;
	return t;
}
var ye = (e) => {
	let { state: t } = e, n = String(t.doc.lineAt(e.state.selection.main.head).number), { close: i, result: a } = x(e, {
		label: t.phrase("Go to line"),
		input: {
			type: "text",
			name: "line",
			value: n
		},
		focus: !0,
		submitLabel: t.phrase("go")
	});
	return a.then((n) => {
		let a = n && /^([+-])?(\d+)?(:\d+)?(%)?$/.exec(n.elements.line.value);
		if (!a) {
			e.dispatch({ effects: i });
			return;
		}
		let o = t.doc.lineAt(t.selection.main.head), [, s, c, l, u] = a, d = l ? +l.slice(1) : 0, f = c ? +c : o.number;
		if (c && u) {
			let e = f / 100;
			s && (e = e * (s == "-" ? -1 : 1) + o.number / t.doc.lines), f = Math.round(t.doc.lines * e);
		} else c && s && (f = f * (s == "-" ? -1 : 1) + o.number);
		let p = t.doc.line(Math.max(1, Math.min(t.doc.lines, f))), m = A.cursor(p.from + Math.max(0, Math.min(d, p.length)));
		e.dispatch({
			effects: [i, r.scrollIntoView(m.from, { y: "center" })],
			selection: m
		});
	}), !0;
}, be = {
	highlightWordAroundCursor: !1,
	minSelectionLength: 1,
	maxMatches: 100,
	wholeWords: !1
}, xe = /*@__PURE__*/ O.define({ combine(e) {
	return _(e, be, {
		highlightWordAroundCursor: (e, t) => e || t,
		minSelectionLength: Math.min,
		maxMatches: Math.min
	});
} });
function Se(e) {
	let t = [Oe, De];
	return e && t.push(xe.of(e)), t;
}
var Ce = /*@__PURE__*/ y.mark({ class: "cm-selectionMatch" }), we = /*@__PURE__*/ y.mark({ class: "cm-selectionMatch cm-selectionMatch-main" });
function Te(e, t, n, r) {
	return (n == 0 || e(t.sliceDoc(n - 1, n)) != s.Word) && (r == t.doc.length || e(t.sliceDoc(r, r + 1)) != s.Word);
}
function Ee(e, t, n, r) {
	return e(t.sliceDoc(n, n + 1)) == s.Word && e(t.sliceDoc(r - 1, r)) == s.Word;
}
var De = /*@__PURE__*/ re.fromClass(class {
	constructor(e) {
		this.decorations = this.getDeco(e);
	}
	update(e) {
		(e.selectionSet || e.docChanged || e.viewportChanged) && (this.decorations = this.getDeco(e.view));
	}
	getDeco(e) {
		let t = e.state.facet(xe), { state: n } = e, r = n.selection;
		if (r.ranges.length > 1) return y.none;
		let i = r.main, a, o = null;
		if (i.empty) {
			if (!t.highlightWordAroundCursor) return y.none;
			let e = n.wordAt(i.head);
			if (!e) return y.none;
			o = n.charCategorizer(i.head), a = n.sliceDoc(e.from, e.to);
		} else {
			let e = i.to - i.from;
			if (e < t.minSelectionLength || e > 200) return y.none;
			if (t.wholeWords) {
				if (a = n.sliceDoc(i.from, i.to), o = n.charCategorizer(i.head), !(Te(o, n, i.from, i.to) && Ee(o, n, i.from, i.to))) return y.none;
			} else if (a = n.sliceDoc(i.from, i.to), !a) return y.none;
		}
		let s = [];
		for (let r of e.visibleRanges) {
			let e = new G(n.doc, a, r.from, r.to);
			for (; !e.next().done;) {
				let { from: r, to: a } = e.value;
				if ((!o || Te(o, n, r, a)) && (i.empty && r <= i.from && a >= i.to ? s.push(we.range(r, a)) : (r >= i.to || a <= i.from) && s.push(Ce.range(r, a)), s.length > t.maxMatches)) return y.none;
			}
		}
		return y.set(s);
	}
}, { decorations: (e) => e.decorations }), Oe = /*@__PURE__*/ r.baseTheme({
	".cm-selectionMatch": { backgroundColor: "#99ff7780" },
	".cm-searchMatch .cm-selectionMatch": { backgroundColor: "transparent" }
}), ke = ({ state: e, dispatch: t }) => {
	let { selection: n } = e, r = A.create(n.ranges.map((t) => e.wordAt(t.head) || A.cursor(t.head)), n.mainIndex);
	return !r.eq(n) && (t(e.update({ selection: r })), !0);
};
function Ae(e, t) {
	let { main: n, ranges: r } = e.selection, i = e.wordAt(n.head), a = i && i.from == n.from && i.to == n.to;
	for (let n = !1, i = new G(e.doc, t, r[r.length - 1].to);;) if (i.next(), i.done) {
		if (n) return null;
		i = new G(e.doc, t, 0, Math.max(0, r[r.length - 1].from - 1)), n = !0;
	} else {
		if (n && r.some((e) => e.from == i.value.from)) continue;
		if (a) {
			let t = e.wordAt(i.value.from);
			if (!t || t.from != i.value.from || t.to != i.value.to) continue;
		}
		return i.value;
	}
}
var je = ({ state: e, dispatch: t }) => {
	let { ranges: n } = e.selection;
	if (n.some((e) => e.from === e.to)) return ke({
		state: e,
		dispatch: t
	});
	let i = e.sliceDoc(n[0].from, n[0].to);
	if (e.selection.ranges.some((t) => e.sliceDoc(t.from, t.to) != i)) return !1;
	let a = Ae(e, i);
	return a ? (t(e.update({
		selection: e.selection.addRange(A.range(a.from, a.to), !1),
		effects: r.scrollIntoView(a.to)
	})), !0) : !1;
}, q = /*@__PURE__*/ O.define({ combine(e) {
	return _(e, {
		top: !1,
		caseSensitive: !1,
		literal: !1,
		regexp: !1,
		wholeWord: !1,
		createPanel: (e) => new ot(e),
		scrollToMatch: (e) => r.scrollIntoView(e)
	});
} }), Me = class {
	constructor(e) {
		this.search = e.search, this.caseSensitive = !!e.caseSensitive, this.literal = !!e.literal, this.regexp = !!e.regexp, this.replace = e.replace || "", this.valid = !!this.search && (!this.regexp || ve(this.search)), this.unquoted = this.unquote(this.search), this.wholeWord = !!e.wholeWord, this.test = e.test;
	}
	unquote(e) {
		return this.literal ? e : e.replace(/\\([nrt\\])/g, (e, t) => t == "n" ? "\n" : t == "r" ? "\r" : t == "t" ? "	" : "\\");
	}
	eq(e) {
		return this.search == e.search && this.replace == e.replace && this.caseSensitive == e.caseSensitive && this.regexp == e.regexp && this.wholeWord == e.wholeWord && this.test == e.test;
	}
	create() {
		return this.regexp ? new Ve(this) : new Ie(this);
	}
	getCursor(e, t = 0, n) {
		let r = e.doc ? e : i.create({ doc: e });
		return n ??= r.doc.length, this.regexp ? Y(this, r, t, n) : J(this, r, t, n);
	}
}, Ne = class {
	constructor(e) {
		this.spec = e;
	}
};
function Pe(e, t, n) {
	return (r, i, a, o) => n && !n(r, i, a, o) ? !1 : e(r >= o && i <= o + a.length ? a.slice(r - o, i - o) : t.doc.sliceString(r, i), t, r, i);
}
function J(e, t, n, r) {
	let i;
	return e.wholeWord && (i = Fe(t.doc, t.charCategorizer(t.selection.main.head))), e.test && (i = Pe(e.test, t, i)), new G(t.doc, e.unquoted, n, r, e.caseSensitive ? void 0 : (e) => e.toLowerCase(), i);
}
function Fe(e, t) {
	return (n, r, i, a) => ((a > n || a + i.length < r) && (a = Math.max(0, n - 2), i = e.sliceString(a, Math.min(e.length, r + 2))), (t(Re(i, n - a)) != s.Word || t(ze(i, n - a)) != s.Word) && (t(ze(i, r - a)) != s.Word || t(Re(i, r - a)) != s.Word));
}
var Ie = class extends Ne {
	constructor(e) {
		super(e);
	}
	nextMatch(e, t, n) {
		let r = J(this.spec, e, n, e.doc.length).nextOverlapping();
		if (r.done) {
			let n = Math.min(e.doc.length, t + this.spec.unquoted.length);
			r = J(this.spec, e, 0, n).nextOverlapping();
		}
		return r.done || r.value.from == t && r.value.to == n ? null : r.value;
	}
	prevMatchInRange(e, t, n) {
		for (let r = n;;) {
			let n = Math.max(t, r - 1e4 - this.spec.unquoted.length), i = J(this.spec, e, n, r), a = null;
			for (; !i.nextOverlapping().done;) a = i.value;
			if (a) return a;
			if (n == t) return null;
			r -= 1e4;
		}
	}
	prevMatch(e, t, n) {
		let r = this.prevMatchInRange(e, 0, t);
		return r ||= this.prevMatchInRange(e, Math.max(0, n - this.spec.unquoted.length), e.doc.length), r && (r.from != t || r.to != n) ? r : null;
	}
	getReplacement(e) {
		return this.spec.unquote(this.spec.replace);
	}
	matchAll(e, t) {
		let n = J(this.spec, e, 0, e.doc.length), r = [];
		for (; !n.next().done;) {
			if (r.length >= t) return null;
			r.push(n.value);
		}
		return r;
	}
	highlight(e, t, n, r) {
		let i = J(this.spec, e, Math.max(0, t - this.spec.unquoted.length), Math.min(n + this.spec.unquoted.length, e.doc.length));
		for (; !i.next().done;) r(i.value.from, i.value.to);
	}
};
function Le(e, t, n) {
	return (r, i, a) => (!n || n(r, i, a)) && e(a[0], t, r, i);
}
function Y(e, t, n, r) {
	let i;
	return e.wholeWord && (i = Be(t.charCategorizer(t.selection.main.head))), e.test && (i = Le(e.test, t, i)), new me(t.doc, e.search, {
		ignoreCase: !e.caseSensitive,
		test: i
	}, n, r);
}
function Re(e, t) {
	return e.slice(u(e, t, !1), t);
}
function ze(e, t) {
	return e.slice(t, u(e, t));
}
function Be(e) {
	return (t, n, r) => !r[0].length || (e(Re(r.input, r.index)) != s.Word || e(ze(r.input, r.index)) != s.Word) && (e(ze(r.input, r.index + r[0].length)) != s.Word || e(Re(r.input, r.index + r[0].length)) != s.Word);
}
var Ve = class extends Ne {
	nextMatch(e, t, n) {
		let r = Y(this.spec, e, n, e.doc.length).next();
		return r.done && (r = Y(this.spec, e, 0, t).next()), r.done ? null : r.value;
	}
	prevMatchInRange(e, t, n) {
		for (let r = 1;; r++) {
			let i = Math.max(t, n - r * 1e4), a = Y(this.spec, e, i, n), o = null;
			for (; !a.next().done;) o = a.value;
			if (o && (i == t || o.from > i + 10)) return o;
			if (i == t) return null;
		}
	}
	prevMatch(e, t, n) {
		return this.prevMatchInRange(e, 0, t) || this.prevMatchInRange(e, n, e.doc.length);
	}
	getReplacement(e) {
		return this.spec.unquote(this.spec.replace).replace(/\$([$&]|\d+)/g, (t, n) => {
			if (n == "&") return e.match[0];
			if (n == "$") return "$";
			for (let t = n.length; t > 0; t--) {
				let r = +n.slice(0, t);
				if (r > 0 && r < e.match.length) return e.match[r] + n.slice(t);
			}
			return t;
		});
	}
	matchAll(e, t) {
		let n = Y(this.spec, e, 0, e.doc.length), r = [];
		for (; !n.next().done;) {
			if (r.length >= t) return null;
			r.push(n.value);
		}
		return r;
	}
	highlight(e, t, n, r) {
		let i = Y(this.spec, e, Math.max(0, t - 250), Math.min(n + 250, e.doc.length));
		for (; !i.next().done;) r(i.value.from, i.value.to);
	}
}, X = /*@__PURE__*/ m.define(), He = /*@__PURE__*/ m.define(), Z = /*@__PURE__*/ g.define({
	create(e) {
		return new Ue(et(e).create(), null);
	},
	update(e, t) {
		for (let n of t.effects) n.is(X) ? e = new Ue(n.value.create(), e.panel) : n.is(He) && (e = new Ue(e.query, n.value ? $e : null));
		return e;
	},
	provide: (e) => oe.from(e, (e) => e.panel)
}), Ue = class {
	constructor(e, t) {
		this.query = e, this.panel = t;
	}
}, We = /*@__PURE__*/ y.mark({ class: "cm-searchMatch" }), Ge = /*@__PURE__*/ y.mark({ class: "cm-searchMatch cm-searchMatch-selected" }), Ke = /*@__PURE__*/ re.fromClass(class {
	constructor(e) {
		this.view = e, this.decorations = this.highlight(e.state.field(Z));
	}
	update(e) {
		let t = e.state.field(Z);
		(t != e.startState.field(Z) || e.docChanged || e.selectionSet || e.viewportChanged) && (this.decorations = this.highlight(t));
	}
	highlight({ query: e, panel: t }) {
		if (!t || !e.spec.valid) return y.none;
		let { view: n } = this, r = new l();
		for (let t = 0, i = n.visibleRanges, a = i.length; t < a; t++) {
			let { from: o, to: s } = i[t];
			for (; t < a - 1 && s > i[t + 1].from - 500;) s = i[++t].to;
			e.highlight(n.state, o, s, (e, t) => {
				let i = n.state.selection.ranges.some((n) => n.from == e && n.to == t);
				r.add(e, t, i ? Ge : We);
			});
		}
		return r.finish();
	}
}, { decorations: (e) => e.decorations });
function Q(e) {
	return (t) => {
		let n = t.state.field(Z, !1);
		return n && n.query.spec.valid ? e(t, n) : rt(t);
	};
}
var qe = /*@__PURE__*/ Q((e, { query: t }) => {
	let { to: n } = e.state.selection.main, r = t.nextMatch(e.state, n, n);
	if (!r) return !1;
	let i = A.single(r.from, r.to), a = e.state.facet(q);
	return e.dispatch({
		selection: i,
		effects: [lt(e, r), a.scrollToMatch(i.main, e)],
		userEvent: "select.search"
	}), nt(e), !0;
}), Je = /*@__PURE__*/ Q((e, { query: t }) => {
	let { state: n } = e, { from: r } = n.selection.main, i = t.prevMatch(n, r, r);
	if (!i) return !1;
	let a = A.single(i.from, i.to), o = e.state.facet(q);
	return e.dispatch({
		selection: a,
		effects: [lt(e, i), o.scrollToMatch(a.main, e)],
		userEvent: "select.search"
	}), nt(e), !0;
}), Ye = /*@__PURE__*/ Q((e, { query: t }) => {
	let n = t.matchAll(e.state, 1e3);
	return !n || !n.length ? !1 : (e.dispatch({
		selection: A.create(n.map((e) => A.range(e.from, e.to))),
		userEvent: "select.search.matches"
	}), !0);
}), Xe = ({ state: e, dispatch: t }) => {
	let n = e.selection;
	if (n.ranges.length > 1 || n.main.empty) return !1;
	let { from: r, to: i } = n.main, a = [], o = 0;
	for (let t = new G(e.doc, e.sliceDoc(r, i)); !t.next().done;) {
		if (a.length > 1e3) return !1;
		t.value.from == r && (o = a.length), a.push(A.range(t.value.from, t.value.to));
	}
	return t(e.update({
		selection: A.create(a, o),
		userEvent: "select.search.matches"
	})), !0;
}, Ze = /*@__PURE__*/ Q((e, { query: t }) => {
	let { state: n } = e, { from: i, to: a } = n.selection.main;
	if (n.readOnly) return !1;
	let o = t.nextMatch(n, i, i);
	if (!o) return !1;
	let s = o, c = [], l, u, d = [];
	s.precise ? s.from == i && s.to == a && (u = n.toText(t.getReplacement(s)), c.push({
		from: s.from,
		to: s.to,
		insert: u
	}), s = t.nextMatch(n, s.from, s.to), d.push(r.announce.of(n.phrase("replaced match on line $", n.doc.lineAt(i).number) + "."))) : s = t.nextMatch(n, s.from, s.to);
	let f = e.state.changes(c);
	return s && (l = A.single(s.from, s.to).map(f), d.push(lt(e, s)), d.push(n.facet(q).scrollToMatch(l.main, e))), e.dispatch({
		changes: f,
		selection: l,
		effects: d,
		userEvent: "input.replace"
	}), !0;
}), Qe = /*@__PURE__*/ Q((e, { query: t }) => {
	if (e.state.readOnly) return !1;
	let n = [];
	for (let r of t.matchAll(e.state, 1e9)) {
		let { from: e, to: i, precise: a } = r;
		a && n.push({
			from: e,
			to: i,
			insert: t.getReplacement(r)
		});
	}
	if (!n.length) return !1;
	let i = e.state.phrase("replaced $ matches", n.length) + ".";
	return e.dispatch({
		changes: n,
		effects: r.announce.of(i),
		userEvent: "input.replace.all"
	}), !0;
});
function $e(e) {
	return e.state.facet(q).createPanel(e);
}
function et(e, t) {
	let n = e.selection.main, r = n.empty || n.to > n.from + 100 ? "" : e.sliceDoc(n.from, n.to);
	if (t && !r) return t;
	let i = e.facet(q);
	return new Me({
		search: t?.literal ?? i.literal ? r : r.replace(/\n/g, "\\n"),
		caseSensitive: t?.caseSensitive ?? i.caseSensitive,
		literal: t?.literal ?? i.literal,
		regexp: t?.regexp ?? i.regexp,
		wholeWord: t?.wholeWord ?? i.wholeWord
	});
}
function tt(e) {
	let t = N(e, $e);
	return t && t.dom.querySelector("[main-field]");
}
function nt(e) {
	let t = tt(e);
	t && t == e.root.activeElement && t.select();
}
var rt = (e) => {
	let t = e.state.field(Z, !1);
	if (t && t.panel) {
		let n = tt(e);
		if (n && n != e.root.activeElement) {
			let r = et(e.state, t.query.spec);
			r.valid && e.dispatch({ effects: X.of(r) }), n.focus(), n.select();
		}
	} else e.dispatch({ effects: [He.of(!0), t ? X.of(et(e.state, t.query.spec)) : m.appendConfig.of(dt)] });
	return !0;
}, it = (e) => {
	let t = e.state.field(Z, !1);
	if (!t || !t.panel) return !1;
	let n = N(e, $e);
	return n && n.dom.contains(e.root.activeElement) && e.focus(), e.dispatch({ effects: He.of(!1) }), !0;
}, at = [
	{
		key: "Mod-f",
		run: rt,
		scope: "editor search-panel"
	},
	{
		key: "F3",
		run: qe,
		shift: Je,
		scope: "editor search-panel",
		preventDefault: !0
	},
	{
		key: "Mod-g",
		run: qe,
		shift: Je,
		scope: "editor search-panel",
		preventDefault: !0
	},
	{
		key: "Escape",
		run: it,
		scope: "editor search-panel"
	},
	{
		key: "Mod-Shift-l",
		run: Xe
	},
	{
		key: "Mod-Alt-g",
		run: ye
	},
	{
		key: "Mod-d",
		run: je,
		preventDefault: !0
	}
], ot = class {
	constructor(e) {
		this.view = e;
		let t = this.query = e.state.field(Z).query.spec;
		this.commit = this.commit.bind(this), this.searchField = o("input", {
			value: t.search,
			placeholder: $(e, "Find"),
			"aria-label": $(e, "Find"),
			class: "cm-textfield",
			name: "search",
			form: "",
			"main-field": "true",
			onchange: this.commit,
			onkeyup: this.commit
		}), this.replaceField = o("input", {
			value: t.replace,
			placeholder: $(e, "Replace"),
			"aria-label": $(e, "Replace"),
			class: "cm-textfield",
			name: "replace",
			form: "",
			onchange: this.commit,
			onkeyup: this.commit
		}), this.caseField = o("input", {
			type: "checkbox",
			name: "case",
			form: "",
			checked: t.caseSensitive,
			onchange: this.commit
		}), this.reField = o("input", {
			type: "checkbox",
			name: "re",
			form: "",
			checked: t.regexp,
			onchange: this.commit
		}), this.wordField = o("input", {
			type: "checkbox",
			name: "word",
			form: "",
			checked: t.wholeWord,
			onchange: this.commit
		});
		function n(e, t, n) {
			return o("button", {
				class: "cm-button",
				name: e,
				onclick: t,
				type: "button"
			}, n);
		}
		this.dom = o("div", {
			onkeydown: (e) => this.keydown(e),
			class: "cm-search"
		}, [
			this.searchField,
			n("next", () => qe(e), [$(e, "next")]),
			n("prev", () => Je(e), [$(e, "previous")]),
			n("select", () => Ye(e), [$(e, "all")]),
			o("label", null, [this.caseField, $(e, "match case")]),
			o("label", null, [this.reField, $(e, "regexp")]),
			o("label", null, [this.wordField, $(e, "by word")]),
			...e.state.readOnly ? [] : [
				o("br"),
				this.replaceField,
				n("replace", () => Ze(e), [$(e, "replace")]),
				n("replaceAll", () => Qe(e), [$(e, "replace all")])
			],
			o("button", {
				name: "close",
				onclick: () => it(e),
				"aria-label": $(e, "close"),
				type: "button"
			}, ["×"])
		]);
	}
	commit() {
		let e = new Me({
			search: this.searchField.value,
			caseSensitive: this.caseField.checked,
			regexp: this.reField.checked,
			wholeWord: this.wordField.checked,
			replace: this.replaceField.value
		});
		e.eq(this.query) || (this.query = e, this.view.dispatch({ effects: X.of(e) }));
	}
	keydown(e) {
		I(this.view, e, "search-panel") ? e.preventDefault() : e.keyCode == 13 && e.target == this.searchField ? (e.preventDefault(), (e.shiftKey ? Je : qe)(this.view)) : e.keyCode == 13 && e.target == this.replaceField && (e.preventDefault(), Ze(this.view));
	}
	update(e) {
		for (let t of e.transactions) for (let e of t.effects) e.is(X) && !e.value.eq(this.query) && this.setQuery(e.value);
	}
	setQuery(e) {
		this.query = e, this.searchField.value = e.search, this.replaceField.value = e.replace, this.caseField.checked = e.caseSensitive, this.reField.checked = e.regexp, this.wordField.checked = e.wholeWord;
	}
	mount() {
		this.searchField.select();
	}
	get pos() {
		return 80;
	}
	get top() {
		return this.view.state.facet(q).top;
	}
};
function $(e, t) {
	return e.state.phrase(t);
}
var st = 30, ct = /[\s\.,:;?!]/;
function lt(e, { from: t, to: n }) {
	let i = e.state.doc.lineAt(t), a = e.state.doc.lineAt(n).to, o = Math.max(i.from, t - st), s = Math.min(a, n + st), c = e.state.sliceDoc(o, s);
	if (o != i.from) {
		for (let e = 0; e < st; e++) if (!ct.test(c[e + 1]) && ct.test(c[e])) {
			c = c.slice(e);
			break;
		}
	}
	if (s != a) {
		for (let e = c.length - 1; e > c.length - st; e--) if (!ct.test(c[e - 1]) && ct.test(c[e])) {
			c = c.slice(0, e);
			break;
		}
	}
	return r.announce.of(`${e.state.phrase("current match")}. ${c} ${e.state.phrase("on line")} ${i.number}.`);
}
var ut = /*@__PURE__*/ r.baseTheme({
	".cm-panel.cm-search": {
		padding: "2px 6px 4px",
		position: "relative",
		"& [name=close]": {
			position: "absolute",
			top: "0",
			right: "4px",
			backgroundColor: "inherit",
			border: "none",
			font: "inherit",
			padding: 0,
			margin: 0
		},
		"& input, & button, & label": { margin: ".2em .6em .2em 0" },
		"& input[type=checkbox]": { marginRight: ".2em" },
		"& label": {
			fontSize: "80%",
			whiteSpace: "pre"
		}
	},
	"&light .cm-searchMatch": { backgroundColor: "#ffff0054" },
	"&dark .cm-searchMatch": { backgroundColor: "#00ffff8a" },
	"&light .cm-searchMatch-selected": { backgroundColor: "#ff6a0054" },
	"&dark .cm-searchMatch-selected": { backgroundColor: "#ff00ff8a" }
}), dt = [
	Z,
	/*@__PURE__*/ h.low(Ke),
	ut
], ft = function(e) {
	e === void 0 && (e = {});
	var t = e.crosshairCursor, n = t !== void 0 && t, r = [];
	e.closeBracketsKeymap !== !1 && (r = r.concat(H)), e.defaultKeymap !== !1 && (r = r.concat(L)), e.searchKeymap !== !1 && (r = r.concat(at)), e.historyKeymap !== !1 && (r = r.concat(R)), e.foldKeymap !== !1 && (r = r.concat(a)), e.completionKeymap !== !1 && (r = r.concat(se)), e.lintKeymap !== !1 && (r = r.concat(B));
	var o = [];
	return e.lineNumbers !== !1 && o.push(T()), e.highlightActiveLineGutter !== !1 && o.push(S()), e.highlightSpecialChars !== !1 && o.push(C()), e.history !== !1 && o.push(V()), e.foldGutter !== !1 && o.push(ae()), e.drawSelection !== !1 && o.push(b()), e.dropCursor !== !1 && o.push(M()), e.allowMultipleSelections !== !1 && o.push(i.allowMultipleSelections.of(!0)), e.indentOnInput !== !1 && o.push(k()), e.syntaxHighlighting !== !1 && o.push(c(w, { fallback: !0 })), e.bracketMatching !== !1 && o.push(ne()), e.closeBrackets !== !1 && o.push(ce()), e.autocompletion !== !1 && o.push(le()), e.rectangularSelection !== !1 && o.push(ie()), n !== !1 && o.push(E()), e.highlightActiveLine !== !1 && o.push(P()), e.highlightSelectionMatches !== !1 && o.push(Se()), e.tabSize && typeof e.tabSize == "number" && o.push(D.of(" ".repeat(e.tabSize))), o.concat([j.of(r.flat())]).filter(Boolean);
}, pt = function(e) {
	e === void 0 && (e = {});
	var t = [];
	e.defaultKeymap !== !1 && (t = t.concat(L)), e.historyKeymap !== !1 && (t = t.concat(R));
	var n = [];
	return e.highlightSpecialChars !== !1 && n.push(C()), e.history !== !1 && n.push(V()), e.drawSelection !== !1 && n.push(b()), e.syntaxHighlighting !== !1 && n.push(c(w, { fallback: !0 })), n.concat([j.of(t.flat())]).filter(Boolean);
}, mt = "#e5c07b", ht = "#e06c75", gt = "#56b6c2", _t = "#ffffff", vt = "#abb2bf", yt = "#7d8799", bt = "#61afef", xt = "#98c379", St = "#d19a66", Ct = "#c678dd", wt = "#21252b", Tt = "#2c313a", Et = "#282c34", Dt = "#353a42", Ot = "#3E4451", kt = "#528bff", At = /*@__PURE__*/ r.theme({
	"&": {
		color: vt,
		backgroundColor: Et
	},
	".cm-content": { caretColor: kt },
	".cm-cursor, .cm-dropCursor": { borderLeftColor: kt },
	"&.cm-focused > .cm-scroller > .cm-selectionLayer .cm-selectionBackground, .cm-selectionBackground, .cm-content ::selection": { backgroundColor: Ot },
	".cm-panels": {
		backgroundColor: wt,
		color: vt
	},
	".cm-panels.cm-panels-top": { borderBottom: "2px solid black" },
	".cm-panels.cm-panels-bottom": { borderTop: "2px solid black" },
	".cm-searchMatch": {
		backgroundColor: "#72a1ff59",
		outline: "1px solid #457dff"
	},
	".cm-searchMatch.cm-searchMatch-selected": { backgroundColor: "#6199ff2f" },
	".cm-activeLine": { backgroundColor: "#6699ff0b" },
	".cm-selectionMatch": { backgroundColor: "#aafe661a" },
	"&.cm-focused .cm-matchingBracket, &.cm-focused .cm-nonmatchingBracket": { backgroundColor: "#bad0f847" },
	".cm-gutters": {
		backgroundColor: Et,
		color: yt,
		border: "none"
	},
	".cm-activeLineGutter": { backgroundColor: Tt },
	".cm-foldPlaceholder": {
		backgroundColor: "transparent",
		border: "none",
		color: "#ddd"
	},
	".cm-tooltip": {
		border: "none",
		backgroundColor: Dt
	},
	".cm-tooltip .cm-tooltip-arrow:before": {
		borderTopColor: "transparent",
		borderBottomColor: "transparent"
	},
	".cm-tooltip .cm-tooltip-arrow:after": {
		borderTopColor: Dt,
		borderBottomColor: Dt
	},
	".cm-tooltip-autocomplete": { "& > ul > li[aria-selected]": {
		backgroundColor: Tt,
		color: vt
	} }
}, { dark: !0 }), jt = /*@__PURE__*/ te.define([
	{
		tag: d.keyword,
		color: Ct
	},
	{
		tag: [
			d.name,
			d.deleted,
			d.character,
			d.propertyName,
			d.macroName
		],
		color: ht
	},
	{
		tag: [/*@__PURE__*/ d.function(d.variableName), d.labelName],
		color: bt
	},
	{
		tag: [
			d.color,
			/*@__PURE__*/ d.constant(d.name),
			/*@__PURE__*/ d.standard(d.name)
		],
		color: St
	},
	{
		tag: [/*@__PURE__*/ d.definition(d.name), d.separator],
		color: vt
	},
	{
		tag: [
			d.typeName,
			d.className,
			d.number,
			d.changed,
			d.annotation,
			d.modifier,
			d.self,
			d.namespace
		],
		color: mt
	},
	{
		tag: [
			d.operator,
			d.operatorKeyword,
			d.url,
			d.escape,
			d.regexp,
			d.link,
			/*@__PURE__*/ d.special(d.string)
		],
		color: gt
	},
	{
		tag: [d.meta, d.comment],
		color: yt
	},
	{
		tag: d.strong,
		fontWeight: "bold"
	},
	{
		tag: d.emphasis,
		fontStyle: "italic"
	},
	{
		tag: d.strikethrough,
		textDecoration: "line-through"
	},
	{
		tag: d.link,
		color: yt,
		textDecoration: "underline"
	},
	{
		tag: d.heading,
		fontWeight: "bold",
		color: ht
	},
	{
		tag: [
			d.atom,
			d.bool,
			/*@__PURE__*/ d.special(d.variableName)
		],
		color: St
	},
	{
		tag: [
			d.processingInstruction,
			d.string,
			d.inserted
		],
		color: xt
	},
	{
		tag: d.invalid,
		color: _t
	}
]), Mt = [At, /*@__PURE__*/ c(jt)], Nt = r.theme({ "&": { backgroundColor: "#fff" } }, { dark: !1 }), Pt = function(e) {
	e === void 0 && (e = {});
	var t = e, n = t.indentWithTab, a = n === void 0 || n, o = t.editable, s = o === void 0 || o, c = t.readOnly, l = c !== void 0 && c, u = t.theme, d = u === void 0 ? "light" : u, f = t.placeholder, p = f === void 0 ? "" : f, m = t.basicSetup, h = m === void 0 || m, g = [];
	switch (a && g.unshift(j.of([z])), h && (typeof h == "boolean" ? g.unshift(ft()) : g.unshift(ft(h))), p && g.unshift(ee(p)), d) {
		case "light":
			g.push(Nt);
			break;
		case "dark":
			g.push(Mt);
			break;
		case "none": break;
		default: g.push(d);
	}
	return s === !1 && g.push(r.editable.of(!1)), l && g.push(i.readOnly.of(!0)), [...g];
}, Ft = (e) => ({
	line: e.state.doc.lineAt(e.state.selection.main.from),
	lineCount: e.state.doc.lines,
	lineBreak: e.state.lineBreak,
	length: e.state.doc.length,
	readOnly: e.state.readOnly,
	tabSize: e.state.tabSize,
	selection: e.state.selection,
	selectionAsSingle: e.state.selection.asSingle().main,
	ranges: e.state.selection.ranges,
	selectionCode: e.state.sliceDoc(e.state.selection.main.from, e.state.selection.main.to),
	selections: e.state.selection.ranges.map((t) => e.state.sliceDoc(t.from, t.to)),
	selectedText: e.state.selection.ranges.some((e) => !e.empty)
}), It = class {
	constructor(e, t) {
		this.timeLeftMS = void 0, this.timeoutMS = void 0, this.isCancelled = !1, this.isTimeExhausted = !1, this.callbacks = [], this.timeLeftMS = t, this.timeoutMS = t, this.callbacks.push(e);
	}
	tick() {
		if (!this.isCancelled && !this.isTimeExhausted && (this.timeLeftMS--, this.timeLeftMS <= 0)) {
			this.isTimeExhausted = !0;
			var e = this.callbacks.slice();
			this.callbacks.length = 0, e.forEach((e) => {
				try {
					e();
				} catch (e) {
					console.error("TimeoutLatch callback error:", e);
				}
			});
		}
	}
	cancel() {
		this.isCancelled = !0, this.callbacks.length = 0;
	}
	reset() {
		this.timeLeftMS = this.timeoutMS, this.isCancelled = !1, this.isTimeExhausted = !1;
	}
	get isDone() {
		return this.isCancelled || this.isTimeExhausted;
	}
}, Lt = class {
	constructor() {
		this.interval = null, this.latches = /* @__PURE__ */ new Set();
	}
	add(e) {
		this.latches.add(e), this.start();
	}
	remove(e) {
		this.latches.delete(e), this.latches.size === 0 && this.stop();
	}
	start() {
		this.interval === null && (this.interval = setInterval(() => {
			this.latches.forEach((e) => {
				e.tick(), e.isDone && this.remove(e);
			});
		}, 1));
	}
	stop() {
		this.interval !== null && (clearInterval(this.interval), this.interval = null);
	}
}, Rt = null, zt = () => typeof window > "u" ? new Lt() : (Rt ||= new Lt(), Rt), Bt = r.theme({ "& .cm-scroller": { height: "100% !important" } }), Vt = null, Ht = null;
function Ut(e, t, n, i, a, o) {
	if (!e && !t && !n && !i && !a && !o) return null;
	var s = JSON.stringify({
		height: e,
		minHeight: t,
		maxHeight: n,
		width: i,
		minWidth: a,
		maxWidth: o
	});
	return s === Vt ? Ht : (Vt = s, Ht = r.theme({ "&": {
		height: e,
		minHeight: t,
		maxHeight: n,
		width: i,
		minWidth: a,
		maxWidth: o
	} }), Ht);
}
//#endregion
//#region ../node_modules/.pnpm/@uiw+react-codemirror@4.25.11_@babel+runtime@7.27.6_@codemirror+autocomplete@6.20.3_@co_623c1289eb80a5520a7e784eefdad0eb/node_modules/@uiw/react-codemirror/esm/useCodeMirror.js
var Wt = F.define(), Gt = 200, Kt = [];
function qt(e) {
	var t = e.value, n = e.selection, a = e.onChange, o = e.onStatistics, s = e.onCreateEditor, c = e.onUpdate, l = e.extensions, u = l === void 0 ? Kt : l, d = e.autoFocus, f = e.theme, p = f === void 0 ? "light" : f, h = e.height, g = h === void 0 ? null : h, _ = e.minHeight, v = _ === void 0 ? null : _, y = e.maxHeight, ee = y === void 0 ? null : y, te = e.width, b = te === void 0 ? null : te, x = e.minWidth, S = x === void 0 ? null : x, C = e.maxWidth, w = C === void 0 ? null : C, T = e.placeholder, E = T === void 0 ? "" : T, D = e.editable, O = D === void 0 || D, k = e.readOnly, A = k !== void 0 && k, j = e.indentWithTab, M = j === void 0 || j, ne = e.basicSetup, N = ne === void 0 || ne, re = e.root, P = e.initialState, ie = (0, W.useState)(), F = ie[0], ae = ie[1], oe = (0, W.useState)(), I = oe[0], L = oe[1], R = (0, W.useState)(), z = R[0], B = R[1], V = (0, W.useState)(() => ({ current: null }))[0], H = (0, W.useState)(() => ({ current: null }))[0], se = Ut(g, v, ee, b, S, w), ce = r.updateListener.of((e) => {
		e.docChanged && typeof a == "function" && !e.transactions.some((e) => e.annotation(Wt)) && (V.current ? V.current.reset() : (V.current = new It(() => {
			if (H.current) {
				var e = H.current;
				H.current = null, e();
			}
			V.current = null;
		}, Gt), zt().add(V.current)), a(e.state.doc.toString(), e)), o && o(Ft(e));
	}), le = Pt({
		theme: p,
		editable: O,
		readOnly: A,
		placeholder: E,
		indentWithTab: M,
		basicSetup: N
	}), U = [
		ce,
		...se ? [se] : [],
		Bt,
		...le
	];
	return c && typeof c == "function" && U.push(r.updateListener.of(c)), U = U.concat(u), (0, W.useLayoutEffect)(() => {
		if (F && !z) {
			var e = {
				doc: t,
				selection: n,
				extensions: U
			}, a = P ? i.fromJSON(P.json, e, P.fields) : i.create(e);
			if (B(a), !I) {
				var o = new r({
					state: a,
					parent: F,
					root: re
				});
				L(o), s && s(o, a);
			}
		}
		return () => {
			I && (B(void 0), L(void 0));
		};
	}, [F, z]), (0, W.useEffect)(() => {
		e.container && ae(e.container);
	}, [e.container]), (0, W.useEffect)(() => () => {
		I && (I.destroy(), L(void 0)), V.current &&= (V.current.cancel(), null);
	}, [I]), (0, W.useEffect)(() => {
		d && I && I.focus();
	}, [d, I]), (0, W.useEffect)(() => {
		I && I.dispatch({ effects: m.reconfigure.of(U) });
	}, [
		p,
		u,
		g,
		v,
		ee,
		b,
		S,
		w,
		E,
		O,
		A,
		M,
		N,
		a,
		c
	]), (0, W.useEffect)(() => {
		if (t !== void 0) {
			var e = I ? I.state.doc.toString() : "";
			if (I && t !== e) {
				var n = V.current && !V.current.isDone, r = () => {
					I && t !== I.state.doc.toString() && I.dispatch({
						changes: {
							from: 0,
							to: I.state.doc.toString().length,
							insert: t || ""
						},
						annotations: [Wt.of(!0)]
					});
				};
				n ? H.current = r : r();
			}
		}
	}, [t, I]), {
		state: z,
		setState: B,
		view: I,
		setView: L,
		container: F,
		setContainer: ae
	};
}
//#endregion
//#region ../node_modules/.pnpm/@uiw+react-codemirror@4.25.11_@babel+runtime@7.27.6_@codemirror+autocomplete@6.20.3_@co_623c1289eb80a5520a7e784eefdad0eb/node_modules/@uiw/react-codemirror/esm/index.js
var Jt = n(), Yt = [
	"className",
	"value",
	"selection",
	"extensions",
	"onChange",
	"onStatistics",
	"onCreateEditor",
	"onUpdate",
	"autoFocus",
	"theme",
	"height",
	"minHeight",
	"maxHeight",
	"width",
	"minWidth",
	"maxWidth",
	"basicSetup",
	"placeholder",
	"indentWithTab",
	"editable",
	"readOnly",
	"root",
	"initialState"
], Xt = /*#__PURE__*/ (0, W.forwardRef)((e, t) => {
	var n = e.className, r = e.value, i = r === void 0 ? "" : r, a = e.selection, o = e.extensions, s = o === void 0 ? [] : o, c = e.onChange, l = e.onStatistics, u = e.onCreateEditor, d = e.onUpdate, f = e.autoFocus, p = e.theme, m = p === void 0 ? "light" : p, h = e.height, g = e.minHeight, _ = e.maxHeight, v = e.width, y = e.minWidth, ee = e.maxWidth, te = e.basicSetup, b = e.placeholder, x = e.indentWithTab, S = e.editable, C = e.readOnly, w = e.root, T = e.initialState, E = ue(e, Yt), D = (0, W.useRef)(null), O = qt({
		root: w,
		value: i,
		autoFocus: f,
		theme: m,
		height: h,
		minHeight: g,
		maxHeight: _,
		width: v,
		minWidth: y,
		maxWidth: ee,
		basicSetup: te,
		placeholder: b,
		indentWithTab: x,
		editable: S,
		readOnly: C,
		selection: a,
		onChange: c,
		onStatistics: l,
		onCreateEditor: u,
		onUpdate: d,
		extensions: s,
		initialState: T
	}), k = O.state, A = O.view, j = O.container, M = O.setContainer;
	(0, W.useImperativeHandle)(t, () => ({
		editor: D.current,
		state: k,
		view: A
	}), [
		D,
		j,
		k,
		A
	]);
	var ne = (0, W.useCallback)((e) => {
		D.current = e, M(e);
	}, [M]);
	if (typeof i != "string") throw Error("value must be typeof string but got " + typeof i);
	var N = typeof m == "string" ? "cm-theme-" + m : "cm-theme";
	return /*#__PURE__*/ (0, Jt.jsx)("div", U({
		ref: ne,
		className: "" + N + (n ? " " + n : "")
	}, E));
});
Xt.displayName = "CodeMirror";
//#endregion
export { pt as n, Xt as t };
