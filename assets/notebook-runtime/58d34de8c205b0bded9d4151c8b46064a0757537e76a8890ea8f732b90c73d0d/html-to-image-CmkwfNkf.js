import { a as e, t } from "./rolldown-runtime-Cb76FRpK.js";
import { g as n, h as r, p as i, r as a, t as o, u as s } from "./button-DdXAm8iz.js";
import { t as c } from "./react-ofJbxM4x.js";
import { t as l } from "./compiler-runtime-Cj8ZWiNS.js";
import { n as u, t as d } from "./copy-icon-CLdENY__.js";
import { a as f, c as p, l as m, s as h, t as g } from "./chunk-YOKDWASO-DrWbKnxA.js";
import { c as _, d as v, g as y, l as b, s as x, t as ee, u as te } from "./tooltip-qB8NlSqV.js";
import { A as ne, E as re, G as ie, Nt as ae, O as oe, R as se, St as ce, Z as le, Zt as ue, _t as de, en as fe, et as pe, gt as me, h as he, ht as ge, lt as _e, s as ve, t as ye, vt as be, xt as xe, yt as Se, z as Ce } from "./cells-Cv93oav_.js";
import { M as we, O as Te, k as Ee } from "./select-C6plhmZr.js";
import { J as De, ht as Oe } from "./dropdown-menu-CZy06LAq.js";
import { g as ke, x as Ae } from "./toDate-C67bxMWn.js";
import { t as je } from "./jsx-runtime-DgDPJV9S.js";
import { Ct as S, K as Me, Q as Ne, St as Pe, Tt as C, X as Fe, Y as Ie, bt as Le, ft as Re, gt as ze, lt as Be, mt as Ve, pt as He, ut as Ue, wt as We, xt as w, yt as Ge } from "./use-restore-focus-D5D9xEjZ.js";
import { A as Ke, C as T, E as qe, _ as E, c as D, n as Je } from "./useTheme-DzXmYZ5V.js";
import { $ as Ye } from "./dist-Kxgjxakw.js";
import { t as Xe } from "./useAsyncData-BD6AStMt.js";
//#region ../node_modules/.pnpm/domelementtype@2.3.0/node_modules/domelementtype/lib/index.js
var Ze = /* @__PURE__ */ t(((e) => {
	Object.defineProperty(e, "__esModule", { value: !0 }), e.Doctype = e.CDATA = e.Tag = e.Style = e.Script = e.Comment = e.Directive = e.Text = e.Root = e.isTag = e.ElementType = void 0;
	var t;
	(function(e) {
		e.Root = "root", e.Text = "text", e.Directive = "directive", e.Comment = "comment", e.Script = "script", e.Style = "style", e.Tag = "tag", e.CDATA = "cdata", e.Doctype = "doctype";
	})(t = e.ElementType ||= {});
	function n(e) {
		return e.type === t.Tag || e.type === t.Script || e.type === t.Style;
	}
	e.isTag = n, e.Root = t.Root, e.Text = t.Text, e.Directive = t.Directive, e.Comment = t.Comment, e.Script = t.Script, e.Style = t.Style, e.Tag = t.Tag, e.CDATA = t.CDATA, e.Doctype = t.Doctype;
})), Qe = /* @__PURE__ */ t(((e) => {
	var t = e && e.__extends || (function() {
		var e = function(t, n) {
			return e = Object.setPrototypeOf || { __proto__: [] } instanceof Array && function(e, t) {
				e.__proto__ = t;
			} || function(e, t) {
				for (var n in t) Object.prototype.hasOwnProperty.call(t, n) && (e[n] = t[n]);
			}, e(t, n);
		};
		return function(t, n) {
			if (typeof n != "function" && n !== null) throw TypeError("Class extends value " + String(n) + " is not a constructor or null");
			e(t, n);
			function r() {
				this.constructor = t;
			}
			t.prototype = n === null ? Object.create(n) : (r.prototype = n.prototype, new r());
		};
	})(), n = e && e.__assign || function() {
		return n = Object.assign || function(e) {
			for (var t, n = 1, r = arguments.length; n < r; n++) for (var i in t = arguments[n], t) Object.prototype.hasOwnProperty.call(t, i) && (e[i] = t[i]);
			return e;
		}, n.apply(this, arguments);
	};
	Object.defineProperty(e, "__esModule", { value: !0 }), e.cloneNode = e.hasChildren = e.isDocument = e.isDirective = e.isComment = e.isText = e.isCDATA = e.isTag = e.Element = e.Document = e.CDATA = e.NodeWithChildren = e.ProcessingInstruction = e.Comment = e.Text = e.DataNode = e.Node = void 0;
	var r = Ze(), i = function() {
		function e() {
			this.parent = null, this.prev = null, this.next = null, this.startIndex = null, this.endIndex = null;
		}
		return Object.defineProperty(e.prototype, "parentNode", {
			get: function() {
				return this.parent;
			},
			set: function(e) {
				this.parent = e;
			},
			enumerable: !1,
			configurable: !0
		}), Object.defineProperty(e.prototype, "previousSibling", {
			get: function() {
				return this.prev;
			},
			set: function(e) {
				this.prev = e;
			},
			enumerable: !1,
			configurable: !0
		}), Object.defineProperty(e.prototype, "nextSibling", {
			get: function() {
				return this.next;
			},
			set: function(e) {
				this.next = e;
			},
			enumerable: !1,
			configurable: !0
		}), e.prototype.cloneNode = function(e) {
			return e === void 0 && (e = !1), b(this, e);
		}, e;
	}();
	e.Node = i;
	var a = function(e) {
		t(n, e);
		function n(t) {
			var n = e.call(this) || this;
			return n.data = t, n;
		}
		return Object.defineProperty(n.prototype, "nodeValue", {
			get: function() {
				return this.data;
			},
			set: function(e) {
				this.data = e;
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(i);
	e.DataNode = a;
	var o = function(e) {
		t(n, e);
		function n() {
			var t = e !== null && e.apply(this, arguments) || this;
			return t.type = r.ElementType.Text, t;
		}
		return Object.defineProperty(n.prototype, "nodeType", {
			get: function() {
				return 3;
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(a);
	e.Text = o;
	var s = function(e) {
		t(n, e);
		function n() {
			var t = e !== null && e.apply(this, arguments) || this;
			return t.type = r.ElementType.Comment, t;
		}
		return Object.defineProperty(n.prototype, "nodeType", {
			get: function() {
				return 8;
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(a);
	e.Comment = s;
	var c = function(e) {
		t(n, e);
		function n(t, n) {
			var i = e.call(this, n) || this;
			return i.name = t, i.type = r.ElementType.Directive, i;
		}
		return Object.defineProperty(n.prototype, "nodeType", {
			get: function() {
				return 1;
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(a);
	e.ProcessingInstruction = c;
	var l = function(e) {
		t(n, e);
		function n(t) {
			var n = e.call(this) || this;
			return n.children = t, n;
		}
		return Object.defineProperty(n.prototype, "firstChild", {
			get: function() {
				return this.children[0] ?? null;
			},
			enumerable: !1,
			configurable: !0
		}), Object.defineProperty(n.prototype, "lastChild", {
			get: function() {
				return this.children.length > 0 ? this.children[this.children.length - 1] : null;
			},
			enumerable: !1,
			configurable: !0
		}), Object.defineProperty(n.prototype, "childNodes", {
			get: function() {
				return this.children;
			},
			set: function(e) {
				this.children = e;
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(i);
	e.NodeWithChildren = l;
	var u = function(e) {
		t(n, e);
		function n() {
			var t = e !== null && e.apply(this, arguments) || this;
			return t.type = r.ElementType.CDATA, t;
		}
		return Object.defineProperty(n.prototype, "nodeType", {
			get: function() {
				return 4;
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(l);
	e.CDATA = u;
	var d = function(e) {
		t(n, e);
		function n() {
			var t = e !== null && e.apply(this, arguments) || this;
			return t.type = r.ElementType.Root, t;
		}
		return Object.defineProperty(n.prototype, "nodeType", {
			get: function() {
				return 9;
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(l);
	e.Document = d;
	var f = function(e) {
		t(n, e);
		function n(t, n, i, a) {
			i === void 0 && (i = []), a === void 0 && (a = t === "script" ? r.ElementType.Script : t === "style" ? r.ElementType.Style : r.ElementType.Tag);
			var o = e.call(this, i) || this;
			return o.name = t, o.attribs = n, o.type = a, o;
		}
		return Object.defineProperty(n.prototype, "nodeType", {
			get: function() {
				return 1;
			},
			enumerable: !1,
			configurable: !0
		}), Object.defineProperty(n.prototype, "tagName", {
			get: function() {
				return this.name;
			},
			set: function(e) {
				this.name = e;
			},
			enumerable: !1,
			configurable: !0
		}), Object.defineProperty(n.prototype, "attributes", {
			get: function() {
				var e = this;
				return Object.keys(this.attribs).map(function(t) {
					return {
						name: t,
						value: e.attribs[t],
						namespace: e["x-attribsNamespace"]?.[t],
						prefix: e["x-attribsPrefix"]?.[t]
					};
				});
			},
			enumerable: !1,
			configurable: !0
		}), n;
	}(l);
	e.Element = f;
	function p(e) {
		return (0, r.isTag)(e);
	}
	e.isTag = p;
	function m(e) {
		return e.type === r.ElementType.CDATA;
	}
	e.isCDATA = m;
	function h(e) {
		return e.type === r.ElementType.Text;
	}
	e.isText = h;
	function g(e) {
		return e.type === r.ElementType.Comment;
	}
	e.isComment = g;
	function _(e) {
		return e.type === r.ElementType.Directive;
	}
	e.isDirective = _;
	function v(e) {
		return e.type === r.ElementType.Root;
	}
	e.isDocument = v;
	function y(e) {
		return Object.prototype.hasOwnProperty.call(e, "children");
	}
	e.hasChildren = y;
	function b(e, t) {
		t === void 0 && (t = !1);
		var r;
		if (h(e)) r = new o(e.data);
		else if (g(e)) r = new s(e.data);
		else if (p(e)) {
			var i = t ? x(e.children) : [], a = new f(e.name, n({}, e.attribs), i);
			i.forEach(function(e) {
				return e.parent = a;
			}), e.namespace != null && (a.namespace = e.namespace), e["x-attribsNamespace"] && (a["x-attribsNamespace"] = n({}, e["x-attribsNamespace"])), e["x-attribsPrefix"] && (a["x-attribsPrefix"] = n({}, e["x-attribsPrefix"])), r = a;
		} else if (m(e)) {
			var i = t ? x(e.children) : [], l = new u(i);
			i.forEach(function(e) {
				return e.parent = l;
			}), r = l;
		} else if (v(e)) {
			var i = t ? x(e.children) : [], y = new d(i);
			i.forEach(function(e) {
				return e.parent = y;
			}), e["x-mode"] && (y["x-mode"] = e["x-mode"]), r = y;
		} else if (_(e)) {
			var b = new c(e.name, e.data);
			e["x-name"] != null && (b["x-name"] = e["x-name"], b["x-publicId"] = e["x-publicId"], b["x-systemId"] = e["x-systemId"]), r = b;
		} else throw Error(`Not implemented yet: ${e.type}`);
		return r.startIndex = e.startIndex, r.endIndex = e.endIndex, e.sourceCodeLocation != null && (r.sourceCodeLocation = e.sourceCodeLocation), r;
	}
	e.cloneNode = b;
	function x(e) {
		for (var t = e.map(function(e) {
			return b(e, !0);
		}), n = 1; n < t.length; n++) t[n].prev = t[n - 1], t[n - 1].next = t[n];
		return t;
	}
})), $e = /* @__PURE__ */ t(((e) => {
	var t = e && e.__createBinding || (Object.create ? (function(e, t, n, r) {
		r === void 0 && (r = n);
		var i = Object.getOwnPropertyDescriptor(t, n);
		(!i || ("get" in i ? !t.__esModule : i.writable || i.configurable)) && (i = {
			enumerable: !0,
			get: function() {
				return t[n];
			}
		}), Object.defineProperty(e, r, i);
	}) : (function(e, t, n, r) {
		r === void 0 && (r = n), e[r] = t[n];
	})), n = e && e.__exportStar || function(e, n) {
		for (var r in e) r !== "default" && !Object.prototype.hasOwnProperty.call(n, r) && t(n, e, r);
	};
	Object.defineProperty(e, "__esModule", { value: !0 }), e.DomHandler = void 0;
	var r = Ze(), i = Qe();
	n(Qe(), e);
	var a = {
		withStartIndices: !1,
		withEndIndices: !1,
		xmlMode: !1
	}, o = function() {
		function e(e, t, n) {
			this.dom = [], this.root = new i.Document(this.dom), this.done = !1, this.tagStack = [this.root], this.lastNode = null, this.parser = null, typeof t == "function" && (n = t, t = a), typeof e == "object" && (t = e, e = void 0), this.callback = e ?? null, this.options = t ?? a, this.elementCB = n ?? null;
		}
		return e.prototype.onparserinit = function(e) {
			this.parser = e;
		}, e.prototype.onreset = function() {
			this.dom = [], this.root = new i.Document(this.dom), this.done = !1, this.tagStack = [this.root], this.lastNode = null, this.parser = null;
		}, e.prototype.onend = function() {
			this.done || (this.done = !0, this.parser = null, this.handleCallback(null));
		}, e.prototype.onerror = function(e) {
			this.handleCallback(e);
		}, e.prototype.onclosetag = function() {
			this.lastNode = null;
			var e = this.tagStack.pop();
			this.options.withEndIndices && (e.endIndex = this.parser.endIndex), this.elementCB && this.elementCB(e);
		}, e.prototype.onopentag = function(e, t) {
			var n = this.options.xmlMode ? r.ElementType.Tag : void 0, a = new i.Element(e, t, void 0, n);
			this.addNode(a), this.tagStack.push(a);
		}, e.prototype.ontext = function(e) {
			var t = this.lastNode;
			if (t && t.type === r.ElementType.Text) t.data += e, this.options.withEndIndices && (t.endIndex = this.parser.endIndex);
			else {
				var n = new i.Text(e);
				this.addNode(n), this.lastNode = n;
			}
		}, e.prototype.oncomment = function(e) {
			if (this.lastNode && this.lastNode.type === r.ElementType.Comment) {
				this.lastNode.data += e;
				return;
			}
			var t = new i.Comment(e);
			this.addNode(t), this.lastNode = t;
		}, e.prototype.oncommentend = function() {
			this.lastNode = null;
		}, e.prototype.oncdatastart = function() {
			var e = new i.Text(""), t = new i.CDATA([e]);
			this.addNode(t), e.parent = t, this.lastNode = e;
		}, e.prototype.oncdataend = function() {
			this.lastNode = null;
		}, e.prototype.onprocessinginstruction = function(e, t) {
			var n = new i.ProcessingInstruction(e, t);
			this.addNode(n);
		}, e.prototype.handleCallback = function(e) {
			if (typeof this.callback == "function") this.callback(e, this.dom);
			else if (e) throw e;
		}, e.prototype.addNode = function(e) {
			var t = this.tagStack[this.tagStack.length - 1], n = t.children[t.children.length - 1];
			this.options.withStartIndices && (e.startIndex = this.parser.startIndex), this.options.withEndIndices && (e.endIndex = this.parser.endIndex), t.children.push(e), n && (e.prev = n, n.next = e), e.parent = t, this.lastNode = null;
		}, e;
	}();
	e.DomHandler = o, e.default = o;
})), et = /* @__PURE__ */ t(((e) => {
	Object.defineProperty(e, "__esModule", { value: !0 }), e.CARRIAGE_RETURN_PLACEHOLDER_REGEX = e.CARRIAGE_RETURN_PLACEHOLDER = e.CARRIAGE_RETURN_REGEX = e.CARRIAGE_RETURN = e.CASE_SENSITIVE_TAG_NAMES_MAP = e.CASE_SENSITIVE_TAG_NAMES = void 0, e.CASE_SENSITIVE_TAG_NAMES = /* @__PURE__ */ "animateMotion.animateTransform.clipPath.feBlend.feColorMatrix.feComponentTransfer.feComposite.feConvolveMatrix.feDiffuseLighting.feDisplacementMap.feDropShadow.feFlood.feFuncA.feFuncB.feFuncG.feFuncR.feGaussianBlur.feImage.feMerge.feMergeNode.feMorphology.feOffset.fePointLight.feSpecularLighting.feSpotLight.feTile.feTurbulence.foreignObject.linearGradient.radialGradient.textPath".split("."), e.CASE_SENSITIVE_TAG_NAMES_MAP = e.CASE_SENSITIVE_TAG_NAMES.reduce(function(e, t) {
		return e[t.toLowerCase()] = t, e;
	}, {}), e.CARRIAGE_RETURN = "\r", e.CARRIAGE_RETURN_REGEX = new RegExp(e.CARRIAGE_RETURN, "g"), e.CARRIAGE_RETURN_PLACEHOLDER = `__HTML_DOM_PARSER_CARRIAGE_RETURN_PLACEHOLDER_${Date.now().toString()}__`, e.CARRIAGE_RETURN_PLACEHOLDER_REGEX = new RegExp(e.CARRIAGE_RETURN_PLACEHOLDER, "g");
})), tt = /* @__PURE__ */ t(((e) => {
	Object.defineProperty(e, "__esModule", { value: !0 }), e.formatAttributes = i, e.hasOpenTag = o, e.escapeSpecialCharacters = s, e.revertEscapedCharacters = c, e.formatDOM = l;
	var t = $e(), n = et();
	function r(e) {
		return n.CASE_SENSITIVE_TAG_NAMES_MAP[e];
	}
	function i(e) {
		for (var t = {}, n = 0, r = e.length; n < r; n++) {
			var i = e[n];
			t[i.name] = i.value;
		}
		return t;
	}
	function a(e) {
		return e = e.toLowerCase(), r(e) || e;
	}
	function o(e, t) {
		var n = "<" + t, r = e.toLowerCase().indexOf(n);
		if (r === -1) return !1;
		var i = e[r + n.length];
		return i === ">" || i === " " || i === "	" || i === "\n" || i === "\r" || i === "/";
	}
	function s(e) {
		return e.replace(n.CARRIAGE_RETURN_REGEX, n.CARRIAGE_RETURN_PLACEHOLDER);
	}
	function c(e) {
		return e.replace(n.CARRIAGE_RETURN_PLACEHOLDER_REGEX, n.CARRIAGE_RETURN);
	}
	function l(e, n, r) {
		n === void 0 && (n = null);
		for (var o = [], s, u = 0, d = e.length; u < d; u++) {
			var f = e[u];
			switch (f.nodeType) {
				case 1:
					var p = a(f.nodeName);
					s = new t.Element(p, i(f.attributes)), s.children = l(p === "template" ? f.content.childNodes : f.childNodes, s);
					break;
				case 3:
					s = new t.Text(c(f.nodeValue ?? ""));
					break;
				case 8:
					s = new t.Comment(f.nodeValue ?? "");
					break;
				default: continue;
			}
			var m = o[u - 1] ?? null;
			m && (m.next = s), s.parent = n, s.prev = m, s.next = null, o.push(s);
		}
		return r && (s = new t.ProcessingInstruction(r.substring(0, r.indexOf(" ")).toLowerCase(), r), s.next = o[0] ?? null, s.parent = n, o.unshift(s), o[1] && (o[1].prev = o[0])), o;
	}
})), nt = /* @__PURE__ */ t(((e) => {
	Object.defineProperty(e, "__esModule", { value: !0 }), e.default = h;
	var t = tt(), n = "html", r = "head", i = "body", a = /<([a-zA-Z]+[0-9]?)/, o = function(e, t) {
		throw Error("This browser does not support `document.implementation.createHTMLDocument`");
	}, s = function(e, t) {
		throw Error("This browser does not support `DOMParser.prototype.parseFromString`");
	}, c = typeof window == "object" && window.DOMParser;
	if (typeof c == "function") {
		var l = new c(), u = "text/html";
		s = function(e, t) {
			/* istanbul ignore stop */
			return t && (e = `<${t}>${e}</${t}>`), l.parseFromString(e, u);
		}, o = s;
	}
	if (typeof document == "object" && document.implementation) {
		var d = document.implementation.createHTMLDocument();
		o = function(e, t) {
			/* istanbul ignore start */
			if (t) {
				var n = d.documentElement.querySelector(t);
				return n && (n.innerHTML = e), d;
			}
			return d.documentElement.innerHTML = e, d;
		};
	}
	var f = typeof document == "object" && document.createElement("template"), p;
	f && f.content && (p = function(e) {
		return f.innerHTML = e, f.content.childNodes;
	});
	var m = function() {
		return document.createDocumentFragment().childNodes;
	};
	function h(e) {
		var c, l;
		e = (0, t.escapeSpecialCharacters)(e);
		var u = (a.exec(e)?.[1])?.toLowerCase();
		switch (u) {
			case n:
				var d = s(e);
				if (!(0, t.hasOpenTag)(e, r)) {
					var f = d.querySelector(r);
					/* istanbul ignore next */
					(c = f?.parentNode) == null || c.removeChild(f);
				}
				if (!(0, t.hasOpenTag)(e, i)) {
					var f = d.querySelector(i);
					/* istanbul ignore next */
					(l = f?.parentNode) == null || l.removeChild(f);
				}
				return d.querySelectorAll(n);
			case r:
			case i:
				var h = o(e).querySelectorAll(u);
				return (0, t.hasOpenTag)(e, i) && (0, t.hasOpenTag)(e, r) ? h[0].parentNode?.childNodes ?? m() : h;
			default:
				if (p) return p(e);
				/* istanbul ignore start */
				var f = o(e, i).querySelector(i);
				return f?.childNodes ?? m();
		}
	}
})), rt = /* @__PURE__ */ t(((e) => {
	var t = e && e.__importDefault || function(e) {
		return e && e.__esModule ? e : { default: e };
	};
	Object.defineProperty(e, "__esModule", { value: !0 }), e.default = a;
	var n = t(nt()), r = tt(), i = /<(![a-zA-Z\s]+)>/;
	function a(e) {
		if (typeof e != "string") throw TypeError("First argument must be a string");
		if (!e) return [];
		var t = i.exec(e), a = t ? t[1] : void 0;
		return (0, r.formatDOM)((0, n.default)(e), null, a);
	}
})), it = /* @__PURE__ */ t(((e) => {
	e.SAME = 0, e.CAMELCASE = 1, e.possibleStandardNames = {
		accept: 0,
		acceptCharset: 1,
		"accept-charset": "acceptCharset",
		accessKey: 1,
		action: 0,
		allowFullScreen: 1,
		alt: 0,
		as: 0,
		async: 0,
		autoCapitalize: 1,
		autoComplete: 1,
		autoCorrect: 1,
		autoFocus: 1,
		autoPlay: 1,
		autoSave: 1,
		capture: 0,
		cellPadding: 1,
		cellSpacing: 1,
		challenge: 0,
		charSet: 1,
		checked: 0,
		children: 0,
		cite: 0,
		class: "className",
		classID: 1,
		className: 1,
		cols: 0,
		colSpan: 1,
		content: 0,
		contentEditable: 1,
		contextMenu: 1,
		controls: 0,
		controlsList: 1,
		coords: 0,
		crossOrigin: 1,
		dangerouslySetInnerHTML: 1,
		data: 0,
		dateTime: 1,
		default: 0,
		defaultChecked: 1,
		defaultValue: 1,
		defer: 0,
		dir: 0,
		disabled: 0,
		disablePictureInPicture: 1,
		disableRemotePlayback: 1,
		download: 0,
		draggable: 0,
		encType: 1,
		enterKeyHint: 1,
		for: "htmlFor",
		form: 0,
		formMethod: 1,
		formAction: 1,
		formEncType: 1,
		formNoValidate: 1,
		formTarget: 1,
		frameBorder: 1,
		headers: 0,
		height: 0,
		hidden: 0,
		high: 0,
		href: 0,
		hrefLang: 1,
		htmlFor: 1,
		httpEquiv: 1,
		"http-equiv": "httpEquiv",
		icon: 0,
		id: 0,
		innerHTML: 1,
		inputMode: 1,
		integrity: 0,
		is: 0,
		itemID: 1,
		itemProp: 1,
		itemRef: 1,
		itemScope: 1,
		itemType: 1,
		keyParams: 1,
		keyType: 1,
		kind: 0,
		label: 0,
		lang: 0,
		list: 0,
		loop: 0,
		low: 0,
		manifest: 0,
		marginWidth: 1,
		marginHeight: 1,
		max: 0,
		maxLength: 1,
		media: 0,
		mediaGroup: 1,
		method: 0,
		min: 0,
		minLength: 1,
		multiple: 0,
		muted: 0,
		name: 0,
		noModule: 1,
		nonce: 0,
		noValidate: 1,
		open: 0,
		optimum: 0,
		pattern: 0,
		placeholder: 0,
		playsInline: 1,
		poster: 0,
		preload: 0,
		profile: 0,
		radioGroup: 1,
		readOnly: 1,
		referrerPolicy: 1,
		rel: 0,
		required: 0,
		reversed: 0,
		role: 0,
		rows: 0,
		rowSpan: 1,
		sandbox: 0,
		scope: 0,
		scoped: 0,
		scrolling: 0,
		seamless: 0,
		selected: 0,
		shape: 0,
		size: 0,
		sizes: 0,
		span: 0,
		spellCheck: 1,
		src: 0,
		srcDoc: 1,
		srcLang: 1,
		srcSet: 1,
		start: 0,
		step: 0,
		style: 0,
		summary: 0,
		tabIndex: 1,
		target: 0,
		title: 0,
		type: 0,
		useMap: 1,
		value: 0,
		width: 0,
		wmode: 0,
		wrap: 0,
		about: 0,
		accentHeight: 1,
		"accent-height": "accentHeight",
		accumulate: 0,
		additive: 0,
		alignmentBaseline: 1,
		"alignment-baseline": "alignmentBaseline",
		allowReorder: 1,
		alphabetic: 0,
		amplitude: 0,
		arabicForm: 1,
		"arabic-form": "arabicForm",
		ascent: 0,
		attributeName: 1,
		attributeType: 1,
		autoReverse: 1,
		azimuth: 0,
		baseFrequency: 1,
		baselineShift: 1,
		"baseline-shift": "baselineShift",
		baseProfile: 1,
		bbox: 0,
		begin: 0,
		bias: 0,
		by: 0,
		calcMode: 1,
		capHeight: 1,
		"cap-height": "capHeight",
		clip: 0,
		clipPath: 1,
		"clip-path": "clipPath",
		clipPathUnits: 1,
		clipRule: 1,
		"clip-rule": "clipRule",
		color: 0,
		colorInterpolation: 1,
		"color-interpolation": "colorInterpolation",
		colorInterpolationFilters: 1,
		"color-interpolation-filters": "colorInterpolationFilters",
		colorProfile: 1,
		"color-profile": "colorProfile",
		colorRendering: 1,
		"color-rendering": "colorRendering",
		contentScriptType: 1,
		contentStyleType: 1,
		cursor: 0,
		cx: 0,
		cy: 0,
		d: 0,
		datatype: 0,
		decelerate: 0,
		descent: 0,
		diffuseConstant: 1,
		direction: 0,
		display: 0,
		divisor: 0,
		dominantBaseline: 1,
		"dominant-baseline": "dominantBaseline",
		dur: 0,
		dx: 0,
		dy: 0,
		edgeMode: 1,
		elevation: 0,
		enableBackground: 1,
		"enable-background": "enableBackground",
		end: 0,
		exponent: 0,
		externalResourcesRequired: 1,
		fill: 0,
		fillOpacity: 1,
		"fill-opacity": "fillOpacity",
		fillRule: 1,
		"fill-rule": "fillRule",
		filter: 0,
		filterRes: 1,
		filterUnits: 1,
		floodOpacity: 1,
		"flood-opacity": "floodOpacity",
		floodColor: 1,
		"flood-color": "floodColor",
		focusable: 0,
		fontFamily: 1,
		"font-family": "fontFamily",
		fontSize: 1,
		"font-size": "fontSize",
		fontSizeAdjust: 1,
		"font-size-adjust": "fontSizeAdjust",
		fontStretch: 1,
		"font-stretch": "fontStretch",
		fontStyle: 1,
		"font-style": "fontStyle",
		fontVariant: 1,
		"font-variant": "fontVariant",
		fontWeight: 1,
		"font-weight": "fontWeight",
		format: 0,
		from: 0,
		fx: 0,
		fy: 0,
		g1: 0,
		g2: 0,
		glyphName: 1,
		"glyph-name": "glyphName",
		glyphOrientationHorizontal: 1,
		"glyph-orientation-horizontal": "glyphOrientationHorizontal",
		glyphOrientationVertical: 1,
		"glyph-orientation-vertical": "glyphOrientationVertical",
		glyphRef: 1,
		gradientTransform: 1,
		gradientUnits: 1,
		hanging: 0,
		horizAdvX: 1,
		"horiz-adv-x": "horizAdvX",
		horizOriginX: 1,
		"horiz-origin-x": "horizOriginX",
		ideographic: 0,
		imageRendering: 1,
		"image-rendering": "imageRendering",
		in2: 0,
		in: 0,
		inlist: 0,
		intercept: 0,
		k1: 0,
		k2: 0,
		k3: 0,
		k4: 0,
		k: 0,
		kernelMatrix: 1,
		kernelUnitLength: 1,
		kerning: 0,
		keyPoints: 1,
		keySplines: 1,
		keyTimes: 1,
		lengthAdjust: 1,
		letterSpacing: 1,
		"letter-spacing": "letterSpacing",
		lightingColor: 1,
		"lighting-color": "lightingColor",
		limitingConeAngle: 1,
		local: 0,
		markerEnd: 1,
		"marker-end": "markerEnd",
		markerHeight: 1,
		markerMid: 1,
		"marker-mid": "markerMid",
		markerStart: 1,
		"marker-start": "markerStart",
		markerUnits: 1,
		markerWidth: 1,
		mask: 0,
		maskContentUnits: 1,
		maskUnits: 1,
		mathematical: 0,
		mode: 0,
		numOctaves: 1,
		offset: 0,
		opacity: 0,
		operator: 0,
		order: 0,
		orient: 0,
		orientation: 0,
		origin: 0,
		overflow: 0,
		overlinePosition: 1,
		"overline-position": "overlinePosition",
		overlineThickness: 1,
		"overline-thickness": "overlineThickness",
		paintOrder: 1,
		"paint-order": "paintOrder",
		panose1: 0,
		"panose-1": "panose1",
		pathLength: 1,
		patternContentUnits: 1,
		patternTransform: 1,
		patternUnits: 1,
		pointerEvents: 1,
		"pointer-events": "pointerEvents",
		points: 0,
		pointsAtX: 1,
		pointsAtY: 1,
		pointsAtZ: 1,
		prefix: 0,
		preserveAlpha: 1,
		preserveAspectRatio: 1,
		primitiveUnits: 1,
		property: 0,
		r: 0,
		radius: 0,
		refX: 1,
		refY: 1,
		renderingIntent: 1,
		"rendering-intent": "renderingIntent",
		repeatCount: 1,
		repeatDur: 1,
		requiredExtensions: 1,
		requiredFeatures: 1,
		resource: 0,
		restart: 0,
		result: 0,
		results: 0,
		rotate: 0,
		rx: 0,
		ry: 0,
		scale: 0,
		security: 0,
		seed: 0,
		shapeRendering: 1,
		"shape-rendering": "shapeRendering",
		slope: 0,
		spacing: 0,
		specularConstant: 1,
		specularExponent: 1,
		speed: 0,
		spreadMethod: 1,
		startOffset: 1,
		stdDeviation: 1,
		stemh: 0,
		stemv: 0,
		stitchTiles: 1,
		stopColor: 1,
		"stop-color": "stopColor",
		stopOpacity: 1,
		"stop-opacity": "stopOpacity",
		strikethroughPosition: 1,
		"strikethrough-position": "strikethroughPosition",
		strikethroughThickness: 1,
		"strikethrough-thickness": "strikethroughThickness",
		string: 0,
		stroke: 0,
		strokeDasharray: 1,
		"stroke-dasharray": "strokeDasharray",
		strokeDashoffset: 1,
		"stroke-dashoffset": "strokeDashoffset",
		strokeLinecap: 1,
		"stroke-linecap": "strokeLinecap",
		strokeLinejoin: 1,
		"stroke-linejoin": "strokeLinejoin",
		strokeMiterlimit: 1,
		"stroke-miterlimit": "strokeMiterlimit",
		strokeWidth: 1,
		"stroke-width": "strokeWidth",
		strokeOpacity: 1,
		"stroke-opacity": "strokeOpacity",
		suppressContentEditableWarning: 1,
		suppressHydrationWarning: 1,
		surfaceScale: 1,
		systemLanguage: 1,
		tableValues: 1,
		targetX: 1,
		targetY: 1,
		textAnchor: 1,
		"text-anchor": "textAnchor",
		textDecoration: 1,
		"text-decoration": "textDecoration",
		textLength: 1,
		textRendering: 1,
		"text-rendering": "textRendering",
		to: 0,
		transform: 0,
		typeof: 0,
		u1: 0,
		u2: 0,
		underlinePosition: 1,
		"underline-position": "underlinePosition",
		underlineThickness: 1,
		"underline-thickness": "underlineThickness",
		unicode: 0,
		unicodeBidi: 1,
		"unicode-bidi": "unicodeBidi",
		unicodeRange: 1,
		"unicode-range": "unicodeRange",
		unitsPerEm: 1,
		"units-per-em": "unitsPerEm",
		unselectable: 0,
		vAlphabetic: 1,
		"v-alphabetic": "vAlphabetic",
		values: 0,
		vectorEffect: 1,
		"vector-effect": "vectorEffect",
		version: 0,
		vertAdvY: 1,
		"vert-adv-y": "vertAdvY",
		vertOriginX: 1,
		"vert-origin-x": "vertOriginX",
		vertOriginY: 1,
		"vert-origin-y": "vertOriginY",
		vHanging: 1,
		"v-hanging": "vHanging",
		vIdeographic: 1,
		"v-ideographic": "vIdeographic",
		viewBox: 1,
		viewTarget: 1,
		visibility: 0,
		vMathematical: 1,
		"v-mathematical": "vMathematical",
		vocab: 0,
		widths: 0,
		wordSpacing: 1,
		"word-spacing": "wordSpacing",
		writingMode: 1,
		"writing-mode": "writingMode",
		x1: 0,
		x2: 0,
		x: 0,
		xChannelSelector: 1,
		xHeight: 1,
		"x-height": "xHeight",
		xlinkActuate: 1,
		"xlink:actuate": "xlinkActuate",
		xlinkArcrole: 1,
		"xlink:arcrole": "xlinkArcrole",
		xlinkHref: 1,
		"xlink:href": "xlinkHref",
		xlinkRole: 1,
		"xlink:role": "xlinkRole",
		xlinkShow: 1,
		"xlink:show": "xlinkShow",
		xlinkTitle: 1,
		"xlink:title": "xlinkTitle",
		xlinkType: 1,
		"xlink:type": "xlinkType",
		xmlBase: 1,
		"xml:base": "xmlBase",
		xmlLang: 1,
		"xml:lang": "xmlLang",
		xmlns: 0,
		"xml:space": "xmlSpace",
		xmlnsXlink: 1,
		"xmlns:xlink": "xmlnsXlink",
		xmlSpace: 1,
		y1: 0,
		y2: 0,
		y: 0,
		yChannelSelector: 1,
		z: 0,
		zoomAndPan: 1
	};
})), at = /* @__PURE__ */ t(((e) => {
	var t = 0, n = 1, r = 2, i = 3, a = 4, o = 5, s = 6;
	function c(e) {
		return u.hasOwnProperty(e) ? u[e] : null;
	}
	function l(e, t, n, o, s, c, l) {
		this.acceptsBooleans = t === r || t === i || t === a, this.attributeName = o, this.attributeNamespace = s, this.mustUseProperty = n, this.propertyName = e, this.type = t, this.sanitizeURL = c, this.removeEmptyString = l;
	}
	var u = {};
	[
		"children",
		"dangerouslySetInnerHTML",
		"defaultValue",
		"defaultChecked",
		"innerHTML",
		"suppressContentEditableWarning",
		"suppressHydrationWarning",
		"style"
	].forEach((e) => {
		u[e] = new l(e, t, !1, e, null, !1, !1);
	}), [
		["acceptCharset", "accept-charset"],
		["className", "class"],
		["htmlFor", "for"],
		["httpEquiv", "http-equiv"]
	].forEach(([e, t]) => {
		u[e] = new l(e, n, !1, t, null, !1, !1);
	}), [
		"contentEditable",
		"draggable",
		"spellCheck",
		"value"
	].forEach((e) => {
		u[e] = new l(e, r, !1, e.toLowerCase(), null, !1, !1);
	}), [
		"autoReverse",
		"externalResourcesRequired",
		"focusable",
		"preserveAlpha"
	].forEach((e) => {
		u[e] = new l(e, r, !1, e, null, !1, !1);
	}), [
		"allowFullScreen",
		"async",
		"autoFocus",
		"autoPlay",
		"controls",
		"default",
		"defer",
		"disabled",
		"disablePictureInPicture",
		"disableRemotePlayback",
		"formNoValidate",
		"hidden",
		"loop",
		"noModule",
		"noValidate",
		"open",
		"playsInline",
		"readOnly",
		"required",
		"reversed",
		"scoped",
		"seamless",
		"itemScope"
	].forEach((e) => {
		u[e] = new l(e, i, !1, e.toLowerCase(), null, !1, !1);
	}), [
		"checked",
		"multiple",
		"muted",
		"selected"
	].forEach((e) => {
		u[e] = new l(e, i, !0, e, null, !1, !1);
	}), ["capture", "download"].forEach((e) => {
		u[e] = new l(e, a, !1, e, null, !1, !1);
	}), [
		"cols",
		"rows",
		"size",
		"span"
	].forEach((e) => {
		u[e] = new l(e, s, !1, e, null, !1, !1);
	}), ["rowSpan", "start"].forEach((e) => {
		u[e] = new l(e, o, !1, e.toLowerCase(), null, !1, !1);
	});
	var d = /[\-\:]([a-z])/g, f = (e) => e[1].toUpperCase();
	(/* @__PURE__ */ "accent-height.alignment-baseline.arabic-form.baseline-shift.cap-height.clip-path.clip-rule.color-interpolation.color-interpolation-filters.color-profile.color-rendering.dominant-baseline.enable-background.fill-opacity.fill-rule.flood-color.flood-opacity.font-family.font-size.font-size-adjust.font-stretch.font-style.font-variant.font-weight.glyph-name.glyph-orientation-horizontal.glyph-orientation-vertical.horiz-adv-x.horiz-origin-x.image-rendering.letter-spacing.lighting-color.marker-end.marker-mid.marker-start.overline-position.overline-thickness.paint-order.panose-1.pointer-events.rendering-intent.shape-rendering.stop-color.stop-opacity.strikethrough-position.strikethrough-thickness.stroke-dasharray.stroke-dashoffset.stroke-linecap.stroke-linejoin.stroke-miterlimit.stroke-opacity.stroke-width.text-anchor.text-decoration.text-rendering.underline-position.underline-thickness.unicode-bidi.unicode-range.units-per-em.v-alphabetic.v-hanging.v-ideographic.v-mathematical.vector-effect.vert-adv-y.vert-origin-x.vert-origin-y.word-spacing.writing-mode.xmlns:xlink.x-height".split(".")).forEach((e) => {
		let t = e.replace(d, f);
		u[t] = new l(t, n, !1, e, null, !1, !1);
	}), [
		"xlink:actuate",
		"xlink:arcrole",
		"xlink:role",
		"xlink:show",
		"xlink:title",
		"xlink:type"
	].forEach((e) => {
		let t = e.replace(d, f);
		u[t] = new l(t, n, !1, e, "http://www.w3.org/1999/xlink", !1, !1);
	}), [
		"xml:base",
		"xml:lang",
		"xml:space"
	].forEach((e) => {
		let t = e.replace(d, f);
		u[t] = new l(t, n, !1, e, "http://www.w3.org/XML/1998/namespace", !1, !1);
	}), ["tabIndex", "crossOrigin"].forEach((e) => {
		u[e] = new l(e, n, !1, e.toLowerCase(), null, !1, !1);
	});
	var p = "xlinkHref";
	u[p] = new l("xlinkHref", n, !1, "xlink:href", "http://www.w3.org/1999/xlink", !0, !1), [
		"src",
		"href",
		"action",
		"formAction"
	].forEach((e) => {
		u[e] = new l(e, n, !1, e.toLowerCase(), null, !0, !0);
	});
	var { CAMELCASE: m, SAME: h, possibleStandardNames: g } = it(), _ = RegExp.prototype.test.bind(/* @__PURE__ */ RegExp("^(data|aria)-[:A-Z_a-z\\u00C0-\\u00D6\\u00D8-\\u00F6\\u00F8-\\u02FF\\u0370-\\u037D\\u037F-\\u1FFF\\u200C-\\u200D\\u2070-\\u218F\\u2C00-\\u2FEF\\u3001-\\uD7FF\\uF900-\\uFDCF\\uFDF0-\\uFFFD\\-.0-9\\u00B7\\u0300-\\u036F\\u203F-\\u2040]*$")), v = Object.keys(g).reduce((e, t) => {
		let n = g[t];
		return n === h ? e[t] = t : n === m ? e[t.toLowerCase()] = t : e[t] = n, e;
	}, {});
	e.BOOLEAN = i, e.BOOLEANISH_STRING = r, e.NUMERIC = o, e.OVERLOADED_BOOLEAN = a, e.POSITIVE_NUMERIC = s, e.RESERVED = t, e.STRING = n, e.getPropertyInfo = c, e.isCustomAttribute = _, e.possibleStandardNames = v;
})), ot = /* @__PURE__ */ t(((e) => {
	var t = e && e.__importDefault || function(e) {
		return e && e.__esModule ? e : { default: e };
	};
	Object.defineProperty(e, "__esModule", { value: !0 }), e.returnFirstArg = e.canTextBeChildOfNode = e.ELEMENTS_WITH_NO_TEXT_CHILDREN = e.PRESERVE_CUSTOM_ATTRIBUTES = void 0, e.isCustomComponent = a, e.setStyleProp = s;
	var n = c(), r = t(m()), i = /* @__PURE__ */ new Set([
		"annotation-xml",
		"color-profile",
		"font-face",
		"font-face-src",
		"font-face-uri",
		"font-face-format",
		"font-face-name",
		"missing-glyph"
	]);
	function a(e, t) {
		return e.includes("-") ? !i.has(e) : !!(t && typeof t.is == "string");
	}
	var o = { reactCompat: !0 };
	function s(e, t) {
		if (typeof e == "string") {
			if (!e.trim()) {
				t.style = {};
				return;
			}
			try {
				t.style = (0, r.default)(e, o);
			} catch {
				t.style = {};
			}
		}
	}
	e.PRESERVE_CUSTOM_ATTRIBUTES = Number(n.version.split(".")[0]) >= 16, e.ELEMENTS_WITH_NO_TEXT_CHILDREN = /* @__PURE__ */ new Set([
		"tr",
		"tbody",
		"thead",
		"tfoot",
		"colgroup",
		"table",
		"head",
		"html",
		"frameset"
	]), e.canTextBeChildOfNode = function(t) {
		return !e.ELEMENTS_WITH_NO_TEXT_CHILDREN.has(t.name);
	}, e.returnFirstArg = function(e) {
		return e;
	};
})), st = /* @__PURE__ */ t(((e) => {
	Object.defineProperty(e, "__esModule", { value: !0 }), e.default = o;
	var t = at(), n = ot(), r = ["checked", "value"], i = [
		"input",
		"select",
		"textarea"
	], a = {
		reset: !0,
		submit: !0
	};
	function o(e, o) {
		e === void 0 && (e = {});
		var c = {}, l = !!(e.type && a[e.type]);
		for (var u in e) {
			var d = e[u];
			if ((0, t.isCustomAttribute)(u)) {
				c[u] = d;
				continue;
			}
			var f = u.toLowerCase(), p = s(f);
			if (p) {
				var m = (0, t.getPropertyInfo)(p);
				switch (r.includes(p) && i.includes(o) && !l && (p = s("default" + f)), c[p] = d, m?.type) {
					case t.BOOLEAN:
						c[p] = !0;
						break;
					case t.OVERLOADED_BOOLEAN: d === "" && (c[p] = !0);
				}
				continue;
			}
			n.PRESERVE_CUSTOM_ATTRIBUTES && (c[u] = d);
		}
		return (0, n.setStyleProp)(e.style, c), c;
	}
	function s(e) {
		return t.possibleStandardNames[e];
	}
})), ct = /* @__PURE__ */ t(((e) => {
	var t = e && e.__importDefault || function(e) {
		return e && e.__esModule ? e : { default: e };
	};
	Object.defineProperty(e, "__esModule", { value: !0 }), e.default = o;
	var n = c(), r = t(st()), i = ot(), a = {
		cloneElement: n.cloneElement,
		createElement: n.createElement,
		isValidElement: n.isValidElement
	};
	function o(e, t) {
		t === void 0 && (t = {});
		for (var n = [], c = typeof t.replace == "function", l = t.transform ?? i.returnFirstArg, u = t.library ?? a, d = u.cloneElement, f = u.createElement, p = u.isValidElement, m = e.length, h = 0; h < m; h++) {
			var g = e[h];
			if (c) {
				var _ = t.replace?.call(t, g, h);
				if (p(_)) {
					m > 1 && (_ = d(_, { key: _.key ?? h })), n.push(l(_, g, h));
					continue;
				}
			}
			if (g.type === "text") {
				var v = !g.data.trim().length;
				if (v && g.parent && !(0, i.canTextBeChildOfNode)(g.parent) || t.trim && v) continue;
				n.push(l(g.data, g, h));
				continue;
			}
			var y = g, b = {};
			s(y) ? ((0, i.setStyleProp)(y.attribs.style, y.attribs), b = y.attribs) : y.attribs && (b = (0, r.default)(y.attribs, y.name));
			var x = void 0;
			switch (g.type) {
				case "script":
				case "style":
					g.children[0] && (b.dangerouslySetInnerHTML = { __html: g.children[0].data });
					break;
				case "tag":
					g.name === "textarea" && g.children[0] ? b.defaultValue = g.children[0].data : g.children?.length && (x = o(g.children, t));
					break;
				default: continue;
			}
			m > 1 && (b.key = h), n.push(l(f(g.name, b, x), g, h));
		}
		return n.length === 1 ? n[0] : n;
	}
	function s(e) {
		return i.PRESERVE_CUSTOM_ATTRIBUTES && e.type === "tag" && (0, i.isCustomComponent)(e.name, e.attribs);
	}
})), lt = /* @__PURE__ */ t(((e) => {
	var t = e && e.__importDefault || function(e) {
		return e && e.__esModule ? e : { default: e };
	};
	Object.defineProperty(e, "__esModule", { value: !0 }), e.htmlToDOM = e.domToReact = e.attributesToProps = e.Text = e.ProcessingInstruction = e.Element = e.Comment = void 0, e.default = o;
	var n = t(rt());
	e.htmlToDOM = n.default, e.attributesToProps = t(st()).default;
	var r = t(ct());
	e.domToReact = r.default;
	var i = $e();
	Object.defineProperty(e, "Comment", {
		enumerable: !0,
		get: function() {
			return i.Comment;
		}
	}), Object.defineProperty(e, "Element", {
		enumerable: !0,
		get: function() {
			return i.Element;
		}
	}), Object.defineProperty(e, "ProcessingInstruction", {
		enumerable: !0,
		get: function() {
			return i.ProcessingInstruction;
		}
	}), Object.defineProperty(e, "Text", {
		enumerable: !0,
		get: function() {
			return i.Text;
		}
	});
	var a = { lowerCaseAttributeNames: !1 };
	function o(e, t) {
		if (typeof e != "string") throw TypeError("First argument must be a string");
		return e ? (0, r.default)((0, n.default)(e, t?.htmlparser2 ?? a), t) : [];
	}
})), O = /* @__PURE__ */ e(c(), 1), k = l(), A = /* @__PURE__ */ e(lt(), 1), ut = A.default.default || A.default, dt = y("between-horizontal-start", [
	["rect", {
		width: "13",
		height: "7",
		x: "8",
		y: "3",
		rx: "1",
		key: "pkso9a"
	}],
	["path", {
		d: "m2 9 3 3-3 3",
		key: "1agib5"
	}],
	["rect", {
		width: "13",
		height: "7",
		x: "8",
		y: "14",
		rx: "1",
		key: "1q5fc1"
	}]
]), ft = y("loader-circle", [["path", {
	d: "M21 12a9 9 0 1 1-6.219-8.56",
	key: "13zald"
}]]), pt = y("trash-2", [
	["path", {
		d: "M10 11v6",
		key: "nco0om"
	}],
	["path", {
		d: "M14 11v6",
		key: "outv1u"
	}],
	["path", {
		d: "M19 6v14a2 2 0 0 1-2 2H7a2 2 0 0 1-2-2V6",
		key: "miytrc"
	}],
	["path", {
		d: "M3 6h18",
		key: "d0wm0j"
	}],
	["path", {
		d: "M8 6V4a2 2 0 0 1 2-2h4a2 2 0 0 1 2 2v2",
		key: "e791ji"
	}]
]), mt = y("wrench", [["path", {
	d: "M14.7 6.3a1 1 0 0 0 0 1.4l1.6 1.6a1 1 0 0 0 1.4 0l3.106-3.105c.32-.322.863-.22.983.218a6 6 0 0 1-8.259 7.057l-7.91 7.91a1 1 0 0 1-2.999-3l7.91-7.91a6 6 0 0 1 7.057-8.259c.438.12.54.662.219.984z",
	key: "1ngwbx"
}]]), j = je(), M = "Collapsible", [ht, gt] = We(M), [_t, vt] = ht(M), yt = O.forwardRef((e, t) => {
	let { __scopeCollapsible: n, open: r, defaultOpen: i, disabled: a, onOpenChange: o, ...s } = e, [c, l] = w({
		prop: r,
		defaultProp: i ?? !1,
		onChange: o,
		caller: M
	});
	return /* @__PURE__ */ (0, j.jsx)(_t, {
		scope: n,
		disabled: a,
		contentId: Ge(),
		open: c,
		onOpenToggle: O.useCallback(() => l((e) => !e), [l]),
		children: /* @__PURE__ */ (0, j.jsx)(C.div, {
			"data-state": Tt(c),
			"data-disabled": a ? "" : void 0,
			...s,
			ref: t
		})
	});
});
yt.displayName = M;
var bt = "CollapsibleTrigger", xt = O.forwardRef((e, t) => {
	let { __scopeCollapsible: n, ...r } = e, i = vt(bt, n);
	return /* @__PURE__ */ (0, j.jsx)(C.button, {
		type: "button",
		"aria-controls": i.contentId,
		"aria-expanded": i.open || !1,
		"data-state": Tt(i.open),
		"data-disabled": i.disabled ? "" : void 0,
		disabled: i.disabled,
		...r,
		ref: t,
		onClick: S(e.onClick, i.onOpenToggle)
	});
});
xt.displayName = bt;
var St = "CollapsibleContent", Ct = O.forwardRef((e, t) => {
	let { forceMount: n, ...r } = e, i = vt(St, e.__scopeCollapsible);
	return /* @__PURE__ */ (0, j.jsx)(Le, {
		present: n || i.open,
		children: ({ present: e }) => /* @__PURE__ */ (0, j.jsx)(wt, {
			...r,
			ref: t,
			present: e
		})
	});
});
Ct.displayName = St;
var wt = O.forwardRef((e, t) => {
	let { __scopeCollapsible: n, present: r, children: a, ...o } = e, s = vt(St, n), [c, l] = O.useState(r), u = O.useRef(null), d = i(t, u), f = O.useRef(0), p = f.current, m = O.useRef(0), h = m.current, g = s.open || c, _ = O.useRef(g), v = O.useRef(void 0);
	return O.useEffect(() => {
		let e = requestAnimationFrame(() => _.current = !1);
		return () => cancelAnimationFrame(e);
	}, []), Pe(() => {
		let e = u.current;
		if (e) {
			v.current = v.current || {
				transitionDuration: e.style.transitionDuration,
				animationName: e.style.animationName
			}, e.style.transitionDuration = "0s", e.style.animationName = "none";
			let t = e.getBoundingClientRect();
			f.current = t.height, m.current = t.width, _.current || (e.style.transitionDuration = v.current.transitionDuration, e.style.animationName = v.current.animationName), l(r);
		}
	}, [s.open, r]), /* @__PURE__ */ (0, j.jsx)(C.div, {
		"data-state": Tt(s.open),
		"data-disabled": s.disabled ? "" : void 0,
		id: s.contentId,
		hidden: !g,
		...o,
		ref: d,
		style: {
			"--radix-collapsible-content-height": p ? `${p}px` : void 0,
			"--radix-collapsible-content-width": h ? `${h}px` : void 0,
			...e.style
		},
		children: g && a
	});
});
function Tt(e) {
	return e ? "open" : "closed";
}
var Et = yt, Dt = xt, Ot = Ct, N = "Accordion", kt = [
	"Home",
	"End",
	"ArrowDown",
	"ArrowUp",
	"ArrowLeft",
	"ArrowRight"
], [P, At, jt] = Ee(N), [F, Mt] = We(N, [jt, gt]), Nt = gt(), Pt = O.forwardRef((e, t) => {
	let { type: n, ...r } = e, i = r, a = r;
	return /* @__PURE__ */ (0, j.jsx)(P.Provider, {
		scope: e.__scopeAccordion,
		children: n === "multiple" ? /* @__PURE__ */ (0, j.jsx)(Bt, {
			...a,
			ref: t
		}) : /* @__PURE__ */ (0, j.jsx)(zt, {
			...i,
			ref: t
		})
	});
});
Pt.displayName = N;
var [Ft, It] = F(N), [Lt, Rt] = F(N, { collapsible: !1 }), zt = O.forwardRef((e, t) => {
	let { value: n, defaultValue: r, onValueChange: i = () => {}, collapsible: a = !1, ...o } = e, [s, c] = w({
		prop: n,
		defaultProp: r ?? "",
		onChange: i,
		caller: N
	});
	return /* @__PURE__ */ (0, j.jsx)(Ft, {
		scope: e.__scopeAccordion,
		value: O.useMemo(() => s ? [s] : [], [s]),
		onItemOpen: c,
		onItemClose: O.useCallback(() => a && c(""), [a, c]),
		children: /* @__PURE__ */ (0, j.jsx)(Lt, {
			scope: e.__scopeAccordion,
			collapsible: a,
			children: /* @__PURE__ */ (0, j.jsx)(Ht, {
				...o,
				ref: t
			})
		})
	});
}), Bt = O.forwardRef((e, t) => {
	let { value: n, defaultValue: r, onValueChange: i = () => {}, ...a } = e, [o, s] = w({
		prop: n,
		defaultProp: r ?? [],
		onChange: i,
		caller: N
	}), c = O.useCallback((e) => s((t = []) => [...t, e]), [s]), l = O.useCallback((e) => s((t = []) => t.filter((t) => t !== e)), [s]);
	return /* @__PURE__ */ (0, j.jsx)(Ft, {
		scope: e.__scopeAccordion,
		value: o,
		onItemOpen: c,
		onItemClose: l,
		children: /* @__PURE__ */ (0, j.jsx)(Lt, {
			scope: e.__scopeAccordion,
			collapsible: !0,
			children: /* @__PURE__ */ (0, j.jsx)(Ht, {
				...a,
				ref: t
			})
		})
	});
}), [Vt, I] = F(N), Ht = O.forwardRef((e, t) => {
	let { __scopeAccordion: n, disabled: r, dir: a, orientation: o = "vertical", ...s } = e, c = O.useRef(null), l = i(c, t), u = At(n), d = Te(a) === "ltr", f = S(e.onKeyDown, (e) => {
		if (!kt.includes(e.key)) return;
		let t = e.target, n = u().filter((e) => !e.ref.current?.disabled), r = n.findIndex((e) => e.ref.current === t), i = n.length;
		if (r === -1) return;
		e.preventDefault();
		let a = r, s = i - 1, c = () => {
			a = r + 1, a > s && (a = 0);
		}, l = () => {
			a = r - 1, a < 0 && (a = s);
		};
		switch (e.key) {
			case "Home":
				a = 0;
				break;
			case "End":
				a = s;
				break;
			case "ArrowRight":
				o === "horizontal" && (d ? c() : l());
				break;
			case "ArrowDown":
				o === "vertical" && c();
				break;
			case "ArrowLeft":
				o === "horizontal" && (d ? l() : c());
				break;
			case "ArrowUp": o === "vertical" && l();
		}
		n[a % i].ref.current?.focus();
	});
	return /* @__PURE__ */ (0, j.jsx)(Vt, {
		scope: n,
		disabled: r,
		direction: a,
		orientation: o,
		children: /* @__PURE__ */ (0, j.jsx)(P.Slot, {
			scope: n,
			children: /* @__PURE__ */ (0, j.jsx)(C.div, {
				...s,
				"data-orientation": o,
				ref: l,
				onKeyDown: r ? void 0 : f
			})
		})
	});
}), L = "AccordionItem", [Ut, R] = F(L), Wt = O.forwardRef((e, t) => {
	let { __scopeAccordion: n, value: r, ...i } = e, a = I(L, n), o = It(L, n), s = Nt(n), c = Ge(), l = r && o.value.includes(r) || !1, u = a.disabled || e.disabled;
	return /* @__PURE__ */ (0, j.jsx)(Ut, {
		scope: n,
		open: l,
		disabled: u,
		triggerId: c,
		children: /* @__PURE__ */ (0, j.jsx)(Et, {
			"data-orientation": a.orientation,
			"data-state": Zt(l),
			...s,
			...i,
			ref: t,
			disabled: u,
			open: l,
			onOpenChange: (e) => {
				e ? o.onItemOpen(r) : o.onItemClose(r);
			}
		})
	});
});
Wt.displayName = L;
var Gt = "AccordionHeader", Kt = O.forwardRef((e, t) => {
	let { __scopeAccordion: n, ...r } = e, i = I(N, n), a = R(Gt, n);
	return /* @__PURE__ */ (0, j.jsx)(C.h3, {
		"data-orientation": i.orientation,
		"data-state": Zt(a.open),
		"data-disabled": a.disabled ? "" : void 0,
		...r,
		ref: t
	});
});
Kt.displayName = Gt;
var qt = "AccordionTrigger", Jt = O.forwardRef((e, t) => {
	let { __scopeAccordion: n, ...r } = e, i = I(N, n), a = R(qt, n), o = Rt(qt, n), s = Nt(n);
	return /* @__PURE__ */ (0, j.jsx)(P.ItemSlot, {
		scope: n,
		children: /* @__PURE__ */ (0, j.jsx)(Dt, {
			"aria-disabled": a.open && !o.collapsible || void 0,
			"data-orientation": i.orientation,
			id: a.triggerId,
			...s,
			...r,
			ref: t
		})
	});
});
Jt.displayName = qt;
var Yt = "AccordionContent", Xt = O.forwardRef((e, t) => {
	let { __scopeAccordion: n, ...r } = e, i = I(N, n), a = R(Yt, n), o = Nt(n);
	return /* @__PURE__ */ (0, j.jsx)(Ot, {
		role: "region",
		"aria-labelledby": a.triggerId,
		"data-orientation": i.orientation,
		...o,
		...r,
		ref: t,
		style: {
			"--radix-accordion-content-height": "var(--radix-collapsible-content-height)",
			"--radix-accordion-content-width": "var(--radix-collapsible-content-width)",
			...e.style
		}
	});
});
Xt.displayName = Yt;
function Zt(e) {
	return e ? "open" : "closed";
}
var Qt = Pt, $t = Wt, en = Kt, tn = Jt, nn = Xt, z = "Popover", [rn, an] = We(z, [v]), B = v(), [on, V] = rn(z), sn = (e) => {
	let { __scopePopover: t, children: n, open: r, defaultOpen: i, onOpenChange: a, modal: o = !1 } = e, s = B(t), c = O.useRef(null), [l, u] = O.useState(!1), [d, f] = w({
		prop: r,
		defaultProp: i ?? !1,
		onChange: a,
		caller: z
	});
	return /* @__PURE__ */ (0, j.jsx)(te, {
		...s,
		children: /* @__PURE__ */ (0, j.jsx)(on, {
			scope: t,
			contentId: Ge(),
			triggerRef: c,
			open: d,
			onOpenChange: f,
			onOpenToggle: O.useCallback(() => f((e) => !e), [f]),
			hasCustomAnchor: l,
			onCustomAnchorAdd: O.useCallback(() => u(!0), []),
			onCustomAnchorRemove: O.useCallback(() => u(!1), []),
			modal: o,
			children: n
		})
	});
};
sn.displayName = z;
var cn = "PopoverAnchor", ln = O.forwardRef((e, t) => {
	let { __scopePopover: n, ...r } = e, i = V(cn, n), a = B(n), { onCustomAnchorAdd: o, onCustomAnchorRemove: s } = i;
	return O.useEffect(() => (o(), () => s()), [o, s]), /* @__PURE__ */ (0, j.jsx)(x, {
		...a,
		...r,
		ref: t
	});
});
ln.displayName = cn;
var un = "PopoverTrigger", dn = O.forwardRef((e, t) => {
	let { __scopePopover: n, ...r } = e, a = V(un, n), o = B(n), s = i(t, a.triggerRef), c = /* @__PURE__ */ (0, j.jsx)(C.button, {
		type: "button",
		"aria-haspopup": "dialog",
		"aria-expanded": a.open,
		"aria-controls": a.contentId,
		"data-state": wn(a.open),
		...r,
		ref: s,
		onClick: S(e.onClick, a.onOpenToggle)
	});
	return a.hasCustomAnchor ? c : /* @__PURE__ */ (0, j.jsx)(x, {
		asChild: !0,
		...o,
		children: c
	});
});
dn.displayName = un;
var H = "PopoverPortal", [fn, pn] = rn(H, { forceMount: void 0 }), mn = (e) => {
	let { __scopePopover: t, forceMount: n, children: r, container: i } = e, a = V(H, t);
	return /* @__PURE__ */ (0, j.jsx)(fn, {
		scope: t,
		forceMount: n,
		children: /* @__PURE__ */ (0, j.jsx)(Le, {
			present: n || a.open,
			children: /* @__PURE__ */ (0, j.jsx)(He, {
				asChild: !0,
				container: i,
				children: r
			})
		})
	});
};
mn.displayName = H;
var U = "PopoverContent", hn = O.forwardRef((e, t) => {
	let n = pn(U, e.__scopePopover), { forceMount: r = n.forceMount, ...i } = e, a = V(U, e.__scopePopover);
	return /* @__PURE__ */ (0, j.jsx)(Le, {
		present: r || a.open,
		children: a.modal ? /* @__PURE__ */ (0, j.jsx)(_n, {
			...i,
			ref: t
		}) : /* @__PURE__ */ (0, j.jsx)(vn, {
			...i,
			ref: t
		})
	});
});
hn.displayName = U;
var gn = s("PopoverContent.RemoveScroll"), _n = O.forwardRef((e, t) => {
	let n = V(U, e.__scopePopover), r = O.useRef(null), a = i(t, r), o = O.useRef(!1);
	return O.useEffect(() => {
		let e = r.current;
		if (e) return Be(e);
	}, []), /* @__PURE__ */ (0, j.jsx)(Ue, {
		as: gn,
		allowPinchZoom: !0,
		children: /* @__PURE__ */ (0, j.jsx)(yn, {
			...e,
			ref: a,
			trapFocus: n.open,
			disableOutsidePointerEvents: !0,
			onCloseAutoFocus: S(e.onCloseAutoFocus, (e) => {
				e.preventDefault(), o.current || n.triggerRef.current?.focus();
			}),
			onPointerDownOutside: S(e.onPointerDownOutside, (e) => {
				let t = e.detail.originalEvent, n = t.button === 0 && t.ctrlKey === !0, r = t.button === 2 || n;
				o.current = r;
			}, { checkForDefaultPrevented: !1 }),
			onFocusOutside: S(e.onFocusOutside, (e) => e.preventDefault(), { checkForDefaultPrevented: !1 })
		})
	});
}), vn = O.forwardRef((e, t) => {
	let n = V(U, e.__scopePopover), r = O.useRef(!1), i = O.useRef(!1);
	return /* @__PURE__ */ (0, j.jsx)(yn, {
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
}), yn = O.forwardRef((e, t) => {
	let { __scopePopover: n, trapFocus: r, onOpenAutoFocus: i, onCloseAutoFocus: a, disableOutsidePointerEvents: o, onEscapeKeyDown: s, onPointerDownOutside: c, onFocusOutside: l, onInteractOutside: u, ...d } = e, f = V(U, n), p = B(n);
	return Re(), /* @__PURE__ */ (0, j.jsx)(Ve, {
		asChild: !0,
		loop: !0,
		trapped: r,
		onMountAutoFocus: i,
		onUnmountAutoFocus: a,
		children: /* @__PURE__ */ (0, j.jsx)(ze, {
			asChild: !0,
			disableOutsidePointerEvents: o,
			onInteractOutside: u,
			onEscapeKeyDown: s,
			onPointerDownOutside: c,
			onFocusOutside: l,
			onDismiss: () => f.onOpenChange(!1),
			children: /* @__PURE__ */ (0, j.jsx)(b, {
				"data-state": wn(f.open),
				role: "dialog",
				id: f.contentId,
				...p,
				...d,
				ref: t,
				style: {
					...d.style,
					"--radix-popover-content-transform-origin": "var(--radix-popper-transform-origin)",
					"--radix-popover-content-available-width": "var(--radix-popper-available-width)",
					"--radix-popover-content-available-height": "var(--radix-popper-available-height)",
					"--radix-popover-trigger-width": "var(--radix-popper-anchor-width)",
					"--radix-popover-trigger-height": "var(--radix-popper-anchor-height)"
				}
			})
		})
	});
}), bn = "PopoverClose", xn = O.forwardRef((e, t) => {
	let { __scopePopover: n, ...r } = e, i = V(bn, n);
	return /* @__PURE__ */ (0, j.jsx)(C.button, {
		type: "button",
		...r,
		ref: t,
		onClick: S(e.onClick, () => i.onOpenChange(!1))
	});
});
xn.displayName = bn;
var Sn = "PopoverArrow", Cn = O.forwardRef((e, t) => {
	let { __scopePopover: n, ...r } = e, i = B(n);
	return /* @__PURE__ */ (0, j.jsx)(_, {
		...i,
		...r,
		ref: t
	});
});
Cn.displayName = Sn;
function wn(e) {
	return e ? "open" : "closed";
}
var Tn = sn, En = ln, Dn = dn, On = mn, kn = hn, An = xn, jn = (e) => {
	let t = (0, k.c)(16), n, r, i;
	t[0] === e ? (n = t[1], r = t[2], i = t[3]) : ({href: r, children: n, ...i} = e, t[0] = e, t[1] = n, t[2] = r, t[3] = i);
	let a = (0, O.useRef)(null), o;
	t[4] === r ? o = t[5] : (o = () => {
		let e = new URL(globalThis.location.href);
		e.hash = r, globalThis.history.pushState({}, "", e.toString()), globalThis.dispatchEvent(new HashChangeEvent("hashchange"));
		let t = r.slice(1), n = document.getElementById(t);
		n && n.scrollIntoView({
			behavior: "smooth",
			block: "start"
		});
	}, t[4] = r, t[5] = o);
	let s = o, c;
	t[6] === s ? c = t[7] : (c = { onPress: () => {
		s();
	} }, t[6] = s, t[7] = c);
	let { pressProps: l } = Oe(c), u;
	t[8] === s ? u = t[9] : (u = (e) => {
		e.preventDefault(), s();
	}, t[8] = s, t[9] = u);
	let d = u, f;
	return t[10] !== n || t[11] !== d || t[12] !== r || t[13] !== l || t[14] !== i ? (f = /* @__PURE__ */ (0, j.jsx)("a", {
		ref: a,
		href: r,
		...l,
		onClick: d,
		...i,
		children: n
	}), t[10] = n, t[11] = d, t[12] = r, t[13] = l, t[14] = i, t[15] = f) : f = t[15], f;
}, Mn = Tn, Nn = Dn, Pn = Ie(On), Fn = An, In = Fe(kn), Ln = O.forwardRef((e, t) => {
	let n = (0, k.c)(22), i, a, o, s, c, l;
	n[0] === e ? (i = n[1], a = n[2], o = n[3], s = n[4], c = n[5], l = n[6]) : ({className: i, align: o, sideOffset: s, portal: c, scrollable: l, ...a} = e, n[0] = e, n[1] = i, n[2] = a, n[3] = o, n[4] = s, n[5] = c, n[6] = l);
	let u = o === void 0 ? "center" : o, d = s === void 0 ? 4 : s, f = c === void 0 || c, p = l !== void 0 && l, m = p && "overflow-auto", h;
	n[7] !== i || n[8] !== m ? (h = r("z-50 w-72 rounded-md border bg-popover p-4 text-popover-foreground shadow-md outline-hidden animate-in data-[side=bottom]:slide-in-from-top-2 data-[side=left]:slide-in-from-right-2 data-[side=right]:slide-in-from-left-2 data-[side=top]:slide-in-from-bottom-2", i, m), n[7] = i, n[8] = m, n[9] = h) : h = n[9];
	let g = p ? `calc(var(--radix-popover-content-available-height) - ${Me}px)` : void 0, _;
	n[10] !== a.style || n[11] !== g ? (_ = {
		...a.style,
		maxHeight: g
	}, n[10] = a.style, n[11] = g, n[12] = _) : _ = n[12];
	let v;
	n[13] !== u || n[14] !== a || n[15] !== t || n[16] !== d || n[17] !== h || n[18] !== _ ? (v = /* @__PURE__ */ (0, j.jsx)(Ne, { children: /* @__PURE__ */ (0, j.jsx)(In, {
		ref: t,
		align: u,
		sideOffset: d,
		className: h,
		style: _,
		...a
	}) }), n[13] = u, n[14] = a, n[15] = t, n[16] = d, n[17] = h, n[18] = _, n[19] = v) : v = n[19];
	let y = v;
	if (f) {
		let e;
		return n[20] === y ? e = n[21] : (e = /* @__PURE__ */ (0, j.jsx)(Pn, { children: y }), n[20] = y, n[21] = e), e;
	}
	return y;
});
Ln.displayName = kn.displayName;
//#endregion
//#region src/core/documentation/doc-lookup.ts
async function Rn(e) {
	let t = ve().inOrderIds.at(0);
	if (t) try {
		let n = await le.request({
			document: e,
			cellId: t
		});
		if (!n || n.options.length === 0) return;
		let r = e.split(".").pop() ?? e, i = n.options[0], a = n.options.find((e) => e.name === r) ?? i;
		a?.completion_info && E.set(pe, { documentation: a.completion_info });
	} catch (t) {
		n.debug(`Doc lookup failed for "${e}"`, t);
	}
}
//#endregion
//#region src/core/documentation/DocHoverTarget.tsx
var zn = (e) => {
	let t = (0, k.c)(8), { qualifiedName: n, children: r } = e, i;
	t[0] === n ? i = t[1] : (i = () => {
		Rn(n);
	}, t[0] = n, t[1] = i);
	let a = De(i, 100), o;
	t[2] === a ? o = t[3] : (o = () => a.cancel(), t[2] = a, t[3] = o);
	let s;
	return t[4] !== r || t[5] !== a || t[6] !== o ? (s = /* @__PURE__ */ (0, j.jsx)("span", {
		onMouseEnter: a,
		onMouseLeave: o,
		children: r
	}), t[4] = r, t[5] = a, t[6] = o, t[7] = s) : s = t[7], s;
}, Bn = qe(!1);
//#endregion
//#region src/core/static/export-context.ts
function Vn(e) {
	if (typeof e != "object" || !e) return !1;
	let t = e;
	return !(t.trusted !== !0 || t.notebookCode !== void 0 && typeof t.notebookCode != "string");
}
function Hn() {
	let e = window?.__MARIMO_EXPORT_CONTEXT__;
	return Vn(e) ? e : void 0;
}
function W() {
	return Hn()?.trusted === !0;
}
function Un() {
	if (E.get(Bn) || W() || E.get(D)) return !0;
	try {
		if (ke() === "read") return !0;
	} catch {}
	return !1;
}
//#endregion
//#region src/plugins/core/sanitize.ts
var Wn = qe((e) => {
	let t = e(Bn), n = e(D);
	if (t || n || W()) return !1;
	let r = !0;
	try {
		r = ke() === "read";
	} catch {
		return !0;
	}
	return !r;
});
function Gn() {
	return T(Wn);
}
//#endregion
//#region src/plugins/core/RenderHTML.tsx
var Kn = [], qn = (e) => {
	if (e instanceof A.Element && !/^[A-Za-z][\w-]*$/.test(e.name)) return O.createElement(O.Fragment);
}, Jn = (e, t) => {
	if (t instanceof A.Element && t.name === "body") {
		if ((0, O.isValidElement)(e) && "props" in e) {
			let t = e.props.children;
			return /* @__PURE__ */ (0, j.jsx)(j.Fragment, { children: t });
		}
		return;
	}
}, Yn = (e, t) => {
	if (t instanceof A.Element && t.name === "html") {
		if ((0, O.isValidElement)(e) && "props" in e) {
			let t = e.props.children;
			return /* @__PURE__ */ (0, j.jsx)(j.Fragment, { children: t });
		}
		return;
	}
}, Xn = (e) => {
	if (e instanceof A.Element && e.attribs && e.name === "iframe") {
		let t = document.createElement("iframe");
		return Object.entries(e.attribs).forEach(([e, n]) => {
			e.startsWith("\"") && e.endsWith("\"") && (e = e.slice(1, -1)), t.setAttribute(e, n);
		}), /* @__PURE__ */ (0, j.jsx)("div", { dangerouslySetInnerHTML: { __html: t.outerHTML } });
	}
}, Zn = (e) => {
	if (e instanceof A.Element && e.name === "script") {
		let t = e.attribs.src;
		if (!t) return;
		if (!Un()) return n.warn(`[RenderHTML] refusing <script src> in untrusted context: ${t}`), /* @__PURE__ */ (0, j.jsx)(j.Fragment, {});
		if (![...document.querySelectorAll("script[src]")].some((e) => e.getAttribute("src") === t)) {
			let e = document.createElement("script");
			e.src = t, document.head.append(e);
		}
		return /* @__PURE__ */ (0, j.jsx)(j.Fragment, {});
	}
}, Qn = (e, t) => {
	if (t instanceof A.Element && t.name === "a") {
		let n = t.attribs.href;
		if (n?.startsWith("#") && !n.startsWith("#code/")) {
			let r = null;
			return (0, O.isValidElement)(e) && "props" in e && (r = e.props.children), /* @__PURE__ */ (0, j.jsx)(jn, {
				href: n,
				...t.attribs,
				children: r
			});
		}
	}
}, $n = (e, t, n) => {
	if (t instanceof A.Element && t.name === "div" && t.attribs?.class?.includes("codehilite")) return /* @__PURE__ */ (0, j.jsx)(ir, { children: e }, n);
}, er = (e, t, n) => {
	if (!(t instanceof A.Element) || t.name !== "img") return;
	let r = t.attribs?.src;
	if (!(!r || !(0, O.isValidElement)(e)) && !/^data:/i.test(r)) return (0, O.cloneElement)(e, { key: `${r}-${n}` });
}, tr = (e, t, n) => {
	if (!(t instanceof A.Element) || t.name !== "input" || t.attribs?.type !== "checkbox" || !(0, O.isValidElement)(e)) return;
	let r = "checked" in t.attribs;
	return (0, O.cloneElement)(e, { key: `checkbox-${n}-${r}` });
}, nr = (e, t) => {
	if (t instanceof A.Element && t.attribs?.["data-marimo-doc"]) {
		let n = t.attribs["data-marimo-doc"];
		return /* @__PURE__ */ (0, j.jsx)(zn, {
			qualifiedName: n,
			children: e
		});
	}
}, rr = (e, t) => {
	if (t instanceof A.Element && t.attribs?.["data-tooltip"]) {
		if ((t.name?.toLowerCase() ?? "").startsWith("marimo-")) return;
		let n = t.attribs["data-tooltip"].replace(/^[\r\n]+|[\r\n]+$/g, "");
		return /* @__PURE__ */ (0, j.jsx)(ee, {
			content: n.includes("\n") ? /* @__PURE__ */ (0, j.jsx)("span", {
				className: "whitespace-pre-wrap",
				children: n.split(/\r?\n/).map((e, t) => /* @__PURE__ */ (0, j.jsxs)(O.Fragment, { children: [t > 0 && /* @__PURE__ */ (0, j.jsx)("br", {}), e] }, t))
			}) : n,
			children: e
		});
	}
}, ir = (e) => {
	let t = (0, k.c)(3), { children: n } = e, r = (0, O.useRef)(null), i;
	t[0] === Symbol.for("react.memo_cache_sentinel") ? (i = /* @__PURE__ */ (0, j.jsx)("div", {
		className: "absolute top-2 right-2 opacity-0 group-hover:opacity-100 transition-opacity",
		children: /* @__PURE__ */ (0, j.jsx)(d, {
			tooltip: !1,
			className: "p-1",
			value: () => {
				let e = r.current?.firstChild;
				return e && e.textContent || "";
			}
		})
	}), t[0] = i) : i = t[0];
	let a;
	return t[1] === n ? a = t[2] : (a = /* @__PURE__ */ (0, j.jsxs)("div", {
		className: "relative group codehilite-wrapper",
		ref: r,
		children: [n, i]
	}), t[1] = n, t[2] = a), a;
}, ar = ({ html: e, additionalReplacements: t = Kn, alwaysSanitizeHtml: n = !0 }) => /* @__PURE__ */ (0, j.jsx)(or, {
	html: e,
	alwaysSanitizeHtml: n,
	additionalReplacements: t
}), or = (e) => {
	let t = (0, k.c)(5), { html: n, additionalReplacements: r, alwaysSanitizeHtml: i } = e, a = r === void 0 ? Kn : r, o = Gn(), s;
	bb0: {
		if (i || o) {
			let e;
			t[0] === n ? e = t[1] : (e = re(n), t[0] = n, t[1] = e), s = e;
			break bb0;
		}
		s = n;
	}
	let c = s, l;
	return t[2] !== a || t[3] !== c ? (l = sr({
		html: c,
		additionalReplacements: a
	}), t[2] = a, t[3] = c, t[4] = l) : l = t[4], l;
};
function sr({ html: e, additionalReplacements: t = Kn }) {
	let n = [
		qn,
		Xn,
		Zn,
		...t
	], r = [
		$n,
		Qn,
		nr,
		rr,
		Jn,
		Yn
	], i = [er, tr];
	return ut(e, {
		replace: (e, t) => {
			for (let r of n) {
				let n = r(e, t);
				if (n) return n;
			}
			return e;
		},
		transform: (e, t, n) => {
			let a = e;
			for (let e of r) {
				let r = e(a, t, n);
				if (r) {
					a = r;
					break;
				}
			}
			for (let e of i) {
				let r = e(a, t, n);
				r && (a = r);
			}
			return a;
		}
	});
}
//#endregion
//#region src/utils/json/base64.ts
function cr(e, t) {
	return `data:${t};base64,${e}`;
}
function lr(e) {
	return e.startsWith("data:") && e.includes(";base64,");
}
function ur(e) {
	return e.split(",")[1];
}
function dr(e) {
	let t = globalThis.atob(e), n = t.length, r = new Uint8Array(n);
	for (let e = 0; e < n; e++) r[e] = t.charCodeAt(e);
	return r;
}
var fr = Uint8Array.fromBase64 ?? dr;
function pr(e) {
	let t = fr(e);
	return new DataView(t.buffer);
}
function mr(e) {
	let t = "", n = e.length;
	for (let r = 0; r < n; r++) t += String.fromCharCode(e[r]);
	return globalThis.btoa(t);
}
var hr = "toBase64" in Uint8Array.prototype ? (e) => e.toBase64() : mr;
function gr(e) {
	return hr(new Uint8Array(e.buffer, e.byteOffset, e.byteLength));
}
function _r(e) {
	return (e.buffers ?? []).map(pr);
}
//#endregion
//#region ../node_modules/.pnpm/@radix-ui+react-icons@1.3.2_react@19.2.8/node_modules/@radix-ui/react-icons/dist/react-icons.esm.js
function G(e, t) {
	if (e == null) return {};
	var n = {}, r = Object.keys(e), i, a;
	for (a = 0; a < r.length; a++) i = r[a], !(t.indexOf(i) >= 0) && (n[i] = e[i]);
	return n;
}
var vr = ["color"], yr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, vr);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M0.25 1C0.25 0.585786 0.585786 0.25 1 0.25H14C14.4142 0.25 14.75 0.585786 14.75 1V14C14.75 14.4142 14.4142 14.75 14 14.75H1C0.585786 14.75 0.25 14.4142 0.25 14V1ZM1.75 1.75V13.25H13.25V1.75H1.75Z",
		fill: r,
		fillRule: "evenodd",
		clipRule: "evenodd"
	}), (0, O.createElement)("rect", {
		x: "7",
		y: "5",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "7",
		y: "3",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "7",
		y: "7",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "5",
		y: "7",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "3",
		y: "7",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "9",
		y: "7",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "11",
		y: "7",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "7",
		y: "9",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}), (0, O.createElement)("rect", {
		x: "7",
		y: "11",
		width: "1",
		height: "1",
		rx: ".5",
		fill: r
	}));
}), br = ["color"], xr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, br);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M12.5 3L2.5 3.00002C1.67157 3.00002 1 3.6716 1 4.50002V9.50003C1 10.3285 1.67157 11 2.5 11H7.50003C7.63264 11 7.75982 11.0527 7.85358 11.1465L10 13.2929V11.5C10 11.2239 10.2239 11 10.5 11H12.5C13.3284 11 14 10.3285 14 9.50003V4.5C14 3.67157 13.3284 3 12.5 3ZM2.49999 2.00002L12.5 2C13.8807 2 15 3.11929 15 4.5V9.50003C15 10.8807 13.8807 12 12.5 12H11V14.5C11 14.7022 10.8782 14.8845 10.6913 14.9619C10.5045 15.0393 10.2894 14.9965 10.1464 14.8536L7.29292 12H2.5C1.11929 12 0 10.8807 0 9.50003V4.50002C0 3.11931 1.11928 2.00003 2.49999 2.00002Z",
		fill: r,
		fillRule: "evenodd",
		clipRule: "evenodd"
	}));
}), Sr = ["color"], Cr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, Sr);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M11.4669 3.72684C11.7558 3.91574 11.8369 4.30308 11.648 4.59198L7.39799 11.092C7.29783 11.2452 7.13556 11.3467 6.95402 11.3699C6.77247 11.3931 6.58989 11.3355 6.45446 11.2124L3.70446 8.71241C3.44905 8.48022 3.43023 8.08494 3.66242 7.82953C3.89461 7.57412 4.28989 7.55529 4.5453 7.78749L6.75292 9.79441L10.6018 3.90792C10.7907 3.61902 11.178 3.53795 11.4669 3.72684Z",
		fill: r,
		fillRule: "evenodd",
		clipRule: "evenodd"
	}));
}), wr = ["color"], Tr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, wr);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M3.13523 6.15803C3.3241 5.95657 3.64052 5.94637 3.84197 6.13523L7.5 9.56464L11.158 6.13523C11.3595 5.94637 11.6759 5.95657 11.8648 6.15803C12.0536 6.35949 12.0434 6.67591 11.842 6.86477L7.84197 10.6148C7.64964 10.7951 7.35036 10.7951 7.15803 10.6148L3.15803 6.86477C2.95657 6.67591 2.94637 6.35949 3.13523 6.15803Z",
		fill: r,
		fillRule: "evenodd",
		clipRule: "evenodd"
	}));
}), Er = ["color"], Dr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, Er);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M6.1584 3.13508C6.35985 2.94621 6.67627 2.95642 6.86514 3.15788L10.6151 7.15788C10.7954 7.3502 10.7954 7.64949 10.6151 7.84182L6.86514 11.8418C6.67627 12.0433 6.35985 12.0535 6.1584 11.8646C5.95694 11.6757 5.94673 11.3593 6.1356 11.1579L9.565 7.49985L6.1356 3.84182C5.94673 3.64036 5.95694 3.32394 6.1584 3.13508Z",
		fill: r,
		fillRule: "evenodd",
		clipRule: "evenodd"
	}));
}), Or = ["color"], kr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, Or);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M9.875 7.5C9.875 8.81168 8.81168 9.875 7.5 9.875C6.18832 9.875 5.125 8.81168 5.125 7.5C5.125 6.18832 6.18832 5.125 7.5 5.125C8.81168 5.125 9.875 6.18832 9.875 7.5Z",
		fill: r
	}));
}), Ar = ["color"], jr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, Ar);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M2.05005 13.5C2.05005 13.7485 2.25152 13.95 2.50005 13.95C2.74858 13.95 2.95005 13.7485 2.95005 13.5L2.95005 1.49995C2.95005 1.25142 2.74858 1.04995 2.50005 1.04995C2.25152 1.04995 2.05005 1.25142 2.05005 1.49995L2.05005 13.5ZM8.4317 11.0681C8.60743 11.2439 8.89236 11.2439 9.06809 11.0681C9.24383 10.8924 9.24383 10.6075 9.06809 10.4317L6.58629 7.94993L14.5 7.94993C14.7485 7.94993 14.95 7.74846 14.95 7.49993C14.95 7.2514 14.7485 7.04993 14.5 7.04993L6.58629 7.04993L9.06809 4.56813C9.24383 4.39239 9.24383 4.10746 9.06809 3.93173C8.89236 3.75599 8.60743 3.75599 8.4317 3.93173L5.1817 7.18173C5.00596 7.35746 5.00596 7.64239 5.1817 7.81812L8.4317 11.0681Z",
		fill: r,
		fillRule: "evenodd",
		clipRule: "evenodd"
	}));
}), Mr = ["color"], Nr = /*#__PURE__*/ (0, O.forwardRef)(function(e, t) {
	var n = e.color, r = n === void 0 ? "currentColor" : n, i = G(e, Mr);
	return (0, O.createElement)("svg", Object.assign({
		width: "15",
		height: "15",
		viewBox: "0 0 15 15",
		fill: "none",
		xmlns: "http://www.w3.org/2000/svg"
	}, i, { ref: t }), (0, O.createElement)("path", {
		d: "M12.95 1.50005C12.95 1.25152 12.7485 1.05005 12.5 1.05005C12.2514 1.05005 12.05 1.25152 12.05 1.50005L12.05 13.5C12.05 13.7486 12.2514 13.95 12.5 13.95C12.7485 13.95 12.95 13.7486 12.95 13.5L12.95 1.50005ZM6.5683 3.93188C6.39257 3.75614 6.10764 3.75614 5.93191 3.93188C5.75617 4.10761 5.75617 4.39254 5.93191 4.56827L8.41371 7.05007L0.499984 7.05007C0.251456 7.05007 0.0499847 7.25155 0.0499847 7.50007C0.0499846 7.7486 0.251457 7.95007 0.499984 7.95007L8.41371 7.95007L5.93191 10.4319C5.75617 10.6076 5.75617 10.8925 5.93191 11.0683C6.10764 11.244 6.39257 11.244 6.56831 11.0683L9.8183 7.81827C9.99404 7.64254 9.99404 7.35761 9.8183 7.18188L6.5683 3.93188Z",
		fill: r,
		fillRule: "evenodd",
		clipRule: "evenodd"
	}));
}), Pr = Qt, Fr = O.forwardRef((e, t) => {
	let n = (0, k.c)(9), i, a;
	n[0] === e ? (i = n[1], a = n[2]) : ({className: i, ...a} = e, n[0] = e, n[1] = i, n[2] = a);
	let o;
	n[3] === i ? o = n[4] : (o = r("border-b", i), n[3] = i, n[4] = o);
	let s;
	return n[5] !== a || n[6] !== t || n[7] !== o ? (s = /* @__PURE__ */ (0, j.jsx)($t, {
		ref: t,
		className: o,
		...a
	}), n[5] = a, n[6] = t, n[7] = o, n[8] = s) : s = n[8], s;
});
Fr.displayName = "AccordionItem";
var Ir = O.forwardRef((e, t) => {
	let n = (0, k.c)(12), i, a, o;
	n[0] === e ? (i = n[1], a = n[2], o = n[3]) : ({className: a, children: i, ...o} = e, n[0] = e, n[1] = i, n[2] = a, n[3] = o);
	let s;
	n[4] === a ? s = n[5] : (s = r("flex flex-1 items-center justify-between py-4 font-medium transition-all hover:underline [&[data-state=open]>svg]:rotate-180 text-start", a), n[4] = a, n[5] = s);
	let c;
	n[6] === Symbol.for("react.memo_cache_sentinel") ? (c = /* @__PURE__ */ (0, j.jsx)(we, { className: "h-4 w-4 transition-transform duration-200" }), n[6] = c) : c = n[6];
	let l;
	return n[7] !== i || n[8] !== o || n[9] !== t || n[10] !== s ? (l = /* @__PURE__ */ (0, j.jsx)(en, {
		className: "flex",
		children: /* @__PURE__ */ (0, j.jsxs)(tn, {
			ref: t,
			className: s,
			...o,
			children: [i, c]
		})
	}), n[7] = i, n[8] = o, n[9] = t, n[10] = s, n[11] = l) : l = n[11], l;
});
Ir.displayName = tn.displayName;
var Lr = O.forwardRef((e, t) => {
	let n = (0, k.c)(17), i, a, o, s;
	n[0] === e ? (i = n[1], a = n[2], o = n[3], s = n[4]) : ({className: a, children: i, wrapperClassName: s, ...o} = e, n[0] = e, n[1] = i, n[2] = a, n[3] = o, n[4] = s);
	let c;
	n[5] === a ? c = n[6] : (c = r("overflow-hidden text-sm transition-all data-[state=closed]:animate-accordion-up data-[state=open]:animate-accordion-down", a), n[5] = a, n[6] = c);
	let l;
	n[7] === s ? l = n[8] : (l = r("pb-4 pt-0", s), n[7] = s, n[8] = l);
	let u;
	n[9] !== i || n[10] !== l ? (u = /* @__PURE__ */ (0, j.jsx)("div", {
		className: l,
		children: i
	}), n[9] = i, n[10] = l, n[11] = u) : u = n[11];
	let d;
	return n[12] !== o || n[13] !== t || n[14] !== c || n[15] !== u ? (d = /* @__PURE__ */ (0, j.jsx)(nn, {
		ref: t,
		className: c,
		...o,
		children: u
	}), n[12] = o, n[13] = t, n[14] = c, n[15] = u, n[16] = d) : d = n[16], d;
});
Lr.displayName = nn.displayName;
//#endregion
//#region src/utils/multi-map.ts
var Rr = /* @__PURE__ */ e(me(), 1), zr = class {
	map = /* @__PURE__ */ new Map();
	get(e) {
		return this.map.get(e) ?? [];
	}
	set(e, t) {
		this.map.set(e, t);
	}
	add(e, t) {
		this.map.has(e) ? this.map.get(e).push(t) : this.map.set(e, [t]);
	}
	has(e) {
		return this.map.has(e);
	}
	delete(e) {
		return this.map.delete(e);
	}
	clear() {
		this.map.clear();
	}
	keys() {
		return this.map.keys();
	}
	values() {
		return this.map.values();
	}
	entries() {
		return this.map.entries();
	}
	forEach(e) {
		this.map.forEach(e);
	}
	flatValues() {
		let e = [];
		for (let t of this.map.values()) e.push(...t);
		return e;
	}
	get size() {
		return this.map.size;
	}
};
//#endregion
//#region src/core/ai/context/registry.ts
function Br(e) {
	let t = e.indexOf("://");
	if (t !== -1) return e.slice(0, t);
}
var Vr = class {
	async getAttachments(e) {
		return [];
	}
	asURI(e) {
		return `${this.contextType}://${e}`;
	}
	parseContextIds(e) {
		let t = RegExp(`${this.mentionPrefix}([\\w-]+):\\/\\/([\\w./-]+)`, "g"), n = [...e.matchAll(t)], r = (e) => e.slice(1), i = n.filter(([, e]) => e === this.contextType).map(([e]) => r(e));
		return [...new Set(i)];
	}
	createBasicCompletion(e, t) {
		return {
			label: `${this.mentionPrefix}${e.uri.split("://")[1]}`,
			displayLabel: e.name,
			detail: t?.detail || e.description,
			boost: t?.boost || 1,
			type: t?.type || this.contextType,
			apply: `${this.mentionPrefix}${e.uri}`,
			section: t?.section || this.title
		};
	}
}, Hr = class {
	providers = /* @__PURE__ */ new Set();
	register(e) {
		return this.providers.add(e), this;
	}
	getProviders() {
		return this.providers;
	}
	getProvider(e) {
		return [...this.providers].find((t) => t.contextType === e);
	}
	getAllItems() {
		return [...this.providers].flatMap((e) => e.getItems());
	}
	parseAllContextIds(e) {
		return [...this.providers].flatMap((t) => t.parseContextIds(e));
	}
	findProviderForUri(e) {
		let t = Br(e);
		if (t) return [...this.providers].find((n) => n.contextType === t && n.getItems().some((t) => t.uri === e));
	}
	resolveItems(e) {
		if (e.length === 0) return [];
		let t = new zr();
		for (let n of e) {
			let e = Br(n);
			e && t.add(e, n);
		}
		let n = /* @__PURE__ */ new Map();
		for (let [e, r] of t.entries()) {
			let t = [...this.providers].filter((t) => t.contextType === e);
			for (let e of t) {
				let t = new Map(e.getItems().map((e) => [e.uri, e]));
				for (let e of r) {
					let r = t.get(e);
					r && n.set(e, r);
				}
			}
		}
		let r = [];
		for (let t of e) {
			let e = n.get(t);
			e && r.push(e);
		}
		return r;
	}
	getContextInfo(e) {
		return this.resolveItems(e);
	}
	formatContextForAI(e) {
		let t = this.resolveItems(e);
		return t.length === 0 ? "" : t.map((e) => this.findProviderForUri(e.uri)?.formatContext(e) || "").join("\n\n");
	}
	async getAttachmentsForContext(e) {
		let t = this.resolveItems(e);
		if (t.length === 0) return [];
		let r = new zr();
		for (let e of t) {
			let t = this.findProviderForUri(e.uri);
			t && r.add(t, e);
		}
		let i = [...r.entries()].map(async ([e, t]) => {
			try {
				return await e.getAttachments(t);
			} catch (e) {
				return n.error("Error getting attachments from provider", e), [];
			}
		});
		return (await Promise.all(i)).flat();
	}
};
ae([ue()], Hr.prototype, "getAllItems", null);
//#endregion
//#region src/core/ai/context/utils.ts
function Ur(e) {
	return e.replaceAll("<", "&lt;").replaceAll(">", "&gt;");
}
function Wr(e) {
	let { type: t, data: n, details: r } = e, i = `<${t}`;
	for (let [e, t] of Object.entries(n)) if (t !== void 0) {
		let n = Ur(typeof t == "object" && t ? JSON.stringify(t) : String(t));
		i += ` ${e}="${n}"`;
	}
	return i += ">", r && (i += Ur(r)), i += `</${t}>`, i;
}
//#endregion
//#region src/core/ai/context/providers/common.ts
var Gr = {
	LOCAL_TABLE: 7,
	REMOTE_TABLE: 5,
	HIGH: 4,
	MEDIUM: 3,
	CELL_OUTPUT: 2,
	LOW: 2
}, Kr = {
	ERROR: {
		name: "Error",
		rank: 1
	},
	TABLE: {
		name: "Table",
		rank: 2
	},
	DATA_SOURCES: {
		name: "Data Sources",
		rank: 3
	},
	VARIABLE: {
		name: "Variable",
		rank: 4
	},
	CELL_OUTPUT: {
		name: "Cell Output",
		rank: 5
	},
	FILE: {
		name: "File",
		rank: 6
	}
}, qr = "datasource", Jr = class extends Vr {
	title = "Datasource";
	mentionPrefix = "@";
	contextType = qr;
	connectionsMap;
	dataframes;
	constructor(e, t) {
		super(), this.connectionsMap = e, this.dataframes = [...t.values()].filter((e) => Se(e) === "dataframe");
	}
	getItems() {
		return [...this.connectionsMap.values()].map((e) => {
			let t = "Database schema.", n = { connection: e };
			return xe.has(e.name) && (n.tables = this.dataframes, t = "Database schema and the dataframes that can be queried"), e.databases.length === 0 && (n.tables?.length ?? 0) === 0 ? null : {
				uri: this.asURI(e.name),
				name: e.name,
				description: t,
				type: this.contextType,
				data: n
			};
		}).filter(Boolean);
	}
	formatContext(e) {
		let t = e.data, { name: n, display_name: r, source: i, ...a } = t.connection, o = a;
		return xe.has(n) || (o = {
			...a,
			engine_name: n
		}), Wr({
			type: this.contextType,
			data: {
				connection: o,
				tables: t.tables
			}
		});
	}
	formatCompletion(e) {
		let t = e.data, n = t.connection, r = t.tables, i = n.name;
		return xe.has(n.name) && (i = "In-Memory"), {
			label: `@${i}`,
			displayLabel: i,
			detail: ge(n.dialect),
			boost: Gr.MEDIUM,
			type: this.contextType,
			section: Kr.DATA_SOURCES,
			info: () => {
				let e = document.createElement("div");
				return e.classList.add("mo-cm-tooltip", "docs-documentation"), (0, Rr.createRoot)(e).render(_e(n, r)), e;
			}
		};
	}
};
function Yr(e, t) {
	let n = t.get(ye(e))?.code;
	if (!n || n.trim() === "") return null;
	let [r, i, a] = se.sql.transformIn(n), o = t.get(be).connectionsMap.get(a.engine);
	return o ? `@${qr}://${o.name}` : null;
}
function Xr(e, t) {
	let n = Yr(e, t);
	if (!n) return null;
	let r = t.get(be).connectionsMap, i = new Jr(r, t.get(de)), a = n.slice(1), o = i.getItems().find((e) => e.uri === a);
	return o ? i.formatContext(o) : null;
}
//#endregion
//#region src/core/cells/outputs.ts
var Zr = {}, Qr = {};
function $r(e) {
	let t = (0, k.c)(16), { mode: n } = T(Ae), { updateCellConfig: r } = he(), i;
	t[0] === e ? i = t[1] : (i = fe(ye(e), ti, Object.is), t[0] = e, t[1] = i);
	let a = T(i), o;
	t[2] !== e || t[3] !== a ? (o = () => Zr[e] ?? a, t[2] = e, t[3] = a, t[4] = o) : o = t[4];
	let [s, c] = (0, O.useState)(o), l, u;
	t[5] !== e || t[6] !== s ? (l = () => {
		Zr[e] = s;
	}, u = [e, s], t[5] = e, t[6] = s, t[7] = l, t[8] = u) : (l = t[7], u = t[8]), (0, O.useEffect)(l, u);
	let d = n === "edit", f = d ? a : s, p;
	t[9] !== e || t[10] !== d || t[11] !== r ? (p = (t) => {
		if (c(t), !d) return;
		let n = { expand_output: t };
		r({
			cellId: e,
			config: n
		}), ce().saveCellConfig({ configs: { [e]: n } }).catch(ei);
	}, t[9] = e, t[10] = d, t[11] = r, t[12] = p) : p = t[12];
	let m = Ke(p), h;
	return t[13] !== f || t[14] !== m ? (h = [f, m], t[13] = f, t[14] = m, t[15] = h) : h = t[15], h;
}
function ei(e) {
	n.error("Failed to save expand_output config", e);
}
function ti(e) {
	return e?.config.expand_output ?? !1;
}
function ni(e) {
	let t = (0, k.c)(6), [n, r] = (0, O.useState)(Qr[e] ?? !1), i, a;
	t[0] !== e || t[1] !== n ? (i = () => {
		Qr[e] = n;
	}, a = [e, n], t[0] = e, t[1] = n, t[2] = i, t[3] = a) : (i = t[2], a = t[3]), (0, O.useEffect)(i, a);
	let o;
	return t[4] === n ? o = t[5] : (o = [n, r], t[4] = n, t[5] = o), o;
}
function ri(e) {
	return e == null || e.data == null || e.data === "";
}
//#endregion
//#region src/plugins/impl/code/LazyAnyLanguageCodeMirror.tsx
var ii = (0, O.lazy)(() => import("./any-language-editor-CycIVIeP.js")), ai = [Ye.lineWrapping];
function oi(e, t) {
	return e ? e === "python" ? {
		language: e,
		code: t
	} : e === "sql" ? {
		language: "python",
		code: Ce.fromQuery(t)
	} : e === "markdown" ? {
		language: "python",
		code: ie.fromMarkdown(t)
	} : e === "shell" || e === "bash" ? {
		language: "python",
		code: `import subprocess\nsubprocess.run("${t}")`
	} : {
		language: "python",
		code: `_${e} = """\n${t}\n"""`
	} : {
		language: "python",
		code: t
	};
}
var si = (e) => {
	let t = (0, k.c)(9), { code: n, language: r } = e, { createNewCell: i } = he(), a = oe(), s = T(D), c;
	t[0] !== s || t[1] !== n || t[2] !== i || t[3] !== r || t[4] !== a ? (c = () => {
		let e = oi(r, n);
		r === "sql" && ne({
			autoInstantiate: s,
			createNewCell: i,
			fromCellId: a
		}), i({
			code: e.code,
			before: !1,
			cellId: a ?? "__end__"
		});
	}, t[0] = s, t[1] = n, t[2] = i, t[3] = r, t[4] = a, t[5] = c) : c = t[5];
	let l = c, u;
	t[6] === Symbol.for("react.memo_cache_sentinel") ? (u = /* @__PURE__ */ (0, j.jsx)(dt, { className: "ml-2 h-4 w-4" }), t[6] = u) : u = t[6];
	let d;
	return t[7] === l ? d = t[8] : (d = /* @__PURE__ */ (0, j.jsxs)(o, {
		size: "xs",
		variant: "outline",
		onClick: l,
		children: ["Add to Notebook", u]
	}), t[7] = l, t[8] = d), d;
}, ci = (e) => {
	let t = (0, k.c)(17), { code: n, language: r } = e, { theme: i } = Je(), [a, o] = (0, O.useState)(n);
	a !== n && o(n);
	let s;
	t[0] === a ? s = t[1] : (s = async () => {
		await u(a);
	}, t[0] = a, t[1] = s);
	let c = s, l = i === "dark" ? "dark" : "light", d;
	t[2] !== r || t[3] !== l || t[4] !== a ? (d = /* @__PURE__ */ (0, j.jsx)(O.Suspense, { children: /* @__PURE__ */ (0, j.jsx)(ii, {
		theme: l,
		language: r,
		hideUnsupportedLanguageErrors: !0,
		className: "cm border rounded overflow-hidden",
		extensions: ai,
		value: a,
		onChange: o
	}) }), t[2] = r, t[3] = l, t[4] = a, t[5] = d) : d = t[5];
	let f;
	t[6] === c ? f = t[7] : (f = /* @__PURE__ */ (0, j.jsx)(li, {
		size: "xs",
		variant: "outline",
		onClick: c,
		children: "Copy"
	}), t[6] = c, t[7] = f);
	let p;
	t[8] !== r || t[9] !== a ? (p = /* @__PURE__ */ (0, j.jsx)(si, {
		code: a,
		language: r
	}), t[8] = r, t[9] = a, t[10] = p) : p = t[10];
	let m;
	t[11] !== f || t[12] !== p ? (m = /* @__PURE__ */ (0, j.jsxs)("div", {
		className: "flex justify-end mt-2 space-x-2",
		children: [f, p]
	}), t[11] = f, t[12] = p, t[13] = m) : m = t[13];
	let h;
	return t[14] !== d || t[15] !== m ? (h = /* @__PURE__ */ (0, j.jsxs)("div", {
		className: "relative",
		children: [d, m]
	}), t[14] = d, t[15] = m, t[16] = h) : h = t[16], h;
}, li = (e) => {
	let t = (0, k.c)(9), n, r;
	t[0] === e ? (n = t[1], r = t[2]) : ({onClick: n, ...r} = e, t[0] = e, t[1] = n, t[2] = r);
	let [i, a] = (0, O.useState)(!1), s;
	t[3] === n ? s = t[4] : (s = (e) => {
		n?.(e), a(!0), setTimeout(() => a(!1), 1e3);
	}, t[3] = n, t[4] = s);
	let c = i ? "Copied" : "Copy", l;
	return t[5] !== r || t[6] !== s || t[7] !== c ? (l = /* @__PURE__ */ (0, j.jsx)(o, {
		...r,
		onClick: s,
		children: c
	}), t[5] = r, t[6] = s, t[7] = c, t[8] = l) : l = t[8], l;
}, ui = {
	...p,
	attributes: {
		...p.attributes,
		"*": [...p.attributes?.["*"] ?? [], "className"]
	}
}, di = Object.values({
	...g,
	sanitize: [h, ui]
}), fi = { code: ({ children: e, className: t }) => {
	let n = t?.replace("language-", "");
	if (n && typeof e == "string") {
		let t = e.trim();
		return /* @__PURE__ */ (0, j.jsxs)("div", { children: [/* @__PURE__ */ (0, j.jsx)("div", {
			className: "text-xs text-muted-foreground pl-1",
			children: n
		}), /* @__PURE__ */ (0, j.jsx)(ci, {
			code: t,
			language: n
		})] });
	}
	return /* @__PURE__ */ (0, j.jsx)("code", {
		className: t,
		children: e
	});
} }, pi, mi = () => {
	let { data: e } = Xe(async () => pi || (pi = { math: (await import("./dist-CcyKTBTF.js")).math }, pi), []);
	return e;
}, hi = (0, O.memo)((e) => {
	let t = (0, k.c)(3), { content: n } = e, r = mi(), i;
	return t[0] !== n || t[1] !== r ? (i = /* @__PURE__ */ (0, j.jsx)(f, {
		components: fi,
		plugins: r,
		rehypePlugins: di,
		className: "mo-markdown-renderer",
		children: n
	}), t[0] = n, t[1] = r, t[2] = i) : i = t[2], i;
});
hi.displayName = "MarkdownRenderer";
//#endregion
//#region src/components/icons/spinner.tsx
var gi = a("animate-spin", {
	variants: {
		centered: { true: "m-auto" },
		size: {
			small: "size-4",
			medium: "size-12",
			large: "size-20",
			xlarge: "size-20"
		}
	},
	defaultVariants: { size: "medium" }
}), _i = O.forwardRef((e, t) => {
	let n = (0, k.c)(13), i, a, o, s;
	if (n[0] !== e) {
		let { className: t, children: r, centered: c, size: l, ...u } = e;
		a = t, i = c, s = l, o = u, n[0] = e, n[1] = i, n[2] = a, n[3] = o, n[4] = s;
	} else i = n[1], a = n[2], o = n[3], s = n[4];
	let c;
	n[5] !== i || n[6] !== a || n[7] !== s ? (c = r(gi({
		centered: i,
		size: s
	}), a), n[5] = i, n[6] = a, n[7] = s, n[8] = c) : c = n[8];
	let l;
	return n[9] !== o || n[10] !== t || n[11] !== c ? (l = /* @__PURE__ */ (0, j.jsx)(ft, {
		ref: t,
		className: c,
		strokeWidth: 1.5,
		...o
	}), n[9] = o, n[10] = t, n[11] = c, n[12] = l) : l = n[12], l;
});
_i.displayName = "Spinner";
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/util.js
function vi(e, t) {
	if (e.match(/^[a-z]+:\/\//i)) return e;
	if (e.match(/^\/\//)) return window.location.protocol + e;
	if (e.match(/^[a-z]+:/i)) return e;
	let n = document.implementation.createHTMLDocument(), r = n.createElement("base"), i = n.createElement("a");
	return n.head.appendChild(r), n.body.appendChild(i), t && (r.href = t), i.href = e, i.href;
}
var yi = (() => {
	let e = 0, t = () => `0000${(Math.random() * 36 ** 4 << 0).toString(36)}`.slice(-4);
	return () => (e += 1, `u${t()}${e}`);
})();
function K(e) {
	let t = [];
	for (let n = 0, r = e.length; n < r; n++) t.push(e[n]);
	return t;
}
var q = null;
function bi(e = {}) {
	return q || (e.includeStyleProperties ? (q = e.includeStyleProperties, q) : (q = K(window.getComputedStyle(document.documentElement)), q));
}
function J(e, t) {
	let n = (e.ownerDocument.defaultView || window).getComputedStyle(e).getPropertyValue(t);
	return n ? parseFloat(n.replace("px", "")) : 0;
}
function xi(e) {
	let t = J(e, "border-left-width"), n = J(e, "border-right-width");
	return e.clientWidth + t + n;
}
function Si(e) {
	let t = J(e, "border-top-width"), n = J(e, "border-bottom-width");
	return e.clientHeight + t + n;
}
function Ci(e, t = {}) {
	return {
		width: t.width || xi(e),
		height: t.height || Si(e)
	};
}
function wi() {
	let e, t;
	try {
		t = process;
	} catch {}
	let n = t && t.env ? t.env.devicePixelRatio : null;
	return n && (e = parseInt(n, 10), Number.isNaN(e) && (e = 1)), e || window.devicePixelRatio || 1;
}
var Y = 16384;
function Ti(e) {
	(e.width > Y || e.height > Y) && (e.width > Y && e.height > Y ? e.width > e.height ? (e.height *= Y / e.width, e.width = Y) : (e.width *= Y / e.height, e.height = Y) : e.width > Y ? (e.height *= Y / e.width, e.width = Y) : (e.width *= Y / e.height, e.height = Y));
}
function X(e) {
	return new Promise((t, n) => {
		let r = new Image();
		r.onload = () => {
			r.decode().then(() => {
				requestAnimationFrame(() => t(r));
			});
		}, r.onerror = n, r.crossOrigin = "anonymous", r.decoding = "async", r.src = e;
	});
}
async function Ei(e) {
	return Promise.resolve().then(() => new XMLSerializer().serializeToString(e)).then(encodeURIComponent).then((e) => `data:image/svg+xml;charset=utf-8,${e}`);
}
async function Di(e, t, n) {
	let r = "http://www.w3.org/2000/svg", i = document.createElementNS(r, "svg"), a = document.createElementNS(r, "foreignObject");
	return i.setAttribute("width", `${t}`), i.setAttribute("height", `${n}`), i.setAttribute("viewBox", `0 0 ${t} ${n}`), a.setAttribute("width", "100%"), a.setAttribute("height", "100%"), a.setAttribute("x", "0"), a.setAttribute("y", "0"), a.setAttribute("externalResourcesRequired", "true"), i.appendChild(a), a.appendChild(e), Ei(i);
}
var Z = (e, t) => {
	if (e instanceof t) return !0;
	let n = Object.getPrototypeOf(e);
	return n === null ? !1 : n.constructor.name === t.name || Z(n, t);
};
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/clone-pseudos.js
function Oi(e) {
	let t = e.getPropertyValue("content");
	return `${e.cssText} content: '${t.replace(/'|"/g, "")}';`;
}
function ki(e, t) {
	return bi(t).map((t) => `${t}: ${e.getPropertyValue(t)}${e.getPropertyPriority(t) ? " !important" : ""};`).join(" ");
}
function Ai(e, t, n, r) {
	let i = `.${e}:${t}`, a = n.cssText ? Oi(n) : ki(n, r);
	return document.createTextNode(`${i}{${a}}`);
}
function ji(e, t, n, r) {
	let i = window.getComputedStyle(e, n), a = i.getPropertyValue("content");
	if (a === "" || a === "none") return;
	let o = yi();
	try {
		t.className = `${t.className} ${o}`;
	} catch {
		return;
	}
	let s = document.createElement("style");
	s.appendChild(Ai(o, n, i, r)), t.appendChild(s);
}
function Mi(e, t, n) {
	ji(e, t, ":before", n), ji(e, t, ":after", n);
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/mimes.js
var Ni = "application/font-woff", Pi = "image/jpeg", Fi = {
	woff: Ni,
	woff2: Ni,
	ttf: "application/font-truetype",
	eot: "application/vnd.ms-fontobject",
	png: "image/png",
	jpg: Pi,
	jpeg: Pi,
	gif: "image/gif",
	tiff: "image/tiff",
	svg: "image/svg+xml",
	webp: "image/webp"
};
function Ii(e) {
	let t = /\.([^./]*?)$/g.exec(e);
	return t ? t[1] : "";
}
function Li(e) {
	return Fi[Ii(e).toLowerCase()] || "";
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/dataurl.js
function Ri(e) {
	return e.split(/,/)[1];
}
function zi(e) {
	return e.search(/^(data:)/) !== -1;
}
function Bi(e, t) {
	return `data:${t};base64,${e}`;
}
async function Vi(e, t, n) {
	let r = await fetch(e, t);
	if (r.status === 404) throw Error(`Resource "${r.url}" not found`);
	let i = await r.blob();
	return new Promise((e, t) => {
		let a = new FileReader();
		a.onerror = t, a.onloadend = () => {
			try {
				e(n({
					res: r,
					result: a.result
				}));
			} catch (e) {
				t(e);
			}
		}, a.readAsDataURL(i);
	});
}
var Hi = {};
function Ui(e, t, n) {
	let r = e.replace(/\?.*/, "");
	return n && (r = e), /ttf|otf|eot|woff2?/i.test(r) && (r = r.replace(/.*\//, "")), t ? `[${t}]${r}` : r;
}
async function Wi(e, t, n) {
	let r = Ui(e, t, n.includeQueryParams);
	if (Hi[r] != null) return Hi[r];
	n.cacheBust && (e += (/\?/.test(e) ? "&" : "?") + (/* @__PURE__ */ new Date()).getTime());
	let i;
	try {
		i = Bi(await Vi(e, n.fetchRequestInit, ({ res: e, result: n }) => (t ||= e.headers.get("Content-Type") || "", Ri(n))), t);
	} catch (t) {
		i = n.imagePlaceholder || "";
		let r = `Failed to fetch resource: ${e}`;
		t && (r = typeof t == "string" ? t : t.message), r && console.warn(r);
	}
	return Hi[r] = i, i;
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/clone-node.js
async function Gi(e) {
	let t = e.toDataURL();
	return t === "data:," ? e.cloneNode(!1) : X(t);
}
async function Ki(e, t) {
	if (e.currentSrc) {
		let t = document.createElement("canvas"), n = t.getContext("2d");
		return t.width = e.clientWidth, t.height = e.clientHeight, n?.drawImage(e, 0, 0, t.width, t.height), X(t.toDataURL());
	}
	let n = e.poster;
	return X(await Wi(n, Li(n), t));
}
async function qi(e, t) {
	try {
		if (e?.contentDocument?.body) return await Q(e.contentDocument.body, t, !0);
	} catch {}
	return e.cloneNode(!1);
}
async function Ji(e, t) {
	return Z(e, HTMLCanvasElement) ? Gi(e) : Z(e, HTMLVideoElement) ? Ki(e, t) : Z(e, HTMLIFrameElement) ? qi(e, t) : e.cloneNode(Xi(e));
}
var Yi = (e) => e.tagName != null && e.tagName.toUpperCase() === "SLOT", Xi = (e) => e.tagName != null && e.tagName.toUpperCase() === "SVG";
async function Zi(e, t, n) {
	if (Xi(t)) return t;
	let r = [];
	if (Yi(e) && e.assignedNodes) r = K(e.assignedNodes());
	else if (Z(e, HTMLIFrameElement)) try {
		e.contentDocument?.body && (r = K(e.contentDocument.body.childNodes));
	} catch {}
	else r = K((e.shadowRoot ?? e).childNodes);
	return r.length === 0 || Z(e, HTMLVideoElement) || await r.reduce((e, r) => e.then(() => Q(r, n)).then((e) => {
		e && t.appendChild(e);
	}), Promise.resolve()), t;
}
function Qi(e, t, n) {
	let r = t.style;
	if (!r) return;
	let i = window.getComputedStyle(e);
	i.cssText ? (r.cssText = i.cssText, r.transformOrigin = i.transformOrigin) : bi(n).forEach((n) => {
		let a = i.getPropertyValue(n);
		n === "font-size" && a.endsWith("px") && (a = `${Math.floor(parseFloat(a.substring(0, a.length - 2))) - .1}px`), Z(e, HTMLIFrameElement) && n === "display" && a === "inline" && (a = "block"), n === "d" && t.getAttribute("d") && (a = `path(${t.getAttribute("d")})`), r.setProperty(n, a, i.getPropertyPriority(n));
	});
}
function $i(e, t) {
	Z(e, HTMLTextAreaElement) && (t.innerHTML = e.value), Z(e, HTMLInputElement) && t.setAttribute("value", e.value);
}
function ea(e, t) {
	if (Z(e, HTMLSelectElement)) {
		let n = t, r = Array.from(n.children).find((t) => e.value === t.getAttribute("value"));
		r && r.setAttribute("selected", "");
	}
}
function ta(e, t, n) {
	return Z(t, Element) && (Qi(e, t, n), Mi(e, t, n), $i(e, t), ea(e, t)), t;
}
async function na(e, t) {
	let n = e.querySelectorAll ? e.querySelectorAll("use") : [];
	if (n.length === 0) return e;
	let r = {};
	for (let i = 0; i < n.length; i++) {
		let a = n[i].getAttribute("xlink:href");
		if (a) {
			let n = e.querySelector(a), i = document.querySelector(a);
			!n && i && !r[a] && (r[a] = await Q(i, t, !0));
		}
	}
	let i = Object.values(r);
	if (i.length) {
		let t = "http://www.w3.org/1999/xhtml", n = document.createElementNS(t, "svg");
		n.setAttribute("xmlns", t), n.style.position = "absolute", n.style.width = "0", n.style.height = "0", n.style.overflow = "hidden", n.style.display = "none";
		let r = document.createElementNS(t, "defs");
		n.appendChild(r);
		for (let e = 0; e < i.length; e++) r.appendChild(i[e]);
		e.appendChild(n);
	}
	return e;
}
async function Q(e, t, n) {
	return !n && t.filter && !t.filter(e) ? null : Promise.resolve(e).then((e) => Ji(e, t)).then((n) => Zi(e, n, t)).then((n) => ta(e, n, t)).then((e) => na(e, t));
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/embed-resources.js
var ra = /url\((['"]?)([^'"]+?)\1\)/g, ia = /url\([^)]+\)\s*format\((["']?)([^"']+)\1\)/g, aa = /src:\s*(?:url\([^)]+\)\s*format\([^)]+\)[,;]\s*)+/g;
function oa(e) {
	let t = e.replace(/([.*+?^${}()|\[\]\/\\])/g, "\\$1");
	return RegExp(`(url\\(['"]?)(${t})(['"]?\\))`, "g");
}
function sa(e) {
	let t = [];
	return e.replace(ra, (e, n, r) => (t.push(r), e)), t.filter((e) => !zi(e));
}
async function ca(e, t, n, r, i) {
	try {
		let a = n ? vi(t, n) : t, o = Li(t), s;
		return s = i ? Bi(await i(a), o) : await Wi(a, o, r), e.replace(oa(t), `$1${s}$3`);
	} catch {}
	return e;
}
function la(e, { preferredFontFormat: t }) {
	return t ? e.replace(aa, (e) => {
		for (;;) {
			let [n, , r] = ia.exec(e) || [];
			if (!r) return "";
			if (r === t) return `src: ${n};`;
		}
	}) : e;
}
function ua(e) {
	return e.search(ra) !== -1;
}
async function da(e, t, n) {
	if (!ua(e)) return e;
	let r = la(e, n);
	return sa(r).reduce((e, r) => e.then((e) => ca(e, r, t, n)), Promise.resolve(r));
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/embed-images.js
async function $(e, t, n) {
	let r = t.style?.getPropertyValue(e);
	if (r) {
		let i = await da(r, null, n);
		return t.style.setProperty(e, i, t.style.getPropertyPriority(e)), !0;
	}
	return !1;
}
async function fa(e, t) {
	await $("background", e, t) || await $("background-image", e, t), await $("mask", e, t) || await $("-webkit-mask", e, t) || await $("mask-image", e, t) || await $("-webkit-mask-image", e, t);
}
async function pa(e, t) {
	let n = Z(e, HTMLImageElement);
	if (!(n && !zi(e.src)) && !(Z(e, SVGImageElement) && !zi(e.href.baseVal))) return;
	let r = n ? e.src : e.href.baseVal, i = await Wi(r, Li(r), t);
	await new Promise((r, a) => {
		e.onload = r, e.onerror = t.onImageErrorHandler ? (...e) => {
			try {
				r(t.onImageErrorHandler(...e));
			} catch (e) {
				a(e);
			}
		} : a;
		let o = e;
		o.decode &&= r, o.loading === "lazy" && (o.loading = "eager"), n ? (e.srcset = "", e.src = i) : e.href.baseVal = i;
	});
}
async function ma(e, t) {
	let n = K(e.childNodes).map((e) => ha(e, t));
	await Promise.all(n).then(() => e);
}
async function ha(e, t) {
	Z(e, Element) && (await fa(e, t), await pa(e, t), await ma(e, t));
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/apply-style.js
function ga(e, t) {
	let { style: n } = e;
	t.backgroundColor && (n.backgroundColor = t.backgroundColor), t.width && (n.width = `${t.width}px`), t.height && (n.height = `${t.height}px`);
	let r = t.style;
	return r != null && Object.keys(r).forEach((e) => {
		n[e] = r[e];
	}), e;
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/embed-webfonts.js
var _a = {};
async function va(e) {
	let t = _a[e];
	return t ?? (t = {
		url: e,
		cssText: await (await fetch(e)).text()
	}, _a[e] = t, t);
}
async function ya(e, t) {
	let n = e.cssText, r = /url\(["']?([^"')]+)["']?\)/g, i = (n.match(/url\([^)]+\)/g) || []).map(async (i) => {
		let a = i.replace(r, "$1");
		return a.startsWith("https://") || (a = new URL(a, e.url).href), Vi(a, t.fetchRequestInit, ({ result: e }) => (n = n.replace(i, `url(${e})`), [i, e]));
	});
	return Promise.all(i).then(() => n);
}
function ba(e) {
	if (e == null) return [];
	let t = [], n = e.replace(/(\/\*[\s\S]*?\*\/)/gi, ""), r = /* @__PURE__ */ RegExp("((@.*?keyframes [\\s\\S]*?){([\\s\\S]*?}\\s*?)})", "gi");
	for (;;) {
		let e = r.exec(n);
		if (e === null) break;
		t.push(e[0]);
	}
	n = n.replace(r, "");
	let i = /@import[\s\S]*?url\([^)]*\)[\s\S]*?;/gi, a = /* @__PURE__ */ RegExp("((\\s*?(?:\\/\\*[\\s\\S]*?\\*\\/)?\\s*?@media[\\s\\S]*?){([\\s\\S]*?)}\\s*?})|(([\\s\\S]*?){([\\s\\S]*?)})", "gi");
	for (;;) {
		let e = i.exec(n);
		if (e === null) {
			if (e = a.exec(n), e === null) break;
			i.lastIndex = a.lastIndex;
		} else a.lastIndex = i.lastIndex;
		t.push(e[0]);
	}
	return t;
}
async function xa(e, t) {
	let n = [], r = [];
	return e.forEach((n) => {
		if ("cssRules" in n) try {
			K(n.cssRules || []).forEach((e, i) => {
				if (e.type === CSSRule.IMPORT_RULE) {
					let a = i + 1, o = e.href, s = va(o).then((e) => ya(e, t)).then((e) => ba(e).forEach((e) => {
						try {
							n.insertRule(e, e.startsWith("@import") ? a += 1 : n.cssRules.length);
						} catch (t) {
							console.error("Error inserting rule from remote css", {
								rule: e,
								error: t
							});
						}
					})).catch((e) => {
						console.error("Error loading remote css", e.toString());
					});
					r.push(s);
				}
			});
		} catch (i) {
			let a = e.find((e) => e.href == null) || document.styleSheets[0];
			n.href != null && r.push(va(n.href).then((e) => ya(e, t)).then((e) => ba(e).forEach((e) => {
				a.insertRule(e, a.cssRules.length);
			})).catch((e) => {
				console.error("Error loading remote stylesheet", e);
			})), console.error("Error inlining remote css file", i);
		}
	}), Promise.all(r).then(() => (e.forEach((e) => {
		if ("cssRules" in e) try {
			K(e.cssRules || []).forEach((e) => {
				n.push(e);
			});
		} catch (t) {
			console.error(`Error while reading CSS rules from ${e.href}`, t);
		}
	}), n));
}
function Sa(e) {
	return e.filter((e) => e.type === CSSRule.FONT_FACE_RULE).filter((e) => ua(e.style.getPropertyValue("src")));
}
async function Ca(e, t) {
	if (e.ownerDocument == null) throw Error("Provided element is not within a Document");
	return Sa(await xa(K(e.ownerDocument.styleSheets), t));
}
function wa(e) {
	return (e || "").trim().replace(/["']/g, "");
}
function Ta(e) {
	let t = /* @__PURE__ */ new Set();
	function n(e) {
		let r = e.style.fontFamily || getComputedStyle(e).fontFamily;
		r && r.split(",").forEach((e) => {
			t.add(wa(e));
		}), Array.from(e.children).forEach((e) => {
			e instanceof HTMLElement && n(e);
		});
	}
	return n(e), t;
}
async function Ea(e, t) {
	let n = await Ca(e, t), r = Ta(e);
	return (await Promise.all(n.filter((e) => r.has(wa(e.style.fontFamily))).map((e) => {
		let n = e.parentStyleSheet ? e.parentStyleSheet.href : null;
		return da(e.cssText, n, t);
	}))).join("\n");
}
async function Da(e, t) {
	let n = t.fontEmbedCSS == null ? t.skipFonts ? null : await Ea(e, t) : t.fontEmbedCSS, r = t.extraStyleContent == null ? n : (n || "").concat(t.extraStyleContent);
	if (r) {
		let t = document.createElement("style"), n = document.createTextNode(r);
		t.appendChild(n), e.firstChild ? e.insertBefore(t, e.firstChild) : e.appendChild(t);
	}
}
//#endregion
//#region ../node_modules/.pnpm/html-to-image@1.11.13_patch_hash=405d43fd603ed64fdfdd4e3572f22a2b0eab5c8bd36a0dbd88f28ab1f311893f/node_modules/html-to-image/es/index.js
async function Oa(e, t = {}) {
	let { width: n, height: r } = Ci(e, t), i = await Q(e, t, !0);
	return await Da(i, t), await ha(i, t), ga(i, t), await Di(i, n, r);
}
async function ka(e, t = {}) {
	let { width: n, height: r } = Ci(e, t), i = await X(await Oa(e, t)), a = document.createElement("canvas"), o = a.getContext("2d"), s = t.pixelRatio || wi(), c = t.canvasWidth || n, l = t.canvasHeight || r;
	return a.width = c * s, a.height = l * s, t.skipAutoScale || Ti(a), a.style.width = `${c}`, a.style.height = `${l}`, t.backgroundColor && (o.fillStyle = t.backgroundColor, o.fillRect(0, 0, a.width, a.height)), o.drawImage(i, 0, 0, a.width, a.height), a;
}
async function Aa(e, t = {}) {
	return (await ka(e, t)).toDataURL();
}
var ja = {
	filter: (e) => {
		try {
			if ("classList" in e) {
				let t = e.classList;
				if (t.contains("mpl-toolbar") || t.contains("print:hidden")) return !1;
			}
			return !0;
		} catch (e) {
			return n.error("Error filtering node:", e), !0;
		}
	},
	imagePlaceholder: "data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAAC0lEQVQI12NgAAIABQABNjN9GQAAAAlwSFlzAAAWJQAAFiUBSVIk8AAAAA0lEQVQI12P4z8BQDwAEgAF/QualIQAAAABJRU5ErkJggg==",
	onImageErrorHandler: (e) => {
		n.error("Error loading image:", e);
	},
	includeStyleProperties: /* @__PURE__ */ "width.height.min-width.min-height.max-width.max-height.box-sizing.aspect-ratio.display.position.top.left.bottom.right.z-index.float.clear.flex.flex-direction.flex-wrap.flex-grow.flex-shrink.flex-basis.align-items.align-self.justify-content.gap.order.grid-template-columns.grid-template-rows.grid-column.grid-row.row-gap.column-gap.margin.margin-top.margin-right.margin-bottom.margin-left.padding.padding-top.padding-right.padding-bottom.padding-left.font.font-family.font-size.font-weight.font-style.line-height.letter-spacing.word-spacing.text-align.text-decoration.text-transform.text-indent.text-shadow.white-space.text-wrap.word-break.text-overflow.vertical-align.color.background.background-color.background-image.background-size.background-position.background-repeat.background-clip.border.border-width.border-style.border-color.border-top.border-right.border-bottom.border-left.border-radius.outline.box-shadow.text-shadow.opacity.filter.backdrop-filter.mix-blend-mode.transform.clip-path.overflow.overflow-x.overflow-y.visibility.fill.stroke.stroke-width.object-fit.object-position.list-style.list-style-type.border-collapse.border-spacing.content.cursor".split(".")
};
async function Ma(e, t) {
	return Aa(e, {
		...ja,
		...t
	});
}
//#endregion
export { A as $, fr as A, Fn as B, Tr as C, Nr as D, jr as E, ar as F, nn as G, Nn as H, Hn as I, tn as J, $t as K, W as L, ur as M, lr as N, cr as O, _r as P, ut as Q, Bn as R, Cr as S, kr as T, En as U, Ln as V, An as W, pt as X, mt as Y, ft as Z, Lr as _, ri as a, yr as b, Jr as c, Gr as d, Kr as f, Pr as g, Hr as h, ii as i, gr as j, pr as k, Xr as l, Vr as m, _i as n, ni as o, Wr as p, Qt as q, hi as r, $r as s, Ma as t, Yr as u, Fr as v, Dr as w, xr as x, Ir as y, Mn as z };
