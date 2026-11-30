import { r as e } from "./rolldown-runtime-Cb76FRpK.js";
//#region ../node_modules/.pnpm/@codemirror+legacy-modes@6.5.3/node_modules/@codemirror/legacy-modes/mode/protobuf.js
var t = /* @__PURE__ */ e({ protobuf: () => s });
function n(e) {
	return RegExp("^((" + e.join(")|(") + "))\\b", "i");
}
var r = /* @__PURE__ */ "package.message.import.syntax.required.optional.repeated.reserved.default.extensions.packed.bool.bytes.double.enum.float.string.int32.int64.uint32.uint64.sint32.sint64.fixed32.fixed64.sfixed32.sfixed64.option.service.rpc.returns".split("."), i = n(r), a = /* @__PURE__ */ RegExp("^[_A-Za-z¡-￿][_A-Za-z0-9¡-￿]*");
function o(e) {
	return e.eatSpace() ? null : e.match("//") ? (e.skipToEnd(), "comment") : e.match(/^[0-9\.+-]/, !1) && (e.match(/^[+-]?0x[0-9a-fA-F]+/) || e.match(/^[+-]?\d*\.\d+([EeDd][+-]?\d+)?/) || e.match(/^[+-]?\d+([EeDd][+-]?\d+)?/)) ? "number" : e.match(/^"([^"]|(""))*"/) || e.match(/^'([^']|(''))*'/) ? "string" : e.match(i) ? "keyword" : e.match(a) ? "variable" : (e.next(), null);
}
var s = {
	name: "protobuf",
	token: o,
	languageData: { autocomplete: r }
};
//#endregion
export { t as n, s as t };
