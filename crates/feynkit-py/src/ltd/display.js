(() => {
  const ns = "http://www.w3.org/2000/svg";
  // Pole chevrons in the native visual alphabet, in points: half-height,
  // reach along the edge and stroke width, as Linnet's PoleCutOverlay.
  const POLE = { height: 4, reach: 2.4, width: 1.2, badge: 7 };
  // Points per drawing unit, in which Rust records nominal gaps.
  const UNIT = 13.5;
  // Rust's half-edge labels and the leaders tying each to its half-edge.
  const HALF_EDGE_MARKS = ".linnet-half-edge-leader, .linnet-half-edge-label";
  // The transparent inspector targets over those labels, never exported.
  const HALF_EDGE_TARGETS = "[data-linnet-half-edge-target]";
  // Presentation inlined into exported SVGs, which leave the notebook stylesheet.
  const EXPORTED = [
    "fill",
    "fill-opacity",
    "fill-rule",
    "stroke",
    "stroke-width",
    "stroke-opacity",
    "stroke-linecap",
    "stroke-linejoin",
    "stroke-dasharray",
    "opacity",
    "color",
    "font-family",
    "font-size",
    "font-style",
    "font-weight",
  ];
  // Linnet writes absolute path coordinates: "M x y C x y x y x y ...".
  const coordinates = (d) => {
    const values = (d.match(/-?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?/gi) || []).map(
      Number,
    );
    const points = [];
    for (let i = 0; i + 1 < values.length; i += 2)
      points.push([values[i], values[i + 1]]);
    return points;
  };
  function start(root) {
    if (root.dataset.ready) return;
    root.dataset.ready = "true";
    const data = JSON.parse(
      root.querySelector("[data-ltd]").textContent,
      (key, value) => key.endsWith("_html") ? root.expressionDisplay.math(value) : value,
    );
    const native = root
      .querySelector("[data-drawing]")
      .content.querySelector("svg:not([data-ltd-labels])");
    // Linnet's hidden LTD geometry bank shares the drawing's coordinates. It
    // holds every half-edge whole and split by the cut and pole gaps, edge
    // midpoint and cycle frames, and each partition outline Rust requested,
    // so the explorer clones paths instead of measuring or masking them.
    const bank = native.querySelector("[data-linnet-energy-geometry]");
    bank?.remove();
    const halves = new Map();
    for (const path of bank?.querySelectorAll("[data-ltd-halfedge]") || []) {
      const edge = +path.dataset.edge;
      if (!halves.has(edge)) halves.set(edge, { full: [], cut: [], pole: [] });
      halves.get(edge)[path.dataset.variant]?.push({
        hedge: path.dataset.ltdHalfedge,
        owner: path.dataset.owner,
        flow: path.dataset.flow,
        d: path.getAttribute("d"),
      });
    }
    const frame = (x, y, angle) => ({ x: +x, y: +y, angle: +angle });
    // Midpoint frames carry named frames: the sink half's middle (`cycle`) and
    // the split faces of the cut and pole variants, where chevrons sit.
    const frames = new Map(
      [...(bank?.querySelectorAll("[data-midpoint-edge]") || [])].map((f) => {
        const named = (name) =>
          f.dataset[`${name}X`] === undefined
            ? null
            : frame(f.dataset[`${name}X`], f.dataset[`${name}Y`], f.dataset[`${name}Angle`]);
        return [
          +f.dataset.midpointEdge,
          {
            ...frame(f.dataset.x, f.dataset.y, f.dataset.angle),
            cycle: named("cycle"),
            faces: {
              cut: [named("cutSrc"), named("cutSnk")],
              pole: [named("poleSrc"), named("poleSnk")],
            },
          },
        ];
      }),
    );
    const contours = new Map(
      [...(bank?.querySelectorAll("[data-partition-key]") || [])].map((c) => [
        c.dataset.partitionKey,
        c,
      ]),
    );
    const vertices = [...native.querySelectorAll("[data-linnet-node]")].map((node) => {
      const box = node.localName === "rect",
        number = (name) => +node.getAttribute(name);
      return {
        id: +node.dataset.linnetNode,
        x: box ? number("x") + number("width") / 2 : number("cx"),
        y: box ? number("y") + number("height") / 2 : number("cy"),
      };
    });
    // Inline details, or compact widget references into the SVG's table.
    const detail = root.expressionDisplay.detail;
    const momentumArrows = new Map(
      [...native.querySelectorAll("[data-linnet-momentum]")].map((arrow) => [
        detail(arrow).edge,
        arrow,
      ]),
    );
    const labelPositions = new Map(
      [...native.querySelectorAll('a[data-linnet-kind="edge"][transform]')]
        // Sampled edge hit regions also have transforms, but carry a half-edge
        // identity. Only the label anchor records the searched label position.
        .map((label) => [label, detail(label)])
        .filter(([label, details]) => !("half-edge" in details) && label.querySelector("rect"))
        .map(([label, details]) => {
          const rect = label.querySelector("rect");
          return [
            details.edge,
            `${label.getAttribute("transform")} translate(${+rect.getAttribute("width") / 2} ${+rect.getAttribute("height") / 2})`,
          ];
        }),
    );
    // Compact widget output carries no runtime script, only a detail table.
    const navigationScript = native.querySelector("script:not([data-linnet-details])");
    const navigation = navigationScript?.textContent || "";
    const navigationType = navigationScript?.getAttribute("type");
    const physicalScale =
      native.width.baseVal.value / native.viewBox.baseVal.width;
    const instance = "ltd-" + Math.random().toString(36).slice(2);
    const make = (tag, attrs, parent) => {
      const el = document.createElementNS(ns, tag);
      for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
      parent.append(el);
      return el;
    };
    const sub = (s, i) => `${s}<sub>${i}</sub>`;
    const surfaceName = (s) => sub(s.kind === "E" ? "η" : "H", s.id);
    const sign = (c) => (String(c).startsWith("-") ? -1 : 1);
    function sumTerms(terms) {
      return (
        terms
          .map(
            ([c, t], i) =>
              `${sign(c) < 0 ? " − " : i ? " + " : ""}${String(c).replace("-", "") === "1" && t ? "" : String(c).replace("-", "")}${t}`,
          )
          .join("")
          .trim() || "0"
      );
    }
    function linear(expr, g, multiplier = 1) {
      const terms = [
        ...expr.internal.map(([i, c]) => [c, g.energy_html[g.edges[i]]]),
        ...expr.external.map(([i, c]) => [c, g.external_energy_html[i]]),
      ];
      if (expr.constant !== "0") terms.push([expr.constant, ""]);
      return sumTerms(
        terms.map(([c, t]) => [
          multiplier < 0 ? (sign(c) < 0 ? String(c).slice(1) : `-${c}`) : c,
          t,
        ]),
      );
    }
    function routing(edge, g) {
      const s = g.routing[edge].signature;
      return sumTerms([
        ...s.loop_signature.flatMap((c, i) =>
          c ? [[String(c), g.loop_energy_html[i]]] : [],
        ),
        ...s.external_signature.flatMap((c, i) =>
          c ? [[String(c), g.external_energy_html[i]]] : [],
        ),
      ]);
    }
    function selected(st) {
      const { g, r } = current(st),
        pair = r.propagator_factors[st.edge];
      return {
        g,
        r,
        pair,
        s: g.surfaces[st.surface ?? pair?.[st.branch < 0 ? 0 : 1]],
      };
    }
    function treeEdges(g, r) {
      return g.routing.map((_, i) => i).filter((i) => !r.cuts.includes(i));
    }
    // Rust owns the residue graph theory. The inspected q enters its
    // spanning-tree partition, whose boundary equation is A_e - q_e.
    function partitionKey(st) {
      return current(st).r.edge_partitions[st.edge] ?? null;
    }
    function partition(st) {
      return new Set(data.partitions[partitionKey(st)] || []);
    }
    function poleSign(st, index) {
      const { r } = current(st);
      if (r.cuts.includes(index)) return r.signs[index] === "Reversed" ? -1 : 1;
      return index === st.edge ? -st.branch : 0;
    }
    // The fundamental cycle of the traced cut, oriented by the latest
    // reference chord of the ordered basis so that it reproduces the pole sign.
    function cutCycle(st) {
      return st.traceCut === null
        ? null
        : current(st).r.cut_cycles[st.traceCut] || null;
    }
    function factor(s, st, edge, power = 1) {
      return `<button type="button" class="lp-surface hs-factored-factor" style="--hs-color:var(--lp-${s.kind.toLowerCase()})" data-surface="${s.id}" data-factor-id="surface-${s.id}" data-factor-power="${power}" data-factor-edge="${edge}" data-hover-edge="${edge}" data-kind="${s.kind}" aria-label="Inspect ${s.kind} surface ${s.id} of edge ${selected(st).g.edges[edge] ?? "—"}" aria-pressed="${s.id === selected(st).s?.id && edge === st.edge}">${surfaceName(s)}${power > 1 ? `<sup data-power-label>${power}</sup>` : ""}<span class="hs-swatch"></span></button>`;
    }
    const factorTrees = new Map();
    function equation(st) {
      const { g, r } = selected(st);
      if (!factorTrees.has(r.id)) {
        const entries = r.terms
          .flatMap((term) =>
            term.chains.map((chain) => ({
              coefficient: term.coefficient,
              factors: [
                ...term.energies.map((i) => `energy-${i}`),
                ...chain.map((i) => `surface-${i}`),
              ],
            })),
          )
          .map((entry, id) => ({ ...entry, id }));
        factorTrees.set(r.id, {
          entries,
          tree: entries.length
            ? root.expressionDisplay.factorTerms(entries)
            : null,
        });
      }
      const { entries, tree } = factorTrees.get(r.id);
      function denominator(factors) {
        const remaining = [...factors],
          parts = [];
        // Keep complete propagator pairs together after extracting common factors.
        for (const [key, power] of root.expressionDisplay.powers(factors.filter((key) => key.startsWith("energy-")))) {
          const edge = +key.slice(7);
          for (let i = 0; i < power; i++) remaining.splice(remaining.indexOf(key), 1);
          parts.push(
            root.expressionDisplay.energyFactor(g.energy_html[g.edges[edge]], edge, power),
          );
        }
        const counts = new Map(root.expressionDisplay.powers(remaining));
        for (const [edge, pair] of Object.entries(r.propagator_factors)) {
          const ids = [...new Set(pair)].filter(id => counts.has(`surface-${id}`));
          if (!ids.length) continue;
          parts.push(`<span class="lp-factor-pair" data-factor-pair="${edge}" data-active="${+edge === st.edge}" aria-label="Surface factors for edge ${g.edges[edge]}">${ids.map(id => {
            const power = counts.get(`surface-${id}`);
            counts.delete(`surface-${id}`);
            return factor(g.surfaces[id], st, +edge, power);
          }).join("")}</span>`);
        }
        for (const [key, power] of counts) parts.push(factor(g.surfaces[+key.slice(8)], st, null, power));
        return parts.join("");
      }
      function math(node) {
        const leaf = !node.children.length,
          coefficient = leaf ? entries[node.terms[0]].coefficient : "1",
          numerator = `<span data-coefficient="${coefficient}">${coefficient.replace("-", "−")}</span>`,
          fraction = node.factors.length
            ? root.expressionDisplay.fraction(numerator, denominator(node.factors), `data-path-active="true" data-shared-terms="${node.terms.length}"`)
            : "";
        if (leaf)
          return `<span class="hs-factor-leaf" data-ltd-term="${node.terms[0]}">${fraction || numerator}</span>`;
        const branches = node.children
          .map(
            (child, index) =>
              `<span class="hs-factor-summand">${index ? '<span aria-hidden="true">+</span>' : ""}${math(child)}</span>`,
          )
          .join("");
        const bracket = `<span class="hs-factored-bracket"><span class="hs-bracket-edge" aria-hidden="true"></span><span class="hs-factored-sum">${branches}</span><span class="hs-bracket-edge" aria-hidden="true"></span></span>`;
        return `<span class="hs-factor-node">${fraction}${fraction ? '<span aria-hidden="true">·</span>' : ""}${bracket}</span>`;
      }
      return `<div class="lp-equation hs-factored-equation" aria-label="Factored expression for residue ${r.id}"><span class="hs-factored-lhs">${sub("R", r.id)} =</span>${tree ? math(tree) : "0"}</div>`;
    }
    function globalRouting(st) {
      const { g } = selected(st);
      if (!g.loops) return "";
      const anchors = g.reference_chords
        .filter((i) => i !== null)
        .map(
          (i) =>
            `<span class="lp-math">${g.momentum_html[g.edges[i]]} = ${routing(i, g)}</span>`,
        );
      return `<div class="lp-routing"><div class="lp-caption">Global routing · integrate ${g.loop_energy_html.join(" → ")} · close below</div><div class="lp-routing-content">${anchors.join("")}</div></div>`;
    }
    function cutStructure(st) {
      const { g, r } = selected(st);
      return `<div class="lp-cut-structure" aria-live="polite"><span class="lp-caption">Cut structure</span><span class="lp-math">${sub("Σ", r.id)} =</span><div class="lp-cut-vector" style="--cut-edges:${g.edges.length}" role="group" aria-label="Signed cut vector for tree ${r.id}">${g.edges
        .map((e, i) => {
          const sigma = r.cuts.includes(i)
            ? r.signs[i] === "Reversed"
              ? -1
              : 1
            : 0;
          const value = sigma === 0 ? "0" : sigma < 0 ? "−1" : "+1";
          const label =
            sigma === 0
              ? `e${e}: uncut tree edge`
              : `e${e}: ${sigma < 0 ? "negative" : "positive"} energy pole`;
          const content = `<span class="lp-caption">${sub("e", e)}</span><span class="lp-cut-value">${value}</span>`;
          return sigma
            ? `<button type="button" class="lp-cut-entry cursor-interaction" data-trace-cut="${i}" data-hover-edge="${i}" data-cut-component="${e}" data-sigma="${sigma}" aria-label="${label}. Focus to explain sign; ${g.scope === "representation" ? `activate for next tree cutting e${e}.` : "fixed cut assignment."}">${content}</button>`
            : `<span class="lp-cut-entry" data-cut-component="${e}" data-sigma="0" aria-label="${label}">${content}</span>`;
        })
        .join("")}</div></div>`;
    }
    function ledger(st) {
      const { g, r } = selected(st);
      return `<table class="lp-ledger" aria-label="Routing and surfaces for the selected tree"><thead><tr><th>Edge</th><th>Global routing</th><th>On this cut</th><th>Factors</th></tr></thead><tbody>${treeEdges(
        g,
        r,
      )
        .map(
          (i) =>
            `<tr data-active="${i === st.edge}"><td data-label="Edge"><button class="cursor-interaction" data-tree-edge="${i}" data-hover-edge="${i}" aria-pressed="${i === st.edge}">${sub("e", g.edges[i])}</button></td><td data-label="Routing"><span>${routing(i, g)}</span></td><td data-label="On cut"><span>${linear(r.edge_map[i], g)}</span></td><td data-label="Factors"><span>${(r.propagator_factors[i] || []).map((id) => factor(g.surfaces[id], st, i)).join(" · ")}</span></td></tr>`,
        )
        .join("")}</tbody></table>`;
    }
    function graph() {
      return '<div class="lp-graph-wrap"><div class="lp-region-choice"><span class="lp-caption"></span></div><div data-graph-host></div><div class="lp-graph-actions" role="group" aria-label="Export the displayed graph"><button type="button" class="hs-action" data-export="copy">Copy SVG</button><button type="button" class="hs-action" data-export="download">Download SVG</button></div></div>';
    }
    function legend() {
      return '<div class="lp-graph-legend"><span>Pole +: outward · −: inward</span><span><svg class="lp-arrow-key" aria-hidden="true" viewBox="0 0 30 12"><path class="lp-cut-mark" d="M1 1L7 6L1 11 M23 1L29 6L23 11"/></svg>Cut</span><span><svg class="lp-arrow-key" aria-hidden="true" viewBox="0 0 30 12"><path class="lp-cut-mark" d="M8 1L14 6L8 11 M16 1L22 6L16 11"/></svg>Selected edge</span></div>';
    }
    function boundarySigns(st) {
      const { g, r } = current(st),
        part = partition(st);
      if (st.edge === null) return "";
      return `<div class="lp-boundary-signs lp-caption" aria-label="Momentum boundary sign times pole sign"><span>Momentum boundary × pole → surface term</span>${[
        ...r.cuts,
        st.edge,
      ]
        .flatMap((i) => {
          const e = g.routing[i],
            incidence = +part.has(e.tail) - +part.has(e.head),
            sigma = poleSign(st, i);
          if (!incidence) return [];
          return [
            `<span data-boundary-edge="${g.edges[i]}" data-incidence="${incidence}" data-pole="${sigma}" data-coefficient="${incidence * sigma}">${sub("e", g.edges[i])}: q ${incidence > 0 ? "out (+)" : "in (−)"} × (${sigma > 0 ? "+" : "−"}${g.energy_html[g.edges[i]]}) → <strong>${incidence * sigma > 0 ? "+" : "−"}${g.energy_html[g.edges[i]]}</strong></span>`,
          ];
        })
        .join("")}</div>`;
    }
    function mountGraph(st) {
      if (st.svg) return;
      const svg = native.cloneNode(true);
      // The targets' inspection details may live in the SVG's compact table.
      svg
        .querySelectorAll("script:not([data-linnet-details])")
        .forEach((el) => el.remove());
      scopeIds(svg, instance);
      const labels = root
        .querySelector("[data-drawing]")
        .content.querySelector("[data-ltd-labels]");
      st.labels = new Map(
        [...labels.querySelectorAll("[data-label-key]")].map((label) => [
          label.dataset.labelKey,
          label,
        ]),
      );
      // The explorer paints only energy annotations, cloned from the geometry
      // bank, and keeps Rust's half-edge labels with their leaders and
      // inspector targets. Particle drawings, other labels and other targets
      // are not mounted.
      for (const child of [...svg.children])
        if (
          !["style", "defs", "script"].includes(child.localName) &&
          !child.matches(`${HALF_EDGE_MARKS}, ${HALF_EDGE_TARGETS}`)
        )
          child.remove();
      svg
        .querySelectorAll(HALF_EDGE_TARGETS)
        .forEach((target) => inspectLabelledEdge(st, target));
      svg.classList.add("lp-graph");
      svg.dataset.linnetViewportHeight = "180";
      svg.setAttribute("role", "group");
      st.el.querySelector("[data-graph-host]").append(svg);
      st.svg = svg;
      if (navigation) {
        const script = document.createElement("script");
        if (navigationType) script.type = navigationType;
        script.textContent = navigation;
        st.el.querySelector("[data-graph-host]").append(script);
      }
      // As in diagram collections, cloned template scripts need activation.
      if (svg.linnetSelection === undefined)
        document.dispatchEvent(new Event("linnet:activate"));
    }
    // Choosing a half-edge label inspects its edge, as choosing the curve does,
    // instead of selecting the half-edge for actions the explorer lacks.
    function inspectLabelledEdge(st, target) {
      const { edge } = detail(target);
      // Choosing it never pins its card, which therefore shows all details at once.
      target.dataset.linnetHoverOnly = "";
      const choose = (event) => {
        if (event.type === "keydown" && !["Enter", " "].includes(event.key)) return;
        event.preventDefault();
        event.stopPropagation();
        const index = selected(st).g.edges.indexOf(edge);
        if (index < 0) return;
        selectGraphEdge(st, index);
        // Rendering detaches the graph, which blurs the label and closes its popup.
        target.focus({ preventScroll: true });
      };
      target.addEventListener("click", choose);
      target.addEventListener("keydown", choose);
    }
    function scopeIds(svg, prefix) {
      const ids = new Map();
      svg.querySelectorAll("[id]").forEach((el) => {
        ids.set(el.id, `${prefix}-${el.id}`);
        el.id = ids.get(el.id);
      });
      svg.querySelectorAll("*").forEach((el) =>
        [...el.attributes].forEach((attr) => {
          let value = attr.value;
          if (value.startsWith("#") && ids.has(value.slice(1)))
            value = "#" + ids.get(value.slice(1));
          value = value.replace(
            /url\(\s*(["']?)#([^)"'\s]+)\1\s*\)/g,
            (match, quote, id) => (ids.has(id) ? `url(${quote}#${ids.get(id)}${quote})` : match),
          );
          if (value !== attr.value)
            el.setAttributeNS(attr.namespaceURI, attr.name, value);
        }),
      );
    }
    function centerLabel(content) {
      const page = content.parentElement,
        transform = page.getScreenCTM();
      if (!transform) return;
      const bounds = content.getBoundingClientRect(),
        width = bounds.width / Math.hypot(transform.a, transform.b),
        height = bounds.height / Math.hypot(transform.c, transform.d);
      if (![width, height].every((value) => Number.isFinite(value) && value > 0))
        return;
      page.setAttribute("width", width);
      page.setAttribute("height", height);
      page.setAttribute("x", -width / 2);
      page.setAttribute("y", -height / 2);
    }
    const labelObserver = new ResizeObserver((entries) => {
      for (const { target } of entries) centerLabel(target);
    });
    function setLabel(st, label, key) {
      if (label.dataset.labelKey === key) return;
      const old = label.querySelector("foreignObject");
      if (old) {
        labelObserver.unobserve(old.firstElementChild);
        old.remove();
      }
      // WebKit does not reliably lay out foreignObject MathML in a use shadow
      // tree. Clone just the fragment into its visible, already laid-out slot.
      const page = st.labels.get(key).firstElementChild.cloneNode(true);
      label.append(page);
      const content = page.firstElementChild;
      centerLabel(content);
      labelObserver.observe(content);
      label.dataset.labelKey = key;
    }
    // Bank half-edges show each edge's role: cuts split by the cut gap, the
    // inspected tree edge by the narrower pole gap, and the rest whole.
    function variant(st, index) {
      const { r } = current(st);
      if (r.cuts.includes(index)) return "cut";
      return index === st.edge ? "pole" : "full";
    }
    function bankHalves(edge, name) {
      const all = halves.get(edge);
      return all?.[name]?.length ? all[name] : all?.full || [];
    }
    // The split faces' distance: the source half ends and the sink half
    // starts at them. Dashed edges widen the nominal gap past their pitch.
    // A degenerate half falls back to the nominal gap.
    function gapWidth(edge, name) {
      const split = bankHalves(edge, name),
        source = split.find((half) => half.flow === "source"),
        sink = split.find((half) => half.flow === "sink"),
        a = coordinates(source?.d || "").at(-1),
        b = coordinates(sink?.d || "")[0];
      if (!a || !b) return data.gaps[name === "cut" ? "cut" : "pole"] * UNIT;
      return Math.hypot(b[0] - a[0], b[1] - a[1]);
    }
    // Where an edge's label goes: Rust's searched position, else beside the
    // edge's middle, or just past a leg's free tip.
    function labelTransform(e) {
      const placed = labelPositions.get(e);
      if (placed) return placed;
      const middle = frames.get(e),
        lift = 12;
      if (middle) {
        const angle = (middle.angle * Math.PI) / 180;
        return `translate(${middle.x + lift * Math.sin(angle)} ${middle.y - lift * Math.cos(angle)})`;
      }
      const [half] = bankHalves(e, "full"),
        points = coordinates(half?.d || "");
      if (points.length < 2) return "translate(0 0)";
      const [tip, inner] =
        half.flow === "source" ? [points.at(-1), points.at(-2)] : [points[0], points[1]];
      const length = Math.hypot(tip[0] - inner[0], tip[1] - inner[1]) || 1;
      return `translate(${tip[0] + (lift * (tip[0] - inner[0])) / length} ${tip[1] + (lift * (tip[1] - inner[1])) / length})`;
    }
    // A chevron (or flat tick) at one split face, pointing along the edge
    // where `direction` is positive, against it where negative.
    function poleFace(face, direction, incidence) {
      const angle = (face.angle * Math.PI) / 180,
        u = [Math.cos(angle), Math.sin(angle)],
        n = [-u[1], u[0]],
        { height, reach } = POLE,
        along = direction < 0 ? -reach : reach,
        at = (a, c) => `${face.x + a * u[0] + c * n[0]} ${face.y + a * u[1] + c * n[1]}`;
      return incidence
        ? `M${at(-along, -height)}L${at(along, 0)}L${at(-along, height)}`
        : `M${at(0, -height)}L${at(0, height)}`;
    }
    function drawGraph(st) {
      if (!st.graphOpen) return;
      mountGraph(st);
      const svg = st.svg;
      const { g, r } = selected(st),
        key = partitionKey(st),
        part = partition(st),
        scale = physicalScale;
      // Linnet owns the camera. Changing a residue replaces only this layer.
      const previous = svg.querySelector("[data-ltd-drawing]");
      previous?.querySelectorAll("foreignObject").forEach((page) => {
        labelObserver.unobserve(page.firstElementChild);
      });
      const viewport = svg.querySelector(".linnet-viewport");
      const leaders = [...viewport.querySelectorAll(".linnet-half-edge-leader")];
      previous?.remove();
      const layer = make("g", { "data-ltd-drawing": "" }, viewport);
      // Half-edge labels, each followed by its inspector target, stay above the
      // residue's drawing. They keep their place, so hover and focus survive a
      // redraw. Leaders sit between edges and momentum arrows/nodes inside the
      // drawing layer.
      viewport.insertBefore(
        layer,
        viewport.querySelector(":scope > .linnet-half-edge-label"),
      );
      // The partition is the bank's vector outline: no masks, no shading.
      const contour = contours.get(key);
      if (contour)
        make(
          "path",
          {
            d: contour.getAttribute("d"),
            "fill-rule": "evenodd",
            class: "lp-region",
            "data-region-layer": "",
            "data-partition-key": key,
            "data-partition-nodes": contour.dataset.partitionNodes,
            "data-partition-edges": contour.dataset.partitionEdges,
          },
          layer,
        );
      make("g", { "data-cycle-layer": "", "pointer-events": "none" }, layer);
      const paths = make("g", { "data-ltd-edges": "" }, layer),
        leaderLayer = make("g", { "data-ltd-leaders": "" }, layer),
        nodes = make("g", {}, layer),
        marks = make("g", {}, layer);
      leaderLayer.append(...leaders);
      make("g", { "data-cycle-arrows": "", "pointer-events": "none" }, layer);
      for (const [e] of halves) {
        const index = g.edges.indexOf(e),
          name = index < 0 ? "full" : variant(st, index);
        for (const half of bankHalves(e, name))
          make(
            "path",
            {
              d: half.d,
              class: `lp-path${name === "cut" ? " is-cut" : ""}${name === "pole" ? " is-selected-edge" : ""}`,
              "data-edge": e,
              "data-flow": half.flow,
              "data-owner": half.owner,
              "data-ltd-halfedge": half.hedge,
              "data-variant": name,
            },
            paths,
          );
        if (index < 0) continue;
        // Whole half-edges keep each edge one continuous click target.
        for (const half of bankHalves(e, "full")) {
          const hit = make(
            "path",
            {
              d: half.d,
              fill: "none",
              stroke: "transparent",
              "stroke-width": 18,
              class: "cursor-interaction",
              "data-ltd-hit": "",
              "data-graph-edge": index,
              "data-hover-edge": index,
            },
            marks,
          );
          hit.addEventListener("click", () => selectGraphEdge(st, index));
        }
      }
      for (const n of vertices)
        make(
          "circle",
          { cx: n.x, cy: n.y, r: 3.5 / scale, class: "lp-node", "data-node": n.id },
          nodes,
        );
      for (const [e] of halves) {
        const index = g.edges.indexOf(e);
        // Reuse the very same curve and chevron painted for Feynman diagrams.
        // The momentum direction is fixed; residue pole signs never flip it.
        const source =
          index < 0 ? g.external_routing[e]?.source : g.routing[index].tail;
        const target =
          index < 0 ? g.external_routing[e]?.destination : g.routing[index].head;
        const drawn = momentumArrows.get(e);
        if (drawn) {
          const arrow = make(
            "g",
            {
              class: "lp-routing-arrow",
              "data-momentum-edge": e,
              "data-inspected": index === st.edge,
              "data-momentum-source": source ?? "external",
              "data-momentum-target": target ?? "external",
            },
            marks,
          );
          for (const child of drawn.querySelectorAll("path"))
            arrow.append(child.cloneNode(true));
        }
        if (index < 0) {
          const label = make(
            "g",
            {
              transform: labelTransform(e),
              class: "lp-math-label",
              "aria-label": g.external_routing[e].label,
            },
            marks,
          );
          setLabel(st, label, `p-${e}`);
          continue;
        }
        const sigma = poleSign(st, index);
        const label = make(
          "g",
          {
            transform: labelTransform(e),
            "data-edge-label": index,
            "data-hover-edge": index,
            class: "lp-math-label cursor-interaction",
            "aria-label": `q${e}`,
          },
          marks,
        );
        // Keep the hit area fixed when the hover equation grows around it.
        make(
          "rect",
          { x: -8, y: -7, width: 16, height: 14, fill: "transparent" },
          label,
        );
        setLabel(st, label, `q-${e}`);
        label.addEventListener("click", () => selectGraphEdge(st, index));
        const middle = frames.get(e);
        if (!sigma || !middle) continue;
        label.setAttribute(
          "aria-label",
          `q${e}⁰ = ${sigma < 0 ? "−" : "+"}Eᵒˢ${e}`,
        );
        // Region-relative sign glyph: outward means positive pole, not positive energy flux.
        // A cut away from the boundary has no inward/outward side, so use flat faces there.
        const cut = r.cuts.includes(index),
          role = cut ? "cut" : "pole",
          incidence = +part.has(source) - +part.has(target),
          direction = incidence * sigma,
          side = incidence ? (sigma > 0 ? "out" : "in") : "none";
        // Each chevron sits on its own split face, as Rust computed it, so
        // curved edges keep both on their halves. Without faces, the nominal
        // gap opens symmetrically about the middle.
        let faces = middle.faces[role];
        if (!faces.every(Boolean)) {
          const half = gapWidth(e, role) / 2,
            angle = (middle.angle * Math.PI) / 180,
            shift = (s) => ({
              x: middle.x + s * half * Math.cos(angle),
              y: middle.y + s * half * Math.sin(angle),
              angle: middle.angle,
            });
          faces = [shift(-1), shift(1)];
        }
        const mark = make(
          "g",
          {
            "data-pole-edge": e,
            "data-pole-sign": sigma,
            "data-pole-role": cut ? "cut" : "surface",
            "data-boundary-incidence": incidence,
            "data-boundary-coefficient": direction,
            "data-region-direction": side,
            "data-gap-width": data.gaps[role],
            "data-hover-edge": index,
            "aria-label": `${cut ? "Cut" : "Surface pole"} e${e}: q${e}⁰ = ${sigma < 0 ? "−" : "+"}Eᵒˢ${e}. ${incidence ? `Pole marker points ${sigma > 0 ? "out of" : "into"} the shaded region.` : "Off the region boundary; pole sign is shown in the label."}`,
            class: "lp-pole-marker cursor-interaction",
            role: "button",
            tabindex: "0",
          },
          marks,
        );
        if (cut) {
          mark.setAttribute("data-cut-edge", e);
          mark.setAttribute("data-cut-sign", sigma);
        } else mark.setAttribute("data-surface-edge", e);
        // One chevron (or flat tick) on each face of the native split gap,
        // pointing out of or into the region along the edge.
        make(
          "path",
          {
            d: faces.map((face) => poleFace(face, direction, incidence)).join(" "),
            class: "lp-cut-mark",
            "data-pole-faces": faces
              .map((face) => `${face.x.toFixed(3)},${face.y.toFixed(3)}`)
              .join(" "),
          },
          mark,
        );
        make(
          "rect",
          {
            x: -12.75,
            y: -10.5,
            width: 25.5,
            height: 21,
            fill: "transparent",
            transform: `translate(${middle.x} ${middle.y}) rotate(${middle.angle})`,
            "data-ltd-hit": "",
          },
          mark,
        );
        const order = r.pole_orders?.[index] || 1;
        if (cut && order > 1) {
          // Lift the badge off the edge on its left, as the native marker does.
          const angle = (middle.angle * Math.PI) / 180,
            lift = POLE.height + POLE.badge;
          const badge = make(
            "text",
            {
              x: middle.x + lift * Math.sin(angle),
              y: middle.y - lift * Math.cos(angle),
              "text-anchor": "middle",
              "dominant-baseline": "central",
              "font-size": POLE.badge,
              class: "lp-pole-order",
              "data-pole-order": order,
              "pointer-events": "none",
            },
            marks,
          );
          badge.textContent = `order ${order}`;
        }
        mark.addEventListener("click", () => selectGraphEdge(st, index));
        mark.addEventListener("keydown", (event) => {
          if (event.key === "Enter" || event.key === " ") {
            event.preventDefault();
            selectGraphEdge(st, index);
          }
        });
      }
      updatePreview(st);
    }
    function updatePreview(st) {
      if (!st.graphOpen || !st.svg) return;
      const svg = st.svg,
        { g } = current(st),
        cycle = cutCycle(st);
      const back = svg.querySelector("[data-cycle-layer]"),
        arrows = svg.querySelector("[data-cycle-arrows]"),
        scale = physicalScale;
      back.replaceChildren();
      arrows.replaceChildren();
      for (const label of svg.querySelectorAll("[data-edge-label]")) {
        const index = +label.dataset.edgeLabel,
          e = g.edges[index],
          sigma = poleSign(st, index),
          marker = svg.querySelector(`[data-pole-edge="${e}"]`);
        if (!sigma || !marker) continue;
        const expanded = st.previewEdge === index;
        const incidence = +marker.dataset.boundaryIncidence;
        const sign = sigma < 0 ? "minus" : "plus";
        setLabel(
          st,
          label,
          expanded
            ? `pole-${e}-${sign}`
            : `q-${e}${incidence ? "" : `-${sign}`}`,
        );
        label.classList.toggle("lp-pole-sign", expanded || !incidence);
      }
      // Keep the marker's reference region visible while tracing its sign cycle.
      svg
        .querySelector("[data-region-layer]")
        ?.toggleAttribute("data-dimmed", !!cycle);
      st.el.querySelector(".lp-region-choice .lp-caption").innerHTML = cycle
        ? `Cycle along ${sub("e", g.edges[cycle.latest])} (${sub("k", cycle.loop)}, last) · ${sub("σ", g.edges[st.traceCut])} = ${poleSign(st, st.traceCut) > 0 ? "+" : "−"}1`
        : "";
      svg.setAttribute(
        "aria-label",
        cycle
          ? "Restored cycle explaining the hovered cut pole sign"
          : "Fixed half-edge region entered by the inspected momentum arrow",
      );
      if (!cycle) return;
      // Keep hit targets intact during hover so the cycle cannot interrupt clicks.
      // The bank's cycle frame is the sink half's own midpoint and direction.
      for (const [key, direction] of Object.entries(cycle.directions)) {
        const physical = g.edges[+key];
        for (const half of bankHalves(physical, "full"))
          make(
            "path",
            { d: half.d, class: "lp-cycle", "data-cycle-edge": physical },
            back,
          );
        const at = frames.get(physical)?.cycle;
        if (!at) continue;
        const size = 5 / scale;
        make(
          "path",
          {
            d: `M${-size} ${-size * 0.7}L${size} 0L${-size} ${size * 0.7}`,
            class: "lp-cycle-arrow",
            transform: `translate(${at.x} ${at.y}) rotate(${at.angle + (direction < 0 ? 180 : 0)})`,
            "stroke-width": 2 / scale,
            "data-cycle-arrow": physical,
            "data-cycle-direction": direction,
          },
          arrows,
        );
      }
    }
    // Exports copy the displayed drawing, which holds Rust's half-edge leaders,
    // and the half-edge labels above it, with their computed presentation
    // inlined and the definitions they reference, over the current paper color,
    // framed like the native SVG.
    function exportedSvg(st) {
      const content = st.svg?.querySelector("[data-ltd-drawing]");
      if (!content) return null;
      const painted = [...content.parentNode.children].filter(
          (el) => el === content || el.matches(HALF_EDGE_MARKS),
        ),
        copied = painted.map((el) => el.cloneNode(true)),
        originals = painted.flatMap((el) => [el, ...el.querySelectorAll("*")]),
        copies = copied.flatMap((el) => [el, ...el.querySelectorAll("*")]),
        dropped = [];
      originals.forEach((original, index) => {
        const target = copies[index];
        if (original.closest("defs")) return;
        const computed = getComputedStyle(original);
        if (computed.display === "none" || original.hasAttribute("data-ltd-hit")) {
          dropped.push(target);
          return;
        }
        // MathML labels keep their authored layout; only their ink is inlined.
        if (original.closest("foreignObject")) {
          if (original.localName === "div") {
            target.style.setProperty("color", computed.color);
            target.style.setProperty("font-family", computed.fontFamily);
          }
          return;
        }
        target.setAttribute(
          "style",
          EXPORTED.map((name) => `${name}:${computed.getPropertyValue(name)}`).join(";"),
        );
        for (const name of ["class", "role", "tabindex", "aria-label"])
          target.removeAttribute(name);
      });
      dropped.forEach((el) => el.remove());
      const defs = exportedDefs(st.svg, copied);
      const probe = make("rect", { style: "fill:var(--lp-bg)" }, st.svg);
      const paper = getComputedStyle(probe).fill;
      probe.remove();
      const [x, y, width, height] = (native.getAttribute("viewBox") || "0 0 0 0")
        .split(/[\s,]+/)
        .map(Number);
      const svg = document.createElementNS(ns, "svg");
      for (const [name, value] of Object.entries({
        viewBox: `${x} ${y} ${width} ${height}`,
        width,
        height,
      }))
        svg.setAttribute(name, value);
      if (defs) svg.append(defs);
      make("rect", { x, y, width, height, fill: paper }, svg);
      svg.append(...copied);
      return new XMLSerializer().serializeToString(svg);
    }
    // Copies of the definitions, such as label glyphs, that `roots` reference
    // by `#id` or `url(#id)`, including those referenced by the copies.
    function exportedDefs(svg, roots) {
      const definitions = new Map(
          [...svg.querySelectorAll("defs [id]")].map((el) => [el.id, el]),
        ),
        defs = document.createElementNS(ns, "defs"),
        seen = new Set(),
        pending = [...roots];
      while (pending.length) {
        const root = pending.pop();
        for (const el of [root, ...root.querySelectorAll("*")])
          for (const { value } of el.attributes) {
            const ids = value.startsWith("#")
              ? [value.slice(1)]
              : [...value.matchAll(/url\(\s*(["']?)#([^)"'\s]+)\1\s*\)/g)].map(
                  (match) => match[2],
                );
            for (const id of ids) {
              if (seen.has(id) || !definitions.has(id)) continue;
              seen.add(id);
              const copy = definitions.get(id).cloneNode(true);
              defs.append(copy);
              pending.push(copy);
            }
          }
      }
      return defs.childElementCount ? defs : null;
    }
    function status(text, error = false) {
      const node = st.el.querySelector(".hs-status");
      if (!node) return;
      node.textContent = text;
      node.dataset.error = String(error);
    }
    async function exportGraph(kind) {
      const text = exportedSvg(st);
      if (!text) return;
      if (kind === "copy") {
        try {
          await navigator.clipboard.writeText(text);
          status("Copied the displayed graph as SVG.");
        } catch {
          status("Copying is unavailable here; use Download SVG.", true);
        }
        return;
      }
      const saved = root.expressionDisplay.download(
        `${(data.name || "ltd").replace(/[^\w.-]+/g, "-")}-residue-${current(st).r.id}.svg`,
        text,
      );
      if (saved) status("Downloaded the displayed graph as SVG.");
      else status("Downloading is blocked in this sandboxed frame; use Copy SVG.", true);
    }
    function previewEdge(st, index, source) {
      if (st.rendering) return;
      const { g, r } = current(st);
      st[source] = Number.isInteger(index) && g.routing[index] ? index : null;
      const edge = st.hoverEdge ?? st.focusEdge;
      if (edge === st.previewEdge) return;
      st.previewEdge = edge;
      st.traceCut = r.cuts.includes(edge) ? edge : null;
      updatePreview(st);
    }
    function chooseResidue(st, id) {
      if (!Number.isInteger(id) || !data.residues[id]) {
        st.el.querySelector("[data-sum-input]").value = st.residue;
        return;
      }
      st.residue = id;
      st.message = "";
      st.traceCut = null;
      const { r } = current(st);
      if (!r.propagator_factors[st.edge])
        st.edge = Object.keys(r.propagator_factors).map(Number)[0] ?? null;
      st.surface = null;
      render(st);
    }
    function current(st) {
      const g = data;
      return { g, r: g.residues[st.residue] };
    }
    function chooseSurface(st, id, edge) {
      const { r } = current(st),
        branch = r.propagator_factors[edge]?.indexOf(id);
      st.edge = branch === 0 || branch === 1 ? edge : null;
      st.surface = id;
      st.branch = branch === 0 ? -1 : 1;
      st.traceCut = null;
      render(st);
    }
    function selectGraphEdge(st, index) {
      const { g, r } = selected(st);
      if (r.cuts.includes(index)) {
        if (data.scope === "residue") return;
        const choices = g.residues.filter((r) => r.cuts.includes(index)),
          at = choices.findIndex((r) => r.id === st.residue);
        chooseResidue(st, choices[(at + 1) % choices.length].id);
        return;
      }
      if (!r.propagator_factors[index]) return;
      st.surface = null;
      if (st.edge === index) st.branch = -st.branch;
      st.edge = index;
      st.traceCut = null;
      render(st);
    }
    function render(st) {
      // Replacing focused controls can emit focus events against the previous graph.
      st.rendering = true;
      const { g, r, s } = selected(st);
      for (const key of ["hoverEdge", "focusEdge"])
        if (!g.routing[st[key]]) st[key] = null;
      st.previewEdge = st.hoverEdge ?? st.focusEdge;
      st.traceCut = r.cuts.includes(st.previewEdge) ? st.previewEdge : null;
      const graphWrap = st.el.querySelector(".lp-graph-wrap"),
        focusedPole =
          document.activeElement?.closest?.("[data-pole-edge]")?.dataset
            .poleEdge;
      const header = `<header class="hs-meta"><code>${g.scope === "residue" ? "LtdResidue" : "LtdRepresentation"}</code><span>${g.scope === "residue" ? `Residue ${r.id} · ${r.cuts.length} cuts` : `${g.loops} ${g.loops === 1 ? "loop" : "loops"} · ${g.residues.length} residues`}</span></header>`;
      const sum = g.scope === "representation" ? root.expressionDisplay.sum({
        ids: g.residues.map((r) => r.id),
        current: st.residue,
        symbol: "R",
        total: "L",
        label: "Tree residue",
        onSelect(index) {
          chooseResidue(st, index);
        },
        onInvalid() {
          st.message = "Enter a residue ID retained in this result.";
          render(st);
        },
      }) : "";
      const drawing = `<details class="lp-details" data-residue-graph ${st.graphOpen ? "open" : ""}><summary>Explore cut graph</summary>${graph()}${legend()}</details>`;
      st.el.innerHTML = `${header}<div class="lp-body">${sum}<div class="hs-status" role="status" aria-live="polite" data-error="${!!st.message}">${st.message}</div>${equation(st)}${drawing}<div class="lp-definition hs-definition" aria-live="polite">${s ? `${surfaceName(s)} = ${linear(s.expression, g)}` : "No uncut propagator factors"}</div><details class="lp-details" data-residue-details ${st.detailsOpen ? "open" : ""}><summary class="cursor-interaction">Details</summary>${globalRouting(st)}${cutStructure(st)}${boundarySigns(st)}${ledger(st)}<div class="lp-footer">Scalar numerator 1 · dq⁰/(2πi), closed below · spatial measure separate. Parallel arrows: momentum routing. Gaps: pole sign relative to the shaded component, not energy flux.</div></details></div>`;
      if (graphWrap)
        st.el.querySelector(".lp-graph-wrap").replaceWith(graphWrap);
      st.el.querySelectorAll("[data-tree-edge]").forEach((b) =>
        b.addEventListener("click", () => {
          const focused = document.activeElement === b,
            index = +b.dataset.treeEdge;
          selectGraphEdge(st, index);
          if (focused)
            st.el
              .querySelector(`.lp-ledger [data-tree-edge="${index}"]`)
              ?.focus({ preventScroll: true });
        }),
      );
      st.el.querySelectorAll("[data-surface]").forEach((b) =>
        b.addEventListener("click", () => {
          const focused = document.activeElement === b,
            id = +b.dataset.surface,
            edge =
              b.dataset.factorEdge === "null" ? null : +b.dataset.factorEdge,
            container = b.closest(".lp-ledger") ? ".lp-ledger" : ".lp-equation";
          chooseSurface(st, id, edge);
          if (focused)
            st.el
              .querySelector(
                `${container} [data-factor-edge="${edge}"][data-surface="${id}"]`,
              )
              ?.focus({ preventScroll: true });
        }),
      );
      st.el.querySelectorAll("[data-trace-cut]").forEach((b) =>
        b.addEventListener("click", () => {
          const focused = document.activeElement === b,
            index = +b.dataset.traceCut;
          selectGraphEdge(st, index);
          if (focused)
            st.el
              .querySelector(`[data-trace-cut="${index}"]`)
              ?.focus({ preventScroll: true });
        }),
      );
      const graphDetails = st.el.querySelector("[data-residue-graph]");
      if (graphDetails) graphDetails.addEventListener("toggle", () => {
        if (graphDetails.isConnected && st.graphOpen !== graphDetails.open) {
          st.graphOpen = graphDetails.open;
          if (st.graphOpen) drawGraph(st);
        }
      });
      const details = st.el.querySelector("[data-residue-details]");
      details.querySelector("summary").addEventListener("click", (e) => {
        // Native toggle notifications are queued; retain the choice before another action renders.
        e.preventDefault();
        details.open = !details.open;
        st.detailsOpen = details.open;
      });
      details.addEventListener("toggle", (e) => {
        if (e.target.isConnected && st.detailsOpen !== e.target.open) {
          st.detailsOpen = e.target.open;
        }
      });
      drawGraph(st);
      if (focusedPole !== undefined && st.svg)
        st.svg
          .querySelector(`[data-pole-edge="${focusedPole}"]`)
          ?.focus({ preventScroll: true });
      st.rendering = false;
    }
    const el = root.querySelector(".ltd-product");
    if (!data.residues.length) {
      el.textContent = "LtdRepresentation: no retained residues";
      return;
    }
    const st = {
      el,
      residue: 0,
      message: "",
      edge:
        Object.keys(data.residues[0].propagator_factors).map(Number)[0] ?? null,
      surface: null,
      branch: -1,
      detailsOpen: false,
      graphOpen: false,
      traceCut: null,
      hoverEdge: null,
      focusEdge: null,
      previewEdge: null,
      svg: null,
    };
    const hovered = (target) => {
      const hit = target?.closest?.("[data-hover-edge]");
      return hit && hit.dataset.hoverEdge !== "null"
        ? +hit.dataset.hoverEdge
        : null;
    };
    el.addEventListener("pointerover", (event) => {
      if (event.pointerType !== "touch")
        previewEdge(st, hovered(event.target), "hoverEdge");
    });
    el.addEventListener("pointerout", (event) => {
      if (event.pointerType !== "touch")
        previewEdge(st, hovered(event.relatedTarget), "hoverEdge");
    });
    el.addEventListener("focusin", (event) =>
      previewEdge(st, hovered(event.target), "focusEdge"),
    );
    el.addEventListener("focusout", (event) =>
      previewEdge(st, hovered(event.relatedTarget), "focusEdge"),
    );
    // The export actions live in the retained graph wrapper; delegate.
    el.addEventListener("click", (event) => {
      const exporter = event.target.closest?.("[data-export]");
      if (exporter) exportGraph(exporter.dataset.export);
    });
    render(st);
    let width = el.clientWidth;
    const observer = new ResizeObserver(() => {
      if (!el.isConnected) {
        observer.disconnect();
        labelObserver.disconnect();
        return;
      }
      if (el.clientWidth !== width) {
        width = el.clientWidth;
        drawGraph(st);
      }
    });
    observer.observe(el);
  }
  for (const root of document.querySelectorAll(".feynkit-ltd-result")) {
    if (root.dataset.ready) continue;
    const ready = () => {
      if (!root.isConnected) {
        document.removeEventListener("linnet:rendered", ready);
        return;
      }
      // The view substitutes its measured snapshot into the inert template.
      // Keep its navigation script inert until the one visible camera mounts.
      const native = root
        .querySelector("[data-drawing]")
        .content.querySelector("svg:not([data-ltd-labels])");
      if (!native) return;
      document.removeEventListener("linnet:rendered", ready);
      start(root);
    };
    document.addEventListener("linnet:rendered", ready);
    ready();
  }
})();
