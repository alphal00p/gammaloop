(() => {
  const ns = "http://www.w3.org/2000/svg";
  // Orientation arrowheads: notched chevrons centered on the edge midpoint,
  // pointing along +x before rotation. Family previews draw larger ones.
  const ARROW = "M -2.9 -2.6 L 2.6 0 L -2.9 2.6 L -1.7 0 Z";
  const MINI_ARROW = "M -6.2 -5 L 4.6 0 L -6.2 5 L -3.9 0 Z";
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
    "paint-order",
    "opacity",
    "color",
    "font-family",
    "font-size",
    "font-style",
    "font-weight",
  ];
  const element = (name, attrs = {}) => {
    const el = document.createElementNS(ns, name);
    Object.entries(attrs).forEach(([k, v]) => el.setAttribute(k, v));
    return el;
  };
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
  const start = (root) => {
    if (root.dataset.ready) return;
    if (!root.querySelector("[data-drawing]")?.content.querySelector("svg")) return;
    root.dataset.ready = "true";
    const data = JSON.parse(
      root.querySelector("[data-cff]").textContent,
      (key, value) => key.endsWith("_html") ? root.expressionDisplay.math(value) : value,
    );
    const state = {
      orientation: 0,
      family: 0,
      surfaces: [...new Set(data.orientations[0]?.terms[0] || [])].slice(0, data.scope === "family" ? undefined : 2),
      contours: true,
      multiple: data.scope === "family",
      familyPage: 0,
      palette: {},
    };
    let message = "",
      messageError = false;
    data.familyCount = data.orientations.reduce(
      (count, o) => count + o.terms.length,
      0,
    );
    const familyId = (index) => data.orientations[state.orientation].family_ids[index];
    root.querySelector("[data-metadata]").textContent =
      (data.pole_order ? `Pole coefficient · order ${data.pole_order} · ` : "") +
      (data.scope === "representation"
        ? `${data.loops} ${data.loops === 1 ? "loop" : "loops"} · ${data.orientations.length} orientations · ${data.familyCount.toLocaleString("en-US")} terms`
        : `Orientation ${data.orientations[0].id}` + (data.scope === "family" ? ` · family ${familyId(0)}` : ""));
    const explorer = root.querySelector("[data-explorer]");
    root.querySelector("[data-navigation-help]").hidden = data.scope !== "representation";
    root.querySelector("[data-scope-help]").textContent =
      data.generalized ? "Includes the supplied numerator and on-shell factors; the spatial measure is separate." : "Includes the on-shell energy prefactor; numerators and the spatial measure are separate.";
    if (data.scope === "family") explorer.querySelector("summary").textContent = "Explore graph";
    const internalEdges = data.edges.filter((edge) =>
      data.orientations.some((o) =>
        ["default", "reversed"].includes(o.directions[edge.id]),
      ),
    );
    const directionKey = (directions) =>
      internalEdges.map((edge) => directions[edge.id] || "absent").join(",");
    const orientationByDirections = new Map(
      data.orientations.map((o, index) => [directionKey(o.directions), index]),
    );
    function flipTarget(edgeId) {
      const directions = { ...data.orientations[state.orientation].directions };
      if (!["default", "reversed"].includes(directions[edgeId]))
        return undefined;
      directions[edgeId] =
        directions[edgeId] === "reversed" ? "default" : "reversed";
      return orientationByDirections.get(directionKey(directions));
    }
    function paletteFor(term) {
      const palette = {},
        used = new Set();
      for (const id of new Set(term)) {
        const slot = state.palette[id];
        if (Number.isInteger(slot) && slot > 0 && !used.has(slot)) {
          palette[id] = slot;
          used.add(slot);
        }
      }
      for (const id of new Set(term))
        if (!palette[id]) {
          let slot = 1;
          while (used.has(slot)) slot++;
          palette[id] = slot;
          used.add(slot);
        }
      return palette;
    }
    const instance = "cff-" + Math.random().toString(36).slice(2);
    const eta = (id) =>
      `${data.surfaces[id].kind === "h" ? "H" : "η"}<sub>${data.surfaces[id].index}</sub>`;
    const factorTrees = new Map();
    function factorTree(o) {
      if (!factorTrees.has(o.id))
        factorTrees.set(
          o.id,
          root.expressionDisplay.factorTerms(
            o.terms.map((factors, id) => ({ factors: [...factors, ...o.contributions[id].energies.map(e => `energy-${e}`)], id })),
          ),
        );
      return factorTrees.get(o.id);
    }
    function factoredMath(node, term, selected, key = "root") {
      const active = node.terms.includes(state.family);
      const factors = root.expressionDisplay.powers(node.factors)
        .map(([id, power], index) => {
          const exponent = power > 1 ? `<sup data-power-label>${power}</sup>` : "";
          if (typeof id === "string") return root.expressionDisplay.energyFactor(data.energy_html[id.slice(7)], id.slice(7), power);
          if (!active)
            return `<span class="hs-factored-factor" data-factor-id="${id}" data-factor-power="${power}" data-path-active="false">${eta(id)}${exponent}<span class="hs-factor-spacer"></span></span>`;
          return `<button type="button" class="hs-factored-factor" data-factor-id="${id}" data-factor-power="${power}" data-path-active="true" data-surface="${id}" data-factor-key="${key}-${index}" style="--hs-color:${color(id, term)}" aria-label="Select ${data.surfaces[id].kind} surface ${data.surfaces[id].index} on family ${familyId(state.family)}" aria-pressed="${selected.includes(id)}">${eta(id)}${exponent}<span class="hs-swatch"></span></button>`;
        })
        .join("");
      const leaf = !node.children.length,
        contribution = leaf ? data.orientations[state.orientation].contributions[node.terms[0]] : null,
        coefficient = contribution?.coefficient || "1",
        numerator = contribution?.numerator_html || "1",
        value = `${coefficient === "1" ? "" : coefficient === "-1" ? "−" : coefficient.replaceAll("-", "−") + (numerator !== "1" ? " · " : "")}${numerator === "1" && coefficient !== "1" && coefficient !== "-1" ? "" : numerator}`;
      const explanation = contribution ? Object.entries(contribution.energy_map).map(([edge, value]) => `q${edge}⁰ = ${value}`).join("; ") : "";
      const fraction = factors
        ? root.expressionDisplay.fraction(`<span class="hs-contribution-numerator">${value}</span>`, factors, `data-path-active="${active}" data-shared-families="${node.terms.length}"`)
        : "";
      if (!node.children.length)
        return `<span class="hs-factor-leaf" data-family-leaf="${node.terms[0]}" data-coefficient="${coefficient}" title="${explanation.replaceAll("&", "&amp;").replaceAll('"', "&quot;").replaceAll("<", "&lt;")}">${fraction || `<span class="hs-contribution-numerator">${value}</span>`}<span class="hs-leaf-label" data-path-active="${active}">F${familyId(node.terms[0])}</span></span>`;
      const branches = node.children
        .map(
          (child, index) =>
            `<span class="hs-factor-summand">${index ? '<span aria-hidden="true">+</span>' : ""}${factoredMath(child, term, selected, `${key}-${index}`)}</span>`,
        )
        .join("");
      const bracket = `<span class="hs-factored-bracket"><span class="hs-bracket-edge" aria-hidden="true"></span><span class="hs-factored-sum">${branches}</span><span class="hs-bracket-edge" aria-hidden="true"></span></span>`;
      return `<span class="hs-factor-node">${fraction}${fraction ? '<span aria-hidden="true">·</span>' : ""}${bracket}</span>`;
    }
    const definition = (s) => s.expression_html;
    const color = (id, term) => {
      const slot = paletteFor(term)[id];
      return slot <= 7
        ? `var(--hs-${slot})`
        : `light-dark(hsl(${(slot * 137.508) % 360} 55% 38%),hsl(${(slot * 137.508) % 360} 65% 73%))`;
    };

    // Linnet's hidden CFF geometry bank shares the drawing's coordinates. It
    // holds every Kurvst band offset, midpoint frame and surface outline the
    // explorer shows, so the browser clones paths instead of measuring them.
    const template = root.querySelector("[data-drawing]").content;
    const native = template.querySelector("svg");
    const bank = native.querySelector("[data-linnet-energy-geometry]");
    bank?.remove();
    // Index the bank once: bands by edge, flow, slot and spacing, outlines
    // by surface and level.
    const bandPaths = new Map(
      [...(bank?.querySelectorAll("[data-band-edge]") || [])].map((path) => [
        `${path.dataset.bandEdge}|${path.dataset.flow}|${Number(path.dataset.slot)}|${path.dataset.bandSpacing}`,
        path.getAttribute("d"),
      ]),
    );
    const contours = new Map(
      [...(bank?.querySelectorAll("[data-contour-surface]") || [])].map((contour) => [
        `${contour.dataset.contourSurface}|${contour.dataset.contourLevel}`,
        contour,
      ]),
    );
    const halves = new Map();
    for (const path of bank?.querySelectorAll("[data-mini-halfedge]") || []) {
      const edge = Number(path.dataset.edge);
      if (!halves.has(edge)) halves.set(edge, []);
      halves.get(edge).push({
        edge,
        owner: Number(path.dataset.owner),
        flow: path.dataset.flow,
        d: path.getAttribute("d"),
      });
    }
    const frames = new Map(
      [...(bank?.querySelectorAll("[data-midpoint-edge]") || [])].map((frame) => [
        Number(frame.dataset.midpointEdge),
        {
          x: Number(frame.dataset.x),
          y: Number(frame.dataset.y),
          angle: Number(frame.dataset.angle),
        },
      ]),
    );
    const vertices = [...native.querySelectorAll("[data-linnet-node]")].map((node) => {
      const box = node.localName === "rect",
        number = (name) => Number(node.getAttribute(name));
      return {
        id: Number(node.dataset.linnetNode),
        x: box ? number("x") + number("width") / 2 : number("cx"),
        y: box ? number("y") + number("height") / 2 : number("cy"),
        r: box ? Math.max(number("width"), number("height")) / 2 : number("r"),
      };
    });
    // Bank slots are half band spacings in [-2, 2]: five surfaces bounding one
    // edge fit, and any further ones share the outermost slots.
    const bandPath = (edge, flow, slot, spacing) => {
      const clamped = Math.max(-2, Math.min(2, Math.round(slot * 2) / 2)) + 0;
      return bandPaths.get(`${edge}|${flow}|${clamped}|${spacing}`);
    };
    // A displayed surface marks each edge it cuts with a band on the half
    // inside it. Slots follow the surface order, so both halves agree.
    function bands(displayed, term, spacing) {
      const marks = [];
      for (const edge of data.edges) {
        const boundary = displayed.filter((id) =>
          data.surfaces[id].support.includes(edge.id),
        );
        for (const half of halves.get(edge.id) || [])
          boundary.forEach((id, index) => {
            if (!data.surfaces[id].v.includes(half.owner)) return;
            const d = bandPath(
              edge.id,
              half.flow,
              index - (boundary.length - 1) / 2,
              spacing,
            );
            if (d)
              marks.push(
                element("path", {
                  d,
                  fill: "none",
                  style: `stroke:${color(id, term)}`,
                  "stroke-width": spacing === "mini" ? 3.2 : 2.4,
                  "stroke-linecap": "round",
                  "data-boundary-half": edge.id,
                  "data-owner": half.owner,
                  "data-surface": id,
                }),
              );
          });
      }
      return marks;
    }
    function rings(displayed, term) {
      const marks = [];
      for (const { id: vertex, x, y, r } of vertices) {
        const members = displayed.filter((id) => data.surfaces[id].v.includes(vertex));
        members.forEach((id, index) => {
          const attrs = {
            fill: "none",
            style: `stroke:${color(id, term)}`,
            "stroke-width": 2.5,
            "data-node-membership": id,
            "data-vertex": vertex,
          };
          if (members.length === 1) {
            marks.push(element("circle", { ...attrs, cx: x, cy: y, r }));
            return;
          }
          const a = -Math.PI / 2 + (index * 2 * Math.PI) / members.length + 0.035,
            b = -Math.PI / 2 + ((index + 1) * 2 * Math.PI) / members.length - 0.035;
          marks.push(
            element("path", {
              ...attrs,
              d: `M ${x + r * Math.cos(a)} ${y + r * Math.sin(a)} A ${r} ${r} 0 0 1 ${x + r * Math.cos(b)} ${y + r * Math.sin(b)}`,
            }),
          );
        });
      }
      return marks;
    }
    // Native outlines at the nesting level Rust assigned in this family, outer
    // ones first so inner tints stay visible on top.
    function regions(displayed, term, levels) {
      return displayed
        .filter((id) => data.surfaces[id].v.length && levels[id] !== undefined)
        .sort((a, b) => levels[b] - levels[a] || a - b)
        .flatMap((id) => {
          const level = levels[id],
            contour = contours.get(`${id}|${level}`);
          if (!contour) return [];
          const paint = color(id, term);
          const region = element("path", {
            d: contour.getAttribute("d"),
            "fill-rule": "evenodd",
            "data-shading-surface": id,
          });
          if (state.contours) {
            region.setAttribute(
              "style",
              `fill:${paint};fill-opacity:.09;stroke:${paint};stroke-width:1.6;stroke-linejoin:round`,
            );
            region.dataset.outlineSurface = id;
            region.dataset.outlineLevel = level;
            region.dataset.contourNodes = contour.dataset.contourNodes;
            region.dataset.contourEdges = contour.dataset.contourEdges;
          } else region.setAttribute("style", `fill:${paint};fill-opacity:.14;stroke:none`);
          return [region];
        });
    }
    function arrows(o, mini) {
      const marks = [];
      for (const edge of internalEdges) {
        const frame = frames.get(edge.id);
        if (!frame) continue;
        const reversed = o.directions[edge.id] === "reversed",
          shape = mini ? MINI_ARROW : ARROW;
        const arrow = element("g", {
          transform: `translate(${frame.x} ${frame.y}) rotate(${frame.angle + (reversed ? 180 : 0)})`,
          "data-arrow-edge": edge.id,
        });
        arrow.append(element("path", { d: shape, class: "hs-arrow-mark" }));
        if (!mini && data.scope === "representation") {
          arrow.classList.add("hs-arrowhead");
          arrow.dataset.flipEdge = edge.id;
          arrow.setAttribute("role", "button");
          arrow.setAttribute("tabindex", "0");
          arrow.setAttribute(
            "aria-disabled",
            String(flipTarget(edge.id) === undefined),
          );
          const label = `Reverse e${edge.id}: v${reversed ? edge.target : edge.source} → v${reversed ? edge.source : edge.target}`;
          arrow.setAttribute("aria-label", label);
          const title = element("title");
          title.textContent = label;
          arrow.prepend(title);
          arrow.append(element("path", { d: shape, class: "hs-arrow-hit" }));
        } else arrow.setAttribute("pointer-events", "none");
        marks.push(arrow);
      }
      return marks;
    }

    // Family previews draw the bank's half-edges extended to small vertex dots.
    // Center the vertices rather than letting asymmetric external legs shift
    // the graph, keeping room for the outermost bands on both sides.
    let miniBox;
    function miniViewBox() {
      if (miniBox) return miniBox;
      const points = [
        ...[...halves.values()].flat().flatMap((half) => coordinates(half.d)),
        ...vertices.map(({ x, y }) => [x, y]),
      ];
      const center = (axis) => {
        const values = (vertices.length ? vertices.map((v) => [v.x, v.y]) : points).map((p) => p[axis]);
        return values.length ? (Math.min(...values) + Math.max(...values)) / 2 : 0;
      };
      const cx = center(0),
        cy = center(1),
        half = (axis, middle) => Math.max(0, ...points.map((p) => Math.abs(p[axis] - middle))) + 12;
      const hw = half(0, cx),
        hh = half(1, cy);
      miniBox = `${cx - hw} ${cy - hh} ${2 * hw} ${2 * hh}`;
      return miniBox;
    }
    function preview(host, term) {
      const o = data.orientations[state.orientation];
      const svg = element("svg", {
        viewBox: miniViewBox(),
        preserveAspectRatio: "xMidYMid meet",
        "aria-hidden": "true",
      });
      const edges = element("g", { "data-mini-edges": "" });
      for (const half of [...halves.values()].flat())
        edges.append(
          element("path", {
            d: half.d,
            "data-edge": half.edge,
            "data-owner": half.owner,
            "data-flow": half.flow,
          }),
        );
      const marks = element("g", { "data-bands": "" });
      marks.append(...bands([...new Set(term)], term, "mini"));
      svg.append(
        edges,
        marks,
        ...vertices.map(({ id, x, y }) =>
          element("circle", { cx: x, cy: y, r: 4.2, "data-linnet-node": id }),
        ),
        ...arrows(o, true),
      );
      host.replaceChildren(svg);
    }

    // Linnet supplies structural carriers separately from the painted particle
    // lines. Their metadata identifies the physical edge and the owning vertex.
    native.dataset.linnetViewportHeight = "175";
    // Compact widget output carries no runtime script, only a detail table,
    // read before scripts leave the template.
    const navigationScript = native.querySelector("script:not([data-linnet-details])");
    const navigation = navigationScript?.textContent || "";
    const navigationType = navigationScript?.getAttribute("type");
    const carriers = [...native.querySelectorAll("[data-linnet-carrier]")].map(
      (anchor) => ({
        ...root.expressionDisplay.detail(anchor),
        d: anchor.querySelector("path").getAttribute("d"),
      }),
    );
    native.querySelectorAll("script").forEach((el) => el.remove());
    native
      .querySelectorAll("a:not([data-linnet-carrier]),:scope > path")
      .forEach((el) => el.remove());
    native.querySelectorAll("[data-linnet-carrier]").forEach((el) => {
      el.removeAttribute("data-linnet-kind");
    });
    native.querySelectorAll("[fill]").forEach((el) => {
      if (!["none", "transparent"].includes(el.getAttribute("fill")))
        el.setAttribute("fill", "var(--hs-fg)");
    });
    native.querySelectorAll("[stroke]").forEach((el) => {
      if (!["none", "transparent"].includes(el.getAttribute("stroke")))
        el.setAttribute("stroke", "var(--hs-muted)");
    });
    for (const c of carriers)
      native.insertBefore(
        element("path", {
          d: c.d,
          fill: "none",
          stroke: "var(--hs-muted)",
          "stroke-width": 1,
          "data-edge": c.edge,
          "data-owner": c.node,
          "data-flow": c.flow,
        }),
        native.firstChild,
      );
    // The graph mounts once, on first expansion, and keeps its camera: later
    // orientation, family and surface changes only replace the overlay layers.
    let viewer = null,
      layers = null;
    function mount(host) {
      const svg = template.cloneNode(true).querySelector("svg");
      // Prefix IDs so repeated displays on one page keep their references apart.
      const ids = new Map();
      svg.querySelectorAll("[id]").forEach((el) => {
        const old = el.id;
        el.id = `${instance}-${old}`;
        ids.set(old, el.id);
      });
      svg.querySelectorAll("*").forEach((el) =>
        [...el.attributes].forEach((attr) => {
          let value = attr.value;
          if (value.startsWith("#") && ids.has(value.slice(1)))
            value = "#" + ids.get(value.slice(1));
          value = value.replace(/url\(#([^)]+)\)/g, (match, id) =>
            ids.has(id) ? `url(#${ids.get(id)})` : match,
          );
          if (value !== attr.value)
            el.setAttributeNS(attr.namespaceURI, attr.name, value);
        }),
      );
      svg.setAttribute("role", "group");
      const content = element("g", { "data-cff-drawing": "" });
      for (const child of [...svg.children])
        if (child.localName !== "style") content.append(child);
      layers = {
        regions: element("g", { "data-cff-regions": "", "pointer-events": "none" }),
        bands: element("g", { "data-bands": "", "pointer-events": "none" }),
        rings: element("g", { "data-cff-rings": "", "pointer-events": "none" }),
        arrows: element("g", { "data-cff-arrows": "" }),
      };
      content.prepend(layers.regions);
      content.append(layers.bands, layers.rings, layers.arrows);
      svg.append(content);
      host.replaceChildren(svg);
      // As in diagram collections, cloned template scripts need activation.
      if (navigation) {
        const script = document.createElement("script");
        if (navigationType) script.type = navigationType;
        script.textContent = navigation;
        host.append(script);
      }
      if (svg.linnetSelection === undefined)
        document.dispatchEvent(new Event("linnet:activate"));
      viewer = svg;
    }
    function paint(o, term, selected) {
      if (!viewer) mount(root.querySelector("[data-graph]"));
      viewer.setAttribute(
        "aria-label",
        `Energy-flow orientation ${o.id}; ${selected.length} selected surfaces. Rings mark vertex membership.`,
      );
      layers.regions.replaceChildren(...regions(selected, term, o.levels[state.family] || {}));
      layers.bands.replaceChildren(...bands(selected, term, "standard"));
      layers.rings.replaceChildren(...rings(selected, term));
      layers.arrows.replaceChildren(...arrows(o, false));
    }

    // Exports copy the displayed drawing with its computed presentation
    // inlined, over the current paper color, framed like the native SVG.
    function exportedSvg() {
      const content = viewer?.querySelector("[data-cff-drawing]");
      if (!content) return null;
      const copy = content.cloneNode(true),
        originals = [content, ...content.querySelectorAll("*")],
        copies = [copy, ...copy.querySelectorAll("*")],
        dropped = [];
      originals.forEach((original, index) => {
        const target = copies[index];
        // Definitions are referenced, not painted; keep them as authored.
        if (original.closest("defs")) return;
        const computed = getComputedStyle(original);
        if (computed.display === "none" || original.classList.contains("hs-arrow-hit")) {
          dropped.push(target);
          return;
        }
        target.setAttribute(
          "style",
          EXPORTED.map((name) => `${name}:${computed.getPropertyValue(name)}`).join(";"),
        );
        for (const name of ["class", "role", "tabindex", "aria-disabled", "aria-label"])
          target.removeAttribute(name);
      });
      dropped.forEach((el) => el.remove());
      const probe = element("rect", { style: "fill:var(--hs-bg)" });
      viewer.append(probe);
      const paper = getComputedStyle(probe).fill;
      probe.remove();
      const [x, y, width, height] = (native.getAttribute("viewBox") || "0 0 0 0")
        .split(/[\s,]+/)
        .map(Number);
      const svg = element("svg", {
        viewBox: `${x} ${y} ${width} ${height}`,
        width,
        height,
      });
      svg.append(element("rect", { x, y, width, height, fill: paper }), copy);
      return new XMLSerializer().serializeToString(svg);
    }
    function status(text, error = false) {
      message = text;
      messageError = error;
      const node = root.querySelector("[data-status]");
      node.textContent = text;
      node.dataset.error = String(error);
    }
    async function exportGraph(kind) {
      const text = exportedSvg();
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
      const o = data.orientations[state.orientation];
      const saved = root.expressionDisplay.download(
        `${(data.name || "cff").replace(/[^\w.-]+/g, "-")}-orientation-${o.id}-family-${familyId(state.family)}.svg`,
        text,
      );
      if (saved) status("Downloaded the displayed graph as SVG.");
      else status("Downloading is blocked in this sandboxed frame; use Copy SVG.", true);
    }

    function renderInputs(product, o) {
      const singleFamily = data.scope === "family";
      product.querySelector(".hs-family-bar").hidden = singleFamily || !o.terms.length;
      product.querySelector("[data-family-previews]").hidden = singleFamily;
      if (singleFamily) return;
      const start = state.familyPage * 3,
        end = Math.min(start + 3, o.terms.length);
      product.querySelector("[data-page-range]").textContent =
        `${start + 1}–${end} of ${o.terms.length}`;
      product.querySelector('[data-page-step="-1"]').disabled = start === 0;
      product.querySelector('[data-page-step="1"]').disabled =
        end === o.terms.length;
      const previews = product.querySelector("[data-family-previews]");
      previews.innerHTML = o.terms
        .slice(start, end)
        .map(
          (term, j) =>
            `<button type="button" class="hs-family-choice" data-choose-family="${start + j}" aria-label="Choose family ${familyId(start + j)}" aria-pressed="${state.family === start + j}"><span class="hs-family-label">F${familyId(start + j)}</span><div class="hs-mini" data-preview-family="${start + j}"></div></button>`,
        )
        .join("");
      previews.querySelectorAll("[data-preview-family]").forEach((host) => {
        preview(host, o.terms[Number(host.dataset.previewFamily)]);
      });
    }

    function render() {
      const o = data.orientations[state.orientation],
        term = o.terms[state.family] || [],
        selected = [...new Set(term)].filter((id) =>
          state.surfaces.includes(id),
        );
      state.palette = paletteFor(term);
      const product = root;
      {
        product.querySelector("[data-status]").textContent = message;
        product.querySelector("[data-status]").dataset.error =
          String(messageError);
        // Hidden SVGs have no useful viewport to measure. Initialize and refresh
        // the graph only when expanded, retaining its camera across toggles.
        if (explorer.open) {
          renderInputs(product, o);
          paint(o, term, selected);
        }
        product.querySelector("[data-total-sum]").hidden = data.scope !== "representation";
        product.querySelector("[data-total-sum]").innerHTML = data.scope === "representation"
          ? root.expressionDisplay.sum({
            ids: data.orientations.map((o) => o.id),
            current: state.orientation,
            symbol: "C",
            total: "C",
            label: "Orientation",
            onSelect(index) {
              chooseOrientation(index);
              render();
            },
            onInvalid() {
              message = "Enter an orientation ID retained in this result.";
              messageError = true;
              render();
            },
          }) : "";
        const tree = o.terms.length ? factorTree(o) : null,
          shared = tree?.factors.length || 0;
        product.querySelector("[data-orientation-sum]").innerHTML =
          `<div class="hs-sum-label" ${data.scope === "family" ? "hidden" : ""}>${o.terms.length} ${o.terms.length === 1 ? "family" : "families"}${o.terms.length > 1 && shared ? ` · ${shared} shared ${shared === 1 ? "factor" : "factors"}` : ""}</div><div class="hs-factored-equation" aria-label="Factored denominator expression for orientation ${o.id}, with family ${familyId(state.family)} highlighted"><span class="hs-factored-lhs">${data.scope === "family" ? `F<sub>${o.id},${familyId(state.family)}</sub>` : `C<sub>${o.id}</sub>`} =</span>${data.generalized ? (data.normalization === "1" ? "" : `<span>${data.normalization_html}</span><span>·</span>`) : data.energy_edges.length ? root.expressionDisplay.fraction(data.energy_edges.length % 2 ? "−1" : "1", `<span class="hs-energy">∏<sub>e</sub> 2${data.energy_html.e}</span>`, `title="On-shell factors for edges ${data.energy_edges.join(", ")}"`) + "<span>·</span>" : ""}${tree ? factoredMath(tree, term, selected) : "0"}</div>`;
        product.querySelector("[data-contours]").checked = state.contours;
        product.querySelector("[data-multiple]").checked = state.multiple;
        product.querySelector("[data-selection-count]").textContent =
          `${selected.length} surface${selected.length === 1 ? "" : "s"} selected`;
        product.querySelector("[data-detail]").innerHTML = selected.length
          ? selected
              .map((id) => {
                const surface = data.surfaces[id];
                return `<div class="hs-definition-row" style="--hs-color:${color(id, term)}" data-definition="${id}"><div class="hs-definition">${eta(id)} = ${definition(surface)}</div><div class="hs-sets">${surface.origin === "helper" ? "Algebraic helper · no graph region" : surface.numerator_only ? "Numerator factor" : surface.v.length ? `Inside {${surface.v.join(", ")}}` : "No graph region"}</div></div>`;
              })
              .join("")
          : '<span class="hs-muted">Select a surface to inspect its definition.</span>';
      }
    }
    explorer.addEventListener("toggle", () => {
      if (explorer.open && data.orientations.length) render();
    });
    function chooseFamily(index) {
      const term = data.orientations[state.orientation].terms[index] || [];
      const old = state.surfaces,
        dropped = old.filter((id) => !term.includes(id));
      state.family = index;
      state.familyPage = Math.floor(index / 3);
      state.surfaces = [...new Set(term)].filter((id) => old.includes(id));
      message = dropped.length
        ? `Unavailable in this family: ${dropped.map((id) => (data.surfaces[id].kind === "h" ? "H" : "η") + data.surfaces[id].index).join(", ")}.`
        : "";
      messageError = false;
    }
    function chooseOrientation(index) {
      const previous =
        data.orientations[state.orientation].terms[state.family] || [];
      const o = data.orientations[index];
      const scores = o.terms.map(
        (term) =>
          (previous.length + 1) *
            term.filter((id) => state.surfaces.includes(id)).length +
          term.filter((id) => previous.includes(id)).length,
      );
      state.orientation = index;
      chooseFamily(Math.max(0, scores.indexOf(Math.max(...scores))));
    }
    root.addEventListener("keydown", (event) => {
      if (
        (event.key === "Enter" || event.key === " ") &&
        event.target.matches("[data-flip-edge]")
      ) {
        event.preventDefault();
        event.target.dispatchEvent(new MouseEvent("click", { bubbles: true }));
        return;
      }
    });
    root.addEventListener("change", (event) => {
      const product = event.target.closest(".feynkit-cff-result");
      if (!product) return;
      if (event.target.matches("[data-contours]"))
        state.contours = event.target.checked;
      else if (event.target.matches("[data-multiple]"))
        state.multiple = event.target.checked;
      else return;
      const term =
        data.orientations[state.orientation].terms[state.family] || [];
      state.surfaces = [...new Set(term)].filter((id) =>
        state.surfaces.includes(id),
      );
      render();
    });
    root.addEventListener("click", (event) => {
      const product = event.target.closest(".feynkit-cff-result");
      if (!product) return;
      const exporter = event.target.closest("[data-export]");
      if (exporter) {
        exportGraph(exporter.dataset.export);
        return;
      }
      const action = event.target.closest(
        "[data-flip-edge],[data-choose-family],[data-page-step]",
      );
      if (action) {
        let focusSelector = "";
        if (action.hasAttribute("data-flip-edge")) {
          const edge = Number(action.dataset.flipEdge),
            next = flipTarget(edge);
          if (next === undefined) {
            message = `Reversing e${edge} is unavailable (a directed cycle or excluded orientation).`;
            messageError = true;
          } else chooseOrientation(next);
          focusSelector = `[data-graph] [data-flip-edge="${edge}"]`;
        } else if (action.hasAttribute("data-choose-family")) {
          chooseFamily(Number(action.dataset.chooseFamily));
          focusSelector = `[data-family-previews] [data-choose-family="${state.family}"]`;
        } else if (action.hasAttribute("data-page-step")) {
          state.familyPage += Number(action.dataset.pageStep);
          focusSelector = `[data-page-step="${action.dataset.pageStep}"]`;
        }
        render();
        product.querySelector(focusSelector)?.focus({ preventScroll: true });
        return;
      }
      const target = event.target.closest("[data-surface]");
      if (!target) return;
      const id = Number(target.dataset.surface);
      if (event.shiftKey || state.multiple)
        state.surfaces = state.surfaces.includes(id)
          ? state.surfaces.filter((other) => other !== id)
          : [...state.surfaces, id];
      else state.surfaces = [id];
      render();
      if (target.dataset.factorKey)
        product
          .querySelector(`[data-factor-key="${target.dataset.factorKey}"]`)
          ?.focus({ preventScroll: true });
    });
    if (data.orientations.length) render();
    else {
      for (const child of [...root.children])
        if (
          !["HEADER", "SCRIPT", "TEMPLATE", "NOSCRIPT"].includes(child.tagName)
        )
          child.remove();
      const empty = document.createElement("p");
      empty.textContent = "C = 0 · No orientations retained.";
      root.append(empty);
    }
  };
  const startAll = () => document.querySelectorAll(".feynkit-cff-result").forEach(start);
  document.addEventListener("linnet:rendered", startAll);
  startAll();
})();
