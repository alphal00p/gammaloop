(() => {
  "use strict";

  const workbench = document.querySelector("[data-lu-workbench]");
  // Only known while this script first runs: the base of the diagram asset.
  const scriptUrl = document.currentScript?.src ?? document.baseURI;
  const find = selector => workbench.querySelector(selector);
  const cuts = [...workbench.querySelectorAll("[data-lu-cut]")];
  const graph = find(".lu-graph");
  const plane = find(".lu-plane");
  const plot = find(".lu-plot");
  const strip = find(".lu-strip");
  const angle = find("#lu-phi");
  const ratio = find("#lu-ratio");
  const play = find(".lu-play");
  const presets = [...workbench.querySelectorAll("[data-limit]")];
  const { PI, cos, sin, abs, log10 } = Math;
  const rad = PI / 180;
  const start = Number(angle.min) * rad;
  const end = Number(angle.max) * rad;
  const clamp = (v, lo, hi) => Math.max(lo, Math.min(v, hi));
  const round = v => Math.round(v * 10) / 10;
  let phi = angle.valueAsNumber * rad;
  let x = ratio.valueAsNumber;
  let pinned = null;
  let hovered = null;
  let animation = 0;

  // Massless scalar double triangle in units of |q₁| = Q/2 = 1.
  // b = E₃ = E₂, c = half the three-body energy, so the on-shell
  // scales are 1, 1/c, 1/c, 1/b. Rationalize all three small gaps.
  function evaluate(x, phi) {
    const b = Math.hypot(1 + x * cos(phi), x * sin(phi));
    const c = (1 + b + x) / 2;
    const delta = x * (x + 2 * cos(phi)) / (1 + b); // b - 1
    const left = phi === PI ? 0 : 2 * x * cos(phi / 2) ** 2 / (1 + b - x); // c - 1
    const right = 2 * x * sin(phi / 2) ** 2 / (1 + x + b); // c - b
    const scale = 2 / (PI * b * x);
    const regular = 1 / (c * (1 + b));
    const gb = 1 / (1 + b * b);
    const gc = 1 / (1 + c * c);
    const virtualL = scale * (1 / (delta * left) - regular);
    const virtualR = scale * 4 * gb ** 2 * (-1 / (delta * right) - regular);
    const real = scale * 2 * gc ** 2 / (left * right);

    // With g(z) = 1/(1+z²), F(z) = π h(1/z)/z² = 4g(z)², the pole
    // terms sum to the second divided difference F[1,b,c]. The product
    // rule gives this form without small denominators, even at a pinch.
    const g1b = -(1 + b) * gb / 2;
    const gbc = -(b + c) * gb * gc;
    const g1bc = (b + c + b * c - 1) * gb * gc / 2;
    const sum = scale * (4 * ((0.5 + gc) * g1bc + g1b * gbc) - (1 + 4 * gb ** 2) * regular);
    return { values: [virtualL, real, real, virtualR], sum, scales: [1, 1 / c, 1 / c, 1 / b] };
  }

  const limits = {
    quark: { label: "Collinear · 𝑞₅ ∥ 𝑞₁", cuts: [1, 2, 3] },
    threshold: { label: "Threshold · 𝐸₃ = 𝐸₁", cuts: [0, 3] },
    antiquark: { label: "Collinear · 𝑞₅ ∥ 𝑞₃", cuts: [0, 1, 2] },
    soft: { label: "Soft gluon · |𝑞₅| → 0", cuts: [0, 1, 2, 3] },
  };

  function poles() {
    const threshold = Math.acos(-x / 2);
    return [0, threshold, PI, 2 * PI - threshold];
  }

  function regime() {
    if (x <= 0.085) return "soft";
    if (abs(phi) < 0.14) return "quark";
    if (abs(phi - PI) < 0.14) return "antiquark";
    const [, t, , u] = poles();
    if (Math.min(abs(phi - t), abs(phi - u)) < 0.06) return "threshold";
    return null;
  }

  const line = (x1, y1, x2, y2, cls) =>
    `<path class="${cls}" d="M${x1} ${y1}L${x2} ${y2}"/>`;
  const label = (x, y, text, cls = "", anchor = "middle") =>
    `<text class="${cls}" x="${x}" y="${y}" text-anchor="${anchor}">${text}</text>`;
  const arrow = (x, y, angle) =>
    `<path class="lu-arrow" transform="translate(${x} ${y}) rotate(${angle})" d="M0 0l-10 -4v8Z"/>`;

  // Linnest draws the double triangle of tests/resources/graphs/double_triangle.dot
  // into assets/lu-workbench-graph.json, in page pixels: Kurvst photon waves,
  // gluon coil and quark arrows, every propagator whole and split open by the
  // bare cut gap, and every cut with its dashed curve and the flag it flies
  // toward the final state. A selected cut opens its own propagators. The
  // labels come last, so their halo keeps them legible where a cut passes.
  function drawGraph({ viewBox, vertices, photons, propagators, cuts: contours }) {
    graph.setAttribute("viewBox", viewBox.join(" "));
    graph.style.aspectRatio = `${viewBox[2]} / ${viewBox[3]}`;
    const path = (cls, d) => d ? `<path class="${cls}" d="${d}"/>` : "";
    const momentum = i => "𝑞" + "₁₂₃₄₅"[i];
    graph.innerHTML = `
      ${photons.map(d => path("lu-photon", d)).join("")}
      ${propagators.map(({ particle, whole, head, split, splitHead }, i) => `
        <g class="lu-${particle}" data-edge="${i + 1}">
          <g class="lu-whole">${path("lu-edge", whole)}${path("lu-arrow", head)}</g>
          <g class="lu-split">${split.map(d => path("lu-edge", d)).join("")}${path("lu-arrow", splitHead)}</g>
        </g>`).join("")}
      ${vertices.map(([x, y]) => `<circle class="lu-vertex" cx="${x}" cy="${y}" r="4"/>`).join("")}
      ${contours.map(({ curve, dash, flag, tag: [x, y] }, i) => `
        <g class="lu-c${i}" data-contour="${i}">
          <path class="lu-contour" d="${curve}" stroke-dasharray="${dash.join(" ")}"/>
          ${path("lu-flag", flag)}
          <path class="lu-cut-hit" d="${curve}"><title>${cuts[i].querySelector("strong").textContent}</title></path>
          ${label(x, y, cuts[i].dataset.tag, "lu-tag")}
        </g>`).join("")}
      ${propagators.map(({ label: [x, y] }, i) => label(x, y, momentum(i), "lu-math")).join("")}`;
  }

  function selectCut() {
    const selected = hovered ?? pinned;
    cuts.forEach((row, i) => {
      row.setAttribute("aria-pressed", String(i === pinned));
      row.classList.toggle("lu-active", i === selected);
      find(`[data-contour="${i}"]`).classList.toggle("lu-active", i === selected);
      find(`.lu-curve.lu-c${i}`).classList.toggle("lu-active", i === selected);
    });
    graph.querySelectorAll("[data-edge]").forEach(edge => {
      const onShell = selected !== null && cuts[selected].dataset.edges.includes(edge.dataset.edge);
      edge.classList.toggle("lu-active", onShell);
      cuts.forEach((_, i) => edge.classList.toggle(`lu-c${i}`, onShell && i === selected));
    });
  }

  function bindCuts() {
    cuts.forEach((row, i) => {
      for (const el of [row, find(`[data-contour="${i}"]`)]) {
        el.addEventListener("click", () => {
          pinned = pinned === i ? null : i;
          selectCut();
          buildPlane();
          drawPlane();
          syncRegimeLoci(regime());
        });
        el.addEventListener("pointerenter", event => {
          if (event.pointerType !== "mouse") return;
          hovered = i;
          selectCut();
        });
        el.addEventListener("pointerleave", () => {
          hovered = null;
          selectCut();
        });
      }
    });
  }

  // All quantities are rounded independently. Mute only the leading places
  // above the order of magnitude of the sum.
  function format(value, order = Infinity) {
    const sign = value < 0 ? "−" : "+";
    if (!Number.isFinite(value)) return sign + "∞";
    const magnitude = abs(value);
    if (magnitude >= 1e8) return sign + magnitude.toExponential(4);
    const [whole, fraction] = magnitude.toFixed(3).split(".");
    const keep = Math.max(1, order + 1);
    const digits = whole.replace(/\B(?=(\d{3})+$)/g, " ");
    if (whole.length <= keep) return sign + digits + "." + fraction;
    const split = digits.length - keep - Math.floor((keep - 1) / 3);
    return sign + "<i>" + digits.slice(0, split) + "</i>" + digits.slice(split) + "." + fraction;
  }

  function drawLedger({ values, sum, scales }) {
    const order = Math.floor(log10(abs(sum)));
    cuts.forEach((row, i) => {
      row.querySelector(".lu-scale").textContent = scales[i].toFixed(scales[i] >= 9.9995 ? 2 : 3);
      row.querySelector(".lu-value").innerHTML = format(values[i], order);
    });
    find(".lu-total .lu-value").textContent = format(sum);
    const total = values.reduce((acc, v) => acc + abs(v), 0);
    const digits = log10(total / abs(sum));
    find(".lu-count").textContent = Number.isFinite(digits) ? digits.toFixed(1) : "∞";
    find(".lu-track span").style.transform = `scaleX(${Math.min(1, digits / 12)})`;
  }

  // Coordinates in units of |q₁|. Selecting a cut switches the momentum plane to
  // that cut's on-shell final state and steers its corresponding particle while
  // keeping the exact same underlying (x, φ) two-loop momentum point.
  const originX = 180, originY = 124, unit = 84;
  function planeMode() {
    if (pinned === 0) return { cut: 0, handle: "q3", sym: "𝑞₃", eq: "𝐸₃ = 𝐸₁" };
    if (pinned === 2) return { cut: 2, handle: "q2", sym: "𝑞₂", eq: "𝐸₂ = 𝐸₁" };
    if (pinned === 3) return { cut: 3, handle: "q2", sym: "𝑞₂", eq: "𝐸₂ = 𝐸₁" };
    return { cut: pinned, handle: "q5", sym: "𝑞₅", eq: "𝐸₃ = 𝐸₁" };
  }
  function syncRegimeLoci(current) {
    plane.querySelectorAll("[data-locus]").forEach(el =>
      el.classList.toggle("lu-near", current === "soft" || current === el.dataset.locus)
    );
  }
  function buildPlane() {
    const mode = planeMode();
    const hint = find(".lu-drag-hint");
    if (hint) hint.innerHTML = `Drag <span class="lu-math">${mode.sym}</span>`;
    plane.setAttribute("class", "lu-plane" + (mode.cut !== null ? ` lu-c${mode.cut}` : ""));
    plane.setAttribute("viewBox", "0 0 360 252");
    const locus = (kind, path, a, b) => `
      <g data-locus="${kind}">
        <path class="lu-locus lu-c${a}" d="${path}"/>
        <path class="lu-locus lu-c${b}" stroke-dashoffset="6" d="${path}"/>
      </g>`;
    const cx = mode.handle === "q5" ? originX - unit : originX;
    const circle = `M${cx - unit} ${originY}a${unit} ${unit} 0 1 0 ${2 * unit} 0a${unit} ${unit} 0 1 0 ${-2 * unit} 0`;
    const antiSeg = mode.handle === "q2"
      ? `M${originX} ${originY}H${originX + unit}M6 231H30`
      : `M${originX - unit} ${originY}H${originX}M6 231H30`;
    const quarkSeg = mode.handle === "q3"
      ? `M${originX - 2 * unit} ${originY}H${originX - unit}M272 231H296`
      : mode.handle === "q2"
        ? `M${originX + unit} ${originY}H${originX + 2 * unit}M272 231H296`
        : `M${originX} ${originY}H${originX + unit}M272 231H296`;
    const lblX = mode.handle === "q5" ? 218 : 308;
    const ptrX = mode.handle === "q5" ? 156 : 240;
    const ptrY = mode.handle === "q5" ? 64 : 64;
    plane.innerHTML = `
      ${line(0, originY, 360, originY, "lu-grid")}
      ${locus("threshold", circle, 0, 3)}
      ${locus("antiquark", antiSeg, 0, 1)}
      ${locus("quark", quarkSeg, 3, 1)}
      ${label(lblX, 24, mode.eq, "lu-math")}
      ${line(lblX - 28, 28, ptrX, ptrY, "lu-axis")}
      ${label(326, 236, "𝑞₅ ∥ 𝑞₁", "lu-math")}
      ${label(60, 236, "𝑞₅ ∥ 𝑞₃", "lu-math")}
      <g class="lu-vectors"></g>`;
  }

  function drawPlane() {
    const mode = planeMode();
    const radius = x * unit;
    const dx = radius * cos(phi), dy = -radius * sin(phi);
    const q1x = originX + unit, q4x = originX - unit;
    const q5x = round(originX + dx), q5y = round(originY + dy);
    const mq5x = round(originX - dx), mq5y = round(originY - dy);
    const q2x = round(q1x + dx), q2y = round(originY + dy);
    const q3x = round(q4x - dx), q3y = round(originY - dy);
    const vec = (tx, ty, text, cls, opts = {}) => {
      const ang = Math.atan2(ty - originY, tx - originX) / rad;
      const lx = clamp(tx + (opts.dx ?? (tx >= originX ? 12 : -12)), 18, 342);
      const ly = clamp(ty + (opts.dy ?? (ty > originY + 6 ? 18 : -12)), 20, 214);
      return `<g class="${cls}">
        ${line(originX, originY, tx, ty, "lu-vector" + (opts.virtual ? " lu-virtual" : ""))}
        ${opts.handle ? `<circle class="lu-handle" cx="${tx}" cy="${ty}" r="7"/>` : arrow(tx, ty, ang)}
        ${label(lx, ly, text, "lu-math")}
      </g>`;
    };
    let content = "";
    if (mode.cut === 0) {
      // Virtual L: q₁, q₄ on shell (back-to-back 2-body); steer virtual loop q₃.
      content = `
        <circle class="lu-ring" cx="${q4x}" cy="${originY}" r="${radius}" stroke-dasharray="2 4"/>
        ${vec(q1x, originY, "𝑞₁", "lu-cut-vec", { dx: 12, dy: -11 })}
        ${vec(q4x, originY, "𝑞₄", "lu-cut-vec", { dx: -12, dy: q3y < originY ? 19 : -11 })}
        ${vec(q3x, q3y, "𝑞₃", "lu-steered", { virtual: true, handle: true })}`;
    } else if (mode.cut === 2) {
      // Real 3′: q₂ + (−q₅) + q₄ = 0 on shell; steer q₂.
      content = `
        <circle class="lu-ring" cx="${q1x}" cy="${originY}" r="${radius}"/>
        <circle class="lu-ring" cx="${originX}" cy="${originY}" r="${radius}" stroke-dasharray="2 4"/>
        ${vec(q4x, originY, "𝑞₄", "", { dx: -12, dy: -11 })}
        ${vec(mq5x, mq5y, "−𝑞₅", "", { dx: mq5x < q2x ? -14 : 14 })}
        ${vec(q2x, q2y, "𝑞₂", "lu-steered", { handle: true })}`;
    } else if (mode.cut === 3) {
      // Virtual R: q₂, q₃ on shell (back-to-back 2-body); steer cut quark q₂.
      content = `
        <circle class="lu-ring" cx="${q1x}" cy="${originY}" r="${radius}"/>
        <circle class="lu-ring" cx="${q4x}" cy="${originY}" r="${radius}" stroke-dasharray="2 4"/>
        ${vec(q1x, originY, "𝑞₁", "lu-ref", { dx: 12, dy: q2y > originY ? -11 : 19 })}
        ${vec(q3x, q3y, "𝑞₃", "lu-cut-vec")}
        ${vec(q2x, q2y, "𝑞₂", "lu-steered", { handle: true })}`;
    } else {
      // Default / Real 3: q₁ + q₅ + q₃ = 0 on shell; steer gluon q₅.
      const towardLeft = q5x < q3x;
      content = `
        <circle class="lu-ring" cx="${originX}" cy="${originY}" r="${radius}"/>
        <circle class="lu-ring" cx="${q4x}" cy="${originY}" r="${radius}" stroke-dasharray="2 4"/>
        ${vec(q1x, originY, "𝑞₁", "", { dx: 12, dy: -11 })}
        ${vec(q3x, q3y, "𝑞₃", "", { dx: towardLeft ? 12 : -12 })}
        ${vec(q5x, q5y, "𝑞₅", "lu-steered", { dx: towardLeft ? -12 : 12, handle: true })}`;
    }
    find(".lu-vectors").innerHTML = content;
  }

  // Logarithmic t* axis includes the largest reachable scale, 1/(1−0.9).
  const scaleX = t => round(26 + 320 * Math.log(t / 0.45) / Math.log(11 / 0.45));
  const laneY = i => 10 + i * 18;
  function buildStrip() {
    strip.setAttribute("viewBox", "0 0 356 100");
    strip.innerHTML = cuts.map((row, i) => `
      ${label(0, laneY(i) + 4, row.dataset.tag, `lu-tag lu-c${i}`, "start")}
      ${line(26, laneY(i), 346, laneY(i), "lu-grid")}`).join("") +
      line(26, 74, 346, 74, "lu-axis") +
      [0.5, 1, 2, 4, 8].map(t =>
        line(scaleX(t), 74, scaleX(t), 79, "lu-axis") + label(scaleX(t), 94, t)
      ).join("") + '<g class="lu-markers"></g>';
  }

  function drawStrip(scales) {
    const positions = scales.map(scaleX);
    let markers = "";
    for (const [a, b] of [[0, 2], [1, 3], [0, 3]]) {
      if (abs(positions[a] - positions[b]) < 3) {
        markers += line(positions[a], laneY(a), positions[b], laneY(b), "lu-pinch");
      }
    }
    find(".lu-markers").innerHTML = markers + positions.map((x, i) =>
      `<rect class="lu-marker lu-c${i}" x="${x - 4.5}" y="${laneY(i) - 4.5}" width="9" height="9"/>`
    ).join("");
  }

  // Use CSS pixels for the sweep so tick labels keep their size at every width.
  const left = 38, top = 26;
  let width, height, plottedX;
  const plotX = p => round(left + width * (p - start) / (end - start));
  const plotY = v => {
    const log = log10(1 + abs(v) / 0.1) / 8;
    return round(top + height * (1 - Math.sign(v) * log) / 2);
  };

  function buildPlot() {
    width = plot.clientWidth - left - 8;
    height = plot.clientHeight - top - 24;
    const ticks = [[0, "0"], [1, "1"], [100, "10²"], [1e4, "10⁴"], [1e6, "10⁶"]];
    let axes = "";
    for (const [value, text] of ticks) {
      for (const sign of value ? [1, -1] : [1]) {
        const y = plotY(sign * value);
        axes += line(left, y, left + width, y, value ? "lu-grid" : "lu-axis");
        axes += label(left - 6, y + 4, (sign < 0 ? "−" : "") + text, "", "end");
      }
    }
    for (const deg of [-90, 0, 90, 180, 270]) {
      const anchor = deg === -90 ? "start" : deg === 270 ? "end" : "middle";
      axes += label(plotX(deg * rad), top + height + 18, deg === -90 ? "−90°" : deg + "°", "", anchor);
    }
    plot.innerHTML = `${axes}
      <rect class="lu-axis" x="${left}" y="${top}" width="${width}" height="${height}"/>
      <defs><clipPath id="lu-bounds">
        <rect x="${left}" y="${top}" width="${width}" height="${height}"/>
      </clipPath></defs>
      <g class="lu-curves"></g><g class="lu-probe"></g>`;
    plottedX = null;
    render();
  }

  function drawCurves() {
    const singular = poles();
    const kinds = ["quark", "threshold", "antiquark", "threshold"];
    const count = Math.max(500, Math.ceil(width * 1.5));
    const points = Array.from({ length: count + 1 }, (_, i) => start + (end - start) * i / count);
    let guides = "";
    singular.forEach((p, i) => {
      // Resolve both one-sided limits; never connect across a virtual pole.
      for (let offset = 1e-9; offset < 0.06; offset *= 2) points.push(p - offset, p + offset);
      const px = plotX(p);
      guides += line(px, top, px, top + height, "lu-pole");
      guides += label(Math.min(px, left + width - 18), 15,
        ["𝑞₅∥𝑞₁", "𝐸₃=𝐸₁", "𝑞₅∥𝑞₃", "𝐸₃=𝐸₁"][i], "lu-math");
    });
    points.sort((a, b) => a - b);
    const paths = ["", "", "", "", ""];
    let next = 0;
    for (const p of points) {
      if (singular.includes(p)) continue;
      const crossing = p > singular[next] ? limits[kinds[next++]].cuts : [];
      const { values, sum } = evaluate(x, p);
      const px = plotX(p);
      [...values, sum].forEach((value, i) => {
        const move = !paths[i] || crossing.includes(i);
        paths[i] += `${move ? "M" : "L"}${px} ${plotY(value)}`;
      });
    }
    const curves = [0, 3, 1, 2, 4].map(i =>
      `<path class="lu-curve lu-${i === 4 ? "sum" : "c" + i}" d="${paths[i]}"/>`
    ).join("");
    find(".lu-curves").innerHTML = guides + `<g clip-path="url(#lu-bounds)">${curves}</g>`;
    plottedX = x;
    selectCut();
  }

  function drawProbe({ values, sum }) {
    const px = plotX(phi);
    find(".lu-probe").innerHTML = line(px, top, px, top + height, "lu-cursor") +
      [...values, sum].map((v, i) =>
        `<circle class="lu-${i === 4 ? "sum" : "c" + i}" cx="${px}" cy="${clamp(plotY(v), top, top + height)}" r="${[4, 5, 2.5, 4, 5][i]}"/>`
      ).join("");
  }

  let previousRegime;
  function render() {
    if (plottedX !== x) drawCurves();
    const result = evaluate(x, phi);
    drawPlane();
    drawProbe(result);
    drawStrip(result.scales);
    drawLedger(result);
    const current = regime();
    if (current !== previousRegime) {
      find(".lu-regime").textContent = limits[current]?.label ?? "Regular point";
      presets.forEach(button => button.classList.toggle("lu-near", button.dataset.limit === current));
      graph.querySelectorAll("[data-contour]").forEach((el, i) =>
        el.classList.toggle("lu-near", current !== null && limits[current].cuts.includes(i))
      );
      syncRegimeLoci(current);
      previousRegime = current;
    }
    angle.value = round(phi / rad);
    ratio.value = x;
    angle.nextElementSibling.value = (phi / rad).toFixed(1).replace("-", "−") + "°";
    ratio.nextElementSibling.value = x.toFixed(3);
  }

  function pause() {
    cancelAnimationFrame(animation);
    animation = 0;
    play.setAttribute("aria-pressed", "false");
    play.textContent = "Sweep";
  }

  play.addEventListener("click", () => {
    if (animation) return pause();
    play.setAttribute("aria-pressed", "true");
    play.textContent = "Pause";
    let last = performance.now();
    function advance(now) {
      const distance = Math.min(...poles().map(p => abs(phi - p)));
      phi += Math.min(now - last, 50) * 0.00075 * clamp(distance / 0.3, 0.07, 1);
      if (phi > end) phi -= end - start;
      last = now;
      render();
      animation = requestAnimationFrame(advance);
    }
    animation = requestAnimationFrame(advance);
  });

  for (const input of [angle, ratio]) {
    input.addEventListener("input", () => {
      pause();
      if (input === angle) phi = angle.valueAsNumber * rad;
      else x = ratio.valueAsNumber;
      render();
    });
  }

  for (const button of presets) {
    button.addEventListener("click", () => {
      pause();
      const kind = button.dataset.limit;
      if (kind === "soft") {
        x = Number(ratio.min);
        phi = -25 * rad;
      } else {
        if (x <= 0.085) x = 0.45;
        // Approach on the slider grid so the individual terms remain readable.
        const threshold = Math.ceil(poles()[1] / rad * 10 + 0.5) / 10;
        phi = { quark: 0.2, antiquark: 179.8, threshold }[kind] * rad;
      }
      render();
    });
  }

  function drag(svg, update) {
    function move(event) {
      const p = new DOMPoint(event.clientX, event.clientY).matrixTransform(svg.getScreenCTM().inverse());
      update(p);
      render();
    }
    svg.addEventListener("pointerdown", event => {
      if (event.button || !event.isPrimary) return;
      pause();
      svg.setPointerCapture(event.pointerId);
      move(event);
    });
    svg.addEventListener("pointermove", event => {
      if (svg.hasPointerCapture(event.pointerId)) move(event);
    });
  }

  drag(plane, p => {
    const mode = planeMode();
    let vx = (p.x - originX) / unit;
    let vy = (originY - p.y) / unit;
    if (mode.handle === "q3") {
      vx = -vx - 1;
      vy = -vy;
    } else if (mode.handle === "q2") {
      vx = vx - 1;
    }
    const direction = Math.atan2(vy, vx);
    phi = direction < start ? direction + 2 * PI : direction;
    x = clamp(Math.hypot(vx, vy), Number(ratio.min), Number(ratio.max));
  });
  drag(plot, p => {
    phi = start + (end - start) * clamp((p.x - left) / width, 0, 1);
  });

  function show(diagram) {
    drawGraph(diagram);
    bindCuts();
    buildPlane();
    buildStrip();
    find(".lu-instruments").hidden = false;
    buildPlot();
    find(".lu-fallback").hidden = true;
    new ResizeObserver(buildPlot).observe(plot);
  }

  // The page inlines the diagram; fetch it only if it is missing. Without it
  // the static Linnest frame stays.
  let diagram = null;
  try {
    diagram = JSON.parse(find("[data-lu-graph]")?.textContent ?? "null");
  } catch (error) {
    console.warn("LU workbench: the inlined diagram does not parse.", error);
  }
  if (diagram) {
    show(diagram);
  } else {
    fetch(new URL("lu-workbench-graph.json", scriptUrl))
      .then(response => response.json())
      .then(show)
      .catch(() => {});
  }
})();
