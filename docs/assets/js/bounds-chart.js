// Interactive chart of the bounds on the number of stages. Data: _data/bounds.json, embedded in the page as
// <script type="application/json" id="bounds-data">. No libraries. All text from the data is inserted with
// textContent.
(function () {
  "use strict";
  const root = document.getElementById("bounds-chart");
  if (!root) return;
  const DATA = JSON.parse(document.getElementById("bounds-data").textContent);
  const BLOB = root.dataset.blob;
  const NS = "http://www.w3.org/2000/svg";

  const state = { set: "explicit", range: 41, view: "stages", formulas: true, pinned: 14, hover: null };

  // ---------- small helpers ----------
  function h(tag, attrs, text) {
    const e = document.createElement(tag);
    for (const k in attrs || {}) e.setAttribute(k, attrs[k]);
    if (text !== undefined) e.textContent = text;
    return e;
  }
  function s(tag, attrs, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs || {}) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function css(name) { return getComputedStyle(root).getPropertyValue(name).trim(); }
  function niceMax(v) {
    const steps = [1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10];
    const mag = Math.pow(10, Math.floor(Math.log10(v)));
    for (const st of steps) if (st * mag >= v) return st * mag;
    return 10 * mag;
  }
  function ticks(max, n) {
    const raw = max / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(st => st >= raw);
    const out = [];
    for (let v = 0; v <= max + 1e-9; v += step) out.push(Math.round(v * 100) / 100);
    return out;
  }
  function fmt(n) { return n.toLocaleString("en-US"); }

  // ---------- controls ----------
  const controls = h("div", { class: "viz-controls" });
  function seg(label, options, key, after) {
    const wrap = h("div", { class: "seg", role: "group", "aria-label": label });
    options.forEach(([value, text]) => {
      const b = h("button", { type: "button", "data-value": String(value) }, text);
      b.addEventListener("click", () => { state[key] = value; after && after(); update(); });
      wrap.appendChild(b);
    });
    wrap._key = key;
    controls.appendChild(wrap);
    return wrap;
  }
  const segSet = seg("Class of methods", [["explicit", "Explicit"], ["dirk", "Diagonally implicit (DIRK)"]], "set",
    () => { state.pinned = state.set === "dirk" ? 16 : 14; });
  const segRange = seg("Orders shown", [[41, "Orders 1–41"], [100, "Orders 1–100"]], "range");
  const segView = seg("Quantity", [["stages", "Number of stages"], ["gap", "Gap between the bounds"]], "view");
  const formulaLabel = h("label", { class: "small" });
  const formulaBox = h("input", { type: "checkbox", checked: "" });
  formulaBox.addEventListener("change", () => { state.formulas = formulaBox.checked; update(); });
  formulaLabel.append(formulaBox, " formulas valid for every order");
  controls.appendChild(formulaLabel);

  const title = h("p", { class: "viz-title" });
  const sub = h("p", { class: "viz-sub" });
  const legend = h("div", { class: "viz-legend" });
  const svgWrap = h("div");
  const tooltip = h("div", { class: "viz-tooltip", hidden: "" });
  const detail = h("div", { class: "viz-detail", "aria-live": "polite" });
  const note = h("p", { class: "viz-note" },
    "Point at or tap an order to see its sources below the chart. With the chart focused, the arrow keys move between orders.");
  root.append(controls, title, sub, legend, svgWrap, tooltip, detail, note);

  // ---------- data per view ----------
  function rows() {
    return state.set === "explicit" ? DATA.explicit.filter(r => r.p <= state.range) : DATA.dirk;
  }
  function byP(p) { return rows().find(r => r.p === p); }

  // ---------- legend ----------
  function keyLine(color, dashed, marker) {
    const k = s("svg", { width: 26, height: 12, "aria-hidden": "true" });
    s("line", { x1: 1, y1: 6, x2: 25, y2: 6, stroke: color, "stroke-width": 2, "stroke-dasharray": dashed ? "4 3" : "none" }, k);
    if (marker === "square") s("rect", { x: 9, y: 2, width: 8, height: 8, rx: 1.5, fill: color, stroke: css("--surface-1"), "stroke-width": 1.5 }, k);
    if (marker === "circle") s("circle", { cx: 13, cy: 6, r: 3.5, fill: color, stroke: css("--surface-1"), "stroke-width": 1.5 }, k);
    if (marker === "hollow") s("circle", { cx: 13, cy: 6, r: 3.5, fill: css("--surface-1"), stroke: color, "stroke-width": 2 }, k);
    return k;
  }
  function legendItem(svg, text) {
    const span = h("span");
    span.append(svg, document.createTextNode(text));
    legend.appendChild(span);
  }
  function drawLegend() {
    legend.textContent = "";
    if (state.view === "gap") {
      const k = s("svg", { width: 12, height: 12, "aria-hidden": "true" });
      s("circle", { cx: 6, cy: 6, r: 3.5, fill: css("--surface-1"), stroke: css("--series-lower"), "stroke-width": 1.5 }, k);
      legendItem(k, "gap 0: the minimum is known");
      return;
    }
    const big = state.set === "explicit" && state.range > 41;
    legendItem(keyLine(css("--series-upper"), false, big ? null : "square"),
      state.set === "dirk" ? "best method, existence proved" : "best method (exact, or existence proved)");
    if (state.set === "dirk") legendItem(keyLine(css("--series-num"), false, "hollow"), "best method, numerical only");
    if (big) legendItem(keyLine(css("--series-upper"), true, null), "count of the general construction (no stored method)");
    legendItem(keyLine(css("--series-lower"), false, big ? null : "circle"), "lower bound");
    if (big && state.formulas) {
      const k = keyLine(css("--text-secondary"), true, null);
      legendItem(k, "formulas: (2/3)p^(3/2) + 3p above, (2/3)(q−3)^(3/2) − q/2 below, q = ⌊p/2⌋");
    }
  }

  // ---------- chart ----------
  let geom = null;
  function draw() {
    svgWrap.textContent = "";
    const R = rows();
    const W = Math.max(300, svgWrap.clientWidth || root.clientWidth - 20);
    const H = Math.round(Math.min(500, Math.max(320, W * 0.6)));
    const m = { l: 60, r: 14, t: 12, b: 56 };
    const x0 = state.set === "dirk" ? 11.5 : 0.5, x1 = state.set === "dirk" ? 22.5 : state.range + 0.5;
    const big = state.set === "explicit" && state.range > 41;
    const showF = big && state.formulas && state.view === "stages";
    let ymax;
    if (state.view === "gap") ymax = niceMax(Math.max(4, ...R.map(r => r.upper - r.lower)) * 1.05);
    else {
      let top = Math.max(...R.map(r => r.upper));
      if (showF) top = Math.max(top, ...DATA.formulas.upper.filter(([p]) => p <= state.range).map(([, v]) => v));
      ymax = niceMax(top * 1.04);
    }
    const X = p => m.l + (p - x0) / (x1 - x0) * (W - m.l - m.r);
    const Y = v => H - m.b - v / ymax * (H - m.t - m.b);
    geom = { X, Y, W, H, m, x0, x1 };

    const svg = s("svg", { class: "viz-svg", viewBox: `0 0 ${W} ${H}`, width: W, height: H, tabindex: 0, role: "img" });
    svg.setAttribute("aria-label", `${title.textContent}. The table below the chart lists the same values.`);
    const grid = s("g", { class: "grid" }, svg);
    ticks(ymax, H > 360 ? 6 : 4).forEach(v => {
      s("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v) }, grid);
      const t = s("text", { x: m.l - 8, y: Y(v) + 5, "text-anchor": "end" }, svg);
      t.textContent = fmt(v);
    });
    const step = state.set === "dirk" ? 1 : state.range > 41 ? 10 : 5;
    for (let p = Math.ceil(x0 / step) * step; p <= x1; p += step) {
      if (p < 1) continue;
      const t = s("text", { x: X(p), y: H - m.b + 21, "text-anchor": "middle" }, svg);
      t.textContent = p;
    }
    s("line", { x1: m.l, x2: W - m.r, y1: Y(0), y2: Y(0), stroke: css("--axis"), "stroke-width": 1 }, svg);
    const xl = s("text", { class: "axis-label", x: (m.l + W - m.r) / 2, y: H - 8, "text-anchor": "middle" }, svg);
    xl.textContent = "order p";
    const yl = s("text", { class: "axis-label", x: 15, y: m.t + (H - m.t - m.b) / 2, "text-anchor": "middle",
      transform: `rotate(-90 15 ${m.t + (H - m.t - m.b) / 2})` }, svg);
    yl.textContent = state.view === "gap" ? "stages above the lower bound" : "number of stages";

    const upperC = css("--series-upper"), lowerC = css("--series-lower"), numC = css("--series-num"), surf = css("--surface-1");
    if (state.view === "gap") {
      const bw = Math.max(2, Math.min(14, (X(2) - X(1)) * 0.62));
      R.forEach(r => {
        const g = r.upper - r.lower;
        if (g > 0) s("rect", { x: X(r.p) - bw / 2, y: Y(g), width: bw, height: Y(0) - Y(g) - 1, rx: Math.min(2, bw / 2), fill: lowerC }, svg);
        else s("circle", { cx: X(r.p), cy: Y(0) - 4, r: 3, fill: surf, stroke: lowerC, "stroke-width": 1.5 }, svg);
      });
    } else {
      // band between the bounds
      const band = R.map(r => `${X(r.p)},${Y(r.upper)}`).concat(R.slice().reverse().map(r => `${X(r.p)},${Y(r.lower)}`));
      s("polygon", { points: band.join(" "), fill: css("--band"), stroke: "none" }, svg);
      if (showF) {
        const fpath = pts => pts.filter(([p]) => p <= state.range).map(([p, v], i) => `${i ? "L" : "M"}${X(p)},${Y(v)}`).join("");
        s("path", { d: fpath(DATA.formulas.upper), fill: "none", stroke: upperC, "stroke-width": 1.5, "stroke-dasharray": "5 4", opacity: 0.75 }, svg);
        s("path", { d: fpath(DATA.formulas.lower), fill: "none", stroke: lowerC, "stroke-width": 1.5, "stroke-dasharray": "5 4", opacity: 0.75 }, svg);
      }
      // upper bound: segment style follows the kind of its endpoints
      for (let i = 1; i < R.length; i++) {
        const a = R[i - 1], b = R[i];
        const dashed = a.kind === "construction" || b.kind === "construction";
        const color = a.kind === "numerical" || b.kind === "numerical" ? numC : upperC;
        s("line", { x1: X(a.p), y1: Y(a.upper), x2: X(b.p), y2: Y(b.upper), stroke: color, "stroke-width": 2,
          "stroke-linecap": "round", "stroke-dasharray": dashed ? "4 3" : "none" }, svg);
      }
      s("polyline", { points: R.map(r => `${X(r.p)},${Y(r.lower)}`).join(" "), fill: "none", stroke: lowerC,
        "stroke-width": 2, "stroke-linejoin": "round", "stroke-linecap": "round" }, svg);
      if (!big) {
        const ms = Math.max(2, Math.min(4, (X(2) - X(1)) * 0.42)), sw = ms < 3 ? 0.75 : 1.5;
        R.forEach(r => s("circle", { cx: X(r.p), cy: Y(r.lower), r: ms * 0.88, fill: lowerC, stroke: surf, "stroke-width": sw }, svg));
        R.forEach(r => {
          if (r.kind === "numerical") s("circle", { cx: X(r.p), cy: Y(r.upper), r: ms, fill: surf, stroke: numC, "stroke-width": 2 }, svg);
          else s("rect", { x: X(r.p) - ms, y: Y(r.upper) - ms, width: 2 * ms, height: 2 * ms, rx: 1.5, fill: upperC, stroke: surf, "stroke-width": sw }, svg);
        });
      } else {
        R.filter(r => r.kind === "method" && !r.via && r.p > 41).forEach(r =>
          s("rect", { x: X(r.p) - 4, y: Y(r.upper) - 4, width: 8, height: 8, rx: 1.5, fill: upperC, stroke: surf, "stroke-width": 1.5 }, svg));
      }
    }
    // hover layer
    const cross = s("line", { class: "crosshair", y1: m.t, y2: H - m.b, visibility: "hidden" }, svg);
    const rings = s("g", {}, svg);
    const hit = s("rect", { x: m.l, y: 0, width: W - m.l - m.r, height: H - m.b + 4, fill: "transparent" }, svg);
    geom.cross = cross; geom.rings = rings; geom.svg = svg;

    function pAt(evt) {
      const box = svg.getBoundingClientRect();
      const px = (evt.clientX - box.left) * W / box.width;
      const p = Math.round(x0 + (px - m.l) / (W - m.l - m.r) * (x1 - x0));
      const r = rows();
      return Math.min(r[r.length - 1].p, Math.max(r[0].p, p));
    }
    // The details below the chart follow the pointer; they stay at the last order when the pointer leaves.
    function select(e) {
      const p = pAt(e);
      if (p !== state.pinned) { state.pinned = p; showDetail(); mark(p); }
      showTip(p, e);
    }
    hit.addEventListener("pointermove", select);
    hit.addEventListener("click", select);
    hit.addEventListener("pointerleave", () => { tooltip.hidden = true; });
    svg.addEventListener("keydown", e => {
      const r = rows(), i = r.findIndex(q => q.p === state.pinned);
      if (e.key === "ArrowRight" || e.key === "ArrowLeft") {
        const j = Math.max(0, Math.min(r.length - 1, (i < 0 ? 0 : i) + (e.key === "ArrowRight" ? 1 : -1)));
        state.pinned = r[j].p; showDetail(); mark(state.pinned); e.preventDefault();
      }
    });
    svgWrap.appendChild(svg);
    mark(state.pinned);
  }

  function mark(p) {
    if (!geom) return;
    const r = byP(p);
    geom.rings.textContent = "";
    if (!r) { geom.cross.setAttribute("visibility", "hidden"); return; }
    geom.cross.setAttribute("x1", geom.X(p)); geom.cross.setAttribute("x2", geom.X(p));
    geom.cross.setAttribute("visibility", "visible");
    const ys = state.view === "gap" ? [] : [r.upper, r.lower];
    ys.forEach(v => s("circle", { cx: geom.X(p), cy: geom.Y(v), r: 7, fill: "none", stroke: css("--text-primary"), "stroke-width": 1.5 }, geom.rings));
  }

  function kindText(r) {
    if (r.kind === "construction") return "count of the general construction";
    if (r.kind === "numerical") return "best method (numerical)";
    if (r.via) return `best method (the method of order ${r.via})`;
    return "best method";
  }

  function showTip(p, evt) {
    const r = byP(p);
    if (!r) return;
    tooltip.textContent = "";
    tooltip.appendChild(h("div", { class: "tt-head" }, `Order ${p} · ${r.conditions} order conditions`));
    function row(color, val, lab) {
      const d = h("div", { class: "tt-row" });
      const k = h("span", { class: "tt-key" }); k.style.borderTopColor = color;
      d.append(k, h("span", { class: "tt-val" }, val), h("span", { class: "tt-lab" }, lab));
      tooltip.appendChild(d);
    }
    if (state.view === "gap") row(css("--series-lower"), fmt(r.upper - r.lower), "stages above the lower bound");
    row(r.kind === "numerical" ? css("--series-num") : css("--series-upper"), fmt(r.upper), kindText(r));
    row(css("--series-lower"), fmt(r.lower), "lower bound");
    tooltip.appendChild(h("div", { class: "tt-foot" },
      (r.upper === r.lower ? "Minimum known: exactly " + r.upper + " stages. " : "") + "Sources below the chart."));
    tooltip.hidden = false;
    const box = root.getBoundingClientRect();
    let left = evt.clientX - box.left + 14, top = evt.clientY - box.top + 14;
    const tw = tooltip.offsetWidth, th = tooltip.offsetHeight;
    if (left + tw > box.width - 4) left = evt.clientX - box.left - tw - 14;
    if (top + th > box.height - 4) top = evt.clientY - box.top - th - 14;
    tooltip.style.left = Math.max(4, left) + "px";
    tooltip.style.top = Math.max(4, top) + "px";
  }

  function findingsLinks(items) {
    // "details" links to the record of results (window.renderDetails from findings-links.js).
    return window.renderDetails ? window.renderDetails(items.map(String)) : document.createDocumentFragment();
  }
  function fileLinks(files) {
    const frag = document.createDocumentFragment();
    files.forEach((f, i) => {
      if (i) frag.append(" · ");
      const base = f.endsWith("/") ? BLOB.replace("/blob/", "/tree/") : BLOB;
      const a = h("a", { href: base + f.replace(/\/$/, "") }, f.endsWith("/") ? f : f.split("/").pop());
      a.title = f;
      frag.append(a);
    });
    return frag;
  }

  // A source text with its DOI links (links = [[part, url], ...], each part occurring once in the text).
  function linked(text, links) {
    const frag = document.createDocumentFragment();
    let rest = text;
    for (const [part, url] of links) {
      const i = rest.indexOf(part);
      if (i < 0) { console.error("bounds-chart.js: link text not found", part, text); continue; }
      frag.append(rest.slice(0, i), h("a", { href: url }, part));
      rest = rest.slice(i + part.length);
    }
    frag.append(rest);
    return frag;
  }

  function showDetail() {
    const r = byP(state.pinned) || rows()[0];
    detail.textContent = "";
    const cls = state.set === "dirk" ? "DIRK methods" : "Explicit methods";
    const head = h("h4", {}, `${cls}, order ${r.p}` + (r.upper === r.lower ? ` — minimum known: ${r.upper} stages` : ""));
    detail.appendChild(head);
    const dl = h("dl");
    function item(term, ...nodes) {
      dl.appendChild(h("dt", {}, term));
      const dd = h("dd"); nodes.forEach(n => dd.append(n)); dl.appendChild(dd);
    }
    item("Order conditions", `${r.conditions} (rooted trees with at most ${r.p} vertices)`);
    item(r.kind === "construction" ? "Upper bound" : "Best method", `${fmt(r.upper)} stages. `,
      linked(r.upper_text, r.upper_links), " ", findingsLinks(r.upper_findings));
    if (r.files.length) item("Files", fileLinks(r.files));
    item("Lower bound", `${fmt(r.lower)} stages. `, linked(r.lower_text, r.lower_links), " ",
      findingsLinks(r.lower_findings));
    detail.appendChild(dl);
  }

  function update() {
    [segSet, segRange, segView].forEach(g => g.querySelectorAll("button").forEach(b =>
      b.setAttribute("aria-pressed", String(b.dataset.value === String(state[g._key])))));
    segRange.hidden = state.set !== "explicit";
    formulaLabel.hidden = !(state.set === "explicit" && state.range > 41 && state.view === "stages");
    if (!byP(state.pinned)) state.pinned = rows()[0].p;
    const what = state.set === "dirk" ? "diagonally implicit (DIRK)" : "explicit";
    title.textContent = state.view === "gap"
      ? `Gap between the best method and the lower bound, ${what} Runge–Kutta methods`
      : `Number of stages of ${what} Runge–Kutta methods of order p: best method known and lower bound`;
    sub.textContent = state.set === "dirk"
      ? `Orders 12 to 22. Data as of ${DATA.as_of}. Results from 2026 are not peer reviewed.`
      : `Orders 1 to ${state.range}. Data as of ${DATA.as_of}. Results from 2026 are not peer reviewed.`;
    tooltip.hidden = true;
    drawLegend();
    draw();
    showDetail();
  }

  let rt;
  window.addEventListener("resize", () => { clearTimeout(rt); rt = setTimeout(draw, 120); });
  if (window.matchMedia) window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", update);
  update();
})();
