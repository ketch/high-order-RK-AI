// Interactive chart of the bounds on the number of stages. Data: _data/bounds.json, embedded in the page as
// <script type="application/json" id="bounds-data">. No libraries. All text from the data is inserted with
// textContent.
//
// The details below the chart follow the pointer until an order is pinned by a click (or the arrow keys); a pinned
// order stays until it is clicked again or Escape is pressed. The pinned order is written to the address as
// ?p=14 (and &class=dirk), so that a result can be linked to.
(function () {
  "use strict";
  const root = document.getElementById("bounds-chart");
  if (!root) return;
  const DATA = JSON.parse(document.getElementById("bounds-data").textContent);
  const BLOB = root.dataset.blob, CSV = root.dataset.csv;
  const NS = "http://www.w3.org/2000/svg";
  // Constants of p^(3/2): lim sup S(p)/p^(3/2) <= 2/3 (the construction, FINDINGS 268) and
  // lim inf S(p)/p^(3/2) >= 1/(3 sqrt 2) (the counting bound, FINDINGS 50 and 222).
  const C_UP = 2 / 3, C_LOW = 1 / (3 * Math.SQRT2);

  const state = { set: "explicit", range: "41", view: "stages", formulas: true, sel: 14, locked: false };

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
  function niceStep(raw) {
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    return [1, 2, 2.5, 5, 10].map(m => m * mag).find(st => st >= raw - 1e-12);
  }
  function niceMax(v) {
    const steps = [1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10];
    const mag = Math.pow(10, Math.floor(Math.log10(v)));
    for (const st of steps) if (st * mag >= v) return st * mag;
    return 10 * mag;
  }
  function ticks(lo, hi, n) {
    const step = niceStep((hi - lo) / n);
    const out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + 1e-9; v += step) out.push(Math.round(v * 1000) / 1000 || 0);  // || 0: no "-0"
    return out;
  }
  function fmt(n) { return n.toLocaleString("en-US", { maximumFractionDigits: 3 }); }
  function sup(el, base, exp) { el.append(base); const e = h("sup", {}, exp); el.append(e); return el; }

  // ---------- controls ----------
  const controls = h("div", { class: "viz-controls" });
  function seg(label, options, key, after) {
    const box = h("div", { class: "seg-box" });
    if (label.visible) box.appendChild(h("span", { class: "seg-label" }, label.visible));
    const wrap = h("div", { class: "seg", role: "group", "aria-label": label.aria });
    options.forEach(([value, text, tip]) => {
      const b = h("button", { type: "button", "data-value": String(value) });
      if (typeof text === "string") b.textContent = text; else b.append(text);
      if (tip) b.title = tip;
      b.addEventListener("click", () => { state[key] = value; after && after(); update(); });
      wrap.appendChild(b);
    });
    wrap._key = key;
    box.appendChild(wrap);
    controls.appendChild(box);
    return wrap;
  }
  const segSet = seg({ aria: "Class of methods" },
    [["explicit", "Explicit"], ["dirk", "DIRK", "Diagonally implicit Runge–Kutta methods"]], "set",
    () => { state.sel = state.set === "dirk" ? 16 : 14; state.locked = false; writeUrl(); });
  const segRange = seg({ aria: "Orders shown", visible: "Orders" },
    [["41", "1–41"], ["100", "1–100"], ["9-20", "9–20"]], "range");
  const normLabel = sup(document.createDocumentFragment(), "s/p", "3/2");
  const segView = seg({ aria: "Quantity" },
    [["stages", "Stages", "Number of stages"], ["gap", "Gap", "Gap between the best method and the lower bound"],
     ["norm", normLabel, "Number of stages divided by p^(3/2)"]], "view");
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
  const note = h("p", { class: "viz-note" });
  note.append("Point at an order to see its sources below the chart; click it to keep them (click again or press " +
    "Escape to release). With the chart focused, the arrow keys move between orders. ");
  if (CSV) note.append(h("a", { href: CSV, download: "" }, "Download the data (CSV)"), ".");
  root.append(controls, title, sub, legend, svgWrap, tooltip, detail, note);

  // ---------- address ----------
  function readUrl() {
    const q = new URLSearchParams(location.search);
    if (q.get("class") === "dirk") state.set = "dirk";
    const p = parseInt(q.get("p"), 10);
    if (!q.has("p")) return;
    const all = state.set === "dirk" ? DATA.dirk : DATA.explicit;
    if (!all.some(r => r.p === p)) { console.warn("bounds-chart.js: no data for order", q.get("p")); return; }
    if (state.set === "explicit" && p > 41) state.range = "100";
    state.sel = p; state.locked = true;
    requestAnimationFrame(() => root.scrollIntoView({ block: "start" }));
  }
  function writeUrl() {
    const q = new URLSearchParams(location.search);
    q.delete("p"); q.delete("class");
    if (state.locked) {
      q.set("p", String(state.sel));
      if (state.set === "dirk") q.set("class", "dirk");
    }
    const qs = q.toString();
    history.replaceState(null, "", location.pathname + (qs ? "?" + qs : "") + location.hash);
  }

  // ---------- data per view ----------
  function rows() {
    if (state.set === "dirk") return DATA.dirk;
    if (state.range === "9-20") return DATA.explicit.filter(r => r.p >= 9 && r.p <= 20);
    return DATA.explicit.filter(r => r.p <= Number(state.range));
  }
  function byP(p) { return rows().find(r => r.p === p); }
  const norm = () => state.view === "norm";
  function yv(r, v) { return norm() ? v / Math.pow(r.p, 1.5) : v; }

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
    span.append(svg, text);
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
    const big = state.set === "explicit" && state.range === "100";
    legendItem(keyLine(css("--series-upper"), false, big ? null : "square"),
      state.set === "dirk" ? "best method, existence proved" : "best method (exact, or existence proved)");
    if (state.set === "dirk") legendItem(keyLine(css("--series-num"), false, "hollow"), "best method, numerical only");
    if (big) legendItem(keyLine(css("--series-upper"), true, null), "count of the general construction (no stored method)");
    legendItem(keyLine(css("--series-lower"), false, big ? null : "circle"), "lower bound");
    if (big && state.formulas) {
      legendItem(keyLine(css("--text-secondary"), true, null),
        "formulas: (2/3)p^(3/2) + 3p above, (2/3)(q−3)^(3/2) − q/2 below, q = ⌊p/2⌋");
    }
    if (norm() && state.set === "explicit") {
      legendItem(keyLine(css("--text-secondary"), true, null),
        "asymptotic constants: 2/3 (construction) and 1/(3√2) ≈ 0.236 (counting bound)");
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
    const zoom = state.set === "explicit" && state.range === "9-20";
    const x0 = state.set === "dirk" ? 11.5 : zoom ? 8.5 : 0.5;
    const x1 = state.set === "dirk" ? 22.5 : zoom ? 20.5 : Number(state.range) + 0.5;
    const big = state.set === "explicit" && state.range === "100";
    const showF = big && state.formulas && state.view !== "gap";
    let ymin = 0, ymax;
    if (state.view === "gap") ymax = niceMax(Math.max(4, ...R.map(r => r.upper - r.lower)) * 1.05);
    else if (norm()) {
      ymax = niceMax(Math.max(...R.map(r => yv(r, r.upper))) * 1.04);
    } else {
      let top = Math.max(...R.map(r => r.upper));
      if (showF) top = Math.max(top, ...DATA.formulas.upper.filter(([p]) => p <= x1).map(([, v]) => v));
      if (zoom) {
        const lo = Math.min(...R.map(r => r.lower)), st = niceStep((top - lo) / 5);
        ymin = Math.max(0, Math.floor((lo - 0.04 * (top - lo)) / st) * st);
        ymax = Math.ceil((top + 0.04 * (top - lo)) / st) * st;
      } else ymax = niceMax(top * 1.04);
    }
    const X = p => m.l + (p - x0) / (x1 - x0) * (W - m.l - m.r);
    const Y = v => H - m.b - (v - ymin) / (ymax - ymin) * (H - m.t - m.b);
    geom = { X, Y, W, H, m, x0, x1 };

    const svg = s("svg", { class: "viz-svg", viewBox: `0 0 ${W} ${H}`, width: W, height: H, tabindex: 0, role: "img" });
    svg.setAttribute("aria-label", `${title.textContent}. The table below the chart lists the same values.`);
    const grid = s("g", { class: "grid" }, svg);
    ticks(ymin, ymax, H > 360 ? 6 : 4).forEach(v => {
      s("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v) }, grid);
      const t = s("text", { x: m.l - 8, y: Y(v) + 5, "text-anchor": "end" }, svg);
      t.textContent = fmt(v);
    });
    const step = state.set === "dirk" || zoom ? 1 : big ? 10 : 5;
    for (let p = Math.ceil(x0 / step) * step; p <= x1; p += step) {
      if (p < 1) continue;
      const t = s("text", { x: X(p), y: H - m.b + 21, "text-anchor": "middle" }, svg);
      t.textContent = p;
    }
    s("line", { x1: m.l, x2: W - m.r, y1: Y(ymin), y2: Y(ymin), stroke: css("--axis"), "stroke-width": 1 }, svg);
    const xl = s("text", { class: "axis-label", x: (m.l + W - m.r) / 2, y: H - 8, "text-anchor": "middle" }, svg);
    xl.textContent = "order p";
    const yl = s("text", { class: "axis-label", x: 15, y: m.t + (H - m.t - m.b) / 2, "text-anchor": "middle",
      transform: `rotate(-90 15 ${m.t + (H - m.t - m.b) / 2})` }, svg);
    if (norm()) { yl.append("number of stages / p"); const t = s("tspan", { "baseline-shift": "super", "font-size": "11" }, yl); t.textContent = "3/2"; }
    else yl.textContent = state.view === "gap" ? "stages above the lower bound" : "number of stages";

    const upperC = css("--series-upper"), lowerC = css("--series-lower"), numC = css("--series-num"), surf = css("--surface-1");
    if (state.view === "gap") {
      const bw = Math.max(2, Math.min(14, (X(2) - X(1)) * 0.62));
      R.forEach(r => {
        const g = r.upper - r.lower;
        // At least 2 px high, so that a gap of one stage stays visible at any scale.
        const hgt = Math.max(2, Y(0) - Y(g));
        if (g > 0) s("rect", { x: X(r.p) - bw / 2, y: Y(0) - hgt, width: bw, height: hgt, rx: Math.min(2, bw / 2, hgt / 2), fill: lowerC }, svg);
        else s("circle", { cx: X(r.p), cy: Y(0) - 4, r: 3, fill: surf, stroke: lowerC, "stroke-width": 1.5 }, svg);
      });
    } else {
      const clip = s("clipPath", { id: "viz-clip" }, s("defs", {}, svg));
      s("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b }, clip);
      const plot = s("g", { "clip-path": "url(#viz-clip)" }, svg);
      // band between the bounds
      const band = R.map(r => `${X(r.p)},${Y(yv(r, r.upper))}`).concat(R.slice().reverse().map(r => `${X(r.p)},${Y(yv(r, r.lower))}`));
      s("polygon", { points: band.join(" "), fill: css("--band"), stroke: "none" }, plot);
      if (norm() && state.set === "explicit") {
        [[C_UP, upperC, "2/3"], [C_LOW, lowerC, "1/(3√2) ≈ 0.236"]].forEach(([c, col, lab]) => {
          s("line", { x1: m.l, x2: W - m.r, y1: Y(c), y2: Y(c), stroke: col, "stroke-width": 1.5, "stroke-dasharray": "2 4", opacity: 0.9 }, plot);
          const t = s("text", { x: W - m.r - 4, y: Y(c) - 6, "text-anchor": "end", class: "const-label" }, svg);
          t.textContent = lab;
        });
      }
      if (showF) {
        const fpath = pts => pts.filter(([p]) => p >= x0 && p <= x1)
          .map(([p, v], i) => `${i ? "L" : "M"}${X(p)},${Y(norm() ? v / Math.pow(p, 1.5) : v)}`).join("");
        s("path", { d: fpath(DATA.formulas.upper), fill: "none", stroke: upperC, "stroke-width": 1.5, "stroke-dasharray": "5 4", opacity: 0.75 }, plot);
        s("path", { d: fpath(DATA.formulas.lower), fill: "none", stroke: lowerC, "stroke-width": 1.5, "stroke-dasharray": "5 4", opacity: 0.75 }, plot);
      }
      // upper bound: segment style follows the kind of its endpoints
      for (let i = 1; i < R.length; i++) {
        const a = R[i - 1], b = R[i];
        const dashed = a.kind === "construction" || b.kind === "construction";
        const color = a.kind === "numerical" || b.kind === "numerical" ? numC : upperC;
        s("line", { x1: X(a.p), y1: Y(yv(a, a.upper)), x2: X(b.p), y2: Y(yv(b, b.upper)), stroke: color, "stroke-width": 2,
          "stroke-linecap": "round", "stroke-dasharray": dashed ? "4 3" : "none" }, plot);
      }
      s("polyline", { points: R.map(r => `${X(r.p)},${Y(yv(r, r.lower))}`).join(" "), fill: "none", stroke: lowerC,
        "stroke-width": 2, "stroke-linejoin": "round", "stroke-linecap": "round" }, plot);
      if (!big) {
        const ms = Math.max(2, Math.min(4, (X(2) - X(1)) * 0.42)), sw = ms < 3 ? 0.75 : 1.5;
        R.forEach(r => s("circle", { cx: X(r.p), cy: Y(yv(r, r.lower)), r: ms * 0.88, fill: lowerC, stroke: surf, "stroke-width": sw }, svg));
        R.forEach(r => {
          const y = Y(yv(r, r.upper));
          if (r.kind === "numerical") s("circle", { cx: X(r.p), cy: y, r: ms, fill: surf, stroke: numC, "stroke-width": 2 }, svg);
          else s("rect", { x: X(r.p) - ms, y: y - ms, width: 2 * ms, height: 2 * ms, rx: 1.5, fill: upperC, stroke: surf, "stroke-width": sw }, svg);
        });
      } else {
        R.filter(r => r.kind === "method" && !r.via && r.p > 41).forEach(r =>
          s("rect", { x: X(r.p) - 4, y: Y(yv(r, r.upper)) - 4, width: 8, height: 8, rx: 1.5, fill: upperC, stroke: surf, "stroke-width": 1.5 }, svg));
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
    hit.addEventListener("pointermove", e => {
      const p = pAt(e);
      if (!state.locked && p !== state.sel) { state.sel = p; showDetail(); mark(p); }
      showTip(p, e);
    });
    hit.addEventListener("click", e => {
      const p = pAt(e);
      if (state.locked && p === state.sel) state.locked = false;
      else { state.sel = p; state.locked = true; }
      writeUrl(); showDetail(); mark(state.sel); showTip(p, e);
    });
    hit.addEventListener("pointerleave", () => { tooltip.hidden = true; });
    svg.addEventListener("keydown", e => {
      const r = rows(), i = r.findIndex(q => q.p === state.sel);
      if (e.key === "ArrowRight" || e.key === "ArrowLeft") {
        const j = Math.max(0, Math.min(r.length - 1, (i < 0 ? 0 : i) + (e.key === "ArrowRight" ? 1 : -1)));
        state.sel = r[j].p; state.locked = true; writeUrl(); showDetail(); mark(state.sel); e.preventDefault();
      } else if (e.key === "Escape" && state.locked) {
        state.locked = false; writeUrl(); showDetail(); mark(state.sel); e.preventDefault();
      }
    });
    svgWrap.appendChild(svg);
    mark(state.sel);
  }

  function mark(p) {
    if (!geom) return;
    const r = byP(p);
    geom.rings.textContent = "";
    if (!r) { geom.cross.setAttribute("visibility", "hidden"); return; }
    geom.cross.setAttribute("x1", geom.X(p)); geom.cross.setAttribute("x2", geom.X(p));
    geom.cross.setAttribute("visibility", "visible");
    geom.cross.classList.toggle("pinned", state.locked);
    const ys = state.view === "gap" ? [] : [r.upper, r.lower];
    ys.forEach(v => s("circle", { cx: geom.X(p), cy: geom.Y(yv(r, v)), r: 7, fill: "none", stroke: css("--text-primary"), "stroke-width": 1.5 }, geom.rings));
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
    const n = v => norm() ? ` (${fmt(v / Math.pow(p, 1.5))} p^(3/2))` : "";
    if (state.view === "gap") row(css("--series-lower"), fmt(r.upper - r.lower), "stages above the lower bound");
    row(r.kind === "numerical" ? css("--series-num") : css("--series-upper"), fmt(r.upper) + n(r.upper), kindText(r));
    row(css("--series-lower"), fmt(r.lower) + n(r.lower), "lower bound");
    const pinned = state.locked && p === state.sel;
    tooltip.appendChild(h("div", { class: "tt-foot" },
      (r.upper === r.lower ? "Minimum known: exactly " + r.upper + " stages. " : "") +
      (pinned ? "Sources below the chart (kept; click again to release)." : "Sources below the chart; click to keep them.")));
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
    const r = byP(state.sel) || rows()[0];
    detail.textContent = "";
    const cls = state.set === "dirk" ? "DIRK methods" : "Explicit methods";
    const head = h("h4", {}, `${cls}, order ${r.p}` + (r.upper === r.lower ? ` — minimum known: ${r.upper} stages` : ""));
    if (state.locked) {
      const q = new URLSearchParams({ p: String(r.p) });
      if (state.set === "dirk") q.set("class", "dirk");
      const link = h("a", { class: "detail-link", href: location.pathname + "?" + q.toString() }, "link to this order");
      const rel = h("button", { type: "button", class: "detail-release" }, "release");
      rel.addEventListener("click", () => { state.locked = false; writeUrl(); showDetail(); mark(state.sel); });
      head.append(" ", h("span", { class: "detail-pin" }, "kept"), " ", link, " ", rel);
    }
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
    if (state.set === "dirk" && state.view === "norm") state.view = "stages";
    [segSet, segRange, segView].forEach(g => g.querySelectorAll("button").forEach(b =>
      b.setAttribute("aria-pressed", String(b.dataset.value === String(state[g._key])))));
    segRange.parentNode.hidden = state.set !== "explicit";
    segView.querySelector('[data-value="norm"]').hidden = state.set !== "explicit";
    formulaLabel.hidden = !(state.set === "explicit" && state.range === "100" && state.view !== "gap");
    if (!byP(state.sel)) {
      const r = rows();
      state.sel = Math.min(r[r.length - 1].p, Math.max(r[0].p, state.sel));
      if (state.locked) writeUrl();
    }
    const what = state.set === "dirk" ? "diagonally implicit (DIRK)" : "explicit";
    title.textContent = state.view === "gap"
      ? `Gap between the best method and the lower bound, ${what} Runge–Kutta methods`
      : norm() ? `Number of stages divided by p^(3/2), ${what} Runge–Kutta methods: best method known and lower bound`
      : `Number of stages of ${what} Runge–Kutta methods of order p: best method known and lower bound`;
    const R = rows();
    sub.textContent = `Orders ${R[0].p} to ${R[R.length - 1].p}. Data as of ${DATA.as_of}. Results from 2026 are not peer reviewed.`;
    tooltip.hidden = true;
    drawLegend();
    draw();
    showDetail();
  }

  let rt;
  window.addEventListener("resize", () => { clearTimeout(rt); rt = setTimeout(draw, 120); });
  if (window.matchMedia) window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", update);
  readUrl();
  update();
})();
