// The same research-log links are used in prose, tables and the interactive bounds chart.
// docs/tools/build_data.py records the line numbers in _data/bounds.json (findings_lines).
(function () {
  "use strict";
  const lines = window.FINDINGS_LINES, blob = window.REPO_BLOB;
  if (!lines) return;

  const labels = {
    30: "Order 11 certificate",
    31: "Zhang’s results",
    37: "Three-halves bound",
    38: "Order 5 argument",
    39: "Order 8 proof",
    40: "Order 9 proof",
    41: "Order 10 proof",
    42: "Bound from order 11",
    43: "Short proofs",
    "37–43": "Short proofs",
    46: "Order 12 proof",
    49: "Lower-bound proof",
    50: "Superlinear bound",
    51: "Bounds from order 32",
    "49–51": "General lower bounds",
    52: "Construction for linear systems",
    53: "Improved stage count",
    55: "General construction",
    57: "SDIRK construction",
    58: "DIRK lower bound",
    60: "Linear systems, orders 13–14",
    63: "Linear systems, order 12",
    67: "Order 12 construction",
    70: "Order 14 DIRK method",
    71: "Order 13 construction",
    72: "Optimized methods",
    74: "Order 14 construction",
    75: "Order 15 DIRK method",
    80: "Optimized methods",
    151: "Order 16 proof",
    153: "Bounds from order 18",
    157: "DIRK bounds from order 34",
    160: "Bounds from order 22",
    161: "Sharper bounds from order 32",
    163: "Bounds for orders 20–30",
    164: "Order 18 proof",
    165: "DIRK bounds from order 26",
    166: "Order 17 proof",
    173: "Bounds from order 48",
    205: "Bounds from order 46",
    220: "Exact order verifier",
    222: "Asymptotic constant",
    263: "Order 50 construction",
    264: "Order 60 construction",
    265: "Lower-bound proof",
    266: "Independent check",
    267: "Order 100 construction",
    268: "Sharper stage count",
    269: "Lean proofs of lower bounds",
    270: "Lean proofs for orders 5–8",
    271: "Lean proofs for orders 9–10",
    "269–271": "Lean proofs",
  };
  for (const n of [78, 79, 88, 94, 95, 104, 115, 116, 125, 127, 131, 132, 133, 134, 135, 136,
                   139, 140, 142, 144, 152, 156, 162, 193, 203]) labels[n] = "Construction";
  for (const n of [81, 82, 93, 137, 138, 141, 145, 146, 147, 148, 149, 154, 155, 158, 159,
                   190, 191, 219, 224]) labels[n] = "Existence certificate";
  for (const n of [221, 225, 227, 228]) labels[n] = "Certified construction";

  function link(ref) {
    // A range links to the beginning of its first entry while showing the full range.
    const line = lines[String(ref).split("–")[0]];
    if (!line) return `FINDINGS ${ref}`;
    const a = document.createElement("a");
    a.href = `${blob}FINDINGS.md?plain=1#L${line}`;
    a.textContent = `${labels[ref] || "Research log"} (#${ref})`;
    a.title = `FINDINGS.md #${ref}`;
    return a;
  }

  function entries(text) {
    return [...text.matchAll(/(\d+)(?:\s*[–-]\s*(\d+))?/g)].map(m => m[2] ? m[1] + "–" + m[2] : m[1]);
  }
  function renderFindings(refs) {
    const list = refs.length > 3;
    const out = list ? document.createElement("span") : document.createDocumentFragment();
    if (list) out.className = "finding-list";
    refs.forEach((ref, i) => {
      if (i) out.append(list ? " " : " · ");
      out.append(link(ref));
    });
    return out;
  }
  window.renderFindings = renderFindings;

  const main = document.querySelector("main");
  if (!main) return;
  const skip = "a, code, pre, script, .viz-root, mjx-container";

  // 1. "FINDINGS n, m–k" in running text.
  const re = /FINDINGS((?:,?\s+(?:items?\s+)?\d+(?:[–-]\d+)?)+)/g;
  const walker = document.createTreeWalker(main, NodeFilter.SHOW_TEXT, {
    acceptNode(n) {
      if (n.parentElement.closest(skip)) return NodeFilter.FILTER_REJECT;
      return n.nodeValue.includes("FINDINGS") ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_REJECT;
    }
  });
  const nodes = [];
  while (walker.nextNode()) nodes.push(walker.currentNode);
  nodes.forEach(node => {
    const text = node.nodeValue, frag = document.createDocumentFragment();
    let last = 0;
    for (const m of text.matchAll(re)) {
      frag.append(text.slice(last, m.index), renderFindings(entries(m[1])));
      last = m.index + m[0].length;
    }
    if (!last) return;
    frag.append(text.slice(last));
    node.replaceWith(frag);
  });

  // 2. Table columns headed "Details".
  main.querySelectorAll("table").forEach(table => {
    const col = [...table.querySelectorAll("thead th")].map(th => th.textContent.trim()).indexOf("Details");
    if (col < 0) return;
    table.querySelectorAll("tbody tr").forEach(tr => {
      const td = tr.children[col];
      if (td && td.children.length === 0 && /\d/.test(td.textContent)) {
        const frag = renderFindings(entries(td.textContent));
        td.textContent = "";
        td.append(frag);
      }
    });
  });
})();
