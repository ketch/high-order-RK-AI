// Links FINDINGS items to their lines in FINDINGS.md: "FINDINGS 49, 50" and "FINDINGS 137–149" in the page text,
// and the bare numbers in table columns headed "FINDINGS". The line numbers are written by docs/tools/build_data.py
// into _data/bounds.json (findings_lines).
(function () {
  "use strict";
  const lines = window.FINDINGS_LINES, blob = window.REPO_BLOB;
  const main = document.querySelector("main");
  if (!lines || !main) return;

  function link(n) {
    const a = document.createElement("a");
    a.href = `${blob}FINDINGS.md?plain=1#L${lines[n]}`;
    a.textContent = n;
    a.title = `FINDINGS item ${n}`;
    return a;
  }
  // Replace the numbers in a string by links; returns a fragment.
  function numbers(text) {
    const frag = document.createDocumentFragment();
    for (const part of text.split(/(\d+)/)) {
      if (/^\d+$/.test(part) && lines[part]) frag.append(link(part));
      else if (part) frag.append(part);
    }
    return frag;
  }
  const skip = "a, code, pre, script, .viz-root, mjx-container";

  // 1. "FINDINGS n, m–k" in running text.
  const re = /FINDINGS((?:,?\s+(?:items?\s+)?\d+(?:[–-]\d+)?)+)/g;
  const walker = document.createTreeWalker(main, NodeFilter.SHOW_TEXT, {
    acceptNode(n) {
      if (n.parentElement.closest(skip)) return NodeFilter.FILTER_REJECT;
      re.lastIndex = 0;
      return re.test(n.nodeValue) ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_REJECT;
    }
  });
  const nodes = [];
  while (walker.nextNode()) nodes.push(walker.currentNode);
  nodes.forEach(node => {
    const text = node.nodeValue, frag = document.createDocumentFragment();
    let last = 0;
    for (const m of text.matchAll(re)) {
      frag.append(text.slice(last, m.index) + "FINDINGS", numbers(m[1]));
      last = m.index + m[0].length;
    }
    frag.append(text.slice(last));
    node.replaceWith(frag);
  });

  // 2. Table columns headed "FINDINGS".
  main.querySelectorAll("table").forEach(table => {
    const col = [...table.querySelectorAll("thead th")].map(th => th.textContent.trim()).indexOf("FINDINGS");
    if (col < 0) return;
    table.querySelectorAll("tbody tr").forEach(tr => {
      const td = tr.children[col];
      if (td && td.children.length === 0 && /\d/.test(td.textContent)) {
        const frag = numbers(td.textContent);
        td.textContent = "";
        td.append(frag);
      }
    });
  });
})();
