// Shows references to the record of results (FINDINGS.md in the repository) as "details" links.
// In the page source they are written "FINDINGS 49, 50" (a range a–b links to a); in a table column headed
// "Details" as bare numbers. One reference becomes "details", several become "details (1, 2, 3)".
// The line numbers are written by docs/tools/build_data.py into _data/bounds.json (findings_lines).
(function () {
  "use strict";
  const lines = window.FINDINGS_LINES, blob = window.REPO_BLOB;
  if (!lines) return;

  function link(n, text) {
    const a = document.createElement("a");
    a.href = `${blob}FINDINGS.md?plain=1#L${lines[n]}`;
    a.textContent = text;
    a.title = "Proof, files and checks in the record of results";
    return a;
  }
  // Numbers of a reference such as " 49, 51–53, 160": the first number of each entry.
  function entries(text) {
    return [...text.matchAll(/(\d+)(?:\s*[–-]\s*\d+)?/g)].map(m => m[1]).filter(n => lines[n]);
  }
  function details(nums) {
    const frag = document.createDocumentFragment();
    if (nums.length === 1) frag.append(link(nums[0], "details"));
    else if (nums.length > 1) {
      frag.append("details (");
      nums.forEach((n, i) => { if (i) frag.append(", "); frag.append(link(n, String(i + 1))); });
      frag.append(")");
    }
    return frag;
  }
  window.renderDetails = details;

  const main = document.querySelector("main");
  if (!main) return;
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
      frag.append(text.slice(last, m.index), details(entries(m[1])));
      last = m.index + m[0].length;
    }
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
        const frag = details(entries(td.textContent));
        td.textContent = "";
        td.append(frag);
      }
    });
  });
})();
