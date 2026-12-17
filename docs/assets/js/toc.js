// Marks, in the sidebar of section links, the section being read: the last h2 whose top is above
// a quarter of the window height (or the last section, once the page is scrolled to the bottom),
// or the section whose link was just clicked.
(function () {
  "use strict";
  const links = [...document.querySelectorAll(".toc-side a")];
  if (!links.length) return;
  const heads = links.map(a => document.getElementById(decodeURIComponent(a.hash.slice(1))));
  if (heads.some(h => !h)) { console.error("toc.js: a section link has no heading", links, heads); return; }
  let pending = false, holdUntil = 0;
  function mark(k) {
    links.forEach((a, i) => { if (i === k) a.setAttribute("aria-current", "true"); else a.removeAttribute("aria-current"); });
  }
  function update() {
    pending = false;
    if (Date.now() < holdUntil) return;
    const line = window.innerHeight / 4;
    let k = -1;
    heads.forEach((h, i) => { if (h.getBoundingClientRect().top <= line) k = i; });
    if (window.innerHeight + window.scrollY >= document.documentElement.scrollHeight - 2) k = heads.length - 1;
    mark(k);
  }
  // After a click on a link (or on loading a page with a link's address), mark that section, even if the
  // page cannot scroll far enough to bring it to the top; the next scroll by the reader updates the mark.
  function hold(k) { mark(k); holdUntil = Date.now() + 400; }
  links.forEach((a, i) => a.addEventListener("click", () => hold(i)));
  function schedule() { if (!pending) { pending = true; requestAnimationFrame(update); } }
  window.addEventListener("scroll", schedule, { passive: true });
  window.addEventListener("resize", schedule);
  const k0 = links.findIndex(a => a.hash === location.hash);
  if (k0 >= 0) hold(k0); else update();
})();
