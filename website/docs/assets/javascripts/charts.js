/* Interactive charts, kept light (rules in the project notes):
   - a <div class="sg-plot" data-src="....json"> holds a static picture (the fallback);
   - when it scrolls into view, the cartesian Plotly build (scatter, bar, box, violin, heatmap) is loaded once and the picture is
     replaced by the interactive chart drawn from the JSON;
   - charts follow the site's light/dark switch. */
(function () {
  "use strict";
  var LIB = "https://cdn.jsdelivr.net/npm/plotly.js-cartesian-dist-min@3.0.1/plotly-cartesian.min.js";
  var libPromise = null;

  function loadLib() {
    if (window.Plotly) return Promise.resolve(window.Plotly);
    if (!libPromise) {
      libPromise = new Promise(function (resolve, reject) {
        var s = document.createElement("script");
        s.src = LIB; s.async = true;
        s.onload = function () { resolve(window.Plotly); };
        s.onerror = reject;
        document.head.appendChild(s);
      });
    }
    return libPromise;
  }

  function dark() {
    return document.body.getAttribute("data-md-color-scheme") === "slate";
  }

  /* dark mode: every chart colour gets its lighter twin (the site's own dark palette) */
  var DARK = [["#2b4a9b", "#8ea9ef"], ["#b0344f", "#ec8fa3"], ["#b4610d", "#efab5f"],
              ["#1b8a6b", "#5cc8a4"], ["#7a5aa6", "#b9a0e0"], ["#c9c9d1", "#4f525b"],
              ["#6b6b73", "#a0a0aa"], ["#9a9aa3", "#7c7f88"], ["#1d1d1f", "#e8e8ec"],
              ["43,74,155", "142,169,239"], ["176,52,79", "236,143,163"], ["180,97,13", "239,171,95"]];

  function themed(text) {
    if (!dark()) return JSON.parse(text);
    DARK.forEach(function (pair) { text = text.split(pair[0]).join(pair[1]); });
    return JSON.parse(text);
  }

  function colours(layout) {
    var d = dark();
    var ink = d ? "#e8e8ec" : "#1d1d1f", ink2 = d ? "#c4c4cc" : "#6b6b73";
    var grid = d ? "#2c2f34" : "#ececf1", axis = d ? "#4a4d55" : "#b9bbc2";
    var surface = d ? "#16181b" : "#ffffff";
    var u = { paper_bgcolor: surface, plot_bgcolor: surface, "font.color": ink2,
              "title.font.color": ink, "legend.font.color": ink2 };
    Object.keys(layout).forEach(function (k) {
      if (/^[xy]axis\d*$/.test(k)) {
        u[k + ".gridcolor"] = grid; u[k + ".linecolor"] = axis;
        u[k + ".tickfont.color"] = ink2; u[k + ".title.font.color"] = ink2;
      }
    });
    return u;
  }

  var CONFIG = { responsive: true, displaylogo: false, modeBarButtonsToRemove: ["lasso2d", "select2d"] };

  /* beside code (.sg-side, two columns): the chart takes the height of the code/output column */
  function sideHeight(target) {
    var side = target.closest(".sg-side");
    if (!side || getComputedStyle(side).gridTemplateColumns.split(" ").length < 2) return 0;
    return target.clientHeight;
  }

  function render(target, text) {
    var spec = themed(text), layout = spec.layout || {};
    delete layout.width; layout.autosize = true;
    var h = sideHeight(target);
    if (h > 0) layout.height = h;
    return window.Plotly.react(target, spec.data, layout, CONFIG)
      .then(function () { return window.Plotly.relayout(target, colours(target.layout)); });
  }

  function draw(box) {
    if (box.dataset.state) return;
    box.dataset.state = "loading";
    Promise.all([loadLib(), fetch(box.dataset.src).then(function (r) {
      if (!r.ok) throw new Error(r.status); return r.text();
    })]).then(function (res) {
      var target = document.createElement("div");
      target.className = "sg-plot-live";
      target._sgSpec = res[1];                          /* kept, to redraw on a light/dark switch */
      /* the text description moves with the chart: the picture's alt text, else the caption */
      var img = box.querySelector("img"), fig = box.closest("figure");
      var cap = fig && fig.querySelector("figcaption");
      var label = (img && img.alt) || (cap ? cap.textContent.trim() : "");
      if (label) { target.setAttribute("role", "img"); target.setAttribute("aria-label", label); }
      box.replaceChildren(target);
      return render(target, res[1]).then(function () {
        box.dataset.state = "live";
        followSide(target);
      });
    }).catch(function () { box.dataset.state = "picture"; });   /* the picture stays */
  }

  /* redraw a side chart when its row changes size (window width, fonts, stacked/side by side) */
  function followSide(target) {
    var side = target.closest(".sg-side");
    if (!side || !("ResizeObserver" in window)) return;
    var last = "", queued = false;
    new ResizeObserver(function () {
      if (queued) return; queued = true;
      requestAnimationFrame(function () {
        queued = false;
        var key = side.clientWidth + "x" + sideHeight(target);
        if (key !== last) { last = key; render(target, target._sgSpec); }
      });
    }).observe(side);
  }

  function recolour() {
    if (!window.Plotly) return;
    document.querySelectorAll(".sg-plot-live").forEach(function (el) { render(el, el._sgSpec); });
  }

  function init() {
    var boxes = document.querySelectorAll(".sg-plot[data-src]");
    if (!boxes.length) return;
    if (!("IntersectionObserver" in window)) { boxes.forEach(draw); return; }
    var io = new IntersectionObserver(function (entries) {
      entries.forEach(function (e) { if (e.isIntersecting) { io.unobserve(e.target); draw(e.target); } });
    }, { rootMargin: "300px" });
    boxes.forEach(function (b) { io.observe(b); });
  }

  new MutationObserver(recolour).observe(document.body, { attributes: true, attributeFilter: ["data-md-color-scheme"] });
  if (window.document$ && window.document$.subscribe) { window.document$.subscribe(init); }   /* Material page loads */
  else { document.addEventListener("DOMContentLoaded", init); }
})();
