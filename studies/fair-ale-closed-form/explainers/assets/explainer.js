// Page plumbing shared by the explainers: number formats, sliders, the step-by-step flow and SVG chart parts.
// Plain JavaScript, no dependencies. Global: SDX.
(function (root) {
  "use strict";
  var NS = "http://www.w3.org/2000/svg";

  // ---- formats -------------------------------------------------------------------------------
  var fmt = {
    usd: function (x) { return "$" + Math.round(x).toLocaleString("en-US"); },
    usdShort: function (x) {
      var a = Math.abs(x);
      if (a >= 1e9) return "$" + (x / 1e9).toFixed(1) + "B";
      if (a >= 1e6) return "$" + (x / 1e6).toFixed(a >= 1e7 ? 0 : 1) + "M";
      if (a >= 1e3) return "$" + Math.round(x / 1e3) + "K";
      return "$" + Math.round(x);
    },
    pct: function (x, digits) { return (100 * x).toFixed(digits === undefined ? 0 : digits) + "%"; },
    num: function (x, digits) { return x.toLocaleString("en-US", { maximumFractionDigits: digits || 0 }); },
    // A count in words, as prose writes small counts ("three vendors"); larger counts as digits.
    word: function (n) {
      var w = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve"];
      return n >= 0 && n < w.length && n === Math.round(n) ? w[n] : n.toLocaleString("en-US");
    },
    // "1-in-100" from a probability level such as 0.99.
    oneIn: function (q) { return "1-in-" + Math.round(1 / (1 - q)).toLocaleString("en-US"); },
    // "a" or "an" before a formatted number, by how it is read aloud: an 8%, an 11%, an 18,000, an $800,000; a 1%, a 180.
    article: function (text) {
      var lead = String(text).replace(/^[^0-9]*/, "").split(/[^0-9]/)[0];
      return lead.charAt(0) === "8" || lead === "11" || lead === "18" ? "an" : "a";
    }
  };

  // ---- small DOM helpers ---------------------------------------------------------------------
  function byId(id) { return document.getElementById(id); }

  function setText(id, text) { byId(id).textContent = text; }

  function svg(tag, attrs, text) {
    var node = document.createElementNS(NS, tag);
    for (var k in attrs) node.setAttribute(k, attrs[k]);
    if (text !== undefined) node.textContent = text;
    return node;
  }

  function clear(node) { while (node.firstChild) node.removeChild(node.firstChild); }

  // ---- slider --------------------------------------------------------------------------------
  // Builds: label + live value + range input inside the element with the given id.
  // opts: {label, min, max, step, value, format(value) -> text, hint, onInput(value)}
  function slider(id, opts) {
    var box = byId(id);
    box.classList.add("control");
    var label = document.createElement("label");
    var name = document.createElement("span");
    name.textContent = opts.label;
    var value = document.createElement("span");
    value.className = "value";
    label.appendChild(name);
    label.appendChild(value);
    var input = document.createElement("input");
    input.type = "range";
    input.min = opts.min; input.max = opts.max; input.step = opts.step; input.value = opts.value;
    input.setAttribute("aria-label", opts.label);
    box.appendChild(label);
    box.appendChild(input);
    if (opts.hint) {
      var hint = document.createElement("div");
      hint.className = "hint";
      hint.textContent = opts.hint;
      box.appendChild(hint);
    }
    function show() { value.textContent = opts.format(parseFloat(input.value)); }
    input.addEventListener("input", function () { show(); opts.onInput(parseFloat(input.value)); });
    show();
    return { get: function () { return parseFloat(input.value); },
             set: function (v) { input.value = v; show(); } };
  }

  // ---- inputs a reader can change ------------------------------------------------------------
  // A collapsible panel of number fields, one group per input, inside the element with the given id.
  // opts: {title, intro, resetLabel, groups: [{key, label, names: [field name, ...]}], values: {key: [numbers]},
  //        defaults: {key: [numbers]}, open, errors(values) -> [messages], onApply(values)}
  // A change is applied when a field is left or Enter is pressed. Invalid values show the messages and change nothing.
  function inputsPanel(id, opts) {
    var box = byId(id), fields = {};
    var details = document.createElement("details");
    details.className = "inputs";
    var summary = document.createElement("summary");
    summary.textContent = opts.title;
    details.appendChild(summary);
    var intro = document.createElement("p");
    intro.className = "hint";
    intro.textContent = opts.intro;
    details.appendChild(intro);
    opts.groups.forEach(function (g) {
      var set = document.createElement("fieldset"), legend = document.createElement("legend");
      legend.textContent = g.label;
      set.appendChild(legend);
      fields[g.key] = g.names.map(function (name) {
        var label = document.createElement("label"), span = document.createElement("span"), input = document.createElement("input");
        span.textContent = name;
        input.type = "number"; input.step = "any"; input.inputMode = "decimal";
        input.setAttribute("aria-label", g.label + ", " + name);
        input.addEventListener("change", apply);
        input.addEventListener("keydown", function (ev) { if (ev.key === "Enter") apply(); });
        label.appendChild(span); label.appendChild(input); set.appendChild(label);
        return input;
      });
      details.appendChild(set);
    });
    var error = document.createElement("p");
    error.className = "error"; error.setAttribute("role", "alert");
    details.appendChild(error);
    var reset = document.createElement("button");
    reset.type = "button"; reset.textContent = opts.resetLabel;
    // Reset applies opts.defaults whole, so it also restores inputs this panel has no field for.
    reset.addEventListener("click", function () { fill(opts.defaults); error.textContent = ""; opts.onApply(opts.defaults); });
    var action = document.createElement("div");
    action.className = "action";
    action.appendChild(reset);
    details.appendChild(action);
    box.appendChild(details);

    function fill(values) {
      for (var key in fields) fields[key].forEach(function (input, i) { input.value = String(values[key][i]); });
    }
    function read() {
      var out = {};
      for (var key in fields) out[key] = fields[key].map(function (input) { return input.value.trim() === "" ? NaN : Number(input.value); });
      return out;
    }
    function apply() {
      var values = read(), problems = opts.errors(values);
      error.textContent = problems.join(" ");
      if (!problems.length) opts.onApply(values);
    }
    fill(opts.values);
    if (opts.open) details.open = true;
    return { fill: fill };
  }

  // Puts query (such as "?lef=0.5,2,6", or "") into the page address and into the links to the other pages, so a
  // reader's inputs survive a reload and follow them from page to page. Nothing is sent anywhere.
  function carryQuery(query) {
    try { history.replaceState(null, "", location.pathname + query); } catch (e) { /* some browsers refuse on file:// */ }
    Array.prototype.forEach.call(document.querySelectorAll("header.top a[href*='.html']"), function (a) {
      a.setAttribute("href", a.getAttribute("href").split("?")[0] + query);
    });
  }

  // ---- step-by-step flow ---------------------------------------------------------------------
  // Elements carry data-from="n" (shown from step n on) or data-only="n" (shown in step n only).
  // Needs: #stepno, #back, #next in the page. onChange(step) is called after each move.
  function steps(count, onChange) {
    var current = 1;
    function apply() {
      Array.prototype.forEach.call(document.querySelectorAll("[data-from]"), function (n) {
        n.hidden = current < parseInt(n.getAttribute("data-from"), 10);
      });
      Array.prototype.forEach.call(document.querySelectorAll("[data-only]"), function (n) {
        n.hidden = current !== parseInt(n.getAttribute("data-only"), 10);
      });
      setText("stepno", "Step " + current + " of " + count);
      byId("back").disabled = current === 1;
      byId("next").disabled = current === count;
      if (onChange) onChange(current);
    }
    byId("back").addEventListener("click", function () { if (current > 1) { current -= 1; apply(); } });
    byId("next").addEventListener("click", function () { if (current < count) { current += 1; apply(); } });
    apply();
    return { current: function () { return current; } };
  }

  // ---- chart parts ---------------------------------------------------------------------------
  // "Nice" tick values covering [min, max].
  function ticks(min, max, target) {
    var span = max - min || 1;
    var raw = span / (target || 5);
    var mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var norm = raw / mag;
    var step = (norm < 1.5 ? 1 : norm < 3 ? 2 : norm < 7 ? 5 : 10) * mag;
    var out = [];
    for (var v = Math.ceil(min / step) * step; v <= max + step * 1e-9; v += step) out.push(+v.toPrecision(12));
    return out;
  }

  // Draws axes into an <svg> and returns the scales.
  // opts: {width, height, margin{l,r,t,b}, x[min,max], y[min,max], xFormat, yFormat, xLabel, yLabel, xTicks, yTicks}
  function axes(el, opts) {
    clear(el);
    var w = opts.width || 820, h = opts.height || 340;
    var m = opts.margin || { l: 74, r: 18, t: 14, b: 48 };
    el.setAttribute("viewBox", "0 0 " + w + " " + h);
    el.setAttribute("role", "img");
    var x0 = opts.x[0], x1 = opts.x[1], y0 = opts.y[0], y1 = opts.y[1];
    function sx(v) { return m.l + (v - x0) / (x1 - x0) * (w - m.l - m.r); }
    function sy(v) { return h - m.b - (v - y0) / (y1 - y0) * (h - m.t - m.b); }
    (opts.yTicks || ticks(y0, y1, 5)).forEach(function (t) {
      el.appendChild(svg("line", { x1: m.l, x2: w - m.r, y1: sy(t), y2: sy(t), "class": "grid" }));
      el.appendChild(svg("text", { x: m.l - 8, y: sy(t) + 4, "text-anchor": "end" }, opts.yFormat ? opts.yFormat(t) : t));
    });
    (opts.xTicks || ticks(x0, x1, 6)).forEach(function (t) {
      var label = el.appendChild(svg("text", { x: sx(t), y: h - m.b + 18, "text-anchor": "middle" }, opts.xFormat ? opts.xFormat(t) : t));
      // A centred label at either end of the axis can run past the chart's edge: align it to the tick instead.
      var half = 0;
      try { half = label.getBBox().width / 2; } catch (e) { /* not rendered yet: keep it centred */ }
      if (sx(t) + half > w) label.setAttribute("text-anchor", "end");
      else if (sx(t) - half < 0) label.setAttribute("text-anchor", "start");
    });
    el.appendChild(svg("line", { x1: m.l, x2: w - m.r, y1: sy(y0), y2: sy(y0), "class": "axis" }));
    if (opts.xLabel) el.appendChild(svg("text", { x: (m.l + w - m.r) / 2, y: h - 8, "text-anchor": "middle" }, opts.xLabel));
    if (opts.yLabel) el.appendChild(svg("text", { x: 14, y: (m.t + h - m.b) / 2, "text-anchor": "middle",
      transform: "rotate(-90 14 " + (m.t + h - m.b) / 2 + ")" }, opts.yLabel));
    return { sx: sx, sy: sy, width: w, height: h, margin: m };
  }

  // Adds a line through points [[x, y], ...] using the scales from axes().
  function line(el, scale, points, attrs) {
    var d = points.map(function (p, i) { return (i ? "L" : "M") + scale.sx(p[0]).toFixed(2) + " " + scale.sy(p[1]).toFixed(2); }).join(" ");
    var a = { d: d, fill: "none", stroke: "#34495e", "stroke-width": 2.5, "stroke-linejoin": "round" };
    for (var k in attrs) a[k] = attrs[k];
    el.appendChild(svg("path", a));
  }

  // Horizontal bars for a few named values; the highlighted one is drawn in the accent colour.
  // rows: [{label, value, highlight}], opts: {max, format, width, rowHeight, labelWidth}
  function bars(el, rows, opts) {
    clear(el);
    var w = opts.width || 300, rh = opts.rowHeight || 34, lw = opts.labelWidth || 104, vw = opts.valueWidth || 78;
    var h = rows.length * rh + 4;
    el.setAttribute("viewBox", "0 0 " + w + " " + h);
    el.setAttribute("role", "img");
    rows.forEach(function (r, i) {
      var y = i * rh + 6, len = Math.max(1, r.value / opts.max * (w - lw - vw));
      el.appendChild(svg("text", { x: 0, y: y + 15 }, r.label));
      el.appendChild(svg("rect", { x: lw, y: y, width: len, height: rh - 14, rx: 2,
        fill: r.highlight ? "#e74c3c" : "#bdc3c7" }));
      var t = svg("text", { x: lw + len + 6, y: y + 15 }, opts.format(r.value));
      if (r.highlight) { t.setAttribute("style", "fill:#1a1a1a;font-weight:700"); }
      el.appendChild(t);
    });
  }

  root.SDX = { fmt: fmt, byId: byId, setText: setText, svg: svg, clear: clear, slider: slider,
               inputsPanel: inputsPanel, carryQuery: carryQuery, steps: steps, ticks: ticks, axes: axes, line: line, bars: bars };
})(typeof self !== "undefined" ? self : this);
