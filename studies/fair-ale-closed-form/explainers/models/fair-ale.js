// FAIR annual loss (ALE): the closed-form mean E[LEF]·E[LM] and its variance, the two Monte Carlo
// implementations (product and compound), and the three conditions under which the closed form stops holding
// (correlated LEF and LM, an annual cap, LEF rounded to whole events). Source: fair_ale_closed_form.ipynb.
// Loaded by the pages as a script (global FA) and by Node (module.exports).
(function (root) {
  "use strict";
  var M = typeof module !== "undefined" && module.exports ? require("../assets/mathx.js") : root.SDM;

  var DEFAULTS = {
    // ---- The notebook's inputs and settings, with its own names ------------------------------------------------
    LEF: [0.2, 1.0, 4.0],                 // PERT (min, most likely, max): loss events per year
    PLM: [50000, 250000, 2000000],        // PERT: primary loss magnitude per event
    SLEF: [0.10, 0.30, 0.60],             // PERT: share of loss events with secondary loss
    SLM: [100000, 500000, 5000000],       // PERT: secondary loss magnitude per event
    LM_90CI: [100000, 3000000],           // lognormal LM fitted to this 90% interval
    GAMMA: 4.0,                           // PERT shape
    CI_Q: 0.95,                           // upper quantile of that interval: stats.norm.ppf(0.95)
    N_SIM: 1000000,                       // simulated years in the notebook's checks
    n_runs: 20,                           // section 6: independent thin runs
    n_max: 100000,                        // section 6: largest run size
    grid_from: 10,                        // section 6: the run-size grid starts at 10 (np.logspace(1, ...))
    n_iter: 10000,                        // section 7: iterations per run
    n_rep: 200,                           // section 7: repeated runs
    qs: [0.50, 0.90, 0.95, 0.99],         // section 7: quantiles in the table
    q_tail: 0.99,                         // the P99 of sections 7 and 9
    z_rule: 3,                            // check(): |z| < 3 counts as consistent with the closed form
    z_band: 1.96,                         // the 95% band (± 1.96 standard errors)
    lef_scale_case: 10,                   // section 9a: LEF x 10
    sigma_mults: [1, 2, 3],               // section 9b: sigma doubled and tripled
    round_scale_case: 0.25,               // section 9c: LEF x 0.25
    round_half: 0.5,                      // section 9c: draws below 0.5 round to zero events
    rhos: [-0.5, 0.5],                    // section 8a: correlations tried
    cap_q: 0.90,                          // section 8b: the cap is this quantile of the compound annual loss

    // ---- Explainer-only settings: not from the notebook ------------------------------------------------
    seed: 1,                              // first seed of the page's own random numbers
    tail_pool: 2000000,                   // step 3 of page 1: draws kept for the repeated runs (runs = pool / size, at most n_rep)
    sigma_mult_min: 0.5, sigma_mult_max: 3, sigma_mult_step: 0.25,   // page 1 slider: lognormal sigma multiple
    pc_years: 50000,                      // page 2: simulated years per implementation
    lef_scales: [0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10],   // page 2 slider: LEF multiples
    corr_n: 100000,                       // page 3: correlated draws
    rho_min: -0.9, rho_max: 0.9, rho_step: 0.1,                     // page 3 slider: correlation
    cap_years: 200000,                    // page 3: simulated years for the cap and the rounding checks
    cap_qs: [0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999, 1],         // page 3 slider: cap as a quantile (1 = no cap)
    round_scales: [0.15, 0.25, 0.4, 0.6, 1, 1.5, 2],           // page 3 slider: LEF multiples for rounding
    quad_nodes: 48,                       // Gauss-Hermite nodes per dimension for Cov(LEF, LM) under the copula
    lec_points: 200                       // points on each loss exceedance curve
  };

  // ---- PERT, lognormal, closed forms ---------------------------------------------------------------------
  function pert(t, g) {
    var a = t[0], m = t[1], b = t[2];
    return { a: a, m: m, b: b, al: 1 + g * (m - a) / (b - a), be: 1 + g * (b - m) / (b - a) };
  }
  function pertMean(t, g) { return (t[0] + g * t[1] + t[2]) / (g + 2); }
  function pertVar(t, g) { var e = pertMean(t, g); return (e - t[0]) * (t[2] - e) / (g + 3); }
  function pertPpf(u, t, g) { var p = pert(t, g); return p.a + (p.b - p.a) * M.betaIncInv(u, p.al, p.be); }
  function pertCdf(x, t, g) { var p = pert(t, g); return M.betaInc((x - p.a) / (p.b - p.a), p.al, p.be); }
  // A sampler for one PERT: draw(rng) -> value. Built once, so the beta parameters are not recomputed per draw.
  function pertSampler(t, g) {
    var p = pert(t, g), w = p.b - p.a;
    return function (rng) { return p.a + w * M.betaDraw(rng, p.al, p.be); };
  }
  function scaled(t, f) { return t.map(function (v) { return v * f; }); }

  function lognormalFrom90(ci, q) {
    var mu = (Math.log(ci[0]) + Math.log(ci[1])) / 2;
    var sigma = (Math.log(ci[1]) - Math.log(ci[0])) / (2 * M.normInv(q));
    return { mu: mu, sigma: sigma, mean: Math.exp(mu + sigma * sigma / 2) };
  }

  // Everything section 1 to 5 of the notebook computes by hand. lefFactor scales LEF (1 = the notebook's).
  function closed(s, lefFactor) {
    var g = s.GAMMA, lef = scaled(s.LEF, lefFactor === undefined ? 1 : lefFactor);
    var E_lef = pertMean(lef, g), V_lef = pertVar(lef, g);
    var E_plm = pertMean(s.PLM, g), V_plm = pertVar(s.PLM, g);
    var E_x2 = V_plm + E_plm * E_plm, E_l2 = V_lef + E_lef * E_lef;
    var E_slef = pertMean(s.SLEF, g), E_slm = pertMean(s.SLM, g);
    var ln = lognormalFrom90(s.LM_90CI, s.CI_Q);
    return {
      E_lef: E_lef, V_lef: V_lef, E_plm: E_plm, V_plm: V_plm, E_x2: E_x2, E_l2: E_l2,
      E_ale: E_lef * E_plm,
      var_product: E_l2 * E_x2 - (E_lef * E_plm) * (E_lef * E_plm),
      var_compound: E_lef * E_x2 + V_lef * E_plm * E_plm,
      E_slef: E_slef, E_slm: E_slm, E_lm_total: E_plm + E_slef * E_slm, E_ale_sec: E_lef * (E_plm + E_slef * E_slm),
      mu: ln.mu, sigma: ln.sigma, E_ln: ln.mean, E_ale_ln: E_lef * ln.mean
    };
  }

  // Product implementation with a lognormal LM whose sigma is multiplied by k: mean and variance.
  function lognormalProduct(s, k) {
    var c = closed(s), sig = k * c.sigma;
    var ex = Math.exp(c.mu + sig * sig / 2), ex2 = Math.exp(2 * c.mu + 2 * sig * sig);
    return { mean: c.E_lef * ex, variance: c.E_l2 * ex2 - c.E_lef * c.E_lef * ex * ex };
  }

  // ---- Gauss-Hermite quadrature and the exact mean under a Gaussian copula ---------------------------------
  // Nodes and weights for E[f(Z)], Z standard normal (weights sum to 1).
  var hermiteCache = {};
  function hermite(n) {
    if (hermiteCache[n]) return hermiteCache[n];
    var x = new Array(n), w = new Array(n), m = (n + 1) >> 1, z = 0, pp = 0, PIM4 = 0.7511255444649425;
    for (var i = 0; i < m; i++) {
      if (i === 0) z = Math.sqrt(2 * n + 1) - 1.85575 * Math.pow(2 * n + 1, -0.16667);
      else if (i === 1) z -= 1.14 * Math.pow(n, 0.426) / z;
      else if (i === 2) z = 1.86 * z - 0.86 * x[0];
      else if (i === 3) z = 1.91 * z - 0.91 * x[1];
      else z = 2 * z - x[i - 2];
      for (var it = 0; it < 100; it++) {
        var p1 = PIM4, p2 = 0, p3;
        for (var j = 0; j < n; j++) { p3 = p2; p2 = p1; p1 = z * Math.sqrt(2 / (j + 1)) * p2 - Math.sqrt(j / (j + 1)) * p3; }
        pp = Math.sqrt(2 * n) * p2;
        var z1 = z;
        z = z1 - p1 / pp;
        if (Math.abs(z - z1) <= 1e-15 * Math.max(1, Math.abs(z))) break;
      }
      x[i] = z; x[n - 1 - i] = -z;
      w[i] = w[n - 1 - i] = 2 / (pp * pp);
    }
    var out = { z: x.map(function (v) { return Math.SQRT2 * v; }), w: w.map(function (v) { return v / Math.sqrt(Math.PI); }) };
    hermiteCache[n] = out;
    return out;
  }

  // E[LEF · LM] when LEF = F1^-1(Phi(Z1)), LM = F2^-1(Phi(Z2)) and corr(Z1, Z2) = rho. The mean of the
  // correlated product is this; Cov(LEF, LM) is this minus E[LEF]·E[LM].
  function copulaMean(rho, s, nodes) {
    var h = hermite(nodes || s.quad_nodes), g = s.GAMMA, r = Math.sqrt(1 - rho * rho), total = 0;
    for (var i = 0; i < h.z.length; i++) {
      var lef = pertPpf(M.normCdf(h.z[i]), s.LEF, g), inner = 0;
      for (var j = 0; j < h.z.length; j++) inner += h.w[j] * pertPpf(M.normCdf(rho * h.z[i] + r * h.z[j]), s.PLM, g);
      total += h.w[i] * lef * inner;
    }
    return total;
  }
  function copulaCov(rho, s) { return copulaMean(rho, s) - closed(s).E_ale; }

  // ---- Rounding LEF to whole events: exact ---------------------------------------------------------------
  // E[round(L)] for L = f·PERT(LEF) is the sum over k >= 1 of P(L > k - 1/2).
  function roundedExact(s, f) {
    var lef = scaled(s.LEF, f), g = s.GAMMA, h = s.round_half, total = 0;
    for (var k = 1; k - h < lef[2]; k++) total += 1 - pertCdf(k - h, lef, g);
    return { expected: total, ratio: total / pertMean(lef, g), shareBelowHalf: pertCdf(h, lef, g) };
  }

  // ---- Simple simulations (fresh draws; used by the tests) -------------------------------------------------
  function simProduct(n, rng, s, f) {
    var lef = pertSampler(scaled(s.LEF, f || 1), s.GAMMA), lm = pertSampler(s.PLM, s.GAMMA), out = new Float64Array(n);
    for (var i = 0; i < n; i++) out[i] = lef(rng) * lm(rng);
    return out;
  }
  // Compound: Poisson events given the LEF draw (or the LEF draw rounded, when round is true), one LM per event.
  function simCompound(n, rng, s, f, round) {
    var lef = pertSampler(scaled(s.LEF, f || 1), s.GAMMA), lm = pertSampler(s.PLM, s.GAMMA), out = new Float64Array(n);
    for (var i = 0; i < n; i++) {
      var lam = lef(rng), k = round ? Math.round(lam) : M.poissonDraw(rng, lam), total = 0;
      for (; k > 0; k--) total += lm(rng);
      out[i] = total;
    }
    return out;
  }
  function simLognormalProduct(n, rng, s, k) {
    var lef = pertSampler(s.LEF, s.GAMMA), c = closed(s), out = new Float64Array(n);
    for (var i = 0; i < n; i++) out[i] = lef(rng) * Math.exp(c.mu + k * c.sigma * rng.normal());
    return out;
  }
  function simCorrelated(n, rho, rng, s) {
    var r = Math.sqrt(1 - rho * rho), out = new Float64Array(n);
    for (var i = 0; i < n; i++) {
      var z1 = rng.normal(), z2 = rho * z1 + r * rng.normal();
      out[i] = pertPpf(M.normCdf(z1), s.LEF, s.GAMMA) * pertPpf(M.normCdf(z2), s.PLM, s.GAMMA);
    }
    return out;
  }

  // ---- Summaries -----------------------------------------------------------------------------------------
  // Mean, standard deviation (n - 1) and Monte Carlo standard error of the mean.
  function meanSe(x) {
    var n = x.length, sum = 0;
    for (var i = 0; i < n; i++) sum += x[i];
    var mean = sum / n, ss = 0;
    for (i = 0; i < n; i++) { var d = x[i] - mean; ss += d * d; }
    var sd = Math.sqrt(ss / (n - 1));
    return { n: n, mean: mean, sd: sd, se: sd / Math.sqrt(n) };
  }
  // The notebook's check(): z = (simulated mean - closed form) / standard error; consistent if |z| < z_rule.
  function check(x, target, s) {
    var m = meanSe(x), z = (m.mean - target) / m.se;
    return { mean: m.mean, se: m.se, z: z, consistent: Math.abs(z) < s.z_rule };
  }
  function sortedCopy(x) { return Float64Array.from(x).sort(); }
  function quantile(x, q) { return M.quantileSorted(sortedCopy(x), q); }
  function cappedMean(x, cap) {
    var out = new Float64Array(x.length);
    for (var i = 0; i < x.length; i++) out[i] = Math.min(x[i], cap);
    return out;
  }
  // P(S > x) at each x, from an ascending-sorted sample (as 1 - searchsorted(side="right") / n).
  function exceedance(sorted, xs) {
    var n = sorted.length;
    return xs.map(function (x) {
      var lo = 0, hi = n;
      while (lo < hi) { var mid = (lo + hi) >> 1; if (sorted[mid] <= x) lo = mid + 1; else hi = mid; }
      return 1 - lo / n;
    });
  }
  // Coefficient of variation across runs, as the notebook computes it (np.std, n in the denominator).
  function cv(values) {
    var n = values.length, sum = 0, ss = 0;
    for (var i = 0; i < n; i++) sum += values[i];
    var mean = sum / n;
    for (i = 0; i < n; i++) ss += (values[i] - mean) * (values[i] - mean);
    return Math.sqrt(ss / n) / mean;
  }

  // ---- Draws the pages keep and reuse ------------------------------------------------------------------
  // Page 1, step 2: n_runs runs of the product implementation, each with its own seed, grown on demand.
  // A run's first n years are the same whatever size is asked for later, so the slider only extends them.
  function convergence(s, seed) {
    var lefDraw = pertSampler(s.LEF, s.GAMMA), lmDraw = pertSampler(s.PLM, s.GAMMA), runs = [];
    for (var k = 0; k < s.n_runs; k++) runs.push({ rng: M.makeRng(seed + k), count: 0, sum: 0, path: [] });
    // Checkpoints: 200 log-spaced sizes from grid_from to n_max (as the notebook's grid), plus the slider's sizes.
    var lo = Math.log10(s.grid_from), hi = Math.log10(s.n_max), pts = 200, seen = {};
    var grid = sizes(s);
    for (var i = 0; i < pts; i++) grid.push(Math.floor(Math.pow(10, lo + (hi - lo) * i / (pts - 1)) + 1e-9));
    grid = grid.filter(function (v) { if (seen[v]) return false; seen[v] = true; return true; })
               .sort(function (a, b) { return a - b; });
    function grow(n) {
      runs.forEach(function (r) {
        var next = r.path.length;
        while (r.count < n) {
          r.sum += lefDraw(r.rng) * lmDraw(r.rng);
          r.count += 1;
          if (next < grid.length && r.count === grid[next]) { r.path.push([r.count, r.sum / r.count]); next += 1; }
        }
      });
    }
    // Each run's simulated mean at n years, and its path of running means up to n.
    function at(n) {
      grow(n);
      return runs.map(function (r) {
        var path = r.path.filter(function (p) { return p[0] <= n; });
        var mean = path.length && path[path.length - 1][0] === n ? path[path.length - 1][1] : NaN;
        return { path: path, mean: mean };
      });
    }
    return { grid: grid, at: at };
  }

  // Page 1, step 3: one pool of LEF draws and standard normals; runs of size n take consecutive slices of it.
  // A lognormal LM with sigma multiplied by k is exp(mu + k·sigma·z), so the sigma slider reuses the same draws.
  function tailPool(s, seed) {
    var size = s.tail_pool, lam = null, z = null, c = closed(s);
    function fill() {
      var rng = M.makeRng(seed), lef = pertSampler(s.LEF, s.GAMMA);
      lam = new Float64Array(size); z = new Float64Array(size);
      for (var i = 0; i < size; i++) { lam[i] = lef(rng); z[i] = rng.normal(); }
    }
    function runsFor(n) { return Math.min(s.n_rep, Math.floor(size / n)); }
    function spread(n, k) {
      if (!lam) fill();
      var R = runsFor(n), means = new Float64Array(R), tails = new Float64Array(R), buf = new Float64Array(n);
      var mu = c.mu, sg = k * c.sigma;
      for (var r = 0; r < R; r++) {
        var sum = 0, off = r * n;
        for (var i = 0; i < n; i++) { var v = lam[off + i] * Math.exp(mu + sg * z[off + i]); buf[i] = v; sum += v; }
        means[r] = sum / n;
        buf.sort();
        tails[r] = M.quantileSorted(buf, s.q_tail);
      }
      var lp = lognormalProduct(s, k);
      return { runs: R, n: n, means: means, tails: tails, cvMean: cv(means), cvTail: cv(tails),
               cvMeanExact: Math.sqrt(lp.variance) / lp.mean / Math.sqrt(n), exactMean: lp.mean };
    }
    return { runsFor: runsFor, spread: spread };
  }

  // Pages 2 and 3: simulated years whose LEF can be scaled without new draws. Each year keeps its LEF draw (at
  // scale 1), one uniform that sets its Poisson count by inversion, and one LM for the product implementation;
  // per-event LMs come from a pool that grows when a larger LEF needs more events.
  function yearPool(s, nYears, seed) {
    var rng = M.makeRng(seed), lefDraw = pertSampler(s.LEF, s.GAMMA), lmDraw = pertSampler(s.PLM, s.GAMMA);
    var lam = new Float64Array(nYears), u = new Float64Array(nYears), x = new Float64Array(nYears);
    for (var i = 0; i < nYears; i++) { lam[i] = lefDraw(rng); u[i] = rng.uniform(); x[i] = lmDraw(rng); }
    var events = new Float64Array(0), cache = {};
    function needEvents(k) {
      if (k <= events.length) return;
      var grown = new Float64Array(Math.max(k, Math.ceil(events.length * 1.5)));
      grown.set(events);
      for (var j = events.length; j < grown.length; j++) grown[j] = lmDraw(rng);
      events = grown;
    }
    // mode "poisson": events ~ Poisson(f·LEF draw); mode "round": round(f·LEF draw) events.
    function at(f, mode) {
      var key = f + "|" + mode;
      if (cache[key]) return cache[key];
      var counts = new Int32Array(nYears), total = 0, below = 0;
      for (var i = 0; i < nYears; i++) {
        var l = f * lam[i];
        counts[i] = mode === "round" ? Math.round(l) : M.poissonInv(u[i], l);
        total += counts[i];
        if (l < s.round_half) below += 1;
      }
      needEvents(total);
      var product = new Float64Array(nYears), compound = new Float64Array(nYears), lefSum = 0, countSum = 0, off = 0;
      for (i = 0; i < nYears; i++) {
        product[i] = f * lam[i] * x[i];
        var t = 0;
        for (var k = 0; k < counts[i]; k++) t += events[off + k];
        off += counts[i];
        compound[i] = t;
        lefSum += f * lam[i]; countSum += counts[i];
      }
      cache[key] = { product: product, compound: compound, meanCount: countSum / nYears, meanLef: lefSum / nYears,
                     shareBelowHalf: below / nYears };
      return cache[key];
    }
    return { at: at, years: nYears };
  }

  // Page 3: correlated LEF and LM through a Gaussian copula. The normals are kept; the LEF values do not depend
  // on rho, so a new rho only recomputes the LM side.
  function corrPool(s, seed) {
    var n = s.corr_n, rng = M.makeRng(seed), z1 = new Float64Array(n), w = new Float64Array(n), lef = null, cache = {};
    for (var i = 0; i < n; i++) { z1[i] = rng.normal(); w[i] = rng.normal(); }
    function at(rho) {
      var key = rho.toFixed(6);
      if (cache[key]) return cache[key];
      if (!lef) { lef = new Float64Array(n); for (var j = 0; j < n; j++) lef[j] = pertPpf(M.normCdf(z1[j]), s.LEF, s.GAMMA); }
      var r = Math.sqrt(1 - rho * rho), out = new Float64Array(n);
      var p = pert(s.PLM, s.GAMMA), width = p.b - p.a;
      for (var i = 0; i < n; i++) out[i] = lef[i] * (p.a + width * M.betaIncInv(M.normCdf(rho * z1[i] + r * w[i]), p.al, p.be));
      cache[key] = out;
      return out;
    }
    return { at: at, n: n };
  }

  // ---- What the pages offer ------------------------------------------------------------------------------
  // Run sizes for page 1: 1-2-5 steps from grid_from to n_max.
  function sizes(s) {
    var out = [];
    for (var mag = s.grid_from; mag <= s.n_max; mag *= 10) {
      [1, 2, 5].forEach(function (m) { if (m * mag >= s.grid_from && m * mag <= s.n_max) out.push(m * mag); });
    }
    return out;
  }

  var api = {
    DEFAULTS: DEFAULTS, pert: pert, pertMean: pertMean, pertVar: pertVar, pertPpf: pertPpf, pertCdf: pertCdf,
    pertSampler: pertSampler, scaled: scaled, lognormalFrom90: lognormalFrom90, closed: closed,
    lognormalProduct: lognormalProduct, hermite: hermite, copulaMean: copulaMean, copulaCov: copulaCov,
    roundedExact: roundedExact, simProduct: simProduct, simCompound: simCompound,
    simLognormalProduct: simLognormalProduct, simCorrelated: simCorrelated, meanSe: meanSe, check: check,
    sortedCopy: sortedCopy, quantile: quantile, cappedMean: cappedMean, exceedance: exceedance, cv: cv,
    convergence: convergence, tailPool: tailPool, yearPool: yearPool, corrPool: corrPool, sizes: sizes
  };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.FA = api;
})(typeof self !== "undefined" ? self : this);
