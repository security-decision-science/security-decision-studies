// Small numeric helpers shared by the explainers. Plain JavaScript, no dependencies.
// Loaded by the pages as a script (global SDM) and by the Node tests (module.exports).
(function (root) {
  "use strict";

  // Standard normal CDF, double precision (Hart 1968 rational approximation, as given by West 2005).
  function normCdf(x) {
    var ax = Math.abs(x), c;
    if (ax > 37) {
      c = 0;
    } else {
      var e = Math.exp(-ax * ax / 2), b;
      if (ax < 7.07106781186547) {
        b = 3.52624965998911e-02 * ax + 0.700383064443688;
        b = b * ax + 6.37396220353165;
        b = b * ax + 33.912866078383;
        b = b * ax + 112.079291497871;
        b = b * ax + 221.213596169931;
        b = b * ax + 220.206867912376;
        c = e * b;
        b = 8.83883476483184e-02 * ax + 1.75566716318264;
        b = b * ax + 16.064177579207;
        b = b * ax + 86.7807322029461;
        b = b * ax + 296.564248779674;
        b = b * ax + 637.333633378831;
        b = b * ax + 793.826512519948;
        b = b * ax + 440.413735824752;
        c = c / b;
      } else {
        b = ax + 0.65;
        b = ax + 4 / b;
        b = ax + 3 / b;
        b = ax + 2 / b;
        b = ax + 1 / b;
        c = e / b / 2.506628274631;
      }
    }
    return x > 0 ? 1 - c : c;
  }

  // Lognormal(meanlog, sdlog): mean, and probability and partial expectation on an interval (a, b).
  function lognormalMean(meanlog, sdlog) {
    return Math.exp(meanlog + sdlog * sdlog / 2);
  }

  function lognormalInterval(meanlog, sdlog, a, b) {
    function z(x, shift) {
      if (x <= 0) return -Infinity;
      if (x === Infinity) return Infinity;
      return (Math.log(x) - meanlog - shift) / sdlog;
    }
    var s2 = sdlog * sdlog;
    return {
      prob: normCdf(z(b, 0)) - normCdf(z(a, 0)),                                   // P(a < X < b)
      partial: lognormalMean(meanlog, sdlog) * (normCdf(z(b, s2)) - normCdf(z(a, s2))) // E[X; a < X < b]
    };
  }

  // Seedable random numbers (mulberry32) so a page can redraw the same picture or a new one on request.
  function makeRng(seed) {
    var s = seed >>> 0;
    function uniform() {
      s = (s + 0x6D2B79F5) >>> 0;
      var t = s;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    }
    var spare = null;
    function normal() {                       // Box-Muller, keeps the second value
      if (spare !== null) { var v = spare; spare = null; return v; }
      var u1 = 1 - uniform(), u2 = uniform();
      var r = Math.sqrt(-2 * Math.log(u1)), a = 2 * Math.PI * u2;
      spare = r * Math.sin(a);
      return r * Math.cos(a);
    }
    function poisson(lam) {                   // Knuth; fine for the small rates used here
      var limit = Math.exp(-lam), k = 0, p = 1;
      do { k += 1; p *= uniform(); } while (p > limit);
      return k - 1;
    }
    function lognormal(meanlog, sdlog) {
      return Math.exp(meanlog + sdlog * normal());
    }
    return { uniform: uniform, normal: normal, poisson: poisson, lognormal: lognormal };
  }

  // Quantile of an ascending-sorted array, linear interpolation (the numpy default).
  function quantileSorted(sorted, q) {
    var n = sorted.length;
    if (n === 0) return NaN;
    var h = (n - 1) * q, lo = Math.floor(h), hi = Math.ceil(h);
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (h - lo);
  }

  // Index of the smallest value; the first one on a tie (as numpy.argmin).
  function argmin(values) {
    var best = 0;
    for (var i = 1; i < values.length; i++) if (values[i] < values[best]) best = i;
    return best;
  }

  // ---- Added for the FAIR ALE study: normal quantile, gamma function, incomplete beta and its inverse,
  // ---- gamma, beta and large-rate Poisson samplers, Poisson by inversion. -------------------------------

  // Standard normal quantile: Acklam's rational approximation, then Halley steps against normCdf.
  function normInv(p) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    var b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01];
    var c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    var d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
    var lo = 0.02425, q, r, x;
    if (p < lo) {
      q = Math.sqrt(-2 * Math.log(p));
      x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    } else if (p <= 1 - lo) {
      q = p - 0.5; r = q * q;
      x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    } else {
      q = Math.sqrt(-2 * Math.log(1 - p));
      x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    for (var i = 0; i < 2; i++) {
      var e = normCdf(x) - p, u = e * Math.sqrt(2 * Math.PI) * Math.exp(x * x / 2);
      x = x - u / (1 + x * u / 2);
    }
    return x;
  }

  // log Gamma(x), Lanczos approximation (g = 7, nine terms), about 15 significant digits.
  var LANCZOS = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
                 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  function lgamma(x) {
    if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
    x -= 1;
    var s = LANCZOS[0], t = x + 7.5;
    for (var i = 1; i < 9; i++) s += LANCZOS[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(s);
  }

  function lbeta(a, b) { return lgamma(a) + lgamma(b) - lgamma(a + b); }

  // Continued fraction for the incomplete beta function (modified Lentz).
  function betaCf(a, b, x) {
    var tiny = 1e-300, qab = a + b, qap = a + 1, qam = a - 1;
    var c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < tiny) d = tiny;
    d = 1 / d;
    var h = d;
    for (var m = 1; m <= 500; m++) {
      var m2 = 2 * m, aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < tiny) d = tiny;
      c = 1 + aa / c; if (Math.abs(c) < tiny) c = tiny;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < tiny) d = tiny;
      c = 1 + aa / c; if (Math.abs(c) < tiny) c = tiny;
      d = 1 / d;
      var del = d * c;
      h *= del;
      if (Math.abs(del - 1) < 1e-16) break;
    }
    return h;
  }

  // Regularised incomplete beta I_x(a, b): the CDF of a Beta(a, b) variable at x.
  function betaInc(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    var front = Math.exp(a * Math.log(x) + b * Math.log1p(-x) - lbeta(a, b));
    if (x < (a + 1) / (a + b + 2)) return front * betaCf(a, b, x) / a;
    return 1 - front * betaCf(b, a, 1 - x) / b;
  }

  // Inverse of betaInc in x: the Beta(a, b) quantile. A standard first guess, then Halley steps kept
  // inside a shrinking bracket, so it always converges.
  function betaIncInv(p, a, b) {
    if (p <= 0) return 0;
    if (p >= 1) return 1;
    var x, lb = lbeta(a, b);
    if (a >= 1 && b >= 1) {
      var pp = p < 0.5 ? p : 1 - p, t = Math.sqrt(-2 * Math.log(pp));
      var y = (2.30753 + t * 0.27061) / (1 + t * (0.99229 + t * 0.04481)) - t;
      if (p < 0.5) y = -y;
      var al = (y * y - 3) / 6, h = 2 / (1 / (2 * a - 1) + 1 / (2 * b - 1));
      var w = y * Math.sqrt(al + h) / h - (1 / (2 * b - 1) - 1 / (2 * a - 1)) * (al + 5 / 6 - 2 / (3 * h));
      x = a / (a + b * Math.exp(2 * w));
    } else {
      var lna = Math.log(a / (a + b)), lnb = Math.log(b / (a + b));
      var ta = Math.exp(a * lna) / a, tb = Math.exp(b * lnb) / b, ws = ta + tb;
      x = p < ta / ws ? Math.pow(a * ws * p, 1 / a) : 1 - Math.pow(b * ws * (1 - p), 1 / b);
    }
    if (!(x > 0 && x < 1)) x = 0.5;
    var lo = 0, hi = 1;
    for (var i = 0; i < 200; i++) {
      var f = betaInc(x, a, b) - p;
      if (f === 0) return x;
      if (f < 0) lo = x; else hi = x;
      var pdf = Math.exp((a - 1) * Math.log(x) + (b - 1) * Math.log1p(-x) - lb);
      var step = f / pdf;
      var curv = (a - 1) / x - (b - 1) / (1 - x);
      var halley = step / (1 - 0.5 * Math.min(1, Math.max(-1, step * curv)));
      var next = x - halley;
      if (!(next > lo && next < hi) || !isFinite(next)) next = (lo + hi) / 2;
      if (Math.abs(next - x) <= 1e-15 * Math.max(x, 1e-300) || hi - lo <= 1e-16 * hi) return next;
      x = next;
    }
    return x;
  }

  // Samplers that need a source of uniform and normal numbers (an rng from makeRng).
  // Gamma(shape, 1): Marsaglia and Tsang (2000), with the u^(1/shape) boost for shape < 1.
  function gammaDraw(rng, shape) {
    if (shape < 1) return gammaDraw(rng, shape + 1) * Math.pow(rng.uniform(), 1 / shape);
    var d = shape - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
      var x, v;
      do { x = rng.normal(); v = 1 + c * x; } while (v <= 0);
      v = v * v * v;
      var u = rng.uniform(), x2 = x * x;
      if (u < 1 - 0.0331 * x2 * x2) return d * v;
      if (Math.log(u) < 0.5 * x2 + d * (1 - v + Math.log(v))) return d * v;
    }
  }

  function betaDraw(rng, a, b) {
    var x = gammaDraw(rng, a), y = gammaDraw(rng, b);
    return x / (x + y);
  }

  // Poisson for any rate: Knuth's product of uniforms below rate 10, Hoermann's PTRS (1993) from 10 up
  // (the method numpy uses for large rates).
  function poissonDraw(rng, lam) {
    if (lam < 10) return rng.poisson(lam);
    var slam = Math.sqrt(lam), loglam = Math.log(lam);
    var b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b;
    var invalpha = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2);
    for (;;) {
      var U = rng.uniform() - 0.5, V = rng.uniform(), us = 0.5 - Math.abs(U);
      var k = Math.floor((2 * a / us + b) * U + lam + 0.43);
      if (us >= 0.07 && V <= vr) return k;
      if (k < 0 || (us < 0.013 && V > us)) continue;
      if (Math.log(V) + Math.log(invalpha) - Math.log(a / (us * us) + b) <= -lam + k * loglam - lgamma(k + 1)) return k;
    }
  }

  // Poisson by inversion of its CDF at a given uniform u. The same u gives a count that moves smoothly with the
  // rate, so a page can change the rate and keep its draws. Fine for the rates used here (well below 700).
  function poissonInv(u, lam) {
    var k = 0, p = Math.exp(-lam), cdf = p;
    while (u > cdf && p > 0) { k += 1; p *= lam / k; cdf += p; }
    return k;
  }

  var api = {
    normCdf: normCdf, lognormalMean: lognormalMean, lognormalInterval: lognormalInterval,
    makeRng: makeRng, quantileSorted: quantileSorted, argmin: argmin,
    normInv: normInv, lgamma: lgamma, lbeta: lbeta, betaInc: betaInc, betaIncInv: betaIncInv,
    gammaDraw: gammaDraw, betaDraw: betaDraw, poissonDraw: poissonDraw, poissonInv: poissonInv
  };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.SDM = api;
})(typeof self !== "undefined" ? self : this);
