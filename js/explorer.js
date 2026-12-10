/*
  Explorer: Model 2 of Shu et al. (GRL 2026), in the paper's symbols.

    dz/dt = k (S - 1)                                         growth of the squared radius z = r^2
    dS = -gamma (S - Sbar) dt + sqrt(2 gamma) sigma_S dW      Ornstein-Uhlenbeck saturation ratio

  z        squared droplet radius (um^2); r = sqrt(z) is the radius (um)
  k        growth rate coefficient, 167.8 um^2 s^-1 (Text S2 of the paper)
  S        water vapor saturation ratio (dimensionless), one independent path per droplet
  Sbar     mean saturation ratio, 1 here, so droplets neither grow nor shrink on average
  sigma_S  standard deviation of S (dimensionless)
  gamma    correlation rate of S (s^-1); 1/gamma is its correlation time (s)
  W        standard Wiener process (s^1/2)
  t        time (s)

  Every droplet starts at r0 = 10 um (z0 = 100 um^2) with S = Sbar, as in the paper.
  With u = S - Sbar (dimensionless) and J the integral of u from 0 to t (s), the unconstrained squared
  radius is z0 + k J. Exact joint update of (u, J) over a step h, with a = exp(-gamma h):
    u1 = a u0 + xi                          Var xi  = sigma_S^2 (1 - a^2)
    J1 = J0 + (1 - a) u0 / gamma + eta      Var eta = (sigma_S / gamma)^2 F(gamma h)
                                            Cov(xi, eta) = (sigma_S^2 / gamma) (1 - a)^2
  where F(x) = 2x - 3 + 4 exp(-x) - exp(-2x). The only error is sampling error.
  A droplet whose z reaches 0 has evaporated: it leaves the spectrum and is counted. There is no floor.

  Closed forms for the unconstrained pair (Section 4 and Text S4 of the paper):
    z(t) is Gaussian with mean z0 and variance k^2 (sigma_S / gamma)^2 F(gamma t)
    T_{S->z}(t) = gamma (1 - exp(-gamma t))^2 / F(gamma t)    (nat s^-1)
                  3 / (2t) for t << 1/gamma and 1 / (2t) for t >> 1/gamma; it does not depend on sigma_S
    T_{z->S} = 0
  Ensemble estimates at fixed t, with covariances C taken across droplets (Section 4 of the paper):
    T_{S->z} = (C_{S,dz} / C_{SS}) (C_{zS} / C_{zz}) = k C_{zS} / C_{zz}, because dz/dt = k (S - 1)
    T_{z->S} = (C_{SS} C_{Sz} C_{z,dS} - C_{Sz}^2 C_{S,dS}) / (C_{SS}^2 C_{zz} - C_{SS} C_{Sz}^2)
  Both use the unconstrained z, the setting of the closed forms. dS/dt is the change of S over a step
  divided by the step length. With z = z0 + k J, the factor k cancels, so the code works with J.
*/
(function () {
  "use strict";

  var wf = document.getElementById("waterfall");
  var fl = document.getElementById("flow");
  if (!wf || !fl || !wf.getContext) { return; }
  var wctx = wf.getContext("2d");
  var fctx = fl.getContext("2d");

  // ---------------- constants ----------------
  var N = 12000;                       // droplets
  var K = 167.8;                       // growth rate coefficient k (um^2 s^-1)
  var R0 = 10.0;                       // starting radius (um)
  var Z0 = R0 * R0;                    // starting squared radius z0 (um^2)
  var T_END = 480.0;                   // length of one run (s)
  var SLICES = 24;                     // spectra kept for the waterfall
  var DT_SLICE = T_END / SLICES;       // time between kept spectra (s)
  var R_AX = 30.0;                     // radius axis (um)
  var BIN = 0.3;                       // bin width (um)
  var NB = Math.round(R_AX / BIN);
  var T_MIN = 0.1;                     // first time on the information flow plot (s)
  var K_SAMPLES = 34;                  // ensemble estimates on the information flow plot
  var KAPPA = 0.7;                     // early runs go faster in proportion to t (s^-1)
  var RATE_MAX = 24.0;                 // model seconds per real second, at most
  var H_MAX = 0.5;                     // longest model step (s)
  var HOLD = 3.5;                      // real seconds to show the final state before the next run
  var G_MIN = 0.1, G_MAX = 10.0;       // range of the correlation rate in the paper (s^-1)
  var TWO_PI = 2.0 * Math.PI;

  // ---------------- state ----------------
  var u = new Float64Array(N);         // S - Sbar (dimensionless)
  var J = new Float64Array(N);         // integral of u over time (s)
  var alive = new Uint8Array(N);
  var nAlive = N;
  var t = 0.0;
  var gamma = 0.1;                     // correlation rate (s^-1), the case of Figure 4 in the paper
  var sigma = 0.005;                   // sigma_S (dimensionless)
  var slices = [];
  var samples = [];
  var sampleTimes = [];
  var nextSample = 0;
  var nextSlice = 1;
  var holdLeft = 0.0;
  var paused = false;
  var onScreen = true;
  var pTop = 1.0;
  var live = new Float64Array(NB);
  var revSum = 0.0, revW = 0.0, rev = 0.0;   // reverse flow estimate, averaged over about the last half of the run (nat s^-1)
  var az = -0.72;                      // waterfall view: turn about the vertical (radians)
  var el = 0.62;                       // and elevation (radians)

  for (var k0 = 0; k0 < K_SAMPLES; k0++) {
    sampleTimes.push(T_MIN * Math.pow(T_END / T_MIN, k0 / (K_SAMPLES - 1)));
  }

  // ---------------- random numbers ----------------
  var spare = 0.0, hasSpare = false;
  function gauss() {
    if (hasSpare) { hasSpare = false; return spare; }
    var u1 = Math.random();
    while (u1 < 1e-12) { u1 = Math.random(); }
    var u2 = Math.random();
    var m = Math.sqrt(-2.0 * Math.log(u1));
    spare = m * Math.sin(TWO_PI * u2);
    hasSpare = true;
    return m * Math.cos(TWO_PI * u2);
  }

  // ---------------- closed forms ----------------
  // F(x) = 2x - 3 + 4 exp(-x) - exp(-2x) = (2/3) x^3 - (1/2) x^4 + (7/30) x^5 - (1/12) x^6 + ...
  function F(xv) {
    if (xv < 1e-3) { return xv * xv * xv * (2.0 / 3.0 - xv * (0.5 - xv * (7.0 / 30.0 - xv / 12.0))); }
    return 2.0 * xv + 4.0 * Math.expm1(-xv) - Math.expm1(-2.0 * xv);
  }
  // standard deviation of the unconstrained z (um^2)
  function sdZ(tt) {
    if (tt <= 0.0) { return 0.0; }
    return K * (sigma / gamma) * Math.sqrt(F(gamma * tt));
  }
  // information flow from S to z (nat s^-1)
  function theoryT(tt) {
    var e = Math.expm1(-gamma * tt);
    return gamma * e * e / F(gamma * tt);
  }
  // probability density of r (um^-1) without evaporation: z Gaussian with mean z0 and standard deviation sd
  function freeDensity(r, sd) {
    var q = (r * r - Z0) / sd;
    return 2.0 * r * Math.exp(-0.5 * q * q) / (sd * Math.sqrt(TWO_PI));
  }

  // ---------------- model ----------------
  function restart() {
    t = 0.0;
    nAlive = N;
    for (var i = 0; i < N; i++) {
      u[i] = 0.0;
      J[i] = 0.0;
      alive[i] = 1;
    }
    slices = [];
    samples = [];
    nextSample = 0;
    nextSlice = 1;
    holdLeft = 0.0;
    revSum = 0.0; revW = 0.0; rev = 0.0;
    // vertical scale: the tallest spectrum kept is the first one, at DT_SLICE, which the closed form predicts
    var sd = sdZ(DT_SLICE);
    var peak = 0.0;
    for (var b = 1; b <= 600; b++) {
      peak = Math.max(peak, freeDensity(b * R_AX / 600, sd));
    }
    pTop = Math.min(3.5, Math.max(0.12, peak * 1.05));
  }

  // Exact step of length h for every droplet, with the sums for the reverse flow estimate.
  function stepAll(h) {
    var xg = gamma * h;
    var oma = -Math.expm1(-xg);                   // 1 - a
    var om2 = -Math.expm1(-2.0 * xg);             // 1 - a^2
    var a = 1.0 - oma;
    var v1 = sigma * sigma * om2;                 // Var xi
    var sg = sigma / gamma;
    var v2 = sg * sg * F(xg);                     // Var eta (s^2)
    var c = sigma * sigma * oma * oma / gamma;    // Cov(xi, eta) (s)
    var sx = Math.sqrt(v1);
    var beta = c / v1;
    var se = Math.sqrt(Math.max(0.0, v2 - c * c / v1));
    var mean = oma / gamma;
    var jLimit = -Z0 / K;                         // z = z0 + k J reaches 0 here (s)
    var sJ = 0.0, sU = 0.0, sD = 0.0, sJJ = 0.0, sUU = 0.0, sJU = 0.0, sJD = 0.0, sUD = 0.0;
    for (var i = 0; i < N; i++) {
      var u0 = u[i];
      var j0 = J[i];
      var xi = sx * gauss();
      var du = xi - oma * u0;                     // change of S over the step
      var dJ = mean * u0 + beta * xi + se * gauss();
      u[i] = u0 + du;
      J[i] = j0 + dJ;
      sJ += j0; sU += u0; sD += du;
      sJJ += j0 * j0; sUU += u0 * u0; sJU += j0 * u0; sJD += j0 * du; sUD += u0 * du;
      if (alive[i] === 1 && J[i] <= jLimit) {
        alive[i] = 0;
        nAlive -= 1;
      }
    }
    // covariances across droplets at the start of the step, in terms of J; k cancels in the estimate
    var mJ = sJ / N, mU = sU / N, mD = sD / N;
    var cJJ = sJJ / N - mJ * mJ;
    var cUU = sUU / N - mU * mU;
    var cJU = sJU / N - mJ * mU;
    var cJD = sJD / N - mJ * mD;
    var cUD = sUD / N - mU * mD;
    // One step's estimate is unbiased but noisy, because dS carries fresh noise. Since the true value is zero
    // at every t, the readout shows a running average whose memory is a quarter of the elapsed time.
    var den = h * cUU * (cUU * cJJ - cJU * cJU);
    if (den > 0.0) {
      var keep = Math.exp(-h / (0.25 * (t + h)));
      revSum = keep * revSum + h * (cUU * cJU * cJD - cJU * cJU * cUD) / den;
      revW = keep * revW + h;
      rev = revSum / revW;
    }
    t += h;
  }

  function histogram(out) {
    for (var b = 0; b < NB; b++) { out[b] = 0.0; }
    for (var i = 0; i < N; i++) {
      if (alive[i] === 1) {
        var k = Math.floor(Math.sqrt(Z0 + K * J[i]) / BIN);
        if (k < NB) { out[k] += 1.0; }
      }
    }
    var norm = 1.0 / (N * BIN);                 // density of all droplets, so the area is the surviving fraction
    for (var j = 0; j < NB; j++) { out[j] *= norm; }
  }

  // Ensemble statistics of the unconstrained pair: T_{S->z} = Cov(J, u) / Var(J), its standard error, and the
  // correlation of z and S. T_{S->z} is the least-squares slope of u on J across independent droplets, so its
  // standard error is sqrt((Var u / Var J - T^2) / (N - 2)) (nat s^-1).
  function ensemble() {
    var sJ = 0.0, sU = 0.0, sJJ = 0.0, sUU = 0.0, sJU = 0.0;
    for (var i = 0; i < N; i++) {
      var jv = J[i], uv = u[i];
      sJ += jv; sU += uv; sJJ += jv * jv; sUU += uv * uv; sJU += jv * uv;
    }
    var mJ = sJ / N, mU = sU / N;
    var cJJ = sJJ / N - mJ * mJ, cUU = sUU / N - mU * mU, cJU = sJU / N - mJ * mU;
    if (cJJ <= 0.0 || cUU <= 0.0) { return { T: NaN, rho: NaN, se: NaN }; }
    var slope = cJU / cJJ;
    var se = Math.sqrt(Math.max(0.0, (cUU / cJJ - slope * slope) / (N - 2)));
    return { T: slope, rho: cJU / Math.sqrt(cJJ * cUU), se: se };
  }

  function recordSample() {
    var en = ensemble();
    samples.push({ t: t, T: en.T, se: en.se });
  }

  function recordSlice() {
    var d = new Float64Array(NB);
    histogram(d);
    slices.push({ t: t, d: d });
  }

  // Advance the model by dtModel seconds, stopping exactly at the sample and slice times.
  function advance(dtModel) {
    var remaining = dtModel;
    var guard = 0;
    while (remaining > 1e-12 && t < T_END - 1e-9 && guard < 20000) {
      guard += 1;
      var tCut = nextSlice * DT_SLICE;
      if (nextSample < K_SAMPLES) { tCut = Math.min(tCut, sampleTimes[nextSample]); }
      var h = Math.min(remaining, H_MAX, tCut - t);
      if (h > 1e-12) {
        stepAll(h);
        remaining -= h;
      }
      while (nextSample < K_SAMPLES && t >= sampleTimes[nextSample] - 1e-9) {
        recordSample();
        nextSample += 1;
      }
      if (t >= nextSlice * DT_SLICE - 1e-9) {
        recordSlice();
        nextSlice += 1;
      }
    }
  }

  function stats() {
    var m1 = 0.0, m2 = 0.0, n = 0;
    for (var i = 0; i < N; i++) {
      if (alive[i] === 1) {
        var zv = Z0 + K * J[i];
        m1 += Math.sqrt(zv); m2 += zv; n += 1;
      }
    }
    if (n === 0) { return { mean: 0.0, eps: 0.0, evap: 1.0 }; }
    var mean = m1 / n;
    var sd = Math.sqrt(Math.max(0.0, m2 / n - mean * mean));
    return { mean: mean, eps: sd / mean, evap: 1.0 - n / N };
  }

  // ---------------- drawing helpers ----------------
  var dpr = 1;
  function fit(cv) {
    var w = Math.max(1, Math.round(cv.clientWidth * dpr));
    var h = Math.max(1, Math.round(cv.clientHeight * dpr));
    if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
  }
  function niceStep(raw) {
    var p = Math.pow(10, Math.floor(Math.log10(raw)));
    var f = raw / p;
    if (f < 1.5) { return p; }
    if (f < 3.0) { return 2 * p; }
    if (f < 7.0) { return 5 * p; }
    return 10 * p;
  }
  // Latin Modern, as in LaTeX: roman text from LM Roman 10, math italic letters and Greek from LM Math
  var RM = "'LM Roman 10', 'LM Math', 'Latin Modern Roman', 'Times New Roman', serif";
  var MI = "'LM Math', 'LM Roman 10', 'Latin Modern Math', 'Times New Roman', serif";
  var INK = "#111827";
  var MUTED = "#4b5563";
  var AXIS = "#8f98a8";
  var ACCENT = "#1d4ed8";

  // Text made of runs [text, style]: "rm" roman, "mi" math italic, "sub"/"sup" small math italic,
  // "rsub"/"rsup" small roman. Returns the width. Uses the current fillStyle and textBaseline.
  function fontFor(style, size) {
    var small = style === "sub" || style === "sup" || style === "rsub" || style === "rsup";
    var fam = (style === "mi" || style === "sub" || style === "sup") ? MI : RM;
    return (small ? 0.72 * size : size).toFixed(1) + "px " + fam;
  }
  function shiftFor(style, size) {
    if (style === "sub" || style === "rsub") { return 0.24 * size; }
    if (style === "sup" || style === "rsup") { return -0.38 * size; }
    return 0.0;
  }
  function runsWidth(ctx, parts, size) {
    var total = 0.0;
    for (var i = 0; i < parts.length; i++) {
      ctx.font = fontFor(parts[i][1], size);
      total += ctx.measureText(parts[i][0]).width;
    }
    return total;
  }
  function runs(ctx, parts, x, y, size, align) {
    var total = runsWidth(ctx, parts, size);
    var x0 = x;
    if (align === "center") { x0 = x - total / 2; }
    if (align === "right") { x0 = x - total; }
    var keep = ctx.textAlign;
    ctx.textAlign = "left";
    for (var i = 0; i < parts.length; i++) {
      ctx.font = fontFor(parts[i][1], size);
      ctx.fillText(parts[i][0], x0, y + shiftFor(parts[i][1], size));
      x0 += ctx.measureText(parts[i][0]).width;
    }
    ctx.textAlign = keep;
    return total;
  }
  function pow10Parts(e) { return [["10", "rm"], [String(e).replace("-", "−"), "rsup"]]; }
  function plainLog(e) {
    if (e === 0) { return "1"; }
    if (e === 1) { return "10"; }
    if (e === 2) { return "100"; }
    if (e === 3) { return "1000"; }
    if (e === -1) { return "0.1"; }
    return "0.01";
  }

  // ---------------- waterfall (pseudo-3D, painter's order) ----------------
  function drawWaterfall() {
    fit(wf);
    var W = wf.width / dpr, Hc = wf.height / dpr;
    var ctx = wctx;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, Hc);

    var LX = 1.0, LY = 1.25, LZ = 0.72;
    var ca = Math.cos(az), sa = Math.sin(az), ce = Math.cos(el), se = Math.sin(el);
    function raw(uu, vv, ww) {
      var x3 = (uu - 0.5) * LX;
      var y3 = (0.5 - vv) * LY;              // vv = 1 (latest) is nearest
      var xr = x3 * ca - y3 * sa;
      var yr = x3 * sa + y3 * ca;
      return [xr, -(ww * LZ * ce + yr * se)];
    }
    var minX = 1e9, maxX = -1e9, minY = 1e9, maxY = -1e9;
    for (var cu = 0; cu <= 1; cu++) {
      for (var cv = 0; cv <= 1; cv++) {
        for (var cw = 0; cw <= 1; cw++) {
          var q = raw(cu, cv, cw);
          minX = Math.min(minX, q[0]); maxX = Math.max(maxX, q[0]);
          minY = Math.min(minY, q[1]); maxY = Math.max(maxY, q[1]);
        }
      }
    }
    var narrow = W < 480;
    var ml = narrow ? 52 : 76, mr = narrow ? 44 : 58, mt = 10, mb = narrow ? 48 : 58;
    var sc = Math.min((W - ml - mr) / (maxX - minX), (Hc - mt - mb) / (maxY - minY));
    var ox = ml + ((W - ml - mr) - sc * (maxX - minX)) / 2 - sc * minX;
    var oy = mt + ((Hc - mt - mb) - sc * (maxY - minY)) / 2 - sc * minY;
    function P(uu, vv, ww) {
      var p = raw(uu, vv, ww);
      return [ox + sc * p[0], oy + sc * p[1]];
    }
    function seg(pa, pb) { ctx.moveTo(pa[0], pa[1]); ctx.lineTo(pb[0], pb[1]); }

    // floor frame and grid
    ctx.lineWidth = 1;
    ctx.strokeStyle = "#e5e8ee";
    ctx.beginPath();
    for (var tg = 0; tg <= T_END + 1e-9; tg += 80) { seg(P(0, tg / T_END, 0), P(1, tg / T_END, 0)); }
    for (var rg = 0; rg <= R_AX + 1e-9; rg += 5) { seg(P(rg / R_AX, 0, 0), P(rg / R_AX, 1, 0)); }
    ctx.stroke();
    ctx.strokeStyle = AXIS;
    ctx.beginPath();
    seg(P(0, 0, 0), P(1, 0, 0)); seg(P(1, 0, 0), P(1, 1, 0)); seg(P(1, 1, 0), P(0, 1, 0)); seg(P(0, 1, 0), P(0, 0, 0));
    ctx.stroke();

    function curve(d, v, fill, stroke, lw) {
      ctx.beginPath();
      var p0 = P(0, v, 0);
      ctx.moveTo(p0[0], p0[1]);
      for (var b = 0; b < NB; b++) {
        var w = Math.min(1.06, d[b] / pTop);
        var pb = P((b + 0.5) / NB, v, w);
        ctx.lineTo(pb[0], pb[1]);
      }
      var p1 = P(1, v, 0);
      ctx.lineTo(p1[0], p1[1]);
      ctx.closePath();
      ctx.fillStyle = fill;
      ctx.fill();
      ctx.beginPath();
      for (var c2 = 0; c2 < NB; c2++) {
        var wc = Math.min(1.06, d[c2] / pTop);
        var pc = P((c2 + 0.5) / NB, v, wc);
        if (c2 === 0) { ctx.moveTo(pc[0], pc[1]); } else { ctx.lineTo(pc[0], pc[1]); }
      }
      ctx.strokeStyle = stroke;
      ctx.lineWidth = lw;
      ctx.stroke();
    }

    // kept spectra, back to front: light gray-blue early, medium blue late; the live one alone uses the accent
    for (var k = 0; k < slices.length; k++) {
      var f = slices[k].t / T_END;
      var cr = Math.round(178 - 88 * f), cg = Math.round(190 - 72 * f), cb = Math.round(222 - 10 * f);
      curve(slices[k].d, f, "rgba(255,255,255,0.88)", "rgb(" + cr + "," + cg + "," + cb + ")", 1.0);
    }

    // the live spectrum and the closed form without evaporation
    var vNow = Math.min(1.0, t / T_END);
    if (t > 0.0) {
      curve(live, vNow, "rgba(29,78,216,0.07)", ACCENT, 1.9);
      var sd = sdZ(t);
      if (sd > 0.05) {
        ctx.save();
        ctx.setLineDash([5, 4]);
        ctx.strokeStyle = INK;
        ctx.lineWidth = 1.3;
        ctx.beginPath();
        var started = false;
        for (var q2 = 1; q2 <= 300; q2++) {
          var rr = q2 * R_AX / 300;
          var wv = freeDensity(rr, sd) / pTop;
          if (wv > 1.06) { started = false; continue; }
          var pq = P(rr / R_AX, vNow, wv);
          if (!started) { ctx.moveTo(pq[0], pq[1]); started = true; } else { ctx.lineTo(pq[0], pq[1]); }
        }
        ctx.stroke();
        ctx.restore();
      }
    }

    // axes: radius along the front edge, time along the right edge, density at the front left corner.
    // Tick labels and titles sit along the outward normal of each edge; titles turn with their edge.
    var center = P(0.5, 0.5, 0);
    function edgeFrame(pa, pb) {
      var dx = pb[0] - pa[0], dy = pb[1] - pa[1];
      var len = Math.sqrt(dx * dx + dy * dy) || 1;
      dx /= len; dy /= len;
      var nx = -dy, ny = dx;
      var mx = 0.5 * (pa[0] + pb[0]) - center[0], my = 0.5 * (pa[1] + pb[1]) - center[1];
      if (nx * mx + ny * my < 0) { nx = -nx; ny = -ny; }
      var ang = Math.atan2(dy, dx);
      if (ang > Math.PI / 2) { ang -= Math.PI; }
      if (ang < -Math.PI / 2) { ang += Math.PI; }
      return { nx: nx, ny: ny, ang: ang };
    }
    function title(parts, p, fr, off) {
      ctx.save();
      ctx.translate(p[0] + fr.nx * off, p[1] + fr.ny * off);
      ctx.rotate(fr.ang);
      ctx.textBaseline = "middle";
      runs(ctx, parts, 0, 0, 14, "center");
      ctx.restore();
    }

    ctx.font = "12.5px " + RM;
    ctx.fillStyle = MUTED;
    ctx.strokeStyle = AXIS;
    ctx.lineWidth = 1;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.beginPath();
    var fr1 = edgeFrame(P(0, 1, 0), P(1, 1, 0));
    for (var rv = 0; rv <= R_AX + 1e-9; rv += 5) {
      var a1 = P(rv / R_AX, 1, 0);
      ctx.moveTo(a1[0], a1[1]); ctx.lineTo(a1[0] + fr1.nx * 4, a1[1] + fr1.ny * 4);
      ctx.fillText(String(rv), a1[0] + fr1.nx * 14, a1[1] + fr1.ny * 14);
    }
    var fr2 = edgeFrame(P(1, 1, 0), P(1, 0, 0));
    for (var tv = 0; tv < T_END - 1e-9; tv += 120) {
      var b1 = P(1, tv / T_END, 0);
      ctx.moveTo(b1[0], b1[1]); ctx.lineTo(b1[0] + fr2.nx * 4, b1[1] + fr2.ny * 4);
      ctx.fillText(String(tv), b1[0] + fr2.nx * 17, b1[1] + fr2.ny * 17);
    }
    var top = P(0, 1, 1);
    var bot = P(0, 1, 0);
    ctx.moveTo(bot[0], bot[1]); ctx.lineTo(top[0], top[1]);
    var stepD = niceStep(pTop / 3.0);
    var dec = Math.max(0, -Math.floor(Math.log10(stepD) + 1e-9));
    ctx.textAlign = "right";
    for (var dv = 0; dv <= pTop + 1e-9; dv += stepD) {
      var c1 = P(0, 1, dv / pTop);
      ctx.moveTo(c1[0], c1[1]); ctx.lineTo(c1[0] - 4, c1[1]);
      ctx.fillText(dv.toFixed(dec), c1[0] - 7, c1[1]);
    }
    ctx.stroke();

    ctx.fillStyle = INK;
    title([["Radius ", "rm"], ["r", "mi"], [" (µm)", "rm"]], P(0.5, 1, 0), fr1, 34);
    title([["Time ", "rm"], ["t", "mi"], [" (s)", "rm"]], P(1, 0.5, 0), fr2, 40);
    ctx.save();
    ctx.translate(bot[0] - 48, 0.5 * (top[1] + bot[1]));
    ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = "middle";
    runs(ctx, [["Density (µm", "rm"], ["−1", "rsup"], [")", "rm"]], 0, 0, 14, "center");
    ctx.restore();
  }

  // ---------------- information flow plot (log-log) ----------------
  function drawFlow() {
    fit(fl);
    var W = fl.width / dpr, Hc = fl.height / dpr;
    var ctx = fctx;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, Hc);
    // legend entries: [kind, text runs]; they wrap onto a second row when the canvas is narrow
    var legend = [
      ["dot", [["Ensemble Estimate", "rm"]]],
      ["line", [["Closed Form", "rm"]]],
      ["dash", [["Limits 3/(2", "rm"], ["t", "mi"], ["), 1/(2", "rm"], ["t", "mi"], [")", "rm"]]]
    ];
    var ml = 64, mr = 14, mb = 52;
    var place = [], px = ml, row = 0;
    for (var li = 0; li < legend.length; li++) {
      var wEntry = 23 + runsWidth(ctx, legend[li][1], 13);
      if (px > ml && px + wEntry > W - 4) { row += 1; px = ml; }
      place.push([px, 15 + 19 * row]);
      px += wEntry + 16;
    }
    var mt = 36 + 19 * row;
    var pw = W - ml - mr, ph = Hc - mt - mb;
    if (pw < 60 || ph < 60) { return; }

    var lx0 = Math.log10(T_MIN) - 0.06, lx1 = Math.log10(T_END) + 0.06;   // a little room, so the first and last dots stay whole
    var tA = Math.pow(10, lx0), tB = Math.pow(10, lx1);                 // ends of the time axis (s)
    var ly0 = -3.5, ly1 = 1.5;                     // 1/(2 T_END) and 3/(2 T_MIN) both fit
    function X(tt) { return ml + (Math.log10(tt) - lx0) / (lx1 - lx0) * pw; }
    function Y(v) { return mt + ph - (Math.log10(v) - ly0) / (ly1 - ly0) * ph; }

    ctx.save();
    ctx.beginPath();
    ctx.rect(ml, mt, pw, ph);
    ctx.clip();

    // correlation time 1/gamma
    var tc = 1.0 / gamma;
    if (tc > tA && tc < tB) {
      ctx.strokeStyle = "#c8cfda";
      ctx.setLineDash([2, 4]);
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(X(tc), mt); ctx.lineTo(X(tc), mt + ph);
      ctx.stroke();
    }
    // limits 3/(2t) while S remembers its start and 1/(2t) once it has forgotten
    ctx.strokeStyle = "#98a1b0";
    ctx.lineWidth = 1.2;
    ctx.setLineDash([6, 5]);
    ctx.beginPath();
    ctx.moveTo(X(tA), Y(1.5 / tA)); ctx.lineTo(X(tB), Y(1.5 / tB));
    ctx.moveTo(X(tA), Y(0.5 / tA)); ctx.lineTo(X(tB), Y(0.5 / tB));
    ctx.stroke();
    ctx.setLineDash([]);
    // closed form
    ctx.strokeStyle = INK;
    ctx.lineWidth = 1.7;
    ctx.beginPath();
    for (var q = 0; q <= 240; q++) {
      var tt = tA * Math.pow(tB / tA, q / 240);
      var yy = Y(theoryT(tt));
      if (q === 0) { ctx.moveTo(X(tt), yy); } else { ctx.lineTo(X(tt), yy); }
    }
    ctx.stroke();
    // one standard error around each ensemble estimate; a bar whose lower end is at or below zero runs to the bottom
    ctx.strokeStyle = "rgba(29,78,216,0.5)";
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    for (var kb = 0; kb < samples.length; kb++) {
      var sb = samples[kb];
      if (!isFinite(sb.T) || !isFinite(sb.se) || sb.T + sb.se <= 0.0) { continue; }
      var xb = X(sb.t);
      var yHi = Y(sb.T + sb.se);
      var lowOk = sb.T - sb.se > 0.0;
      var yLo = lowOk ? Y(sb.T - sb.se) : mt + ph;
      ctx.moveTo(xb, yHi); ctx.lineTo(xb, yLo);
      ctx.moveTo(xb - 2.5, yHi); ctx.lineTo(xb + 2.5, yHi);
      if (lowOk) { ctx.moveTo(xb - 2.5, yLo); ctx.lineTo(xb + 2.5, yLo); }
    }
    ctx.stroke();
    // ensemble estimates: filled dots, or an open dot at the bottom edge when the estimate is at or below zero
    for (var k = 0; k < samples.length; k++) {
      var sk = samples[k];
      if (!isFinite(sk.T)) { continue; }
      ctx.beginPath();
      if (sk.T > 0.0) {
        ctx.arc(X(sk.t), Y(sk.T), 3.4, 0, TWO_PI);
        ctx.fillStyle = ACCENT;
        ctx.fill();
        ctx.lineWidth = 1.2;
        ctx.strokeStyle = "#ffffff";
      } else {
        ctx.arc(X(sk.t), mt + ph - 5, 3.2, 0, TWO_PI);
        ctx.fillStyle = "#ffffff";
        ctx.fill();
        ctx.lineWidth = 1.4;
        ctx.strokeStyle = ACCENT;
      }
      ctx.stroke();
    }
    ctx.restore();

    // label of the correlation time, placed where the curves are not
    if (tc > tA && tc < tB) {
      ctx.fillStyle = MUTED;
      ctx.textBaseline = "top";
      runs(ctx, [["t", "mi"], [" = 1/", "rm"], ["γ", "mi"]], X(tc) + 5, mt + ph - 22, 13, "left");
    }

    // frame with inward ticks on all four sides
    ctx.strokeStyle = AXIS;
    ctx.lineWidth = 1;
    ctx.strokeRect(ml + 0.5, mt + 0.5, pw, ph);
    ctx.beginPath();
    ctx.fillStyle = MUTED;
    ctx.font = "12.5px " + RM;
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    for (var ex = Math.ceil(lx0); ex <= Math.floor(lx1); ex++) {
      var xt = Math.round(X(Math.pow(10, ex))) + 0.5;
      ctx.moveTo(xt, mt + ph); ctx.lineTo(xt, mt + ph - 6);
      ctx.moveTo(xt, mt); ctx.lineTo(xt, mt + 6);
      ctx.fillText(plainLog(ex), xt, mt + ph + 7);
      for (var mn = 2; mn <= 9; mn++) {
        var tm = Math.pow(10, ex) * mn;
        if (tm > tB) { break; }
        var xm = Math.round(X(tm)) + 0.5;
        ctx.moveTo(xm, mt + ph); ctx.lineTo(xm, mt + ph - 3);
        ctx.moveTo(xm, mt); ctx.lineTo(xm, mt + 3);
      }
    }
    for (var ey = Math.ceil(ly0); ey <= Math.floor(ly1); ey++) {
      var yt = Math.round(Y(Math.pow(10, ey))) + 0.5;
      ctx.moveTo(ml, yt); ctx.lineTo(ml + 6, yt);
      ctx.moveTo(ml + pw, yt); ctx.lineTo(ml + pw - 6, yt);
    }
    ctx.stroke();
    ctx.textBaseline = "middle";
    for (var ey2 = Math.ceil(ly0); ey2 <= Math.floor(ly1); ey2++) {
      runs(ctx, pow10Parts(ey2), ml - 7, Math.round(Y(Math.pow(10, ey2))) + 1, 12.5, "right");
    }

    ctx.fillStyle = INK;
    ctx.textBaseline = "alphabetic";
    runs(ctx, [["Time ", "rm"], ["t", "mi"], [" (s)", "rm"]], ml + pw / 2, Hc - 9, 14, "center");
    ctx.save();
    ctx.translate(15, mt + ph / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = "middle";
    runs(ctx, [["Information Flow ", "rm"], ["T", "mi"], ["S→z", "sub"], [" (nat s", "rm"], ["−1", "rsup"], [")", "rm"]],
      0, 0, 14, "center");
    ctx.restore();

    // legend above the axes, clear of the data
    ctx.textBaseline = "middle";
    for (var lj = 0; lj < legend.length; lj++) {
      var lx = place[lj][0], ly = place[lj][1];
      var kind = legend[lj][0];
      if (kind === "dot") {
        ctx.beginPath();
        ctx.arc(lx + 9, ly, 3.4, 0, TWO_PI);
        ctx.fillStyle = ACCENT;
        ctx.fill();
      } else {
        ctx.strokeStyle = kind === "line" ? INK : "#98a1b0";
        ctx.lineWidth = kind === "line" ? 1.7 : 1.2;
        ctx.setLineDash(kind === "line" ? [] : [6, 5]);
        ctx.beginPath(); ctx.moveTo(lx, ly); ctx.lineTo(lx + 18, ly); ctx.stroke();
        ctx.setLineDash([]);
      }
      ctx.fillStyle = MUTED;
      runs(ctx, legend[lj][1], lx + 23, ly, 13, "left");
    }
  }

  // ---------------- controls ----------------
  var gamIn = document.getElementById("gamma");
  var sigIn = document.getElementById("sigma");
  var gamOut = document.getElementById("gamma-out");
  var sigOut = document.getElementById("sig-out");
  var playBtn = document.getElementById("play");
  var restartBtn = document.getElementById("restart");
  var lowBtn = document.getElementById("g-low");
  var highBtn = document.getElementById("g-high");
  var readout = document.getElementById("readout");

  function gammaFromSlider(v) { return G_MIN * Math.pow(G_MAX / G_MIN, v / 1000.0); }     // 0.1 to 10 s^-1, log scale
  function sliderFromGamma(g) { return 1000.0 * Math.log(g / G_MIN) / Math.log(G_MAX / G_MIN); }
  function fmtGamma(g) { return g < 1.0 ? g.toFixed(2) : (g < 9.95 ? g.toFixed(1) : g.toFixed(0)); }

  function paintFill(inp) {
    var f = (Number(inp.value) - Number(inp.min)) / (Number(inp.max) - Number(inp.min));
    inp.style.setProperty("--fill", (100 * f).toFixed(1) + "%");
  }
  function readControls() {
    gamma = gammaFromSlider(Number(gamIn.value));
    sigma = Number(sigIn.value) / 10000.0;
    gamOut.innerHTML = fmtGamma(gamma) + "\u00a0s<sup>−1</sup>";
    sigOut.textContent = sigma.toFixed(4);
    paintFill(gamIn);
    paintFill(sigIn);
    lowBtn.classList.toggle("on", Math.abs(gamma - 0.1) < 0.004);
    highBtn.classList.toggle("on", Math.abs(gamma - 10.0) < 0.3);
  }
  function setGamma(g) {
    gamIn.value = String(Math.round(sliderFromGamma(g)));
    readControls();
    restart();
    redraw();
  }

  gamIn.value = String(Math.round(sliderFromGamma(gamma)));
  sigIn.value = String(Math.round(sigma * 10000));
  readControls();
  gamIn.addEventListener("input", function () { readControls(); restart(); redraw(); });
  sigIn.addEventListener("input", function () { readControls(); restart(); redraw(); });
  lowBtn.addEventListener("click", function () { setGamma(0.1); });
  highBtn.addEventListener("click", function () { setGamma(10.0); });
  restartBtn.addEventListener("click", function () { restart(); redraw(); });
  playBtn.addEventListener("click", function () {
    paused = !paused;
    playBtn.textContent = paused ? "Play" : "Pause";
    playBtn.setAttribute("aria-pressed", paused ? "true" : "false");
  });

  // turn the waterfall by dragging
  var dragging = false, lastX = 0, lastY = 0;
  wf.addEventListener("pointerdown", function (ev) {
    dragging = true; lastX = ev.clientX; lastY = ev.clientY;
    wf.setPointerCapture(ev.pointerId);
  });
  wf.addEventListener("pointermove", function (ev) {
    if (!dragging) { return; }
    az = Math.max(-1.15, Math.min(-0.12, az - (ev.clientX - lastX) * 0.006));
    el = Math.max(0.22, Math.min(0.95, el + (ev.clientY - lastY) * 0.004));
    lastX = ev.clientX; lastY = ev.clientY;
    drawWaterfall();
  });
  function endDrag() { dragging = false; }
  wf.addEventListener("pointerup", endDrag);
  wf.addEventListener("pointercancel", endDrag);

  function fmtFlow(v) {
    if (!isFinite(v)) { return "n/a"; }
    var a = Math.abs(v);
    var s = a >= 1.0 ? a.toFixed(2) : (a >= 0.01 ? a.toFixed(3) : a.toPrecision(2));
    return (v < 0.0 ? "−" : "") + s;
  }
  var readTimer = 0.0;
  function updateReadout() {
    var st = stats();
    var en = ensemble();
    readout.innerHTML =
      "<div class=\"rgroup\">" +
      "<span><var>t</var> <b>" + t.toFixed(t < 10 ? 1 : 0) + "\u00a0s</b></span>" +
      "<span>mean radius <b>" + st.mean.toFixed(2) + "\u00a0µm</b></span>" +
      "<span>relative dispersion ε <b>" + st.eps.toFixed(3) + "</b></span>" +
      "<span>evaporated <b>" + (100 * st.evap).toFixed(1) + "\u00a0%</b></span>" +
      "</div><div class=\"rgroup\">" +
      "<span><var>T</var><sub><var>S</var>→<var>z</var></sub> <b>" + (t > 0 ? fmtFlow(en.T) : "n/a") + "\u00a0nat/s</b></span>" +
      "<span><var>T</var><sub><var>z</var>→<var>S</var></sub> <b>" + (t > 0 ? fmtFlow(rev) : "n/a") + "\u00a0nat/s</b></span>" +
      "<span>correlation ρ <b>" + (t > 0 && isFinite(en.rho) ? en.rho.toFixed(Math.abs(en.rho) < 0.1 ? 3 : 2) : "n/a") + "</b></span>" +
      "</div>";
  }

  // read-only hook for checking the simulation against the closed forms from the console
  window.__explorer = {
    samples: function () { return samples.slice(); },
    theoryT: function (tt) { return theoryT(tt); },
    theorySdZ: function (tt) { return sdZ(tt); },
    state: function () {
      var st = stats(); var en = ensemble();
      st.t = t; st.gamma = gamma; st.sigma = sigma; st.N = N; st.T = en.T; st.rho = en.rho; st.rev = rev;
      return st;
    }
  };

  function redraw() {
    histogram(live);
    drawWaterfall();
    drawFlow();
    updateReadout();
  }

  window.addEventListener("resize", function () {
    dpr = Math.min(window.devicePixelRatio || 1, 2);
    drawWaterfall();
    drawFlow();
  });

  if ("IntersectionObserver" in window) {
    new IntersectionObserver(function (entries) {
      onScreen = entries[0].isIntersecting;
    }, { threshold: 0.02 }).observe(wf.closest(".plots") || wf);
  }

  // ---------------- start ----------------
  dpr = Math.min(window.devicePixelRatio || 1, 2);
  restart();
  var reduced = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  if (reduced) {
    advance(T_END);
    paused = true;
    playBtn.textContent = "Play";
  }
  redraw();
  // draw again once the Latin Modern fonts have arrived, so the axis text uses them
  if (document.fonts && document.fonts.load) {
    Promise.all([document.fonts.load("14px 'LM Roman 10'"), document.fonts.load("14px 'LM Math'")])
      .then(function () { redraw(); }, function () { return null; });
  }

  var last = performance.now();
  function frame(now) {
    var dt = Math.min(0.05, Math.max(0.0, (now - last) / 1000.0));
    last = now;
    if (onScreen && !document.hidden && !paused && dt > 0.0) {
      if (t < T_END - 1e-9) {
        var rate = Math.min(RATE_MAX, Math.max(1.0, KAPPA * t));
        advance(dt * rate);
        if (t >= T_END - 1e-9) { holdLeft = HOLD; }
      } else {
        holdLeft -= dt;
        if (holdLeft <= 0.0) { restart(); }
      }
      histogram(live);
      drawWaterfall();
      drawFlow();
      readTimer -= dt;
      if (readTimer <= 0.0) { updateReadout(); readTimer = 0.2; }
    }
    requestAnimationFrame(frame);
  }
  requestAnimationFrame(frame);
})();
