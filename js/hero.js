/*
  Hero figure: cloud droplets condensing in a turbulent flow. An illustration of the physics, not a paper result.

  Flow, in the periodic box [0, 2 pi)^3 with z pointing up:
    the steady ABC flow (A = 1, B = sqrt(2/3), C = sqrt(1/3)) plus M random Fourier modes with a
    Kolmogorov spectrum (mode amplitude ~ k^(-5/6), so energy ~ k^(-5/3)), each turning at its own frequency.
    Every mode is perpendicular to its wavevector, so the flow is divergence-free.
  Supersaturation s (percent) of each droplet relaxes toward a value set by the vertical velocity w it feels:
    ds/dt = (K_S w - s) / TAU_P
  Growth of the radius r (um): r dr/dt = G s / 100, written for x = r^2 as dx/dt = 2 G s / 100.
  A droplet that evaporates completely (x <= 0) is replaced by a new droplet activated in an updraft.
  A droplet that grows past R_MAX falls out and is replaced in the same way.

  Rendering (WebGL2, no libraries): lit sphere impostors, soft contact shadows on the floor, and tapered
  trails colored by the supersaturation each droplet felt along its recent path.
*/
(function () {
  "use strict";

  var canvas = document.getElementById("hero-gl");
  if (!canvas) { return; }
  var figure = canvas.parentNode;
  var gl = canvas.getContext("webgl2", { antialias: true, alpha: false, powerPreference: "high-performance" });
  if (!gl) {
    figure.classList.add("no-webgl");
    return;
  }

  // ---------------- constants ----------------
  var N = 900;                          // droplets
  var H = 44;                           // trail samples per droplet (ring buffer)
  var TICK = 0.06;                      // real seconds between trail samples
  var TWO_PI = 2.0 * Math.PI;
  var ABC_A = 1.0;
  var ABC_B = Math.sqrt(2.0 / 3.0);
  var ABC_C = Math.sqrt(1.0 / 3.0);
  var M = 16;                           // random Fourier modes
  var KS_AMP = 0.55;                    // amplitude of a mode with |k| = 1
  var KS_OMEGA = 0.8;                   // frequency of a mode with |k| = 1 (per unit flow time)
  var FLOW_SPEED = 0.42;                // flow time per real second
  var K_S = 0.45;                       // supersaturation (percent) per unit vertical velocity
  var TAU_P = 0.8;                      // relaxation time of s (real seconds)
  var G = 260.0;                        // growth parameter for the display (um^2 per real second at s = 100 percent)
  var X_ACT = 9.0;                      // x = r^2 of a newly activated droplet (r = 3 um)
  var R_MAX = 22.0;                     // droplets larger than this fall out (um)
  var X_MAX = R_MAX * R_MAX;
  var SIZE_K = 0.0026;                  // sphere radius in scene units per um of droplet radius
  var FLOOR_Y = -1.16;                  // floor plane under the box (scene units)
  var JUMP = 0.5;                       // trail segments longer than this crossed the periodic boundary

  // ---------------- seeded random numbers, so the flow looks the same on every visit ----------------
  var seed = 20261210;
  function rand() {
    seed = (seed + 0x6D2B79F5) | 0;
    var r = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    r = (r + Math.imul(r ^ (r >>> 7), 61 | r)) ^ r;
    return ((r ^ (r >>> 14)) >>> 0) / 4294967296;
  }
  function gauss() {
    var u1 = rand();
    while (u1 < 1e-12) { u1 = rand(); }
    return Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(TWO_PI * rand());
  }

  // ---------------- random Fourier modes ----------------
  var kx = new Float64Array(M), ky = new Float64Array(M), kz = new Float64Array(M), om = new Float64Array(M);
  var ax = new Float64Array(M), ay = new Float64Array(M), az = new Float64Array(M);
  var bx = new Float64Array(M), by = new Float64Array(M), bz = new Float64Array(M);

  // A random unit vector perpendicular to (x, y, z), scaled by amp.
  function perpendicular(x, y, z, amp) {
    var gx = gauss(), gy = gauss(), gz = gauss();
    var k2 = x * x + y * y + z * z;
    var dot = (gx * x + gy * y + gz * z) / k2;
    gx -= dot * x; gy -= dot * y; gz -= dot * z;
    var len = Math.sqrt(gx * gx + gy * gy + gz * gz);
    return [amp * gx / len, amp * gy / len, amp * gz / len];
  }

  var made = 0;
  while (made < M) {
    var cx = Math.floor(rand() * 9) - 4;
    var cy = Math.floor(rand() * 9) - 4;
    var cz = Math.floor(rand() * 9) - 4;
    var kk = Math.sqrt(cx * cx + cy * cy + cz * cz);
    if (kk < 2.0 || kk > 5.0) { continue; }
    var amp = KS_AMP * Math.pow(kk, -5.0 / 6.0);
    var a = perpendicular(cx, cy, cz, amp);
    var b = perpendicular(cx, cy, cz, amp);
    kx[made] = cx; ky[made] = cy; kz[made] = cz;
    om[made] = KS_OMEGA * Math.pow(kk, 2.0 / 3.0) * (rand() < 0.5 ? -1.0 : 1.0);
    ax[made] = a[0]; ay[made] = a[1]; az[made] = a[2];
    bx[made] = b[0]; by[made] = b[1]; bz[made] = b[2];
    made += 1;
  }

  // Velocity at (X, Y, Z) and flow time tf, written into vel[0..2].
  var vel = new Float64Array(3);
  function velocity(X, Y, Z, tf) {
    var u = ABC_A * Math.sin(Z) + ABC_C * Math.cos(Y);
    var v = ABC_B * Math.sin(X) + ABC_A * Math.cos(Z);
    var w = ABC_C * Math.sin(Y) + ABC_B * Math.cos(X);
    for (var m = 0; m < M; m++) {
      var ph = kx[m] * X + ky[m] * Y + kz[m] * Z + om[m] * tf;
      var c = Math.cos(ph);
      var s = Math.sin(ph);
      u += ax[m] * c + bx[m] * s;
      v += ay[m] * c + by[m] * s;
      w += az[m] * c + bz[m] * s;
    }
    vel[0] = u; vel[1] = v; vel[2] = w;
  }

  // ---------------- droplet state ----------------
  var P = new Float64Array(3 * N);      // positions in the box (flow coordinates)
  var X2 = new Float64Array(N);         // x = r^2 (um^2)
  var SAT = new Float64Array(N);        // supersaturation (percent)
  var FADE = new Float32Array(N);       // 0 to 1, fades a new droplet in
  var tFlow = 0.0;

  function wrap(q) { return q - TWO_PI * Math.floor(q / TWO_PI); }

  // A new droplet: a random place in an updraft (w > 0.3), small radius.
  function activate(i, xStart) {
    var X = 0.0, Y = 0.0, Z = 0.0;
    for (var tries = 0; tries < 12; tries++) {
      X = rand() * TWO_PI; Y = rand() * TWO_PI; Z = rand() * TWO_PI;
      velocity(X, Y, Z, tFlow);
      if (vel[2] > 0.3) { break; }
    }
    P[3 * i] = X; P[3 * i + 1] = Y; P[3 * i + 2] = Z;
    X2[i] = xStart;
    SAT[i] = K_S * vel[2];
    FADE[i] = 0.0;
  }

  for (var i0 = 0; i0 < N; i0++) {
    P[3 * i0] = rand() * TWO_PI;
    P[3 * i0 + 1] = rand() * TWO_PI;
    P[3 * i0 + 2] = rand() * TWO_PI;
    X2[i0] = Math.min(380.0, Math.max(16.0, 100.0 + 45.0 * gauss()));
    velocity(P[3 * i0], P[3 * i0 + 1], P[3 * i0 + 2], 0.0);
    SAT[i0] = K_S * vel[2];
    FADE[i0] = 1.0;
  }

  var replaced = [];                    // droplets replaced in the last step (their trails restart)

  // One step of dt real seconds: midpoint advection, then relaxation of s and growth.
  function step(dt) {
    var h = dt * FLOW_SPEED;
    var relax = 1.0 - Math.exp(-dt / TAU_P);
    replaced.length = 0;
    for (var i = 0; i < N; i++) {
      var j = 3 * i;
      var X = P[j], Y = P[j + 1], Z = P[j + 2];
      velocity(X, Y, Z, tFlow);
      var Xm = X + 0.5 * h * vel[0];
      var Ym = Y + 0.5 * h * vel[1];
      var Zm = Z + 0.5 * h * vel[2];
      velocity(Xm, Ym, Zm, tFlow + 0.5 * h);
      P[j] = wrap(X + h * vel[0]);
      P[j + 1] = wrap(Y + h * vel[1]);
      P[j + 2] = wrap(Z + h * vel[2]);
      var target = K_S * vel[2];
      var s0 = SAT[i];
      var s1 = s0 + (target - s0) * relax;
      SAT[i] = s1;
      X2[i] += 2.0 * G * 0.01 * 0.5 * (s0 + s1) * dt;
      if (FADE[i] < 1.0) { FADE[i] = Math.min(1.0, FADE[i] + dt / 0.6); }
      if (X2[i] <= 0.0 || X2[i] > X_MAX) {
        activate(i, X_ACT);
        replaced.push(i);
      }
    }
    tFlow += h;
  }

  // ---------------- shaders ----------------
  var RAMP = [
    "vec3 ramp(float c) {",
    "  vec3 neg = vec3(0.86, 0.40, 0.13);",
    "  vec3 mid = vec3(0.68, 0.72, 0.78);",
    "  vec3 pos = vec3(0.13, 0.36, 0.86);",
    "  return c < 0.0 ? mix(mid, neg, min(-c, 1.0)) : mix(mid, pos, min(c, 1.0));",
    "}"
  ].join("\n");

  var DROP_VS = [
    "#version 300 es",
    "layout(location = 0) in vec2 a_corner;",
    "layout(location = 1) in vec4 a_posr;",
    "layout(location = 2) in vec2 a_sf;",
    "uniform mat4 u_view;",
    "uniform mat4 u_proj;",
    "out vec2 v_q;",
    "out vec3 v_cv;",
    "out float v_r;",
    "out float v_s;",
    "out float v_fade;",
    "void main() {",
    "  vec4 cv = u_view * vec4(a_posr.xyz, 1.0);",
    "  float r = a_posr.w;",
    "  v_q = a_corner;",
    "  v_cv = cv.xyz;",
    "  v_r = r;",
    "  v_s = a_sf.x;",
    "  v_fade = a_sf.y;",
    "  gl_Position = u_proj * vec4(cv.xyz + vec3(a_corner * r * 1.04, 0.0), 1.0);",
    "}"
  ].join("\n");

  var DROP_FS = [
    "#version 300 es",
    "precision highp float;",
    "in vec2 v_q;",
    "in vec3 v_cv;",
    "in float v_r;",
    "in float v_s;",
    "in float v_fade;",
    "uniform mat4 u_proj;",
    "uniform vec2 u_fog;",
    "out vec4 o;",
    RAMP,
    "void main() {",
    "  float d2 = dot(v_q, v_q);",
    "  if (d2 > 1.0) { discard; }",
    "  vec3 n = vec3(v_q, sqrt(1.0 - d2));",
    "  vec3 pv = v_cv + n * v_r;",
    "  vec4 clip = u_proj * vec4(pv, 1.0);",
    "  gl_FragDepth = clip.z / clip.w * 0.5 + 0.5;",
    "  vec3 L = normalize(vec3(-0.45, 0.8, 0.55));",
    "  vec3 Hh = normalize(L + vec3(0.0, 0.0, 1.0));",
    "  float diff = max(dot(n, L), 0.0);",
    "  float spec = pow(max(dot(n, Hh), 0.0), 42.0);",
    "  float hemi = 0.5 + 0.5 * n.y;",
    "  vec3 base = ramp(v_s);",
    "  vec3 col = base * (0.40 + 0.28 * hemi + 0.50 * diff) + vec3(0.6) * spec;",
    "  float rim = pow(1.0 - n.z, 3.0);",
    "  col = mix(col, base * 0.5, rim * 0.65);",
    "  float fog = smoothstep(u_fog.x, u_fog.y, -v_cv.z) * 0.62;",
    "  col = mix(col, vec3(1.0), fog);",
    "  float edge = 1.0 - smoothstep(1.0 - 2.5 * fwidth(d2), 1.0, d2);",
    "  o = vec4(col, edge * v_fade);",
    "}"
  ].join("\n");

  var SHADOW_VS = [
    "#version 300 es",
    "layout(location = 0) in vec2 a_corner;",
    "layout(location = 1) in vec4 a_posr;",
    "layout(location = 2) in vec2 a_sf;",
    "uniform mat4 u_vp;",
    "uniform float u_floor;",
    "out vec2 v_q;",
    "out float v_a;",
    "void main() {",
    "  float h = clamp((a_posr.y - u_floor) / 2.3, 0.0, 1.0);",
    "  float rs = a_posr.w * (1.5 + 2.4 * h) + 0.008;",
    "  vec3 p = vec3(a_posr.x + a_corner.x * rs, u_floor, a_posr.z + a_corner.y * rs);",
    "  v_q = a_corner;",
    "  v_a = (1.0 - 0.8 * h) * a_sf.y;",
    "  gl_Position = u_vp * vec4(p, 1.0);",
    "}"
  ].join("\n");

  var SHADOW_FS = [
    "#version 300 es",
    "precision mediump float;",
    "in vec2 v_q;",
    "in float v_a;",
    "uniform float u_alpha;",
    "out vec4 o;",
    "void main() {",
    "  float d2 = dot(v_q, v_q);",
    "  if (d2 > 1.0) { discard; }",
    "  o = vec4(0.07, 0.10, 0.17, u_alpha * v_a * exp(-3.2 * d2));",
    "}"
  ].join("\n");

  var TRAIL_VS = [
    "#version 300 es",
    "layout(location = 0) in vec2 a_corner;",
    "uniform highp sampler2D u_hist;",
    "uniform int u_head;",
    "uniform int u_H;",
    "uniform float u_frac;",
    "uniform mat4 u_vp;",
    "uniform mat4 u_view;",
    "uniform vec2 u_size;",
    "uniform float u_width;",
    "uniform float u_jump;",
    "out float v_age;",
    "out float v_side;",
    "out float v_depth;",
    "out float v_s;",
    "void main() {",
    "  int segs = u_H - 1;",
    "  int i = gl_InstanceID / segs;",
    "  int j = gl_InstanceID - i * segs;",
    "  int s0 = (u_head - j + 2 * u_H) % u_H;",
    "  int s1 = (u_head - j - 1 + 2 * u_H) % u_H;",
    "  vec4 p0 = texelFetch(u_hist, ivec2(s0, i), 0);",
    "  vec4 p1 = texelFetch(u_hist, ivec2(s1, i), 0);",
    "  if (distance(p0.xyz, p1.xyz) > u_jump) {",
    "    gl_Position = vec4(2.0, 2.0, 2.0, 1.0);",
    "    v_age = 1.0; v_side = 0.0; v_depth = 0.0; v_s = 0.0;",
    "    return;",
    "  }",
    "  float a0 = j == 0 ? 0.0 : (float(j) - 1.0 + u_frac) / float(segs);",
    "  float a1 = (float(j) + u_frac) / float(segs);",
    "  vec4 c0 = u_vp * vec4(p0.xyz, 1.0);",
    "  vec4 c1 = u_vp * vec4(p1.xyz, 1.0);",
    "  vec2 n0 = c0.xy / c0.w * 0.5 * u_size;",
    "  vec2 n1 = c1.xy / c1.w * 0.5 * u_size;",
    "  vec2 d = n1 - n0;",
    "  float len = length(d);",
    "  d = len > 1e-4 ? d / len : vec2(1.0, 0.0);",
    "  vec2 nrm = vec2(-d.y, d.x);",
    "  float t = a_corner.x;",
    "  vec4 c = mix(c0, c1, t);",
    "  float age = mix(a0, a1, t);",
    "  float w = max(0.55, u_width * (1.0 - 0.8 * age));",
    "  c.xy += nrm * a_corner.y * (w + 0.75) / (0.5 * u_size) * c.w;",
    "  gl_Position = c;",
    "  v_age = age;",
    "  v_side = a_corner.y * (w + 0.75) / max(w, 0.5);",
    "  v_depth = -(u_view * vec4(mix(p0.xyz, p1.xyz, t), 1.0)).z;",
    "  v_s = mix(p0.w, p1.w, t);",
    "}"
  ].join("\n");

  var TRAIL_FS = [
    "#version 300 es",
    "precision highp float;",
    "in float v_age;",
    "in float v_side;",
    "in float v_depth;",
    "in float v_s;",
    "uniform vec2 u_fog;",
    "uniform float u_alpha;",
    "out vec4 o;",
    RAMP,
    "void main() {",
    "  float aa = 1.0 - smoothstep(0.55, 1.0, abs(v_side));",
    "  float fade = pow(max(1.0 - v_age, 0.0), 1.5);",
    "  float fog = smoothstep(u_fog.x, u_fog.y, v_depth);",
    "  vec3 col = mix(ramp(v_s), vec3(0.20, 0.25, 0.33), 0.25);",
    "  o = vec4(col, u_alpha * fade * aa * (1.0 - 0.7 * fog));",
    "}"
  ].join("\n");

  var LINE_VS = [
    "#version 300 es",
    "layout(location = 0) in vec4 a_pa;",
    "uniform mat4 u_vp;",
    "uniform mat4 u_view;",
    "out float v_a;",
    "out float v_depth;",
    "void main() {",
    "  gl_Position = u_vp * vec4(a_pa.xyz, 1.0);",
    "  v_a = a_pa.w;",
    "  v_depth = -(u_view * vec4(a_pa.xyz, 1.0)).z;",
    "}"
  ].join("\n");

  var LINE_FS = [
    "#version 300 es",
    "precision mediump float;",
    "in float v_a;",
    "in float v_depth;",
    "uniform vec2 u_fog;",
    "out vec4 o;",
    "void main() {",
    "  float fog = smoothstep(u_fog.x, u_fog.y, v_depth);",
    "  o = vec4(0.28, 0.33, 0.42, v_a * (1.0 - 0.55 * fog));",
    "}"
  ].join("\n");

  function compile(type, src) {
    var sh = gl.createShader(type);
    gl.shaderSource(sh, src);
    gl.compileShader(sh);
    if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) {
      throw new Error(gl.getShaderInfoLog(sh));
    }
    return sh;
  }
  function program(vs, fs) {
    var p = gl.createProgram();
    gl.attachShader(p, compile(gl.VERTEX_SHADER, vs));
    gl.attachShader(p, compile(gl.FRAGMENT_SHADER, fs));
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) {
      throw new Error(gl.getProgramInfoLog(p));
    }
    return p;
  }
  function uniforms(p, names) {
    var u = {};
    for (var k = 0; k < names.length; k++) { u[names[k]] = gl.getUniformLocation(p, names[k]); }
    return u;
  }

  var progDrop, progShadow, progTrail, progLine;
  try {
    progDrop = program(DROP_VS, DROP_FS);
    progShadow = program(SHADOW_VS, SHADOW_FS);
    progTrail = program(TRAIL_VS, TRAIL_FS);
    progLine = program(LINE_VS, LINE_FS);
  } catch (err) {
    figure.classList.add("no-webgl");
    if (window.console) { console.warn("hero: " + err.message); }
    return;
  }
  var uDrop = uniforms(progDrop, ["u_view", "u_proj", "u_fog"]);
  var uShadow = uniforms(progShadow, ["u_vp", "u_floor", "u_alpha"]);
  var uTrail = uniforms(progTrail, ["u_hist", "u_head", "u_H", "u_frac", "u_vp", "u_view", "u_size", "u_width", "u_jump", "u_fog", "u_alpha"]);
  var uLine = uniforms(progLine, ["u_vp", "u_view", "u_fog"]);

  // ---------------- buffers ----------------
  // Quad corners for billboards and floor shadows.
  var quadVao = gl.createVertexArray();
  gl.bindVertexArray(quadVao);
  var cornerBuf = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, cornerBuf);
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]), gl.STATIC_DRAW);
  gl.enableVertexAttribArray(0);
  gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
  var inst = new Float32Array(6 * N);   // x, y, z, sphere radius, normalized s, fade
  var instBuf = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, instBuf);
  gl.bufferData(gl.ARRAY_BUFFER, inst.byteLength, gl.DYNAMIC_DRAW);
  gl.enableVertexAttribArray(1);
  gl.vertexAttribPointer(1, 4, gl.FLOAT, false, 24, 0);
  gl.vertexAttribDivisor(1, 1);
  gl.enableVertexAttribArray(2);
  gl.vertexAttribPointer(2, 2, gl.FLOAT, false, 24, 16);
  gl.vertexAttribDivisor(2, 1);

  // Trail segments: corner.x picks the end, corner.y the side.
  var trailVao = gl.createVertexArray();
  gl.bindVertexArray(trailVao);
  var segBuf = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, segBuf);
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([0, -1, 1, -1, 0, 1, 1, 1]), gl.STATIC_DRAW);
  gl.enableVertexAttribArray(0);
  gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);

  // Box edges and a light floor grid: x, y, z, alpha per vertex.
  var lines = [];
  var cs = [[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]];
  var es = [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]];
  for (var e = 0; e < es.length; e++) {
    var pa = cs[es[e][0]], pb = cs[es[e][1]];
    lines.push(pa[0], pa[1], pa[2], 0.30, pb[0], pb[1], pb[2], 0.30);
  }
  for (var g = -1.0; g <= 1.0001; g += 0.25) {
    lines.push(g, FLOOR_Y, -1.0, 0.085, g, FLOOR_Y, 1.0, 0.085);
    lines.push(-1.0, FLOOR_Y, g, 0.085, 1.0, FLOOR_Y, g, 0.085);
  }
  var lineCount = lines.length / 4;
  var lineVao = gl.createVertexArray();
  gl.bindVertexArray(lineVao);
  var lineBuf = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, lineBuf);
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(lines), gl.STATIC_DRAW);
  gl.enableVertexAttribArray(0);
  gl.vertexAttribPointer(0, 4, gl.FLOAT, false, 0, 0);
  gl.bindVertexArray(null);

  // Trail history: texture of width H (samples) and height N (droplets), texel = scene x, y, z and normalized s.
  var hist = new Float32Array(4 * H * N);
  var column = new Float32Array(4 * N);
  var rowBuf = new Float32Array(4 * H);
  var head = 0;
  var tickClock = 0.0;
  var histTex = gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D, histTex);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);

  function sceneX(i) { return P[3 * i] / Math.PI - 1.0; }
  function sceneY(i) { return P[3 * i + 2] / Math.PI - 1.0; }   // the flow's z axis points up
  function sceneZ(i) { return P[3 * i + 1] / Math.PI - 1.0; }
  function sNorm(i) { return Math.max(-1.0, Math.min(1.0, SAT[i] / 0.45)); }

  function fillColumn() {
    for (var i = 0; i < N; i++) {
      column[4 * i] = sceneX(i);
      column[4 * i + 1] = sceneY(i);
      column[4 * i + 2] = sceneZ(i);
      column[4 * i + 3] = sNorm(i);
    }
  }
  function uploadColumn(slot) {
    gl.bindTexture(gl.TEXTURE_2D, histTex);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, slot, 0, 1, N, gl.RGBA, gl.FLOAT, column);
  }
  function resetRow(i) {
    // A new droplet starts with an empty trail: every sample sits at its position.
    for (var k = 0; k < H; k++) {
      rowBuf[4 * k] = sceneX(i);
      rowBuf[4 * k + 1] = sceneY(i);
      rowBuf[4 * k + 2] = sceneZ(i);
      rowBuf[4 * k + 3] = sNorm(i);
    }
    gl.bindTexture(gl.TEXTURE_2D, histTex);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, i, H, 1, gl.RGBA, gl.FLOAT, rowBuf);
  }

  // ---------------- camera ----------------
  var yaw = 0.62, pitch = 0.42;
  var yawVel = 0.0, pitchVel = 0.0;
  var AUTO = 0.075;                     // auto-rotation (radians per second)
  var DIST = 6.0;                       // smallest camera distance (scene units)
  var FOV = 27.0 * Math.PI / 180.0;
  var dragging = false, lastX = 0, lastY = 0, lastMove = 0;

  function perspective(fovy, aspect, near, far) {
    var f = 1.0 / Math.tan(fovy / 2.0);
    var nf = 1.0 / (near - far);
    var m = new Float32Array(16);
    m[0] = f / aspect; m[5] = f; m[10] = (far + near) * nf; m[11] = -1.0; m[14] = 2.0 * far * near * nf;
    return m;
  }
  // View matrix for an eye at (ex, ey, ez) looking at (tx, ty, tz), with y up. Column-major.
  function lookAt(ex, ey, ez, tx, ty, tz) {
    var zx = ex - tx, zy = ey - ty, zz = ez - tz;     // camera z axis, from the target to the eye
    var zl = Math.sqrt(zx * zx + zy * zy + zz * zz);
    zx /= zl; zy /= zl; zz /= zl;
    var xx = zz, xy = 0.0, xz = -zx;                  // x axis = up cross z
    var xl = Math.sqrt(xx * xx + xz * xz);
    xx /= xl; xz /= xl;
    var yx = zy * xz - zz * xy;                       // y axis = z cross x
    var yy = zz * xx - zx * xz;
    var yz = zx * xy - zy * xx;
    var m = new Float32Array(16);
    m[0] = xx; m[1] = yx; m[2] = zx;
    m[4] = xy; m[5] = yy; m[6] = zy;
    m[8] = xz; m[9] = yz; m[10] = zz;
    m[12] = -(xx * ex + xy * ey + xz * ez);
    m[13] = -(yx * ex + yy * ey + yz * ez);
    m[14] = -(zx * ex + zy * ey + zz * ez);
    m[15] = 1.0;
    return m;
  }
  function multiply(a, b) {
    var o = new Float32Array(16);
    for (var c = 0; c < 4; c++) {
      for (var r = 0; r < 4; r++) {
        o[c * 4 + r] = a[r] * b[c * 4] + a[4 + r] * b[c * 4 + 1] + a[8 + r] * b[c * 4 + 2] + a[12 + r] * b[c * 4 + 3];
      }
    }
    return o;
  }

  canvas.addEventListener("pointerdown", function (ev) {
    dragging = true;
    lastX = ev.clientX; lastY = ev.clientY; lastMove = performance.now();
    yawVel = 0.0; pitchVel = 0.0;
    canvas.setPointerCapture(ev.pointerId);
    canvas.classList.add("grabbing");
  });
  canvas.addEventListener("pointermove", function (ev) {
    if (!dragging) { return; }
    var now = performance.now();
    var dts = Math.max(0.008, (now - lastMove) / 1000.0);
    var dy = -(ev.clientX - lastX) * 0.006;
    var dp = (ev.clientY - lastY) * 0.005;
    yaw += dy;
    pitch = Math.max(-0.15, Math.min(1.2, pitch + dp));
    yawVel = dy / dts; pitchVel = dp / dts;
    lastX = ev.clientX; lastY = ev.clientY; lastMove = now;
    if (!running) { requestDraw(); }
  });
  function endDrag() {
    dragging = false;
    canvas.classList.remove("grabbing");
    if (performance.now() - lastMove > 80) { yawVel = 0.0; pitchVel = 0.0; }
  }
  canvas.addEventListener("pointerup", endDrag);
  canvas.addEventListener("pointercancel", endDrag);

  // ---------------- sizing ----------------
  var dpr = 1;
  function resize() {
    dpr = Math.min(window.devicePixelRatio || 1, 2);
    var w = Math.max(1, Math.round(canvas.clientWidth * dpr));
    var h = Math.max(1, Math.round(canvas.clientHeight * dpr));
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
  }
  window.addEventListener("resize", function () { resize(); if (!running) { requestDraw(); } });

  // ---------------- drawing ----------------
  function render() {
    resize();
    var w = canvas.width, h = canvas.height;
    var aspect = w / h;
    gl.viewport(0, 0, w, h);
    gl.clearColor(1.0, 1.0, 1.0, 1.0);
    gl.clearDepth(1.0);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);

    // Keep the whole box in view at every angle: half its diagonal (about 1.5 scene units) across,
    // and the box plus its floor (about 1.55 units) up and down.
    var tanHalf = Math.tan(FOV / 2.0);
    var dist = Math.max(DIST, 1.5 / (tanHalf * aspect), 1.55 / tanHalf);
    var cp = Math.cos(pitch);
    var ty = -0.1;                      // aim a little below the center: the floor sits under the box
    var view = lookAt(dist * cp * Math.sin(yaw), ty + dist * Math.sin(pitch), dist * cp * Math.cos(yaw), 0.0, ty, 0.0);
    var proj = perspective(FOV, aspect, 0.1, 40.0);
    var vp = multiply(proj, view);
    var fog = [dist - 1.2, dist + 1.9];

    for (var i = 0; i < N; i++) {
      var o = 6 * i;
      inst[o] = sceneX(i);
      inst[o + 1] = sceneY(i);
      inst[o + 2] = sceneZ(i);
      inst[o + 3] = Math.sqrt(Math.max(X2[i], 0.0)) * SIZE_K;
      inst[o + 4] = sNorm(i);
      inst[o + 5] = FADE[i];
    }
    gl.bindBuffer(gl.ARRAY_BUFFER, instBuf);
    gl.bufferSubData(gl.ARRAY_BUFFER, 0, inst);

    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LEQUAL);
    gl.enable(gl.BLEND);
    gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);

    // floor grid and box edges behind everything else in depth order
    gl.depthMask(false);
    gl.useProgram(progLine);
    gl.uniformMatrix4fv(uLine.u_vp, false, vp);
    gl.uniformMatrix4fv(uLine.u_view, false, view);
    gl.uniform2f(uLine.u_fog, fog[0], fog[1]);
    gl.bindVertexArray(lineVao);
    gl.drawArrays(gl.LINES, 0, lineCount);

    // soft contact shadows on the floor
    gl.useProgram(progShadow);
    gl.uniformMatrix4fv(uShadow.u_vp, false, vp);
    gl.uniform1f(uShadow.u_floor, FLOOR_Y);
    gl.uniform1f(uShadow.u_alpha, 0.05);
    gl.bindVertexArray(quadVao);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, N);

    // droplets: opaque spheres with smooth edges from alpha to coverage
    gl.depthMask(true);
    gl.disable(gl.BLEND);
    gl.enable(gl.SAMPLE_ALPHA_TO_COVERAGE);
    gl.useProgram(progDrop);
    gl.uniformMatrix4fv(uDrop.u_view, false, view);
    gl.uniformMatrix4fv(uDrop.u_proj, false, proj);
    gl.uniform2f(uDrop.u_fog, fog[0], fog[1]);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, N);
    gl.disable(gl.SAMPLE_ALPHA_TO_COVERAGE);

    // trails: blended, depth-tested against the droplets
    gl.enable(gl.BLEND);
    gl.depthMask(false);
    gl.useProgram(progTrail);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, histTex);
    gl.uniform1i(uTrail.u_hist, 0);
    gl.uniform1i(uTrail.u_head, head);
    gl.uniform1i(uTrail.u_H, H);
    gl.uniform1f(uTrail.u_frac, Math.min(1.0, tickClock / TICK));
    gl.uniformMatrix4fv(uTrail.u_vp, false, vp);
    gl.uniformMatrix4fv(uTrail.u_view, false, view);
    gl.uniform2f(uTrail.u_size, w, h);
    gl.uniform1f(uTrail.u_width, 1.35 * dpr);
    gl.uniform1f(uTrail.u_jump, JUMP);
    gl.uniform2f(uTrail.u_fog, fog[0], fog[1]);
    gl.uniform1f(uTrail.u_alpha, 0.55);
    gl.bindVertexArray(trailVao);
    gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, N * (H - 1));

    // box edges on top of the trails, still depth-tested
    gl.useProgram(progLine);
    gl.bindVertexArray(lineVao);
    gl.drawArrays(gl.LINES, 0, 24);

    gl.bindVertexArray(null);
    gl.depthMask(true);
  }

  // Advance the model and the trail ring by dt real seconds.
  function advance(dt) {
    step(dt);
    for (var k = 0; k < replaced.length; k++) { resetRow(replaced[k]); }
    tickClock += dt;
    if (tickClock >= TICK) {
      tickClock -= TICK;
      if (tickClock > TICK) { tickClock = 0.0; }
      head = (head + 1) % H;
    }
    fillColumn();
    uploadColumn(head);
  }

  // ---------------- start ----------------
  // Fill the trail texture, then run two seconds so the trails exist on the first frame.
  fillColumn();
  for (var s0 = 0; s0 < H; s0++) {
    for (var i1 = 0; i1 < N; i1++) {
      hist[4 * (i1 * H + s0)] = column[4 * i1];
      hist[4 * (i1 * H + s0) + 1] = column[4 * i1 + 1];
      hist[4 * (i1 * H + s0) + 2] = column[4 * i1 + 2];
      hist[4 * (i1 * H + s0) + 3] = column[4 * i1 + 3];
    }
  }
  gl.bindTexture(gl.TEXTURE_2D, histTex);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, H, N, 0, gl.RGBA, gl.FLOAT, hist);
  hist = null;
  for (var warm = 0; warm < 120; warm++) { advance(1.0 / 60.0); }

  var reduced = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  var onScreen = true;
  var running = !reduced;
  var pending = false;
  function requestDraw() {
    if (pending) { return; }
    pending = true;
    requestAnimationFrame(function () { pending = false; render(); });
  }

  if ("IntersectionObserver" in window) {
    new IntersectionObserver(function (entries) {
      onScreen = entries[0].isIntersecting;
    }, { threshold: 0.02 }).observe(canvas);
  }

  var last = performance.now();
  function frame(now) {
    var dt = Math.min(0.05, Math.max(0.0, (now - last) / 1000.0));
    last = now;
    if (running && onScreen && !document.hidden && dt > 0.0) {
      advance(dt);
      if (!dragging) {
        yaw += (AUTO + yawVel) * dt;
        pitch = Math.max(-0.15, Math.min(1.2, pitch + pitchVel * dt));
        var damp = Math.exp(-dt * 2.5);
        yawVel *= damp;
        pitchVel *= damp;
      }
      render();
    }
    requestAnimationFrame(frame);
  }
  render();
  figure.classList.add("ready");
  requestAnimationFrame(frame);
})();
