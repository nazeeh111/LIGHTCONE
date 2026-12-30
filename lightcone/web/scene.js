'use strict';
(() => {
  const el = (id) => document.getElementById(id);
  const canvas = el('scene');
  const degrees = Math.PI / 180;
  const top = 25 / 6;
  let board,
    volume,
    raw,
    layer = 'electric',
    preferred = 'electric',
    z = 6;
  let angle,
    tilt,
    zoom,
    capture,
    dirty = false;
  const clamp = (v, a, b) => Math.min(b, Math.max(a, v));

  function context(node) {
    const w = node.clientWidth,
      h = node.clientHeight,
      dpr = Math.min(devicePixelRatio || 1, 2);
    const width = Math.round(w * dpr),
      height = Math.round(h * dpr);
    if (node.width !== width || node.height !== height) {
      node.width = width;
      node.height = height;
    }
    const ctx = node.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    return { ctx, w, h };
  }

  const colors = [
    [6, 12, 23],
    [19, 40, 69],
    [40, 78, 136],
    [47, 151, 196],
    [80, 207, 199],
    [242, 215, 142],
    [245, 141, 72],
    [255, 243, 226],
  ];
  function palette(t) {
    const x = clamp(t, 0, 1) * (colors.length - 1),
      i = Math.min(colors.length - 2, Math.floor(x));
    const rgb = colors[i].map((v, k) => Math.round(v + (colors[i + 1][k] - v) * (x - i)));
    return 'rgb(' + rgb.join(',') + ')';
  }
  const lut = Array.from({ length: 256 }, (_, i) => palette(i / 255));
  const bar = el('scale').getContext('2d');
  for (let i = 0; i < 132; i++) {
    bar.fillStyle = palette(i / 131);
    bar.fillRect(i, 0, 1, 8);
  }

  function camera(w, h) {
    const a = angle * degrees,
      t = tilt * degrees,
      ca = Math.cos(a),
      sa = Math.sin(a),
      ct = Math.cos(t),
      st = Math.sin(t);
    const span = Math.abs(ca) + Math.abs(sa);
    // Include actual field-line extents and the entire 73-cell slice in the fit.
    const padTop = w < 510 ? 88 : 72,
      padBottom = layer === 'slice' ? 112 : 48;
    const availH = Math.max(100, h - padTop - padBottom);
    const radius = layer === 'slice' ? 36.5 : 31.6;
    const low = layer === 'slice' ? Math.min(z, -top) : -top;
    const high = layer === 'slice' ? Math.max(z, top + 0.36) : top + 0.36;
    let limit = radius * span,
      med = -limit * st - high * ct,
      base = limit * st - low * ct;
    if (layer === 'electric' && volume) {
      for (const path of volume.lines)
        for (const [x, y, b] of path) {
          const py = (x * sa - y * ca) * st - b * ct;
          limit = Math.max(limit, Math.abs(x * ca + y * sa));
          med = Math.min(med, py);
          base = Math.max(base, py);
        }
    }
    const scale = zoom * Math.min((w * 0.9) / (2 * limit + 2), availH / (base - med + 1));
    const ox = w * 0.5,
      oy = padTop + availH * 0.5 - (med + base) * 0.5 * scale;
    function project(x, y, b) {
      return [ox + scale * (x * ca + y * sa), oy + scale * ((x * sa - y * ca) * st - b * ct)];
    }
    return { project, ca, sa, st, ct, scale, ox, oy };
  }

  function draw() {
    dirty = false;
    if (!board || !canvas.clientWidth) return;
    const { ctx, w, h } = context(canvas);
    const { project: pr, ca, sa, ct, st, scale } = camera(w, h);
    ctx.lineJoin = 'round';
    ctx.lineCap = 'round';
    function path(points, close = false) {
      ctx.beginPath();
      points.forEach((p, i) => (i ? ctx.lineTo(...p) : ctx.moveTo(...p)));
      if (close) ctx.closePath();
    }
    function surface(points, col, border, width = 1) {
      path(
        points.map((p) => pr(...p)),
        true,
      );
      if (col) {
        ctx.fillStyle = col;
        ctx.fill();
      }
      if (border) {
        ctx.strokeStyle = border;
        ctx.lineWidth = width;
        ctx.stroke();
      }
    }
    function line(points, col, width = 1) {
      path(points.map((p) => pr(...p)));
      ctx.lineWidth = width;
      ctx.strokeStyle = col;
      ctx.stroke();
    }
    function rect(x, y, b, sx, sy, col, border, width) {
      surface(
        [
          [x, y, b],
          [x + sx, y, b],
          [x + sx, y + sy, b],
          [x, y + sy, b],
        ],
        col,
        border,
        width,
      );
    }
    const xy = (b, r = 31.5) => [
      [-r, -r, b],
      [r, -r, b],
      [r, r, b],
      [-r, r, b],
    ];
    const shadow = xy(-top - 1.2).map((p) => pr(...p));
    for (let i = -180; i <= 180; i += 6) {
      const color = i % 30 === 0 ? '#273039' : '#1a222b';
      line(
        [
          [i, -180, -top - 1.2],
          [i, 180, -top - 1.2],
        ],
        color,
        0.7,
      );
      line(
        [
          [-180, i, -top - 1.2],
          [180, i, -top - 1.2],
        ],
        color,
        0.7,
      );
    }
    path(shadow, true);
    ctx.fillStyle = '#06080b';
    ctx.fill();
    const base = xy(-top),
      lid = xy(top);
    function walls(low, high, c1, c2) {
      const lo = xy(low),
        hi = xy(high);
      const front = [ca > 0 ? 0 : 2, sa > 0 ? 1 : 3];
      front.forEach((i, k) => {
        const j = (i + 1) % 4;
        surface([lo[i], lo[j], hi[j], hi[i]], k ? c2 : c1, '#121a21', 0.7);
      });
    }
    function plane() {
      if (!raw) return;
      const tile = document.createElement('canvas');
      tile.width = 73;
      tile.height = 73;
      const c = tile.getContext('2d');
      for (let i = 0; i < 73; i++)
        for (let j = 0; j < 73; j++) {
          c.fillStyle = lut[raw[(i * 73 + j) * 61 + z + 24]];
          c.fillRect(i, j, 1, 1);
        }
      ctx.save();
      const o = pr(-36.5, -36.5, z);
      ctx.transform(scale * ca, scale * sa * st, scale * sa, -scale * ca * st, o[0], o[1]);
      ctx.globalAlpha = 0.94;
      ctx.drawImage(tile, 0, 0);
      ctx.restore();
      surface(xy(z, 36.5), null, '#d1e8f6b5', 0.9);
    }
    if (layer === 'slice' && z < -top) plane();
    const slicing = layer === 'slice' && z < top;
    if (slicing) ctx.globalAlpha = 0.26;
    walls(-top - 0.34, -top, '#cb8455', '#985f38');
    walls(-top, top, '#37434c', '#202f39');
    for (let t = -3.8; t < 4; t += 0.65) {
      const v = xy(t);
      [ca > 0 ? 0 : 2, sa > 0 ? 1 : 3].forEach((i) =>
        line([v[i], v[(i + 1) % 4]], '#aab7bf22', 0.6),
      );
    }
    surface(lid, '#25313a', '#55626b', 1);
    for (let i = -31.5; i <= 31.5; i += 3) {
      line(
        [
          [i, -31.5, top],
          [i, 31.5, top],
        ],
        '#394752',
        0.59,
      );
      line(
        [
          [-31.5, i, top],
          [31.5, i, top],
        ],
        '#394752',
        0.59,
      );
    }
    const cells = [];
    board.forEach((row, j) =>
      [...row].forEach((v, i) => {
        if (v === 'x') cells.push([3 * (i - 10), 3 * (10 - j)]);
      }),
    );
    cells.sort(([x, y], [u, v]) => (x - u) * sa - (y - v) * ca);
    for (const [x, y] of cells) {
      const X = x - 1.49,
        Y = y - 1.49,
        hue = 29 + Math.round(4 * Math.sin(x * 0.09));
      const light = 62 + Math.round(6 * Math.cos((x + y) * 0.083 + angle * 0.015));
      rect(X, Y, top + 0.06, 2.98, 2.98, '#70442d');
      rect(X, Y, top + 0.28, 2.98, 2.98, 'hsl(' + hue + ' 66% ' + light + '%)', '#cc8e55', 0.55);
      line(
        [
          [X, Y, top + 0.28],
          [X, Y + 2.97, top + 0.28],
          [X + 2.97, Y + 2.97, top + 0.28],
        ],
        '#ffe3bb88',
        0.65,
      );
    }
    rect(-1.5, -0.5, top + 0.36, 3, 1, '#f3f7fa', '#fdfdfd', 0.8);
    ctx.globalAlpha = 1;
    if (layer === 'slice' && z >= -top) plane();
    if (layer === 'electric' && volume) {
      ctx.save();
      ctx.globalCompositeOperation = 'lighter';
      for (const points of volume.lines) {
        const length = points.length;
        const alpha = clamp(length / 30, 0.26, 0.8);
        const pts = points.map((p) => pr(...p));
        path(pts);
        ctx.strokeStyle = 'rgba(38,133,174,' + alpha * 0.28 + ')';
        ctx.lineWidth = 2.8;
        ctx.stroke();
        ctx.strokeStyle = 'rgba(77,181,215,' + alpha + ')';
        ctx.lineWidth = 0.95;
        ctx.stroke();
        if (length > 8) {
          const k = Math.floor(length * 0.48);
          const p = pts[k],
            q = pts[k + 1];
          const u = q[0] - p[0],
            v = q[1] - p[1],
            l = Math.hypot(u, v);
          if (l < 1.5) continue;
          ctx.translate(...p);
          ctx.rotate(Math.atan2(v, u));
          path([
            [-2, -1.6],
            [1, 0],
            [-2, 1.6],
          ]);
          ctx.strokeStyle = '#9adcec99';
          ctx.lineWidth = 0.85;
          ctx.stroke();
          ctx.rotate(-Math.atan2(v, u));
          ctx.translate(-p[0], -p[1]);
        }
      }
      ctx.restore();
    }
    // A scale and coordinate triad in the stage margin use the same camera.
    if (w > 460) {
      ctx.font = '11px "Public Sans",sans-serif';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      const origin = pr(0, 0, 0);
      const p = [w - 54, h - 78];
      for (const [i, text, col] of [
        [0, 'x', '#e5b584'],
        [1, 'y', '#a4d6b1'],
        [2, 'z', '#6fc6e0'],
      ]) {
        const unit = [0, 0, 0];
        unit[i] = 1;
        const dest = pr(...unit).map((u, d) => ((u - origin[d]) * 23) / scale);
        path([p, dest.map((u, d) => p[d] + u)]);
        ctx.lineWidth = 1.3;
        ctx.strokeStyle = col;
        ctx.stroke();
        ctx.fillStyle = col;
        ctx.fillText(text, p[0] + dest[0] * 1.36, p[1] + dest[1] * 1.36);
      }
    }
  }
  function queue() {
    if (!dirty) {
      dirty = true;
      requestAnimationFrame(draw);
    }
  }
  function reset() {
    angle = 32;
    tilt = 36;
    zoom = 1;
    queue();
  }
  function show(next) {
    layer = volume ? next : 'solid';
    document.querySelectorAll('[data-layer]').forEach((btn) => {
      btn.disabled = !volume && btn.dataset.layer !== 'solid';
      btn.setAttribute('aria-pressed', String(btn.dataset.layer === layer));
    });
    el('sliceControls').hidden = layer !== 'slice';
    el('layername').textContent =
      layer === 'solid'
        ? 'Metal over dielectric'
        : layer === 'slice'
          ? 'Electric field · log magnitude'
          : 'Instantaneous E · feed phase';
    el('offset').textContent = volume ? '1 A peak drive' : 'Layout only';
    queue();
  }
  canvas.addEventListener('pointerdown', (e) => {
    capture = [e.clientX, e.clientY, angle, tilt];
    canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener('pointermove', (e) => {
    if (!capture) return;
    angle = capture[2] + (e.clientX - capture[0]) * 0.45;
    tilt = clamp(capture[3] - (e.clientY - capture[1]) * 0.36, 8, 88);
    queue();
  });
  canvas.addEventListener('lostpointercapture', () => (capture = null));
  canvas.addEventListener(
    'wheel',
    (e) => {
      e.preventDefault();
      zoom = clamp(zoom * Math.exp(-0.0016 * e.deltaY), 0.5, 3.5);
      queue();
    },
    { passive: false },
  );
  canvas.addEventListener('keydown', (e) => {
    switch (e.key) {
      case 'ArrowLeft':
        angle -= 8;
        break;
      case 'ArrowRight':
        angle += 8;
        break;
      case 'ArrowUp':
        tilt = clamp(tilt + 6, 8, 88);
        break;
      case 'ArrowDown':
        tilt = clamp(tilt - 6, 8, 88);
        break;
      case 'Home':
        reset();
        break;
      case '+':
      case '=':
        zoom = clamp(zoom + 0.1, 0.5, 3.5);
        break;
      case '-':
        zoom = clamp(zoom - 0.1, 0.5, 3.5);
        break;
      default:
        return;
    }
    e.preventDefault();
    queue();
  });
  el('home').onclick = reset;
  el('height').oninput = () => {
    z = Number(el('height').value);
    el('zvalue').textContent = (z / 6).toFixed(2) + ' mm';
    queue();
  };
  el('height').oninput();
  document.querySelectorAll('[data-layer]').forEach(
    (btn) =>
      (btn.onclick = () => {
        preferred = btn.dataset.layer;
        show(preferred);
      }),
  );
  new ResizeObserver(queue).observe(canvas);
  reset();
  window.LC_STAGE = {
    set(rows, data) {
      board = rows;
      volume = data;
      raw = data ? Uint8Array.from(atob(data.log_V_per_m), (c) => c.charCodeAt(0)) : null;
      show(preferred);
    },
    show,
    context,
    palette,
    queue,
  };
})();
