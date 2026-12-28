
(() => {
  const v = document.getElementById('merger-video'), cv = document.getElementById('merger-chart');
  const tag = document.getElementById('merger-tag'), clock = document.getElementById('merger-clock');
  const names = ['Approximate: PN orbit, superposed holes', 'Approximate band: merger not modelled', 'Exact: Kerr remnant'];
  const cls = ['r0', 'r1', 'r2'], col = ['#f0b85a', '#ff6b6b', '#6fd38f'];
  const FPS = 20;
  let d = null;
  fetch('media/merger.json').then(r => r.json()).then(j => { d = j; draw(0); }).catch(() => {});
  function frameAt(t) { return Math.max(0, Math.min(d.frames.length - 1, Math.floor(t * FPS + 1e-6))); }
  function draw(k) {
    if (!d) return;
    const f = d.frames[k];
    tag.textContent = names[f.regime]; tag.className = 'tag ' + cls[f.regime];
    clock.textContent = 't = ' + f.t.toFixed(0) + ' M' + (f.separation > 0 ? '  d = ' + f.separation.toFixed(1) + ' M' : '');
    const ctx = cv.getContext('2d'), W = cv.width, H = cv.height;
    const s = d.strain, t0 = s[0][0], t1 = s[s.length - 1][0];
    const x = t => (t - t0) / (t1 - t0) * W;
    ctx.clearRect(0, 0, W, H);
    // Regime bands in waveform time: regime boundaries t_h and t_c + blend are simulation times.
    const b1 = d.t_h - d.wave_to_sim, b2 = d.t_c + d.blend - d.wave_to_sim;
    [[t0, b1, 0], [b1, b2, 1], [b2, t1, 2]].forEach(([a, b, r]) => {
      ctx.fillStyle = col[r] + '22'; ctx.fillRect(x(a), 0, x(b) - x(a), H);
    });
    let amax = 0; s.forEach(p => amax = Math.max(amax, p[2]));
    const y = h => H / 2 - h / amax * (H / 2 - 10);
    ctx.strokeStyle = '#8fb8ff'; ctx.lineWidth = 1.5; ctx.beginPath();
    s.forEach((p, i) => i ? ctx.lineTo(x(p[0]), y(p[1])) : ctx.moveTo(x(p[0]), y(p[1]))); ctx.stroke();
    ctx.fillStyle = '#a1aabd'; ctx.font = '22px system-ui, sans-serif';
    ctx.fillText('SXS data: Re h₂₂', 10, 26);
    const xc = x(f.t_wave);
    ctx.strokeStyle = '#fff'; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(xc, 0); ctx.lineTo(xc, H); ctx.stroke();
  }
  let last = -1, scheduled = 0, visible = false;
  function redraw() {
    if (d) { const k = frameAt(v.currentTime); if (k !== last) { last = k; draw(k); } }
  }
  function tick() {
    scheduled = 0; redraw();
    if (visible && !document.hidden && !v.paused && !v.ended) scheduled = requestAnimationFrame(tick);
  }
  function update() {
    redraw();
    if (!scheduled && visible && !document.hidden && !v.paused && !v.ended) scheduled = requestAnimationFrame(tick);
  }
  const observer = new IntersectionObserver(entries => { visible = entries.some(e=>e.isIntersecting); update(); });
  observer.observe(v);
  for (const event of ['playing','pause','seeked','timeupdate','loadedmetadata']) v.addEventListener(event,update);
  document.addEventListener('visibilitychange',update);
  cv.addEventListener('click', e => {
    if (!d) return;
    const r = cv.getBoundingClientRect(), s = d.strain, t0 = s[0][0], t1 = s[s.length - 1][0];
    const tw = t0 + (e.clientX - r.left) / r.width * (t1 - t0);
    let k = 0; d.frames.forEach((f, i) => { if (Math.abs(f.t_wave - tw) < Math.abs(d.frames[k].t_wave - tw)) k = i; });
    v.currentTime = (k + 0.5) / FPS;
  });
})();
