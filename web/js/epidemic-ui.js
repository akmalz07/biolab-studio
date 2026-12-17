/**
 * Epidemic SEIR Compartmental RK4 ODE Solver + Live 2D Spatial Agent Transmission Simulator.
 */

const DISEASE_PRESETS = {
  covid: { r0: 2.8, inc: 4.0, inf: 7.0, vax: 0, dist: 0, icu: 12 },
  flu: { r0: 1.4, inc: 2.0, inf: 5.0, vax: 0, dist: 0, icu: 10 },
  dengue: { r0: 4.2, inc: 5.0, inf: 8.0, vax: 0, dist: 0, icu: 14 },
  measles: { r0: 12.0, inc: 10.0, inf: 8.0, vax: 0, dist: 0, icu: 15 },
};

function solveSEIR({ r0, incDays, infDays, vaxFrac, distFrac, days = 160, dt = 0.25 }) {
  const sigma = 1 / Math.max(0.25, incDays);
  const gamma = 1 / Math.max(0.5, infDays);
  const beta = r0 * gamma * Math.max(0, 1 - distFrac);

  const rInit = Math.min(0.99, Math.max(0, vaxFrac));
  const iInit = Math.min(1 - rInit, 0.004);
  const eInit = 0;
  const sInit = Math.max(0, 1 - rInit - iInit - eInit);

  const deriv = ([s, e, inf]) => [
    -beta * s * inf,
    beta * s * inf - sigma * e,
    sigma * e - gamma * inf,
    gamma * inf,
  ];

  let st = [sInit, eInit, iInit, rInit];
  const steps = Math.round(days / dt);
  const series = { t: [], S: [], E: [], I: [], R: [] };
  let peakI = iInit;
  let peakDay = 0;

  for (let step = 0; step <= steps; step++) {
    const t = step * dt;
    if (step % 4 === 0) {
      series.t.push(t);
      series.S.push(st[0]);
      series.E.push(st[1]);
      series.I.push(st[2]);
      series.R.push(st[3]);
    }
    if (st[2] > peakI) {
      peakI = st[2];
      peakDay = t;
    }
    if (step < steps) {
      const k1 = deriv(st);
      const k2 = deriv(st.map((v, idx) => v + 0.5 * dt * k1[idx]));
      const k3 = deriv(st.map((v, idx) => v + 0.5 * dt * k2[idx]));
      const k4 = deriv(st.map((v, idx) => v + dt * k3[idx]));
      st = st.map((v, idx) => Math.max(0, v + (dt / 6) * (k1[idx] + 2 * k2[idx] + 2 * k3[idx] + k4[idx])));
      const sum = st[0] + st[1] + st[2] + st[3];
      st = st.map((v) => v / sum);
    }
  }

  const re = r0 * (1 - distFrac) * sInit;
  const herd = r0 > 1 ? 1 - 1 / r0 : 0;
  const attackRate = Math.max(0, sInit - st[0]);
  return { series, re, herd, peakI, peakDay, attackRate };
}

export function initEpidemicLab() {
  const r0Slider = document.getElementById("seir-r0");
  const incSlider = document.getElementById("seir-inc");
  const infSlider = document.getElementById("seir-inf");
  const vaxSlider = document.getElementById("seir-vax");
  const distSlider = document.getElementById("seir-dist");
  const icuSlider = document.getElementById("seir-icu");
  const presetSel = document.getElementById("seir-preset");

  const r0Val = document.getElementById("seir-r0-val");
  const incVal = document.getElementById("seir-inc-val");
  const infVal = document.getElementById("seir-inf-val");
  const vaxVal = document.getElementById("seir-vax-val");
  const distVal = document.getElementById("seir-dist-val");
  const icuVal = document.getElementById("seir-icu-val");

  const kpiRe = document.getElementById("kpi-re");
  const kpiReStatus = document.getElementById("kpi-re-status");
  const kpiHerd = document.getElementById("kpi-herd");
  const kpiPeak = document.getElementById("kpi-peak");
  const kpiPeakDay = document.getElementById("kpi-peak-day");
  const kpiAttack = document.getElementById("kpi-attack");
  const kpiIcuCard = document.getElementById("kpi-icu-card");
  const kpiIcuStatus = document.getElementById("kpi-icu-status");
  const kpiIcuSub = document.getElementById("kpi-icu-sub");

  const chartCanvas = document.getElementById("seir-chart-canvas");
  const chartCtx = chartCanvas.getContext("2d");
  const spatialCanvas = document.getElementById("seir-spatial-canvas");
  const spatialCtx = spatialCanvas.getContext("2d");
  const spatialCountsEl = document.getElementById("spatial-counts");
  const toggleBtn = document.getElementById("seir-sim-toggle");

  let spatialRunning = true;
  let agents = [];

  function getParams() {
    return {
      r0: parseFloat(r0Slider.value),
      incDays: parseFloat(incSlider.value),
      infDays: parseFloat(infSlider.value),
      vaxFrac: parseInt(vaxSlider.value, 10) / 100,
      distFrac: parseInt(distSlider.value, 10) / 100,
      icuFrac: parseInt(icuSlider.value, 10) / 100,
    };
  }

  function drawChart(sol, icuFrac) {
    const w = chartCanvas.width;
    const h = chartCanvas.height;
    const ctx = chartCtx;
    ctx.clearRect(0, 0, w, h);

    const padL = 46;
    const padR = 18;
    const padT = 18;
    const padB = 34;
    const pw = w - padL - padR;
    const ph = h - padT - padB;

    // Grid & Y labels
    ctx.strokeStyle = "rgba(148, 163, 184, 0.14)";
    ctx.lineWidth = 1;
    ctx.fillStyle = "#8faab8";
    ctx.font = '500 11px "JetBrains Mono", monospace';
    ctx.textAlign = "right";
    for (let g = 0; g <= 4; g++) {
      const y = padT + (1 - g / 4) * ph;
      ctx.beginPath();
      ctx.moveTo(padL, y);
      ctx.lineTo(w - padR, y);
      ctx.stroke();
      ctx.fillText(`${g * 25}%`, padL - 6, y + 4);
    }

    // X axis labels
    ctx.textAlign = "center";
    for (let d = 0; d <= 160; d += 40) {
      const x = padL + (d / 160) * pw;
      ctx.fillText(`Day ${d}`, x, h - 10);
    }

    const toX = (t) => padL + (t / 160) * pw;
    const toY = (v) => padT + (1 - v) * ph;

    // ICU overload shaded area above ICU line
    const icuY = toY(icuFrac);
    ctx.save();
    ctx.beginPath();
    ctx.rect(padL, padT, pw, Math.max(0, icuY - padT));
    ctx.clip();
    ctx.beginPath();
    ctx.moveTo(toX(sol.series.t[0]), icuY);
    for (let i = 0; i < sol.series.t.length; i++) {
      ctx.lineTo(toX(sol.series.t[i]), toY(sol.series.I[i]));
    }
    ctx.lineTo(toX(sol.series.t[sol.series.t.length - 1]), icuY);
    ctx.closePath();
    ctx.fillStyle = "rgba(251, 113, 133, 0.28)";
    ctx.fill();
    ctx.restore();

    // Dashed ICU threshold line
    ctx.strokeStyle = "#fbbf24";
    ctx.setLineDash([6, 5]);
    ctx.lineWidth = 1.6;
    ctx.beginPath();
    ctx.moveTo(padL, icuY);
    ctx.lineTo(w - padR, icuY);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = "#fcd34d";
    ctx.textAlign = "right";
    ctx.fillText(`ICU Cap ${(icuFrac * 100).toFixed(0)}%`, w - padR - 4, Math.max(padT + 12, icuY - 5));

    // Plot curves
    const curves = [
      { data: sol.series.S, color: "#38bdf8", width: 2.2 },
      { data: sol.series.E, color: "#fbbf24", width: 2.0 },
      { data: sol.series.R, color: "#34d399", width: 2.2 },
      { data: sol.series.I, color: "#fb7185", width: 3.0 },
    ];
    for (const c of curves) {
      ctx.beginPath();
      for (let i = 0; i < sol.series.t.length; i++) {
        const px = toX(sol.series.t[i]);
        const py = toY(c.data[i]);
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      }
      ctx.strokeStyle = c.color;
      ctx.lineWidth = c.width;
      ctx.stroke();
    }
  }

  function resetSpatial() {
    const p = getParams();
    const N = 160;
    const w = spatialCanvas.width;
    const h = spatialCanvas.height;
    const speedScale = 1.65 * (1 - 0.72 * p.distFrac);
    const vaxCount = Math.round(N * p.vaxFrac);

    agents = [];
    for (let i = 0; i < N; i++) {
      const ang = Math.random() * Math.PI * 2;
      const spd = (0.5 + Math.random() * 0.9) * speedScale;
      let state = "S";
      if (i < 3) state = "I";
      else if (i < 3 + vaxCount) state = "V";
      agents.push({
        x: 16 + Math.random() * (w - 32),
        y: 16 + Math.random() * (h - 32),
        vx: Math.cos(ang) * spd,
        vy: Math.sin(ang) * spd,
        state,
        timer: 0,
      });
    }
  }

  function updateSpatial() {
    const w = spatialCanvas.width;
    const h = spatialCanvas.height;
    const ctx = spatialCtx;
    const p = getParams();

    ctx.clearRect(0, 0, w, h);

    const infectRadius = 16;
    const infectProb = Math.min(0.45, 0.032 * p.r0 * (1 - 0.75 * p.distFrac));
    const incFrames = p.incDays * 22;
    const infFrames = p.infDays * 22;

    if (spatialRunning) {
      for (const a of agents) {
        a.x += a.vx;
        a.y += a.vy;
        if (a.x < 8 || a.x > w - 8) a.vx *= -1;
        if (a.y < 8 || a.y > h - 8) a.vy *= -1;
        a.x = Math.max(8, Math.min(w - 8, a.x));
        a.y = Math.max(8, Math.min(h - 8, a.y));

        if (a.state === "E") {
          a.timer++;
          if (a.timer >= incFrames) {
            a.state = "I";
            a.timer = 0;
          }
        } else if (a.state === "I") {
          a.timer++;
          if (a.timer >= infFrames) {
            a.state = "R";
          }
        }
      }

      // Proximity transmission
      for (let i = 0; i < agents.length; i++) {
        if (agents[i].state !== "I") continue;
        for (let j = 0; j < agents.length; j++) {
          if (agents[j].state !== "S") continue;
          const dx = agents[i].x - agents[j].x;
          const dy = agents[i].y - agents[j].y;
          if (dx * dx + dy * dy < infectRadius * infectRadius && Math.random() < infectProb) {
            agents[j].state = "E";
            agents[j].timer = 0;
          }
        }
      }
    }

    const colors = { S: "#38bdf8", E: "#fbbf24", I: "#fb7185", R: "#34d399", V: "#a78bfa" };
    const counts = { S: 0, E: 0, I: 0, R: 0, V: 0 };

    for (const a of agents) {
      counts[a.state]++;
      if (a.state === "I") {
        ctx.strokeStyle = "rgba(251, 113, 133, 0.25)";
        ctx.lineWidth = 1.2;
        ctx.beginPath();
        ctx.arc(a.x, a.y, infectRadius, 0, Math.PI * 2);
        ctx.stroke();
      }
      ctx.fillStyle = colors[a.state];
      ctx.beginPath();
      ctx.arc(a.x, a.y, a.state === "I" ? 4.8 : 3.8, 0, Math.PI * 2);
      ctx.fill();
    }

    spatialCountsEl.textContent = `S:${counts.S} E:${counts.E} I:${counts.I} R:${counts.R + counts.V}`;
    requestAnimationFrame(updateSpatial);
  }

  function recompute(restartAgents = false) {
    const p = getParams();
    r0Val.textContent = p.r0.toFixed(1);
    incVal.textContent = p.incDays.toFixed(1);
    infVal.textContent = p.infDays.toFixed(1);
    vaxVal.textContent = `${Math.round(p.vaxFrac * 100)}%`;
    distVal.textContent = `${Math.round(p.distFrac * 100)}%`;
    icuVal.textContent = `${Math.round(p.icuFrac * 100)}%`;

    const sol = solveSEIR(p);
    kpiRe.textContent = sol.re.toFixed(2);
    kpiRe.className = "kpi-value mono " + (sol.re < 1 ? "emerald-txt" : "rose-txt");
    kpiReStatus.textContent = sol.re < 1 ? "Contained (Rₑ < 1)" : "Outbreak growing (Rₑ ≥ 1)";

    kpiHerd.textContent = `${(sol.herd * 100).toFixed(1)}%`;
    kpiPeak.textContent = `${(sol.peakI * 100).toFixed(1)}%`;
    kpiPeakDay.textContent = `Day ${Math.round(sol.peakDay)}`;
    kpiAttack.textContent = `${(sol.attackRate * 100).toFixed(1)}%`;

    const overloaded = sol.peakI > p.icuFrac;
    kpiIcuCard.className = "card kpi-card " + (overloaded ? "alert-card" : "safe-card");
    kpiIcuStatus.textContent = overloaded ? "OVERLOADED" : "WITHIN CAPACITY";
    kpiIcuStatus.className = "kpi-value mono " + (overloaded ? "rose-txt" : "emerald-txt");
    kpiIcuSub.textContent = overloaded
      ? `Peak exceeds ICU by ${((sol.peakI - p.icuFrac) * 100).toFixed(1)}%`
      : `Margin: ${((p.icuFrac - sol.peakI) * 100).toFixed(1)}% spare`;

    drawChart(sol, p.icuFrac);
    if (restartAgents) resetSpatial();
  }

  [r0Slider, incSlider, infSlider, vaxSlider, distSlider].forEach((el) => {
    el.addEventListener("input", () => recompute(true));
  });
  icuSlider.addEventListener("input", () => recompute(false));

  presetSel.addEventListener("change", () => {
    const pr = DISEASE_PRESETS[presetSel.value];
    if (!pr) return;
    r0Slider.value = String(pr.r0);
    incSlider.value = String(pr.inc);
    infSlider.value = String(pr.inf);
    vaxSlider.value = String(pr.vax);
    distSlider.value = String(pr.dist);
    icuSlider.value = String(pr.icu);
    recompute(true);
  });

  toggleBtn.addEventListener("click", () => {
    spatialRunning = !spatialRunning;
    toggleBtn.textContent = spatialRunning ? "Pause Spatial" : "Resume Spatial";
  });

  document.getElementById("seir-sim-reset").addEventListener("click", resetSpatial);

  recompute(true);
  updateSpatial();
}
