/**
 * Interactive DNA Sequence Alignment Visualizer
 * Supports exact Needleman-Wunsch (Global) & Smith-Waterman (Local) DP.
 */

const PRESETS = {
  sickle: {
    algo: "nw",
    a: "ATGGTGCACCTGACTCCTGA",
    b: "ATGGTGCACCTGACTCCTGT",
    match: 2,
    mismatch: -1,
    gap: -2,
  },
  motif: {
    algo: "sw",
    a: "TTTACGGTGACCTAAGCA",
    b: "GGACGTGACCTTTAG",
    match: 2,
    mismatch: -1,
    gap: -2,
  },
  spike: {
    algo: "nw",
    a: "GCTATACATGTCTCTGGGAC",
    b: "GCTATAGTCTCTGGGACC",
    match: 2,
    mismatch: -1,
    gap: -2,
  },
  insulin: {
    algo: "nw",
    a: "TTCGTGAACCAACACCTGTG",
    b: "TTTGTGAAGCAGCACCTTTG",
    match: 2,
    mismatch: -1,
    gap: -2,
  },
};

function cleanDNA(s) {
  return s.toUpperCase().replace(/[^ATGCN]/g, "").slice(0, 24);
}

function computeAlignment(seqA, seqB, algo, match, mismatch, gap) {
  const m = seqA.length;
  const n = seqB.length;
  const dp = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(0));
  const tb = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(0)); // 0:stop, 1:diag, 2:up, 3:left
  const detail = Array.from({ length: m + 1 }, () => new Array(n + 1).fill(null));

  if (algo === "nw") {
    for (let i = 1; i <= m; i++) {
      dp[i][0] = i * gap;
      tb[i][0] = 2;
    }
    for (let j = 1; j <= n; j++) {
      dp[0][j] = j * gap;
      tb[0][j] = 3;
    }
  }

  let maxScore = 0;
  let maxPos = [0, 0];

  for (let i = 1; i <= m; i++) {
    for (let j = 1; j <= n; j++) {
      const isMatch = seqA[i - 1] === seqB[j - 1];
      const diag = dp[i - 1][j - 1] + (isMatch ? match : mismatch);
      const up = dp[i - 1][j] + gap;
      const left = dp[i][j - 1] + gap;

      let best = Math.max(diag, up, left);
      if (algo === "sw") best = Math.max(0, best);
      dp[i][j] = best;

      let dir = 0;
      if (algo === "sw" && best === 0) dir = 0;
      else if (best === diag) dir = 1;
      else if (best === up) dir = 2;
      else dir = 3;
      tb[i][j] = dir;

      detail[i][j] = {
        aChar: seqA[i - 1],
        bChar: seqB[j - 1],
        isMatch,
        diag,
        up,
        left,
        best,
        dir,
        prevDiag: dp[i - 1][j - 1],
        prevUp: dp[i - 1][j],
        prevLeft: dp[i][j - 1],
      };

      if (best > maxScore) {
        maxScore = best;
        maxPos = [i, j];
      }
    }
  }

  // Traceback
  let [i, j] = algo === "nw" ? [m, n] : maxPos;
  const alA = [];
  const alB = [];
  const path = [];

  if (algo === "nw" || maxScore > 0) {
    path.push([i, j]);
    while (algo === "nw" ? i > 0 || j > 0 : i > 0 && j > 0 && dp[i][j] > 0) {
      const dir = tb[i][j];
      if (dir === 1) {
        alA.push(seqA[i - 1]);
        alB.push(seqB[j - 1]);
        i--;
        j--;
      } else if (dir === 2) {
        alA.push(seqA[i - 1]);
        alB.push("-");
        i--;
      } else if (dir === 3) {
        alA.push("-");
        alB.push(seqB[j - 1]);
        j--;
      } else {
        break;
      }
      path.push([i, j]);
    }
  }

  alA.reverse();
  alB.reverse();
  path.reverse();

  let matches = 0;
  let gaps = 0;
  for (let k = 0; k < alA.length; k++) {
    if (alA[k] === "-" || alB[k] === "-") gaps++;
    else if (alA[k] === alB[k]) matches++;
  }

  return {
    algo,
    seqA,
    seqB,
    dp,
    tb,
    detail,
    path,
    alignedA: alA,
    alignedB: alB,
    score: algo === "nw" ? dp[m][n] : maxScore,
    identity: alA.length ? (matches / alA.length) * 100 : 0,
    gaps,
  };
}

export function initAlignmentLab() {
  let algo = "nw";
  let result = null;
  let animTimer = null;
  let selectedCell = null;

  const seqAInput = document.getElementById("seq-a-input");
  const seqBInput = document.getElementById("seq-b-input");
  const presetSel = document.getElementById("align-preset");
  const matchSlider = document.getElementById("score-match");
  const mismatchSlider = document.getElementById("score-mismatch");
  const gapSlider = document.getElementById("score-gap");
  const matchVal = document.getElementById("score-match-val");
  const mismatchVal = document.getElementById("score-mismatch-val");
  const gapVal = document.getElementById("score-gap-val");

  const scoreEl = document.getElementById("align-score");
  const identityEl = document.getElementById("align-identity");
  const lenEl = document.getElementById("align-len");
  const gapsEl = document.getElementById("align-gaps");
  const ribbonEl = document.getElementById("aligned-output");
  const tableEl = document.getElementById("dp-matrix");
  const inspectorEl = document.getElementById("cell-inspector");
  const coordsEl = document.getElementById("cell-coords");

  function stopAnim() {
    if (animTimer) {
      clearInterval(animTimer);
      animTimer = null;
    }
  }

  function inspectCell(i, j) {
    selectedCell = [i, j];
    coordsEl.textContent = `Cell (${i}, ${j})`;
    tableEl.querySelectorAll(".selected-cell").forEach((el) => el.classList.remove("selected-cell"));
    const cellEl = tableEl.querySelector(`td[data-r="${i}"][data-c="${j}"]`);
    if (cellEl) cellEl.classList.add("selected-cell");

    const d = result.detail[i][j];
    if (!d) {
      inspectorEl.innerHTML = `<strong>Boundary Cell (${i}, ${j})</strong><br/>Score = <span class="mono teal-txt">${result.dp[i][j]}</span> (${
        algo === "nw" ? "cumulative gap penalty from origin" : "zero floor for local alignment"
      }).`;
      return;
    }
    const mScore = parseInt(matchSlider.value, 10);
    const mmScore = parseInt(mismatchSlider.value, 10);
    const gScore = parseInt(gapSlider.value, 10);
    const subLabel = d.isMatch ? `Match (+${mScore})` : `Mismatch (${mmScore})`;

    inspectorEl.innerHTML = `
      <div>Comparing <strong>A[${i}] = ${d.aChar}</strong> vs <strong>B[${j}] = ${d.bChar}</strong> → <strong>${subLabel}</strong></div>
      <div class="recurrence-box">
        <div class="rec-row ${d.dir === 1 ? "winner" : ""}">
          <span>↖ Diag (${i - 1},${j - 1}) = ${d.prevDiag} ${d.isMatch ? `+ ${mScore}` : mmScore}</span>
          <strong>${d.diag}</strong>
        </div>
        <div class="rec-row ${d.dir === 2 ? "winner" : ""}">
          <span>↑ Up (${i - 1},${j}) = ${d.prevUp} ${gScore} (gap in B)</span>
          <strong>${d.up}</strong>
        </div>
        <div class="rec-row ${d.dir === 3 ? "winner" : ""}">
          <span>← Left (${i},${j - 1}) = ${d.prevLeft} ${gScore} (gap in A)</span>
          <strong>${d.left}</strong>
        </div>
        ${
          algo === "sw"
            ? `<div class="rec-row ${d.dir === 0 ? "winner" : ""}"><span>⏹ Zero floor (restart local)</span><strong>0</strong></div>`
            : ""
        }
      </div>
      <div class="small muted" style="margin-top:10px">Selected score: <strong class="teal-txt mono">${d.best}</strong></div>
    `;
  }

  function renderMatrix(pathLimit = Infinity) {
    const { seqA, seqB, dp, tb, path } = result;
    const m = seqA.length;
    const n = seqB.length;

    let minV = Infinity;
    let maxV = -Infinity;
    for (let i = 0; i <= m; i++) {
      for (let j = 0; j <= n; j++) {
        if (dp[i][j] < minV) minV = dp[i][j];
        if (dp[i][j] > maxV) maxV = dp[i][j];
      }
    }
    const span = Math.max(1, maxV - minV);

    const activeSet = new Set();
    const visiblePath = path.slice(0, Math.min(path.length, pathLimit));
    for (const [r, c] of visiblePath) activeSet.add(`${r},${c}`);

    const arrows = ["", "↖", "↑", "←"];
    let html = `<thead><tr><th></th><th>−</th>`;
    for (let j = 0; j < n; j++) html += `<th>${seqB[j]}</th>`;
    html += `</tr></thead><tbody>`;

    for (let i = 0; i <= m; i++) {
      html += `<tr><th>${i === 0 ? "−" : seqA[i - 1]}</th>`;
      for (let j = 0; j <= n; j++) {
        const val = dp[i][j];
        const norm = (val - minV) / span;
        const alpha = (0.04 + norm * 0.24).toFixed(3);
        const onPath = activeSet.has(`${i},${j}`);
        const arrow = arrows[tb[i][j]] || "";
        html += `<td class="dp-cell${onPath ? " on-path" : ""}" data-r="${i}" data-c="${j}" style="background:rgba(56,189,248,${alpha})"><span class="dp-arrow">${arrow}</span>${val}</td>`;
      }
      html += `</tr>`;
    }
    html += `</tbody>`;
    tableEl.innerHTML = html;

    tableEl.querySelectorAll(".dp-cell").forEach((td) => {
      td.addEventListener("click", () => {
        inspectCell(parseInt(td.dataset.r, 10), parseInt(td.dataset.c, 10));
      });
    });

    if (path.length > 0) {
      const [lr, lc] = selectedCell && selectedCell[0] <= m && selectedCell[1] <= n
        ? selectedCell
        : path[path.length - 1];
      inspectCell(lr, lc);
    }
  }

  function renderAlignedRibbon() {
    ribbonEl.innerHTML = "";
    const { alignedA, alignedB } = result;
    if (alignedA.length === 0) {
      ribbonEl.innerHTML = `<span class="muted">No positive-scoring local alignment found.</span>`;
      return;
    }
    for (let k = 0; k < alignedA.length; k++) {
      const ca = alignedA[k];
      const cb = alignedB[k];
      const isGap = ca === "-" || cb === "-";
      const isMatch = !isGap && ca === cb;
      const col = document.createElement("div");
      col.className = "align-col";
      col.innerHTML = `
        <span class="chip-base ${ca === "-" ? "base-gap" : "base-" + ca}">${ca}</span>
        <span class="align-mid ${isMatch ? "match" : isGap ? "" : "mismatch"}">${isMatch ? "|" : isGap ? " " : "×"}</span>
        <span class="chip-base ${cb === "-" ? "base-gap" : "base-" + cb}">${cb}</span>
      `;
      ribbonEl.appendChild(col);
    }
  }

  function recompute() {
    stopAnim();
    const a = cleanDNA(seqAInput.value) || "ACGT";
    const b = cleanDNA(seqBInput.value) || "ACGT";
    const m = parseInt(matchSlider.value, 10);
    const mm = parseInt(mismatchSlider.value, 10);
    const g = parseInt(gapSlider.value, 10);

    matchVal.textContent = `+${m}`;
    mismatchVal.textContent = String(mm);
    gapVal.textContent = String(g);

    result = computeAlignment(a, b, algo, m, mm, g);
    scoreEl.textContent = String(result.score);
    identityEl.textContent = `${result.identity.toFixed(1)}%`;
    lenEl.textContent = `${result.alignedA.length} bp`;
    gapsEl.textContent = String(result.gaps);
    selectedCell = null;

    renderAlignedRibbon();
    renderMatrix(Infinity);
  }

  document.querySelectorAll(".seg-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".seg-btn").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      algo = btn.dataset.algo;
      recompute();
    });
  });

  presetSel.addEventListener("change", () => {
    const p = PRESETS[presetSel.value];
    if (!p) return;
    algo = p.algo;
    document.querySelectorAll(".seg-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.algo === algo);
    });
    seqAInput.value = p.a;
    seqBInput.value = p.b;
    matchSlider.value = String(p.match);
    mismatchSlider.value = String(p.mismatch);
    gapSlider.value = String(p.gap);
    recompute();
  });

  [seqAInput, seqBInput, matchSlider, mismatchSlider, gapSlider].forEach((el) => {
    el.addEventListener("input", recompute);
  });

  document.getElementById("btn-animate-tb").addEventListener("click", () => {
    stopAnim();
    let step = 1;
    renderMatrix(step);
    animTimer = setInterval(() => {
      step++;
      renderMatrix(step);
      if (step >= result.path.length) stopAnim();
    }, 110);
  });

  recompute();
}
