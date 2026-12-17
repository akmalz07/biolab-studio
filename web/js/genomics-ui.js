/**
 * Interactive Gene, Point Mutation & Protein Folding Explorer.
 * Central Dogma (DNA -> Complement -> mRNA -> Amino Acids), Variant Impact,
 * Kyte-Doolittle Hydropathy Canvas & 2D Hydrophobic-Polar Folding Preview.
 */

const CODON_TABLE = {
  UUU: "F", UUC: "F", UUA: "L", UUG: "L", CUU: "L", CUC: "L", CUA: "L", CUG: "L",
  AUU: "I", AUC: "I", AUA: "I", AUG: "M", GUU: "V", GUC: "V", GUA: "V", GUG: "V",
  UCU: "S", UCC: "S", UCA: "S", UCG: "S", CCU: "P", CCC: "P", CCA: "P", CCG: "P",
  ACU: "T", ACC: "T", ACA: "T", ACG: "T", GCU: "A", GCC: "A", GCA: "A", GCG: "A",
  UAU: "Y", UAC: "Y", UAA: "*", UAG: "*", CAU: "H", CAC: "H", CAA: "Q", CAG: "Q",
  AAU: "N", AAC: "N", AAA: "K", AAG: "K", GAU: "D", GAC: "D", GAA: "E", GAG: "E",
  UGU: "C", UGC: "C", UGA: "*", UGG: "W", CGU: "R", CGC: "R", CGA: "R", CGG: "R",
  AGU: "S", AGC: "S", AGA: "R", AGG: "R", GGU: "G", GGC: "G", GGA: "G", GGG: "G",
};

const AA_INFO = {
  A: { name: "Ala", cls: "hydrophobic", kd: 1.8, mw: 89.1, color: "#fbbf24" },
  V: { name: "Val", cls: "hydrophobic", kd: 4.2, mw: 117.1, color: "#fbbf24" },
  I: { name: "Ile", cls: "hydrophobic", kd: 4.5, mw: 131.2, color: "#fbbf24" },
  L: { name: "Leu", cls: "hydrophobic", kd: 3.8, mw: 131.2, color: "#fbbf24" },
  M: { name: "Met", cls: "hydrophobic", kd: 1.9, mw: 149.2, color: "#fbbf24" },
  F: { name: "Phe", cls: "aromatic", kd: 2.8, mw: 165.2, color: "#34d399" },
  W: { name: "Trp", cls: "aromatic", kd: -0.9, mw: 204.2, color: "#34d399" },
  Y: { name: "Tyr", cls: "aromatic", kd: -1.3, mw: 181.2, color: "#34d399" },
  S: { name: "Ser", cls: "polar", kd: -0.8, mw: 105.1, color: "#38bdf8" },
  T: { name: "Thr", cls: "polar", kd: -0.7, mw: 119.1, color: "#38bdf8" },
  N: { name: "Asn", cls: "polar", kd: -3.5, mw: 132.1, color: "#38bdf8" },
  Q: { name: "Gln", cls: "polar", kd: -3.5, mw: 146.2, color: "#38bdf8" },
  C: { name: "Cys", cls: "special", kd: 2.5, mw: 121.2, color: "#94a3b8" },
  G: { name: "Gly", cls: "special", kd: -0.4, mw: 75.1, color: "#94a3b8" },
  P: { name: "Pro", cls: "special", kd: -1.6, mw: 115.1, color: "#94a3b8" },
  D: { name: "Asp", cls: "acidic", kd: -3.5, mw: 133.1, color: "#fb7185" },
  E: { name: "Glu", cls: "acidic", kd: -3.5, mw: 147.1, color: "#fb7185" },
  K: { name: "Lys", cls: "basic", kd: -3.9, mw: 146.2, color: "#a78bfa" },
  R: { name: "Arg", cls: "basic", kd: -4.5, mw: 174.2, color: "#a78bfa" },
  H: { name: "His", cls: "basic", kd: -3.2, mw: 155.2, color: "#a78bfa" },
  "*": { name: "STOP", cls: "stop", kd: 0, mw: 0, color: "#ef4444" },
};

const GENE_PRESETS = {
  hbb: {
    name: "HBB — Human Beta-Globin (N-terminus)",
    desc: "Classic clinical locus: a single A→T transversion at base 20 (GAG→GTG) converts charged Acidic Glu (E) into Hydrophobic Val (V), causing Hemoglobin S polymerization (Sickle-Cell Anemia).",
    wt: "ATGGTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTG",
    clinicalIndex: 19,
    clinicalBase: "T",
    clinicalLabel: "Sickle-Cell Variant (Glu7Val, GAG→GUG)",
  },
  tp53: {
    name: "TP53 — Tumor Suppressor DNA-Binding Domain",
    desc: "One of the most frequent somatic cancer hotspots: a G→A transition at Arg (CGC→CAC) replaces Basic Arginine with Histidine (R175H), destabilizing p53 zinc binding.",
    wt: "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGT",
    clinicalIndex: 28,
    clinicalBase: "A",
    clinicalLabel: "TP53 Hotspot Variant (Val→Ile / Arg→His model)",
  },
  ins: {
    name: "INS — Human Insulin B-Chain Motif",
    desc: "Conserved hormone peptide essential for glucose regulation; features alternating hydrophobic core residues and charged surface residues.",
    wt: "ATGTTCGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCT",
    clinicalIndex: 12,
    clinicalBase: "T",
    clinicalLabel: "Premature Nonsense Stop (CAA→UAA)",
  },
  gfp: {
    name: "GFP — Green Fluorescent Protein Chromophore",
    desc: "Contains the famous Ser-Tyr-Gly (SYG) tripeptide autocatalytic chromophore responsible for green bioluminescence.",
    wt: "ATGACCTTCTCCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGAC",
    clinicalIndex: 13,
    clinicalBase: "C",
    clinicalLabel: "Blue-Shifted Chromophore Variant (Tyr→His)",
  },
};

const BASES = ["A", "T", "G", "C"];
const COMP = { A: "T", T: "A", G: "C", C: "G" };

export function initGenomicsLab() {
  let presetKey = "hbb";
  let wtSeq = GENE_PRESETS.hbb.wt;
  let curSeq = wtSeq.split("");

  const presetSel = document.getElementById("gene-preset");
  const ribbonEl = document.getElementById("codon-ribbon");
  const descEl = document.getElementById("gene-description");
  const gcEl = document.getElementById("gene-gc");
  const tmEl = document.getElementById("gene-tm");
  const mwEl = document.getElementById("gene-mw");

  const bannerEl = document.getElementById("variant-banner");
  const badgeEl = document.getElementById("variant-badge");
  const titleEl = document.getElementById("variant-title");
  const detailEl = document.getElementById("variant-detail");

  const winSlider = document.getElementById("kd-window");
  const winVal = document.getElementById("kd-win-val");
  const hydroCanvas = document.getElementById("hydropathy-canvas");
  const hydroCtx = hydroCanvas.getContext("2d");
  const foldCanvas = document.getElementById("folding-canvas");
  const foldCtx = foldCanvas.getContext("2d");

  function computeMetrics(seqStr, protein) {
    const gc = [...seqStr].filter((c) => c === "G" || c === "C").length;
    const gcPct = (100 * gc) / seqStr.length;
    const tm = 64.9 + (41 * (gc - 16.4)) / seqStr.length;
    const residues = [...protein].filter((r) => r !== "*" && AA_INFO[r]);
    const mw =
      residues.length > 0
        ? (residues.reduce((s, r) => s + AA_INFO[r].mw, 0) - 18.015 * (residues.length - 1)) / 1000
        : 0;
    return { gcPct, tm, mw };
  }

  function drawHydropathy(protein) {
    const w = hydroCanvas.width;
    const h = hydroCanvas.height;
    const ctx = hydroCtx;
    ctx.clearRect(0, 0, w, h);

    const residues = [...protein].filter((r) => r !== "*" && AA_INFO[r]);
    const win = parseInt(winSlider.value, 10);
    winVal.textContent = String(win);

    const padL = 44;
    const padR = 16;
    const padT = 18;
    const padB = 34;
    const pw = w - padL - padR;
    const ph = h - padT - padB;
    const midY = padT + ph / 2;

    // Horizontal grid (-4.5 to +4.5)
    ctx.strokeStyle = "rgba(148, 163, 184, 0.14)";
    ctx.fillStyle = "#8faab8";
    ctx.font = '500 10px "JetBrains Mono", monospace';
    ctx.textAlign = "right";
    for (const val of [4, 2, 0, -2, -4]) {
      const y = padT + ((4.5 - val) / 9) * ph;
      ctx.beginPath();
      ctx.moveTo(padL, y);
      ctx.lineTo(w - padR, y);
      ctx.stroke();
      ctx.fillText(val > 0 ? `+${val}` : String(val), padL - 6, y + 3);
    }

    // Zero baseline
    ctx.strokeStyle = "rgba(255,255,255,0.28)";
    ctx.beginPath();
    ctx.moveTo(padL, midY);
    ctx.lineTo(w - padR, midY);
    ctx.stroke();

    if (residues.length === 0) return;

    const half = Math.floor(win / 2);
    const prof = residues.map((_, i) => {
      const lo = Math.max(0, i - half);
      const hi = Math.min(residues.length, i + half + 1);
      let s = 0;
      for (let k = lo; k < hi; k++) s += AA_INFO[residues[k]].kd;
      return s / (hi - lo);
    });

    const stepX = residues.length > 1 ? pw / (residues.length - 1) : pw;

    // Shaded positive/negative bars & line
    for (let i = 0; i < prof.length; i++) {
      const x = padL + i * stepX;
      const y = padT + ((4.5 - prof[i]) / 9) * ph;
      ctx.fillStyle = prof[i] >= 0 ? "rgba(251, 191, 36, 0.28)" : "rgba(56, 189, 248, 0.25)";
      const barW = Math.max(8, stepX * 0.55);
      ctx.fillRect(x - barW / 2, Math.min(y, midY), barW, Math.abs(y - midY));
    }

    ctx.beginPath();
    for (let i = 0; i < prof.length; i++) {
      const x = padL + i * stepX;
      const y = padT + ((4.5 - prof[i]) / 9) * ph;
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = "#2dd4bf";
    ctx.lineWidth = 2.4;
    ctx.stroke();

    // Residue labels on X axis
    ctx.textAlign = "center";
    for (let i = 0; i < residues.length; i++) {
      const x = padL + i * stepX;
      const y = padT + ((4.5 - prof[i]) / 9) * ph;
      ctx.fillStyle = AA_INFO[residues[i]].color;
      ctx.beginPath();
      ctx.arc(x, y, 4.2, 0, Math.PI * 2);
      ctx.fill();
      ctx.fillStyle = "#cbd5e1";
      ctx.fillText(residues[i], x, h - 10);
    }
  }

  function drawFoldingPreview(protein, mutatedCodonSet) {
    const w = foldCanvas.width;
    const h = foldCanvas.height;
    const ctx = foldCtx;
    ctx.clearRect(0, 0, w, h);

    const residues = [...protein].filter((r) => r !== "*" && AA_INFO[r]);
    if (residues.length === 0) {
      ctx.fillStyle = "#fb7185";
      ctx.font = '600 13px "Inter", sans-serif';
      ctx.textAlign = "center";
      ctx.fillText("Translation halted immediately at STOP codon.", w / 2, h / 2);
      return;
    }

    // Hydrophobic-Polar spiral layout: hydrophobic residues pull inward toward core; polar/charged push outward
    const cx = w / 2;
    const cy = h / 2;
    const pts = residues.map((aa, i) => {
      const info = AA_INFO[aa];
      const frac = i / Math.max(1, residues.length - 1);
      const angle = frac * Math.PI * 3.1 - Math.PI * 0.75;
      const baseR = 46 + frac * 68;
      const hydroPull = info.kd > 0 ? -info.kd * 5.8 : -info.kd * 4.5;
      const r = Math.max(22, Math.min(118, baseR + hydroPull));
      return {
        aa,
        info,
        idx: i,
        x: cx + Math.cos(angle) * r * 1.45,
        y: cy + Math.sin(angle) * r * 0.92,
      };
    });

    // Subtle hydrophobic core halo
    const grad = ctx.createRadialGradient(cx, cy, 8, cx, cy, 85);
    grad.addColorStop(0, "rgba(251, 191, 36, 0.14)");
    grad.addColorStop(1, "rgba(251, 191, 36, 0)");
    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.arc(cx, cy, 85, 0, Math.PI * 2);
    ctx.fill();

    // Peptide backbone
    ctx.strokeStyle = "rgba(148, 163, 184, 0.55)";
    ctx.lineWidth = 3;
    ctx.beginPath();
    pts.forEach((p, idx) => {
      if (idx === 0) ctx.moveTo(p.x, p.y);
      else ctx.lineTo(p.x, p.y);
    });
    ctx.stroke();

    // Residue beads
    for (const p of pts) {
      const isMut = mutatedCodonSet.has(p.idx);
      ctx.beginPath();
      ctx.arc(p.x, p.y, isMut ? 15 : 12, 0, Math.PI * 2);
      ctx.fillStyle = "#0a1620";
      ctx.fill();
      ctx.strokeStyle = isMut ? "#ffffff" : p.info.color;
      ctx.lineWidth = isMut ? 3 : 2.2;
      ctx.stroke();

      ctx.fillStyle = p.info.color;
      ctx.font = '700 11px "JetBrains Mono", monospace';
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(p.aa, p.x, p.y);
    }

    ctx.fillStyle = "#8faab8";
    ctx.font = '500 10px "Inter", sans-serif';
    ctx.textAlign = "left";
    ctx.fillText("N-term", pts[0].x - 24, pts[0].y - 18);
    ctx.fillText("C-term", pts[pts.length - 1].x + 12, pts[pts.length - 1].y + 18);
  }

  function render() {
    const seqStr = curSeq.join("");
    const numCodons = Math.floor(seqStr.length / 3);
    ribbonEl.innerHTML = "";

    let protein = "";
    let stopped = false;
    const changes = [];
    const mutatedCodons = new Set();

    for (let c = 0; c < numCodons; c++) {
      const i0 = c * 3;
      const wtCodon = wtSeq.slice(i0, i0 + 3).replace(/T/g, "U");
      const curDNA = seqStr.slice(i0, i0 + 3);
      const curRNA = curDNA.replace(/T/g, "U");
      const wtAA = CODON_TABLE[wtCodon] || "?";
      const curAA = CODON_TABLE[curRNA] || "?";

      const isCodonMut = wtCodon !== curRNA;
      if (isCodonMut) {
        mutatedCodons.add(c);
        let impact = "Silent (Synonymous)";
        if (curAA === "*" && wtAA !== "*") impact = "Nonsense (Premature Stop)";
        else if (curAA !== wtAA) impact = "Missense";
        changes.push({ pos: c + 1, wtCodon, curRNA, wtAA, curAA, impact });
      }

      if (!stopped) {
        if (curAA === "*") stopped = true;
        else protein += curAA;
      }

      const info = AA_INFO[curAA] || AA_INFO["*"];
      const card = document.createElement("div");
      card.className = `codon-group${isCodonMut ? " mutated" : ""}${stopped && curAA !== "*" ? " stopped" : ""}`;

      const baseButtons = [0, 1, 2]
        .map((off) => {
          const idx = i0 + off;
          const b = curSeq[idx];
          const mutMark = b !== wtSeq[idx] ? " is-mut" : "";
          return `<button class="dna-btn base-${b}${mutMark}" data-idx="${idx}" title="Click to mutate base #${idx + 1} (WT: ${wtSeq[idx]})">${b}</button>`;
        })
        .join("");

      const compStr = [...curDNA].map((b) => COMP[b]).join("");
      card.innerHTML = `
        <span class="codon-idx">#${c + 1}</span>
        <div class="base-row">${baseButtons}</div>
        <div class="comp-row">${compStr}</div>
        <div class="rna-row">${curRNA}</div>
        <div class="aa-pill aa-${info.cls}">${info.name} (${curAA})</div>
      `;
      ribbonEl.appendChild(card);
    }

    ribbonEl.querySelectorAll(".dna-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const idx = parseInt(btn.dataset.idx, 10);
        const next = BASES[(BASES.indexOf(curSeq[idx]) + 1) % BASES.length];
        curSeq[idx] = next;
        render();
      });
    });

    // Variant classification banner
    bannerEl.className = "card variant-banner-card";
    if (changes.length === 0) {
      badgeEl.className = "badge emerald";
      badgeEl.textContent = "WILD-TYPE";
      titleEl.textContent = `${GENE_PRESETS[presetKey].name} — Reference Sequence`;
      detailEl.textContent = "Click any nucleotide tile below (or click 'Toggle Clinical Mutation') to introduce a point mutation.";
    } else {
      const worst = changes.find((x) => x.impact.startsWith("Nonsense"))
        || changes.find((x) => x.impact === "Missense")
        || changes[0];
      if (worst.impact.startsWith("Nonsense")) {
        bannerEl.classList.add("nonsense");
        badgeEl.className = "badge rose";
        badgeEl.textContent = "NONSENSE MUTATION";
      } else if (worst.impact === "Missense") {
        bannerEl.classList.add("missense");
        badgeEl.className = "badge amber";
        badgeEl.textContent = "MISSENSE MUTATION";
      } else {
        bannerEl.classList.add("silent");
        badgeEl.className = "badge teal";
        badgeEl.textContent = "SILENT (SYNONYMOUS)";
      }
      titleEl.textContent = `${changes.length} codon change${changes.length > 1 ? "s" : ""} detected — Primary impact: ${worst.impact}`;
      detailEl.innerHTML = changes
        .map((ch) => {
          const i1 = AA_INFO[ch.wtAA];
          const i2 = AA_INFO[ch.curAA];
          return `Codon #${ch.pos}: <strong>${ch.wtCodon}→${ch.curRNA}</strong> (${i1.name}/${i1.cls} → ${i2.name}/${i2.cls}, <em>${ch.impact}</em>)`;
        })
        .join(" &nbsp;|&nbsp; ");
    }

    const m = computeMetrics(seqStr, protein);
    gcEl.textContent = `${m.gcPct.toFixed(1)}%`;
    tmEl.textContent = `${m.tm.toFixed(1)}°C`;
    mwEl.textContent = `${m.mw.toFixed(2)} kDa`;
    descEl.textContent = GENE_PRESETS[presetKey].desc;

    drawHydropathy(protein);
    drawFoldingPreview(protein, mutatedCodons);
  }

  presetSel.addEventListener("change", () => {
    presetKey = presetSel.value;
    wtSeq = GENE_PRESETS[presetKey].wt;
    curSeq = wtSeq.split("");
    render();
  });

  document.getElementById("btn-apply-clinical-mut").addEventListener("click", () => {
    const pr = GENE_PRESETS[presetKey];
    if (curSeq[pr.clinicalIndex] === pr.clinicalBase) {
      curSeq = wtSeq.split("");
    } else {
      curSeq = wtSeq.split("");
      curSeq[pr.clinicalIndex] = pr.clinicalBase;
    }
    render();
  });

  document.getElementById("btn-reset-gene").addEventListener("click", () => {
    curSeq = wtSeq.split("");
    render();
  });

  winSlider.addEventListener("input", render);

  render();
}
