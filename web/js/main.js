/**
 * BioLab Studio main entry point.
 */

import { initAlignmentLab } from "./alignment-ui.js";
import { initEpidemicLab } from "./epidemic-ui.js";
import { initGenomicsLab } from "./genomics-ui.js";

function activateTab(tabId) {
  document.querySelectorAll(".nav-tab").forEach((btn) => {
    const isTarget = btn.dataset.tab === tabId;
    btn.classList.toggle("active", isTarget);
    btn.setAttribute("aria-selected", String(isTarget));
  });
  document.querySelectorAll(".tab-panel").forEach((panel) => {
    panel.classList.toggle("active", panel.id === `tab-${tabId}`);
  });
}

document.addEventListener("DOMContentLoaded", () => {
  initAlignmentLab();
  initEpidemicLab();
  initGenomicsLab();

  document.querySelectorAll(".nav-tab").forEach((btn) => {
    btn.addEventListener("click", () => activateTab(btn.dataset.tab));
  });
});
