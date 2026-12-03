import {
  PRESETS,
  auditMmcifSnippet,
  compileToEngines,
  parseAf3,
  parseBoltz2Yaml,
  parseChai1,
  validateSpec,
} from "./verifier.js";

const $ = (sel) => document.querySelector(sel);

function escHtml(s) {
  return String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
}

function initWorkbench() {
  const presetStrip = $("#preset-strip");
  const modeSel = $("#wb-mode");
  const inputArea = $("#wb-input");
  const restraintsWrap = $("#wb-restraints-wrap");
  const restraintsArea = $("#wb-restraints");
  const captionEl = $("#wb-caption");
  const verdictEl = $("#wb-verdict");
  const summaryEl = $("#wb-summary");
  const findingsEl = $("#wb-findings");
  const compileBox = $("#wb-compile-box");
  const compileOut = $("#wb-compile-out");
  const tabBtns = document.querySelectorAll("#wb-compile-tabs .tab-btn");

  if (!presetStrip || !inputArea) return;

  let activePreset = "chai_trap";
  let activeCompileTab = "boltz2";
  let lastCompiled = null;

  function renderPresetButtons() {
    presetStrip.innerHTML = Object.entries(PRESETS)
      .map(
        ([key, p]) =>
          `<button type="button" class="preset-btn" data-preset="${key}" aria-pressed="${key === activePreset}">${escHtml(p.label)}</button>`
      )
      .join("");
    presetStrip.querySelectorAll(".preset-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        activePreset = btn.dataset.preset;
        loadPreset(activePreset);
      });
    });
  }

  function loadPreset(key) {
    const p = PRESETS[key];
    if (!p) return;
    modeSel.value = p.mode;
    inputArea.value = p.input;
    restraintsArea.value = p.restraints || "";
    captionEl.textContent = p.caption;
    restraintsWrap.hidden = p.mode !== "chai1";
    renderPresetButtons();
    runAudit();
  }

  function runAudit() {
    const mode = modeSel.value;
    restraintsWrap.hidden = mode !== "chai1";
    const text = inputArea.value;
    let result;
    lastCompiled = null;

    if (mode === "mmcif") {
      result = auditMmcifSnippet(text);
      const s = result.summary;
      summaryEl.textContent = `Entities: ${s.polymer_entities} | ASU chains: ${s.asu_chains} | Assembly 1: ${s.assembly1_chains ?? "n/a"} | Unmodelled: ${s.unmodelled_residues} | Clashes: ${s.clashes}`;
      compileBox.hidden = true;
    } else {
      let parsed;
      if (mode === "chai1") parsed = parseChai1(text, restraintsArea.value);
      else if (mode === "af3") parsed = parseAf3(text);
      else parsed = parseBoltz2Yaml(text);
      result = validateSpec(parsed.spec, parsed.issues);
      summaryEl.textContent = `Entities: ${result.spec.entities.length} | Restraints: ${result.spec.restraints.length} | Issues: ${result.issues.length}`;
      if (result.spec.entities.length > 0) {
        lastCompiled = compileToEngines(result.spec);
        compileBox.hidden = false;
        compileOut.textContent = lastCompiled[activeCompileTab] || "";
      } else {
        compileBox.hidden = true;
      }
    }

    const errors = result.issues.filter((i) => i.severity === "error").length;
    const warnings = result.issues.filter((i) => i.severity === "warning").length;
    if (errors > 0) {
      verdictEl.className = "status-pill status-fail";
      verdictEl.textContent = `Blocked (${errors} error${errors > 1 ? "s" : ""}${warnings ? `, ${warnings} warning${warnings > 1 ? "s" : ""}` : ""})`;
    } else if (warnings > 0) {
      verdictEl.className = "status-pill status-warn";
      verdictEl.textContent = `Pass with ${warnings} warning${warnings > 1 ? "s" : ""}`;
    } else {
      verdictEl.className = "status-pill status-pass";
      verdictEl.textContent = "Verified clean";
    }

    if (result.issues.length === 0) {
      findingsEl.innerHTML = `<li class="finding"><div class="finding-head"><strong>No traps detected.</strong></div><div>Input passes sequence, chemistry, restraint, and coordinate integrity checks.</div></li>`;
    } else {
      findingsEl.innerHTML = result.issues
        .map(
          (i) => `<li class="finding sev-${escHtml(i.severity)}">
            <div class="finding-head">
              <strong>${escHtml(i.severity.toUpperCase())}</strong>
              <code>${escHtml(i.code)}</code>
              ${i.location ? `<code>${escHtml(i.location)}</code>` : ""}
            </div>
            <div>${escHtml(i.message)}</div>
          </li>`
        )
        .join("");
    }
  }

  tabBtns.forEach((btn) => {
    btn.addEventListener("click", () => {
      activeCompileTab = btn.dataset.engine;
      tabBtns.forEach((b) => b.setAttribute("aria-selected", String(b === btn)));
      if (lastCompiled) compileOut.textContent = lastCompiled[activeCompileTab] || "";
    });
  });

  modeSel.addEventListener("change", () => {
    restraintsWrap.hidden = modeSel.value !== "chai1";
    captionEl.textContent = "Custom input mode — edit directly to re-run verification live.";
    runAudit();
  });
  inputArea.addEventListener("input", runAudit);
  restraintsArea.addEventListener("input", runAudit);

  loadPreset("chai_trap");
}

async function initEvalExplorer() {
  const container = $("#eval-explorer");
  if (!container) return;
  let data;
  try {
    const res = await fetch("./data/eval-v3.json", { cache: "no-store" });
    data = await res.json();
  } catch (err) {
    container.innerHTML = `<p>Could not load Eval v3 dataset (${escHtml(err.message)}).</p>`;
    return;
  }

  const switchEl = $("#model-switch");
  const tableBody = $("#eval-summary-body");
  const compareNote = $("#eval-compare-note");
  const familyGrid = $("#eval-family-grid");
  const txTabs = $("#tx-tabs");
  const txQuestion = $("#tx-question");
  const txGrid = $("#tx-grid");

  const modelKeys = Object.keys(data.models);
  let activeModel = modelKeys[0];
  let activeTxIdx = 0;

  function pct(v) {
    return v == null ? "–" : `${Math.round(v * 1000) / 10}%`;
  }

  function renderModel() {
    const m = data.models[activeModel];
    switchEl.innerHTML = modelKeys
      .map(
        (k) =>
          `<button type="button" data-model="${k}" aria-pressed="${k === activeModel}">${escHtml(data.models[k].label)}</button>`
      )
      .join("");
    switchEl.querySelectorAll("button").forEach((b) => {
      b.addEventListener("click", () => {
        activeModel = b.dataset.model;
        renderModel();
      });
    });

    tableBody.innerHTML = m.arms
      .map(
        (a) => `<tr>
          <td><strong>${escHtml(a.label)}</strong></td>
          <td class="num">${pct(a.accuracy_answerable)} (${a.answerable_correct}/${a.answerable})</td>
          <td class="num">${pct(a.false_premise_caught)} (${a.traps_caught}/${a.planted})</td>
          <td class="num">${pct(a.false_alarms)}</td>
          <td class="num">${a.grounded_rate == null ? "–" : pct(a.grounded_rate)}</td>
          <td class="num">${a.mean_tool_calls.toFixed(2)}</td>
          <td class="num">${a.mean_seconds.toFixed(1)}s</td>
          <td class="num">$${a.cost_usd.toFixed(2)} ($${a.cost_per_item_usd.toFixed(4)}/q)</td>
        </tr>`
      )
      .join("");

    compareNote.textContent = m.comparison_note;

    const armMap = Object.fromEntries(m.arms.map((a) => [a.arm, a]));
    const families = Object.keys(armMap.tools.by_family).sort();
    familyGrid.innerHTML = families
      .map((fam) => {
        const t = armMap.tools.by_family[fam] ?? 0;
        const n = armMap.naive_tools.by_family[fam] ?? 0;
        const c = armMap.closed_book.by_family[fam] ?? 0;
        const isTrap = fam.startsWith("false_premise.");
        const cleanName = fam.replace(/^false_premise\./, "trap: ").replace(/_/g, " ");
        return `<div class="slider-row">
          <div class="slider-top">
            <span class="slider-name">${escHtml(cleanName)}</span>
            <span style="color:var(--ink-muted)">${isTrap ? "planted trap" : "answerable"}</span>
          </div>
          <div class="slider-bars">
            <div class="bar-line"><span>proteinground</span><div class="bar-track"><div class="bar-fill bar-tools" style="width:${t * 100}%"></div></div><span class="num">${Math.round(t * 100)}%</span></div>
            <div class="bar-line"><span>raw APIs</span><div class="bar-track"><div class="bar-fill bar-naive" style="width:${n * 100}%"></div></div><span class="num">${Math.round(n * 100)}%</span></div>
            <div class="bar-line"><span>closed book</span><div class="bar-track"><div class="bar-fill bar-closed" style="width:${c * 100}%"></div></div><span class="num">${Math.round(c * 100)}%</span></div>
          </div>
        </div>`;
      })
      .join("");

    renderTranscripts(m.transcripts);
  }

  function renderTranscripts(txs) {
    if (!txs || !txs.length) return;
    if (activeTxIdx >= txs.length) activeTxIdx = 0;
    txTabs.innerHTML = txs
      .map(
        (t, idx) =>
          `<button type="button" class="tab-btn" data-idx="${idx}" aria-selected="${idx === activeTxIdx}">${escHtml(t.short_label)}</button>`
      )
      .join("");
    txTabs.querySelectorAll("button").forEach((b) => {
      b.addEventListener("click", () => {
        activeTxIdx = parseInt(b.dataset.idx, 10);
        renderTranscripts(txs);
      });
    });

    const tx = txs[activeTxIdx];
    txQuestion.innerHTML = `<strong>${escHtml(tx.id)}</strong> (${escHtml(tx.family)}): ${escHtml(tx.question)}`;
    const armsOrder = [
      ["tools", "proteinground v0.3"],
      ["naive_tools", "Raw API baseline"],
      ["closed_book", "Closed book"],
    ];
    txGrid.innerHTML = armsOrder
      .map(([k, title]) => {
        const entry = tx.arms[k];
        const ok = entry.outcome === "correct";
        const pillClass = ok ? "status-pass" : "status-fail";
        const pillText = entry.outcome === "accepted_false_premise" ? "Accepted trap" : ok ? "Correct" : "Wrong";
        return `<div class="transcript-col">
          <div class="transcript-meta">
            <span>${escHtml(title)}</span>
            <span class="status-pill ${pillClass}">${pillText}</span>
          </div>
          <div><code>${escHtml(entry.tools_summary)}</code></div>
          <div style="margin-top:0.45rem;"><strong>Answer:</strong> <code>${escHtml(entry.answer || "(false premise flagged)")}</code></div>
          <p class="transcript-quote">${escHtml(entry.explanation || "")}</p>
        </div>`;
      })
      .join("");
  }

  renderModel();
}

document.addEventListener("DOMContentLoaded", () => {
  initWorkbench();
  initEvalExplorer();
});
