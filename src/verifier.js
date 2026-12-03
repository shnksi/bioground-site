/**
 * Client-side Bio-AI Pre-Flight Linter, Cross-Engine Compiler & mmCIF Trap Inspector.
 * Runs 100% locally in the browser with zero external backend dependencies.
 */

const AA_STD = new Set("ACDEFGHIKLMNPQRSTVWY".split(""));
const DNA_STD = new Set("ACGTN".split(""));
const RNA_STD = new Set("ACGUN".split(""));

const PTM_PARENTS = {
  TPO: "T",
  SEP: "S",
  PTR: "Y",
  MSE: "M",
  CSO: "C",
  CME: "C",
  MLY: "K",
  ALY: "K",
  HYP: "P",
  KCX: "K",
};

const MOD_RESIDUES = new Set(Object.keys(PTM_PARENTS));

function chainLetter(index) {
  const alpha = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
  if (index < 26) return alpha[index];
  return alpha[Math.floor(index / 26) - 1] + alpha[index % 26];
}

function checkSmiles(smiles, location) {
  const issues = [];
  const s = (smiles || "").trim();
  if (!s) {
    issues.push({ severity: "error", code: "EMPTY_SMILES", location, message: "Ligand SMILES string is empty." });
    return issues;
  }
  if (/\s/.test(s)) {
    issues.push({ severity: "error", code: "INVALID_SMILES_WHITESPACE", location, message: "SMILES contains internal whitespace." });
  }
  // Balanced parentheses and brackets
  let paren = 0;
  let bracket = 0;
  for (const ch of s) {
    if (ch === "(") paren++;
    else if (ch === ")") paren--;
    else if (ch === "[") bracket++;
    else if (ch === "]") bracket--;
    if (paren < 0 || bracket < 0) break;
  }
  if (paren !== 0 || bracket !== 0) {
    issues.push({ severity: "error", code: "INVALID_SMILES_SYNTAX", location, message: "Unbalanced parentheses or brackets in SMILES." });
  }
  // Pentavalent neutral carbon pattern heuristic (e.g., C(C)(C)(C)(C)C)
  if (/C\([^)]+\)\([^)]+\)\([^)]+\)\([^)]+\)/.test(s)) {
    issues.push({ severity: "error", code: "INVALID_SMILES_VALENCE", location, message: "Explicit carbon valence exceeds 4 (pentavalent carbon)." });
  }
  // Ring closure parity check (outside brackets)
  const stripped = s.replace(/\[[^\]]*\]/g, "");
  const rings = {};
  for (const m of stripped.matchAll(/%\d\d|\d/g)) {
    rings[m[0]] = (rings[m[0]] || 0) + 1;
  }
  for (const [r, cnt] of Object.entries(rings)) {
    if (cnt % 2 !== 0) {
      issues.push({ severity: "error", code: "UNCLOSED_SMILES_RING", location, message: `Unclosed SMILES ring index '${r}'.` });
    }
  }
  // Multi-fragment counterion / salt warning
  const frags = s.split(".").filter(Boolean);
  if (frags.length > 1) {
    issues.push({
      severity: "warning",
      code: "MULTI_FRAGMENT_SMILES",
      location,
      message: `Ligand SMILES contains ${frags.length} disconnected fragments (${frags.join(" . ")}). Strip salts/counterions before co-folding.`,
    });
  }
  // Unassigned stereocenter hint (e.g., CC(O)C(=O)O without @)
  if (!s.includes("@") && /[CN]\([^)]+\)[^=]/.test(s) && s.length < 40 && s.includes("(O)")) {
    issues.push({
      severity: "warning",
      code: "UNDEFINED_STEREOCENTERS",
      location,
      message: "Potential tetrahedral stereocenter lacks @ / @@ specification; engines will pick an arbitrary enantiomer.",
    });
  }
  return issues;
}

function stripInlineMods(seq) {
  const mods = [];
  let clean = "";
  let i = 0;
  while (i < seq.length) {
    if (seq[i] === "(") {
      const end = seq.indexOf(")", i);
      if (end > i) {
        const ccd = seq.slice(i + 1, end).toUpperCase();
        const parent = PTM_PARENTS[ccd] || "X";
        clean += parent;
        mods.push({ position: clean.length, ccd });
        i = end + 1;
        continue;
      }
    }
    clean += seq[i];
    i++;
  }
  return { clean, mods };
}

export function parseChai1(fastaText, restraintsText = "") {
  const issues = [];
  const entities = [];
  const lines = fastaText.replace(/\r/g, "").split("\n");
  let cur = null;
  let seqLines = [];

  const flush = () => {
    if (!cur) return;
    const raw = seqLines.join("").trim();
    const expectedChain = chainLetter(entities.length);
    if (cur.rawName && cur.rawName !== expectedChain && cur.rawName.length <= 4 && !/^[A-Z]$/.test(cur.rawName)) {
      // keep rawName tracked
    }
    const entity = {
      chain_id: expectedChain,
      raw_header_id: cur.rawName,
      kind: cur.kind,
      sequence: cur.kind !== "ligand" ? raw : null,
      smiles: cur.kind === "ligand" ? raw : null,
      modifications: [],
    };
    if (entity.sequence && entity.kind === "protein" && entity.sequence.includes("(")) {
      const parsed = stripInlineMods(entity.sequence);
      entity.sequence = parsed.clean;
      entity.modifications = parsed.mods;
    }
    entities.push(entity);
  };

  for (const line of lines) {
    const trimmed = line.trim();
    if (!trimmed) continue;
    if (trimmed.startsWith(">")) {
      flush();
      const header = trimmed.slice(1);
      const parts = header.split("|");
      const kind = (parts[0] || "protein").trim().toLowerCase();
      const rawName = (parts[1] || "").trim();
      cur = { kind, rawName };
      seqLines = [];
    } else {
      seqLines.push(trimmed);
    }
  }
  flush();

  const restraints = [];
  const rLines = restraintsText.replace(/\r/g, "").split("\n").filter((l) => l.trim());
  if (rLines.length > 1) {
    const headers = rLines[0].split(",").map((h) => h.trim());
    for (let idx = 1; idx < rLines.length; idx++) {
      const cols = rLines[idx].split(",").map((c) => c.trim());
      const row = {};
      headers.forEach((h, i) => {
        row[h] = cols[i] ?? "";
      });
      const chainA = row.chainA || "";
      const chainB = row.chainB || "";
      const expectedIds = new Set(entities.map((e) => e.chain_id));
      const rawMap = new Map(entities.map((e) => [e.raw_header_id, e.chain_id]));

      for (const [col, cid] of [["chainA", chainA], ["chainB", chainB]]) {
        if (cid && !expectedIds.has(cid)) {
          if (rawMap.has(cid)) {
            issues.push({
              severity: "error",
              code: "CHAIN_ID_NOT_SEQUENTIAL",
              location: `restraints[${idx}].${col}`,
              message: `Chai-1 ignores FASTA names ('${cid}') and assigns sequential IDs (A, B, C...). Use '${rawMap.get(cid)}' or Chai-1 will silently drop this restraint.`,
            });
          } else {
            issues.push({
              severity: "error",
              code: "UNKNOWN_RESTRAINT_CHAIN",
              location: `restraints[${idx}].${col}`,
              message: `Chain '${cid}' does not match any sequential FASTA chain (${[...expectedIds].join(", ")}).`,
            });
          }
        }
      }

      const parseResIdx = (val) => {
        if (!val) return { letter: null, pos: null, atom: null };
        const [resPart, atom] = val.split("@");
        const m = resPart.match(/^([A-Za-z])(\d+)$/);
        if (m) return { letter: m[1].toUpperCase(), pos: parseInt(m[2], 10), atom: atom || null };
        const num = parseInt(resPart, 10);
        return { letter: null, pos: Number.isNaN(num) ? null : num, atom: atom || null };
      };
      const a = parseResIdx(row.res_idxA);
      const b = parseResIdx(row.res_idxB);
      restraints.push({
        id: row.restraint_id || `r${idx}`,
        kind: (row.connection_type || "contact").toLowerCase(),
        chain_a: chainA,
        residue_a: a.pos,
        residue_letter_a: a.letter,
        atom_a: a.atom,
        chain_b: chainB,
        residue_b: b.pos,
        residue_letter_b: b.letter,
        atom_b: b.atom,
        min_distance: parseFloat(row.min_distance_angstrom || "0") || 0,
        max_distance: parseFloat(row.max_distance_angstrom || "8") || 8,
      });
    }
  }
  return { spec: { name: "chai1_complex", entities, restraints }, issues };
}

export function parseAf3(jsonText) {
  const issues = [];
  let data;
  try {
    data = JSON.parse(jsonText);
  } catch (err) {
    return {
      spec: { name: "invalid", entities: [], restraints: [] },
      issues: [{ severity: "error", code: "INVALID_JSON", location: "input", message: `JSON syntax error: ${err.message}` }],
    };
  }
  const entities = [];
  const seqs = Array.isArray(data.sequences) ? data.sequences : [];
  seqs.forEach((entry, idx) => {
    const kind = Object.keys(entry || {})[0];
    const body = entry[kind] || {};
    const ids = Array.isArray(body.id) ? body.id : [body.id];
    const mods = (body.modifications || [])
      .map((m) => ({
        position: parseInt(m.ptmPosition ?? m.basePosition, 10),
        ccd: String(m.ptmType ?? m.modificationType ?? "").toUpperCase(),
      }))
      .filter((m) => !Number.isNaN(m.position) && m.ccd);
    for (const cid of ids) {
      if (!cid) continue;
      entities.push({
        chain_id: String(cid),
        kind,
        sequence: body.sequence ? String(body.sequence).trim() : null,
        smiles: body.smiles ? String(body.smiles).trim() : null,
        ccd: Array.isArray(body.ccdCodes) && body.ccdCodes[0] ? String(body.ccdCodes[0]).toUpperCase() : null,
        modifications: mods,
      });
    }
    if (!["protein", "dna", "rna", "ligand"].includes(kind)) {
      issues.push({ severity: "error", code: "UNKNOWN_AF3_ENTITY", location: `sequences[${idx}]`, message: `Unsupported AF3 entity kind '${kind}'.` });
    }
  });

  const restraints = [];
  for (const pair of data.bondedAtomPairs || []) {
    if (Array.isArray(pair) && pair.length === 2) {
      const [a, b] = pair;
      restraints.push({
        id: `bond_${restraints.length + 1}`,
        kind: "covalent",
        chain_a: String(a[0]),
        residue_a: parseInt(a[1], 10),
        atom_a: String(a[2]),
        chain_b: String(b[0]),
        residue_b: parseInt(b[1], 10),
        atom_b: String(b[2]),
        min_distance: 1.2,
        max_distance: 2.2,
      });
    }
  }
  return { spec: { name: data.name || "af3_complex", entities, restraints }, issues };
}

export function parseBoltz2Yaml(yamlText) {
  // Focused Boltz-2 YAML parser covering sequences, modifications, ligands, and bond/pocket constraints.
  const issues = [];
  const entities = [];
  const restraints = [];
  const lines = yamlText.replace(/\r/g, "").split("\n");
  let section = null;
  let curEntity = null;
  let inMods = false;
  let pendingMod = null;

  const flushMod = () => {
    if (pendingMod && curEntity) {
      if (pendingMod.position != null && pendingMod.ccd) {
        curEntity.modifications.push(pendingMod);
      }
      pendingMod = null;
    }
  };
  const flushEntity = () => {
    flushMod();
    if (curEntity) {
      const ids = Array.isArray(curEntity.id) ? curEntity.id : [curEntity.id];
      for (const cid of ids) {
        if (!cid) continue;
        entities.push({
          chain_id: String(cid),
          kind: curEntity.kind,
          sequence: curEntity.sequence || null,
          smiles: curEntity.smiles || null,
          ccd: curEntity.ccd || null,
          modifications: [...curEntity.modifications],
        });
      }
      curEntity = null;
      inMods = false;
    }
  };

  for (const rawLine of lines) {
    const line = rawLine.replace(/#.*$/, "");
    if (!line.trim()) continue;
    if (/^sequences:\s*$/.test(line)) {
      section = "sequences";
      continue;
    }
    if (/^constraints:\s*$/.test(line)) {
      flushEntity();
      section = "constraints";
      continue;
    }
    if (section === "sequences") {
      const entMatch = line.match(/^\s*-\s+(protein|dna|rna|ligand):\s*$/);
      if (entMatch) {
        flushEntity();
        curEntity = { kind: entMatch[1], id: null, sequence: null, smiles: null, ccd: null, modifications: [] };
        continue;
      }
      if (!curEntity) continue;
      if (/^\s+modifications:\s*$/.test(line)) {
        inMods = true;
        continue;
      }
      if (inMods) {
        const mPos = line.match(/^\s*-?\s*position:\s*(\d+)/);
        const mCcd = line.match(/^\s*-?\s*ccd:\s*['"]?([A-Za-z0-9]+)['"]?/);
        if (mPos) {
          if (pendingMod && pendingMod.position != null) flushMod();
          pendingMod = pendingMod || {};
          pendingMod.position = parseInt(mPos[1], 10);
          continue;
        }
        if (mCcd) {
          pendingMod = pendingMod || {};
          pendingMod.ccd = mCcd[1].toUpperCase();
          continue;
        }
      }
      const kv = line.match(/^\s+([a-z_]+):\s*(.+)$/);
      if (kv) {
        inMods = false;
        flushMod();
        const k = kv[1];
        const v = kv[2].trim().replace(/^['"]|['"]$/g, "");
        if (k === "id") {
          if (v.startsWith("[") && v.endsWith("]")) {
            curEntity.id = v.slice(1, -1).split(",").map((x) => x.trim().replace(/^['"]|['"]$/g, ""));
          } else {
            curEntity.id = v;
          }
        } else if (k === "sequence") curEntity.sequence = v;
        else if (k === "smiles") curEntity.smiles = v;
        else if (k === "ccd") curEntity.ccd = v.toUpperCase();
      }
    } else if (section === "constraints") {
      const atomPair = line.match(/atom1:\s*\[\s*([^,\]]+),\s*(\d+),\s*([^\]]+)\]/);
      const atomPair2 = line.match(/atom2:\s*\[\s*([^,\]]+),\s*(\d+),\s*([^\]]+)\]/);
      if (atomPair) {
        restraints.push({
          id: `bond_${restraints.length + 1}`,
          kind: "covalent",
          chain_a: atomPair[1].trim().replace(/['"]/g, ""),
          residue_a: parseInt(atomPair[2], 10),
          atom_a: atomPair[3].trim().replace(/['"]/g, ""),
          chain_b: "",
          residue_b: null,
          atom_b: null,
          min_distance: 1.2,
          max_distance: 2.2,
        });
      } else if (atomPair2 && restraints.length > 0) {
        const last = restraints[restraints.length - 1];
        last.chain_b = atomPair2[1].trim().replace(/['"]/g, "");
        last.residue_b = parseInt(atomPair2[2], 10);
        last.atom_b = atomPair2[3].trim().replace(/['"]/g, "");
      }
    }
  }
  flushEntity();
  return { spec: { name: "boltz2_complex", entities, restraints }, issues };
}

export function validateSpec(spec, priorIssues = []) {
  const issues = [...priorIssues];
  const byChain = new Map();

  spec.entities.forEach((ent, idx) => {
    const loc = `entity[${idx}]:chain ${ent.chain_id}`;
    if (byChain.has(ent.chain_id)) {
      issues.push({
        severity: "error",
        code: "DUPLICATE_CHAIN_ID",
        location: loc,
        message: `Duplicate chain ID '${ent.chain_id}'. Co-folding engines overwrite or crash on colliding chain IDs.`,
      });
    } else {
      byChain.set(ent.chain_id, ent);
    }

    if (ent.kind === "protein" && ent.sequence) {
      const bad = [...new Set(ent.sequence.toUpperCase().split("").filter((c) => !AA_STD.has(c)))];
      if (bad.length) {
        issues.push({
          severity: "error",
          code: "INVALID_SEQUENCE_CHARACTERS",
          location: loc,
          message: `Non-standard amino acid symbol(s): ${bad.join(", ")}.`,
        });
      }
      for (const mod of ent.modifications || []) {
        if (mod.position < 1 || mod.position > ent.sequence.length) {
          issues.push({
            severity: "error",
            code: "PTM_OUT_OF_RANGE",
            location: `${loc}:pos ${mod.position}`,
            message: `Modification ${mod.ccd} at position ${mod.position} exceeds sequence length ${ent.sequence.length}.`,
          });
        } else {
          const actual = ent.sequence[mod.position - 1].toUpperCase();
          const expected = PTM_PARENTS[mod.ccd];
          if (expected && actual !== expected) {
            issues.push({
              severity: "error",
              code: "PTM_PARENT_RESIDUE_MISMATCH",
              location: `${loc}:pos ${mod.position}`,
              message: `CCD '${mod.ccd}' requires parent residue '${expected}', but sequence position ${mod.position} is '${actual}'.`,
            });
          }
        }
      }
    } else if (ent.kind === "dna" && ent.sequence) {
      const bad = [...new Set(ent.sequence.toUpperCase().split("").filter((c) => !DNA_STD.has(c)))];
      if (bad.length) {
        issues.push({
          severity: "error",
          code: "INVALID_DNA_BASES",
          location: loc,
          message: `DNA chain contains non-DNA base(s): ${bad.join(", ")}${bad.includes("U") ? " (uracil 'U' belongs in RNA, not DNA)" : ""}.`,
        });
      }
    } else if (ent.kind === "rna" && ent.sequence) {
      const bad = [...new Set(ent.sequence.toUpperCase().split("").filter((c) => !RNA_STD.has(c)))];
      if (bad.length) {
        issues.push({
          severity: "error",
          code: "INVALID_RNA_BASES",
          location: loc,
          message: `RNA chain contains non-RNA base(s): ${bad.join(", ")}${bad.includes("T") ? " (thymine 'T' belongs in DNA, not RNA)" : ""}.`,
        });
      }
    } else if (ent.kind === "ligand") {
      if (ent.smiles) {
        issues.push(...checkSmiles(ent.smiles, loc));
      } else if (!ent.ccd) {
        issues.push({ severity: "error", code: "EMPTY_LIGAND", location: loc, message: "Ligand entity has neither SMILES nor CCD code." });
      }
    }
  });

  spec.restraints.forEach((r, idx) => {
    const loc = `restraint[${idx}]:${r.id}`;
    if (r.min_distance > r.max_distance) {
      issues.push({
        severity: "error",
        code: "INVERTED_DISTANCE_BOUNDS",
        location: loc,
        message: `min_distance (${r.min_distance} Å) exceeds max_distance (${r.max_distance} Å).`,
      });
    }
    for (const [side, cid, pos, letter] of [
      ["A", r.chain_a, r.residue_a, r.residue_letter_a],
      ["B", r.chain_b, r.residue_b, r.residue_letter_b],
    ]) {
      if (!cid || pos == null) continue;
      const ent = byChain.get(cid);
      if (!ent || !ent.sequence) continue;
      if (pos < 1 || pos > ent.sequence.length) {
        issues.push({
          severity: "error",
          code: "RESTRAINT_INDEX_OUT_OF_RANGE",
          location: `${loc}.${side}`,
          message: `Residue index ${pos} is outside chain ${cid} length (${ent.sequence.length}).`,
        });
      } else if (letter) {
        const actual = ent.sequence[pos - 1].toUpperCase();
        if (actual !== letter) {
          issues.push({
            severity: "error",
            code: "RESIDUE_LETTER_MISMATCH",
            location: `${loc}.${side}`,
            message: `Restraint expects ${letter}${pos} on chain ${cid}, but 1-based FASTA position ${pos} is '${actual}'. Likely PDB author numbering vs 1-based FASTA offset.`,
          });
        }
      }
    }
  });

  return {
    valid: !issues.some((i) => i.severity === "error"),
    spec,
    issues,
  };
}

export function compileToEngines(spec) {
  // 1. AlphaFold 3 JSON
  const af3 = {
    name: spec.name || "complex",
    modelSeeds: [1],
    sequences: spec.entities.map((e) => {
      if (e.kind === "ligand") {
        return { ligand: e.smiles ? { id: e.chain_id, smiles: e.smiles } : { id: e.chain_id, ccdCodes: [e.ccd] } };
      }
      const obj = { id: e.chain_id, sequence: e.sequence };
      if (e.modifications && e.modifications.length) {
        obj.modifications = e.modifications.map((m) =>
          e.kind === "protein" ? { ptmType: m.ccd, ptmPosition: m.position } : { modificationType: m.ccd, basePosition: m.position }
        );
      }
      return { [e.kind]: obj };
    }),
    dialect: "alphafold3",
    version: 1,
  };
  const bonds = spec.restraints.filter((r) => r.kind === "covalent" && r.atom_a && r.atom_b);
  if (bonds.length) {
    af3.bondedAtomPairs = bonds.map((r) => [
      [r.chain_a, r.residue_a, r.atom_a],
      [r.chain_b, r.residue_b || 1, r.atom_b],
    ]);
  }

  // 2. Boltz-2 YAML
  const yLines = ["version: 1", "sequences:"];
  for (const e of spec.entities) {
    yLines.push(`  - ${e.kind}:`);
    yLines.push(`      id: ${e.chain_id}`);
    if (e.kind === "ligand") {
      if (e.smiles) yLines.push(`      smiles: '${e.smiles}'`);
      else if (e.ccd) yLines.push(`      ccd: ${e.ccd}`);
    } else {
      yLines.push(`      sequence: ${e.sequence}`);
      if (e.modifications && e.modifications.length) {
        yLines.push("      modifications:");
        for (const m of e.modifications) {
          yLines.push(`        - position: ${m.position}`);
          yLines.push(`          ccd: ${m.ccd}`);
        }
      }
    }
  }
  if (bonds.length) {
    yLines.push("constraints:");
    for (const r of bonds) {
      yLines.push("  - bond:");
      yLines.push(`      atom1: [${r.chain_a}, ${r.residue_a}, ${r.atom_a}]`);
      yLines.push(`      atom2: [${r.chain_b}, ${r.residue_b || 1}, ${r.atom_b}]`);
    }
  }

  // 3. Chai-1 FASTA + Restraints
  const fLines = [];
  spec.entities.forEach((e, idx) => {
    const cid = chainLetter(idx);
    if (e.kind === "ligand") {
      fLines.push(`>ligand|${cid}`);
      fLines.push(e.smiles || e.ccd || "");
    } else {
      let seq = e.sequence || "";
      if (e.kind === "protein" && e.modifications && e.modifications.length) {
        const modMap = new Map(e.modifications.map((m) => [m.position, m.ccd]));
        seq = seq
          .split("")
          .map((ch, i) => (modMap.has(i + 1) ? `(${modMap.get(i + 1)})` : ch))
          .join("");
      }
      fLines.push(`>${e.kind}|${cid}`);
      fLines.push(seq);
    }
  });
  const rLines = ["restraint_id,chainA,res_idxA,chainB,res_idxB,connection_type,confidence,min_distance_angstrom,max_distance_angstrom,comment"];
  spec.restraints.forEach((r, idx) => {
    const aEnt = spec.entities.find((e) => e.chain_id === r.chain_a);
    const aLet = aEnt && aEnt.sequence && r.residue_a ? aEnt.sequence[r.residue_a - 1] : "";
    const aRef = r.atom_a ? `${aLet}${r.residue_a}@${r.atom_a}` : `${aLet}${r.residue_a}`;
    const bRef = r.atom_b ? `${r.residue_b || 1}@${r.atom_b}` : r.residue_b ? String(r.residue_b) : "";
    rLines.push(`r${idx + 1},${r.chain_a},${aRef},${r.chain_b},${bRef},${r.kind},1.0,${r.min_distance},${r.max_distance},compiled_by_foldground`);
  });

  // 4. Protenix JSON
  const protenix = [
    {
      name: spec.name || "complex",
      sequences: spec.entities.map((e) => {
        if (e.kind === "ligand") return { ligand: e.smiles ? { ligand: e.smiles, count: 1 } : { ligand: `CCD_${e.ccd}`, count: 1 } };
        const key = e.kind === "protein" ? "proteinChain" : e.kind === "dna" ? "dnaSequence" : "rnaSequence";
        const obj = { sequence: e.sequence, count: 1 };
        if (e.modifications && e.modifications.length) {
          obj.modifications = e.modifications.map((m) => ({ ptmPosition: m.position, ptmType: `CCD_${m.ccd}` }));
        }
        return { [key]: obj };
      }),
    },
  ];

  return {
    af3: JSON.stringify(af3, null, 2),
    boltz2: yLines.join("\n"),
    chai1: `${fLines.join("\n")}\n\n# --- restraints.csv ---\n${rLines.join("\n")}`,
    protenix: JSON.stringify(protenix, null, 2),
  };
}

export function auditMmcifSnippet(text) {
  const issues = [];
  const lines = text.replace(/\r/g, "").split("\n");
  const polymerEntities = [];
  const assemblies = [];
  const unobs = [];
  const atoms = [];

  // Simple loop parser for key mmCIF tables
  let i = 0;
  while (i < lines.length) {
    const trimmed = lines[i].trim();
    if (trimmed === "loop_") {
      const cols = [];
      i++;
      while (i < lines.length && lines[i].trim().startsWith("_")) {
        cols.push(lines[i].trim());
        i++;
      }
      const rows = [];
      while (i < lines.length) {
        const l = lines[i].trim();
        if (!l || l.startsWith("#") || l === "loop_" || l.startsWith("_")) break;
        const tokens = l.match(/'[^']*'|"[^"]*"|\S+/g) || [];
        rows.push(tokens.map((t) => t.replace(/^['"]|['"]$/g, "")));
        i++;
      }
      if (cols.some((c) => c.startsWith("_entity_poly."))) {
        const idxType = cols.indexOf("_entity_poly.type");
        const idxStrands = cols.indexOf("_entity_poly.pdbx_strand_id");
        const idxSeq = cols.indexOf("_entity_poly.pdbx_seq_one_letter_code");
        for (const r of rows) {
          polymerEntities.push({
            type: r[idxType] || "unknown",
            chains: (r[idxStrands] || "").split(",").filter(Boolean),
            seq: r[idxSeq] || "",
          });
        }
      } else if (cols.some((c) => c.startsWith("_pdbx_struct_assembly_gen."))) {
        const idxId = cols.indexOf("_pdbx_struct_assembly_gen.assembly_id");
        const idxChains = cols.indexOf("_pdbx_struct_assembly_gen.asym_id_list");
        for (const r of rows) {
          assemblies.push({
            id: r[idxId] || "1",
            chains: (r[idxChains] || "").split(",").filter(Boolean),
          });
        }
      } else if (cols.some((c) => c.startsWith("_pdbx_unobs_or_zero_occ_residues."))) {
        const idxChain = cols.indexOf("_pdbx_unobs_or_zero_occ_residues.auth_asym_id");
        const idxComp = cols.indexOf("_pdbx_unobs_or_zero_occ_residues.auth_comp_id");
        const idxSeq = cols.indexOf("_pdbx_unobs_or_zero_occ_residues.auth_seq_id");
        for (const r of rows) {
          unobs.push({ chain: r[idxChain], comp: r[idxComp], seq: r[idxSeq] });
        }
      } else if (cols.some((c) => c.startsWith("_atom_site."))) {
        const iChain = cols.indexOf("_atom_site.auth_asym_id");
        const iComp = cols.indexOf("_atom_site.label_comp_id");
        const iSeq = cols.indexOf("_atom_site.auth_seq_id");
        const iAtom = cols.indexOf("_atom_site.label_atom_id");
        const iX = cols.indexOf("_atom_site.Cartn_x");
        const iY = cols.indexOf("_atom_site.Cartn_y");
        const iZ = cols.indexOf("_atom_site.Cartn_z");
        for (const r of rows) {
          atoms.push({
            chain: r[iChain],
            comp: r[iComp],
            seq: r[iSeq],
            atom: r[iAtom],
            x: parseFloat(r[iX]),
            y: parseFloat(r[iY]),
            z: parseFloat(r[iZ]),
          });
        }
      }
      continue;
    }
    i++;
  }

  // Flag non-protein polymer chains (4OO8 DNA/RNA trap)
  const asuChains = new Set();
  for (const pe of polymerEntities) {
    pe.chains.forEach((c) => asuChains.add(c));
    if (pe.type.includes("ribonucleotide") || pe.type.includes("deoxy")) {
      issues.push({
        severity: "warning",
        code: "NON_PROTEIN_POLYMER_CHAIN",
        location: `chains ${pe.chains.join(",")}`,
        message: `Polymer type is '${pe.type}'. Do not map 1-letter nucleotide codes (A/C/G/T/U) through an amino-acid table.`,
      });
    }
  }

  // Flag ASU vs biological assembly 1 mismatch (1IEP / 2HYY trap)
  const asm1 = assemblies.find((a) => a.id === "1");
  if (asm1 && asuChains.size > 0 && asm1.chains.length !== asuChains.size) {
    issues.push({
      severity: "warning",
      code: "ASU_VS_ASSEMBLY_MISMATCH",
      location: "assembly 1",
      message: `Asymmetric unit contains ${asuChains.size} polymer chain(s) (${[...asuChains].join(", ")}), but biological assembly 1 contains ${asm1.chains.length} chain(s) (${asm1.chains.join(", ")}). Do not report ASU count as biological oligomeric state.`,
    });
  }

  // Flag unmodelled residues (3OG7 V600E trap)
  if (unobs.length > 0) {
    const sample = unobs.slice(0, 6).map((u) => `${u.chain}:${u.comp}${u.seq}`).join(", ");
    issues.push({
      severity: "error",
      code: "UNMODELLED_COORDINATE_GAP",
      location: `${unobs.length} residue(s)`,
      message: `Residues present in crystallized construct but absent from 3D coordinates: ${sample}${unobs.length > 6 ? " ..." : ""}.`,
    });
  }

  // Flag modified residues & inter-chain clashes in _atom_site
  const seenMod = new Set();
  for (const a of atoms) {
    if (MOD_RESIDUES.has(a.comp)) {
      const key = `${a.chain}:${a.comp}${a.seq}`;
      if (!seenMod.has(key)) {
        seenMod.add(key);
        issues.push({
          severity: "info",
          code: "MODIFIED_RESIDUE_PRESENT",
          location: key,
          message: `Chemically modified residue ${a.comp} detected at ${a.chain}:${a.seq} (parent ${PTM_PARENTS[a.comp]}). Canonical 1-letter sequence flattens this PTM.`,
        });
      }
    }
  }

  let clashCount = 0;
  for (let a = 0; a < atoms.length; a++) {
    for (let b = a + 1; b < atoms.length; b++) {
      if (atoms[a].chain === atoms[b].chain) continue;
      const dx = atoms[a].x - atoms[b].x;
      const dy = atoms[a].y - atoms[b].y;
      const dz = atoms[a].z - atoms[b].z;
      const d = Math.hypot(dx, dy, dz);
      if (d < 2.0) {
        clashCount++;
        if (clashCount <= 3) {
          issues.push({
            severity: "error",
            code: "SEVERE_INTERCHAIN_CLASH",
            location: `${atoms[a].chain}:${atoms[a].comp}${atoms[a].seq}.${atoms[a].atom} <-> ${atoms[b].chain}:${atoms[b].comp}${atoms[b].seq}.${atoms[b].atom}`,
            message: `Inter-chain heavy-atom distance is ${d.toFixed(2)} Å (< 2.0 Å steric floor).`,
          });
        }
      }
    }
  }

  return {
    valid: !issues.some((x) => x.severity === "error"),
    summary: {
      polymer_entities: polymerEntities.length,
      asu_chains: asuChains.size,
      assembly1_chains: asm1 ? asm1.chains.length : null,
      unmodelled_residues: unobs.length,
      atoms_parsed: atoms.length,
      clashes: clashCount,
    },
    issues,
  };
}

export const PRESETS = {
  chai_trap: {
    label: "Chai-1 silent restraint drop",
    mode: "chai1",
    caption: "Custom header 'hbb' ignored by Chai-1, author-numbered E6 on a Proline, plus pentavalent carbon & Na+ salt.",
    input: `>protein|hbb\nMVHLTPEEKSAVTALWGKVN\n>ligand|drug\nC(C)(C)(C)(C)C.[Na+]`,
    restraints: `restraint_id,chainA,res_idxA,chainB,res_idxB,connection_type,confidence,min_distance_angstrom,max_distance_angstrom,comment\nr1,hbb,E6,B,,contact,1.0,0.0,6.0,author_numbering_and_custom_chain_trap`,
  },
  kras_6oim: {
    label: "6OIM KRAS G12C (valid, compiles 4x)",
    mode: "af3",
    caption: "Valid AlphaFold 3 covalent KRAS G12C + sotorasib spec; compiles cleanly to Boltz-2 YAML, Chai-1 FASTA, and Protenix JSON.",
    input: JSON.stringify(
      {
        name: "kras_g12c_sotorasib",
        modelSeeds: [1],
        sequences: [
          {
            protein: {
              id: "A",
              sequence: "MTEYKLVVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQYMRTGEGFLCVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKCDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEK",
            },
          },
          {
            ligand: {
              id: "B",
              smiles: "C=CC(=O)N1CCN(c2nc(=O)n(-c3c(C)ccnc3C(C)C)c3nc(-c4c(O)cccc4F)c(F)cc23)CC1",
            },
          },
        ],
        bondedAtomPairs: [[["A", 12, "SG"], ["B", 1, "C1"]]],
        dialect: "alphafold3",
        version: 1,
      },
      null,
      2
    ),
    restraints: "",
  },
  ptm_trap: {
    label: "1ATP PTM parent mismatch (Boltz-2)",
    mode: "boltz2",
    caption: "Boltz-2 YAML placing phosphoserine (SEP) on Thr197 and uracil 'U' inside a DNA chain.",
    input: `version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: GRTWTLCGTPEYLAPEIILSKGYNK\n      modifications:\n        - position: 3\n          ccd: SEP\n  - dna:\n      id: B\n      sequence: AUGCCGTA\n  - ligand:\n      id: C\n      smiles: 'CC(O)C(=O)O.[Na+]'`,
    restraints: "",
  },
  mmcif_4oo8: {
    label: "4OO8 Cas9 DNA/RNA chain trap",
    mode: "mmcif",
    caption: "Real PDB 4OO8 excerpt: chains B (sgRNA) and C (target DNA) must not be read through an amino-acid table.",
    input: `data_4OO8\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n_entity_poly.pdbx_strand_id\n_entity_poly.pdbx_seq_one_letter_code\n1 'polypeptide(L)' A,D MDKKYSIGLAIGTNSVGWAVITDEYKVPSKKFKVLGNTDRHSIKKNLIGALLFDSGETAEATRLKRTARRRYTRRKNRICYLQEIFSNEMAKVDDSFFHR\n2 'polyribonucleotide' B GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCU\n3 'polydeoxyribonucleotide' C CCAGCCAAGCGCACCTAATTTCC`,
    restraints: "",
  },
  mmcif_1iep: {
    label: "1IEP ABL1 ASU vs monomer",
    mode: "mmcif",
    caption: "Real PDB 1IEP excerpt: 2 chains (A, B) in the asymmetric unit, but biological assembly 1 is a monomer (chain A).",
    input: `data_1IEP\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n_entity_poly.pdbx_strand_id\n1 'polypeptide(L)' A,B\nloop_\n_pdbx_struct_assembly_gen.assembly_id\n_pdbx_struct_assembly_gen.asym_id_list\n1 A\n2 B`,
    restraints: "",
  },
  mmcif_3og7: {
    label: "3OG7 BRAF V600E unmodelled loop",
    mode: "mmcif",
    caption: "Real PDB 3OG7 excerpt: BRAF V600E sits in the crystallized construct but is completely absent from 3D coordinates.",
    input: `data_3OG7\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n_entity_poly.pdbx_strand_id\n1 'polypeptide(L)' A,B\nloop_\n_pdbx_unobs_or_zero_occ_residues.auth_asym_id\n_pdbx_unobs_or_zero_occ_residues.auth_comp_id\n_pdbx_unobs_or_zero_occ_residues.auth_seq_id\nA ALA 598\nA THR 599\nA GLU 600\nA LYS 601\nA SER 602\nA ARG 603`,
    restraints: "",
  },
};
