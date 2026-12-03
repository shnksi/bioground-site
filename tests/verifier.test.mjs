import assert from "node:assert/strict";
import test from "node:test";
import {
  PRESETS,
  auditMmcifSnippet,
  compileToEngines,
  parseAf3,
  parseBoltz2Yaml,
  parseChai1,
  validateSpec,
} from "../src/verifier.js";

test("chai_trap catches sequential chain drop, author numbering mismatch, bad valence, and salt", () => {
  const p = PRESETS.chai_trap;
  const parsed = parseChai1(p.input, p.restraints);
  const res = validateSpec(parsed.spec, parsed.issues);
  const codes = new Set(res.issues.map((i) => i.code));
  assert.equal(res.valid, false);
  assert.ok(codes.has("CHAIN_ID_NOT_SEQUENTIAL"));
  assert.ok(codes.has("INVALID_SMILES_VALENCE"));
  assert.ok(codes.has("MULTI_FRAGMENT_SMILES"));
});

test("kras_6oim compiles cleanly to AF3, Boltz-2, Chai-1, and Protenix", () => {
  const p = PRESETS.kras_6oim;
  const parsed = parseAf3(p.input);
  const res = validateSpec(parsed.spec, parsed.issues);
  assert.equal(res.valid, true);
  const compiled = compileToEngines(res.spec);
  assert.ok(compiled.boltz2.includes("atom1: [A, 12, SG]"));
  assert.ok(compiled.chai1.includes("C12@SG"));
  assert.ok(compiled.protenix.includes("proteinChain"));
});

test("ptm_trap catches SEP on Thr, U in DNA, racemic stereocenter, and multi-fragment salt", () => {
  const p = PRESETS.ptm_trap;
  const parsed = parseBoltz2Yaml(p.input);
  const res = validateSpec(parsed.spec, parsed.issues);
  const codes = new Set(res.issues.map((i) => i.code));
  assert.equal(res.valid, false);
  assert.ok(codes.has("PTM_PARENT_RESIDUE_MISMATCH"));
  assert.ok(codes.has("INVALID_DNA_BASES"));
  assert.ok(codes.has("MULTI_FRAGMENT_SMILES"));
  assert.ok(codes.has("UNDEFINED_STEREOCENTERS"));
});

test("mmCIF presets detect 4OO8 DNA/RNA, 1IEP ASU mismatch, and 3OG7 unmodelled V600E", () => {
  const r4oo8 = auditMmcifSnippet(PRESETS.mmcif_4oo8.input);
  assert.ok(r4oo8.issues.some((i) => i.code === "NON_PROTEIN_POLYMER_CHAIN"));

  const r1iep = auditMmcifSnippet(PRESETS.mmcif_1iep.input);
  assert.ok(r1iep.issues.some((i) => i.code === "ASU_VS_ASSEMBLY_MISMATCH"));

  const r3og7 = auditMmcifSnippet(PRESETS.mmcif_3og7.input);
  assert.equal(r3og7.valid, false);
  assert.ok(r3og7.issues.some((i) => i.code === "UNMODELLED_COORDINATE_GAP"));
});
