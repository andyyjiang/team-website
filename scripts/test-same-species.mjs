// Unit test of js/main.js sameSpecies() / shownHost() / isCellLine(): '(expressed in X)' is left
// out when X is the listing's own species, unless X is a cell line ('HEK293 cells'). Same cases as mpstruc/tests/test_listing.py
// test_same_species_ignores_strains_abbreviations_and_cell_lines (the Python twin,
// mpstruc/template_rules.py same_species).
//
//   node scripts/test-same-species.mjs        (from the repository root)
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import path from "node:path";

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const src = readFileSync(path.join(ROOT, "js/main.js"), "utf8");
const start = src.indexOf("  const strip = (h) =>");
const end = src.indexOf("\n", src.indexOf("  const shownHost = "));
if (start < 0 || end < 0) throw new Error("sameSpecies block not found in js/main.js");
// eslint-disable-next-line no-new-func
const { sameSpecies, shownHost, isCellLine } = new Function(`${src.slice(start, end)}\nreturn { sameSpecies, shownHost, isCellLine };`)();

let failures = 0;
const ok = (cond, what) => { if (cond) console.log(`  ok   ${what}`); else { failures++; console.log(`  FAIL ${what}`); } };

const same = [["Escherichia coli K-12", "E. coli BL21(DE3)"], ["E.coli", "Escherichia coli"], ["E coli", "escherichia coli"],
  ["HEK293 cells", "Homo sapiens"], ["Homo sapiens (HEK293)", "Homo sapiens"], ["human", "Homo sapiens"],
  ["<i>Thermus thermophilus</i> HB8", "T. thermophilus"], ["Sf9 cells", "Spodoptera frugiperda"],
  ["Mycobacteroides abscessus subsp. abscessus", "Mycobacteroides abscessus"],
  ["Synechocystis sp. PCC 6803", "Synechocystis sp. PCC 6803"], ["<i>S. cerevisiae</i>", "Saccharomyces cerevisiae S288C"],
  ["Expi293F cells", "Homo sapiens"], ["HEK293S GnTI- cells", "Homo sapiens"], ["293 GnTI- cells", "Homo sapiens"],
  ["Expi 293 cells", "Homo sapiens"], ["293T cells", "Homo sapiens"]];
const differ = [["Escherichia coli", "Escherichia albertii"], ["Synechocystis sp. PCC 6803", "Synechococcus sp. PCC 7002"],
  ["Spodoptera frugiperda", "Homo sapiens"], ["Human immunodeficiency virus 1", "Homo sapiens"],
  ["Bacillus subtilis", "Brevibacillus subtilis"], ["Mus musculus", "Homo sapiens"], ["", "Homo sapiens"], [null, null]];
for (const [a, b] of same) ok(sameSpecies(a, b) && sameSpecies(b, a), `same species: ${a} / ${b}`);
for (const [a, b] of differ) ok(!sameSpecies(a, b) && !sameSpecies(b, a), `different: ${a} / ${b}`);
ok(shownHost("Homo sapiens", "HEK293 cells") === "HEK293 cells", "human protein made in HEK293 cells: the cell line is shown");
ok(shownHost("Homo sapiens", "Expi293F cells") === "Expi293F cells", "human protein made in Expi293F cells: shown");
ok(shownHost("Homo sapiens", "Homo sapiens (HEK293)") === "Homo sapiens (HEK293)", "Homo sapiens (HEK293): shown");
ok(shownHost("Spodoptera frugiperda", "Sf9 cells") === "Sf9 cells", "insect protein made in Sf9 cells: shown");
ok(shownHost("Homo sapiens", "Homo sapiens") === "", "Homo sapiens in Homo sapiens (no cell line): no host shown");
ok(shownHost("Escherichia coli K-12", "E. coli BL21(DE3)") === "", "E. coli strain in E. coli strain: no host shown");
for (const h of ["HEK293 cells", "HEK293S GnTI- cells", "Expi293F cells", "293T cells", "Homo sapiens (HEK293)", "Sf9 cells"]) ok(isCellLine(h), `cell line: ${h}`);
for (const h of ["Homo sapiens", "E. coli", "Escherichia coli BL21(DE3)", "Synechocystis sp. PCC 6803", "Chocolate", "", null]) ok(!isCellLine(h), `not a cell line: ${h}`);
ok(shownHost("Escherichia coli", "E. coli") === "", "E. coli protein made in E. coli: no host shown");
ok(shownHost("Homo sapiens", "S. frugiperda") === "S. frugiperda", "insect cells for a human protein: shown");
ok(shownHost("", "E. coli") === "E. coli", "no species: the host is shown");
ok(shownHost("Homo sapiens", "") === "" && shownHost("Homo sapiens", null) === "", "no host: nothing shown");

if (failures) { console.log(`\n${failures} failed`); process.exit(1); }
console.log("\nall passed");
