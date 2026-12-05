// End-to-end test of how the database lists entries, in a real browser (Playwright + Chromium):
//   - family and subfamily headings (mpstruc's blue and red bands, h2 / h3, entries nested beneath);
//   - a link to one PDB ID opens the whole subfamily list with that box highlighted
//     (aria-current) and centred in the window, for a parent, a daughter and a related line;
//   - the 'Hide families' / 'Show families' button (remembered in this browser);
//   - the placement band under the title of an Automation card, its master PDB linked;
//   - no '(expressed in X)' when X is the species itself, but a cell line ('HEK293 cells') is kept;
//   - 1280 px light and 375 px dark: no sideways scrolling, no page errors.
//
//   node scripts/e2e-listing.mjs            (from the repository root)
//
// Read-only: the site is served from this folder; nothing outside 127.0.0.1 is fetched.
import { createRequire } from "node:module";
import { spawn } from "node:child_process";
import { readFileSync } from "node:fs";
import { createServer } from "node:net";
import { fileURLToPath } from "node:url";
import path from "node:path";

const require = createRequire(import.meta.url);
const { chromium } = require("playwright");
const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");

// ---- test data, picked from the repository's own files ----
const db = JSON.parse(readFileSync(path.join(ROOT, "data/mpstruc.json"), "utf8"));
const cands = JSON.parse(readFileSync(path.join(ROOT, "data/candidates.json"), "utf8")).candidates;
const cur = JSON.parse(readFileSync(path.join(ROOT, "data/curation.json"), "utf8")).entries;
const count = new Map();
for (const g of db.groups) for (const sg of g.subgroups) for (const p of sg.parents) for (const id of [p.pdb, ...(p.d || []).map((d) => d.pdb), ...(p.rel || []), ...(p.d || []).flatMap((d) => d.rel || [])]) {
  count.set(id.toUpperCase(), (count.get(id.toUpperCase()) || 0) + 1);
}
const once = (id) => count.get(id.toUpperCase()) === 1;
const [G, SG] = db.groups.flatMap((g) => g.subgroups.map((sg) => [g, sg])).sort((a, b) => b[1].parents.length - a[1].parents.length)[0];
const ps = SG.parents;
const mid = ps.slice(Math.floor(ps.length / 2)).find((p) => once(p.pdb));
const relOwner = ps.slice(Math.floor(ps.length / 3)).find((p) => (p.rel || []).length && once(p.rel[0]));
const dParent = ps.slice(Math.floor(ps.length / 2)).find((p) => (p.d || []).length > 5 && once(p.d[3].pdb));
const PARENT = mid.pdb.toUpperCase(), REL = relOwner.rel[0].toUpperCase(), DAUGHTER = dParent.d[3].pdb.toUpperCase();
const card = cands.find((c) => c.placement === "daughter" && c.ownerKey && c.subgroup && !cur[c.pdb] && !c.awaiting && !c.sibling && once(c.ownerPdb));
// First entries (a short smooth scroll, raced by the curators' rules loading and re-rendering):
// the first parent of the biggest subfamily, and the first of a two-parent subfamily.
const small = db.groups.flatMap((g) => g.subgroups).find((sg) => sg.parents.length === 2 && once(sg.parents[0].pdb));
const FIRSTS = [[SG.k, ps.find((p) => once(p.pdb)).pdb.toUpperCase()], [small.k, small.parents[0].pdb.toUpperCase()]];
// An ID listed twice in one subfamily, as a daughter and as a related line: highlighted once.
const twice = (() => {
  for (const g of db.groups) for (const sg of g.subgroups) {
    const ds = new Set(sg.parents.flatMap((p) => (p.d || []).map((d) => d.pdb.toUpperCase())));
    for (const p of sg.parents) for (const id of [...(p.rel || []), ...(p.d || []).flatMap((d) => d.rel || [])]) if (ds.has(id.toUpperCase())) return [sg.k, id.toUpperCase()];
  }
  return null;
})();
// A suggestion made in its own species (the host was cleared in data/candidates.json, or is the species).
const native = cands.find((c) => c.mp && /^Escherichia coli/.test(c.mp.species || "") && !c.mp.expressedInSpecies && !cur[c.pdb] && !c.sibling);
const human = cands.find((c) => c.mp && c.mp.species === "Homo sapiens" && c.mp.expressedInSpecies === "HEK293 cells" && !cur[c.pdb] && !c.sibling);

let failures = 0;
const ok = (cond, what, extra) => {
  if (cond) console.log(`  ok   ${what}`);
  else { failures++; console.log(`  FAIL ${what}${extra !== undefined ? ` -> ${JSON.stringify(extra).slice(0, 400)}` : ""}`); }
};
const freePort = () => new Promise((res) => { const s = createServer(); s.listen(0, "127.0.0.1", () => { const p = s.address().port; s.close(() => res(p)); }); });

const port = await freePort();
const srv = spawn("python3", ["-m", "http.server", String(port), "--bind", "127.0.0.1"], { cwd: ROOT, stdio: "ignore" });
await new Promise((r) => setTimeout(r, 700));
const BASE = `http://127.0.0.1:${port}/mpstruc.html`;
console.log(`Subfamily ${SG.k} (${ps.length} parents); parent ${PARENT}, daughter ${DAUGHTER}, related ${REL}; card ${card && card.pdb}`);

// Where the target is, against the middle of the window below the sticky header and tab bar.
const measure = (page) => page.evaluate(() => {
  const stuck = (el) => (el && /sticky|fixed/.test(getComputedStyle(el).position) ? el.offsetHeight : 0);
  const cover = stuck(document.querySelector(".site-header")) + stuck(document.querySelector(".mp-tabs"));
  const mid = cover + (innerHeight - cover) / 2;
  const line = document.querySelector(".mp-entry.mp-hit") || document.querySelector(".mp-hit-desc, .mp-hit-line");
  if (!line) return null;
  const box = line.classList.contains("mp-hit") ? line : line.closest(".mp-entry");
  const cue = document.querySelector(".mp-entry.mp-hit, .mp-hit-line");
  const r = box.getBoundingClientRect(), l = line.getBoundingClientRect();
  const all = [...document.querySelectorAll(".mp-nest > .mp-entry")];
  const parentBox = line.closest(".mp-nest > .mp-entry");
  return {
    boxOff: Math.round(r.top + r.height / 2 - mid), lineOff: Math.round(l.top + l.height / 2 - mid),
    boxH: Math.round(r.height), room: Math.round(innerHeight - cover), boxTop: Math.round(r.top - cover),
    aria: cue.getAttribute("aria-current"), sr: cue.textContent.includes("The structure you asked for"),
    descLine: Boolean(document.querySelector(".mp-hit-desc")),
    hits: document.querySelectorAll(".mp-entry.mp-hit, .mp-hit-line").length,
    before: all.indexOf(parentBox), after: all.length - all.indexOf(parentBox) - 1,
    hscroll: document.documentElement.scrollWidth > innerWidth,
  };
});
// Centred: the box's middle at the window's middle, or (taller than the room) the line's, or its top just below the bars.
const centred = (m, isLine) => m && (Math.abs(m.boxOff) <= 4 || (m.boxH > m.room - 24 && (isLine ? Math.abs(m.lineOff) <= 4 : m.boxTop >= 0 && m.boxTop <= 20)));

const browser = await chromium.launch();
for (const [scheme, width, height] of [["light", 1280, 900], ["dark", 375, 780]]) {
  console.log(`\n${width} px, ${scheme}`);
  const ctx = await browser.newContext({ viewport: { width, height }, colorScheme: scheme, reducedMotion: "reduce" });
  const page = await ctx.newPage();
  const errors = [];
  page.on("pageerror", (e) => errors.push(String(e)));
  page.on("console", (m) => { if (m.type() === "error" && !/Failed to load resource|net::/.test(m.text())) errors.push(m.text()); });
  await page.route(/^https?:\/\/(?!127\.0\.0\.1)/, (r) => r.abort());
  const go = async (hash, wait = 1200) => { await page.goto(BASE + hash, { waitUntil: "load" }); await page.waitForTimeout(wait); };

  // Headings
  await go(`#/sg/${SG.k}`);
  const h = await page.evaluate(() => {
    const g = document.querySelector(".mp-view h2.mp-band-group"), s = document.querySelector(".mp-view h3.mp-band-sub");
    const cs = (el) => el && getComputedStyle(el);
    const e = document.querySelector(".mp-nest > .mp-entry .mp-entry-head h4");
    return { g: g && g.textContent, s: s && s.textContent, gUpper: cs(g)?.textTransform, gItalic: cs(g)?.fontStyle, gWeight: cs(g)?.fontWeight,
             gColor: cs(g)?.color, sColor: cs(s)?.color, sWeight: cs(s)?.fontWeight, entryH4: Boolean(e),
             hscroll: document.documentElement.scrollWidth > innerWidth };
  });
  ok(h.g && h.g.includes(G.topology) && h.s && h.s.includes(SG.name.replace(/<[^>]+>/g, "").slice(0, 20)), "family is an h2 and subfamily an h3 above the entries", h);
  ok(h.gUpper === "uppercase" && h.gItalic === "italic" && Number(h.gWeight) >= 700, "family heading: bold italic capitals", h);
  ok(Number(h.sWeight) >= 700 && h.gColor !== h.sColor, "subfamily heading: bold, in its own colour", h);
  ok(h.entryH4, "entries nested beneath, headed h4");
  ok(!h.hscroll, "subfamily list: no sideways scrolling");

  // Deep links
  for (const [what, hash, isLine] of [["parent", `#/pdb/${PARENT}`, false], ["daughter", `#/pdb/${DAUGHTER}`, false], ["related line", `#/pdb/${REL}`, true]]) {
    await go(hash);
    const m = await measure(page);
    ok(page.url().includes(`#/sg/${SG.k}/`), `${what}: opens the subfamily list`, page.url());
    ok(m && m.hits === 1 && m.aria === "true" && m.sr, `${what}: highlighted once, aria-current and a screen-reader cue`, m);
    ok(m && m.before >= 3 && m.after >= 3, `${what}: neighbours above and below`, m);
    ok(centred(m, isLine), `${what}: centred in the window`, m);
    if (isLine) ok(m && m.descLine, `${what}: its line in the owner's description highlighted too`, m);
    ok(m && !m.hscroll, `${what}: no sideways scrolling`);
  }
  // Older links: #/entry/<key>/<ID>
  await go(`#/entry/${relOwner.k}/${REL}`);
  ok(page.url().includes(`#/sg/${SG.k}/${REL}`), "#/entry/<key>/<ID> goes to the subfamily list", page.url());
  // Search box with an exact PDB ID
  await go(`#/sg/${SG.k}`, 600);
  await page.fill("#mp-search input", PARENT);
  await page.press("#mp-search input", "Enter");
  await page.waitForTimeout(1000);
  ok(centred(await measure(page), false), "searching for a PDB ID centres its box");

  // Families panel
  await go(`#/sg/${SG.k}`, 600);
  const btn = page.locator("#mp-side-toggle");
  if (width > 860) {
    ok(await btn.isVisible() && (await btn.textContent()).trim() === "Hide families" && await btn.getAttribute("aria-expanded") === "true"
      && await btn.getAttribute("aria-controls") === "mp-side", "Hide families button, aria-expanded and aria-controls");
    const w0 = await page.evaluate(() => document.querySelector(".mp-layout > div:last-child").getBoundingClientRect().width);
    await btn.click();
    const st = await page.evaluate(() => ({ side: getComputedStyle(document.getElementById("mp-side")).display,
      w: document.querySelector(".mp-layout > div:last-child").getBoundingClientRect().width,
      t: document.getElementById("mp-side-toggle").textContent.trim(), e: document.getElementById("mp-side-toggle").getAttribute("aria-expanded"),
      focus: document.activeElement && document.activeElement.id }));
    ok(st.side === "none" && st.w > w0 + 200 && st.t === "Show families" && st.e === "false" && st.focus === "mp-side-toggle", "hidden: entries take the full width", st);
    await page.reload({ waitUntil: "load" });
    await page.waitForTimeout(700);
    ok(await page.evaluate(() => getComputedStyle(document.getElementById("mp-side")).display === "none"), "remembered after a reload");
    await page.click("#mp-side-toggle");
    ok(await page.evaluate(() => getComputedStyle(document.getElementById("mp-side")).display !== "none"), "Show families brings it back");
  } else {
    ok(!(await btn.isVisible()), "phones: no button, the Browse families drop-down stays");
  }

  // Automation card: placement band under the title
  if (card) {
    await go(`#/automation/card/${card.pdb}`, 2500);
    const b = await page.evaluate((pdb) => {
      const c = document.getElementById(`c-${pdb}`);
      const band = c && c.querySelector(".mp-place-band"), h3 = c && c.querySelector(".mp-entry-head h3");
      const a = band && band.querySelector("a.mp-place-master");
      return { band: Boolean(band), afterTitle: Boolean(band && h3 && h3.closest(".mp-entry-head").nextElementSibling === band),
               fam: band && band.querySelector(".mp-place-fam")?.textContent, sub: band && band.querySelector(".mp-place-sub")?.textContent,
               href: a && a.getAttribute("href"), conf: Boolean(band && band.querySelector(".mp-conf")), oldLow: Boolean(c && c.querySelector(".mp-suggest")),
               hscroll: document.documentElement.scrollWidth > innerWidth };
    }, card.pdb);
    ok(b.band && b.afterTitle && b.fam && b.sub && b.conf && !b.oldLow, "Automation card: placement band right under the title, family › subfamily and confidence", b);
    ok(b.href === `#/sg/${card.subgroup}/${card.ownerPdb.toUpperCase()}`, "the master PDB links to its place in the database list", b);
    ok(!b.hscroll, "Automation card: no sideways scrolling");
    await page.click(`#c-${card.pdb} .mp-place-band a.mp-place-master`);
    await page.waitForTimeout(1200);
    ok(centred(await measure(page), false), "following it centres the master's box");
  }
  // Same-species host: not shown on the card
  if (native) {
    await go(`#/automation/card/${native.pdb}`, 2500);
    const t = await page.evaluate((pdb) => { const c = document.getElementById(`c-${pdb}`); return c ? c.textContent : ""; }, native.pdb);
    ok(t && !/Expressed in/i.test(t), `${native.pdb} (E. coli, made in E. coli): no 'Expressed in'`);
  }
  // Human protein made in a human cell line: the cell line is kept, as mpstruc writes it.
  if (human) {
    await go(`#/automation/card/${human.pdb}`, 2500);
    const t = await page.evaluate((pdb) => { const c = document.getElementById(`c-${pdb}`); return c ? c.textContent : ""; }, human.pdb);
    ok(t && /Expressed in\s*HEK293 cells/i.test(t), `${human.pdb} (human, made in HEK293 cells): 'Expressed in HEK293 cells'`);
  }
  // An ID that is both a daughter and a related line in one list: one highlight, one cue.
  if (twice) {
    await go(`#/sg/${twice[0]}/${twice[1]}`);
    const t = await page.evaluate(() => ({ cur: document.querySelectorAll(".mp-view [aria-current=\"true\"]").length,
      owner: document.querySelectorAll(".mp-hit-owner, .mp-hit-desc, .mp-hit-line").length,
      box: Boolean(document.querySelector(".mp-entry.mp-hit")) }));
    ok(t.cur === 1 && t.owner === 0 && t.box, `${twice[1]} (daughter and related line in ${twice[0]}): highlighted once, on its box`, t);
  }
  // Curators' notes on a PDB-targeted list: where it is placed.
  await go(`#/pdb/${PARENT}`);
  ok(await page.evaluate(() => Boolean(document.querySelector(".mp-view nav.mp-placed"))), "PDB-targeted list: 'Where it is placed' line");
  // Moving to another PDB of the same list: keyboard focus follows to the new box.
  await go(`#/pdb/${PARENT}`);
  await page.evaluate((id) => { location.hash = `#/pdb/${id}`; }, DAUGHTER);
  await page.waitForTimeout(1200);
  const fk = await page.evaluate(() => { const a = document.activeElement; return { id: a && a.id, hit: Boolean(a && a.classList.contains("mp-hit")) }; });
  ok(fk.hit, "another PDB in the same list: keyboard focus moves to its box", fk);
  ok(!errors.length, "no page errors", errors);
  await ctx.close();
}

// Normal motion, fresh page each time: the first entry of a list (short smooth scroll) still
// ends centred, or as near as the top of the page allows, after the curators' rules re-render.
for (const [scheme, width, height] of [["light", 1280, 800], ["dark", 375, 740]]) {
  for (const [k, id] of FIRSTS) {
    for (let i = 0; i < 4; i++) {
      const ctx = await browser.newContext({ viewport: { width, height }, colorScheme: scheme });
      const page = await ctx.newPage();
      await page.route(/^https?:\/\/(?!127\.0\.0\.1)/, (r) => r.abort());
      await page.goto(`${BASE}#/pdb/${id}`, { waitUntil: "load" });
      await page.waitForTimeout(2200);
      const m = await measure(page);
      const y = await page.evaluate(() => ({ y: Math.round(scrollY), max: document.documentElement.scrollHeight - innerHeight }));
      const near = m && (centred(m, false) || (y.y <= 1 && m.boxOff < 0) || (y.y >= y.max - 1 && m.boxOff > 0));
      const inView = m && m.boxTop >= 0 && m.boxTop + Math.min(m.boxH, m.room) <= m.room + 1;
      ok(near && inView && page.url().includes(`#/sg/${k}/`), `${width} px ${scheme}, normal motion, run ${i + 1}: ${id} (first in ${k}) centred and in view`, { ...m, ...y });
      await ctx.close();
    }
  }
}
await browser.close();
srv.kill();
if (failures) { console.log(`\n${failures} check(s) failed`); process.exit(1); }
console.log("\nAll checks passed");
