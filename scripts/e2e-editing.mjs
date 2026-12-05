// End-to-end test of the Automation -> Editing -> Approved flow and of saving
// edits, in a real browser (Playwright + Chromium), against a fake GitHub API.
//
//   node scripts/e2e-editing.mjs            (from the repository root)
//
// Nothing is written to GitHub or to the files in data/: the site is served from
// this folder by `python3 -m http.server`, every request to api.github.com is
// answered by the fake below (which keeps its own copy of data/curation.json and
// checks the sha on every write, like GitHub), and data/curation.json as served by
// "GitHub Pages" stays the old copy all the time (Pages lags behind the API).
// Optionally the fake API also answers with the previous version for a while
// after each write (lagMs), as GitHub sometimes does.
import { createRequire } from "node:module";
import { spawn } from "node:child_process";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { createServer } from "node:net";
import { fileURLToPath } from "node:url";
import path from "node:path";

const require = createRequire(import.meta.url);
const { chromium } = require("playwright");
const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const REPO = "/repos/andyyjiang/team-website";
const CUR = "data/curation.json";

const seedText = readFileSync(path.join(ROOT, CUR), "utf8");
const seed = JSON.parse(seedText);
const cands = JSON.parse(readFileSync(path.join(ROOT, "data/candidates.json"), "utf8")).candidates;
const db = JSON.parse(readFileSync(path.join(ROOT, "data/mpstruc.json"), "utf8"));

// ---- test data, picked from the repository's own files ----
const parentsOf = new Map(); // subfamily key -> PDB IDs of its parents
for (const g of db.groups) for (const sg of g.subgroups) parentsOf.set(sg.k, sg.parents.map((p) => p.pdb.toUpperCase()));
const free = cands.filter((c) => !seed.entries[c.pdb] && ["parent", "daughter"].includes(c.placement) && c.subgroup
  && !c.awaiting && !c.sibling && (parentsOf.get(c.subgroup) || []).length && c.mp && c.mp.name);
if (free.length < 5) throw new Error("not enough undecided suggestions in data/candidates.json for the test");
const [A, B, C] = free; // A: the full flow; B: undo from Editing; C: quick reject
const OWNER = parentsOf.get(A.subgroup).find((p) => p !== A.pdb);
// An approved entry saved before this change: its mpEdited holds the weekly job's ligandNotes.
const OLD = Object.entries(seed.entries).find(([, d]) => d.status === "approved" && d.mpEdited && d.mpEdited.ligandNotes && !d.pushed)?.[0]
  || Object.entries(seed.entries).find(([, d]) => d.status === "approved" && !d.pushed)?.[0];
// Another approval from before the Editing step (no confirmed record), moved back to Editing by a second curator.
const OLD2 = Object.entries(seed.entries).find(([k, d]) => k !== OLD && d.status === "approved" && !d.pushed && !d.confirmed && d.by && d.by !== "second-curator")?.[0];

let failures = 0;
const isObj = (v) => Boolean(v) && typeof v === "object" && !Array.isArray(v);
const ok = (cond, what, extra) => {
  if (cond) console.log(`  ok   ${what}`);
  else { failures++; console.log(`  FAIL ${what}${extra !== undefined ? ` -> ${JSON.stringify(extra).slice(0, 400)}` : ""}`); }
};
const freePort = () => new Promise((res) => { const s = createServer(); s.listen(0, "127.0.0.1", () => { const p = s.address().port; s.close(() => res(p)); }); });

// ---- the fake GitHub API ----
function fakeGitHub() {
  const gh = { file: null, prev: null, at: 0, puts: [], lagMs: 0 };
  const sha = (t) => createHash("sha1").update(t).digest("hex");
  gh.set = (text) => { gh.prev = gh.file; gh.file = { text, sha: sha(text) }; gh.at = Date.now(); };
  gh.set(seedText);
  gh.prev = null;
  gh.doc = () => JSON.parse(gh.file.text);
  gh.entry = (pdb) => gh.doc().entries[pdb];
  gh.route = async (route) => {
    const req = route.request(), url = new URL(req.url()), m = req.method();
    const json = (status, data, headers = {}) => route.fulfill({ status, contentType: "application/json", headers, body: JSON.stringify(data) });
    if (url.pathname === "/user") {
      // A second curator signs in with another token (curator colours, section 11).
      const b = /ghp_e2efaketokenB/.test(req.headers().authorization || "");
      return json(200, b ? { login: "second-curator", name: "Second Curator" } : { login: "andyyjiang", name: "Test Curator" },
        { "X-OAuth-Scopes": "public_repo", "Access-Control-Expose-Headers": "X-OAuth-Scopes" });
    }
    if (url.pathname === REPO) return json(200, { permissions: { push: true } });
    if (url.pathname === `${REPO}/contents/${CUR}`) {
      if (m === "GET") {
        const f = gh.lagMs && gh.prev && Date.now() - gh.at < gh.lagMs ? gh.prev : gh.file; // replication lag
        return json(200, { path: CUR, sha: f.sha, encoding: "base64", content: Buffer.from(f.text).toString("base64") });
      }
      if (m === "PUT") {
        const body = JSON.parse(req.postData());
        const rec = { message: body.message, status: 0, text: Buffer.from(body.content, "base64").toString("utf8") };
        gh.puts.push(rec);
        if (body.sha !== gh.file.sha) { rec.status = 409; return json(409, { message: "does not match" }); }
        gh.set(rec.text);
        rec.status = 200;
        return json(200, { content: { path: CUR, sha: gh.file.sha }, commit: { message: body.message } });
      }
    }
    if (url.pathname.startsWith(`${REPO}/contents/`)) return json(404, { message: "Not Found" });
    return json(404, { message: "Not Found" });
  };
  return gh;
}

async function main() {
  const port = await freePort();
  const srv = spawn("python3", ["-m", "http.server", String(port), "--bind", "127.0.0.1"], { cwd: ROOT, stdio: "ignore" });
  await new Promise((r) => setTimeout(r, 900));
  const gh = fakeGitHub();
  const browser = await chromium.launch();
  const errors = [];
  const newPage = async ({ width = 1300, scheme = "light", token = "ghp_e2efaketoken" } = {}) => {
    const ctx = await browser.newContext({ viewport: { width, height: 900 }, colorScheme: scheme });
    await ctx.addInitScript((tok) => {
      try {
        if (!sessionStorage.getItem("e2e-init")) {
          sessionStorage.setItem("e2e-init", "1");
          localStorage.setItem("mpstruc-curator-token-v1", tok);
          localStorage.setItem("mpstruc-push-step-notice-v1", "1");
        }
      } catch { /* storage blocked */ }
    }, token);
    await ctx.route("https://api.github.com/**", gh.route);
    // GitHub Pages: always the old copy of data/curation.json.
    await ctx.route(`http://127.0.0.1:${port}/${CUR}*`, (route) => route.fulfill({ status: 200, contentType: "application/json", body: seedText }));
    // Keep the test offline: no 3D models, pictures or fonts from other hosts.
    await ctx.route(/^https:\/\/(?!api\.github\.com)/, (route) => route.abort());
    const page = await ctx.newPage();
    page.setDefaultTimeout(15000);
    page.on("pageerror", (e) => errors.push(e.message));
    return { ctx, page };
  };
  const base = `http://127.0.0.1:${port}/mpstruc.html`;
  const putCount = () => gh.puts.filter((p) => p.status === 200).length;
  const waitPuts = async (page, n, ms = 20000) => {
    const t0 = Date.now();
    while (putCount() < n && Date.now() - t0 < ms) await page.waitForTimeout(100);
    await page.waitForFunction(() => !document.querySelector(".mp-saving"), null, { timeout: ms }).catch(() => {});
    await page.waitForTimeout(150);
  };
  const clearToasts = (page) => page.evaluate(() => document.querySelectorAll(".mp-toast").forEach((t) => t.remove()));
  const toastText = (page) => page.evaluate(() => [...document.querySelectorAll(".mp-toast")].map((t) => t.textContent).join(" | "));
  const signedIn = (page) => page.waitForSelector("#mp-whoami:not([hidden])", { timeout: 30000 });

  try {
    const { page, ctx } = await newPage();
    console.log(`Suggestions used: ${A.pdb} (full flow, owner ${OWNER}), ${B.pdb} (undo), ${C.pdb} (reject); old approved entry: ${OLD}`);

    // ---- 1. Approve on the Automation tab: confirmed, to Editing, in one commit ----
    console.log("1. Automation › Approve");
    await page.goto(`${base}#/automation/card/${A.pdb}`);
    await signedIn(page);
    await page.locator(`#act-approve-${A.pdb}`).click();
    await waitPuts(page, 1);
    ok(putCount() === 1, "one commit for the approval", gh.puts.map((p) => p.message));
    ok(gh.entry(A.pdb)?.status === "editing", "saved with status 'editing'", gh.entry(A.pdb));
    ok(gh.entry(A.pdb)?.placement === A.placement && gh.entry(A.pdb)?.subgroup === A.subgroup, "keeps the suggested placement");
    ok(/confirm/.test(gh.puts[0].message), "commit message says confirm", gh.puts[0].message);
    ok(/Editing/.test(await toastText(page)), "toast points to Editing", await toastText(page));
    ok(await page.locator(`#c-${A.pdb} .mp-badge.editing`).count() > 0, "the card says In editing");
    await clearToasts(page);

    // ---- 2. The Editing tab lists it with the full editor ----
    console.log("2. Decisions › Editing");
    await page.locator('.mp-tabs a[data-tab="editing"]').click();
    await page.waitForSelector(`#ed-${A.pdb}-form`);
    ok(await page.locator('.mp-tabs a[data-tab="editing"]').getAttribute("aria-current") === "page", "Editing tab is current");
    ok(await page.inputValue(`#ed-${A.pdb}-name`) !== "", "editor prefilled from the suggestion", await page.inputValue(`#ed-${A.pdb}-name`));
    ok(await page.locator(`#ed-${A.pdb}-approve`).count() === 1, "the editor's button is Approve");
    const order = await page.evaluate(() => [...document.querySelectorAll(".mp-pipe .mp-pipe-t")].map((x) => x.textContent));
    ok(order.indexOf("Editing") >= 0 && order.indexOf("Editing") < order.indexOf("Approve"), "steps: Editing comes before Approve", order);
    await page.locator("#mp-rej-tab").click();
    const menu = await page.evaluate(() => [...document.querySelectorAll("#mp-rej-menu [role=menuitem]")].map((a) => a.getAttribute("href")));
    ok(menu.indexOf("#/editing") >= 0 && menu.indexOf("#/editing") < menu.indexOf("#/approved"), "Decisions menu: Editing before Approved", menu);
    await page.keyboard.press("Escape");

    // ---- 3. Unsaved edits are kept in this browser across a reload ----
    console.log("3. Drafts restore");
    await page.fill(`#ed-${A.pdb}-name`, "Draft name typed before a reload");
    await page.reload();
    await signedIn(page);
    await page.waitForSelector(`#ed-${A.pdb}-form`);
    ok(await page.inputValue(`#ed-${A.pdb}-name`) === "Draft name typed before a reload", "typed name restored after reload", await page.inputValue(`#ed-${A.pdb}-name`));
    ok(/unsaved changes from earlier are back/i.test(await page.locator(`#ed-${A.pdb}-form`).textContent()), "says the changes are restored");
    ok(putCount() === 1, "a draft is not saved to GitHub");

    // ---- 4. Edit every field, then Approve: one commit, to Approved with the edits ----
    console.log("4. Edit every field and approve");
    const typed = {
      name: "E2E name with <sub>2</sub>", species: "Escherichia coli K-12", expressedInSpecies: "Homo sapiens (HEK293)",
      resolution: "2.85", description: "Cryo-EM structure\nwith bound ATP, 3.10 &Aring;: 9ZZZ", relatedLine: "in nanodiscs, 2.85 &Aring;",
      "bibliography-pubMedId": "39012345", "bibliography-year": "2025", "bibliography-doi": "10.1038/s41586-026-01234-5",
      "bibliography-authors": "Smith AB, Jones C", "bibliography-title": "A test title", "bibliography-journal": "Nature",
      "bibliography-volume": "640", "bibliography-issue": "8001", "bibliography-pages": "100-110", note: "checked by the e2e test",
    };
    const F = (k) => `#ed-${A.pdb}-${k}`;
    await page.selectOption(F("placement"), "related");
    await page.fill(F("owner"), OWNER);
    await page.selectOption(F("taxonomicDomain"), "Bacteria");
    for (const [k, v] of Object.entries(typed)) await page.fill(F(k), v);
    await page.fill(F("relnew"), "9ZZZ");
    await page.press(F("relnew"), "Enter");
    await page.locator(F("approve")).click();
    await waitPuts(page, 2);
    let e = gh.entry(A.pdb);
    ok(putCount() === 2, "one commit for Approve with the edits", gh.puts.map((p) => p.message));
    ok(e?.status === "approved", "status approved", e?.status);
    ok(e?.placement === "related" && e?.owner === OWNER && e?.subgroup === A.subgroup, "placement, owner and subfamily saved", [e?.placement, e?.owner, e?.subgroup]);
    const m = e?.mpEdited || {}, bib = m.bibliography || {};
    ok(m.name === "E2E name with <sub>2</sub>" && m.species === typed.species && m.expressedInSpecies === typed.expressedInSpecies, "name, species, host saved", m);
    ok(m.taxonomicDomain === "Bacteria" && m.resolution === "2.85", "domain and resolution saved", [m.taxonomicDomain, m.resolution]);
    ok(m.description === "Cryo-EM structure<br /> with bound ATP, 3.10 &Aring;: 9ZZZ", "method and description lines saved", m.description);
    ok(m.relatedLine === typed.relatedLine, "related line saved", m.relatedLine);
    ok(bib.pubMedId === "39012345" && bib.year === "2025" && bib.doi === typed["bibliography-doi"] && bib.authors === typed["bibliography-authors"]
       && bib.title === "A test title" && bib.journal === "Nature" && bib.volume === "640" && bib.issue === "8001" && bib.pages === "100-110", "paper saved", { bib, base: e?.mp?.bibliography });
    ok(JSON.stringify(m.related) === '["9ZZZ"]', "related PDB entries saved", m.related);
    ok(e?.note === typed.note, "note saved", e?.note);
    ok(!("ligandNotes" in m) && !("pdbTitle" in m), "mpEdited holds only the listing fields", Object.keys(m));
    ok(e?.confirmed && e.confirmed.by === "andyyjiang", "remembers who confirmed it", e?.confirmed);
    ok(/Approved/.test(await toastText(page)), "toast says approved", await toastText(page));
    ok(await page.locator(`#c-${A.pdb}`).count() === 0, "it left the Editing list");
    await clearToasts(page);
    await page.goto(`${base}#/approved`);
    await page.waitForSelector(`#c-${A.pdb}`);
    ok(/E2E name with/.test(await page.locator(`#c-${A.pdb} .mp-rej-name`).textContent()), "Approved lists it with the edited name");
    ok(await page.locator(`#c-${A.pdb} .mp-badge.edited`).count() === 1, "marked Edited");

    // ---- 4b. Copy: the listing, then Family › Subfamily, Master protein and PubMed ID ----
    console.log("4b. Copy text includes family, master protein and PubMed ID");
    await ctx.grantPermissions(["clipboard-read", "clipboard-write"], { origin: `http://127.0.0.1:${port}` });
    const sgRec = db.groups.flatMap((g) => g.subgroups.map((sg) => ({ g, sg }))).find((x) => x.sg.k === A.subgroup);
    const strip = (t) => String(t || "").replace(/<[^>]*>/g, "");
    const readClip = (pg) => pg.evaluate(async () => {
      const out = { plain: "", html: "" };
      for (const item of await navigator.clipboard.read()) {
        if (item.types.includes("text/plain")) out.plain = await (await item.getType("text/plain")).text();
        if (item.types.includes("text/html")) out.html = await (await item.getType("text/html")).text();
      }
      return out;
    });
    const copyAndRead = async (pg, sel) => { await pg.evaluate(() => navigator.clipboard.writeText("")); await pg.locator(sel).first().click(); await pg.waitForTimeout(300); return readClip(pg); };
    let clip = await copyAndRead(page, `#c-${A.pdb} .mp-copy`);
    let lines = clip.plain.split("\n");
    const famRe = new RegExp(`^Family: .+ › Subfamily: .+$`);
    ok(lines.some((l) => famRe.test(l)) && clip.plain.includes(strip(sgRec?.g.name).slice(0, 12)), "Approved copy: Family › Subfamily line", clip.plain);
    ok(lines.includes(`Master protein: ${OWNER}`), "Approved copy: Master protein is the owner", clip.plain);
    ok(lines.includes("PubMed ID: 39012345"), "Approved copy: PubMed ID from the curator's edit", clip.plain);
    ok(lines.findIndex((l) => l.startsWith("Family:")) > 0 && /E2E name with/.test(lines[0]), "the labelled lines come after the listing", lines);
    ok(/Family: .*›.*Subfamily:/.test(clip.html) && /Master protein: /.test(clip.html) && /PubMed ID: 39012345/.test(clip.html)
       && (clip.html.match(/background-color: #d4f7c5/g) || []).length === lines.length, "HTML copy has the same labelled lines, highlighted like the rest", clip.html);
    // A daughter suggestion on the Automation tab: its own PMID and the parent it goes under.
    const DAU = cands.find((c) => c.placement === "daughter" && ![A, B, C].includes(c) && !seed.entries[c.pdb] && c.ownerPdb && /^\d+$/.test(c.pmid || "") && c.subgroup && c.mp);
    if (DAU) {
      await page.goto(`${base}#/automation/card/${DAU.pdb}`);
      await page.waitForSelector(`#c-${DAU.pdb} .mp-copy`);
      clip = await copyAndRead(page, `#c-${DAU.pdb} .mp-copy`);
      lines = clip.plain.split("\n");
      ok(lines.includes(`Master protein: ${DAU.ownerPdb}`) && lines.includes(`PubMed ID: ${(DAU.mp.bibliography && DAU.mp.bibliography.pubMedId) || DAU.pmid}`)
         && lines.some((l) => famRe.test(l)), `Automation copy of daughter ${DAU.pdb}: family, master and PubMed ID`, clip.plain);
    }
    // A related suggestion listed under a daughter: names the daughter it is listed under and
    // that daughter's parent as the master protein (not the daughter).
    const byPdb = new Map(cands.map((c) => [c.pdb, c]));
    const REL = cands.find((c) => c.placement === "related" && ![A, B, C].includes(c) && !seed.entries[c.pdb] && c.subgroup && c.mp
      && byPdb.get(c.ownerPdb)?.placement === "daughter" && !seed.entries[c.ownerPdb] && byPdb.get(c.ownerPdb).ownerPdb
      && !(db.groups || []).some((g) => g.subgroups.some((sg) => sg.parents.some((p) => (p.d || []).some((e) => e.pdb.toUpperCase() === c.ownerPdb) || p.pdb.toUpperCase() === c.ownerPdb))));
    if (REL) {
      const master = byPdb.get(REL.ownerPdb).ownerPdb;
      await page.goto(`${base}#/automation/card/${REL.pdb}`);
      await page.waitForSelector(`#c-${REL.pdb} .mp-copy`);
      clip = await copyAndRead(page, `#c-${REL.pdb} .mp-copy`);
      lines = clip.plain.split("\n");
      ok(lines.includes(`Listed under: ${REL.ownerPdb}`) && lines.includes(`Master protein: ${master}`) && !lines.includes(`Master protein: ${REL.ownerPdb}`),
         `Automation copy of related ${REL.pdb} under daughter ${REL.ownerPdb}: master protein is ${master}`, clip.plain);
    } else ok(false, "found a related suggestion listed under a daughter to test");
    const PAR = cands.find((c) => c.placement === "parent" && ![A, B, C].includes(c) && !seed.entries[c.pdb] && c.subgroup && c.mp);
    if (PAR) {
      await page.goto(`${base}#/automation/card/${PAR.pdb}`);
      await page.waitForSelector(`#c-${PAR.pdb} .mp-copy`);
      clip = await copyAndRead(page, `#c-${PAR.pdb} .mp-copy`);
      ok(clip.plain.split("\n").some((l) => famRe.test(l)) && !/Master protein:/.test(clip.plain), `Automation copy of new parent ${PAR.pdb}: family, no master protein`, clip.plain);
    }
    await page.goto(`${base}#/approved`);
    await page.waitForSelector(`#c-${A.pdb}`);

    // ---- 5. Undo: Approved -> Editing (keeps the edits), then approve again ----
    console.log("5. Undo: Approved back to Editing");
    await page.locator(`#ap-toedit-${A.pdb}`).click();
    await waitPuts(page, 3);
    e = gh.entry(A.pdb);
    ok(e?.status === "editing" && e?.mpEdited?.name === "E2E name with <sub>2</sub>" && e?.owner === OWNER, "back in Editing with its edits", e && { status: e.status, owner: e.owner });
    await clearToasts(page);
    await page.goto(`${base}#/editing/${A.pdb}`);
    await page.waitForSelector(`#ed-${A.pdb}-form`);
    ok(await page.inputValue(F("name")) === "E2E name with <sub>2</sub>" && await page.inputValue(F("owner")) === OWNER, "the editor shows the saved edits");
    await page.locator(F("approve")).click();
    await waitPuts(page, 4);
    ok(gh.entry(A.pdb)?.status === "approved" && gh.entry(A.pdb)?.mpEdited?.name === "E2E name with <sub>2</sub>", "approved again with the same edits");
    // Alt+Z right after Approve in Editing moves it back to Editing too.
    await page.waitForTimeout(200);
    await page.keyboard.press("Alt+z");
    await waitPuts(page, 5);
    ok(gh.entry(A.pdb)?.status === "editing", "Alt+Z after Approve: back to Editing", gh.entry(A.pdb)?.status);
    await clearToasts(page);

    // ---- 6. Undo: Editing -> Automation ----
    console.log("6. Undo: Editing back to Automation");
    await page.goto(`${base}#/automation/card/${B.pdb}`);
    await page.locator(`#act-approve-${B.pdb}`).click();
    await waitPuts(page, 6);
    ok(gh.entry(B.pdb)?.status === "editing", `${B.pdb} confirmed`);
    await clearToasts(page);
    await page.goto(`${base}#/editing`);
    await page.locator(`#edv-back-${B.pdb}`).click();
    await waitPuts(page, 7);
    ok(gh.entry(B.pdb) === undefined, "Back to Automation removes the decision", gh.entry(B.pdb));
    ok(await page.locator(`#c-${B.pdb}`).count() === 0, "gone from the Editing list");
    await clearToasts(page);
    await page.goto(`${base}#/automation/card/${B.pdb}`);
    await page.waitForSelector(`#act-approve-${B.pdb}`);
    ok(true, "Approve is offered again on its Automation card");
    // The toast's Undo after confirming also works.
    await page.locator(`#act-approve-${B.pdb}`).click();
    await waitPuts(page, 8);
    await page.locator(".mp-toast button", { hasText: "Undo" }).first().click();
    await waitPuts(page, 9);
    ok(gh.entry(B.pdb) === undefined, "toast Undo after Approve on Automation: back to To decide");
    await clearToasts(page);

    // ---- 7. Quick reject still works and lands in Rejected ----
    console.log("7. Quick reject");
    await page.goto(`${base}#/automation/card/${C.pdb}`);
    await page.locator(`#act-reject-${C.pdb}`).click();
    await page.selectOption(`#rej-reason-${C.pdb}`, { index: 1 });
    await page.locator(`form.mp-reject[data-pdb="${C.pdb}"] button[type=submit]`).click();
    await waitPuts(page, 10);
    ok(gh.entry(C.pdb)?.status === "rejected", "rejected");
    await clearToasts(page);

    // ---- 8. Approved editor: saves show at once, survive reloads with old static data, keep earlier edits ----
    console.log(`8. Approved editor saves (${OLD})`);
    const O = (k) => `#ed-${OLD}-${k}`;
    const savedBefore = seed.entries[OLD].mpEdited;
    await page.goto(`${base}#/approved/edit/${OLD}`);
    await page.waitForSelector(O("form"));
    if (savedBefore && savedBefore.name) ok(await page.inputValue(O("name")) === savedBefore.name.replace(/&quot;/g, '"'), "an edit saved before this fix (with ligandNotes) shows again", [await page.inputValue(O("name")), savedBefore.name]);
    await page.fill(O("species"), "Species saved first");
    await page.locator(`${O("form")} button[type=submit]`).click();
    await waitPuts(page, 11);
    ok(gh.entry(OLD)?.mpEdited?.species === "Species saved first", "first save written");
    await page.locator(`#ap-edit-${OLD}`).click();
    await page.waitForSelector(O("form"));
    ok(await page.inputValue(O("species")) === "Species saved first", "editor shows the saved species right after saving", await page.inputValue(O("species")));
    // Second save while the fake API still answers with the previous file for 3 s.
    gh.lagMs = 3000;
    await page.fill(O("name"), "Name saved second");
    await page.fill(O("resolution"), "3.00");
    await page.locator(`${O("form")} button[type=submit]`).click();
    await waitPuts(page, 12);
    gh.lagMs = 0;
    e = gh.entry(OLD);
    ok(e?.mpEdited?.name === "Name saved second" && e?.mpEdited?.species === "Species saved first" && e?.mpEdited?.resolution === "3.00",
       "second save (API lagging) keeps the first edit", e?.mpEdited && { name: e.mpEdited.name, species: e.mpEdited.species, res: e.mpEdited.resolution });
    ok(!/just edited by/.test(await toastText(page)), "no 'just edited by' refusal", await toastText(page));
    ok(/Name saved second/.test(await page.locator(`#c-${OLD} .mp-rej-name`).textContent()), "row shows the new name at once");
    await clearToasts(page);
    // Reload: GitHub Pages still serves the old file, and the API lags for a moment.
    gh.lagMs = 2000; gh.at = Date.now();
    await page.reload();
    await signedIn(page);
    await page.waitForSelector(`#ap-edit-${OLD}`);
    ok(/Name saved second/.test(await page.locator(`#c-${OLD} .mp-rej-name`).textContent()), "after reload the row shows the saved name");
    await page.locator(`#ap-edit-${OLD}`).click();
    await page.waitForSelector(O("form"));
    ok(await page.inputValue(O("name")) === "Name saved second" && await page.inputValue(O("species")) === "Species saved first", "after reload the editor shows both saved fields");
    gh.lagMs = 0;
    await page.locator(`${O("form")} [data-ed="cancel"]`).click();

    // ---- 9. A failed write says so and keeps what was typed ----
    console.log("9. Failed write");
    await page.locator(`#ap-edit-${OLD}`).click();
    await page.waitForSelector(O("form"));
    await page.fill(O("name"), "Name that fails to save");
    const failRoute = (route) => (route.request().method() === "PUT" ? route.fulfill({ status: 500, contentType: "application/json", body: '{"message":"boom"}' }) : route.fallback());
    await ctx.route(`https://api.github.com${REPO}/contents/**`, failRoute);
    const n0 = putCount();
    await page.locator(`${O("form")} button[type=submit]`).click();
    await page.waitForFunction(() => /Could not save/.test(document.querySelector(".mp-toasts")?.textContent || ""), null, { timeout: 15000 }).catch(() => {});
    ok(/Could not save/.test(await toastText(page)), "error toast shown", await toastText(page));
    ok(putCount() === n0, "nothing written");
    await page.waitForSelector(O("form"));
    ok(await page.inputValue(O("name")) === "Name that fails to save", "the form comes back with what was typed");
    await ctx.unroute(`https://api.github.com${REPO}/contents/**`, failRoute);
    await page.locator(`${O("form")} [data-ed="cancel"]`).click();
    await clearToasts(page);

    // ---- 9b. Unsaved drafts: two tabs, and a reload while a save is running ----
    console.log("9b. Drafts in two tabs; reload during a save");
    const [D, E] = free.slice(3);
    for (const x of [D, E]) {
      await page.goto(`${base}#/automation/card/${x.pdb}`);
      const n = putCount();
      await page.locator(`#act-approve-${x.pdb}`).click();
      await waitPuts(page, n + 1);
      await clearToasts(page);
    }
    const tab2 = await ctx.newPage();
    tab2.on("pageerror", (e) => errors.push(e.message));
    await page.goto(`${base}#/editing/${D.pdb}`); await page.waitForSelector(`#ed-${D.pdb}-form`);
    await tab2.goto(`${base}#/editing/${E.pdb}`); await signedIn(tab2); await tab2.waitForSelector(`#ed-${E.pdb}-form`);
    await page.fill(`#ed-${D.pdb}-species`, "Species typed in tab 1");
    await tab2.fill(`#ed-${E.pdb}-species`, "Species typed in tab 2");
    const stored = await page.evaluate(() => Object.keys(JSON.parse(localStorage.getItem("mpstruc-edit-drafts-v1") || "{}")));
    ok(stored.includes(D.pdb) && stored.includes(E.pdb), "both tabs' drafts are stored", stored);
    await tab2.close();
    await page.reload(); await signedIn(page); await page.waitForSelector(`#ed-${D.pdb}-form`);
    ok(await page.inputValue(`#ed-${D.pdb}-species`) === "Species typed in tab 1", "tab 1's draft comes back after a reload");
    // The API serves the file from before the last save, so Approve waits; reload meanwhile.
    gh.lagMs = 60000; gh.at = Date.now();
    const nd = putCount();
    await page.locator(`#ed-${D.pdb}-approve`).click();
    await page.waitForTimeout(1500);
    const mid = await page.evaluate(() => Object.keys(JSON.parse(localStorage.getItem("mpstruc-edit-drafts-v1") || "{}")));
    ok(mid.includes(D.pdb), "the draft stays stored while the save runs", mid);
    await page.reload(); await signedIn(page);
    gh.lagMs = 0;
    await page.goto(`${base}#/editing/${D.pdb}`); await page.waitForSelector(`#ed-${D.pdb}-form`);
    ok(putCount() === nd && await page.inputValue(`#ed-${D.pdb}-species`) === "Species typed in tab 1", "after a reload mid-save the typed species is still there");
    await page.locator(`#ed-${D.pdb}-approve`).click();
    await waitPuts(page, nd + 1);
    ok(gh.entry(D.pdb)?.mpEdited?.species === "Species typed in tab 1", "Approve then saves it", gh.entry(D.pdb)?.mpEdited);
    await page.waitForTimeout(500);
    const after = await page.evaluate(() => Object.keys(JSON.parse(localStorage.getItem("mpstruc-edit-drafts-v1") || "{}")));
    ok(!after.includes(D.pdb) && after.includes(E.pdb), "saved draft removed, the other tab's kept", after);
    await clearToasts(page);

    // ---- 10. Phone width and dark mode ----
    console.log("10. Phone (375 px) and dark mode");
    const phone = await newPage({ width: 375, scheme: "dark" });
    await phone.page.goto(`${base}#/editing/${A.pdb}`);
    await signedIn(phone.page);
    await phone.page.waitForSelector(`#ed-${A.pdb}-form`);
    const fit = await phone.page.evaluate(() => ({ sw: document.documentElement.scrollWidth, w: window.innerWidth,
      bg: getComputedStyle(document.body).backgroundColor }));
    ok(fit.sw <= fit.w, "no sideways scrolling at 375 px", fit);
    ok(/rgb\((\d{1,2}), (\d{1,2}), (\d{1,2})\)/.test(fit.bg), "dark background in dark mode", fit.bg);
    await phone.ctx.close();

    // ---- 11. Curator colours: choose one, see Editing rows marked per curator ----
    console.log("11. Curator colours");
    const [G, H] = free.slice(5);
    if (!G || !H) throw new Error("not enough undecided suggestions for the colour test");
    await page.goto(`${base}#/curators`);
    await page.waitForSelector("#mp-mycolor");
    ok(await page.locator("#mp-mycolor input[name=color][type=radio]").count() === 11, "ten preset swatches and Custom");
    ok(/picked for you/.test(await page.locator(".mp-mycolor").textContent()), "says the colour was picked for them until they choose");
    const nc = putCount();
    await page.locator("label.mp-swatch", { has: page.locator("#mp-color-7") }).click();
    const pick = await page.inputValue("#mp-color-7");
    await page.locator("#mp-mycolor-save").click();
    await waitPuts(page, nc + 1);
    ok(gh.doc().curators?.andyyjiang?.color === pick, "colour saved in curation.json under curators", gh.doc().curators);
    ok(gh.doc().log.at(-1).action === "color" && /colour/i.test(gh.puts.at(-1).message), "logged and committed", gh.puts.at(-1).message);
    ok(Object.keys(gh.doc().entries).length === Object.keys(JSON.parse(gh.puts.at(-2).text).entries).length, "entries untouched by the colour save");
    ok(/Saved/.test(await page.locator("#mp-mycolor-note").textContent()), "says it is saved");
    ok(await page.evaluate(() => document.activeElement?.matches("#mp-mycolor input[name=color]:checked")), "focus stays on the chosen swatch after saving",
      await page.evaluate(() => document.activeElement?.outerHTML.slice(0, 120)));
    ok(!(await page.locator(".mp-mycolor-preview").getAttribute("aria-live")), "the preview is not a live region (the note is)");
    ok(await page.locator("#mp-mycolor-save").isDisabled(), "Save is off again until a different colour is picked");
    // Custom colour, through the colour input.
    await page.locator("#mp-color-input").fill("#118844");
    ok(await page.locator("#mp-color-custom").isChecked(), "typing a custom colour selects Custom");
    ok(!(await page.locator("#mp-mycolor-save").isDisabled()), "Save offered for the custom colour");
    // Confirm G as curator A (andyyjiang).
    await page.goto(`${base}#/automation/card/${G.pdb}`);
    let n = putCount();
    await page.locator(`#act-approve-${G.pdb}`).click();
    await waitPuts(page, n + 1);
    await clearToasts(page);
    // Curator B confirms H, in another browser, without choosing a colour.
    const bp = await newPage({ token: "ghp_e2efaketokenB" });
    bp.page.on("pageerror", (e) => errors.push(e.message));
    await bp.page.goto(`${base}#/automation/card/${H.pdb}`);
    await signedIn(bp.page);
    n = putCount();
    await bp.page.locator(`#act-approve-${H.pdb}`).click();
    await waitPuts(bp.page, n + 1);
    ok(gh.entry(H.pdb)?.by === "second-curator", "B confirmed H", gh.entry(H.pdb));
    ok(gh.doc().curators?.andyyjiang?.color === pick, "B's save keeps A's colour", gh.doc().curators);
    // B moves an old approval (no confirmed record) back to Editing: it stays credited to its curator.
    if (OLD2) {
      const who = seed.entries[OLD2].by;
      await clearToasts(bp.page);
      await bp.page.goto(`${base}#/approved`);
      await bp.page.waitForSelector(`#ap-toedit-${OLD2}`);
      n = putCount();
      await bp.page.locator(`#ap-toedit-${OLD2}`).click();
      await waitPuts(bp.page, n + 1);
      const e2 = gh.entry(OLD2);
      ok(e2?.status === "editing" && e2.by === "second-curator" && e2.confirmed?.by === who, "Back to Editing keeps who confirmed it", e2 && { by: e2.by, confirmed: e2.confirmed });
      await bp.page.goto(`${base}#/editing`);
      await bp.page.waitForSelector(`#c-${OLD2}`);
      ok(await bp.page.locator(`#c-${OLD2}`).getAttribute("data-curator") === who, "its Editing row shows the original curator's colour");
    } else console.log("  (no old approved entry for the Back to Editing check)");
    await bp.ctx.close();
    // A sees both rows in Editing, each in its curator's colour.
    const rowInfo = async (pg, pdb) => pg.evaluate((id) => {
      const el = document.getElementById(`c-${id}`);
      if (!el) return null;
      const chip = el.querySelector(".mp-cur-head");
      return { curator: el.dataset.curator, border: getComputedStyle(el).borderLeftColor, bw: getComputedStyle(el).borderLeftWidth,
               chip: chip ? chip.textContent.trim() : "", chipBg: chip ? getComputedStyle(chip).backgroundColor : "", chipInk: chip ? getComputedStyle(chip).color : "" };
    }, pdb);
    const hexOf = (rgb) => `#${(rgb.match(/\d+/g) || []).slice(0, 3).map((v) => Number(v).toString(16).padStart(2, "0")).join("")}`;
    const lum = (hex) => { const c = [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16) / 255).map((v) => (v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4)); return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]; };
    const ratio = (a, b) => { const [x, y] = [lum(a), lum(b)].sort((p, q) => q - p); return (x + 0.05) / (y + 0.05); };
    await page.goto(`${base}#/editing`);
    await page.reload(); // pick up B's save
    await signedIn(page);
    await page.waitForSelector(`#c-${H.pdb}`);
    const ga = await rowInfo(page, G.pdb), hb = await rowInfo(page, H.pdb);
    ok(ga?.curator === "andyyjiang" && /Test Curator/.test(ga.chip), "A's row names A", ga);
    ok(hb?.curator === "second-curator" && /Second Curator/.test(hb.chip), "B's row names B", hb);
    ok(ga && hexOf(ga.border) === pick && parseFloat(ga.bw) >= 4, "A's row has A's chosen colour as its stripe", [ga?.border, pick]);
    ok(ga && hb && ga.border !== hb.border, "B's row has a different colour", [ga?.border, hb?.border]);
    ok(ga && ratio(hexOf(ga.chipBg), hexOf(ga.chipInk)) >= 4.5 && hb && ratio(hexOf(hb.chipBg), hexOf(hb.chipInk)) >= 4.5, "chip text is legible (4.5:1)");
    const legend = await page.locator(".mp-cur-legend").textContent();
    ok(/Test Curator/.test(legend) && /Second Curator/.test(legend), "legend lists both curators", legend);
    await page.selectOption("#mp-edv-cur", "second-curator");
    ok(await page.locator(`#c-${H.pdb}`).count() === 1 && await page.locator(`#c-${G.pdb}`).count() === 0, "filter by curator");
    await page.selectOption("#mp-edv-cur", "");
    // Approving keeps the marker (from the confirmed record).
    await page.goto(`${base}#/editing/${G.pdb}`);
    await page.waitForSelector(`#ed-${G.pdb}-form`);
    n = putCount();
    await page.locator(`#ed-${G.pdb}-approve`).click();
    await waitPuts(page, n + 1);
    await clearToasts(page);
    await page.goto(`${base}#/approved`);
    await page.waitForSelector(`#c-${G.pdb}`);
    ok(await page.locator(`#c-${G.pdb}`).getAttribute("data-curator") === "andyyjiang", "Approved row keeps the confirming curator's colour");
    // The Curators table shows each colour.
    await page.goto(`${base}#/curators`);
    await page.waitForSelector(".mp-table .mp-cur-chip");
    ok(/Second Curator/.test(await page.locator(".mp-table").textContent()), "Curators table lists B with a colour chip");
    // Default colours avoid each other and chosen colours while palette slots are free.
    const tableColors = await page.evaluate(() => [...document.querySelectorAll(".mp-table .mp-cur-chip")].map((c) => c.getAttribute("style")));
    ok(tableColors.length <= 10 && new Set(tableColors).size === tableColors.length, "every curator in the table has a different colour", tableColors);
    // Upload to mpstruc (#/notinmpstruc): a pushed structure shows who confirmed it.
    const doc = gh.doc();
    doc.entries[G.pdb] = { ...doc.entries[G.pdb], pushed: { at: new Date().toISOString(), by: "andyyjiang", byName: "Test Curator" } };
    gh.set(JSON.stringify(doc, null, 2) + "\n");
    const errsBefore = errors.length;
    await page.goto(`${base}#/notinmpstruc`);
    await page.reload();
    await signedIn(page);
    await page.waitForSelector(`.mp-ready-row#c-${G.pdb}`);
    ok(errors.length === errsBefore, "Upload to mpstruc renders without page errors", errors.slice(errsBefore));
    ok(/Confirmed by/.test(await page.locator(`#c-${G.pdb} .mp-rej-facts`).textContent())
      && await page.locator(`#c-${G.pdb} .mp-rej-facts .mp-cur-chip`).count() === 1, "Upload to mpstruc shows the Confirmed by chip");
    ok(await page.locator(`#c-${G.pdb}`).getAttribute("data-curator") === "andyyjiang", "Upload to mpstruc row carries the curator's colour");
    // Phone and dark mode: the rows still fit and the colours stay visible on the dark surface.
    const ph = await newPage({ width: 375, scheme: "dark" });
    await ph.page.goto(`${base}#/editing`);
    await signedIn(ph.page);
    await ph.page.waitForSelector(`#c-${H.pdb}`);
    const dk = await rowInfo(ph.page, H.pdb);
    const fit2 = await ph.page.evaluate(() => ({ sw: document.documentElement.scrollWidth, w: window.innerWidth }));
    ok(fit2.sw <= fit2.w, "Editing with colours: no sideways scrolling at 375 px", fit2);
    ok(dk && ratio(hexOf(dk.border), "#161616") >= 3, "stripe stands out on the dark surface (3:1)", dk);
    ok(dk && ratio(hexOf(dk.chipBg), hexOf(dk.chipInk)) >= 4.5, "dark-mode chip text is legible", dk);
    await ph.page.goto(`${base}#/curators`);
    await ph.page.waitForSelector("#mp-mycolor");
    const fit3 = await ph.page.evaluate(() => ({ sw: document.documentElement.scrollWidth, w: window.innerWidth }));
    ok(fit3.sw <= fit3.w, "My colour: no sideways scrolling at 375 px", fit3);
    await ph.page.goto(`${base}#/notinmpstruc`);
    await ph.page.waitForSelector(`.mp-ready-row#c-${G.pdb} .mp-cur-chip`);
    const fit4 = await ph.page.evaluate(() => ({ sw: document.documentElement.scrollWidth, w: window.innerWidth }));
    ok(fit4.sw <= fit4.w, "Upload to mpstruc with the Confirmed by chip: no sideways scrolling at 375 px (dark)", fit4);
    await ph.ctx.close();

    // ---- 12. Add a structure by hand ----
    console.log("12. Add a structure by hand");
    {
      const consoleErrs = [];
      const watch = (pg) => pg.on("console", (msg) => {
        // Requests to other hosts are aborted on purpose by this test (offline); anything else is a real error.
        if (msg.type() === "error" && !/Failed to load resource|ERR_FAILED/.test(msg.text())) consoleErrs.push(msg.text());
      });
      watch(page);
      const dbText = readFileSync(path.join(ROOT, "data/mpstruc.json"), "utf8").toUpperCase();
      const taken = (id) => dbText.includes(id) || cands.some((c) => c.pdb === id) || gh.entry(id);
      const ids = [];
      for (const a of "ZYXWV") for (const b of "QJKZ") { const id = `9${a}${b}9`; if (!taken(id)) ids.push(id); }
      const [M1, M2, M3] = ids;
      const SUG = free.find((c) => !gh.entry(c.pdb));
      const OFFICIAL = parentsOf.get(A.subgroup)[0];
      const otherSg = [...parentsOf.keys()].find((k) => k !== A.subgroup && (parentsOf.get(k) || []).length);
      console.log(`  manual IDs ${M1} (typed), ${M2} (from RCSB fixture), ${M3} (find link); suggestion ${SUG.pdb}; official ${OFFICIAL}`);
      const AF = (k) => `#add-${k}`;
      const lookup = async (id) => {
        await page.fill(AF("pdb"), id);
        await page.locator("#mp-add-lookup").click();
      };
      const idErr = async () => (await page.locator(`${AF("pdb")}-err`).textContent()).trim();
      const inView = (sel) => page.evaluate((q) => { const el = document.querySelector(q), bar = document.querySelector("#mp-add-form .mp-ed-bar");
        if (!el) return false; const r = el.getBoundingClientRect(), b = bar ? bar.getBoundingClientRect() : { top: innerHeight };
        return r.top >= 0 && r.bottom <= innerHeight && (bar && bar.contains(el) ? true : r.bottom <= b.top + 1); }, sel);

      // Entry points
      await page.goto(`${base}#/automation`);
      await page.waitForSelector(".mp-add-link a[href='#/editing/add']");
      ok(true, "Automation tab links to Add a structure");
      await page.goto(`${base}#/editing`);
      await page.waitForSelector(".mp-add-link a[href='#/editing/add']");
      ok(true, "Editing tab links to Add a structure");
      await page.goto(`${base}#/`);
      await page.waitForSelector(".mp-add-link a[href='#/editing/add']");
      ok(true, "Database tab links to Add a structure (signed in)");

      // Refusals
      await page.goto(`${base}#/editing/add`);
      await page.waitForSelector(AF("pdb"));
      ok(await page.evaluate(() => document.activeElement?.id) === "add-pdb", "the PDB ID field has focus");
      await lookup("ABCD");
      await page.waitForFunction(() => document.getElementById("add-pdb-err")?.textContent.trim());
      ok(/not a PDB ID/.test(await idErr()) && await page.getAttribute(AF("pdb"), "aria-invalid") === "true", "a bad ID is refused", await idErr());
      await lookup(OFFICIAL);
      await page.waitForFunction((id) => document.getElementById("add-pdb-err")?.textContent.includes(id), OFFICIAL);
      ok(/already in mpstruc/.test(await idErr()) && await page.locator(`${AF("pdb")}-err a`).count() === 1, "an ID in mpstruc is refused, with a link", await idErr());
      await lookup(OLD.toLowerCase());
      await page.waitForFunction((id) => document.getElementById("add-pdb-err")?.textContent.includes(id), OLD);
      ok(/already has a decision/.test(await idErr()) && await page.getAttribute(`${AF("pdb")}-err a`, "href") === `#/find/${OLD}`, "a decided ID is refused, with a link to it", await idErr());
      await lookup(SUG.pdb);
      await page.waitForFunction((id) => document.getElementById("add-pdb-err")?.textContent.includes(id), SUG.pdb);
      ok(/this week's suggestions/.test(await idErr()) && await page.getAttribute(`${AF("pdb")}-err a`, "href") === `#/automation/card/${SUG.pdb}`, "a suggestion is refused, with a link to its card", await idErr());
      ok(putCount() === gh.puts.filter((p) => p.status === 200).length && await page.locator("#mp-add-form").count() === 0, "nothing saved, no step 2");

      // RCSB down (the test blocks it): type everything by hand.
      const n0 = putCount();
      await lookup(M1);
      await page.waitForSelector("#mp-add-form");
      ok(/Could not reach RCSB/.test(await page.locator("#mp-add-status").textContent()), "says RCSB could not be reached", await page.locator("#mp-add-status").textContent());
      ok(await page.evaluate(() => document.activeElement?.id) === "mp-add-step2", "focus moves to step 2");
      await page.locator("#mp-add-save").click();
      ok(/Not added yet/.test(await page.locator("#mp-add-msg").textContent()) && await page.getAttribute(AF("name"), "aria-invalid") === "true", "empty name and subfamily are refused");
      ok(await page.evaluate(() => document.activeElement?.id) === "add-subgroup", "focus on the first field to fix (Where it goes comes first)", await page.evaluate(() => document.activeElement?.id));
      await page.fill(AF("name"), "Manual transporter <sub>2</sub>");
      await page.fill(AF("species"), "Escherichia coli");
      await page.selectOption(AF("taxonomicDomain"), "Bacteria");
      await page.fill(AF("resolution"), "3.1");
      await page.fill(AF("description"), "cryo-EM structure");
      await page.selectOption(AF("method"), "ELECTRON MICROSCOPY");
      await page.fill(AF("released"), "2026-11-25");
      await page.fill(AF("title"), "Structure of a manual transporter");
      await page.fill(AF("bibliography-authors"), "Doe J, &amp; Roe R");
      await page.fill(AF("bibliography-year"), "2026");
      await page.fill(AF("bibliography-doi"), "https://doi.org/10.1000/xyz123");
      await page.fill(AF("related"), "8ABC, bad!");
      await page.fill(AF("note"), "added by the e2e test");
      await page.selectOption(AF("subgroup"), A.subgroup);
      await page.locator("#mp-add-save").click();
      ok(/Not a PDB ID/.test(await page.locator(`${AF("related")}-err`).textContent()), "a bad related ID is refused");
      await page.fill(AF("related"), "8ABC");
      // Re-render while typing keeps what was typed.
      await page.evaluate(() => window.dispatchEvent(new HashChangeEvent("hashchange")));
      ok(await page.inputValue(AF("name")) === "Manual transporter <sub>2</sub>", "typed fields survive a re-render");
      // Typed related IDs that are entries or suggestions of their own are refused.
      await page.fill(AF("related"), `8ABC ${OFFICIAL} ${SUG.pdb}`);
      await page.locator("#mp-add-save").click();
      const relErr = await page.locator(`${AF("related")}-err`).textContent();
      ok(/Already listed or suggested/.test(relErr) && relErr.includes(`${OFFICIAL} (in mpstruc)`) && relErr.includes(`${SUG.pdb} (a suggestion)`) && !relErr.includes("8ABC"),
         "related IDs already in mpstruc or suggested are refused", relErr);
      await page.fill(AF("related"), "8ABC");
      // Focus goes to the first field to fix in page order (Released comes before the paper's Year), and it is not hidden by the bar.
      await page.fill(AF("released"), "2026/1/1");
      await page.fill(AF("bibliography-year"), "20x");
      await page.locator("#mp-add-save").click();
      await page.waitForTimeout(900);
      ok(await page.evaluate(() => document.activeElement?.id) === "add-released" && /\(Released, Year\)/.test(await page.locator("#mp-add-msg").textContent()),
         "focus and the message follow page order", [await page.evaluate(() => document.activeElement?.id), await page.locator("#mp-add-msg").textContent()]);
      ok(await inView("#add-released") && await inView("#add-released-err") && await inView("#mp-add-msg"), "the focused field, its error and the summary are on screen");
      await page.fill(AF("released"), "2026-11-25");
      await page.fill(AF("bibliography-year"), "2026");
      await page.locator("#mp-add-save").click();
      await waitPuts(page, n0 + 1);
      let e = gh.entry(M1);
      ok(putCount() === n0 + 1, "one commit for the add", gh.puts.slice(-1).map((p) => p.message));
      ok(/^Curator andyyjiang: add .+ manually \(to Editing\)/.test(gh.puts.at(-1).message), "commit message says add manually", gh.puts.at(-1).message);
      ok(e?.status === "editing" && e.manual === true && e.added?.by === "andyyjiang" && e.added.source === "typed", "saved in Editing, marked manual with who added it", e);
      ok(e && e.placement === "parent" && e.subgroup === A.subgroup && e.owner === "", "placement saved", e && [e.placement, e.subgroup, e.owner]);
      ok(e && !("suggested" in e) && !("suggestedSubgroup" in e) && !("membrane" in e), "no suggested placement or membrane score", e && Object.keys(e));
      ok(e?.mp?.name === "Manual transporter <sub>2</sub>" && e.mp.resolution === "3.1" && e.mp.bibliography.doi === "10.1000/xyz123"
         && e.mp.bibliography.authors === "Doe J, &amp; Roe R" && JSON.stringify(e.mp.related) === '["8ABC"]', "full mp saved", e?.mp);
      ok(e?.title === "Structure of a manual transporter" && e.released === "2026-11-25" && e.res === 3.1 && e.method === "ELECTRON MICROSCOPY" && e.doi === "10.1000/xyz123",
         "snapshot fields saved", e && [e.title, e.released, e.res, e.method, e.doi]);
      ok(e?.note === "added by the e2e test", "note saved");
      const logLine = gh.doc().log.at(-1);
      ok(logLine.action === "add" && logLine.pdb === M1 && /by hand/.test(logLine.detail), "logged as add", logLine);
      await page.waitForSelector(`#ed-${M1}-form`);
      ok(/#\/editing\/[0-9A-Z]{4}$/.test(page.url()), "goes to its editor in Editing", page.url());
      ok(await page.locator(`#c-${M1} .mp-badge.manual`).count() === 1, "Editing row says Added by hand");
      ok((await page.locator(`#edv-back-${M1}`).textContent()).trim() === "Remove" && await page.locator(`#c-${M1} a[href="#/automation/card/${M1}"]`).count() === 0,
         "Editing offers Remove, not Back to Automation or the Automation card");
      ok(/added by hand/i.test(await page.locator(`#ed-${M1}-form .mp-ed-intro`).textContent()), "the editor says it was added by hand");
      ok(await page.locator(`#fb-new-${M1}`).count() === 0 && await page.locator(`#c-${M1} .mp-fb`).count() === 0, "Editing row: no 'Suggest a fix for the AI' or Re-generate");
      ok(await page.inputValue(`#ed-${M1}-name`) === "Manual transporter <sub>2</sub>", "the editor starts from what was entered");
      await clearToasts(page);

      // Editing -> Approve keeps it manual, with no invented suggestion.
      let n = putCount();
      await page.fill(`#ed-${M1}-species`, "Escherichia coli K-12");
      await page.locator(`#ed-${M1}-approve`).click();
      await waitPuts(page, n + 1);
      e = gh.entry(M1);
      ok(e?.status === "approved" && e.manual === true && e.added?.by === "andyyjiang", "approved, still marked manual", e && { status: e.status, manual: e.manual, added: e.added });
      ok(e && !("suggested" in e) && !("suggestedSubgroup" in e) && !("suggestedOwner" in e) && !("membrane" in e), "still no suggested placement after approval", e && Object.keys(e));
      ok(e?.mpEdited?.species === "Escherichia coli K-12" && e.mp.name === "Manual transporter <sub>2</sub>", "edit saved as mpEdited over the added listing");
      await clearToasts(page);
      await page.goto(`${base}#/approved`);
      await page.waitForSelector(`#c-${M1}`);
      ok(await page.locator(`#c-${M1} .mp-badge.manual`).count() === 1 && (await page.locator(`#ap-undo-${M1}`).textContent()).trim() === "Remove", "Approved row: Added by hand, Remove instead of Undo approval");
      ok(await page.locator(`#c-${M1} .mp-appr-diff`).count() === 1 && !/Placement|Subfamily/.test(await page.locator(`#c-${M1} .mp-appr-diff summary`).textContent()),
         "changes list only the edited field, no phantom placement change", await page.locator(`#c-${M1} .mp-appr-diff summary`).textContent());
      ok(await page.locator(`#c-${M1} .mp-fb`).count() === 0 && /Full listing as entered/.test(await page.locator(`#c-${M1} .mp-appr-listing summary`).textContent()),
         "Approved row: no AI feedback bar, 'Full listing as entered'");
      // Its related PDB ID cannot be added again as its own entry.
      await page.goto(`${base}#/editing/add`);
      await lookup("8ABC");
      await page.waitForFunction(() => document.getElementById("add-pdb-err")?.textContent.includes("8ABC"));
      ok(new RegExp(`related PDB entry of ${M1}`).test(await idErr()) && await page.getAttribute(`${AF("pdb")}-err a`, "href") === `#/find/${M1}`,
         "a related ID of an entry in Decisions is refused", await idErr());
      await page.goto(`${base}#/approved`);
      await page.waitForSelector(`#ap-push-${M1}`);

      // Push to the database: the Database tab shows it.
      n = putCount();
      await page.locator(`#ap-push-${M1}`).click();
      const dlg = page.locator("dialog.mp-dialog[open] button[value=ok]");
      if (await dlg.count()) await dlg.click();
      await waitPuts(page, n + 1);
      ok(isObj(gh.entry(M1)?.pushed) && gh.entry(M1).manual === true, "pushed, still manual", [gh.entry(M1)?.pushed, await toastText(page), gh.puts.at(-1).message]);
      await clearToasts(page);
      await page.goto(`${base}#/entry/NEW-${M1}`);
      await page.waitForFunction(() => /Manual transporter/.test(document.querySelector("#mpstruc-app")?.textContent || ""));
      ok(/Escherichia coli K-12/.test(await page.locator("#mpstruc-app").textContent()), "the Database tab shows the pushed entry with its edits");
      await page.goto(`${base}#/editing/add`);
      await lookup("8ABC");
      await page.waitForFunction(() => document.getElementById("add-pdb-err")?.textContent.includes("8ABC"));
      ok(/already listed in the database/.test(await idErr()) && await page.getAttribute(`${AF("pdb")}-err a`, "href") === "#/pdb/8ABC/about",
         "a related ID of a pushed entry is refused, with a link to where the database lists it", await idErr());
      await page.goto(`${base}#/notinmpstruc`);
      await page.waitForSelector(`.mp-ready-row#c-${M1}`);
      ok(/Added by hand by/.test(await page.locator(`#c-${M1} .mp-rej-facts`).textContent()), "Upload to mpstruc lists it, added by hand");
      // The XML and CSV downloads.
      const xml = await page.evaluate(async (id) => {
        const got = {};
        const orig = URL.createObjectURL;
        URL.createObjectURL = (b) => { got.blob = b; return orig.call(URL, b); };
        location.hash = "#/automation";
        await new Promise((r) => setTimeout(r, 600));
        for (let i = 0; i < 50 && !document.getElementById("mp-dl-xml"); i++) await new Promise((r) => setTimeout(r, 100));
        document.getElementById("mp-dl-xml").click();
        await new Promise((r) => setTimeout(r, 300));
        const x = got.blob ? await got.blob.text() : "";
        got.blob = null;
        document.getElementById("mp-dl-csv").click();
        await new Promise((r) => setTimeout(r, 300));
        const c = got.blob ? await got.blob.text() : "";
        URL.createObjectURL = orig;
        return { x: x.slice(Math.max(0, x.indexOf(`<pdbCode>${id}`) - 300), x.indexOf(`<pdbCode>${id}`) + 200), c: c.split("\r\n").find((l) => l.startsWith(`"${id}"`)) || "" };
      }, M1);
      ok(/added by hand/.test(xml.x) && /Manual transporter/.test(xml.x), "XML export lists it, noted as added by hand", xml.x);
      ok(/"yes"$/.test(xml.c) && !/"0"/.test(xml.c.split(",")[13] || ""), "CSV: Added by hand, no membrane percentage", xml.c.slice(0, 300));
      // Activity log
      await page.goto(`${base}#/log`);
      await page.fill("#mp-log-q", M1);
      await page.waitForTimeout(300);
      const logText = await page.locator("#mpstruc-app").textContent();
      ok(/ADD/.test(logText) && /by hand/.test(logText), "Activity log shows the add", logText.slice(0, 200));

      // Remove (pushed): confirm dialog, then gone from the curators' lists and the database.
      await page.goto(`${base}#/approved/pushed`);
      await page.waitForSelector(`#ap-undo-${M1}`);
      n = putCount();
      await page.locator(`#ap-undo-${M1}`).click();
      await page.waitForSelector("dialog.mp-dialog[open]");
      ok(/added by hand/.test(await page.locator("#mp-dialog-text").textContent()) && !/To decide/.test(await page.locator("#mp-dialog-text").textContent()), "Remove asks first, without 'To decide'");
      await page.locator("dialog.mp-dialog[open] button[value=ok]").click();
      await waitPuts(page, n + 1);
      ok(gh.entry(M1) === undefined && gh.doc().log.at(-1).action === "remove", "removed and logged", gh.doc().log.at(-1));
      ok(/Removed/.test(await toastText(page)) && !/To decide/.test(await toastText(page)), "toast says removed", await toastText(page));
      await clearToasts(page);
      await page.goto(`${base}#/entry/NEW-${M1}`);
      await page.waitForTimeout(400);
      ok(!/Manual transporter/.test(await page.locator("#mpstruc-app").textContent()), "gone from the database");

      // RCSB answers (a fixture): the form is filled in; daughter placement with the owner checks.
      const gql = { data: { entry: {
        rcsb_id: M2, struct: { title: "Cryo-EM structure of bovine concentrative nucleoside transporter 3" }, exptl: [{ method: "ELECTRON MICROSCOPY" }],
        rcsb_entry_info: { resolution_combined: [3.6712] }, rcsb_accession_info: { initial_release_date: "2026-11-25T00:00:00Z" },
        rcsb_primary_citation: { rcsb_authors: ["Wright, N.J.", "Zhang, F.", "Lee, S.-Y."], title: "Antiviral drug recognition & transport of CNT3.", journal_abbrev: "Nat.Chem.Biol.",
          journal_volume: "20", journal_issue: null, page_first: "1144", page_last: "1153", year: 2024, pdbx_database_id_DOI: "10.1038/s41589-024-01559-8", pdbx_database_id_PubMed: 38418906 },
        polymer_entities: [
          { rcsb_polymer_entity: { pdbx_description: "Fab heavy chain" }, entity_poly: { rcsb_entity_polymer_type: "Protein", rcsb_sample_sequence_length: 230 },
            rcsb_entity_source_organism: [{ ncbi_scientific_name: "Mus musculus", taxonomy_lineage: [{ name: "Eukaryota" }] }], rcsb_entity_host_organism: [] },
          { rcsb_polymer_entity: { pdbx_description: "Small partner protein" }, entity_poly: { rcsb_entity_polymer_type: "Protein", rcsb_sample_sequence_length: 90 },
            rcsb_entity_source_organism: [{ ncbi_scientific_name: "Escherichia coli K-12", taxonomy_lineage: [{ name: "Bacteria" }] }], rcsb_entity_host_organism: [] },
          { rcsb_polymer_entity: { pdbx_description: "SODIUM/NUCLEOSIDE COTRANSPORTER" }, entity_poly: { rcsb_entity_polymer_type: "Protein", rcsb_sample_sequence_length: 690 },
            rcsb_entity_source_organism: [{ ncbi_scientific_name: "Bos taurus", taxonomy_lineage: [{ name: "Eukaryota" }, { name: "Metazoa" }] }],
            rcsb_entity_host_organism: [{ ncbi_scientific_name: "Homo sapiens" }] }] } } };
      const asked = [];
      const fixture = (route) => {
        const u = route.request().url();
        asked.push(u);
        if (u.startsWith("https://data.rcsb.org/graphql")) return route.fulfill({ status: 200, contentType: "application/json", headers: { "Access-Control-Allow-Origin": "*" }, body: JSON.stringify(gql) });
        return route.fulfill({ status: 200, contentType: "application/json", headers: { "Access-Control-Allow-Origin": "*" },
          body: JSON.stringify({ result_set: [{ identifier: M2 }, { identifier: ids[4] }, { identifier: OFFICIAL }, { identifier: SUG.pdb }, { identifier: ids[3] }] }) });
      };
      await ctx.route(/^https:\/\/(data|search)\.rcsb\.org\//, fixture);
      await page.goto(`${base}#/editing/add`);
      await page.waitForSelector(AF("pdb"));
      await lookup(M2);
      await page.waitForSelector("#mp-add-form");
      ok(/Filled in from the PDB entry/.test(await page.locator("#mp-add-status").textContent()), "says it was filled in from RCSB");
      const val = async (k) => page.inputValue(AF(k));
      ok(await val("name") === "Sodium/nucleoside cotransporter", "name from the longest protein that is not an antibody, not in capitals", await val("name"));
      ok(await val("species") === "Bos taurus" && await page.inputValue(AF("taxonomicDomain")) === "Eukaryota" && await val("expressedInSpecies") === "HEK293 cells",
         "species, domain and host as curators write them", [await val("species"), await val("expressedInSpecies")]);
      ok(await val("resolution") === "3.67" && await val("description") === "cryo-EM structure" && await page.inputValue(AF("method")) === "ELECTRON MICROSCOPY"
         && await val("released") === "2026-11-25", "resolution, method line, method and release date", [await val("resolution"), await val("description"), await val("released")]);
      // Shown as mpstruc markup, as the editor shows it (& is written &amp;).
      ok(await val("bibliography-authors") === "Wright NJ, Zhang F, &amp; Lee SY" && await val("bibliography-title") === "Antiviral drug recognition &amp; transport of CNT3."
         && await val("bibliography-journal") === "Nat.Chem.Biol." && await val("bibliography-pages") === "1144-1153" && await val("bibliography-pubMedId") === "38418906"
         && await val("bibliography-doi") === "10.1038/s41589-024-01559-8" && await val("bibliography-year") === "2024", "paper filled in", [await val("bibliography-authors"), await val("bibliography-pages")]);
      ok(await val("related") === [ids[3], ids[4]].sort().join(" "), "related PDB IDs from the same paper, without those in mpstruc or suggested", await val("related"));
      const st2 = await page.locator("#mp-add-status").textContent();
      ok(st2.includes(`${OFFICIAL} (in mpstruc)`) && st2.includes(`${SUG.pdb} (a suggestion)`), "the status names the same-paper IDs already listed or suggested", st2);
      ok(asked.some((u) => u.includes("search.rcsb.org")), "asked RCSB search for the same paper");
      // Daughter of OWNER, with the subfamily set to another one: the form moves it to OWNER's subfamily and asks again.
      await page.selectOption(AF("placement"), "daughter");
      ok(!(await page.locator(AF("owner")).isDisabled()), "the owner field opens for a daughter");
      await page.fill(AF("owner"), M2);
      await page.selectOption(AF("subgroup"), otherSg);
      await page.locator("#mp-add-save").click();
      ok(/cannot be listed under itself/.test(await page.locator(`${AF("owner")}-err`).textContent()), "an entry cannot be its own owner");
      await page.fill(AF("owner"), "9QQQ");
      await page.locator("#mp-add-save").click();
      ok(/not a parent protein in mpstruc/.test(await page.locator(`${AF("owner")}-err`).textContent()), "an unknown owner is refused", await page.locator(`${AF("owner")}-err`).textContent());
      await page.fill(AF("owner"), OWNER);
      n = putCount();
      await page.locator("#mp-add-save").click();
      ok(/press Add to Editing again/.test(await page.locator("#mp-add-msg").textContent()) && await page.inputValue(AF("subgroup")) === A.subgroup && putCount() === n,
         "the subfamily follows the owner, and a second press confirms", await page.locator("#mp-add-msg").textContent());
      ok(await inView("#mp-add-msg"), "the subfamily notice is on screen (in the sticky bar)");
      await page.locator("#mp-add-save").click();
      await waitPuts(page, n + 1);
      e = gh.entry(M2);
      ok(e?.status === "editing" && e.manual && e.added.source === "rcsb" && e.placement === "daughter" && e.owner === OWNER && e.subgroup === A.subgroup, "saved as a daughter of the owner", e && [e.placement, e.owner, e.subgroup]);
      ok(e?.mp?.bibliography?.authors === "Wright NJ, Zhang F, &amp; Lee SY" && e.mp.bibliography.title === "Antiviral drug recognition &amp; transport of CNT3." && e.res === 3.67,
         "markup saved as mpstruc writes it (&amp;)", e?.mp?.bibliography);
      await clearToasts(page);
      // Already added: the form refuses it now.
      await page.goto(`${base}#/editing/add`);
      await lookup(M2);
      await page.waitForFunction((id) => document.getElementById("add-pdb-err")?.textContent.includes(id), M2);
      ok(/already added by hand/.test(await idErr()), "a structure already added is refused", await idErr());
      // Remove from Editing.
      await page.goto(`${base}#/editing/${M2}`);
      await page.waitForSelector(`#edv-back-${M2}`);
      n = putCount();
      await page.locator(`#edv-back-${M2}`).click();
      await page.waitForSelector("dialog.mp-dialog[open]");
      await page.locator("dialog.mp-dialog[open] button[value=ok]").click();
      await waitPuts(page, n + 1);
      ok(gh.entry(M2) === undefined && await page.locator(`#c-${M2}`).count() === 0, "Remove in Editing takes it off");
      await clearToasts(page);
      await ctx.unroute(/^https:\/\/(data|search)\.rcsb\.org\//, fixture);

      // A PDB ID the site does not know: its page offers 'Add <ID> by hand', which starts the lookup.
      await page.goto(`${base}#/find/${M3}`);
      await page.waitForSelector(`.mp-add-link a[href="#/editing/add/${M3}"]`);
      await page.locator(`.mp-add-link a[href="#/editing/add/${M3}"]`).click();
      await page.waitForSelector("#mp-add-form");
      ok(/Could not reach RCSB/.test(await page.locator("#mp-add-status").textContent()) && /9/.test(await page.locator(".mp-add-chosen").textContent()), "the link looks it up straight away");
      // Try RCSB again keeps what was typed (RCSB is still down here).
      await page.fill(AF("name"), "Kept by retry");
      await page.selectOption(AF("placement"), "related");
      await page.locator("#mp-add-retry").click();
      await page.waitForTimeout(300);
      await page.waitForFunction(() => document.getElementById("mp-add-retry") && !document.querySelector(".mp-add .mp-loading"));
      ok(await page.inputValue(AF("name")) === "Kept by retry" && await page.inputValue(AF("placement")) === "related", "Try RCSB again keeps the typed fields",
         [await page.inputValue(AF("name")), await page.inputValue(AF("placement"))]);
      await page.locator("#mp-add-cancel").click();
      await page.waitForSelector("#mp-edv-filters");

      // Phone width, dark mode
      for (const [w, scheme] of [[1280, "light"], [375, "dark"]]) {
        const pp = await newPage({ width: w, scheme });
        watch(pp.page);
        await pp.page.goto(`${base}#/editing/add/${M3}`);
        await signedIn(pp.page);
        await pp.page.waitForSelector("#mp-add-form");
        await pp.page.selectOption("#add-placement", "related");
        await pp.page.locator("#mp-add-save").click();
        const fitA = await pp.page.evaluate(() => ({ sw: document.documentElement.scrollWidth, w: window.innerWidth, bg: getComputedStyle(document.body).backgroundColor }));
        ok(fitA.sw <= fitA.w, `Add form: no sideways scrolling at ${w} px (${scheme})`, fitA);
        await pp.page.waitForTimeout(900);
        const vis = await pp.page.evaluate(() => {
          const el = document.activeElement, bar = document.querySelector("#mp-add-form .mp-ed-bar"), msg = document.getElementById("mp-add-msg");
          const r = el.getBoundingClientRect(), b = bar.getBoundingClientRect(), m = msg.getBoundingClientRect();
          return { id: el.id, ok: r.top >= 0 && r.bottom <= b.top, msg: m.top >= 0 && m.bottom <= innerHeight && m.height > 0 };
        });
        ok(vis.id.startsWith("add-") && vis.ok && vis.msg, `Add form: the focused field and the summary are not hidden by the bar at ${w} px`, vis);
        if (scheme === "dark") ok(/rgb\((\d{1,2}), (\d{1,2}), (\d{1,2})\)/.test(fitA.bg), "Add form: dark background", fitA.bg);
        await pp.ctx.close();
      }
      ok(consoleErrs.length === 0, "no console errors in the add flow", consoleErrs);
    }

    ok(errors.length === 0, "no page errors", errors);
    await ctx.close();
  } finally {
    await browser.close();
    srv.kill();
  }
  console.log(failures ? `\n${failures} check(s) failed` : "\nAll checks passed");
  process.exit(failures ? 1 : 0);
}

main().catch((e) => { console.error(e); process.exit(1); });
