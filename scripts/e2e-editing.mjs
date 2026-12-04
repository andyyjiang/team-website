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

let failures = 0;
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
    if (url.pathname === "/user") return json(200, { login: "andyyjiang", name: "Test Curator" }, { "X-OAuth-Scopes": "public_repo", "Access-Control-Expose-Headers": "X-OAuth-Scopes" });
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
  const newPage = async ({ width = 1300, scheme = "light" } = {}) => {
    const ctx = await browser.newContext({ viewport: { width, height: 900 }, colorScheme: scheme });
    await ctx.addInitScript(() => {
      try {
        if (!sessionStorage.getItem("e2e-init")) {
          sessionStorage.setItem("e2e-init", "1");
          localStorage.setItem("mpstruc-curator-token-v1", "ghp_e2efaketoken");
          localStorage.setItem("mpstruc-push-step-notice-v1", "1");
        }
      } catch { /* storage blocked */ }
    });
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
