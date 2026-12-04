// Invite links, self-service display names and the "choose your own password" prompt.
import { test, before, after } from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { startWorker, SECRETS } from "./harness.mjs";

let w, admin;
const ADMIN = { username: "owner", displayName: "Site Owner", password: "admin-password-1" };
let ipN = 10;
const freshIp = () => `198.18.0.${ipN++}`;
const hashOf = (t) => createHash("sha256").update(t).digest("base64url");

before(async () => {
  w = await startWorker({ seed: { "data/curation.json": '{"version":1,"entries":{},"log":[]}\n', "data/feedback.json": '{"version":1,"items":[]}\n' } });
  await w.call("/setup", { method: "POST", body: { ...ADMIN, setupCode: SECRETS.SETUP_CODE } });
  admin = (await w.call("/login", { method: "POST", body: ADMIN })).data.token;
});
after(async () => { await w.mf.dispose(); });

const addInvited = (username, displayName = "", role = "curator") =>
  w.call("/users", { method: "POST", token: admin, body: { username, displayName, password: "", role } });

test("an account added without a password gets a one-time invite link; only its hash is stored", async () => {
  const r = await addInvited("Nia", "Nia Okafor");
  assert.equal(r.status, 200, JSON.stringify(r.data));
  assert.equal(r.data.user.username, "nia");
  assert.equal(r.data.user.pending, true);
  assert.equal(r.data.user.mustChange, false);
  const { token, expires } = r.data.invite;
  assert.match(token, /^[A-Za-z0-9_-]{43}$/);
  assert.ok(Math.abs(Date.parse(expires) / 1000 - Date.now() / 1000 - 7 * 86400) < 60, "expires in 7 days");
  const rows = await w.sql("SELECT * FROM invites WHERE username = 'nia'");
  assert.equal(rows.length, 1);
  assert.equal(rows[0].hash, hashOf(token));
  assert.ok(!JSON.stringify(rows).includes(token), "the token itself is never stored");
  assert.ok(!(await w.sql("SELECT data FROM users WHERE username = 'nia'"))[0].data.includes(token));
  // Nobody can sign in to it before the link is used (its password is random and unknown).
  const l = await w.call("/login", { method: "POST", body: { username: "nia", password: "" }, ip: freshIp() });
  assert.equal(l.status, 400);
  // The administrator's list shows it waiting, with the link's expiry.
  const list = (await w.call("/users", { token: admin })).data.users.find((u) => u.username === "nia");
  assert.equal(list.pending, true);
  assert.equal(list.inviteExpires, expires);
  // Only administrators make invite links.
  assert.equal((await w.call("/users", { method: "POST", body: { username: "x-y-z", role: "curator" } })).status, 401);
});

test("checking a link shows who it is for without using it up", async () => {
  const { token } = (await addInvited("check.me", "Checked Person")).data.invite;
  const ip = freshIp();
  let r = await w.call("/invite/check", { method: "POST", body: { token }, ip });
  assert.equal(r.status, 200, JSON.stringify(r.data));
  assert.deepEqual([r.data.user.username, r.data.user.displayName, r.data.user.role], ["check.me", "Checked Person", "curator"]);
  r = await w.call("/invite/check", { method: "POST", body: { token }, ip });
  assert.equal(r.status, 200, "still there");
  assert.equal((await w.sql("SELECT n FROM attempts WHERE key = ?1", `inv:${ip}`)).length, 0, "a good look-up gives its attempt back");
});

test("redeeming sets the display name and password, ends older sessions, signs in, and works once", async () => {
  const { token } = (await addInvited("ruth", "Ruth")).data.invite;
  const ip = freshIp();
  // A password that is too short, or no display name, is refused without using up the link.
  let r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "Ruth B.", password: "short" }, ip });
  assert.equal(r.status, 400);
  assert.match(r.data.error, /at least 10/);
  r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "   ", password: "ruths-password-1" }, ip });
  assert.equal(r.status, 400);
  assert.match(r.data.error, /display name/);
  assert.equal((await w.sql("SELECT 1 FROM invites WHERE username = 'ruth'")).length, 1);
  r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "  Ruth   Bader ", password: "ruths-password-1", keep: true }, ip });
  assert.equal(r.status, 200, JSON.stringify(r.data));
  assert.equal(r.data.user.displayName, "Ruth Bader");
  assert.equal(r.data.user.pending, false);
  assert.equal(r.data.user.mustChange, false);
  assert.ok(r.data.device);
  const exp = JSON.parse(Buffer.from(r.data.token.split(".")[0], "base64url")).exp;
  assert.ok(Math.abs(exp - Date.now() / 1000 - 30 * 86400) < 60, "Keep me signed in: 30 days");
  assert.equal((await w.call("/me", { token: r.data.token })).data.user.username, "ruth");
  const raw = JSON.parse((await w.sql("SELECT data FROM users WHERE username = 'ruth'"))[0].data);
  assert.equal(raw.sessionVersion, 1);
  assert.ok(!("pending" in raw));
  // The password works from now on.
  assert.equal((await w.call("/login", { method: "POST", body: { username: "ruth", password: "ruths-password-1" } })).status, 200);
  // Used: a second try is refused.
  r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "Mallory", password: "mallory-pass-1" }, ip: freshIp() });
  assert.equal(r.status, 400);
  assert.match(r.data.error, /already been used.*administrator/);
  r = await w.call("/invite/check", { method: "POST", body: { token }, ip: freshIp() });
  assert.equal(r.status, 400);
  assert.equal(JSON.parse((await w.sql("SELECT data FROM users WHERE username = 'ruth'"))[0].data).displayName, "Ruth Bader");
});

test("two redeems at once: exactly one wins", async () => {
  const { token } = (await addInvited("racer")).data.invite;
  const rs = await Promise.all([1, 2, 3, 4].map((i) =>
    w.call("/invite/redeem", { method: "POST", body: { token, displayName: `Racer ${i}`, password: `racer-password-${i}` }, ip: freshIp() })));
  assert.deepEqual(rs.map((r) => r.status).sort(), [200, 400, 400, 400]);
  const winner = rs.find((r) => r.status === 200).data.user.displayName;
  assert.equal(JSON.parse((await w.sql("SELECT data FROM users WHERE username = 'racer'"))[0].data).displayName, winner);
});

test("wrong, malformed and expired links get a clear message", async () => {
  for (const token of ["A".repeat(43), "not-a-token", "", 42]) {
    const r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "X", password: "some-password-1" }, ip: freshIp() });
    assert.equal(r.status, 400, String(token));
    assert.match(r.data.error, /not valid.*administrator/);
  }
  const { token } = (await addInvited("late")).data.invite;
  await w.sql("UPDATE invites SET expires = ?1 WHERE username = 'late'", Math.floor(Date.now() / 1000) - 1);
  let r = await w.call("/invite/check", { method: "POST", body: { token }, ip: freshIp() });
  assert.equal(r.status, 410);
  assert.match(r.data.error, /expired.*administrator/);
  r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "Late", password: "late-password-1" }, ip: freshIp() });
  assert.equal(r.status, 410);
  assert.match(r.data.error, /expired/);
  assert.equal(JSON.parse((await w.sql("SELECT data FROM users WHERE username = 'late'"))[0].data).pending, true, "account unchanged");
  // The administrator's list no longer shows an expired link.
  assert.ok(!("inviteExpires" in (await w.call("/users", { token: admin })).data.users.find((u) => u.username === "late")));
});

test("rate limit: guessing invite tokens pauses after 10 tries per address", async () => {
  const { token } = (await addInvited("guarded")).data.invite;
  const ip = freshIp();
  for (let i = 0; i < 10; i++) {
    const r = await w.call("/invite/check", { method: "POST", body: { token: `${"B".repeat(42)}${i}` }, ip });
    assert.equal(r.status, 400);
  }
  let r = await w.call("/invite/check", { method: "POST", body: { token }, ip });
  assert.equal(r.status, 429, "even the right token");
  assert.match(r.data.error, /Try again in/);
  r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "G", password: "guarded-pass-1" }, ip });
  assert.equal(r.status, 429);
  assert.equal((await w.sql("SELECT 1 FROM invites WHERE username = 'guarded'")).length, 1, "a refused try does not use the link");
  // Invite guesses also count toward the address's overall sign-in limit (30).
  assert.equal((await w.sql("SELECT n FROM attempts WHERE key = ?1", `ip:${ip}`))[0].n, 12);
  r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "G", password: "guarded-pass-1" }, ip: freshIp() });
  assert.equal(r.status, 200, "from another address it works");
});

test("a newer link, a reset, disabling or deleting ends an invite link", async () => {
  const first = (await addInvited("multi")).data.invite.token;
  let r = await w.call("/users/multi/invite", { method: "POST", token: admin });
  assert.equal(r.status, 200, JSON.stringify(r.data));
  const second = r.data.invite.token;
  assert.notEqual(first, second);
  assert.equal((await w.call("/invite/check", { method: "POST", body: { token: first }, ip: freshIp() })).status, 400, "older link ended");
  assert.equal((await w.call("/invite/check", { method: "POST", body: { token: second }, ip: freshIp() })).status, 200);

  await w.call("/users/multi/reset", { method: "POST", token: admin, body: { password: "reset-password-1" } });
  assert.equal((await w.call("/invite/check", { method: "POST", body: { token: second }, ip: freshIp() })).status, 400, "reset ends it");

  const third = (await w.call("/users/multi/invite", { method: "POST", token: admin })).data.invite.token;
  await w.call("/users/multi/disable", { method: "POST", token: admin });
  r = await w.call("/invite/redeem", { method: "POST", body: { token: third, displayName: "M", password: "multi-password-1" }, ip: freshIp() });
  assert.equal(r.status, 400, "disable ends it");
  r = await w.call("/users/multi/invite", { method: "POST", token: admin });
  assert.equal(r.status, 400, "no links for a disabled account");
  assert.match(r.data.error, /disabled/);
  await w.call("/users/multi/enable", { method: "POST", token: admin });

  const fourth = (await w.call("/users/multi/invite", { method: "POST", token: admin })).data.invite.token;
  await w.call("/users/multi", { method: "DELETE", token: admin });
  assert.equal((await w.sql("SELECT 1 FROM invites WHERE username = 'multi'")).length, 0);
  // Even if the name is given to a new account, the old link does not work for it.
  await w.call("/users", { method: "POST", token: admin, body: { username: "multi", password: "brand-new-pass-1", role: "curator" } });
  await w.sql("INSERT INTO invites (hash, username, account, expires) VALUES (?1, 'multi', 'old-account-id', ?2)", hashOf(fourth), Math.floor(Date.now() / 1000) + 600);
  r = await w.call("/invite/redeem", { method: "POST", body: { token: fourth, displayName: "M", password: "multi-password-1" }, ip: freshIp() });
  assert.equal(r.status, 400, "the account id must match");
  // Curators cannot make links.
  const cur = (await w.call("/login", { method: "POST", body: { username: "multi", password: "brand-new-pass-1" } })).data.token;
  assert.equal((await w.call("/users/owner/invite", { method: "POST", token: cur })).status, 403);
  assert.equal((await w.call("/users/nobody/invite", { method: "POST", token: admin })).status, 404);
});

test("a new link for a signed-in account (forgot password): redeeming signs out its old sessions", async () => {
  await w.call("/users", { method: "POST", token: admin, body: { username: "forgetful", password: "first-password-1", role: "curator" } });
  const old = (await w.call("/login", { method: "POST", body: { username: "forgetful", password: "first-password-1" }, ip: freshIp() })).data.token;
  assert.equal((await w.call("/me", { token: old })).status, 200);
  const { token } = (await w.call("/users/forgetful/invite", { method: "POST", token: admin })).data.invite;
  assert.equal((await w.call("/me", { token: old })).status, 200, "making a link changes nothing yet");
  const r = await w.call("/invite/redeem", { method: "POST", body: { token, displayName: "Forgetful F.", password: "second-password-2" }, ip: freshIp() });
  assert.equal(r.status, 200);
  const me = await w.call("/me", { token: old });
  assert.equal(me.status, 401, "old session ended");
  assert.equal((await w.call("/login", { method: "POST", body: { username: "forgetful", password: "first-password-1" }, ip: freshIp() })).status, 401);
  assert.equal((await w.call("/login", { method: "POST", body: { username: "forgetful", password: "second-password-2" }, ip: freshIp() })).status, 200);
});

test("anyone signed in can change their own display name, within the rules", async () => {
  await w.call("/users", { method: "POST", token: admin, body: { username: "dee", displayName: "Dee", password: "dee-password-1", role: "curator" } });
  const t = (await w.call("/login", { method: "POST", body: { username: "dee", password: "dee-password-1" }, ip: freshIp() })).data.token;
  let r = await w.call("/me/display-name", { method: "POST", token: t, body: { displayName: "  Dee   Dlamini " } });
  assert.equal(r.status, 200, JSON.stringify(r.data));
  assert.equal(r.data.user.displayName, "Dee Dlamini");
  assert.equal((await w.call("/me", { token: t })).data.user.displayName, "Dee Dlamini", "the session carries on");
  for (const [displayName, re] of [["", /Enter a display name/], ["   ", /Enter a display name/], ["x".repeat(81), /at most 80/],
    ["Bad‮name", /cannot be used/], ["Tab\u0007bell", /cannot be used/], [42, /Enter a display name/]]) {
    r = await w.call("/me/display-name", { method: "POST", token: t, body: { displayName } });
    assert.equal(r.status, 400, JSON.stringify(displayName));
    assert.match(r.data.error, re);
  }
  assert.equal((await w.call("/me/display-name", { method: "POST", body: { displayName: "Anon" } })).status, 401);
  assert.equal((await w.call("/me/display-name", { method: "POST", token: admin, body: { displayName: "The Owner" } })).data.user.displayName, "The Owner");
  // A disabled account cannot.
  await w.call("/users/dee/disable", { method: "POST", token: admin });
  assert.equal((await w.call("/me/display-name", { method: "POST", token: t, body: { displayName: "Sneaky" } })).status, 401);
  assert.equal(JSON.parse((await w.sql("SELECT data FROM users WHERE username = 'dee'"))[0].data).disabled, true);
});

test("a temporary password typed by an administrator: the person is asked to choose their own and their display name", async () => {
  let r = await w.call("/users", { method: "POST", token: admin, body: { username: "tempo", displayName: "Tempo", password: "temporary-pass-1", role: "curator" } });
  assert.equal(r.data.user.mustChange, true);
  assert.equal(r.data.user.pending, false);
  assert.ok(!("invite" in r.data), "no link when a password was given");
  r = await w.call("/login", { method: "POST", body: { username: "tempo", password: "temporary-pass-1" }, ip: freshIp() });
  assert.equal(r.data.user.mustChange, true);
  const t = r.data.token, other = (await w.call("/login", { method: "POST", body: { username: "tempo", password: "temporary-pass-1" }, ip: freshIp() })).data.token;
  r = await w.call("/me/finish-setup", { method: "POST", token: t, body: { displayName: "Tempo T.", newPassword: "short" } });
  assert.equal(r.status, 400);
  r = await w.call("/me/finish-setup", { method: "POST", token: t, body: { displayName: "", newPassword: "my-own-password-1" } });
  assert.equal(r.status, 400);
  r = await w.call("/me/finish-setup", { method: "POST", token: t, body: { displayName: "Tempo T.", newPassword: "my-own-password-1" } });
  assert.equal(r.status, 200, JSON.stringify(r.data));
  assert.equal(r.data.user.mustChange, false);
  assert.equal(r.data.user.displayName, "Tempo T.");
  assert.equal((await w.call("/me", { token: t })).status, 401, "the old token ended");
  assert.equal((await w.call("/me", { token: other })).status, 401, "and other sessions");
  assert.equal((await w.call("/me", { token: r.data.token })).status, 200, "the new token works");
  r = await w.call("/me/finish-setup", { method: "POST", token: r.data.token, body: { displayName: "Again", newPassword: "another-password-1" } });
  assert.equal(r.status, 400, "only once");
  assert.match(r.data.error, /already set up/);
  assert.equal((await w.call("/login", { method: "POST", body: { username: "tempo", password: "temporary-pass-1" }, ip: freshIp() })).status, 401);
  r = await w.call("/login", { method: "POST", body: { username: "tempo", password: "my-own-password-1" }, ip: freshIp() });
  assert.equal(r.data.user.mustChange, false);
  // A reset to a temporary password asks again; Change my password also clears it.
  await w.call("/users/tempo/reset", { method: "POST", token: admin, body: { password: "reset-temp-pass-1" } });
  r = await w.call("/login", { method: "POST", body: { username: "tempo", password: "reset-temp-pass-1" }, ip: freshIp() });
  assert.equal(r.data.user.mustChange, true);
  r = await w.call("/password", { method: "POST", token: r.data.token, body: { oldPassword: "reset-temp-pass-1", newPassword: "chosen-again-pass-1" } });
  assert.equal(r.status, 200);
  assert.equal(r.data.user.mustChange, false);
});

test("accounts from before this change are not asked to change anything", async () => {
  // As stored by the previous version of the Worker: no pending or mustChange fields.
  const { hashPassword } = await import("../worker.js");
  const old = { username: "veteran", id: "veteran-id-1", displayName: "Veteran", role: "curator", ...(await hashPassword("veteran-pass-1")),
    createdAt: "2026-11-01T00:00:00.000Z", createdBy: "owner", disabled: false, sessionVersion: 0 };
  await w.sql("INSERT INTO users (username, data) VALUES (?1, ?2)", "veteran", JSON.stringify(old));
  const r = await w.call("/login", { method: "POST", body: { username: "veteran", password: "veteran-pass-1" }, ip: freshIp() });
  assert.equal(r.status, 200);
  assert.equal(r.data.user.mustChange, false);
  assert.equal(r.data.user.pending, false);
  assert.equal((await w.call("/me/finish-setup", { method: "POST", token: r.data.token, body: { displayName: "V", newPassword: "veteran-pass-2" } })).status, 400);
  assert.equal((await w.call("/me/display-name", { method: "POST", token: r.data.token, body: { displayName: "Veteran V." } })).status, 200);
});

test("an older database without the invites table gains it by itself", async () => {
  const w2 = await startWorker();
  try {
    const d1 = await w2.mf.getD1Database("DB");
    await d1.exec("CREATE TABLE users (username TEXT PRIMARY KEY, data TEXT NOT NULL)");
    await w2.call("/setup", { method: "POST", body: { ...ADMIN, setupCode: SECRETS.SETUP_CODE } });
    const t = (await w2.call("/login", { method: "POST", body: ADMIN })).data.token;
    const r = await w2.call("/users", { method: "POST", token: t, body: { username: "newbie", role: "curator" } });
    assert.equal(r.status, 200, JSON.stringify(r.data));
    assert.ok(r.data.invite.token);
  } finally { await w2.mf.dispose(); }
});

test("a temporary password cannot save or manage accounts until the person chooses their own", async () => {
  const CUR = "/repos/andyyjiang/team-website/contents/data/curation.json";
  await w.call("/users", { method: "POST", token: admin, body: { username: "tempadmin", displayName: "Temp Admin", password: "temporary-admin-1", role: "admin" } });
  let r = await w.call("/login", { method: "POST", body: { username: "tempadmin", password: "temporary-admin-1" }, ip: freshIp() });
  let t = r.data.token;
  assert.equal(r.data.user.mustChange, true);
  const read = await w.call(`${"/gh"}${CUR}?ref=main`, { token: t });
  assert.equal(read.status, 200, "reads (public data) still work");
  const content = Buffer.from('{"version":1,"entries":{},"log":[]}\n').toString("base64");
  const before = w.github.calls.length;
  r = await w.call(`/gh${CUR}`, { method: "PUT", token: t, body: { message: "x", content, branch: "main", sha: read.data.sha } });
  assert.equal(r.status, 403);
  assert.match(r.data.error, /own password on the Curators tab first/);
  assert.equal(w.github.calls.length, before, "GitHub is never called");
  for (const [path, method, body] of [["/users", "GET"], ["/users", "POST", { username: "sneaky", password: "", role: "admin" }],
    ["/users/owner/reset", "POST", { password: "taken-over-1" }], ["/users/owner/invite", "POST"], ["/users/owner/disable", "POST"], ["/users/owner", "DELETE"]]) {
    r = await w.call(path, { method, token: t, body });
    assert.equal(r.status, 403, `${method} ${path}`);
    assert.match(r.data.error, /own password on the Curators tab first/);
  }
  assert.equal((await w.sql("SELECT 1 FROM users WHERE username = 'sneaky'")).length, 0);
  // Still open: /me, the display name, finishing setup, sign-out.
  assert.equal((await w.call("/me", { token: t })).status, 200);
  r = await w.call("/me/finish-setup", { method: "POST", token: t, body: { displayName: "Temp Admin", newPassword: "my-own-admin-pass-1" } });
  assert.equal(r.status, 200, JSON.stringify(r.data));
  t = r.data.token;
  assert.equal((await w.call("/users", { token: t })).status, 200, "now an administrator in full");
  const sha = (await w.call(`/gh${CUR}?ref=main`, { token: t })).data.sha;
  r = await w.call(`/gh${CUR}`, { method: "PUT", token: t, body: { message: "x", content, branch: "main", sha } });
  assert.equal(r.status, 200, JSON.stringify(r.data));
  // A reset by another admin asks again.
  await w.call("/users/tempadmin/reset", { method: "POST", token: admin, body: { password: "reset-temp-admin-1" } });
  t = (await w.call("/login", { method: "POST", body: { username: "tempadmin", password: "reset-temp-admin-1" }, ip: freshIp() })).data.token;
  assert.equal((await w.call("/users", { token: t })).status, 403);
});

test("an admin reset or disable is never lost to an invite used at the same moment", async () => {
  // Run both at once, several times. Whichever lands first, an admin action that
  // answers 200 must have ended the redeemer's session; otherwise it answers 409.
  for (const action of ["reset", "disable"]) {
    for (let i = 0; i < 6; i++) {
      const name = `race${action}${i}`;
      const token = (await addInvited(name, "Racer")).data.invite.token;
      const adminCall = () => w.call(`/users/${name}/${action}`, { method: "POST", token: admin, body: action === "reset" ? { password: "admin-typed-pass-1" } : undefined });
      const [red, adm] = await Promise.all([
        w.call("/invite/redeem", { method: "POST", body: { token, displayName: "Racer", password: "racer-own-pass-1" }, ip: freshIp() }),
        adminCall(),
      ]);
      assert.ok([200, 409].includes(adm.status), `${action}: ${adm.status} ${JSON.stringify(adm.data)}`);
      if (adm.status === 409) { assert.match(adm.data.error, /changed at the same moment/); assert.equal((await adminCall()).status, 200, "trying again works"); }
      if (red.status === 200) {
        assert.equal((await w.call("/me", { token: red.data.token })).status, 401, `${action} ended the redeemer's session`);
        if (action === "disable") {
          await w.call(`/users/${name}/enable`, { method: "POST", token: admin });
          assert.equal((await w.call("/me", { token: red.data.token })).status, 401, "enabling again does not bring it back");
        }
      }
    }
  }
});
