// site_films_check.mjs - the website's films page checked in a real browser: a headless Google Chrome with its own
// temporary profile, driven over the DevTools pipe (no port is opened), with real mouse clicks and key presses.
//
//   node tools/site_films_check.mjs URL [SHOTS_DIR]
//
// URL is the built site served the way production serves it: python3 tools/site_serve.py behind the local router
// (the router's plain file server answers no byte ranges, so a film cannot jump to a scene there). It checks that the
// reel plays by itself and films play only while on screen, each from its poster's frame; that films below the fold
// have not loaded; that nothing shifts while the page loads; the play and pause buttons, and that a film paused by
// hand stays paused; the reel's scene buttons; the large view (it opens playing, fits the screen, closes on Escape and
// gives the focus back); the domain links; that with reduced motion nothing plays by itself; the phone width (no
// sideways scroll, a 16 px gutter, one column, the playing scene kept in view); that a system set to dark leaves the
// light studio look; that every page's header holds its links in one line or in the menu; and that no script error or
// refused resource appears. With SHOTS_DIR it saves screenshots there. macOS with Google Chrome installed; Node 18 or
// later. Exit 0 when every check passes.
import { spawn } from "node:child_process";
import fs from "node:fs";
import path from "node:path";

const CHROME = process.env.CHROME || "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome";
const [, , BASE, OUT] = process.argv;
if (!BASE) { console.error("usage: node tools/site_films_check.mjs URL [SHOTS_DIR]"); process.exit(2); }
if (OUT) fs.mkdirSync(OUT, { recursive: true });
const profile = fs.mkdtempSync(path.join(fs.realpathSync(process.env.TMPDIR || "/tmp"), "site-films-check-"));
const chrome = spawn(CHROME, [
  "--headless=new", "--remote-debugging-pipe", `--user-data-dir=${profile}`, "--no-first-run", "--no-default-browser-check",
  "--disable-extensions", "--disable-background-networking", "--disable-sync", "--mute-audio", "--hide-scrollbars",
  "--window-size=1280,860", "about:blank",
], { stdio: ["ignore", "ignore", "pipe", "pipe", "pipe"] });
const toChrome = chrome.stdio[3], fromChrome = chrome.stdio[4];
let buf = "", nextId = 0;
const pending = new Map(), listeners = new Set();
fromChrome.on("data", (d) => {
  buf += d.toString();
  let i;
  while ((i = buf.indexOf("\0")) >= 0) {
    const msg = JSON.parse(buf.slice(0, i));
    buf = buf.slice(i + 1);
    if (msg.id && pending.has(msg.id)) {
      const { res, rej } = pending.get(msg.id);
      pending.delete(msg.id);
      msg.error ? rej(new Error(JSON.stringify(msg.error))) : res(msg.result);
    } else for (const f of listeners) f(msg);
  }
});
const send = (method, params = {}, sessionId) => {
  const m = { id: ++nextId, method, params };
  if (sessionId) m.sessionId = sessionId;
  toChrome.write(JSON.stringify(m) + "\0");
  return new Promise((res, rej) => pending.set(m.id, { res, rej }));
};
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const waitFor = (method, sid, ms = 20000) => new Promise((res, rej) => {
  const t = setTimeout(() => { listeners.delete(f); rej(new Error("timeout " + method)); }, ms);
  const f = (m) => { if (m.method === method && m.sessionId === sid) { clearTimeout(t); listeners.delete(f); res(m.params); } };
  listeners.add(f);
});
const results = [];
const check = (name, ok, detail) => { results.push({ name, ok: !!ok, detail }); console.log((ok ? "PASS " : "FAIL ") + name + (detail !== undefined ? "  " + JSON.stringify(detail) : "")); };

let s;
const ev = async (expr) => {
  const r = await send("Runtime.evaluate", { expression: expr, awaitPromise: true, returnByValue: true }, s);
  if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
  return r.result.value;
};
const go = async (url) => { const loaded = waitFor("Page.loadEventFired", s); await send("Page.navigate", { url }, s); await loaded; };
const viewport = (width, height, mobile = false, deviceScaleFactor = 1) =>
  send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor, mobile }, s);
const media = (features) => send("Emulation.setEmulatedMedia", { features }, s);
const mouse = async (x, y) => {
  await send("Input.dispatchMouseEvent", { type: "mouseMoved", x, y }, s);
  await sleep(120);
  await send("Input.dispatchMouseEvent", { type: "mousePressed", x, y, button: "left", clickCount: 1 }, s);
  await send("Input.dispatchMouseEvent", { type: "mouseReleased", x, y, button: "left", clickCount: 1 }, s);
};
const clickSel = async (sel) => {
  const at = await ev(`(() => { const e = document.querySelector(${JSON.stringify(sel)}); if (!e) return null;
    e.scrollIntoView({ block: "center", behavior: "instant" }); const b = e.getBoundingClientRect(); return [b.x + b.width / 2, b.y + b.height / 2]; })()`);
  if (!at) throw new Error("no " + sel);
  await sleep(400);
  await mouse(at[0], at[1]);
};
const key = async (k, code, keyCode) => {
  await send("Input.dispatchKeyEvent", { type: "keyDown", key: k, code, windowsVirtualKeyCode: keyCode }, s);
  await send("Input.dispatchKeyEvent", { type: "keyUp", key: k, code, windowsVirtualKeyCode: keyCode }, s);
};
const shot = async (name) => {
  if (!OUT) return;
  const r = await send("Page.captureScreenshot", { format: "png" }, s);
  fs.writeFileSync(path.join(OUT, name), Buffer.from(r.data, "base64"));
};
const film = (sel) => ev(`(() => { const v = document.querySelector(${JSON.stringify(sel)}); return v && { paused: v.paused,
  t: +v.currentTime.toFixed(2), rs: v.readyState, start: +(v.dataset.start || 0) }; })()`);

try {
  const { targetId } = await send("Target.createTarget", { url: "about:blank" });
  ({ sessionId: s } = await send("Target.attachToTarget", { targetId, flatten: true }));
  await send("Page.enable", {}, s);
  await send("Runtime.enable", {}, s);
  await send("Log.enable", {}, s);
  const errors = [];
  listeners.add((m) => {
    if (m.sessionId !== s) return;
    if (m.method === "Runtime.exceptionThrown") errors.push(m.params.exceptionDetails.exception?.description || m.params.exceptionDetails.text);
    if (m.method === "Runtime.consoleAPICalled" && m.params.type === "error") errors.push(m.params.args.map((a) => a.value || a.description).join(" "));
    if (m.method === "Log.entryAdded" && m.params.entry.level === "error") errors.push(m.params.entry.source + ": " + m.params.entry.text + " " + (m.params.entry.url || ""));
  });

  // A. desktop
  await viewport(1280, 860);
  await go(BASE + "/films/");
  await sleep(3000);
  check("visible page", await ev("document.visibilityState === 'visible'"));
  const reel = await film("video.reel-film");
  check("the reel plays on its own", !reel.paused && reel.t > 0.3, reel);
  const lazy = await ev(`[...document.querySelectorAll(".fcard video")].filter(v => v.readyState > 0).length`);
  check("films below the fold have not loaded", lazy === 0, { loaded: lazy });
  const lazyPosters = await ev(`[...document.querySelectorAll(".fcard img.poster")].filter(i => i.complete && i.naturalWidth > 0).length`);
  check("posters below the fold wait (lazy)", lazyPosters < 12, { loaded: lazyPosters });
  const cls = await ev(`new Promise(r => { let v = 0; new PerformanceObserver(l => { for (const e of l.getEntries()) if (!e.hadRecentInput) v += e.value; }).observe({ type: "layout-shift", buffered: true }); setTimeout(() => r(+v.toFixed(4)), 300); })`);
  check("no layout shift while loading", cls < 0.02, { cls });
  await shot("desktop-top.png");

  await ev(`window.scrollTo(0, document.getElementById("flows").offsetTop - 70)`);
  await sleep(3000);
  const row = await ev(`["cylinder-in-stream", "flag", "heart-valve"].map(id => { const v = document.querySelector("#film-" + id + " video");
    return { id, paused: v.paused, t: +v.currentTime.toFixed(2), start: +v.dataset.start, dur: +(v.duration || 0).toFixed(2) }; })`);
  check("cards on screen play", row.every((f) => !f.paused && f.t > 0), row);
  check("each starts from its poster's frame (time near or past its start)", row.every((f) => f.t >= f.start - 0.05 || f.t < 1.5), row);
  const reelNow = await film("video.reel-film");
  check("the reel pauses once scrolled away", reelNow.paused, reelNow);
  await shot("desktop-cards.png");

  await clickSel("#film-flag .ftoggle");
  await sleep(600);
  const paused = await ev(`(() => { const v = document.querySelector("#film-flag video"), b = document.querySelector("#film-flag .ftoggle");
    return { paused: v.paused, label: b.getAttribute("aria-label") }; })()`);
  check("pause button pauses and says Play", paused.paused && paused.label === "Play: A flag in the wind", paused);
  await ev(`window.scrollBy(0, 1)`);
  await sleep(800);
  check("a film paused by hand stays paused after scrolling", (await film("#film-flag video")).paused);
  await clickSel("#film-flag .ftoggle");
  await sleep(800);
  const again = await ev(`(() => { const v = document.querySelector("#film-flag video"), b = document.querySelector("#film-flag .ftoggle");
    return { paused: v.paused, label: b.getAttribute("aria-label") }; })()`);
  check("play button plays again and says Pause", !again.paused && again.label === "Pause: A flag in the wind", again);

  await ev(`window.scrollTo(0, 0)`);
  await sleep(1200);
  await clickSel(".chip:nth-child(3)");
  await sleep(1200);
  const chip = await ev(`(() => { const v = document.querySelector("video.reel-film"); return { t: +v.currentTime.toFixed(2),
    paused: v.paused, current: [...document.querySelectorAll(".chip")].filter(c => c.getAttribute("aria-current")).map(c => c.textContent),
    start: +document.querySelector(".chip:nth-child(3)").dataset.t }; })()`);
  check("a scene button takes the reel to its scene", !chip.paused && chip.t >= chip.start && chip.t < chip.start + 3 && chip.current[0] === "A wave breaks", chip);

  await clickSel("#film-glass-bottle .fexpand");
  await sleep(2000);
  const big = await ev(`(() => { const d = document.getElementById("viewer"), v = d.querySelector("video");
    return { open: d.open, paused: v.paused, t: +v.currentTime.toFixed(2), title: d.querySelector("h3")?.textContent,
      links: [...d.querySelectorAll("a")].map(a => a.textContent), fits: d.scrollHeight <= d.clientHeight + 1,
      w: Math.round(d.getBoundingClientRect().width) }; })()`);
  check("watch large opens the film in a dialog, playing", big.open && !big.paused && big.title === "A glass bottle shatters", big);
  check("the dialog shows how it was checked and the scenario", big.links.length === 2, big.links);
  check("the dialog fits the screen without scrolling", big.fits, big);
  await shot("desktop-viewer.png");
  await key("Escape", "Escape", 27);
  await sleep(500);
  const closed = await ev(`({ open: document.getElementById("viewer").open, focus: document.activeElement.getAttribute("aria-label"),
    src: document.querySelector(".viewer-film").getAttribute("src") })`);
  check("Escape closes it, stops the film and returns focus", !closed.open && closed.src === null && closed.focus === "Watch large: A glass bottle shatters", closed);

  await clickSel('.domains a[href="#space"]');
  await sleep(2500);
  const jumped = await ev(`({ hash: location.hash, top: Math.round(document.getElementById("space").getBoundingClientRect().top) })`);
  check("a domain pill jumps to its films", jumped.hash === "#space" && Math.abs(jumped.top) < 140, jumped);

  // B. reduced motion: nothing plays by itself; a button still plays a film
  await media([{ name: "prefers-reduced-motion", value: "reduce" }]);
  await go(BASE + "/films/");
  await sleep(2500);
  const still = await ev(`[...document.querySelectorAll("video.sfilm")].filter(v => !v.paused).length`);
  check("reduced motion: no film plays by itself", still === 0, { playing: still });
  await clickSel(".reel-media .ftoggle");
  await sleep(1500);
  const asked = await film("video.reel-film");
  check("reduced motion: the play button still plays the reel", !asked.paused, asked);
  await media([]);

  // C. phone
  await viewport(375, 812, true, 2);
  await go(BASE + "/films/");
  await sleep(3000);
  const phone = await ev(`({ sw: document.documentElement.scrollWidth, w: 375, scale: visualViewport.scale, iw: innerWidth,
    gutter: Math.round(document.querySelector(".films-hero .wrap").getBoundingClientRect().left + parseFloat(getComputedStyle(document.querySelector(".films-hero .wrap")).paddingLeft)),
    pills: (() => { const n = document.querySelector(".domains"); return { scrolls: n.scrollWidth > n.clientWidth }; })(),
    reel: !document.querySelector("video.reel-film").paused, cols: getComputedStyle(document.querySelector(".fgrid")).gridTemplateColumns.split(" ").length })`);
  check("phone: no sideways scroll of the page", phone.sw <= phone.w && phone.iw === 375 && phone.scale === 1, phone);
  check("phone: 16 px gutter", phone.gutter === 16, phone);
  check("phone: one column of cards, the reel plays inline", phone.cols === 1 && phone.reel, phone);
  await sleep(6500);
  const inView = await ev(`(() => { const row = document.querySelector(".chips"), c = row.querySelector('[aria-current="true"]');
    const r = row.getBoundingClientRect(), b = c.getBoundingClientRect(); return { scene: c.textContent, inside: b.left >= r.left - 1 && b.right <= r.right + 1,
      t: +document.querySelector("video.reel-film").currentTime.toFixed(1) }; })()`);
  check("phone: the scene playing stays in view in its row", inView.inside && inView.scene !== "Glass shatters", inView);
  await ev(`window.scrollTo(0, 0)`);
  await sleep(300);
  await shot("phone-top.png");
  await ev(`window.scrollTo(0, document.getElementById("flows").offsetTop - 64)`);
  await sleep(2500);
  await shot("phone-cards.png");
  await clickSel("#film-heart-valve .fexpand");
  await sleep(1800);
  const pv = await ev(`(() => { const d = document.getElementById("viewer"); return { open: d.open, fits: d.scrollHeight <= d.clientHeight + 1,
    w: Math.round(d.getBoundingClientRect().width) }; })()`);
  check("phone: the dialog opens within the screen", pv.open && pv.w <= 375, pv);
  await shot("phone-viewer.png");
  await key("Escape", "Escape", 27);

  // D. the system set to dark: the page keeps the light studio look (house rule); the prepared dark variant
  await viewport(1280, 860);
  await media([{ name: "prefers-color-scheme", value: "dark" }]);
  await go(BASE + "/films/");
  await sleep(1500);
  const bg = await ev(`getComputedStyle(document.body).backgroundColor`);
  check("system dark: the page stays light", bg === "rgb(242, 241, 238)", bg);
  await ev(`document.documentElement.setAttribute("data-theme", "dark"); window.scrollTo(0, document.getElementById("flows").offsetTop - 300)`);
  await sleep(1500);
  await shot("dark-variant-off-by-default.png");
  await media([]);

  // E. the front page: the new link, and a header that still fits
  for (const [page, w] of [["/", 1280], ["/", 1101], ["/", 1100], ["/", 1024], ["/", 900], ["/films/", 900], ["/lab/", 900]]) {
    await viewport(w, 800);
    await go(BASE + page);
    await sleep(500);
    const head = await ev(`(() => { const r = document.querySelector(".top-row"); const nav = document.querySelector(".nav");
      const menu = document.querySelector(".menu");
      return { fits: r.scrollWidth <= r.clientWidth + 1, films: !!document.querySelector('.top a[href$="films/"]'),
        navShown: getComputedStyle(nav).display !== "none", menuShown: getComputedStyle(menu).display !== "none",
        wraps: getComputedStyle(nav).display !== "none" && Math.round(nav.getBoundingClientRect().height) > 30 }; })()`);
    check(`header of ${page} at ${w} px: links in one line or in the menu`, head.fits && !head.wraps && head.films && (head.navShown || head.menuShown), head);
  }
  check("no script errors", errors.length === 0, errors);
} catch (e) {
  check("harness", false, String(e && e.stack || e));
} finally {
  chrome.kill("SIGTERM");
  await sleep(800);
  fs.rmSync(profile, { recursive: true, force: true });
  const failed = results.filter((r) => !r.ok).length;
  if (OUT) fs.writeFileSync(path.join(OUT, "check.json"), JSON.stringify({ when: new Date().toISOString(), base: BASE, failed, results }, null, 1));
  console.log(`${results.length - failed} passed, ${failed} failed`);
  process.exit(failed ? 1 : 0);
}
