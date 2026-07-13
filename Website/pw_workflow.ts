import { chromium } from "@playwright/test";
(async () => {
  const b = await chromium.launch({ executablePath: "/usr/bin/google-chrome", args: ["--no-sandbox","--disable-setuid-sandbox","--disable-gpu"] });
  const p = await b.newPage();
  await p.setViewportSize({ width: 1440, height: 900 });
  await p.goto("http://localhost:3001", { waitUntil: "networkidle" });
  // scroll gradually to trigger useInView
  for (let y = 0; y <= 3000; y += 300) { await p.evaluate((v) => window.scrollTo(0,v), y); await p.waitForTimeout(80); }
  await p.evaluate(() => { const el = document.getElementById("workflow"); if(el) el.scrollIntoView({behavior:"instant"}); });
  await p.waitForTimeout(1800);
  await p.screenshot({ path: "/tmp/workflow_redesign.png" });
  await p.evaluate(() => window.scrollBy(0, 900));
  await p.waitForTimeout(600);
  await p.screenshot({ path: "/tmp/workflow_cards.png" });
  await b.close(); console.log("done");
})();
