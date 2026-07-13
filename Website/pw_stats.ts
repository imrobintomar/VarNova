import { chromium } from "@playwright/test";
(async () => {
  const b = await chromium.launch({ executablePath: "/usr/bin/google-chrome", args: ["--no-sandbox","--disable-setuid-sandbox","--disable-gpu"] });
  const p = await b.newPage();
  await p.setViewportSize({ width: 1440, height: 900 });
  await p.goto("http://localhost:3001", { waitUntil: "networkidle" });
  await p.waitForTimeout(800);
  await p.evaluate(() => window.scrollTo(0, window.innerHeight));
  await p.waitForTimeout(1200);
  await p.screenshot({ path: "/tmp/stats_cards.png" });
  await b.close();
  console.log("done");
})();
