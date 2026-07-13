import { chromium } from "@playwright/test";
(async () => {
  const b = await chromium.launch({ executablePath: "/usr/bin/google-chrome", args: ["--no-sandbox","--disable-setuid-sandbox","--disable-gpu"] });
  const p = await b.newPage();
  await p.setViewportSize({ width: 1440, height: 900 });
  await p.goto("http://localhost:3001", { waitUntil: "networkidle" });
  for (let y = 0; y <= 5000; y += 300) { await p.evaluate((v) => window.scrollTo(0,v), y); await p.waitForTimeout(60); }
  await p.evaluate(() => { const el = document.getElementById("benchmark"); if(el) el.scrollIntoView({behavior:"instant"}); });
  await p.waitForTimeout(1500);
  await p.screenshot({ path: "/tmp/benchmark_table.png" });
  await b.close(); console.log("done");
})();
