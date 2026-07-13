import { chromium } from "@playwright/test";
(async () => {
  const b = await chromium.launch({ executablePath: "/usr/bin/google-chrome", args: ["--no-sandbox","--disable-setuid-sandbox","--disable-gpu"] });
  const p = await b.newPage();
  await p.setViewportSize({ width: 1440, height: 900 });
  await p.goto("http://localhost:3001", { waitUntil: "networkidle" });
  await p.waitForTimeout(2500);
  await p.screenshot({ path: "/tmp/hero_light.png" });
  console.log("ok");
  await b.close();
})();
