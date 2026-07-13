import { chromium } from "@playwright/test";
(async () => {
  const browser = await chromium.launch({
    executablePath: "/usr/bin/google-chrome",
    args: ["--no-sandbox", "--disable-setuid-sandbox", "--disable-gpu"],
  });
  const page = await browser.newPage();
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto("http://localhost:3001/#workflow", { waitUntil: "networkidle" });
  await page.waitForTimeout(500);
  // Slowly scroll to trigger all useInView animations
  for (let i = 0; i < 8; i++) {
    await page.evaluate((step) => window.scrollBy(0, step), 400);
    await page.waitForTimeout(250);
  }
  await page.waitForTimeout(2500);
  await page.screenshot({ path: "/tmp/varnova_workflow_full.png", fullPage: false });
  console.log("done");
  await browser.close();
})();
