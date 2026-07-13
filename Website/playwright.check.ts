import { chromium } from "@playwright/test";

(async () => {
  const browser = await chromium.launch({
    executablePath: "/usr/bin/google-chrome",
    args: ["--no-sandbox", "--disable-setuid-sandbox", "--disable-gpu"],
  });
  const page = await browser.newPage();
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto("http://localhost:3001", { waitUntil: "networkidle" });
  await page.waitForTimeout(2500); // let animations run
  await page.screenshot({ path: "/tmp/varnova_hero.png", fullPage: false });
  console.log("Hero screenshot saved.");

  // Scroll to workflow
  await page.evaluate(() => window.scrollTo(0, window.innerHeight * 1.4));
  await page.waitForTimeout(1200);
  await page.screenshot({ path: "/tmp/varnova_workflow.png" });
  console.log("Workflow screenshot saved.");

  // Scroll to performance
  await page.evaluate(() => window.scrollTo(0, window.innerHeight * 3.5));
  await page.waitForTimeout(1200);
  await page.screenshot({ path: "/tmp/varnova_perf.png" });
  console.log("Perf screenshot saved.");

  await browser.close();
})();
