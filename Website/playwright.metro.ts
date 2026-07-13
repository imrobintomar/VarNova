import { chromium } from "@playwright/test";
(async () => {
  const browser = await chromium.launch({
    executablePath: "/usr/bin/google-chrome",
    args: ["--no-sandbox", "--disable-setuid-sandbox", "--disable-gpu"],
  });
  const page = await browser.newPage();
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto("http://localhost:3001", { waitUntil: "networkidle" });
  await page.waitForTimeout(400);

  // Gradually scroll so useInView triggers the workflow section
  for (let y = 0; y <= 2800; y += 200) {
    await page.evaluate((pos) => window.scrollTo(0, pos), y);
    await page.waitForTimeout(80);
  }

  // Scroll back to top of workflow section
  await page.evaluate(() => {
    const el = document.getElementById("workflow");
    if (el) el.scrollIntoView({ behavior: "instant" });
  });
  await page.waitForTimeout(2000); // let particles animate for 2s

  await page.screenshot({ path: "/tmp/metro_map.png", fullPage: false });
  console.log("done");
  await browser.close();
})();
