import { chromium } from "@playwright/test";
(async () => {
  const browser = await chromium.launch({
    executablePath: "/usr/bin/google-chrome",
    args: ["--no-sandbox", "--disable-setuid-sandbox", "--disable-gpu", "--force-dark-mode"],
  });
  const page = await browser.newPage();
  await page.emulateMedia({ colorScheme: "dark" });
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto("http://localhost:3001", { waitUntil: "networkidle" });
  await page.waitForTimeout(2800);
  await page.screenshot({ path: "/tmp/hero_dark_pink.png", fullPage: false });
  await browser.close();
})();
