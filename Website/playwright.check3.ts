import { chromium } from "@playwright/test";
(async () => {
  const browser = await chromium.launch({
    executablePath: "/usr/bin/google-chrome",
    args: ["--no-sandbox", "--disable-setuid-sandbox", "--disable-gpu"],
  });
  const page = await browser.newPage();
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto("http://localhost:3001", { waitUntil: "networkidle" });
  await page.waitForTimeout(500);

  // scroll to workflow section gradually to trigger useInView
  for (let y = 0; y <= 3000; y += 200) {
    await page.evaluate((pos) => window.scrollTo(0, pos), y);
    await page.waitForTimeout(100);
  }
  await page.waitForTimeout(3000); // let all animations complete

  // scroll back to the top of workflow and screenshot
  await page.evaluate(() => {
    const el = document.getElementById("workflow");
    if (el) el.scrollIntoView({ behavior: "instant" });
  });
  await page.waitForTimeout(500);
  await page.screenshot({ path: "/tmp/wf_top.png", fullPage: false });
  console.log("workflow top saved");

  // scroll 1000px into the section
  await page.evaluate(() => window.scrollBy(0, 1000));
  await page.waitForTimeout(300);
  await page.screenshot({ path: "/tmp/wf_mid.png", fullPage: false });
  console.log("workflow mid saved");

  await page.evaluate(() => window.scrollBy(0, 1000));
  await page.waitForTimeout(300);
  await page.screenshot({ path: "/tmp/wf_bot.png", fullPage: false });
  console.log("workflow bot saved");

  await browser.close();
})();
