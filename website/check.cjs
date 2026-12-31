// Run with Node.js, Playwright and Chrome. No server or network connection needed.
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const path = require('node:path');
const { pathToFileURL } = require('node:url');
const { chromium } = require('playwright');

async function check() {
  const browser = await chromium.launch({ channel: 'chrome' });
  const failures = [];
  try {
    const page = await browser.newPage({ offline: true, viewport: { width: 1360, height: 850 } });
    page.setDefaultTimeout(15000);
    page.on('pageerror', e => failures.push(e.message));
    await page.goto(pathToFileURL(path.join(__dirname, 'index.html')).href);
    const id = key => page.locator('#' + key);
    const item = name => page.getByRole('menuitem', { name, exact: true });
    const download = async key => {
      const result = page.waitForEvent('download');
      await id(key).click();
      return fs.readFile(await (await result).path(), 'utf8');
    };
    assert.equal(await page.locator('article canvas').count(), 3);
    await id('dataButton').click();
    await page.getByRole('dialog', { name: 'Import network' }).waitFor();
    await page.keyboard.press('Escape');
    await id('quickGuide').click();
    await id('guide').getByText('Import your own data').click();
    assert.equal(await id('guide').locator('code:visible').count(), 2);
    await page.keyboard.press('Escape');

    // The demo is dense enough to sample while dragging across three panels.
    const box = await page.locator('article canvas').first().boundingBox();
    const x = box.x + box.width / 2, y = box.y + box.height / 2;
    await page.mouse.move(x, y);
    await page.mouse.down();
    await page.mouse.move(x + 25, y + 8);
    const sampled = page.locator('.panelhead small').filter({ hasText: 'Sampled edges' });
    await sampled.first().waitFor();
    assert.equal(await sampled.count(), 3);
    await page.mouse.up();
    await sampled.first().waitFor({ state: 'hidden' });
    await id('home').click();

    await id('colourMenu').click();
    await item('Network measures').hover();
    await item('Spectral & walk-based influence').click();
    await page.locator('.flyout [data-key="@weighted_pagerank"]').click();
    await id('sizeMenu').click();
    await item('Network measures').click();
    await item('Local connectivity & cohesion').click();
    await page.locator('.flyout [data-key="@degree"]').click();
    await page.getByText('More node options', { exact: true }).click();
    await id('colourLow').fill('5');
    await id('colourHigh').fill('95');
    await id('sizeHigh').fill('90');
    await id('sizeHigh').press('Tab');
    await id('paletteMenu').click();
    assert.equal(await page.locator('.paletteItem .swatch').count(), 29);
    await page.locator('.paletteItem').filter({ hasText: 'NPG' }).click();
    await id('openExport').click();
    await item('R script').click();
    await page.getByRole('dialog', { name: 'Recreate in R' }).waitFor();
    const settings = JSON.parse(await download('saveR'));
    assert.deepEqual([settings.field, settings.sizeBy, settings.palette],
                     ['@weighted_pagerank', '@degree', 'NPG']);
    assert.deepEqual([settings.colourLow, settings.colourHigh, settings.sizeLow, settings.sizeHigh],
                     [5, 95, 0, 90]);
    const script = await download('downloadR');
    assert.match(script, /ez_save_settings <- function/);
    assert.match(script, /plot <- render_network\(ez_data\)/);
    await id('closeR').click();

    await id('openExport').click();
    await item('Network measures').click();
    const csv = (await download('downloadMeasures')).trim().split(/\r?\n/);
    assert.equal(csv.length, 321);
    assert.equal(csv[0], 'node_id,degree,strength,weighted_pagerank');
    assert.deepEqual(csv[1].split(',').slice(0, 3), ['"1"', '18', '5.408732']);
    await id('closeMeasures').click();

    await page.setViewportSize({ width: 375, height: 760 });
    await id('controls').click();
    await id('colourMenu').click();
    await item('Network measures').click();
    await item('Spectral & walk-based influence').click();
    const selected = page.locator('.flyout:visible [aria-checked="true"]');
    assert.equal(await selected.getAttribute('data-key'), '@weighted_pagerank');
    await page.keyboard.press('Escape');
    assert.deepEqual(failures, []);
  } finally {
    await browser.close();
  }
}
check().catch(error => { console.error(error); process.exitCode = 1; });
