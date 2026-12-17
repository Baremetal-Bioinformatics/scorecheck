// Optional local UI smoke test. Requires Playwright and Chrome.
const { chromium } = require('playwright');
const { pathToFileURL } = require('url');
const assert = require('node:assert/strict');
(async () => {
  const browser = await chromium.launch({channel:'chrome'});
  try {
    const page = await browser.newPage();
    page.setDefaultTimeout(4000);
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    async function review(name, decision) {
      await page.fill('#reviewer',name);
      await page.press('#reviewer','Tab');
      await page.selectOption('#review',decision);
      await page.fill('#memo','Synthetic fixture test');
      await page.click('#save');
    }
    await page.goto(pathToFileURL(process.argv[2]).href);
    assert.equal(await page.locator('tbody tr').first().innerText().then(t=>t.includes('Blinded')),true);
    const selectedID=await page.locator('#detail h2').innerText();
    await review('one','Intentional');
    const downloading = page.waitForEvent('download');
    await page.click('#export');
    const file = await (await downloading).path();
    await page.goto(pathToFileURL(process.argv[3]).href);
    await page.setInputFiles('#file',file);
    await page.getByText('1 decisions imported.',{exact:false}).waitFor();
    await page.fill('#q',selectedID);
    await review('two','Discrepancy');
    await page.getByText(/Reviewers disagree/).waitFor();
    await page.setInputFiles('#file',file);
    await page.getByText('0 decisions imported.',{exact:false}).waitFor();
    await page.setInputFiles('#file',{name:'bad.json',mimeType:'application/json',buffer:Buffer.from('[{}]')});
    await page.getByText(/Import rejected/).waitFor();
    if(process.argv[4]){
      await page.goto(pathToFileURL(process.argv[4]).href);
      await page.click('#clear');
      const v9 = process.argv[5] === 'v09';
      const v8 = process.argv[5] === 'v08' || v9;
      const coverage = v9 ? require('node:fs').readFileSync('results/coverage9.csv','utf8').trim().split('\n').at(-1).split(',') : [];
      const current = v8 || process.argv[5] === 'v07';
      if(current){
        assert.equal(await page.locator('#rows tr').count(),v9?2118:v8?2078:2042);
        await page.fill('#q','PGS002932');
        assert.equal(await page.locator('#rows tr').count(),1);
        await page.fill('#q','');
      }
      await page.click('[data-type="review"]');
      assert.equal(await page.locator('#rows tr').count(),v9?Number(coverage[8]):v8?32:current || process.argv[5]==='v06'?27:process.argv[5]?19:18);
      await page.fill('#q','PGS004682');
      await page.getByText(/0 differ as 64-bit floats/).waitFor();
      await page.fill('#q','');
      if(v9){
        await page.fill('#q','PGS004941');
        await page.getByText(/2 rows lack a chromosome or a positive digits-only/).waitFor();
        await page.fill('#q','');
      }
      await page.click('[data-type="counts"]');
      assert.equal(await page.locator('#rows tr').count(),v8?9:current || process.argv[5]==='v06'?8:7);
      if(v8){
        await page.fill('#q','PGS000018');
        assert.equal(await page.locator('#rows tr').count(),1);
        assert.equal(await page.getByText('File header count differs from observed rows.').count(),2);
      }
      console.log('Catalog filters, row counts and weight deltas passed.');
    }
    assert.deepEqual(errors,[]);
    console.log('Blind review, import, conflict, deduplication and rejection passed.');
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
