const { chromium }=require('playwright');
const {pathToFileURL}=require('node:url');
const {execFileSync}=require('node:child_process');
const assert=require('node:assert/strict');
const cli=(...args)=>JSON.parse(execFileSync('python3',['site/kit/scorecheck.py',...args],{encoding:'utf8'}));
(async()=>{
const browser=await chromium.launch({channel:"chrome"});
try {
const page=await browser.newPage({viewport:{width:1280,height:920}}),errors=[];
page.setDefaultTimeout(4000);
page.on('pageerror',e=>errors.push(e.message));
page.on('request',r=>{if(/^https?:/.test(r.url()))errors.push(r.url())});
await page.goto(pathToFileURL("site/review/index.html").href);
await page.screenshot({path:'cache/v8/desktop.png'});
const fs=require('node:fs');
const archive=page.waitForEvent('download');await page.click('.download');
assert.deepEqual(fs.readFileSync(await (await archive).path()),fs.readFileSync('site/scorecheck-kit-1.0.1.zip'));
const cases=cli("list").cases;assert.equal(cases.length,7);
for(const id of cases){
 await page.click('[data-id="'+id+'"]');
 await page.waitForFunction(id=>location.hash==='#'+id && document.querySelector('#input').getAttribute('href')==='../cases/'+id+'.json',id);
 const input=page.waitForEvent('download');await page.click('#input');
 const bytes=fs.readFileSync(await (await input).path());
 assert.deepEqual(bytes,fs.readFileSync('site/cases/'+id+'.json'));
 assert.deepEqual(JSON.parse(bytes.toString()),cli('show',id));
 await page.click('#compare');
 assert.match(await page.innerText('#feedback'),/every row/);
 const labels=cli('run',id);
 for(const [r,label] of Object.entries(labels))await page.getByLabel(r+' label',{exact:true}).selectOption(label);
 await page.click('#compare');
 assert.match(await page.innerText('#feedback'),/All labels/);
 const d=page.waitForEvent('download');await page.click('#save');
 const path=await (await d).path();
 assert.equal(cli('grade',id,path).disagreeing_ids.length,0);
 await page.click('summary');
 await page.selectOption('#method','kit-replay');await page.selectOption('#verdict','reproduced');
 await page.fill('#evidence_summary','Smoke test replay of all rows in this case.');
 await page.fill('#limitations','Fixture only. No adjudication.');
 await page.click('#form button');
 assert.match(await page.innerText('#notice'),/supporting row/);
 await page.locator('#citations input').first().check();
 const finding=page.waitForEvent('download');await page.click('#form button');
 const findingPath=await (await finding).path();
 assert.equal(cli('check',id,findingPath).valid,true);
 assert.deepEqual(JSON.parse(fs.readFileSync(findingPath,'utf8')).evidence_ids,[Object.keys(labels)[0]]);
}
await page.setViewportSize({width:375,height:812});
assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);
await page.screenshot({path:'cache/v8/mobile.png',fullPage:true});
await page.click('[data-id="terms-01"]');
await page.locator('#rows select').first().selectOption('same');
await page.click('#compare');assert.match(await page.innerText('#feedback'),/m1/);
const firstPass=page.waitForEvent('download');
await page.click('#first');
assert.deepEqual(JSON.parse(fs.readFileSync(await (await firstPass).path(),'utf8')),cli('run','terms-01'));
assert.deepEqual(errors,[]);
console.log("All seven cases, browser and CLI, downloads, mobile width, discrepancy and no outbound requests passed.");
}finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
