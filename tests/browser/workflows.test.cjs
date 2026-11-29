/* Real headless Chromium, real Web Workers, static hosting only. */
const {test,before,after}=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const http=require('node:http');
const {chromium:playwright}=require('@playwright/test');
const programs=require('../../programs');
let browser,server,origin;
const publicFiles=new Set(['index.html','analysis.js','advanced.js','app.js','programs.js','workflows.js','suite.js','worker.js','styles.css']);
before(async()=>{
 const {default:chromium,inflate}=await import('@sparticuz/chromium');
 const executablePath=await chromium.executablePath();
 if(process.platform==='linux'){
   const location=path.dirname(require.resolve('@sparticuz/chromium'));
   const archive=path.resolve(location,'../bin/al2023.tar.br');
   if(fs.existsSync(archive)){const libraries=await inflate(archive);process.env.LD_LIBRARY_PATH=path.join(libraries,'lib')+(process.env.LD_LIBRARY_PATH?':'+process.env.LD_LIBRARY_PATH:'');}
 }
 browser=await playwright.launch({executablePath,args:chromium.args.filter(arg=>!['--disable-web-security','--allow-running-insecure-content','--disable-site-isolation-trials'].includes(arg)),headless:true});
 server=http.createServer((request,response)=>{
   const name=new URL(request.url,'http://test').pathname.slice(1)||'index.html';
   if(!publicFiles.has(name)){response.writeHead(404);response.end();return;}
   response.setHeader('Content-Type',name.endsWith('.js')?'text/javascript':name.endsWith('.css')?'text/css':'text/html');
   response.end(fs.readFileSync(path.resolve(__dirname,'../..',name)));
 });
 await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));origin=`http://127.0.0.1:${server.address().port}`;
});
after(async()=>{if(browser)await browser.close();if(server)await new Promise(resolve=>server.close(resolve));});
async function pageTest(fn,viewport={width:1365,height:950}) {
 const page=await browser.newPage({viewport});const errors=[],requests=[];
 page.on('pageerror',error=>errors.push(error.message));
 page.on('request',request=>requests.push({method:request.method(),url:request.url()}));
 await page.route('https://fonts.**/*',route=>route.abort());
 try{await page.goto(origin);await fn(page);assert.deepEqual(errors,[]);assert.equal(requests.some(r=>r.method==='POST'),false,'no analysis network requests');}
 finally{await page.close();}
}
async function select(page,id){await page.locator('#programSearch').fill(id);await page.locator('#programList button').filter({has:page.locator('strong',{hasText:new RegExp('^'+id+'$')})}).click();}
for(const p of programs)test(`Chromium + real worker: ${p.id} example`,async()=>pageTest(async page=>{
 await select(page,p.id);await page.locator('#labRun').click();
 await page.locator('#labOutputs details').first().waitFor({timeout:30000});
 assert.equal(await page.locator('#labError').textContent(),'');
 assert.ok((await page.locator('#labStatus').textContent()).length>0);
 assert.equal(await page.locator('#labCancel').isVisible(),false);
}));
test('Chromium main UPGMA builds and downloads Newick',async()=>pageTest(async page=>{
 await page.locator('#run').click();await page.locator('#treeArea svg').waitFor();
 const pending=page.waitForEvent('download');await page.locator('#download').click();const download=await pending;
 assert.equal(download.suggestedFilename(),'phoenix-tree.nwk');
 const text=fs.readFileSync(await download.path(),'utf8');assert.match(text,/Human/);assert.ok(text.endsWith(';\n'));
}));
test('Chromium NJ result invalidates on model change',async()=>pageTest(async page=>{
 await page.locator('#method').selectOption('nj');await page.locator('#run').click();await page.locator('#treeArea svg').waitFor();
 assert.match(await page.locator('#statMethod').textContent(),/unrooted/);
 await page.locator('#model').selectOption('jc');assert.equal(await page.locator('#download').isDisabled(),true);
}));
test('Chromium cancellation terminates real worker',async()=>pageTest(async page=>{
 await select(page,'dnapenny');
 await page.locator('#labInput').fill(Array.from({length:7},(_,i)=>`>t${i}\n`+['A','C','G','T'][i%4].repeat(1500)).join('\n'));
 await page.locator('#labRun').click();await page.locator('#labCancel').click();
 assert.match(await page.locator('#labStatus').textContent(),/cancelled/);
 assert.equal(await page.locator('#labOutputs details').count(),0);
 assert.equal(await page.locator('#labRun').isDisabled(),false);
}));
test('Chromium validation error has no stale result',async()=>pageTest(async page=>{
 await page.locator('#labRun').click();await page.locator('#labOutputs details').waitFor();
 await page.locator('#labInput').fill('not an alignment');await page.locator('#labRun').click();
 await page.locator('#labError').filter({hasText:/header/}).waitFor();assert.equal(await page.locator('#labOutputs details').count(),0);
}));
test('Chromium SVG download is a usable standalone diagram',async()=>pageTest(async page=>{
 await select(page,'drawtree');await page.locator('#labRun').click();await page.locator('.plot-preview').waitFor();
 assert.equal(await page.locator('.plot-preview').evaluate(img=>img.complete&&img.naturalWidth>0),true);
 const pending=page.waitForEvent('download');await page.locator('#labOutputs .download').click();const download=await pending;
 assert.equal(download.suggestedFilename(),'tree.svg');assert.match(fs.readFileSync(await download.path(),'utf8'),/<svg xmlns=/);
}));
for(const width of [320,375,768,1440])test(`Chromium ${width}px: no horizontal page overflow`,async()=>pageTest(async page=>{
 assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=window.innerWidth),true);
 await page.locator('#run').click();await page.locator('#treeArea svg').waitFor();
 assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=window.innerWidth),true);
},{width,height:900}));
