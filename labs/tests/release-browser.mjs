// Native delivery smoke gate across viewport, layout and reading preferences.
// Run with PLAYWRIGHT_AT=path/to/npm/project node labs/tests/release-browser.mjs SITE [chromium|webkit]
// A system Chromium executable is optional for local developer checks only.
import assert from "node:assert/strict";
import {createServer} from "node:http";
import {existsSync,readFileSync,statSync} from "node:fs";
import {join,resolve,extname} from "node:path";
import {createRequire} from "node:module";
const [site,only]=process.argv.slice(2);
const pw=createRequire(join(resolve(process.env.PLAYWRIGHT_AT||"."),"index.js"))("playwright");
const types={html:"text/html",mjs:"text/javascript",js:"text/javascript",css:"text/css",wasm:"application/wasm",svg:"image/svg+xml",json:"application/json",jpg:"image/jpeg",png:"image/png",webp:"image/webp",mp4:"video/mp4",woff2:"font/woff2",otf:"font/otf"};
const server=createServer((req,res)=>{
 const url=new URL(req.url,"http://localhost");
 if(!url.pathname.startsWith("/GRKit/")||decodeURIComponent(url.pathname).includes(".."))return res.writeHead(req.url==="/favicon.ico"?204:404).end();
 let file=join(site,decodeURIComponent(url.pathname.slice(7)));
 if(existsSync(file)&&statSync(file).isDirectory())file=join(file,"index.html");
 if(!existsSync(file))return res.writeHead(404).end();
 res.writeHead(200,{"content-type":types[extname(file).slice(1)]||"application/octet-stream"}).end(readFileSync(file));
});
await new Promise(r=>server.listen(0,"127.0.0.1",r));
const base="http://127.0.0.1:"+server.address().port+"/GRKit/";
let cases=0;
try{
 for(const engine of ["chromium","webkit"]){
  if(only&&engine!==only)continue;
  const executablePath=engine==="chromium"?process.env.PLAYWRIGHT_CHROMIUM_EXECUTABLE:null;
  const browser=await pw[engine].launch(executablePath?{executablePath}:{});
  try{
   for(const [width,height] of [[320,568],[390,844],[1363,900]])for(const layout of ["native","plain"]){
    const context=await browser.newContext({viewport:{width,height},reducedMotion:"reduce"});
    const page=await context.newPage(),errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    page.on("response",r=>{if(r.status()>=400&&r.url().startsWith(base))errors.push(r.status()+" "+r.url())});
    const query="?layout="+layout+"&theme=light&size=160&readingMotion=reduce&view=grid&density=compact";
    await page.goto(base+query);
    await page.locator(".native-count").waitFor();
    assert.match(await page.locator(".native-count").innerText(),/6 of 6/);
    if(width>=1000)await page.waitForFunction(()=>[...document.querySelectorAll('#labs .native-lab-grid')].filter(e=>e.getBoundingClientRect().width>0).every(e=>e.children.length===2));
    const measures=await page.locator("#labs .native-card:visible .picture").evaluateAll(es=>es.map(e=>e.getBoundingClientRect().width));
    assert.equal(measures.length,6);
    assert.ok(Math.max(...measures)-Math.min(...measures)<1,"same actual card width");
    const grids=await page.locator("#labs .native-lab-grid:visible").evaluateAll(es=>es.map(e=>({tracks:getComputedStyle(e).gridTemplateColumns.trim().split(/\s+/).length,width:e.getBoundingClientRect().width,children:e.children.length})));
    assert.ok(grids.every(g=>g.tracks<=2),"small GRKit catalogue never has empty desktop tracks beyond two");
    if(width>=1000){assert.ok(grids.every(g=>g.tracks===2&&g.children===2),"featured, new and remaining each fill the same two desktop tracks");assert.ok(measures.every(x=>x>grids[0].width*.46),"desktop card uses nearly half grid width");}
    if(width<=390)assert.ok(grids.every(g=>g.tracks===1),"large-text phone uses one track");
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),"home horizontally fits");
    const info=page.getByRole("button",{name:"More about A black hole lens"});
    await info.focus();await page.keyboard.press("Enter");
    const popup=page.locator("#native-info-popover");await popup.waitFor({state:"visible"});
    assert.match(await popup.locator("code").innerText(),/hole\.launch/);
    assert.match(await popup.getByRole("link",{name:"Documentation for A black hole lens"}).getAttribute("href"),/docs\/labs\/a-black-hole-lens\.html/);
    await page.keyboard.press("Escape");
    assert.equal(await info.evaluate(e=>document.activeElement===e),true);
    await page.locator("#nativeViewOpen").click();
    const menu=page.getByRole("dialog",{name:"View"});
    await menu.waitFor();
    const box=await menu.boundingBox();
    assert.ok(box.x>=-1&&box.x+box.width<=width+1&&box.y>=-1&&box.y+box.height<=height+1,"View fits viewport");
    await menu.getByRole("button",{name:"Done"}).click();
    await page.goto(base+"showcase/"+query+"#new-labs");
    await page.waitForURL(/\/GRKit\/\?.*#new-labs$/,{timeout:15000});
    await page.locator(".native-count").waitFor();
    await page.goto(base+"docs/labs/a-black-hole-lens.html?layout="+(layout==="plain"?"academic":"modern")+"&theme=dark&size=160&motion=reduce#a-black-hole-lens");
    await page.locator("article").waitFor();
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),"guide horizontally fits");
    if(width>=1000){
      await page.goto(base+"lab/orbits/?layout="+(layout==="plain"?"plain":"workbench")+"&theme=light&readingSize=160&panel=right&readingMotion=reduce");
      await page.locator(".beside label.slide:visible").first().waitFor();
      await page.waitForFunction(()=>document.documentElement.dataset.largeText==="true"&&document.documentElement.dataset.panel==="right");
      const controlRows=await page.locator(".beside label.slide:visible").evaluateAll(rows=>rows.map(r=>{const label=r.querySelector(":scope > span:first-child"),range=r.querySelector(":scope > input[type=range]"),value=r.querySelector(":scope > output,:scope > .exact");return {row:r.getBoundingClientRect().width,label:label.getBoundingClientRect().width,range:range.getBoundingClientRect().width,value:value.getBoundingClientRect().width,labelBottom:label.getBoundingClientRect().bottom,rangeTop:range.getBoundingClientRect().top,valueTop:value.getBoundingClientRect().top}}));
      assert.ok(controlRows.length>0);
      const nav=page.locator('#pilotHome');
      assert.equal(await nav.innerText(),'Simulations');
      const target=new URL(await nav.getAttribute('href'));
      assert.equal(target.pathname,'/GRKit/');assert.equal(target.hash,'#catalogue');
      assert.ok(controlRows.every(r=>r.label>=r.row-1&&r.labelBottom<=r.rangeTop+1&&r.labelBottom<=r.valueTop+1&&r.range>=r.row*.4&&r.value<=r.row*.5),"large-text right dock labels occupy full line before controls");
    }
    assert.deepEqual(errors,[]);
    cases++;
    await context.close();
   }
  }finally{await browser.close()}
 }
}finally{await new Promise(r=>server.close(r))}
console.log("Native release browser checks passed:",cases);
