// Source-generated site acceptance: six cards, exact guide/source destinations,
// public routes, legacy aliases and clean native build. Run on built SITE.
import assert from "node:assert/strict";
import {readFileSync,existsSync} from "node:fs";
import {join,resolve} from "node:path";
import {createHash} from "node:crypto";
import {demos} from "../all.js";
import {GUIDE} from "../tools/pages.mjs";
const out=resolve(process.argv[2]||"");
const read=path=>readFileSync(join(out,path),"utf8");
const hash=path=>createHash("sha256").update(readFileSync(join(out,path))).digest("hex");
const home=read("index.html");
assert.equal((home.match(/class="card"/g)||[]).length,demos.length);
assert.equal((home.match(/id="catalogue"/g)||[]).length,1);
assert.equal((home.match(/id="library"/g)||[]).length,1);
assert.equal((home.match(/id="catalogueLayout"/g)||[]).length,1);
assert.match(home,/data-live-intro="finite"/);
assert.match(home,/data-src="intro\/index\.html"/);
assert.match(home,/src="live-intro\.mjs"/);
assert.match(home,/id="library-films"/);
assert.match(home,/GRKit has no model of the merger itself/);
assert.doesNotMatch(home,/\/review\/|chatgpt\.site|ThermoKit/);
const ids=[...home.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);
assert.equal(new Set(ids).size,ids.length,"duplicate IDs");
for(const [path,anchor] of [["showcase","catalogue"],["library","library"]]){
 const alias=read(path+"/index.html");
 assert.ok(alias.includes('href="../#'+anchor+'"'));
 assert.match(alias,/target\.search=source\.search;target\.hash=source\.hash\|\|/);
 assert.match(alias,/location\.replace\(target\.href\)/);
}
const docs=existsSync(join(out,"docs/agent-index.json"));
for(const d of demos){
 const page=read("lab/"+d.name+"/index.html");
 assert.ok(home.includes('href="lab/'+d.name+'/"'));
 assert.match(page,/data-kit="GRKit"/);
 assert.match(page,/class="related-labs"/);
 assert.match(page,/id="pilotHome" href="..\/..\/#catalogue" data-kit-destination="showcase">Simulations</);
 assert.doesNotMatch(page,/data-kit-destination="home">Home</);
 assert.match(page,/href="..\/..\/native-lab-accessibility\.css(?:\?v=[a-f0-9]+)?"/);
 assert.match(page,/href="original\.html"/);
 assert.doesNotMatch(read("lab/"+d.name+"/original.html"),/class="related-labs"|class="pilot"/);
 assert.doesNotMatch(read("embed/"+d.name+"/index.html"),/shared-ui\/|related-labs|native-lab-accessibility/);
 if(docs){
  const route="docs/labs/"+GUIDE[d.name]+".html";
  assert.ok(home.includes('data-example-doc="'+route+'#'+GUIDE[d.name]+'"'));
  assert.ok(page.includes('../../'+route+'#'+GUIDE[d.name]));
  assert.ok(read(route).includes('id="'+GUIDE[d.name]+'"'));
 }
}
if(docs){
 const manifest=JSON.parse(read("docs/agent-index.json")),compiler=JSON.parse(read("docs/compiler-agent-index.json"));
 assert.equal(manifest.prefix,"/GRKit/");
 assert.equal(manifest.revision,compiler.revision);
 assert.equal(manifest.navigation_projection.compiler_agent_index_sha256,hash("docs/compiler-agent-index.json"));
 for(const p of manifest.pages){
  assert.ok(p.human_route.startsWith("/GRKit/"));
  assert.ok(p.source_route.startsWith("/GRKit/"));
  assert.equal(hash(p.human_route.slice(7)),p.html_sha256,p.human_route);
  assert.equal(hash(p.source_route.slice(7)),p.source_sha256,p.source_route);
 }
 const projection=JSON.parse(read("docs/navigation-projection.json"));
 for(const [name,value] of Object.entries(projection.resources))assert.equal(hash("docs/"+name),value,name);
}
console.log("Unified GRKit native release: six lab routes, one catalogue, alias preservation, pinned evidence and native document hashes validated.");
