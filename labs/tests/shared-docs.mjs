// Gate the opt-in assembled native site without starting a hosted workflow.
//     node labs/tests/shared-docs.mjs OUT
import assert from "node:assert/strict";
import {readFileSync, existsSync} from "node:fs";
import {join, resolve} from "node:path";
import {execFileSync} from "node:child_process";
import {GUIDE} from "../tools/pages.mjs";
const out=resolve(process.argv[2] ?? "");
const root=new URL("../..",import.meta.url);
const read=p=>readFileSync(join(out,p),"utf8");
const head=execFileSync("git",["-C",root.pathname,"rev-parse","HEAD"],{encoding:"utf8"}).trim();
const manifest=JSON.parse(read("docs/agent-index.json"));
assert.equal(manifest.revision,head);
assert.equal(manifest.preview_native_links,false);
assert.equal(manifest.prefix,"/GRKit/");
const provenance=JSON.parse(read("docs/compiler-provenance.json"));
assert.deepEqual(provenance,{schema_version:1,compiler_repository:"TonyXTYan/TonyXTYan.github.io",compiler_revision:"35975385c1c12a4c01c2fc4638b1da0c60c6327b",source_revision:head,kit:"GRKit"});
assert.match(read("index.html"),/href="docs\/"[^>]*>Documentation/);
assert.match(read("showcase/index.html"),/href="..\/#catalogue"/);
assert.match(read("docs/index.html"),/data-kit-destination="showcase" href="..\/#catalogue"/);
assert.match(read("library/index.html"),/href="..\/#library"/);
assert.match(read("index.html"),/href="docs\/exotic-views\.html" data-kit-destination="docs"/);
assert.match(read("index.html"),/href="docs\/lensing-vs-patch\.html" data-kit-destination="docs"/);
const guide=read("docs/labs.html");
for(const name of Object.keys(GUIDE))assert.ok(read("index.html").includes(`href="docs/labs/${GUIDE[name]}.html#${GUIDE[name]}" data-kit-destination="docs"`),name);
for(const [name,anchor] of Object.entries(GUIDE)){
 for(const a of [anchor,"in-your-own-page"]){
  assert.ok(guide.includes(`id="${a}"`),`compiled guide retains #${a}`);
  assert.ok(read(`lab/${name}/original.html`).includes(`../../docs/labs.html#${a}"`),name);
  assert.ok(read(`lab/${name}/index.html`).includes(a===anchor?`../../docs/labs/${a}.html#${a}"`:`../../docs/labs.html#${a}"`),name);
 }
 assert.ok(existsSync(join(out,`embed/${name}/index.html`)));
 assert.doesNotMatch(read(`embed/${name}/index.html`),/shared-ui\//);
}
console.log("Shared-docs site: all six lab and original-guide links, aliases, provenance, front links and embed routes validated.");
