// Writes the pages of the labs, one for each and one more for a frame elsewhere, and puts their cards on the front page. After tools/pages.mjs of
// QMKit, whose layout this is. labs/tools/build_site.sh calls it once the scripts are in place.
//     node labs/tools/pages.mjs OUT      OUT/index.html is there already, with the mark <!-- labs -->, and so are the scripts in OUT/lab/

import { createHash } from "node:crypto";
import { cpSync, existsSync, mkdirSync, readFileSync, readdirSync, writeFileSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { demos } from "../all.js";
import { registry, validateRegistry } from "../shared-ui/registry.mjs";
validateRegistry(demos);
import { DEFAULT } from "../kit/style.js";
import { still } from "../kit/still.js";
import { ahead } from "./ahead.mjs";
import { fresh } from "./fresh.mjs";
import { asked, button, dressed, fonts, sheet } from "./look.mjs";

const labs = fileURLToPath(new URL("..", import.meta.url));
const site = join(labs,"../site");
const DOCS = "https://github.com/TonyXTYan/GRKit/blob/claude/dev/docs/labs.md";
/** The part of docs/labs.md about each lab: its heading as GitHub makes an address of it. tests/pages.test.mjs checks that it is there. */
export const GUIDE = { orbits: "black-hole-orbits", lens: "a-black-hole-lens", trip: "a-warp-trip", merger: "two-black-holes-merge", message: "draw-a-gravitational-wave", generator: "black-hole-energy-generator" };

const safe = (text) => String(text).replace(/[&<>"]/g, (c) => `&#${c.charCodeAt(0)};`);
/** What a page says if its lab does not come or does not start, hidden until then: main.js shows it, and so does `FAILED`, because main.js itself may be
 *  what is missing. */
const failed = (title) => `<p class="use failed" role="alert" hidden>${safe(title)} did not load. Reload the page to try again. It needs WebAssembly, which every browser since 2017 has.</p>`;
const FAILED = `onerror="document.querySelector('.failed').hidden = false"`;

const head = ({ title, description, style, more = "" }) => `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${safe(title)}</title>
<meta name="description" content="${safe(description)}">
${more}
<link rel="stylesheet" href="${style}">
</head>
`;
const pilot = demo => Object.hasOwn(registry,demo.name);
const metadata=demo=>{const r=registry[demo.name];return `data-rendering-roles="${safe(JSON.stringify(r.rendering))}" data-solver-keys="${safe(JSON.stringify(r.solver))}" data-settings-note="${safe(r.settingsNote??"")}"`};
// Source-only shared presentation modules have their own immutable directory.
// Native freshness keeps the underlying runtime and worker in the same build.
const vendor=join(labs,"shared-ui/vendor");
const evidence=JSON.parse(readFileSync(join(labs,"shared-ui/catalogue-evidence.json"),"utf8"));
const related=JSON.parse(readFileSync(join(labs,"shared-ui/related-labs.json"),"utf8"));
const guideLink=(name,sharedDocs,prefix="")=>sharedDocs?prefix+"docs/labs/"+GUIDE[name]+".html#"+GUIDE[name]:DOCS+"#"+GUIDE[name];
const relatedNav=name=>'<nav class="related-labs" aria-label="Related labs"><h2>Related labs</h2><ul>'+related[name].map(item=>'<li><a href="'+safe(item.url)+'" data-kit-destination="lab"><span>'+safe(item.name)+'</span><span class="related-kit">'+safe(item.kit)+'</span></a></li>').join("")+'</ul></nav>';

const sharedHash=createHash("sha256");
for (const file of readdirSync(vendor,{recursive:true,withFileTypes:true}).filter(f=>f.isFile()).map(f=>join(f.parentPath,f.name)).sort()) sharedHash.update(file.slice(vendor.length)).update("\0").update(readFileSync(file));
const sharedAt="shared-ui/"+sharedHash.digest("hex").slice(0,12);
const sharedCSS = ["themes.css","density.css","typography.css","site-nav.css"].map(file=>`<link rel="stylesheet" href="../${sharedAt}/${file}">`).join("\n");
// Prepaint uses the same allowed preferences as the shared adapter instead of
// the old two-state button's independent storage event.
const sharedDressed = `<meta name="theme-color" content="#000000"><script>{
 const q=new URLSearchParams(location.search),r=document.documentElement;
 let k="native",t="system";try{k=localStorage.getItem("physics-ui-layout")||k;t=localStorage.getItem("physics-ui-theme")||t}catch{}
 const requested=q.get("layout");if(["native","plain","workbench","editorial","blueprint"].includes(requested))k=requested;
 if(["system","light","dark","contrast"].includes(q.get("theme")))t=q.get("theme");
 if(k==="editorial")t="light";if(k==="blueprint")t="dark";
 r.dataset.layout=k==="plain"?"plain":"workbench";r.dataset.theme=t==="system"?(matchMedia("(prefers-color-scheme: dark)").matches?"dark":"light"):t==="light"?"light":"dark";
 r.dataset.contrast=String(t==="contrast");r.dataset.previewFont="default";
}</script>`;
const sharedHeader = (demo,sharedDocs) => `<header class="head"><div class="preview-debug-bar" aria-label="Debug controls" hidden></div><div class="lab-toolbar"><nav class="pilot-nav kit-site-nav" aria-label="Lab navigation"><a href="../../" class="kit-nav-name" data-kit-destination="home">GRKit</a><a id="pilotHome" href="../../#catalogue" data-kit-destination="showcase">Simulations</a><a href="${sharedDocs?"../../docs/":DOCS}" data-kit-destination="docs">Documentation</a><a href="https://github.com/TonyXTYan/GRKit">GitHub</a><label>Lab <select id="pilotLab" aria-label="Lab">${demos.map(d=>`<option value="${d.name}"${d===demo?' selected':''}>${safe(d.tab??d.title)}</option>`).join("")}</select></label></nav></div></header>
<div class="pilot-intro"><h1>${safe(demo.title)}</h1><p class="lead">${safe(demo.line)}</p><div class="figure-toolbar"><p class="figure-legend"><strong>Reading the figure:</strong> ${safe(registry[demo.name].legend)}</p><div class="lab-actions"><details class="pilot-options lab-view-options"><summary>View</summary><div class="lab-view-panel">
<fieldset id="pilotLayout"><legend>Theme</legend><div class="lab-view-choices"><label><input type="radio" name="pilotLayout" value="workbench"> Modern</label><label><input type="radio" name="pilotLayout" value="plain"> Academic</label></div></fieldset>
<fieldset id="pilotTheme"><legend>Appearance</legend><div class="lab-view-choices"><label><input type="radio" name="pilotTheme" value="system"> System</label><label><input type="radio" name="pilotTheme" value="light"> Light</label><label><input type="radio" name="pilotTheme" value="dark"> Dark</label><label><input type="radio" name="pilotTheme" value="contrast"> High contrast</label></div></fieldset>
<button id="closeLabView" type="button">Done</button></div></details></div></div></div>`;
export const page = (demo, { original = false, sharedDocs = false } = {}) => {
const guide = sharedDocs ? "../../docs/labs.html" : DOCS;
const shared = !original && pilot(demo);
return `${head({ title: `${demo.title} · GRKit labs`, description: demo.line, style: "../style.css", more: `${shared?sharedDressed:dressed}\n${shared?"":fonts()}${original?'\n<meta name="robots" content="noindex">':""}` }).replace("</head>",shared?sharedCSS+'\n<link rel="stylesheet" href="../../related-labs.css">\n<link rel="stylesheet" href="../../native-lab-accessibility.css">\n</head>':"</head>")}<body data-demo="${demo.name}"${shared?' class="pilot" data-kit-page="lab" data-kit="GRKit" data-native-version="__NATIVE_VERSION__" ' + metadata(demo):""}>

<a class="skip" href="#demo">Skip to the lab</a>
${shared?sharedHeader(demo,sharedDocs):`<div class="head">
<nav class="tabs" aria-label="Labs">
<a class="all" href="../../showcase/">GRKit labs</a>
${demos.map((d) => `<a href="../${d.name}/"${d === demo ? ' aria-current="page"' : ""}>${safe(d.tab ?? d.title)}</a>`).join("\n")}
</nav>
${button}
</div>`}

<main id="demo" tabindex="-1">
${shared?'<p class="pilot-loading" role="status">Loading the simulator…</p>':""}<section class="demo"></section>
${failed(demo.title)}
<p class="use">How it works, and what it was checked against, in the documentation: <a data-kit-destination="docs" href="${shared?guideLink(demo.name,sharedDocs,"../../"):guide+"#"+GUIDE[demo.name]}">${safe(demo.title)}</a><br>
<a data-kit-destination="docs" href="${guide}#in-your-own-page">Put this lab in your own page</a>${shared?' · <a href="original.html" data-kit-destination="lab">Original layout</a>':""}</p>
<section class="notes">
<h2>What is computed, and what is drawn</h2>
<div class="columns">
${demo.notes.map(([title, text]) => `<div><h3>${safe(title)}</h3><p>${safe(text)}</p></div>`).join("\n")}
</div>
</section>
${shared?relatedNav(demo.name):""}
</main>
<noscript><p class="top">${safe(demo.title)}: ${safe(demo.line)} It is worked out in your browser, so it needs JavaScript.</p></noscript>

<script type="module" src="${shared?"../"+sharedAt+"/pilot.mjs":"../main.js"}" ${FAILED}></script>
${shared?`<script type="module" src="../${sharedAt}/site-nav.mjs"></script>`:""}
</body>
</html>
`;
};
/** A lab by itself, for a frame on another page: docs/labs.md. It asks nothing of any other site, and search engines pass over it. */
export const embed = (demo) => `${head({ title: `${demo.title} · GRKit`, description: demo.line, style: "../../lab/style.css", more: `<meta name="robots" content="noindex">\n${asked}` })}<body class="embed" data-demo="${demo.name}">
${failed(demo.title)}
<main></main>
<footer><a href="../../lab/${demo.name}/" target="_blank" rel="noopener">${safe(demo.title)}, in GRKit</a></footer>
<noscript><p>${safe(demo.title)}: ${safe(demo.line)} It is worked out in your browser, so it needs JavaScript.</p></noscript>
<script type="module" src="../../lab/embed.js" ${FAILED}></script>
</body>
</html>
`;

/** Existing native thumbnails, with a still fallback for builds without recordings. */
const previewPicture=(out,d,prefix="")=>{
  const at=`media/labs/${d.name}`;
  const recorded=["webp","mp4"].every(end=>existsSync(join(out,`${at}.${end}`)));
  return recorded
    ? `<img src="${prefix}${at}.webp" width="1024" height="640" alt="" loading="lazy" decoding="async"><video src="${prefix}${at}.mp4" width="1024" height="640" muted loop playsinline preload="none" tabindex="-1" aria-hidden="true"></video>`
    : `<img src="${prefix}lab/${d.name}.svg" width="1024" height="640" alt="" loading="lazy" decoding="async">`;
};
const cards=(out,sharedDocs)=> {
  const names=new Set(demos.map(d=>d.name));
  if(Object.keys(evidence).length!==names.size||Object.keys(related).length!==names.size)throw new Error("Catalogue evidence coverage differs from native lab definitions");
  return '<ul class="labs">\n'+demos.map(d=>{
    const e=evidence[d.name];
    if(!e||!e.example||!e.source.startsWith("https://github.com/TonyXTYan/GRKit/blob/72eb4771d8b1689bc2a89bcca076a0595140350f/"))throw new Error("Missing pinned evidence: "+d.name);
    const guide=guideLink(d.name,sharedDocs);
    const attrs='data-example="'+safe(e.example)+'" data-example-language="'+safe(e.language)+'" data-example-source="'+safe(e.source)+'" data-example-doc="'+safe(guide)+'"';
    return '<li><a class="card" data-kit-destination="lab" href="lab/'+d.name+'/" '+attrs+'><span class="picture">'+previewPicture(out,d)+'</span><b>'+safe(d.title)+'</b><span>'+safe(d.line)+'</span><span class="pilot-tag">Shared lab</span></a><div class="unified-code"><div class="unified-code-block"><pre><code class="language-rust">'+safe(e.example)+'</code></pre><div class="unified-code-links"><a href="'+safe(e.source)+'" target="_blank" rel="noopener" data-code-action="source" title="Source" aria-label="Source">Source</a><a href="'+safe(guide)+'" data-kit-destination="docs" data-code-action="evidence" title="Model and evidence" aria-label="Model and evidence">Model &amp; evidence</a></div></div></div></li>';
  }).join("\n")+'\n</ul>';
};

// Old routes are intentional aliases, with query/fragment preservation. The
// only accepted destination is the kit-relative parent; no redirect input.
export const aliasPage=anchor=>'<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GRKit</title><link rel="canonical" href="../#'+anchor+'"></head><body><p><a href="../#'+anchor+'">Open GRKit</a></p><script>{ const target=new URL("../",location.href),source=new URL(location.href);target.search=source.search;target.hash=source.hash||"#'+anchor+'";location.replace(target.href); }</script></body></html>';

// Keep original scientific copy in the library source. The generator simply
// relocates it into the single landing page and lazily activates its films.
function libraryBody() {
 const text=readFileSync(join(site,"library.html"),"utf8");
 const get=(start,end)=> {
  const a=text.indexOf(start),b=text.indexOf(end,a+start.length);
  if(a<0||b<0)throw new Error("Authored library section missing");
  return text.slice(a,b);
 };
 const reference=get('  <section class="home-reference"','  <h2 id="films">');
 const films=get('  <h2 id="films">','  <h2 id="capabilities">');
 const capabilities=get('  <h2 id="capabilities">','</main>');
 const jumps=get('<nav class="library-jumps"','  <section class="home-reference"');
 return (reference+'<span id="backends"></span>'+capabilities+'<details id="library-films" class="unified-library-films"><summary>Research films, models and comparisons</summary>'+jumps+films+'</details>').replaceAll('../media/','media/');
}

export function write(out, {sharedDocs=false} = {}) {
  const put = (file, text) => {
    mkdirSync(dirname(join(out, file)), { recursive: true });
    writeFileSync(join(out, file), text);
  };
  cpSync(vendor,join(out,"lab",sharedAt),{recursive:true});
  for(const file of ["front.css","previews.js","compact-home.css","reading.css","live-intro.css","live-intro.mjs","showcase-info.css","unified-kit.css","unified-kit.mjs","unified-merger.js","unified-home-actions.css","unified-footer.css","related-labs.css","native-lab-accessibility.css"])cpSync(join(site,file),join(out,file));
  mkdirSync(join(out,"intro"),{recursive:true});
  for(const file of ["apple.js","live.js","index.html"])cpSync(join(site,"intro",file),join(out,"intro",file));
  put("lab/style.css", `${sheet(join(labs, "style.css"))}\n${readFileSync(join(labs, "more.css"), "utf8")}`);
  // The module is not among the files that fresh() marks, so its own mark goes into the script that fetches it, before that is marked.
  const script = readFileSync(join(out, "lab/kit/gr.js"), "utf8");
  const mark = createHash("sha256").update(readFileSync(join(out, "lab/grkit.wasm"))).digest("hex").slice(0, 10);
  const marked = script.replace('const VERSION = "";', `const VERSION = "?v=${mark}";`);
  if (marked === script) throw new Error("kit/gr.js has no place for the module's mark");
  put("lab/kit/gr.js", marked);

  let front = readFileSync(join(out, "index.html"), "utf8");
  const decorateDocs=(html,prefix="")=>{
    const target=sharedDocs?prefix+"docs/":"https://github.com/TonyXTYan/GRKit/tree/claude/dev/docs";
    html=html.replace("<!-- shared docs -->",`<a href="${target}" data-kit-destination="docs">Documentation</a>`)
      .replace("<!-- shared docs footer -->",` <a href="${target}" data-kit-destination="docs">Documentation and evidence</a>`)
      .replace("<!-- evidence link -->",`<a href="${target}" data-kit-destination="docs">Read methods and evidence →</a>`);
    if(sharedDocs)for(const name of ["exotic-views","lensing-vs-patch"])html=html.replaceAll(`href="https://github.com/TonyXTYan/GRKit/blob/claude/dev/docs/${name}.md"`,`href="${prefix}docs/${name}.html" data-kit-destination="docs"`);
    return html;
  };
  front=decorateDocs(front);
  if (front.split("<!-- labs -->").length !== 2 || front.split("<!-- library -->").length!==2) throw new Error("the home page has no native content marker");
  for (const demo of demos) {
    const own = (at) => [`${demo.name}.js`].map((file) => at + file);
    put(`lab/${demo.name}/index.html`, ahead(page(demo, {sharedDocs}), join(out, "lab", demo.name), own("../")));
    if (pilot(demo)) put(`lab/${demo.name}/original.html`, ahead(page(demo, { original: true, sharedDocs }), join(out,"lab",demo.name), own("../")));
    put(`embed/${demo.name}/index.html`, ahead(embed(demo), join(out, "embed", demo.name), own("../../lab/")));
    if (!existsSync(join(out, `media/labs/${demo.name}.webp`))) {
      console.error(`${demo.name} has no moving thumbnail here, so the front page shows a still`);
      put(`lab/${demo.name}.svg`, still(demo, { theme: DEFAULT, width: 480, height: 300 }));
    }
  }
  const preferences=`<div class="shared-ui-choices"><label>Theme <select id="catalogueLayout"><option value="native">Modern</option><option value="plain">Academic</option></select></label><label>Appearance <select id="catalogueTheme"><option value="system">System</option><option value="light">Light</option><option value="dark">Dark</option><option value="contrast">High contrast</option></select></label></div>`;
  const style=sharedDressed.replace('?"plain":"workbench"','?"plain":"native"')+"\n"+["typography.css","catalogue.css","site-nav.css"].map(f=>'<link rel="stylesheet" href="lab/'+sharedAt+'/'+f+'">').join("\n");
  const scripts='<script type="module" src="lab/'+sharedAt+'/catalogue-v50.mjs"></script><script type="module" src="lab/'+sharedAt+'/site-nav.mjs"></script>';
  front=decorateDocs(front.replace("<!-- library -->",libraryBody())).replace("<!-- labs -->",preferences+cards(out,sharedDocs))
      .replace("<!-- shared styles -->",style).replace("<!-- shared scripts -->",scripts);
  put("index.html",front);
  put("showcase/index.html",aliasPage("catalogue"));
  put("library/index.html",aliasPage("library"));
  const nativeMark=fresh(join(out, "lab"), demos.map(({ name }) => join(out, "embed", name, "index.html")));
  for (const demo of demos.filter(pilot)) {
    const file=join(out,"lab",demo.name,"index.html");
    writeFileSync(file,readFileSync(file,"utf8").replace("__NATIVE_VERSION__",nativeMark));
  }
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  if (!process.argv[2]) throw new Error("usage: node labs/tools/pages.mjs OUT");
  write(process.argv[2], {sharedDocs:process.argv.includes("--shared-docs")});
}
