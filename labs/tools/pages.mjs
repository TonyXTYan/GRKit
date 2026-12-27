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
const sharedHeader = (demo,sharedDocs) => `<header class="head"><div class="preview-debug-bar" aria-label="Debug controls" hidden></div><div class="lab-toolbar"><nav class="pilot-nav kit-site-nav" aria-label="Lab navigation"><a href="../../" class="kit-nav-name" data-kit-destination="home">GRKit</a><a href="../../" data-kit-destination="home">Home</a><a id="pilotHome" href="../../showcase/#catalogue" data-kit-destination="showcase">Showcase</a><a href="${sharedDocs?"../../docs/":DOCS}" data-kit-destination="docs">Documentation</a><a href="https://github.com/TonyXTYan/GRKit">GitHub</a><label>Lab <select id="pilotLab" aria-label="Lab">${demos.map(d=>`<option value="${d.name}"${d===demo?' selected':''}>${safe(d.tab??d.title)}</option>`).join("")}</select></label></nav></div></header>
<div class="pilot-intro"><h1>${safe(demo.title)}</h1><p class="lead">${safe(demo.line)}</p><div class="figure-toolbar"><p class="figure-legend"><strong>Reading the figure:</strong> ${safe(registry[demo.name].legend)}</p><div class="lab-actions"><details class="pilot-options lab-view-options"><summary>View</summary><div class="lab-view-panel">
<fieldset id="pilotLayout"><legend>Theme</legend><div class="lab-view-choices"><label><input type="radio" name="pilotLayout" value="workbench"> Modern</label><label><input type="radio" name="pilotLayout" value="plain"> Academic</label></div></fieldset>
<fieldset id="pilotTheme"><legend>Appearance</legend><div class="lab-view-choices"><label><input type="radio" name="pilotTheme" value="system"> System</label><label><input type="radio" name="pilotTheme" value="light"> Light</label><label><input type="radio" name="pilotTheme" value="dark"> Dark</label><label><input type="radio" name="pilotTheme" value="contrast"> High contrast</label></div></fieldset>
<button id="closeLabView" type="button">Done</button></div></details></div></div></div>`;
export const page = (demo, { original = false, sharedDocs = false } = {}) => {
const guide = sharedDocs ? "../../docs/labs.html" : DOCS;
const shared = !original && pilot(demo);
return `${head({ title: `${demo.title} · GRKit labs`, description: demo.line, style: "../style.css", more: `${shared?sharedDressed:dressed}\n${shared?"":fonts()}${original?'\n<meta name="robots" content="noindex">':""}` }).replace("</head>",shared?sharedCSS+"\n</head>":"</head>")}<body data-demo="${demo.name}"${shared?' class="pilot" data-kit-page="lab" data-kit="GRKit" data-native-version="__NATIVE_VERSION__" ' + metadata(demo):""}>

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
<p class="use">How it works, and what it was checked against, in the documentation: <a data-kit-destination="docs" href="${guide}#${GUIDE[demo.name]}">${safe(demo.title)}</a><br>
<a data-kit-destination="docs" href="${guide}#in-your-own-page">Put this lab in your own page</a>${shared?' · <a href="original.html" data-kit-destination="lab">Original layout</a>':""}</p>
<section class="notes">
<h2>What is computed, and what is drawn</h2>
<div class="columns">
${demo.notes.map(([title, text]) => `<div><h3>${safe(title)}</h3><p>${safe(text)}</p></div>`).join("\n")}
</div>
</section>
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
const cards=(out,list=demos,prefix="")=>{
  const card=d=>`<li><a class="card" data-kit-destination="lab" href="${prefix}lab/${d.name}/"><span class="picture">${previewPicture(out,d,prefix)}</span><b>${safe(d.title)}</b><span>${safe(d.line)}</span></a></li>`;
  return `<ul class="labs">\n${list.map(card).join("\n")}\n</ul>`;
};
/** A curated, source-backed description of the native scientific path behind
 * each featured lab. Scope is intentional: no general merger solution or
 * literal source mechanism is claimed. Sources pinned to the reviewed V45. */
const FEATURE_SOURCE="https://github.com/TonyXTYan/GRKit/blob/c2b424b3469214c58aa4344c8bd9e4d1e73629db/crates/grkit-web/src/";
const FEATURED=Object.freeze([
  {name:"orbits",capability:"Follow Kerr geodesics with numerical integration, checked against elliptic closed-form orbit quantities.",file:"orbits.rs",link:"grkit-metric + prec · source"},
  {name:"lens",capability:"An exact Schwarzschild ray solver feeds a lookup table to render light bent around a non-spinning black hole.",file:"lens.rs",link:"grkit-schwarzschild · source"},
  {name:"merger",capability:"A model-based merger joins approximate inspiral, fitted waveform and Kerr remnant; compare against SXS data.",file:"merger.rs",link:"grkit-methods · source"},
  {name:"message",capability:"Draw a hypothetical source and compare its weak-wave detector recordings and direction estimates.",file:"waves.rs",link:"grkit-waves · source"},
]);
const featuredPairs=(out,sharedDocs)=>{
  const guide=sharedDocs?"docs/labs.html":"https://github.com/TonyXTYan/GRKit/blob/c2b424b3469214c58aa4344c8bd9e4d1e73629db/docs/labs.md";
  return `<ul class="paired-grid">\n${FEATURED.map(f=>{
    const d=demos.find(d=>d.name===f.name);
    if(!d)throw new Error("Featured lab not found: "+f.name);
    return `<li class="paired-item"><div class="pair-media"><span class="picture">${previewPicture(out,d)}</span></div><div class="pair-copy"><h3><a class="pair-lab-link" data-kit-destination="lab" href="lab/${d.name}/">${safe(d.title)}</a></h3><p>${safe(f.capability)}</p><div class="pair-links"><a href="${FEATURE_SOURCE}${f.file}">${safe(f.link)}</a><a href="${guide}#${GUIDE[d.name]}" data-kit-destination="docs">Model &amp; evidence</a></div></div></li>`;
  }).join("\n")}\n</ul>`;
};

export function write(out, {sharedDocs=false} = {}) {
  const put = (file, text) => {
    mkdirSync(dirname(join(out, file)), { recursive: true });
    writeFileSync(join(out, file), text);
  };
  cpSync(vendor,join(out,"lab",sharedAt),{recursive:true});
  for(const file of ["front.css","previews.js","compact-home.css","paired-home.css"])cpSync(join(site,file),join(out,file));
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
  if (front.split("<!-- featured labs -->").length !== 2) throw new Error("the home page has no featured-labs marker");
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
  const docsURL=prefix=>sharedDocs?prefix+"docs/":"https://github.com/TonyXTYan/GRKit/tree/claude/dev/docs";
  const homeView=`<details class="kit-view" data-kit-view><summary>View</summary><div class="kit-view-body">`+
    Object.entries({layout:[["native","Modern"],["plain","Academic"]],theme:[["system","System"],["light","Light"],["dark","Dark"],["contrast","High contrast"]],size:[["90","90%"],["100","100%"],["120","120%"],["140","140%"],["160","160%"]],motion:[["system","System"],["reduce","Reduce"],["full","Full"]]}).map(([key,choices])=>`<fieldset><legend>${{layout:"Theme",theme:"Appearance",size:"Text size",motion:"Motion"}[key]}</legend>${choices.map(([value,label])=>`<label><input type="radio" name="${key}" value="${value}"> ${label}</label>`).join("")}</fieldset>`).join("")+
    `<button data-kit-view-done type="button">Done</button></div></details>`;
  const nav=(prefix,current)=>`<header class="site-header"><a class="site-skip" href="#content">Skip to content</a><nav class="kit-site-nav" aria-label="Kit navigation"><a href="${prefix||"./"}" data-kit-destination="home" class="kit-nav-name">GRKit</a><a href="${prefix||"./"}" data-kit-destination="home"${current==="home"?' aria-current="page"':""}>Home</a><a href="${prefix}showcase/" data-kit-destination="showcase"${current==="showcase"?' aria-current="page"':""}>Showcase</a><a href="${docsURL(prefix)}" data-kit-destination="docs">Documentation</a><a href="https://github.com/TonyXTYan/GRKit">GitHub</a>${current!=="showcase"?homeView:""}</nav></header>`;
  const compileFront=(html,prefix,current)=>html.replace("<body>",`<body class="catalogue-page ${current}-page${current==="showcase"?"":current==="home"?" kit-home kit-home-v45 kit-home-v46":" kit-home"}" data-kit-page="${current}">`)
    .replace("<!-- site nav -->",()=>nav(prefix,current))
    .replace('<link rel="stylesheet" href="compact-home.css">',"")
    .replace('<link rel="stylesheet" href="paired-home.css">',"")
    .replace("</head>",()=>[sharedDressed.replace('?"plain":"workbench"','?"plain":"native"'),...["typography.css","catalogue.css","site-nav.css"].map(f=>`<link rel="stylesheet" href="${prefix}lab/${sharedAt}/${f}">`)].join("\n")+(current==="home"?'\n<link rel="stylesheet" href="compact-home.css">\n<link rel="stylesheet" href="paired-home.css">':"")+"\n</head>")
    .replace("</body>",`${current==="library"?"":`<script type="module" src="${prefix}lab/${sharedAt}/${current==="showcase"?"catalogue.mjs":"home.mjs"}"></script>\n`}<script type="module" src="${prefix}lab/${sharedAt}/site-nav.mjs"></script>\n</body>`);
  put("index.html",compileFront(front.replace("<!-- featured labs -->",()=>featuredPairs(out,sharedDocs)),"","home"));
  const library=decorateDocs(readFileSync(join(site,"library.html"),"utf8"),"../");
  put("library/index.html",compileFront(library,"../","library"));
  const showcase=readFileSync(join(site,"showcase.html"),"utf8");
  put("showcase/index.html",compileFront(showcase.replace("<!-- labs -->",()=>preferences+cards(out,demos,"../")).replace("<!-- showcase docs -->",`<a href="${docsURL("../")}" data-kit-destination="docs">Documentation</a>`),"../","showcase"));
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
