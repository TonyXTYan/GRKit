// Home is curated, not the full catalogue. Old home catalogue links retain
// their original query and recognised fragment, including same-page hash edits.
function legacyCatalogue(){
 const aliases={backends:'capabilities',library:'reference-title'};
 const target=aliases[location.hash.slice(1)]||location.hash.slice(1);
 const moved=['reference-title','films','flyby','flyby-description','flyby-title','merger','merger-chart','merger-clock','merger-tag','merger-title','merger-video','exotic','trip','trip-title','trip-what','disc','comparisons','capabilities'];
 if(moved.includes(target)){const next=new URL('library/',location.href);next.search=location.search;next.hash=target;location.replace(next);return}
 const q=new URLSearchParams(location.search),browse=['q','topic','saved','descriptions','sort','group','view','density'];
 if(['#catalogue','#labs'].includes(location.hash)||(!location.hash&&(browse.some(key=>q.has(key))||['0','1'].includes(q.get('motion'))))){
  const next=new URL('showcase/',location.href);next.search=location.search;if(['system','reduce','full'].includes(q.get('motion'))){next.searchParams.set('readingMotion',q.get('motion'));next.searchParams.delete('motion')}next.hash=location.hash||'#catalogue';location.replace(next);
 }
}
legacyCatalogue();
addEventListener('hashchange',legacyCatalogue);
let priorMotion;
document.addEventListener('physics-kit-reading-change',e=>{
 if(priorMotion===e.detail.resolvedMotion)return;priorMotion=e.detail.resolvedMotion;
 const moving=e.detail.resolvedMotion!=='reduce';
 document.documentElement.dataset.catalogueMotion=String(moving);
 dispatchEvent(new CustomEvent('physics-catalogue-motion',{detail:moving}));
});
