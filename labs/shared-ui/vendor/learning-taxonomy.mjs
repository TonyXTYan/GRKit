// GRKit learning taxonomy: reviewed suggestions, not an official syllabus.
export const LEVELS=Object.freeze({intro:'Introduction / beginner',first:'First course',second:'Second course',advanced:'Advanced',unclassified:'Not classified'});
export const PURPOSES=Object.freeze({educational:'Educational',game:'Game',sandbox:'Sandbox',research:'Research',utility:'Utility',webxr:'WebXR',experimental:'Experimental physics'});
export const COURSES=Object.freeze({qm1:'QM1 (suggested)',qm2:'QM2 (suggested)',qft:'QFT (suggested)'});
export const AREAS=Object.freeze({"waves":"Waves","foundations":"Foundations","experimental-physics":"Experimental physics","qubits-and-information":"Qubits and information","cold-atoms":"Cold atoms","light-and-atoms":"Light and atoms","atoms":"Atoms","statistical-mechanics":"Statistical mechanics","lattices":"Lattices","fields-and-symmetry":"Fields and symmetry","methods":"Methods","time-and-clocks":"Time and clocks","length-and-simultaneity":"Length and simultaneity","speeds-and-collisions":"Speeds and collisions","what-one-sees":"What one sees","acceleration-and-rotation":"Acceleration and rotation","gravity":"Gravity","orbits-and-energy":"Orbits and energy","light":"Light","gravitational-waves":"Gravitational waves","magnetic-resonance":"Magnetic resonance","wave-optics":"Wave optics","nonlinear-optics":"Nonlinear optics","electromagnetic-waves":"Electromagnetic waves","gas-and-heat":"Gas and heat","cycles-and-engines":"Cycles and engines","quantum-statistics":"Quantum statistics"});
const records=Object.freeze({
  "GRKit/orbits": {
    "level": "first",
    "areas": [
      "orbits-and-energy"
    ],
    "purpose": [
      "educational"
    ],
    "courses": []
  },
  "GRKit/generator": {
    "level": "second",
    "areas": [
      "orbits-and-energy"
    ],
    "purpose": [
      "game",
      "educational"
    ],
    "courses": []
  },
  "GRKit/lens": {
    "level": "first",
    "areas": [
      "light"
    ],
    "purpose": [
      "educational"
    ],
    "courses": []
  },
  "GRKit/trip": {
    "level": "advanced",
    "areas": [
      "light"
    ],
    "purpose": [
      "educational"
    ],
    "courses": []
  },
  "GRKit/merger": {
    "level": "advanced",
    "areas": [
      "gravitational-waves"
    ],
    "purpose": [
      "educational"
    ],
    "courses": []
  },
  "GRKit/message": {
    "level": "second",
    "areas": [
      "gravitational-waves"
    ],
    "purpose": [
      "educational",
      "sandbox"
    ],
    "courses": []
  }
});

// Stable source keys for both the root index and native kit adapters.
export const taxonomyFor=item=>records[typeof item==='string'?item:item.key||item.kit+'/'+item.name]||{level:'unclassified',areas:[],purpose:[],courses:[]};
export const levelOrder=Object.keys(LEVELS);
export const learningRank=item=>Math.max(0,levelOrder.indexOf(taxonomyFor(item).level));
export const compareLearning=(a,b)=>learningRank(a)-learningRank(b);
const FACETS=[{key:'purpose',title:'Purpose',labels:PURPOSES},{key:'area',title:'Physics areas',labels:AREAS},{key:'level',title:'Learning level',labels:LEVELS},{key:'course',title:'Course affinities (suggested)',labels:COURSES}];
const valuesFor=(meta,key)=>key==='level'?[meta.level]:key==='area'?meta.areas:key==='course'?meta.courses:meta.purpose;
const keys=FACETS.flatMap(f=>Object.keys(f.labels).map(v=>f.key+':'+v));
const aliases={...Object.fromEntries(keys.map(k=>[k.split(':')[1],k])),course_QM1:'course:qm1',course_QM2:'course:qm2',course_QFT:'course:qft'};
export function parseFilters(value){
 const list=Array.isArray(value)?value:String(value||'').split(',');
 const out=new Set();
 for(const x of list){const s=String(x).trim(); const k=keys.includes(s)?s:aliases[s];if(keys.includes(k))out.add(k)}
 return keys.filter(k=>out.has(k));
}
export function matchTaxonomy(item,filters){
 const selected=parseFilters(filters),meta=taxonomyFor(item);
 return FACETS.every(f=>{const picks=selected.filter(s=>s.startsWith(f.key+':')).map(s=>s.slice(f.key.length+1));return !picks.length||picks.some(p=>valuesFor(meta,f.key).includes(p));});
}
export function taxonomyText(item){
 const m=taxonomyFor(item);
 return [LEVELS[m.level],...m.purpose.map(v=>PURPOSES[v]),...m.areas.map(v=>AREAS[v]),...m.courses.map(v=>COURSES[v])].filter(Boolean).join(' · ');
}
export function taxonomySearch(item){return taxonomyText(item);}
export function taxonomyLabels(item){return taxonomyFor(item);}
export function installTaxonomyFilters(before,onChange){
 const owner=before.parentNode;
 const wrapper=document.createElement('fieldset');wrapper.className='learning-filters';
 const legend=document.createElement('legend');legend.textContent='Lab tags';wrapper.append(legend);
 const hint=document.createElement('p');hint.className='learning-hint';hint.textContent='Choose any tags in a group; combine groups to narrow results.';wrapper.append(hint);
 const views=new Map();
 for(const f of FACETS){
  const details=document.createElement('details');details.className='learning-facet';
  const summary=document.createElement('summary');summary.textContent=f.title;details.append(summary);
  const box=document.createElement('div');box.className='learning-choices';details.append(box);
  if(f.key==='course'){const note=document.createElement('small');note.className='learning-hint';note.textContent='Suggested study tracks, not official syllabus assignments.';details.append(note);}
  wrapper.append(details);views.set(f.key,{details,summary,box,signature:''});
 }
 owner.insertBefore(wrapper,before);
 if(!document.querySelector('link[data-learning-taxonomy]')){
  const style=document.createElement('link');style.rel='stylesheet';style.href=new URL('./learning-taxonomy.css',import.meta.url);style.dataset.learningTaxonomy='true';document.head.append(style);
 }
 let selected=[];
 function sync(items,filters){
  selected=parseFilters(filters);
  for(const f of FACETS){
   const v=views.get(f.key),available=new Set(items.flatMap(i=>valuesFor(taxonomyFor(i),f.key)));
   // A selected value remains visible even when changing kit/subject scopes.
   const options=Object.entries(f.labels).filter(([k])=>available.has(k)||selected.includes(f.key+':'+k));
   v.details.hidden=!options.length;
   const signature=options.map(([k])=>k).join('|');
   if(signature!==v.signature){
    v.signature=signature;v.box.replaceChildren(...options.map(([key,label])=>{
     const l=document.createElement('label'),i=document.createElement('input');i.type='checkbox';i.value=f.key+':'+key;
     i.onchange=()=>{const next=new Set(selected);i.checked?next.add(i.value):next.delete(i.value);selected=parseFilters([...next]);onChange(selected);};
     l.append(i,' '+label);return l;
    }));
   }
   for(const input of v.box.querySelectorAll('input'))input.checked=selected.includes(input.value);
   const count=selected.filter(x=>x.startsWith(f.key+':')).length;v.summary.textContent=f.title+(count?' ('+count+')':'');
  }
 }
 return {sync};
}
