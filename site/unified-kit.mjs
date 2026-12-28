/* Single-page navigation: old #library, #backends and film anchors still
   select their real sections. Hidden film details open on direct deep links. */
const films=document.querySelector('#library-films');
const aliases={backends:'capabilities'};
let loaded=false;
function loadMerger(){
 if(loaded||!films?.open)return;
 loaded=true;
 import('./unified-merger.js').catch(()=>{loaded=false});
}
function revealHash(){
 const value=location.hash.slice(1);
 if(!value)return;
 let id;
 try{id=decodeURIComponent(value)}catch{return;}
 id=aliases[id]||id;
 const target=document.getElementById(id);
 if(!target)return;
 if(films?.contains(target)){
  films.open=true;loadMerger();
  requestAnimationFrame(()=>target.scrollIntoView({block:'start'}));
 }
 else if(aliases[value])requestAnimationFrame(()=>target.scrollIntoView({block:'start'}));
}
films?.addEventListener('toggle',()=>{
 if(films.open)loadMerger();
 else for(const video of films.querySelectorAll('video'))video.pause();
});
addEventListener('hashchange',revealHash);
addEventListener('pageshow',revealHash);
revealHash();
