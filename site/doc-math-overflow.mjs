// Native MathML stays the canonical content. WebKit may ignore max-width or
// overflow on the MathML element itself; use an ordinary HTML scroller only
// where the expression exceeds its reading measure. Existing authored equation
// containers are reused, not nested. No source or formula data is rewritten.
let installed=false;
export function installDocMathOverflow(){
 if(installed)return;
 installed=true;
 const start=()=>{
  const math=[...document.querySelectorAll('main math,article math')];
  if(!math.length){document.documentElement.dataset.docMathOverflowReady='true';return;}
  const css=document.createElement('style');
  css.textContent=`
 :is(main,article) .doc-math-inline-scroll{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}
 :is(main,article) .doc-math-block-scroll{display:block;max-width:100%;overflow-x:auto}
 :is(main,article) :is(.doc-math-inline-scroll,.doc-math-block-scroll)>math{max-width:none;overflow:visible}
 :is(main,article) .doc-math-block-scroll>math{min-width:max-content}
 :is(main,article) :is(.math-tail,.maths,.equation,.doc-math-inline-scroll,.doc-math-block-scroll,math):focus-visible{outline-offset:-2px}
 @media print{
  :is(main,article) :is(.math-tail,.maths,.equation,.doc-math-inline-scroll,.doc-math-block-scroll,math){max-width:none;overflow:visible}
  :is(main,article) .doc-math-inline-scroll{display:inline}
 }`;
  document.head.append(css);
  const managedTab=new WeakSet(),managedDesc=new WeakSet(),handlers=new WeakSet();
  let frame=0,active=new Set();
  const clear=e=>{
   if(managedTab.has(e)){e.removeAttribute('tabindex');managedTab.delete(e)}
   if(managedDesc.has(e)){e.removeAttribute('aria-description');managedDesc.delete(e)}
  };
  function keyboard(e){
   if(handlers.has(e))return;
   handlers.add(e);
   e.addEventListener('keydown',event=>{
    if(event.target!==e||e.scrollWidth<=e.clientWidth+1||event.altKey||event.ctrlKey||event.metaKey||event.shiftKey)return;
    const dir=event.key==='ArrowRight'?1:event.key==='ArrowLeft'?-1:0;
    if(dir){event.preventDefault();e.scrollLeft+=40*dir;}
   });
  }
  function sync(){
   frame=0;
   const next=new Set();
   for(const e of math){
    // Native .maths, .equation and punctuation tails already use HTML scroll.
    let scroll=e.closest('.math-tail,.maths,.equation,.doc-math-inline-scroll,.doc-math-block-scroll');
    if(!scroll){
     const p=e.closest('p');
     if(p&&['auto','scroll'].includes(getComputedStyle(p).overflowX))scroll=p;
    }
    if(!scroll){
     const measure=e.closest('p,li,dd,dt,td,th,figcaption,h1,h2,h3,h4')??e.closest('main,article');
     if(measure?.clientWidth>0&&e.getBoundingClientRect().width>measure.clientWidth+1){
      const block=e.getAttribute('display')==='block'||getComputedStyle(e).display.startsWith('block');
      scroll=document.createElement('span');scroll.className=block?'doc-math-block-scroll':'doc-math-inline-scroll';
      const focused=document.activeElement===e;
      clear(e);e.before(scroll);scroll.append(e);
      if(focused){scroll.setAttribute('tabindex','0');managedTab.add(scroll);scroll.focus({preventScroll:true})}
     }else scroll=e;
    }
    next.add(scroll);
   }
   for(const e of active)if(!next.has(e))clear(e);
   for(const e of next){
    keyboard(e);
    const wide=e.clientWidth>0&&e.scrollWidth>e.clientWidth+1;
    if(wide&&!e.hasAttribute('tabindex')){e.setAttribute('tabindex','0');managedTab.add(e)}
    if(wide&&!e.hasAttribute('aria-description')){e.setAttribute('aria-description','Scroll horizontally for the full equation.');managedDesc.add(e)}
    if(!wide)clear(e);
   }
   active=next;
  }
  const schedule=()=>{if(!frame)frame=requestAnimationFrame(sync)};
  if(typeof ResizeObserver==='function'){
   const observer=new ResizeObserver(schedule);
   for(const e of document.querySelectorAll('main,article'))observer.observe(e);
  }
  new MutationObserver(schedule).observe(document.documentElement,{attributes:true,attributeFilter:['data-layout','data-font-size']});
  addEventListener('resize',schedule);addEventListener('pageshow',schedule);
  document.addEventListener('physics-doc-reading-change',schedule);
  document.addEventListener('physics-kit-reading-change',schedule);
  // Perform an immediate first pass rather than leaving an oversized formula
  // on screen until the next RAF. Mark readiness after the actual fonts settle.
  sync();
  const fontReady=()=>{if(frame)cancelAnimationFrame(frame);sync();document.documentElement.dataset.docMathOverflowReady='true'};
  if(document.fonts?.ready)document.fonts.ready.then(fontReady);
  else fontReady();
  document.fonts?.addEventListener?.('loadingdone',schedule);
 };
 if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',start,{once:true});
 else start();
}
