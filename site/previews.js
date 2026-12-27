// A lab's thumbnail is fetched and plays only while it is on screen, over a still that stays where a browser will not play it. Someone who
// asked their system for less motion gets the stills. The button is for everyone else, or to change that.
{
  const button = document.querySelector("#labs .motion");
  const videos = document.querySelectorAll(".labs video,.paired-grid video");
  const seen = new Set();
  let moving = document.documentElement.dataset.catalogueMotion !== undefined ? document.documentElement.dataset.catalogueMotion === "true" : !matchMedia("(prefers-reduced-motion: reduce)").matches;
  const follow = (video) => {
    if (moving && seen.has(video) && !document.hidden) video.play().catch(() => {});
    else video.pause();
  };
  const show = () => { button.textContent = moving ? "Pause the pictures" : "Play the pictures"; };
  document.addEventListener("visibilitychange", () => videos.forEach(follow));
  const watch = new IntersectionObserver((entries) => {
    for (const { target, isIntersecting } of entries) {
      seen[isIntersecting ? "add" : "delete"](target);
      follow(target);
    }
  }, { rootMargin: "80px" });
  for (const video of videos) {
    video.addEventListener("playing", () => video.classList.add("on"), { once: true });
    watch.observe(video);
  }
  function setMotion(value){moving=Boolean(value);videos.forEach(follow);show()}
  button.addEventListener("click",()=>setMotion(!moving));
  addEventListener("physics-catalogue-motion",e=>{if(e.detail!==moving)setMotion(e.detail)});
  show();
  button.hidden = !videos.length;
}
