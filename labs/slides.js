// The entry of grkit-labs.js, which tools/slides.mjs makes: every lab, and what it takes to show one, as window.GRKitLabs, and on a TeXCast deck each registered as a component.

import { component, register } from "./texcast.js";

export { demos, find } from "./all.js";
export { mount } from "./kit/mount.js";
export { still } from "./kit/still.js";
export { component, register };
globalThis.performance ??= { now: () => 0 }; // where TeXCast draws for a PDF there is no clock, and nothing to hurry for
if (typeof globalThis.TeXCast?.component === "function") register();
