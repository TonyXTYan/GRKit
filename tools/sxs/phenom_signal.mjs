// The labs' merger signal as numbers, for compare_phenom.py: the very module that a visitor gets, labs/grkit.wasm (labs/tools/build_wasm.sh).
//     node tools/sxs/phenom_signal.mjs RATIO CHI1 CHI2 ROUNDS      gives the facts and rows of time, amplitude and phase as JSON
import * as gr from "../../labs/kit/gr.js";

await gr.load();
const [ratio, one, other, rounds] = process.argv.slice(2).map(Number);
const it = gr.merger({ ratio, chi: [one, other], rounds });
if (!it) throw new Error("outside of what the model is for");
const n = Math.round((it.end - it.start) / 0.25) + 1;
const { amp, psi } = gr.signal(it.start, it.end, n);
console.log(JSON.stringify({ mass: it.mass, chi: it.chi, start: it.start, end: it.end, amp: [...amp], psi: [...psi] }));
