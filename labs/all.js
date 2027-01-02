// Every lab, in the order of the front page. A new one is a file of its own, called by its name, and a line in each list here; its page follows by itself.
// A page that shows one lab loads that one alone: open.js. This file is for the tools and the tests.

import orbits from "./orbits.js";
import lens from "./lens.js";
import trip from "./trip.js";
import merger from "./merger.js";
import gas from "./gas.js";
import clouds from "./clouds.js";
import message from "./message.js";
import generator from "./generator.js";
import { know } from "./kit/known.js";

export const demos = [orbits, lens, trip, merger, gas, clouds, message, generator];
demos.forEach(know);
export const find = (name) => demos.find((demo) => demo.name === name);
