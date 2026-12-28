// This is the kit's presentation catalogue, not a second source of physics.
// Native lab definitions own parameter values, bounds, actions and calculations.
// Every parameter gets one reviewed role. A new field must be classified before build.
export const registry = Object.freeze({
  orbits: {
    legend: "Colour represents the ship’s clock rate relative to one far away: red means slower, not the spectrum of its emitted light.",
    rendering: {newton:"comparison",place:"orientation"},
    solver: [],
    model: ["speed","heading","distance","spin","clock","hole"],
    canvas: "diagram"
  },
  lens: {
    legend: "The sky is an invented background, not measured data. The black disc is the shadow rather than the horizon; coloured circles mark image positions. The ray diagram shows paths from the same source.",
    rendering: {sky:"background",marks:"overlay"},
    solver: [],
    model: ["distance","light","drift","x","y"],
    canvas: "dark sky, page-following path diagram"
  },
  trip: {
    legend: "This is a prescribed toy metric, not a propulsion plan. Each window shows a different observer’s received light; colour shifts represent calculated frequencies and the chart shows coordinate time and distance.",
    rendering: {},
    solver: ["detail"],
    model: ["v","length","show","flow"],
    canvas: "dark observer windows, page-following chart"
  },
  merger: {
    legend: "The waveform uses IMRPhenomD, calibrated to numerical relativity. The sky uses an approximate evolving geometry, including approximate backward ray paths. Changing observer orientation also changes the observed wave.",
    // near, tilt and turn define a physical observer, not merely presentation.
    rendering: {wide:"camera",ride:"camera",pitch:"audio",check:"comparison"},
    solver: ["steps","detail"],
    model: ["heavy","light","spin","other","distance","near","tilt","play","turn","rounds"],
    canvas: "dark sky, page-following plots"
  },
  message: {
    legend: "A drawing represents a hypothetical source; no practical way to move its masses is implied. Blue and amber show opposite tidal deformations, greatly exaggerated. Detector traces use their noise units; LISA is a forecast. Links share parameters, not a custom drawing.",
    rendering: {ground:"illustration",yaw:"camera",pitch:"camera"},
    solver: [],
    model: ["source","lasts","fastest","suns","distance","detectors","noise","longitude","latitude","smooth","sample"],
    canvas: "native globe and waveforms follow page",
    settingsNote: "Custom hand-drawn source paths are not included. Recreate the drawing or select a named source for a reproducible fresh run."
  },
  generator: {
    legend: "A Penrose-process game. Lamp count and game rules are an illustration; the Kerr energy and spin accounting is the model. New game resets play. Settings links exclude game progress.",
    rendering: {},
    solver: [],
    model: ["help","pace"],
    canvas: "native schematic and energy plot follow page",
    settingsNote: "Game progress, score and action history are not included."
  }
});
export function validateRegistry(demos) {
  const byName=new Set(demos.map(d=>d.name));
  if(Object.keys(registry).length!==byName.size)throw new Error("GRKit lab registry size differs from native catalogue");
  for(const demo of demos) {
    const r=registry[demo.name];
    if(!r)throw new Error("Unreviewed lab: "+demo.name);
    const keys=[...Object.keys(r.rendering),...r.solver,...r.model];
    if(new Set(keys).size!==keys.length)throw new Error("Duplicate presentation role: "+demo.name);
    if(keys.length!==Object.keys(demo.params).length||keys.some(k=>!Object.hasOwn(demo.params,k)))throw new Error("Unclassified native parameter: "+demo.name);
    if(Object.keys(r.rendering).some(k=>demo.modes===k))throw new Error("Native primary stage action cannot be relocated: "+demo.name);
    if(r.solver.some(k=>!demo.params[k].advanced))throw new Error("Solver parameter absent from native Advanced: "+demo.name);
  }
  return true;
}
