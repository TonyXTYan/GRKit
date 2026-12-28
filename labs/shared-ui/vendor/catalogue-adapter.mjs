const byId={orbits:'black-holes',lens:'black-holes',generator:'black-holes',merger:'waves',message:'waves',trip:'spacetime'};
export const catalogueAdapter={kit:'GRKit',defaultGroup:'none',motionSelector:'#labs .motion',anchors:{},topics:[{id:'black-holes',label:'Black holes'},{id:'waves',label:'Gravitational waves'},{id:'spacetime',label:'Spacetime geometry'}],topic:id=>byId[id]||'spacetime'};
