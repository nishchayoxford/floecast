'use strict';
const $ = id => document.getElementById(id);
const SVG = 'http://www.w3.org/2000/svg';
const make = (tag, attrs={}, text) => {
  const el = document.createElement(tag);
  Object.entries(attrs).forEach(([k,v]) => el.setAttribute(k,v));
  if (text !== undefined) el.textContent = text;
  return el;
};
const svg = (tag, attrs={}, text) => {
  const el = document.createElementNS(SVG,tag);
  Object.entries(attrs).forEach(([k,v]) => el.setAttribute(k,v));
  if (text !== undefined) el.textContent = text;
  return el;
};
const finite = Number.isFinite;
const count = n => n.toLocaleString('en-GB');
const fmt = (n, digits=2) => !finite(n) ? 'Not available' : Math.abs(n) >= 0.00001 && Math.abs(n) < 10 ** -digits ? n.toExponential(1) : n.toFixed(digits);
const leadLabel = h => `+${h} h`;
const tidy = s => String(s).replaceAll('_',' ').replace(/^./, x=>x.toUpperCase());
const groupName = s => ({mosaic:'MOSAiC',icebird:'IceBird'})[s] || tidy(s);
const splitName = s => ({temporal_test:'MOSAiC temporal test',external_test:'IceBird external test',calibration:'MOSAiC calibration',validation:'MOSAiC validation'})[s] || tidy(s);
const compactSplit = s => ({temporal_test:'Temporal',external_test:'External'})[s] || splitName(s);
const names = {observed:'Observed',stationary:'Stationary',persistence:'Persistence',wind_reference:'Reference wind',wind_calibrated:'Calibrated wind',dynamic:'Dynamic momentum'};
const colours = {observed:'#f1f7fb',stationary:'#bcc6d1',persistence:'#e3b476',wind_reference:'#8db0e7',wind_calibrated:'#c0a9ee',dynamic:'#83e1e7'};
const dash = {observed:'',stationary:'1 5',persistence:'8 5',wind_reference:'3 5',wind_calibrated:'10 4 2 4',dynamic:''};
const traceMetrics = {
  error_km:['Position error','km','WGS 84 separation from the corresponding observed position; the observation itself has no forecast error.'],
  drift_speed_ms:['Net drift speed','m/s','Net geodesic displacement divided by elapsed time, not instantaneous speed. Undefined at initialisation.'],
  wind:['10 m wind speed','m/s','Speed from both collocated ERA5 wind components. Gaps denote unavailable samples.'],
  sic:['Ice concentration','%','Collocated ERA5 ice concentration along the displayed tracks. Gaps indicate unsupported samples, not zero ice.']
};
const evalMetrics = {
  rmse_km:['Endpoint RMSE','km'],median_km:['Median endpoint error','km'],p90_km:['90th percentile endpoint error','km'],
  skill_rmse:['Skill vs persistence','%'],speed_bias_ms:['Net speed bias','m/s'],heading_rmse_deg:['Heading RMSE','°'],
  distribution:['Endpoint error','km'],velocity:['Net drift speed','m/s'],heading:['Signed heading error','°']
};
const state = {atlas:null, research:null, case:null, tracks:null, season:null, mode:'overview', center:[0,0], span:10600,
  width:1,height:1, caseRequest:0, chartRequest:0, lead:0, horizon:72, timer:null, started:false, drag:null};
const trackCache = new Map(), distributionCache = new Map();
const status = (text, el='case-meta') => $(el).textContent=text;
const opt = (select, options, value) => {
  select.replaceChildren(...options.map(([key,label]) => make('option',{value:key},label)));
  if (options.some(([key]) => String(key)===String(value))) select.value=value;
};
const enable = (selector, condition) => document.querySelectorAll(selector).forEach(e=>{e.disabled=!condition;});
const fetchJSON = async url => {
  const response = await fetch(url);
  if (!response.ok) throw Error(`Could not load ${url} (${response.status})`);
  return response.json();
};
const mapped = (track, name, lead) => track?.[name]?.[lead];
const col = (row,key) => row?.[state.research?.track_columns.indexOf(key)] ?? null;
const coord = row => [col(row,'x_km'),col(row,'y_km')];
const wind = row => finite(col(row,'wind_e_ms')) && finite(col(row,'wind_n_ms')) ? Math.hypot(col(row,'wind_e_ms'),col(row,'wind_n_ms')) : null;
const dateAt = h => state.case ? new Date((state.case.t0_s+h*3600)*1000).toISOString().slice(0,16).replace('T',' ')+' UTC' : '—';
const currentModel = () => $('model').value;
const trackModels = () => [...new Set([$('observed').checked && 'observed', $('persistence').checked && 'persistence', $('comparison').checked && currentModel()].filter(Boolean))];
const safePairs = points => points.map(([a,b],i)=>`${i?'L':'M'}${a},${b}`).join('');
const swatch = (model, width=23) => svg('svg',{viewBox:`0 0 ${width} 7`,width,height:7,'aria-hidden':'true'},'');
function legend(identities) {
  const ul=make('ul',{class:'legend','aria-label':'Chart legend'});
  for (const model of identities) {
    const li=make('li'), icon=swatch(model);
    icon.append(svg('path',{d:'M1 3.5H22',stroke:colours[model],'stroke-width':2.5,'stroke-dasharray':dash[model]}));
    li.append(icon,document.createTextNode(names[model])); ul.append(li);
  }
  return ul;
}
function textTable(headers, rows, caption, target) {
  const box=make('div',{class:'table-scroll',tabindex:'0',role:'region','aria-label':caption});
  const table=make('table'), head=make('thead'), header=make('tr'), body=make('tbody');
  headers.forEach(h=>header.append(make('th',{scope:'col'},h)));
  head.append(header); table.append(make('caption',{},caption),head,body);
  rows.forEach(row=> {const tr=make('tr'); row.forEach((value,i)=>tr.append(make(i===0?'th':'td', i===0?{scope:'row'}:{},value))); body.append(tr);});
  box.append(table); target.replaceChildren(box);
}
function definition(target, entries) {
  const list=make('dl',{class:'data-stats'});
  entries.forEach(([key,val])=>list.append(make('dt',{},key),make('dd',{},val)));
  target.replaceChildren(list);
}

// The EPSG:3413 kilometre coordinate plane is rendered at one isotropic scale.
let mapNodes;
function makeMap(atlas) {
  const map=$('map'), radius=atlas.rings[0][1];
  const defs=svg('defs'), clip=svg('clipPath',{id:'arctic-clip'});
  clip.append(svg('circle',{r:radius})); defs.append(clip);
  const marker=svg('marker',{id:'wind-arrow',viewBox:'0 0 8 8',refX:7,refY:4,markerWidth:5,markerHeight:5,orient:'auto'});
  marker.append(svg('path',{d:'M0,0L8,4L0,8Z',fill:'#b0c7d5'})); defs.append(marker);
  const world=svg('g',{id:'map-world'}), cropped=svg('g',{'clip-path':'url(#arctic-clip)'});
  const grid=svg('g',{class:'graticule','aria-hidden':true});
  atlas.rings.forEach(([,r])=>grid.append(svg('circle',{r,'vector-effect':'non-scaling-stroke'})));
  atlas.rays.forEach(([,x,y])=>grid.append(svg('path',{d:`M0 0L${x} ${y}`,'vector-effect':'non-scaling-stroke'})));
  cropped.append(svg('circle',{r:radius,fill:'#10283b'}),svg('path',{id:'natural-earth-land',d:atlas.land,fill:'#294450','fill-rule':'evenodd'}),grid,
    svg('path',{d:atlas.coast,class:'coast','vector-effect':'non-scaling-stroke'}));
  world.append(cropped,svg('circle',{r:radius,class:'atlas-edge','vector-effect':'non-scaling-stroke'}));
  const geography=svg('g',{class:'geo-labels'}), sites=svg('g',{class:'map-sites'}), data=svg('g',{id:'map-data'}), overlays=svg('g',{id:'map-overlays'});
  world.append(data); map.replaceChildren(defs,world,geography,sites,overlays);
  mapNodes={world,geography,sites,data,overlays};
  $('fallback').hidden=true; map.removeAttribute('hidden'); enable('[data-atlas]',true);
  renderMap();
}
function projectionScale(radius) {
  const t=state.atlas.scale_table;
  let lo=0, hi=t.length-1;
  if (radius>t[hi][0]) return null;
  while (hi-lo>1) {const mid=(lo+hi)>>1; if (t[mid][0]<=radius) lo=mid; else hi=mid;}
  const a=t[lo],b=t[hi],r=(radius-a[0])/(b[0]-a[0]);
  return [a[1]+(b[1]-a[1])*r,a[2]+(b[2]-a[2])*r];
}
const pxScale = () => Math.min(state.width,state.height)/state.span;
const screen = ([x,y]) => [(x-state.center[0])*pxScale()+state.width/2,(y-state.center[1])*pxScale()+state.height/2];
const groundScale = () => {
  const [k,lat]=projectionScale(Math.hypot(...state.center)) || [];
  $('scale').hidden=!finite(k);
  if (!finite(k)) return;
  const target=(state.width<500?65:100)/pxScale()/k;
  const exponent=10 ** Math.floor(Math.log10(target));
  const km=([1,2,5].filter(n=>n<=target/exponent).at(-1)||1)*exponent;
  const label=km<1?`${Math.round(km*1000)} m`:`${km} km`;
  $('scale-label').textContent=`≈ ${label} ground`;
  $('scale').title=`Local ground scale at the map centre (${lat.toFixed(1)}° N); EPSG:3413 distortion corrected.`;
  $('scale').setAttribute('aria-label',$('scale').title);
  $('scale').querySelector('i').style.width=`${km*k*pxScale()}px`;
};
function renderMap() {
  if (!mapNodes) return;
  const frame=$('map-frame');
  state.width=Math.max(1,frame.clientWidth); state.height=Math.max(1,frame.clientHeight);
  const scale=pxScale(), [offX,offY]=screen([0,0]);
  $('map').setAttribute('viewBox',`0 0 ${state.width} ${state.height}`);
  mapNodes.world.setAttribute('transform',`translate(${offX} ${offY}) scale(${scale})`);
  $('view-mode').textContent=({overview:'ARCTIC OVERVIEW',case:'CASE DETAIL',custom:'CUSTOM VIEW'})[state.mode];
  $('map-location').textContent=state.mode==='overview' ? 'Arctic Ocean' : state.case?.buoy || 'Arctic Ocean';
  mapNodes.geography.replaceChildren();
  if (state.span>=2200) {
    const small=state.width<550 || state.height<405;
    const texts=state.atlas.labels.filter(([name,,,kind])=>!small || ['GREENLAND','SIBERIA','NORTH POLE','ARCTIC OCEAN','ALASKA'].includes(name) || kind==='pole');
    const occupied=[];
    if(state.case && state.mode==='overview') {
      const [cx,cy]=screen(state.case.xy), labelOffset=state.width-cx>150?1:-1;
      const half=3.45*state.case.buoy.length;
      occupied.push([cx+labelOffset*(16+half),cy<90?cy+23:cy-14,half]);
    }
    for (const [name,x,y,kind] of texts) {
      let [sx,sy]=screen([x,y]);
      if(kind==='pole') {mapNodes.geography.append(svg('path',{d:`M${sx-3},${sy}H${sx+3}M${sx},${sy-3}V${sy+3}`,class:'pole-cross'})); sx+=8; sy-=8;}
      const half=kind==='pole'?0:name.length*(small?2.9:3.5);
      if (sx-half<7 || sy<52 || sx+half>state.width-55 || sy>state.height-26 || occupied.some(([ox,oy,hw])=>Math.abs(sx-ox)<hw+half+6 && Math.abs(sy-oy)<17)) continue;
      occupied.push([sx,sy,half]);
      mapNodes.geography.append(svg('text',{x:sx,y:sy,class:kind,'text-anchor':kind==='pole'?'start':'middle'},name));
    }
    for (const [lat,r] of state.atlas.rings) {
      if (small && lat!==70) continue;
      const [x,y]=screen([0,-r]);
      if (x>75 && y>22 && y<state.height-52) mapNodes.geography.append(svg('text',{x:x+4,y:y-4,class:'grid-label'},`${lat}°N`));
    }
  }
  mapNodes.sites.replaceChildren();
  if (state.mode==='overview' && state.research) {
    const plotted=new Set();
    for (const row of state.research.cases) {
      if (plotted.has(row.buoy)) continue;
      plotted.add(row.buoy);
      const [cx,cy]=screen(row.xy);
      mapNodes.sites.append(svg('circle',{cx,cy,r:2.4,class:row.group==='mosaic'?'mosaic-site':'icebird-site'}));
    }
  }
  renderTracks(); groundScale();
}
function layer(name) {const box=$(name); return box.checked&&!box.disabled;}
function line(a,b,attrs) {return svg('line',{x1:a[0],y1:a[1],x2:b[0],y2:b[1],...attrs});}
function renderTracks() {
  if (!mapNodes) return;
  const data=mapNodes.data, overlay=mapNodes.overlays;
  data.replaceChildren(); overlay.replaceChildren();
  $('map-key').hidden=!state.tracks;
  if (!state.tracks) return;
  const lead=state.lead,horizon=state.horizon, visible=trackModels(), scale=pxScale();
  if (layer('ensemble')) {
    for (const [member,points] of Object.entries(state.tracks.ensemble||{})) {
      const subset=points.filter(([h])=>h<=lead);
      if(subset.length>1) data.append(svg('path',{d:safePairs(subset.map(([,x,y])=>[x,y])),class:'ensemble-line','data-member':member,'vector-effect':'non-scaling-stroke'}));
    }
    const hull=state.tracks.envelopes?.find(record=>record.lead_h===lead);
    if(hull && hull.points.length>2) data.append(svg('path',{d:safePairs(hull.points)+'Z',class:'ensemble-hull','vector-effect':'non-scaling-stroke'}));
  }
  if (layer('sic') && visible.includes('observed')) {
    for (let i=0;i<=lead;i++) {
      const row=mapped(state.tracks,'observed',i), fraction=col(row,'sic');
      if(!finite(fraction)) continue;
      const [cx,cy]=screen(coord(row));
      overlay.append(svg('circle',{cx,cy,r:3+fraction*2,class:'sic-dot',opacity:0.25+fraction*0.53}));
    }
  }
  const order=visible.filter(m=>m!=='observed').concat(visible.includes('observed')?['observed']:[]);
  order.forEach(model => {
    const points=state.tracks[model];
    const colour=colours[model], style={fill:'none',stroke:colour,'stroke-dasharray':dash[model],'stroke-width':model==='observed'?2.35:2,'vector-effect':'non-scaling-stroke'};
    data.append(svg('path',{d:safePairs(points.slice(0,horizon+1).map(coord)),...style,opacity:.28,'data-context':model}));
    data.append(svg('path',{d:safePairs(points.slice(0,lead+1).map(coord)),...style,'data-model':model}));
    const endMarker=model==='observed'?'obs':'pred';
    const endpoint=state.tracks.paired[`${model==='observed'?'dynamic':model}:${horizon}`];
    const [ex,ey]=screen(endpoint[endMarker+'_xy']);
    overlay.append(model==='observed' ? svg('rect',{x:ex-3,y:ey-3,width:6,height:6,fill:'#0a1926',stroke:colour,'stroke-width':1.6,'data-endpoint':model}) :
      svg('path',{d:`M${ex},${ey-4}l4,4 -4,4 -4,-4Z`,fill:'#0a1926',stroke:colour,'stroke-width':1.6,'data-endpoint':model}));
    if(state.started || lead!==horizon) {
      const [cx,cy]=screen(coord(points[lead]));
      overlay.append(svg('circle',{cx,cy,r:3,fill:colour,stroke:'#0a1926','stroke-width':1,'data-active':model}));
    }
  });
  if(layer('winds') && visible.includes('observed')) {
    const hours=[...new Set([...Array.from({length:Math.floor(lead/12)+1},(_,i)=>i*12),lead])];
    for (const h of hours) {
      const row=mapped(state.tracks,'observed',h), speed=wind(row);
      if (speed===null || speed===0) continue;
      const lon=col(row,'lon'), theta=(lon+45)*Math.PI/180;
      const e=col(row,'wind_e_ms'),n=col(row,'wind_n_ms');
      const vec=[e*Math.cos(theta)-n*Math.sin(theta), -e*Math.sin(theta)-n*Math.cos(theta)];
      const a=screen(coord(row)), b=[a[0]+vec[0]*2,a[1]+vec[1]*2];
      overlay.append(line(a,b,{class:'wind-vector','marker-end':'url(#wind-arrow)','data-wind-lead':h}));
    }
  }
  const [ix,iy]=screen(state.case.xy);
  overlay.append(svg('circle',{cx:ix,cy:iy,r:state.mode==='overview'?7:4,fill:'#0b1c29',stroke:'#83e1e7','stroke-width':1.6,'data-initial':state.case.case_id}));
  overlay.append(svg('circle',{cx:ix,cy:iy,r:1.5,fill:'#83e1e7'}));
  if(state.mode==='overview') {
    const horizontal = state.width-ix>150 ? 1 : -1;
    const labelY=iy<90?iy+23:iy-14;
    overlay.append(line([ix,iy],[ix+horizontal*13,labelY+3],{stroke:'#83e1e7','stroke-width':1}));
    overlay.append(svg('text',{x:ix+horizontal*16,y:labelY,class:'site-selected','text-anchor':horizontal===1?'start':'end'},state.case.buoy));
  }
}
function moveMap(mode) {
  state.mode=mode;
  if(mode==='overview') {state.center=[0,0]; state.span=10600;}
  if(mode==='case' && state.tracks) {
    const models=trackModels();
    const points=[state.case.xy,...models.flatMap(m=>state.tracks[m].slice(0,state.horizon+1).map(coord))];
    if(layer('ensemble')) {
      for(const track of Object.values(state.tracks.ensemble||{})) for(const [h,x,y] of track) if(h<=state.horizon) points.push([x,y]);
      for(const region of state.tracks.envelopes||[]) if(region.lead_h<=state.horizon) points.push(...region.points);
    }
    const bounds=[0,1].map(i=>[Math.min(...points.map(x=>x[i])),Math.max(...points.map(x=>x[i]))]);
    state.center=bounds.map(([lo,hi])=>(lo+hi)/2);
    state.span=Math.max(3,...bounds.map(([lo,hi])=>(hi-lo)*1.62));
  }
  $('map-tip').hidden=true; renderMap();
}
function zoom(factor) {state.mode='custom'; state.span=Math.min(16000,Math.max(0.25,state.span*factor)); renderMap();}
function pan(dx,dy) {state.mode='custom'; const s=pxScale();state.center=state.center.map((value,i)=>Math.max(-5500,Math.min(5500,value+[dx,dy][i]/s)));renderMap();}
function pointerTip(event) {
  const tip=$('map-tip');
  if (!state.tracks || state.drag) {tip.hidden=true; return;}
  const rect=$('map-frame').getBoundingClientRect(), x=event.clientX-rect.left,y=event.clientY-rect.top;
  let near=null, distance=10;
  if(state.mode==='overview' && Math.hypot(x-screen(state.case.xy)[0],y-screen(state.case.xy)[1])<13) {near=['observed',0,mapped(state.tracks,'observed',0)];}
  else if(state.mode!=='overview') for (const m of trackModels()) for(let h=0;h<=state.lead;h++) {
    const row=mapped(state.tracks,m,h), [sx,sy]=screen(coord(row)), dist=Math.hypot(x-sx,y-sy);
    if(dist<distance){distance=dist;near=[m,h,row];}
  }
  if(!near) {tip.hidden=true; return;}
  const [m,h,row]=near;
  const detail=[dateAt(h),`${fmt(col(row,'lat'),4)}° N · ${signedLon(col(row,'lon'))}`];
  if(wind(row)!==null) detail.push(`Wind ${fmt(wind(row))} m/s`);
  if(finite(col(row,'drift_speed_ms'))) detail.push(`Net drift ${fmt(col(row,'drift_speed_ms'),3)} m/s`);
  if(m!=='observed'&&finite(col(row,'error_km'))) detail.push(`Error ${fmt(col(row,'error_km'))} km`);
  if(finite(col(row,'sic'))) detail.push(`Ice concentration ${fmt(col(row,'sic')*100,0)}%`);
  tip.replaceChildren(make('strong',{},`${names[m]} · ${leadLabel(h)}`),...detail.map(t=>make('div',{},t)));
  tip.hidden=false;tip.style.left=`${Math.max(4,Math.min(x+12,state.width-tip.offsetWidth-5))}px`;
  tip.style.top=`${Math.max(4,Math.min(y+12,state.height-tip.offsetHeight-5))}px`;
}
const signedLon = n => `${fmt(Math.abs(n),4)}° ${n<0?'W':'E'}`;
function pause() {clearTimeout(state.timer); state.timer=null; $('play').replaceChildren(make('span',{'aria-hidden':'true'},'▶'),'Play');}
function drawTime(redrawPlot=true) {
  $('lead').value=state.lead; $('lead').setAttribute('aria-valuetext',`${state.lead} hours since initialisation`);
  $('lead-readout').textContent=leadLabel(state.lead); renderTracks(); renderReadout();
  if(redrawPlot) renderTrace();
  else moveChartCursor($('trace-chart'),state.lead);
}
function play() {
  if(state.timer!==null) {pause();return;}
  if(!state.tracks) return;
  state.started=true;
  if(state.lead>=state.horizon) state.lead=0;
  drawTime(false);
  $('play').replaceChildren(make('span',{'aria-hidden':'true'},'Ⅱ'),'Pause');
  function tick() {
    if(state.lead>=state.horizon){pause();return;}
    state.timer=setTimeout(()=>{state.lead++;drawTime(false);tick();},320/Number($('rate').value));
  }
  tick();
}
function setAvailability() {
  const obs=state.tracks?.observed || [], through=obs.slice(0,state.horizon+1), notes=[];
  $('winds').disabled=!through.some(row=>wind(row)!==null);
  $('sic').disabled=!through.some(row=>finite(col(row,'sic')));
  $('ensemble').disabled=!(state.tracks?.ensemble && Object.values(state.tracks.ensemble).some(points=>points.filter(([h])=>h<=state.horizon).length>=2));
  if(!$('winds').disabled) notes.push('Wind arrows point downwind (2 screen px per m/s), sampled along the observed track.');
  if(!$('sic').disabled) notes.push('Ice dots show supported ERA5 samples along the observed track; larger, brighter dots mean higher concentration.');
  if(!$('ensemble').disabled) {
    const p90=state.tracks.envelopes?.some(r=>r.lead_h<=state.horizon)?' Dashed boundary: p90 radial region at saved verification leads.':'';
    notes.push(`${count(state.case.ensemble_members)} dynamic ensemble members.${p90} Spread is not probability.`);
  }
  status((notes.join(' ') || 'No optional forcing or ensemble layer at this horizon.')+' No observed currents.','availability');
  const model=currentModel();
  $('model-swatch').style.borderTopColor=colours[model]||'';
  $('model-swatch').style.borderTopStyle=dash[model]?'dashed':'solid';
  const windAny=trackModels().some(m=>state.tracks?.[m]?.slice(0,state.horizon+1).some(row=>wind(row)!==null));
  const sicAny=trackModels().some(m=>state.tracks?.[m]?.slice(0,state.horizon+1).some(row=>finite(col(row,'sic'))));
  $('trace-metric').querySelector('[value="wind"]').disabled=!windAny;
  $('trace-metric').querySelector('[value="sic"]').disabled=!sicAny;
  if($('trace-metric').selectedOptions[0]?.disabled) $('trace-metric').value='error_km';
}
async function loadCase(caseRow, zoomToCase=false) {
  const key=++state.caseRequest;
  pause(); state.tracks=null; state.case=caseRow; state.started=false;
  enable('[data-track]',false); $('horizons').disabled=true; setAvailability();
  status(`Loading ${caseRow.buoy} · ${caseRow.nominal_day}…`);
  $('trace-chart').replaceChildren(make('p',{class:'empty'},'Loading hourly track…'));
  $('frame-content').replaceChildren(make('p',{class:'empty'},'Loading positions…'));
  renderMap();
  try {
    if(!trackCache.has(caseRow.asset)) trackCache.set(caseRow.asset, fetchJSON(`data/tracks/${caseRow.asset}.json`));
    const tracks=await trackCache.get(caseRow.asset);
    if(key!==state.caseRequest) return;
    state.tracks=tracks; state.lead=state.horizon;
    enable('[data-track]',true); $('horizons').disabled=false; $('lead').max=state.horizon;
    status(`${groupName(caseRow.group)} · ${caseRow.buoy} · ${caseRow.sic_status==='supported'?'supported ERA5 ice screen':'ERA5 ice support incomplete'}`);
    setAvailability();
    if(zoomToCase || state.mode!=='overview') moveMap('case'); else renderMap();
    drawTime();
  } catch(error) {
    trackCache.delete(caseRow.asset);
    if(key!==state.caseRequest) return;
    status(`This track did not load. Select another initialisation and try again.`);
    $('trace-chart').replaceChildren(make('p',{class:'empty'},'Hourly track unavailable.'));
    $('frame-content').replaceChildren(make('p',{class:'empty'},'Positions unavailable.'));
    console.error(error);
  }
}
function filterCases(target=null) {
  const research=state.research;
  let cases=research.cases.filter(c=>c.split===$('period').value);
  const buoys=[...new Set(cases.map(c=>c.buoy))];
  opt($('buoy'),buoys.map(x=>[x,x]),target?.buoy || $('buoy').value);
  cases=cases.filter(c=>c.buoy===$('buoy').value);
  opt($('case'),cases.map(c=>[c.case_id,new Date(c.t0_s*1000).toISOString().slice(0,16).replace('T',' ')]),target?.case_id || $('case').value);
  return cases.find(c=>c.case_id===$('case').value);
}
function chooseCase(row, zoomToCase=true) {
  $('period').value=row.split;
  filterCases(row);
  return loadCase(row,zoomToCase);
}
function renderReadout() {
  if(!state.tracks) return;
  const m=currentModel(), h=state.lead, row=mapped(state.tracks,m,h), obs=mapped(state.tracks,'observed',h);
  const endpoint=state.tracks.paired[`${m}:${state.horizon}`];
  status(leadLabel(h),'frame-tag');
  const entries=[['UTC timestamp',dateAt(h)],['Observed position',`${fmt(col(obs,'lat'),4)}° N / ${signedLon(col(obs,'lon'))}`],
    [`${names[m]} position`,`${fmt(col(row,'lat'),4)}° N / ${signedLon(col(row,'lon'))}`],
    ['Hourly position error',`${fmt(col(row,'error_km'))} km`],
    [`Official ${state.horizon} h endpoint error`,`${fmt(endpoint.error_km)} km`]];
  if(finite(col(obs,'drift_speed_ms'))) entries.push(['Observed net drift',`${fmt(col(obs,'drift_speed_ms'),3)} m/s`]);
  if(wind(obs)!==null) entries.push(['Observed-track 10 m wind',`${fmt(wind(obs))} m/s`]);
  if(finite(col(obs,'sic'))) entries.push(['Observed-track ERA5 ice',`${fmt(col(obs,'sic')*100,1)}%`]);
  definition($('frame-content'),entries);
}

// SVG axes and paths are deterministic functions of the original binary64 numbers.
function niceStep(span,count=4) {
  const exponent=10**Math.floor(Math.log10(span/count)), ratio=span/count/exponent;
  return ([1,2,2.5,5,10].find(n=>n>=ratio)||10)*exponent;
}
const tickFormat = x => Math.abs(x) && (Math.abs(x)>=1e5||Math.abs(x)<.001)?x.toExponential(1):String(Number(x.toFixed(4)));
function chart(target, spec) {
  const {series, xMin, xMax, xTicks, yUnit, xUnit, title, cursor, points=false, equal=false, fixedY, diagonal=false, steps=false}=spec;
  const box=$(target);
  const values=Object.values(series).flat().map(pair=>pair[1]).filter(finite);
  if(!values.length) {box.replaceChildren(make('p',{class:'empty'},'No supported values for this selection.'));return;}
  const width=Math.max(258,Math.floor(box.clientWidth)),height=target==='trace-chart'?216:255;
  const low=fixedY?.[0] ?? Math.min(0,...values), high=fixedY?.[1] ?? Math.max(0,...values);
  const step=niceStep(high-low||1);
  const yMin=fixedY?.[0] ?? Math.floor(low/step)*step, yMax=fixedY?.[1] ?? (Math.ceil(high/step)*step || step);
  const left=56, right=width-13, top=21, bottom=height-48;
  const xSpan=equal?Math.min(right-left,bottom-top):right-left;
  const x=value=>left+(value-xMin)/(xMax-xMin)*xSpan;
  const y=value=>bottom-(value-yMin)/(yMax-yMin)*(bottom-top);
  const plot=svg('svg',{viewBox:`0 0 ${width} ${height}`,width,height,role:'img','aria-label':title,
    'data-axes':JSON.stringify({xMin,xMax,yMin,yMax,left,top,bottom,xSpan})});
  const ticks=Array.from({length:Math.floor((yMax-yMin)/step+1e-9)+1},(_,i)=>yMin+i*step);
  for(const v of ticks) plot.append(line([left,y(v)],[x(xMax),y(v)],{class:Math.abs(v)<step*1e-9?'zero':'grid'}),svg('text',{x:left-6,y:y(v)+4,'text-anchor':'end'},tickFormat(Math.abs(v)<step*1e-9?0:v)));
  for(const t of xTicks) plot.append(line([x(t),bottom],[x(t),bottom+4],{class:'grid'}),svg('text',{x:x(t),y:bottom+17,'text-anchor':'middle'},tickFormat(t)));
  plot.append(svg('text',{x:left,y:12},yUnit),svg('text',{x:left+3,y:height-8},xUnit));
  if(diagonal) plot.append(line([x(xMin),y(yMin)],[x(xMax),y(yMax)],{class:'grid','stroke-dasharray':'4 4'}));
  if(finite(cursor)) plot.append(line([x(cursor),top],[x(cursor),bottom],{class:'cursor'}));
  for(const [m,samples] of Object.entries(series)) {
    const colour=colours[m], attrs={stroke:colour,'data-series':m};
    if(points) {
      const mark={observed:'r',stationary:'x',persistence:'s',wind_reference:'d',wind_calibrated:'p',dynamic:'r'}[m];
      const p=samples.filter(([,n])=>finite(n)).map(([a,b])=>{
        const i=x(a),j=y(b);
        if(mark==='x') return `M${i-2},${j-2}l4,4m0,-4l-4,4`;
        if(mark==='s') return `M${i-2},${j-2}h4v4h-4Z`;
        if(mark==='d') return `M${i},${j-3}l3,3 -3,3 -3,-3Z`;
        if(mark==='p') return `M${i},${j-2}l2,4h-4Z`;
        return `M${i-2},${j}a2,2 0 1,0 4,0a2,2 0 1,0 -4,0`;
      }).join('');
      plot.append(svg('path',{d:p,class:'dots',opacity:.7,...attrs}));
    } else {
      let d=steps&&samples.length?`M${x(xMin)},${y(0)}`:'', segment=false;
      for(const [a,b] of samples) {
        if(!finite(b)){segment=false;continue;}
        d+=steps?`H${x(a)}V${y(b)}`:`${segment?'L':'M'}${x(a)},${y(b)}`;segment=true;
      }
      if(steps&&samples.length) d+=`H${x(xMax)}`;
      plot.append(svg('path',{d,class:'series','stroke-dasharray':dash[m],...attrs}));
      if(target==='summary-chart'&&!steps) samples.filter(([,n])=>finite(n)).forEach(([a,b])=>plot.append(svg('circle',{cx:x(a),cy:y(b),r:2.7,stroke:colour,fill:'#0e1d2b','data-point':m})));
    }
  }
  box.replaceChildren(legend(Object.keys(series)),plot);
}
function moveChartCursor(box, lead) {
  const plot=box.querySelector('svg[data-axes]');
  if(!plot) return;
  const {left,xMin,xMax,xSpan}=JSON.parse(plot.dataset.axes);
  const x=left+(lead-xMin)/(xMax-xMin)*xSpan;
  const cursor=plot.querySelector('.cursor');
  if(cursor){cursor.setAttribute('x1',x);cursor.setAttribute('x2',x);}
}
function renderTrace() {
  if(!state.tracks) return;
  const key=$('trace-metric').value, [label,unit,desc]=traceMetrics[key], h=state.horizon;
  const series=Object.fromEntries(trackModels().filter(m=>m!=='observed'||key!=='error_km').map(m=>[m,state.tracks[m].slice(0,h+1).map((row,i)=>[i,key==='wind'?wind(row):key==='sic'?(finite(col(row,key))?col(row,key)*100:null):col(row,key)])]));
  chart('trace-chart',{series,xMin:0,xMax:h,xTicks:[0,h/3,2*h/3,h],yUnit:`${label} · ${unit}`,xUnit:'Elapsed time (h)',title:`${label} against elapsed hours for ${state.case.buoy}`,cursor:state.lead,fixedY:key==='sic'?[0,100]:null});
  status(desc,'trace-caption');
}
function renderCampaign() {
  const campaign=state.research.campaigns.find(c=>c.group===$('campaign').value);
  if(!campaign) return;
  const qc=state.research.observations.find(x=>x.group===campaign.group);
  const rows=[['Accepted initialisations',count(campaign.cases)],['Contributing buoys',count(campaign.buoys)],['Initialisation days',`${campaign.first} to ${campaign.last}`],
    ['Fully supported ERA5 ice screen',`${count(campaign.sic_supported)} / ${count(campaign.cases)}`]];
  if(qc) rows.push(['Retained GPS fixes',count(qc.retained_rows)],['Within-window QC rejections',count(qc.rejected_rows)],['Continuous segments',count(qc.segments)]);
  definition($('campaign-data'),rows);
  if(campaign.group==='icebird') {
    const missing=campaign.cases-campaign.sic_supported, rejections=state.research.campaign_screen?.icebird?.probable_open;
    $('campaign-data').append(make('p',{class:'footnote'},`These are ice-deployed GPS tracks, not continuously verified ice cover. ${count(missing)} of ${count(campaign.cases)} accepted windows have some missing ERA5 ice concentration.${rejections===0?' No supported sample in the screened windows was below the 15% threshold.':''}`));
  }
}
function renderRegimes() {
  const split=$('eval-split').value, h=72;
  const rows=state.research.regimes.filter(r=>r.split===split&&r.horizon_h===h);
  const axes=[...new Set(rows.map(r=>r.regime_axis))];
  $('regime-control').hidden=!axes.length;
  opt($('regime-axis'),axes.map(axis=>[axis,({wind_regime:'Mean wind',turn_regime:'Wind turn',ice_regime:'Ice concentration',sic_regime:'Ice concentration'})[axis]||tidy(axis)]),$('regime-axis').value);
  const show=rows.filter(r=>r.regime_axis===$('regime-axis').value && ['persistence','dynamic'].includes(r.model));
  if(!show.length) { $('regime-data').replaceChildren(make('p',{class:'empty'},'No supported strata for this evaluation period.')); return; }
  textTable(['Regime','Model','n','RMSE (km)'],show.map(r=>[tidy(r.regime),names[r.model],count(r.n),fmt(r.rmse_km)]),'72 h endpoint error by supported regime',$('regime-data'));
}
function renderUncertainty() {
  const block=state.research.bootstrap.filter(r=>r.split===$('eval-split').value && r.model==='dynamic' && r.horizon_h===72);
  const box=$('uncertainty-data');box.replaceChildren();
  const interval=(lo,hi,factor=1,unit='')=>finite(lo)&&finite(hi)?`${fmt(lo*factor)}${unit} to ${fmt(hi*factor)}${unit}`:'Not available';
  if(block.length) textTable(['Block','RMSE 95% interval (km)','Skill 95% interval'],block.map(r=>[`${r.block_days} days`,interval(r.rmse_lo95,r.rmse_hi95),interval(r.skill_lo95,r.skill_hi95,100,'%')]),'Dynamic momentum · 72 h · date-block bootstrap',box);
  else box.append(make('p',{class:'empty'},'No block bootstrap available for this evaluation period.'));
  const u=state.research.uncertainty;
  if(typeof u?.description==='string') box.append(make('p',{class:'footnote'},u.description));
  for(const [key,title] of [['coverage','Prediction region coverage'],['growth','Uncertainty growth'],['sensitivity','Parameter sensitivity']]) {
    const a=u?.[key];
    if(a && typeof a==='object' && Array.isArray(a.columns) && Array.isArray(a.rows)) {
      const group=make('div'); textTable(a.columns,a.rows,title,group); box.append(group);
    }
  }
  const n=state.research.cases.filter(r=>r.ensemble_members).length;
  box.append(make('p',{class:'footnote'},n?`The map offers ensemble tracks for ${count(n)} selected initialisations. Other cases have no ensemble layer.`:'No per-case ensemble trajectories or prediction regions are bundled in this build.'));
}
function renderFindings() {
  const pick=state.research.metrics.filter(r=>['temporal_test','external_test'].includes(r.split)&&r.horizon_h===72);
  const statements=[];
  for(const split of [...new Set(pick.map(r=>r.split))]) {
    const rows=pick.filter(r=>r.split===split&&finite(r.rmse_km)).sort((a,b)=>a.rmse_km-b.rmse_km);
    const best=rows[0], baseline=rows.find(r=>r.model==='persistence'), dyn=rows.find(r=>r.model==='dynamic');
    if(best&&baseline&&dyn) statements.push(`${splitName(split)} (${count(best.n)} matched windows): ${names[best.model]} had the lowest 72 h endpoint RMSE (${fmt(best.rmse_km)} km); persistence gave ${fmt(baseline.rmse_km)} km and dynamic momentum ${fmt(dyn.rmse_km)} km.`);
  }
  if(statements.length) $('findings').replaceChildren(...statements.flatMap((s,i)=>i?[make('br'),document.createTextNode(s)]:[document.createTextNode(s)]));
  const satellite=state.research.satellite_audit;
  if(satellite) {
    const section=$('satellite-note'), ref=make('a',{href:'https://doi.org/10.15770/EUM_SAF_OSI_0023'},'OSI SAF OSI-450-a1');
    const supported=satellite.counts.supported_ice, missing=satellite.counts.missing;
    const scores=type=>['wind_calibrated','persistence'].map(model=>satellite.rmse.find(r=>r.status===type&&r.model===model)?.km);
    const covered=scores('supported_ice'), absent=scores('missing');
    section.hidden=false;
    const p=make('p');
    p.append(make('strong',{},'Post-hoc satellite check. '),'Daily 25 km passive-microwave ',ref,
      ` gave complete support at ≥15% for ${count(supported)} IceBird windows; ${count(missing)} were incomplete and ${count(satellite.counts.probable_open||0)} were flagged probable open. The 72 h calibrated-wind and persistence RMSEs were ${fmt(covered[0])} and ${fmt(covered[1])} km in the supported subset, versus ${fmt(absent[0])} and ${fmt(absent[1])} km with incomplete support. This does not verify tethering or change the primary comparison.`);
    section.replaceChildren(p);
  }
  const list=make('div',{class:'case-study-list'});
  const selectionNames={physical_win:'Calibrated wind ahead',persistence_win:'Persistence ahead',changing_wind:'Rapid wind turning'};
  for(const selection of state.research.selections) {
    const row=state.research.cases.find(r=>r.case_id===selection.case_id);
    if(!row) continue;
    const item=make('article',{class:'case-study'}), body=make('div'), btn=make('button',{type:'button'},'Open in map ↗');
    body.append(make('strong',{},`${selection.title||selection.label||selectionNames[selection.role]||tidy(selection.role||'Study selection')} · ${row.buoy}`),
      make('p',{},`${row.nominal_day} UTC — ${selection.criterion||selection.criteria||selection.reason||'Selected by the study.'}`));
    if(selection.errors_km) body.append(make('p',{},`72 h error: calibrated wind ${fmt(selection.errors_km.wind_calibrated)} km; persistence ${fmt(selection.errors_km.persistence)} km; dynamic ${fmt(selection.errors_km.dynamic)} km.`));
    if(selection.role==='changing_wind') body.append(make('p',{},'The case meets the wind-turn criterion, but wind turning alone does not explain model error.'));
    btn.addEventListener('click',()=>{
      $('model').value='wind_calibrated'; state.horizon=72; $('horizon-options').querySelector('[value="72"]').checked=true;
      void chooseCase(row); $('map-frame').focus({preventScroll:true}); location.hash='explore';
      $('explore').scrollIntoView({block:'start'});
    });
    item.append(body,btn); list.append(item);
  }
  $('case-studies').replaceChildren(list);
}
const distKeys=new Set(['distribution','velocity','heading']);
async function renderSummary() {
  const request=++state.chartRequest;
  const split=$('eval-split').value,key=$('eval-metric').value,h=Number($('eval-h').value), [label,unit]=evalMetrics[key];
  status(distKeys.has(key) ? `${label} at ${h} h` : `${label} by lead`,'comparison-title');
  $('eval-h-wrap').hidden=!distKeys.has(key);
  $('metrics-details').hidden=true;
  if(distKeys.has(key)) {
    $('summary-chart').replaceChildren(make('p',{class:'empty'},'Loading matched endpoints…'));
    if(!state.research.distribution_splits.includes(split)) {status('No paired distribution for this split.','summary-caption');return;}
    try {
      if(!distributionCache.has(split)) distributionCache.set(split,fetchJSON(`data/distributions/${split}.json`));
      const result=await distributionCache.get(split);
      if(request!==state.chartRequest) return;
      const series={};
      for(const model of state.research.models) {
        const rows=result[`${model}:${h}`]||[];
        if(key==='velocity') series[model]=rows.filter(r=>finite(r[1])&&finite(r[2])).map(r=>[r[1],r[2]]);
        else {
          const values=rows.map(r=>r[key==='heading'?3:0]).filter(finite).sort((a,b)=>a-b);
          series[model]=values.map((x,i)=>[x,(i+1)/values.length*100]);
        }
      }
      const vals=Object.values(series).flat();
      const velocity=key==='velocity';
      const min=key==='heading'?-180:0;
      const max=key==='heading'?180:Math.ceil(Math.max(0.001,...vals.flatMap(p=>velocity?p:[p[0]]))/niceStep(Math.max(0.001,...vals.flatMap(p=>velocity?p:[p[0]]))))*niceStep(Math.max(0.001,...vals.flatMap(p=>velocity?p:[p[0]])));
      chart('summary-chart',{series,xMin:min,xMax:max,xTicks:Array.from({length:5},(_,i)=>min+(max-min)*i/4),
        yUnit:velocity?'Predicted net speed (m/s)':'Cumulative share (%)',xUnit:velocity?'Observed net speed (m/s)':`${label} (${unit})`,
        fixedY:velocity?[0,max]:[0,100],equal:velocity,diagonal:velocity, points:velocity,steps:!velocity,title:`${label} · ${h} h · ${splitName(split)}`});
      status(key==='heading'?'Empirical cumulative distributions exclude undefined headings. Positive angles are clockwise from the observed displacement bearing.':velocity?'Each mark is a paired observation and simulation; the dashed diagonal denotes equality on equal physical axes.':'Empirical cumulative distributions of matched endpoint errors; lower errors reach the same cumulative share sooner.','summary-caption');
      $('metrics-details').hidden=false;
      textTable(['Model','Pairs'],Object.entries(series).map(([m,rows])=>[names[m],count(rows.length)]),'Valid points contributing to the chart',$('metrics-table'));
    } catch(error) {
      distributionCache.delete(split);
      if(request!==state.chartRequest) return;
      $('summary-chart').replaceChildren(make('p',{class:'empty'},'This distribution is unavailable. Change the selection to retry.')); console.error(error);
    }
    return;
  }
  const series={};
  const match=state.research.metrics.filter(r=>r.split===split);
  const factor=key==='skill_rmse'?100:1;
  for(const m of state.research.models) series[m]=state.research.horizons.map(lead=>{
    const val=match.find(r=>r.model===m&&r.horizon_h===lead)?.[key];return [lead,finite(val)?val*factor:null];
  });
  chart('summary-chart',{series,xMin:0,xMax:72,xTicks:state.research.horizons,yUnit:`${label} · ${unit}`,xUnit:'Hindcast lead (h)',title:`${label} by horizon · ${splitName(split)}`});
  status(key==='skill_rmse'?'Skill = 1 − model RMSE / persistence RMSE. Positive values indicate lower RMSE than persistence.':key==='heading_rmse_deg'?'Headings are excluded when observed or predicted net drift is too slow for an interpretable direction.':'Endpoint metrics are evaluated on the same accepted cases for all five models and lead times within a split.','summary-caption');
  $('metrics-details').hidden=false;
  textTable(['Model',...state.research.horizons.map(x=>`${x} h`)],Object.entries(series).map(([m,p])=>[names[m],...p.map(([,v])=>fmt(v))]),`${label} (${unit})`,$('metrics-table'));
}
function setResults(data) {
  state.research=data;
  if(data.schema!==1 || !data.cases?.length) throw Error('Unsupported or empty result package');
  const periods=[...new Set(data.cases.map(r=>r.split))];
  opt($('period'),periods.map(s=>[s,compactSplit(s)]));
  opt($('model'),data.models.map(m=>[m,names[m]]),'dynamic');
  const seg=$('horizon-options'); seg.replaceChildren();
  for(const h of data.horizons){
    const input=make('input',{type:'radio',name:'horizon',value:h,'aria-label':`${h} hours`});input.checked=h===state.horizon;
    const label=make('label');label.append(input,document.createTextNode(h+' h'));seg.append(label);
  }
  const stats=[['GPS fixes retained',data.counts.gps_fixes],['Contributing buoys',data.counts.buoys],['Matched initialisations',data.counts.initialisations],['Lead times',data.horizons.length],['Paired model endpoints',data.counts.paired]];
  $('study-stats').replaceChildren(...stats.filter(([,n])=>finite(n)).map(([name,n])=>{const p=make('p',{class:'stat'});p.append(make('strong',{},count(n)),name);return p;}));
  $('study-stats').hidden=false;
  const settings=data.settings;
  if(finite(settings?.persistence_h)&&finite(settings?.dynamic_step_s)&&finite(settings?.wind_factor)&&finite(settings?.turn_deg)) {
    status(`Selected persistence history: ${settings.persistence_h} h. Dynamic RK4 step cap: ${settings.dynamic_step_s} s. Calibrated wind factor: ${fmt(settings.wind_factor*100,2)}%, rotated ${fmt(settings.turn_deg,1)}° clockwise from downwind.`,'resolved-settings');
    $('resolved-settings').hidden=false;
  }
  opt($('campaign'),data.campaigns.map(c=>[c.group,groupName(c.group)]),'icebird');
  const splits=[...new Set(data.metrics.map(r=>r.split))];
  opt($('eval-split'),splits.map(s=>[s,splitName(s)]),'temporal_test');
  opt($('eval-h'),data.horizons.map(h=>[h,h+' h']),72);
  enable('[data-results]',true); $('data-download').hidden=false;
  const film=$('drift-film'); film.hidden=false;
  film.addEventListener('toggle',()=>{
    if(!film.open) return;
    const video=film.querySelector('video'), source=video.querySelector('source');
    if(source.hasAttribute('src')) return;
    video.poster=video.dataset.poster; source.src=source.dataset.src; video.load();
  });
  renderCampaign(); renderFindings(); renderRegimes(); renderUncertainty(); void renderSummary();
  const chosen=data.cases.find(row=>row.split==='temporal_test') || data.cases[0];
  return chooseCase(chosen,false);
}

$('zoom-in').onclick=()=>zoom(.65);$('zoom-out').onclick=()=>zoom(1/.65);
$('overview').onclick=()=>moveMap('overview');$('case-view').onclick=()=>moveMap('case');
$('map-frame').addEventListener('keydown',event=>{
  if(event.target!==$('map-frame')||!state.atlas) return;
  const actions={ArrowLeft:()=>pan(-35,0),ArrowRight:()=>pan(35,0),ArrowUp:()=>pan(0,-35),ArrowDown:()=>pan(0,35),'+':()=>zoom(.65),'=':()=>zoom(.65),'-':()=>zoom(1/.65),Home:()=>moveMap('overview')};
  if(actions[event.key]){event.preventDefault();actions[event.key]();}
});
$('map-frame').addEventListener('pointerdown',event=>{
  if(event.target.closest('button')||!state.atlas||event.button!==0) return;
  state.drag=[event.clientX,event.clientY];
  $('map-frame').setPointerCapture(event.pointerId);$('map-frame').classList.add('dragging');
});
$('map-frame').addEventListener('pointermove',event=>{
  if(state.drag) {pan(state.drag[0]-event.clientX,state.drag[1]-event.clientY);state.drag=[event.clientX,event.clientY];}
  else pointerTip(event);
});
for(const event of ['pointerup','pointercancel','lostpointercapture']) $('map-frame').addEventListener(event,()=>{state.drag=null;$('map-frame').classList.remove('dragging');});
$('map-frame').addEventListener('pointerleave',()=>$('map-tip').hidden=true);
$('play').onclick=play;
$('lead').addEventListener('input',()=>{pause();state.lead=Number($('lead').value);state.started=true;drawTime(false);});
$('horizon-options').addEventListener('change',event=>{
  pause();state.horizon=Number(event.target.value);state.lead=state.horizon;state.started=false;$('lead').max=state.horizon;
  setAvailability();if(state.mode==='case') moveMap('case');drawTime();
});
$('model').addEventListener('change',()=>{setAvailability(); if(state.mode==='case') moveMap('case');drawTime();});
for(const id of ['observed','persistence','comparison','winds','sic','ensemble']) $(id).addEventListener('change',()=>{setAvailability();if(id==='ensemble'&&state.mode==='case') moveMap('case');drawTime();});
for(const id of ['period','buoy','case']) $(id).addEventListener('change',()=>{const row=filterCases(); if(row) void loadCase(row,true);});
$('trace-metric').addEventListener('change',renderTrace);
$('eval-split').addEventListener('change',()=>{void renderSummary();renderRegimes();renderUncertainty();});
$('eval-metric').addEventListener('change',()=>void renderSummary());$('eval-h').addEventListener('change',()=>void renderSummary());
$('regime-axis').addEventListener('change',renderRegimes);$('campaign').addEventListener('change',renderCampaign);
$('wind-direction').addEventListener('input',()=>{
  const direction=Number($('wind-direction').value);status(`${direction}°`,'direction-readout');
  const vars={air:[0,75],motion:[28,57],water:[208,67],coriolis:[118,73]};
  document.querySelectorAll('#force-arrows line').forEach(el=>{
    const [offset,len]=vars[el.dataset.vector], rad=(direction+offset)*Math.PI/180;
    el.setAttribute('x2',205+len*Math.sin(rad));el.setAttribute('y2',100-len*Math.cos(rad));
  });
});
window.addEventListener('resize',()=>{renderMap();renderTrace();if(state.research) void renderSummary();});
if('ResizeObserver' in window) new ResizeObserver(()=>renderMap()).observe($('map-frame'));
fetchJSON('assets/atlas.json').then(atlas=>{state.atlas=atlas;makeMap(atlas);}).catch(error=>console.error(error));
fetchJSON('data/status.json').then(async statusData=>{
  $('report').hidden=!statusData.report;
  if(statusData.state==='pending') {status('Study outputs are not bundled in this local preview.');return;}
  const data=await fetchJSON('data/research.json');await setResults(data);
}).catch(error=>{status('Study results are unavailable. The reference basemap remains accessible.');console.error(error);});
