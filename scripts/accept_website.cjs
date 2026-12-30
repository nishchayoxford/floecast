#!/usr/bin/env node
/* Run with Node and Playwright installed: PLAYWRIGHT_MODULE=/path/to/playwright
 * node scripts/accept_website.cjs build/site/floecast build/site/evidence results
 * Accept only authentic producer CSVs with validated run-receipt digests. */
'use strict';
const {readFileSync, writeFileSync, mkdirSync, existsSync, statSync} = require('node:fs');
const {createServer} = require('node:http');
const {join,resolve,extname} = require('node:path');
const {pathToFileURL} = require('node:url');
const {createHash} = require('node:crypto');
const assert = require('node:assert/strict');
const {chromium} = require(process.env.PLAYWRIGHT_MODULE || 'playwright');
const widthHeight = [[1920,1080],[1440,900],[1280,800],[390,844]];
const args=process.argv.slice(2);
const bytes=p=>readFileSync(p);
const json=p=>JSON.parse(bytes(p));
const digest=b=>createHash('sha256').update(b).digest('hex');
const escape=(x)=>x.replaceAll('"','\\"');
const selectPath=(container,key,model)=>`${container} [${key}="${escape(model)}"]`;
const near=(a,b,tol,context)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol,`${context}: ${a} ≠ ${b}`);
const browserOptions=()=>process.env.CHROMIUM_EXECUTABLE ? {executablePath:process.env.CHROMIUM_EXECUTABLE} : {};
function simpleCSV(buffer) {
  // These exported producer columns have no embedded newlines. Support quoted commas and doubled quotes.
  function fields(line){return Array.from((line+',').matchAll(/(?:^|(?<=,))(?:"((?:[^"]|"")*)"|([^,]*)),/g),m=>m[1]===undefined?m[2]:m[1].replaceAll('""','"'));}
  const lines=buffer.toString('utf8').trimEnd().split(/\r?\n/), head=fields(lines.shift());
  return lines.map(line=>{const row=fields(line);assert.equal(row.length,head.length,`CSV width ${line.slice(0,100)}`);return Object.fromEntries(head.map((k,i)=>[k,row[i]]));});
}
function project(lon,lat) {
  // EPSG method 9829, variant B. Independent implementation; output SVG x and down-y in km.
  const radians=Math.PI/180, f=1/298.257223563, e=Math.sqrt(f*(2-f)), a=6378.137;
  const t=phi=>Math.tan(Math.PI/4-phi/2)/((1-e*Math.sin(phi))/(1+e*Math.sin(phi)))**(e/2);
  const standard=70*radians, m=Math.cos(standard)/Math.sqrt(1-(e*Math.sin(standard))**2);
  const rho=a*m*t(lat*radians)/t(standard), lam=(lon+45)*radians;
  return [rho*Math.sin(lam),rho*Math.cos(lam)];
}
const fileTypes={'.css':'text/css','.svg':'image/svg+xml','.js':'text/javascript','.html':'text/html','.json':'application/json','.png':'image/png','.mp4':'video/mp4','.pdf':'application/pdf','.zip':'application/zip','.txt':'text/plain'};
function serverFor(root){return createServer((req,res)=>{
  const prefix='/floecast/', path=new URL(req.url,'http://127.0.0.1').pathname;
  if(!path.startsWith(prefix)){res.writeHead(404);res.end();return;}
  const file=resolve(root,decodeURIComponent(path.slice(prefix.length))||'index.html');
  if(!file.startsWith(root+'/')||!existsSync(file)||!statSync(file).isFile()){res.writeHead(404);res.end();return;}
  res.writeHead(200,{'Content-Type':fileTypes[extname(file)]||'application/octet-stream'});res.end(bytes(file));
});}
const points=d=>[...d.matchAll(/[ML]([^,]+),([^ML]+)/g)].map(match=>[Number(match[1]),Number(match[2])]);
function comparePoints(vertices, expected, tol, tag){
  assert.equal(vertices.length,expected.length,tag);
  vertices.forEach(([x,y],i)=>{near(x,expected[i][0],tol,`${tag} x at ${i}`); near(y,expected[i][1],tol,`${tag} y at ${i}`);});
}
const next=async(page,id,value)=>{await page.locator(id).selectOption(String(value));};
const until=async(page,id,val)=>{await page.waitForFunction(([selector,want]) => document.querySelector(selector)?.value===String(want),[id,val]);};
const untilText=(page,id,val)=>page.waitForFunction(([selector,want])=>document.querySelector(selector)?.textContent.includes(want),[id,val]);
async function outputScreenshot(page,out,name,section){
  if(section) await page.locator(section).evaluate(el=>el.scrollIntoView({block:'start'}));
  const before=await page.evaluate(()=>[innerWidth,document.documentElement.scrollWidth,document.querySelector('#map-frame').clientHeight]);
  if(before[0]!==before[1]) console.error(await page.evaluate(()=>[...document.querySelectorAll('*')].filter(e=>!(e instanceof SVGElement)&&e.clientWidth>0&&e.scrollWidth>e.clientWidth+1).slice(0,32).map(e=>[e.tagName,e.id,e.className,e.clientWidth,e.scrollWidth,e.getBoundingClientRect().right])));
  assert.equal(before[0],before[1],`horizontal overflow in ${name}`);
  await page.screenshot({path:join(out,name+'.png'),animations:'disabled'});
  const after=await page.evaluate(()=>[innerWidth,document.documentElement.scrollWidth,document.querySelector('#map-frame').clientHeight]);
  assert.deepEqual(after,before,'Screenshot changed layout');
}
async function chartOracle(page,container,series,expected,tag){
  const plot=page.locator(`${container} svg[data-axes]`);
  await plot.waitFor();
  const axes=JSON.parse(await plot.getAttribute('data-axes'));
  const d=await page.locator(selectPath(container,'data-series',series)).getAttribute('d');
  const {left,xMin,xMax,xSpan,bottom,top,yMin,yMax}=axes;
  const source=points(d).map(([x,y])=>[xMin+(x-left)*(xMax-xMin)/xSpan,yMin+(bottom-y)*(yMax-yMin)/(bottom-top)]);
  comparePoints(source,expected,1e-7,tag);
  assert.throws(()=>comparePoints([[source[0][0],source[0][1]+.01],...source.slice(1)],expected,1e-7,tag),'Oracle did not reject changed geometry');
  const labels=await plot.evaluate(el=>[...el.querySelectorAll('text')].map(text=>{const r=text.getBBox();return [text.textContent,r.x,r.x+r.width,r.y,r.y+r.height,el.viewBox.baseVal.width,el.viewBox.baseVal.height];}));
  for(const [name,l,r,t,b,w,h] of labels) assert.ok(l>=-0.5&&r<=w+0.5&&t>=0&&b<=h,`Clipped axis label: ${name} (${l}, ${r} vs ${w})`);
}
async function run(){
  const browser=await chromium.launch(browserOptions());
  let server;
  try {
    if(args[0]==='--social') {
      const page=await browser.newPage({viewport:{width:1200,height:630},deviceScaleFactor:1});
      await page.goto(pathToFileURL(resolve(args[1])).href);
      await page.screenshot({path:resolve(args[2])});
      return;
    }
    const root=resolve(args[0]||'build/site/floecast'), evidence=resolve(args[1]||'build/site/evidence'), results=resolve(args[2]||'results');
    mkdirSync(evidence,{recursive:true});
    let url=process.env.FLOECAST_URL;
    if(!url){server=serverFor(root);await new Promise(ok=>server.listen(0,'127.0.0.1',ok));url=`http://127.0.0.1:${server.address().port}/floecast/`;}
    const run=json(join(results,'run.json'));
    const primary=['cases.csv','paired.csv','trajectories.csv','metrics.csv','regimes.csv','bootstrap.csv'];
    assert.ok(run.outputs_sha256 && run.evidence_kind!=='synthetic_fixture','Authentic completed run required');
    primary.forEach(name=>assert.equal(digest(bytes(join(results,name))),run.outputs_sha256[name],name));
    const station=run.case_studies.persistence_win.case_id;
    const ensembleCase=run.case_studies.physical_win.case_id;
    const trajectories=simpleCSV(bytes(join(results,'trajectories.csv'))).filter(r=>r.case_id===station||r.case_id===ensembleCase);
    const allPairs=simpleCSV(bytes(join(results,'paired.csv')));
    const pairs=allPairs.filter(r=>r.case_id===station);
    const errorDistribution=allPairs.filter(r=>r.split==='external_test'&&r.model==='dynamic'&&r.horizon_h==='72').map(r=>Number(r.error_km)).sort((a,b)=>a-b);
    const metrics=simpleCSV(bytes(join(results,'metrics.csv')));
    const persisted=json(join(root,'data/research.json'));
    const buildStatus=json(join(root,'data/status.json'));
    assert.equal(persisted.counts.initialisations,run.n_initialisations);
    assert.equal(persisted.cases.length,run.n_heldout_cases);
    assert.equal(persisted.counts.paired,run.n_valid_model_comparisons);
    const linkPaths=['data/floecast-results.zip','ATTRIBUTION.txt','assets/social-card.png','assets/drift-preview.mp4','assets/drift-preview.png',...(buildStatus.report?['reports/technical_report.pdf']:[])];
    const caseObj=persisted.cases.find(c=>c.case_id===station);
    const ensembleObj=persisted.cases.find(c=>c.case_id===ensembleCase);
    const receipts=[];
    for(const [width,height] of widthHeight) {
      const context=await browser.newContext({viewport:{width,height},reducedMotion:'reduce',acceptDownloads:true});
      const page=await context.newPage(), errors=[];
      page.on('pageerror',err=>errors.push(err.message));
      page.on('console',event=>{if(event.type()==='error') errors.push(event.text());});
      page.on('response',response=>{if(response.status()>=400) errors.push(`${response.status()} ${response.url()}`);});
      await page.goto(url,{waitUntil:'networkidle'});
      await page.locator('#map-data [data-model="dynamic"]').waitFor({state:'attached'});
      assert.equal(await page.locator('#map').isVisible(),true,'The interactive SVG must be visible, not just populated');
      assert.equal(await page.locator('#fallback').isVisible(),false);
      const cartographicProbes = [[100,52,true], [-40,72,true], [-45,88,false], [-145,77,false]];
      for(const [lon,lat,expected] of cartographicProbes){
        assert.equal(await page.locator('#natural-earth-land').evaluate((path,[x,y])=>path.isPointInFill(new DOMPoint(x,y)),project(lon,lat)),expected,`Natural Earth land mask near ${lat}°, ${lon}°`);
      }
      assert.equal(await page.locator('#lead').inputValue(),'72');
      assert.equal(await page.locator('#view-mode').textContent(),'ARCTIC OVERVIEW');
      await outputScreenshot(page,evidence,`${width}-overview`);
      await page.keyboard.press('Tab');
      assert.equal(await page.evaluate(()=>document.activeElement.textContent),'Skip to the drift explorer');
      await page.keyboard.press('Enter');
      assert.equal(new URL(page.url()).hash,'#explore');
      await page.locator('#case-view').click();await untilText(page,'#view-mode','CASE DETAIL');
      const transform=()=>page.locator('#map-world').getAttribute('transform');
      const initial=await transform();
      await page.locator('#map-frame').focus(); await page.keyboard.press('ArrowLeft'); assert.notEqual(await transform(),initial);
      const panned=await transform();await page.keyboard.press('+');assert.notEqual(await transform(),panned);
      await page.keyboard.press('Home');await untilText(page,'#view-mode','ARCTIC OVERVIEW');
      const geographic=await page.locator('#map-frame').boundingBox(), beforeDrag=await transform();
      await page.mouse.move(geographic.x+geographic.width*0.37,geographic.y+geographic.height*0.54);
      await page.mouse.down();await page.mouse.move(geographic.x+geographic.width*0.42,geographic.y+geographic.height*0.58,{steps:3});await page.mouse.up();
      assert.notEqual(await transform(),beforeDrag,'Map drag did not pan');
      await page.locator('#overview').click();
      await next(page,'#period',caseObj.split);await next(page,'#buoy',caseObj.buoy);await next(page,'#case',caseObj.case_id);
      await page.waitForFunction(cid=>document.querySelector('[data-initial]')?.getAttribute('data-initial')===cid,station);
      await page.locator('#model').focus(); await page.keyboard.press('ArrowUp'); await until(page,'#model','wind_calibrated');
      await page.locator('label:has(input[name="horizon"][value="24"])').click(); await until(page,'#lead',24);
      const tr=trajectories.filter(r=>r.case_id===station&&r.model==='wind_calibrated'&&Number(r.lead_h)<=24);
      const d=await page.locator('#map-data [data-model="wind_calibrated"]').getAttribute('d');
      comparePoints(points(d),tr.map(r=>project(Number(r.lon),Number(r.lat))),2e-7,'Projected trajectory');
      const matched=pairs.find(r=>r.model==='wind_calibrated'&&Number(r.horizon_h)===24);
      assert.match(await page.locator('#frame-content').textContent(),new RegExp(Number(matched.error_km).toFixed(2).replace('.','\\.')));
      const detail=await transform();
      const [tx,ty,scale]=detail.match(/translate\(([^ ]+) ([^)]+)\) scale\(([^)]+)\)/).slice(1).map(Number);
      const [x,y]=project(Number(matched.obs_lon),Number(matched.obs_lat));
      const end=page.locator('[data-endpoint="observed"]');
      near(Number(await end.getAttribute('x'))+3,tx+scale*x,1e-5,'Observed endpoint x');
      near(Number(await end.getAttribute('y'))+3,ty+scale*y,1e-5,'Observed endpoint y');
      const scaleLabel=await page.locator('#scale-label').textContent();
      assert.match(scaleLabel,/^≈ \d+( (km|m)) ground$/);
      await chartOracle(page,'#trace-chart','wind_calibrated',tr.map(r=>[Number(r.lead_h),Number(r.error_km)]),'Hourly error chart');
      await next(page,'#trace-metric','drift_speed_ms');
      await chartOracle(page,'#trace-chart','wind_calibrated',tr.filter(r=>r.drift_speed_ms).map(r=>[Number(r.lead_h),Number(r.drift_speed_ms)]),'Hourly net speed chart');
      await page.locator('#lead').focus(); await page.keyboard.press('ArrowLeft'); await until(page,'#lead',23);
      await next(page,'#rate','4');
      await page.locator('#lead').focus(); await page.keyboard.press('Home'); await until(page,'#lead',0);
      await page.locator('#play').focus();await page.keyboard.press('Space');
      await page.waitForFunction(()=>Number(document.querySelector('#lead').value)>=3);
      await page.keyboard.press('Space'); await untilText(page,'#play','Play');
      const paused=await page.locator('#lead').inputValue(); await page.waitForTimeout(190); assert.equal(await page.locator('#lead').inputValue(),paused);
      assert.equal(await page.locator('#ensemble').isEnabled(),Boolean(caseObj.ensemble_members));
      const observations=trajectories.filter(r=>r.case_id===station&&r.model==='observed'&&Number(r.lead_h)<=24);
      assert.equal(await page.locator('#sic').isEnabled(),observations.some(r=>r.sic!==''));
      if(await page.locator('#winds').isEnabled()) {await page.locator('#winds').check();assert.ok(await page.locator('.wind-vector').count()>0);await page.locator('#winds').uncheck();}
      await page.locator('#observed').focus();await page.keyboard.press('Space');assert.equal(await page.locator('[data-model="observed"]').count(),0);
      await page.keyboard.press('Space');assert.equal(await page.locator('[data-model="observed"]').count(),1);
      await page.locator('#lead').focus();await page.keyboard.press('End');
      await page.locator('#wind-direction').focus();const vector=await page.locator('[data-vector="air"]').getAttribute('x2');await page.keyboard.press('ArrowRight');assert.notEqual(await page.locator('[data-vector="air"]').getAttribute('x2'),vector);
      await outputScreenshot(page,evidence,`${width}-case`,'#explore');
      await next(page,'#eval-split','external_test');
      await page.locator('#eval-metric').focus();await page.keyboard.press('ArrowDown');await until(page,'#eval-metric','median_km');
      const median=metrics.filter(r=>r.split==='external_test'&&r.model==='dynamic').sort((a,b)=>Number(a.horizon_h)-Number(b.horizon_h));
      await chartOracle(page,'#summary-chart','dynamic',median.map(r=>[Number(r.horizon_h),Number(r.median_km)]),'Model comparison median');
      await next(page,'#eval-metric','distribution');await page.locator('#eval-h').waitFor();await untilText(page,'#summary-caption','Empirical cumulative');
      assert.equal(await page.locator('#summary-chart path[data-series]').count(),5);
      const distAxes=JSON.parse(await page.locator('#summary-chart svg[data-axes]').getAttribute('data-axes'));
      const distPath=await page.locator('#summary-chart path[data-series="dynamic"]').getAttribute('d');
      const distSteps=[...distPath.matchAll(/H([^HV]+)V([^HV]+)/g)].map(m=>[Number(m[1]),Number(m[2])]);
      const {left,xMin,xMax,xSpan,bottom,top,yMin,yMax}=distAxes;
      const drawn=distSteps.map(([x,y])=>[xMin+(x-left)*(xMax-xMin)/xSpan,yMin+(bottom-y)*(yMax-yMin)/(bottom-top)]);
      comparePoints(drawn,errorDistribution.map((error,i)=>[error,100*(i+1)/errorDistribution.length]),1e-7,'Endpoint error ECDF');
      await next(page,'#eval-metric','velocity'); await untilText(page,'#summary-caption','dashed diagonal');
      assert.equal(await page.locator('#summary-chart path[data-series]').count(),5);
      await next(page,'#eval-metric','skill_rmse');await untilText(page,'#summary-caption','Skill =');
      const physical=page.locator('.case-study').filter({hasText:ensembleObj.buoy}).filter({hasText:ensembleObj.nominal_day});
      await physical.getByRole('button').click();
      await page.waitForFunction(cid=>document.querySelector('[data-initial]')?.getAttribute('data-initial')===cid,ensembleCase);
      if(ensembleObj.ensemble_members){await page.locator('#ensemble').check();assert.equal(await page.locator('.ensemble-line').count(),ensembleObj.ensemble_members);assert.equal(await page.locator('.ensemble-hull').count(),1);}
      if(persisted.satellite_audit){
        const satellite=json(join(results,'satellite_icebird_manifest.json'));
        const satelliteRows=simpleCSV(bytes(join(results,'satellite_icebird_metrics.csv')));
        const selected=satelliteRows.find(r=>r.satellite_status==='supported_ice'&&r.model==='wind_calibrated'&&r.horizon_h==='72');
        await untilText(page,'#satellite-note',String(satellite.status_counts.supported_ice));
        await untilText(page,'#satellite-note',Number(selected.rmse_km).toFixed(2));
      }
      if(width===1440||width===390) {
        await outputScreenshot(page,evidence,`${width}-ensemble`,'#explore');
        await outputScreenshot(page,evidence,`${width}-time-series`,'#trace-title');
        await outputScreenshot(page,evidence,`${width}-force`,'#force-title');
        await outputScreenshot(page,evidence,`${width}-uncertainty`,'#uncertainty-title');
        await outputScreenshot(page,evidence,`${width}-findings`,'#findings');
      }
      await outputScreenshot(page,evidence,`${width}-research`,'#research');
      await outputScreenshot(page,evidence,`${width}-results`,'#results');
      await outputScreenshot(page,evidence,`${width}-sources`,'#sources');
      if(width===1440||width===390) {
        await page.getByRole('navigation',{name:'Main navigation'}).getByRole('link',{name:'Contact',exact:true}).click();
        assert.equal(new URL(page.url()).hash,'#contact');
        assert.equal(await page.locator('#contact').getByRole('link',{name:'GitHub profile'}).getAttribute('href'),'https://github.com/nishchayoxford');
        assert.equal(await page.locator('#contact').getByRole('link',{name:'Ask a project question'}).getAttribute('href'),'https://github.com/nishchayoxford/floecast/issues');
        await outputScreenshot(page,evidence,`${width}-contact`,'#contact');
        const video=page.locator('#drift-film video');
        // A fast keyboard user can press Space before <details> dispatches toggle.
        assert.equal(await video.locator('source').getAttribute('src'),'assets/drift-preview.mp4');
        assert.equal(await video.getAttribute('preload'),'none');
        await page.locator('#drift-film summary').click();
        assert.equal(await video.isVisible(),true);
        assert.equal(await video.evaluate(el=>el.controls&&el.paused&&!el.autoplay),true);
        await video.focus(); await page.keyboard.press('Space');
        await page.waitForFunction(()=>{const el=document.querySelector('#drift-film video');return el.videoWidth>0&&el.currentTime>.3;});
        await outputScreenshot(page,evidence,`${width}-video`,'#drift-film');
        await page.locator('#drift-film summary').click();
        await page.waitForFunction(()=>document.querySelector('#drift-film video').paused);
      }
      for(const path of linkPaths) {
        const response=await context.request.get(new URL(path,url).href);
        assert.ok(response.ok(),path);
        assert.equal(digest(await response.body()),digest(bytes(join(root,path))),path);
      }
      if(width===1440) {
        for(const id of ['#data-download',...(buildStatus.report?['#report']:[])]) {
          const href=await page.locator(id).getAttribute('href');
          const dl=page.waitForEvent('download'); await page.locator(id).click();
          const downloaded=await dl; assert.equal(await downloaded.failure(),null);
          assert.equal(digest(bytes(await downloaded.path())),digest(bytes(join(root,href))),href);
        }
      }
      assert.deepEqual(errors,[],`Browser errors at ${width}px`);
      receipts.push({width,height,case:station,ensemble_case:ensembleCase,trace_vertices:tr.length,summary_vertices:median.length,ecdf_vertices:drawn.length,links:linkPaths,console_errors:errors});
      await context.close();
    }
    const noJs=await browser.newContext({javaScriptEnabled:false,viewport:{width:390,height:844}});const staticPage=await noJs.newPage();
    await staticPage.goto(url);assert.equal(await staticPage.locator('#fallback').isVisible(),true);assert.equal(await staticPage.locator('#map').isVisible(),false);await noJs.close();
    const receipt={browser:browser.version(),url,authenticated_source_sha256:run.outputs_sha256,receipts,no_js_fallback:true,social:linkPaths.includes('assets/social-card.png')};
    writeFileSync(join(evidence,'acceptance.json'),JSON.stringify(receipt,null,2)+'\n');
    console.log(JSON.stringify(receipt,null,2));
  } finally {await browser.close(); if(server) await new Promise(ok=>server.close(ok));}
}
run().catch(error=>{console.error(error.stack||error);process.exitCode=1;});
