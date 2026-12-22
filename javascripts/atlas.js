/* Orthographic projection of the saved UMAPs in Canvas 2D. */
(() => {
  function render(host, figure=null) {
    const worms = host.dataset.atlas === "cbce";
    const compact = host.classList.contains("cc-compact");
    const views = figure ? {UMAP:figure} : worms ? {HCL: window.cbce_hcl, kNN: window.cbce_knn} : {kNN: window.huycke};
    const modes = Object.keys(views).filter(key => views[key]);
    const canvas = document.createElement("canvas");
    const ctx = canvas.getContext("2d");
    if (!ctx || !modes.length || !("ResizeObserver" in window) ||
        (worms && !window.concordWorms)) return; // Keep the static image.
    const paint = worms && window.concordWorms.renderer(ctx);

    const names = {
      plot: figure?.title,
      embryotime: "Embryo time", broad: "Cell class", species: "Species", ct_or_lin: "Cell type or lineage",
      broadct: "Broad cell type", phase: "Cell cycle", zone: "Zonation", stage: "Stage", lane: "Batch"
    };
    const title = worms ? "<i>C. elegans</i> &amp; <i>C. briggsae</i>" : "Mouse intestine";
    const icon = path => `<svg viewBox="0 0 24 24" aria-hidden="true"><path d="${path}"/></svg>`;
    const playIcon = icon("M8 5v14l11-7Z");
    const panel = document.createElement("div");
    panel.className = "cc-panel";
    panel.innerHTML = `
      <div class="cc-chart-head">
        <div><span class="cc-live"></span><strong>${title}</strong></div>
        <div class="cc-tools">
          <button type="button" data-control="turn" aria-label="Rotate automatically" aria-pressed="false" title="Rotate automatically">${playIcon}</button>
          <button type="button" data-control="reset" aria-label="Reset view" title="Reset view">${icon("M4 10a8 8 0 1 1 1.5 7M4 4v6h6")}</button>
        </div>
      </div>
      <div class="cc-fields">
        <label>Color by<select data-control="layer"></select></label>
        <label>Embedding<select data-control="mode"></select></label>
        <label>Camera<select data-control="camera"><option>Gallery</option><option>Notebook</option><option>Top</option><option>Side</option></select></label>
      </div>
      <div class="cc-view"></div>
      <div class="cc-chart-foot">
        <label><select data-control="hero-layer" aria-label="Color by"></select></label>
        <div data-control="legend"></div>
        <input type="search" data-control="filter" placeholder="Find a label" aria-label="Find a label to highlight" autocomplete="off" autocorrect="off" autocapitalize="off" hidden>
        <label data-control="highlight">Highlight<select data-control="group"></select></label>
      </div>
      <div data-control="hint" aria-live="polite"></div>
      <div class="cc-sample"></div>`;
    const get = id => panel.querySelector(`[data-control="${id}"]`);
    const mode = get("mode"), camera = get("camera"), group = get("group");
    const layer = get(compact ? "hero-layer" : "layer");
    const legend = get("legend"), spin = get("turn"), hint = get("hint");
    const search = get("filter");
    const sample = panel.querySelector(".cc-sample");
    let magnification=1, pivot=-1, previewCount, loadState="", revision=0;
    let gpu=null, engine=null, status=null;
    const usingGL=()=>gpu && !gpu.canvas.hidden;
    if (worms && !compact) {
      const field=document.createElement("label");
      field.innerHTML=`Renderer<select data-control="engine"><option>Canvas</option><option>WebGL2</option></select>`;
      panel.querySelector(".cc-fields").append(field);
      engine=get("engine");
      status=document.createElement("span");
      status.className="cc-engine-status";
      status.setAttribute("role","status");
      field.parentElement.after(status);
      engine.addEventListener("change",changeEngine);
      const bar=document.createElement("div");
      bar.className="cc-tools cc-zoom";
      bar.innerHTML=`<button type="button" aria-label="Zoom in" title="Zoom in" data-control="in">+</button>
        <button type="button" aria-label="Zoom out" title="Zoom out" data-control="out">−</button>`;
      panel.querySelector(".cc-chart-foot").prepend(bar);
      get("in").addEventListener("click",()=>zoomBy(2));
      get("out").addEventListener("click",()=>zoomBy(.5));
    }
    let choices = [];
    if (figure) panel.querySelector(".cc-chart-head strong").textContent=figure.title;
    if (compact) {
      panel.querySelector(".cc-fields").remove();
      get("highlight").remove();
    } else {
      get("hero-layer").parentElement.remove();
      if (modes.length === 1) mode.parentElement.hidden = true;
      if (!worms) camera.remove(1);
      if (figure) panel.querySelector(".cc-fields").remove();
    }
    for (const key of modes) mode.add(new Option(key));
    for (const key of Object.keys(views[mode.value].layers)) {
      if (!compact || key !== "ct_or_lin") layer.add(new Option(names[key], key));
    }
    canvas.dataset.control = "cells";
    canvas.tabIndex = 0;
    canvas.setAttribute("role", "img");
    panel.querySelector(".cc-view").append(canvas);

    const unpack = (str, signed=false) => {
      if (typeof str !== "string") return str;
      const bytes = Uint8Array.from(atob(str), char => char.charCodeAt(0));
      const data = new DataView(bytes.buffer);
      const out = signed ? new Int16Array(bytes.length/2) : new Uint16Array(bytes.length/2);
      for (let i=0; i<out.length; i++)
        out[i] = signed ? data.getInt16(2*i, true) : data.getUint16(2*i, true);
      return out;
    };
    const format = n => n.toLocaleString("en-US");
    let xyz, n, fields, current, colors, px, py, active, focus = -1;
    let azimuth, elevation, pointer, frame = null, last = 0, queued = false;
    const rad = Math.PI / 180;
    function fallback(message) {
      gpu?.canvas.remove();
      gpu=null;
      engine.value="Canvas";
      status.textContent=message+" Switched to Canvas.";
      draw();
    }
    function changeEngine() {
      status.textContent="";
      const enabled=engine.value==="WebGL2";
      if (enabled && !gpu) {
        try {
          gpu=window.createWormGL(canvas.parentElement,()=>fallback("WebGL2 connection lost."));
        } catch {
          fallback("WebGL2 is unavailable in this browser.");
          return;
        }
      }
      if (gpu) gpu.canvas.hidden=!enabled;
      if (enabled && n<views[mode.value].total && !loadState && typeof DecompressionStream==="function")
        expand(revision);
      draw();
    }
    function zoomBy(factor) {
      magnification=Math.max(1,Math.min(8,magnification*factor));
      if (magnification===1) pivot=-1;
      else if (focus>=0) pivot=focus;
      draw();
    }
    function updateCount(moving) {
      const total=views[mode.value].total;
      const shown=moving && !usingGL() ? previewCount : n;
      const number=shown===total ? format(total) : format(shown)+" of "+format(total);
      const summary=number+" cells · "+mode.value+(magnification>1 ? " · "+magnification+"×" : " · 3D UMAP");
      const text=summary+(usingGL() ? " · WebGL2" : "")+(moving ? " · rotating" : loadState);
      if (sample.dataset.status===text) return;
      sample.dataset.status=text;
      sample.textContent=text;
      if (!moving && n<total && !loadState && typeof DecompressionStream==="function") {
        const more=document.createElement("button");
        more.type="button";
        more.textContent="Load all cells";
        more.addEventListener("click",()=>expand(revision));
        sample.append(" ",more);
      }
    }
    function orient() {
      const angles = {
        Gallery: worms ? (mode.value === "HCL" ? [290,75] : [20,0]) : [45,35],
        Notebook: [20,0], Top: [270,90], Side: [90,0]
      };
      [azimuth,elevation] = angles[camera.value].map(a => a*rad);
    }
    function fieldLabel(field, i) {
      const code = field.values[i];
      if (field.times) return field.times[code] ?? "Unknown";
      return field.groups[code][0].replace(/^C\./, "C. ");
    }
    function useData(source) {
      xyz = unpack(source.xyz, true);
      n = xyz.length/3;
      previewCount = source.preview || n;
      px = new Float32Array(n);
      py = new Float32Array(n);
      fields = {};
      for (const [name, field] of Object.entries(source.layers))
        fields[name] = {...field, values:unpack(field.values)};
    }
    async function expand(id) {
      if (id!==revision) return;
      const source=views[mode.value];
      loadState=" · loading";
      updateCount(false);
      let full;
      try {
        full=await window.concordWorms.full(source,mode.value);
      } catch {
        if (id===revision) {
          loadState="";
          updateCount(false);
        }
        return; // The interactive preview stays available. Allow a retry.
      }
      source.complete=full;
      if (id!==revision) return; // The user selected a different embedding.
      loadState="";
      useData(full);
      current=fields[layer.value];
      // Preview rows form the prefix, so a selection made while loading stays valid.
      highlight(true);
    }
    function setEmbedding() {
      const id=++revision;
      const source = views[mode.value];
      magnification=1;
      pivot=-1;
      loadState="";
      if (worms) {
        // The kNN export already uses the notebook camera.
        camera.options[1].disabled = mode.value === "kNN";
        if (camera.selectedOptions[0].disabled) camera.selectedIndex = 0;
        useData(source.complete || window.concordWorms.decode(source));
        if (!source.complete && typeof DecompressionStream==="function" && (!navigator.connection?.saveData || usingGL())) {
          loadState=" · loading";
          requestAnimationFrame(()=>expand(id));
        }
      } else {
        useData(source);
        sample.textContent=figure ? format(n)+" cells · 3D UMAP" :
          format(n)+" of "+format(source.total)+" cells · "+mode.value+" · 3D UMAP";
      }
      orient();
      setLayer();
    }
    function setLayer() {
      current = fields[layer.value];
      search.value = "";
      search.hidden = !(current.groups?.length > 20);
      group.replaceChildren(new Option("All groups", "-1"));
      legend.replaceChildren();
      if (!compact) get("highlight").hidden = !current.groups;
      if (current.times) {
        const [min,max] = current.range;
        colors = current.times.map(t=>current.ramp[Math.round((t-min)/(max-min)*(current.ramp.length-1))]);
        colors.push("#969da9");
        const ramp = document.createElement("span");
        ramp.className = "cc-ramp";
        ramp.style.background = "linear-gradient(to right,"+current.ramp.join(",")+")";
        legend.append(String(min), ramp, String(max));
      } else {
        colors = current.groups.map(g=>g[1]);
        const order = current.groups.map(([name,color],i)=>({name:name.replace(/^C\./,"C. "),color,i}));
        const collator = new Intl.Collator("en", {numeric:true});
        order.sort((a,b)=>collator.compare(a.name,b.name));
        choices = order;
        for (const {name,color,i} of order) {
          group.add(new Option(name, i));
          if (order.length > 20) continue;
          const item = document.createElement("button");
          item.type = "button";
          item.style.setProperty("--mark",color);
          item.textContent = name;
          item.value = i;
          item.addEventListener("click",()=>{
            group.value = group.value === item.value ? "-1" : item.value;
            highlight();
          });
          legend.appendChild(item);
        }
      }
      legend.hidden = !legend.childNodes.length;
      canvas.setAttribute("aria-label", (figure ? "Single-cell" : worms ? "C. elegans and C. briggsae" : "Mouse intestine")+
        " 3D UMAP colored by "+names[layer.value]+". Use arrow keys to rotate.");
      highlight();
    }
    search.addEventListener("input", () => {
      const term = search.value.trim().toLowerCase();
      const matches = choices.filter(item=>item.name.toLowerCase().includes(term));
      const prompt = term ? (matches.length ? matches.length+" matching labels" : "No matches") : "All groups";
      group.replaceChildren(new Option(prompt, "-1"));
      for (const {name,i} of matches) group.add(new Option(name,i));
      if (matches.length === 1) group.selectedIndex = 1;
      highlight();
      if (term && !active) hint.textContent = prompt;
    });
    function highlight(keepFocus=false) {
      if (keepFocus!==true) focus = -1;
      const code = Number(group.value);
      active = 0;
      if (code >= 0) for (const v of current.values) active += Number(v === code);
      for (const btn of legend.querySelectorAll("button"))
        btn.setAttribute("aria-pressed",String(+btn.value === code));
      if (focus<0) hint.textContent = active ? group.selectedOptions[0].text+" · "+format(active)+" shown" :
        "Drag to rotate · Tap a cell";
      draw();
    }
    function draw() {
      const w = canvas.clientWidth, h = canvas.clientHeight;
      if (!w || !h) return;
      const moving=frame!==null || Boolean(pointer?.drag);
      const limit=worms && moving ? previewCount : n;
      const scale = Math.min(window.devicePixelRatio || 1, worms && moving && !usingGL() ? 1 : 2);
      if (canvas.width !== Math.round(w*scale) || canvas.height !== Math.round(h*scale)) {
        canvas.width = Math.round(w*scale);
        canvas.height = Math.round(h*scale);
      }
      ctx.setTransform(scale,0,0,scale,0,0);
      if (!worms || usingGL()) ctx.clearRect(0,0,w,h);
      const a = Math.cos(azimuth), b = Math.sin(azimuth), c = Math.cos(elevation), d = Math.sin(elevation);
      let left = Infinity, right = -Infinity, bottom = Infinity, top = -Infinity;
      for (let i=0,j=0;i<limit;i++,j+=3) {
        const x = xyz[j], y = xyz[j+1], z = xyz[j+2];
        const u = -b*x+a*y, v = c*z-d*(a*x+b*y);
        px[i]=u; py[i]=v;
        left=Math.min(left,u); right=Math.max(right,u);
        bottom=Math.min(bottom,v); top=Math.max(top,v);
      }
      // A tapped cell can lie outside the rotation subset. Track its position
      // independently to keep the zoom center and selection marker stable.
      for (const i of [pivot,focus]) {
        if (i<limit) continue;
        const x=xyz[3*i], y=xyz[3*i+1], z=xyz[3*i+2];
        px[i]=-b*x+a*y;
        py[i]=c*z-d*(a*x+b*y);
      }
      const zoom = magnification*Math.min((w-20)/(right-left), (h-16)/(top-bottom));
      const cx = w/2-(pivot<0 ? (left+right)/2 : px[pivot])*zoom;
      const cy = h/2+(pivot<0 ? (top+bottom)/2 : py[pivot])*zoom;
      const code = Number(group.value);
      if (!worms) {
        const size = Math.max(1.15, Math.min(2.1, Math.min(w,h)/211));
        // Randomized draw order avoids group layering. Throttle only during movement.
        const step = frame !== null || pointer ? Math.max(1, Math.ceil(n/11000)) : 1;
        for (let pass=0;pass<(code<0 ? 1 : 2);pass++) {
          ctx.globalAlpha = code<0 ? .78 : (pass ? .96 : .08);
          const r = pass ? (active<10 ? 6 : Math.max(2.7,size*1.7)) :
            (step===1 ? (n<5000 ? size*1.8 : size) : size*1.35);
          for (let i=0;i<n;i+=pass ? 1 : step) {
            const value = current.values[i];
            if (code>=0 && (value===code)!==Boolean(pass)) continue;
            ctx.fillStyle = code>=0 && !pass ? "#8290b4" : colors[value];
            ctx.fillRect(cx+px[i]*zoom-r/2, cy-py[i]*zoom-r/2, r, r);
          }
        }
      }
      ctx.globalAlpha = 1;
      for (let i=0;i<limit;i++) {
        px[i]=cx+px[i]*zoom;
        py[i]=cy-py[i]*zoom;
      }
      if (focus>=limit) {
        px[focus]=cx+px[focus]*zoom;
        py[focus]=cy-py[focus]*zoom;
      }
      if (worms) {
        if (usingGL()) {
          gpu.draw(xyz,current.values,colors,code,active,{w,h,a,b,c,d,cx,cy,zoom,scale});
        } else {
          paint(px,py,current.values,colors,limit,scale,code,active,moving);
        }
        updateCount(moving);
        if (!compact) {
          get("out").disabled=magnification===1;
          get("in").disabled=magnification===8;
        }
      }
      if (focus>=0) {
        ctx.beginPath();
        ctx.arc(px[focus],py[focus],7,0,Math.PI*2);
        ctx.lineWidth=4; ctx.strokeStyle="#fff"; ctx.stroke();
        ctx.lineWidth=2; ctx.strokeStyle="#19203c"; ctx.stroke();
      }
    }
    function inspect(x,y) {
      const box = canvas.getBoundingClientRect();
      let best = 16**2;
      focus = -1;
      for (let i=0;i<n;i++) {
        if (active && current.values[i] !== +group.value) continue;
        const dist = (px[i]-x+box.left)**2+(py[i]-y+box.top)**2;
        if (dist < best) { best=dist; focus=i; }
      }
      if (focus < 0) return highlight();
      if (magnification>1) pivot=focus;
      hint.textContent = compact ? names[layer.value]+" · "+fieldLabel(current,focus) :
        Object.entries(fields).map(([k,f])=>names[k]+" "+fieldLabel(f,focus)).join("  ·  ");
      draw();
    }
    function animate(now) {
      azimuth += Math.min(now-last,80)*.00046;
      last = now;
      draw();
      frame = requestAnimationFrame(animate);
    }
    function setPlaying(play) {
      const wasPlaying=frame!==null;
      if (frame !== null) cancelAnimationFrame(frame);
      last = performance.now();
      frame = play ? requestAnimationFrame(animate) : null;
      spin.setAttribute("aria-pressed", String(play));
      spin.title = play ? "Pause rotation" : "Rotate automatically";
      spin.setAttribute("aria-label", spin.title);
      spin.innerHTML = play ? icon("M8 5v14M16 5v14") : playIcon;
      if (!play && wasPlaying) draw();
    }
    spin.addEventListener("click", () => setPlaying(frame===null));
    get("reset").addEventListener("click", () => {
      setPlaying(false);
      magnification=1;
      pivot=-1;
      orient();
      setLayer();
    });
    mode.addEventListener("change", () => { setPlaying(false); setEmbedding(); });
    camera.addEventListener("change", () => { setPlaying(false); orient(); draw(); });
    layer.addEventListener("change", setLayer);
    group.addEventListener("change", highlight);
    canvas.addEventListener("pointerdown", e => {
      if (!e.isPrimary) return;
      setPlaying(false);
      pointer = {id:e.pointerId, x:e.clientX, y:e.clientY, azimuth, elevation, drag:false};
      canvas.setPointerCapture(e.pointerId);
    });
    canvas.addEventListener("pointermove", e => {
      if (e.pointerId !== pointer?.id) return;
      const dx = e.clientX-pointer.x, dy = e.clientY-pointer.y;
      if (!pointer.drag && dx*dx+dy*dy<25) return;
      pointer.drag = true;
      azimuth = pointer.azimuth-dx*.01;
      elevation = pointer.elevation+dy*.01;
      if (!queued) requestAnimationFrame(()=>{queued=false; draw();});
      queued = true;
    });
    canvas.addEventListener("pointerup", e => {
      if (e.pointerId !== pointer?.id) return;
      const tap = !pointer.drag;
      pointer = null;
      if (tap) inspect(e.clientX,e.clientY);
      else draw();
    });
    canvas.addEventListener("lostpointercapture", e => {
      if (e.pointerId === pointer?.id) {pointer=null; draw();}
    });
    canvas.addEventListener("keydown", e => {
      if (worms && !compact && !e.ctrlKey && !e.metaKey && ["+","=","-"].includes(e.key)) {
        e.preventDefault();
        zoomBy(e.key==="-" ? .5 : 2);
        return;
      }
      if (!["ArrowLeft","ArrowRight","ArrowDown","ArrowUp"].includes(e.key)) return;
      e.preventDefault();
      setPlaying(false);
      azimuth += e.key === "ArrowLeft" ? .15 : e.key === "ArrowRight" ? -.15 : 0;
      elevation += e.key === "ArrowUp" ? -.15 : e.key === "ArrowDown" ? .15 : 0;
      draw();
    });
    document.addEventListener("visibilitychange", () => { if (document.hidden) setPlaying(false); });
    if ("IntersectionObserver" in window)
      new IntersectionObserver(([entry])=>{if (!entry.isIntersecting) setPlaying(false);}).observe(host);

    setEmbedding();
    host.replaceChildren(panel);
    new ResizeObserver(draw).observe(canvas);
    draw();
  }

// Plotly exports use an ordinary array or a little-endian typed array.
  // Reuse the saved traces on small screens and when WebGL is unavailable.
  function numeric(array) {
    if (Array.isArray(array)) return array;
    const types = {f4:Float32Array, f8:Float64Array, i4:Int32Array, i2:Int16Array, i1:Int8Array,
                   u4:Uint32Array, u2:Uint16Array, u1:Uint8Array};
    const data = Uint8Array.from(atob(array.bdata), c=>c.charCodeAt(0));
    return new types[array.dtype](data.buffer);
  }
  function notebookData(traces,layout) {
    const parts = traces.map(t=>[numeric(t.x),numeric(t.y),numeric(t.z)]);
    const total = parts.reduce((sum,p)=>sum+p[0].length,0);
    const xyz = new Float32Array(3*total), values = new Uint16Array(total);
    let row = 0;
    parts.forEach(([x,y,z],group)=>{
      for (let i=0;i<x.length;i++,row++) {
        xyz[3*row] = x[i]; xyz[3*row+1] = y[i]; xyz[3*row+2] = z[i];
        values[row] = group;
      }
    });
    let title = layout.legend?.title?.text || "Cell type";
    const field = {values};
    if (layout.coloraxis && traces.length===1) {
      title = layout.coloraxis.colorbar?.title?.text || "Embryo time";
      const raw = numeric(traces[0].marker.color);
      field.ramp = layout.coloraxis.colorscale.map(pair=>pair[1]);
      field.times = [...new Set(raw)].filter(Number.isFinite).sort((a,b)=>a-b);
      field.range = [field.times[0],field.times[field.times.length-1]];
      const lookup = new Map(field.times.map((v,i)=>[v,i]));
      raw.forEach((v,i)=>{values[i]=lookup.get(v) ?? field.times.length;});
    } else {
      field.groups = traces.map(t=>[t.name,t.marker.color]);
    }
    // Interleave categories for drawing without changing point-to-label alignment.
    let state=42;
    for (let i=total-1;i>0;i--) {
      state=(Math.imul(state,1664525)+1013904223)>>>0;
      const j=Math.floor(state/4294967296*(i+1));
      for (let k=0;k<3;k++) {
        const v=xyz[i*3+k];
        xyz[i*3+k]=xyz[j*3+k];
        xyz[j*3+k]=v;
      }
      const v=values[i]; values[i]=values[j]; values[j]=v;
    }
    return {xyz,total,layers:{plot:field},title:title.replace(/[._]/g," ")};
  }

  let desktopGL;
  window.concordFigure = function(id, traces, layout, config) {
    const host = document.getElementById(id);
    const small = matchMedia("(max-width: 900px), (pointer: coarse)").matches;
    if (!small && desktopGL===undefined) {
      const probe = document.createElement("canvas");
      const gl = probe.getContext("webgl");
      desktopGL = Boolean(gl);
      gl?.getExtension("WEBGL_lose_context")?.loseContext();
    }
    if (window.Plotly && ((!small && desktopGL) || traces.some(t=>t.type!=="scatter3d")))
      return Plotly.newPlot(id,traces,layout,config);
    const chart = document.createElement("div");
    chart.className = "cc-chart cc-notebook";
    try {
      render(chart,notebookData(traces,layout));
    } catch (error) {
      if (window.Plotly) return Plotly.newPlot(id,traces,layout,config);
      throw error;
    }
    if (!chart.childNodes.length && window.Plotly) return Plotly.newPlot(id,traces,layout,config);
    host.style.height = "auto";
    host.replaceChildren(chart);
    return Promise.resolve(host);
  };
  const host = document.querySelector("[data-atlas]");
  if (host) render(host);
})();
