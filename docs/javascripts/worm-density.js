/* Progressive worm atlas. Both embeddings share the format in build_gallery.py. */
(() => {
  const base = document.currentScript.src;
  const bytes = str => {
    if (Uint8Array.fromBase64) return Uint8Array.fromBase64(str);
    const raw = atob(str), out = new Uint8Array(raw.length);
    for (let i=0;i<raw.length;i++) out[i]=raw.charCodeAt(i);
    return out;
  };

  function decode(source, extra) {
    const first = bytes(source.packed);
    const preview = first.length/9, n = extra ? source.total : preview;
    if (!Number.isInteger(preview) || (extra && extra.length !== 9*(n-preview)))
      throw new Error("Unexpected atlas size");
    const xyz = new Int16Array(3*n);
    const times = new Uint8Array(n), classes = new Uint8Array(n);
    const species = new Uint8Array(n), lineage = new Uint16Array(n);
    function append(block, offset) {
      const count = block.length/9;
      const data = new DataView(block.buffer,block.byteOffset,block.byteLength);
      // Break the sorted export's drawing order once, keeping each label with
      // its cell. The randomized preview remains an identical prefix.
      let order;
      if (offset) {
        order=new Uint32Array(count);
        let state=42;
        for (let i=0;i<count;i++) {
          state=(Math.imul(1664525,state)+1013904223)>>>0;
          const j=Math.floor(state/4294967296*(i+1));
          order[i]=order[j];
          order[j]=i;
        }
      }
      for (let i=0;i<count;i++) {
        const j=offset+(order ? order[i] : i);
        xyz[3*j]=data.getInt16(2*i,true);
        xyz[3*j+1]=data.getInt16(2*(count+i),true);
        xyz[3*j+2]=data.getInt16(2*(2*count+i),true);
        const label=data.getUint16(2*(3*count+i),true);
        lineage[j]=label&1023;
        classes[j]=(label>>10)&7;
        species[j]=(label>>13)&1;
        times[j]=block[8*count+i];
      }
    }
    append(first,0);
    if (extra) append(extra,preview);
    const layers = {};
    const values = {embryotime:times,broad:classes,species,ct_or_lin:lineage};
    for (const [key, field] of Object.entries(source.layers))
      layers[key]={...field,values:values[key]};
    return {xyz, layers, preview, total:source.total};
  }

  // Plain script tags also work when the preview is opened from a local file.
  function loadScript(key) {
    if (window[key]) return Promise.resolve();
    return new Promise((resolve,reject)=>{
      const tag=document.createElement("script");
      tag.onload=()=>{tag.remove(); resolve();};
      tag.onerror=()=>{tag.remove(); reject(new Error("Could not load atlas detail"));};
      tag.src=new URL(key+".js",base);
      document.head.append(tag);
    });
  }

  async function expand(source, mode) {
    const key = mode==="HCL" ? "cbce_hcl_detail" : "cbce_knn_detail";
    await loadScript(key);
    const blob = new Blob([bytes(window[key])]);
    const stream = blob.stream().pipeThrough(new DecompressionStream("gzip"));
    const result = decode(source,new Uint8Array(await new Response(stream).arrayBuffer()));
    window[key]=null;
    return result;
  }

  function full(source,mode) {
    if (!source.pending)
      source.pending=expand(source,mode).catch(error=>{source.pending=null;throw error;});
    return source.pending;
  }

  // Composite all cells into one bitmap. Reusing the buffer avoids hundreds of
  // thousands of Canvas calls. All positions are already in CSS pixels.
  function renderer(ctx) {
    let image;
    return function paint(x,y,values,colors,count,ratio,selected,active,moving) {
      const {width,height} = ctx.canvas;
      if (!image || image.width!==width || image.height!==height)
        image=ctx.createImageData(width,height);
      const pixels=image.data;
      pixels.fill(0);
      const palette=colors.map(hex=>parseInt(hex.slice(1),16));
      const dot=Math.max(1,Math.round(Math.min(width,height)/(moving ? 290 : 410)));
      const faded=selected>=0;
      for (let pass=0;pass<=(faded?1:0);pass++) {
        const size = pass ? Math.max(dot,Math.round((active<10?6:2.2)*ratio)) : dot;
        const alpha = pass ? 242 : faded ? 22 : (moving || dot===1 ? 195 : 147);
        for (let i=0;i<count;i++) {
          const value=values[i];
          if (faded && (value===selected)!==Boolean(pass)) continue;
          const left=Math.round(x[i]*ratio-size/2), top=Math.round(y[i]*ratio-size/2);
          if (left<0 || top<0 || left+size>width || top+size>height) continue;
          const rgb=faded && !pass ? 0x8290b4 : palette[value];
          for (let dy=0;dy<size;dy++) {
            let p=4*((top+dy)*width+left);
            for (let dx=0;dx<size;dx++,p+=4) {
              pixels[p]=rgb>>16;
              pixels[p+1]=(rgb>>8)&255;
              pixels[p+2]=rgb&255;
              pixels[p+3]=faded ? alpha : Math.min(255,pixels[p+3]+alpha);
            }
          }
        }
      }
      ctx.putImageData(image,0,0);
    };
  }

  window.concordWorms={decode,full,renderer};
})();
