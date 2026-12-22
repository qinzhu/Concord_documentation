/* Optional full-density WebGL2 renderer for the two-species atlas. */
window.createWormGL = function(container, onLost) {
  const canvas = document.createElement("canvas");
  canvas.className = "cc-webgl";
  canvas.setAttribute("aria-hidden", "true");
  const gl = canvas.getContext("webgl2", {
    alpha:true, premultipliedAlpha:false, antialias:false, depth:true
  });
  if (!gl) throw new Error("WebGL2 unavailable");
  const program = gl.createProgram();
  function attach(type,source) {
    const shader = gl.createShader(type);
    gl.shaderSource(shader,source);
    gl.compileShader(shader);
    if (!gl.getShaderParameter(shader,gl.COMPILE_STATUS))
      throw new Error(gl.getShaderInfoLog(shader));
    gl.attachShader(program,shader);
    gl.deleteShader(shader);
  }
  attach(gl.VERTEX_SHADER,`#version 300 es
    layout(location=0) in vec3 position;
    layout(location=1) in vec4 color;
    uniform vec4 horizontal, vertical;
    uniform vec3 direction;
    uniform vec2 sizes;
    out vec4 tint;
    void main() {
      vec4 p = vec4(position,1.);
      bool muted = color.a < .5;
      // Dimmed cells sit behind the selected group, including in dense regions.
      float depth = -dot(direction,position)/131072. + (muted ? .5 : -.5);
      gl_Position = vec4(dot(horizontal,p),dot(vertical,p),depth,1.);
      gl_PointSize = muted ? sizes.x : sizes.y;
      tint = color;
    }`);
  attach(gl.FRAGMENT_SHADER,`#version 300 es
    precision mediump float;
    in vec4 tint;
    out vec4 fragment;
    void main() { fragment=tint; }`);
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program,gl.LINK_STATUS))
    throw new Error(gl.getProgramInfoLog(program));
  gl.useProgram(program);
  gl.enable(gl.DEPTH_TEST);
  gl.depthFunc(gl.LEQUAL);
  const uniform = name => gl.getUniformLocation(program,name);
  const horizontal=uniform("horizontal"), vertical=uniform("vertical");
  const direction=uniform("direction"), sizes=uniform("sizes");

  function attribute(location,channels,type,normalized) {
    const buffer = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
    gl.enableVertexAttribArray(location);
    gl.vertexAttribPointer(location,channels,type,normalized,0,0);
    return buffer;
  }
  const coordinates=attribute(0,3,gl.SHORT,false);
  const colors=attribute(1,4,gl.UNSIGNED_BYTE,true);
  let prevXYZ, prevValues, prevCode, rgba;
  canvas.addEventListener("webglcontextlost",()=>{
    canvas.remove();
    onLost();
  },{once:true});
  container.prepend(canvas);

  return {
    canvas,
    draw(xyz,values,palette,code,active,camera) {
      if (gl.isContextLost()) return;
      const {w,h,a,b,c,d,cx,cy,zoom,scale}=camera;
      const width=Math.round(w*scale), height=Math.round(h*scale);
      if (canvas.width!==width || canvas.height!==height) {
        canvas.width=width;
        canvas.height=height;
        gl.viewport(0,0,width,height);
      }
      // Positions stay on the GPU until the embedding changes. Changing
      // annotation or highlight only updates the color buffer.
      if (xyz!==prevXYZ) {
        gl.bindBuffer(gl.ARRAY_BUFFER,coordinates);
        gl.bufferData(gl.ARRAY_BUFFER,xyz,gl.STATIC_DRAW);
        prevXYZ=xyz;
      }
      if (values!==prevValues || code!==prevCode) {
        if (rgba?.length!==4*values.length) rgba=new Uint8Array(4*values.length);
        const rgb=palette.map(hex=>parseInt(hex.slice(1),16));
        for (let i=0,j=0;i<values.length;i++,j+=4) {
          const muted=code>=0 && values[i]!==code;
          const hex=muted ? 0x8290b4 : rgb[values[i]];
          rgba[j]=hex>>16;
          rgba[j+1]=hex>>8;
          rgba[j+2]=hex;
          rgba[j+3]=muted ? 28 : 242;
        }
        gl.bindBuffer(gl.ARRAY_BUFFER,colors);
        gl.bufferData(gl.ARRAY_BUFFER,rgba,gl.DYNAMIC_DRAW);
        prevValues=values;
        prevCode=code;
      }
      const sx=2*zoom/w, sy=2*zoom/h;
      gl.uniform4f(horizontal,-b*sx,a*sx,0,2*cx/w-1);
      gl.uniform4f(vertical,-d*a*sy,-d*b*sy,c*sy,1-2*cy/h);
      gl.uniform3f(direction,a*c,b*c,d);
      const dot=Math.max(1,Math.round(Math.min(width,height)/410));
      gl.uniform2f(sizes,dot,code<0 ? dot : Math.max(dot,(active<10 ? 6 : 2.2)*scale));
      gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      gl.drawArrays(gl.POINTS,0,xyz.length/3);
    }
  };
};
