const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const smoothMin=(a,b,k)=>{const h=Math.max(k-Math.abs(a-b),0)/k;return Math.min(a,b)-h*h*k*.25};
function ellipsoidDistance(p,c,r){const q=p.map((v,i)=>(v-c[i])/r[i]),k0=Math.hypot(...q),k1=Math.hypot(...q.map((v,i)=>v/r[i]));return k1>1e-9?k0*(k0-1)/k1: -Math.min(...r)}
function capsuleDistance(p,a,b,r){const ab=b.map((v,i)=>v-a[i]),ap=p.map((v,i)=>v-a[i]),t=clamp(ap.reduce((s,v,i)=>s+v*ab[i],0)/(ab.reduce((s,v)=>s+v*v,0)||1),0,1);return Math.hypot(...p.map((v,i)=>v-a[i]-ab[i]*t))-r}
function field(p){
 const shapes=[
  ellipsoidDistance(p,[0,1.15,0],[.174,.255,.105]),
  capsuleDistance(p,[0,1.27,0],[0,1.445,0],.052),
  ellipsoidDistance(p,[0,1.51,-.005],[.12,.16,.104]),
  capsuleDistance(p,[-.14,1.31,0],[-.205,1.12,.015],.064),
  capsuleDistance(p,[-.205,1.12,.015],[-.225,.91,-.012],.048),
  capsuleDistance(p,[.14,1.31,0],[.205,1.12,.015],.064),
  capsuleDistance(p,[.205,1.12,.015],[.225,.91,-.012],.048),
  capsuleDistance(p,[-.085,.89,0],[-.09,.13,0],.056),
  capsuleDistance(p,[.085,.89,0],[.09,.13,0],.056)
 ];
 return shapes.slice(1).reduce((d,v)=>smoothMin(d,v,.045),shapes[0]);
}
export function buildOrganicFullBody({step=.035}={}){
 const min=[-.36,.025,-.19],max=[.36,1.70,.19],n=max.map((v,i)=>Math.ceil((v-min[i])/step)),point=(x,y,z)=>[min[0]+x*step,min[1]+y*step,min[2]+z*step],id=(x,y,z)=>(z*(n[1]+1)+y)*(n[0]+1)+x;
 const values=new Float32Array((n[0]+1)*(n[1]+1)*(n[2]+1));
 for(let z=0;z<=n[2];z++)for(let y=0;y<=n[1];y++)for(let x=0;x<=n[0];x++)values[id(x,y,z)]=field(point(x,y,z));
 const vertices=[],faces=[],edgeCache=new Map(),tetra=[[0,5,1,6],[0,1,2,6],[0,2,3,6],[0,3,7,6],[0,7,4,6],[0,4,5,6]],corners=[[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]],edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 const vertex=(a,b,pa,pb,va,vb)=>{const endpoint=Math.abs(va)<1e-8?a:Math.abs(vb)<1e-8?b:-1;if(endpoint>=0){const key="v:"+endpoint;if(edgeCache.has(key))return edgeCache.get(key);const index=vertices.push(endpoint===a?[...pa]:[...pb])-1;edgeCache.set(key,index);return index}const key=a<b?a+":"+b:b+":"+a;if(edgeCache.has(key))return edgeCache.get(key);const t=va/(va-vb),p=pa.map((v,i)=>v+(pb[i]-v)*t),index=vertices.push(p)-1;edgeCache.set(key,index);return index};
 const gradient=p=>{const e=.003;return [0,1,2].map(i=>{const a=[...p],b=[...p];a[i]+=e;b[i]-=e;return field(a)-field(b)})};
 const addTriangle=(a,b,c)=>{if(a===b||b===c||c===a)return;const A=vertices[a],B=vertices[b],C=vertices[c],u=B.map((v,i)=>v-A[i]),v=C.map((x,i)=>x-A[i]),normal=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];if(Math.hypot(...normal)<1e-12)return;const center=A.map((x,i)=>(x+B[i]+C[i])/3),g=gradient(center);if(normal.reduce((s,x,i)=>s+x*g[i],0)<0)faces.push([a,c,b]);else faces.push([a,b,c])};
 for(let z=0;z<n[2];z++)for(let y=0;y<n[1];y++)for(let x=0;x<n[0];x++){
  const ids=corners.map(c=>id(x+c[0],y+c[1],z+c[2])),ps=corners.map(c=>point(x+c[0],y+c[1],z+c[2])),vs=ids.map(i=>values[i]);
  if(vs.every(v=>v>=0)||vs.every(v=>v<0))continue;
  for(const t of tetra){const hits=[];for(const [i,j] of edges){const a=t[i],b=t[j];if((vs[a]<0)!==(vs[b]<0))hits.push(vertex(ids[a],ids[b],ps[a],ps[b],vs[a],vs[b]))}if(hits.length===3)addTriangle(...hits);else if(hits.length===4){const center=hits.map(i=>vertices[i]).reduce((s,p)=>s.map((v,k)=>v+p[k]/4),[0,0,0]),g=gradient(center),gl=Math.hypot(...g)||1,normal=g.map(v=>v/gl),axis=Math.abs(normal[0])<.8?[1,0,0]:[0,1,0],u0=[normal[1]*axis[2]-normal[2]*axis[1],normal[2]*axis[0]-normal[0]*axis[2],normal[0]*axis[1]-normal[1]*axis[0]],ul=Math.hypot(...u0)||1,basisU=u0.map(v=>v/ul);const basisV=[normal[1]*basisU[2]-normal[2]*basisU[1],normal[2]*basisU[0]-normal[0]*basisU[2],normal[0]*basisU[1]-normal[1]*basisU[0]];hits.sort((a,b)=>{const A=vertices[a].map((q,k)=>q-center[k]),B=vertices[b].map((q,k)=>q-center[k]);return Math.atan2(A.reduce((s,q,k)=>s+q*basisV[k],0),A.reduce((s,q,k)=>s+q*basisU[k],0))-Math.atan2(B.reduce((s,q,k)=>s+q*basisV[k],0),B.reduce((s,q,k)=>s+q*basisU[k],0))});addTriangle(hits[0],hits[1],hits[2]);addTriangle(hits[0],hits[2],hits[3])}}
 }
 return {vertices,faces,group:"organic-full-body",color:"#efc7ad",method:"smooth-implicit-full-body-union",resolution:step};
}

const MATERIALS={lyan:{skin:"#efc7ad",hair:"#17131f",hair2:"#292034",eyes:"#626978",jacket:"#171b27",shirt:"#eeeef0",tie:"#25232e",pants:"#171923",shoe:"#11131a",glove:"#242832",accent:"#a7a9b5"}};
const PRESETS={Lyan:{height:1.72,kind:"male",hair:"messy-black-fringe",eye:"#626978",style:"black school blazer, loose dark tie, gloves"}};
function createBuilder(name){const mat=MATERIALS[name.toLowerCase()],vertices=[],faces=[],faceMaterials=[],faceGroups=[];
 function addFace(ids,color,group){faces.push(ids);faceMaterials.push(color);faceGroups.push(group)}
 function ellipsoid(center,radii,color,group,segments=12,rings=8){const start=vertices.length;for(let j=0;j<=rings;j++){const phi=-Math.PI/2+Math.PI*j/rings;for(let i=0;i<segments;i++){const t=2*Math.PI*i/segments;vertices.push([center[0]+radii[0]*Math.cos(phi)*Math.cos(t),center[1]+radii[1]*Math.sin(phi),center[2]+radii[2]*Math.cos(phi)*Math.sin(t)])}}for(let j=0;j<rings;j++)for(let i=0;i<segments;i++){const a=start+j*segments+i,b=start+j*segments+(i+1)%segments,c=start+(j+1)*segments+(i+1)%segments,d=start+(j+1)*segments+i;addFace([a,b,c,d],color,group)}}
 function tube(a,b,r1,r2,color,group,segments=10){const dir=b.map((v,i)=>v-a[i]),len=Math.hypot(...dir)||1,w=dir.map(v=>v/len),ref=Math.abs(w[1])<.9?[0,1,0]:[1,0,0],u0=[w[1]*ref[2]-w[2]*ref[1],w[2]*ref[0]-w[0]*ref[2],w[0]*ref[1]-w[1]*ref[0]],ul=Math.hypot(...u0)||1,u=u0.map(v=>v/ul);const v=[w[1]*u[2]-w[2]*u[1],w[2]*u[0]-w[0]*u[2],w[0]*u[1]-w[1]*u[0]],start=vertices.length;for(let ring=0;ring<2;ring++){const p=ring?b:a,r=ring?r2:r1;for(let i=0;i<segments;i++){const t=i*2*Math.PI/segments;vertices.push(p.map((x,k)=>x+r*(u[k]*Math.cos(t)+v[k]*Math.sin(t))))}}for(let i=0;i<segments;i++)addFace([start+i,start+(i+1)%segments,start+segments+(i+1)%segments,start+segments+i],color,group);addFace(Array.from({length:segments},(_,i)=>start+i).reverse(),color,group);addFace(Array.from({length:segments},(_,i)=>start+segments+i),color,group)}
 function hairFlow(points,width,depth,color,group,steps=5){
   if(!Array.isArray(points)||points.length<3)return;
   const smooth=[];
   for(let i=0;i<points.length-1;i++){
     const p0=points[Math.max(0,i-1)],p1=points[i],p2=points[i+1],p3=points[Math.min(points.length-1,i+2)];
     for(let j=0;j<steps;j++){
       const t=j/steps,t2=t*t,t3=t2*t;
       smooth.push(p1.map((v,k)=>.5*((2*v)+(-p0[k]+p2[k])*t+(2*p0[k]-5*v+4*p2[k]-p3[k])*t2+(-p0[k]+3*v-3*p2[k]+p3[k])*t3)));
     }
   }
   smooth.push(points[points.length-1]);
   hairLock(smooth,width,depth,color,group,10);
 }
 function hairLock(points,width,depth,color,group,segments=10){
   if(!Array.isArray(points)||points.length<2)return;
   const rings=[];
   for(let i=0;i<points.length;i++){
     const prev=points[Math.max(0,i-1)],next=points[Math.min(points.length-1,i+1)];
     const tangent=next.map((v,k)=>v-prev[k]),tl=Math.hypot(...tangent)||1,t=tangent.map(v=>v/tl);
     let side=[t[1],-t[0],0],sl=Math.hypot(...side);if(sl<1e-5){side=[1,0,0];sl=1}side=side.map(v=>v/sl);
     const normal=[t[1]*side[2]-t[2]*side[1],t[2]*side[0]-t[0]*side[2],t[0]*side[1]-t[1]*side[0]];
     const taper=i===0?.42:i===points.length-1?.035:(i===points.length-2?.68:1),ring=[];
     for(let j=0;j<segments;j++){const a=j*2*Math.PI/segments,p=points[i].map((v,k)=>v+side[k]*Math.cos(a)*width*taper+normal[k]*Math.sin(a)*depth*taper);ring.push(vertices.push(p)-1)}
     rings.push(ring);
   }
   for(let r=0;r<rings.length-1;r++)for(let j=0;j<segments;j++)addFace([rings[r][j],rings[r][(j+1)%segments],rings[r+1][(j+1)%segments],rings[r+1][j]],color,group);
   addFace([...rings[0]].reverse(),color,group);addFace([...rings[rings.length-1]],color,group);
 }
 function box(center,size,color,group){const [x,y,z]=center,[a,b,c]=size.map(v=>v/2),s=vertices.length;vertices.push([x-a,y-b,z-c],[x+a,y-b,z-c],[x+a,y+b,z-c],[x-a,y+b,z-c],[x-a,y-b,z+c],[x+a,y-b,z+c],[x+a,y+b,z+c],[x-a,y+b,z+c]);[[0,3,2,1],[4,5,6,7],[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7]].forEach(f=>addFace(f.map(i=>s+i),color,group))}
 function skirt(){const s=vertices.length,n=16;for(let ring=0;ring<2;ring++){const y=ring?.82:.99,r=ring?.245:.15;for(let i=0;i<n;i++){const t=i*2*Math.PI/n;vertices.push([r*Math.cos(t),y,r*Math.sin(t)])}}for(let i=0;i<n;i++)addFace([s+i,s+(i+1)%n,s+n+(i+1)%n,s+n+i],mat.skirt,"skirt");addFace(Array.from({length:n},(_,i)=>s+n+i),mat.skirt,"skirt-hem")}
 const female=PRESETS[name].kind==="female",h=PRESETS[name].height,scale=h/1.72,sy=y=>y*scale;
 // Legs, socks and shoes
 if(female){skirt();for(const x of [-.085,.085]){tube([x,sy(.82),0],[x,sy(.27),0],.055,.043,mat.skin,"leg",10);tube([x,sy(.3),0],[x,sy(.12),0],.046,.04,mat.accent,"sock",10);ellipsoid([x,sy(.09),-.035],[.075,.045,.12],mat.shoe,"shoe",12,6)}}
 else{for(const x of [-.09,.09]){tube([x,sy(.91),0],[x,sy(.19),0],.067,.049,mat.pants,"tailored-trouser-leg",name==="Lyan"?20:12);tube([x,sy(.58),-.052],[x*.98,sy(.3),-.052],.004,.003,mat.accent,"trouser-crease",6);ellipsoid([x,sy(.1),-.045],[.085,.05,.13],mat.shoe,"dress-shoe",name==="Lyan"?20:12,name==="Lyan"?12:6);ellipsoid([x,sy(.065),-.045],[.087,.012,.13],"#090a10","shoe-sole",12,5)}}
 // torso, shirt front, jacket/vest, collar and tie/bow
 ellipsoid([0,sy(1.15),0],[.205,sy(.25),.115],mat.jacket,"torso",name==="Lyan"?28:14,name==="Lyan"?18:10);
 ellipsoid([0,sy(1.16),-.105],[.105,sy(.205),.025],mat.shirt,"shirt-front",name==="Lyan"?22:12,name==="Lyan"?14:8);
 if(female){tube([-.045,sy(1.34),-.12],[0,sy(1.29),-.14],.025,.018,mat.bow,"bow-left",8);tube([.045,sy(1.34),-.12],[0,sy(1.29),-.14],.025,.018,mat.bow,"bow-right",8);ellipsoid([0,sy(1.31),-.145],[.018,.02,.012],mat.accent,"bow-knot",8,5)}
 else{box([0,sy(1.19),-.137],[.035,sy(.21),.018],mat.tie,"loose-tie");tube([-.055,sy(1.36),-.125],[0,sy(1.29),-.16],.027,.014,mat.shirt,"left-shirt-collar",8);tube([.055,sy(1.36),-.125],[0,sy(1.29),-.16],.027,.014,mat.shirt,"right-shirt-collar",8);tube([-.17,sy(1.34),-.105],[-.055,sy(1.18),-.145],.025,.012,mat.accent,"left-blazer-lapel",8);tube([.17,sy(1.34),-.105],[.055,sy(1.18),-.145],.025,.012,mat.accent,"right-blazer-lapel",8);for(const y of [1.19,1.11,1.03])ellipsoid([.09,sy(y),-.116],[.008,.008,.006],"#a9a8b2","blazer-button",8,5);const crest=vertices.length;vertices.push([-.125,sy(1.27),-.124],[-.075,sy(1.27),-.124],[-.078,sy(1.205),-.124],[-.1,sy(1.185),-.124],[-.122,sy(1.205),-.124]);addFace([crest,crest+1,crest+2,crest+3,crest+4],mat.accent,"school-shield-emblem");tube([-.1,sy(1.255),-.132],[-.1,sy(1.215),-.132],.004,.004,"#242633","crest-cross-vertical",6);tube([-.115,sy(1.238),-.132],[-.085,sy(1.238),-.132],.004,.004,"#242633","crest-cross-horizontal",6);}
 if(name==="Lyan"){for(const side of [-1,1]){const shoulder=[side*.15,sy(1.31),0],elbow=[side*.205,sy(1.12),.015],wrist=[side*.225,sy(.91),-.012];tube(shoulder,elbow,.071,.058,mat.jacket,"blazer-sleeve",name==="Lyan"?20:12);tube(elbow,wrist,.058,.045,mat.jacket,"forearm-sleeve",name==="Lyan"?20:12);ellipsoid([wrist[0],wrist[1]-.025,wrist[2]-.012],[.039,.047,.028],side===1?mat.glove:mat.skin,side===1?"leon-style-glove":"left-hand-relaxed",10,6);if(side===1)tube([wrist[0],wrist[1]+.045,wrist[2]],[wrist[0],wrist[1]+.015,wrist[2]-.01],.049,.047,mat.accent,"glove-cuff",10)}}else{const sleeveColor=(name==="Sophie"||name==="Claire")?mat.shirt:mat.jacket;for(const x of [-.12,.12]){tube([x*.9,sy(1.31),0],[x*1.55,sy(.98),-.005],.07,.052,sleeveColor,"sleeve",10);if(name==="Sophie"||name==="Claire")tube([x*1.55,sy(.99),-.005],[x*1.55,sy(.96),-.005],.054,.052,mat.accent,"sleeve-cuff",8);ellipsoid([x*1.58,sy(.97),-.005],[.045,.05,.045],mat.skin,"hand",10,6)}}
 // neck and head
 tube([0,sy(1.32),0],[0,sy(1.42),0],.055,.052,mat.skin,"neck",name==="Lyan"?20:10);
 ellipsoid([0,sy(1.51),-.005],name==="Lyan"?[.121,sy(.16),.104]:[.125,sy(.155),.105],mat.skin,"face",name==="Lyan"?36:16,name==="Lyan"?26:12);
 // ears
 for(const x of [-.128,.128])ellipsoid([x,sy(1.51),0],[.025,.045,.03],mat.skin,"ear",name==="Lyan"?18:8,name==="Lyan"?12:6);
 // Eyes face toward -Z
 for(const x of [-.052,.052]){const ly=name==="Lyan",so=name==="Sophie",rx=ly&&x>0?.051:x,cy=ly?1.538:1.535;ellipsoid([rx,sy(cy),-.096],ly?[.026,.032,.013]:so?[.027,.034,.013]:[.023,.027,.012],"#fff7f2","eye-white",12,7);ellipsoid([rx,sy(cy),-.109],ly?[.014,.023,.008]:so?[.015,.025,.009]:[.012,.019,.007],mat.eyes,"iris",12,7);ellipsoid([rx,sy(cy),-.116],ly?[.006,.015,.004]:so?[.007,.017,.004]:[.005,.012,.004],"#24202a","pupil",9,6);ellipsoid([rx-.004,sy(cy+.011),-.12],[.004,.006,.003],"#ffffff","eye-highlight",8,4);if(ly&&x>0)tube([rx-.025,sy(cy-.027),-.108],[rx+.024,sy(cy-.027),-.108],.004,.003,mat.hair,"lower-eyelid",7);if(so){tube([rx-.027,sy(cy+.034),-.104],[rx+.026,sy(cy+.035),-.104],.006,.004,mat.hair,"soft-upper-eyelash",7);ellipsoid([rx-.012,sy(cy+.01),-.122],[.003,.004,.002],"#ffffff","eye-second-highlight",7,4)}}
 // Hair cap and signature silhouette
 ellipsoid([0,sy(1.625),.012],[.139,sy(.09),.12],mat.hair,"hair-cap",name==="Lyan"?28:16,name==="Lyan"?18:8);
 if(name==="Lyan"){ellipsoid([0,sy(1.625),.045],[.145,sy(.105),.13],mat.hair2,"hair-underlayer",28,18);for(let i=0;i<9;i++){const x=(i-4)*.031,drop=.14+((i*7)%4)*.018;tube([x*.58,sy(1.69),-.055],[x-.025,sy(1.66-drop),-.132],.034,.004,i%3===0?mat.hair2:mat.hair,"layered-fringe-lock",9)}tube([-.105,sy(1.69),-.045],[-.075,sy(1.455),-.142],.043,.006,mat.hair,"signature-eye-covering-bang",10);tube([-.045,sy(1.68),-.07],[.015,sy(1.49),-.145],.036,.005,mat.hair2,"swept-center-bang",9);tube([.045,sy(1.68),-.06],[.105,sy(1.52),-.12],.033,.005,mat.hair,"right-fringe-lock",9);for(const side of [-1,1]){tube([side*.12,sy(1.61),.025],[side*.145,sy(1.29),.075],.043,.022,mat.hair,"long-temple-lock",10);tube([side*.13,sy(1.42),.055],[side*.12,sy(1.22),.07],.026,.012,mat.hair2,"inner-side-strand",8)}}
 if(name==="Mika"){for(let i=0;i<5;i++){const x=(i-2)*.05;tube([x,sy(1.67),-.005],[x*1.2,sy(1.49+(i%2)*.02),-.09],.035,.012,i%2?mat.hair:mat.hair2,"pink-fringe",8)}ellipsoid([0,sy(1.72),.005],[.025,.045,.025],mat.hair2,"ahoge",8,6);box([.085,sy(1.64),-.07],[.045,.012,.01],"#17151d","hair-clip-x")}
 if(name==="Claire"){ellipsoid([0,sy(1.53),.085],[.145,sy(.19),.07],mat.hair,"long-back-hair",14,10);for(const x of [-.11,.11])tube([x,sy(1.62),.015],[x*1.15,sy(.94),.055],.04,.028,mat.hair2,"long-straight-lock",10);for(let i=0;i<5;i++){const x=(i-2)*.045;tube([x,sy(1.67),-.02],[x,sy(1.5),-.115],.025,.009,mat.hair,"straight-fringe",8)}}
 if(name==="Sophie"){
   // Long, soft blonde hair with layered waves framing the face and falling to the waist.
   ellipsoid([0,sy(1.48),.105],[.158,sy(.29),.095],mat.hair2,"long-wavy-back-hair",16,12);
   for(const side of [-1,1]){
     const x=side*.12;
     const pts=[[x,sy(1.63),.035],[side*.145,sy(1.48),.055],[side*.155,sy(1.31),.075],[side*.17,sy(1.14),.09],[side*.145,sy(.98),.085],[side*.12,sy(.91),.06]];
     for(let j=0;j<pts.length-1;j++)tube(pts[j],pts[j+1],j<2?.046:.039,j===pts.length-2?.018:.034,j%2?mat.hair2:mat.hair,"long-flowing-blonde-wave",10);
     for(let layer=0;layer<2;layer++){
       const off=side*(.025+layer*.018),p=[[x+off,sy(1.56),.12],[side*(.16+layer*.018),sy(1.38),.13],[side*(.18+layer*.018),sy(1.19),.12],[side*(.15+layer*.02),sy(1.02),.105]];
       for(let j=0;j<p.length-1;j++)tube(p[j],p[j+1],.018,.009,layer?mat.hair:mat.hair2,"blonde-highlight-strand",8);
     }
   }
   // Soft side-swept bangs, leaving both blue eyes readable.
   for(let i=0;i<5;i++){const x=(i-2)*.045;tube([x*.7,sy(1.68),-.045],[x+(i-2)*.008,sy(1.515+Math.abs(i-2)*.012),-.116],.029,.008,i%2?mat.hair:mat.hair2,"soft-side-swept-blonde-bangs",9)}
   // Distinct purple bow accessory with two loops and a center knot.
   ellipsoid([.105,sy(1.68),.035],[.052,.026,.018],mat.hairBow,"purple-bow-left-loop",10,6);
   ellipsoid([.17,sy(1.68),.035],[.052,.026,.018],mat.hairBow,"purple-bow-right-loop",10,6);
   ellipsoid([.137,sy(1.68),.012],[.018,.021,.014],mat.accent,"purple-bow-knot",9,6);
   // Fine school-vest tailoring and a small friendly chest detail.
   tube([-.17,sy(1.04),-.085],[.17,sy(1.04),-.085],.006,.006,mat.accent,"vest-hem-piping",7);
   for(const y of [1.22,1.15,1.08])ellipsoid([.075,sy(y),-.12],[.007,.007,.005],mat.accent,"vest-button",8,5);
 }
 if(name==="Vanessa"){ellipsoid([0,sy(1.54),.09],[.15,sy(.2),.09],mat.hair2,"brown-back-hair",14,10);for(const x of [-.12,.12]){tube([x,sy(1.62),.04],[x*1.1,sy(1.02),.1],.046,.035,mat.hair,"wavy-brown-lock",10);ellipsoid([x*1.1,sy(1.02),.1],[.045,.07,.04],mat.hair2,"hair-wave",10,6)}for(let i=0;i<5;i++){const x=(i-2)*.045;tube([x,sy(1.67),-.02],[x,sy(1.5),-.11],.026,.01,mat.hair,"brown-fringe",8)}}
 // Lyan design pass 02: a solid asymmetric fringe panel that truly covers the left eye,
 // layered side locks, tailored jacket seams and a more readable gloved hand.
 if(name==="Lyan"){
   const fringe=vertices.length;
   vertices.push(
     [-.118,sy(1.675),-.126],
     [.006,sy(1.665),-.137],
     [-.018,sy(1.535),-.145],
     [-.075,sy(1.475),-.139]
   );
   addFace([fringe,fringe+1,fringe+2],mat.hair,"asymmetric-eye-covering-fringe");
   addFace([fringe,fringe+2,fringe+3],mat.hair2,"asymmetric-eye-covering-fringe-underlayer");
   tube([-.13,sy(1.62),-.055],[-.155,sy(1.38),.025],.036,.021,mat.hair2,"left-temple-layer",10);
   tube([.105,sy(1.64),-.075],[.14,sy(1.48),-.12],.025,.006,mat.hair2,"right-fringe-highlight-lock",9);
   // Tailored blazer structure: shoulder piping, front edge, hem and pocket openings.
   tube([-.18,sy(1.32),-.055],[-.145,sy(1.08),-.11],.008,.006,mat.accent,"left-blazer-seam",7);
   tube([.18,sy(1.32),-.055],[.145,sy(1.08),-.11],.008,.006,mat.accent,"right-blazer-seam",7);
   tube([-.17,sy(.99),-.065],[.17,sy(.99),-.065],.007,.007,mat.accent,"blazer-hem-piping",7);
   tube([-.17,sy(1.08),-.105],[-.09,sy(1.055),-.12],.008,.006,mat.accent,"left-pocket-edge",7);
   tube([.09,sy(1.055),-.12],[.17,sy(1.08),-.105],.008,.006,mat.accent,"right-pocket-edge",7);
   // Glove fingers and cuff seams make the right-hand glove visibly intentional.
   const gx=.225,gy=sy(.885),gz=-.035;
   for(let i=0;i<4;i++){
     const fx=gx-.027+i*.018;
     tube([fx,gy-.012,gz],[fx,gy-.043,gz-.004],.009,.006,mat.glove,"glove-finger",7);
   }
   tube([gx-.034,gy+.012,gz-.002],[gx+.034,gy+.012,gz-.002],.006,.006,mat.accent,"glove-cuff-stitch",7);
   // Small tie knot and shirt placket details.
   ellipsoid([0,sy(1.355),-.15],[.027,.022,.014],mat.tie,"tie-knot",9,6);
   tube([0,sy(1.24),-.151],[0,sy(1.08),-.151],.004,.004,mat.accent,"shirt-placket",6);
   // Extra layered crown and rear hair volume for a fuller, less cap-like silhouette.
   ellipsoid([0,sy(1.635),.075],[.145,sy(.095),.105],mat.hair,"full-rear-hair-volume",16,9);
   tube([-.095,sy(1.68),.04],[-.16,sy(1.53),.12],.034,.012,mat.hair2,"left-crown-layer",9);
   tube([.015,sy(1.69),.055],[.105,sy(1.56),.13],.032,.009,mat.hair,"right-crown-layer",9);
   tube([-.12,sy(1.55),.11],[-.105,sy(1.34),.105],.038,.018,mat.hair,"left-back-hair-tip",10);
   tube([.12,sy(1.55),.11],[.105,sy(1.35),.105],.038,.018,mat.hair2,"right-back-hair-tip",10);
   // Fine jacket construction lines and cuffs, kept subtle against the dark fabric.
   tube([-.15,sy(1.31),-.09],[0,sy(1.365),-.13],.009,.007,mat.accent,"left-shoulder-tailoring",7);
   tube([.15,sy(1.31),-.09],[0,sy(1.365),-.13],.009,.007,mat.accent,"right-shoulder-tailoring",7);
   tube([-.18,sy(1.13),-.075],[-.145,sy(1.11),-.09],.008,.006,mat.accent,"left-sleeve-cuff",7);
   tube([.18,sy(1.13),-.075],[.145,sy(1.11),-.09],.008,.006,mat.accent,"right-sleeve-cuff",7);
   tube([-.052,sy(1.29),-.151],[-.035,sy(1.20),-.151],.004,.004,mat.accent,"left-lapel-stitch",6);
   tube([.052,sy(1.29),-.151],[.035,sy(1.20),-.151],.004,.004,mat.accent,"right-lapel-stitch",6);
 }
 // Lyan silhouette pass: clearer shoulder line, relaxed elbow shape and trouser structure.
 if(name==="Lyan"){
   for(const side of [-1,1]){
     ellipsoid([side*.155,sy(1.29),.012],[.073,sy(.065),.078],mat.jacket,"structured-blazer-shoulder",12,7);
     ellipsoid([side*.19,sy(1.12),-.052],[.052,sy(.055),.05],mat.jacket,"relaxed-elbow-contour",10,6);
     tube([side*.145,sy(.83),-.012],[side*.14,sy(.24),-.012],.004,.003,mat.accent,"outer-trouser-seam",6);
     tube([side*.09,sy(.22),-.046],[side*.09,sy(.18),-.046],.004,.003,mat.accent,"trouser-hem-detail",6);
   }
   ellipsoid([0,sy(.91),.008],[.19,sy(.075),.105],mat.pants,"clean-waist-silhouette",12,7);
 }
 // Lyan final blockout polish: clearer pocketed-hand pose, tailoring and accessory finish.
 if(name==="Lyan"){
   // Both hands remain outside the blazer in a neutral standing pose.
   // Fine seam piping and restrained shirt hardware.
   tube([-.145,sy(1.31),-.105],[-.115,sy(1.12),-.139],.005,.004,mat.accent,"left-front-blazer-seam");
   tube([.145,sy(1.31),-.105],[.115,sy(1.12),-.139],.005,.004,mat.accent,"right-front-blazer-seam");
   for(const y of [1.25,1.19,1.13])ellipsoid([0,sy(y),-.153],[.005,.005,.003],"#b9b8c2","shirt-button",7,4);
   // A small understated pin reinforces the school crest without changing its shield-and-cross motif.
   ellipsoid([-.15,sy(1.285),-.132],[.009,.009,.004],"#d5d0e2","crest-pin",8,5);
   // Glove back, knuckle ridges and thumb make the right-hand accessory read as a fitted glove.
   ellipsoid([.225,sy(.89),-.045],[.034,.027,.012],mat.glove,"glove-backplate",10,6);
   for(let i=0;i<3;i++){
     const x=.205+i*.018;
     tube([x,sy(.898),-.056],[x+.002,sy(.877),-.057],.004,.003,mat.accent,"glove-knuckle-stitch",6);
   }
   tube([.195,sy(.9),-.035],[.181,sy(.878),-.045],.012,.006,mat.glove,"glove-thumb",7);
   // Clean trouser fly, waist closure, pressed creases and shoe toe caps.
   tube([0,sy(.91),-.104],[0,sy(.76),-.07],.004,.003,mat.accent,"trouser-fly-seam",6);
   ellipsoid([0,sy(.925),-.105],[.009,.009,.004],"#a7a9b5","waist-button",8,5);
   for(const side of [-1,1]){
     tube([side*.09,sy(.72),-.052],[side*.09,sy(.25),-.052],.003,.002,"#30333f","pressed-trouser-crease",6);
     ellipsoid([side*.09,sy(.105),-.145],[.061,.026,.018],"#20232d","dress-shoe-toe-cap",10,6);
   }
   // Additional tapered crown wisps and side layers complete the messy medium-length haircut.
   tube([-.07,sy(1.70),.015],[-.13,sy(1.61),.09],.025,.006,mat.hair2,"left-crown-wisp",8);
   tube([.055,sy(1.705),.025],[.14,sy(1.62),.085],.023,.005,mat.hair,"right-crown-wisp",8);
   tube([-.145,sy(1.46),.07],[-.13,sy(1.31),.09],.026,.009,mat.hair2,"left-side-layer-tip",8);
   tube([.145,sy(1.48),.07],[.13,sy(1.33),.09],.026,.009,mat.hair,"right-side-layer-tip",8);
   // Keep the silhouette youthful and compact; these are detail surfaces, not bulk armor.
 }
 // Lyan Hair Design Pass 02: sculpted tapered clumps replace tube-like pass 01 strands.
 if(name==="Lyan"){
   const rear=[[[0,1.59,.105],[-.025,1.53,.16],[-.035,1.43,.17]],[[-.07,1.59,.13],[-.095,1.49,.17],[-.09,1.39,.16]],[[.07,1.59,.13],[.095,1.49,.17],[.09,1.39,.16]]];
   rear.forEach((p,i)=>hairLock(p.map(v=>[v[0],sy(v[1]),v[2]]),i===0?.048:.036,.025,i===1?mat.hair2:mat.hair,"hair-pass02-sculpted-rear-lock",12));
   const crown=[
     [[-.12,1.665,.02],[-.15,1.715,.055],[-.19,1.665,.105]],
     [[-.065,1.685,.005],[-.08,1.738,.035],[-.12,1.69,.095]],
     [[.005,1.695,.005],[.025,1.744,.035],[.065,1.69,.095]],
     [[.075,1.68,.015],[.12,1.72,.055],[.15,1.665,.105]],
     [[.125,1.65,.045],[.17,1.68,.08],[.18,1.625,.12]]
   ];
   crown.forEach((p,i)=>hairLock(p.map(v=>[v[0],sy(v[1]),v[2]]),.025,.014,i%2?mat.hair2:mat.hair,"hair-pass02-sculpted-crown-lock",10));
   const fringe=[
     [[-.14,1.68,-.075],[-.12,1.61,-.13],[-.105,1.49,-.15]],
     [[-.08,1.69,-.09],[-.06,1.62,-.145],[-.04,1.535,-.16]],
     [[-.015,1.69,-.085],[.012,1.625,-.145],[.03,1.555,-.16]],
     [[.06,1.68,-.07],[.09,1.61,-.125],[.11,1.535,-.145]]
   ];
   fringe.forEach((p,i)=>hairLock(p.map(v=>[v[0],sy(v[1]),v[2]]),i===0?.032:.026,.012,i===1?mat.hair2:mat.hair,"hair-pass02-sculpted-fringe",12));
   const side=[
     [[-.13,1.59,.035],[-.17,1.48,.075],[-.16,1.35,.105],[-.125,1.27,.115]],
     [[-.105,1.53,.085],[-.145,1.42,.12],[-.13,1.32,.13]],
     [[.13,1.59,.035],[.17,1.48,.075],[.155,1.36,.105],[.12,1.29,.115]],
     [[.105,1.53,.085],[.145,1.42,.12],[.13,1.33,.13]]
   ];
   side.forEach((p,i)=>hairLock(p.map(v=>[v[0],sy(v[1]),v[2]]),i%2?.021:.028,.012,i%2?mat.hair2:mat.hair,"hair-pass02-sculpted-side-lock",10));
   hairLock([[-.09,1.66,.115],[-.11,1.60,.14],[-.13,1.53,.15]].map(v=>[v[0],sy(v[1]),v[2]]),.008,.004,mat.hair2,"hair-pass02-strand-highlight",8);
   hairLock([[.055,1.67,.12],[.08,1.60,.145],[.105,1.54,.15]].map(v=>[v[0],sy(v[1]),v[2]]),.007,.003,mat.hair2,"hair-pass02-strand-highlight",8);
   // Pass 04: connect sculpted clumps with a continuous scalp base and clean hairline.
   ellipsoid([0,sy(1.535),.115],[.146,sy(.175),.082],mat.hair,"hair-pass04-rear-scalp-shell",24,14);
   ellipsoid([-.137,sy(1.555),.045],[.034,sy(.105),.048],mat.hair2,"hair-pass04-left-temple-bridge",16,10);
   ellipsoid([.137,sy(1.555),.045],[.034,sy(.105),.048],mat.hair,"hair-pass04-right-temple-bridge",16,10);
   const hairline=[[-.145,1.625,-.035],[-.12,1.66,-.082],[-.075,1.681,-.108],[-.025,1.688,-.119],[.03,1.686,-.116],[.085,1.672,-.096],[.13,1.64,-.055]];
   hairLock(hairline.map(v=>[v[0],sy(v[1]),v[2]]),.018,.009,mat.hair2,"hair-pass04-curved-hairline-bridge",12);
   hairLock([[-.145,1.59,.035],[-.165,1.51,.075],[-.15,1.43,.105]].map(v=>[v[0],sy(v[1]),v[2]]),.027,.018,mat.hair,"hair-pass04-left-temple-transition",12);
   hairLock([[.145,1.59,.035],[.165,1.51,.075],[.15,1.43,.105]].map(v=>[v[0],sy(v[1]),v[2]]),.027,.018,mat.hair2,"hair-pass04-right-temple-transition",12);
   // Pass 05: fine tapered accents, controlled asymmetry and separated tips.
   const accents=[
     [[-.125,1.68,-.105],[-.115,1.625,-.151],[-.095,1.555,-.166]],
     [[-.065,1.691,-.116],[-.05,1.635,-.158],[-.032,1.575,-.17]],
     [[.012,1.69,-.115],[.03,1.64,-.155],[.05,1.59,-.166]],
     [[.085,1.675,-.098],[.105,1.625,-.14],[.125,1.565,-.151]],
     [[-.155,1.55,.09],[-.17,1.46,.12],[-.158,1.37,.135]],
     [[-.112,1.49,.135],[-.13,1.405,.153],[-.115,1.335,.16]],
     [[.16,1.54,.09],[.175,1.45,.12],[.158,1.36,.135]],
     [[.112,1.48,.135],[.13,1.40,.153],[.112,1.33,.16]],
     [[-.07,1.70,.01],[-.105,1.745,.055],[-.155,1.72,.09]],
     [[.055,1.70,.025],[.095,1.738,.06],[.145,1.70,.10]]
   ];
   accents.forEach((p,i)=>hairLock(p.map(v=>[v[0],sy(v[1]),v[2]]),i<4?.007:.006,i<4?.0035:.003,i%3===0?mat.hair2:mat.hair,"hair-pass05-fine-tapered-accent",8));
   // Pass 06: curved directional locks unify the crown, fringe and side layers.
   const flow=[
     [[-.17,1.63,.035],[-.13,1.69,.005],[-.07,1.705,.015],[.005,1.69,.045]],
     [[-.105,1.68,.075],[-.055,1.72,.085],[.015,1.725,.09],[.09,1.685,.075]],
     [[.015,1.69,.11],[.075,1.71,.125],[.13,1.675,.12],[.17,1.63,.09]],
     [[-.16,1.61,-.045],[-.12,1.66,-.095],[-.06,1.675,-.115],[.005,1.655,-.13]],
     [[-.075,1.66,-.11],[-.025,1.68,-.125],[.035,1.655,-.14],[.085,1.615,-.135]],
     [[.08,1.64,-.09],[.12,1.65,-.07],[.145,1.615,-.025],[.15,1.565,.025]],
     [[-.15,1.55,.085],[-.17,1.49,.11],[-.16,1.42,.13],[-.13,1.36,.145]],
     [[.15,1.55,.085],[.17,1.49,.11],[.16,1.42,.13],[.13,1.36,.145]]
   ];
   flow.forEach((p,i)=>hairFlow(p.map(v=>[v[0],sy(v[1]),v[2]]),i<3?.012:.009,i<3?.006:.0045,i%2?mat.hair2:mat.hair,"hair-pass06-curved-flow-lock",6));
   // Pass 07: layered rear silhouette and nape locks, kept behind the face.
   const rearLayers=[
     [[-.145,1.58,.105],[-.17,1.49,.145],[-.165,1.39,.16],[-.135,1.30,.145]],
     [[-.105,1.55,.145],[-.13,1.46,.175],[-.12,1.36,.185],[-.09,1.29,.17]],
     [[-.045,1.55,.16],[-.065,1.45,.19],[-.055,1.35,.195],[-.025,1.29,.18]],
     [[.045,1.55,.16],[.065,1.45,.19],[.055,1.35,.195],[.025,1.29,.18]],
     [[.105,1.55,.145],[.13,1.46,.175],[.12,1.36,.185],[.09,1.29,.17]],
     [[.145,1.58,.105],[.17,1.49,.145],[.165,1.39,.16],[.135,1.30,.145]],
     [[-.16,1.48,.12],[-.19,1.40,.145],[-.18,1.32,.14]],
     [[.16,1.48,.12],[.19,1.40,.145],[.18,1.32,.14]]
   ];
   rearLayers.forEach((p,i)=>hairFlow(p.map(v=>[v[0],sy(v[1]),v[2]]),i<6?.016:.012,i<6?.008:.006,i%2?mat.hair2:mat.hair,"hair-pass07-rear-layer-lock",7));
 }
 // simple brow/nose/mouth details
 for(const x of [-.052,.052]){if(name==="Lyan"&&x<0)continue;tube([x-.019,sy(name==="Lyan"?1.582:1.575),-.105],[x+.018,sy(name==="Lyan"?1.586:1.578),-.105],name==="Lyan"?.007:.006,.005,mat.hair,"eyebrow",7)}
 if(name==="Lyan"){ellipsoid([-.073,sy(1.485),-.091],[.022,.009,.004],"#d99b91","subtle-left-cheek-tone",10,5);ellipsoid([.073,sy(1.485),-.091],[.022,.009,.004],"#d99b91","subtle-right-cheek-tone",10,5);tube([0,sy(1.535),-.094],[0,sy(1.493),-.12],.009,.008,mat.skin,"nose-bridge",12);ellipsoid([0,sy(1.49),-.123],[.011,.012,.009],mat.skin,"nose",14,9);tube([-.012,sy(1.454),-.108],[.012,sy(1.454),-.108],.003,.003,"#986875","small-neutral-mouth",7)}else if(name==="Sophie"){ellipsoid([-.073,sy(1.485),-.091],[.024,.01,.004],"#e9a6a4","soft-cheek-blush",10,5);ellipsoid([.073,sy(1.485),-.091],[.024,.01,.004],"#e9a6a4","soft-cheek-blush",10,5);ellipsoid([0,sy(1.49),-.111],[.009,.012,.008],mat.skin,"nose",8,5);tube([-.019,sy(1.455),-.105],[0,sy(1.448),-.108],.004,.004,"#a75d70","gentle-smile-left",7);tube([0,sy(1.448),-.108],[.019,sy(1.455),-.105],.004,.004,"#a75d70","gentle-smile-right",7)}else{ellipsoid([0,sy(1.49),-.111],[.009,.012,.008],mat.skin,"nose",8,5);tube([-.018,sy(1.455),-.105],[.018,sy(1.455),-.105],.004,.004,"#9b5965","mouth",6)}
 // shoulder / torso accessories and collar accents
 for(const x of [-.075,.075])tube([x,sy(1.34),-.105],[x*.65,sy(1.27),-.13],.018,.008,mat.accent,"collar",7);
 // Lyan final blockout refinement: clearer anime face, articulated hands and finished tailoring.
 if(name==="Lyan"){
   // Make the one visible gray eye read clearly beneath the asymmetric fringe.
   tube([.024,sy(1.563),-.108],[.051,sy(1.568),-.116],.006,.005,mat.hair,"visible-eye-upper-lid",8);
   tube([.051,sy(1.568),-.116],[.078,sy(1.558),-.108],.005,.004,mat.hair,"visible-eye-upper-lid",8);
   tube([.027,sy(1.508),-.107],[.051,sy(1.503),-.112],.0035,.003,mat.hair2,"visible-eye-lower-lid",7);
   ellipsoid([.051,sy(1.538),-.119],[.017,.026,.005],"#8993a7","visible-eye-iris-rim",10,6);
   ellipsoid([.044,sy(1.55),-.124],[.005,.008,.003],"#ffffff","visible-eye-main-highlight",8,5);
   ellipsoid([.06,sy(1.53),-.123],[.0025,.004,.002],"#dce3f5","visible-eye-small-highlight",7,4);
   // Add separated tapered locks so the messy medium cut has a layered silhouette.
   tube([-.075,sy(1.695),.045],[-.115,sy(1.625),.12],.029,.006,mat.hair,"left-crown-layered-tip",9);
   tube([.02,sy(1.704),.045],[.085,sy(1.64),.13],.026,.005,mat.hair2,"center-crown-layered-tip",9);
   tube([-.16,sy(1.52),.045],[-.145,sy(1.37),.105],.031,.01,mat.hair,"left-side-tapered-lock",9);
   tube([.15,sy(1.52),.045],[.135,sy(1.36),.105],.029,.009,mat.hair2,"right-side-tapered-lock",9);
   // Natural visible left fingers and a more clearly separated gloved right hand.
   for(let i=0;i<4;i++){
     const x=-.249+i*.016;
     const len=[.052,.061,.058,.047][i];
     tube([x,sy(.873),-.026],[x-.003,sy(.873-len),-.031],.009,.006,mat.skin,"left-hand-finger",7);
     ellipsoid([x,sy(.873-len),-.031],[.006,.008,.006],mat.skin,"left-hand-fingertip",7,5);
   }
   tube([-.194,sy(.884),-.025],[-.178,sy(.85),-.04],.011,.007,mat.skin,"left-hand-thumb",7);
   for(let i=0;i<4;i++){
     const x=.198+i*.018;
     const len=[.047,.057,.054,.044][i];
     tube([x,sy(.873),-.047],[x+.002,sy(.873-len),-.05],.01,.006,mat.glove,"glove-finger-finish",7);
     tube([x-.005,sy(.86),-.056],[x+.005,sy(.858),-.056],.003,.003,mat.accent,"glove-finger-seam",6);
   }
   // Refined blazer structure: shoulder seam, cuff tabs and front closure.
   tube([-.17,sy(1.335),-.09],[-.12,sy(1.365),-.115],.006,.004,mat.accent,"left-shoulder-seam-finish",7);
   tube([.17,sy(1.335),-.09],[.12,sy(1.365),-.115],.006,.004,mat.accent,"right-shoulder-seam-finish",7);
   for(const side of [-1,1]){
     ellipsoid([side*.145,sy(1.105),-.098],[.009,.009,.005],"#c3c0ce","blazer-cuff-button",8,5);
     tube([side*.11,sy(1.02),-.115],[side*.11,sy(.985),-.115],.004,.003,mat.accent,"blazer-front-edge-stitch",6);
   }
   // Preserve the established neutral stance; the hands stay outside all pockets.
 }
 // Replace Lyan's separate face and neck primitives with one watertight smooth-union surface.
 if(name==="Lyan"){
   const keepFaces=[],keepMaterials=[],keepGroups=[];
   for(let i=0;i<faces.length;i++)if(faceGroups[i]!=="face"&&faceGroups[i]!=="neck"){keepFaces.push(faces[i]);keepMaterials.push(faceMaterials[i]);keepGroups.push(faceGroups[i])}
   faces.splice(0,faces.length,...keepFaces);faceMaterials.splice(0,faceMaterials.length,...keepMaterials);faceGroups.splice(0,faceGroups.length,...keepGroups);
   const organic=buildOrganicFullBody({step:.045}),offset=vertices.length;
   vertices.push(...organic.vertices);
   for(const face of organic.faces){faces.push(face.map(i=>i+offset));faceMaterials.push(mat.skin);faceGroups.push(organic.group)}
 }
 // Rig hierarchy: pelvis/root, spine, neck/head, arms, legs
 const bones=[
 {name:"Root",parent:-1,head:[0,sy(.78),0],tail:[0,sy(1.02),0]},
 {name:"Spine",parent:0,head:[0,sy(1.02),0],tail:[0,sy(1.3),0]},
 {name:"Neck",parent:1,head:[0,sy(1.3),0],tail:[0,sy(1.42),0]},
 {name:"Head",parent:2,head:[0,sy(1.42),0],tail:[0,sy(1.66),0]},
 {name:"Arm.L",parent:1,head:[-.15,sy(1.31),0],tail:[-.205,sy(1.12),.015]},
 {name:"Arm.R",parent:1,head:[.15,sy(1.31),0],tail:[.205,sy(1.12),.015]},
 {name:"Forearm.L",parent:4,head:[-.205,sy(1.12),.015],tail:[-.225,sy(.91),-.012]},
 {name:"Forearm.R",parent:5,head:[.205,sy(1.12),.015],tail:[.225,sy(.91),-.012]},
 {name:"Leg.L",parent:0,head:[-.085,sy(.85),0],tail:[-.09,sy(.18),0]},
 {name:"Leg.R",parent:0,head:[.085,sy(.85),0],tail:[.09,sy(.18),0]}
 ];
 const weights=vertices.map(v=>{const ds=bones.map(b=>{const ab=b.tail.map((x,k)=>x-b.head[k]),av=v.map((x,k)=>x-b.head[k]),t=Math.max(0,Math.min(1,av.reduce((s,x,k)=>s+x*ab[k],0)/(ab.reduce((s,x)=>s+x*x,0)||1))),d=Math.hypot(...v.map((x,k)=>x-(b.head[k]+ab[k]*t)));return d}),raw=ds.map(d=>1/Math.max(.07,d)**3),order=raw.map((w,b)=>({bone:b,weight:w})).sort((a,b)=>b.weight-a.weight).slice(0,4),sum=order.reduce((s,x)=>s+x.weight,0);return order.map(x=>({bone:x.bone,weight:x.weight/sum}))});
 return {name:name+" — TWOR Character",vertices,faces,faceMaterials,faceGroups,faceUVs:faces.map(face=>face.map((_,i)=>{const angle=2*Math.PI*i/face.length;return [.5+.5*Math.cos(angle),.5+.5*Math.sin(angle)]})),color:mat.jacket,material:{name:"Character Base",color:mat.jacket,roughness:.72,metallic:0},materialSlots:Object.entries(mat).map(([key,color])=>({name:key,color,roughness:.7,metallic:0})),character:{name,height:PRESETS[name].height,preset:PRESETS[name],generator:"twor-procedural-stylized-02",designRevision:name==="Lyan"?"lyan-hair-design-pass-07":name==="Sophie"?"sophie-design-pass-01":"base-blockout",appearance:name==="Lyan"?{hair:"layered purple-black messy medium cut with sculpted elliptical locks, curved crown flow, layered rear silhouette and nape locks, tapered clumps, asymmetric fringe covering viewer-left eye and uneven side locks",eyes:"dark gray, larger anime-style visible right eye; left eye concealed by fringe",face:"higher-density smooth oval face mesh, softened cheek-to-jaw transition, refined nose bridge, asymmetric eye framing and small neutral mouth",clothingDetails:"finished blazer seams, shield-and-cross crest pin, shirt placket and buttons, refined cuffs, tailored trousers and polished dark shoes",expression:"quiet neutral/tired",outfit:"black blazer with light piping, white shirt, loose black tie, black trousers and dark dress shoes",accessories:"shield-and-cross chest emblem with subtle pin, right Leon-Kennedy-inspired fitted black glove with knuckle stitching",pose:"natural neutral standing pose, relaxed shoulders, arms hanging at the sides with slightly bent elbows, both hands visible outside all pockets",meshFinish:"single connected smooth-implicit skin surface spanning torso, neck, head, both arms and both legs; Sculpt Studio pass 13 adds Lyan-only anatomical silhouette refinement and volume-preserving organic polish; jacket, sleeves, trousers, shoes and hair remain separate clothing/accessory shells"}:name==="Sophie"?{hair:"long flowing golden-blonde hair with soft layered waves, side-swept bangs and purple bow",eyes:"large bright blue anime eyes with soft upper lashes and highlights",face:"gentle cheeks, subtle blush and warm closed-mouth smile",clothingDetails:"dark school vest, white sleeves, burgundy uniform bow, tailored hem and small buttons",expression:"warm, kind and cheerful deredere",outfit:"black school vest, white shirt and sleeves, burgundy bow, black pleated skirt, dark socks and shoes",accessories:"distinct purple hair bow",pose:"soft relaxed posture"}:undefined},rig:{bones,restBones:structuredClone(bones),restVertices:vertices.map(v=>[...v]),weights}};
}
export const characterNames=Object.keys(PRESETS);
export function createCharacter(name){if(!PRESETS[name])throw new Error("Personagem desconhecido: "+name);return createBuilder(name)}
export function createAllCharacters(){return characterNames.map(createCharacter)}
