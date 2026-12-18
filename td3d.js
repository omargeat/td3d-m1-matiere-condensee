/* TD3D M1 Matière condensée : visionneuse des figures 3D du TD (UE3, partie cristallographie).
   Reprend la visionneuse du TD de L2 (canvas 2D, aucune bibliothèque externe) et lui ajoute ce que demandent ces figures :
   plans et faces translucides, flèches nommées (a, b, c ; kx, ky, kz), points de haute symétrie, éléments à montrer sur un bouton,
   et la construction d'Ewald calculée en direct (rotation du cristal).
   Mode « exercice » : la page ne donne aucune réponse (ni indices de Miller, ni coordonnées). */
(function(){
'use strict';
var ALL=window.TD3D_FIGURES||[];

function viewer(S){
var VIEWS={free:{n:S.libre[0],up:S.libre[1]}}; (S.vues||[]).forEach(function(v){VIEWS[v[0]]={n:v[2],up:v[3],nom:v[1]};});
var on={}; if(S.choix) on[S.choix[1][0][1]]=true;
var state={view:S.vue0||'free',persp:!S.vue0,zoom:1,phi:0,play:false};
var DIST=5;

/* ---------- Construction de la page ---------- */
document.title='TD3D M1 · '+S.titre;
function h(tag,attrs,html){var e=document.createElement(tag); for(var k in attrs) e.setAttribute(k,attrs[k]); if(html!=null) e.innerHTML=html; return e;}
var app=h('div',{'class':'app'});
var header=h('header',{},'<a class="back" href="index.html">← Retour au menu</a><i class="hbreak"></i><h1></h1><p class="sub"></p>');
header.querySelector('h1').textContent=S.titre; header.querySelector('.sub').textContent=S.chapitre;
var stage=h('div',{'class':'stage'},'<canvas aria-label="Figure en trois dimensions"></canvas><div class="labels"></div><div class="legend" hidden></div><div class="caption"></div>');
if(S.dyn==='ewald') stage.appendChild(h('div',{'class':'faisceau'},'Direction du faisceau incident<i></i>'));
var canvas=stage.querySelector('canvas'), ctx=canvas.getContext('2d'), labelsEl=stage.querySelector('.labels'), captionEl=stage.querySelector('.caption');
var especes=Object.keys(S.especes);
var html='';
if(S.choix) html+='<div class="row"><span>'+S.choix[0]+'</span><div class="seg" id="choix">'+S.choix[1].map(function(c){return '<button data-grp="'+c[1]+'">'+c[0]+'</button>';}).join('')+'</div></div>';
html+='<div class="row"><span>Vue</span><div class="seg" id="views"><button data-view="free">3D</button>'+
  (S.vues||[]).map(function(v){return '<button class="'+(/^[\[\d-]/.test(v[1])?'idx':'')+'" data-view="'+v[0]+'">'+v[1]+'</button>';}).join('')+'</div></div>';
html+='<div class="row"><span>Afficher</span><div class="opts" id="opts"><button id="o-persp">Perspective</button>'+
  (S.options||[]).map(function(o){return '<button data-opt="'+o[1]+'">'+o[0]+'</button>';}).join('')+'</div></div>';
if(S.dyn==='ewald') html+='<div class="row"><span>Cristal</span><div class="tourne"><button id="o-play" aria-label="Faire tourner le cristal">▶</button>'+
  '<input id="o-phi" type="range" min="0" max="360" step="0.5" value="0" aria-label="Angle de rotation du cristal"><output id="o-deg">0°</output></div></div>';
html+='<p class="help">'+(S.aide?S.aide+' ':'')+'Glisser pour tourner, molette ou pincement pour zoomer, pivoter deux doigts pour tourner dans le plan de l\'écran. Les boutons de vue alignent la figure, sans perspective.</p>';
var panel=h('section',{'class':'panel','aria-label':'Commandes'},html);
app.appendChild(header); app.appendChild(stage); app.appendChild(panel); document.body.appendChild(app);

/* ---------- Vecteurs, quaternions ---------- */
function sub(a,b){return [a[0]-b[0],a[1]-b[1],a[2]-b[2]];}
function add(a,b){return [a[0]+b[0],a[1]+b[1],a[2]+b[2]];}
function dot(a,b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
function cross(a,b){return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];}
function len(a){return Math.sqrt(dot(a,a));}
function norm(a){var l=len(a);return [a[0]/l,a[1]/l,a[2]/l];}
function lerp(a,b,t){return [a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t];}
function qMul(a,b){return [a[3]*b[0]+a[0]*b[3]+a[1]*b[2]-a[2]*b[1], a[3]*b[1]-a[0]*b[2]+a[1]*b[3]+a[2]*b[0],
  a[3]*b[2]+a[0]*b[1]-a[1]*b[0]+a[2]*b[3], a[3]*b[3]-a[0]*b[0]-a[1]*b[1]-a[2]*b[2]];}
function qNorm(q){var l=Math.sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]);return [q[0]/l,q[1]/l,q[2]/l,q[3]/l];}
function qSlerp(a,b,t){var c=a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3]; if(c<0){b=[-b[0],-b[1],-b[2],-b[3]];c=-c;}
  if(c>.9995) return qNorm([a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t,a[3]+(b[3]-a[3])*t]);
  var th=Math.acos(c), s=Math.sin(th), u=Math.sin((1-t)*th)/s, v=Math.sin(t*th)/s;
  return [a[0]*u+b[0]*v,a[1]*u+b[1]*v,a[2]*u+b[2]*v,a[3]*u+b[3]*v];}
function mFromQ(q){var x=q[0],y=q[1],z=q[2],w=q[3];
  return [1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w), 2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w), 2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)];}
function qFromM(m){var t=m[0]+m[4]+m[8],s;
  if(t>0){s=Math.sqrt(t+1)*2;return [(m[7]-m[5])/s,(m[2]-m[6])/s,(m[3]-m[1])/s,s/4];}
  if(m[0]>m[4]&&m[0]>m[8]){s=Math.sqrt(1+m[0]-m[4]-m[8])*2;return [s/4,(m[1]+m[3])/s,(m[2]+m[6])/s,(m[7]-m[5])/s];}
  if(m[4]>m[8]){s=Math.sqrt(1+m[4]-m[0]-m[8])*2;return [(m[1]+m[3])/s,s/4,(m[5]+m[7])/s,(m[2]-m[6])/s];}
  s=Math.sqrt(1+m[8]-m[0]-m[4])*2;return [(m[2]+m[6])/s,(m[5]+m[7])/s,s/4,(m[3]-m[1])/s];}
function quatFor(view){var v=VIEWS[view], n=norm(v.n), up=v.up, k=dot(up,n);
  up=norm([up[0]-n[0]*k,up[1]-n[1]*k,up[2]-n[2]*k]); var r=cross(up,n);
  return qNorm(qFromM([r[0],r[1],r[2],up[0],up[1],up[2],n[0],n[1],n[2]]));}

/* ---------- Construction d'Ewald (exercice 4.3) : réseau réciproque hexagonal tourné de phi autour de c* passant par I ---------- */
var memo={};   // nœuds déjà vus de chaque côté de la sphère, et instant de leur dernier passage
function ewald(){var E=S.ewald, R=E.R, C=[-R,0,0], c=Math.cos(state.phi*Math.PI/180), s=Math.sin(state.phi*Math.PI/180), now=performance.now();
  var rot=function(p){return [c*p[0]-s*p[1],s*p[0]+c*p[1],p[2]];};
  var G={atomes:[],traits:[],faces:[],fleches:[],points:[],anneaux:[],rayons:[],spheres:[[C[0],C[1],C[2],R,'a3d']]};
  var n=Math.ceil(E.rayon*1.2);
  [0,1,-1].forEach(function(l){ for(var hh=-n;hh<=n;hh++) for(var k=-n;k<=n;k++){
    var p0=[hh+k/2,k*Math.sqrt(3)/2,0]; if(len(p0)>E.rayon) continue;
    var p=rot(p0); p[2]=l*E.cs;
    var sp='origine';
    if(hh||k||l){ // un nœud s'allume quand il traverse la sphère (ou la touche), et le reste un instant pour qu'on le voie
      var key=hh+','+k+','+l, d=len(sub(p,C))-R, m=memo[key];
      if(!m) m=memo[key]={d:d,t:-1e9};
      if((l===0||on.a3d)&&(Math.abs(d)<E.tol||(m.d*d<0&&Math.abs(m.d-d)<1))){m.t=now; m.u=norm(sub(p,C));}   // direction diffractée au moment du passage
      m.d=d; sp=now-m.t<900?'allume':(l?'noeud2':'noeud');
      if(sp==='allume'&&m.u){var u=m.u; G.rayons.push({a:C,b:[C[0]+u[0]*R*1.3,C[1]+u[1]*R*1.3,C[2]+u[2]*R*1.3],al:1-(now-m.t)/900});}}
    G.atomes.push([sp,p[0],p[1],p[2],l?'a3d':null]);}});
  if(now-lastLit()<900) requestAnimationFrame(function(){build(); draw();});   // laisse s'éteindre les nœuds allumés
  for(var i=0;i<96;i++){var t0=i/96*2*Math.PI, t1=(i+1)/96*2*Math.PI;   // le cercle de l'annexe
    G.traits.push([C[0]+R*Math.cos(t0),R*Math.sin(t0),0,C[0]+R*Math.cos(t1),R*Math.sin(t1),0,'cercle']);}
  var A=rot([1,0,0]), B=rot([.5,Math.sqrt(3)/2,0]);
  G.fleches.push([0,0,0,A[0],A[1],0,'A*'],[0,0,0,B[0],B[1],0,'B*']);
  G.fleches.push([C[0]-R-2.4,0,0,C[0]-R-.5,0,0,'faisceau','a3d']);   // faisceau incident (en vue de dessus : légende de l'annexe, à gauche)
  E.entoures.forEach(function(e){var p=rot([e[0]+e[1]/2,e[1]*Math.sqrt(3)/2,0]); G.anneaux.push(p);});   // les deux nœuds entourés sur l'annexe
  G.points.push([0,0,0,'I']);
  [[.22,0,0],[0,.22,0],[0,0,.22]].forEach(function(e){G.traits.push([C[0]-e[0],C[1]-e[1],C[2]-e[2],C[0]+e[0],C[1]+e[1],C[2]+e[2],'croix']);});   // position du cristal
  return G;}
function lastLit(){var t=-1e9; for(var k in memo) if(memo[k].t>t) t=memo[k].t; return t;}

/* ---------- Géométrie : la fiche (ou la construction calculée), centrée une fois pour toutes ---------- */
function vis1(g){return g.charAt(0)==='!'?!on[g.slice(1)]:!!on[g];}
function vis(g){return !g||g.split('&').every(vis1);}
var O=null, FIT=1, scene, axisEls=(S.axes||[]).map(function(x,i){var el=h('div',{'class':'axis'}); el.textContent='xyz'[i]; return labelsEl.appendChild(el);});
var labelPool=[];
function label(i,cls){var el=labelPool[i]; if(!el){el=labelPool[i]=labelsEl.appendChild(h('div',{}));} el.className=cls; el.hidden=false; return el;}
function build(){
  var G=S.dyn==='ewald'?ewald():S;
  if(S.recadre) O=null;
  if(!O){ // centre et taille de la vue : calculés sur tout ce que la fiche peut montrer, pour que rien ne saute quand on ajoute un élément
    var lo=[1e9,1e9,1e9], hi=[-1e9,-1e9,-1e9];
    function borne(p,r){r=r||0; for(var i=0;i<3;i++){lo[i]=Math.min(lo[i],p[i]-r); hi[i]=Math.max(hi[i],p[i]+r);}}
    var V_=S.recadre?vis:function(){return true;};   // fiche « recadre » : la vue suit ce qui est affiché
    var gA=G.atomes.filter(function(a){return V_(a[4]);}), gT=G.traits.filter(function(t){return V_(t[7]);}),
        gF=(G.faces||[]).filter(function(f){return V_(f[3]);}), gL=(G.fleches||[]).filter(function(f){return V_(f[7]);});
    gA.forEach(function(a){borne([a[1],a[2],a[3]]);}); gT.forEach(function(t){borne(t.slice(0,3)); borne(t.slice(3,6));});
    gF.forEach(function(f){f[0].forEach(function(p){borne(p);});}); gL.forEach(function(t){borne(t.slice(0,3)); borne(t.slice(3,6));});
    if(S.dyn==='ewald'){O=[-S.ewald.R*.55,0,0];}
    else if(S.centre) O=S.centre.slice();
    else O=[(lo[0]+hi[0])/2,(lo[1]+hi[1])/2,(lo[2]+hi[2])/2];
    var Rg=0, rmax=0; function far(p){Rg=Math.max(Rg,len(sub(p,O)));}
    gA.forEach(function(a){far([a[1],a[2],a[3]]); rmax=Math.max(rmax,S.especes[a[0]].r);});
    gT.forEach(function(t){far(t.slice(0,3)); far(t.slice(3,6));}); gF.forEach(function(f){f[0].forEach(far);});
    gL.forEach(function(t){far(t.slice(0,3)); far(t.slice(3,6));});
    if(S.dyn==='ewald') Rg=S.ewald.R*1.45;
    FIT=(Rg+rmax+(S.axes?.3:.12))*1.04;
  }
  var atoms=G.atomes.filter(function(a){return vis(a[4]);}).map(function(a){return {sp:a[0],p:sub([a[1],a[2],a[3]],O),r:S.especes[a[0]].r};});
  var traits=G.traits.filter(function(t){return vis(t[7]);}).map(function(t){var A=sub(t.slice(0,3),O), B=sub(t.slice(3,6),O), d=sub(B,A), L=len(d), on_=[];
    atoms.forEach(function(a){var w=sub(a.p,A), u=dot(w,d)/(L*L); if(u<-1e-4||u>1+1e-4) return;
      if(len(sub(w,[d[0]*u,d[1]*u,d[2]*u]))<2e-3) on_.push({t:u,r:a.r/L});});
    return {a:A,b:B,L:L,on:on_,k:t[6]};});
  var faces=(G.faces||[]).filter(function(f){return vis(f[3]);}).map(function(f){return {p:f[0].map(function(p){return sub(p,O);}),t:f[1],al:f[2]};});
  var fleches=(G.fleches||[]).filter(function(f){return vis(f[7]);}).map(function(f){return {a:sub(f.slice(0,3),O),b:sub(f.slice(3,6),O),nom:f[6]};});
  var points=(G.points||[]).filter(function(p){return vis(p[4]);}).map(function(p){return {p:sub(p.slice(0,3),O),nom:p[3]};});
  var anneaux=(G.anneaux||[]).map(function(p){return sub(p,O);});
  var rayons=(G.rayons||[]).map(function(r){return {a:sub(r.a,O),b:sub(r.b,O),al:r.al};});
  var spheres=(G.spheres||[]).filter(function(s){return vis(s[4]);}).map(function(s){return {c:sub(s.slice(0,3),O),r:s[3]};});
  var axes=(S.axes||[]).map(function(x,i){var v=[x[3],x[4],x[5]], u=norm(v), s=sub([x[0]+v[0],x[1]+v[1],x[2]+v[2]],O);
    var at=atoms.filter(function(a){return len(sub(a.p,s))<2e-3;})[0];
    return {s:s,e:[s[0]+u[0]*.3,s[1]+u[1]*.3,s[2]+u[2]*.3],r:at?at.r:0,el:axisEls[i]};});
  scene={rayons:rayons,anneaux:anneaux,atoms:atoms,traits:traits,faces:faces,fleches:fleches,points:points,spheres:spheres,axes:axes};
}
build();

/* ---------- Couleurs du thème ---------- */
var col={};
function css(n){return getComputedStyle(stage).getPropertyValue(n).trim();}
function rgb(hx){hx=hx.replace('#','');return [parseInt(hx.substr(0,2),16),parseInt(hx.substr(2,2),16),parseInt(hx.substr(4,2),16)];}
function mix(c,t,k){return 'rgb('+c.map(function(v,i){return Math.round(v+(t[i]-v)*k);}).join(',')+')';}
function applyTheme(){especes.forEach(function(sp){var c=rgb(css('--'+S.especes[sp].teinte));
    col[sp]={hi:mix(c,[255,255,255],.62),mid:mix(c,[0,0,0],0),lo:mix(c,[0,0,0],.38),rim:mix(c,[0,0,0],.55)};});
  ['plan-bleu','plan-vert','plan-jaune','plan-rose','pzb','mediateur'].forEach(function(t){var c=rgb(css('--'+t)); col[t]={f:c,s:mix(c,[0,0,0],.45)};});
  col.maille=css('--edge'); col.fin=css('--edge'); col.liaison=css('--bond'); col.maille2=css('--poly'); col.tiret=css('--edge'); col.tiret2=css('--mediateur-ink');
  col.cercle=css('--cercle'); col.croix=css('--cercle'); col.rayon=css('--allume'); col.fleche=css('--fleche'); draw();}

/* ---------- Projection : orthographique exacte, ou perspective en vue libre ---------- */
var q=quatFor(state.view), W=1, H=1, dpr=1, anim=null;
function projector(){var M=mFromQ(q), pers=state.view==='free'&&state.persp, s=Math.min(W,H)/2/FIT*state.zoom, cx=W/2, cy=H/2;
  return function(p){var z=M[6]*p[0]+M[7]*p[1]+M[8]*p[2], f=(pers?DIST*FIT/(DIST*FIT-z):1)*s;
    return {x:cx+(M[0]*p[0]+M[1]*p[1]+M[2]*p[2])*f, y:cy-(M[3]*p[0]+M[4]*p[1]+M[5]*p[2])*f, z:z, f:f};};}

// un point de l'écran est-il dans le polygone projeté ?
function inPoly(x,y,P){var c=false; for(var i=0,j=P.length-1;i<P.length;j=i++){
  if(((P[i].y>y)!==(P[j].y>y))&&(x<(P[j].x-P[i].x)*(y-P[i].y)/(P[j].y-P[i].y)+P[i].x)) c=!c;} return c;}

function render(){
  ctx.setTransform(dpr,0,0,dpr,0,0); ctx.clearRect(0,0,W,H);
  var proj=projector(), items=[], sc=scene, nl=0;
  function seg(a,b,t0,t1,L,kind){ if((t1-t0)*L<1e-3) return null; var n=Math.max(1,Math.ceil((t1-t0)*L/.12)), last=null;
    for(var i=0;i<n;i++){var A=proj(lerp(a,b,t0+(t1-t0)*i/n)), B=proj(lerp(a,b,t0+(t1-t0)*(i+1)/n));
      last={k:kind,A:A,B:B,x:(A.x+B.x)/2,y:(A.y+B.y)/2,z:(A.z+B.z)/2}; items.push(last);} return last;}
  sc.atoms.forEach(function(at){var s=proj(at.p); items.push({k:'atom',sp:at.sp,x:s.x,y:s.y,z:s.z,r:at.r*s.f});});
  sc.traits.forEach(function(e){var cuts=e.on.map(function(o){return [o.t-o.r,o.t+o.r];}).sort(function(a,b){return a[0]-b[0];}), t=0;
    cuts.concat([[1,1]]).forEach(function(c){ if(c[0]>t+1e-3) seg(e.a,e.b,t,Math.min(1,c[0]),e.L,e.k); t=Math.max(t,c[1]);});});
  sc.axes.forEach(function(ax){var it=seg(ax.s,ax.e,ax.r/.3,1,.3,'maille'); if(it) it.arrow='maille';});
  sc.fleches.forEach(function(f){var d=sub(f.b,f.a), L=len(d), it=seg(f.a,f.b,0,1,L,'fleche'); if(it) it.arrow='fleche';
    var e=proj(f.b), a=proj(f.a), dx=e.x-a.x, dy=e.y-a.y, l=Math.hypot(dx,dy)||1;
    if(f.nom==='faisceau') return;
    var el=label(nl++,'nom'); el.innerHTML=f.nom.replace('*','<sup>*</sup>').replace(/^k([xyz])$/,'k<sub>$1</sub>');
    el.style.left=(e.x+dx/l*16)+'px'; el.style.top=(e.y+dy/l*16)+'px';});
  sc.anneaux.forEach(function(p){var s=proj(p); items.push({k:'anneau',x:s.x,y:s.y,z:s.z+1e-3,r:.3*s.f});});
  sc.points.forEach(function(p){var s=proj(p.p); items.push({k:'point',x:s.x,y:s.y,z:s.z+1e-3});
    var el=label(nl++,'pt'); el.textContent=p.nom; el.style.left=(s.x+9)+'px'; el.style.top=(s.y-10)+'px';});
  for(var i=nl;i<labelPool.length;i++) labelPool[i].hidden=true;

  // faces : chaque objet est dessiné juste avant la première face (de la plus lointaine à la plus proche) qui le cache
  var faces=sc.faces.map(function(f){var P=f.p.map(proj), zc=0; P.forEach(function(p){zc+=p.z;}); zc/=P.length;
    var A=P[0], B=P[1], C=P[2], n=cross([B.x-A.x,B.y-A.y,B.z-A.z],[C.x-A.x,C.y-A.y,C.z-A.z]);
    return {P:P,z:zc,f:f,depth:Math.abs(n[2])<1e-9?null:function(x,y){return A.z-(n[0]*(x-A.x)+n[1]*(y-A.y))/n[2];}};});
  faces.sort(function(a,b){return a.z-b.z;});
  var eps=FIT*2e-3;
  items.forEach(function(it){it.first=faces.length;
    for(var i=0;i<faces.length;i++){var F=faces[i]; if(F.depth&&inPoly(it.x,it.y,F.P)&&F.depth(it.x,it.y)>it.z+eps){it.first=i;break;}}});
  items.sort(function(a,b){return a.first-b.first||a.z-b.z;});

  // sphère d'Ewald : silhouette en fond
  sc.spheres.forEach(function(s){var c=proj(s.c); ctx.beginPath(); ctx.arc(c.x,c.y,s.r*c.f,0,6.2832);
    ctx.globalAlpha=.07; ctx.fillStyle=col.cercle; ctx.fill(); ctx.globalAlpha=.45; ctx.lineWidth=1; ctx.strokeStyle=col.cercle; ctx.stroke(); ctx.globalAlpha=1;});
  var k=0;
  for(var fi=0;fi<=faces.length;fi++){
    while(k<items.length&&items[k].first===fi) drawItem(items[k++]);   // (first===fi : caché d'abord par la face fi)
    if(fi<faces.length) drawFace(faces[fi]);
  }
  function drawFace(F){var c=col[F.f.t]; ctx.beginPath(); F.P.forEach(function(p,i){if(i) ctx.lineTo(p.x,p.y); else ctx.moveTo(p.x,p.y);}); ctx.closePath();
    ctx.fillStyle='rgba('+c.f.join(',')+','+F.f.al+')'; ctx.fill();
    if(F.f.al>.3){ctx.lineWidth=1; ctx.strokeStyle=c.s; ctx.globalAlpha=.8; ctx.stroke(); ctx.globalAlpha=1;}}
  function drawItem(it){
    if(it.k==='atom'){var c=col[it.sp], g=ctx.createRadialGradient(it.x-it.r*.35,it.y-it.r*.4,it.r*.05,it.x,it.y,it.r);
      g.addColorStop(0,c.hi); g.addColorStop(.55,c.mid); g.addColorStop(1,c.lo);
      ctx.beginPath(); ctx.arc(it.x,it.y,it.r,0,6.2832); ctx.fillStyle=g; ctx.fill();
      ctx.lineWidth=.8; ctx.strokeStyle=c.rim; ctx.stroke(); return;}
    if(it.k==='anneau'){ctx.beginPath(); ctx.arc(it.x,it.y,it.r,0,6.2832); ctx.lineWidth=1.2; ctx.strokeStyle=col.cercle; ctx.stroke(); return;}
    if(it.k==='point'){ctx.beginPath(); ctx.arc(it.x,it.y,3.4,0,6.2832); ctx.fillStyle=css('--surface'); ctx.fill(); ctx.lineWidth=1.3; ctx.strokeStyle=col.maille; ctx.stroke(); return;}
    ctx.beginPath(); ctx.moveTo(it.A.x,it.A.y); ctx.lineTo(it.B.x,it.B.y);
    ctx.lineWidth=it.k==='liaison'?Math.max(1.5,.02*(it.A.f+it.B.f)/2):it.k==='fleche'?3:it.k==='maille2'?2.6:it.k==='fin'?.8:it.k==='cercle'?1.6:it.k==='croix'?1.4:it.k==='tiret2'?2:1.3;
    ctx.globalAlpha=it.k==='fin'?.45:it.k==='croix'?.5:1; ctx.strokeStyle=col[it.k]; ctx.lineCap=it.k==='liaison'?'butt':'round';
    if(it.k==='tiret'||it.k==='tiret2'){ctx.setLineDash([5,4]); ctx.lineCap='butt';}
    ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha=1;
    if(it.arrow){var dx=it.B.x-it.A.x, dy=it.B.y-it.A.y, L=Math.hypot(dx,dy), w=it.arrow==='fleche'?1.8:1; if(L>.5){dx/=L;dy/=L;
      ctx.beginPath(); ctx.moveTo(it.B.x+dx*7*w,it.B.y+dy*7*w); ctx.lineTo(it.B.x-dy*3.4*w,it.B.y+dx*3.4*w); ctx.lineTo(it.B.x+dy*3.4*w,it.B.y-dx*3.4*w);
      ctx.closePath(); ctx.fillStyle=col[it.arrow]; ctx.fill();}}
  }
  sc.rayons.forEach(function(r){var a=proj(r.a), b=proj(r.b), dx=b.x-a.x, dy=b.y-a.y, L=Math.hypot(dx,dy); if(L<1) return; dx/=L; dy/=L;   // faisceaux diffractés
    ctx.globalAlpha=Math.max(0,Math.min(1,r.al*1.4)); ctx.strokeStyle=ctx.fillStyle=col.rayon; ctx.lineWidth=2.2; ctx.lineCap='round';
    ctx.beginPath(); ctx.moveTo(a.x,a.y); ctx.lineTo(b.x,b.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(b.x+dx*11,b.y+dy*11); ctx.lineTo(b.x-dy*5,b.y+dx*5); ctx.lineTo(b.x+dy*5,b.y-dx*5); ctx.closePath(); ctx.fill(); ctx.globalAlpha=1;});
  sc.axes.forEach(function(ax){var a=proj(ax.s), b=proj(ax.e), dx=b.x-a.x, dy=b.y-a.y, L=Math.hypot(dx,dy);
    ax.el.hidden=L<12; if(L>=12){ax.el.style.left=(b.x+dx/L*17)+'px'; ax.el.style.top=(b.y+dy/L*17)+'px';}});
  var fa=stage.querySelector('.faisceau'); if(fa) fa.hidden=!!on.a3d;
  var V=VIEWS[state.view];
  captionEl.innerHTML=state.view==='free'?(state.persp?'Vue libre en perspective':'Vue libre sans perspective'):
    (state.view==='poly'?'Vue de dessus, comme l\'annexe du poly':'Vue selon <b>'+V.nom+'</b>, sans perspective');
}

var pending=false;
function draw(){ if(pending) return; pending=true; requestAnimationFrame(function(){pending=false; render();});}
function resize(){W=stage.clientWidth||1; H=stage.clientHeight||1; dpr=Math.min(window.devicePixelRatio||1,3);
  canvas.width=Math.round(W*dpr); canvas.height=Math.round(H*dpr); draw();}

/* ---------- Changement de vue ---------- */
var reduce=window.matchMedia&&matchMedia('(prefers-reduced-motion: reduce)').matches;
function goTo(view){var q1=quatFor(view); if(reduce){q=q1;anim=null;draw();return;}
  anim={q0:q,q1:q1,t0:performance.now()}; requestAnimationFrame(tick);}
function tick(now){ if(!anim) return; var t=Math.min(1,(now-anim.t0)/420), e=t*t*(3-2*t);
  q=qSlerp(anim.q0,anim.q1,e); if(t>=1){q=anim.q1;anim=null;} else requestAnimationFrame(tick); draw();}

/* ---------- Commandes ---------- */
function press(el,v){el.setAttribute('aria-pressed',v?'true':'false');}
function sync(){
  panel.querySelectorAll('#views button').forEach(function(b){press(b,b.getAttribute('data-view')===state.view);});
  panel.querySelectorAll('#choix button').forEach(function(b){press(b,!!on[b.getAttribute('data-grp')]);});
  panel.querySelectorAll('[data-opt]').forEach(function(b){press(b,!!on[b.getAttribute('data-opt')]);});
  var op=panel.querySelector('#o-persp'); press(op,state.persp&&state.view==='free'); op.disabled=state.view!=='free';
  var pl=panel.querySelector('#o-play'); if(pl){pl.textContent=state.play?'❚❚':'▶'; press(pl,state.play);}
  draw();}
panel.addEventListener('click',function(e){var b=e.target.closest('button'); if(!b||b.disabled) return;
  if(b.hasAttribute('data-view')){state.view=b.getAttribute('data-view'); if(state.view==='free') state.persp=true; goTo(state.view);}
  else if(b.id==='o-persp') state.persp=!state.persp;
  else if(b.hasAttribute('data-grp')){S.choix[1].forEach(function(c){on[c[1]]=false;}); on[b.getAttribute('data-grp')]=true; build();}
  else if(b.hasAttribute('data-opt')){var g=b.getAttribute('data-opt'); on[g]=!on[g]; build();
    if(g==='a3d'){ if(on.a3d){state.view='free'; state.persp=true; goTo('free');} else {state.view='poly'; state.play=false; goTo('poly');}}}
  else if(b.id==='o-play'){state.play=!state.play; if(state.play) requestAnimationFrame(spin);}
  sync();});
// rotation du cristal (exercice 4.3)
var phiEl=panel.querySelector('#o-phi'), degEl=panel.querySelector('#o-deg'), lastT=0;
function setPhi(v){state.phi=((v%360)+360)%360; if(phiEl){phiEl.value=state.phi; degEl.textContent=Math.round(state.phi)+'°';} build(); draw();}
if(phiEl) phiEl.addEventListener('input',function(){state.play=false; setPhi(+phiEl.value); sync();});
function spin(t){ if(!state.play){lastT=0; return;} if(lastT) setPhi(state.phi+Math.min(.1,(t-lastT)/1000)*6); lastT=t; requestAnimationFrame(spin);}

/* ---------- Gestes : glisser = tourner, pincer ou molette = zoomer, pivoter deux doigts = tourner dans le plan ---------- */
var pts={}, pinch=0, twist=0;
function count(){return Object.keys(pts).length;}
function spread(){var k=Object.keys(pts);return Math.hypot(pts[k[0]].x-pts[k[1]].x,pts[k[0]].y-pts[k[1]].y);}
function slant(){var k=Object.keys(pts);return Math.atan2(pts[k[1]].y-pts[k[0]].y,pts[k[1]].x-pts[k[0]].x);}
stage.addEventListener('pointerdown',function(e){pts[e.pointerId]={x:e.clientX,y:e.clientY};
  try{stage.setPointerCapture(e.pointerId);}catch(_){ } stage.classList.add('dragging'); if(count()===2){pinch=spread(); twist=slant();}});
stage.addEventListener('pointermove',function(e){var p=pts[e.pointerId]; if(!p) return;
  var dx=e.clientX-p.x, dy=e.clientY-p.y; p.x=e.clientX; p.y=e.clientY;
  if(count()===2){var s=spread(), a=slant(), da=a-twist; if(da>Math.PI) da-=2*Math.PI; else if(da<-Math.PI) da+=2*Math.PI;
    if(pinch>0){anim=null; q=qNorm(qMul([0,0,Math.sin(-da/2),Math.cos(-da/2)],q)); setZoom(state.zoom*s/pinch);}
    pinch=s; twist=a; return;}
  if(count()!==1||(!dx&&!dy)) return;
  if(state.view!=='free'){state.view='free';state.persp=false;sync();}
  anim=null; var l=Math.hypot(dx,dy), hf=l*.004, sn=Math.sin(hf)/l;
  q=qNorm(qMul([dy*sn,dx*sn,0,Math.cos(hf)],q)); draw();});
function up(e){delete pts[e.pointerId]; pinch=0; if(!count()) stage.classList.remove('dragging');}
stage.addEventListener('pointerup',up); stage.addEventListener('pointercancel',up);
stage.addEventListener('wheel',function(e){e.preventDefault(); setZoom(state.zoom*Math.exp(-e.deltaY*.0015));},{passive:false});
function setZoom(z){state.zoom=Math.max(.5,Math.min(5,z)); draw();}

/* ---------- Démarrage ---------- */
if(window.ResizeObserver) new ResizeObserver(resize).observe(stage); else window.addEventListener('resize',resize);
if(window.matchMedia) matchMedia('(prefers-color-scheme: dark)').addEventListener('change',applyTheme);
resize(); applyTheme(); sync();
window.td3d={state:state,on:on,scene:function(){return scene;},setPhi:setPhi,render:render};   // pour les contrôles
}

/* ---------- Démarrage selon la page ---------- */
var id=document.body.getAttribute('data-figure'), liste=document.getElementById('liste');
if(id){var S=ALL.filter(function(s){return s.id===id;})[0]; if(S) viewer(S); else document.body.textContent='Figure inconnue : '+id;}
else if(liste){ // page d'accueil : une rubrique par TD, dans l'ordre du poly
  var chap=null, ul=null;
  ALL.forEach(function(s){
    if(s.chapitre!==chap){chap=s.chapitre; var h2=document.createElement('h2'); h2.textContent=chap; liste.appendChild(h2); ul=document.createElement('ul'); liste.appendChild(ul);}
    var li=document.createElement('li'), a=document.createElement('a'); a.href=s.id+'.html'; a.textContent=s.titre; li.appendChild(a); ul.appendChild(li);});
}
})();
