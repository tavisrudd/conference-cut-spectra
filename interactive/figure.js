'use strict';
// Each Reader pane owns its model, controls and current selection.
function createPlateControls($,element){
  const C0=[
    [ 0, 1, 1, 1,-1,-1],
    [ 1, 0,-1,-1,-1,-1],
    [ 1,-1, 0, 1, 1,-1],
    [ 1,-1, 1, 0,-1, 1],
    [-1,-1, 1,-1, 0,-1],
    [-1,-1,-1, 1,-1, 0]
  ];
  const SQRT5=Math.sqrt(5);

  function dot(a,b){let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s;}
  function gramSchmidt(cols){
    const basis=[];
    for(const v of cols){
      const w=v.slice();
      for(const u of basis){
        const c=dot(u,w);
        for(let i=0;i<w.length;i++)w[i]-=c*u[i];
      }
      const n=Math.sqrt(dot(w,w));
      basis.push(w.map(x=>x/n));
    }
    return basis;
  }
  function makeFrame(sign){
    const cols=[0,1,2].map(j=>Array.from({length:6},(_,i)=>((i===j?1:0)+sign*C0[i][j]/SQRT5)/2));
    return gramSchmidt(cols);
  }
  const QPLUS=makeFrame(1), QMINUS=makeFrame(-1);

  function transferK(x){
    const K=[[0,0,0],[0,0,0],[0,0,0]];
    for(let a=0;a<3;a++)for(let b=0;b<3;b++){
      let s=0;
      for(let i=0;i<6;i++)s+=QMINUS[a][i]*x[i]*QPLUS[b][i];
      K[a][b]=s;
    }
    return K;
  }
  function det3(M){
    return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
          -M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
          +M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
  }
  function gramH(K){
    const H=[[0,0,0],[0,0,0],[0,0,0]];
    for(let a=0;a<3;a++)for(let b=0;b<3;b++){
      let s=0;
      for(let r=0;r<3;r++)s+=K[r][a]*K[r][b];
      H[a][b]=s;
    }
    return H;
  }
  function symEig3(A){
    const M=A.map(r=>r.slice());
    for(let it=0;it<24;it++){
      let p=0,q=1,best=Math.abs(M[0][1]);
      if(Math.abs(M[0][2])>best){p=0;q=2;best=Math.abs(M[0][2]);}
      if(Math.abs(M[1][2])>best){p=1;q=2;best=Math.abs(M[1][2]);}
      if(best<1e-13)break;
      const app=M[p][p],aqq=M[q][q],apq=M[p][q];
      const tau=(aqq-app)/(2*apq);
      const t=(tau>=0?1:-1)/(Math.abs(tau)+Math.sqrt(1+tau*tau));
      const c=1/Math.sqrt(1+t*t), s=t*c;
      for(let k=0;k<3;k++)if(k!==p&&k!==q){
        const mkp=M[k][p],mkq=M[k][q];
        M[k][p]=M[p][k]=c*mkp-s*mkq;
        M[k][q]=M[q][k]=s*mkp+c*mkq;
      }
      M[p][p]=app-t*apq;
      M[q][q]=aqq+t*apq;
      M[p][q]=M[q][p]=0;
    }
    return [M[0][0],M[1][1],M[2][2]].map(v=>Math.abs(v)<1e-11?0:v).sort((a,b)=>a-b);
  }
  function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){const t=a%b;a=b;b=t;}return a||1;}
  function frac(num,den){const g=gcd(num,den);return den/g===1?String(num/g):(num/g)+'/'+(den/g);}
  function fmtSpec(eigs){
    const map=v=>{
      if(Math.abs(v)<1e-9)return '0';
      if(Math.abs(v-0.2)<1e-9)return '1/5';
      if(Math.abs(v-0.8)<1e-9)return '4/5';
      if(Math.abs(v-1)<1e-9)return '1';
      return v.toFixed(3);
    };
    return '{'+eigs.map(map).join(', ')+'}';
  }

  const scenes={
    holonomy:
      '<p>Vary squared real triangle holonomy <i>t</i> = <i>r</i><sub><i>T</i></sub>² across Hermitian order-six conference matrices. The first two moments stay fixed at <i>p</i><sub>1</sub> = 9/5 and <i>p</i><sub>2</sub> = 33/25.</p>' +
      '<div class="figure-controls">' +
      '<label for="ccs-t"><i>t</i> = <i>r</i><sub><i>T</i></sub>²</label>' +
      '<input id="ccs-t" type="range" min="0" max="1" step="0.01" value="1">' +
      '<output id="ccs-t-out">1.00</output>' +
      '</div>' +
      '<div class="figure-controls" id="ccs-presets" role="group" aria-label="Holonomy presets">' +
      '<button type="button" data-t="1">Real (t = 1)</button>' +
      '<button type="button" data-t="0.5">Midpoint (t = 1/2)</button>' +
      '<button type="button" data-t="0">Pure imaginary (t = 0)</button>' +
      '</div>' +
      '<svg id="ccs-holonomy-svg" viewBox="0 0 360 172" role="img" aria-label="Eigenvalue spectrum and Pareto frontier"></svg>' +
      '<table><thead><tr><th><i>h</i><sub>3</sub> <span class="ccs-term">(bosonic)</span></th><th><i>s</i><sub>(2,1)</sub> <span class="ccs-term">(mixed)</span></th><th><i>e</i><sub>3</sub> <span class="ccs-term">(fermionic)</span></th><th><span class="ccs-term"><i>h</i><sub>3</sub></span><wbr><span class="ccs-term">+2<i>s</i><sub>(2,1)</sub></span><wbr><span class="ccs-term">+<i>e</i><sub>3</sub></span></th></tr></thead>' +
      '<tbody><tr><td id="ccs-h3"></td><td id="ccs-s21"></td><td id="ccs-e3"></td><td id="ccs-sum">729/125</td></tr></tbody></table>' +
      '<p id="ccs-holonomy-result" class="figure-result" role="status"></p>',

    cuts:
      '<p>Toggle path signs <i>x</i><sub>0</sub>,…,<i>x</i><sub>5</sub> ∈ {−1, +1} to partition <i>C</i><sub>0</sub> into <i>Y</i> = {<i>i</i> : <i>x</i><sub><i>i</i></sub> = −1} and <i>Y</i><sup>c</sup>.</p>' +
      '<div id="ccs-signs" class="ccs-sign-row" role="group" aria-label="Path signs x0 through x5"></div>' +
      '<div class="figure-controls" id="ccs-cut-presets" role="group" aria-label="Cut weight presets">' +
      '<button type="button" data-mask="012">Balanced 012</button>' +
      '<button type="button" data-mask="014">Balanced 014</button>' +
      '<button type="button" data-mask="01">Unbalanced 01</button>' +
      '<button type="button" data-mask="">All +1</button>' +
      '</div>' +
      '<svg id="ccs-matrix-svg" viewBox="0 0 360 160" role="img" aria-label="Partitioned conference matrix C0"></svg>' +
      '<table><thead><tr><th>|<i>Y</i>|</th><th>rank <i>K</i></th><th>spec <i>H</i>(<i>x</i>)</th><th>sgn(det <i>K</i>)</th><th><i>e</i><sub>3</sub></th></tr></thead>' +
      '<tbody><tr><td id="ccs-weight"></td><td id="ccs-rank"></td><td id="ccs-spec"></td><td id="ccs-sgn"></td><td id="ccs-cut-e3"></td></tr></tbody></table>' +
      '<p id="ccs-cut-result" class="figure-result" role="status"></p>'
  };

  let current=null;

  function show(scene){
    if(!scene||!scenes[scene]){current=null;return;}
    const model=$('model');
    const box=element('div','','figure-body ccs-fig');
    box.innerHTML=scenes[scene];
    model.replaceChildren(box);
    const el=id=>box.querySelector('#'+id);

    if(scene==='holonomy'){
      $('caption').textContent='Exact Pareto segment \\((h_3,s_{(2,1)},e_3)=\\frac{1}{125}(317-4t,\\,196+4t,\\,20-4t)\\) with fixed \\(p_1=9/5\\), \\(p_2=33/25\\).';
      let t=1;
      const slider=el('ccs-t');
      const out=el('ccs-t-out');
      const svg=el('ccs-holonomy-svg');
      const res=el('ccs-holonomy-result');
      const presets=[...el('ccs-presets').querySelectorAll('button')];

      function draw(){
        slider.value=String(t);
        out.textContent=t.toFixed(2);
        for(const b of presets)b.setAttribute('aria-pressed',String(Math.abs(Number(b.dataset.t)-t)<1e-6));
        const r=Math.sqrt(Math.max(0,Math.min(1,t)));
        const theta=Math.acos(r);
        const alphas=[0,1,2].map(k=>2*Math.cos((theta+2*Math.PI*k)/3));
        const lambdas=alphas.map(a=>1-a*a/5).sort((a,b)=>a-b);
        const ti=Math.round(t*100);
        const h3=(317-4*t)/125, s21=(196+4*t)/125, e3=(20-4*t)/125;
        const fmtSector=(num,val)=>Math.abs(t*100-ti)<1e-6&&(ti===0||ti===50||ti===100)
          ? frac(Math.round(num*2),250)+' ('+val.toFixed(3)+')'
          : val.toFixed(4);
        el('ccs-h3').textContent=fmtSector(317-4*t,h3);
        el('ccs-s21').textContent=fmtSector(196+4*t,s21);
        el('ccs-e3').textContent=fmtSector(20-4*t,e3);

        const x0=34, x1=326, span=x1-x0;
        const sx=v=>x0+v*span;
        const ticks=[0,0.2,0.4,0.8,1];
        const tickLabels=['0','1/5','2/5','4/5','1'];
        let parts=[];
        parts.push('<text x="180" y="16" text-anchor="middle" class="ccs-sub">Eigenvalues λ = 1 − α²/5 (p₁ = 9/5, p₂ = 33/25 fixed)</text>');
        parts.push('<line x1="'+x0+'" y1="50" x2="'+x1+'" y2="50" class="ccs-axis"/>');
        ticks.forEach((v,i)=>{
          const px=sx(v).toFixed(1);
          parts.push('<line x1="'+px+'" y1="45" x2="'+px+'" y2="55" class="ccs-tick"/>');
          parts.push('<text x="'+px+'" y="75" text-anchor="middle" class="ccs-tick-label">'+tickLabels[i]+'</text>');
        });
        const deg=Math.abs(lambdas[1]-lambdas[2])<1e-4||Math.abs(lambdas[0]-lambdas[1])<1e-4;
        lambdas.forEach((v,idx)=>{
          const px=sx(v).toFixed(1);
          const cy=(idx===1&&Math.abs(lambdas[1]-lambdas[2])<1e-4)?44:(idx===2&&Math.abs(lambdas[1]-lambdas[2])<1e-4)?56:(idx===0&&Math.abs(lambdas[0]-lambdas[1])<1e-4)?44:(idx===1&&Math.abs(lambdas[0]-lambdas[1])<1e-4)?56:50;
          parts.push('<circle cx="'+px+'" cy="'+cy+'" r="4.5" class="'+(idx===0?'ccs-dot-warm':'ccs-dot-cool')+'"/>');
        });
        if(deg){
          const multX=Math.abs(lambdas[1]-lambdas[2])<1e-4?sx(lambdas[2]):sx(lambdas[0]);
          parts.push('<text x="'+multX.toFixed(1)+'" y="35" text-anchor="middle" class="ccs-note">×2</text>');
        }
        // Pareto segment
        parts.push('<text x="180" y="101" text-anchor="middle" class="ccs-sub">Pareto segment: t = 0 max (h₃, e₃) ↔ t = 1 max s₍₂,₁₎</text>');
        parts.push('<line x1="'+x0+'" y1="136" x2="'+x1+'" y2="136" class="ccs-pareto"/>');
        parts.push('<circle cx="'+x0+'" cy="136" r="3.5" class="ccs-end"/>');
        parts.push('<circle cx="'+x1+'" cy="136" r="3.5" class="ccs-end"/>');
        parts.push('<text x="'+x0+'" y="158" text-anchor="start" class="ccs-tick-label">t=0 (imag)</text>');
        parts.push('<text x="'+x1+'" y="158" text-anchor="end" class="ccs-tick-label">t=1 (real)</text>');
        const mx=sx(t).toFixed(1);
        parts.push('<circle cx="'+mx+'" cy="136" r="6" class="ccs-marker"/>');
        parts.push('<text x="'+mx+'" y="125" text-anchor="middle" class="ccs-note">t='+t.toFixed(2)+'</text>');
        svg.innerHTML=parts.join('');
        svg.setAttribute('aria-label','Holonomy t='+t.toFixed(2)+', eigenvalues '+lambdas.map(v=>v.toFixed(3)).join(', ')+', h3='+h3.toFixed(3)+', s21='+s21.toFixed(3)+', e3='+e3.toFixed(3));

        if(Math.abs(t-1)<1e-6){
          res.textContent='Real symmetric endpoint (t = 1): spectrum {1/5, 4/5, 4/5} maximizes the mixed sector s(2,1) = 8/5.';
        }else if(Math.abs(t)<1e-6){
          res.textContent='Purely imaginary endpoint (t = 0): spectrum {2/5, 2/5, 1} maximizes both h3 = 317/125 and e3 = 4/25.';
        }else{
          res.textContent='Interior Pareto point (t = '+t.toFixed(2)+'): each unit of t adds 4/125 to s(2,1) and takes 4/125 from h3 and from e3.';
        }
      }

      slider.oninput=()=>{t=Number(slider.value);draw();};
      for(const b of presets)b.onclick=()=>{t=Number(b.dataset.t);draw();};
      current={
        save:()=>({scene,t}),
        restore:s=>{t=Number(s.t);draw();}
      };
      draw();
      return;
    }

    // Scene 2: cuts
    $('caption').textContent='Balanced cuts (\\(|Y|=3\\)) lock \\(\\operatorname{spec}H(x)=\\{1/5,4/5,4/5\\}\\); unbalanced cuts force \\(\\operatorname{rank}K\\le 2\\) and \\(e_3=0\\).';
    let x=[-1,-1,-1,1,1,1];
    const signsBox=el('ccs-signs');
    const svg=el('ccs-matrix-svg');
    const res=el('ccs-cut-result');
    const presets=[...el('ccs-cut-presets').querySelectorAll('button')];
    const signButtons=[];
    for(let i=0;i<6;i++){
      const b=element('button','');
      b.type='button';
      b.dataset.index=String(i);
      b.onclick=()=>{x[i]=-x[i];draw();};
      signButtons.push(b);
      signsBox.append(b);
    }

    function draw(){
      const Y=[], Yc=[];
      for(let i=0;i<6;i++){
        if(x[i]<0)Y.push(i); else Yc.push(i);
        const b=signButtons[i];
        b.setAttribute('aria-pressed',String(x[i]<0));
        b.innerHTML='<span>x<sub>'+i+'</sub></span><strong class="'+(x[i]<0?'figure-warm':'figure-cool')+'">'+(x[i]<0?'−1':'+1')+'</strong>';
        b.setAttribute('aria-label','Path '+i+' sign '+(x[i]<0?'minus one':'plus one'));
      }
      const maskKey=Y.join('');
      for(const b of presets)b.setAttribute('aria-pressed',String(b.dataset.mask===maskKey));

      const K=transferK(x);
      const H=gramH(K);
      const eigs=symEig3(H);
      const d=det3(K);
      const rank=eigs.filter(v=>v>1e-7).length;
      const balanced=Y.length===3;
      const e3=eigs[0]*eigs[1]*eigs[2];
      const sgn=Math.abs(d)<1e-8?'0':(d>0?'+1':'−1');

      el('ccs-weight').textContent=String(Y.length);
      el('ccs-rank').textContent=String(rank);
      el('ccs-spec').textContent=fmtSpec(eigs);
      el('ccs-sgn').textContent=sgn;
      el('ccs-cut-e3').textContent=balanced?'16/125':'0';

      // The heading has a line of its own, across the whole drawing.
      // Draw partitioned 6x6 matrix C0 ordered by [Y, Yc]
      const order=[...Y,...Yc];
      const cell=18, ox=42, oy=46;
      const split=Y.length;
      let parts=[];
      parts.push('<text x="180" y="15" text-anchor="middle" class="ccs-sub">C₀ partitioned by Y = {'+Y.join(',')+'} | Yᶜ = {'+Yc.join(',')+'}</text>');
      for(let r=0;r<6;r++){
        const ri=order[r];
        parts.push('<text x="'+(ox-8)+'" y="'+(oy+r*cell+13)+'" text-anchor="end" class="'+(r<split?'ccs-idx-warm':'ccs-idx-cool')+'">'+ri+'</text>');
        parts.push('<text x="'+(ox+r*cell+9)+'" y="'+(oy-4)+'" text-anchor="middle" class="'+(r<split?'ccs-idx-warm':'ccs-idx-cool')+'">'+ri+'</text>');
        for(let c=0;c<6;c++){
          const ci=order[c];
          const val=C0[ri][ci];
          const inR=(r<split&&c>=split)||(r>=split&&c<split);
          const rx=ox+c*cell, ry=oy+r*cell;
          if(inR)parts.push('<rect x="'+rx+'" y="'+ry+'" width="'+cell+'" height="'+cell+'" class="ccs-cross"/>');
          parts.push('<rect x="'+rx+'" y="'+ry+'" width="'+cell+'" height="'+cell+'" class="ccs-cell"/>');
          const txt=val===0?'0':(val>0?'+':'−');
          const cls=val===0?'ccs-zero':(val>0?'ccs-pos':'ccs-neg');
          parts.push('<text x="'+(rx+9)+'" y="'+(ry+13)+'" text-anchor="middle" class="'+cls+'">'+txt+'</text>');
        }
      }
      if(split>0&&split<6){
        const lx=ox+split*cell, ly=oy+split*cell;
        parts.push('<line x1="'+lx+'" y1="'+oy+'" x2="'+lx+'" y2="'+(oy+6*cell)+'" class="ccs-cut"/>');
        parts.push('<line x1="'+ox+'" y1="'+ly+'" x2="'+(ox+6*cell)+'" y2="'+ly+'" class="ccs-cut"/>');
      }
      // Summary panel on right side of SVG
      const px=176;
      parts.push('<text x="'+px+'" y="62" class="ccs-sub">Cross block R = C₀[Y, Yᶜ]</text>');
      parts.push('<text x="'+px+'" y="82" class="ccs-note">Size: '+Y.length+' × '+Yc.length+'</text>');
      parts.push('<text x="'+px+'" y="102" class="ccs-note">rank K(x) = '+rank+' ≤ min('+Y.length+', '+Yc.length+')</text>');
      parts.push('<text x="'+px+'" y="122" class="ccs-note">spec H(x) = '+fmtSpec(eigs)+'</text>');
      parts.push('<text x="'+px+'" y="142" class="'+(balanced?'ccs-ok':'ccs-warn')+'">'+(balanced?'Balanced: det K = '+(d>0?'+':'−')+'4/(5√5)':'Unbalanced: e₃ = det H = 0')+'</text>');
      svg.innerHTML=parts.join('');
      svg.setAttribute('aria-label','Partition |Y|='+Y.length+', rank K='+rank+', spectrum '+fmtSpec(eigs)+', sign det K='+sgn);

      if(balanced){
        res.textContent='Balanced cut (|Y| = 3): spectrum locks to {1/5, 4/5, 4/5} with h3 = 313/125, s(2,1) = 8/5, e3 = 16/125, and sgn(det K) = '+sgn+'.';
      }else{
        res.textContent='Unbalanced cut (|Y| = '+Y.length+'): rank K = '+rank+' ≤ 2, forcing e3 = 0 by the universal balance obstruction.';
      }
    }

    for(const b of presets)b.onclick=()=>{
      const m=b.dataset.mask;
      x=[0,1,2,3,4,5].map(i=>m.includes(String(i))?-1:1);
      draw();
    };
    current={
      save:()=>({scene,x:[...x]}),
      restore:s=>{x=[...s.x];draw();}
    };
    draw();
  }

  return {show,save:()=>current?.save(),restore(scene,s){if(s&&s.scene===scene)current?.restore(s);}};
}
