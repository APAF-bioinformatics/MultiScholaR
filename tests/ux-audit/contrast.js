(function() {
  if (window.__audC) return true;
  function rgb(s) { var m = String(s).match(/[0-9.]+/g); if (!m) return [0,0,0,0]; m = m.map(Number); if (m.length < 4) m[3] = 1; return m; }
  function lum(c) { var v = c.slice(0,3).map(function(x){ x/=255; return x<=0.03928? x/12.92 : Math.pow((x+0.055)/1.055,2.4);}); return 0.2126*v[0]+0.7152*v[1]+0.0722*v[2]; }
  function over(a,b) { return [0,1,2].map(function(i){return a[i]*a[3]+b[i]*(1-a[3]);}).concat([1]); }
  function behind(el) { var st=[]; for (; el; el=el.parentElement) { var s=getComputedStyle(el); if (s.backgroundImage!=='none') { var g=s.backgroundImage.match(/rgba?\([^)]*\)/g); if(!g) return null; st.push(rgb(g[0])); break; } var c=rgb(s.backgroundColor); if (c[3]>0) { st.push(c); if (c[3]>=1) break; } } var r=[255,255,255,1]; for (var i=st.length-1;i>=0;i--) r=over(st[i],r); return r; }
  function path(el) { var p=[]; for (var i=0; el && i<4; el=el.parentElement,i++) { p.unshift(el.tagName.toLowerCase()+(el.className&&typeof el.className==='string'?'.'+el.className.trim().split(/\s+/).slice(0,3).join('.'):'')); } return p.join(' > '); }
  window.__audC = function() {
    var bad = {};
    document.querySelectorAll('body *').forEach(function(el) {
      if (el.closest('.sr-only, .msr-visually-hidden, script, style, svg, noscript, #ux-still')) return;
      var isIn = el.matches('input:not([type=checkbox]):not([type=radio]):not([type=hidden]):not([type=file]), textarea, select');
      var own = isIn ? (el.value||'').trim() : Array.from(el.childNodes).filter(function(n){return n.nodeType===3&&n.textContent.trim();}).map(function(n){return n.textContent.trim();}).join(' ');
      if (!own) return;
      if (el.closest('[disabled], .disabled')) return;
      if (el.checkVisibility && !el.checkVisibility({checkOpacity:true, checkVisibilityCSS:true})) return;
      var r = el.getBoundingClientRect(); if (r.width<2||r.height<2) return;
      var s=getComputedStyle(el), bg=behind(el); if(!bg) return;
      var fg=over(rgb(s.color),bg), a=lum(fg), b=lum(bg), ratio=(Math.max(a,b)+0.05)/(Math.min(a,b)+0.05);
      var size=parseFloat(s.fontSize), need=(size>=24||(size>=18.66&&Number(s.fontWeight)>=700))?3:4.5;
      if (ratio<need) { var k=path(el)+'|'+fg.slice(0,3).map(Math.round)+'|'+bg.slice(0,3).map(Math.round); if(!bad[k]) bad[k]={ratio:Number(ratio.toFixed(2)),el:path(el),fg:fg.slice(0,3).map(Math.round).join(','),bg:bg.slice(0,3).map(Math.round).join(','),text:own.slice(0,90),n:0}; bad[k].n++; }
    });
    return Object.keys(bad).map(function(k){return bad[k];}).sort(function(x,y){return x.ratio-y.ratio;});
  };
  window.__audSeen = {};
  window.__audTimer = setInterval(function(){ try { var t=document.body.classList.contains('dark-mode')?'dark':'light'; if (window.__audOff) return; window.__audC().forEach(function(x){var k=t+'|'+x.el+'|'+x.fg+'|'+x.bg; if(!window.__audSeen[k]){x.theme=t;window.__audSeen[k]=x;}}); } catch(e){} }, 1500);
  return true;
})()
