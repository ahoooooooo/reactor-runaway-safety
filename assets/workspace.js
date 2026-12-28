// ReactorLab: page controls and the two time-domain instruments.
(() => {
  'use strict';
  const $ = s => document.querySelector(s);
  function setMenu(open) {
    $('#burger')?.setAttribute('aria-expanded', String(open));
  }
  document.addEventListener('click', e => {
    const target = e.target;
    const menu = $('#burger');
    setMenu(!!target.closest('#burger') && menu?.getAttribute('aria-expanded') !== 'true');
    const windowButton = target.closest('[data-window]');
    if (windowButton) {
      const plot = windowButton.closest('.feed-body').querySelector('.js-plotly-plot');
      if (!plot || !window.Plotly) return;
      const range = windowButton.dataset.window.split(',').map(Number);
      window.Plotly.relayout(plot, {'xaxis.range':range, 'xaxis2.range':range});
      for(const item of windowButton.parentNode.children)
        item.setAttribute('aria-pressed', String(item===windowButton));
    }
    if (target.closest('.guide')) $('dialog').showModal();
    if (target.closest('dialog button') || target.matches('dialog')) $('dialog').close();
    if (target.closest('#focus-mode')) {
      const on = $('.page').classList.toggle('focus');
      $('#focus-mode span').textContent = on ? '顯示參數' : '專注模式';
      $('#focus-mode').setAttribute('aria-pressed', String(on));
      window.dispatchEvent(new Event('resize'));
    }
    if (target.closest('#show-params,#open-map')) {
      const shown = target.closest('#open-map') ? true : !$('.page').classList.contains('show-params');
      $('.page').classList.toggle('show-params', shown);
      $('#show-params').setAttribute('aria-expanded', String(shown));
      if (shown) $('#controls').scrollIntoView({block:'nearest'});
    }
  });
  document.addEventListener('keydown', e => {
    if (e.key === 'Escape') {
      if ($('#burger')?.getAttribute('aria-expanded')==='true') $('#burger').focus();
      setMenu(false);
    }
    const tab=e.target.closest('.tabs button, .presets button');
    if(tab && ['ArrowLeft','ArrowRight','Home','End'].includes(e.key)) {
      e.preventDefault();
      const buttons=[...tab.parentElement.querySelectorAll('button')];
      const idx=buttons.indexOf(tab)+(e.key==='ArrowLeft'?-1:1);
      const next=e.key==='Home'?buttons[0]:e.key==='End'?buttons.at(-1):buttons[(idx+buttons.length)%buttons.length];
      next.focus();next.click();
    }
  });

  // The solver uses adaptive time steps. Look up real samples, including both
  // sides of the rupture disc event, without interpolating across the jump.
  function instrument(box) {
    const {time, channels, initial, limits, axes, phase, terminal} = JSON.parse(box.dataset.series);
    const names = Object.keys(channels), rows = Object.values(channels);
    const labels = box.querySelectorAll('.channels b');
    const graph = box.querySelector('.trace'), slider = box.querySelector('input');
    const zoom = box.querySelector('.zoom'), play = box.querySelector('.play');
    const end = time.at(-1), last = time.length - 1;
    let i = 0, channel = initial, zoomed = false, frame = null;
    let start = 0, left, right, bottom, x, y, unit;
    const nearest = target => {
      let a = 0, b = last;
      while (b - a > 1) {
        const m = (a+b) >> 1;
        if (time[m] < target) a = m; else b = m;
      }
      return Math.abs(time[b]-target) <= Math.abs(time[a]-target) ? b : a;
    };
    function draw() {
      const w = graph.clientWidth, h = graph.clientHeight;
      if (!w || !h) return;
      const series = rows[channel], limit = limits[channel];
      unit = names[channel].split('(')[1].slice(0,-1);
      const data = series.slice(nearest(start));
      if (limit && !zoomed) data.push(limit[1]);
      const min = Math.min(...data), max = Math.max(...data);
      const raw = Math.max(max-min, .01)/5;
      const power = 10**Math.floor(Math.log10(raw));
      const step = [1,2,2.5,5,10].find(n => n*power >= raw)*power;
      const low = Math.floor(min/step)*step, high = Math.max(low+step,Math.ceil(max/step)*step);
      const precision = Math.max(0, -Math.floor(Math.log10(step))+(step/power === 2.5 ? 1 : 0));
      left = Math.max(39, 12+Math.max(low.toFixed(precision).length,high.toFixed(precision).length)*7);
      right = w-19; bottom = h-36;
      x = t => left+(right-left)*(t-start)/(end-start || 1);
      y = v => bottom-(bottom-33)*(v-low)/(high-low);
      const points = series.map((v,k) => x(time[k]).toFixed(3)+','+y(v).toFixed(3)).join(' ');
      const color = ['#144fa7','#794081','#8c540a'][channel];
      const ticks = w > 500 ? 6 : 4;
      const secs = zoomed && end-start < 0.05;
      let svg = '<defs><clipPath id="bounds"><rect x="'+(left-1.5)+'" y="22" width="'+(right-left+3)+'" height="'+(bottom-20)+'"/></clipPath></defs>';
      const text = (xx,yy,t,anchor='start',style='') => '<text x="'+xx+'" y="'+yy+'" text-anchor="'+anchor+'" style="'+style+'">'+t+'</text>';
      const line = (xx,yy,x2,y2,stroke,pattern='') => '<path d="M'+xx+' '+yy+'L'+x2+' '+y2+'" stroke="'+stroke+'" stroke-dasharray="'+pattern+'"/>';
      svg += text(left,14,unit,'end');
      for(let k=0;k<=Math.round((high-low)/step);k++){
        const v=low+k*step;
        svg+=line(left,y(v),right,y(v),k?'#d9d9d5':'#a8a9aa',k?'3 4':'');
        svg+=text(left-9,y(v)+4,v.toFixed(precision),'end');
      }
      const interval = (end-start)/ticks;
      const delta = Math.pow(10,Math.floor(Math.log10(interval||1)));
      const tick = [1,2,2.5,5,10].find(n=>n*delta>=interval)*delta;
      if(secs){
        for(let k=0;k<=ticks;k++)svg+=text(x(end-k*interval),bottom+22,(k*interval*3600).toFixed(2),'middle');
        svg+=text(right,14,'距終點 (s)','end');
      }else{
        for(let t=Math.ceil(start/tick)*tick;t<=end+1e-10;t+=tick) {
          if(x(t)<right-64)svg+=text(x(t),bottom+22,Number(t.toPrecision(5)),'middle');
        }
        svg+=text(right,bottom+22,'時間 (h)','end');
      }
      svg+='<g clip-path="url(#bounds)"><polyline points="'+points+'" stroke="'+color+'" stroke-width="2.6" stroke-linejoin="round" fill="none"/></g>';
      if(limit && limit[1]>=low && limit[1]<=high){
        const ly = y(limit[1]);
        svg+=line(left,ly,right,ly,'#b72818','6 4');
        svg+=text(left+8,ly-7,limit[0]+'  '+limit[1].toFixed(axes===4?1:2)+' '+unit,'start','fill:#a32116;font-weight:550;stroke:white;stroke-width:4;paint-order:stroke');
      }
      if(phase.switch && phase.at>start && phase.at<end){
        const pos=x(phase.at);
        svg+=line(pos,26,pos,bottom,'#565b61','4 3');
        svg+=text(pos,16,axes===4?'切換冷卻':'進料結束',pos>right-52?'end':pos<left+52?'start':'middle');
      }
      svg+='<g class="tip"><line y2="'+bottom+'" stroke="'+color+'" stroke-dasharray="3 3"/><circle r="5.5" stroke="white" stroke-width="2.5" fill="'+color+'"/><g><rect width="102" height="29" rx="2" fill="#202328"/><text x="51" y="19" text-anchor="middle"/></g></g>';
      graph.innerHTML='<svg xmlns="http://www.w3.org/2000/svg">'+svg+'</svg>';
      graph.setAttribute('aria-label',names[channel]+'，時間 '+start.toFixed(5)+' 至 '+end.toFixed(5)+' 小時');
      update(i);
    }
    function syncDetails(){
      const plot = box.querySelector('details[open] .js-plotly-plot');
      if (!plot?.layout || !window.Plotly) return;
      const shapes = (plot.layout.shapes || []).filter(s => s.name !== 'time-probe');
      for (let k=1;k<=axes;k++) {
        const suffix = k===1?'':String(k);
        shapes.push({name:'time-probe',type:'line',xref:'x'+suffix,yref:'y'+suffix+' domain',
          x0:time[i],x1:time[i],y0:0,y1:1,line:{color:'#144fa7',dash:'dot',width:1.6}});
      }
      window.Plotly.relayout(plot,{shapes});
    }
    const jumps=[...box.querySelectorAll('[data-time]')];
    function update(k) {
      i=k;
      for (const b of jumps) {
        const active=Number(b.dataset.time)===time[i];
        if (active!==b.hasAttribute('aria-current')) {
          if(active)b.setAttribute('aria-current','true');
          else b.removeAttribute('aria-current');
        }
      }
      const t = time[i], v = rows[channel][i];
      const state = box.querySelector('.phase');
      state.textContent = phase.switch && t >= phase.at ? phase.after : phase.before;
      state.classList.toggle('lost',state.textContent==='失冷');
      const tip=graph.querySelector('.tip');
      if(!tip) return;
      const xx=Math.max(left,x(t)), yy=y(v);
      const path=tip.querySelector('line'), dot=tip.querySelector('circle');
      path.setAttribute('x1',xx);path.setAttribute('x2',xx);path.setAttribute('y1',yy);
      dot.setAttribute('cx',xx);dot.setAttribute('cy',yy);
      const tx=xx+115>right ? xx-112 : xx+10;
      tip.querySelector('g').setAttribute('transform','translate('+tx+','+(yy<55?yy+6:yy-46)+')');
      tip.querySelector('text').textContent=v.toFixed(2)+' '+unit;
      labels.forEach((el,j)=>{el.textContent=j?rows[j-1][i].toFixed(3):t.toFixed(7)});
      slider.value=t;
      slider.setAttribute('aria-valuetext',t.toFixed(7)+' 小時，'+names[channel]+' '+v.toFixed(3));
      slider.style.setProperty('--position',100*(t-start)/(end-start||1)+'%');
      box.querySelector('.now').textContent=secsLabel(t);
      if (!frame || k===last) syncDetails();
    }
    function secsLabel(t){
      return zoomed && end-start<.05 ? (3600*(t-end)).toFixed(3)+' s' : t.toFixed(3)+' h';
    }
    function stop(){
      cancelAnimationFrame(frame);frame=null;
      play.setAttribute('aria-pressed','false');play.setAttribute('aria-label',play.title='播放模擬');
    }
    function setZoom(on){
      zoomed=on;
      start=on?Math.max(0,end-(terminal?1/3600:end*.2)):0;
      if(time[i]<start)i=last;
      slider.min=start;
      zoom.querySelector('span').textContent=on?'全程':terminal?'最後 1 秒':'末段放大';
      zoom.setAttribute('aria-pressed',String(on));
      draw();
    }
    slider.setAttribute('aria-label','時間游標');
    slider.addEventListener('input',()=>{stop();update(nearest(Number(slider.value)))});
    slider.addEventListener('keydown',e=>{
      if (!['ArrowRight','ArrowUp','ArrowLeft','ArrowDown','Home','End'].includes(e.key))return;
      stop();e.preventDefault();
      const first=nearest(start);
      const direction=['ArrowRight','ArrowUp'].includes(e.key)?1:-1;
      // Ordinary steps move across the visible interval. Shift inspects every
      // integration sample, even when several display the same rounded time.
      const target=nearest(time[i]+direction*(end-start)/200);
      const next=e.shiftKey || target===i ? i+direction : target;
      update(e.key==='Home'?first:e.key==='End'?last:Math.max(first,Math.min(last,next)));
    });
    function pick(e){
      const fraction=(e.clientX-graph.getBoundingClientRect().left-left)/(right-left);
      update(nearest(start+Math.max(0,Math.min(1,fraction))*(end-start)));
    }
    graph.addEventListener('pointerdown',e=>{stop();graph.setPointerCapture(e.pointerId);pick(e)});
    graph.addEventListener('pointermove',e=>{if(graph.hasPointerCapture(e.pointerId))pick(e)});
    box.querySelectorAll('[data-time]').forEach(b=>b.onclick=()=>{
      stop();const t=Number(b.dataset.time);if(t<start)setZoom(false);update(nearest(t));
    });
    const tabs=box.querySelectorAll('[data-channel]');
    tabs.forEach(b=>b.onclick=()=>{
      channel=Number(b.dataset.channel);
      tabs.forEach(btn=>btn.setAttribute('aria-pressed',String(b===btn)));
      draw();
    });
    zoom.onclick=()=>{stop();setZoom(!zoomed)};
    play.onclick=()=>{
      if(frame){stop();syncDetails();return}
      const t0=i===last ? start : time[i], now=performance.now();
      play.setAttribute('aria-pressed','true');play.setAttribute('aria-label',play.title='暫停模擬');
      function next(ms){
        if(!box.isConnected)return;
        const t=t0+(ms-now)/12000*(end-start);
        const k=t>=end?last:nearest(t);
        if (i!==k) update(k);
        if(t>=end)stop();else frame=requestAnimationFrame(next);
      }
      frame=requestAnimationFrame(next);
    };
    box.querySelector('details').addEventListener('toggle',()=>setTimeout(syncDetails,120));
    setZoom(false);
    new ResizeObserver(draw).observe(graph);
  }

  // Reflow dual-axis Plotly charts vertically on phones. Preserve axes and
  // data coordinates so that the threshold lines still reference their series.
  function fit(plot) {
    if (!plot.layout || !plot.clientWidth || !window.Plotly) return;
    const l=plot.layout;
    const narrow=plot.clientWidth<670;
    if (plot._compact===narrow) return;
    plot._compact=narrow;
    if(!narrow && !plot._desktop)return;
    const axes=l.xaxis4?4:l.xaxis2?2:1;
    const original=plot._desktop ||= JSON.parse(JSON.stringify(l));
    const change={};
    change.margin=narrow ? {l:axes===1 && l.yaxis?.visible===false?18:55,r:16,t:axes>1?63:l.showlegend===false?20:100,b:l.updatemenus?.length?106:60}:original.margin;
    change.height=narrow ? (axes===1?(l.showlegend===false?300:420):axes*285+128) :original.height;
    plot.parentElement.style.height=change.height+'px';
    plot.style.height=change.height+'px';
    if (l.yaxis?.visible===false && original.annotations?.length===4) {
      change.annotations=original.annotations.map((a,k)=>narrow && k===3 ? {...a,y:-.69}:a);
    }
    if (axes>1) {
      for(let k=0;k<axes;k++){
        const key=k?String(k+1):'';
        const xname='xaxis'+key, yname='yaxis'+key;
        change[xname+'.domain']=narrow?[0,1]:original[xname].domain;
        change[yname+'.domain']=narrow?[1-(k+1)/axes+.32/axes-.26/axes,1-k/axes-.26/axes]:original[yname].domain;
        change[xname+'.showticklabels']=narrow?true:original[xname].showticklabels!==false;
      }
      change.annotations=original.annotations.map((a,k)=>{
        if(!narrow) return a;
        if(k<axes)return {...a,x:0,y:1-k/axes-.26/axes};
        if(a.yref==='paper'&&a.xref==='x2')return {...a,y:1-1/axes-.26/axes};
        return a;
      });
    }
    if(l.legend)change['legend.font.size']=narrow?11:original.legend?.font?.size||13;
    window.Plotly.relayout(plot, change).then(()=>window.Plotly.Plots.resize(plot));
  }
  const watched=new WeakSet();
  function attach(){
    document.querySelectorAll('.probe,.js-plotly-plot').forEach(node=>{
      if(watched.has(node))return;
      if(node.matches('.probe'))instrument(node);
      else{
        if(!node.layout)return;
        new ResizeObserver(()=>fit(node)).observe(node);
        const windows=node.closest('.feed-body')?.querySelectorAll('[data-window]');
        if(windows?.length)node.on?.('plotly_relayout',()=>{
          const axes=[node.layout.xaxis,node.layout.xaxis2];
          for(const b of windows) {
            const match=axes.every(a=>a?.range?.join(',')===b.dataset.window);
            b.setAttribute('aria-pressed',String(match));
          }
        });
        node.on?.('plotly_afterplot',()=>{
          if(node._compact && node.layout.xaxis2?.domain?.[0]>0){
            delete node._compact;delete node._desktop;
            requestAnimationFrame(()=>fit(node));
          }
        });
      }
      watched.add(node);
    });
  }
  let queued=false;
  new MutationObserver(()=>{
    if(queued)return;
    queued=true;
    requestAnimationFrame(()=>{queued=false;attach()});
  }).observe(document.documentElement,{childList:true,subtree:true});
  attach();
})();
