const originalGroups = [
  { left: -4, right: 0, count: 3 },
  { left: 0, right: 4, count: 16 },
  { left: 4, right: 8, count: 26 },
  { left: 8, right: 12, count: 14 },
  { left: 12, right: 16, count: 1 },
];

const els = {
  minX: document.getElementById('minX'),
  maxX: document.getElementById('maxX'),
  intervalCount: document.getElementById('intervalCount'),
  alpha: document.getElementById('alpha'),
  rawData: document.getElementById('rawData'),
  stats: document.getElementById('stats'),
  table: document.getElementById('freqTable'),
  pearson: document.getElementById('pearsonResult'),
  hist: document.getElementById('histogram'),
  ecdf: document.getElementById('ecdf'),
  loadTz: document.getElementById('loadTz'),
  loadOriginal: document.getElementById('loadOriginal'),
  rebuild: document.getElementById('rebuild'),
};

function scaledCountsTo100() {
  const total = originalGroups.reduce((s, g) => s + g.count, 0);
  const raw = originalGroups.map(g => g.count * 100 / total);
  const floors = raw.map(Math.floor);
  let rest = 100 - floors.reduce((a,b)=>a+b,0);
  const order = raw.map((x,i)=>({i, frac:x-Math.floor(x)})).sort((a,b)=>b.frac-a.frac);
  for (let j=0; j<rest; j++) floors[order[j].i]++;
  return floors;
}

function generateDataFromGroups(groups, targetN = null) {
  const counts = targetN === 100 ? scaledCountsTo100() : groups.map(g => g.count);
  const data = [];
  groups.forEach((g, idx) => {
    const c = counts[idx];
    for (let i = 0; i < c; i++) {
      const value = g.left + (i + 0.5) * (g.right - g.left) / c;
      data.push(Number(value.toFixed(4)));
    }
  });
  return data;
}

function setData(data) {
  els.rawData.value = data.join(' ');
}

function parseData() {
  return els.rawData.value
    .split(/[\s,;]+/)
    .map(v => Number(v.replace(',', '.')))
    .filter(v => Number.isFinite(v));
}

function mean(arr) { return arr.reduce((s,x)=>s+x,0) / arr.length; }
function sampleVariance(arr, mx) { return arr.reduce((s,x)=>s+(x-mx)**2,0) / (arr.length - 1); }
function median(arr) {
  const a = [...arr].sort((x,y)=>x-y), n = a.length;
  return n % 2 ? a[(n-1)/2] : (a[n/2-1] + a[n/2]) / 2;
}

function erf(x) {
  const sign = x < 0 ? -1 : 1;
  x = Math.abs(x);
  const a1=0.254829592, a2=-0.284496736, a3=1.421413741, a4=-1.453152027, a5=1.061405429, p=0.3275911;
  const t = 1/(1+p*x);
  const y = 1 - (((((a5*t+a4)*t)+a3)*t+a2)*t+a1)*t*Math.exp(-x*x);
  return sign*y;
}
function normalCdf(z) { return 0.5 * (1 + erf(z / Math.SQRT2)); }
function inverseNormal(p) {
  if (p <= 0 || p >= 1) return NaN;
  const a=[-39.6968302866538,220.946098424521,-275.928510446969,138.357751867269,-30.6647980661472,2.50662827745924];
  const b=[-54.4760987982241,161.585836858041,-155.698979859887,66.8013118877197,-13.2806815528857];
  const c=[-0.00778489400243029,-0.322396458041136,-2.40075827716184,-2.54973253934373,4.37466414146497,2.93816398269878];
  const d=[0.00778469570904146,0.32246712907004,2.445134137143,3.75440866190742];
  const plow=0.02425, phigh=1-plow;
  let q, r;
  if (p < plow) {
    q=Math.sqrt(-2*Math.log(p));
    return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
  }
  if (phigh < p) {
    q=Math.sqrt(-2*Math.log(1-p));
    return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
  }
  q=p-0.5; r=q*q;
  return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
}
function chiSquareCritical(alpha, df) {
  const z = inverseNormal(1 - alpha);
  return df * Math.pow(1 - 2/(9*df) + z*Math.sqrt(2/(9*df)), 3);
}
function tCritical95(df) {
  const table = {1:12.706,2:4.303,3:3.182,4:2.776,5:2.571,6:2.447,7:2.365,8:2.306,9:2.262,10:2.228,11:2.201,12:2.179,13:2.160,14:2.145,15:2.131,16:2.120,17:2.110,18:2.101,19:2.093,20:2.086,21:2.080,22:2.074,23:2.069,24:2.064,25:2.060,26:2.056,27:2.052,28:2.048,29:2.045,30:2.042,40:2.021,50:2.009,60:2.000,80:1.990,100:1.984};
  if (table[df]) return table[df];
  if (df < 30) return table[Math.max(1, Math.round(df))] || 2.042;
  if (df < 40) return 2.042 + (df-30)*(2.021-2.042)/10;
  if (df < 50) return 2.021 + (df-40)*(2.009-2.021)/10;
  if (df < 60) return 2.009 + (df-50)*(2.000-2.009)/10;
  if (df < 80) return 2.000 + (df-60)*(1.990-2.000)/20;
  if (df < 100) return 1.990 + (df-80)*(1.984-1.990)/20;
  return 1.96;
}

function buildIntervals(data, minX, maxX, s) {
  const h = (maxX - minX) / s;
  const bins = Array.from({length:s}, (_,i)=>({
    left: minX + i*h,
    right: minX + (i+1)*h,
    count: 0,
  }));
  data.forEach(x => {
    if (x < minX || x > maxX) return;
    let idx = Math.floor((x - minX) / h);
    if (idx >= s) idx = s - 1;
    if (idx < 0) idx = 0;
    bins[idx].count++;
  });
  return bins;
}

function empiricalCdfAt(sorted, x) {
  let lo = 0, hi = sorted.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (sorted[mid] <= x) lo = mid + 1; else hi = mid;
  }
  return lo / sorted.length;
}

function groupedMode(bins) {
  let m = 0;
  for (let i=1; i<bins.length; i++) if (bins[i].count > bins[m].count) m = i;
  const prev = bins[m-1]?.count ?? 0;
  const next = bins[m+1]?.count ?? 0;
  const fm = bins[m].count;
  const h = bins[m].right - bins[m].left;
  const denom = (fm - prev) + (fm - next);
  return denom === 0 ? (bins[m].left + bins[m].right)/2 : bins[m].left + h * (fm - prev) / denom;
}

function groupedMedian(bins, n) {
  const half = n/2;
  let cum = 0;
  for (const b of bins) {
    const prev = cum; cum += b.count;
    if (cum >= half) {
      const h = b.right - b.left;
      return b.count === 0 ? (b.left + b.right)/2 : b.left + h * (half - prev) / b.count;
    }
  }
  return bins[bins.length-1].right;
}

function drawAxes(ctx, w, h, pad, xLabel, yLabel) {
  ctx.clearRect(0,0,w,h);
  ctx.strokeStyle = '#d6dbe7'; ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(pad, pad); ctx.lineTo(pad, h-pad); ctx.lineTo(w-pad, h-pad); ctx.stroke();
  ctx.fillStyle = '#607086'; ctx.font = '13px system-ui';
  ctx.fillText(xLabel, w-pad-20, h-pad+28);
  ctx.save(); ctx.translate(18, pad+20); ctx.rotate(-Math.PI/2); ctx.fillText(yLabel, 0, 0); ctx.restore();
}

function drawHistogram(bins, n) {
  const canvas = els.hist, ctx = canvas.getContext('2d'), w = canvas.width, h = canvas.height, pad = 48;
  drawAxes(ctx,w,h,pad,'x','P*/h');
  const minX = bins[0].left, maxX = bins[bins.length-1].right;
  const width = maxX - minX;
  const values = bins.map(b => b.count / n / (b.right-b.left));
  const maxY = Math.max(...values, 0.001) * 1.18;
  ctx.fillStyle = '#4263eb'; ctx.strokeStyle = '#2f4bd0';
  bins.forEach((b,i)=>{
    const x0 = pad + (b.left-minX)/width*(w-2*pad);
    const x1 = pad + (b.right-minX)/width*(w-2*pad);
    const y = h-pad - values[i]/maxY*(h-2*pad);
    ctx.globalAlpha = .78;
    ctx.fillRect(x0, y, x1-x0-2, h-pad-y);
    ctx.globalAlpha = 1;
    ctx.strokeRect(x0, y, x1-x0-2, h-pad-y);
  });
  ctx.fillStyle = '#162033'; ctx.font = '12px system-ui';
  bins.forEach((b,i)=>{
    const x = pad + (b.left-minX)/width*(w-2*pad);
    if (i % Math.ceil(bins.length/8) === 0) ctx.fillText(b.left.toFixed(1), x-12, h-pad+18);
  });
  ctx.fillText(maxY.toFixed(3), 8, pad+6);
}

function drawEcdf(sorted, minX, maxX) {
  const canvas = els.ecdf, ctx = canvas.getContext('2d'), w = canvas.width, h = canvas.height, pad = 48;
  drawAxes(ctx,w,h,pad,'x','F*(x)');
  const X = x => pad + (x-minX)/(maxX-minX)*(w-2*pad);
  const Y = y => h-pad - y*(h-2*pad);
  const points = [minX, ...Array.from(new Set(sorted.filter(x=>x>=minX && x<=maxX))), maxX];
  ctx.strokeStyle = '#0f8b63'; ctx.lineWidth = 3; ctx.beginPath();
  let prevX = minX, prevY = empiricalCdfAt(sorted, minX - 1e-9);
  ctx.moveTo(X(prevX), Y(prevY));
  for (const x of points.slice(1)) {
    const yBefore = empiricalCdfAt(sorted, x - 1e-9);
    ctx.lineTo(X(x), Y(yBefore));
    const yAfter = empiricalCdfAt(sorted, x);
    ctx.lineTo(X(x), Y(yAfter));
  }
  ctx.stroke();
  ctx.fillStyle = '#162033'; ctx.font = '12px system-ui';
  for (let i=0;i<=5;i++) ctx.fillText((i/5).toFixed(1), 18, Y(i/5)+4);
}

function render() {
  const data = parseData();
  const n = data.length;
  const minX = Number(els.minX.value), maxX = Number(els.maxX.value), s = Math.round(Number(els.intervalCount.value));
  const alpha = Number(els.alpha.value);
  if (n < 2 || !Number.isFinite(minX) || !Number.isFinite(maxX) || minX >= maxX || s < 3) return;
  const mx = mean(data), s2 = sampleVariance(data, mx), st = Math.sqrt(s2), med = median(data);
  const bins = buildIntervals(data, minX, maxX, s);
  const modeG = groupedMode(bins), medG = groupedMedian(bins, n);
  const t = tCritical95(n-1), ciHalf = t * st / Math.sqrt(n);
  els.stats.innerHTML = [
    ['n', n], ['x̄', mx.toFixed(4)], ['S*²', s2.toFixed(4)], ['S*', st.toFixed(4)],
    ['Me по выборке', med.toFixed(4)], ['Mo по группам', modeG.toFixed(4)], ['Me по группам', medG.toFixed(4)], ['ДИ 95%', `(${(mx-ciHalf).toFixed(4)}; ${(mx+ciHalf).toFixed(4)})`]
  ].map(([k,v])=>`<div class="stats-card"><span>${k}</span><b>${v}</b></div>`).join('');

  const sorted = [...data].sort((a,b)=>a-b);
  let chi = 0;
  const rows = bins.map((b,i)=>{
    const p = b.count / n;
    const density = p / (b.right-b.left);
    const zL = i === 0 ? -Infinity : (b.left - mx) / st;
    const zR = i === bins.length-1 ? Infinity : (b.right - mx) / st;
    const theoP = (zR === Infinity ? 1 : normalCdf(zR)) - (zL === -Infinity ? 0 : normalCdf(zL));
    const expected = n * theoP;
    const part = expected > 0 ? (b.count - expected) ** 2 / expected : 0;
    chi += part;
    const fstar = empiricalCdfAt(sorted, b.right);
    return { ...b, p, density, expected, part, fstar };
  });
  const df = Math.max(1, s - 1 - 2);
  const chiCrit = chiSquareCritical(alpha, df);
  const accepted = chi < chiCrit;

  els.table.innerHTML = `<thead><tr><th>i</th><th>Интервал</th><th>mᵢ</th><th>Pᵢ*=mᵢ/n</th><th>Pᵢ*/h</th><th>F*(xᵢ₊₁)</th><th>mᵢ′ норм.</th><th>Вклад χ²</th></tr></thead><tbody>` +
    rows.map((r,i)=>`<tr><td>${i+1}</td><td>(${r.left.toFixed(2)}; ${r.right.toFixed(2)}]</td><td>${r.count}</td><td>${r.p.toFixed(4)}</td><td>${r.density.toFixed(4)}</td><td>${r.fstar.toFixed(4)}</td><td>${r.expected.toFixed(3)}</td><td>${r.part.toFixed(4)}</td></tr>`).join('') + '</tbody>';

  els.pearson.className = `result-box ${accepted ? 'good' : 'bad'}`;
  els.pearson.innerHTML = `<h3>Итог проверки гипотезы по критерию Пирсона</h3>
    <p>H₀: исследуемая случайная величина имеет нормальное распределение. H₁: распределение не является нормальным.</p>
    <p>χ²<sub>набл</sub> = <strong>${chi.toFixed(4)}</strong>; k = s − 1 − r = ${s} − 1 − 2 = <strong>${df}</strong>; χ²<sub>кр</sub>(α=${alpha}, k=${df}) ≈ <strong>${chiCrit.toFixed(4)}</strong>.</p>
    <p class="${accepted ? 'ok' : 'fail'}">${accepted ? 'Нет оснований отвергать H₀: данные согласуются с нормальным распределением.' : 'H₀ отвергается: данные плохо согласуются с нормальным распределением.'}</p>`;

  drawHistogram(bins, n);
  drawEcdf(sorted, minX, maxX);
}

els.rebuild.addEventListener('click', render);
els.loadTz.addEventListener('click', () => {
  els.loadTz.classList.add('active'); els.loadOriginal.classList.remove('active');
  els.minX.value = -4; els.maxX.value = 16; els.intervalCount.value = 10; els.alpha.value = 0.05;
  setData(generateDataFromGroups(originalGroups, 100)); render();
});
els.loadOriginal.addEventListener('click', () => {
  els.loadOriginal.classList.add('active'); els.loadTz.classList.remove('active');
  els.minX.value = -4; els.maxX.value = 16; els.intervalCount.value = 5; els.alpha.value = 0.05;
  setData(generateDataFromGroups(originalGroups)); render();
});
['minX','maxX','intervalCount','alpha','rawData'].forEach(id => els[id].addEventListener('input', render));

setData(generateDataFromGroups(originalGroups, 100));
render();
