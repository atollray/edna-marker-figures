// 図を SVG の文字列として描く。画面にも、保存する SVG・PNG にも同じものを使う。
{
  const MT = (globalThis.MT ??= {});
  const INK = "#16211f", MUTED = "#5f6b73", GRAY = "#d3d9de", TRNA = "#e4e9ec", LINE = "#aab3b9";
  const FONT = "Arial, Helvetica, sans-serif";
  MT.FONT = FONT;
  // 名前を置く場所の候補。環に近く、遺伝子の正面に近い順(外へ何段ずらすか、環に沿って何ラジアンずらすか)
  const SPOTS = [0, 1, 2, 3].flatMap((k) => [0, 0.07, -0.07, 0.14, -0.14, 0.21, -0.21, 0.28, -0.28, 0.36, -0.36, 0.45, -0.45].map((d) => [k, d])).sort((a, b) => a[0] + Math.abs(a[1]) * 9 - b[0] - Math.abs(b[1]) * 9);
  const crosses = (line, b) => line.some(([x, y]) => x > b[0] && x < b[2] && y > b[1] && y < b[3]);
  const WORD = { none: "not annotated", len: "bp: length excluding primers", wide: "Selected region is too wide to enlarge", pick: "Select a region to enlarge" }; // 図の中の文字は英語だけにする

  // 領域の色。環でも操作画面でも同じ色を使う
  const RDNA = { "18S rRNA": "#d1480a", "5.8S rRNA": "#b8568f", "28S rRNA": "#1f6fb2", ITS1: "#0f9471", ITS2: "#0f9471", "5' ETS": "#5d6870", "3' ETS": "#5d6870" };
  const CP = { "trnL intron": "#d1480a", rbcL: "#1f6fb2", matK: "#b8568f", "trnH–psbA": "#0f9471" };
  MT.color = (n) => (/^V\d$/.test(n) ? "#d1480a" : "") || RDNA[n] || CP[n] || (/rRNA/.test(n) ? "#d1480a" : /^CO/.test(n) ? "#1f6fb2" : /^ND/.test(n) ? "#6fb3dd" : /^ATP/.test(n) ? "#0f9471" : /^Cytb/.test(n) ? "#b8568f" : /^Control/.test(n) ? "#5d6870" : "#8a7a52");
  const textColor = (n) => (/^ND/.test(n) ? "#2476a3" : MT.color(n)); // 明るい青は文字だけ濃くする
  const onColor = (n) => (/^ND/.test(n) ? INK : "#ffffff");

  // 文字の幅。ブラウザでは app.js が実測の関数に置き換える
  MT.measure = (s, size, bold) => [...s].reduce((w, c) => w + (c.charCodeAt(0) > 255 ? 1 : 0.58), 0) * size * (bold ? 1.06 : 1);

  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => `&#${c.charCodeAt(0)};`);
  const f1 = (v) => +v.toFixed(1);
  const pt = (c, r, a) => `${f1(c[0] + r * Math.cos(a))} ${f1(c[1] + r * Math.sin(a))}`;
  const num = (n) => n.toLocaleString("en-US");
  const text = (x, y, s, { z = 30, fill = INK, a = "middle", b = 0, i = 0, g = 0 } = {}) =>
    `<text x="${f1(x)}" y="${f1(y)}" font-size="${f1(z)}" fill="${fill}" text-anchor="${a}"${b ? ' font-weight="700"' : ""}${i ? ' font-style="italic"' : ""}>${g ? esc(s).replace(/^\S+/, '<tspan font-style="italic">$&</tspan>') : esc(s)}</text>`; // g: 先頭の遺伝子名だけ斜体

  // 選んだ領域を、近いもの(間が 1,000 bp 以内)どうしでまとめる。拡大図はこのまとまりごとに描く
  MT.clusters = (g, hi) => {
    const L = g.L, line = g.locus === "rdna", xs = g.f.filter((x) => hi.includes(x.n)).sort((a, b) => a.s - b.s), out = [];
    for (const x of xs) {
      const z = out.at(-1), len = MT.span(x.s, x.e, L);
      const gap = z ? x.s - (z.s + z.len) : Infinity;
      if (gap <= 1000) { z.len = Math.max(z.len, x.s - z.s + len); z.names.add(x.n); }
      else out.push({ s: x.s, len, names: new Set([x.n]) });
    }
    if (out.length > 1 && !line) { // 起点をまたいだ先とつながるか
      const z = out.at(-1), a = out[0];
      if (a.s + L - (z.s + z.len) <= 1000) {
        z.len = Math.max(z.len, a.s + L - z.s + a.len);
        a.names.forEach((n) => z.names.add(n));
        out.shift();
      }
    }
    return out.map((c) => ({ s: c.s, len: Math.min(c.len, L), names: [...c.names], wide: !line && c.len > L * 0.5 }));
  };

  // primer に挟まれた部分の中央が、まとまりの中にあるか
  MT.inCluster = (g, cl, h) => (g.locus === "rdna" ? (h.s + h.e) / 2 >= cl.s && (h.s + h.e) / 2 < cl.s + cl.len : g.locus === "cp" ? MT.dist(cl.s, h.s + Math.floor(MT.span(h.s, h.e, g.L) / 2), g.L) < cl.len : MT.dist(cl.s, h.s, g.L) + h.ins / 2 < cl.len);

  // 遺伝子 1 つ分の弧。向きのあるものは先をとがらせる
  function arc(c, r0, r1, a0, a1, d, fill, attr) {
    const g = Math.min(1.2 / r1, (a1 - a0) * 0.2);
    a0 += g; a1 -= g;
    const tip = d ? Math.min((a1 - a0) * 0.45, 18 / r1) : 0, m = (r0 + r1) / 2;
    const b0 = d < 0 ? a0 + tip : a0, b1 = d > 0 ? a1 - tip : a1, big = b1 - b0 > Math.PI ? 1 : 0;
    return `<path d="M${pt(c, r1, b0)}A${r1} ${r1} 0 ${big} 1 ${pt(c, r1, b1)}${d > 0 ? "L" + pt(c, m, a1) : ""}L${pt(c, r0, b1)}A${r0} ${r0} 0 ${big} 0 ${pt(c, r0, b0)}${d < 0 ? "L" + pt(c, m, a0) : ""}Z" fill="${fill}"${attr}/>`;
  }

  function ring(g, o, { c, R, w, rot = 1, z, zc, few, W, H }) {
    const L = g.L, hi = o.hi, any = hi.length > 0, cp = g.locus === "cp";
    const A = (b) => ((b - rot) / L) * 2 * Math.PI - Math.PI / 2;
    const live = (n) => (o.live ? ` data-n="${esc(n)}"` : "");
    let s = `<circle cx="${c[0]}" cy="${c[1]}" r="${R - w / 2}" fill="none" stroke="${LINE}" stroke-width="3"/>`;
    for (const x of [...g.f].sort((a, b) => hi.includes(a.n) - hi.includes(b.n) || (a.m || 0) - (b.m || 0))) {
      const t = x.k === "tRNA", back = cp && !x.m; // 葉緑体では、マーカー領域のほかは灰色で名前を付けない
      if (t && !o.trna) continue;
      const a0 = A(x.s), a1 = a0 + (MT.span(x.s, x.e, L) / L) * 2 * Math.PI;
      const fill = t ? (any || cp ? TRNA : "#c3cad0") : back ? GRAY : !any || hi.includes(x.n) ? MT.color(x.n) : GRAY;
      s += arc(c, R - w, R, a0, a1, /CDS|rRNA/.test(x.k) && !back ? x.d : 0, fill, t || back ? "" : live(x.n));
    }
    if (cp) { // 内側に IR(太い線)と、LSC・SSC(細い線)
      const r = R - w - (few ? 12 : 24), line = (s0, e0, sw, col) => { const a0 = A(s0), a1 = a0 + (MT.span(s0, e0, L) / L) * 2 * Math.PI; return `<path d="M${pt(c, r, a0)}A${r} ${r} 0 ${a1 - a0 > Math.PI ? 1 : 0} 1 ${pt(c, r, a1)}" fill="none" stroke="${col}" stroke-width="${sw}"/>`; };
      const tag = (s0, e0, name) => { const a = A(s0) + (MT.span(s0, e0, L) / L) * Math.PI, q = r - 14 - z * 0.75; return few ? "" : text(c[0] + q * Math.cos(a), c[1] + q * Math.sin(a) + z * 0.28, name, { z: z * 0.8, fill: MUTED }); };
      if (g.ir.length === 2) {
        const [p, q] = g.ir, gaps = [[(p.e % L) + 1, ((q.s - 2 + L) % L) + 1], [(q.e % L) + 1, ((p.s - 2 + L) % L) + 1]].sort((a, b) => MT.span(...b, L) - MT.span(...a, L));
        gaps.forEach(([a, b], n) => { s += line(a, b, 3, LINE) + tag(a, b, n ? "SSC" : "LSC"); });
        g.ir.forEach((x) => { s += line(x.s, x.e, few ? 8 : 12, "#8b979e") + tag(x.s, x.e, "IR"); });
      }
    }
    // 名前。長い遺伝子から置き、重なるものはずらして線でつなぐ。選んだ領域は先に大きく置く
    const placed = o.credit ? [{ box: [W - 24 - Math.max(...o.credit.map((t) => MT.measure(t, 20))) - 10, H - 70, W, H], line: [] }] : [], len = (x) => MT.span(x.s, x.e, L);
    const list = g.f.filter((x) => MT.isRegion(g, x) && !(few && (hi.includes(x.n) || (!cp && len(x) < 600))))
      .sort((a, b) => hi.includes(b.n) - hi.includes(a.n) || len(b) - len(a));
    for (const x of list) {
      const on = hi.includes(x.n), a = A(x.s) + (len(x) / L) * Math.PI;
      let best = null;
      for (const [k, da] of few ? [[0, 0]] : SPOTS) {
        const r = R + 20 + k * z * 1.2, b = a + da, cs = Math.cos(b), sn = Math.sin(b), px = c[0] + r * cs;
        const an = cs > 0.25 ? "start" : cs < -0.25 ? "end" : "middle", room = an === "start" ? W - 12 - px : an === "end" ? px - 12 : W;
        let size = (on ? 1.4 : 1) * z, tw = MT.measure(x.n, size, on);
        if (tw > room) { size = Math.max(z * 0.8, (size * room) / tw); tw = MT.measure(x.n, size, on); }
        const y = Math.max(size + 4, Math.min(H - 14, c[1] + r * sn + size * 0.36 + sn * size * 0.4));
        const x0 = an === "start" ? px : an === "end" ? px - tw : px - tw / 2;
        const box = [x0 - 8, y - size * 0.84, x0 + tw + 8, y + size * 0.2];
        const p0 = [c[0] + (R + 4) * Math.cos(a), c[1] + (R + 4) * Math.sin(a)], p1 = [c[0] + (r - 6) * cs, c[1] + (r - 6) * sn];
        const line = k || da ? [0, 0.2, 0.4, 0.6, 0.8, 1].map((t) => p0.map((v, i) => v + (p1[i] - v) * t)) : [];
        const it = { box, line, svg: () => (line.length ? `<path d="M${p0.map(f1).join(" ")}L${p1.map(f1).join(" ")}" stroke="${on ? MT.color(x.n) : LINE}" stroke-width="${on ? 3 : 2}"/>` : "")
          + text(px, y, x.n, { z: size, a: an, b: on, g: cp, fill: on ? textColor(x.n) : any ? MUTED : INK }) };
        best ??= it;
        const hit = placed.some((t) => (box[0] < t.box[2] && box[2] > t.box[0] && box[1] < t.box[3] && box[3] > t.box[1]) || crosses(line, t.box) || crosses(t.line, box));
        if (!hit) { best = it; best.ok = true; break; }
      }
      // 置く場所がないとき、小さい環の名前と、強調していない灰色の名前は省く
      if (!best.ok && (few || (any && !on))) continue;
      placed.push(best);
      s += o.live ? `<g${live(x.n)}>${best.svg()}</g>` : best.svg();
    }
    const [genus, ...rest] = g.sp.split(" "), inner = (R - w) * (cp && !few ? 0.95 : cp ? 1.5 : 1.7);
    const fit = (t, size) => Math.min(size, (size * inner) / MT.measure(t, size));
    return s + text(c[0], c[1] - zc * 0.95, genus, { z: fit(genus, zc), i: 1 }) + text(c[0], c[1] + zc * 0.25, rest.join(" "), { z: fit(rest.join(" ") || "x", zc), i: 1 })
      + text(c[0], c[1] + zc * 1.45, `${num(L)} bp`, { z: zc * 0.75, fill: MUTED });
  }

  // 核の rDNA の 1 単位。両端の点線は、この先に配列が続くことを示す
  const FLANK = 300;
  const unit = (g) => ({ lo: Math.max(1, g.f[0].s - FLANK), hi: Math.min(g.L, Math.max(...g.f.map((x) => x.e)) + FLANK) });
  // 名前の中心を、重ならないように左右へ広げる
  function spread(items, lo, hi, gap) {
    items.sort((a, b) => a.x - b.x);
    items.forEach((it) => { it.m = Math.max(lo + it.w / 2, Math.min(hi - it.w / 2, it.x)); });
    for (let n = 0; n < 200; n++) {
      let moved = false;
      for (let i = 1; i < items.length; i++) {
        const a = items[i - 1], b = items[i], over = a.m + a.w / 2 + gap - (b.m - b.w / 2);
        if (over <= 0.5) continue;
        a.m = Math.max(lo + a.w / 2, a.m - over / 2);
        b.m = Math.min(hi - b.w / 2, b.m + over / 2);
        moved = true;
      }
      if (!moved) break;
    }
  }

  // x0〜x1 の幅に単位を描く。small は拡大図の下に置く小さい図
  function strip(g, o, { x0, x1, y, h, z, small, W }) {
    const { lo, hi } = unit(g), k = (x1 - x0) / (hi - lo + 1), X = (b) => x0 + (b - lo) * k, any = o.hi.length > 0, cy = y + h / 2;
    let s = `<path d="M${x0} ${cy}H${x1}" stroke="${LINE}" stroke-width="4"/><path d="M${x0 - 50} ${cy}H${x0}M${x1} ${cy}H${x1 + 50}" stroke="${LINE}" stroke-width="4" stroke-dasharray="4 8"/>`;
    const up = [], down = [];
    let names = "";
    for (const f of g.f) {
      const u = X(f.s), v = X(f.e + 1), gene = f.k === "rRNA", on = o.hi.includes(f.n), i = gene ? 0 : h * (/ETS/.test(f.n) ? 0.34 : 0.2), m = (u + v) / 2, c = MT.color(f.n);
      const e = Math.min(1, (v - u) * 0.1), tip = gene && !(f.p && f.e === g.L) ? Math.min(h * 0.32, (v - u) * 0.4) : 0; // 配列の端で切れている遺伝子は、とがらせない
      const live = o.live ? ` data-n="${esc(f.n)}"` : "";
      s += `<polygon points="${f1(u + e)} ${f1(y + i)} ${f1(v - e - tip)} ${f1(y + i)}${tip ? ` ${f1(v - e)} ${f1(cy)}` : ""} ${f1(v - e - tip)} ${f1(y + h - i)} ${f1(u + e)} ${f1(y + h - i)}" fill="${!any || on ? c : gene ? GRAY : TRNA}"${live}/>`;
      const size = on && !small ? z * 1.25 : z, bp = f.p ? "partial" : `${num(MT.span(f.s, f.e, g.L))} bp`, w = Math.max(MT.measure(f.n, size, on), small ? 0 : MT.measure(bp, z * 0.75));
      const it = { f, on, size, bp, x: m, w, live, fill: on ? c : any ? MUTED : INK };
      if (gene && MT.measure(f.n, size, on) < v - u - tip - 16) {
        const white = !any || on, t = text(m - tip / 2, small ? cy + size * 0.36 : cy - size * 0.02, f.n, { z: size, b: on, fill: white ? "#ffffff" : MUTED })
          + (small ? "" : text(m - tip / 2, cy + size * 0.95, bp, { z: z * 0.75, fill: white ? "#ffffff" : MUTED }));
        names += o.live ? `<g${live}>${t}</g>` : t;
      } else if (!small || !any) (/^ITS/.test(f.n) ? up : down).push(it);
    }
    for (const [list, dir] of [[up, -1], [down, 1]]) {
      spread(list, 14, W - 14, 26);
      for (const it of list) {
        const i = it.f.k === "rRNA" ? 0 : h * (/ETS/.test(it.f.n) ? 0.34 : 0.2), y0 = dir < 0 ? y + i - 4 : y + h - i + 4, y1 = dir < 0 ? y - 44 : y + h + 44;
        const base = dir < 0 ? y1 - 12 - (small ? 0 : z * 0.95) : y1 + it.size * 0.85 + 6;
        const t = `<path d="M${f1(it.x)} ${f1(y0)}L${f1(it.m)} ${f1(y1)}" fill="none" stroke="${it.on || !any ? MT.color(it.f.n) : LINE}" stroke-width="${it.on ? 3 : 2}"/>` + text(it.m, base, it.f.n, { z: it.size, b: it.on, fill: it.fill })
          + (small ? "" : text(it.m, base + z * 0.95, it.bp, { z: z * 0.75, fill: MUTED }));
        names += o.live ? `<g${it.live}>${t}</g>` : t;
      }
    }
    return { svg: s + names, X, k };
  }
  const title = (g, W, y, z, sub = "nuclear rDNA") => {
    const size = Math.min(z, (z * (W - 120)) / MT.measure(g.sp, z));
    // 16S では、株名を斜体にしない(Candidatus はその語だけを斜体にする)
    const name = g.locus !== "16s" ? text(W / 2, y, g.sp, { z: size, i: 1 }) : text(W / 2, y, g.sp, { z: size }).replace(/>(Candidatus|\S+ [^\s<]+)/, '><tspan font-style="italic">$1</tspan>');
    return name + text(W / 2, y + z * 1.05, sub, { z: z * 0.65, fill: MUTED });
  };
  function linear(g, o, W, H) {
    const z = 30 * o.scale, h = 110, x0 = 90, x1 = W - 90, y = H / 2 - h / 2 + 10, { svg, k } = strip(g, o, { x0, x1, y, h, z, W });
    const by = H - 34, unitLen = [1000, 500, 200, 100].find((n) => n * k <= W * 0.25) || 50, bar = unitLen * k; // 縮尺
    return svg + title(g, W, H / 2 - 270, 44) + `<path d="M40 ${by}H${f1(40 + bar)}M40 ${by - 8}V${by + 8}M${f1(40 + bar)} ${by - 8}V${by + 8}" stroke="${INK}" stroke-width="3"/>` + text(40, by - 18, `${num(unitLen)} bp`, { z: 24, a: "start" });
  }

  // primer を、名前が重ならないように段に分ける。at は primer の左端の x を返す(図に入らなければ null)
  function primerRows(primers, at, { k, L, W, z }) {
    const rows = [];
    for (const p of primers) {
      const u = at(p), v = u + MT.span(p.s, p.e, L) * k;
      if (u === null) continue;
      const size = z * 1.05, label = `${p.n}  ${num(p.ins)} bp`, half = MT.measure(label, size, 1) / 2;
      const mid = Math.max(half + 14, Math.min(W - half - 14, (u + v) / 2));
      const it = { p, u, v, mid, label, size, half, a: Math.min(u, mid - half) - 14, b: Math.max(v, mid + half) + 14 };
      let row = rows.findIndex((r) => r.every((q) => it.b < q.a || it.a > q.b));
      if (row < 0) row = rows.push([]) - 1;
      rows[row].push(it);
    }
    // 上の段から下りる点線が名前を横切らないように、名前を左右へずらす
    rows.forEach((row, r) => row.forEach((it) => {
      const lines = rows.slice(0, r).flat().flatMap((q) => [q.u, q.v]);
      const free = (m) => m - it.half > 14 && m + it.half < W - 14 && Math.abs(m - (it.u + it.v) / 2) < it.half + (it.v - it.u) / 2
        && !lines.some((x) => Math.abs(x - m) < it.half + 8) && !row.some((q) => q !== it && Math.abs(q.mid - m) < q.half + it.half + 14);
      for (let d = 0; d < 400; d += 6) {
        const m = [it.mid + d, it.mid - d].find(free);
        if (m !== undefined) { it.mid = m; break; }
      }
    }));
    return rows;
  }
  // primer の三角と線。帯の上端は ty、高さは th。light なら、挟まれた部分の帯を明るくする
  function primerMarks(rows, { k, ty, th, step, light = 1 }) {
    let s = "", names = "";
    rows.forEach((row, r) => {
      const y = ty - 26 - (rows.length - 1 - r) * step;
      for (const { p, u, v, mid, label, size } of row) {
        const a = (p.d > 0 ? p.lf : p.lr) * k, b = (p.d > 0 ? p.lr : p.lf) * k;
        if (light) s += `<rect x="${f1(u)}" y="${ty}" width="${f1(v - u)}" height="${th}" fill="#ffffff" fill-opacity="0.26"/>`;
        s += `<path d="M${f1(u)} ${y}V${ty}M${f1(v)} ${y}V${ty}" stroke="${INK}" stroke-width="2" stroke-dasharray="4 6"/><path d="M${f1(u + a)} ${y}H${f1(v - b)}" stroke="${INK}" stroke-width="5"/>`;
        s += `<polygon points="${f1(u)} ${y - 12} ${f1(u + a)} ${y} ${f1(u)} ${y + 12}" fill="${INK}"/><polygon points="${f1(v)} ${y - 12} ${f1(v - b)} ${y} ${f1(v)} ${y + 12}" fill="${INK}"/>`;
        names += text(mid, y - 20, label, { z: size, b: 1 });
      }
    });
    return [s, names];
  }

  // 16S rRNA の全長。可変領域 V1〜V9 を帯の上に色で示し、primer も同じ図に重ねる
  function map16(g, o, W, H) {
    const wide = W > 1400, z = (wide ? 30 : 26) * o.scale, x0 = 80, x1 = W - 80, L = g.L, k = (x1 - x0) / L, X = (b) => x0 + (b - 1) * k, any = o.hi.length > 0;
    // primer の順をすべて試し(4 組まで)、上の段から下りる点線が名前を横切らず、段の少ないものを使う
    const orders = (xs) => (xs.length < 2 ? [xs] : xs.flatMap((x, i) => orders([...xs.slice(0, i), ...xs.slice(i + 1)]).map((r) => [x, ...r])));
    const cost = (rs) => rs.length + 100 * rs.flatMap((row, r) => row.flatMap((it) => rs.slice(0, r).flat().flatMap((q) => [q.u, q.v]).filter((x2) => Math.abs(x2 - it.mid) < it.half + 4))).length;
    const lay = (size) => orders([...o.primers].sort((a, b) => b.ins - a.ins)).map((ps) => primerRows(ps, (p) => X(p.s), { k, L, W, z: size })).reduce((a, b) => (cost(b) < cost(a) ? b : a));
    // どの順でも横切るときは、primer の文字を少し小さくする
    const tries = [z, z * 0.9, z * 0.8], rows = lay(tries.find((size) => cost(lay(size)) < 100) || z), step = z * 2.3, th = 100, ty = Math.max(H / 2 - th / 2, 165 + rows.length * step + 30);
    let s = `<rect x="${x0}" y="${ty}" width="${x1 - x0}" height="${th}" fill="${TRNA}"/>` + text(x0 - 14, ty + th / 2 + 10, "5'", { z: 28, a: "end", fill: MUTED }) + text(x1 + 14, ty + th / 2 + 10, "3'", { z: 28, a: "start", fill: MUTED });
    const items = [];
    for (const f of g.f) {
      const on = o.hi.includes(f.n), u = X(f.s), v = X(f.e + 1), size = on ? z * 1.3 : z, bp = f.p ? "partial" : `${num(f.e - f.s + 1)} bp`;
      s += `<rect x="${f1(u)}" y="${ty}" width="${f1(v - u)}" height="${th}" fill="${!any || on ? MT.color(f.n) : "#b4bec5"}"${o.live ? ` data-n="${f.n}"` : ""}/>`;
      items.push({ f, on, size, bp, x: (u + v) / 2, w: Math.max(MT.measure(f.n, size, on), MT.measure(bp, z * 0.75)) });
    }
    spread(items, 14, W - 14, 10);
    let names = "";
    for (const { f, on, size, bp, x, m } of items) {
      const t = `<path d="M${f1(x)} ${ty + th + 5}L${f1(m)} ${ty + th + 28}" stroke="${on || !any ? MT.color(f.n) : LINE}" stroke-width="${on ? 3 : 2}"/>`
        + text(m, ty + th + 34 + z * 1.05, f.n, { z: size, b: on, fill: on ? MT.color(f.n) : any ? MUTED : INK }) + text(m, ty + th + 34 + z * 2, bp, { z: z * 0.75, fill: MUTED });
      names += o.live ? `<g data-n="${f.n}">${t}</g>` : t;
    }
    const [marks, labels] = primerMarks(rows, { k, ty, th, step, light: 0 }), noted = rows.length && o.note, by = H - (noted ? 74 : 34), bar = 200 * k; // 縮尺
    return s + marks + names + labels + title(g, W, 70, 44, `${g.cp ? "chloroplast " : ""}16S rRNA gene${g.p ? ", partial" : ""} (${num(L)} bp)`)
      + `<path d="M24 ${by}H${f1(24 + bar)}M24 ${by - 8}V${by + 8}M${f1(24 + bar)} ${by - 8}V${by + 8}" stroke="${INK}" stroke-width="3"/>` + text(24, by - 18, "200 bp", { z: 24, a: "start" })
      + (noted ? text(24, H - 18, WORD.len, { z: 20, a: "start", fill: MUTED }) : "");
  }

  function zoom(g, o, cl, W, H) {
    const L = g.L, line = g.locus === "rdna", cp = g.locus === "cp", z = 30 * o.scale, word = WORD, dist = (a, b) => MT.dist(a, b, L);
    if (!cl) return text(W / 2, H / 2, o.hi.length ? `${o.hi.join(", ")} ${word.none}` : word.pick, { z: 40 });
    if (cl.wide) return text(W / 2, H / 2, word.wide, { z: 40 });
    let pad = Math.max(110, cl.len * 0.12), lo = ((cl.s - pad - 1 + L) % L) + 1, span = cl.len + 2 * pad;
    if (line) { // 直線なので、配列の端で止める。領域からはみ出す primer も入れる
      const a = Math.min(cl.s - pad, ...o.primers.map((p) => p.s - 30)), b = Math.max(cl.s + cl.len - 1 + pad, ...o.primers.map((p) => p.e + 30));
      lo = Math.max(1, Math.round(a));
      span = Math.min(L, Math.round(b)) - lo + 1;
      pad = cl.s - lo;
    }
    const x0 = 100, x1 = 1500, k = (x1 - x0) / span;

    const rows = primerRows(o.primers, (p) => (dist(lo, p.s) + MT.span(p.s, p.e, L) > span ? null : x0 + dist(lo, p.s) * k), { k, L, W, z });
    const step = z * 2.3, ty = Math.max(230, 34 + rows.length * step + 14), th = 64;
    const c = [W / 2, 655], R = 188, w = 38, h = (cl.len / L) * Math.PI, up = -Math.PI / 2;
    const gx0 = x0 + pad * k, gx1 = gx0 + cl.len * k;
    const small = line && strip(g, o, { x0: 260, x1: 1340, y: 610, h: 56, z: 25 * o.scale, small: 1, W });
    let s = line ? `<path d="M${f1(small.X(cl.s))} 607L${f1(gx0)} ${ty + th}H${f1(gx1)}L${f1(small.X(cl.s + cl.len))} 607Z" fill="#eef1f3"/>`
      : `<path d="M${pt(c, R + 3, up - h)}L${f1(gx0)} ${ty + th}L${f1(gx1)} ${ty + th}L${pt(c, R + 3, up + h)}A${R + 3} ${R + 3} 0 ${h * 2 > Math.PI ? 1 : 0} 0 ${pt(c, R + 3, up - h)}Z" fill="#eef1f3"/>`;
    s += `<path d="M${x0} ${ty + th / 2}H${x1}" stroke="${LINE}" stroke-width="4"/>`;
    const under = [], covered = cp ? g.f.filter((x) => x.m && o.hi.includes(x.n)).flatMap((x) => MT.within(g, x)) : []; // 選んだ領域の下に隠れる遺伝子には、名前を付けない
    let names = "";
    for (const y of [...g.f].sort((a, b) => o.hi.includes(a.n) - o.hi.includes(b.n))) {
      const t = y.k === "tRNA", len = MT.span(y.s, y.e, L), d0 = dist(lo, y.s), d1 = d0 + len;
      if (t && !o.trna) continue;
      const seen = d0 < span ? [d0, Math.min(d1, span)] : d1 > L ? [0, Math.min(d1 - L, span)] : null;
      if (!seen) continue;
      const u = x0 + seen[0] * k + 1, v = x0 + seen[1] * k - 1, bw = v - u, m = ty + th / 2, on = o.hi.includes(y.n);
      if (bw < 3) continue;
      const tip = on && /CDS|rRNA/.test(y.k) && d0 < span && d1 <= span && !(line && y.p && y.e === L) ? Math.min(26, bw * 0.4) : 0, i = on ? 0 : 8;
      const P = [[y.d < 0 ? u + tip : u, ty + i], [y.d > 0 ? v - tip : v, ty + i], ...(tip && y.d > 0 ? [[v, m]] : []), [y.d > 0 ? v - tip : v, ty + th - i], [y.d < 0 ? u + tip : u, ty + th - i], ...(tip && y.d < 0 ? [[u, m]] : [])];
      s += `<polygon points="${P.map((q) => q.map(f1).join(" ")).join(" ")}" fill="${on ? MT.color(y.n) : t ? TRNA : GRAY}"/>`;
      const full = y.p ? y.n : `${y.n}  ${num(len)} bp`, size = on ? z * 1.2 : z * 0.72, ok = (q) => MT.measure(q, size, on) < bw - tip * 2 - 10;
      if (on && ok(full)) names += text((u + v) / 2, m + size * 0.36, full, { z: size, b: 1, g: cp, fill: onColor(y.n) });
      else if (covered.includes(y)) continue;
      else if (ok(y.n)) names += text((u + v) / 2, m + size * 0.36, y.n, { z: size, b: on, g: cp && y.k !== "rRNA", fill: on ? onColor(y.n) : MUTED });
      else if (on && line) under.push({ x: (u + v) / 2, w: MT.measure(y.n, z * 0.95, 1), y });
      else if (on) names += text((u + v) / 2, ty + th + z * 1.05, y.n, { z: z * 0.95, b: 1, g: cp, fill: textColor(y.n) });
    }
    spread(under, 14, W - 14, 22); // 狭い領域の名前は、下に並べて線でつなぐ
    for (const { x, m, y } of under) names += `<path d="M${f1(x)} ${ty + th + 3}L${f1(m)} ${ty + th + 24}" stroke="${MT.color(y.n)}" stroke-width="3"/>` + text(m, ty + th + 28 + z * 0.8, y.n, { z: z * 0.95, b: 1, fill: MT.color(y.n) });
    const [marks, labels] = primerMarks(rows, { k, ty, th, step });
    s += marks;
    names += labels;
    if (rows.length && o.note) names += text(24, H - 18, word.len, { z: 20, a: "start", fill: MUTED });
    if (line) return s + names + small.svg + title(g, W, 770, 34);
    return s + names + ring(g, o, { c, R, w, rot: cl.s + cl.len / 2, z: 25 * o.scale, zc: 28, few: 1, W, H });
  }

  // o: view(ring|zoom) hi primers cluster shape(wide|square) scale trna note(bp の注記) bg(white|none) credit live
  MT.draw = (g, opt) => {
    const o = { view: "ring", hi: [], primers: [], shape: "wide", scale: 1, trna: true, note: true, bg: "white", credit: null, live: false, ...opt };
    const square = (o.view === "ring" || g.locus === "16s") && o.shape === "square", W = square ? 1200 : 1600, H = square ? 1200 : 900;
    const body = g.locus === "16s" ? map16(g, o, W, H) : o.view === "zoom" ? zoom(g, o, o.cluster, W, H) : g.locus === "rdna" ? linear(g, o, W, H)
      : ring(g, o, { c: [W / 2, square ? 590 : 445], R: square ? 370 : 300, w: square ? 70 : 58, z: (square ? 34 : 30) * o.scale, zc: square ? 50 : 40, W, H });
    const svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="${FONT}">`
      + (o.bg === "white" ? `<rect width="${W}" height="${H}" fill="#ffffff"/>` : "") + body
      + (o.credit || []).map((t, i, all) => text(W - 24, H - 18 - (all.length - 1 - i) * 26, t, { z: 20, a: "end", fill: MUTED })).join("") + "</svg>";
    return { svg, W, H };
  };
}
