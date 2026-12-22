// 図を SVG の文字列として描く。画面にも、保存する SVG・PNG にも同じものを使う。
{
  const MT = (globalThis.MT ??= {});
  const INK = "#16211f", MUTED = "#5f6b73", GRAY = "#d3d9de", TRNA = "#e4e9ec", LINE = "#aab3b9";
  const FONT = { ja: "BIZ UDPGothic, Hiragino Sans, Meiryo, sans-serif", en: "Arial, Helvetica, sans-serif" };
  MT.FONT = FONT;
  // 名前を置く場所の候補。環に近く、遺伝子の正面に近い順(外へ何段ずらすか、環に沿って何ラジアンずらすか)
  const SPOTS = [0, 1, 2, 3].flatMap((k) => [0, 0.07, -0.07, 0.14, -0.14, 0.21, -0.21, 0.28, -0.28, 0.36, -0.36, 0.45, -0.45].map((d) => [k, d])).sort((a, b) => a[0] + Math.abs(a[1]) * 9 - b[0] - Math.abs(b[1]) * 9);
  const crosses = (line, b) => line.some(([x, y]) => x > b[0] && x < b[2] && y > b[1] && y < b[3]);
  const WORD = {
    ja: { none: "の注釈なし", len: "bp は primer を除いた長さ", wide: "領域が広すぎるため拡大できません", pick: "拡大する領域を選んでください" },
    en: { none: "not annotated", len: "bp: length excluding primers", wide: "Selected region is too wide to enlarge", pick: "Select a region to enlarge" },
  };

  // 領域の色。環でも操作画面でも同じ色を使う
  MT.color = (n) => (/rRNA/.test(n) ? "#d1480a" : /^CO/.test(n) ? "#1f6fb2" : /^ND/.test(n) ? "#6fb3dd" : /^ATP/.test(n) ? "#0f9471" : /^Cytb/.test(n) ? "#b8568f" : /^Control/.test(n) ? "#5d6870" : "#8a7a52");
  const textColor = (n) => (/^ND/.test(n) ? "#2476a3" : MT.color(n)); // 明るい青は文字だけ濃くする
  const onColor = (n) => (/^ND/.test(n) ? INK : "#ffffff");

  // 文字の幅。ブラウザでは app.js が実測の関数に置き換える
  MT.measure = (s, size, bold) => [...s].reduce((w, c) => w + (c.charCodeAt(0) > 255 ? 1 : 0.58), 0) * size * (bold ? 1.06 : 1);

  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => `&#${c.charCodeAt(0)};`);
  const f1 = (v) => +v.toFixed(1);
  const pt = (c, r, a) => `${f1(c[0] + r * Math.cos(a))} ${f1(c[1] + r * Math.sin(a))}`;
  const num = (n) => n.toLocaleString("en-US");
  const text = (x, y, s, { z = 30, fill = INK, a = "middle", b = 0, i = 0 } = {}) =>
    `<text x="${f1(x)}" y="${f1(y)}" font-size="${f1(z)}" fill="${fill}" text-anchor="${a}"${b ? ' font-weight="700"' : ""}${i ? ' font-style="italic"' : ""}>${esc(s)}</text>`;

  // 選んだ領域を、近いもの(間が 1,000 bp 以内)どうしでまとめる。拡大図はこのまとまりごとに描く
  MT.clusters = (g, hi) => {
    const L = g.L, xs = g.f.filter((x) => hi.includes(x.n)).sort((a, b) => a.s - b.s), out = [];
    for (const x of xs) {
      const z = out.at(-1), len = MT.span(x.s, x.e, L);
      const gap = z ? x.s - (z.s + z.len) : Infinity;
      if (gap <= 1000) { z.len = Math.max(z.len, x.s - z.s + len); z.names.add(x.n); }
      else out.push({ s: x.s, len, names: new Set([x.n]) });
    }
    if (out.length > 1) { // 起点をまたいだ先とつながるか
      const z = out.at(-1), a = out[0];
      if (a.s + L - (z.s + z.len) <= 1000) {
        z.len = Math.max(z.len, a.s + L - z.s + a.len);
        a.names.forEach((n) => z.names.add(n));
        out.shift();
      }
    }
    return out.map((c) => ({ s: c.s, len: Math.min(c.len, L), names: [...c.names], wide: c.len > L * 0.5 }));
  };

  // 遺伝子 1 つ分の弧。向きのあるものは先をとがらせる
  function arc(c, r0, r1, a0, a1, d, fill, attr) {
    const g = Math.min(1.2 / r1, (a1 - a0) * 0.2);
    a0 += g; a1 -= g;
    const tip = d ? Math.min((a1 - a0) * 0.45, 18 / r1) : 0, m = (r0 + r1) / 2;
    const b0 = d < 0 ? a0 + tip : a0, b1 = d > 0 ? a1 - tip : a1, big = b1 - b0 > Math.PI ? 1 : 0;
    return `<path d="M${pt(c, r1, b0)}A${r1} ${r1} 0 ${big} 1 ${pt(c, r1, b1)}${d > 0 ? "L" + pt(c, m, a1) : ""}L${pt(c, r0, b1)}A${r0} ${r0} 0 ${big} 0 ${pt(c, r0, b0)}${d < 0 ? "L" + pt(c, m, a0) : ""}Z" fill="${fill}"${attr}/>`;
  }

  function ring(g, o, { c, R, w, rot = 1, z, zc, few, W, H }) {
    const L = g.L, hi = o.hi, any = hi.length > 0;
    const A = (b) => ((b - rot) / L) * 2 * Math.PI - Math.PI / 2;
    const live = (n) => (o.live ? ` data-n="${esc(n)}"` : "");
    let s = `<circle cx="${c[0]}" cy="${c[1]}" r="${R - w / 2}" fill="none" stroke="${LINE}" stroke-width="3"/>`;
    for (const x of [...g.f].sort((a, b) => hi.includes(a.n) - hi.includes(b.n))) {
      const t = x.k === "tRNA";
      if (t && !o.trna) continue;
      const a0 = A(x.s), a1 = a0 + (MT.span(x.s, x.e, L) / L) * 2 * Math.PI;
      const fill = t ? (any ? TRNA : "#c3cad0") : !any || hi.includes(x.n) ? MT.color(x.n) : GRAY;
      s += arc(c, R - w, R, a0, a1, /CDS|rRNA/.test(x.k) ? x.d : 0, fill, t ? "" : live(x.n));
    }
    // 名前。長い遺伝子から置き、重なるものはずらして線でつなぐ。選んだ領域は先に大きく置く
    const placed = o.credit ? [{ box: [W - 24 - Math.max(...o.credit.map((t) => MT.measure(t, 20))) - 10, H - 70, W, H], line: [] }] : [], len = (x) => MT.span(x.s, x.e, L);
    const list = g.f.filter((x) => x.k !== "tRNA" && !(few && (hi.includes(x.n) || len(x) < 600)))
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
          + text(px, y, x.n, { z: size, a: an, b: on, fill: on ? textColor(x.n) : any ? MUTED : INK }) };
        best ??= it;
        const hit = placed.some((t) => (box[0] < t.box[2] && box[2] > t.box[0] && box[1] < t.box[3] && box[3] > t.box[1]) || crosses(line, t.box) || crosses(t.line, box));
        if (!hit) { best = it; best.ok = true; break; }
      }
      // 置く場所がないとき、小さい環の名前と、強調していない灰色の名前は省く
      if (!best.ok && (few || (any && !on))) continue;
      placed.push(best);
      s += o.live ? `<g${live(x.n)}>${best.svg()}</g>` : best.svg();
    }
    const [genus, ...rest] = g.sp.split(" "), inner = (R - w) * 1.7;
    const fit = (t, size) => Math.min(size, (size * inner) / MT.measure(t, size));
    return s + text(c[0], c[1] - zc * 0.95, genus, { z: fit(genus, zc), i: 1 }) + text(c[0], c[1] + zc * 0.25, rest.join(" "), { z: fit(rest.join(" ") || "x", zc), i: 1 })
      + text(c[0], c[1] + zc * 1.45, `${num(L)} bp`, { z: zc * 0.75, fill: MUTED });
  }

  function zoom(g, o, cl, W, H) {
    const L = g.L, z = 30 * o.scale, word = WORD[o.lang], dist = (a, b) => MT.dist(a, b, L);
    if (!cl) return text(W / 2, H / 2, o.hi.length ? `${o.hi.join(", ")} ${word.none}` : word.pick, { z: 40 });
    if (cl.wide) return text(W / 2, H / 2, word.wide, { z: 40 });
    const pad = Math.max(110, cl.len * 0.12), lo = ((cl.s - pad - 1 + L) % L) + 1, span = cl.len + 2 * pad;
    const x0 = 100, x1 = 1500, k = (x1 - x0) / span;

    // primer を、名前が重ならないように段に分ける
    const rows = [];
    for (const p of o.primers) {
      const u = x0 + dist(lo, p.s) * k, v = u + MT.span(p.s, p.e, L) * k;
      if (dist(lo, p.s) + MT.span(p.s, p.e, L) > span) continue;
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
    const step = z * 2.3, ty = Math.max(230, 34 + rows.length * step + 14), th = 64;
    const c = [W / 2, 655], R = 188, w = 38, h = (cl.len / L) * Math.PI, up = -Math.PI / 2;
    const gx0 = x0 + pad * k, gx1 = gx0 + cl.len * k;
    let s = `<path d="M${pt(c, R + 3, up - h)}L${f1(gx0)} ${ty + th}L${f1(gx1)} ${ty + th}L${pt(c, R + 3, up + h)}A${R + 3} ${R + 3} 0 ${h * 2 > Math.PI ? 1 : 0} 0 ${pt(c, R + 3, up - h)}Z" fill="#eef1f3"/>`;
    s += `<path d="M${x0} ${ty + th / 2}H${x1}" stroke="${LINE}" stroke-width="4"/>`;
    let names = "";
    for (const y of [...g.f].sort((a, b) => o.hi.includes(a.n) - o.hi.includes(b.n))) {
      const t = y.k === "tRNA", len = MT.span(y.s, y.e, L), d0 = dist(lo, y.s), d1 = d0 + len;
      if (t && !o.trna) continue;
      const seen = d0 < span ? [d0, Math.min(d1, span)] : d1 > L ? [0, Math.min(d1 - L, span)] : null;
      if (!seen) continue;
      const u = x0 + seen[0] * k + 1, v = x0 + seen[1] * k - 1, bw = v - u, m = ty + th / 2, on = o.hi.includes(y.n);
      if (bw < 3) continue;
      const tip = on && /CDS|rRNA/.test(y.k) && d0 < span && d1 <= span ? Math.min(26, bw * 0.4) : 0, i = on ? 0 : 8;
      const P = [[y.d < 0 ? u + tip : u, ty + i], [y.d > 0 ? v - tip : v, ty + i], ...(tip && y.d > 0 ? [[v, m]] : []), [y.d > 0 ? v - tip : v, ty + th - i], [y.d < 0 ? u + tip : u, ty + th - i], ...(tip && y.d < 0 ? [[u, m]] : [])];
      s += `<polygon points="${P.map((q) => q.map(f1).join(" ")).join(" ")}" fill="${on ? MT.color(y.n) : t ? TRNA : GRAY}"/>`;
      const full = `${y.n}  ${num(len)} bp`, size = on ? z * 1.2 : z * 0.72, ok = (q) => MT.measure(q, size, on) < bw - tip * 2 - 10;
      if (on && ok(full)) names += text((u + v) / 2, m + size * 0.36, full, { z: size, b: 1, fill: onColor(y.n) });
      else if (ok(y.n)) names += text((u + v) / 2, m + size * 0.36, y.n, { z: size, b: on, fill: on ? onColor(y.n) : MUTED });
      else if (on) names += text((u + v) / 2, ty + th + z * 1.05, y.n, { z: z * 0.95, b: 1, fill: textColor(y.n) });
    }
    rows.forEach((row, r) => {
      const y = ty - 26 - (rows.length - 1 - r) * step;
      for (const { p, u, v, mid, label, size } of row) {
        const a = (p.d > 0 ? p.lf : p.lr) * k, b = (p.d > 0 ? p.lr : p.lf) * k;
        s += `<rect x="${f1(u)}" y="${ty}" width="${f1(v - u)}" height="${th}" fill="#ffffff" fill-opacity="0.26"/>`;
        s += `<path d="M${f1(u)} ${y}V${ty}M${f1(v)} ${y}V${ty}" stroke="${INK}" stroke-width="2" stroke-dasharray="4 6"/><path d="M${f1(u + a)} ${y}H${f1(v - b)}" stroke="${INK}" stroke-width="5"/>`;
        s += `<polygon points="${f1(u)} ${y - 12} ${f1(u + a)} ${y} ${f1(u)} ${y + 12}" fill="${INK}"/><polygon points="${f1(v)} ${y - 12} ${f1(v - b)} ${y} ${f1(v)} ${y + 12}" fill="${INK}"/>`;
        names += text(mid, y - 20, label, { z: size, b: 1 });
      }
    });
    if (rows.length) names += text(24, H - 18, word.len, { z: 20, a: "start", fill: MUTED });
    return s + names + ring(g, o, { c, R, w, rot: cl.s + cl.len / 2, z: 25 * o.scale, zc: 28, few: 1, W, H });
  }

  // o: view(ring|zoom) hi primers cluster shape(wide|square) lang scale trna bg(white|none) credit live
  MT.draw = (g, opt) => {
    const o = { view: "ring", hi: [], primers: [], shape: "wide", lang: "ja", scale: 1, trna: true, bg: "white", credit: null, live: false, ...opt };
    const square = o.view === "ring" && o.shape === "square", W = square ? 1200 : 1600, H = square ? 1200 : 900;
    const body = o.view === "zoom" ? zoom(g, o, o.cluster, W, H)
      : ring(g, o, { c: [W / 2, square ? 590 : 445], R: square ? 370 : 300, w: square ? 70 : 58, z: (square ? 34 : 30) * o.scale, zc: square ? 50 : 40, W, H });
    const svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="${FONT[o.lang]}">`
      + (o.bg === "white" ? `<rect width="${W}" height="${H}" fill="#ffffff"/>` : "") + body
      + (o.credit || []).map((t, i, all) => text(W - 24, H - 18 - (all.length - 1 - i) * 26, t, { z: 20, a: "end", fill: MUTED })).join("") + "</svg>";
    return { svg, W, H };
  };
}
