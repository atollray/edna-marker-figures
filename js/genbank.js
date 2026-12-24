// GenBank 形式の record から、図に使う遺伝子の位置と配列を取り出す。
// 核の rDNA の record(locus が "rdna")は直線の配列として扱い、反復単位 1 つ分だけを使う。
// 葉緑体の record(locus が "cp")は長いので、配列はマーカー領域とその前後だけを win に残す。マーカー領域には m を付ける。
// 細菌・古細菌と葉緑体の 16S rRNA の record(locus が "16s")は、16S の部分だけを使い、可変領域 V1〜V9 を f に入れる。
{
  const MT = (globalThis.MT ??= {});
  const ROMAN = { i: 1, ii: 2, iii: 3, 1: 1, 2: 2, 3: 3 };
  const CO = { 1: "COI", 2: "COII", 3: "COIII" };

  // 遺伝子名の書き方は record ごとに違うので、1 つの名前にそろえる
  function geneName(kind, gene, product) {
    const g = gene.toLowerCase().replace(/^mt-/, "").replace(/[\s_-]/g, "");
    const p = product.toLowerCase();
    let m;
    if (kind === "rRNA") {
      const t = `${g} ${p}`;
      if (/12s|small|s-rrna|rrns|srrna/.test(t)) return "12S rRNA";
      if (/16s|large|l-rrna|rrnl|lrrna/.test(t)) return "16S rRNA";
      return product || gene || "rRNA";
    }
    if (kind === "tRNA") return product || gene || "tRNA";
    if (/^(cytb|cob|cb)$/.test(g) || /cytochrome[\s-]*b\b/.test(p)) return "Cytb";
    if ((m = g.match(/^cox?(iii|ii|i|[123])$/))) return CO[ROMAN[m[1]]];
    if ((m = p.match(/oxidase\s+(?:subunit\s+)?(iii|ii|i|[123])\b/))) return CO[ROMAN[m[1]]];
    if ((m = g.match(/^na?dh?([1-6]l?)$/))) return "ND" + m[1].toUpperCase();
    if ((m = p.match(/nadh.*?subunit\s*([1-6]l?)\b/))) return "ND" + m[1].toUpperCase();
    if ((m = g.match(/^atp(?:ase)?([689])$/))) return "ATP" + m[1];
    if ((m = p.match(/atp(?:ase| synthase).*?\b([689])\b/))) return "ATP" + m[1];
    return gene || product || "CDS";
  }

  // 核の rDNA の領域の名前。関係のない注釈なら空文字を返す
  function rdnaName(text) {
    const t = text.toLowerCase();
    if (/\b(35|45|47|48)s\b|precursor|contains/.test(t)) return "";
    if (/\b5\.8s/.test(t)) return "5.8S rRNA";
    if (/\b18s|small subunit/.test(t)) return "18S rRNA";
    if (/\b2[568]s|large subunit/.test(t)) return "28S rRNA";
    const m = t.match(/internal transcribed spacer[\s-]*(?:region\s*)?([12])\b|\bits[\s-]*([12])\b/);
    if (m) return "ITS" + (m[1] || m[2]);
    return /external transcribed spacer|\bets\b/.test(t) ? "ETS" : "";
  }
  const COMP = { A: "T", C: "G", G: "C", T: "A", R: "Y", Y: "R", K: "M", M: "K", B: "V", V: "B", D: "H", H: "D" };

  // raw は { n, s, e, d, p(端が欠けている), t(record での書き方) } の並び。rDNA の record でなければ null
  function rdna(raw, seq, L) {
    if (!raw.some((x) => /^(5\.8S|ITS)/.test(x.n) || /\b(18|25|26|28)s/i.test(x.t))) return null;
    const flip = raw.find((x) => /rRNA/.test(x.n))?.d === -1;
    if (flip) { // 18S が左に来るように、配列ごと裏返す
      raw = raw.map((x) => ({ ...x, s: L + 1 - x.e, e: L + 1 - x.s }));
      seq = [...seq].reverse().map((c) => COMP[c] || c).join("");
    }
    raw.sort((a, b) => a.s - b.s || b.e - a.e);
    // 単位が 2 つ以上あれば、領域が最もそろっているものを使う
    const units = [[]];
    for (const x of raw) if (x.n !== "ETS") {
      if (x.n === "18S rRNA" && units.at(-1).length) units.push([]);
      const u = units.at(-1);
      if (!u.some((y) => y.n === x.n)) u.push(x);
    }
    const u = units.reduce((a, b) => (b.length > a.length ? b : a)), at = (n) => u.find((x) => x.n === n);
    if (!u.some((x) => /rRNA/.test(x.n))) return null;
    // 配列の端で切れているのに印(< >)のない record がある。端に接していて短すぎるものは一部とみなす
    const MIN = { "18S rRNA": 1750, "28S rRNA": 3000 };
    for (const x of u) if ((x.s === 1 || x.e === L) && x.e - x.s + 1 < MIN[x.n]) x.p = true;
    const f = u.map((x) => ({ n: x.n, k: /rRNA/.test(x.n) ? "rRNA" : "spacer", s: x.s, e: x.e, d: 1, ...(x.p ? { p: 1 } : {}) }));
    const out = { locus: "rdna" };
    // ITS の注釈がなければ、両隣の rRNA の間とする
    for (const [n, a, b] of [["ITS1", at("18S rRNA"), at("5.8S rRNA")], ["ITS2", at("5.8S rRNA"), at("28S rRNA")]]) {
      if (at(n) || !a || !b || b.s - a.e < 20) continue;
      f.push({ n, k: "spacer", s: a.e + 1, e: b.s - 1, d: 1 });
      out.between = 1;
    }
    for (const x of raw) if (x.n === "ETS") {
      const n = Math.abs(at("18S rRNA")?.s - x.e) < 50 ? "5' ETS" : Math.abs(x.s - at("28S rRNA")?.e) < 50 ? "3' ETS" : "";
      if (n && !f.some((y) => y.n === n)) f.push({ n, k: "spacer", s: x.s, e: x.e, d: 1, ...(x.p ? { p: 1 } : {}) });
    }
    const lsu = at("28S rRNA")?.t.match(/\b2[56]S/i);
    if (lsu) out.lsu = lsu[0].toUpperCase();
    if (flip) out.flip = 1;
    return { ...out, f: f.sort((a, b) => a.s - b.s), seq };
  }

  const AMINO = { Ala: "A", Arg: "R", Asn: "N", Asp: "D", Cys: "C", Gln: "Q", Glu: "E", Gly: "G", His: "H", Ile: "I", Leu: "L", Lys: "K", Met: "M", fMet: "fM", Phe: "F", Pro: "P", Ser: "S", Thr: "T", Trp: "W", Tyr: "Y", Val: "V" };
  // 葉緑体の遺伝子の名前。trnL-UAA や trnL(uaa) は trnL にそろえる
  function plastidName(kind, gene, product) {
    if (kind === "tRNA") {
      const a = product.match(/tRNA-(\w+)/), g = gene.match(/^trn(fM|[A-Z])/i);
      return a && AMINO[a[1]] ? "trn" + AMINO[a[1]] : g ? g[0] : gene || product || "tRNA";
    }
    if (kind === "rRNA") return (product.match(/\d[\d.]*S/i) || [gene || "rRNA"])[0].replace(/s$/, "S") + (/\d[\d.]*S/i.test(product) ? " rRNA" : "");
    if (/^rbcL$/i.test(gene) || (!gene && /ribulose.*bisphosphate carboxylase.*large/i.test(product))) return "rbcL";
    if (/^matK$/i.test(gene) || (!gene && /maturase/i.test(product))) return "matK";
    if (/^psbA$/i.test(gene) || (!gene && /photosystem II.*(\bD1\b|PsbA)/i.test(product))) return "psbA";
    return gene || product || "CDS";
  }

  // 長い逆向き反復(IR)の 2 か所を配列から求める。見つからなければ空の配列
  function invertedRepeat(seq) {
    const L = seq.length, K = 30, STEP = 10, at = new Map(), diag = new Map();
    const rc = [...seq].reverse().map((c) => COMP[c] || c).join("");
    for (let j = 0; j + K <= L; j += 1) { const w = rc.slice(j, j + K); if (at.has(w)) at.get(w).push(j); else at.set(w, [j]); }
    for (let i = 0; i + K <= L; i += STEP) {
      const js = at.get(seq.slice(i, i + K));
      if (js && js.length < 4) for (const j of js) { // 相手の位置との和が一定になるところを数える
        const c = (i + L - 1 - j) % L;
        if (diag.has(c)) diag.get(c).push(i); else diag.set(c, [i]);
      }
    }
    if (!diag.size) return [];
    const top = [...diag].reduce((a, b) => (b[1].length > a[1].length ? b : a))[0], near = (c) => Math.min((c - top + L) % L, (top - c + L) % L) < 200;
    const hits = [...diag].filter(([c, is]) => near(c) && is.length > 20).flatMap(([c, is]) => is.map((i) => [i, c])).sort((a, b) => a[0] - b[0]);
    // 1,000 bp 以上あいたところで分け、2 か所に分かれるものだけを IR とする
    const parts = [];
    for (const h of hits) { if (parts.length && h[0] - parts.at(-1).at(-1)[0] < 1000) parts.at(-1).push(h); else parts.push([h]); }
    if (parts.length > 2 && parts[0][0][0] + L - parts.at(-1).at(-1)[0] < 1000) parts[0] = [...parts.pop(), ...parts[0]];
    const long = parts.filter((p) => p.length * STEP > 2000);
    if (long.length !== 2) return [];
    const same = (i, c) => seq[(i + L) % L] === COMP[seq[(c - i + 2 * L) % L]];
    return long.map((p) => { // 端は 1 塩基ずつ広げて決める
      let [a, ca] = p[0], [b, cb] = p.at(-1);
      b += K - 1;
      for (let n = 0; n < 500 && same(a - 1, ca); n++) a--;
      for (let n = 0; n < 500 && same(b + 1, cb); n++) b++;
      return { s: ((a + L) % L) + 1, e: ((b + L) % L) + 1 };
    });
  }

  function plastid(f, seq, L) {
    const out = { locus: "cp" }, len = (s, e) => MT.span(s, e, L), wrap = (b) => ((b - 1 + 2 * L) % L) + 1;
    for (const x of f) if (x.k === "CDS" && /^(rbcL|matK)$/.test(x.n)) x.m = 1;
    // trnL (UAA) の intron。葉緑体の trnL で intron があるのは UAA だけ
    const ex = f.filter((x) => x.n === "trnL" && x.k === "tRNA" && x.x).sort((a, b) => a.s - b.s);
    if (ex.length === 2 && ex[1].s - ex[0].e > 100) f.push({ n: "trnL intron", k: "spacer", s: ex[0].e + 1, e: ex[1].s - 1, d: ex[0].d, m: 1 });
    else {
      // 注釈がないときは、両側の exon に付く primer c・d の位置から求める(intron は c の先頭から 25、d の端から 49 塩基内側)
      const h = MT.findPrimer({ L, seq }, MT.PRIMERS.find((p) => p.n === "trnL c / d"), { maxmm: 3 });
      if (h && h.ins > 200) {
        f.push({ n: "trnL intron", k: "spacer", s: wrap(h.s + (h.d > 0 ? 25 : 49)), e: wrap(h.e - (h.d > 0 ? 49 : 25)), d: h.d, m: 1 });
        out.byPrimer = 1;
      }
    }
    // trnH と psbA の間。1,500 bp より離れていれば隣どうしではない
    let best = null;
    for (const a of f.filter((x) => x.n === "trnH")) for (const b of f.filter((x) => x.n === "psbA")) for (const [p, q] of [[a, b], [b, a]]) {
      const n = MT.dist(p.e, q.s, L) - 1;
      if (n > 20 && n < 1500 && (!best || n < best.n)) best = { n, s: wrap(p.e + 1), e: wrap(q.s - 1), d: b.d };
    }
    if (best) f.push({ n: "trnH–psbA", k: "spacer", s: best.s, e: best.e, d: best.d, m: 1 });
    out.ir = invertedRepeat(seq);
    // マーカー領域とその前後 1,000 bp の配列。[始まりの位置, 配列]
    const twice = seq + seq, spans = f.filter((x) => x.m).map((x) => { const s = wrap(x.s - 1000); return [s, s + len(x.s, x.e) + 2000]; }).sort((a, b) => a[0] - b[0]), win = [];
    for (const [s, e] of spans) { const z = win.at(-1); if (z && s <= z[1]) z[1] = Math.max(z[1], e); else win.push([s, e]); }
    out.win = win.map(([s, e]) => [s, twice.slice(s - 1, Math.min(e, s + L) - 1)]);
    return { ...out, seq: undefined, f: f.map(({ x, ...y }) => y).sort((a, b) => a.s - b.s) };
  }

  // 可変領域の範囲。大腸菌の 16S rRNA(NR_102804、1,542 bp)での位置。Chakravorty et al. 2007
  const VR = [[69, 99], [137, 242], [433, 497], [576, 682], [822, 879], [986, 1043], [1117, 1173], [1243, 1294], [1435, 1465]];
  // 2 本の配列を並べ、a の各塩基が b の何番目に当たるかを返す(1 から数える。なければ 0)。両端のあまりは減点しない
  function align(a, b) {
    const n = a.length, m = b.length, w = m + 1, from = new Uint8Array((n + 1) * w), at = new Int32Array(n + 1);
    const S = new Int32Array(w), down = new Int32Array(w).fill(-1e6);
    let best = [-1, 0, 0];
    for (let i = 1; i <= n; i++) {
      let diag = 0, right = -1e6;
      for (let j = 1; j <= m; j++) {
        let t = 0;
        if (S[j] - 5 >= down[j] - 1) down[j] = S[j] - 5; else { down[j] -= 1; t |= 4; }
        if (S[j - 1] - 5 >= right - 1) right = S[j - 1] - 5; else { right -= 1; t |= 8; }
        let v = diag + (a[i - 1] === b[j - 1] ? 2 : -2);
        if (down[j] > v) { v = down[j]; t |= 1; }
        if (right > v) { v = right; t = (t & 12) | 2; }
        diag = S[j];
        S[j] = v;
        from[i * w + j] = t;
        if ((i === n || j === m) && v > best[0]) best = [v, i, j];
      }
    }
    let [, i, j] = best, gap = 0;
    while (i && j) {
      const t = from[i * w + j];
      gap ||= t & 3;
      if (!gap) at[i--] = j--;
      else if (gap === 1) { if (!(t & 4)) gap = 0; i--; }
      else { if (!(t & 8)) gap = 0; j--; }
    }
    return at;
  }
  MT.align = align;

  // x は record の中の 16S rRNA { s, e, d, p }
  function ssu(x, seq, L, plastid) {
    let q = seq.slice(x.s - 1, x.e);
    if (x.d < 0) q = [...q].reverse().map((c) => COMP[c] || c).join("");
    const ref = MT.PROK?.[0].seq || q, at = align(ref, q), f = []; // 内蔵の 1 番目が大腸菌。データを作るときだけは自分自身と並べる
    const first = at.findIndex((v) => v > 0), last = at.findLastIndex((v) => v > 0);
    if (first > 0) VR.forEach(([a, b], n) => {
      if (b < first || a > last) return;
      let i = Math.max(a, first), j = Math.min(b, last);
      while (!at[i]) i--;
      while (!at[j]) j++;
      const s = at[i] + (i < a ? 1 : 0), e = at[j] - (j > b ? 1 : 0), p = a < first || b > last;
      if (e - s + 1 >= (p ? 10 : 1)) f.push({ n: `V${n + 1}`, k: "variable", s, e, d: 1, ...(p ? { p: 1 } : {}) });
    });
    return { locus: "16s", L: q.length, seq: q, circular: false, f, ...(x.p ? { p: 1 } : {}), ...(plastid ? { cp: 1 } : {}), ...(q.length < L ? { crop: 1 } : {}) };
  }

  function parseGenBank(text) {
    const locus = text.match(/^LOCUS\s+\S+\s+(\d+) bp(.*)$/m);
    if (!locus) throw new Error(MT.t("GenBank 形式として読めません。"));
    const L = +locus[1];
    const field = (re) => (text.match(re) || [, ""])[1].replace(/\s+/g, " ").trim();
    const org = text.match(/^  ORGANISM\s+(.+)\n((?: {12}.*\n)*)/m) || [, "", ""];
    const seq = ((text.split(/^ORIGIN.*$/m)[1] || "").split("//")[0].match(/[a-z]+/gi) || []).join("").toUpperCase();
    const table = (text.split(/^FEATURES.*$/m)[1] || "").split(/^(?:ORIGIN|CONTIG)/m)[0];
    const lin = org[2].replace(/\s+/g, " ").replace(/\.\s*$/, "").split(";").map((x) => x.trim()).filter(Boolean);
    const feats = [], raw = [], small = [], mito = /organelle="mitochondrion/.test(table), cp = !mito && /organelle="plastid/.test(table), prok = !mito && !cp && /^(Bacteria|Archaea)$/.test(lin[0]);
    for (const block of table.split(/\n(?= {5}\S)/)) {
      const head = block.match(/^\s*(\S+)\s+([\s\S]+)$/);
      if (!head || !/^(CDS|rRNA|tRNA|D-loop|misc_feature|misc_RNA|intron)$/.test(head[1])) continue;
      const [loc, ...quals] = head[2].split(/\n\s+(?=\/)/);
      const q = (k) => {
        const hit = quals.find((x) => x.startsWith(`/${k}=`));
        return hit ? hit.slice(k.length + 2).replace(/\s*\n\s*/g, " ").replace(/^"|"\s*$/g, "").trim() : "";
      };
      if ((prok || (cp && L <= 10000)) && /^(rRNA|misc_feature|misc_RNA)$/.test(head[1])) { // 16S rRNA の record か
        const t = q("product") || q("note") || q("gene"), at = (loc.match(/\d+/g) || []).map(Number);
        if (/\b16S|small subunit ribosomal/i.test(t) && !/contains|precursor|spacer|\b(5|23)S/i.test(t) && at.length) small.push({ s: Math.min(...at), e: Math.max(...at), d: /complement/.test(loc) ? -1 : 1, p: /[<>]/.test(loc) });
      }
      if (prok) continue;
      if (!mito && !cp && /^(rRNA|misc_feature|misc_RNA|intron)$/.test(head[1])) {
        const t = q("product") || q("note") || q("gene"), name = rdnaName(t), at = (loc.match(/\d+/g) || []).map(Number);
        if (name && at.length) raw.push({ n: name, s: Math.min(...at), e: Math.max(...at), d: /complement/.test(loc) ? -1 : 1, p: /[<>]/.test(loc), t });
      }
      if (/^(misc_RNA|intron)$/.test(head[1])) continue;
      let k = head[1], n;
      if (k === "D-loop") [k, n] = ["CR", "Control region"];
      else if (k === "misc_feature") {
        if (!/^(putative |mitochondrial )*(control region|d-?loop|a\+t[ -]rich region|a\+t region)/i.test(q("note"))) continue;
        [k, n] = ["CR", "Control region"];
      } else n = (cp ? plastidName : geneName)(k, q("gene"), q("product"));
      const d = /complement/.test(loc) ? -1 : 1;
      const parts = [...loc.replace(/\s/g, "").matchAll(/<?(\d+)\.\.>?(\d+)/g)].map((m) => ({ s: +m[1], e: +m[2] }));
      parts.sort((a, b) => a.s - b.s);
      // 配列の起点をまたぐ遺伝子は 1 つにつなぐ
      if (parts.length > 1 && parts[0].s === 1 && parts.at(-1).e === L) {
        const last = parts.pop();
        parts[0] = { s: last.s, e: parts[0].e };
      }
      // frameshift で 1〜3 塩基だけずれた join も 1 つにつなぐ
      const merged = [];
      for (const p of parts) {
        const z = merged.at(-1);
        if (z && z.s <= z.e && p.s <= p.e && p.s - z.e <= 4 && p.s - z.e >= -3) z.e = p.e;
        else merged.push({ ...p });
      }
      for (const p of merged) feats.push({ n, k, s: p.s, e: p.e, d, ...(cp && merged.length > 1 ? { x: 1 } : {}) });
    }
    if (prok && !small.length) throw new Error(MT.t("この record には 16S rRNA の注釈がありません。"));
    // 同じ場所の重複と、control region の中にある細かい注釈を除く
    const len = (x) => MT.span(x.s, x.e, L);
    const f = feats.filter((x, i) => !feats.some((y, j) => {
      if (i === j || x.n !== y.n || x.k !== y.k) return false;
      const inside = (x.s - y.s + L) % L + len(x) <= len(y);
      return inside && (len(x) < len(y) || j < i);
    }));
    return {
      acc: field(/^VERSION\s+(\S+)/m) || field(/^ACCESSION\s+(\S+)/m),
      sp: org[1].trim(),
      lin,
      L, circular: /circular/.test(locus[2]), mito, f, seq, ...(small.length ? ssu(small.reduce((a, b) => (b.e - b.s > a.e - a.s ? b : a)), seq, L, cp) : cp ? plastid(f, seq, L) : mito ? null : rdna(raw, seq, L)),
    };
  }

  // 環の上での長さ(s から e まで。起点をまたいでもよい)と、a から b までの距離
  MT.span = (s, e, L) => ((e - s + L) % L) + 1;
  MT.dist = (a, b, L) => (((b - a) % L) + L) % L;
  // 領域 x の中にすっぽり入っている、ほかの遺伝子
  MT.within = (g, x) => g.f.filter((y) => y !== x && !y.m && MT.dist(x.s, y.s, g.L) + MT.span(y.s, y.e, g.L) <= MT.span(x.s, x.e, g.L));
  // 画面で選べる領域か
  MT.isRegion = (g, x) => (g.locus === "cp" ? !!x.m : x.k !== "tRNA");
  MT.geneName = geneName;
  MT.parseGenBank = parseGenBank;

  // NCBI から accession で取り出す。先に長さを確かめ、核ゲノムなどの大きな record は読まない(葉緑体には 200 kb を超えるものがある)
  // range を渡すと、その範囲だけを取り出す
  MT.fetchRecord = async (acc, range) => {
    const base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/";
    const id = encodeURIComponent(acc);
    const get = async (u) => {
      let r = await fetch(base + u).catch(() => null);
      if (!r || r.status === 429) { // 回数の制限(ブラウザでは接続の失敗に見えることがある)。少し待って 1 度だけやり直す
        await new Promise((ok) => setTimeout(ok, 3000));
        r = await fetch(base + u);
      }
      if (!r.ok) throw new Error(MT.t("NCBI から取得できませんでした（HTTP {0}）。", r.status));
      return r;
    };
    const sum = await (await get(`esummary.fcgi?db=nuccore&retmode=json&id=${id}`)).json();
    const uid = sum.result?.uids?.[0], doc = uid && sum.result[uid];
    if (!doc || doc.error || !doc.slen) throw new Error(MT.t("この accession は NCBI で見つかりませんでした。"));
    if (doc.slen > 250000) throw new Error(MT.t("長さが {0} bp の record です。ミトコンドリアゲノム・葉緑体ゲノム・核 rDNA・16S rRNA の accession を入れてください。", doc.slen.toLocaleString("en-US")));
    const g = parseGenBank(await (await get(`efetch.fcgi?db=nuccore&rettype=gbwithparts&retmode=text&id=${id}${range ? `&seq_start=${range[0]}&seq_stop=${range[1]}` : ""}`)).text());
    if (range) g.acc += `:${range.join("-")}`;
    if (!g.f.length) throw new Error(MT.t("この record には遺伝子の注釈がありません。"));
    return g;
  };
}
