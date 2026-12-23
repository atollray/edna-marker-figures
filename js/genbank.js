// GenBank 形式の record から、図に使う遺伝子の位置と配列を取り出す。
// 核の rDNA の record(locus が "rdna")は直線の配列として扱い、反復単位 1 つ分だけを使う。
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

  function parseGenBank(text) {
    const locus = text.match(/^LOCUS\s+\S+\s+(\d+) bp(.*)$/m);
    if (!locus) throw new Error(MT.t("GenBank 形式として読めません。"));
    const L = +locus[1];
    const field = (re) => (text.match(re) || [, ""])[1].replace(/\s+/g, " ").trim();
    const org = text.match(/^  ORGANISM\s+(.+)\n((?: {12}.*\n)*)/m) || [, "", ""];
    const seq = ((text.split(/^ORIGIN.*$/m)[1] || "").split("//")[0].match(/[a-z]+/gi) || []).join("").toUpperCase();
    const table = (text.split(/^FEATURES.*$/m)[1] || "").split(/^(?:ORIGIN|CONTIG)/m)[0];
    const feats = [], raw = [], mito = /organelle="mitochondrion/.test(table);
    for (const block of table.split(/\n(?= {5}\S)/)) {
      const head = block.match(/^\s*(\S+)\s+([\s\S]+)$/);
      if (!head || !/^(CDS|rRNA|tRNA|D-loop|misc_feature|misc_RNA|intron)$/.test(head[1])) continue;
      const [loc, ...quals] = head[2].split(/\n\s+(?=\/)/);
      const q = (k) => {
        const hit = quals.find((x) => x.startsWith(`/${k}=`));
        return hit ? hit.slice(k.length + 2).replace(/\s*\n\s*/g, " ").replace(/^"|"\s*$/g, "").trim() : "";
      };
      if (!mito && /^(rRNA|misc_feature|misc_RNA|intron)$/.test(head[1])) {
        const t = q("product") || q("note") || q("gene"), name = rdnaName(t), at = (loc.match(/\d+/g) || []).map(Number);
        if (name && at.length) raw.push({ n: name, s: Math.min(...at), e: Math.max(...at), d: /complement/.test(loc) ? -1 : 1, p: /[<>]/.test(loc), t });
      }
      if (/^(misc_RNA|intron)$/.test(head[1])) continue;
      let k = head[1], n;
      if (k === "D-loop") [k, n] = ["CR", "Control region"];
      else if (k === "misc_feature") {
        if (!/^(putative |mitochondrial )*(control region|d-?loop|a\+t[ -]rich region|a\+t region)/i.test(q("note"))) continue;
        [k, n] = ["CR", "Control region"];
      } else n = geneName(k, q("gene"), q("product"));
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
      for (const p of merged) feats.push({ n, k, s: p.s, e: p.e, d });
    }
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
      lin: org[2].replace(/\s+/g, " ").replace(/\.\s*$/, "").split(";").map((x) => x.trim()).filter(Boolean),
      L, circular: /circular/.test(locus[2]), mito, f, seq, ...(mito ? null : rdna(raw, seq, L)),
    };
  }

  // 環の上での長さ(s から e まで。起点をまたいでもよい)と、a から b までの距離
  MT.span = (s, e, L) => ((e - s + L) % L) + 1;
  MT.dist = (a, b, L) => (((b - a) % L) + L) % L;
  MT.geneName = geneName;
  MT.parseGenBank = parseGenBank;

  // NCBI から accession で取り出す。先に長さを確かめ、核ゲノムなどの大きな record は読まない
  MT.fetchRecord = async (acc) => {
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
    if (doc.slen > 200000) throw new Error(MT.t("長さが {0} bp の record です。ミトコンドリアゲノムか核 rDNA の accession を入れてください。", doc.slen.toLocaleString("en-US")));
    const g = parseGenBank(await (await get(`efetch.fcgi?db=nuccore&rettype=gbwithparts&retmode=text&id=${id}`)).text());
    if (!g.f.length) throw new Error(MT.t("この record には遺伝子の注釈がありません。"));
    return g;
  };
}
