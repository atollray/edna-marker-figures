// 図の中に入れる 2 行と、コピーする文章(クレジット・図の説明文)
{
  const MT = (globalThis.MT ??= {});
  MT.TOOL = "edna-marker-figures";
  MT.SITE = "https://atollray.github.io/edna-marker-figures/";
  const db = (acc) => (/^[A-Z]{2}_/.test(acc) ? "NCBI RefSeq" : "GenBank");
  MT.creditLine = (g) => [`${g.sp}, ${g.acc}`, `${db(g.acc)}, ${g.date} | ${MT.TOOL}`];
  // primers は図に出ているものだけを渡す。自分で入れた primer には出典(ref)がない
  MT.creditText = (g, primers, lang) => {
    const cited = primers.filter((p) => p.ref).map((p) => {
      const refs = [p, p.also].filter(Boolean).map((r) => [r.ref, r.url].filter(Boolean).join(", ")).join("; ");
      return lang === "ja" ? `${p.n}（${refs}）` : `${p.n} (${refs})`;
    });
    const vr = g.locus === "16s" ? (lang === "ja" ? "可変領域の範囲：Chakravorty et al. 2007, https://doi.org/10.1016/j.mimet.2007.02.005。" : " Variable regions: Chakravorty et al. 2007, https://doi.org/10.1016/j.mimet.2007.02.005.") : "";
    return lang === "ja"
      ? `図は ${MT.TOOL}（${MT.SITE}）で作成。配列と注釈：${g.sp}, ${db(g.acc)} ${g.acc}（${g.date} 取得）。${vr}${cited.length ? `Primer：${cited.join("、")}。` : ""}`
      : `Figure created with ${MT.TOOL} (${MT.SITE}). Sequence and annotation: ${g.sp}, ${db(g.acc)} ${g.acc} (retrieved ${g.date}).${vr}${cited.length ? ` Primers: ${cited.join("; ")}.` : ""}`;
  };

  // 図の説明文。o は draw.js に渡すものと同じ。拡大できないときは空文字を返す
  const KINDS = [
    [/rRNA/, "赤橙が rRNA", "orange-red, rRNA"], [/^CO/, "青が COI〜COIII", "blue, COI–COIII"], [/^ND/, "水色が ND", "light blue, ND"],
    [/^ATP/, "緑が ATP", "green, ATP"], [/^Cytb/, "赤紫が Cytb", "magenta, Cytb"], [/^Control/, "濃い灰色が Control region", "dark gray, control region"],
  ];
  const CKINDS = [["trnL intron", "赤橙が trnL intron", "orange-red, trnL intron"], ["rbcL", "青が rbcL", "blue, rbcL"], ["matK", "赤紫が matK", "magenta, matK"], ["trnH–psbA", "緑が trnH–psbA", "green, trnH–psbA"]];
  const num = (n) => n.toLocaleString("en-US");
  const and = (xs) => (xs.length < 3 ? xs.join(" and ") : `${xs.slice(0, -1).join(", ")}, and ${xs.at(-1)}`);
  // 核の rDNA の説明文
  const RKINDS = [["18S rRNA", "赤橙が 18S rRNA", "orange-red, 18S rRNA"], ["5.8S rRNA", "赤紫が 5.8S rRNA", "magenta, 5.8S rRNA"], ["28S rRNA", "青が 28S rRNA", "blue, 28S rRNA"], [/^ITS/, "緑が ITS", "green, ITS"], [/ETS/, "濃い灰色が ETS", "dark gray, ETS"]];
  function rdnaCaption(g, o, ja) {
    const out = [], by = (n) => g.f.find((x) => x.n === n), hi = o.hi.filter(by);
    const len = (n) => { const x = by(n), t = x.p ? (ja ? "一部のみ" : "partial") : `${num(x.e - x.s + 1)} bp`; return ja ? `${n}（${t}）` : `${n} (${t})`; };
    if (o.view === "zoom") {
      const cl = o.cluster;
      if (!cl) return "";
      const rest = hi.filter((n) => !cl.names.includes(n));
      out.push(ja ? `${g.sp} の核 rDNA での ${cl.names.map(len).join("、")}の位置（下）と、その拡大図（上）。` : `Location of ${and(cl.names.map(len))} in the ${g.sp} nuclear ribosomal DNA (rDNA; bottom) and an enlarged view of the region (top).`);
      if (rest.length) out.push(ja ? `下の図では ${rest.join("、")} も色で示す。` : `${and(rest)} ${rest.length > 1 ? "are" : "is"} also colored in the bottom map.`);
      if (o.primers.length) out.push(primerText(o.primers, ja));
    } else {
      out.push(ja ? `${g.sp} の核 rDNA の領域の配置。` : `Map of the ${g.sp} nuclear ribosomal DNA (rDNA).`);
      const kinds = RKINDS.filter(([n]) => g.f.some((x) => (typeof n === "string" ? x.n === n : n.test(x.n))));
      out.push(hi.length ? (ja ? `${hi.join("、")} を色で示す。` : `${and(hi)} ${hi.length > 1 ? "are" : "is"} highlighted.`)
        : ja ? `色は領域の種類を示し、${kinds.map((k) => k[1]).join("、")}。` : `Colors indicate regions (${kinds.map((k) => k[2]).join("; ")}).`);
    }
    const its = g.f.some((x) => /^ITS/.test(x.n)), ets = g.f.some((x) => /ETS/.test(x.n));
    const abbr = [its && ["ITS", "internal transcribed spacer"], ets && ["ETS", "external transcribed spacer"]].filter(Boolean);
    if (abbr.length) out.push(ja ? `${abbr.map((a) => a.join("：")).join("、")}。` : `${abbr.map((a) => a.join(", ")).join("; ")}.`);
    if (g.between) out.push(ja ? "ITS は、隣り合う rRNA 遺伝子の間とした。" : "ITS regions were defined as the sequences between adjacent rRNA genes.");
    out.push(ja ? "rRNA 遺伝子の先のとがった側は、転写の向きを示す。両端の点線は、この先に配列が続くことを示す。" : "Pointed ends of the rRNA genes show the direction of transcription. Dotted ends indicate that the sequence continues.");
    return out.join(ja ? "" : " ");
  }
  const primerText = (primers, ja) => (ja
    ? `黒い三角は primer の位置と向き、その間の線は primer に挟まれた部分を示す。primer を除いた長さは、${primers.map((p) => `${p.n} が ${num(p.ins)} bp`).join("、")}。primer の位置は配列の一致から計算した。`
    : `Black triangles show the position and direction of the primers, and the lines show the regions between them (length excluding primers: ${primers.map((p) => `${p.n}, ${num(p.ins)} bp`).join("; ")}). Primer positions were determined by sequence matching.`);

  // 16S rRNA の説明文
  function ssuCaption(g, o, ja) {
    const out = [], hi = g.f.filter((x) => o.hi.includes(x.n)), full = `${num(g.L)} bp`, ref = /^NR_102804/.test(g.acc);
    const len = (x) => { const t = x.p ? (ja ? "一部のみ" : "partial") : `${num(x.e - x.s + 1)} bp`; return ja ? `${x.n}（${t}）` : `${x.n} (${t})`; };
    out.push(ja ? `${g.sp} の${g.cp ? "葉緑体の" : ""} 16S rRNA 遺伝子（${g.p ? "一部、" : ""}${full}）の可変領域の位置。` : `Variable regions of the ${g.sp} ${g.cp ? "chloroplast " : ""}16S rRNA gene (${g.p ? "partial, " : ""}${full}).`);
    if (hi.length) out.push(ja ? `${hi.map(len).join("、")}を色で示す。${hi.length < g.f.length ? "濃い灰色はほかの可変領域、" : ""}薄い灰色は可変領域でない部分。` : `${and(hi.map(len))} ${hi.length > 1 ? "are" : "is"} highlighted. ${hi.length < g.f.length ? "Other variable regions are shown in dark gray and the rest of the gene in pale gray." : "The rest of the gene is shown in pale gray."}`);
    else out.push(ja ? "色の付いた部分が可変領域で、灰色は可変領域でない部分。" : "Variable regions are colored and the rest of the gene is shown in gray.");
    if (o.primers.length) out.push(primerText(o.primers, ja));
    out.push(ref ? (ja ? "可変領域の範囲は Chakravorty et al. (2007) による。" : "Variable regions follow Chakravorty et al. (2007).")
      : ja ? "可変領域の範囲は、大腸菌での位置（Chakravorty et al. 2007）を、配列を並べて当てはめた。" : "Variable regions were located by aligning the sequence with that of Escherichia coli (positions from Chakravorty et al. 2007).");
    return out.join(ja ? "" : " ");
  }

  MT.caption = (g, o, lang) => {
    if (g.locus === "16s") return ssuCaption(g, o, lang === "ja");
    if (g.locus === "rdna") return rdnaCaption(g, o, lang === "ja");
    const ja = lang === "ja", size = `${num(g.L)} bp`, out = [];
    const cp = g.locus === "cp";
    const what = cp ? (ja ? "葉緑体ゲノム" : "chloroplast genome") : ja ? (g.mito ? (g.circular ? "ミトコンドリアゲノム" : "ミトコンドリアDNAの配列") : "DNA 配列") : g.mito ? (g.circular ? "mitochondrial genome" : "mitochondrial DNA sequence") : "DNA sequence";
    const has = (n) => g.f.some((x) => x.n === n), hi = o.hi.filter(has);
    if (o.view === "zoom") {
      const cl = o.cluster;
      if (!cl || cl.wide) return "";
      // 1 か所だけの領域には長さを添える
      const named = cl.names.map((n) => {
        const xs = g.f.filter((x) => x.n === n);
        return xs.length > 1 ? n : ja ? `${n}（${num(MT.span(xs[0].s, xs[0].e, g.L))} bp）` : `${n} (${num(MT.span(xs[0].s, xs[0].e, g.L))} bp)`;
      });
      const rest = hi.filter((n) => !cl.names.includes(n));
      out.push(ja ? `${g.sp} の${what}（${size}）での ${named.join("、")}の位置（下）と、その拡大図（上）。` : `Location of ${and(named)} in the ${g.sp} ${what} (${size}; bottom) and an enlarged view of the region (top).`);
      if (rest.length) out.push(ja ? `環では ${rest.join("、")} も色で示す。` : `${and(rest)} ${rest.length > 1 ? "are" : "is"} also colored on the ring.`);
      if (o.primers.length) out.push(primerText(o.primers, ja));
      if (cp) out.push(ja ? "環では、マーカー領域のほかの遺伝子の名前を省いた。" : "Names of the other genes are omitted from the ring.");
      else out.push(ja ? "環では、短い遺伝子などの名前を省いた。" : "Some gene names, including those of short genes, are omitted from the ring.");
    } else {
      out.push(ja ? `${g.sp} の${what}（${size}）の遺伝子の配置。` : `Gene map of the ${g.sp} ${what} (${size}).`);
      if (hi.length) out.push(ja ? `${hi.join("、")} を色で示す。` : `${and(hi)} ${hi.length > 1 ? "are" : "is"} highlighted.`);
      else {
        const kinds = cp ? CKINDS.filter(([n]) => has(n)) : KINDS.filter(([re]) => g.f.some((x) => x.k !== "tRNA" && re.test(x.n)));
        out.push(ja ? `色は遺伝子の種類を示し、${kinds.map((k) => k[1]).join("、")}。` : `Colors indicate gene types (${kinds.map((k) => k[2]).join("; ")}).`);
      }
      if (cp) out.push(ja ? "灰色の帯はほかの遺伝子。" : "Gray bands are other genes.");
    }
    if (cp) {
      const sp = g.f.find((x) => x.n === "trnH–psbA"), names = o.view === "ring" ? (hi.length ? hi : ["trnH–psbA"]) : o.cluster.names.concat(hi);
      if (sp && names.includes(sp.n)) {
        const mid = [...new Set(MT.within(g, sp).map((x) => x.n))];
        out.push(ja ? `trnH–psbA は、trnH と psbA の間の領域${mid.length ? `で、この種では ${mid.join("、")} を含む` : ""}。` : `trnH–psbA is the region between trnH and psbA${mid.length ? `, which includes ${and(mid)} in this species` : ""}.`);
      }
      if (g.byPrimer && (o.view === "ring" ? !hi.length || hi.includes("trnL intron") : names.includes("trnL intron"))) out.push(ja ? "trnL intron の範囲は、primer c・d の位置から求めた。" : "The trnL intron was located from the positions of primers c and d.");
      if (g.ir.length) out.push(ja ? `内側の${o.view === "zoom" ? "" : "太い"}線は${o.view === "zoom" ? "、太い部分が" : ""} IR（inverted repeat）${o.view === "zoom" ? "" : "、細い線は LSC（large single-copy region）と SSC（small single-copy region）"}を示す。` : o.view === "zoom" ? "Thick inner lines indicate the inverted repeats (IR)." : "Inner lines show the inverted repeats (IR, thick) and the large and small single-copy regions (LSC and SSC, thin).");
    }
    const t = o.trna && g.f.some((x) => x.k === "tRNA");
    out.push(ja ? `${cp && !g.f.some((x) => x.m && x.k === "CDS" && (o.view === "ring" || hi.includes(x.n))) ? "" : "遺伝子の先のとがった側は、転写の向きを示す。"}${t ? "名前のない薄い灰色の帯は tRNA。" : ""}` : `${cp && !g.f.some((x) => x.m && x.k === "CDS" && (o.view === "ring" || hi.includes(x.n))) ? "" : "Pointed ends show the direction of transcription."}${t ? " Unlabeled pale gray bands are tRNA genes." : ""}`.trim());
    return out.join(ja ? "" : " ");
  };
}
