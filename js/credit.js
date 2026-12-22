// 図の中に入れる 2 行と、コピーする文章(クレジット・図の説明文)
{
  const MT = (globalThis.MT ??= {});
  MT.TOOL = "edna-marker-figures";
  MT.SITE = "https://atollray.github.io/edna-marker-figures/";
  const db = (acc) => (/^[A-Z]{2}_/.test(acc) ? "NCBI RefSeq" : "GenBank");
  MT.creditLine = (g) => [`${g.sp}, ${g.acc}`, `${db(g.acc)}, ${g.date} | ${MT.TOOL}`];
  // primers は図に出ているものだけを渡す。自分で入れた primer には出典(ref)がない
  MT.creditText = (g, primers, lang) => {
    const cited = primers.filter((p) => p.ref).map((p) => (lang === "ja" ? `${p.n}（${p.ref}, ${p.url}）` : `${p.n} (${p.ref}, ${p.url})`));
    return lang === "ja"
      ? `図は ${MT.TOOL}（${MT.SITE}）で作成。配列と注釈：${g.sp}, ${db(g.acc)} ${g.acc}（${g.date} 取得）。${cited.length ? `Primer：${cited.join("、")}。` : ""}`
      : `Figure created with ${MT.TOOL} (${MT.SITE}). Sequence and annotation: ${g.sp}, ${db(g.acc)} ${g.acc} (retrieved ${g.date}).${cited.length ? ` Primers: ${cited.join("; ")}.` : ""}`;
  };

  // 図の説明文。o は draw.js に渡すものと同じ。拡大できないときは空文字を返す
  const KINDS = [
    [/rRNA/, "赤橙が rRNA", "orange-red, rRNA"], [/^CO/, "青が COI〜COIII", "blue, COI–COIII"], [/^ND/, "水色が ND", "light blue, ND"],
    [/^ATP/, "緑が ATP", "green, ATP"], [/^Cytb/, "赤紫が Cytb", "magenta, Cytb"], [/^Control/, "濃い灰色が Control region", "dark gray, control region"],
  ];
  const num = (n) => n.toLocaleString("en-US");
  const and = (xs) => (xs.length < 3 ? xs.join(" and ") : `${xs.slice(0, -1).join(", ")}, and ${xs.at(-1)}`);
  MT.caption = (g, o, lang) => {
    const ja = lang === "ja", size = `${num(g.L)} bp`, out = [];
    const what = ja ? (g.mito ? (g.circular ? "ミトコンドリアゲノム" : "ミトコンドリアDNAの配列") : "DNA 配列") : g.mito ? (g.circular ? "mitochondrial genome" : "mitochondrial DNA sequence") : "DNA sequence";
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
      if (o.primers.length) out.push(ja
        ? `黒い三角は primer の位置と向き、その間の線は primer に挟まれた部分を示す。primer を除いた長さは、${o.primers.map((p) => `${p.n} が ${num(p.ins)} bp`).join("、")}。primer の位置は配列の一致から計算した。`
        : `Black triangles show the position and direction of the primers, and the lines show the regions between them (length excluding primers: ${o.primers.map((p) => `${p.n}, ${num(p.ins)} bp`).join("; ")}). Primer positions were determined by sequence matching.`);
      out.push(ja ? "環では、短い遺伝子などの名前を省いた。" : "Some gene names, including those of short genes, are omitted from the ring.");
    } else {
      out.push(ja ? `${g.sp} の${what}（${size}）の遺伝子の配置。` : `Gene map of the ${g.sp} ${what} (${size}).`);
      if (hi.length) out.push(ja ? `${hi.join("、")} を色で示す。` : `${and(hi)} ${hi.length > 1 ? "are" : "is"} highlighted.`);
      else {
        const kinds = KINDS.filter(([re]) => g.f.some((x) => x.k !== "tRNA" && re.test(x.n)));
        out.push(ja ? `色は遺伝子の種類を示し、${kinds.map((k) => k[1]).join("、")}。` : `Colors indicate gene types (${kinds.map((k) => k[2]).join("; ")}).`);
      }
    }
    const t = o.trna && g.f.some((x) => x.k === "tRNA");
    out.push(ja ? `遺伝子の先のとがった側は、転写の向きを示す。${t ? "名前のない薄い灰色の帯は tRNA。" : ""}` : `Pointed ends show the direction of transcription.${t ? " Unlabeled pale gray bands are tRNA genes." : ""}`);
    return out.join(ja ? "" : " ");
  };
}
