// 図の中に入れる 2 行と、コピーする文章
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
}
