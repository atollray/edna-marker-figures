// 内蔵の primer と、配列の上での位置の検索。target は NCBI の分類(lineage)に出てくる名前。
// locus: "rdna" は核の rDNA 用、"cp" は葉緑体用で、書いていないものはミトコンドリア用。also は 2 つ目の出典。
// 数種類を混ぜて使う primer は、f と r を同じ長さの配列の並びで書く。
{
  const MT = (globalThis.MT ??= {});
  const WHITE = { ref: "White et al. 1990", url: "https://doi.org/10.1016/B978-0-12-372180-8.50042-1" };
  MT.PRIMERS = [
    { n: "MiFish-U", f: "GTCGGTAAAACTCGTGCCAGC", r: "CATAGTGGGGTATCTAATCCCAGTTTG", target: ["Actinopterygii"], ja: "条鰭類", ref: "Miya et al. 2015", url: "https://doi.org/10.1098/rsos.150088" },
    { n: "MiFish-E", f: "GTTGGTAAATCTCGTGCCAGC", r: "CATAGTGGGGTATCTAATCCTAGTTTG", target: ["Chondrichthyes"], ja: "軟骨魚類", ref: "Miya et al. 2015", url: "https://doi.org/10.1098/rsos.150088" },
    { n: "12S-V5", f: "TTAGATACCCCACTATGC", r: "TAGAACAGGCTCCTCTAG", target: ["Vertebrata"], ja: "脊椎動物", ref: "Riaz et al. 2011", url: "https://doi.org/10.1093/nar/gkr732" },
    { n: "teleo", f: "ACACCGCCCGTCACTCT", r: "CTTCCGGTACACTTACCATG", target: ["Teleostei"], ja: "真骨類", ref: "Valentini et al. 2016", url: "https://doi.org/10.1111/mec.13428" },
    { n: "Ac16S", f: "CCTTTTGCATCATGATTTAGC", r: "CAGGTGGCTGCTTTTAGGC", target: ["Actinopterygii"], ja: "条鰭類", ref: "Evans et al. 2016", url: "https://doi.org/10.1111/1755-0998.12433" },
    { n: "Fish16S", f: "GACCCTATGGAGCTTTAGAC", r: "CGCTGTTATCCCTADRGTAACT", target: ["Actinopterygii", "Chondrichthyes"], ja: "魚類（硬骨・軟骨）", ref: "Berry et al. 2017", url: "https://doi.org/10.1002/ece3.3123" },
    { n: "V16S-U", f: "ACGAGAAGACCCYRYGRARCTT", r: "TCTHRRANAGGATTGCGCTGTTA", target: ["Vertebrata"], ja: "脊椎動物", ref: "Wang et al. 2023", url: "https://doi.org/10.3389/fevo.2023.1164206" },
    { n: "mlCOIintF / jgHCO2198", f: "GGWACWGGWTGAACWGTWTAYCCYCC", r: "TANACYTCNGGRTGNCCRAARAAYCA", target: ["Metazoa"], ja: "動物", ref: "Leray et al. 2013", url: "https://doi.org/10.1186/1742-9994-10-34" },
    { n: "LCO1490 / HCO2198", f: "GGTCAACAAATCATAAAGATATTGG", r: "TAAACTTCAGGGTGACCAAAAAATCA", target: ["Metazoa"], ja: "動物", ref: "Folmer et al. 1994", url: "https://pubmed.ncbi.nlm.nih.gov/7881515/" },
    { locus: "rdna", n: "SSU_F04 / SSU_R22", f: "GCTTGTCTCAAAGATTAAGCC", r: "GCCTGCTGCCTTCCTTGGA", target: ["Metazoa"], ja: "動物", ref: "Fonseca et al. 2010", url: "https://doi.org/10.1038/ncomms1095" },
    { locus: "rdna", n: "TAReuk454FWD1 / TAReukREV3", f: "CCAGCASCYGCGGTAATTCC", r: "ACTTTCGTTCTTGATYRA", target: ["Eukaryota"], ja: "真核生物", ref: "Stoeck et al. 2010", url: "https://doi.org/10.1111/j.1365-294X.2009.04480.x" },
    { locus: "rdna", n: "1389F / 1510R", f: "TTGTACACACCGCCC", r: "CCTTCYGCAGGTTCACCTAC", target: ["Eukaryota"], ja: "真核生物", ref: "Amaral-Zettler et al. 2009", url: "https://doi.org/10.1371/journal.pone.0006372" },
    { locus: "rdna", n: "ITS1F / ITS2", f: "CTTGGTCATTTAGAGGAAGTAA", r: "GCTGCGTTCTTCATCGATGC", target: ["Fungi"], ja: "菌類", ref: "Gardes & Bruns 1993", url: "https://doi.org/10.1111/j.1365-294X.1993.tb00005.x", also: WHITE },
    { locus: "rdna", n: "gITS7 / ITS4", f: "GTGARTCATCGARTCTTTG", r: "TCCTCCGCTTATTGATATGC", target: ["Fungi"], ja: "菌類", ref: "Ihrmark et al. 2012", url: "https://doi.org/10.1111/j.1574-6941.2012.01437.x", also: WHITE },
    { locus: "rdna", n: "UniPlantF / UniPlantR", f: "TGTGAATTGCARRATYCMG", r: "CCCGHYTGAYYTGRGGTCDC", target: ["Streptophyta"], ja: "陸上植物", ref: "Moorhouse-Gann et al. 2018", url: "https://doi.org/10.1038/s41598-018-26648-2" },
    { locus: "rdna", n: "SYM_VAR_5.8S2 / SYM_VAR_REV", f: "GAATTGCAGAACTCCGTGAACC", r: "CGGGTTCWCTTGTYTGACTTCATGC", target: ["Symbiodiniaceae"], ja: "褐虫藻", ref: "Hume et al. 2018", url: "https://doi.org/10.7717/peerj.4816" },
    { locus: "rdna", n: "LR0R / LR3", f: "ACCCGCTGAACTTAAGC", r: "CCGTGTTTCAAGACGGG", target: ["Fungi"], ja: "菌類", ref: "Hopple & Vilgalys 1994", url: "https://doi.org/10.1080/00275514.1994.12026378" },
    { locus: "cp", n: "trnL g / h", f: "GGGCAATCCTGAGCCAA", r: "CCATTGAGTCTCTGCACCTATC", target: ["Streptophyta"], ja: "陸上植物", ref: "Taberlet et al. 2007", url: "https://doi.org/10.1093/nar/gkl938" },
    { locus: "cp", n: "trnL c / d", f: "CGAAATCGGTAGACGCTACG", r: "GGGGATAGAGGGACTTGAAC", target: ["Streptophyta"], ja: "陸上植物", ref: "Taberlet et al. 1991", url: "https://doi.org/10.1007/BF00037152" },
    { locus: "cp", n: "rbcLa-F / rbcLa-R", f: "ATGTCACCACAAACAGAGACTAAAGC", r: "GTAAAATCAAGTCCACCRCG", target: ["Streptophyta"], ja: "陸上植物", ref: "Kress & Erickson 2007", url: "https://doi.org/10.1371/journal.pone.0000508", also: { ref: "Kress et al. 2009", url: "https://doi.org/10.1073/pnas.0909820106" } },
    { locus: "cp", n: "Diat_rbcL_708F / R3", f: ["AGGTGAAGTAAAAGGTTCWTACTTAAA", "AGGTGAAGTTAAAGGTTCWTAYTTAAA", "AGGTGAAACTAAAGGTTCWTACTTAAA"], r: ["CCTTCTAATTTACCWACWACTG", "CCTTCTAATTTACCWACAACAG"], target: ["Bacillariophyta"], ja: "珪藻類", ref: "Vasselon et al. 2017", url: "https://doi.org/10.1016/j.ecolind.2017.06.024" },
    { locus: "cp", n: "matK 3F_KIM / 1R_KIM", f: "CGTACAGTACTTTTGTGTTTACGAG", r: "ACCCAGTCCATCTGGAAATCTTGGTTC", target: ["Magnoliopsida"], ja: "被子植物", ref: "CBOL Plant Working Group 2009", url: "https://doi.org/10.1073/pnas.0905845106" },
    { locus: "cp", n: "psbA3'f / trnHf_05", f: "GTTATGCATGAACGTAATGCTC", r: "CGCGCATGGTGGATTCACAATCC", target: ["Streptophyta"], ja: "陸上植物", ref: "Sang et al. 1997", url: "https://doi.org/10.2307/2446155", also: { ref: "Tate & Simpson 2003", url: "" } },
    { locus: "16s", n: "515F / 806R", f: "GTGYCAGCMGCCGCGGTAA", r: "GGACTACNVGGGTWTCTAAT", target: ["Bacteria", "Archaea"], ja: "細菌・古細菌", ref: "Parada et al. 2016", url: "https://doi.org/10.1111/1462-2920.13023", also: { ref: "Apprill et al. 2015", url: "https://doi.org/10.3354/ame01753" } },
    { locus: "16s", n: "341F / 785R", f: "CCTACGGGNGGCWGCAG", r: "GACTACHVGGGTATCTAATCC", target: ["Bacteria"], ja: "細菌", ref: "Klindworth et al. 2013", url: "https://doi.org/10.1093/nar/gks808" },
    { locus: "16s", n: "515F / 926R", f: "GTGYCAGCMGCCGCGGTAA", r: "CCGYCAATTYMTTTRAGTTT", target: ["Bacteria", "Archaea"], ja: "細菌・古細菌", ref: "Parada et al. 2016", url: "https://doi.org/10.1111/1462-2920.13023" },
    { locus: "16s", n: "27F / 338R", f: "AGAGTTTGATCMTGGCTCAG", r: "TGCTGCCTCCCGTAGGAGT", target: ["Bacteria"], ja: "細菌", ref: "Fierer et al. 2008", url: "https://doi.org/10.1073/pnas.0807920105", also: { ref: "Lane 1991", url: "" } },
    { locus: "16s", n: "799F / 1193R", f: "AACMGGATTAGATACCCKG", r: "ACGTCATCCCCACCTTCC", target: ["Bacteria"], ja: "細菌", ref: "Chelius & Triplett 2001", url: "https://doi.org/10.1007/s002480000087", also: { ref: "Bodenhausen et al. 2013", url: "https://doi.org/10.1371/journal.pone.0056329" } },
    { locus: "16s", n: "27F / 1492R", f: "AGAGTTTGATCMTGGCTCAG", r: "TACGGYTACCTTGTTACGACTT", target: ["Bacteria"], ja: "細菌", ref: "Lane 1991", url: "", also: { ref: "Frank et al. 2008", url: "https://doi.org/10.1128/AEM.02272-07" } },
  ];
  const IUPAC = { A: "A", C: "C", G: "G", T: "T", U: "T", R: "AG", Y: "CT", S: "CG", W: "AT", K: "GT", M: "AC", B: "CGT", D: "AGT", H: "ACT", V: "ACG", N: "ACGT", I: "ACGT" };
  const COMP = { A: "T", C: "G", G: "C", T: "A", U: "A", R: "Y", Y: "R", S: "S", W: "W", K: "M", M: "K", B: "V", V: "B", D: "H", H: "D", N: "N", I: "N" };
  const rc = (s) => [...s].reverse().map((c) => COMP[c] || "N").join("");

  function hits(seq, primer, max) {
    const sets = [...primer].map((c) => IUPAC[c]), out = [];
    for (let i = 0; i + sets.length <= seq.length; i++) {
      let mm = 0;
      for (let j = 0; j < sets.length && mm <= max; j++) if (!sets[j].includes(seq[i + j])) mm++;
      if (mm <= max) out.push([mm, i]);
    }
    return out;
  }

  MT.cleanPrimer = (s) => s.toUpperCase().replace(/[^A-Z]/g, "");
  MT.primerError = (s) => (s.length < 10 ? MT.t("primer は 10 塩基以上で入れてください。") : [...s].every((c) => IUPAC[c]) ? "" : MT.t("使えない文字があります。A・C・G・T と IUPAC の記号だけを使ってください。"));

  // 両方の向きを調べ、不一致の合計が最も少ない組を返す。無ければ null
  MT.findPrimer = (g, p, { maxmm = 5, max = 2000 } = {}) => {
    // 調べる配列。rDNA と 16S は直線、葉緑体はマーカー領域の前後だけ
    const L = g.L, exts = g.win || [[1, /^(rdna|16s)$/.test(g.locus) ? g.seq : g.seq + g.seq.slice(0, Math.min(L, max + 100))]];
    const fs = [].concat(p.f), rs0 = [].concat(p.r), lf = fs[0].length, lr = rs0[0].length;
    let best = null;
    for (const [from, ext] of exts) for (const d of [1, -1]) {
      const s = d > 0 ? ext : rc(ext), rs = rs0.flatMap((r) => hits(s, rc(r), maxmm));
      for (const [mf, fi] of fs.flatMap((f) => hits(s, f, maxmm))) for (const [mr, ri] of rs) {
        const ins = ri - fi - lf;
        if (ins < 20 || ins > max || (best && mf + mr >= best.mf + best.mr)) continue;
        let a = fi, b = ri + lr;
        if (d < 0) [a, b] = [ext.length - b, ext.length - a];
        a += from - 1;
        b += from - 1;
        best = { n: p.n, s: (a % L) + 1, e: ((b - 1) % L) + 1, d, ins, mf, mr, lf, lr };
      }
    }
    return best;
  };
  // 細菌用の primer は葉緑体の 16S にも付くので、16S では対象の生物で絞らない
  MT.isTarget = (g, p) => g.locus === p.locus && (g.locus === "16s" || p.target.some((t) => g.lin.includes(t)));
}
