// node --test "tests/*.mjs"
import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import "../js/i18n.js";
import "../js/genbank.js";
import "../js/primers.js";
import "../js/data.js";
import "../js/data-cp.js";
import "../js/data-rdna.js";
import "../js/data-16s.js";
import "../js/draw.js";
import "../js/credit.js";

const G = (acc) => [...MT.GENOMES, ...MT.CPDNA, ...MT.RDNA, ...MT.PROK].find((g) => g.acc.startsWith(acc));
const P = (n) => MT.PRIMERS.find((p) => p.n === n);
const F = (g, n) => g.f.filter((x) => x.n === n);

test("内蔵の record は、配列の長さ・主な遺伝子がそろっている", () => {
  assert.equal(MT.GENOMES.length, 12);
  for (const g of MT.GENOMES) {
    assert.equal(g.seq.length, g.L, g.acc);
    assert.match(g.date, /^\d{4}-\d\d-\d\d$/);
    assert.ok(g.mito && g.circular, g.acc);
    for (const n of ["12S rRNA", "16S rRNA", "COI", "Cytb"]) assert.ok(F(g, n).length, `${g.acc} ${n}`);
    for (const x of g.f) assert.ok(x.s >= 1 && x.s <= g.L && x.e >= 1 && x.e <= g.L, `${g.acc} ${x.n}`);
  }
});

test("起点をまたぐ領域を 1 つとして数える", () => {
  const g = G("NC_012920"), [x, ...rest] = F(g, "Control region");
  assert.equal(rest.length, 0);
  assert.deepEqual([x.s, x.e, MT.span(x.s, x.e, g.L)], [16024, 576, 1122]);
});

test("遺伝子名の書き方の違いをそろえる", () => {
  const c = (g, p) => MT.geneName("CDS", g, p), r = (g, p) => MT.geneName("rRNA", g, p);
  assert.deepEqual([c("COX1", ""), c("CO2", ""), c("coi", ""), c("", "cytochrome c oxidase subunit III"), c("", "cytochrome oxidase subunit 1")], ["COI", "COII", "COI", "COIII", "COI"]);
  assert.deepEqual([c("nad4L", ""), c("NADH5", ""), c("MT-ND1", ""), c("", "NADH dehydrogenase subunit 4L")], ["ND4L", "ND5", "ND1", "ND4L"]);
  assert.deepEqual([c("cob", ""), c("", "cytochrome b"), c("", "ATP synthase F0 subunit 8"), c("ATPase6", ""), c("", "ATPase subunit 6")], ["Cytb", "Cytb", "ATP8", "ATP6", "ATP6"]);
  assert.deepEqual([r("", "s-rRNA"), r("rrnL", ""), r("", "12S ribosomal RNA"), r("", "large subunit ribosomal RNA")], ["12S rRNA", "16S rRNA", "12S rRNA", "16S rRNA"]);
});

test("GenBank 形式を読む", () => {
  const g = MT.parseGenBank(`LOCUS       XX000001                  40 bp    DNA     circular VRT 01-JAN-2020
ACCESSION   XX000001
VERSION     XX000001.1
SOURCE      mitochondrion Testus <b>
  ORGANISM  Testus <b>
            Eukaryota; Metazoa; Chordata; Craniata; Vertebrata; Euteleostomi;
            Actinopterygii.
FEATURES             Location/Qualifiers
     source          1..40
                     /organism="Testus <b>"
                     /organelle="mitochondrion"
     CDS             join(36..40,1..4)
                     /product="cytochrome c oxidase
                     subunit I"
     CDS             join(6..9,11..14)
                     /gene="ND3"
     rRNA            complement(20..28)
                     /product="12S ribosomal RNA"
     misc_feature    30..33
                     /note="control region"
     misc_feature    34..35
                     /note="conserved sequence block; similar to control region"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
`);
  assert.deepEqual(g.f.map((x) => [x.n, x.s, x.e, x.d]), [["COI", 36, 4, 1], ["ND3", 6, 14, 1], ["12S rRNA", 20, 28, -1], ["Control region", 30, 33, 1]]);
  assert.equal(g.acc, "XX000001.1");
  assert.ok(g.mito && g.circular && g.lin.includes("Actinopterygii") && g.seq.length === 40);
  const { svg } = MT.draw({ ...g, date: "2026-01-01" }, { hi: ["COI"] });
  assert.ok(!svg.includes("<b>"), "種名をそのまま SVG に入れない");
});

test("primer の位置", () => {
  const g = G("NC_002333"), h = MT.findPrimer(g, P("MiFish-U")), [x] = F(g, "12S rRNA");
  assert.equal(h.ins, 173);
  assert.ok(h.s > x.s && h.e < x.e && h.d === 1);
  // 昆虫の 16S は逆向き。COI の primer は無脊椎動物でも 313 bp
  assert.equal(MT.findPrimer(G("NC_024511"), P("V16S-U")).d, -1);
  assert.equal(MT.findPrimer(G("NC_002184"), P("mlCOIintF / jgHCO2198")).ins, 313);
  // 配列の起点をずらしても、同じ長さで見つかる
  const cut = h.s + 60, turned = { ...g, seq: g.seq.slice(cut) + g.seq.slice(0, cut) }, t = MT.findPrimer(turned, P("MiFish-U"));
  assert.equal(t.ins, 173);
  assert.ok(t.s > t.e);
  assert.equal(MT.findPrimer(g, { n: "x", f: "GGGGGGGGGGGGGGGGGGGG", r: "GGGGGGGGGGGGGGGGGGGG" }), null);
  assert.ok(MT.primerError("ACGTXACGTACG") && MT.primerError("ACGT") && !MT.primerError("ACGTRYSWKMI"));
});

test("近い領域はまとめ、離れた領域は分ける", () => {
  const g = G("NC_002333");
  assert.deepEqual(MT.clusters(g, ["12S rRNA", "16S rRNA"]).map((c) => c.names), [["12S rRNA", "16S rRNA"]]);
  assert.equal(MT.clusters(g, ["12S rRNA", "COI"]).length, 2);
  const [c] = MT.clusters(g, ["Cytb", "Control region"]); // 起点をまたぐ
  assert.deepEqual([c.s, c.len], [15308, 16596 - 15308 + 1 + 950]);
  assert.ok(MT.clusters(g, g.f.map((x) => x.n))[0].wide);
});

test("どの種・領域・設定でも図が描ける", () => {
  for (const g of [...MT.GENOMES, ...MT.CPDNA, ...MT.RDNA, ...MT.PROK]) {
    const primers = MT.PRIMERS.filter((p) => p.locus === g.locus).map((p) => MT.findPrimer(g, p)).filter(Boolean);
    for (const x of new Set(g.f.filter((y) => MT.isRegion(g, y)).map((y) => y.n))) for (const cluster of MT.clusters(g, [x])) for (const o of [{ view: "ring" }, { view: "ring", shape: "square", scale: 1.2 }, { view: "zoom", primers, cluster }]) {
      const { svg } = MT.draw(g, { hi: [x], credit: MT.creditLine(g), ...o });
      assert.ok(!/NaN|undefined|Infinity/.test(svg), `${g.acc} ${x} ${o.view}`);
      assert.ok(!/[\u3000-\u9fff]/.test(svg), "図の中の文字は英語だけ");
    }
  }
});

test("背景とクレジット", () => {
  const g = G("NC_002333");
  const z = { view: "zoom", hi: ["12S rRNA"], cluster: MT.clusters(g, ["12S rRNA"])[0], primers: [MT.findPrimer(g, P("MiFish-U"))] };
  assert.ok(MT.draw(g, z).svg.includes("excluding primers"));
  const off = MT.draw(g, { ...z, note: false }).svg;
  assert.ok(!off.includes("excluding primers") && off.includes("173 bp"));
  assert.ok(MT.draw(g, {}).svg.includes("<rect width"));
  assert.ok(!MT.draw(g, { bg: "none" }).svg.includes("<rect width"));
  assert.deepEqual(MT.creditLine({ ...g, date: "2026-12-22" }), ["Danio rerio, NC_002333.2", "NCBI RefSeq, 2026-12-22 | edna-marker-figures"]);
  assert.match(MT.creditText(g, [P("MiFish-U")], "ja"), /MiFish-U（Miya et al\. 2015, https:\/\/doi\.org/);
  assert.ok(!/Primer/.test(MT.creditText(g, [{ n: "自分の", f: "", r: "" }], "ja")));
});

test("図の説明文は、図に出ているものだけを書く", () => {
  const g = G("NC_002333"), prs = ["MiFish-U", "teleo"].map((n) => MT.findPrimer(g, P(n)));
  const ring = MT.caption(g, { view: "ring", hi: ["12S rRNA", "COI"], primers: [], trna: true }, "ja");
  assert.match(ring, /^Danio rerio のミトコンドリアゲノム（16,596 bp）の遺伝子の配置。12S rRNA、COI を色で示す。/);
  assert.ok(ring.includes("tRNA") && !ring.includes("primer"));
  assert.ok(!MT.caption(g, { view: "ring", hi: ["COI"], primers: [], trna: false }, "ja").includes("tRNA"));
  const o = { view: "zoom", hi: ["12S rRNA", "COI"], cluster: MT.clusters(g, ["12S rRNA"])[0], primers: prs, trna: true };
  const en = MT.caption(g, o, "en"), ja = MT.caption(g, o, "ja");
  assert.ok(en.includes("12S rRNA (952 bp)") && en.includes("MiFish-U, 173 bp; teleo, 63 bp") && en.includes("COI is also colored"));
  assert.ok(ja.includes("MiFish-U が 173 bp、teleo が 63 bp") && ja.includes("環では COI も"));
  assert.ok(!/primer/i.test(MT.caption(g, { ...o, primers: [] }, "en")));
  // Control region の注釈がない種では、色の説明にも出さない
  assert.ok(!MT.caption(G("NC_001606"), { view: "ring", hi: [], primers: [], trna: true }, "en").includes("control region"));
  assert.equal(MT.caption(g, { ...o, cluster: undefined }, "ja"), "");
  for (const x of MT.GENOMES) for (const l of ["ja", "en"]) for (const c of MT.clusters(x, ["16S rRNA"])) assert.ok(!/undefined|NaN/.test(MT.caption(x, { view: "zoom", hi: ["16S rRNA"], cluster: c, primers: [], trna: true }, l)));
});

test("画面の文にはすべて英語がある", () => {
  const read = (f) => readFileSync(new URL(`../${f}`, import.meta.url), "utf8"), JA = /[\u3040-\u30ff\u4e00-\u9fff]/;
  const html = read("index.html"), used = new Set();
  for (const m of html.replace(/<option value="ja">日本語<\/option>/g, "").matchAll(/>([^<>]+)</g)) if (JA.test(m[1])) used.add(m[1].trim());
  for (const m of html.replace(/<meta[^>]*>/g, "").matchAll(/(?:placeholder|aria-label|title)="([^"]+)"/g)) if (JA.test(m[1])) used.add(m[1]);
  for (const f of ["app", "genbank", "primers"]) {
    const code = read(`js/${f}.js`).replace(/^\s*\/\/.*$|\s\/\/ .*$/gm, "");
    for (const m of code.matchAll(/"([^"\n]*)"/g)) if (JA.test(m[1])) used.add(m[1]);
  }
  for (const g of [...MT.GENOMES, ...MT.CPDNA, ...MT.RDNA, ...MT.PROK]) used.add(g.group).add(g.ja);
  assert.ok(used.size > 90);
  const holes = (s) => (s.match(/\{\d\}/g) || []).sort().join();
  for (const s of used) {
    assert.ok(MT.EN[s], `英語がない: ${s}`);
    assert.equal(holes(MT.EN[s]), holes(s), s);
  }
  for (const s of Object.keys(MT.EN)) {
    assert.ok(!JA.test(MT.EN[s]), `英語に日本語が残っている: ${s}`);
    assert.ok(used.has(s) || !JA.test(s), `使っていない: ${s}`);
  }
});

// ---- 核の rDNA ----
test("rDNA の record は、18S から 28S までが順に並んでいる", () => {
  assert.equal(MT.RDNA.length, 14);
  for (const g of MT.RDNA) {
    assert.equal(g.seq.length, g.L, g.acc);
    assert.equal(g.locus, "rdna");
    const x = ["18S rRNA", "ITS1", "5.8S rRNA", "ITS2", "28S rRNA"].map((n) => { const f = F(g, n); assert.equal(f.length, 1, `${g.acc} ${n}`); return f[0]; });
    for (let i = 1; i < 5; i++) assert.equal(x[i].s, x[i - 1].e + 1, `${g.acc} ${x[i].n}`);
    assert.ok(x[2].e - x[2].s > 140 && x[2].e - x[2].s < 180, `${g.acc} 5.8S`);
    // V9 の reverse primer は 18S の終わりにある。注釈の境界がずれた record を内蔵に入れないための確認
    const v9 = MT.findPrimer(g, P("1389F / 1510R"));
    if (v9) assert.ok(x[0].e - v9.e >= 0 && x[0].e - v9.e < 20, `${g.acc} 18S の終わり`);
    if (!x[0].p) assert.ok(x[0].e - x[0].s > 1750 && x[0].e - x[0].s < 2000, `${g.acc} 18S`);
  }
  assert.deepEqual(MT.RDNA.filter((g) => g.f.some((x) => x.p)).map((g) => g.acc), ["MK142298.1"]);
  // 注釈のないヒトの ITS は、rRNA の間とする
  const h = G("NR_145819");
  assert.ok(h.between);
  assert.deepEqual(["ITS1", "ITS2"].map((n) => [F(h, n)[0].s, F(h, n)[0].e]), [[5524, 6600], [6758, 7924]]);
});

const gb = (rows, seq, extra = "") => `LOCUS       XX000002                  ${seq.length} bp    DNA     linear   PLN 01-JAN-2020
VERSION     XX000002.1
  ORGANISM  Testus fungus
            Eukaryota; Fungi.
FEATURES             Location/Qualifiers
     source          1..${seq.length}
                     /organism="Testus fungus"${extra}
${rows.map(([k, l, q]) => `     ${k.padEnd(16)}${l}\n                     ${q}`).join("\n")}
ORIGIN
        1 ${seq.toLowerCase()}
//
`;
test("rDNA の注釈の書き方の違いと、逆向き・くり返しの record", () => {
  const seq = "ACGTTGCAAC".repeat(20) + "GGATC";
  const names = (rows, extra) => { const g = MT.parseGenBank(gb(rows, seq, extra)); return [g, g.f.map((x) => [x.n, x.s, x.e])]; };
  const want = [["5' ETS", 1, 9], ["18S rRNA", 10, 50], ["ITS1", 51, 80], ["5.8S rRNA", 81, 100], ["ITS2", 101, 130], ["28S rRNA", 131, 200]];
  const [g, a] = names([["intron", "1..9", '/note="external transcribed spacer"'], ["rRNA", "10..50", '/product="small subunit ribosomal RNA"'], ["misc_RNA", "51..80", '/product="internal transcribed spacer 1"'],
    ["rRNA", "81..100", '/product="5.8S ribosomal RNA"'], ["misc_feature", "101..130", '/note="internal transcribed spacer 2, ITS2"'], ["rRNA", "131..200", '/product="25S ribosomal RNA"'], ["rRNA", "202..205", '/product="18S ribosomal RNA"']]);
  assert.deepEqual(a, want);
  assert.equal(g.lsu, "25S");
  // 逆向きの record は、18S が左になるように裏返す
  const L = seq.length, c = (s, e) => `complement(${L + 1 - e}..${L + 1 - s})`;
  const [r] = names([["rRNA", c(131, 200), '/product="28S ribosomal RNA"'], ["rRNA", c(81, 100), '/product="5.8S ribosomal RNA"'], ["rRNA", c(10, 50), '/product="18S ribosomal RNA"']]);
  assert.ok(r.flip && r.between);
  assert.deepEqual(r.f.map((x) => [x.n, x.s, x.e]), want.slice(1));
  assert.equal(r.seq.slice(0, 5), "GATCC");
  // 位置の分からない record は、遺伝子なしとして扱う。ミトコンドリアの rRNA は rDNA としない
  assert.equal(names([["misc_RNA", "<1..>205", '/note="contains 18S ribosomal RNA, internal transcribed spacer 1, 5.8S ribosomal RNA"']])[1].length, 0);
  assert.equal(names([["rRNA", "10..50", '/product="small subunit ribosomal RNA"']], '\n                     /organelle="mitochondrion"')[0].locus, undefined);
});

test("rDNA の primer は注釈と合う場所にあり、ミトコンドリアの primer と混ざらない", () => {
  const want = { "SSU_F04 / SSU_R22": ["18S rRNA", "18S rRNA"], "TAReuk454FWD1 / TAReukREV3": ["18S rRNA", "18S rRNA"], "1389F / 1510R": ["18S rRNA", "18S rRNA"], "ITS1F / ITS2": ["18S rRNA", "5.8S rRNA"],
    "gITS7 / ITS4": ["5.8S rRNA", "28S rRNA"], "UniPlantF / UniPlantR": ["5.8S rRNA", "28S rRNA"], "SYM_VAR_5.8S2 / SYM_VAR_REV": ["5.8S rRNA", "28S rRNA"], "LR0R / LR3": ["28S rRNA", "28S rRNA"] };
  const seen = new Set();
  for (const g of MT.RDNA) for (const p of MT.PRIMERS.filter((q) => MT.isTarget(g, q))) {
    const h = MT.findPrimer(g, p), at = (b) => g.f.find((x) => x.s <= b && b <= x.e)?.n;
    if (!h && g.f.some((x) => x.p)) continue; // 一部だけの record には、primer の位置がないことがある
    assert.ok(h && h.mf + h.mr <= 1, `${g.acc} ${p.n}`);
    assert.deepEqual([at(h.s), at(h.e)], want[p.n], `${g.acc} ${p.n}`);
    seen.add(p.n);
  }
  assert.equal(seen.size, 8);
  // 領域の外から始まる primer も、挟まれた部分がその領域にあれば選べる
  const e = G("MH468771"), on = (hi) => MT.PRIMERS.filter((p) => MT.isTarget(e, p) && MT.inCluster(e, MT.clusters(e, hi)[0], MT.findPrimer(e, p))).map((p) => p.n);
  assert.deepEqual(on(["ITS1"]), ["ITS1F / ITS2"]);
  assert.deepEqual(on(["ITS2"]), ["gITS7 / ITS4"]);
  assert.ok(!MT.isTarget(G("NC_002333"), P("1389F / 1510R")) && !MT.isTarget(G("JN628435"), P("MiFish-U")));
});

test("rDNA は直線として扱う", () => {
  const g = G("KM036282");
  // 端どうしをつながない。全部を選んでも拡大できる
  assert.equal(MT.clusters(g, ["18S rRNA", "28S rRNA"]).length, 1);
  assert.ok(!MT.clusters(g, g.f.map((x) => x.n))[0].wide);
  const seq = g.seq.slice(700) + g.seq.slice(0, 700); // V4 の途中で切ると、もう見つからない
  assert.equal(MT.findPrimer({ ...g, seq }, P("TAReuk454FWD1 / TAReukREV3")), null);
});

test("rDNA の全体図の縮尺は、図の幅の 4 分の 1 に収まる", () => {
  for (const g of MT.RDNA) for (const shape of ["wide", "square"]) {
    const { svg, W } = MT.draw(g, { shape }), [, end] = svg.match(/M40 \d+H([\d.]+)M40/);
    assert.ok(end - 40 > 20 && end - 40 <= W * 0.25 + 1, `${g.acc} ${shape} ${end}`);
  }
});

test("rDNA の説明文とクレジット", () => {
  const g = G("MH468771"), p = P("ITS1F / ITS2"), o = { view: "zoom", hi: ["ITS1"], cluster: MT.clusters(g, ["ITS1"])[0], primers: [MT.findPrimer(g, p)], trna: true };
  assert.match(MT.caption(g, o, "en"), /^Location of ITS1 \(234 bp\) in the Flammulina velutipes nuclear ribosomal DNA .*ITS1F \/ ITS2, 322 bp/);
  assert.match(MT.caption(g, { ...o, view: "ring", hi: [], primers: [] }, "ja"), /緑が ITS。ITS：internal transcribed spacer。/);
  assert.ok(MT.caption(G("NR_145819"), o, "ja").includes("隣り合う rRNA 遺伝子の間"));
  assert.ok(MT.caption(G("MK142298"), { ...o, view: "zoom", hi: ["28S rRNA"], cluster: MT.clusters(G("MK142298"), ["28S rRNA"])[0], primers: [] }, "ja").includes("28S rRNA（一部のみ）"));
  assert.match(MT.creditText(g, [p], "en"), /GenBank MH468771\.1 .*Gardes & Bruns 1993, .*; White et al\. 1990, /);
  for (const x of MT.RDNA) for (const l of ["ja", "en"]) for (const view of ["ring", "zoom"]) for (const n of x.f.map((f) => f.n)) {
    const s = MT.caption(x, { view, hi: [n], cluster: MT.clusters(x, [n])[0], primers: [], trna: true }, l);
    assert.ok(s && !/undefined|NaN|mitochond|ミトコンドリア|tRNA/.test(s), `${x.acc} ${n}`);
  }
});

test("NCBI への接続に失敗したら、1 度だけやり直す", async (t) => {
  const real = [globalThis.fetch, globalThis.setTimeout];
  t.after(() => { [globalThis.fetch, globalThis.setTimeout] = real; });
  globalThis.setTimeout = (f) => f(); // 待ち時間を省く
  let n = 0;
  globalThis.fetch = async () => { n++; throw new TypeError("Failed to fetch"); };
  await assert.rejects(MT.fetchRecord("XX000001"), TypeError);
  assert.equal(n, 2);
  n = 0;
  globalThis.fetch = async () => { if (n++ === 0) throw new TypeError("Failed to fetch"); return { ok: true, status: 200, json: async () => ({ result: { uids: ["1"], 1: { slen: 300000 } } }) }; };
  await assert.rejects(MT.fetchRecord("XX000001"), /300,000/);
});

// ---- 葉緑体 ----
test("葉緑体の record は、マーカー領域とその前後の配列を持つ", () => {
  assert.equal(MT.CPDNA.length, 8);
  for (const g of MT.CPDNA) {
    assert.ok(g.locus === "cp" && g.circular && !g.seq, g.acc);
    assert.equal(F(g, "rbcL").length, 1, g.acc);
    for (const x of g.f.filter((y) => y.m)) assert.ok(g.win.some(([s, q]) => MT.dist(s, x.s, g.L) >= 999 && MT.dist(s, x.s, g.L) + MT.span(x.s, x.e, g.L) + 999 <= q.length), `${g.acc} ${x.n}`);
  }
  const m = (acc) => Object.fromEntries(G(acc).f.filter((y) => y.m).map((x) => [x.n, [x.s, x.e]]));
  assert.deepEqual(m("NC_000932"), { "trnH–psbA": [77, 382], matK: [2056, 3570], "trnL intron": [46929, 47440], rbcL: [54958, 56397] });
  // イネの trnH–psbA は起点をまたぐ
  assert.deepEqual(m("NC_031333")["trnH–psbA"], [134044, 81]);
  assert.ok(G("NC_036014").byPrimer && !G("NC_000932").byPrimer);
  assert.deepEqual(Object.keys(m("NC_008588")), ["rbcL"]);
});

test("葉緑体の IR を配列から求める", () => {
  const ir = (acc) => G(acc).ir.map((x) => [x.s, x.e]);
  assert.deepEqual(ir("NC_000932"), [[84171, 110434], [128215, 154478]]);
  assert.deepEqual(ir("NC_008588"), [[63675, 70586], [110458, 117369]]); // 注釈の位置と同じ
  assert.deepEqual([ir("NC_010548"), ir("NC_001865")], [[], []]); // スギとクロレラにはない
});

test("葉緑体の primer", () => {
  const at = (acc, n) => MT.findPrimer(G(acc), P(n));
  for (const [acc, ins] of [["NC_000932", 48], ["NC_031333", 52], ["NC_036014", 125], ["NC_010548", 40]]) assert.equal(at(acc, "trnL g / h").ins, ins, acc);
  const v = at("NC_008588", "Diat_rbcL_708F / R3"); // 混合した primer のうち、最も合うものを使う。全体で 312 bp
  assert.deepEqual([v.ins + v.lf + v.lr, v.mf + v.mr], [312, 1]);
  const h = at("NC_031333", "psbA3'f / trnHf_05");
  assert.deepEqual([h.s, h.e, h.d], [133991, 156, -1]);
  for (const g of MT.CPDNA) for (const p of MT.PRIMERS.filter((q) => MT.isTarget(g, q))) {
    const q = MT.findPrimer(g, p), n = { "trnL g / h": "trnL intron", "trnL c / d": "trnL intron", "matK 3F_KIM / 1R_KIM": "matK", "psbA3'f / trnHf_05": "trnH–psbA" }[p.n] || "rbcL";
    if (q) assert.ok(MT.inCluster(g, MT.clusters(g, [n])[0], q), `${g.acc} ${p.n}`);
  }
});

test("葉緑体の名前・説明文・図", () => {
  const g = G("NC_000932"), o = { view: "zoom", hi: ["trnL intron"], cluster: MT.clusters(g, ["trnL intron"])[0], primers: [MT.findPrimer(g, P("trnL g / h"))], trna: true };
  assert.match(MT.caption(g, o, "en"), /^Location of trnL intron \(512 bp\) in the Arabidopsis thaliana chloroplast genome \(154,478 bp; bottom\).*trnL g \/ h, 48 bp/);
  const ring = MT.draw(g, {}).svg;
  assert.ok(ring.includes('<tspan font-style="italic">rbcL</tspan>') && ring.includes(">LSC<") && ring.includes(">SSC<") && !ring.includes("ndhB"));
  assert.ok(!MT.draw(G("NC_010548"), {}).svg.includes(">LSC<"));
  // イネでは、trnH と psbA の間に rps19 がある
  const r = G("NC_031333"), z = { view: "zoom", hi: ["trnH–psbA"], cluster: MT.clusters(r, ["trnH–psbA"])[0], primers: [], trna: true };
  assert.ok(MT.caption(r, z, "ja").includes("rps19 を含む") && !MT.draw(r, z).svg.includes("rps19") && !MT.caption(g, o, "ja").includes("trnH–psbA"));
  assert.match(MT.creditText(g, [P("psbA3'f / trnHf_05")], "en"), /Sang et al\. 1997, https[^;]*; Tate & Simpson 2003\)/);
  for (const x of MT.CPDNA) for (const l of ["ja", "en"]) for (const view of ["ring", "zoom"]) for (const n of x.f.filter((f) => f.m).map((f) => f.n)) for (const hi of [[n], []]) {
    const s = MT.caption(x, { view, hi, cluster: MT.clusters(x, [n])[0], primers: [], trna: true }, l);
    assert.ok(s && !/undefined|NaN|mitochond|ミトコンドリア|  /.test(s), `${x.acc} ${n} ${s}`);
  }
});

// ---- 細菌・古細菌の 16S ----
test("16S の可変領域は、大腸菌の位置を配列の並びで当てはめる", () => {
  assert.equal(MT.PROK.length, 8);
  const at = (g) => g.f.map((x) => [x.s, x.e]), [e] = MT.PROK;
  assert.deepEqual(at(e), [[69, 99], [137, 242], [433, 497], [576, 682], [822, 879], [986, 1043], [1117, 1173], [1243, 1294], [1435, 1465]]);
  for (const g of MT.PROK) {
    assert.ok(g.locus === "16s" && g.seq.length === g.L && g.L > 1400 && g.L < 1600, g.acc);
    assert.deepEqual(g.f.map((x) => x.n).join(""), "V1V2V3V4V5V6V7V8V9", g.acc);
    for (let i = 1; i < 9; i++) assert.ok(g.f[i].s > g.f[i - 1].e, g.acc);
    // 515F / 806R は V4 を、341F / 785R は V3 と V4 をはさむ
    const [a, b] = ["515F / 806R", "341F / 785R"].map((n) => MT.findPrimer(g, P(n))), v3 = g.f[2], v4 = g.f[3];
    assert.deepEqual([a.ins, a.mf + a.mr], [253, 0], g.acc);
    assert.ok(a.s + a.lf <= v4.s && a.e - a.lr >= v4.e && b.s + b.lf <= v3.s && b.e - b.lr >= v4.e, g.acc);
  }
});

test("16S の primer の位置は、大腸菌では名前の番号と合う", () => {
  const at = (acc, n) => { const h = MT.findPrimer(G(acc), P(n)); return h && [h.s, h.e, h.mf, h.mr]; };
  assert.deepEqual(["515F / 806R", "341F / 785R", "515F / 926R", "27F / 338R", "799F / 1193R", "27F / 1492R"].map((n) => at("NR_102804", n)),
    [[515, 806, 0, 0], [341, 805, 0, 0], [515, 926, 0, 0], [8, 356, 0, 0], [781, 1194, 0, 0], [8, 1513, 0, 0]]);
  const cp = MT.PROK.at(-1);
  assert.ok(cp.cp && MT.isTarget(cp, P("515F / 806R")) && !MT.isTarget(G("NR_102804"), P("V16S-U")) && !MT.isTarget(G("NC_002333"), P("515F / 806R")));
  assert.equal(MT.findPrimer(cp, P("799F / 1193R")).mf, 4); // 葉緑体を避ける primer
  assert.equal(at("NR_102913", "27F / 1492R"), null); // 古細菌には 27F が合わない
});

test("16S の record の読み取り: 逆向き・一部だけ・16S のない record", () => {
  const e = MT.PROK[0], rc = (s) => [...s].reverse().map((c) => ({ A: "T", C: "G", G: "C", T: "A" })[c]).join("");
  const rec = (rows, seq, extra, lin = "Bacteria; Testota.") => MT.parseGenBank(gb(rows, seq, extra).replace("Eukaryota; Fungi.", lin));
  const full = ["rRNA", "1..1542", '/product="16S ribosomal RNA"'];
  assert.deepEqual(rec([full], e.seq).f, e.f);
  const g = rec([["rRNA", "complement(11..1552)", '/product="16S ribosomal RNA"'], ["rRNA", "1..9", '/product="5S ribosomal RNA"']], "ACGTACGTAC" + rc(e.seq) + "GGGTT");
  assert.ok(g.crop && g.L === 1542 && g.seq === e.seq);
  assert.deepEqual(g.f, e.f);
  // V3 の途中から V5 の途中まで
  const p = rec([["rRNA", "<1..>391", '/product="16S ribosomal RNA"']], e.seq.slice(459, 850));
  assert.deepEqual(p.f.map((x) => [x.n, x.s, x.e, !!x.p]), [["V3", 1, 38, true], ["V4", 117, 223, false], ["V5", 363, 391, true]]);
  assert.ok(p.p && !p.crop);
  assert.throws(() => rec([["CDS", "1..90", '/gene="recA"']], e.seq), /16S rRNA の注釈がありません/);
  const cp = '\n                     /organelle="plastid:chloroplast"';
  assert.ok(rec([full], e.seq, cp, "Eukaryota; Viridiplantae.").cp);
  assert.equal(rec([full], e.seq, '\n                     /organelle="mitochondrion"', "Eukaryota; Metazoa.").locus, undefined);
});

test("16S の図・説明文・クレジット", () => {
  const g = MT.PROK[0], cp = MT.PROK.at(-1), o = { view: "map", hi: ["V4"], primers: [MT.findPrimer(g, P("515F / 806R"))] };
  const { svg } = MT.draw(g, o);
  assert.ok(svg.includes(">V9<") && svg.includes("515F / 806R  253 bp") && svg.includes("16S rRNA gene (1,542 bp)") && svg.includes("excluding primers"));
  assert.ok(MT.draw(cp, {}).svg.includes("chloroplast 16S rRNA gene"));
  assert.ok(svg.includes('<tspan font-style="italic">Escherichia coli</tspan> str. K-12') && svg.includes('fill="#d1480a"') && !svg.includes("fill-opacity"));
  // 点線は、下の段の primer の名前を横切らない
  for (const x of MT.PROK) for (const scale of [0.85, 1, 1.2]) for (const skip of ["", "27F / 338R", "515F / 926R", "341F / 785R"]) {
    const ps = MT.PRIMERS.filter((p) => MT.isTarget(x, p) && p.n !== skip).map((p) => MT.findPrimer(x, p)).filter(Boolean).slice(-4), s = MT.draw(x, { ...o, scale, primers: ps }).svg;
    const lines = [...s.matchAll(/M([\d.]+) ([\d.]+)V[\d.]+M([\d.]+) [\d.]+V[\d.]+" stroke="#16211f" stroke-width="2" stroke-dasharray/g)].flatMap((m) => [[+m[1], +m[2]], [+m[3], +m[2]]]);
    assert.equal(lines.length, ps.length * 2);
    for (const m of s.matchAll(/<text x="([\d.]+)" y="([\d.]+)" font-size="([\d.]+)"[^>]*font-weight="700">([^<]* \/ [^<]*)</g)) for (const [lx, ly] of lines)
      assert.ok(ly >= +m[2] - m[3] * 0.8 || Math.abs(lx - m[1]) >= MT.measure(m[4], +m[3], 1) / 2 - 1, `${x.acc} ${scale} ${skip} ${m[4]}`);
  }
  assert.match(MT.caption(g, o, "ja"), /の 16S rRNA 遺伝子（1,542 bp）の可変領域の位置。V4（107 bp）を色で示す。.*515F \/ 806R が 253 bp.*Chakravorty et al\. \(2007\) による。$/);
  assert.match(MT.caption(cp, o, "en"), /^Variable regions of the Arabidopsis thaliana chloroplast 16S rRNA gene \(1,491 bp\)\. V4 \(107 bp\) is highlighted\..*Escherichia coli/);
  assert.match(MT.creditText(g, [P("27F / 1492R")], "en"), /Chakravorty et al\. 2007, https.*27F \/ 1492R \(Lane 1991; Frank et al\. 2008, https/);
  assert.ok(!MT.creditText(G("NC_002333"), [], "ja").includes("Chakravorty"));
  for (const x of MT.PROK) for (const l of ["ja", "en"]) for (const hi of [[], ["V3", "V4"], x.f.map((f) => f.n)]) for (const shape of ["wide", "square"]) {
    const q = { view: "map", hi, shape, scale: 1.2, primers: MT.PRIMERS.filter((p) => MT.isTarget(x, p)).map((p) => MT.findPrimer(x, p)).filter(Boolean).slice(0, 4) };
    assert.ok(!/undefined|NaN|  /.test(MT.caption(x, q, l)) && !/undefined|NaN/.test(MT.draw(x, q).svg), x.acc);
  }
});
