// node --test "tests/*.mjs"
import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import "../js/i18n.js";
import "../js/genbank.js";
import "../js/primers.js";
import "../js/data.js";
import "../js/draw.js";
import "../js/credit.js";

const G = (acc) => MT.GENOMES.find((g) => g.acc.startsWith(acc));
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
  for (const g of MT.GENOMES) {
    const primers = MT.PRIMERS.map((p) => MT.findPrimer(g, p)).filter(Boolean);
    for (const x of new Set(g.f.filter((y) => y.k !== "tRNA").map((y) => y.n))) for (const cluster of MT.clusters(g, [x])) for (const o of [{ view: "ring" }, { view: "ring", shape: "square", scale: 1.2 }, { view: "zoom", primers, cluster }]) {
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
  for (const g of MT.GENOMES) used.add(g.group).add(g.ja);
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
