// 代表種の配列と注釈を NCBI から取り、js/data.js(ミトコンドリア)、js/data-cp.js(葉緑体)、js/data-rdna.js(核の rDNA)、js/data-16s.js(16S rRNA)を作る。
//   node tools/build-data.mjs mt
//   node tools/build-data.mjs cp
//   node tools/build-data.mjs rdna
//   node tools/build-data.mjs 16s
import { writeFile } from "node:fs/promises";
import "../js/i18n.js";
import "../js/genbank.js";
import "../js/primers.js";

// accession、分類群、和名。長い record の一部だけを使うときは、範囲も書く
const SETS = {
  mt: { file: "data.js", name: "GENOMES", from: "NCBI RefSeq", taxa: [
    ["NC_002333", "魚類", "ゼブラフィッシュ"], ["NC_002707", "魚類", "ニホンウナギ"], ["NC_001606", "魚類", "コイ"], ["NC_002734", "魚類", "アユ"],
    ["NC_001573", "両生類", "アフリカツメガエル"], ["NC_001323", "鳥類", "ニワトリ"], ["NC_012920", "哺乳類", "ヒト"],
    ["NC_024511", "昆虫", "キイロショウジョウバエ"], ["NC_002184", "甲殻類", "ウシエビ"], ["NC_001276", "二枚貝", "マガキ"],
    ["NC_001453", "ウニ", "アメリカムラサキウニ"], ["NC_003522", "サンゴ", "ウスエダミドリイシ"],
  ] },
  cp: { file: "data-cp.js", name: "CPDNA", from: "NCBI RefSeq", taxa: [
    ["NC_000932", "被子植物", "シロイヌナズナ"], ["NC_031333", "被子植物", "イネ"], ["NC_036014", "被子植物", "アマモ"], ["NC_010548", "裸子植物", "スギ"],
    ["NC_037507", "コケ植物", "ゼニゴケ"], ["NC_001865", "緑藻", "クロレラ属"], ["NC_018523", "褐藻", "マコンブ"], ["NC_008588", "珪藻", "フェオダクチラム属"],
  ] },
  rdna: { file: "data-rdna.js", name: "RDNA", from: "NCBI RefSeq・GenBank", taxa: [
    ["JN628435", "魚類", "コイ"], ["X02995", "両生類", "アフリカツメガエル"], ["KT445934", "鳥類", "ニワトリ"], ["NR_145819", "哺乳類", "ヒト"],
    ["OM352413", "昆虫", "アオタテハモドキ"], ["MF993124", "カイアシ類", "カラヌス属"], ["MK419106", "二枚貝", "ミドリイガイ"],
    ["AM981272", "ウニ", "ヨーロッパムラサキウニ"], ["EU276014", "クラゲ", "ミズクラゲ属"], ["MH468771", "菌類", "エノキタケ"], ["KM036282", "植物", "イネ"],
    ["LC814761", "珪藻", "スケレトネマ属"], ["JX402086", "渦鞭毛藻", "プロロケントルム属"], ["MK142298", "渦鞭毛藻", "褐虫藻"],
  ] },
  // 1 番目の大腸菌は、可変領域の位置の基準にも使うので動かさない
  "16s": { file: "data-16s.js", name: "PROK", from: "NCBI RefSeq", taxa: [
    ["NR_102804", "細菌", "大腸菌"], ["NR_112116", "細菌", "枯草菌"], ["NR_074784", "細菌", "バクテロイデス属"], ["NR_074224", "細菌", "ペラギバクター属"],
    ["NR_074309", "シアノバクテリア", "シネココッカス属"], ["NR_074314", "シアノバクテリア", "ミクロキスティス属"], ["NR_102913", "古細菌", "ニトロソプミルス属"],
    ["NC_000932", "葉緑体（比較用）", "シロイヌナズナ", [101012, 102502]],
  ] },
};
const set = SETS[process.argv[2]];
if (!set) throw new Error("mt、cp、rdna、16s のどれかを指定する");
const day = new Date().toLocaleDateString("sv");
const out = [];
for (const [acc, group, ja, range] of set.taxa) {
  const g = await MT.fetchRecord(acc, range);
  if (set.name === "PROK") MT.PROK ??= [g];
  if (g.win ? !g.win.length : g.seq.length !== g.L) throw new Error(`${acc}: 配列の長さが合わない`);
  if ((g.locus || "mt") !== process.argv[2]) throw new Error(`${acc}: 種類が違う`);
  out.push({ group, ja, date: day, ...g });
  console.log(ja, g.acc, g.sp, g.L, g.f.map((x) => x.n + (x.p ? "(一部)" : "")).length);
  await new Promise((r) => setTimeout(r, 1200));
}
await writeFile(new URL(`../js/${set.file}`, import.meta.url),
  `// tools/build-data.mjs が作る。手で直さない。出所: ${set.from}、取得日 ${day}\n(globalThis.MT ??= {}).${set.name} = [\n${out.map((g) => JSON.stringify(g)).join(",\n")}\n];\n`);
