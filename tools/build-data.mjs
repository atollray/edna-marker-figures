// 代表種の配列と注釈を NCBI RefSeq から取り、js/data.js を作る。
//   node tools/build-data.mjs
import { writeFile } from "node:fs/promises";
import "../js/i18n.js";
import "../js/genbank.js";
import "../js/primers.js";

// accession、分類群、和名
const TAXA = [
  ["NC_002333", "魚類", "ゼブラフィッシュ"], ["NC_002707", "魚類", "ニホンウナギ"], ["NC_001606", "魚類", "コイ"], ["NC_002734", "魚類", "アユ"],
  ["NC_001573", "両生類", "アフリカツメガエル"], ["NC_001323", "鳥類", "ニワトリ"], ["NC_012920", "哺乳類", "ヒト"],
  ["NC_024511", "昆虫", "キイロショウジョウバエ"], ["NC_002184", "甲殻類", "ウシエビ"], ["NC_001276", "二枚貝", "マガキ"],
  ["NC_001453", "ウニ", "アメリカムラサキウニ"], ["NC_003522", "サンゴ", "ウスエダミドリイシ"],
];
const day = new Date().toLocaleDateString("sv");
const out = [];
for (const [acc, group, ja] of TAXA) {
  const g = await MT.fetchRecord(acc);
  if (g.seq.length !== g.L) throw new Error(`${acc}: 配列の長さが合わない`);
  out.push({ group, ja, date: day, ...g });
  console.log(ja, g.acc, g.sp, g.L, g.f.length);
  await new Promise((r) => setTimeout(r, 1500));
}
await writeFile(new URL("../js/data.js", import.meta.url),
  `// tools/build-data.mjs が作る。手で直さない。出所: NCBI RefSeq、取得日 ${day}\n(globalThis.MT ??= {}).GENOMES = [\n${out.map((g) => JSON.stringify(g)).join(",\n")}\n];\n`);
