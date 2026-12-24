# edna-marker-figures

環境DNA（eDNA）の発表などで、マーカー領域を説明する図を作るツールです。生物と領域を選ぶと、ミトコンドリアDNA、葉緑体DNA、核の rDNA（18S・ITS・28S）、細菌・古細菌の 16S rRNA（V1〜V9）の図をスライド用の画像として保存できます。

画面は日本語と英語に対応しています（右上で切り替え）。

**English:** A browser tool for making figures of eDNA marker regions in mitochondrial DNA (12S, 16S, COI and others), chloroplast DNA (trnL, rbcL, matK and trnH–psbA), nuclear rDNA (18S, ITS and 28S) and prokaryotic 16S rRNA (V1–V9) for slides and papers. Open `index.html`, choose an organism and regions, and save the figure as PNG or SVG. The interface is available in English (top right). Figures are free to use for any purpose; please consider citing the accession and retrieval date.

## 使い方

`index.html` をブラウザで開きます。インストールは不要で、ネットにつながっていなくても使えます（ほかの種を NCBI から読み込むときだけ接続が必要です）。

1. DNA（ミトコンドリア、葉緑体、核 rDNA、細菌・古細菌 16S）と生物を選びます。
2. 領域を選びます。複数選べ、図の遺伝子をクリックしても選べます。何も選ばないと、全体が遺伝子の種類ごとに色分けされます。
3. 「環状図」（核 rDNA では「全体図」）か「拡大図と primer」を選びます。細菌・古細菌 16S では、1つの図に全長と primer が入ります。
4. PNG か SVG で保存するか、画像をコピーしてスライドに貼り付けます。背景は白か透過を選べます。図の中の文字は英語です。

SVG は、PowerPoint で図形に変換すると色や文字を直せます。

### ほかの種を使う

「ほかの種を使う」に、ミトコンドリアゲノム、葉緑体ゲノム、核 rDNA、16S rRNA のどれかの NCBI accession（例：`NC_002707`、`NC_022958`、`LC505033`、`NR_074540`）を入れます。種類は自動で見分けます。核 rDNA では、18S・5.8S・28S の位置がそれぞれ注釈されている record が使えます。入力した accession は NCBI に送られます。

### primer

内蔵の primer のほかに、forward と reverse の配列を入れて追加できます。

**ミトコンドリア**

| primer | 対象 | 出典 |
|---|---|---|
| MiFish-U、MiFish-E | 条鰭類、軟骨魚類 | [Miya et al. 2015](https://doi.org/10.1098/rsos.150088) |
| 12S-V5 | 脊椎動物 | [Riaz et al. 2011](https://doi.org/10.1093/nar/gkr732) |
| teleo | 真骨類 | [Valentini et al. 2016](https://doi.org/10.1111/mec.13428) |
| Ac16S | 条鰭類 | [Evans et al. 2016](https://doi.org/10.1111/1755-0998.12433) |
| Fish16S | 魚類 | [Berry et al. 2017](https://doi.org/10.1002/ece3.3123) |
| V16S-U | 脊椎動物 | [Wang et al. 2023](https://doi.org/10.3389/fevo.2023.1164206) |
| mlCOIintF / jgHCO2198 | 動物 | [Leray et al. 2013](https://doi.org/10.1186/1742-9994-10-34) |
| LCO1490 / HCO2198 | 動物 | [Folmer et al. 1994](https://pubmed.ncbi.nlm.nih.gov/7881515/) |

**葉緑体**

| primer | 領域 | 対象 | 出典 |
|---|---|---|---|
| trnL g / h | trnL (UAA) intron の P6 loop | 陸上植物 | [Taberlet et al. 2007](https://doi.org/10.1093/nar/gkl938) |
| trnL c / d | trnL (UAA) intron | 陸上植物 | [Taberlet et al. 1991](https://doi.org/10.1007/BF00037152) |
| rbcLa-F / rbcLa-R | rbcL | 陸上植物 | [Kress & Erickson 2007](https://doi.org/10.1371/journal.pone.0000508)、[Kress et al. 2009](https://doi.org/10.1073/pnas.0909820106) |
| Diat_rbcL_708F / R3（混合） | rbcL | 珪藻 | [Vasselon et al. 2017](https://doi.org/10.1016/j.ecolind.2017.06.024) |
| matK 3F_KIM / 1R_KIM | matK | 被子植物 | [CBOL Plant Working Group 2009](https://doi.org/10.1073/pnas.0905845106) |
| psbA3'f / trnHf_05 | trnH–psbA | 陸上植物 | [Sang et al. 1997](https://doi.org/10.2307/2446155)、Tate & Simpson 2003 |

matK の 3F_KIM と 1R_KIM は、K.-J. Kim による未発表の primer として引用されているものです。

**核 rDNA**

| primer | 領域 | 対象 | 出典 |
|---|---|---|---|
| SSU_F04 / SSU_R22 | 18S V1–V2 | 動物 | [Fonseca et al. 2010](https://doi.org/10.1038/ncomms1095) |
| TAReuk454FWD1 / TAReukREV3 | 18S V4 | 真核生物 | [Stoeck et al. 2010](https://doi.org/10.1111/j.1365-294X.2009.04480.x) |
| 1389F / 1510R | 18S V9 | 真核生物 | [Amaral-Zettler et al. 2009](https://doi.org/10.1371/journal.pone.0006372) |
| ITS1F / ITS2 | ITS1 | 菌類 | [Gardes & Bruns 1993](https://doi.org/10.1111/j.1365-294X.1993.tb00005.x)、[White et al. 1990](https://doi.org/10.1016/B978-0-12-372180-8.50042-1) |
| gITS7 / ITS4 | ITS2 | 菌類 | [Ihrmark et al. 2012](https://doi.org/10.1111/j.1574-6941.2012.01437.x)、[White et al. 1990](https://doi.org/10.1016/B978-0-12-372180-8.50042-1) |
| UniPlantF / UniPlantR | ITS2 | 陸上植物 | [Moorhouse-Gann et al. 2018](https://doi.org/10.1038/s41598-018-26648-2) |
| SYM_VAR_5.8S2 / SYM_VAR_REV | ITS2 | 褐虫藻 | [Hume et al. 2018](https://doi.org/10.7717/peerj.4816) |
| LR0R / LR3 | 28S D1–D2 | 菌類 | [Hopple & Vilgalys 1994](https://doi.org/10.1080/00275514.1994.12026378) |

**細菌・古細菌 16S**

| primer | 領域 | 対象 | 出典 |
|---|---|---|---|
| 515F / 806R | V4 | 細菌・古細菌 | [Parada et al. 2016](https://doi.org/10.1111/1462-2920.13023)、[Apprill et al. 2015](https://doi.org/10.3354/ame01753) |
| 341F / 785R | V3–V4 | 細菌 | [Klindworth et al. 2013](https://doi.org/10.1093/nar/gks808) |
| 515F / 926R | V4–V5 | 細菌・古細菌 | [Parada et al. 2016](https://doi.org/10.1111/1462-2920.13023) |
| 27F / 338R | V1–V2 | 細菌 | [Fierer et al. 2008](https://doi.org/10.1073/pnas.0807920105)、Lane 1991 |
| 799F / 1193R | V5–V7 | 細菌（葉緑体を避ける） | [Chelius & Triplett 2001](https://doi.org/10.1007/s002480000087)、[Bodenhausen et al. 2013](https://doi.org/10.1371/journal.pone.0056329) |
| 27F / 1492R | V1–V9 | 細菌 | Lane 1991、[Frank et al. 2008](https://doi.org/10.1128/AEM.02272-07) |

27F は、どちらの組でも M（A か C）を含む配列を使っています。

位置は、配列の一致（forward と reverse のそれぞれで不一致5塩基まで）から計算します。その種で増幅できるかどうかは示しません。図の bp は primer を除いた長さです。

## 図を使うときの記載

作った図は、発表・論文・授業などで自由に使えます。次の記載を勧めます。図の説明文とクレジットは自動で作られ、日本語か英語でコピーできます。

- 種名、accession、取得日：図の元データをたどれるように、書くことを強く勧めます。
- primer の出典論文：primer を図に出したときに勧めます。
- このツールの名前と URL：任意です。

画面右上の「利用規約」に、同じ内容と免責などを載せています。

## 注意

- 図は代表種1種のものです。同じ分類群でも、遺伝子の並びや長さが違う種があります。
- マガキの record では、12S rRNA と 16S rRNA がそれぞれ2か所に注釈されています。
- コイとマガキのミトコンドリアの record には、Control region の注釈がありません。
- 葉緑体の図で名前と色を付けるのは、trnL intron、rbcL、matK、trnH–psbA だけです。primer も、この4つの領域とその前後 1,000 bp の中だけを調べます。
- 葉緑体の逆向き反復（IR）は、record の注釈でなく配列から求めています。スギとクロレラ属の record には、長い IR がありません。
- アマモの葉緑体の record には trnL (UAA) の注釈がないため、trnL intron の範囲を primer c・d の位置から求めています。
- 核 rDNA は、くり返し並ぶ単位の1つを描いています。18S・ITS・28S の境界は record の注釈どおりで、record によって数塩基から十数塩基ほど違うことがあります。
- ヒトの核 rDNA の record には ITS の注釈がないため、隣り合う rRNA 遺伝子の間を ITS としています。
- 褐虫藻の核 rDNA の record には、18S と 28S の一部だけが入っています。
- 16S の V1〜V9 の範囲は record に書かれていません。大腸菌での位置（[Chakravorty et al. 2007](https://doi.org/10.1016/j.mimet.2007.02.005)）を、配列を並べてほかの種に当てはめています。範囲は文献によって少し違います。
- 細菌用の primer の多くは、葉緑体の 16S にも合います。比べられるように、シロイヌナズナの葉緑体の 16S も入れています。
- 799F は葉緑体と4塩基合いませんが、内蔵のシアノバクテリア2種とも4塩基合いません。シアノバクテリアを調べるときは注意してください。
- 細菌のゲノム全体は読み込めません。16S rRNA の record を使ってください。

## データ

内蔵の配列と注釈は、NCBI の [RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) と [GenBank](https://www.ncbi.nlm.nih.gov/genbank/) から取得したものです。accession と取得日は、`js/data.js`（ミトコンドリア）、`js/data-cp.js`（葉緑体）、`js/data-rdna.js`（核 rDNA）、`js/data-16s.js`（16S rRNA）と図のクレジットにあります。取り直すときは次を実行します（Node.js が必要）。

```
node tools/build-data.mjs mt
node tools/build-data.mjs cp
node tools/build-data.mjs rdna
node tools/build-data.mjs 16s
```

テストは次で実行します。

```
node --test "tests/*.mjs"
```

## ライセンス

コードは [MIT License](LICENSE) です。`js/data.js`、`js/data-cp.js`、`js/data-rdna.js`、`js/data-16s.js` の配列と注釈は NCBI のデータで、MIT の対象ではありません。
