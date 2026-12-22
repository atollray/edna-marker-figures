# edna-marker-figures

環境DNA（eDNA）の発表などで、マーカー領域を説明する図を作るツールです。生物と領域を選ぶと、ミトコンドリアDNAの図をスライド用の画像として保存できます。

画面は日本語と英語に対応しています（右上で切り替え）。

**English:** A browser tool for making mitochondrial DNA figures of eDNA marker regions (12S, 16S, COI and others) for slides and papers. Open `index.html`, choose an organism and regions, and save the figure as PNG or SVG. The interface is available in English (top right). Figures are free to use for any purpose; please consider citing the accession and retrieval date.

## 使い方

`index.html` をブラウザで開きます。インストールは不要で、ネットにつながっていなくても使えます（ほかの種を NCBI から読み込むときだけ接続が必要です）。

1. 生物を選びます。
2. 領域を選びます。複数選べ、図の遺伝子をクリックしても選べます。何も選ばないと、全体が遺伝子の種類ごとに色分けされます。
3. 「環状図」か「拡大図と primer」を選びます。
4. PNG か SVG で保存するか、画像をコピーしてスライドに貼り付けます。背景は白か透過を選べます。図の中の文字は英語です。

SVG は、PowerPoint で図形に変換すると色や文字を直せます。

### ほかの種を使う

「ほかの種を使う」に、ミトコンドリアゲノムの NCBI accession（例：`NC_002707`）を入れます。入力した accession は NCBI に送られます。

### primer

内蔵の primer のほかに、forward と reverse の配列を入れて追加できます。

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
- コイとマガキの record には、Control region の注釈がありません。

## データ

内蔵の配列と注釈は [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) から取得したものです。accession と取得日は `js/data.js` と図のクレジットにあります。取り直すときは次を実行します（Node.js が必要）。

```
node tools/build-data.mjs
```

テストは次で実行します。

```
node --test "tests/*.mjs"
```

## ライセンス

コードは [MIT License](LICENSE) です。`js/data.js` の配列と注釈は NCBI RefSeq のデータで、MIT の対象ではありません。
