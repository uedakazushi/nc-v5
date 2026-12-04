# Noncommutative quintic del Pezzo threefolds

2026-12-05 / v0.1。現行資料の正本は `main`。

**最初に [研究方針](00_research_plan.md) を読む。**
最優先目標は、AS-regular Z-algebra によって非可換 quintic del Pezzo 3-fold を定義し、分類することである。
現時点では標準型の定義、古典点、有限テンソルへの還元と局所計算の入口を整えた。
全ての AS 正則代数の同型類・成分・境界、および標識を忘れた圏の分類は未完成である。

## 現在の数学的内容

古典モデルは `Pic(V5)=ZH`, `-K=2H`, `H^3=5` を満たす滑らかな三様体である。
標準 thread `(O(-1),U,Q^*,O)` を `E_(i+4)=E_i(2H)` で延長し、
`A^cl_ij=Hom(E_i,E_j)` を取る。既知の helix 理論から、これは二次 Koszul、
大域次元4、Gorenstein parameter4の左右 noetherian AS 正則 Z-algebra であり、
`qgr A^cl ≃ coh(V5)` となる。これは既知定理の適用である。

| 内容 | 現在の状態 |
| --- | --- |
| 生成数 `(5,3,5,7)`、二次関係数 `(5,10,5,10)`、Euler degree40 | RR、単純加群の分解、Hilbert行列を本文に記載し厳密計算で照合。 |
| 同じ標準数値型の AS 正則代数と非可換三様体の定義 | noetherian locus の `qgr` と標準 tails を用いる。一般の内在的 minifold 定義との同値は未証明。 |
| `5×3×5×7` quantum determinant による表示 | Bondal–Polishchuk の trace 付き Frobenius 対応を適用。二つの flattening rank は5と10。二次性の有限判定を記載。Koszul/noetherian の一般判定は残る。 |
| 古典テンソル `w=((f0,f1)_1,(f2,f3)_3)_4` | 二元形式の transvectant による明示式。SL2 表現論で古典点と同定し、係数・階数・overlapを検算。新規性未確認。 |
| 古典点での determinantal 接空間 | 次元123、基底変換軌道102、一次商21を有理数で計算。全 AS 変形との同一視は未証明。 |
| 自然な Jacobi スキームの非被約性 | 原点で非被約、二次 nilradical の次元7。既知の Poisson 分類を使った証明と公開式の独立検算を収録。新規性未確認。 |
| 39次元 thread algebra による形式変形の比較 | De Deken–Lowen の定理を適用。Artin 基底での比較であり、代数化や大域的分類とは区別する。 |

古典的な Poisson 零点集合の二成分だけから、非可換 AS 代数の全成分を結論しない。
次は古典テンソルの21次元の商方向に横断 slice を選び、二次障害と Jacobi 方程式を比較する。

## 現行資料

- [研究方針](00_research_plan.md)：目標、達成基準、確実性、次の具体的課題、一般原則と保存許可。
- [主原稿](papers/nc-v5.tex)：日本語 LuaLaTeX。本文は `papers/sections/` に分割した研究草稿。著者欄は空白。
- [研究ノート](notes/research_notes.md)：論文外の着想、障害、定義上の選択。
- [文献確認](notes/literature.md)・[BibTeX](papers/references.bib)：一次資料、参照箇所、未確認範囲。
- [再現手順と検証範囲](docs/reproduction.md)：計算・組版・表示確認の実施状態。
- [AGENTS.md](AGENTS.md)：この研究の作業指示。

## 再生成

リポジトリ直下で、Python 3とSymPyを用いる。

```sh
python -m pip install -r requirements.txt
python scripts/check_numerics.py
python scripts/check_classical_tensor.py
python scripts/check_poisson.py
```

LuaLaTeX、LuaTeX-ja、BibTeX、latexmkを備えたTeX環境では次で組版する。

```sh
latexmk -norc -r .latexmkrc papers/nc-v5.tex
```

出力先は `build/nc-v5.pdf` と `build/nc-v5.synctex.gz`。
VS Codeではリポジトリをフォルダとして開き、LaTeX Workshopの
`latexmk-project` レシピを使う。生成PDF・ログ・キャッシュはGitで追跡しない。
2026-12-05に3本の厳密計算、19頁のLuaLaTeX組版・SyncTeX生成、
全頁一覧と主要頁の表示を確認した。実施範囲は再現手順に記す。

## 全体研究との関係

[research-hub](https://github.com/uedakazushi/research-hub) が全体の入口。
`nc-mukai-umemura` のdegree22、`nc-p3` のdegree64とは数値型を区別し、
次数1・2の `nc-del-pezzo` や次数3・4の研究とは対象・正本を分ける。
現行の証明は他リポジトリの未公表定理には依存していない。
研究の区切りでは本repoの現行資料を先に保存し、その結果をhubへ反映する。
