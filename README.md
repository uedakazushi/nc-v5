# Noncommutative quintic del Pezzo threefolds

2026-12-05 / v0.4。現行資料の正本は `main`。

**最初に [研究方針](00_research_plan.md) を読む。**
最優先目標はAS-regular Z-algebraによる非可換quintic del Pezzo 3-foldの定義と分類である。
現在、**古典点の全次数形式分類、古典点を通る二つの実際の代数的成分、
その非常に一般の複素点におけるnoetherian AS代数の存在**を得ている。
小さい成分はJordanian開軌道の閉包であり、大きい成分の一般軌道の余次元は8である。
さらに、**任意の第一関係のAS completionは有限個、古典第一関係のcompletionは一意**である。
Jordanian成分の半安定部分は古典・非零Jordanianの二軌道に分類できた。
全点の有限なAS/noetherian認識、古典点を含まない成分、不安定な境界と無標識圏の完全分類は未完成である。

## 現在の主要結果

標準helix `(O(-1),U,Q^*,O)`、`E_(i+4)=E_i(2H)` の代数を基準にする。
古典モデルは `Pic(V5)=ZH`, `-K=2H`, `H^3=5`。生成数は `(5,3,5,7)`、
二次関係数は `(5,10,5,10)`。既知helix理論によりKoszul、AS型 `(4,4)`、左右noetherianで、
`qgr A^cl ≃ coh(V5)` となる。

| 結果 | 内容と範囲 |
| --- | --- |
| Artin上のAS比較 | 古典テンソルの二つのflatteningのrank条件から全次数のflatness、相対AS、Koszul、左右noetherianを証明。 |
| 全形式分類 | 特殊繊維を固定した圏論的変形は、21変数・23二次式のJacobi完備錐の `exp(m sl2)` 商。既知formalityとDDL比較の適用。 |
| 明示方程式 | 二元形式 `f∈F10, g∈F6, h∈F2` に対する `q12=q8=q0=0`。係数は主稿、全行列照合はコードに収録。 |
| Jacobiスキームの全radical | 射影化は滑らかな `Gr(2,7)` とconicの非交和。全radicalの最小生成元は二次30個・三次3個。二つの被約アフィン錐のスキームとしての交差は長さ4。 |
| 頂点の冪零構造の完全決定 | nilradicalのHilbert級数は `7t²+105t³+265t⁴+8t⁵`、長さ385、冪零指数3。primary分解は `I=JG∩JC∩(I+m⁶)`。有理数上の有限証明書を収録。 |
| Jordanian族 | 有限和の積を持つ多項式族。全複素fiberがAS/Koszul/左右noetherian。添字付き同型類は古典と非零の二つ。第一関係のnetと行列式を明示。 |
| 実際の代数的成分 | 四重テンソル空間で古典点を通る被約既約成分は正確に二つ、次元113と104。小さい成分は非零Jordanianの104次元開軌道の閉包。大きい成分の一般軌道は105次元、余次元8。 |
| Grassmann側の実際のAS対象 | 両成分の非常に一般の複素点は左右noetherian AS正則。任意のPoisson方向の形式解を指定した有限jetまで近似する代数的曲線も得られ、その非常に一般の複素繊維は同じ性質を持つ。 |
| 一般Grassmann型の圏 | 有限threadのHHは `(1,0,8,13)`、miniversal baseは滑らかな8次元形式円板。古典型・Jordanian型のどちらとも無標識の導来圏・Abel圏が同値でない。 |
| 無標識圏と剛性 | 全noetherian標準AS型の四tailsはtilting。非零Jordanian threadのHHは `(1,1,0,4)`、HH2=0とDDL比較からAS点・Grothendieck tails圏の形式剛性。無標識のqgr・導来圏も古典V5と非同値。 |
| 三変数五次式の局所座標 | 第一関係netのdet微分が21次元の一次商と同型。一般の行列式表示の大域分類には線束の情報も必要。 |
| 二つのnetによる大域的還元 | 最初の関係空間 `R,S` と七次元overlapから四重テンソルを復元。二つの5×5 netの `Φ=ΣM_i⊗N_i` のrank18と支持条件で有限incidenceを記述。39次元の四頂点threadはAS対象のindexed同型類の完全不変量。 |
| Completionの局所一意性 | 古典点とJordanian点で第一netを固定したcompletionは左右基底変換を除いて形式的に一意。古典点の21次元sliceのétale近傍上で、26補助変数を消去した23正則関数の表示を得る。 |
| 任意の第一関係のcompletion | 接合加群の自己Ext次元は `(1,0,23)`。任意のAS点で固定した第一関係のcompletionは剛性を持ち、その同型類は有限個。Noetherian性は不要。 |
| 古典第一関係の大域一意性 | 古典第一関係を持つ標準AS代数は古典型と添字付き同型。SL2作用の持ち上げと五次元表現の全候補から証明。 |
| Jordanianの半安定境界 | SL軌道閉包はJordanianと古典の二軌道だけ。GL軌道閉包の半安定部分も二種類で、横断曲面は正規conic錐。不安定なAS境界の有無は未決。 |
| 行列式からのpencil復元 | det微分とBezout写像の差は明示作用素 `1−ΔL/24`。逆補正後にbivectorの階数を調べて積分可能なGrassmann方向とpencilを認識する。 |
| AS/3-RIの同値 | 標準AS性は39次元threadの3-representation-infinitenessと同値。78次元higher zigzag双対と4-preprojective表示を同定。Noetherian性は別の認識条件。 |
| 可算個の有限階数条件 | AS locusは減少開集合列U_mの共通部分。最初のinverse Serre複体は項次元 `(179,1608,3230,2898)`、必要な階数は `(179,1429,1801)`。全反復を有限回へ縮める上界は未決。 |
| 二次PBW表示の障害 | 隣接矢の任意の基底・単語順序について、標準threadおよびFrobenius双対に二次Gröbner基底は存在しない。有限判定はSerre複体や別filtration等から進める。 |

形式分類の射は圏同値の自然同型類である。strict代数同型groupoidを同じものとはしない。
Artin基底の相対AS条件を絶対大域次元4と取り違えない。
「非常に一般」は可算個の真の閉部分集合を除いた複素点についての主張であり、
一つのZariski開集合上の全点に対するAS/noetherian判定ではない。
二つの代数的成分は古典点を通るものだけであり、全AS locusの成分数を決めたものではない。
各具体的帰結の新規性は未確認。証明・計算・先行文献は現行原稿に区別して記載する。
次は二つのnetの有限incidence上でAS/noetherian性の必要十分条件を求め、
一般第一関係の有限completion、不安定なJordanian境界、大きい成分の8次元の幾何を調べる。

## 現行資料

- [研究方針](00_research_plan.md)：目標、達成基準、確実性、次の着手、一般原則と保存許可。
- [主原稿](papers/nc-v5.tex)：日本語LuaLaTeXの研究草稿。著者欄空白。
- [研究ノート](notes/research_notes.md)：論文外の着想・障害・入力。
- [文献確認](notes/literature.md)、[formalityの出典](notes/formality_sources.md)、[BibTeX](papers/references.bib)。
- [再現手順・検証範囲](docs/reproduction.md)、[AGENTS.md](AGENTS.md)。

## 再生成

Python 3、SymPy、python-flintを用いる。主要な有限計算は外部データを取得しない。

```sh
python -m pip install -r requirements.txt
python scripts/check_numerics.py
python scripts/check_classical_tensor.py
python scripts/check_poisson.py
python scripts/check_tensor_obstruction.py
python scripts/check_relation_net.py
python scripts/check_jordanian.py
python scripts/check_global_recognition.py
python scripts/check_jacobi_scheme.py
python scripts/check_completion_classification.py
python scripts/check_determinant_geometry.py
python scripts/check_serre_recognition.py
python scripts/check_jacobi_nilpotents.py
```

LuaLaTeX、LuaTeX-ja、BibTeX、latexmkを備えたTeX環境では次で組版する。

```sh
latexmk -norc -r .latexmkrc papers/nc-v5.tex
```

PDFとSyncTeXの出力先は `build/`。VS Codeではリポジトリをフォルダとして開き、
LaTeX Workshopの `latexmk-project` レシピを使う。生成物はGitで追跡しない。
実際の計算・組版・表示確認の状態は [再現手順](docs/reproduction.md) に記す。

## 全体研究との関係

[research-hub](https://github.com/uedakazushi/research-hub) が全体入口。
`nc-mukai-umemura` のdegree22、`nc-p3` のdegree64とは数値型を分ける。
現行証明は他repoの未公表定理に依存しない。
区切りではこのrepoを先に保存し、その確認結果からhubの該当項目を更新する。
