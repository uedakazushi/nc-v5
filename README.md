# Noncommutative quintic del Pezzo threefolds

2026-12-05 / v0.6。現行資料の正本は `main`。

**最初に [研究方針](00_research_plan.md) を読む。**
最優先目標はAS-regular Z-algebraによる非可換quintic del Pezzo 3-foldの定義と分類である。
現在は**quintic del Pezzo曲面からambient三様体を構成する経路**を優先する。
固定した滑らかな切断 `S⊂V5` について、任意のPoisson構造の一意的拡張と、
**任意の標識付き形式的微分量子化を可逆両側イデアルの商として実現する定理**を得た。
その逆イデアルを偏極に選ぶと、**次数付き切断環の正則な中心的な次数一の元による商**も構成できる。
これらは全次数の形式的構成であり、実際の複素nc曲面全体への代数化は残る。

現在、標準数値型では**任意の第一関係のAS completionは有限個であり、古典・非零Jordanianの
両第一関係では、同変性を仮定せず一同型類と完全分類**している。
この二つのfiberでは、末端Serre複体の階数 `(1,24,26)` がAS性の必要十分条件となる。
一定階数四の5×5第一netは、交代性を仮定せず古典型に認識できる。

古典点の全次数形式分類と、古典点を通る113/104次元の二つの実際の代数的成分も得ている。
小さい成分はJordanian開軌道の閉包であり、その半安定部分は古典・非零Jordanianの二軌道である。
大きい成分の一般軌道の余次元は8である。両成分の非常に一般の複素点での存在に加えて、
**古典GIT fiberと閉rank locusの交わりの全複素点が左右noetherian AS**となる十分条件を得た。
この認識された部分にはJordanian成分外の実際の複素AS点も存在する。
全点の有限なAS/noetherian認識、古典点を含まない成分、不安定な境界と無標識圏の完全分類は未完成である。

## 現在の主要結果

標準helix `(O(-1),U,Q^*,O)`、`E_(i+4)=E_i(2H)` の代数を基準にする。
古典モデルは `Pic(V5)=ZH`, `-K=2H`, `H^3=5`。生成数は `(5,3,5,7)`、
二次関係数は `(5,10,5,10)`。既知helix理論によりKoszul、AS型 `(4,4)`、左右noetherianで、
`qgr A^cl ≃ coh(V5)` となる。

| 結果 | 内容と範囲 |
| --- | --- |
| 曲面の古典ambient | 固定したPlücker表示の拡大はP3で、滑らかなV5を与える部分は双対の五点に対応する五超平面の補集合。Pfaffian表示はM(x)+zN。抽象pairのモジュライ商とは区別する。 |
| Poisson構造の一意的拡張 | 滑らかなS⊂V5を固定すると `H0(∧²T_X(-log S)) ≅ H0(-K_S) ≅ C6`。全元がPoissonで互いに両立し、接するJacobi locusはschemeとしてA6。射影化はGr(2,7)内のP5。非零Jordanian型は滑らかなPoisson超平面を持たない。 |
| 全次数の形式的ambient構成 | 任意の標識付き形式的微分量子化B_Rに対し、Xの量子化A_Rと可逆両側ideal J_Rを構成し `A_R/J_R≅B_R`。対数formality、H²(O_X)=0、六次元の曲面変形基底と形式逆写像による。各Artin商のambientは標準AS型。量子化の一意性・非形式的全対象の実現は未証明。 |
| 次数付き環のcentral商 | P_R=J_R^{-1}の切断環C_Rは次数ごとに有限自由で、包含J_R→A_Rが定める正則な中心的な次数一の元z_Rを持つ。`C_R/(z_R)=D_R` は曲面の制限偏極の切断環。次数一生成で自由階数は7と6、Hilbert級数は分子1+3t+t²・分母(1−t)^4と(1−t)^3。完備Noetherian局所基底上で左右noetherian、各Artin商のqgrは元の層代数のcohと同値。座標環とAS正則Z代数は別の表示。 |
| 半古典的な二つの中心元 | 半反標準束の半modular接続でR(V5,H)にPoisson括弧を持ち上げると、pencilのs0とs1がともにcentralになる。二つの量子中心元の同時持上げは未証明。 |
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
| 古典・Jordanian第一関係の大域一意性 | 古典第一関係ではSL2作用の持ち上げと五次元表現の全候補、非零Jordanian第一関係では加法群作用の持ち上げと相対逆twistにより、全AS completionを各一同型類と分類。未知のcompletionの同変性・Noetherian性は仮定しない。 |
| 二つのfiberの有限AS判定 | rank18 incidence内で、Schur/相対剛性の行列階数 `(49,26)`、末端複体 `(1,25,50,49)` の微分階数 `(1,24,26)`、最初のSerre条件U1、AS性が同値。量子化直線上のAS completion locusは `A1×PGL5`。一般第一関係への十分性は未証明。 |
| 一定階数四の第一net | 任意の三変数5×5線型netについて、至る所階数四であることと古典netとの同型が同値。有限判定は `det M=0` と4×4 minorの15×25係数行列の階数15。行列の分類は既知の幾何で、古典AS completionの一意性と組み合わせる。 |
| Jordanianの半安定境界 | SL軌道閉包はJordanianと古典の二軌道だけ。GL軌道閉包の半安定部分も二種類で、横断曲面は正規conic錐。不安定なAS境界の有無は未決。 |
| 古典GIT fiberによるAS十分条件 | 閉rank locus内で、古典テンソルをSL軌道閉包に持つ点は左右noetherian AS。閉rank locusと古典affine quotient fiberの交わりは有限不変式で定まり、その全複素点がASとなる。113次元成分との交わりは古典点で少なくとも104次元、Jordanian側は高々103次元なので、Jordanian成分外の認識された複素AS点がある。不変式生成元の列挙は未実施。 |
| 支持を保つ非AS境界 | 古典テンソルの48項から34項を残す明示退化は、一因子・隣接二因子rankと最初のoverlap7を保ち、第一関係も古典型のままだが、別の巡回overlapが6となって二次性を失う。SL不安定で、最初のSerre条件にも不合格。全二次Frobenius条件を満たす非Koszul反例とは区別する。 |
| 行列式からのpencil復元 | det微分とBezout写像の差は明示作用素 `1−ΔL/24`。逆補正後にbivectorの階数を調べて積分可能なGrassmann方向とpencilを認識する。 |
| Grassmann方向のWronski表示 | Plücker錐から二元十次形式F10へのWronski写像は次数42の有限自由写像。被約SL2-nullconeはvanishing sequence `(1,6),(2,5),(3,4)` に対応する六次元の三成分。既知Wronski幾何による半古典的Poissonデータの記述であり、実際の量子化代数の全モジュライやテンソルGIT fiberとの同定ではない。 |
| AS/3-RIの同値 | 標準AS性は39次元threadの3-representation-infinitenessと同値。78次元higher zigzag双対と4-preprojective表示を同定。Noetherian性は別の認識条件。 |
| 可算個の有限階数条件 | AS locusは減少開集合列U_mの共通部分。最初のinverse Serre複体は項次元 `(179,1608,3230,2898)`、必要な階数は `(179,1429,1801)`。全反復を有限回へ縮める上界は未決。 |
| 二次PBW表示の障害 | 隣接矢の任意の基底・単語順序について、標準threadおよびFrobenius双対に二次Gröbner基底は存在しない。有限判定はSerre複体や別filtration等から進める。 |

形式分類の射は圏同値の自然同型類である。strict代数同型groupoidを同じものとはしない。
Artin基底の相対AS条件を絶対大域次元4と取り違えない。
「非常に一般」は可算個の真の閉部分集合を除いた複素点についての主張であり、
一つのZariski開集合上の全点に対するAS/noetherian判定ではない。
二つの代数的成分は古典点を通るものだけであり、全AS locusの成分数を決めたものではない。
古典GIT fiberは有限な代数的十分条件を与えるが、全AS点を尽くす必要条件ではない。
Wronski写像の42点という値はGrassmann型Poissonデータの有限fiberの長さであり、
固定第一関係のAS completion数やJacobi nilradicalの長さ385とは異なる。
各具体的帰結の新規性は未確認。証明・計算・先行文献は現行原稿に区別して記載する。
次は曲面とnormalな切断のデータを有限threadへ移し、elliptic algebra表示と比較して
対を保つ明示構成・代数化へ進む。併せて二つのnetの有限incidence上で、二つのfiberに得られた有限Serre判定を
どの第一関係まで拡張できるかを調べる。一般第一関係の有限completion、
古典GIT fiberの具体的な不変式・軌道、不安定なAS境界、大きい成分の8次元の幾何が残る。
Wronski表示と三つの半古典的な不安定成分は、その幾何学的復元の入力として用いる。

## 現行資料

- [研究方針](00_research_plan.md)：目標、達成基準、確実性、次の着手、一般原則と保存許可。
- [主原稿](papers/nc-v5.tex)：日本語LuaLaTeXの研究草稿。著者欄空白。
- [研究ノート](notes/research_notes.md)：論文外の着想・障害・入力。
- 曲面からの構成：[古典ambient](papers/sections/surface_ambient.tex)、[Poisson制限と切断環](papers/sections/surface_poisson.tex)、[全次数の形式量子化](papers/sections/surface_quantization.tex)、[中心的な次数付き拡大](papers/sections/surface_section_ring.tex)。
- [文献確認](notes/literature.md)、[formalityの出典](notes/formality_sources.md)、[BibTeX](papers/references.bib)。
- [再現手順・検証範囲](docs/reproduction.md)、[AGENTS.md](AGENTS.md)。

有限認識と幾何は、主稿の
[Jordanian completion](papers/sections/jordanian_completion.tex)、
[一定階数net](papers/sections/net_geometry.tex)、
[Serre判定とGIT fiber](papers/sections/serre_obstruction.tex)、
[Wronski表示](papers/sections/wronski_geometry.tex) に統合している。
いずれも独立した別論文ではなく、主原稿の構成部分である。

## 再生成

Python 3、SymPy、python-flintを用いる。主要な有限計算は外部データを取得しない。

```sh
python -m pip install -r requirements.txt
python scripts/check_numerics.py
python scripts/check_classical_tensor.py
python scripts/check_poisson.py
python scripts/check_surface_extensions.py
python scripts/check_tensor_obstruction.py
python scripts/check_relation_net.py
python scripts/check_jordanian.py
python scripts/check_global_recognition.py
python scripts/check_jacobi_scheme.py
python scripts/check_completion_classification.py
python scripts/check_determinant_geometry.py
python scripts/check_serre_recognition.py
python scripts/check_jacobi_nilpotents.py
python scripts/check_jordanian_completion.py
python scripts/check_net_geometry.py
python scripts/check_serre_obstruction.py
python scripts/check_wronski_geometry.py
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
