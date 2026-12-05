# nc-v5：形式分類・代数的実現・成分の出典

2026-12-05 / v0.7。一次本文確認日：2026-12-05。

主稿の形式比較は `papers/sections/formal_as.tex` と `papers/sections/formal_poisson.tex`、局所AS族と有限jet近似は `grassmann_construction.tex`、実際の複素繊維と代数成分は `algebraic_components.tex` を参照する。基本的なhelix・Poisson文献と新しい書誌は [literature.md](literature.md) にまとめる。本ノートは各段階の仮定と射の規約を保持し、形式分類、局所Noetherian AS族、Artin近似、stable Noetherian性とvery generalな複素繊維を区別する。古典GIT fiberの全点AS証明は `serre_obstruction.tex`、半古典pencilの有限写像と不安定成分は `wronski_geometry.tex` にある。両者を結ぶ同変な代数的模型と四成分・indexed同型類の還元は `equivariant_germ.tex` に置く。全対象の分類の入口は `finite_candidate_space.tex` と `determinantal_sheaves.tex` であり、古典商fiber外も保持する。一般理論は既知で、V5への具体的適用と帰結の新規性は未確認。全AS locusの大域分類の完成は主張しない。

## 1. 証明に必要な比較

| 比較 | 一次資料 | 仮定と今回の適用 |
| --- | --- | --- |
| 層の `T_poly[1] ≃ D_poly[1]` | Van den Bergh 2007, Theorem 1.1; Calaque–Van den Bergh 2010, Theorem 1.8 | 滑らかな分離 C-scheme。cohomology の Lie bracket だけでなく、dg Lie のホモトピー圏での同型。|
| `Γ(T_poly)[1] ≃ RΓ_Lie(T_poly[1])` | Van den Bergh 2007, Introduction (1.7)–(1.8), Proposition B.8.1 | 全 `H^i(X,∧^jT_X)=0` for `i>0`。V5 は Mayanskiy Lemma 4。|
| `RΓ_Lie(D_poly[1]) ≃ C(cover category)[1]` | Van den Bergh 2007, Theorem 3.1 | 滑らかな分離 scheme の有限 affine cover。Thom–Sullivan totalization を使う。|
| cover から `coh X` とその dg enhancement | Lowen–Van den Bergh 2005, Proposition 7.2.1, Corollary 7.7.3, Theorem 6.1 | V5 は noetherian separated。比較は `B_∞` 構造を保つ。|
| dg enhancement から `B^cl` | Keller, §4.6 | full strong thread の直和が tilting generator。derived Morita 不変性は Hochschild cochain の高次構造を保つ。|
| quasi-isomorphism から groupoid 同値 | Yekutieli 2012, Definition 2.12, Theorem 4.2 | characteristic 0 と可換局所 Artin C-algebra。reduced Deligne groupoid を用いる。|
| 有限 thread から helix・Abel 圏 | De Deken–Lowen 2011, Theorems 4.5, 5.13, 5.15 | `deformations.tex` で既に照合した仮定。厳密な代数同型を射とする groupoid とは別。|
| tensor の行列式条件から全 Artin AS 変形 | Bondal–Polishchuk §5; Polishchuk–Positselski Chapter 2; `formal_as.tex` の直接証明 | 古典点を特殊繊維とする可換局所 Artin 基底。有限自由 Frobenius 商、各内部次数の bar 複体、trace の調整を使う。|

形式比較から実際の対象へ進む段階では、次を別に用いる。

| 段階 | 入力と参照先 | 得られる範囲 |
| --- | --- | --- |
| Noetherian局所基底上への拡張 | `grassmann_construction.tex`, `thm:local-noetherian-as`。有限自由bar複体、次数ごとの完備性、忠実平坦降下 | 古典点を特殊繊維とする任意のNoetherian局所基底上のAS族と、全一般化のNoetherian AS繊維。 |
| 有限jetの代数的近似 | Artin 1969, Theorem 1.10 | 指定有限jetを保つpointed étale代数曲線。元の形式級数全体との同型な代数化ではない。 |
| 任意の体拡大 | Rogalski 2021, Theorem 6.3 | 局所有限N-graded、right Noetherian、homologically smoothな折り畳みのstable Noetherian性。左側は反対代数。 |
| 非常に一般の複素繊維 | 可算体への降下と上記stable Noetherian性 | 古典を通る各成分、または近似曲線上で、可算個の真の閉集合を除いた実際の複素AS点。 |
| 形式近傍から代数成分へ | Schlessinger 1968, Proposition 2.9 と有限型局所環のexcellent性 | 古典軌道方向102次元との形式積、古典を通る代数成分113/104。 |
| 古典と同じGIT商を持つ複素点 | Luna §I.1、局所AS定理、有限体拡大と忠実降下 | 閉rank locus内の古典GIT fiberの全複素点でNoetherian AS。有限不変式の具体的生成系は未計算。 |
| 古典sliceの同変な形式比較 | Schlessingerのhull一意性、線型簡約群の逐次cocycle消去、Luna slice。`prop:equivariant-jacobi-slice` | `H=PGL2×mu5` の作用を保つJacobi形式模型。mu5は自明に作用する。 |
| 商が一点で固定点を持つschemeの代数化 | `lem:quotient-point-formal-algebraization`。共変式の有限生成と完備環の局所有限部分 | 同変な形式同型から有限型schemeの同型を復元する。この仮定下に限る。 |
| 古典GIT fiberの全体像 | `thm:classical-git-fiber-algebraic`、`thm:classical-git-fiber-four-components`、`cor:classical-fiber-indexed-classification` | `F_cl≅Gs×^H N_J`、被約四成分107,107,107,103。fiber内のindexed AS同型類はPGL2-nullcone軌道。 |
| 全第一net上の有限候補 | Stacks Tags 06PH, 0ACZ, 06LUと `finite_candidate_space.tex` | 準有限非分岐代数空間、23式のétale局所表示、被約層上で有限étale。候補数は一様有限だがSerre停止段数は未評価。 |


この鎖は `C(B^cl)[1] ≃ Γ(∧^{•+1}T_X)` を dg Lie のホモトピー圏で与える。後者は次数 `−1,0,1,2` に `(C, sl_2, C^21, C^23)` を持ち、微分零、括弧は Schouten 括弧である。詳細な証明を本ノートに重複させない。

## 2. 一次資料と正確な参照箇所

### Van den Bergh：大域形式化と acyclic polyvector の場合

Michel Van den Bergh, *On global deformation quantization in the algebraic case*, Journal of Algebra **315** (2007), no. 1, 326–395. DOI [10.1016/j.jalgebra.2007.02.012](https://doi.org/10.1016/j.jalgebra.2007.02.012). [arXiv:math/0603200](https://arxiv.org/abs/math/0603200), [PDF](https://arxiv.org/pdf/math/0603200)。引用キー：`VandenBergh2007Global`。

**確認済み**：arXiv v2 の Theorem 1.1（p. 2）、Introduction (1.3)–(1.8)（pp. 3–4）、Theorem 3.1 と証明冒頭（pp. 6–7）、Proposition B.8.1（pp. 56–57）と導来大域切断の規約。原論文の全証明を独立に再証明したという意味ではない。

Theorem 1.1 は層の dg Lie 代数のホモトピー圏での同型。導来大域切断は dg Lie 構造を保持して取る。Theorem 3.1 は多重微分作用素と affine cover に付随する線型圏の Hochschild 複体を比較する。Introduction は、polyvector の全高次コホモロジーが消える場合に、大域 Poisson 構造から twisted presheaf の変形同型類への写像が全単射になることを明示する。従って本研究の全次数比較の中心は、この既知の議論の V5 への適用である。

### Calaque–Van den Bergh：Todd 補正を含む同定

Damien Calaque, Michel Van den Bergh, *Hochschild cohomology and Atiyah classes*, Advances in Mathematics **224** (2010), no. 5, 1839–1889. DOI [10.1016/j.aim.2010.01.012](https://doi.org/10.1016/j.aim.2010.01.012). [arXiv:0708.2725](https://arxiv.org/abs/0708.2725), [PDF](https://arxiv.org/pdf/0708.2725)。引用キー：`CalaqueVandenBergh2010`。

**確認済み**：Theorems 1.3, 1.8 と Corollaries 1.4, 1.5（arXiv pp. 2–3）、arXiv v4 §7.4 の Theorem 7.4.1。一般の局所自由 Lie algebroid を扱う。本稿では `L=T_X` と、曲面の切断を保つ `L=T_X(-log S)` を用いる。

`HKR ∘ (sqrt(td(T_X)) ⌟ −)` は cohomology の Gerstenhaber 同型を与え、その Lie 部分は層の dg Lie のホモトピー圏の同型に持ち上がる。V5 で Todd 補正が作用として消える理由は、正次数 `r` の成分の像が `H^r(X,∧^{q−r}T_X)=0` に入るためである。Todd class そのものが零という意味ではない。また cochain 上の通常の HKR が厳密な Lie 準同型になるわけではなく、量子化の `L_∞` 高次 Taylor 成分を捨ててはならない。

### Lowen–Van den Bergh：Abel 圏と enhancement の Hochschild 複体

Wendy T. Lowen, Michel Van den Bergh, *Hochschild cohomology of abelian categories and ringed spaces*, Advances in Mathematics **198** (2005), no. 1, 172–221. DOI [10.1016/j.aim.2004.11.010](https://doi.org/10.1016/j.aim.2004.11.010). [arXiv:math/0405227](https://arxiv.org/abs/math/0405227), [PDF](https://arxiv.org/pdf/math/0405227)。引用キー：`LowenVandenBergh2005`。

**確認済み**：Theorems 6.1, 6.2（arXiv pp. 22–23）、Proposition 7.2.1（p. 26）、Corollaries 7.7.2–7.7.3 と Remark 7.7.4（p. 34）、§4.1–4.3 の `Ho(B_∞)` の規約。

presheaf の線型圏の Hochschild 複体、`Qcoh X`、noetherian の場合の `coh X`、および bounded derived enhancement を比較する。各比較を単なる `Ext` ベクトル空間の同型に弱めず、`B_∞` 構造を保持して利用する。cover category の矢印と加群の左右の規約は文献間で合わせる。必要な opposite への移行は Hochschild cochain の通常の反転同型で処理し、HKR の符号規約を固定する。

### Keller：derived Morita 不変性

Bernhard Keller, *Derived invariance of higher structures on the Hochschild complex*, preprint, 2003; 著者 PDF の最終変更表示は 2018-05-16. [著者ページ](https://webusers.imj-prg.fr/~bernhard.keller/publ/dihabs.html), [PDF](https://webusers.imj-prg.fr/~bernhard.keller/publ/dih.pdf)。引用キー：`KellerDerivedInvariance`。確認できていない雑誌・巻・頁は付さない。

**確認済み**：§3.2 の algebra 版、§4.2–4.3 の categorical cochain と制限、§4.6 の主定理（PDF p. 11、特に (b), (c)）。

dg bimodule が derived Morita 同値を与える場合、Hochschild 複体は `Ho(B_∞)` で同型となる。証明の triangular dg category への埋込みから得る制限写像は strict な cochain 写像であり、dg Lie 構造も保つ。V5 では tilting generator による enhancement と39次元 thread algebra の比較に用いる。任意の三角圏の抽象的同値だけを入力にする主張ではない。

### Yekutieli：reduced Deligne groupoid の不変性

Amnon Yekutieli, *MC elements in pronilpotent DG Lie algebras*, Journal of Pure and Applied Algebra **216** (2012), no. 11, 2338–2360. DOI [10.1016/j.jpaa.2012.03.002](https://doi.org/10.1016/j.jpaa.2012.03.002). [arXiv:1103.1035](https://arxiv.org/abs/1103.1035), [PDF](https://arxiv.org/pdf/1103.1035)。引用キー：`Yekutieli2012`。

**確認済み**：§2、Definition 2.12、Theorem 4.2（arXiv p. 16; Introduction の Theorem 0.3 と同じ）、Proposition 6.12 と Theorem 6.13。parameter algebra は剰余体を基礎体とする可換完備局所 noetherian 代数。本稿では Artin の場合のみを変形比較定理に直接適用する。

`Del^r(g,Λ)` は gauge 射を `exp(im d_ω:g^(−1)→g^0)` で割る。Theorem 4.2 は dg Lie quasi-isomorphism に対する groupoid 同値を与える。通常の Deligne groupoid の quasi-isomorphism 不変性を負次数のある複体へ無断で適用しない。Deligne 2-groupoid を残す場合の対応は Proposition 6.12 と Theorem 6.13 による。

### 射の規約を定める既存資料

De Deken–Lowen 2011 の正確な仮定と Lowen–Van den Bergh 2006 の書誌は `notes/literature.md` §3 を参照する。特に後者の Definition 8.2 直後（p. 5470）は圏同値を自然同型で割った射を使う。Appendix B, Theorem B.4（p. 5482）は strict 版と skeleton の同型類集合の比較であり、strict な代数同型 groupoid の自己同型群まで同じにする定理ではない。

### Artin 基底上の Frobenius・Koszul 比較

Bondal–Polishchuk 1994 の §5 と Proposition 5.6、および Polishchuk–Positselski, *Quadratic Algebras*, University Lecture Series 37 (2005), DOI [10.1090/ulect/037](https://doi.org/10.1090/ulect/037), Chapter 2, §3・Corollary 3.3 を使う。書誌と本文取得・確認の状態は `notes/literature.md` §§2, 5 に記録した。後者の Chapter 6, Theorem 2.1・Corollary 2.2 を全 Koszul locus の Zariski 開性として用いない。

`formal_as.tex` の Lemmas `lem:relative-frobenius-tensor`, `lem:artin-koszul-lift` は、exact rank の Frobenius 商が全成分で有限自由であることを先に確保し、各内部次数の有限自由 bar 複体から双対の flatness と Koszul 性を証明する。Theorem `thm:formal-rank-as` は相対 AS 条件と Artin の有限 filtration による noetherian 性を加える。この部分は本稿に直接の証明を置き、論理点検を行った。一般の二次代数に対して低次数の flatness だけを仮定する結果ではない。

### Artin・Rogalski・Schlessinger：形式比較の後で使う結果

完全な書誌、DOI、一次本文リンクと確認箇所は [literature.md](literature.md) §§9–10 を参照する。

- **Artin, Theorem 1.10**（1969、印刷pp.25–26）：henselization内で有限多項式方程式の形式解を任意の有限jetまで近似する。本稿ではrank minorsと可逆minorの逆元を含む有限系に適用し、有限個の解座標をpointed étale近傍へ降下する。既知定理の用途は近似である。
- **Rogalski, Theorem 6.3**（arXiv:1810.05769、印刷pp.22–23）：locally finite N-graded right Noetherian homologically smooth代数はstably right Noetherian。次数零が体である仮定はなく、四頂点 `S=k^4` に適用できる。有限長の両側Koszul解消がhomological smoothnessを与える。strongly Noetherianと同じ概念にはしない。
- **Schlessinger, Definition 2.7・Proposition 2.9**（1968、印刷pp.211–212）：形式的に滑らかで接空間同型を与える二つのhullの非標準的同型。tensorの軌道横断部分がhullであることを証明してから適用する。群作用の同型や全次数の座標変換を具体的に与える定理ではない。

三つとも今回、使用する一次本文の定理と仮定を確認した。Borel不動点定理による自然Jacobi射影スキームの滑らかさは `jacobi_scheme.tex` と [literature.md](literature.md) §4を参照する。

### 同変なhullと商が一点の場合の復元

Dock S. Rim, *Equivariant G-structure on versal deformations*, Transactions of the American Mathematical Society **257** (1980), no. 1, 217–226. DOI [10.1090/S0002-9947-1980-0549162-8](https://doi.org/10.1090/S0002-9947-1980-0549162-8)。引用キー：`Rim1980`。
Schlessingerのhull一意性だけでは同変性は得られない。
本稿は `lem:formal-reductive-conjugacy` に、同じ接表現を持つ二つの線型簡約群作用を
恒等接写像の形式的自己同型で共役にする証明を置く。
各次数の誤差を有限次元の有理表現に値を取る1-cocycleとして消去するので、
環準同型を単純に平均して積を壊す操作は行わない。
Rimの同変変形理論を背景とするが、この特定の比較の論理は本文の補題で追える。

Luna, *Slices étales* の書誌・一次PDFは [literature.md](literature.md) §7を参照する。
強いétale sliceのCartesianな商図式を古典商値へ制限し、
`F_cl≅Gs×^H Y0` とする。`H=PGL2×mu5` は本文で全安定化群を計算した結果である。
`Y0` とJacobi nullconeはともに不変式環C、固定点を持ち、同変な完備局所環が同型である。
`lem:quotient-point-formal-algebraization` は有限型代数Aについて
`A=(Ahat)_lf` を証明し、この特定の形式同型を代数化する。
非被約構造も保持し、任意の形式級数や一般の量子化族を代数化する定理としては使わない。

### 全候補を有限個の層へ分ける一般結果

[Stacks Project, Tag 06PH](https://stacks.math.columbia.edu/tag/06PH) は自由で平坦・局所有限表示の群作用のfppf商を代数空間として与える。
[Tag 0ACZ](https://stacks.math.columbia.edu/tag/0ACZ) は準分離な有限型射の有限な一般fiberから、基底の稠密開上での有限性を得る。
[Tag 06LU](https://stacks.math.columbia.edu/tag/06LU) は局所有限表示・平坦・非分岐からétale性を得る。
これらの一次本文の仮定を確認し、`finite_candidate_space.tex` ではgeneric flatnessと次元帰納を合わせて用いる。
候補空間全体を有限étaleとする主張ではなく、被約基底の有限層別化後の制限についての主張である。

## 3. 分類関手の意味

基底は可換局所 Artin C-algebra `(Λ,m)`、特殊繊維への同定を固定する。有限 thread の四つの対象または直交冪等元の標識を保つ。

- Hochschild 側の `Del^r` は、恒等 modulo `m` の代数同型を `1+m B_Λ` による内部同型で割る。これは圏同値の自然同型類に対応する。自然同型の特殊繊維が scalar である点には `Z(B^cl)=C` を使い、その scalar を割って恒等へ正規化する。
- polyvector 側の次数 `−1` は定数 C で中央なので、`d_π(C)=0`。この側では reduced groupoid は通常の action groupoid と同じである。次数 `−1` は2射を保持するときの中央2-automorphism であり、曲率変数ではない。
- gauge は `exp(m⊗sl_2)`。特殊繊維の標識を固定しているので、離散的な `PGL_2(C)` の自己同型まで割っていない。
- `B^cl` は次数零の通常の代数なので shifted Hochschild の次数1は二項乗法の変形である。本稿は curved A-infinity 代数一般の分類を主張しない。
- formality の選択を固定した後の関手的同値である。`HKR` の線型公式だけが全次数の乗法を与えるわけではない。

tensor/AS 表示との照合は `formal_as.tex` の Theorem `thm:formal-tensor-equivalence` が与える。`G_1` は四つの隣接空間の基底変換で特殊繊維上恒等なもの、`K_1≃(1+m)^3` は四つの scalar の積が1となる作用核である。trace の比は無限個の頂点 scalar によって吸収でき、trace を保つ自然同型は四周期となって正確に `K_1` に対応する。従って `G_1` を割る trace 付き strict action groupoid と、`G_1/K_1` を割る categorical action groupoid を区別する。裸の strict 同型 groupoid をそのまま `sl_2` gauge の groupoid と同一視してはいない。

古典GIT fiberの `PGL2` 軌道分類は、これとは別の実際の複素点の同型類集合についての主張である。
`cor:classical-fiber-indexed-classification` では同fiber内のGL軌道とG_s軌道が一致するため、
indexed AS同型類まで回復できる。pointed gaugeを定数PGL2まで拡大したり、
strictな全自己同型群とcategoricalな自己同型群を同一視したりする操作ではない。

## 4. 主稿に統合した帰結と限界

`formal_poisson.tex` の Theorem `thm:formal-poisson-classification` は

`Def_lin(B^cl)(Λ) ≃ [ {π∈m⊗V : [π,π]=0} / exp(m⊗sl_2) ]`

を述べる。Theorem `thm:formal-tensor-equivalence` と De Deken–Lowen の比較を合成すると、古典点を特殊繊維とする全 Artin 変形について

`[Dhat_wcl(Λ)/(G_1(Λ)/K_1(Λ))] ≃ Def_lin(A^cl)(Λ) ≃ Def_lin(B^cl)(Λ) ≃ [Jhat_0(Λ)/exp(m⊗sl_2)]`

となり、さらに `Def_ab(Qcoh V5)` と同値になる。左側の全対象は成分ごとに有限自由で、相対 Koszul・相対 AS・左右 noetherian 条件を満たす。相対 AS 条件を、非体 Artin 基底上の絶対大域次元4と読み替えない。minor ideal と Jacobi ideal の双方で非被約構造を保持する。

Corollary `cor:formal-hull-nonreduced` では、自然 Jacobi ring の原点の完備化が miniversal base となる。23個の独立二次関係、二次 nilradical の7次元という数値は既存の主稿と再現コードに依存する。`Rhat/m^3` 上では二次式の値が identity gauge に不変なため、これらの冪零類を落として被約 Poisson 錐に置き換えると、圏論的 gauge 後にも Artin 変形を失う。7という数は「7本の一次変形方向」という意味ではない。

Corollary `cor:first-order-integrability` は、一次類が二次の延長を持つことと、Poisson であることと、ある全次数形式変形を持つこととの同値を述べる。任意の既存高次 truncation が延長可能という強い主張ではない。

自然Jacobi schemeの全radicalと頂点のnilradicalは `jacobi_scheme.tex` で決定した。射影化はスキームとして滑らかな `Gr(2,7) ⊔ C`、`I^sat=sqrt(I)`、nilradicalは頂点に台を持つ有限長加群である。radicalの最小生成元は二次30個・三次3個、二つの被約錐の交差は長さ4。nilradicalのHilbert級数は `7t²+105t³+265t⁴+8t⁵`、長さ385、正確な冪零指数3である。primary分解は `I=JG∩JC∩(I+m⁶)`。有限有理数証明書と全radicalの次数2/3生成を合わせて全高次の消滅を保証する。これらは形式baseの非被約情報を保持するための結果である。

個別のJordanian族は `jordanian.tex` で有限和の積として構成し、**全複素繊維**のAS/Koszul/noetherian性を別に直接証明している。これは大域formalityだけから得た結論ではない。同族の添字付き同型類は第一関係のdetで判定する。実際のHH次元 `(1,1,0,4)`、AS点・Grothendieck tails圏の形式剛性、無標識qgr・導来圏の古典V5との非同値は `jordanian_invariants.tex` と `tails.tex` による。一般Grassmann側の実際の複素繊維は次節の別の議論で扱う。

## 5. 局所AS・有限jet近似・実際の複素成分

### 局所基底上の全次数の正則性

`thm:local-noetherian-as` は、古典を特殊繊維とする可換Noetherian局所環 `(R,m)` 上のexact rank tensorについて、相対Koszul・AS性と左右Noetherian性を得る。有限自由bar複体の単位除去にはArtin nilpotenceが不要である。Noetherian性には、完備化後の `gr_m A=A_cl⊗gr_m R` と固定した正次数内での逐次持上げを用い、忠実平坦性で元の局所環へ降下する。従って `Spec O_(D,wcl)` の全一般化で実際のAS代数を得る。これは局所環上の結論であり、共通の一つの有限型開近傍の全複素閉点を含む主張ではない。

### 古典GIT fiberの全複素点でのAS性

`serre_obstruction.tex` の `prop:classical-orbit-generization-as` は、閉rank locus内の複素tensor `w` について、古典点が `Gs·w` の閉包に属すれば `A_w` は左右Noetherian ASとなることを示す。閉包の古典点の局所環に上の定理を適用する。一般点が元の `w` と同型になることは、有限型のorbit mapのfiberの閉点から**有限**関数体拡大を取って保証する。Noetherian性の保存には有限中央拡大を使い、元の複素点への帰還には忠実な体拡大による降下を使う。この証明は全形式解の代数化を必要としない。

Luna §I.1によるaffine reductive quotientの唯一の閉軌道を用いると、`cor:classical-git-fiber-as` の有限不変式による十分条件を得る。古典の `Gs=SL5×SL3×SL5×SL7` 商fiberと閉rank locusの交わりでは**全複素点**がASとなる。不変式の有限生成は既知だが、具体的な生成系の計算は未了である。全非定数斉次不変式の次数は中心の作用から105の倍数となる。

`equivariant_germ.tex` は同fiberについてさらに
`F_cl≅Gs×^H N_J` をschemeとして与える。被約成分は107次元の三つと103次元の一つであり、
全て古典101次元閉軌道を含む。前者はGrassmann nullconeの三型、後者はJordanian閉包である。
この同定には同変な形式比較と商が一点の場合の自動代数化を使う。
全点AS性は上記の局所AS・軌道閉包の独立した証明によるので、
同変模型の構成をAS性の仮定として循環させない。
同fiber内のGL軌道とG_s軌道も一致し、indexed同型類がN_JのPGL2軌道に対応する。

### 有限jetを保つ曲線とvery generalな複素AS

`thm:algebraic-curve-approximation` はArtin近似により、任意の指定有限jetを保つ代数的曲線と、その局所環上のAS族を与える。形式テンソルの全係数を含む可算代数閉部分体 `k⊂C` を取れば、この近似をk上で行える。これは既に得た形式解を小さい体へ降下する操作であり、formalityを最初からk上で構成したとは主張しない。

曲線の一般繊維は `k(C)` 上の実際のNoetherian AS代数である。Rogalskiの定理を適用すると任意の体拡大でNoetherian性が保たれる。k上の真の閉集合を全て除いた複素点は関数体のCへの埋込みを与えるため、非常に一般の複素繊維が実際のNoetherian ASとなる。同じ議論は古典点を通るテンソル成分の一般点にも適用する。全Poisson方向についてこの有限jet近似とvery generalな実現が得られたが、任意のpencilから有限演算で関係式を出す公式は未完成である。

### 二つの代数成分と一般Grassmann型の変形

`prop:classical-formal-product` はSchlessingerのhull一意性と102次元の軌道方向を使い、`Ohat_(D,wcl)≃Rhat_J[[102 variables]]` を与える。Excellent性と形式成分の異なる次元から、古典点を通る被約代数成分は次元113と104の二つである。小さい成分は非零Jordanianの104次元開軌道の閉包であり、大きい成分の一般軌道は105次元である。この記述は古典点を通らない成分を排除していない。

大きい成分のvery generalな実際の複素AS点では、`HH=(1,0,8,13)`、miniversal baseは滑らかな8次元形式円板となる。ここでは自然Jacobiスキームが非零点で被約・滑らかであること、実際のテンソル成分の滑らかさ、任意のnoetherian標準AS点へのArtin・DDL比較の再適用を使う。形式分類を `tπ` に沿ってtwistする段階ではfiltered L∞ quasi-isomorphismをtwistし、tを反転した後の自己同型Lie cohomologyを取る。単に一次Poisson数値から実際のHHを推定するものではない。

四標準tailsのtiltingとHHの導来不変性により、非常に一般のGrassmann型は古典V5とも非零Jordanian型とも無標識導来圏として同値でない。ただし8次元の一般変形内の全同値関係を分類したとは述べていない。

**未解決の範囲**：任意に指定した全形式級数そのものの代数化、共通の有限型Zariski開集合上の全繊維のAS性、
一般pencilからの明示的乗法、古典点を通らない成分、古典商fiber外を含む全軌道・境界・無標識分類。
商が一点で固定点を持つ同変schemeの代数化と、任意の形式族の代数化を区別する。
一般理論の上記の適用と具体的帰結の新規性は未確認である。

## 6. 第一関係 net の局所座標と大域還元

`relation_net.tex` の Propositions `prop:net-determinant-coordinate`, `prop:tensor-net-tangent` は、古典点の接空間商を三変数五次形式に同定する。`adj(M_0)=64qq^t` と四次式の積写像の同型により determinant 微分は全射であり、その核は54次元の net gauge の軌道接空間である。21次元の線型横断 slice 上では determinant は形式座標となる。tensor 側の21次元一次商への適用は `scripts/check_relation_net.py` で厳密に計算し、独立実行を確認した。

先行文献の位置付けは `notes/literature.md` §6 に記録した。Ito–Kanemitsu–Takamatsu–Tanaka, [arXiv:2506.15086v2](https://arxiv.org/abs/2506.15086), Definition 3.1・Theorem 3.3 は古典 V5 と rank4 alternating net の対応を扱う。Beauville, [*Determinantal hypersurfaces*](https://arxiv.org/abs/math/9910030),
Theorem A、Propositions 1.2・1.11、§1.6、Propositions 3.1・3.3を一次本文で確認した。
`determinantal_sheaves.tex` ではdet≠0全域の行列を純1次元層
`χ(F(t))=5t, H0(F)=H1(F)=0` と線型分解
`0→O(-2)^5→O(-1)^5→F→0` に対応させる。
smooth quinticでは `Pic^5(C)∖Theta` が残るデータである。
非被約detでは一般rank1とは限らないため、Fitting曲線と純層そのものを保持する。
この既知理論の適用と古典点の形式座標を、determinant単独による全AS代数の大域分類へ延長しない。

formality による Jacobi miniversal base の同定は存在定理である。任意に選んだ determinant 座標で全次数の定義式がそのまま公開された23 Jacobi 式になる、という具体的な座標同一性までは主張しない。

二つのnetへの大域還元は `global_recognition.tex` の `thm:global-pair-classification` が与える。五次元Rと十次元Sの七次元overlapから第四因子を復元し、標準AS代数の添字付き同型類を有限threadの同型類で決定する。二つの5次正方netの150係数と `rank(ΣM_j⊗N_j)=18` による有限incidenceで表せる。`completion_classification.tex` は任意のAS completionの剛性と固定第一netの有限性、古典第一netの大域一意性を示す。`as_recognition.tex` はAS性をthreadの3-RI性と同定し、可算個の有限行列の開条件に翻訳する。`jordanian_completion.tex` は古典・非零Jordanian第一netで全rigid Schur completionの一意性を証明する。`serre_obstruction.tex` のterminal corner比較を合わせると、この二つのfiberでは小さい複体 `1→25→50→49` のrank `(1,24,26)`、第一Serre条件U1、AS性が同値となる。一般の第一netでも有限候補上ではある有限段m(R)が十分となるが
（`prop:fixed-net-serre-termination`）、実効的な停止判定と一様な段数上界は未解決である。明示的34項tensorはfull incidenceに属し第一netも古典だが、overlap `(7,6,3,5)` で二次Frobenius条件を失い、非ASとなる。二次Frobenius locus内の非Koszul反例とはしていない。

`net_geometry.tex` は任意の5次正方線型netがP2上の全点でrank4なら古典netであることを既知の行列幾何に位置付け、直接証明する。有限条件 `det M≡0` と四次minor係数rank15によって古典第一netを認識できる。全AS第一netが一定階数であるとの主張は含まない。
`determinantal_sheaves.tex` はdet=0・一般rank4を
`adj M=h u v^t, a,b≥1, a+b+deg h=4` の六次数型へ分ける。
次数だけで一定rank4を結論せず、u,vの基点とhの零因子を残す。
一般rank≤3は独立した未処理の層である。

`finite_candidate_space.tex` は全Rに対するrigid Schur completionの族を
準有限非分岐代数空間 `C→Gr(5,15)` として構成する。
PGL5作用の自由性は任意の基底上の安定化群schemeを調べて証明する。
商基底を残した行列に対しrank49のSchur条件で49次元gaugeを割り、
相対rank26の条件で49個のrank式から26変数をétale局所的に消去するため、
第一netの50次元chart上に23式が残る。正則列・既約性・被約性は仮定しない。
被約基底の有限層別化後は有限étaleとなり、全R上の候補数に一様有限上界がある。
AS性の可算個の開条件の全体での安定化とNoetherian性は、この有限性とは別に残る。

### Wronski幾何と古典GIT fiberへの同変比較

`wronski_geometry.tex` は `cone Gr(2,F6)→F10` を有限自由次数42のWronski写像として記述する。Purbhooの既知結果とHilbert級数から自由加群の次数を `(0,1^10,2^20,3^10,4)` と決める。pencilのvanishing sequenceを `(a_p,b_p)` とすると不安定性はあるpで `a_p+b_p>6` と同値であり、最小型 `(1,6),(2,5),(3,4)` の三つの被約成分が各affine次元6となる。

固定点pでの六重根条件はSchubert cycleに重複度 `(5,9,5)` を持つ。一般の `ℓ^6h4` のfiberでは対応する被約点の数が `(1,3,2)`、局所長さが各 `(5,9,5)` となり、総長さは42である。六重根stratum内の稠密開集合での記述であって、square-freeな残り四根を持つ全点の主張ではない。Wronski零fiberの長さ42や六重根条件の重複度を、Jacobi nilradicalの長さ385または不変式nullconeのscheme重複度と同一視しない。

Schlessingerのhull一意性に、`lem:formal-reductive-conjugacy` の同変化、
Luna slice、`lem:quotient-point-formal-algebraization` を加えることで、
`thm:classical-git-fiber-algebraic` はPoisson nullconeと実際のtensor fiberをschemeとして比較する。
Hの実効的作用はPGL2であり、基底 `Gs/H` の次元101を加えると、
三つのGrassmann成分は107次元、conic成分は103次元となる。
`cor:classical-fiber-indexed-classification` によりこのfiberのindexed AS同型類もPGL2軌道へ還元される。
さらに `thm:classical-fiber-normal-forms` は非零Grassmann nullconeの全軌道を九つの多項式pencil標準形で記述する。
係数の同一視は、三つのA3、二つのA2/μ2、二つのA1/μ3、二つの一点であり、
古典零軌道と非零Jordanian軌道を加えるとfiberの全indexed同型類を尽くす。
唯一の不安定点を固定したaffine座標変換、monicなrow reduction、translationの中心化と
残余μ作用の計算による直接証明であり、既知のWronski写像の次数42だけから推論するものではない。
点の同型類と、有限群固定点のstabilizerを保持するmoduli stackは区別する。
全次数の量子化写像の係数公式を与えるわけではなく、全AS locusがこのfiberに尽くされるとも主張しない。
またWronskiの固定六重根schemeの重複度を、Jacobi nullconeの未計算のscheme重複度に転用しない。

## 7. 滑らかな曲面を保持する対数formality

Damien Calaque, Gilles Halbout, *Weak quantization of Poisson structures*, Journal of Geometry and Physics **61** (2011), no. 8, 1401–1414. DOI [10.1016/j.geomphys.2011.03.004](https://doi.org/10.1016/j.geomphys.2011.03.004), [arXiv:0707.1978](https://arxiv.org/abs/0707.1978)。引用キー：`CalaqueHalbout2011`。参照番号はarXiv v3に合わせる。

一次本文で§1.2.2の一般pronilpotent可換基底、§2.3のweak Maurer–Cartan descent、Proposition 2.4のacyclicな場合、Theorems 3.3・3.5の局所自由Lie algebroid formalityと弱量子化、Remark 3.4の正規化cochain、§3.4のPropositions 3.15・3.17とRemark 3.18を確認した。

| 本稿の段階 | 必要な仮定と既知結果 | 本稿で追加する確認 |
| --- | --- | --- |
| smooth Cartier対のweak量子化 | `L=T_X(-log S)` は局所自由、O_Xはaffine coverでacyclic。Theorems 3.3・3.5。 | U(L)の各作用素がI_Sを保つので、積・gauge・内部同型が商へ降りる。 |
| 実際の層代数へのstrictification | H²(O_X)=0。Proposition 3.15の証明とRemark 3.18。 | m進各段階のČech 2-cocycleを消し、idealを失わずに対を貼り合わせる。一般のsurjectivity仮定だけの場合と異なり、ここでは任意weak classがactual classへ移る。 |
| 曲面の同型類関手 | H^{>0}(∧^qT_S)=0、H0(T_S)=0。Proposition 2.4とformality。H¹(O_S)=H²(O_S)=0によるProposition 3.17。 | weak classとactual sheaf-algebra同型類を比較し、六変数形式円板を得る。次数−1の定数は2-automorphismで、追加のパラメーターではない。 |
| 指定した形式曲面のambient実現 | B_SからH0(-K_S)への制限同型と、上記六次元基底。 | universal log量子化の商の座標F(t)はt+O(t²)であり、形式逆写像により任意の同型類を実現する。formalityの閉埋め込み自然性は不要。 |

証明の正本は `surface_quantization.tex`。一般のsmooth因子への量子化存在と、その量子化の一意性を混同しない。局所左右積のfiltered同型からidealの可逆両側加群性を証明する。固定した特殊繊維の標識を外したS5商や、任意の非形式的nc曲面の構成は含めない。ambientの標準AS型への移行は既存のhelix比較を各Artin商に適用する。
この経路を全分類の主軸にするための必要性、すなわち全AS対象が対応するdivisorを持つことは未証明である。
非零Jordanian方向には滑らかな古典Poisson超平面がないため、滑らかな曲面からの拡張だけで全対象を尽くさない。
全net上の有限候補空間を主軸とし、この形式構成は候補を実現する補助的な入力として保持する。

## 8. 今後の一次資料・先行性確認

1. V5へのformality適用、自然Jacobi miniversal base、全radicalと頂点の有限長nilradicalが既に明記された文献の有無。
2. Loginov–Orlovのminifold論文本文との重複。2026-12-05の再確認でも本文を取得できていないため、[literature.md](literature.md) と同じくabstract-onlyを維持し、本文の未確認定理を証明の入力にしない。
3. 全Artin tensor/AS比較、traceとKの処理、第一関係netの局所座標、二つのnetによる大域還元とcompletionの局所一意性の既出性。
4. 局所Noetherian AS族、任意有限jetの近似、very generalな実際の複素AS、113/104次元成分、一般Grassmann型HH=(1,0,8,13)の先行性。古典GIT fiberの全点AS性、同変な代数的模型、四成分107,107,107,103と全軌道の九標準形の具体的な適用の先行性。
5. 相対untwistによる全rigid Schur completion、二つの既知fiberでの有限Serre判定、全第一net上の有限候補空間と23式のétale局所表示の先行性。一定階数netの分類、Beauvilleの純層対応、Wronskiの有限平坦次数42自体は既知。古典商fiberでの同変比較・代数化を、他の商fiberの分類や明示的tensor公式へ進める条件を確認する。
6. 全形式変形の代数化や明示的quantum determinantの構成、古典点外の成分、標識を忘れた全同値関係。今回得た一般点の構成を全AS locusの完全分類とは扱わない。

新しい有限候補空間・純層対応・同変比較について本文の論理点検を行ったが、既存原稿の全証明を今回独立に再証明したものではない。
個別の厳密計算、組版、保存は [再現手順](../docs/reproduction.md) の実施状態に従う。形式証明器による検証は行っていない。
