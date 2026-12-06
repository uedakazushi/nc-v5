# nc-v5：文献と適用範囲

2026-12-06 / 構造研究 第1版。追加一次資料の確認日：2026-12-06。

本ノートは書誌、参照箇所、適用条件、実際の確認範囲を管理する。証明は `papers/nc-v5.tex` とその分割原稿、研究の優先順位は `00_research_plan.md` を正本とする。「本文確認済み」は使用する定理の記述と仮定を確認したことを意味し、原典の全証明を独立に再証明したことや形式証明器による検証を意味しない。

## 構造研究で用いる一次資料

- **Luna, “Slices étales” (1973), §I.1, pp.83–84**：[一次PDF](https://www.numdam.org/item/10.24033/msmf.110.pdf)。非被約affine schemeも含む還元群作用、不変式の完全性、閉不変集合の商像の閉性、fiber内の唯一の閉軌道を本文確認。`structural_moduli.tex`では既存の同変Jacobi形式模型と組み合わせ、古典fiberの飽和近傍を制御する。
- **Stacks Project, [07R2](https://stacks.math.columbia.edu/tag/07R2)、[0AW2](https://stacks.math.columbia.edu/tag/0AW2)、[0AW6](https://stacks.math.columbia.edu/tag/0AW6)**：有限型複素schemeの正則locusの開性、形式鎖状性、Ratliffの同値を本文確認。次元の異なる二形式枝が同じ代数的既約成分に属し得ないことに使う。一般に形式枝の数と代数的成分数が一致すると仮定しない。
- **Stacks Project, [0542](https://stacks.math.columbia.edu/tag/0542)、[0ECX](https://stacks.math.columbia.edu/tag/0ECX)**：Noetherian空間の構成可能・一般化安定集合の開性、および代数空間のChevalleyを本文確認。`serre_finiteness.tex`のAS構成可能性と一様有限停止の同値に適用する。AS locusの構成可能性自体は未証明。
- **George H. Hitching, “A Riemann–Kempf singularity theorem for higher rank Brill–Noether loci” (2017), [arXiv:1711.02370v1](https://arxiv.org/abs/1711.02370), §5.1, p.15**：[一次PDF](https://arxiv.org/pdf/1711.02370)。Brill–Noether接空間をcup作用の核とし、その双対をPetri写像とする式を本文確認。`brill_noether_completion.tex`は本稿の二netの向き、階数18、26次元変形空間、および小さいKoszul HH複体との一致を直接証明する。一般のPetri原理は既知であり、この具体的な組合せと数値型への適用の新規性は未確認。

## 1. 文献を使う場所

| 論点 | 主な一次資料 | 本稿での参照先・範囲 |
|---|---|---|
| 全第一net上の有限候補空間 | Stacks Project, Tags 06PH・0ACZ・06LU | `finite_candidate_space.tex`。rigid Schur商の代数空間、quasi-finite unramified射、étale局所23式、被約基底の有限étale層別。Serre停止段数の有効上界は与えない。 |
| 第一・第二netの半安定性と低階数排除 | King Definition 1.1/Theorem 3.1、Atkinson–Lloyd Theorem 1、Atkinson Theorem C | 二次性から両brick、(5,5)のEuler形式から半安定性、primitive core分類からgeneric rank≤3を排除。既知分類とこの数値型への適用を区別。 |
| 非零determinantの純層表示と零determinantの境界 | Beauville Theorem A, Propositions 1.2・1.11・3.1・3.3, §1.6 | `determinantal_sheaves.tex`。acyclic純一次元層とのgroupoid同値、非被約支持の保持。generic rank4の六次数型は本文のUFDによる直接証明。 |
| 古典GIT fiberのscheme模型と全添字付き同型類 | Luna §III.1; Rim §2; Hilbert有限生成・線型還元性 | `equivariant_germ.tex`。同変形式比較を商が一点の補題で代数化し、Jacobi nullconeの付随束表示・四成分・古典型とJordanian型および九つの族を得る。全AS locusの分類とは区別する。 |
| 曲面からの古典ambient拡大 | Xie 2021・2023; Bauer–Catanese | `surface_ambient.tex`, `surface_poisson.tex`。固定Plücker表示のP3から五超平面を除く拡大族、曲面の有限自己同型群。 |
| 曲面を保持する全次数量子化 | Calaque–Halbout; Calaque–Van den Bergh | `surface_quantization.tex`。対数接束のformality・strictification・六変数普遍族。一般定理は既知。 |
| centralな半古典pencil | Evens–Lu–Weinstein | `surface_poisson.tex`, `prop:surface-homogeneous-poisson`。modular接続の平方根を用いた切断環のPoisson持上げ。局所計算を本文に置く。 |
| nc曲面のelliptic algebra表示 | Rogalski–Sierra–Stafford; Rains | `surface_ambient.tex`。既存の曲面から楕円曲線へのcentral商と、曲面から三様体への拡大を区別する。 |
| 標準 collection と fullness | Orlov; Faenzi | `papers/sections/helix.tex`。原典 Orlov の本文は未確認、Faenzi の対角解消を確認した。|
| geometric helix と AS 性 | Bondal–Polishchuk; Bridgeland | 同上。長さ4・次元3を照合する。|
| noetherian 性と qgr 再構成 | Bridgeland–Stern; Polishchuk | 同上。rolled-up から unrolled への議論、ample sequence の条件を別々に確認する。|
| Frobenius dual と tensor | Bondal–Polishchuk §5 | top line の自明化と trace を含む。古典点の全 Artin 変形との比較は `formal_as.tex`。任意の体上の tensor 全体の AS locus は別問題。|
| Abel 圏・helix・有限 thread の変形比較 | De Deken–Lowen | `papers/sections/deformations.tex`, Proposition `prop:deformation-comparison`。古典点と任意の noetherian 標準AS点の局所 Artin 変形に仮定を照合して適用する。|
| tensor の全 Artin 近傍と相対 AS 性 | Bondal–Polishchuk; Polishchuk–Positselski | `papers/sections/formal_as.tex`。有限自由 bar 複体による直接証明を加え、trace と自然同型を処理する。|
| 全次数の形式 Poisson 分類 | Van den Bergh; Calaque–Van den Bergh; Lowen–Van den Bergh; Keller; Yekutieli | `papers/sections/formal_poisson.tex`。自然 Jacobi 完備錐と reduced categorical deformation groupoid の同値。詳細な一次書誌は `notes/formality_sources.md`。|
| HH と被約 Poisson 分類 | Mayanskiy; Loray–Pereira–Touzet; Belmans–Fatighenti–Tanturri | `papers/sections/poisson.tex`。既知結果と自然 Jacobi スキームの構造を区別する。|
| 第一関係 net と determinant 座標 | Beauville; Ito–Kanemitsu–Takamatsu–Tanaka | `papers/sections/relation_net.tex`。古典 skew net、一般の行列式表示に必要な線束、今回の21次元局所座標を区別する。|
| Jordanian の代数的 AS 族 | Giaquinto–Zhang; Faenzi | `papers/sections/jordanian.tex`。既知公式の適用と、全複素繊維の正則性・noetherian 性の直接証明。|
| 最新の数値分類との重複 | Loginov–Orlov | abstract のみ確認。本文の定理は本稿の証明に使わない。|
| 自然 Jacobi scheme の全 radical と nilradical の台 | Mayanskiy; Loray–Pereira–Touzet; Springer | `jacobi_scheme.tex`。被約零点集合は既知。Borel不動点定理で全非零点の階数を証明し、全radicalの生成元・頂点の有限長nilradical・長さ4の成分交差を求める。|
| Noetherian 局所基底上の AS 族 | 本稿の有限自由複体・完備性による直接証明 | `grassmann_construction.tex`。古典点の全一般化で実際のNoetherian AS代数を得る。|
| 有限 jet を保つ代数的曲線 | Artin Theorem 1.10 | 同上。有限個のtensor方程式をpointed étale曲線で近似する。全形式級数との同型な代数化ではない。|
| 体拡大と実際の複素繊維 | Rogalski Theorem 6.3 | `algebraic_components.tex`。折り畳みのhomological smoothnessとstable Noetherian性、可算体下降からvery generalな複素AS繊維を得る。|
| 古典点を通る代数成分と一般HH | Schlessinger Proposition 2.9; ELO; De Deken–Lowen | 同上。hullの一意性から形式積分解、代数成分次元113/104、一般Grassmann型HH=(1,0,8,13)。|
| 二つのnetと全AS表示の有限還元 | Bondal–Polishchuk; ELO | `global_recognition.tex`。四頂点threadによる添字付き同型類の復元とrank18のincidence。全incidenceのAS性は別の認識問題。|
| 古典・Jordanian第一netの全completionと有限Serre判定 | Giaquinto–Zhang; 本稿の相対untwist・terminal corner比較 | `jordanian_completion.tex`, `serre_obstruction.tex`。全rigid Schur completionの一意性と、この二つのfiberでのAS性の有限認識。 |
| 一定階数4の5次正方net | Manivel–Mezzetti; Manivel–Miró-Roig | `net_geometry.tex`。行列の分類は既知。非交代netを含む自己完結した証明とAS completionへの応用。 |
| Wronski写像と六重根fiber | Purbhoo | `wronski_geometry.tex`。既知の有限平坦性・次数42とSchubert重複度を六次pencilへ適用。半古典の範囲。 |
| 古典GIT fiber全体のAS性 | Luna §I.1; 本稿の局所AS定理 | `serre_obstruction.tex`。有限不変式による十分条件の存在とJordanian閉包外のAS点。生成不変式は未計算。 |


## 2. Exceptional helix と AS-regular algebra

### Orlov：原典の書誌

Dmitri Orlov, *Exceptional set of vector bundles on the variety V5*, Vestnik Moskov. Univ. Ser. I Mat. Mekh. (1991), no. 5, 69–71. English translation: Moscow Univ. Math. Bull. **46** (1991), no. 5, 48–50. [Math-Net](https://www.mathnet.ru/eng/vmumm2590)。引用キー：`Orlov1991`。

Math-Net と著者論文一覧で書誌を確認した。原論文 PDF へのリンクは今回本文を返さず、**直接精読済みとはしない**。標準 collection の具体形と fullness の確認には次の Faenzi を使う。

### Faenzi：束、mutation、対角解消

Daniele Faenzi, *Bundles over the Fano Threefold V5*, Communications in Algebra **33** (2005), no. 9, 3061–3080. DOI [10.1081/AGB-200066116](https://doi.org/10.1081/AGB-200066116). [著者 PDF](https://dfaenzi.perso.math.cnrs.fr/publis/v5.pdf), [arXiv:math/0407293](https://arxiv.org/abs/math/0407293)。引用キー：`Faenzi2005`。

**本文確認済み**：Definition 3.2, Lemma 3.3, Proposition 3.4, Theorem 4.1。標準 thread `(O(-1), U, Q^*, O)`、隣接 Hom、mutation 完全列、対角層の解消を用いる。対角解消から fullness を回収する。個々の束が aCM であることから、その双対テンソル積が aCM だと推論してはならない。

### Bondal–Polishchuk：幾何的 helix、Koszul 双対、Frobenius データ

Alexei Bondal, Alexander Polishchuk, *Homological properties of associative algebras: the method of helices*, Russian Acad. Sci. Izv. Math. **42** (1994), no. 2, 219–260. DOI [10.1070/IM1994v042n02ABEH001536](https://doi.org/10.1070/IM1994v042n02ABEH001536). [Math-Net](https://www.mathnet.ru/eng/im877)。引用キー：`BondalPolishchuk1994`。

**英語版本文確認済み**：Proposition 3.3（p. 231）、Proposition 4.1（pp. 234–235）、Theorem 4.2（pp. 235–237）、§5 と Proposition 5.6（p. 243）。Math-Net の論文ページから English PDF を取得する。古い hash 付き PDF 直 URL は失効することがある。

- Proposition 3.3 を長さ4・次元3の場合に適用し、標準 full collection の geometricity を得る。延長は `E_{i+4}=E_i(2H)`。
- Proposition 4.1 と Theorem 4.2 により、helix algebra の二次性・Koszul 性、AS-Gorenstein parameter `(4,4)`、大域次元4を得る。成長と noetherian 性は別途確認する。
- §5 冒頭（p. 239）は、index `n` の Frobenius Z-algebra `C` の完全 pairing から `C_ij ≃ (C_{j,i+n})^* ≃ C_{i+n,j+n}` を作り、その合成が乗法を保つことを述べる。index4の双対には4周期同型があり、二次双対を取り直しても4周期同型を得る。これは1周期の connected graded algebra への帰着ではない。
- Proposition 5.6 の groupoid は top component `C_{i,i+n} ≃ k` の固定自明化、すなわち周期と整合する trace をデータに含み、射はその `k` 上で恒等とする。裸の AS Z-algebra から tensor へ移るには自明化を選び、標識忘却時には scalar gauge を処理する。幾何の `(-)⊗O(2)` が与える周期と Frobenius duality の周期を、選択について断りなく同一視しない。

一般の各引数非退化な4-tensorから Frobenius algebra を構成できても、quadratic/Koszul 条件は自動ではない。`5×3×5×7` tensor への還元では、関係空間の階数、Koszul 複体の完全性、noetherian 性、marked/unmarked の同値関係を保持する。古典点を特殊繊維とする全 Artin 変形については、§5 の直接証明がこれらの相対条件を与える。Noetherian局所基底と一般化への拡張は§9、二つのnetへの大域的な有限還元は§6を参照する。

### Bridgeland：simple/geometric helix の規約

Tom Bridgeland, *T-structures on some local Calabi–Yau varieties*, Journal of Algebra **289** (2005), no. 2, 453–483. DOI [10.1016/j.jalgebra.2005.03.016](https://doi.org/10.1016/j.jalgebra.2005.03.016). [arXiv:math/0502050](https://arxiv.org/abs/math/0502050)。引用キー：`Bridgeland2005`。

**本文確認済み**：§3.1, Propositions 3.4, 4.2。simple/geometric の用語、thread および rolled-up algebra の degree-one generation と Koszul 性を照合した。

### Bridgeland–Stern：rolled-up algebra

Tom Bridgeland, David Stern, *Helices on del Pezzo surfaces and tilting Calabi–Yau algebras*, Advances in Mathematics **224** (2010), no. 4, 1672–1716. DOI [10.1016/j.aim.2010.01.018](https://doi.org/10.1016/j.aim.2010.01.018). [arXiv:0909.1732](https://arxiv.org/abs/0909.1732)。引用キー：`BridgelandStern2010`。

**本文確認済み**：Theorem 3.6, Theorem 5.3(ii)。主題は曲面だが、Theorem 3.6 は滑らかな Fano の geometric helix を一般次元で扱い、rolled-up algebra の noetherian 性、中心上有限性、CY 性を与える。対象が無限頂点の unrolled Z-algebra である場合は、周期4による projective の押下げを使う一段を省略しない。

### Polishchuk：ample sequence と再構成

Alexander Polishchuk, *Noncommutative Proj and coherent algebras*, Mathematical Research Letters **12** (2005), 63–74. [arXiv:math/0212182v4](https://arxiv.org/abs/math/0212182)。引用キー：`Polishchuk2005`。

**本文確認済み**：Lemma 2.1(ii), Proposition 2.3, Theorem 2.4。ample sequence から Abel 圏を cohproj として再構成する。noetherian モデルでは qgr に一致する。本稿では `E_{4m}=O(2m-1)` の部分列による十分負の添字からの全射と、Serre 消滅による projective-sequence 条件を照合する。これにより古典モデルで `qgr A ≃ coh(V5)` を得る。有限個の residue に Serre 消滅と Riemann–Roch を適用する多項式成長の証明は `papers/sections/numerics.tex` を参照する。

形式的Cartier対の切断環については、`surface_section_ring.tex` で各Artin基底上のqgr再構成にも適用する。原論文の§2冒頭ではEnd(E_i)をkと仮定せず、付随Z代数の対角をkと定義している。従って次数零がΛのC_Λへ直接適用したとはせず、C'_Λ=k⊕(C_Λ)_{>0}に適用する。有限次元の次数零の差C_Λ/C'_Λは、制限・係数拡大のTorによる証明からqgrを変えない。この規約合わせを原稿に含めた。

Alexander Polishchuk, *Simple helices on Fano threefolds*, [arXiv:0710.4195](https://arxiv.org/abs/0710.4195)。**本文確認済み**：§1、式(1.1)、Theorem 1.1。full collection of bundles から反標準 twist で simple helix を得ることと、固定した古典 Fano 上の collection の braid 推移性を確認した。これは乗法を変形した非可換代数の分類ではない。

## 3. Abel 圏・helix・有限 thread の変形比較

Olivier De Deken, Wendy Lowen, *Abelian and derived deformations in the presence of Z-generating geometric helices*, Journal of Noncommutative Geometry **5** (2011), no. 4, 477–505. DOI [10.4171/JNCG/83](https://doi.org/10.4171/JNCG/83). [出版社 PDF](https://ems.press/content/serial-article-files/30497)。引用キー：`DeDekenLowen2011`。

**一次本文確認済み**：§4.1 の基礎環・flatness の規約、Theorem 4.5（p. 495）、Definition 5.12 と Theorem 5.13（pp. 501–502）、§5.4 と Theorem 5.15（pp. 502–504）。原論文では coherent commutative rings の全射 `R -> k`、有限表示された `k` と冪零 kernel を扱う。本稿で使うのは、基底体への剰余を固定した**可換局所 Artin `C`-代数**であり、その範囲に入る。

| 結果 | 主な仮定 | 使用する結論 |
|---|---|---|
| Theorem 4.5 | flat Grothendieck 圏、flat objects の Z-generating sequence、順方向の `Ext^{1,2}(O(m), M⊗O(n))=0`（原論文の向きで `m≤n`、`M` は有限表示 `k`-加群） | Abel 圏の flat deformation と関連 Z-algebra の linear deformation の同値。|
| Theorem 5.13 | 各 thread が非有界導来圏の compact generators をなす helix、対象の有限 flat dimension。geometricity の保存には順方向 Hom の `k`-flatness | helix の一意な持上げ。flat objects、strongness/geometricity と Hom の flatness の保存。|
| Theorem 5.15 | flat objects からなる Z-generating geometric helix | Z-algebra の変形を有限 thread へ制限することによる linear deformation の同値。|

`papers/sections/deformations.tex` は、古典標準点において

`Def_ab(Qcoh V5) ≃ Def_lin(A^cl) ≃ Def_lin(B^cl)`

を既知定理の適用として述べる。`B^cl=End(E_0⊕E_1⊕E_2⊕E_3)` は39次元で、右端は四対象・直交冪等元の標識を用いる thread として解釈する。ただし射は下記の圏論的規約に従う。束の perfect 性、fullness、ample sequence、geometricity、基礎体上の Hom-flatness を仮定に照合する。原論文の `O(-i)` の添字は本稿の規約に合わせて反転する。

### Lowen–Van den Bergh：変形 groupoid の射の規約

Wendy Lowen, Michel Van den Bergh, *Deformation theory of abelian categories*, Transactions of the American Mathematical Society **358** (2006), no. 12, 5441–5483. DOI [10.1090/S0002-9947-06-03871-2](https://doi.org/10.1090/S0002-9947-06-03871-2)。

**一次本文確認済み**：Definition 8.2 直後（p. 5470）、Appendix B, Theorem B.4（p. 5482）。前者では変形間の射を、特殊繊維への同定と整合する圏同値の**自然同型類**として扱う。この規約による `Def_lin` を、厳密な添字付き代数同型を射とする groupoid と同一視しない。内部自己同型に由来する gauge が自然同型によって同一視されるため、自己同型群の情報が異なり得る。

Theorem B.4 の strict 版と skeleton の比較は、同型類を表す集合の全単射である。これを strict algebra 同型 groupoid と圏論的 deformation groupoid の同値へ強めて用いない。主稿 `deformations.tex` の比較命題はこの圏論的な射の規約を採る。`formal_as.tex` は、古典点の Artin 近傍について trace 付き strict tensor groupoid から自然同型を割る操作を明示し、この圏論的 groupoid へ接続する。

**現行の適用範囲**：可換点の可換局所 Artin 基底上の flat deformation については、相対 AS/Koszul/noetherian 性、tensor 表示、自然 Jacobi 完備錐との全次数 groupoid 同値を主稿に証明した。正確な射と trace の処理は§5を参照する。Artin 基底上の相対 AS 条件は絶対大域次元4という意味ではない。この比較定理自体は、形式クラス全体の有限型基底への代数化や大域分類を与えない。有限jetを保つ代数的曲線とvery generalな実際の複素繊維は、§9の別の議論で得る。標準tailsがgeometric helixとZ-generating条件を満たすことを照合すれば、同じArtin比較を非零Jordanian点および一般Grassmann型の実際のNoetherian AS点へ再適用できる。

## 4. Hochschild cohomology と Poisson 分類

### Mayanskiy：次元、Gaussian 同型、方程式

Evgeny Mayanskiy, *Poisson cohomology of two Fano threefolds*, Journal of Algebra **424** (2015), 21–45. DOI [10.1016/j.jalgebra.2014.08.049](https://doi.org/10.1016/j.jalgebra.2014.08.049). [arXiv:1303.5916](https://arxiv.org/abs/1303.5916), [本文 PDF](https://arxiv.org/pdf/1303.5916)。引用キー：`Mayanskiy2015`。

**本文確認済み**。以下のページは arXiv PDF の印刷ページ。

- Theorem 3（pp. 2, 22）：被約な射影 Poisson 零点集合は Plücker `Gr(2,7)` と smooth conic `C` の非交和。`C` が張る平面も Grassmannian と交わらない。
- Introduction の Remark（p. 3）：LPT の議論だけでは自然な scheme structure が分からない旨を明記する。smooth variety という記述を Jacobi ideal の radical 性と同一視しない。
- Lemma 4（p. 15）：全 polyvector の高次コホモロジーが消え、大域切断次元は `(1,3,21,23)`。HKR により HH 次元も同じである。
- Lemma 6（p. 17）：Gaussian 形式 `epsilon_ij=Z_j dZ_i-Z_i dZ_j` による bivector 基底。7座標の添字は **0,1,2,3,4,5,8**。
- Lemma 8 の証明（pp. 19–20）：`Z_8=1` の A3 chart、座標 `x_1,x_3,x_4` と他の `Z_i` の多項式表示。
- Lemma 9（p. 21）、§3.3（pp. 21–22）：Schouten bracket、23個の Jacobi 二次式、conic の座標。
- Theorem 4（pp. 2–3, 23）：Poisson cohomology は `C -> C^3 -> C^21 -> C^23` のコホモロジー。二つの微分の階数を `r_A,r_B` とすると各次元は `1,3-r_A,21-r_A-r_B,23-r_B`。

23式の零点集合の分類は LPT に依存する。本稿のコードは、その大域分類を独立に証明するものではない。

### Loray–Pereira–Touzet：二つの成分

Frank Loray, Jorge Vitório Pereira, Frédéric Touzet, *Foliations with trivial canonical bundle on Fano 3-folds*, Mathematische Nachrichten **286** (2013), no. 8–9, 921–940. DOI [10.1002/mana.201100354](https://doi.org/10.1002/mana.201100354). [arXiv:1112.3871](https://arxiv.org/abs/1112.3871), [本文 PDF](https://arxiv.org/pdf/1112.3871)。引用キー：`LorayPereiraTouzet2013`。

**本文確認済み**：Table 1 と Theorem 7.1 は V5 の foliation 成分 `Rat(1,1)`（射影次元10）と `Aff`（射影次元1）を与える。同証明末尾（arXiv p. 20）は非交叉性と、Aff が二次元 Borel 部分代数に対応する Aut(V5) の閉軌道であることを述べる。Theorem 9.1 が Poisson 分類への移行を扱う。Affine cone の次元は11と2であるが、射影化、Aut による商、形式パラメーターの変更を混同して非可換モジュライの次元を決めない。

### Belmans–Fatighenti–Tanturri：Fano 全体のコホモロジー

Pieter Belmans, Enrico Fatighenti, Fabio Tanturri, *Polyvector fields for Fano 3-folds*, Mathematische Zeitschrift **304** (2023), article 12. DOI [10.1007/s00209-023-03261-2](https://doi.org/10.1007/s00209-023-03261-2). [arXiv:2104.07626](https://arxiv.org/abs/2104.07626)。引用キー：`BelmansFatighentiTanturri2023`。

**本文確認済み**：Theorem A、Appendix A、Introduction。Fano threefold 全体の polyvector cohomology の体系的計算と、Hochschild 変形・Poisson 分類の位置付けを参照する。V5 の数値は既に Mayanskiy にあり、本研究の新規性に数えない。

### 自然 Jacobi スキームについて本稿が加える内容

`papers/sections/poisson.tex` の Theorem `thm:poisson-nonreduced` は、上記の既知分類と次元論から自然なアフィン Jacobi スキームおよび原点の完備局所環の非被約性を証明する。二次冪零部分の次元が少なくとも7である証明は座標計算を要しない。Proposition `prop:poisson-explicit` は公開座標を用いて `dim I_2=23`, `dim(sqrt I)_2=30`、差が7であることと代表 `alpha_2348` を精密化する。証明は本文にあり、有限厳密計算の再現資産も備える。現在の実行状況は [再現手順](../docs/reproduction.md) に記す。**この帰結自体の新規性は未確認**である。

`python scripts/check_poisson.py`（Python 3, SymPy 1.14.0 で確認）は有理数上で以下を検査する。

| 有限計算 | 確認値 |
|---|---:|
| 公開 Jacobi 二次式の線形包 | 23 |
| Plücker 二次式の線形包 | 35 |
| conic への制限階数 | 5 |
| `alpha_2348` を公開式へ加えた階数 | 24 |
| A3 chart で Gaussian 1-form から独立に計算した bracket の階数／公開式との結合階数 | 23 / 23 |
| conic の点 `(a_35,a_12,a_04)=(3,5,15)` の Jacobian 階数 | 19 |
| 座標 pencil `a_01=1` の Jacobian 階数 | 10 |

上の二点の検算だけでは全点の結論は得られない。全非零点については、次のBorel不動点定理による証明を別に加えた。`dim(sqrt I)_2=30` は既知の零点集合の分類と制限階数を組み合わせた結論である。

### Springer：Borel 不動点定理と全非零点の階数

Tonny A. Springer, *Linear Algebraic Groups*, second edition, Progress in Mathematics **9**, Birkhäuser, 1998; 2009 uncorrected reprint, DOI [10.1007/978-0-8176-4840-4](https://doi.org/10.1007/978-0-8176-4840-4)。引用キー：`Springer1998`。[原著PDFの大学ミラー](https://www.math.utah.edu/~ptrapa/math-library/springer/Springer-Linear-Algebraic%20Groups-1998.pdf)。

**一次本文確認済み**：Theorem 6.2.6、印刷p.102。代数閉体上の連結可解線型代数群が非空complete varietyに作用するときの不動点存在を用いる。`jacobi_scheme.tex` の Theorem `thm:projective-jacobi-reduced` では、`Gr(2,F6)` 上でJacobi微分の階数が10未満となる閉集合を考え、そのSL2不変性と、標準Borelの唯一の不動点 `⟨x^6,x^5y⟩` を使う。その一点の階数10は本文の重みブロックで直接証明する。conic側の階数19は一軌道性と代表点の微分による。これで自然な射影Jacobi scheme自体が滑らかな `Gr(2,7) ⊔ C` であると分かる。

### 本稿で確定した全 radical と有限長の冪零構造

`jacobi_scheme.tex` は、`J=sqrt(I)=J_G∩J_C=I^sat`、`J/I=H^0_m(S/I)` を証明する。nilradicalの台は頂点だけであり、associated primeは `J_G,J_C,m` の三つである。二つの被約錐のschemeとしての交差は `C[U,V,W]/(U,V,W)^2`、長さ4となる。

Theorem `thm:jacobi-full-radical` は **Jの最小生成元を二次30個・三次3個**と決定する。公開Jacobi23式に七つの二次式と三つの三次式を加える明示表示を本文に置く。高次の新しい生成元が不要であることはconic上の五つの二次単項式のsyzygy presentationから証明し、残る有限線形代数を `scripts/check_jacobi_scheme.py` に収録する。単なる有限次数のrank観察を全radicalの決定と呼んでいるのではない。

同節はnilradicalの全Hilbert級数 `7t²+105t³+265t⁴+8t⁵`、長さ385、正確な冪零指数3を示す。primary分解は `I=JG∩JC∩(I+m⁶)`。次数6でIとJが一致することを有限有理数証明書で示し、radicalの次数2/3生成から全高次へ進める。全Gröbner基底を列挙したとの主張ではない。これらの具体的帰結と表示の新規性は未確認である。

## 5. 全 Artin tensor/AS 比較と形式 Poisson 分類

### Polishchuk–Positselski：Koszul 双対と変形原理の範囲

Alexander Polishchuk, Leonid Positselski, *Quadratic Algebras*, University Lecture Series **37**, American Mathematical Society, Providence, RI, 2005, xii+159 pp. DOI [10.1090/ulect/037](https://doi.org/10.1090/ulect/037). [著者の書誌ページ](https://users.math.cas.cz/~positselski/)。引用キー：`PolishchukPositselski2005`。

**原著本文の確認箇所**：Chapter 2, §3, pp. 25–27 と Corollary 3.3（p. 27）、Chapter 6, Theorem 2.1 と Corollary 2.2（p. 120）。AMS の本文取得はできず、確認には[原著の画像複製・OCR](https://djvu.online/file/T1DOlccPNeqX0)を用いた。公式版の本文を直接取得したとはしない。書誌は著者ページと出版社の識別子に照合した。

Chapter 2 の結果は quadratic algebra とその双対の Koszul 性の対応。Chapter 6 の変形原理は有限次数の Koszul 性と flatness を扱い、全 Koszul locus の Zariski 開性を与えるものとして引用しない。本稿の Artin 基底上の全次数結果は、この開性を仮定せず、既に全次数で有限自由な Frobenius 商の各内部次数の bar 複体から直接証明する。

### 主稿で証明した Artin 基底上の範囲

`formal_as.tex` の Theorem `thm:formal-rank-as` は、古典テンソルを特殊繊維とする二つの flattening の exact rank 条件（5と10）から、成分ごとの flatness、相対 Koszul・相対 AS 条件、左右 noetherian 性を得る。逆に古典 helix の任意の成分ごとに flat な添字付き Artin 変形がこれらを満たし、Frobenius 双対の trace と最初の四つの隣接空間の基底を選べば tensor から回収される。非被約基底を含み、minor ideal を根基へ置き換えない。

Theorem `thm:formal-tensor-equivalence` は、特殊繊維の同定を固定し、

`[Dhat_wcl(Λ) / (G_1(Λ)/K_1(Λ))] ≃ Def_lin(A^cl)(Λ)`

を与える。`G_1=ker(∏ GL(V_i)(Λ) -> ∏ GL(V_i)(C))`、`K_1` は四つの scalar の積が1となる中心部分群で、`K_1≃(1+m)^3` である。`K_1` を割る前の action groupoid は全 top trace を保つ厳密な添字付き同型に対応する。trace を忘れる際は頂点 scalar でその比を吸収し、その後の trace を保つ自然同型がちょうど `K_1` となる。trace の忘却は厳密同型類の集合を変えないが、厳密同型 groupoid の自己同型群を変える。

これらの証明は主稿にあり、finite free bar 複体、trace の周期、自然同型の処理を論理点検した。Noetherian局所基底への拡張は§9で別に証明する。一般の体上の任意のrank tensorがASとなるとは主張しない。また、一つのZariski開近傍の全複素閉点でKoszul/noetherian性が成り立つ定理にはしていない。

### 大域 formality と Jacobi 完備錐

全書誌・DOI・一次PDF・確認箇所は [formality_sources.md](formality_sources.md) §2 にまとめる。使用する結果は次の通り。

| 一次資料 | 参照箇所 | 保持する構造・条件 |
| --- | --- | --- |
| Van den Bergh 2007 | Theorems 1.1, 3.1; Introduction (1.7)–(1.8); Proposition B.8.1 | 層の dg Lie の大域 formality と導来大域切断。smooth separated C-scheme。|
| Calaque–Van den Bergh 2010 | Theorems 1.3, 1.8, 7.4.1 | Todd 補正を含む HKR と dg Lie homotopy type。|
| Lowen–Van den Bergh 2005 | Proposition 7.2.1, Corollary 7.7.3, Theorem 6.1 | cover category、coh、derived enhancement の `B_∞` 比較。|
| Keller, preprint 2003/2018 | §4.2–4.3, §4.6(b),(c) | tilting による derived Morita 不変性を Hochschild cochain の高次構造に適用。|
| Yekutieli 2012 | Definition 2.12, Theorem 4.2 | 負次数を含む場合の reduced Deligne groupoid の quasi-isomorphism 不変性。|

`formal_poisson.tex` の Theorem `thm:formal-poisson-classification` は、formality の選択後、

`Def_lin(B^cl)(Λ) ≃ [ {π∈m⊗H^0(∧²T_X) : [π,π]=0} / exp(m⊗sl_2) ]`

を全 Artin 次数で与える。`formal_as.tex` と De Deken–Lowen の比較を合成して、左辺を tensor の有効な商、相対 AS helix の圏論的変形、または `Qcoh V5` に置き換えられる。これは通常の HKR のベクトル空間同型からだけで導いた主張ではない。

自然 Jacobi ring の完備化は21変数23個の独立二次関係を持つ miniversal base であり、二次 nilradical は7次元である。`Rhat/m^3` 上ではこの二次値が恒等 modulo `m` の gauge に不変であるため、categorical quotient 後も被約錐への置換は Artin 変形を失う。負次数の定数は中央2射に関係し、curvature 変数ではない。一般に同型類関手の universal base を与えるとも主張しない。

## 6. 第一関係 net と determinant 座標

### Choi–Laurie–Radjavi：階数一交換子の同時三角化

M.-D. Choi, C. Laurie, H. Radjavi, *On commutators and invariant subspaces*,
Linear and Multilinear Algebra **9** (1981), no. 4, 329–340.
DOI [10.1080/03081088108817383](https://doi.org/10.1080/03081088108817383)。
[著者が公開した一次本文](https://www.researchgate.net/publication/243041240_On_commutators_and_invariant_subspaces)。
引用キー：`ChoiLaurieRadjavi1981`。

**一次本文確認済み（2026-12-05）**：§1、Theorem 1.a（p.330）のkernel/range不変性と、
Theorem 1.d（p.331）のrank[A,B]≤1に対する同時三角化。
既知のLaffeyの定理の短証明であり、本稿でもその証明を記して自己完結させる。
`smooth_quotient_completions.tex` では、N=(I,A,B)のrankcomm1枝の行列式が一次式の積となることに用いる。
これとrank(I+BA)=1の別のtrace論証から双対conic因子を排除し、
単純スペクトルの変形障害と接線正規化を合わせて、剛completionの非零行列式が非被約である必要条件を得る。
三角化自体を新規成果としない。この具体的適用と他のcompletion排除の新規性の最終確認は未了。

### Ito–Kanemitsu–Takamatsu–Tanaka：古典の交代 net

Tetsushi Ito, Akihiro Kanemitsu, Teppei Takamatsu, Yuuji Tanaka, *Quintic del Pezzo threefolds in positive and mixed characteristic*, [arXiv:2506.15086](https://arxiv.org/abs/2506.15086), [PDF](https://arxiv.org/pdf/2506.15086), 2025; 確認した本文は v2（2025-11-19）。

**一次本文確認済み**：Introduction、Definition 3.1（p. 11）、Theorem 3.3 と Remark 3.5（pp. 12–13）。任意の基底 scheme 上で、古典 V5-scheme を rank4 の quinary alternating forms の net、および非退化三変数対称双線型形式と対応させる。Introduction の projected Veronese surface と trisecant lines の記述も確認した。これは可換 V5 の構造であり、非 skew 方向への非可換変形の大域分類ではない。

### Manivel–Mezzetti、Manivel–Miró-Roig：一定階数の行列

Laurent Manivel, Emilia Mezzetti, *On linear spaces of skew-symmetric matrices of constant rank*, Manuscripta Mathematica **117** (2005), no. 3, 319–331. DOI [10.1007/s00229-005-0560-7](https://doi.org/10.1007/s00229-005-0560-7), [arXiv:math/0410520](https://arxiv.org/abs/math/0410520)。引用キー：`ManivelMezzetti2005`。

**一次本文確認済み**：§2、Proposition 1。5次交代行列の一定階数4のprojective planeは一軌道となる。古典netのこの行列幾何を新規結果として扱わない。

Laurent Manivel, Rosa M. Miró-Roig, *Matrices of linear forms of constant rank from vector bundles on projective spaces*, Advances in Mathematics **436** (2024), 109408. DOI [10.1016/j.aim.2023.109408](https://doi.org/10.1016/j.aim.2023.109408), [arXiv:2304.08055](https://arxiv.org/abs/2304.08055)。引用キー：`ManivelMiroRoig2024`。

**一次本文確認済み**：Theorem 1、§4.2、Proposition 30（arXiv v1）。一般の一定階数4の線型行列の分類に本稿の5次正方netの場合が含まれる。`net_geometry.tex` の `prop:constant-rank-four-net` は交代性を仮定せず、kernel/cokernelの線束、全twistの層コホモロジー、Hilbert関数 `(1,3,1)` のArtin Gorenstein環から自己完結した証明を与える。`det M≡0` と25個の四次minorの係数行列のrank15が古典netの有限認識となり、古典completionの一意性へ適用できる。既知の行列分類と、AS認識への具体的応用の新規性未確認とを区別する。ASが一定階数を強制することは証明していない。

### Beauville：線型行列式表示と acyclic な純一次元層

Arnaud Beauville, *Determinantal hypersurfaces*, Michigan Mathematical Journal **48** (2000), 39–64. DOI [10.1307/mmj/1030132707](https://doi.org/10.1307/mmj/1030132707). [arXiv:math/9910030](https://arxiv.org/abs/math/9910030), [著者 PDF](https://math.univ-cotedazur.fr/u/beauvill/pubs/det.pdf)。引用キー：`Beauville2000`。

**一次本文確認済み**：Theorem A、Propositions 1.2・1.11、§1.6、Propositions 3.1・3.3。ACM層の長さ一の分解、線型表示を与える消滅条件、層の射と分解の射の対応を使う。滑らかな平面次数 `d` の曲線 `C`、genus `g=(d−1)(d−2)/2` では、線型 `d×d` determinant表示は `deg L=g−1`, `H^0(C,L)=0` の線束を伴う。`d=5` なら `g=6`, `deg L=5` である。

`determinantal_sheaves.tex` の Proposition `prop:determinantal-acyclic-sheaf` は、この対応を平面五次の非被約・可約支持も含む形で記述する。非零determinantを持つ5次線型行列の左右基底変換groupoidは、`χ(F(t))=5t`, `H^0(F)=H^1(F)=0` を満たす純一次元層のgroupoidと同値である。分解は `0→O(-2)^5→O(-1)^5→F→0`。射の持上げは存在し、`Hom(O(-1),O(-2))=0` により一意となる。零次Fitting idealがdeterminantを回収するため、支持の冪零構造も保持する。

支持が被約ならFはrank1 torsion-free、滑らかなら `Pic^5(C)\Theta` の線束となる。転置は `Ext^1(F,O(-3))` に対応し、滑らかな場合は `K_C⊗L^(-1)` である。非被約支持でrank1局所自由を要求すると、二重直線を持つ対角行列の例を失う。この例とgroupoidの射の確認を本文に置いた。一般のACM・determinantal correspondenceは既知であり、V5の第一netと有限completionへの具体的な適用の先行性は未確認である。

同節 Proposition `prop:rank-four-net-kernel-degrees` は、generic rank4で定数左右kernelを持たない場合に `adj(M)=h u v^t` をprimitiveなkernelで分解する。`a=deg u`, `b=deg v` は正、`deg h=4−a−b` で、`(a,b)` は `(1,1),(1,2),(2,1),(1,3),(3,1),(2,2)` の六つとなる。これはUFD上の因数分解による直接証明で、Beauvilleから全境界の分類を引用するものではない。二次Frobenius locusでは以下のSchur性・半安定性を使い、generic rank3以下と(1,1)を排除した。残る五型の全軌道とAS completionの存在条件は未解決である。

### Kronecker半安定性と低階数行列空間

A. D. King, *Moduli of representations of finite dimensional algebras*, The Quarterly Journal of Mathematics **45** (1994), no.4, 515–530. DOI [10.1093/qmath/45.4.515](https://doi.org/10.1093/qmath/45.4.515)、[一次本文](https://www.math.uni-bielefeld.de/~sek/sem/stability/king.pdf)。引用キー：`King1994`。

**一次本文確認済み**：Definition 1.1、Theorem 3.1。本文の規約はθ(P)≥0であり、三矢・次元(5,5)ではθ(s,t)=t−sを使う。一般のbrickがこのθで半安定とは主張しない。`lem:five-five-brick-semistable` はこの次元でのEuler形式の非負性と非分裂性による直接証明である。arrow空間SL3を含むtensorの半安定性は別条件であり、`prop:kronecker-brick-arrow-unstable` が推論の障害を示す。

M. D. Atkinson, S. Lloyd, *Primitive spaces of matrices of bounded rank*, Journal of the Australian Mathematical Society, Series A **30** (1981), no.4, 473–482. DOI [10.1017/S144678870001795X](https://doi.org/10.1017/S144678870001795X)。引用キー：`AtkinsonLloyd1981`。

M. D. Atkinson, *Primitive spaces of matrices of bounded rank. II*, 同誌 **34** (1983), no.3, 306–315. DOI [10.1017/S1446788700023740](https://doi.org/10.1017/S1446788700023740)。引用キー：`Atkinson1983`。

**出版社の一次PDF確認済み**：1981 Theorem 1（pp.475–476）・Lemma 2、1983 Theorem A（pp.307–308）・§4とTheorem C（p.313）。基礎体の濃度が上限階数より大きいという仮定をC上で満たす。primitive core分解では上限階数がp+q+ρ(Y)となる。rank3 primitive spaceは、転置を許して4次元U上の交代双線型写像φから作るS(φ)である。primitive性でU→S(φ)が単射となり、coreの行列空間次元は4。三次元以下のnetの部分行列像には入らない。rank2 primitive coreは3×3交代行列全体、rank1非零primitive coreは存在しない。この既知分類を半安定5×5 netへ適用してgeneric rank≤3を排除した。

`prop:linear-kernel-net-block` と `cor:first-net-five-kernel-types` は線型kernelのKoszul syzygyによる直接証明。a=1なら3+2 blockとなり、hはquotient conicを割る。a=b=1なら定数shearで直和に分裂するためbrickではない。`prop:rank-drop-completion-singularity` はM_dropの特定のblockとKoszul flattening rank=10+rank[A,B]から、NがSchurでdetN≠0のcompletionの第二五次曲線に指定点で重複度≥2を強制する。全不存在には、以下の剛性から得る条件も必要となる。

`prop:scalar-quotient-two-orbits` は、商Q=ell I2の拡大を二変数二次式のpencilに同定する直接証明で、この枝のSchur第一netを二軌道に分類する。`prop:mdrop-rigid-determinant-four-types` はM_dropの明示stabilizerと相対剛性の微分から、非零detNを二直線の四重複度型へ絞る。いずれも既存文献から全completion分類を引用したものではない。

`linear_kernel_extensions.tex` は正則な2×2商の五型を左右・矢基底変換で尽くし、六次元のExt商と全安定化群作用を直接計算する。Jordan商の8軌道、分裂商の10軌道、非分裂二直線商の18型と2一変数族、smooth商の二元五次式表示を証明し、線型右核を持つSchur第一net全体を43型・3一変数族・1二変数族に分類する。smooth商のrank-drop schemeは五点divisorであり、cokerはI_Z(3)。二元形式・P1点配置・Kronecker拡大の一般理論は既知で、この具体的な5×5第一netへの全分類とAS候補への適用の先行性は未確認である。一般のnetのAS補完を分類したとはしない。

同節のblock階数式と拡大接空間の単射は直接の線型代数で証明する。
`smooth_quotient_completions.tex` ではrank一摂動の全r/s支持とCauchy型の全係数を処理し、
単純非零スペクトルの全枝でΨ_N≤24を証明した。接線正規化と双対conic因子の禁止を組み合わせ、
全ての被約な非零第二行列式を排除する。恒等零・非被約までの普遍排除ではない。
`cross_quotient_completions.tex` は(1,2)五型の全completionと六型全てのdetN=0枝を排除し、
残る一型でもN_u可逆の全Jordan型を処理する。これらは本文の被覆・変形の論証と厳密証明書による。
full support・rankΦ18・両Schurを満たす非二次Cauchy例も本文に保持する。
これらの具体的結果の新規性の最終確認は未了である。

`boundary_completions.tex` の `thm:mdrop-no-rigid-completion` はM_dropの全rigid Schur/AS completion不存在を示す。detN=0は原始核・一次syzygy・不変拡大の全分類、detN≠0はLie持上げ・Schur性からの可換半単純作用素・全重み付きJordan表示による。全成分を覆うGröbner包含と、rank18開集合でのΨの階数上界、rank19成分の全rank低下境界での定数可換射影を組み合わせる。有限計算は `check_rank_drop_completion.py` と `check_rank_drop_nonsingular.py`、後者の共有生成は `rank_drop_models.py` で再現する。これらの全点被覆は本文で証明し、数値標本を完全性の根拠にしない。この具体的境界定理の先行性は未確認であり、他の(1,2)型全体の排除を主張しない。

`thm:tangent-no-rigid-completion` は共通一次因子付きの第二軌道も、追加導分v∂uを用いて全排除する。第一netのLie恒等式から第二detをcv⁵へ限定して非零の場合を除き、零の場合はM_dropの原始核分類へ追加不変性を課す。一次核の二商型、二次核span4の自己準同型、span5の二超平面で尽くす。`thm:scalar-quotient-no-rigid-completion` はこれとM_dropの結果を合わせ、scalar商を持つ線型核型の全AS completionを排除する。有限恒等式は `check_scalar_quotient_completion.py`。一般の線型核型または非scalarな商まで排除したものではなく、この具体的結果の先行性は未確認である。

`thm:cycle-no-rigid-completion` は具体的な基点付き交代net M_cycの全rigid Schur/AS completionを排除する。非零detの排除、不変primitive kernel、一次syzygy、六次元拡大空間の作用表により全候補を四つに尽くし、厳密な階数計算で除く。一般の基点付き(2,2)型全体の排除ではなく、この軌道の定理である。`check_cycle_completion.py` に有限恒等式を収録する。この具体的境界定理と二軌道分類の新規性は未確認。

`serre_corner_reduction.tex` の四次overlapとnet自己準同型、両末端の自己Ext、下三角六cornerの三次欠損は、有限Frobenius pairingとKoszul複体による本文の直接比較である。個々の標本の階数だけから一般命題を推定していない。以上の具体的適用と境界排除の新規性は未確認である。

従って一般の net の大域的な同型類では、determinant が線束を忘れる。AS locus に制限した場合にどの情報が残るかは別途証明を要する。今回の determinant 微分の同型から、全 AS 代数が quintic 一つで大域分類されるとは結論しない。

### 第一netの局所座標の位置付け

`relation_net.tex` の Proposition `prop:net-determinant-coordinate` は、古典の交代行列 `M_0` における `adj(M_0)=64 q q^t` と `Sym² span(q) ≃ C[z_0,z_1,z_2]_4` から、determinant 微分の全射性を証明する。核は54次元の net の基底変換軌道接空間であり、任意の線型横断 slice 上では形式座標を与える。Proposition `prop:tensor-net-tangent` は tensor の21次元接空間商との同型を有理数計算で検証する。

`scripts/check_relation_net.py` はquartic積の階数15、det微分の階数21、net gaugeの階数54、tensor sliceからquinticsへの階数21を厳密計算する再現資産である。現在の実行状況は [再現手順](../docs/reproduction.md) に記す。全射性には本文の単項式による証明もある。これらの局所結果の先行性は未確認であり、Beauvilleのsmooth determinant locusの大域分類と、恒等的にdeterminantが零となる古典点での局所座標を混同しない。

### 二つの net による全標準型の有限還元

`global_recognition.tex` の Theorem `thm:global-pair-classification` は、五次元関係空間 `R⊂V0⊗V1` と十次元関係空間 `S⊂V1⊗V2`、七次元overlap `K=(R⊗V2)∩(V0⊗S)` から第四因子を `K*` として復元する。Bondal–PolishchukのFrobenius対応およびELO III Definition 8.5・Theorem 8.13のmutationによるhelix再構成が一般原理である。標準型AS代数の添字付き同型類は、四頂点threadの頂点を保つ同型類で決まる。strict自己同型groupoid全体を同一視する主張ではない。

二つの `5×5` netを `M,N` と書くと、25次正方行列 `Φ=Σ M_j⊗N_j` のexact rank18がoverlap条件になる。150係数の有限incidence、支持の開条件、有限次数のquadraticity判定へ還元するが、任意のincidence点の全次数Koszul性やNoetherian性は残る。古典点とJordanian点ではcompletion方向のkernelが25次元のframe方向だけであることを厳密計算し、形式的なcompletionの一意性と、Jordanianの104次元開軌道を示す。この具体的な有限表示・消去の先行性は未確認である。

### Vallès：Bezoutian と Poncelet 五次曲線

Jean Vallès, *A vector bundle proof of Poncelet's closure theorem*, Expositiones Mathematicae **30** (2012), no. 4, 399–405. DOI [10.1016/j.exmath.2012.08.009](https://doi.org/10.1016/j.exmath.2012.08.009), [arXiv:1202.0002](https://arxiv.org/abs/1202.0002)。引用キー：`Valles2012Poncelet`。

**一次本文確認済み**：§2のSchwarzenberger束とPoncelet曲線、Theorem 3.1のDarboux定理。二元六次形式のpencilのBezoutianは、一般の六点fiberで対応する六本の接線の交点を通る五次式になる。本稿ではこの既知対応を新規としない。`determinant_geometry.tex` はASのdet微分とBezout写像の差 `1−ΔL/24` を21×21の厳密行列で決める。同じ固定conicについて、補正しないdet五次式のB逆像が階数4になる例も与える。一般の曲線の大域分類や全次数量子化の公式をこの一次比較から推論しない。

### Purbhoo：Wronski写像とSchubert重複度

Kevin Purbhoo, *Jeu de taquin and a monodromy problem for Wronskians of polynomials*, Advances in Mathematics **224** (2010), no. 3, 827–862. DOI [10.1016/j.aim.2009.12.013](https://doi.org/10.1016/j.aim.2009.12.013), [arXiv:0902.1321](https://arxiv.org/abs/0902.1321)。引用キー：`Purbhoo2010`。

**一次本文確認済み**：Theorem 1.1、Proposition 2.1、Theorem 2.5、Corollary 2.6。Wronski写像の有限性、tableauによる次数、指定根に対するSchubert条件と重複度を用いる。`Gr(2,7)→P(F10)` の有限平坦次数42は既知であり、新規結果ではない。

`wronski_geometry.tex` では錐の座標環を `S⊕S(-1)^10⊕S(-2)^20⊕S(-3)^10⊕S(-4)`、`S=Sym(F10*)` として有限自由に記述する。vanishing sequenceから不安定条件を求め、半古典Grassmann nullconeの被約成分は型 `(1,6),(2,5),(3,4)` の三つ、各affine次元6となる。固定点での六重根条件のcycle重複度は `(5,9,5)`。一般の `ℓ^6h4` のfiberでは、各型の幾何学的な点の数が `(1,3,2)`、各点の局所長さが `(5,9,5)` で、総長さは42である。「一般」は六重根stratum内の稠密開集合を意味し、単に `h4` がsquare-freeである全点の主張ではない。

これはPoisson pencilの幾何である。`equivariant_germ.tex` は別途、hull同型の同変化と商が一点の場合の自動代数化を証明し、**全Jacobi nullcone**を用いて実際の古典tensor GIT fiberを付随束として同定した。pointed形式分類だけからこの結論を得るのではない。Wronski零fiberの長さ42、指定六重根の重複度 `(5,9,5)`、自然Jacobi環のnilradicalの長さ385は異なる情報であり、どれもそのまま古典GIT fiberのscheme重複度を与えない。

## 7. Jordanian 族の既知公式と本稿での適用

Anthony Giaquinto, James J. Zhang, *Bialgebra actions, twists, and universal deformation formulas*, Journal of Pure and Applied Algebra **128** (1998), no. 2, 133–151. DOI [10.1016/S0022-4049(97)00041-8](https://doi.org/10.1016/S0022-4049(97)00041-8). [arXiv:hep-th/9411140](https://arxiv.org/abs/hep-th/9411140), [PDF](https://arxiv.org/pdf/hep-th/9411140)。引用キー：`GiaquintoZhang1998`。

**一次本文確認済み**：arXiv 版 Theorem 1.3、Theorem 2.6 と直後の `n=2` の場合（pp. 15–16）。`[H,E]=E` の二次元可解 Lie 代数について、rising factorial を用いる quasi-exponential formula が得られる。本稿の符号は `t -> −t` に対応する。この公式そのものは既知である。

`jordanian.tex` は標準 helix の SL2 線型化に適用し、各 Hom 上の `E` の冪零性から積を有限和とする。結合律は Vandermonde 恒等式で直接確認する。Theorem `thm:jordanian-as-family` は `H=h/2`、filtration `4deg−Hwt` の随伴次数付き代数が古典モデルとなることを使い、全複素繊維の AS `(4,4)`、Koszul、左右 noetherian 性を証明する。Proposition `prop:jordanian-class` の KS 類は `−H∧E≠0` で Aff 成分に属する。Theorem `thm:jordanian-two-classes` は第一netのdetで添字付き同型類を判定する。無標識qgr・導来圏も、別証明 `cor:jordanian-tails-nonclassical` のHH比較で古典V5と非同値と判定した。この V5 への適用と正則性の明示化の先行性は未確認である。

`jordanian_completion.tex` は既知twistを相対的に逆向きへ用い、古典・非零Jordanianの第一netを持つ全rigid Schur completionの一意性を証明する。加群に初めから同変性を仮定せず、作用を持ち上げ、普通のSchur性とExt1剛性を保つことを示す。Artin持上げに固定Jordan型や固定冪零指数を課していない。有限gateはrank `(49,26)` であり、既知の第一netの全パラメーターに沿うcandidate schemeは `A1×PGL5` となる。twist公式自体は既知で、このcompletion分類への適用の先行性は未確認。

### 実際のHochschild次元と形式剛性

主稿 `jordanian_invariants.tex` は、Aff方向の一次微分階数 `(2,19)` を明示transvectantから直接証明し、有限自由relative Hochschild複体を単位を保って消去する。generic fiberの階数和によりHH次元 `(1,1,0,4)` が強制され、Cartan scalingにより実際の非零複素fiberへ移る。全形式quantization写像やその高次Poisson曲線の明示には依存しない。これとELOのtiltingを使って、無標識のqgrおよび導来圏も古典V5とは非同値と判定する。一般の無標識分類は未完成。この具体的な族とHH計算の先行性は未確認。

非零Jordanian点でも、飽和性・通常のtails商・ELOのgeometric helixとcompact生成からDDLのTheorems4.5/5.15を再適用できる。`cor:jordanian-as-rigidity` は有限threadのHH2=0を、indexed AS変形とGrothendieck tails圏のAbel変形の形式剛性へ移す。HH1=1の自己同型は残る。

### Luna と Kempf–Ness：半安定な軌道境界

Domingo Luna, *Slices étales*, in *Sur les groupes algébriques*, Bulletin de la Société mathématique de France. Mémoire **33** (1973), 81–105. DOI [10.24033/msmf.110](https://doi.org/10.24033/msmf.110), [一次PDF](https://www.numdam.org/item/10.24033/msmf.110.pdf)。引用キー：`Luna1973Slices`。

**一次本文確認済み**：§I.1のaffine quotient・不変式の有限生成・各fiberの唯一の閉軌道、§III.1のstrong étale sliceとCorollaire 2（pp.98–99）。同系は対象を明示的に「非被約でもよい」とし、商が連結零次元の場合に全体を `G×^H Y` と書く。Jordanian軌道閉包への適用に加え、`equivariant_germ.tex` ではstrong étaleな商のCartesian正方形を古典商の点へ引き戻し、**schemeとして全fiber**を `G_s×^H Y_0` とする。古典閉軌道を含む飽和開近傍がその商fiber全体を含むことを確認しており、形式sliceを無条件に大域sliceへ置き換えていない。

Ivan V. Losev, *The Kempf–Ness theorem and invariant theory*, preprint (2006), [arXiv:math/0605756](https://arxiv.org/abs/math/0605756)。引用キー：`Losev2006KempfNess`。

**一次本文確認済み**：Theorem 4（Kempf–Nessの閉軌道判定）と§2の証明、Theorem 1（Matsushima判定）。本稿は古典tensorの各部分contractionがscalarとなることからmoment map零を確認する。横断曲面の正規性・Hartogs延長と一次元SL2安定化群の分類からconic錐を同定する。原Kempf–Ness論文の本文を直接確認したとの主張はせず、ここでは証明があるLosevを引用する。GL閉包の不安定部分の全AS分類は未解決である。`serre_obstruction.tex` はその内部のfull incidence非AS点を一つ明示するが、同点は二次Frobenius条件も失うため、二次Frobenius locus内の反例ではない。

同節 `cor:classical-git-fiber-as` はLuna §I.1の唯一の閉軌道と不変式の有限生成を別に使う。`Gs=SL5×SL3×SL5×SL7` の古典商fiberと閉rank locusの交わりの**全複素点**が左右Noetherian ASとなる。軌道閉包の古典点の局所環へ局所AS定理を適用し、generic orbit pointを元の点へ移すために有限型orbit mapのfiberの閉点を取り、**有限**体拡大を用いる。有限中央拡大でのNoetherian性と忠実な体拡大による降下を区別し、任意の無限体拡大によるNoetherian性の保存を無条件に使わない。

有限生成不変式の等式は十分条件を与えるが、その生成系はまだ具体的に計算していない。中心の作用から非定数斉次不変式の次数は105の倍数である。`equivariant_germ.tex` はさらに、この固定fiberの被約成分を次元 `107,107,107,103` の四つと決め、添字付き同型類を古典型・非零Jordanian型と九つの族に分類する。根拠となる同変化・自動代数化・GL軌道との比較は下記§10に記す。これは古典商fiberの分類であり、他の商fiberや全AS locusの分類ではない。

## 8. AS 型の thread・tails・completion と高次 preprojective 代数

Efimov–Lunts–Orlov, *Deformation theory of objects in homotopy and derived categories III: abelian categories*, Advances in Mathematics **226** (2011), no.5,3857–3911, DOI [10.1016/j.aim.2010.11.003](https://doi.org/10.1016/j.aim.2010.11.003), [arXiv:math/0702840v3](https://arxiv.org/abs/math/0702840) を一次本文で確認した。

- §6の正の向き・反変module・torsion方向は本稿と一致。二次双対は添字方向だけを合わせる。
- Proposition6.7：Koszulかつ有限大域次元の下でGorenstein、co-Koszul、Frobenius dualは同値。
- Definition8.12：Koszul・co-Koszul・大域次元nがgeometric Z-algebra of period n。
- Theorem8.14、Proposition8.21：標準tailsの連続n項はfull strongで、自己準同型代数は有限thread。導来同値はdg bimoduleで構成される。
- Remark8.23：coherentならPerf(QMod A)=D^b(qmod A)。本稿はnoetherianなのでcoherent、有限生成torsionは有限次元、qmod=qgrとなる。

主稿 `tails.tex` はこの一般定理を全ての標準型 `A_5^noeth` へ適用する。
ASのExt^0,1消滅から `Aij=Hom_qgr(Ei,Ej)` の飽和性も直接証明し、標準tailsを保つ圏同値とindexed同型の存在を同値にした。無標識分類全体の完成は意味しない。

### 固定第一関係の completion と古典型の認識

`completion_classification.tex` ではELOのDefinition 8.5とTheorem 8.13からgeometric helixを得て、射影三角形 `P→E3→E_{−1}[3]` により三対象への接合加群Mの自己Ext次元 `(1,0,23)` を計算する。Noetherian性は仮定しない。表現schemeの開軌道として固定第一関係のAS completionの有限性を導く。古典第一関係では剛性とbrick条件からSL2作用を持ち上げ、全ての五次元表現候補を調べて一意性を示す。これらの具体的帰結の先行性は未確認。

`jordanian_completion.tex` の `prop:classical-rigid-schur-completion` と `thm:jordanian-net-unique-completion` はAS性を仮定しないrigid Schur completionまで一意性を拡張する。`serre_obstruction.tex` の `prop:terminal-serre-completion-ext` は任意の第一netで `Ext_B^1(I3,E3)=End_C(M)/C`、`Ext_B^2(I3,E3)=Ext_C^1(M,M)` を与える。このcornerの複体は `1→25→50→49` で、rigid Schur条件はrank `(1,24,26)` と同値である。従って**古典・非零Jordanian第一netの二つのfiberでは**、この小さい有限rank条件、第一Serre条件U1、AS性が同値となる。一般の第一netでの十分性は未解決である。

### Stacks Project：全第一net上の有限候補空間

The Stacks Project Authors, *The Stacks Project*。引用キー：`StacksProject`。**一次本文確認済み**：[Tag 06PH](https://stacks.math.columbia.edu/tag/06PH)（平坦かつ局所有限表示の群の自由作用の商とtorsor）、[Tag 0ACZ](https://stacks.math.columbia.edu/tag/0ACZ)（generic fiberが有限な有限型quasi-separated射のgeneric point近傍での有限性）、[Tag 06LU](https://stacks.math.columbia.edu/tag/06LU)（平坦・局所有限表示・unramifiedからétale）。

`finite_candidate_space.tex` の Theorem `thm:universal-finite-candidates` は、`X=Gr(5,V_0⊗V_1)` 上のoverlap7かつrigid Schur条件 `rank Θ=49`, `rank Ψ=26` を満たすWを置く。Θのkernelを任意の基底上でscalar一本と決めて `PGL(V_2)` のschemeとして自由な作用を確認し、06PHにより商代数空間 `C=W/PGL(V_2)` を得る。`C→X` は有限型quasi-separated、quasi-finiteかつunramifiedであり、全AS completionを含む。Proposition `prop:all-candidates-twenty-three-equations` は、各点を50次元net chartのétale近傍における23式で表示する。式をregular sequenceとは主張せず、非被約な古典hullも保持する。

Corollary `cor:candidate-finite-etale-strata` は、0ACZ、generic flatness、06LUとNoetherian帰納法から、Xの**被約**局所閉集合による有限層別の上でCを有限étaleとする。従って候補数はconstructibleで一様有界であり、AS completion数にも一様上界が存在する。層別と被覆次数の具体的列挙、数値上界は未計算である。quasi-finite射をZariski主定理だけで大域的な有限射とはしない。また、被約層別への引戻しは元の候補空間の冪零構造を復元しない。

Proposition `prop:fixed-net-serre-termination` は、固定Rの有限候補集合上で全Serre条件の共通部分がある有限段階で安定することを示す。段数 `m(R)` の有効な求め方、Rに一様な段数、Noetherian性の有限認識は得ていない。候補数の一様上界は、最後の候補が除外される反復番号の上界ではない。商・generic finite・étale化の一般理論は既知であり、V5候補空間への適用と23式による表示の先行性は未確認である。

### Herschend–Iyama–Oppermann：3-RI と Calabi–Yau 認識

Martin Herschend, Osamu Iyama, Steffen Oppermann, *n-representation infinite algebras*, Advances in Mathematics **252** (2014), 292–342. DOI [10.1016/j.aim.2013.09.023](https://doi.org/10.1016/j.aim.2013.09.023), [arXiv:1205.1272](https://arxiv.org/abs/1205.1272)。引用キー：`HerschendIyamaOppermann2014`。

**一次本文確認済み**：Proposition 2.6、Definition 2.7、Propositions 2.9・3.3、Theorem 3.4、§4.2、Definition 4.33、Theorem 4.35（番号はpreprint）。perfect field上のn-representation-infinite代数と、Gorenstein parameter1のgraded bimodule(n+1)-Calabi–Yau代数の対応。本稿ではC上でn=3、threadのglobal dimension3を確認して適用する。parameter1はpreprojectiveのtensor grading、AS parameter4は全矢を一次とするtotal gradingに対する値である。Noetherian性はこの一般対応の結論に含めない。正の数値rankベクトルから3-RFを排除し、dichotomyを適用するとAS性は3-hereditaryにも同値となるが、この条件も全Serre反復を含む。

### Grant–Iyama と Grant：二次表示、Koszul 性、higher zigzag

Joseph Grant, Osamu Iyama, *Higher preprojective algebras, Koszul algebras, and superpotentials*, Compositio Mathematica **156** (2020), no. 12, 2588–2627. DOI [10.1112/S0010437X20007538](https://doi.org/10.1112/S0010437X20007538), [arXiv:1902.07878v3](https://arxiv.org/abs/1902.07878v3)。引用キー：`GrantIyama2020`。

**一次本文確認済み**：Theorem 2.7のKoszul bimodule resolution、Proposition 3.12のpreprojective二次表示、Theorem 4.21(a)のd-RIの場合のKoszul性、Definition 5.1の符号付きtrivial extension、Theorem 5.2の二次双対との比較。5.2(b)(c)のsocle条件は一般には自動でない。本稿ではincidenceの支持条件から `soc_{E^e}(E)=E3` を確認して適用し、次数符号はinner automorphismにより消す。

Joseph Grant, *Higher zigzag algebras*, Documenta Mathematica **24** (2019), 749–814. DOI [10.25537/dm.2019v24.749-814](https://doi.org/10.25537/dm.2019v24.749-814), [arXiv:1711.00794v3](https://arxiv.org/abs/1711.00794v3)。引用キー：`Grant2019Zigzag`。Koszul双対のtwisted trivial extensionとしての一般構成を参照する。比較の定理と符号規約の直接の入力は上記Grant–Iyamaである。

`as_recognition.tex` では、39次元threadの3-RI性、78次元higher zigzag代数のKoszul性、標準AS性の同値を具体化する。最初のinverse Serre複体の項次元 `(179,1608,3230,2898)` と階数条件 `(179,1429,1801)` を明示し、全反復を有限行列の可算個の開条件として表す。上記の二つの既知fiberでは第一回が十分であり、一般の固定第一netでは有限候補空間から有限停止の存在が従う。ただし有効な停止番号や一様上界は得ていない。別に、標準数値型では二次PBW基底が存在しないことを単語の有限計数から直接証明する。一般のKoszul性とPBW性を同一視せず、高次Gröbner・別filtrationは残す。この具体的障害の先行性は未確認。

`prop:quadratic-frobenius-nonkoszul-boundary` は、このV5数値型で全巡回の二次条件を満たす78次元Frobenius代数が非Koszulになり得ることを有理数の明示例で示す。一般に二次性がKoszul性を含意しないという既知の事実と、この特定の数値型・全支持条件を満たす例の構成を区別する。非Koszul性は本文の双対・AS認識と有限Serre非消滅による。Grant–Iyamaの一般結果にV5のこの例そのものが載っているとは主張しない。例の新規性は未確認。

`lem:cut-koszul-serre-corners` と `prop:diagonal-serre-distributivity` は、Frobenius pairingによる周期境界を跨ぐ複体の表示と、三部分空間の和・交差の直接証明である。全対角のExt0/1消滅、Ext2と四次分配欠損の同定、四次Hilbert基準値(23,83,183,23)を与える。全U1または全Koszul性を四次数値だけで認識する結果ではない。

## 9. 局所 AS 族・有限 jet 近似・実際の複素繊維

### Artin：有限 jet を保つ代数的近似

Michael F. Artin, *Algebraic approximation of structures over complete local rings*, Publications Mathématiques de l’IHÉS **36** (1969), 23–58. DOI [10.1007/BF02684596](https://doi.org/10.1007/BF02684596), [一次本文PDF](https://www.numdam.org/item/PMIHES_1969__36__23_0.pdf)。引用キー：`Artin1969Approximation`。

**一次本文確認済み**：Theorem 1.10、印刷pp.25–26。体またはexcellent DVR上の有限型代数のhenselizationについて、有限多項式方程式の完備環内の解を、任意に指定した有限次数まで一致させてhenselization内の解で近似する。本稿は `k[t]_(t)` のhenselizationに適用する。[Stacks Project, Theorem 16.13.2, tag 07QX](https://stacks.math.columbia.edu/tag/07QX) のpointed étale版も照合した。

`grassmann_construction.tex` の Theorem `thm:algebraic-curve-approximation` は、tensorのrank minorと可逆minorの逆元を表す有限方程式に適用し、smooth pointed curve上へ有限jetを保って降下する。一般繊維の係数は代数関数である。元の形式級数全体と同型な代数化を得る定理ではなく、近似曲線はjetの長さに依存し得る。

### 本稿の局所 AS・Noetherian 性の証明

同節 Theorem `thm:local-noetherian-as` は、古典を特殊繊維とする任意のNoetherian局所基底上で全成分のflatness、相対Koszul・AS条件、左右Noetherian性を証明する。有限自由bar複体の単位成分の除去はArtin性を必要としない。Noetherian性には基底の完備化、`gr_m A=A_cl⊗gr_m R`、固定した正次数ごとの逐次持上げと忠実平坦降下を使う。四周期の折り畳みの古典モデルは中心的section ring上有限である。従って古典点の全一般化、特に古典を含む各成分の関数体上で実際のAS代数が得られる。

ここで成分ごとの完備性と代数全体の無限積への完備化を区別する。相対AS条件を基底を含めた絶対大域次元4とも同一視しない。この局所環上の証明だけでは、有限型空間の一つの開近傍で全閉点がASとなることは従わない。

### Rogalski：安定 Noetherian 性と非常に一般の複素点

Daniel Rogalski, *Stably Noetherian Algebras of Polynomial Growth*, Algebras and Representation Theory **24** (2021), 519–540. DOI [10.1007/s10468-020-09958-w](https://doi.org/10.1007/s10468-020-09958-w), [arXiv:1810.05769](https://arxiv.org/abs/1810.05769), [一次本文PDF](https://arxiv.org/pdf/1810.05769)。引用キー：`Rogalski2021Stable`。

**一次本文確認済み**：Theorem 6.3、arXiv印刷pp.22–23（IntroductionのTheorem 1.6）。locally finiteなN-graded right Noetherian代数がhomologically smoothならば、任意の体拡大後もright Noetherianである。次数零部分が体である仮定はない。左側には反対代数を使う。本稿の折り畳みは次数零が `k^4` で分離的、長さ4の両側Koszul解消が有限生成射影bimodule resolutionを与えるため適用できる。

`algebraic_components.tex` の Lemma `lem:stable-noetherian-standard` でこの適用を証明し、Theorem `thm:very-general-as` では可算な代数閉部分体へモデルを降下する。その体上の真の閉部分集合を除いた複素点は関数体のCへの埋込みを与えるため、**古典点を通る各成分のvery generalな複素点が実際のNoetherian AS代数になる**。形式tensorの全係数も可算個なので、任意のPoisson方向の指定有限jetを保つ曲線に同じ議論を適用できる。formality自体が先に選んだ小さい体上で定義されるとは仮定していない。

Stable Noetherianは任意の**体**拡大についての性質であり、任意の可換Noetherian基底への拡大を扱うstrongly Noetherianとは区別する。非常に一般とは可算個の真の閉集合を除く意味であり、共通の有限型Zariski開集合上の全繊維のAS性は未証明である。

## 10. 古典点の変形・古典 GIT fiber・一般の代数成分

### Schlessinger：hull の一意性

Michael Schlessinger, *Functors of Artin rings*, Transactions of the American Mathematical Society **130** (1968), no.2, 208–222. DOI [10.1090/S0002-9947-1968-0217093-3](https://doi.org/10.1090/S0002-9947-1968-0217093-3), [原論文PDFの大学ミラー](https://math.uchicago.edu/~amathew/schlessingerdef.pdf)。引用キー：`Schlessinger1968`。

**一次本文確認済み**：Definition 2.7とProposition 2.9、印刷pp.211–212。局所Artin環上の同型類関手に対し、形式的に滑らかで接空間同型を与える二つのhullは非標準的に同型である。本稿はtensorの軌道方向102次元を形式的に分離し、横断部分がhullであることを確認してから、Jacobi hullとの一意性を適用する。普遍変形環の存在や同型の標準性を主張するための引用ではない。

### Rim：同変形式比較と商が一点の場合の代数化

Dock S. Rim, *Equivariant G-structure on versal deformations*, Transactions of the American Mathematical Society **257** (1980), no.1, 217–226. DOI [10.1090/S0002-9947-1980-0549162-8](https://doi.org/10.1090/S0002-9947-1980-0549162-8), [一次本文のscan](https://scispace.com/pdf/equivariant-g-structure-on-versal-deformations-3i8iymesgm.pdf)。引用キー：`Rim1980`。

**一次本文確認済み**：§2、特にpp.224–225の存在・一意性と同変同型を補正する1-cocycleの議論。線型還元性による有理群コホモロジーの消滅を使う一般的方法は既知である。AMSサイトからのPDF取得には成功せず、論文本文そのもののscanを確認した。

`equivariant_germ.tex` の Lemma `lem:formal-reductive-conjugacy` は、同じ接空間作用を持つ二つの還元群作用を、一次で恒等な完備局所環の自己同型で共役する形を直接証明する。各jetで実際に持ち上がる自己同型の像を用い、Rimの1-cocycle補正を反復する。これにより、Schlessingerの非標準的なhull同型をHKR接空間同定を保ったまま同変化する。非被約環も対象である。古典点の全安定化群は `H=PGL_2×μ_5` で、μ5はambient tensor空間にも自明に作用する。

同節 Lemma `lem:quotient-point-formal-algebraization` は、有限型有理L代数A、線型還元群L、`A^L=C`、L固定閉点mという仮定の下で `A=(Â_m)_{lf}` を証明する。単射性には商fiberの唯一の閉軌道、各有限次元表現のcovariantの有限次元性にはHilbert有限生成を用いる。不変式の完全性と有限次元降鎖により、完備環のL局所有限部分からAを回収する。従って同変な完備局所環同型は一意に**全affine scheme**の同型へ代数化する。被約性とLの連結性は不要である。この補題の独立した先行性は未確認であり、指定した任意の全形式族を代数化する定理とは区別する。

不変式と完備化の比較は、Rees環の不変式の有限生成によって二つのideal進位相が同値であることから本文で証明する。Lunaのstrong étale sliceを古典商fiberへ制限し、上の自動代数化を適用すると、Theorem `thm:classical-git-fiber-algebraic` の非標準的なscheme同型 `F_cl≃G_s×^H N_J` を得る。ここで `N_J` は**自然な非被約Jacobi schemeのnullcone**である。商stackでは自明なμ5も保持し、被約化によって消さない。

Theorem `thm:classical-git-fiber-four-components` によりF_clの被約成分は `107,107,107,103` 次元の四つで、その全複素点がNoetherian ASである。Corollary `cor:classical-fiber-indexed-classification` は、古典商の値を保つscalarが正確にμ105でありG_sの中心へ吸収できることから、固定fiber内のGL軌道とG_s軌道を一致させる。Theorem `thm:classical-fiber-normal-forms` は、唯一の不安定点を固定した六次pencilのmonic row reduction・translation・torus正規化により、古典型一つ、非零Jordanian型一つ、Grassmann型の九つの族を列挙する。九つは `A³` 三族、`A²/μ2` 二族、`A¹/μ3` 二族、各一点からなる二つの型である。異なる族の閉包は境界で交わり得る。これは添字付き同型類の集合の分類であり、全自己同型groupoidや無標識圏の分類を主張しない。付随束同型のtensor係数による明示式、nullconeのscheme重複度、他の商fiberの分類は未解決である。

Rimの同変変形論、Lunaのslice、Hilbert有限生成と線型還元性は既知の入力である。V5の全安定化群の決定、自然Jacobi schemeとの同変比較、全古典fiberへの適用、四成分と九族の具体的分類の新規性は未確認である。

### 実際の代数成分と一般 Grassmann 型の HH

`algebraic_components.tex` の Proposition `prop:classical-formal-product` は `Ohat_(D,wcl)≃Rhat_J[[u_1,…,u_102]]` を得る。被約形式成分の次元11/2とexcellent性から、古典を通る実際の被約代数成分は正確に二つ、次元113/104となる。全tensor空間の成分を列挙したものではない。小さい成分は非零Jordanianの104次元開軌道の閉包であり、大きい成分の一般軌道は105次元、その余次元は8である。

Proposition `prop:generic-grassmann-hh` は、very generalな実際のGrassmann型複素AS点で `HH=(1,0,8,13)` と滑らかな8次元miniversal baseを証明する。根拠は自然Jacobi射影スキームの被約性、実際の成分の滑らかさ、AS点へのArtin・DDL比較の再適用である。一次Poisson cohomologyの数値一致だけから量子化後のHHを推定していない。四頂点の相対Hochschild複体は長さ3、各項の次元 `(4,233,750,525)` とEuler標数−4を持つ。ELOのtiltingとKellerの不変性により、この一般型は古典 `(1,3,21,23)` とJordanian `(1,1,0,4)` の両方から無標識導来圏として区別される。

Artin近似、Rogalskiの定理、Schlessingerのhull一意性、ELO・DDL・Kellerの一般理論は既知である。本稿の局所Noetherian論証、標準V5型への適用、成分・HH・具体的netとJacobi構造の帰結の先行性は未確認である。

局所族定理は `thm:local-as-at-any-regular-point` として任意の標準Koszul–AS特殊点へ拡張した。二次Frobenius族の完全pairing、次数ごとのbar複体、四周期foldと中心的基底変換を使う。Noetherian性は特殊点に同仮定を置く。`prop:as-orbit-generization-as` はこの局所族を軌道閉包の局所環へ適用し、Luna §I.1の唯一閉軌道性と合わせて `cor:as-closed-orbit-fiber-as` を得る。全ASのG_s半安定性やAS性の特殊化はこの結果に含まれない。

## 11. Quintic del Pezzo曲面とambient拡大

### Xie：Grassmann表示と双対の滑らかさ判定

Fei Xie, *Derived categories of quintic del Pezzo fibrations*, Selecta Mathematica (N.S.) **27** (2021), article 4, 32 pp. DOI [10.1007/s00029-020-00615-0](https://doi.org/10.1007/s00029-020-00615-0)。引用キー：`Xie2021`。

出版社本文のLemma 4.4(i)（p.13）、§7.2.1（p.21）、Theorem 7.12（p.26）を確認した。標準rank2束の一意性、大域生成・det=-K・h0=5によるGrassmann表示、normal bundleによる表示との一致を使う。固定表示の拡大のP3と抽象的pairのモジュライを同一視する定理としては使わない。

Fei Xie, *Nodal quintic del Pezzo threefolds and their derived categories*, Mathematische Zeitschrift **304** (2023), article 48, 28 pp. DOI [10.1007/s00209-023-03311-9](https://doi.org/10.1007/s00209-023-03311-9)。引用キー：`Xie2023`。

出版社本文§3、Definition 3.1直後の項目(1)（p.14）を確認した。smoothなV5であることは双対の平面がGr(2,V*)を避けることと同値。本稿では固定した滑らかなSの双対切断が横断的五点となることと合わせ、P3の五超平面の補集合を得る。接空間と次元による直接証明を主稿に置いた。

### Bauer–Catanese：次数五曲面の有限自己同型群

Ingrid Bauer, Fabrizio Catanese, *S5-equivariant syzygies for the Del Pezzo surface of degree 5*, Rendiconti del Circolo Matematico di Palermo Series 2 **70** (2021), 97–120. DOI [10.1007/s12215-020-00483-9](https://doi.org/10.1007/s12215-020-00483-9)。引用キー：`BauerCatanese2021`。

§2で一般位置四点のblowupとAut(S)=S5を確認した。本文のPoisson制限同型ではH0(T_S)=0だけを必要とし、四つの例外曲線の収縮による直接証明も付けた。H0(Ω_X¹(H))の消滅、log双ベクトル場の制限同型、Jacobi locusの線型性は本稿の直接証明であり、これら具体的主張の先行性は未確認。

### Calaque–Halbout：対数的な量子化の根拠

書誌と定理・仮定の照合は [formality_sources.md](formality_sources.md) §7を正本とする。一般Lie algebroidのformality、weak descent、H²(O)=0のstrictificationを既知定理として使い、I_Sの保存・可逆性と六変数普遍商の形式逆写像を主稿で証明する。

### Evens–Lu–Weinstein：modular接続とその平方根

Sam Evens, Jiang-Hua Lu, Alan Weinstein, *Transverse measures, the modular class and a cohomology pairing for Lie algebroids*, The Quarterly Journal of Mathematics **50** (1999), no. 200, 417–436. DOI [10.1093/qjmath/50.200.417](https://doi.org/10.1093/qjmath/50.200.417), [arXiv:dg-ga/9610008](https://arxiv.org/abs/dg-ga/9610008)。引用キー：`EvensLuWeinstein1999`。

arXiv本文§4のProposition 4.3とTheorem 4.4を確認した。標準束のPoisson表現と平方根に対する既知の構成を使う。本稿では発散の導分性・Poisson性・基底変更を直接計算し、H²=-K_Xの半modular接続でpencilの両切断がcentralとなることを示す。これは切断環のPoisson括弧の結果であり、中心的量子切断の全次数持上げをこの一般文献から結論しない。

### Rogalski–Sierra–Stafford、Rains：曲面のcentral extensionとの比較

Daniel Rogalski, Susan J. Sierra, J. Toby Stafford, *Noncommutative blowups of elliptic algebras*, Algebras and Representation Theory **18** (2015), no. 2, 491–529. DOI [10.1007/s10468-014-9506-7](https://doi.org/10.1007/s10468-014-9506-7), [arXiv:1308.2216](https://arxiv.org/abs/1308.2216)。引用キー：`RSS2015`。

arXiv v2 Theorem 1.1（p.2）=Theorem 5.3（p.17）を確認した。次数μのelliptic algebraと、楕円曲線上の有効因子d、deg d<μから次数μ−deg dのblowupを得る。regular central gの次数は1、T/gTは楕円曲線のtwisted homogeneous coordinate ring、自己同型τは無限位数という仮定を保つ。Sklyanin第三Veroneseのμ=9とdeg d=4からdegree5例を得るが、この中央元商は曲線であり、三様体から曲面への切断ではない。

Eric M. Rains, *Filtered deformations of elliptic algebras*, [arXiv:2107.13540](https://arxiv.org/abs/2107.13540), v2 (17 February 2022)。引用キー：`Rains2021`。v2 Proposition 5.1（p.36）を確認した。nc elliptic del Pezzo (X,Q)、torsion-free M、Ext¹(M,M)=Ext²(M,M)=0、Q上の傾きが長さQ²の半開区間という仮定の下で、homogeneous endomorphism algebraにregular central元を得る。ここでも商はQ上の代数であり、任意のdegree5曲面のFano三様体ambientを直接保証しない。

Etingof–Ginzburg [arXiv:0709.3593](https://arxiv.org/abs/0709.3593) のaffine elliptic del PezzoとCY3代数のcentral商は、主にdegree3・2・1の別の問題である。今回のdegree5から指数二三様体への一般拡大定理として引用しない。主稿では同論文を証明の入力に用いていない。

## 12. 文献間で合わせる規約

本稿は `A_ij=Hom(E_i,E_j)`、合成 `A_jk ⊗ A_ij -> A_ik`、右加群の作用 `M_j ⊗ A_ij -> M_i` を採る。`P_j=A(-,j)`、tail は負の添字側であり、AS 条件は `Ext_A^q(S_j,P_i)=k` が `q=4, i=j-4` の場合にのみ非零となる。積と右加群の向きが異なる文献から、射影分解の添字だけを転記しない。

比較の際に区別する対象は、有限次元 thread algebra、無限頂点 helix Z-algebra、4頂点 rolled-up algebra、およびそれぞれの derived category と Abel 圏 qgr である。geometric helix による AS 性、成長、noetherian 性を別条件として照合し、top line の trace を固定した tensor groupoid と trace を忘れた代数・圏の groupoid も分ける。

## 13. 未確認の先行研究と新規性の確認点

Konstantin Loginov, Dmitri Orlov, *Non-commutative Fano varieties and three-dimensional minifolds*, [arXiv:2609.39766](https://arxiv.org/abs/2609.39766), 2026-09-30。引用キー：`LoginovOrlov2026`。

**一次 arXiv の abstract のみ確認**。抄録は geometric helices の Euler 行列を Euler degree `22,40,54,64,72` の5 mutation classes に分類し、40を V5 に対応させる。2026-12-05の再確認でもPDF/HTMLの直接取得に成功しなかったため、本文の定理・仮定や V5 の非可換族の構成は未確認である。二次サイトの内容要約を数学的根拠に採用しない。本文を取得し、数値型の分類と AS-regular algebra の乗法の分類との重複を最優先で照合する。

先行性の確認では、V5型AS-regular Z-algebraの大域分類、二netによる復元と全completionの有限性・古典netの一意性、自然Jacobi idealの全radical・射影化・長さ385のnilradicalとprimary分解、全Artin tensor/AS/Poisson比較、det/Bezout補正、Jordanian族・剛性・半安定境界、局所AS族と実際の複素AS、113/104次元成分と一般HH、具体的なAS/3-RI認識を対象とする。全rigid Schur completionの相対untwist、二つの既知fiberの有限AS判定、full incidenceの非AS境界に加え、全第一net上の候補商と23式・有限étale層別、純層表示のAS completionへの適用、generic rank4の五残余次数型・低階数排除・線型核第一netの全拡大分類・M_dropのcompletion排除・両brickとSerre八cornerへの縮約、同変形式模型の自動代数化、古典GIT fiberのscheme表示・四成分・全添字付き同型類の九族表示を照合する。一般理論自体は既知であり、これら具体的帰結の新規性は未確認である。

固定第一netごとのSerre有限停止の存在と、商が一点の同変形式同型の代数化は証明済みである。一方、一般の第一netでの**有効な**AS判定、候補の具体的な有限被覆と次数、Noetherian性の有限認識、古典商fiber外の成分・同型類、無標識の全分類は未解決である。指定したambient形式族の全係数を保つ代数化も、今回の商fiberに限った代数化とは別に残る。

標準古典モデルの構成、full very strong 性、AS/Koszul/noetherian 性、qgr 再構成、De Deken–Lowenの比較と大域formalityをV5へ適用する部分は、既知一般理論に基づく。Poissonの被約分類、Jordanian公式、一定階数4のnetの行列分類、BeauvilleのACM層・determinantal correspondence、Wronski写像の有限平坦性・次数42とSchubert重複度、還元群の同変変形・商・sliceの一般理論も既知である。これらを新規の大域分類と呼ばない。主稿に加えた具体的な比較・座標・正則性・固定fiber分類の証明が既出でないことはまだ確認していない。一次本文でsmooth V5型AS-regular Z-algebraの大域分類定理を確認できていないことは、そのような先行研究の不存在を意味しない。
