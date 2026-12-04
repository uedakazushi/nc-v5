# nc-v5：文献と適用範囲

2026-12-05 / v0.2。一次資料の確認日：2026-12-05。

本ノートは書誌、参照箇所、適用条件、実際の確認範囲を管理する。証明は `papers/nc-v5.tex` とその分割原稿、研究の優先順位は `00_research_plan.md` を正本とする。「本文確認済み」は使用する定理の記述と仮定を確認したことを意味し、原典の全証明を独立に再証明したことや形式証明器による検証を意味しない。

## 1. 文献を使う場所

| 論点 | 主な一次資料 | 本稿での参照先・範囲 |
|---|---|---|
| 標準 collection と fullness | Orlov; Faenzi | `papers/sections/helix.tex`。原典 Orlov の本文は未確認、Faenzi の対角解消を確認した。|
| geometric helix と AS 性 | Bondal–Polishchuk; Bridgeland | 同上。長さ4・次元3を照合する。|
| noetherian 性と qgr 再構成 | Bridgeland–Stern; Polishchuk | 同上。rolled-up から unrolled への議論、ample sequence の条件を別々に確認する。|
| Frobenius dual と tensor | Bondal–Polishchuk §5 | top line の自明化と trace を含む。古典点の全 Artin 変形との比較は `formal_as.tex`。任意の体上の tensor 全体の AS locus は別問題。|
| Abel 圏・helix・有限 thread の変形比較 | De Deken–Lowen | `papers/sections/deformations.tex`, Proposition `prop:deformation-comparison`。可換標準点の局所 Artin 基底上の flat deformation に適用する。|
| tensor の全 Artin 近傍と相対 AS 性 | Bondal–Polishchuk; Polishchuk–Positselski | `papers/sections/formal_as.tex`。有限自由 bar 複体による直接証明を加え、trace と自然同型を処理する。|
| 全次数の形式 Poisson 分類 | Van den Bergh; Calaque–Van den Bergh; Lowen–Van den Bergh; Keller; Yekutieli | `papers/sections/formal_poisson.tex`。自然 Jacobi 完備錐と reduced categorical deformation groupoid の同値。詳細な一次書誌は `notes/formality_sources.md`。|
| HH と被約 Poisson 分類 | Mayanskiy; Loray–Pereira–Touzet; Belmans–Fatighenti–Tanturri | `papers/sections/poisson.tex`。既知結果と自然 Jacobi スキームの構造を区別する。|
| 第一関係 net と determinant 座標 | Beauville; Ito–Kanemitsu–Takamatsu–Tanaka | `papers/sections/relation_net.tex`。古典 skew net、一般の行列式表示に必要な線束、今回の21次元局所座標を区別する。|
| Jordanian の代数的 AS 族 | Giaquinto–Zhang; Faenzi | `papers/sections/jordanian.tex`。既知公式の適用と、全複素繊維の正則性・noetherian 性の直接証明。|
| 最新の数値分類との重複 | Loginov–Orlov | abstract のみ確認。本文の定理は本稿の証明に使わない。|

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

一般の各引数非退化な4-tensorから Frobenius algebra を構成できても、quadratic/Koszul 条件は自動ではない。`5×3×5×7` tensor への還元では、関係空間の階数、Koszul 複体の完全性、noetherian 性、marked/unmarked の同値関係を保持する。古典点を特殊繊維とする全 Artin 変形については、§5 の直接証明がこれらの相対条件を与える。

### Bridgeland：simple/geometric helix の規約

Tom Bridgeland, *T-structures on some local Calabi–Yau varieties*, Journal of Algebra **289** (2005), no. 2, 453–483. DOI [10.1016/j.jalgebra.2005.03.016](https://doi.org/10.1016/j.jalgebra.2005.03.016). [arXiv:math/0502050](https://arxiv.org/abs/math/0502050)。引用キー：`Bridgeland2005`。

**本文確認済み**：§3.1, Propositions 3.4, 4.2。simple/geometric の用語、thread および rolled-up algebra の degree-one generation と Koszul 性を照合した。

### Bridgeland–Stern：rolled-up algebra

Tom Bridgeland, David Stern, *Helices on del Pezzo surfaces and tilting Calabi–Yau algebras*, Advances in Mathematics **224** (2010), no. 4, 1672–1716. DOI [10.1016/j.aim.2010.01.018](https://doi.org/10.1016/j.aim.2010.01.018). [arXiv:0909.1732](https://arxiv.org/abs/0909.1732)。引用キー：`BridgelandStern2010`。

**本文確認済み**：Theorem 3.6, Theorem 5.3(ii)。主題は曲面だが、Theorem 3.6 は滑らかな Fano の geometric helix を一般次元で扱い、rolled-up algebra の noetherian 性、中心上有限性、CY 性を与える。対象が無限頂点の unrolled Z-algebra である場合は、周期4による projective の押下げを使う一段を省略しない。

### Polishchuk：ample sequence と再構成

Alexander Polishchuk, *Noncommutative Proj and coherent algebras*, Mathematical Research Letters **12** (2005), 63–74. [arXiv:math/0212182v4](https://arxiv.org/abs/math/0212182)。引用キー：`Polishchuk2005`。

**本文確認済み**：Lemma 2.1(ii), Proposition 2.3, Theorem 2.4。ample sequence から Abel 圏を cohproj として再構成する。noetherian モデルでは qgr に一致する。本稿では `E_{4m}=O(2m-1)` の部分列による十分負の添字からの全射と、Serre 消滅による projective-sequence 条件を照合する。これにより古典モデルで `qgr A ≃ coh(V5)` を得る。有限個の residue に Serre 消滅と Riemann–Roch を適用する多項式成長の証明は `papers/sections/numerics.tex` を参照する。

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

**現行の適用範囲**：可換点の可換局所 Artin 基底上の flat deformation については、相対 AS/Koszul/noetherian 性、tensor 表示、自然 Jacobi 完備錐との全次数 groupoid 同値を主稿に証明した。正確な射と trace の処理は§5を参照する。Artin 基底上の相対 AS 条件は絶対大域次元4という意味ではない。一般の形式クラスの有限型基底への代数化、可換点から離れた全 AS locus、helix を忘れた大域分類はこの比較定理に含まれない。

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

`papers/sections/poisson.tex` の Theorem `thm:poisson-nonreduced` は、上記の既知分類と次元論から自然なアフィン Jacobi スキームおよび原点の完備局所環の非被約性を証明する。二次冪零部分の次元が少なくとも7である証明は座標計算を要しない。Proposition `prop:poisson-explicit` は公開座標を用いて `dim I_2=23`, `dim(sqrt I)_2=30`、差が7であることと代表 `alpha_2348` を精密化する。証明は本文にあり、今回論理点検・有限厳密計算を行ったが、**この帰結自体の新規性は未確認**である。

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

最後の二点のアフィン接空間次元は2と11であり、全点の主張へは拡張しない。radical/saturation 全体、冪零元の指数・台、射影スキームの被約性は未計算・未証明。`dim(sqrt I)_2=30` は公開された零点集合の分類と制限階数を組み合わせた結論であり、コードが radical を計算したわけではない。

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

これらの証明は主稿にあり、今回、finite free bar 複体、trace の周期、自然同型の処理を論理点検した。一般の体上の点において階数条件だけで AS 性を結論する定理や、一つの Zariski 開近傍の全点で Koszul/noetherian 性が成り立つ定理にはしていない。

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

### Ito–Kanemitsu–Takamatsu–Tanaka：古典の交代 net

Tetsushi Ito, Akihiro Kanemitsu, Teppei Takamatsu, Yuuji Tanaka, *Quintic del Pezzo threefolds in positive and mixed characteristic*, [arXiv:2506.15086](https://arxiv.org/abs/2506.15086), [PDF](https://arxiv.org/pdf/2506.15086), 2025; 確認した本文は v2（2025-11-19）。

**一次本文確認済み**：Introduction、Definition 3.1（p. 11）、Theorem 3.3 と Remark 3.5（pp. 12–13）。任意の基底 scheme 上で、古典 V5-scheme を rank4 の quinary alternating forms の net、および非退化三変数対称双線型形式と対応させる。Introduction の projected Veronese surface と trisecant lines の記述も確認した。これは可換 V5 の構造であり、非 skew 方向への非可換変形の大域分類ではない。

### Beauville：線型行列式表示が保持する線束

Arnaud Beauville, *Determinantal hypersurfaces*, Michigan Mathematical Journal **48** (2000), 39–64. DOI [10.1307/mmj/1030132707](https://doi.org/10.1307/mmj/1030132707). [arXiv:math/9910030](https://arxiv.org/abs/math/9910030), [著者 PDF](https://math.univ-cotedazur.fr/u/beauvill/pubs/det.pdf)。

**一次本文確認済み**：Propositions 3.1, 3.3（arXiv pp. 9–10）。滑らかな平面次数 `d` の曲線 `C`、genus `g=(d−1)(d−2)/2` に対し、線型 `d×d` determinant 表示は `deg L=g−1`, `H^0(C,L)=0` の線束を伴い、左右の基底変換による商はその対 `(C,L)` に対応する。`d=5` なら `g=6`, `deg L=5` である。

従って一般の net の大域的な同型類では、determinant が線束を忘れる。AS locus に制限した場合にどの情報が残るかは別途証明を要する。今回の determinant 微分の同型から、全 AS 代数が quintic 一つで大域分類されるとは結論しない。

### 今回の局所計算の位置付け

`relation_net.tex` の Proposition `prop:net-determinant-coordinate` は、古典の交代行列 `M_0` における `adj(M_0)=64 q q^t` と `Sym² span(q) ≃ C[z_0,z_1,z_2]_4` から、determinant 微分の全射性を証明する。核は54次元の net の基底変換軌道接空間であり、任意の線型横断 slice 上では形式座標を与える。Proposition `prop:tensor-net-tangent` は tensor の21次元接空間商との同型を有理数計算で検証する。

`python scripts/check_relation_net.py` は今回独立に実行して全 assertion の成功を確認した。数値は quartic 積の階数15、det 微分の階数21、net gauge の階数54、tensor slice から quintics への階数21である。全射性には本文の単項式による証明もある。これらの局所結果の先行性は未確認であり、Beauville の smooth determinant locus の大域分類と、恒等的に determinant が零となる古典点での局所座標を混同しない。

## 7. Jordanian 族の既知公式と本稿での適用

Anthony Giaquinto, James J. Zhang, *Bialgebra actions, twists, and universal deformation formulas*, Journal of Pure and Applied Algebra **128** (1998), no. 2, 133–151. DOI [10.1016/S0022-4049(97)00041-8](https://doi.org/10.1016/S0022-4049(97)00041-8). [arXiv:hep-th/9411140](https://arxiv.org/abs/hep-th/9411140), [PDF](https://arxiv.org/pdf/hep-th/9411140)。引用キー：`GiaquintoZhang1998`。

**一次本文確認済み**：arXiv 版 Theorem 1.3、Theorem 2.6 と直後の `n=2` の場合（pp. 15–16）。`[H,E]=E` の二次元可解 Lie 代数について、rising factorial を用いる quasi-exponential formula が得られる。本稿の符号は `t -> −t` に対応する。この公式そのものは既知である。

`jordanian.tex` は標準 helix の SL2 線型化に適用し、各 Hom 上の `E` の冪零性から積を有限和とする。結合律は Vandermonde 恒等式で直接確認する。Theorem `thm:jordanian-as-family` は `H=h/2`、filtration `4deg−Hwt` の随伴次数付き代数が古典モデルとなることを使い、全複素繊維の AS `(4,4)`、Koszul、左右 noetherian 性を証明する。Proposition `prop:jordanian-class` の KS 類は `−H∧E≠0` で Aff 成分に属する。Theorem `thm:jordanian-two-classes` は第一netのdetで添字付き同型類を判定する。無標識qgr・導来圏も、別証明 `cor:jordanian-tails-nonclassical` のHH比較で古典V5と非同値と判定した。この V5 への適用と正則性の明示化の先行性は未確認である。

## 8. 文献間で合わせる規約

本稿は `A_ij=Hom(E_i,E_j)`、合成 `A_jk ⊗ A_ij -> A_ik`、右加群の作用 `M_j ⊗ A_ij -> M_i` を採る。`P_j=A(-,j)`、tail は負の添字側であり、AS 条件は `Ext_A^q(S_j,P_i)=k` が `q=4, i=j-4` の場合にのみ非零となる。積と右加群の向きが異なる文献から、射影分解の添字だけを転記しない。

比較の際に区別する対象は、有限次元 thread algebra、無限頂点 helix Z-algebra、4頂点 rolled-up algebra、およびそれぞれの derived category と Abel 圏 qgr である。geometric helix による AS 性、成長、noetherian 性を別条件として照合し、top line の trace を固定した tensor groupoid と trace を忘れた代数・圏の groupoid も分ける。

## 9. 未確認の先行研究と新規性の確認点

Konstantin Loginov, Dmitri Orlov, *Non-commutative Fano varieties and three-dimensional minifolds*, [arXiv:2609.39766](https://arxiv.org/abs/2609.39766), 2026-09-30。引用キー：`LoginovOrlov2026`。

**一次 arXiv の abstract のみ確認**。抄録は geometric helices の Euler 行列を Euler degree `22,40,54,64,72` の5 mutation classes に分類し、40を V5 に対応させる。PDF/HTML の直接取得に失敗したため、本文の定理・仮定や V5 の非可換族の構成は未確認である。二次サイトの内容要約を数学的根拠に採用しない。本文を取得し、数値型の分類と AS-regular algebra の乗法の分類との重複を最優先で照合する。

先行性の確認では、(i) V5 型 AS-regular Z-algebra の大域分類、(ii) `5×3×5×7` tensor の既存分類と regular locus、(iii) 自然 Jacobi ideal の非被約性・二次冪零7次元、(iv) 今回証明した全 Artin tensor/AS/Poisson 比較の既出性、(v) 第一関係 net の quintic 局所座標、(vi) Jordanian 族の V5 への適用を対象とする。一般の形式クラスの代数化と、可換点を通らない成分・標識忘却を含む全分類は未解決である。

標準古典モデルの構成、full very strong 性、AS/Koszul/noetherian 性、qgr 再構成、De Deken–Lowen の比較と大域 formality を V5 へ適用する部分は、既知一般理論に基づく。Poisson の被約分類と Jordanian 公式も既知であり、これらを新規の大域分類と呼ばない。主稿に加えた具体的な比較・座標・正則性の証明が既出でないことはまだ確認していない。今回の検索で smooth V5 型 AS-regular Z-algebra の大域分類定理を一次本文で確認できていないことは、そのような先行研究の不存在を意味しない。


## 8. 全noetherian AS型のtailsと導来同値

Efimov–Lunts–Orlov, *Deformation theory of objects in homotopy and derived categories III: abelian categories*, Advances in Mathematics **226** (2011), no.5,3857–3911, DOI [10.1016/j.aim.2010.11.003](https://doi.org/10.1016/j.aim.2010.11.003), [arXiv:math/0702840v3](https://arxiv.org/abs/math/0702840) を一次本文で確認した。

- §6の正の向き・反変module・torsion方向は本稿と一致。二次双対は添字方向だけを合わせる。
- Proposition6.7：Koszulかつ有限大域次元の下でGorenstein、co-Koszul、Frobenius dualは同値。
- Definition8.12：Koszul・co-Koszul・大域次元nがgeometric Z-algebra of period n。
- Theorem8.14、Proposition8.21：標準tailsの連続n項はfull strongで、自己準同型代数は有限thread。導来同値はdg bimoduleで構成される。
- Remark8.23：coherentならPerf(QMod A)=D^b(qmod A)。本稿はnoetherianなのでcoherent、有限生成torsionは有限次元、qmod=qgrとなる。

主稿 `tails.tex` はこの一般定理を全ての標準型 `A_5^noeth` へ適用する。
ASのExt^0,1消滅から `Aij=Hom_qgr(Ei,Ej)` の飽和性も直接証明し、標準tailsを保つ圏同値とindexed同型の存在を同値にした。無標識分類全体の完成は意味しない。


## 9. Jordanian圏の実際のHochschild次元

主稿 `jordanian_invariants.tex` は、Aff方向の一次微分階数 `(2,19)` を明示transvectantから直接証明し、有限自由relative Hochschild複体を単位を保って消去する。generic fiberの階数和によりHH次元 `(1,1,0,4)` が強制され、Cartan scalingにより実際の非零複素fiberへ移る。全形式quantization写像やその高次Poisson曲線の明示には依存しない。これとELOのtiltingを使って、無標識のqgrおよび導来圏も古典V5とは非同値と判定する。一般の無標識分類は未完成。この具体的な族とHH計算の先行性は未確認。

非零Jordanian点でも、飽和性・通常のtails商・ELOのgeometric helixとcompact生成からDDLのTheorems4.5/5.15を再適用できる。`cor:jordanian-as-rigidity` は有限threadのHH2=0を、indexed AS変形とGrothendieck tails圏のAbel変形の形式剛性へ移す。HH1=1の自己同型は残る。
