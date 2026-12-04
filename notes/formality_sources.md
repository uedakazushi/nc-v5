# nc-v5：大域 formality と形式分類の出典

2026-12-05 / v0.2。一次本文確認日：2026-12-05。

主稿の証明は `papers/sections/formal_as.tex` と `papers/sections/formal_poisson.tex`、基本的な helix・Poisson 文献は `notes/literature.md` を参照する。本ノートは古典点の全 Artin tensor/AS/Poisson 比較に使う一次資料、適用範囲、射の規約を保持する。大域 formality 自体は既知の一般定理であり、V5 への適用と具体的な比較の既出性は未確認である。全次数の形式局所分類を、大域 AS 分類の完成とはしない。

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

この鎖は `C(B^cl)[1] ≃ Γ(∧^{•+1}T_X)` を dg Lie のホモトピー圏で与える。後者は次数 `−1,0,1,2` に `(C, sl_2, C^21, C^23)` を持ち、微分零、括弧は Schouten 括弧である。詳細な証明を本ノートに重複させない。

## 2. 一次資料と正確な参照箇所

### Van den Bergh：大域形式化と acyclic polyvector の場合

Michel Van den Bergh, *On global deformation quantization in the algebraic case*, Journal of Algebra **315** (2007), no. 1, 326–395. DOI [10.1016/j.jalgebra.2007.02.012](https://doi.org/10.1016/j.jalgebra.2007.02.012). [arXiv:math/0603200](https://arxiv.org/abs/math/0603200), [PDF](https://arxiv.org/pdf/math/0603200)。引用キー：`VandenBergh2007Global`。

**確認済み**：arXiv v2 の Theorem 1.1（p. 2）、Introduction (1.3)–(1.8)（pp. 3–4）、Theorem 3.1 と証明冒頭（pp. 6–7）、Proposition B.8.1（pp. 56–57）と導来大域切断の規約。原論文の全証明を独立に再証明したという意味ではない。

Theorem 1.1 は層の dg Lie 代数のホモトピー圏での同型。導来大域切断は dg Lie 構造を保持して取る。Theorem 3.1 は多重微分作用素と affine cover に付随する線型圏の Hochschild 複体を比較する。Introduction は、polyvector の全高次コホモロジーが消える場合に、大域 Poisson 構造から twisted presheaf の変形同型類への写像が全単射になることを明示する。従って本研究の全次数比較の中心は、この既知の議論の V5 への適用である。

### Calaque–Van den Bergh：Todd 補正を含む同定

Damien Calaque, Michel Van den Bergh, *Hochschild cohomology and Atiyah classes*, Advances in Mathematics **224** (2010), no. 5, 1839–1889. DOI [10.1016/j.aim.2010.01.012](https://doi.org/10.1016/j.aim.2010.01.012). [arXiv:0708.2725](https://arxiv.org/abs/0708.2725), [PDF](https://arxiv.org/pdf/0708.2725)。引用キー：`CalaqueVandenBergh2010`。

**確認済み**：Theorems 1.3, 1.8 と Corollaries 1.4, 1.5（arXiv pp. 2–3）、§7.4 の Theorem 7.4.1。一般の局所自由 Lie algebroid を扱うが、本稿では `L=T_X` のみを用いる。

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

## 3. 分類関手の意味

基底は可換局所 Artin C-algebra `(Λ,m)`、特殊繊維への同定を固定する。有限 thread の四つの対象または直交冪等元の標識を保つ。

- Hochschild 側の `Del^r` は、恒等 modulo `m` の代数同型を `1+m B_Λ` による内部同型で割る。これは圏同値の自然同型類に対応する。自然同型の特殊繊維が scalar である点には `Z(B^cl)=C` を使い、その scalar を割って恒等へ正規化する。
- polyvector 側の次数 `−1` は定数 C で中央なので、`d_π(C)=0`。この側では reduced groupoid は通常の action groupoid と同じである。次数 `−1` は2射を保持するときの中央2-automorphism であり、曲率変数ではない。
- gauge は `exp(m⊗sl_2)`。特殊繊維の標識を固定しているので、離散的な `PGL_2(C)` の自己同型まで割っていない。
- `B^cl` は次数零の通常の代数なので shifted Hochschild の次数1は二項乗法の変形である。本稿は curved A-infinity 代数一般の分類を主張しない。
- formality の選択を固定した後の関手的同値である。`HKR` の線型公式だけが全次数の乗法を与えるわけではない。

tensor/AS 表示との照合は `formal_as.tex` の Theorem `thm:formal-tensor-equivalence` が与える。`G_1` は四つの隣接空間の基底変換で特殊繊維上恒等なもの、`K_1≃(1+m)^3` は四つの scalar の積が1となる作用核である。trace の比は無限個の頂点 scalar によって吸収でき、trace を保つ自然同型は四周期となって正確に `K_1` に対応する。従って `G_1` を割る trace 付き strict action groupoid と、`G_1/K_1` を割る categorical action groupoid を区別する。裸の strict 同型 groupoid をそのまま `sl_2` gauge の groupoid と同一視してはいない。

## 4. 主稿に統合した帰結と限界

`formal_poisson.tex` の Theorem `thm:formal-poisson-classification` は

`Def_lin(B^cl)(Λ) ≃ [ {π∈m⊗V : [π,π]=0} / exp(m⊗sl_2) ]`

を述べる。Theorem `thm:formal-tensor-equivalence` と De Deken–Lowen の比較を合成すると、古典点を特殊繊維とする全 Artin 変形について

`[Dhat_wcl(Λ)/(G_1(Λ)/K_1(Λ))] ≃ Def_lin(A^cl)(Λ) ≃ Def_lin(B^cl)(Λ) ≃ [Jhat_0(Λ)/exp(m⊗sl_2)]`

となり、さらに `Def_ab(Qcoh V5)` と同値になる。左側の全対象は成分ごとに有限自由で、相対 Koszul・相対 AS・左右 noetherian 条件を満たす。相対 AS 条件を、非体 Artin 基底上の絶対大域次元4と読み替えない。minor ideal と Jacobi ideal の双方で非被約構造を保持する。

Corollary `cor:formal-hull-nonreduced` では、自然 Jacobi ring の原点の完備化が miniversal base となる。23個の独立二次関係、二次 nilradical の7次元という数値は既存の主稿と再現コードに依存する。`Rhat/m^3` 上では二次式の値が identity gauge に不変なため、これらの冪零類を落として被約 Poisson 錐に置き換えると、圏論的 gauge 後にも Artin 変形を失う。7という数は「7本の一次変形方向」という意味ではない。

Corollary `cor:first-order-integrability` は、一次類が二次の延長を持つことと、Poisson であることと、ある全次数形式変形を持つこととの同値を述べる。任意の既存高次 truncation が延長可能という強い主張ではない。

未解決として分けるものは、一般の形式クラスの有限型基底上への代数化、一般の Poisson クラスに対応する明示的乗法、可換点を通らない成分、標識を忘れた大域分類である。一方、個別の Jordanian 族は `jordanian.tex` で有限和の積として構成し、全複素繊維の AS/Koszul/noetherian 性を別に直接証明している。これは大域 formality だけから得た結論ではない。同族の添字付き同型類は第一関係のdetで判定する。無標識の `qgr`・導来圏も、別証明 `jordanian_invariants.tex` の実際のHH次元 `(1,1,0,4)` と `tails.tex` のtiltingにより古典V5と非同値と判定した。

## 5. 第一関係 net の局所座標との関係

`relation_net.tex` の Propositions `prop:net-determinant-coordinate`, `prop:tensor-net-tangent` は、古典点の接空間商を三変数五次形式に同定する。`adj(M_0)=64qq^t` と四次式の積写像の同型により determinant 微分は全射であり、その核は54次元の net gauge の軌道接空間である。21次元の線型横断 slice 上では determinant は形式座標となる。tensor 側の21次元一次商への適用は `scripts/check_relation_net.py` で厳密に計算し、独立実行を確認した。

先行文献の位置付けは `notes/literature.md` §6 に記録した。Ito–Kanemitsu–Takamatsu–Tanaka, [arXiv:2506.15086v2](https://arxiv.org/abs/2506.15086), Definition 3.1・Theorem 3.3 は古典 V5 と rank4 alternating net の対応を扱う。Beauville, [*Determinantal hypersurfaces*](https://arxiv.org/abs/math/9910030), Propositions 3.1・3.3 は smooth quintic の線型行列式表示に次数5の線束データが伴うことを示す。従って今回の微分と形式座標の結果を、determinant 単独による全 AS 代数の大域分類へ延長しない。

formality による Jacobi miniversal base の同定は存在定理である。任意に選んだ determinant 座標で全次数の定義式がそのまま公開された23 Jacobi 式になる、という具体的な座標同一性までは主張しない。

## 6. 今後の一次資料・先行性確認

1. 上の V5 への formality 適用、具体的 Jacobi miniversal base、および非被約性の帰結が既に明記された文献の有無。
2. Loginov–Orlov の minifold 論文本文との重複。現行の `notes/literature.md` と同じく abstract のみ確認済みで、本文未確認を維持する。
3. 今回証明した全 Artin tensor/AS 比較、trace と `K_1` の処理、第一関係 net の quintic 局所座標の既出性。具体的な座標における formality 同値の記述も別に調べる。
4. 一般の形式変形の代数化と具体的 quantum determinant の構成。既に構成した Jordanian 族だけで全 Poisson 成分や全 AS locus を尽くすとは扱わず、その V5 への適用とHH計算の先行性、他の量子化との標識を忘れた同値を調べる。
