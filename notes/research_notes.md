# nc-v5：現行研究ノート

2026-12-05 / v0.2。最初に [研究方針](../00_research_plan.md) を読む。
証明の正本は [主原稿](../papers/nc-v5.tex)。ここには次の研究に必要な補足を置く。

## 1. 添字・双対・変形の規約

`A_ij=Hom(E_i,E_j)`、積 `A_jk⊗A_ij→A_ik`、右moduleは反変。
`P_j=A(-,j)` のtailは負の添字側。標準窓の束の階数は `(1,2,3,1)`。
`H^3=5`、`-K=2H`、反標準次数40。
双対 `D=(A^!_cat)^op` は元の道と同じ向きで記す。
矢空間 `V_i` と双対の入力 `U_i=V_i^*` を混同しない。
テンソルは自己双対表現を使うと `w:F4⊗F2⊗F4⊗F6→C`。
右単純分解の終点添字と、始点によるBetti列を区別する。

形式分類の基底は可換局所Artin C代数、特殊繊維を同定したpointed deformation。
`Def_lin` の射は圏同値の自然同型類。strict indexed同型groupoidは別物。
テンソルの基底変換は `G1=ker(∏GL(a_i)(R)→∏GL(a_i)(C))`。
自然同型は `K1={(s_i):∏s_i=1}` を除く。Trace差は無限頂点scalarの
`c_(i+4)/c_i=t_i` を解いて吸収する。定数PGL2全体をpointed gaugeに加えない。

## 2. 具体的な局所計算の入口

`w=((f0,f1)_1,(f2,f3)_3)_4` の同定は `thm:classical-tensor`。
不変テンソルの共通成分F6,F4,F2のうちrank5条件がF4だけを選ぶ。
525係数中48非零で、巨大な係数表は生成できるため保存しない。

`check_tensor_obstruction.py` の `build_linear_data()` は
`D:425×525`、`J:525×108`、軌道基底 `G:525×102`、slice `S:525×21`、
余核 `C:23×425` とSchur chartを返す。rank D=402、接空間123。
`compute_obstruction` がSchur補元の二次項を計算し、23×231行列を返す。
`compute_sl2`、`transvectant_normal_form`、`compare_plucker` が全係数を比較する。
`F10⊕F6⊕F2` の座標で主稿の三つの明示式を得る。
これは線型tensor slice上の一次障害の計算であり、実際の全次数量子化写像ではない。
全次数の同値は別のbar/Frobenius論証と大域formalityによって証明する。

`check_relation_net.py` は古典交代netと
`q=(z0²,2z0z1,2z0z2+z1²,2z1z2,z2²)` を生成する。
`adj(M0)=64qq^t`、det微分の核54はnetのgauge像。
tensor sliceからternary quinticsへの21×21写像も可逆。
特殊繊維の列基底を変えるとdet微分は非零scalar倍される。
この座標での23二次式の最も幾何学的な形は次の具体化課題である。

## 3. 形式分類で解決した点と残る障害

古典点を持つ全Artin rank変形は有限自由Frobenius商を与え、quadraticityの
次数3/4/5の開条件へ入る。各内部次数の有限自由bar複体のunit eliminationから
全次数flatness/Koszul性を得る。m進filtrationはArtinなので有限で、左右noetherian性が従う。
この証明を完全局所環上の通常の代数のnoetherian性へそのまま延ばさない。
一般の点で全Koszul locusが一つのZariski開集合になるとは証明していない。

有限threadは39次元、矢 `(5,3,5)`、関係 `(5,10)`、三次overlap7。
DDLの既知比較から、無限helixの圏論的Artin変形はthreadで回復する。
大域formalityとpolyvector高次コホモロジー消滅から、
`Def ≃ [Jacobi_hat/exp(m sl2)]`。HKRをcochain上のstrict Lie写像とは扱わず、
B∞/dg Lieの比較を使う。詳細な一次資料は [formalityの出典](formality_sources.md)。

miniversal baseは21変数・23二次式、HH1=3なので普遍表現環と断言しない。
一次方向vは `[v,v]=0` と同値に全次数へ延長可能で、形式Poisson元 `t v` が使える。
既に選んだ任意の高次truncationが延長できるという意味ではない。
actual tensorのSchur補元の高次項を線型sliceのままで捨ててはいけない。

## 4. 非被約構造

被約射影空間は `Gr(2,7) ⊔ conic`、アフィン錐は原点で交わる。
自然なJacobi ideal Iはdegree2で次元23、radicalのdegree2は30、差7。
具体的元 `alpha_2348` と証明は主稿Poisson節。
形式miniversal baseも非被約。m³=0の普遍Artin点で二次nil類の値は
identity gaugeに不変なので、categorical商後もその情報を削除できない。

未解決：nilradical全体、台、冪零指数、射影スキームの被約性、二成分の
scheme-theoretic交差。現行コードは全radical/saturationを計算していない。
二つという成分数は古典点のminiversal被約形式成分に限る。

## 5. 実際のJordanian族と次の幾何データ

`H=h/2,E=e,[H,E]=E` に対し、重みαのaの積を
`a⋆b=Σ(-t)^n (α)^(rising n)/n! · a E^n(b)` とする。
各HomでEは冪零なので多項式族になる。filtration `4(j-i)−Hweight` は正で、
随伴次数付きは古典代数。この有限filtrationとbar複体が全複素fiberの
Koszul/AS/左右noetherianを証明する。一次類は `−H∧E≠0`。
Cartan scalingで非零fiberは互いに同型。もし古典と同型なら全curveがsmooth orbitへ
因子化して一次類が零となるので、非零fiberは古典とindexed非同型。
この非同型をqgr/derivedの非同値へ拡張するには別の不変量が必要。

大きいGrassmann側の候補入力はF6内の二次元pencil。
Beauvilleの行列式表示は平面五次曲線Cとdegree5のH0=0の線束Lを含むため、
detだけから一般netを復元しない。AS条件がLと残りの関係を決めるかを調べる。
古典netのqはprojected Veroneseを与え、IKTTの既知記述と比較できる。

補助的着想（未使用）：二つの二元六次形式f,gのBezoutian
`(f(s)g(t)−f(t)g(s))/(s−t)` はs,tに対称なbidegree(5,5)形式で、
`Sym²(P1)=P2` の五次式と対応する。`∧²F6 ≃ Sym²F5 ≃ Sym⁵F2` を明示する候補である。
これと現行det座標が三つの既約成分でどのscalarにより対応するかは未計算。

## 6. 定義・先行性・依存

`A_5` は標準二次Koszul AS型。一般のnoetherian性は未決なので三様体には
`A_5^noeth` を用いる。qgrからのindexed復元には飽和性と標準tailsを追う必要がある。
Euler degree40の内在的minifoldとの比較は標準threadの存在を含む。
一周期graded表示は現行矢次元と一致しないが、別偏極・Veroneseによる表示を排除しない。

基礎helix/AS/qgr、HH、Poisson被約分類、一般formality・変形比較・Jordanian公式は既知。
本稿の具体的な適用、全係数計算、局所det座標と非被約性の先行性は未確認。
他研究の未公表結果への証明上の依存はない。[文献確認](literature.md) を参照。
