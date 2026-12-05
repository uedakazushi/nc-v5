# nc-v5：現行研究ノート

2026-12-05 / v0.4。最初に [研究方針](../00_research_plan.md) を読む。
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
これは線型tensor slice上の二次障害の計算であり、実際の全次数量子化写像ではない。
全次数の同値は別のbar/Frobenius論証と大域formalityによって証明する。

`check_relation_net.py` は古典交代netと
`q=(z0²,2z0z1,2z0z2+z1²,2z1z2,z2²)` を生成する。
`adj(M0)=64qq^t`、det微分の核54はnetのgauge像。
tensor sliceからternary quinticsへの21×21写像も可逆。
特殊繊維の列基底を変えるとdet微分は非零scalar倍される。
この座標とBezout写像の差は下記の明示作用素で決定した。

全体の有限表示は、二つのnetとrank18の条件へ還元される。
標準AS条件を満たす対象では、四頂点の標識付き39次元threadが
indexed algebraの完全不変量となる（`thm:global-pair-classification`）。
有限incidenceで主稿の非退化条件を満たすthreadのKoszul性は
`prop:incidence-thread-koszul`。
第一netのcompletionは古典点の近傍で局所一意であり、残るデータを
消去できる（`thm:net-completion-elimination`）。さらに任意のAS点で、
接合加群Mの自己Extは `(1,0,23)` となる（`prop:completion-module-rigid`）。
有限型の `Rep_C(7,5,5)` 内で各AS completionの軌道が開になるため、
固定した第一関係のAS completion同型類は有限個である。
古典第一関係では、MへSL2作用を持ち上げると五次元頂点表現は
`F4, F2+2F0, 5F0` に限られ、合成の全射性とoverlap7が古典候補だけを残す。
従って古典netのcompletionは大域一意である。一般netの存在・個数は未決。
また、有限threadの条件を満たす全候補について、無限代数のAS性と
noetherian性が無条件に確定したわけではない。

## 3. 形式分類と局所AS族・実際の複素繊維

古典点を持つ全Artin rank変形は有限自由Frobenius商を与え、quadraticityの
次数3/4/5の開条件へ入る。各内部次数の有限自由bar複体のunit eliminationから
全次数flatness/Koszul性を得る。Artin基底のnoetherian性には有限m進filtrationを使う。
この議論は、古典点を閉点に持つ一般の可換Noetherian局所基底へ拡張できた
（`thm:local-noetherian-as`）。各内部次数のbar複体は有限自由かつ有界なので、
Koszul性と全次数flatnessには基底のArtin性・完備性を要しない。
Noetherian性は四周期で折り畳み、完備基底上の各次数の有限自由性を使って
associated gradedのideal生成元を持ち上げ、忠実平坦性で元の局所環へ降下する。
基底方向の完備化と正次数方向の無限積を取り違えない。

有限threadは39次元、矢 `(5,3,5)`、関係 `(5,10)`、三次overlap7。
DDLの既知比較から、無限helixの圏論的Artin変形はthreadで回復する。
大域formalityとpolyvector高次コホモロジー消滅から、
`Def ≃ [Jacobi_hat/exp(m sl2)]`。HKRをcochain上のstrict Lie写像とは扱わず、
B∞/dg Lieの比較を使う。詳細な一次資料は [formalityの出典](formality_sources.md)。

miniversal baseは21変数・23二次式、HH1=3なので普遍表現環と断言しない。
一次方向vは `[v,v]=0` と同値に全次数へ延長可能で、形式Poisson元 `t v` が使える。
既に選んだ任意の高次truncationが延長できるという意味ではない。
actual tensorのSchur補元の高次項を線型sliceのままで捨ててはいけない。

Artin近似により、任意の有限jetを保つ代数的曲線上のテンソルを作れる
（`thm:algebraic-curve-approximation`）。局所AS定理からその関数体上で
実際のAS代数が得られる。これは指定した形式解全体の代数化と同じ主張ではない。
さらにRogalskiのstable noetherian定理と可算体への降下を用い、
very generalな複素点、すなわち可算個の真閉集合を除いた点でも
実際のAS/Koszul/左右noetherian代数を得る（`thm:very-general-as`）。
任意のPoisson方向を保った代数的曲線にもこの結果を適用できる
（`cor:poisson-algebraic-complex`）。

したがってGrassmann側の実際の量子化の存在は、形式解と関数体の段階を越えた。
一方、除外すべき可算個の集合を有限個へ減らして、全AS locusを有限条件で
判定する問題は残る。全Koszul/noetherian locusが一つのZariski開集合になるとは
証明していない。pencilから乗法を直接計算する一様な幾何学的公式も未構成である。

## 4. Jacobiスキームの全radicalと頂点の冪零構造

自然な射影Jacobiスキーム自体が滑らかな `Gr(2,7) ⊔ conic` である
（`thm:projective-jacobi-reduced`）。Grassmann側のJacobian rankは全非零点で10、
conic側は19。Grassmannian上の閉SL2不変な階数低下集合は、非空ならBorel固定点を持つ。
唯一の固定pencil `〈x^6,x^5y〉` で階数10となるため、その集合は空である。
この議論により標本点の確認を全点へ進めた。

`J=sqrt(I)=I^sat`、`N=J/I=H_m^0(S/I)`。Nilradicalは頂点だけに台を持つ有限長加群で、
associated primesは二つの被約成分と頂点の三つだけである
（`cor:jacobi-associated-primes`）。
二つの被約アフィン錐のscheme-theoretic交差は
`Spec C[U,V,W]/(U,V,W)^2`、長さ4、Hilbert関数 `(1,3)` である
（`prop:jacobi-cones-intersection`）。集合としての交点を被約な一点に置き換えない。

全radicalの最小生成元は30個の二次式と3個の三次式であり、
明示表示は `thm:jacobi-full-radical`。23個のJacobi式に対して、
nilradicalは7個の二次類と3個の三次類で最小生成される。
全次数の生成はconic上の `m_C^2` のpresentationから証明し、
98個のkernel cubicの有限線形代数を `check_jacobi_scheme.py` で照合する。
単にdegree2・degree3の数値から全idealの生成を推測したものではない。
`dim N_2=7`、`dim N_3=105`、さらに `N^2≠0` であり、冪零指数は少なくとも3
（`prop:jacobi-nilradical-degree-three`）。

形式miniversal baseも非被約。m³=0の普遍Artin点で二次nil類の値は
identity gaugeに不変なので、categorical商後もその情報を削除できない。

頂点のnilradicalも完全に決定した（`thm:jacobi-nilradical-complete`）。
Hilbert級数は `7t²+105t³+265t⁴+8t⁵`、全長385、`N³=0≠N²`。
有理数のMacaulay行列と次数6までの短い初期ideal証明書によりN6=0を得る。
Nは次数2,3で生成されるので全d≥6で消滅し、最小次数2からN³=0となる。
`I=JG∩JC∩(I+m⁶)` は明示的なprimary分解である
（`cor:jacobi-primary-decomposition`）。`I+m⁶` のradicalはm、
次数6未満ではIと一致し、次数6以上ではJとIが一致することから交差を証明する。
これは全Gröbner基底を生成したという主張ではない。軽量な有理数証明書の
再現は `check_jacobi_nilpotents.py`、既知のN²≠0は `check_jacobi_scheme.py`。

## 5. 実際のJordanian族と次の幾何データ

`H=h/2,E=e,[H,E]=E` に対し、重みαのaの積を
`a⋆b=Σ(-t)^n (α)^(rising n)/n! · a E^n(b)` とする。
各HomでEは冪零なので多項式族になる。filtration `4(j-i)−Hweight` は正で、
随伴次数付きは古典代数。この有限filtrationとbar複体が全複素fiberの
Koszul/AS/左右noetherianを証明する。一次類は `−H∧E≠0`。
Cartan scalingで非零fiberは互いに同型。第一関係のdetは
`−3t z0/8 · (Q+t z0z1) · (Q+t z0z1+6t²z0²)`、`Q=z0z2−z1²`。
古典で恒等零、非零fiberで非零なのでindexed非同型を直接検出する。
係数 `z0³z2²` は `−3t/8`。道順序の逆twistは `E^n⊗H^(falling n)` であり、
合成順序の `H^(falling n)⊗E^n` と取り違えない。`check_jordanian.py` が全行列を照合する。

無標識の非古典性も主稿 `jordanian_invariants.tex` で証明した。
Aff代表 `(f,g,h)=(0,0,x²)` でJacobi微分rank19、sl2軌道rank2。
四頂点relative normalized Hochschild complexは次数0..3で有限自由。
単位を残して古典微分の可縮部分を消去するとrank `(1,3,21,23)` の最小複体となり、
そのgeneric二微分rankは少なくとも2と19、和は21以下なのでちょうど2と19。
Cartan scalingでgeneric fiberをB1へ移し、実際のHH次元 `(1,1,0,4)` を得る。
これは750×233等の全Hochschild行列を直接計算した結果ではなく、有限複体と一次項の証明である。
HH2=0から有限threadは形式剛性を持つ。非零点の標準tailsへDDLを再適用し、
indexed AS変形とGrothendieck tails圏のAbel変形も形式剛である。HH1=1の自己同型は残る。
ELOのtails theoremにより無標識のqgr・導来圏も古典圏と非同値となる。

非零Jordanianの軌道は、小さい方の104次元テンソル成分の開軌道であり、
この成分はその軌道閉包である（`thm:classical-algebraic-components`）。
従ってJordanian族は孤立した明示例にとどまらず、その成分の一般点を記述する。
特殊線型群 `G_s=SL5×SL3×SL5×SL7` のJordanian軌道閉包は二軌道だけである。
古典軌道はKempf–Nessにより閉じ、Lunaの商一点に対する大域sliceは二次元になる。
`H°=PGL2` の非固定一次元軌道はP1なのでaffine slice内に入らない。
このことがJordanian103次元軌道と古典101次元閉軌道を尽くす。
横断曲面は `Spec C[x²,xy,y²]`、Jordanianの連結SL安定化群はGa。
GL軌道閉包の半安定部分も古典・Jordanianの二軌道だけである
（`thm:jordanian-semistable-boundary`）。残る境界問題は不安定AS点の有無。
有限成分群の作用そのものは分類していない。

半安定性への一般的な近道の障害として、標準数値型とは別の
`(C²)^⊗4` のtensor `w=yxxx+xyxx+xxyx+xxxy` を考える。
全ての一因子flatteningはrank2で、apolar構成は長さ4のFrobenius代数を与えるが、
各因子の `diag(t,t^{-1})∈SL2` はwをt²wへ送るため不安定である。
二次のapolar関係は `yy=0, xy−yx=0` であり、これだけでは四次のxxxxを殺せない。
したがってapolar代数は二次でなく、標準ASの例ではない。
この例は全支持とFrobenius性だけでは半安定性を導けないことを示す。
V5型の不安定AS境界を除くには、正確な階数と二次Koszul正則性を使う入力が必要である。

## 6. Grassmann成分と八次元の分類問題

古典点の完備局所環は、102次元の滑らかな軌道方向とJacobi完備錐の積となる
（`prop:classical-formal-product`）。古典点を通る代数的テンソル成分は
正確に二つで、次元は113と104である（`thm:classical-algebraic-components`）。
この二つという主張は古典点を通る成分についてであり、全rank locusや
全AS locusに他の大域成分がないと結論していない。

大きい成分の一般軌道の余次元は8である。Poisson側では、非零Grassmann点の
軌道微分の階数をsとするとcohomology次元は `(1,3−s,11−s,13)`、
一般点ではs=3（`cor:grassmann-poisson-cohomology`）。
実際の量子化側でも一般の有限threadのHH次元は `(1,0,8,13)` となる
（`prop:generic-grassmann-hh`）。

| 圏の型 | 有限threadのHH次元（次数0,1,2,3） |
| --- | --- |
| 古典V5 | `(1,3,21,23)` |
| 非零Jordanian | `(1,1,0,4)` |
| Grassmann成分の一般の実際の量子化 | `(1,0,8,13)` |

標準tailsのtiltingを介して三つの型は導来圏として区別できる
（`cor:three-derived-types`）。Grassmann成分の異なる一般点同士について、
標識を忘れた圏の同値や導来同値をこれだけで分類できるわけではない。

大きいGrassmann側の候補入力はF6内の二次元pencil。
Beauvilleの行列式表示は平面五次曲線Cとdegree5のH0=0の線束Lを含むため、
detだけから一般netを復元しない。AS条件がLと残りの関係を決めるかを調べる。
古典netのqはprojected Veroneseを与え、IKTTの既知記述と比較できる。

二つの二元六次形式のBezout写像Bは `∧²F6 ≃ Sym⁵F2` を与える。
`z=(s1t1,−s0t1−s1t0,s0t0)`、`Δ=4z0z2−z1²`、
`L=∂0∂2−∂1²` の規約でdet微分は `c T B`、`T=1−ΔL/24` である。
`F10,F6,F2` 上の相対倍率は `(1,1/4,−1/6)`、既存pivot基底では `c=−1296000`。
逆は `T^{-1}=1+ΔL/6−Δ²L²/24`。`check_determinant_geometry.py` が21×21全係数を照合する。
`B^{-1}T^{-1}P` の階数2はGrassmann方向を認識し、その像が元のpencilである。
conic方向は `P=Δ²ℓ`、ℓが対角conicの接線となる場合。
これは古典点での一次の積分可能性であり、高次の明示量子化写像ではない。
補正なしでは、`e0∧e3` のdet方向はB逆像で
`3(e0∧e3+e1∧e2)/4` となり階数4である。従って同じconicに対する
Poncelet条件を未補正のdet五次式へ直接課してはいけない。

## 7. 次の着手と避けるべき飛躍

1. **有限なAS認識条件。** 標準AS性は39次元threadの3-RI性と同値になった。
   `F=ν^{-1}[3]` の全反復F^mBが加群となる条件を、有限回の行列条件へ縮める。
   `check_serre_recognition.py` は第一段の双対Koszul複体の三階数
   `(179,1429,1801)` と最終cokernel1097を検算する。
   各段階の開条件U_mは明示的だが、その可算共通部分の有限段階での安定化は未証明。
   `Π4(B)` のnoetherian性は別条件として保つ。78次元Frobenius代数は
   `Triv4(B!)` と同定される。一方、二次PBW証明書はこの数値型で不可能である。
   中央の三本の矢を通る二次単語の個数をr,sとすると、各成分≤5、
   合計5と10なのに三次のnormal word数r・sを7にする必要があり、これは起こらない。
   標準threadとその双対の両方に適用できる。三次以上のGröbner基底や、
   随伴次数付きが古典代数となるfiltrationの構成はこの障害では排除されない。
   `r=(1,2,3,1)` はinverse Serre作用で不変、Serre作用で符号が変わるので、
   projectiveが反復でinjectiveになる3-RFの枝は数値的に排除できる。
   3-hereditaryまで示せれば3-RIだが、Euler行列のunipotenceだけでは
   異なるcohomology次数の相殺を排除できず、全反復条件は残る。
2. **二つの既知成分の幾何学的分類。** 小さい成分では不安定な境界のAS性を調べる。
   一般第一関係では有限個のrigid completionを列挙する。
   大きい成分では八次元の商をpencil・平面五次曲線・cokernel線束等の
   データで記述し、同型条件を具体化する。第一netの有限completionと
   detの局所座標を使うが、detだけを大域完全不変量にしない。
3. **全体の成分と標識忘却。** 古典点を通らないAS成分の有無を調べる。
   indexed同型、traceの選択、Zhang twist、helix mutation、Abel圏同値、導来同値を
   区別し、39次元の標識付きthreadの完全不変性から無標識の完全分類へ飛躍しない。
4. **明示的構成と先行性。** 決定した非被約形式モデルを保持し、実際のtensorとの
   高次座標変換を具体化する。既知一般理論と具体的帰結の先行性を照合し、公表の中心を確定する。

## 8. 定義・先行性・依存

`A_5` は標準二次Koszul AS型。一般のnoetherian性は未決なので三様体には
`A_5^noeth` を用いる。全標準tailsを保つqgr同値からは、AS Ext^0,1消滅による
飽和性を使ってindexed algebraを復元できる（主稿 `cor:marked-as-reconstruction`）。
Euler degree40の内在的minifoldとの比較は標準threadの存在を含む。
一周期graded表示は現行矢次元と一致しないが、別偏極・Veroneseによる表示を排除しない。

基礎helix/AS/qgr、古典HH、Poisson被約分類、一般formality・変形比較・Jordanian公式、
Borel不動点定理、Artin近似、stable noetherian性の一般定理は既知。
本稿の具体的な適用、全係数計算、有限不変量、局所det座標、全radicalと成分・HHの
具体的帰結について、先行性の網羅的確認は未了である。
他研究の未公表結果への証明上の依存はない。[文献確認](literature.md) を参照。
