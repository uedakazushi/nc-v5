# nc-v5：現行研究ノート

2026-12-12 / v0.613。最初に [研究方針](../00_research_plan.md) を読む。
証明の正本は [主原稿](../papers/nc-v5.tex)。ここには次の研究に必要な補足を置く。
完全分類の主軸は、全第一net上の有限候補空間を幾何的に層別化し、残ったcompletionの全次数AS性と左右Noetherian性を判定することにある。
古典GIT fiberは同変な代数的模型と軌道分類を持つが、全AS対象がこのfiberに入るとは証明していない。曲面拡張は§6の補助構成として維持する。

## 構造研究の現在地

証明は主稿の `structural_moduli.tex`、`brill_noether_completion.tex`、`serre_finiteness.tex` を正本とする。
- `prop:v5-corner-flatness` と `cor:v5-corner-serre`。右次数付き coherent 性と相対完全性の下で、一つの頂点の整域性から全次数自由性を得る。対角余因子の 1 での値 40,160,360,40 が必要な四次増大を保証する。両側の相対最高次微分で torsion をその頂点に移す。一般点 AS の各既約閉部分族の滑らかな稠密開集合での仮定は未証明。
- `thm:v5-goldie-ranks` と `cor:v5-goldie-overlap`。片側 Noetherian、反対側次数付き coherent の AS 折り畳みで半素性を得た後、Q(1) の転置核と斉次右イデアルの局所化の長さにより商環の単純性と行列次数七を得る。頂点0,3を経る二次関係が単純テンソルを含まないことを必要条件として使える。一般の AS 点で二つの有限性条件を仮定しない主張はしていない。

- `thm:classical-fiber-saturated-neighborhood`：scalarを固定したTの古典商点の飽和開近傍で、成分は112/103次元の二つ、特異集合の台は古典Gs軌道。scalarを戻すと非古典fiber点はambientで滑らか、局所次元113/104。第三成分の接合はこのfiber全体と適切な飽和近傍の外に限られる。
- `cor:classical-fiber-all-grassmann-hh`：九標準形の八行は全点HH=(1,0,8,13)、(1,0)行だけHH=(1,1,9,13)。後者はGa stabilizerを持つが形式横断面は滑らかな9次元。非還元安定化群にLuna sliceを再適用したわけではない。古典・Jordanianを含む四つの導来非同値型がある。
- `thm:classical-coarse-nilradical`：Rを自然Jacobi環、B_GをGrassmann錐のPGL2不変環とすると、R^PGL2は非標準的に `B_G ⋉ C²(-4)`。nilradicalの不変部分は次数4に二次元だけで、極大idealが消す。被約完備粗商は八次元の整域。古典fiberの全軌道を一つの粗商点へ潰すため、二成分というindexed問題と混同しない。
- `prop:serre-constructibility-criterion`：ASの構成可能性、開性、一様有限Serre停止は同値。有限étale候補の個数上界だけではこのどれも従わない。全次数flatな族で有界Koszul複体のhomologyを有限生成と示すことが具体的な短縮目標（`lem:graded-homology-finite-test`）。右graded coherentは十分条件だが、各fiberのNoetherian性から共通開近傍のcoherenceを自動的にspreadしない。
- `prop:incidence-as-brill-noether`：P²=P(B*)上の `F=[R O(-2)→A O(-1)]`, `E=[U O(-1)→W Ω¹(1)]` に対し、RΓ(F⊗ᴸE)は接合行列Φの二項複体。detM=0でもperfect objectとして成立する。MとNの行列式曲線は互いに双対な平面上にあり、EをdetNの余核線束とはしない。
- `thm:petri-hochschild-formula`：Koszul HH複体は全incidence上で次元(4,59,100,49)。両netがSchurなら正次数部分は `pgl₃→Ext¹(F,F)⊕Ext¹(E,E)→Hom(K,Q)` の(8,52,49)に縮約できる。全Petri微分βの階数をr、残余安定化Lie代数の次元をhとするとHH=(1,h,44−r+h,49−r)、特にHH³=cokerβ。両方向が剛なら、二つの26次元Petri像の交わりIに対して `0→HH¹→pgl₃→I→HH²→0`。これはcochain複体の同定であり、dg Lie構造の比較は主張しない。
- `thm:two-petri-completion-tests`：滑らかな五次曲線Cとacyclicな次数5線束L、rank5・c₁=0・c₂=5の束Eに対し、G=L⊗E|Cはχ=0、h⁰=h¹=7。第二剛性はboundary-Petriの49→26の全射性と同値。第一剛性にはtrace-Petriの49→6の全射性が必要で、これはPicard方向の剛性との同値に限る。二写像の個別の全射性から直和への全射性を結論しない。評価像の直交や全切断を含むH¹=0の部分束がある場合は排除できるが、実際のnet由来の新しい非空stratumの全排除はまだ実施していない。

古典点での非被約構造、有限candidate、二つのknown componentsを保持して進める。飽和近傍の全点がASであるとは証明しておらず、一般AS/Noetherian認識と連結成分全体の被覆は未解決。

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
第一関係を固定したrank18 locusをY_Rとし、第二関係SをGrassmannianの点として扱う。
`jordanian_completion.tex` の `lem:completion-finite-gates` では、支持条件を加えないY_R上でも
生成されたC加群MのEndが通常の三矢Kronecker Endと一致し、
Ext1がY_Rの接空間をGL(V2)軌道で割った商と一致することを示す。
従って通常のSchur性と相対剛性のlocus W_Rは有限個の自由なPGL5開軌道の和である。
古典第一関係ではMへSL2作用を持ち上げると五次元頂点表現は
`F4, F2+2F0, 5F0` に限られ、合成の全射性とoverlap7が古典候補だけを残す。
この議論は未知の点のAS性を使わず、全rigid Schur completionを一軌道に分類する
（`prop:classical-rigid-schur-completion`）。
Jordanian側も相対逆twistにより同じ一意性を持つ。一般netの存在・個数は未決。

有限認識に使う二つの線型写像は、商写像Nの基底を残すと
`Θ_N:(X,Y)↦(YN_j−N_jX)` と
`Ψ_(R,N):δN↦π(ΣM_j⊗δN_j)|kerΦ` である。
サイズはそれぞれ75×50と49×75で、Schur性・相対剛性はrank49・rank26に同値。
古典・Jordanianの両第一関係ではこれらがAS性の必要十分条件となり、Noetherian性も従う。
SをGrassmannianの点として保持した軌道次元24と、Nの商基底を含む軌道次元49を区別する。
一般第一関係で同じ二条件がAS性に十分かは証明していない。

`serre_corner_reduction.tex` の有限交差の補題は、incidence上で
`End_Kr(M)→K_0^(4)`、`End_Kr(N)→K_3^(4)` の自然な単射を与える。
対応する三次overlapが最小なら同型である。四次の両次元が1なら既に両netはbrickであり、
二次Frobenius性はその十分条件である。従って二次locusではrankΘ_M=rankΘ_N=49は自動的。
一方、両方向の剛性は追加条件である。第一Serre複体のcornerをRHom(I_a,E_b)とすると
`Ext¹(I_0,E_0)=End_Kr(M)/C`、`Ext²(I_0,E_0)=Ext¹(L_-,L_-)`、
`Ext¹(I_3,E_3)=End_Kr(N)/C`、`Ext²(I_3,E_3)=Ext¹(L_+,L_+)`。
両末端の項次元は(1,25,50,49)で、二次locusでは次数0,1,2での完全性がrankΨ_M=rankΨ_N=26と同値になる。

下三角6cornerのExt⁰/Ext¹は常に零で、Ext²の次元は
`(k1−5,0,0,k2−3,0,k3−5)`（順序 `(1,0),(2,0),(3,0),(2,1),(3,1),(3,2)`）。
従って二次性で自動的に消滅する。両剛性も課した後で残るのは
`(1,1),(2,2),(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)` の8cornerである。
さらに四対角のExt0/1は全て自動消滅し、Ext2は四次の関係配置X,Y,Zの分配欠損
`Δ_i=(Y∩(X+Z))/((Y∩X)+(Y∩Z))` に同型となる。
四次商次元は `(23,83,183,23)+(δ0,δ1,δ2,δ3)`、両端は `δ0=26−rankΨ_M, δ3=26−rankΨ_N`。
従って内部対角には四次商次元83/183の二条件だけが残る。
六つの上三角cornerは内部次数5,6,7の周期境界を横切るKoszul複体であり、
全cornerのExt3は `A^(2)_{a,b+4}` に一致する。
二次性と両剛性からの残余条件の自動性・相互独立性・全反復への伝播は未証明。
主稿 `lem:cut-koszul-serre-corners`、`prop:diagonal-serre-distributivity` に直接証明がある。
`check_serre_corners.py` は両Schur微分、EndのK4内での実際の像、両末端と下三角を検証する。
非AS境界w_badではfirst gate=(49,9)、second=(45,20)、四次overlap=(1,1,1,5)である。

`finite_candidate_space.tex` はこの有限性を全第一net上の一つの候補空間にする。
`X=Gr(5,15)`、rank18のincidence内のrigid Schur locusをWとすると、
任意の基底上でもPGL5の安定化群schemeは自明であり、
`C=W/PGL5→X` は有限型・準分離・準有限・非分岐の代数空間となる
（`thm:universal-finite-candidates`）。支持条件を課した部分空間が全AS対象を含む。
各候補は50次元第一net chartのétale近傍上の23正則関数で記述できる
（`prop:all-candidates-twenty-three-equations`）。これは23式が独立な正則列であるという主張ではない。
被約なXを有限個の局所閉層に分けると候補空間の制限は有限étaleとなり、
候補数は構成可能かつ一様に有限である（`cor:candidate-finite-etale-strata`）。
具体的な層と次数・上界は未列挙であり、C全体の有限性・平坦性・被約性は結論していない。

固定Rでは有限候補の各非AS点があるSerre判定で脱落するため、ある有限段m(R)でAS候補が確定する
（`prop:fixed-net-serre-termination`）。これは存在論的な停止であり、
計算中に停止を認識する方法や、一様な段数上界は与えない。
候補数の上界は厳密な減少の回数を抑えるだけで、最後の脱落までの待ち時間を抑えない。

古典第一net自体にも有限認識がある（`net_geometry.tex`）。
`det M=0` の21係数と、全四次minorの係数行列 `C4(M):15×25` のrank15が必要十分。
これによりP2全体でrank4となり、核・余核直線束からArtin Gorenstein環の
最小分解 `0→P(−5)→P(−3)^5→P(−2)^5→P` を得る。
Hilbert関数(1,3,1)の非退化な積と最小分解の一意性が古典netを回復する。
この行列分類自体は既知文献に含まれる。自己完結な証明とASへの適用は
`prop:constant-rank-four-net`, `cor:classical-net-finite-recognition` を参照。
`check_net_geometry.py` のM_dropはdet恒等零・一般rank4だがrank≤3へ落ち、
C4のrankは10である。det恒等零だけでは古典netとは認識できず、この例のAS completionは未確認。

### 第一netの層別化に保持するデータ

`determinantal_sheaves.tex` の `prop:determinantal-acyclic-sheaf` は、
det M≠0の5次正方線型行列を、P2上の純1次元層Fで
`χ(F(t))=5t, H0(F)=H1(F)=0` となるものに対応させる。
左右の定数基底変換と層の同型を合わせるとgroupoidの同値であり、
最小分解は `0→O(-2)^5→O(-1)^5→F→0`。
これはBeauvilleの既知の線型行列式表示の理論の適用である。
曲線はFitting idealで記録し、detの零集合を被約化しない。
滑らかな五次曲線Cでは `F=i_*L, L∈Pic^5(C)∖Theta`、
転置は `L↦K_C⊗L^{-1}` となる。特異・可約・非被約曲線も純層の記述に含む。
非被約曲線では一般rank1とは限らず、
`diag(z0,z0,z1,z2,z0+z1+z2)` の層は反復する直線上で一般rank2である。
netの三変数全支持と残りのincidence条件を別に課す必要があり、
この層条件だけでAS性は保証されない。

det M=0で一般rank4の場合、定数の左右kernelがないという支持条件の下で
`adj M=h u v^t`、原始kernelベクトルの次数a,bは正、`a+b+deg h=4` となる
（`prop:rank-four-net-kernel-degrees`）。
UFDによるこの分解だけでは六型が現れるが、二次Frobenius locusではさらに制約される。
`first_net_stability.tex` は次元(5,5)の三矢brickから半安定性を導く。
部分表現P=(s,t)、商Q=(5−s,5−t)でs>tなら、brick性からHom(Q,P)=0、
非分裂性からExt¹(Q,P)>0。しかしEuler形式
`χ(Q,P)=5s−10t−s²−t²+3st` は全15ケースで非負となり矛盾する。
χ=0の場合も拡大の分裂から排除し、安定性までは結論しない。

Atkinson–Lloydのprimitive core分解とAtkinsonのrank3分類をこの半安定性へ適用すると、
一般rank≤3は排除される。三次元以下のmatrix spaceにはrank3のprimitive coreが入らず、
rank2 coreは3×3 skewで、残りのblockは必ず縮小部分空間を与える。
線型右核があると `[K3 C;0 Q2]` に表示でき、det Q2≠0、hはdet Q2を割る。
両側線型ならCを定数shearで消せるため直和となり、brick性に反する。
従って残る型は `(1,2),(2,1),(1,3),(3,1),(2,2)` の五つである。
(1,2)では商のconicは可約・非被約であり、(2,1)にも転置した条件を課す。

hはrank≤3への因子的退化を記録し、u,vの基点は別に保持する。
古典一定rank4型は `(a,b,deg h)=(2,2,0)` で両kernelが基点を持たない場合であり、
次数とbrick性だけでは足りない。M_dropは型(1,2,1)、h=z2、Θ_Mのrank49であり、
3+2 blockの商はdet Q2=−z2²となる。これは半安定だが安定でない例である。
もう一つの試験例M_cycは、z0(E01−E10)+z1(E12−E21+E34−E43)+z2(E23−E32+E40−E04)。
核u=(z1²,z2²,z0z1,z1z2,z0z2)、adj=uuᵗ、Θのrank49、四次minor係数rank12。
[1:0:0]でrank2となるため、(2,2,0)のSchur netでも古典型ではない。
M_cycとM_dropのrigid Schur/AS completionは、いずれも全不存在を証明済みである。
M_dropには追加制約がある：rankΦ=18ならr=rankN2は2,3,4。
NがSchurでdetN≠0ならKoszul flatteningのrank≥11からr=4も除かれる。
従って第二det五次曲線は[0:0:1]に重複度≥2を持ち、滑らかな第二detを持つcompletionはない。
`prop:rank-drop-completion-singularity` が証明、`check_first_net_stability.py` が
block恒等式・正規化後のrank=10+rank[A,B]の普遍多項式恒等式を検算する。
剛性も課すと `prop:mdrop-rigid-determinant-four-types` により非零detNは
`c(z0+i z1)^a(z0−i z1)^(5−a)`、a=1,2,3,4に限られる。
N0=IにするとN2はrank2/3の冪零行列で、Jordan型は(3,1,1),(2,2,1),(4,1),(3,2)。
detN恒等零・generic rank4の枝は `thm:mdrop-no-singular-completion` で全排除した。
非零det枝も `thm:mdrop-no-rigid-completion` の全重み付き表示の排除により閉じた。
これらの全排除を用い、下記の線型核候補、一般の(2,2)型、det≠0の純層に対し、有限候補被覆の存在・次数・退化を求める。

scalar商 `Q=ell I2` の線型核型は第一netとして二軌道に分類できる
（`prop:scalar-quotient-two-orbits`）。`Ext1(Pell,K3)=P2/ell P1` は二変数二次式の空間であり、
拡大 `e:C²→Ext1` がrank2であることとSchur性が同値。
GL2商で二次式のpencilとなり、基点なしの `⟨z0²,z1²⟩` と
共通因子を持つ `⟨z0²,z0z1⟩` が二軌道を尽くす。M_dropは前者で、全AS completionを排除した。
後者も、追加導分v∂uを用いる `thm:scalar-quotient-no-rigid-completion` により全排除した。

### 線型核第一netの全分類と剛な補完の全排除

`linear_kernel_extensions.tex` の `thm:linear-kernel-first-net-classification` は、
定数の左右・矢基底変換の下で、線型原始右核を持つ全Schur第一netを尽くす。
商Qは以下の五型であり、両方向Hom(K,Q)=Hom(Q,K)=0、Ext¹(Q,K)は常に六次元である。
K部分表現は内在的に一意なので、拡大の全群作用による分類はnet自体の分類となる。

| 商 | 拡大の記述と全軌道 |
| --- | --- |
| scalar `wI2` | 二元二次式のpencil。基点なし・共通一次因子の2軌道。両方のAS補完を全排除済み。 |
| Jordan `wI2+uJ` | 二元二次式の組(f,g)、Schurはf≠0。Borel作用とgの平行移動により8軌道。 |
| 分裂 `diag(u,v)` | 二直線上の非零二次式の独立な射影類。各4型の順序なし対で10軌道。 |
| 非分裂 `[[u,w],[0,v]]` | f(v,w)二次・g(u,w)三次、g(0,w)=−wf(0,w)。18型と2つの一変数族。 |
| smooth `[[u,v],[w,−u]]` | 二元五次式F。全非零射影形式をPGL2で割る。5型・1つの一変数族・1つの二変数族。 |

合計43個のパラメータを持たない型・3一変数族・1二変数族。
連続族の有限同一視は本文に明記し、有限型が他の族の閉包で孤立するとは主張しない。
(1,2) と (1,3) の全てに対し接合階数18で両方向に剛な Schur 対は存在しない。`cor:linear-kernel-residual-two-and-one` までで二型と一つの一変数族に絞り、`thm:linear-kernel-complete-exclusion` で最後の候補も排除した。
核次数(1,2)はscalar2型と、非分裂商の
`(0,u³),(0,u²w),(0,uw²),(0,uw(w−u)),(v²,0),(vw,0)` の6型だけ。
(1,3) 自体は35型と3一変数族・1二変数族である。転置で左線型核も尽くす。
対の交換と同時転置で両 net の左右を覆う。
全商のHom/End/Ext、有限作用式、全標準形とadjugateは
`check_linear_kernel_extensions.py` で記号的・有理数上に検算する。

交差商の(1,2)六型は上の順にM1,…,M6とする。
`cross_quotient_completions.tex` の `thm:cross-five-no-rigid-completion` はM1,M2,M3,M5,M6を全排除する。
六型全てのdetN=0枝は `thm:cross-six-no-singular-completion` で閉じた。
核が一次なら矩形Koszul blockのrank14と正則商のrank下界6からΦ≥20。
二次核のspan≤3は縮小部分空間を生む。span4は二段scalar block構造から普遍的にΦ≥14+3+3=20。
span5は矩形rank23–25と十個の35×6行列の単射性からΦ≥19。
全対角作用のある場合の19+10拡大代表は補助節に保持し、`--invariant-table` で検算できる。

非零detではM1,M5は二つの加法的対称性から全排除。
M2,M3,M6は538重み型→64型→328二重重み型→88線型族で全てを覆う。
`[S,B]=B²` を課し、各線型消去 `ax+b=0` で `a≠0` と `a=b=0` の両枝を残し、
Φの19次minorが消える全境界も再帰的に処理する。全rank18枝でΨ_Nの上界は順に23,21,24。
有理関数の分母の非零条件を保持することが、再現コードの被覆の完全性に必要である。

M4=(0,uw(w−u))も、`thm:cross-last-invertible-u-exclusion` によりN_u可逆の全枝を排除した。
N=(I,B,C)ではrankΦ18が `rank[C,B]+rankB+rankδ=3` に等しく、
δは `C(C−I):kerB→coker[C,B]`。rankB1はcyclicな二primary部分へ分けて排除する。
rankB2では重み二段・三段だけとなり、二段はSylvester写像とcyclic vectorで矛盾、
三段は半単純性の矛盾またはtraceが変わる固定Mの変形でΨ_N≤25となる。
残る非可逆枝では以下の六チャートを使う。 安定化群は第二側のu軸を保つので、
座標変更によってN_u可逆と仮定してはならない。

この残余ではw∂vの持上げからdetNはu,wの二変数式である。
`det(N_u+cN_w)` は次数5以下の非零多項式なので、`c=1,…,6` の少なくとも一つで可逆になる。
固定c=1のchartだけでは全被覆ではない。`R=N_u+cN_w`、
`P=R⁻¹N_u,Q=cR⁻¹N_w,B=R⁻¹N_v` と置くとP+Q=I、第二係数は `(P,B,Q/c)`。
持上げを正規化すれば `[T,P]=0,[T,B]=B,[T,S]=S,[S,P]=BP,[S,B]=B²` となる。
Tは半単純であり、Bの斉次Jordan鎖は連続した重み区間になる。
隣接blockが零の直和表示を除くと、段数2/3/4/5に対して6/11/6/1、合計24表示で全てを覆う。
`S=TB+Z` と書けば `[Z,B]=0,[T,Z]=Z`、Zの係数は高々6個。
Pは重み零で、残る持上げ式は `((T−I)B+Z)P=P(TB+Z)` である。
detP=0とともに、`g_c(P)=P(1−P)(1−(c+1)P)` を用いて
`rank[P,B]+rank(BP)+rank(g_c(P):kerBP→coker[P,B])=3` を課す。
特にrank g_c(P)≤3が必要。三根0,1,1/(c+1)は全六chartで相異なる。
`cross_quotient_models.py` の `residual_models()` が24表示を生成し、
`check_cross_quotient_nonsingular.py --residual-models` が数と持上げ恒等式を再現する。
命題 `prop:cross-last-rankone-all-charts` により rankB=1 は全六chartで排除済み。
二段の巡回 block では接合階数が指定根との gcd で決まり、gcd を保って余分な一次因子を動かすと
rankΦ18 を保つ非自明な trace 変形が得られる。二段の rank(BP)=2 も
`prop:cross-last-two-level-bp-two` により排除済み。rank一の可換子を固定し、
Sylvester 逆写像で B を動かして接合条件を保つ。rankB=0 は Schur 性に反する。
定理 `thm:cross-last-two-level-exclusion` により残る二段も全排除済み。
3→2 で可換子が階数一なら、Sylvester 方程式から rank(BP)=2 が従う。
他の枝では像の位置を保つ Sylvester 変形、または商の像の中での固有値変形で剛性を破る。
五段は `prop:cross-last-five-level-exclusion` で排除済み。
四段の両端点型は `prop:cross-last-four-level-endpoints` で排除済み。
定理 `thm:cross-last-four-level-exclusion` で内点型も排除済み。
命題 `prop:cross-last-three-level-endpoints` は三段の (3,1,1)・(1,1,3)・(2,1,2) を排除する。
命題 `prop:cross-last-three-level-middle` は中央の Jordan block を扱い (1,3,1) を排除する。
命題 `prop:cross-last-three-level-invertible-edge` は二次元間の B block が可逆な枝を排除する。
命題 `prop:cross-last-three-level-rank-one-edges` が次元列 (1,2,2)・(2,2,1) の階数一の隣接 block を排除する。
定理 `thm:cross-last-no-rigid-completion` により M4 の全枝が閉じる。

二重直線商と分裂商については `prop:jordan-split-partner-rank-bound` を使う。
全18型で rankΦ(M,K)=13。最小階数3の12型では、階数十八の特異相手は両側とも五成分独立な二次核を持つ。
最小階数2の6型では階数二の点が一意で、線型核を持つ相手の商は可約であり、
少なくとも一方の対角一次形式がその点を表す。
分裂商に対する `prop:split-quotient-separate-tangent-obstruction` は、二つの拡大成分に
それぞれ第一方向の剛性を課す。N_u, N_v はともに非可逆で、β=6 なら両係数の核次元は二以上となる。

定理 `thm:no-pair-of-linear-kernels` により、両 net の線型原始核と両方向の剛性は両立しない。
階数二の点を互いの商の一次因子に合わせると、二重直線・分裂の四組に同時正規化できる。
同じ向きでは一次接合式だけ、逆向きでは残る双線型 corner を加えても自明でない拡大変形が残る。
`check_paired_linear_kernels.py` が商の四組・両向きで階数と接合式を再現する。
定理 `thm:no-linear-four-component-partner` により、線型核を持つ第一 net と対になる特異な第二 net は両側とも五成分独立な二次核を持つ。
四成分の場合は scalar–Koszul–scalar 三角表示を使い、階数二・三の点に合わせた二つの順序を検討する。
`check_four_component_partner.py` が隣接拡大と最終 corner の式を全係数境界で検算する。

定理 `thm:jordan-split-no-singular-completion` が二重直線商・分裂商の特異相手を全排除する。
双対階数一の基点を安定化導分で制限し、行超平面を矩形 incidence の左核で検査する。
階数十八が残る座標点の例外はすべて一次左核を持つ。
系 `cor:jordan-split-three-full-exclusions` は二重直線商1・2と分裂商{0,0}の非零行列式枝も排除する。

定理 `thm:cross-smooth-no-singular-completion` で非分裂二直線・smooth商の特異補完も全排除する。
非分裂商では非座標点の基点は商 block だけで排除でき、座標点の例外は十二型・二族の矩形計算で閉じる。
smooth商では基点の dual conic 上・外の二軌道とも商 block の階数は十分大きい。
系 `cor:cross-v-square-u-cube-exclusion` は非分裂商 (v²,u³) の非零枝も排除する。
系 `cor:linear-kernel-partner-nonsingular` により、線型核のある第一 net では第二行列式が非零となる。

命題 `prop:diagonal-thin-completion-exclusion` により、全対角作用を持つ二重直線商2型、分裂商5型、
非分裂商1型では、第二 net の全重み空間が一次元の枝を全排除する。
重み支持は二部格子に置ける。木の完全マッチング3732支持と、閉路300+3支持を生成し、
全域木の外の係数は一変数または二変数として全特殊化を検査した。
命題 `prop:diagonal-rank-one-block-completion-exclusion` により、重複重みがある場合も全非零ブロックが階数一の枝を全排除済み。
軌道次元と階数一行列の層の次元から重みは二次元までで、局所の二方向・三方向を正規化して全表示を生成する。
定理 `thm:diagonal-eight-no-rigid-completion` は階数二以上の残余を閉じる。
二次元間の可逆 block を縮約し、最高二変数の表示の全例外曲線を処理する。
三次元重みは75支持で Euler 形式1。15支持は一般点で非Schur、60支持は開軌道代表の階数・剛性で排除する。

定理 `thm:smooth-quotient-no-rigid-completion` により滑らかな商は全排除。
偏差の像二次元を不変として固定し、$[A,R]$ の像直線を巡回基底で正規化すると、固有値の重なりと商の非巡回性を許す22次元族になる。接合写像の階数上界を閉性で延長し、第一方向で剛なら第二方向に少なくとも二次元の変形を構成する。
定理 `thm:smooth-two-nontangent-lines-exclusion` は非接線因子が二本ある場合を重複度込みで全排除する。その段階で残る五直線配置では少なくとも四本が接線で、重複直線は接線に限る。非零固有空間で偏差の階数を使い切るときの分解と、二次元・三次元の巡回族上での接合階数上界の閉性を用いる。
定理 `thm:smooth-rank-one-product-full-exclusion` は第一・第二両方向の剛性を用い、Jordan 境界を含む積の偏差階数一の枝を全排除する。残る条件は交換子階数一・積の偏差階数二・接合写像零であり、第二行列式は五直線の積で少なくとも三本が接線となる（`cor:smooth-second-determinant-line-arrangement`）。
smooth 商の rank 一摂動では `lem:smooth-rankone-primary-cyclic` により A は巡回的で、各 primary 部分で r または s が巡回的である。
`prop:smooth-rankone-repeated-lines` は行列式の重複度を最大非零モーメントから求め、それ以外の残余因子が被約であることを示す。
`cor:smooth-repeated-factor-shapes` により重複成分は直線だけで、非接線の重複は交換子階数一・積の偏差階数二の枝で二重に限り、残る三本は接線。
`cor:smooth-no-fifth-power-determinant` では五重直線を排除する。

任意の商について、第二netで評価したKoszul blockと商blockのcorankをκ,β、
接合写像 `δ_C:ker Q_N→coker K_N` のrankをγとすると、rankΦ18は `κ+β−γ=7` と同値。
detN≠0でN=(I,A,B)とすればκ=5−rank[A,B]≤4、rank Q_N+γ≤7となる。
拡大接空間への制限は `26−rankΨ_M≥6−rank(dδ_C)−dimEnd(Q)` を与える。
従って第一方向の剛性には `rank(dδ_C)=6−dimEnd(Q)` が必要であり、
`(7−κ)(7−β)≥6−dimEnd(Q)` も必要である。第二方向だけの剛性からこの式を主張しない。
証明は `prop:linear-kernel-extension-tangent-obstruction` にある。

交差商またはsmooth商の第一Mに対しては、第二Nの線型原始核を剛性・安定化群の仮定なしで排除できる。
三つの定数blockはdetΦ(K,K)=−2、rankΦ(K,Qcross)=5、detΦ(K,Qsmooth)=1。
Mの全点rank≥3と五商分類から、線型核Nに対してΦ≥20/21となる。
二次核span4も、4独立quadricsの一次syzygy次元≤4と半安定性から
4×4部分表現、その転置の線型核、二つのscalar blockを得て同じ下界になる。
従ってdetN=0の残余は、**左右とも二次原始核の五成分が独立**な場合だけである。
この普遍排除は `prop:cross-smooth-no-linear-kernel-partner` と
`cor:cross-smooth-partner-five-quadrics` にあり、Mの拡大classには依存しない。

smooth商では `rank(I+BA)+γ=3−rank[A,B]`。
`smooth_quotient_completions.tex` はAが単純非零スペクトルを持つ全枝でΨ_N≤24を証明する。
rank一摂動 `B=(−I+rsᵗ)A⁻¹` では全961支持対のうち241対がSchurとなり得る。
181対は拡大分裂、40対は三つの評価が零、20対は四評価のうち正確に一つが非零という条件になる。
後二者には第一方向・第二方向とも二次元以上の変形が残る。
これらは全非零係数に対する証明であり、支持代表の有限計算だけからの推論ではない。

残るrank[A,B]=1,rank(I+BA)=2はCauchy表示となる。全対角零配置を四つのpartitionで尽くす。
2/3配置の拡大核は全点で一つの明示五次式の直線であり、
五固有値と二対角係数の七次元空間からP5への微分の核が二次元以上となる。
他の三配置では三つの評価条件が自由な二対角係数に依存しない。
六係数の接合公式と七変数の行恒等式を記号的に検算している。

さらに `thm:smooth-rigid-determinant-nonreduced` により、rigid Schur completionの
非零第二行列式曲線Dは必ず非被約である。
第一側のconic `u²+vw=0` に対し第二側の双対conicは `u²+4vw=0`。
双対conicを成分に持たない被約Dには一般のconic接線が横断的に交わり、単純非零スペクトルへ正規化できる。
双対conic成分自体は、rankcomm1の既知三角化とrank(I+BA)=1のtrace矛盾で排除する。
後者はAやBの半単純性を使わない。**恒等零と非被約の第二行列式が未処理の核心である。**

単純なrank条件で全線型核型を除くことには明示的な障害がある。
`ex:linear-kernel-full-incidence-nonquadratic` のCauchy例は
A=diag(1,2,3,4,5)、R_ij=1/(a_i−a_j) (i=1,2; j=3,4,5)、B=(−I+R)A⁻¹で与えられる。
full support・rankΦ18・両Θ49を満たし、第一netの五次式は
`F(s,t)=∏_{j=1}^5(s−jt)/120` なので五点は全て相異なる。
しかし両Ψは第一18・第二24、巡回次数3は(7,5,4,5)で非二次・非ASとなる。
二次性と両剛性を加えた十分性の反例ではない。
入力生成・全支持・非二次性まで `check_linear_kernel_incidence.py` で再現する。

### 五成分二次核の双対階数と二基点例

#### 仮定と双対階数の三分岐

`N` は一般階数四の 5×5 ternary Kronecker brick とし、原始右核の五つの二次成分は独立とする。その成分空間を `E ⊂ S²V` とする。`E` を消す非零の汎関数が与える対称双線型形式の階数は 1, 2, 3 のいずれかであり、これは矢の基底変換によって変わらない。

- **階数 3**：`E` は古典 net の五つの二次核と同値。一次 syzygy は五次元なので、target の全支持から `N` の五行はその全空間を張り、`N` は古典 net と同値となる。既存の `papers/sections/net_geometry.tex` と `scripts/check_net_geometry.py` の、非退化な `(1,3,1)` Artin 商と五次元 syzygy の証明・検算を適用できる。
- **階数 2**：`E = <u²,v²,uw,vw,w²>` と取れる。一次 syzygy は五次元で、標準行列の左原始核は `(0,w,0,-v,u)` である。従って左原始核は一次であり、「両側二次、両側五成分独立」の場合には入らない。
- **階数 1**：以下の全表示を持つ。両側五成分独立の例が存在し、rank-two point を持つ `M_cyc` だけには限られない。

階数 3 は既存結果の適用、階数 2 は今回の有理数上の直接検算である。以下の一般表示は一次 syzygy の明示計算と線型代数による証明であり、形式証明器による検証ではない。新規性は未確認。一般表示の論証も別担当が独立に読み直し、修正点は見つからなかった。個別二基点例の計算検証とは区別する。

#### 階数 1 の全行超平面

右核を

\[
 q=(uv,v^2,uw,vw,w^2)^t
\]

と固定する。その一次 syzygy 全空間の基底を行に持つ行列は

\[
 R=\begin{pmatrix}
 -v&u&0&0&0\\
 -w&0&v&0&0\\
 -w&0&0&u&0\\
 0&-w&0&v&0\\
 0&0&-w&0&u\\
 0&0&0&-w&v
 \end{pmatrix}.
\]

`R` の行は六つの独立な一次 syzygy であり、その全空間を張る。実際、`S₁E` は `u³` 以外の九つの三次単項式を張るので syzygy 次元は `15−9=6` である。`R` の行 0,1,2,4 と列 1,2,3,4 の 4×4 minor は `u³v` であり、一般階数は四である。従って固定した `q` を原始右核とする、target の全支持を持つ 5×5 net はすべて

\[
 N=HR,\qquad H\in\operatorname{Mat}_{5,6}(\mathbb C),\quad\operatorname{rank}H=5
\]

と書ける。左基底変換を除いたパラメータは `ker H = Cℓ`、すなわち `ℓ ∈ P⁵` である。これは矢の基底変換による同値をまだ取っていない表示であり、`P⁵` を同型類の空間と主張するものではない。

`R` の左関数体核の基底として

\[
 L_1=(w,0,-v,u,0,0)^t,\qquad
 L_2=(0,-w,w,0,-v,u)^t
\]

を取る。`ℓ=(ℓ₀,…,ℓ₅)^t` に対して

\[
 \alpha=\ell^tL_1=\ell_3u-\ell_2v+\ell_0w,
 \qquad
 \beta=\ell^tL_2=\ell_5u-\ell_4v+(\ell_2-\ell_1)w
\]

と置く。`ℓ ↦ (α,β)` は六次元線型空間の同型なので、`ℓ ≠ 0` なら両者が同時に零になることはない。従って `H` は `R` の一般点の像を一様に潰さず、`N` の一般階数は四である。

左核を計算するには

\[
 H^tp'=\beta L_1-\alpha L_2
\]

を解けばよい。右辺は `ℓ` と直交するため `im H^t` に入り、解 `p'` は一意である。右辺の成分は

\[
 (w\beta,\ w\alpha,\ -v\beta-w\alpha,\ u\beta,\ v\alpha,\ -u\alpha)^t
\]

であり、その成分空間は正確に `S₁<α,β>` となる。

- `α,β` が独立なら、この空間は五次元で共通因子がない。従って `p'` は原始二次左核で、その五成分も独立である。その基点は `α=β=0` の一点となる。
- `α,β` が従属なら共通一次因子を除いた左原始核は一次であり、成分空間は三次元となる。

従って両側二次・両側五成分独立の部分は、次の 2×3 行列が階数二となる開集合である：

\[
 \begin{pmatrix}
 \ell_3&-\ell_2&\ell_0\\
 \ell_5&-\ell_4&\ell_2-\ell_1
 \end{pmatrix}.
\]

この表示の各 `N` は brick でもある。自己準同型対 `(X,Y)` から `Xq = c q` が従い、原始性と次数より `c` は定数である。五成分の独立性から `X=cI`。六つの行 syzygy の独立性と `rank H=5` により target の全支持があるので `Y=cI` となる。

#### 右基点での階数

右核の基点は `p_u=[1:0:0]` であり、`R(p_u)` の像は `⟨e₀,e₂,e₄⟩` である。従って

\[
 \operatorname{rank}N(p_u)=2
 \iff\ell_1=\ell_3=\ell_5=0;
\]

それ以外では階数三である。

階数二となる部分で左核も二次五成分となる条件は `ℓ₀ℓ₄-ℓ₂² ≠ 0` である。v0.546 では、左核も五成分独立な二次核である開部分の軌道分類を確定した。パラメータを二次元ベクトルと二次正方行列に取り、左右基点が一致する場合は可逆行列のスカラー倍を許す共役類、異なる場合は二軌道を得る。右基点で階数二の軌道は跡零に対応し、`M_cyc` に等しい。同一基点の場合の非零行列式補完を全排除した。
v0.547 では異基点の `(e₁,E₂₂)` 型の第一束を二つのチャートで Smith 形 `diag(1,1,1,t,0)` にした。第二の重み別対角ブロックに適用すると接合階数は `20−dim ker N_u−dim ker N_v` 以上となる。一因子の非零第二行列式は最低・最高重み間の自己準同型で排除できる。
v0.548 では `N_u+sN_v` の六つの候補のどれかが可逆であることから、両端特異も含めて接合階数を十五と十次行列の階数の和に分解した。残る階数条件は原稿の圧縮行列の階数三である。
v0.549 では圧縮行列の右下ブロックが階数三の場合、左右の端点核を係数和の核へ単射で移す条件を得た。従って第二行列式には因子 `u−v` が必要である。
v0.550 では右下階数三かつ `N_u` 可逆の層で、三次元補空間上の自己準同型により零固有値が半単純な場合を排除し、第二行列式を `u³(u−v)²` の定数倍に限定した。
v0.551 では残る Jordan 型も共通自己準同型により排除した。転置と矢交換の対称性から、右下階数三では両端特異のみが残る。
v0.553 では右下階数三で両端とも単純根なら、中間空間の三つの係数ブロックの関係 `FG=GH=FH=0` から階数一自己準同型 `HF` が生じることを示し、その枝を全排除した。
v0.554 では重根側の余核と中間空間の写像から共通自己準同型を作り、片端だけが単純根の枝を全排除した。右下階数三では第二行列式は `u²v²(u−v)` の定数倍に限られる。
v0.555 では最後に残った固定 Jordan 型で、Schur 性が非零とする二係数の積が圧縮行列の階数条件で零になることを示し、右下階数三を全排除した。
v0.556 では右下階数零を排除した。この層では圧縮階数三が二つの端点間の係数を片方向に制限するが、Schur 性を課すと圧縮階数が少なくとも五になる。
v0.557 では右下階数一・二の Jordan 型を端点外の次元で分類し、整数重みの有限配置と二つの加法持上げ方程式、残余階数の不等式を得た。
v0.558 では右下階数一で端点外の次元一の枝を、行・列の階数と例外固有値での直和分解によって全排除した。
v0.559 では右下階数一の端点 Jordan 型を有限支持検査で全排除した。Schur 検査後の八支持はいずれも単項式小行列式により接合階数が過大である。
v0.560 では右下階数二で端点固有値のみを持つ四型を厳密な支持検査で全排除した。残るのは端点外の固有空間を持つ枝である。
v0.561 では端点外次元一も全排除した。支持検査後の一般固有値枝は跡の変形で、特殊固有値枝は固定形の第二接合微分階数二十三で排除した。
v0.562 では端点外の長さ二 Jordan 枝を支持検査と一方向型の変形で絞り、第二行列式を `u²v(u−v)²` または `uv²(u−v)²` の定数倍に限定した。
v0.563 では残る重因子の Jordan 枝を、一方向二形と二段四形に正規化し、接合階数と第二接合微分で全排除した。
v0.564 では端点外の半単純重根枝を全排除した。加法持上げで端点外対角ブロックが消えない特殊値も、固定固有値の単項式小行列式で覆った。
v0.565 では最後の異なる端点外固有値の枝で単項式小行列式の係数イデアルを飽和し、一方向型の固有値変形と合わせて端点外因子の一つを `u−v` に限定した。
v0.566 では残る一方向型と各チャート三つの多段型を、因子 `u−v` を固定したままもう一方の固有値を動かす変形で排除した。異基点 `E22` 型の非零第二行列式枝は空である。
v0.567 では異基点 `E21` 型の第二行列式を対角重みで制限し、中央係数が可逆なら接合を十次行列に圧縮して二重み以下を排除した。
v0.568 では中央係数可逆枝を全排除した。圧縮行列を重みで分解すると階数三には次元配分 `(1,3,1)` が必要だが、中央で共通の階数一自己準同型を持つ。
v0.569 では非零第二行列式枝の重み配置を有限列挙し、接合の構造階数と両方向の微分の次元条件で 447 配置・4979 階数候補に限定した。
v0.570 では各接合微分変数が到達できる核・余核の重み組を明示し、最大マッチングで 428 配置・4619 階数候補に絞った。
v0.571 では非零第二行列式の混合置換項から必須非零成分を取り、接合ブロックの三角小行列で階数に下界を課した。400 配置・3319 階数候補に絞り、八重み配置を覆った。
v0.572 では七重みの28配置・84候補を全排除した。Schur 検査で3794支持、接合の上下界で残る142支持を排除した。
v0.573 では六重み部分に接合上界と純係数特異性の飽和、および混合行列式係数の簡約を適用した。六支持・階数の組、二次元配置・二階数候補が残る。
v0.574 では六重みの最後の二族を、有理関数体上の第二接合微分階数二十三で全排除した。
v0.575 では重み零の変分次元と軌道次元が等しい場合に開軌道を用い、二重みを含む58配置・214階数候補を排除した。
v0.576 では各係数ブロックの階数を列挙し、純係数の特異性、最大流上界と三角下界を課した。非零第二行列式枝は196配置・1565階数候補に絞られた。
v0.577 では固定階数層の次元、非零ブロックの連結性、零ブロックを除いた第一接合微分と三角下界を課し、188配置・985候補に絞った。
v0.578 では固定階数層の次元と基底変換軌道の次元が一致する場合を検査し、有理数の係数で接合階数を下から評価して139配置・734候補に絞った。
v0.579 では接合微分のブロック写像の階数を容量とする最大流上界を導き、固定階数層への制限も含めて第二方向を検査した。三重み六候補を排除し、139配置・728候補が残る。
v0.580 では転置と `u,w` 交換が接合の重み別階数を保つことを示し、存在判定を73配置・421階数代表に縮約した。
v0.581 では固定係数階数層で、自己準同型方程式の各成分の像を核と像の条件で評価し、44配置・248階数代表に絞った。
v0.582 では同じ自己準同型の未知行列が複数の方程式に入ることを最大流の共有容量に反映し、20配置・79階数代表に限定した。
v0.583 では三重みの二代表を全排除した。一方は接合階数から第二行列式が恒等的に零となり、他方は固定形の第二接合微分階数が二十二である。
v0.584 では四・五重みの係数階数割当て127通りを稠密な座標で一般 Schur 検査し、117割当て、14配置・71階数代表に絞った。
v0.585 では階数座標で接合小行列式の初期イデアルから余次元を下から評価し、117割当てのうち112を排除した。4配置・4階数代表に属する5割当てが残る。
v0.586 では最後の五割当てを行列式の消滅と第二接合微分階数二十三で排除し、異基点 E21 型の非零第二行列式枝を全排除した。
v0.587 では異基点 E21 型の零第二行列式枝を32配置・105接合階数候補に絞った。係数階数層の次元が Schur 軌道次元に等しければ、階数容量グラフの流量五はその層に可逆点を与えるので排除できる。
v0.588 ではその三重みの5候補を、一般 Schur 検査と接合の余次元の下界で全排除した。
v0.589 では六重みの5候補に属する6割当てを接合の余次元で全排除した。四・五重みを残す。
v0.590 では零枝の105候補のうち転置像も残る4候補をすべて接合階数条件の余次元で排除した。異基点 E21 型の剛性 Schur 補完は存在しない。
v0.591 では異基点 E22 型の零第二行列式枝に重み $(0,0,1)$ を課し、65配置・515接合階数候補、転置で261代表に縮約した。
v0.592 では異基点 E22 型の零第二行列式枝を、行列束の水平・垂直階数と加法持上げ、Schur 性で159代表に絞った。
v0.593 では異基点 E22 型零第二行列式枝の五重みを接合階数と係数支持により全排除し、二から四重みの144代表に限定した。
v0.594 では異基点 E22 型零第二行列式枝の行列束と加法持上げの次元上界を計算し、二から四重みの128代表に絞った。
v0.595 では加法持上げの二つの像包含を同時に課し、異基点 E22 型零第二行列式枝の残余を120代表に絞った。
v0.596 では両端の縮約束で $U-V$ が特異になることを使い、異基点 E22 型零第二行列式枝の二重みを全排除した。三・四重みの116代表を残す。
v0.597 では差行列 $U_i-V_i$ の階数で加法持上げの像包含を強化し、残る三・四重みを79代表に絞った。
v0.598 では加法持上げの二区間表示を固定し、交換方程式を満たす線形空間で開軌道を検査して、異基点 E22 型零第二行列式枝を76代表に絞った。
v0.599 では区間表示上の係数階数と接合小行列式の初項から、異基点 E22 型零第二行列式枝を39代表に絞った。
v0.600 では持上げと可換な自己準同型を関数体上で求め、異基点 E22 型零第二行列式枝を5代表・12組に絞った。
v0.601 では最後の12組を接合の余次元・階数、特殊化した自己準同型、束の階数で全排除した。異基点 E22 型の剛性 Schur 補完は存在しない。
v0.602 では同基点型の零第二行列式枝に重み $(0,1,1)$ と二つの可換な加法持上げを課し、対角一般型と非半単純型を各92候補、対角型のパラメータが $-1$ の場合を82候補に絞った。
v0.603 では同基点型の零第二行列式枝を、係数階数と接合・Schur の階数条件により39、64、37候補に絞った。六重みは非半単純型の二候補だけに残る。
v0.604 では同基点型零第二行列式枝の六重みを全排除した。薄い重み鎖の二つの持上げに二階作用の消滅を課すと一つの支持だけが残り、接合階数は21となる。
v0.605 では一般の加法持上げを区間分解し、同基点型零第二行列式枝の五重み19候補を全排除した。残る占有重み数は三と四である。
v0.606 では同基点型零第二行列式枝の三・四重みを一般の加法持上げの区間分解と階数条件で、32、38、30候補に絞った。
v0.607 では区間作用と可換な自己準同型を係数比較と関数体階数で検査し、同基点型零第二行列式枝を69候補・159組に絞った。
v0.608 では混合二階作用の消滅式で係数を簡約し、同基点型零第二行列式枝を25候補・59組に絞った。同基点対角型には連結な二重整数重みが持ち上がる。
v0.609 では同時転置が各同基点型を保つことを示し、転置像がリスト外の非半単純型5組を排除した。残る54組を30代表に縮約した。
v0.610 では同基点対角一般型の四重み一代表で、接合重み一の八次小行列式が必要条件のイデアルに属することを計算し、残余を29代表に縮約した。
`thm:quadratic-coincident-empty` では転置前の59組を一度に排除する。三重みの二つの行列束は積が零となり、共通核・余核がないことから直和分解を得る。四重みでは両端で階数三を許さず、中間二空間の間に非零の平方零自己準同型を作れる。個別のイデアル所属検査に依存しない。

`cor:quadratic-full-span-classical` と `lem:quadratic-four-pair` を合わせると、接合階数18で両方向に剛な Schur 対の両行列式零部分は古典対の一軌道となる。後者は二組の一次式の間で非零配対が一つの場合だけが問題で、標準形の19次小行列式 b, −2a, −1 が二つの向きを覆う。

#### 二つの異なる階数三基点を持つ明示例

\[
 N=\begin{pmatrix}
 -v&u&0&0&0\\
 -w&0&v&0&0\\
 -w&0&0&u&0\\
 0&-w&w&v&-u\\
 0&0&0&-w&v
 \end{pmatrix},\qquad
 p=(-vw,uw,v^2-uw,-uv,-u^2)^t.
\]

この行列は `H` の行を `e₀ᵗ,e₁ᵗ,e₂ᵗ,e₃ᵗ-e₄ᵗ,e₅ᵗ` と取ったもの、すなわち `ℓ=e₃+e₄` に対応する。したがって `α=u, β=-v` である。

厳密な多項式恒等式は

\[
 Nq=0,\qquad p^tN=0,\qquad\operatorname{adj}N=qp^t.
\]

両側の二次成分はそれぞれ五次元を張る。`q` の基点は `p_u`、`p` の基点は `p_w=[0:0:1]` であり、両点の行列階数は三である。上の adjugate 恒等式により、その二点以外では階数四である。従って階数二の点は存在せず、階数二の点を持つ `M_cyc` と同値ではない。自己準同型の検査行列は `rank Θ_N=49`。

これらは `scripts/check_cross_quotient_completion.py --invariant-table` の `check_two_basepoint_net()` で有理数上の多項式恒等式・階数として検証済みである。AS / rigid Schur completion の存在・不存在は未確認であり、この例を AS 例として扱ってはいけない。

### 五点の層表示とHom/Extによる次の入口

smooth商では、長さ5の因子Zに対してcoker M=I_Z(3)となり、
`0→O(−2)→O(−1)^5→O^5→I_Z(3)→0` を得る。
証明は `prop:smooth-conic-five-point-sheaf` に置く。
商coker Qはq_*O_P1(1)であり、ambientの超平面束とは次数が異なる。
重複因子もこの表示に含まれる。この層表示だけで相対剛性の不存在は従わない。

第二netの全射N:E⊗U→Wの核Sと三つの射影S→Uから、次元(10,5)のKronecker表現N^rを作る。
すると `ker Φ(M,N)=Hom_Kr3(Mᵗ,N^r)`、`coker Φ(M,N)=Ext¹_Kr3(Mᵗ,N^r)` となる。
実際、射の条件はp_j f=gM_jᵗであり、fを消去するとΣN_j gM_jᵗ=0。
二項Hom複体でもS→E⊗Uの単射に対応する50次元部分を消去すれば、残りがΦの25×25複体となる。
このHom/Ext表示とI_Z(3)の層表示を同じ導来関手で比較し、相対変形を制約するのが一つの次の手である。
一般のZまたは重複Zに対してΨ_N<26を証明したわけではない。


M_cycにはより強いcompletionの必要条件がある
（`prop:cycle-rigid-completion-singular-net`）。rigid Schur completionの第二detは恒等零である。
明示した第一netのstabilizerの微分をΨの核に入れ、`kerΨ=imΘ` から第二netへ持ち上げる。
非零detなら二つのGa方向が `detN=c z0^5` を強制する。
N0をIにすると残る対角方向から `[T,N1]=N1, [T,N2]=N2` となり、
共通topからsocleへのrank1写像が非scalar Endを与えてSchur性に反する。
detN恒等零・一般rank4の枝も、`thm:cycle-no-rigid-completion` により全排除できる。
五つのstabilizer導分がprimitive kernel成分spanと一次syzygy行空間を保つ。
転置で右核次数1または(2,2)へ還元し、一次核はscalar商二候補とJordan商一候補、
二次核は不変単項式空間・syzygy超平面から一候補に絞る。
最終四候補のΦ階数は18,19,20,22、唯一18の候補もΨ=20で剛性を失う。
従ってM_cycはrigid Schur/AS completionを持たない。
全候補を尽くす証明は本文に、有限な作用表・階数の証明書は `check_cycle_completion.py` に置く。

境界completionの全証明は `boundary_completions.tex` に集約する。
M_dropのdetN=0枝では、u=z0+i z1,v=z0−i z1,w=z2とすると
u∂w,v∂wと全対角導分が持ち上がる。一次核の商はuI2、Jordan、diag(u,v)、
非分裂交差商の四型で、全不変拡大のΦは19/20となる。
二次核の成分span≤3は縮小部分空間、span4は商とExt4の二候補で排除する。
span5は唯一の単項式空間から二孤立点とP1族へ減り、二つの20次minor
16(t−1)^4と−16(t−1)^3によりt=1だけが残るが、両向きのΨは15である。
M_dropは交代ではないので、転置は同じ階数と仮定せず全候補で別々に検算した。
証明書は `check_rank_drop_completion.py`。

M_dropの非零det枝では、N=(I,A,B)とし、安定化導分の持上げから
`[S,A]=B, [S,B]=0, [X,A]=−BA, [X,B]=−B², [T,A]=0, [T,B]=B, [U,A]=I+A², [U,B]=AB`
を得る。Schur性とJacobi・traceによりT,Uは可換な半単純行列となる。
Tの十二次元列とAの二primary Jordan分割から250表示を列挙する。
218表示は全係数空間上でEndが二次元以上。残る32表示は、Jordan chainを結ぶDのグラフの
全域木から204の二重重み表示に尽くされ、線型条件とSchur性により40族へ減る。
二段16族ではΦ≤17またはrank18部分でΨ≤11となる。
三・四段24系は全56既約成分に覆われ、36成分はEndで排除。残る20成分のΦは
17が2、18が10、19が8である。rank18成分のΨは9,12,13,16で、26に届かない。
rank19成分のrank低下境界は明示的19次minorで座標超平面に入り、各超平面で固定の非scalar射影が可換する。
証明の一般化に使える点は、二次錐を外積の多項式表示で零境界まで覆うこと、
全成分被覆を `I⊂J_a` と `∏J_a⊂I` のGröbner包含で確認すること、
Φのrank一定開集合上のkernel/cokernel束によりgeneric Ψの階数を全点の上界にすることである。
証明書は `check_rank_drop_nonsingular.py`、生成は共有モジュール `rank_drop_models.py`。
250は解の同型類の個数ではなく必要方程式の表示数である。全点被覆の論証は本文に置き、
数値標本や有限個の代入の成功から完全性を推定していない。

共通一次因子付きのscalar商の代表は、K3にC=((u,v),(0,0),(0,0))と商wI2を付けたnetである。
そのarrow stabilizerは全対角とu∂w,v∂w,v∂uを含む。第二detが非零ならcv⁵となり、
可逆係数をIにした残る二係数が同じ正次数となるため、共通top→socleの非scalar Endで矛盾する。
det零の候補はM_dropの原始核分類を用い、追加v∂uで絞る。
一次核はscalar/Jordanの二商型だけが残り、rank18候補のΨは11または14。
二次核span4は内在subとquotientが同じ一次元表現となってSchur性に反する。
span5は二超平面だけとなり、片方は一次核の場合に戻り、もう片方は両向きΦ20である。
証明は `thm:tangent-no-rigid-completion`、再現は `check_scalar_quotient_completion.py`。
従ってscalar商二軌道の全排除が閉じており、これらの探索を繰り返さない。

### GITの全分類へ向かう認識と残る障害

`prop:as-orbit-generization-as` により、閉rank locusの点wのG_s軌道閉包が
既知のKoszul–AS点w0を含めばwもASとなる。w0が左右Noetherianならwも同じ性質を持つ。
従ってAS閉軌道を代表とするaffine GIT fiberは全点認識できる
（`cor:as-closed-orbit-fiber-as`）。特殊化でなく一般化の方向の定理である。
全AS点のG_s半安定性、および半安定なAS点の閉軌道代表もASになるかは未解決。

第一netのKronecker半安定性からarrow群を含むtensor半安定性へ進む推論には障害がある。
M=(I5,diag(0,1,2,3,4),ΣE_i,i+1)はbrickかつ二頂点半安定だが、
行weights=(6,3,0,−3,−6)、列weights=その負、arrow weights=(1,1,−2)で
全項のweightが1となり、三因子SL作用では0へ収縮する。det=∏(z0+i z1)≠0。
この例にAS/rigid/quadratic completionがあるとは示しておらず、
全ASのG_s半安定性への反例として扱ってはならない。

## 3. 形式分類と局所AS族・実際の複素繊維

古典点を持つ全Artin rank変形は有限自由Frobenius商を与え、quadraticityの
次数3/4/5の開条件へ入る。各内部次数の有限自由bar複体のunit eliminationから
全次数flatness/Koszul性を得る。Artin基底のnoetherian性には有限m進filtrationを使う。
この議論は、任意の標準Koszul–AS点を閉点に持つ可換Noetherian局所基底へ拡張できる
（`thm:local-as-at-any-regular-point`）。Noetherian性は特殊fiberの左右Noetherian性を仮定して持ち上がる。各内部次数のbar複体は有限自由かつ有界なので、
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

古典点へ軌道閉包で特殊化する点については、さらに全複素点の正則性が得られる
（`serre_obstruction.tex`, `prop:classical-orbit-generization-as`）。
閉flattening階数上界locus D_≤のwに対し、w_clがSL各因子の積G_sの軌道閉包に入るなら、
各一因子・二因子のexact rankが自動的に回復し、局所AS定理を軌道閉包の古典局所環へ適用できる。
軌道の一般点をwへ移す基底変換は関数体の有限拡大上に取れる。
Noetherian性をその有限拡大へ持ち上げ、忠実平坦性でwへ降下する。
任意の無限体拡大がNoetherian性を保つと仮定してはならない。

affine quotient q:W→W//G_sの古典fiberについて、
`F_cl=D_≤∩q^{-1}(q(w_cl))` の全複素点は左右noetherian ASである
（`cor:classical-git-fiber-as`）。古典軌道が閉なので各軌道閉包がそこへ到達するためである。
不変式環の有限生成により有限個の等式を使う十分条件となるが、その生成元を実際に列挙してはいない。
非定数斉次不変式の次数は中心作用から105の倍数なので、低次数の実装済み判定とは扱わない。
具体的な一径数群による古典点への極限があれば、不変式の全計算を経ずに適用できる。

古典GIT fiber全体は `equivariant_germ.tex` により非標準的なG_s同変scheme同型
`F_cl≅G_s×^H N_J` を持つ（`thm:classical-git-fiber-algebraic`）。
ここで `H=Stab_Gs(w_cl)=PGL2×mu5`、mu5は全tensor空間に自明に作用し、
N_Jは自然Jacobi schemeの原点と同じ不変式値を持つscheme-theoretic nullconeである。
Schlessingerのhull一意性に、線型簡約群作用の形式的共役、固定点での不変式と完備化、
Lunaの強いétale sliceを加えて比較する。商が一点で固定点を持つ有限型代数は
その完備環の群作用に関する局所有限部分として復元できるため、同変な形式比較がここでは代数化する。
任意の形式AS族や任意の形式級数の代数化をこの補題から結論しない。

被約fiberの既約成分は正確に四つで、次元は107,107,107,103
（`thm:classical-git-fiber-four-components`）。
最初の三つはGrassmann nullconeのvanishing型(1,6),(2,5),(3,4)に対応し、
最後はJordanian103次元軌道の閉包である。全成分が古典101次元閉軌道を含む。
さらにF_cl内のGL各因子の積による同値はG_s同値と一致する。
古典商値を保つscalarはmu105で、G_sの中心に吸収できるためである。
従ってこのfiberから得られるindexed AS同型類はN_JのPGL2軌道と全単射で対応する
（`cor:classical-fiber-indexed-classification`）。strictな自己同型group全体の同定ではない。
これは古典・Jordanian以外の実際のNoetherian AS族を含む分類であるが、全AS locusの分類ではない。

さらに `thm:classical-fiber-normal-forms` が、このfiberの全indexed同型類を
古典一型・非零Jordanian一型と、非零Grassmann側の九つの互いに交わらない族に分類する。
九族は三つのA3、二つのA2/μ2（重み(0,1)と(1,1)）、二つのA1/μ3、二つの一点からなる。
標準形は唯一の不安定点をy=0へ移し、多項式pencilをmonicにしてtranslationとscalarを正規化して得る。
各行の係数と残余有限群の作用は本文の表を参照する。二つの一点は別々の同型類だが、
孤立した連結成分という意味ではなく、異なる族の閉包は境界で交わり得る。
これは一つの非標準的模型同型を固定した後の完全な軌道パラメーターであり、
各係数から525個のtensor係数を出す明示公式やmoduli stack全体の同定ではない。

Grassmann側の実際の量子化の存在は、形式解と関数体の段階を越えている。
一方、一般の不変式値に対するAS性、全Koszul/noetherian locusの有限認識、
可算開条件の有限段階での安定化は残る。pencilから乗法を直接計算する一様な公式も未構成である。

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

第一関係が既知の非零Jordanianと同型である全AS completionの一意性は
`jordanian_completion.tex`, `thm:jordanian-net-unique-completion` による。
同変性・Noetherian性・既知族への特殊化は仮定しない。
道順序の関係 `exp(log(1+tE4)⊗H2)R_cl` に相対逆twistをそのまま適用すると、
未知の五次元空間にH作用を要求してしまう。そこで明示的なG4(t),G2(t)の基底変換により
`exp(H4⊗log(1−tE2))R_cl` へ移す。全係数恒等式は
`eq:jordanian-first-net-gauge` と `check_jordanian_completion.py` にある。

W_Rの各軌道は開なので、第一関係のGa作用は各completionの軌道を保つ。
Schur性により作用素の半単純部分はscalarとなり、差し引くと一意な冪零lift N_Uを得る。
相対逆twist `S0=exp(2H_B⊗N_U)S1` はH_Uを使わず、
`E_U=1−exp(−2N_U)` により作用素付きincidenceを対応させる。
通常のEndからequivariant Endだけを見てSchur性を推論する際には、
scalarをtraceで直和因子に分け、非零Ga表現が不変ベクトルを持つことを使う。
通常の相対接空間Qは、作用素付き接空間の `dim Z=25+dim Q^Ga` から回復する。
Artin基底上で作用素のJordan型・冪零指数・tracefree条件を固定してはいけない。
この方法が保存するのはSchur性と相対剛性であり、一般的なAS性の保存ではない。
古典W_Rの全分類と既知Jordanian点のAS性を別々に使って証明を完結させる。

第一関係の表示t↦R_tを保持すると、rigid Schur locusはschemeとして
`A1×PGL5` である（`cor:jordanian-completion-line`）。
各fiberの唯一の24次元軌道と全空間の接空間次元25から正則性を示し、冪零な相対構造も除く。
全隣接矢の基底変換を忘れると非零tは一同型類となるので、粗い分類は二種類のままである。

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
古典点の全安定化群は `PGL2×mu5` と決定しており、mu5の作用は自明である
（`lem:classical-full-stabilizer`）。これはJordanianの全安定化群そのものを同じ群とする主張ではない。

同じV5数値型の有限incidenceにも、全支持を保つ非AS境界がある
（`serre_obstruction.tex`, `prop:classical-incidence-non-as-boundary`）。
古典tensorの48項から、第三添字k≥2または第四添字l=6の34項を残したw_badを取る。
第一関係は古典と一致し、一因子rankは(5,3,5,7)、二因子rankは(5,10,5,10)である。
しかし巡回三次overlapは(7,6,3,5)となり、apolar/Frobenius代数は二次性を失う。
従ってこの例は二次Frobenius条件後の非Koszul反例でも、U1十分性の反例でもない。

接合加群のEndは5次元で、sourceの三次元部分空間の像が二次元となるためKronecker不安定。
最初のSerre複体のrankは(179,1357,1363)、Ext次元は(0,72,510,1535)である。
`check_serre_obstruction.py` が入力から全支持、overlap、End、複体の階数を再現する。
古典軌道からの明示退化は `w(t)=w_bad+t(w_cl−w_bad)`。
G_sの後二因子の重みを(-21,-21,14,14,14)と(-5,-5,-5,-5,-5,-5,30)に取ると
w_badの全項の重みが9となり、不安定性の証明書を与える。
古典・JordanianのGL軌道閉包内に位置するがASではなく、
第一関係を固定したAS軌道の有限性と、周囲のincidence内の閉性が異なることも示す。

全支持・Frobenius性だけでは半安定性を導けない小さい例として、別の数値型の
`w=yxxx+xyxx+xxyx+xxxy∈(C²)^⊗4` もある。一因子rank2で長さ4のapolar Frobenius代数を持つが、
各因子diag(t,t^{-1})はwをt²wへ送る。二次関係yy=0,xy−yx=0だけではxxxxを殺せず、やはり二次ではない。
V5型の不安定AS境界を排除するには、全巡回の二次性とKoszul完全性を保った候補を扱う必要がある。

### 全二次Frobenius条件を満たす非Koszul例

`prop:quadratic-frobenius-nonkoszul-boundary` の例は、M_cycを第一netとし、
二次式列 `(z0²,z0z1,z0z2,z1²,z2²)` の明示した線型syzygy行列Pの**転置**を第二netに取る。
Pを転置せずに使うと支持を失うので、再現入力は
`scripts/check_quadratic_boundary.py` の `quadratic_boundary_pair()` を正本とする。
rankΦ18、一因子rank(5,3,5,7)、隣接rank(5,10,5,10)、
全巡回の次数3/4/5が `(7,5,3,5)/(1,1,1,1)/(0,0,0,0)` となる。
従って四周期foldの次元78・次数別次元(4,20,30,20,4)の二次Frobenius代数を与える。

両gateは first=(49,15), second=(49,20) で、二次性からの両brickと整合するが剛性は失う。
第一Serreのrankは `(179,1410,1532)`、Ext総次元は `(0,19,288,1366)`。
Ext1は(0,3)にだけ19次元、対角Ext2は `(11,0,0,6)` である。
非Koszul性はこの有限な非消滅と本文のKoszul双対・AS認識定理から従う。
二次Frobenius性だけの十分性は否定されたが、両剛性またはU1を加えた十分性は未解決。
この一候補の計算と、stabilizerを使う全候補分類によるM_cycの全AS completion不存在は別の論証である。
QQの明示入力と別のQQ(i)表示で全16cornerの結果が一致し、
候補analyzerの `--demo quadratic-boundary --first-serre` でも照合している。
証明と係数は主稿へ集約し、ここには判定上の要点だけを保持する。

## 6. 曲面からのambient構成：形式的な解決と代数化への入力

証明の正本は主稿の `surface_ambient.tex`、`surface_poisson.tex`、`surface_quantization.tex`、`surface_section_ring.tex`。
ここでは再開に必要な選択、比較、未解決の核心をまとめる。
全AS対象が滑らかな古典切断を保つCartier変形を持つという必要性は未証明であり、
非零Jordanian方向には滑らかな古典Poisson超平面がない。
従ってこの構成は完全分類を支える補助経路とし、全netを覆う§2の候補空間の解析を優先する。

### 固定するデータと解決した範囲

古典曲面Sは次数5の滑らかなdel Pezzoとし、反標準Plücker表示 `S=Gr(2,V)∩P(U)` を固定する。
`dim V=5, dim U=6`、`K=U^⊥` の双対切断は横断的五点である。
Uを含む七次元部分空間Wの選択はP3、滑らかなambient X_Wは五つの超平面の補集合をなす。
このP3は固定表示の拡大のパラメーターで、抽象pairをS5で割ったモジュライという同定はまだ使わない。
必要ならXieの唯一のrank2束を使い、pairの同型がGrassmann表示へ延長することから別に証明する。

一つの滑らかな `S=(s0=0)⊂X` を固定すると、SのPoisson構造σの拡張は一意である。
`s1|S=σ` と正規化し、`α=s1 ds0−s0 ds1` で与える。
核の消滅 `H0(Ω_X¹(H))=0` が一意性の要点であり、全射性だけを述べるより強い結果である。
この六次元空間B_SはSchouten括弧が恒等的に零で、Jacobi schemeの線型切断はA6そのものである。
σ≠0のとき、曲面のPoisson零因子Eはpencilの基底曲線、次数5・算術種数1で、一般には滑らかな楕円曲線になる。

対数Lie algebroid `L=T_X(-log S)` の包絡代数による作用素はI_Sを保つ。
Calaque–HalboutのformalityとH²(O_X)=0によるstrictificationはこのidealを保持する。
局所的にJ_R=I_S完成テンソルRであり、左右からの局所方程式の積が
随伴次数付きで古典同型となるため、J_Rは可逆両側加群である。
曲面側は `H^{>0}(∧^qT_S)=0`, `H0(T_S)=0` なので、標識付き微分量子化の同型類関手は六次元形式円板。
普遍的な `Σt_iπ_i` を対数量子化した商からこの円板への写像は接空間で恒等となり、形式逆写像を持つ。
従って任意に指定した形式的曲面量子化がambientの商になる。
この段階で必要なのはformalityの一次項であり、閉埋め込みに対する全高次の自然性ではない。
特殊繊維の標識を保つ曲面の層代数自己同型はH0(T_S)=0から帰納的に恒等で、完備基底の同型も整合する。

### 量子化された一つの中心切断と半古典的な二つの中心切断

可逆ideal J⊂Aの逆P=J^{-1}を偏極に選ぶと、包含J→Aが切断環C=⊕Γ(P^n)の中心的な次数一の元zを定める。
局所的にJ=A f、`f a=ν(a) f` と書けばν(f)=f、Pの基底τは `τ a=ν^{-1}(a) τ` を満たし、z=fτである。
従って局所関数fのnormal性と次数付き切断zのcentral性は矛盾しない。
`H^{>0}(O_X(nH))=0` for n≥−1から各次数の大域切断がflatになり、C/(z)は曲面上の制限偏極Qの切断環になる。
次数零だけは層の非負次数環の商と異なり、H0(J)=H1(J)=0を使ってΓA=ΓBを確認する。
得られる座標環Cと、標準helixからのAS正則Z代数を同じ代数とはしない。
切断環は次数一で生成され、Hilbert級数はCが(1+3t+t²)/(1−t)^4、曲面Dが同じ分子/(1−t)^3となる。
完備Noetherian局所基底上でも、各次数の有限自由性と古典特殊繊維のnoetherian性から、補題 `lem:degreewise-complete-noetherian` によりC_R,D_Rは左右noetherianとなる。
各Artin商ではSerre消滅と大域生成からample sequenceを得て、qgr C=coh A、qgr D=coh Bを証明する。
Polishchukの対角がkという規約は、C'=k⊕C_{>0}への適用と有限次元の次数零の差によるqgr同値で合わせる。
完備基底の単一の環C_Rと形式的な層の圏とのqgr比較は別問題として残す。

別に、Poisson構造πに対してHの基底eとその二乗に双対な体積θを取り、
`M_θ(f)=div_θ({f,−})`, `D_e=M_θ/2`, `{e,f}=eD_e(f)` とすれば、
R(X,H)の次数零Poisson括弧を得る。
`s0=t e`, `s1=g e`, `θ=u dt∧dy∧dz` では
`D_e=(g_z∂_y−g_y∂_z)/u`, `{t,−}=−tD_e`, `{g,−}=−gD_e` なのでs0,s1は両方central。
S上ではD_eの制限は半分ではなく曲面のmodular場そのものであり、反標準切断環の自然な括弧に一致する。
これらの符号・Jacobi・中心性は `check_surface_extensions.py` が任意関数g,uに対する微分恒等式として検算する。
二つのpencil切断を同時に全次数の量子中心元として持ち上げることは、上の一つのcentral商定理からはまだ従わない。

### 補助経路で必要となる有限データ

ambientのArtin変形は既存のhelix/thread比較から標準AS型に対応するが、
曲面の商と可逆両側idealの作用を四頂点threadへ明示的に運ぶことが次の課題である。
切断環の存在からさらにJ_R^{-1}のtensor作用と標準四対象への像を有限複体として表し、
normalな切断と既存のrank18 incidenceの方程式を同時に保持する。
J_R^{-1}の二乗が指定したquantum Serre twistに一致するかは、形式的idealの存在だけでは未証明。

RSSのelliptic algebra Tでは次数一regular central gの商が楕円曲線のtwisted homogeneous coordinate ringとなる。
degree9のSklyanin第三Veroneseを次数4の有効因子でblowupするとdegree5の例が得られる。
この既存モデルの曲面変形パラメーターを上の六次元円板と照合し、
もう一つのnormal/central切断を加えて三様体へ拡大する条件を調べる。
Rainsのrigid unobstructed sheafからの中央拡大も、商は曲線であってambient三様体を直接与えない。
曲面とidealを表す有限方程式が用意できるまでは、既存のtensorのArtin近似定理を
pair全体の代数化として援用しない。

### 範囲と未解決点

Poisson拡張の一意性は固定したS⊂Xについての主張であり、ambientの選択・量子化・代数化の一意性ではない。
標識付き微分量子化の形式分類は、古典点から離れた任意のnc del Pezzo曲面の分類ではない。
またJordanian型が滑らかなPoisson超平面を持たないことは、古典切断を滑らかに保つ変形の一次障害であり、
任意の非形式的なJordanian圏にあらゆるnc divisorが存在しないという定理ではない。
本稿の具体的拡張定理の先行性は未確認。一般formalityとweak/actual比較は既知結果である。

## 7. Grassmann成分と八次元の分類問題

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

大きいGrassmann側の半古典的入力はF6内の二次元pencil。
実際の第一netのdet≠0域は§2の純層Fで扱い、滑らかな五次曲線上ではdegree5の線束を保持する。
古典GIT fiber内では以下のnullconeと実際のAS軌道の対応があるが、
任意のpencilと任意の商fiberを同じ方法で量子化できるとはまだ証明していない。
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

Wronski写像は半古典的な有限パラメーターを与える
（`wronski_geometry.tex`, `prop:wronski-finite-free`）。
`Wr(f∧g)=(f_xg_y−f_yg_x)/6` はF10への射影で、
Grassmann錐→F10は次数42の有限自由写像である。
座標環は `S⊕S(−1)^10⊕S(−2)^20⊕S(−3)^10⊕S(−4)`、`S=Sym(F10*)` として自由。
従ってF10成分を固定したF6⊕F2の選択はscheme長42であり、一般fiberは42点となる。
これは既知Wronski幾何の適用である。零fiberの長さ42と、Jacobi nilradicalの長さ385は別の対象。
全Jacobi錐ではconic成分がF10=0へ写るため有限ではない。

pencilのpでのvanishing sequenceをa<bとすると、Wrの重複度はa+b−1である。
安定条件は全pでa+b<6、半安定条件は全pでa+b≤6。
Grassmann錐内の被約nullconeの三つの既約成分は各6次元で、一般のvanishing sequenceは
(1,6),(2,5),(3,4)。不安定性を与えるpは一意である。
固定pのSchubert varietyは余次元6・次元4で、pを動かす射影的incidenceは次元5となる。
これらの三成分は `equivariant_germ.tex` の代数的模型を通じて、
古典tensorのG_s商fiberの107次元三成分に対応する。conic錐の二次元成分は103次元成分を与える。
この対応は固定した古典商fiber内の主張であり、全tensorの商や全AS成分を同定するものではない。

固定pで六重根を課すschemeのcycle multiplicityは、Schubert形(5,1),(4,2),(3,3)に対して5,9,5。
一般の十次式ℓ⁶h4（h4はsquarefreeでℓと互いに素）には、各型1,3,2個、計6個のpencilがあり、
各点の局所長はそれぞれ5,9,5となるので総長は42である。
「一般」は各制限Wronski写像の分岐も避ける条件であり、squarefree・互いに素だけへ弱めない。
これは固定重根条件のscheme構造であって、全不変式idealによるnullconeの重複度計算ではない。
具体的な有限検算は `check_wronski_geometry.py` を参照する。

## 8. 次の着手と避けるべき飛躍

この節は必要な課題だけを読むための詳細索引である。再開時に全節を通読する必要はない。優先順位の正本は [研究方針](../00_research_plan.md)。

### 定理と証明の所在

主原稿中の定理ラベルと現行の主張の状態を索引する。

| 結果 | 証明と状態 |
| --- | --- |
| 節点値が零の非分裂型 $(v^2,uw(w-u))$ | `prop:cross-coupled-distinct-roots`。第二 net の冪零係数の四 Jordan 型・八階数候補に縮約。`cor:cross-coupled-distinct-roots-regular` で長さ五を、`cor:cross-coupled-distinct-roots-zero-product` で $BP=0$ を、`cor:cross-coupled-distinct-roots-three-square` で $(3,1,1)$ の積階数二を排除。`cor:cross-coupled-distinct-roots-kernel` により同型の交換子階数は二、圧縮接合写像は零。`prop:cross-coupled-distinct-roots-product-line` により同型の $B^2P$ 非零枝では $PB$ の階数は一、`cor:cross-coupled-distinct-roots-product-kernel` により $P$ の階数は四で核と像が固定される。`cor:cross-coupled-distinct-roots-mixed-excluded` でこの非零枝を排除。残る同型の $B^2P=0$ では `prop:cross-coupled-distinct-roots-bottom-product` により $PB$ の階数は二。`cor:cross-coupled-distinct-roots-three-excluded` で零枝も排除し同型を全排除。`cor:cross-coupled-distinct-roots-three-two-square` で $(3,2)$ の積階数二を排除。`prop:cross-coupled-distinct-roots-four-position` で $(4,1)$ の積階数二は交換子像が二・三段目の枝に限定。`cor:cross-coupled-distinct-roots-four-upper` で三段目と二段目の末端対角非零枝も排除。`cor:cross-coupled-distinct-roots-square-excluded` で積階数二を全排除し、$(3,2)$ の交換子階数も二に確定。`prop:cross-coupled-distinct-roots-three-two-bottom` で同型の $B^2P=0$ 枝を排除。`cor:cross-coupled-distinct-roots-three-two-excluded` で同型を全排除。`prop:cross-coupled-distinct-roots-four-product` で残る $(4,1)$ の積像は一・二段目に限定。`cor:cross-coupled-distinct-roots-excluded` で両枝を排除し、この貼合せ型の非零行列式枝を全排除。 |
| 貼合せ型 $(vw,uw(w-u))$ | `prop:cross-product-distinct-roots-initial`。第二 net の $v$ 係数は特異。正則 $(u,w)$ 束で圧縮接合と最小多項式の制約を得た。`cor:cross-product-distinct-roots-rank-four` と `cor:cross-product-distinct-roots-rank-one` によりこの枝では $v$ 係数の階数は二または三。`cor:cross-product-distinct-roots-zero-product` で積 $BP$ の階数を一または二に限定。`cor:cross-product-distinct-roots-rank-three-p` で積階数二かつ $P$ の階数三を排除。`prop:cross-product-distinct-roots-mixed` で特異束も含めて混合可逆点の三十六正規化と圧縮式を得た。`cor:cross-product-distinct-roots-mixed-zero` で特異束の積階数零も排除。`prop:cross-product-distinct-roots-mixed-rank-four` で階数四の非零一般化固有空間の直和が三次元以上で $P$ 不変であることを得た。`prop:cross-product-distinct-roots-zero-block` で零固有値側の誘導係数を三形式に限定し、`cor:cross-product-distinct-roots-zero-block-invertible` で二次可逆枝を排除し、`cor:cross-product-distinct-roots-zero-block-two-excluded` で二次特異枝も排除。`prop:cross-product-distinct-roots-rank-four-cyclic` で非零固有値部分の核と巡回部分空間を制限し、`cor:cross-product-distinct-roots-mixed-rank-four-excluded` で階数四を全排除。`prop:cross-product-distinct-roots-product-two-invariant` で積階数二の像の不変性を証明し、`cor:cross-product-distinct-roots-nilpotent-rank-two` で冪零階数二の積階数二を排除し、`cor:cross-product-distinct-roots-nilpotent-three-two` で冪零型 $(3,2)$ の積階数二も排除。`prop:cross-product-distinct-roots-nilpotent-four` で冪零型 $(4,1)$ の積階数二を交換子像の二段目に限定し、`cor:cross-product-distinct-roots-nilpotent-four-nonzero` で末端対角非零枝を排除し、`prop:cross-product-distinct-roots-nilpotent-four-zero` で先頭対角零も排除し、`cor:cross-product-distinct-roots-nilpotent-four-equal` で二つの非零対角が一致する枝を排除し、`cor:cross-product-distinct-roots-nilpotent-four-excluded` で相異なる枝も排除。 `cor:cross-product-distinct-roots-nilpotent-three-commutator` で冪零階数三の交換子階数を二に限定し、`cor:cross-product-distinct-roots-nilpotent-three-two-excluded` で冪零型 $(3,2)$ を全排除し、`cor:cross-product-distinct-roots-nilpotent-rank-three-excluded` で冪零型 $(4,1)$ も全排除。`prop:cross-product-distinct-roots-nilpotent-three-one` で冪零型 $(3,1,1)$ の交換子階数一を制約し、`cor:cross-product-distinct-roots-nilpotent-three-one-upper` で $B^2P=0$ と交換子階数一を全排除。`prop:cross-product-distinct-roots-nilpotent-three-one-p-rank` で残る冪零枝の $P$ の階数四を証明し、`cor:cross-product-distinct-roots-nilpotent-excluded` で冪零枝を全排除。`prop:cross-product-distinct-roots-rank-two-product` で係数階数二の積階数二を排除。`prop:cross-product-distinct-roots-rank-two-noninvariant` で核非不変枝の逆順積を階数一に限定。`cor:cross-product-distinct-roots-rank-three-semisimple-zero` で正則束の階数三・積階数二の半単純零固有値枝を排除。`prop:cross-product-distinct-roots-three-one-image` で係数階数三・積階数一の交換子階数一を制約し、`cor:cross-product-distinct-roots-three-one-regular` で正則束の交換子階数一を全排除。 `prop:cross-product-distinct-roots-three-one-singular` で特異束の交換子階数一を零側の二つの Jordan 型と交換子像の条件に限定。 `cor:cross-product-distinct-roots-three-one-excluded` で二次元商の特性多項式を使い、正則束・特異束を一括して交換子階数一を全排除。 `cor:cross-product-distinct-roots-three-one-regular-excluded` で正則束の係数階数三・積階数一を全排除。 `prop:cross-product-distinct-roots-three-one-pencil-kernel` で特異束の固有値 $1/s$ の幾何重複度と左右の固有空間を制約。 `cor:cross-product-distinct-roots-three-one-reverse-and-kernel` で逆順積を階数一に限定し、二次元固有空間の枝を排除。 `cor:cross-product-distinct-roots-three-one-left-kernel` で共通右核を排除し、`cor:cross-product-distinct-roots-three-one-all-excluded` で共通左核も排除。 `cor:cross-product-distinct-roots-three-two-zero-double` で積階数二の零固有値部分 $(2,2)$ を正則束・特異束ともに排除。 `cor:cross-product-distinct-roots-three-two-zero-triple` で零側の型 $(3,1)$ における交換子像の不変枝を全排除。 `prop:cross-product-distinct-roots-three-two-middle` で同型の中段成分非零枝を特異束に限定。 `cor:cross-product-distinct-roots-three-two-zero-triple-regular` で正則束の零側 $(3,1)$ を全排除。 `prop:cross-product-distinct-roots-three-two-middle-normal` で特異束の同型の中段成分非零枝を一正規形に限定。 `cor:cross-product-distinct-roots-three-two-middle-excluded` で二十五組全ての中段成分非零枝を排除。 `cor:cross-product-distinct-roots-three-two-zero-triple-all` で接合保持変形と百五正規形の厳密な微分により特異束の零側 $(3,1)$ を全排除。 `prop:cross-product-distinct-roots-three-two-zero-pair-invariant` で零側 $(2,1)$ の不変な交換子像を非零側が scalar の枝に限定。 `cor:cross-product-distinct-roots-three-two-zero-pair-invariant-excluded` で残る不変像の枝を両方の束で全排除。 `prop:cross-product-distinct-roots-three-two-zero-pair-mixed` で混合交換子像の非零側射影を固有直線に限定。 `cor:cross-product-distinct-roots-three-two-zero-pair-nonzero-regular` で正則束の非零側交換子像を全排除。 `cor:cross-product-distinct-roots-three-two-zero-pair-mixed-vanishing` で混合交換子が非零側を消すことを示し、正則束の係数階数三を全排除。 `cor:cross-product-distinct-roots-three-two-zero-pair-mixed-excluded` で特異束の混合交換子像も全排除。 `cor:cross-product-distinct-roots-three-two-zero-pair-all` で非零側の係数の階数に分けて特異束の零側 $(2,1)$ を全排除。 `prop:cross-product-distinct-roots-three-two-semisimple-structure` で半単純零側の巡回部分空間と不変像のスペクトルを制限。 `cor:cross-product-distinct-roots-three-two-semisimple-invariant-excluded` で不変な交換子像を全排除し、巡回部分空間の次元を二と決定。 `cor:cross-product-distinct-roots-rank-three-all-excluded` で最後の半単純零側も排除し、係数階数二・積階数一に限定。 `cor:cross-product-distinct-roots-rank-two-noninvariant-regular-excluded` で核非不変な正則束を全排除。 `cor:cross-product-distinct-roots-regular-pencil-excluded` で核不変な正則束も排除し、特異束に限定。 `prop:cross-product-distinct-roots-rank-two-invariant-singular` で核不変な特異束の二次元商と零側型を制約。 `cor:cross-product-distinct-roots-rank-two-invariant-excluded` で残る核不変枝を全排除。 `prop:cross-product-distinct-roots-rank-two-noninvariant-primary` で核非不変枝の零側型と逆順積像の巡回部分空間を制約。 `cor:cross-product-distinct-roots-excluded` で最後の枝を排除し、同貼合せ型の非零行列式枝を全排除。 |
| 二netによる大域復元 | `thm:global-pair-classification`。25×25行列Φのrank18、支持条件から四重tensorを復元。全AS同型類を捉えるが全incidence点のAS性は主張しない。 |
| 固定第一netの有限候補と全体の候補空間 | `thm:universal-finite-candidates`。rigid Schur locusのPGL5商 C→Gr(5,15) は有限型・準分離・準有限・非分岐。全AS対象を含む。 |
| 全候補点の23方程式と候補数の一様有限性 | `prop:all-candidates-twenty-three-equations`、`cor:candidate-finite-etale-strata`。50次元net chartのétale近傍で23正則関数。被約基底の有限層別化後は有限étale。層・次数・上界の実際の列挙は未了。候補空間の被約性や大域有限性を意味しない。 |
| 第一netの幾何データ | `prop:determinantal-acyclic-sheaf`。det≠0全域はP2上の純1次元acyclic層、χ(F(t))=5tで記述。smooth quinticではPic^5(C)\Theta。Beauvilleの既知対応の適用。 |
| 二次性からの両brick・半安定性 | `prop:quadratic-frobenius-two-bricks`、`lem:five-five-brick-semistable`。二次Frobenius locus全体で両netのEnd=C。次元(5,5)のEuler形式から縮小部分空間を排除。arrow群も含む半安定性とは区別。 |
| det=0境界の排除と残る五型 | `cor:first-net-generic-rank-at-least-four`、`cor:first-net-five-kernel-types`。Atkinson–Lloyd/Atkinsonの分類を適用して一般rank≤3を排除し、直和分解により(1,1)も排除。残る核次数は `(1,2),(2,1),(1,3),(3,1),(2,2)`。線型右核は3+2 blockとなりhはquotient conicを割る。 |
| 線型原始右核を持つ全Schur第一net | `thm:linear-kernel-first-net-classification`。商五型、Ext次元6と全群作用から43型・3つの一変数族・1つの二変数族に全分類。Jordan8、分裂10、非分裂二直線18＋2族、smooth conicは二元五次式。重複根も含む五点divisorがrank-drop schemeとなる。AS補完の分類とは区別する。 |
| scalar商を持つ線型核型の全排除 | `prop:scalar-quotient-two-orbits`、`thm:scalar-quotient-no-rigid-completion`。Q=ell I2のSchur拡大は基点なし・共通一次因子付きの二軌道で、両軌道ともrigid Schur/AS completionを持たない。後者は追加導分v∂uで第二detを零へ限定し、前者の原始核分類に戻して全排除。 |
| 核次数 (1,2) の全排除 | `thm:cross-five-no-rigid-completion`、`thm:cross-last-no-rigid-completion`、`cor:linear-kernel-as-candidate-list`。非分裂二直線商の六型と scalar 商の二型を排除し、後続の二十一型と滑らかな商の連続族の排除も合わせ、線型核候補は (1,3) の14型・2一変数族。 |
| 拡大方向の剛性とsmooth商の行列式制約 | `prop:linear-kernel-extension-tangent-obstruction`、`thm:smooth-rigid-determinant-nonreduced`。rank(dδ)=6−dimEnd(Q)が第一方向剛性に必要。smooth商は全ての単純非零スペクトルでΨ_N≤24となり、第二行列式が非零なら非被約であることが必要。全支持・Cauchy型・双対conic因子を処理した。恒等零と非被約の枝は未判定。 |
| 基点付き交代netの全completion排除 | `thm:cycle-no-rigid-completion`。M_cycのrigid Schur/AS completionは不存在。非零detを排除後、primitive kernelとstabilizerから候補を転置・交換を除き四つに尽くし、Φ18/19/20/22・唯一18でΨ20から全排除。二次Frobenius completionは存在する。 |
| M_dropの全rigid Schur completion排除 | `thm:mdrop-no-rigid-completion`。非零detを二直線の四重複度型へ限定後、250の重み付きJordan表示→32表示→204二重重み表示→40線型族で全候補を覆う。二段16族、三・四段24系の全56成分を、Φ・Ψの階数と全rank-drop境界の可換射影により排除。AS completionも不存在。 |
| M_dropのdetN=0枝の全排除 | `thm:mdrop-no-singular-completion`。一次核は商四型と全拡大、二次核は成分spanで尽くす。span5のP1族は二つの20次minorからt=1だけを残し、その両転置でΨ15となるため全排除。 |
| 二次Frobeniusの非Koszul点 | `prop:quadratic-frobenius-nonkoszul-boundary`。M_cycと明示した有理Nのpairは全支持・全quadを満たすが、両Ψは15/20、第一Serre Ext総次元は(0,19,288,1366)。二次性だけの十分性を否定。両剛性またはU1を加えた条件への反例ではない。 |
| 古典・Jordanian第一netの全分類 | `thm:classical-net-unique-completion`、`thm:jordanian-net-unique-completion`。各一同型類で左右Noetherian。rank49/26、末端Serre rank1/24/26による有限認識。 |
| 一定rank4の古典型認識 | `cor:classical-net-finite-recognition`。det=0かつ四次minor係数行列rank15。一般rank4との区別が必要。 |
| 全次数AS条件 | `thm:v5-as-serre-recognition`。threadの3-representation-infiniteness、78次元higher zigzagのKoszul性、4-preprojectiveのbimodule4-CY性と同値。Noetherian性は別。 |
| 第一Serre判定の有限分解 | `prop:diagonal-serre-distributivity`、`cor:first-serre-eight-corners`。下三角6cornerは二次性、両端2cornerは二方向rank26。全対角のExt0/1は消え、内部対角は四次商次元83/183の二条件となる。上三角6cornerと全反復は残る。 |
| 任意のAS閉軌道fiber | `thm:local-as-at-any-regular-point`、`cor:as-closed-orbit-fiber-as`。任意Koszul–AS特殊点からの一般化、閉軌道代表がASであるfiberの全点認識。Noetherian性は代表に同仮定。AS性の逆向きの特殊化は未証明。 |
| 固定netでのSerre判定安定 | `prop:fixed-net-serre-termination`。有限候補上ではある有限段で安定するが、停止段数の実効的・一様な上界は未証明。 |
| 古典点の全形式分類 | `thm:formal-poisson-classification`、`thm:jacobi-nilradical-complete`。21変数23二次式、Grassmann錐とconic錐、nilradical長385・指数3。 |
| 実際の代数的成分と圏 | `thm:classical-algebraic-components`。古典点を通る成分は113/104次元、一般軌道余次元8。Jordanian半安定部分は二軌道。一般Grassmann/Jordanian/古典の導来圏を区別。 |
| 古典GIT fiberの全schemeと全軌道 | `thm:classical-git-fiber-algebraic`、`thm:classical-git-fiber-four-components`、`thm:classical-fiber-normal-forms`。F_cl≅Gs×^H N_J、H=PGL2×μ5。被約成分107次元三つ・103次元一つ、全点左右Noetherian AS。fiber内GL/Gs軌道一致。九つの標準形族と古典・非零Jordanianの二点が全indexed同型類を尽くす。非標準的な同型のテンソル係数表示とnullconeのscheme重複度は未計算。 |
| 形式的な曲面拡張 | `thm:surface-poisson-restriction`、`thm:surface-formal-ambient`、`thm:surface-formal-central-extension`。固定滑らか切断のPoisson拡張、可逆Cartier ideal、正則中心元による商。代数化・量子化の一意性・二中心元の同時持上げは含まない。 |

一般理論そのものは既知であり、本研究への具体的適用の新規性の最終確認は未了。
今回の証明点検・計算・組版の範囲は [再現手順](../docs/reproduction.md) に明記する。
原稿にある全証明を今回すべて独立に検証したとはしない。形式証明器は使用していない。

二重直線商の第3型は定理 `thm:double-line-third-exclusion`、第5・第7型は定理 `thm:double-line-fifth-seventh-exclusion` で全排除。後二型の残余単項式について、重み付き Jordan 鎖から485配置を生成し、階数条件の ideal による剰余で非スカラー自己準同型の存在を確認する。

第8型の第二行列式は $w H(u,v)$ に限る。$N_w$ の階数は三（定理 `thm:double-line-eighth-simple-ranktwo-exclusion`）。重複度零の全排除は定理 `thm:double-line-eighth-binary-rankthree-exclusion`、`thm:double-line-eighth-binary-ranktwo-exclusion` と系 `cor:double-line-eighth-rankone-exclusion`。重複度三以上は命題 `prop:double-line-eighth-w-multiplicity`、二重因子は定理 `thm:double-line-eighth-double-factor-exclusion` で全排除。二重因子の最終四族の剛性階数は有理関数体上で求め、階数十八の全特殊点に上界を延長した。一重・階数二の枝では結合の重みを絞り、接合階数を保ちながら $N_u$ の trace が変わる変形で最後の配置を全排除した。一重・階数三の枝では零固有値側の Jordan 型 $(3,1)$ と $(2,2)$ の両方で接合右核三次元を排除し、零固有値側から出る block は非零となる。残る右核四次元では交換子階数一なら接合写像階数一、交換子階数二なら接合写像零（命題 `prop:double-line-eighth-simple-rankthree-kernel`）。零固有値側が平方零で $q|_{\ker B}\ne0$ のときは $BP\ne0$、交換子階数二に限る。

零固有値側が平方零（Jordan型 $(2,2)$）の枝を定理 `thm:double-line-eighth-squarezero-exclusion` で全排除。重みの一致・一段のずれを分け、trace 変形と十二個の表示の剛性を有理関数体上で処理した。この段階で第8型の残余は零固有値側が $(3,1)$ の枝に限られた。命題 `prop:double-line-eighth-length-three-weights` で、長い鎖の重みを $0,1,2$ とすると短い鎖は重み $1$、一固有値側は重み $2$ に限られ、$P=0$ と短い鎖から長い鎖への係数 $v\ne0$ が必要と示した。
定理 `thm:double-line-eighth-exclusion` で第8型を全排除した。最後の表示で交換子階数一は二根の組に帰着し、同根は非 Schur、異根は第二方向の剛性階数22。階数二では接合階数18を保つ跡変形が存在する。

### 課題別の着手手順

#### P1：候補被覆を実際に決める

読む順は `global_recognition.tex` → `jordanian_completion.tex` →
`finite_candidate_space.tex` → `determinantal_sheaves.tex` → `first_net_stability.tex` →
`linear_kernel_extensions.tex` → `smooth_quotient_completions.tex` →
`boundary_completions.tex` → `cross_quotient_completions.tex`。
第一netはdet≠0の純層locusと、det=0・一般rank4の五次数型に絞る。
一般rank≤3と(1,1)は二次Frobenius条件に反するため除外済みである。
古典の一定rank4と非零Jordanianは既知の一意性で先に確定する。
残る各層でrank18 incidence、両netのrank49、二方向のrank26、支持条件を解き、候補被覆の存在・次数・退化を求める。
線型核型は `[K3 C;0 Q2]` と五商型の拡大分類で全第一netを尽くした。
Q2=ell I2の枝は基点なしpencilのM_dropと共通一次因子付きの二軌道をともに全排除済み。
非分裂二直線商 `Q2=[[u,w],[0,v]]` の(1,2)六型も全排除した。
滑らかな商は特異・非特異の両枝を全排除した。
命題 `prop:split-nonmonomial-high-multiplicity` は分裂商の $\{0,3\},\{1,3\},\{2,3\}$ 型で、第二行列式を $u^rH(v,w)$ に制限し、$r=5$ を全排除する。$r=4$ では一次元零固有値側から四次元一固有値側への結合が巡回的で、逆向きは零。$\{0,3\}$ 型は第二拡大成分の接合階数の下界で排除し、他の二型の三つの重み配置も定理 `thm:split-nonmonomial-multiplicity-four-exclusion` で全排除した。第一拡大の接空間条件により一次元四段に限った後、第二拡大の接合像が非零となることを示す。

分裂商の重複度三で零側が長さ二の鎖を持ち $P=0$ なら、命題 `prop:split-multiplicity-three-one-way` により $[J,F]=0$、$\operatorname{rank}(J-tF)\le1$ が必要となる。$g=u^2$（$\{0,3\}$ 型）では第二成分の接合階数下界と第一成分の射影条件が両立せず、この枝は全排除する。残る二型も定理 `thm:split-multiplicity-three-one-way-exclusion` で全排除した。$J-tF$ の階数一では第二成分の列と交換子像を比較し、階数零では接合像または第一方向の剛性で排除する。

命題 `prop:split-multiplicity-three-two-way` で、$\{0,3\}$ 型の重複度三では零側の長さ二の鎖を両方向結合も含めて全排除した。半単純なら $\operatorname{rank}P\le1$。他の二型で長さ二の鎖を持ち $p_0\ne0$ なら、交換子階数と $N_v$ の階数は二、接合階数 $\gamma$ は零で、$a_0=a_1$、$p_1=p_0J$ に限る。

定理 `thm:split-zero-three-multiplicity-three` で、$\{0,3\}$ 型の重複度三の半単純な零側も全排除した。第二成分 $u^2$ の像を右核の一側射影で表し、$P$ と純粋な零側の右核の次元で分け、第一または第二成分の接写像の階数を制限する。この型の重複度は二以下である。

命題 `prop:split-zero-three-multiplicity-two-semisimple` により、$\{0,3\}$ 型の重複度二・半単純零側では $F\ne0$、$J=tF$、$P\ne0$。一側への右核の射影 $Y$ は一次元で $F(Y)\not\subset Y$。$q\ne0$ なら $Y=\operatorname{im}q$ である。第二成分の $uw$ 方向の接写像が非零でなければならないことを用いる。

定理 `thm:split-zero-three-multiplicity-two-semisimple-exclusion` で、$\{0,3\}$ 型の重複度二・半単純零側を全排除した。$w^2$ 方向が接写像を零にするため、第二成分に必要な階数二に達しない。$q\ne0$ では、二つの $P$ の像と $q$ の支持に対応する三つの重みが零側の全次元を占める。

定理 `thm:split-zero-three-multiplicity-two-length-three` により、$\{0,3\}$ 型の重複度二では零側の長さ三の鎖も全排除した。第二成分の評価を $D^2$ の像で制御し、第一方向の接写像の階数が高々一となる。残る零側の Jordan 型は $(2,1)$ に限られる。

命題 `prop:split-zero-three-multiplicity-two-short-chain` と定理 `thm:split-zero-three-multiplicity-two-one-way-exclusion` で、$\{0,3\}$ 型の重複度二・$(2,1)$ 型では $P=0$ を全排除した。第二拡大成分の $uw$ 方向から短い鎖の重みと二つの固有値を決め、最後の $q$ の階数一は接合階数を保つ変形、階数二は第二方向の剛性階数20で除く。

命題 `prop:split-zero-three-multiplicity-two-reverse` により、$\{0,3\}$ 型の重複度二・$(2,1)$ 型で $q=0$ かつ $LP=0$ の場合も排除した。$J-tF\ne0$ なら接合階数を保つ相対係数の変形があり、零なら最後の表示の第二方向の剛性階数は16。

定理 `thm:split-zero-three-multiplicity-two-both-directions` で $q=0,LP\ne0$ も排除した。$uw$ 方向の非零性から零側の純粋な右核が一次元に限られ、接合階数条件から交換子像は高々一次元となるが、$LP\ne0$ が独立な射影を強制する。$\{0,3\}$ 型の重複度二は $(2,1)$ で両方向結合の場合だけが残る。

命題 `prop:split-zero-three-multiplicity-two-rank-q` により、重複度二・両方向結合の残余で $q$ は階数一に限られる。階数二を仮定すると、第二成分の接合像が全階数を占め、交換子の純粋な一側成分が第二右核の一側射影に含まれる。これを重みと第一方向の剛性に照らして排除する。

命題 `prop:split-zero-three-multiplicity-two-rank-p` で、$P$ が階数二なら交換子像の零側射影 $h$ と純粋な零側の右核次元 $d$ は $h=d=2$ となることを示した。$h=1$ の場合は $P$ が一側を零側の長さ二の鎖に同一視し、第二右核の次元二・三のいずれでも接合条件が矛盾する。

定理 `thm:split-zero-three-multiplicity-two-rank-one` で $P$ の階数二を全排除した。第二右核の次元二・三のいずれでも交換子像が一側と交わらないことから、一側からの交換子列が階数一に落ち、その重み制約が $q$ と矛盾する。両方向結合とも階数一に限られる。

命題 `prop:split-zero-three-multiplicity-two-short-weight` は短い鎖の重みを $0,1,2$ に限定する。結合支持で候補を $-2,-1,0,1,2,3$ に絞り、負の重みと重み三を接合列と両方向の剛性から排除した。

定理 `thm:split-zero-three-multiplicity-two-short-weight-two` で重み二を全排除した。$P$ の像が長い鎖の終端なら $uw$ の接写像が消え、始端なら接合階数と短い鎖の $f$ の評価が矛盾する。残る重みは $0,1$。

命題 `prop:split-zero-three-multiplicity-two-support` は両結合の一側の支持を重み零に限定し、$LP\ne0$ を課す。一側の二段 $0,1$ は接合列で全排除され、残る二段は $-1,0$ である。

定理 `thm:split-zero-three-multiplicity-two-exclusion` で $\{0,3\}$ 型の重複度二の残余を全排除した。$J-tF\ne0$ では接合階数を保つ同時共役でない変形があり、零なら右核の次元と接合像から矛盾する。この型の重複度は一以下である。

定理 `prop:split-zero-three-multiplicity-one-length-four` と系 `cor:split-zero-three-multiplicity-one-jordan` により、$\{0,3\}$ 型の重複度一では零側の長さ四の鎖と半単純な型を除いた。前者は $D^2$ による第二成分の評価から第一方向の剛性が失われ、後者は $uw$ 方向が第二右核上で消える。

命題 `prop:split-zero-three-multiplicity-one-three-one` で重複度一・$(3,1)$ の短い鎖の重みを $0,1,2$ に限定した。また命題 `prop:split-zero-three-multiplicity-one-two-two` で $(2,2)$ の $q=0$ かつ $X(\ker L)\subset\ker L$ の枝を排除した。重みが揃う残余では接合階数十八を保つ跡変形がある。

定理 `thm:split-zero-three-multiplicity-one-two-two-q` により、重複度一・$(2,2)$ で $q=0$ の枝を全排除した。$X$ が $\ker L$ を保たない場合、二本の鎖は一段ずれる。重み一の block の固有値と交換子像から、接合階数条件または Schur 性に反する。

定理 `thm:split-zero-three-multiplicity-one-two-two-coupling` で、重複度一・$(2,2)$ の $P=0$ の枝も排除した。核を保つ場合は第二成分の評価または跡変形、保たない場合は中間重みの第一成分の評価を使う。さらに鎖の開始重みの差が二以上となる場合も第一方向の剛性で排除した。

命題 `prop:split-zero-three-multiplicity-one-aligned-exclusion` により、重複度一・$(2,2)$ で二本の鎖の開始重みが等しい枝を全排除した。交換子の階数に応じ、直和分解、跡変形、または第二方向の剛性階数21で排除する。残る開始重みの差は一である。

定理 `thm:split-zero-three-multiplicity-one-two-two-exclusion` で重複度一の $(2,2)$ を全排除した。一段ずれた配置で一側の重みが一なら、交換子像と接合階数で絞り、最後の枝を跡変形で排除する。重み零なら接合列の独立性に反する。残る Jordan 型は $(3,1),(2,1,1)$。

両側の行列式が恒等的に零の枝は `thm:both-singular-classical` により完了した。非古典対では非零の側の可逆評価を単位行列にする。線型原始核は `thm:linear-kernel-complete-exclusion` で全排除した。片側だけが特異なら、四成分二次核だけが残る。

- `thm:linear-residual-unique-ranks` で線型核の最後の二型一族は交換子階数2、商の接合の核次元4、接続零を要する。`thm:linear-nonsplit-final` で非分裂な交差商を排除した。ker BA 上の五写像の独立性を使い、両積階数1の (3,3) では34次元に高々9条件で同時共役の24次元を超える。(4,2) では接続を保つ明示変形がある。
- `thm:split-three-three-excluded` で分裂商の {3,3} を排除した。交換子像 R が生成する部分 W は次元4以上で、二核の和に含まれない。核の和を消し W を消さない行 ψ を取り、As−Br∈R となる r,s∈R で (rψ,sψ) を作る。これが同時共役なら全ての一次結合の冪の跡が不変となる。語の隣接交換で R に戻す帰納法と、可換な部分商への上三行の評価が矛盾を与える。二核が交わる場合も含む。
- `prop:quadratic-four-regular-compression` の15次行列の階数は8。交換子階数一は `thm:quadratic-four-no-rank-one-commutator` で全排除した。両端の交換を除き (rank A, rank B, rank [A,B]) は (4,2,2),(3,3,2),(4,1,2),(3,2,2),(3,2,3)。次は階数和が8の等号層で、三角表示の二つの非対角ブロックが誘導する写像の消滅を用いる。階数和が小さい二層は別に扱う。

線型核と四成分二次核で使う `lem:schur-rank-one-commutator` では、交換子 yη の像が生成する可換な部分と、η が双対を生成する商の台が交わらない。線型核では上三行の接合微分の必要階数を可換な部分・商での評価と比較し、唯一の等号の場合は分裂商の階数低下五点と接続で除く。四成分二次核では圧縮後の角の階数1は双線形形式の関係で除き、角が零なら商上の行列の跡か先頭の二次式を動かす。一般の二つの非零行列式にこの排除を適用していない。

境界netでは、primitive kernelとstabilizerのLie持上げから全候補を覆う不変部分空間または重み付き表示を先に求める。
一般rank計算だけではrank-drop境界が残るので、minorと非scalar Endの恒等式で特殊点まで閉じる。
滑らかな五次曲線の線束だけに制限せず、特異・可約・非被約のFitting曲線も扱う。
層別化の存在定理を、その層の具体的な列挙と混同しない。

有理数の候補行列が得られたら `scripts/analyze_candidate.py --input candidate.json` を使う。
入力は15×5のRと15×10のS、係数は整数または分数字列。
rank18、支持、両方向rank49/26、巡回次数3–5の二次性、第一netの型と既知の排除条件を厳密判定する。
`--first-serre` で最初の全Serre複体も追加できる。
有限条件を通過した一般候補はAS未判定として残し、数値一致だけで採用しない。

#### P2：残った候補のAS・Noetherian性を証明する

`as_recognition.tex` の全inverse Serre反復を基準にする。
最初の必要条件は階数(179,1429,1801)、両末端は1→25→50→49である。
`serre_corner_reduction.tex` により二次性で下三角6cornerが消滅し、両端は二方向のrank26で処理できる。
全対角のExt0/1は消滅し、Ext2は三つの関係配置の分配欠損Δ_iに等しい。
両剛性の後は、四次商次元83/183の二条件と、
上三角6corner `(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)` のExt0/1/2消滅を決める。
これらが二次性と両剛性から自動的に従うか、U1が全ASへ十分かは未証明。
二次Frobenius性だけの十分性は明示反例で否定済みである。
新反例は `--demo quadratic-boundary --first-serre` で再現でき、
両Θ49・巡回quad全通過と両Ψ15/20・Ext1=19を同時に検査する基準入力にする。
候補数の一様上界からSerre停止段数の上界を推論しない。
`serre_finiteness.tex` によりAS構成可能性は一様有限停止と同値である。全次数flatなchartで
Koszul障害加群の有限生成・生成次数を調べる。局所環上のNoetherian性だけから
共通開近傍のflatness/coherenceが従うとは仮定しない。
各具体的な候補族でgeometric helixの構成、古典モデルへのfiltration、
または全反復を伝播させる補題を狙う。左右Noetherian性は独立に確認する。

#### P3：大域的な完全性を閉じる

古典GIT fiber内の全軌道は九つの標準形族と古典・Jordanianで確定した。
任意のAS閉軌道代表からも同じfiber全体のAS認識が得られるので、他fiberでは閉軌道代表をまず調べる。
`structural_moduli.tex` により古典fiber全体と適切な飽和近傍には第三成分が接合できない。
次は、その近傍の外の既知成分の特異locusと他の閉軌道を調べ、追加成分の接合が可能かを決める。
全AS点のG_s半安定性と、その閉軌道代表へのAS性の特殊化は別々の未解決問題である。
非標準的な同変模型のテンソル係数表示は、他fiberの認識に必要な範囲で計算する。
古典第一netを保つ不安定非AS境界は二次性を失う。新しいM_cycの非Koszul例は二次性を保つが、
そのG_s不安定性や、両剛性を課したlocusの全境界についてはまだ結論していない。
古典点を通らない成分と、残るrank4の基点・因子退化を覆う。
Kronecker brickだけからarrow SL3を含む半安定性を結論してはならない。具体的反例は `prop:kronecker-brick-arrow-unstable`。
全第一netの分岐と全completionを覆ったことを示してから、標識忘却を扱う。
形式Wronskiの次数42やPoissonの二成分を、全量子化モジュライの次数・成分数と同一視しない。

### 追加の認識上の注意

- 第一Serreの最終cokernelは1097、両末端cornerでは Ext¹=End_C(L)/C、Ext²=Ext_C¹(L,L)。古典・Jordanian第一関係上の有限認識は `cor:two-net-finite-serre-recognition`。78次元双対は `Triv4(B!)`。高次Gröbner基底も検討する。
- 二次PBW表示の不存在は中央三矢に対する合計5・10の三つ組の内積を7にできないことによる。正のrankベクトル(1,2,3,1)は3-RFを排除するが、Euler行列のunipotenceはcohomology次数間の相殺を排除せず、3-hereditaryも全反復条件である。
- GIT不変式生成元は未計算で次数は105の倍数。具体的な一径数群による古典点への退化も十分条件の実用的入口である。別の不安定AS点があれば、その第一関係は古典型でもJordanian型でもない。固定六重根の局所長5,9,5を全量子化空間の被覆次数やnullconeのscheme重複度としない。
- 形式Cartier拡張の補助経路ではquantum Serre偏極との一致、二中心元の同時持上げ、対の代数化が残る。標識忘却では indexed同型、trace、Zhang twist、helix mutationを区別する。
- 候補判定の入力仕様と実行方法は [再現手順](../docs/reproduction.md) を参照する。主原稿の証明、論理点検、厳密計算の実行、形式証明器の確認、新規性は別々に扱う。

## 9. 定義・先行性・依存

`A_5` は標準二次Koszul AS型。一般のnoetherian性は未決なので三様体には
`A_5^noeth` を用いる。全標準tailsを保つqgr同値からは、AS Ext^0,1消滅による
飽和性を使ってindexed algebraを復元できる（主稿 `cor:marked-as-reconstruction`）。
Euler degree40の内在的minifoldとの比較は標準threadの存在を含む。
一周期graded表示は現行矢次元と一致しないが、別偏極・Veroneseによる表示を排除しない。

基礎helix/AS/qgr、古典HH、Poisson被約分類、一般formality・変形比較・Jordanian公式、
Borel不動点定理、Artin近似、stable noetherian性、一定階数netの分類、Wronski写像の
有限平坦性・次数・重根のSchubert幾何は既知。
本稿の具体的な適用、全係数計算、有限不変量、局所det座標、全radical、成分・HH、
固定第一関係の全分類と有限Serre認識、全第一関係上の有限候補空間、
古典GIT fiberの同変代数的模型・四成分・全軌道の標準形について、先行性の網羅的確認は未了である。
Beauvilleの層と線型表示の対応そのものを新結果とはしない。
Jordanian相対逆twistはnc-mukai-umemuraの議論を方法として比較したが、
本稿の道順序に必要なgaugeを明示し、作用の持上げ・通常Schur性・相対剛性を自己完結に証明した。
他研究の未公表定理を証明の入力にはしていない。[文献確認](literature.md) を参照。

今回、新しい有限候補空間・純層対応・同変模型の論理を点検し、計算で扱える個別行列・係数は再現資産へ分けた。
原稿の全証明を今回すべて独立に再検証したという意味ではなく、形式証明器による検証も行っていない。
計算・組版・保存の実施状態は [再現手順](../docs/reproduction.md) と研究方針で区別する。

命題 `prop:split-zero-three-multiplicity-one-top-chain` では、重複度一の $(3,1)$ 型で短い鎖が重み二にあり、両方向結合を持つ場合をさらに制限した。一側の重みが零なら終端ブロックの $1/t$ 固有空間が接合余核で消え、第一方向の接写像が階数一以下になるため全排除される。一側の重みが一なら、$q$ に消される終端の $1/t$ 固有ベクトルか、始端の固有値 $1/t$ が必要である。残余では接合列と両方向の接写像を比較する。

定理 `thm:split-zero-three-multiplicity-one-top-two-way` で最高重みの両方向結合を全排除した。重み一では終端の固有ベクトルが $q$ に消される場合は第一方向の接写像が不足し、そのような固有ベクトルがなければ始端での $u^2$ の評価が接合条件に反する。

命題 `prop:split-zero-three-multiplicity-one-top-q` で、最高重みの短い鎖を持つ $(3,1)$ 型の逆向き結合は終端空間に支持する場合に限られる。始端は終端ブロックのコンパニオン表示で第二方向の剛性階数十九、中間は接合階数十八を保つ跡変形により排除する。

定理 `thm:split-zero-three-multiplicity-one-top-q` は終端空間に支持する逆向き結合を排除する。始端と中間がともに $1/t$ のとき、接合像は終端空間の交換子商を張る。交換子像を固定し、その全射性を保つ跡変形がある。順向き結合だけの枝も定理 `thm:split-zero-three-multiplicity-one-top-exclusion` で全排除され、短い鎖の重みは零または一となる。

定理 `thm:split-zero-three-multiplicity-one-two-one-one-weights` で $(2,1,1)$ 型の二本の短い鎖の重みを零と一に限定した。外側の重みは結合の支持で $-1,2$ に絞り、重み $-1$ は終端の二次評価、重み二の残余は接合階数を保つ跡変形で排除する。

定理 `thm:split-zero-three-multiplicity-one-two-one-one-upper-two-way` で $(2,1,1)$ 型の重み $(1,1)$ の両方向結合を全排除した。終端の固有空間と $q$ の核の交わりを法として二次評価を零に保つように $q$ を変え、接合階数十八のまま跡を動かす。

定理 `thm:split-zero-three-multiplicity-one-two-one-one-upper` で重み $(1,1)$ の一方向結合も全排除した。終端結合は階数一の二次評価を保つ跡変形と二つの表示の剛性階数十八、始端結合は巡回表示の剛性階数二十一で排除する。

定理 `thm:split-zero-three-multiplicity-one-two-one-one-lower` で $(2,1,1)$ 型の重み $(0,0)$ を全排除した。逆向き結合だけなら終端が二次評価で消え、両方向結合は跡変形、順向き結合だけの二表示は剛性階数二十一で排除される。残る重みは $(0,1)$。

命題 `prop:split-zero-three-multiplicity-one-two-one-one-mixed` で重み $(0,1)$ の逆向き結合だけの枝、終端に値を持つ順向き結合、および重み零の短い鎖だけに値を持つ順向き結合を全排除した。残る $P$ は長い鎖の始端成分を持つ。

定理 `thm:split-zero-three-multiplicity-one-two-one-one-exclusion` で $(2,1,1)$ 型を全排除した。重み $(0,1)$ の両方向結合は跡変形、順向き結合だけの六表示は有理関数体上の剛性階数 $23,23,20,19,19,20$ で排除する。重複度一で残る Jordan 型は $(3,1)$。

命題 `prop:split-zero-three-multiplicity-one-three-one-q` は $(3,1)$ 型の逆向き結合だけの枝を、短い鎖の重み一かつ結合の支持が重み一・二の場合に限定する。右核上の $uw$ 評価と終端の $f$ 評価から直和分解を導く。残った枝も定理 `thm:split-zero-three-multiplicity-one-three-one-p` で排除した。第一方向の剛性が終端ブロックを対角化し、接合階数を保つ跡変形が残る。

命題 `prop:split-zero-three-multiplicity-one-three-one-p-weights` で $(3,1)$ 型の順向き結合の重みを短い鎖の重み以下に限定した。重み二は直和分解、短い鎖が重み零で順向き結合が重み一の場合は接合像の次元の矛盾で排除する。

定理 `thm:split-zero-three-multiplicity-one-three-one-lower` で $(3,1)$ 型の短い鎖の重み零を全排除した。始端成分の有無と逆向き結合の有無を分け、残余は跡変形と二表示の第二方向の剛性階数二十三で排除する。

定理 `thm:split-zero-three-multiplicity-one-three-one-middle-p` で $(3,1)$ 型の順向き結合が重み一に値を持つ枝を全排除した。二次評価から短い鎖の固有値と結合の長い鎖成分を決めると、右核は一次元になり、交換子階数または第二成分の評価と矛盾する。

定理 `thm:split-zero-three-multiplicity-one-exclusion` で分裂商 $\{0,3\}$ 型の正の重複度を全排除した。最後の $(3,1)$ 型では一方向結合を接合像の次元で排除し、両方向結合を二表示に縮約して第二方向の剛性階数二十二で排除する。残るのは重複度零。

命題 `prop:split-zero-three-multiplicity-zero-jordan` は重複度零で $N_u$ の階数零・一と Jordan 型 $(5)$ を排除する。階数一では核上の作用の巡回性が二次因子を固定し、残るモニック二次因子を動かして接合階数十八を保つ跡変形を得る。

命題 `prop:split-zero-three-multiplicity-zero-four-one-initial` は重複度零の $(4,1)$ 型を全排除する。重み零の残余は終端スカラーの跡変形、重み一の残余は終端での二次評価と Cayley--Hamilton の恒等式で排除した。

命題 `prop:split-zero-three-multiplicity-zero-three-two-weights` で $(3,2)$ 型の短い鎖の開始重みを一に限定した。一重みだけを共有する両配置と、始端が揃う配置を交換子と二次評価で排除する。

定理 `thm:split-zero-three-multiplicity-zero-three-two` で終端が揃う枝も全排除した。終端の接合像は非不変直線であり、跡変形または二つの表示の第二方向の剛性階数二十一で排除する。

命題 `prop:split-zero-three-multiplicity-zero-three-one-one-extreme` で $(3,1,1)$ 型の短い鎖の重み $(0,0),(0,2),(2,2)$ を全排除した。重み $(0,2)$ の最後の表示は二つのコンパニオン行列で記述され、第二方向の剛性階数は二十三である。

定理 `thm:split-zero-three-multiplicity-zero-three-one-one` で $(3,1,1)$ 型を全排除した。重み $(1,1)$ の最後の枝では、接合余核を与える線型形式を固定する階数一の変形で、接合階数十八を保ったまま跡を動かす。

定理 `thm:split-zero-three-exclusion` で分裂商 $\{0,3\}$ 型を全排除した。重複度零の最後の $(2,2,1)$ 型は、始端が一致する配置と一段ずれる全配置で、二次評価からの直和分解または接合階数十八を保つ跡変形が得られる。

命題 `prop:split-nonmonomial-multiplicity-zero-jordan` で分裂商 $\{1,3\},\{2,3\}$ 型の重複度零を三 Jordan 型に限定した。第二方向の $u^2$ 評価が必要なので平方零は不可能であり、$(3,2)$ 型では短い鎖が長い鎖より先に始まる配置と、始端が揃う配置を排除した。後者の $g=uw$ の四表示の第二方向の剛性階数は二十四である。

定理 `thm:split-nonmonomial-multiplicity-zero-three-two` で分裂商 $\{1,3\},\{2,3\}$ 型の重複度零の $(3,2)$ 型を全排除した。短い鎖の始端が重み一なら接合像の重み別次元、重み二なら終端の二次評価と直和分解を用いる。

命題 `prop:split-nonmonomial-multiplicity-zero-four-one-top` で両分裂商の $(4,1)$ 型における短い鎖の重み三も排除した。終端の交換子方向は第二成分の評価と独立な追加方向を与える。

定理 `thm:split-nonmonomial-multiplicity-zero-four-one` で重複度零の $(4,1)$ 型を両分裂商で全排除した。$g=w^2$ では重み別の接合像で全排除し、$g=uw$ の残り六表示は剛性階数二十二または二十三で排除する。

命題 `prop:split-nonmonomial-multiplicity-zero-three-one-one-extreme` で両分裂商の重複度零の $(3,1,1)$ 型について、短い鎖の重み $(0,0),(2,2)$ を全排除した。最後の五表示は第二方向の剛性階数二十二または十七であり、残る一方向は跡変形で排除する。

命題 `prop:split-nonmonomial-multiplicity-zero-three-one-one-mixed-top` で両分裂商の重複度零の $(3,1,1)$ 型について、短い鎖の重み $(0,2),(1,2)$ を全排除した。$g=uw$ は跡変形、$g=w^2$ は十三表示の第二方向の剛性階数二十〜二十三で排除する。

定理 `thm:split-nonmonomial-multiplicity-zero-exclusion` で分裂商 $\{1,3\},\{2,3\}$ 型の重複度零を全排除した。最後の $(3,1,1)$ 型の重み $(0,1),(1,1)$ は跡変形と十二表示の第二方向の剛性階数二十〜二十三で排除する。

命題 `prop:split-nonmonomial-multiplicity-one-jordan` で分裂商 $\{1,3\},\{2,3\}$ 型の重複度一の零側から $(4)$ と半単純型を排除した。半単純な $g=uw$ の枝は巡回コンパニオン行列の跡変形で排除する。

命題 `prop:split-two-three-multiplicity-one-aligned-two-two` で分裂商 $\{2,3\}$ 型の重複度一の $(2,2)$ 型について、二本の始端の重みが揃う配置を全排除した。終端に支持する逆向き結合は $u^2$ 評価を消し、残余は交換子像と $w^2$ 評価の始端・終端成分の比較で排除する。

命題 `prop:split-one-three-multiplicity-one-aligned-two-two` で $\{1,3\}$ 型の揃った $(2,2)$ も排除した。終端に入る順向き結合では始端の行列を階数一だけ変えて接合階数十八を保つ。

命題 `prop:split-nonmonomial-multiplicity-one-staggered-two-two-support` で両分裂商の重複度一の $(2,2)$ 型は始端の重みが一段ずれる場合だけとなる。順向き・逆向き結合は重み零か一に限られ、$\{2,3\}$ 型では逆向き結合の支持は重み一に限られる。

命題 `prop:split-nonmonomial-multiplicity-one-staggered-two-two-p` でずれた $(2,2)$ 型の非零の順向き結合は重み零に限られる。重み一に値を持つ場合、接合条件がその像を一固有直線に限定するので直和分解が生じる。

定理 `thm:split-two-three-multiplicity-one-two-two` で分裂商 $\{2,3\}$ 型の重複度一の $(2,2)$ 型を全排除した。$\{1,3\}$ 型の $(2,2)$ では逆向き結合だけが残る。$g=w^2$ の順向き結合だけの二表示の剛性階数は二十三。

系 `cor:split-nonmonomial-multiplicity-one-two-two-exclusion` で $g=uw$ の逆向き結合だけの場合も全排除した。$u^2,w^2$ の評価が共に残る条件は、交換子または第一方向の評価による消滅と矛盾する。

命題 `prop:split-nonmonomial-multiplicity-one-two-one-one-weights` で両分裂商の重複度一の $(2,1,1)$ 型の短い鎖の重みを零と一に限定した。両短鎖が重み一なら逆向き結合は零である。外側の重みの最後の枝は巡回ブロックを固定した跡変形で排除する。

定理 `thm:split-nonmonomial-multiplicity-one-two-one-one-upper` で両分裂商の重複度一の $(2,1,1)$ 型の重み $(1,1)$ を全排除した。順向き結合の支持を分け、交換子像と接合像の和を固定または同じ次元に保つ跡変形を構成する。

命題 `prop:split-two-three-multiplicity-one-mixed-upper-forward` で分裂商 $\{2,3\}$ の重複度一、$(2,1,1)$ 型、短鎖の重み $(0,1)$ における重み一への順向き結合を排除した。接合像と交換子像の和を重み零へ射影すると、重み一との交わりは順向き結合の直線だけである。終端の右核評価によりその直線が不変になり、終端商に禁止される固有値 $a$ が生じる。

命題 `prop:split-nonmonomial-multiplicity-one-two-one-one-reverse` は両方向結合を全排除し、逆向き結合を分裂商 $\{2,3\}$ の $(0,1)$ で $f_t(N)=0$ の場合に限る。重み一支持の逆向き結合は交換子像で一側を消す。重み零支持では右核が長い鎖の始端を検出することから、終端と一側の接合余核での残り方を制御する。

定理 `thm:split-nonmonomial-multiplicity-one-two-one-one-no-reverse` で逆向き結合を全排除した。残った分裂商 $\{2,3\}$ の重み $(0,1)$ では、接合像の重み零への射影で短い鎖の固有値が二根に限られ、Schur 性による正規化後の二表示はともに第二方向剛性階数二十三となる。

定理 `thm:split-two-three-multiplicity-one-two-one-one-low` で分裂商 $\{2,3\}$ の重複度一、$(2,1,1)$ 型の重み $(0,0)$ を全排除した。始端の右核と Schur 性から短い二鎖上の巡回作用の二次式が零となり、残る二表示はともに第二方向剛性階数二十三である。

定理 `thm:split-two-three-multiplicity-one-two-one-one` で分裂商 $\{2,3\}$ の重複度一の $(2,1,1)$ 型を全排除した。重み $(0,1)$ の最後の順向き結合では、長い鎖の始端への射影が零かどうかで分け、どちらも短い鎖の固有値を変えても接合階数が保存される。

命題 `prop:split-one-three-multiplicity-one-two-one-one-low-terminal` で分裂商 $\{1,3\}$ の重複度一、$(2,1,1)$ 型の重み $(0,0)$ における終端結合を排除した。右核に始端成分が必要であり、重み零の二次評価の射影階数が二となるため、右核を保って他の固有値を動かせる。

命題 `prop:split-one-three-multiplicity-one-mixed-upper-forward` により、分裂商 $\{1,3\}$ の重複度一、$(2,1,1)$ 型では残る重み $(0,0),(0,1)$ の双方で順向き結合は重み零に値を持つ。混合重みでは交換子像と接合像の和の重み零への射影が高々一次元なので、重み一との交わりの次元別に跡変形が得られる。

定理 `thm:split-one-three-multiplicity-one-two-one-one-mixed` で分裂商 $\{1,3\}$ の重複度一、$(2,1,1)$ 型の重み $(0,1)$ を全排除した。第二方向の変形評価と Schur 性から重み一全体が交換子像と接合像の和に入り、終端作用だけの跡変形が接合階数を保つ。

定理 `thm:split-one-three-multiplicity-one-two-one-one` で分裂商 $\{1,3\}$ の重複度一の $(2,1,1)$ 型を全排除した。最後の $(0,0)$ では接合像と交換子像の和の重み零射影を使う。射影が平面のとき、消去線型形式 $\eta$ と $\eta M$ を固定して二次評価の像を平面内に保つ。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-weights` で、両非単項式分裂商の重複度一、$(3,1)$ 型の短鎖の重みは $0,1,2$ に限られる。重み二の両方向結合も、終端での第一方向剛性と右核次元一から排除した。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-top-no-reverse` で短鎖が重み二の逆向き結合を両分裂商で全排除した。重み零支持なら右核の評価と交換子像が両立せず、重み一支持の最後の共通表示の第二方向剛性階数は二十一・二十である。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-top-forward-support` で、短鎖が重み二なら順向き結合の値も重み二に限られる。重み零への結合では交換子の三方向が右核次元を超え、重み一への結合では第二成分の評価が交換子余核で残る。

定理 `thm:split-two-three-multiplicity-one-three-one-top` で分裂商 $\{2,3\}$ の重複度一、$(3,1)$ 型の短鎖の重み二を全排除した。右核の二次評価で接合像と交換子像の和の終端部分が順向き結合の直線となり、その上の跡変形が接合階数を保つ。

定理 `thm:split-one-three-multiplicity-one-three-one-top` で分裂商 $\{1,3\}$ の重複度一、$(3,1)$ 型の短鎖の重み二を全排除した。終端への接合像と交換子像の制約により跡変形を構成でき、残る四表示は第二方向剛性階数二十二または二十三である。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-two-way` で、両分裂商の重複度一、$(3,1)$ 型、短鎖の重み零の両方向結合を全排除した。接合条件は右核次元と交換子階数をともに二に固定し、第二成分の右核上の評価と矛盾する。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-reverse-support` で、短鎖が重み零の場合の逆向き結合の支持は重み零に限られる。重み一支持では両分裂商とも短鎖が直和因子となる。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-forward-terminal` により、短鎖が重み零なら順向き結合の値は重み零または一に限られる。終端結合では終端直線が交換子像に入るので、この直線上の固有値を動かしても接合階数十八が保たれる。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-forward-middle` で、短鎖が重み零の場合の重み一への順向き結合を分裂商 $\{1,3\}$ で全排除し、$\{2,3\}$ で二標準形に限定した。両表示は有理関数体上で第二方向剛性階数二十四を持つ。第一 net の拡大方向四つの評価は独立である。系 `cor:split-nonmonomial-multiplicity-one-three-one-low-forward-middle-excluded` で第一 net の全変分を検査すると階数十六となり、両表示を排除した。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-terminal-values` で、短鎖が重み零なら終端固有値 $\rho$ は $a$ または $\rho=\nu$ かつ $f_t(\rho)=0$ に限られる。$\rho=a\ne\nu$ では中間方向 $b_1$ が接合余核に残る。

系 `cor:split-nonmonomial-multiplicity-one-three-one-low-equal-terminal` で短鎖が重み零の場合は $\rho=\nu$ となる。残る不一致 $\rho=a\ne\nu$ では、逆向き結合は右核上の独立な評価を消し、順向き結合はその消失または接合像の次元矛盾を生む。

定理 `thm:split-nonmonomial-multiplicity-one-three-one-low-no-reverse` で短鎖が重み零の逆向き結合を両分裂商で全排除した。最後の $m=a$、右核の重み零部分が零の場合には、交換子列を固定して短鎖方向に跡変形を作れる。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-common-a` で短鎖が重み零の場合の中間と終端の共通固有値は $a$ に限られる。共通値が二次式の根なら、$\{2,3\}$ は直和分解で排除し、$\{1,3\}$ の残る二表示も第二方向剛性階数二十一で排除した。

定理 `thm:split-nonmonomial-multiplicity-one-three-one-low` で短鎖の重み零を両分裂商で全排除した。二根を固有値とする最後の枝では、固有値と順向き結合を同時に変形し、二次係数を選んで接合階数十八を保つ跡変形を得る。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-no-two-way` で、残る重み一の短鎖でも両方向結合を両分裂商で排除した。一側の評価を残すため終端固有値は $a$ と異なり、右核次元と交換子階数はともに二となる。この条件下で短鎖は直和因子になる。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-one-way` により、短鎖が重み一の場合の一方向結合の支持は零・一に限る。重み一の逆向き結合では始端固有値が $a$、終端固有値が $f_t$ の根で、重み一の右核は短鎖に含まれる。

命題 `prop:split-two-three-multiplicity-one-three-one-middle-reverse` で、分裂商 $\{2,3\}$ の短鎖と逆向き結合がともに重み一の枝を全排除した。短鎖が右核に入らない場合は直和因子となり、入る場合の二表示は第二方向剛性階数十九である。

命題 `prop:split-one-three-multiplicity-one-three-one-middle-reverse` で分裂商 $\{1,3\}$ の重み一支持の逆向き結合も全排除した。逆向き結合を交換子の混合直線が固定されるよう動かすと、右核と両評価の階数を保って跡を変えられる。

定理 `thm:split-nonmonomial-multiplicity-one-three-one-middle-no-reverse` で残る重み一の短鎖でも逆向き結合を全排除した。最後の始端支持では右核と評価像は始端固有値に依らず、交換子像の始端列だけが一側の成分を持つ。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-start-terminal-a` で、短鎖が重み一で順向き結合が始端に値を持つ場合は終端固有値が $a$ に限られる。終端が評価で消える場合は跡変形、残る標準形は第二方向剛性階数二十二で排除する。

定理 `thm:split-nonmonomial-multiplicity-one-three-one-middle-no-start-forward` で始端への順向き結合を全排除した。終端固有値 $a$ の枝を中間への射影で分け、跡または固有直線と長鎖で定まる同時共役不変量を動かす。残る二表示の第二方向剛性階数は二十一である。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-not-short-target` で短鎖の直線への結合を排除した。最後の分裂商 $\{1,3\}$ の枝は Cayley--Hamilton により評価像を保つ一変数変形を持ち、二乗の跡が変わる。

命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-forward-terminal-a` で残る重み一結合の終端固有値は $a$ に限られる。終端固有値が二次式の根となる枝は、分裂商 $\{1,3\}$ で右核評価と矛盾し、$\{2,3\}$ では第二方向の剛性階数十九・二十三の六表示に帰着する。

定理 `thm:split-nonmonomial-multiplicity-one-excluded` で分裂商 $\{1,3\},\{2,3\}$ の重複度一を全排除した。最後の重み一の順向き結合では、重み一への射影で接合像を制御し、結合直線が不変でない場合も中間作用の二つの係数を同時に変えて跡を動かす。

命題 `prop:split-one-three-multiplicity-three-no-start` で、分裂商 $\{1,3\}$ の重複度三で零側が長さ二の鎖を持つ場合、順向き結合の始端成分を排除した。右核の始端成分が非零の元への $uw$ 評価は零側の終端直線を検出し、交換子像には入らない。

命題 `prop:split-two-three-multiplicity-three-start-no-top` で、分裂商 $\{2,3\}$ の重複度三、零側が長さ二の鎖を持つ場合に $p_0\ne0$ なら $p_1=0$、一側の重み一で $J-tF=0$ を得た。$w^2$ の評価の零側成分と交換子像の射影を比較する。

定理 `thm:split-two-three-multiplicity-three-no-start` で、分裂商 $\{2,3\}$ の重複度三で零側が長さ二の鎖を持つ場合も、始端への順向き結合を排除した。第一成分の重み $-1$ 評価と右核の階数条件から $J=tF$ を得ると、第一方向の評価先が一次元に縮む。

命題 `prop:split-nonmonomial-multiplicity-three-terminal-rank-one-excluded` で、重複度三の長さ二の鎖を持つ両分裂商では $N_v$ の階数一を排除した。終端の第一成分の変形評価が交換子像と第二成分の評価で消える。

命題 `prop:split-nonmonomial-multiplicity-three-terminal-weights` で両分裂商の重複度三・長さ二の鎖の終端結合を絞った。一側の重みは $1,0,-1$ の各一直線、$a_0=a$、$(J-tF)q_1\ne0$ である。定理 `thm:split-two-three-multiplicity-three-no-two-chain` は $\{2,3\}$ 型のこの鎖型を全排除する。始端成分を持つ右核元での $w^2$ 評価が交換子像の外に出る。$\{1,3\}$ 型も定理 `thm:split-one-three-multiplicity-three-no-two-chain` でこの鎖型を全排除した。$uw$ と $w^2-v^2$ の評価条件を連立すると二つの一次因子に分かれ、各枝で接合階数十八を保つ跡変形がある。

命題 `prop:split-nonmonomial-multiplicity-three-semisimple-rank-two` は両非単項式分裂商の重複度三・半単純枝で、順向き結合が階数二かつ両方向結合なら、逆向き結合は階数一、接合の追加階数は零、零側の重み差は一または二に限る。差が二なら $J-tF$ は上段から中段への非零成分だけを持つ。系 `cor:split-multiplicity-three-semisimple-rank-two-gap-one` は第一成分の評価から両型の差二を排除する。定理 `thm:split-multiplicity-three-semisimple-rank-two-two-way-exclusion` で隣接重みも排除した。$uw$ 型の第二接合条件は自動的であり、$w^2$ 型の条件は二因子の積となる。全枝で接合階数十八を保つ跡変形がある。

定理 `thm:split-multiplicity-three-semisimple-rank-two-exclusion` で逆向き結合が零の階数二の順向き結合も排除した。第一方向の評価が交換子像で消えるか、一次元商の自己準同型の倍数となる。命題 `prop:split-multiplicity-three-semisimple-rank-one-upper` により、階数一の順向き結合で $q=0$ なら一側の重み次元は $(1,2)$ または $(1,1,1)$ で、$\{1,3\}$ 型では零側の固有値は $1/(t+1),1/(t-1)$ に限る。

定理 `thm:split-multiplicity-three-semisimple-rank-one-upper-no-three-weights` で重複度三・半単純・階数一の一方向結合の三段を両型で排除した。$V=J-tF\ne0$ なら $F$ に $V$ の倍数を足し、$V$ と交換子を保って重み別の係数比を変える。$V=0$ なら右核での $u^2$ または $uw$ の評価が接合余核で消える。残る一側の重み次元は $(1,2)$。

定理 `thm:split-multiplicity-three-semisimple-no-upper-only` は残る $(1,2)$ も両型で排除する。$w^2$ 型では接合像が零側の商を尽くすため第一方向の評価が消え、$uw$ 型では右核への射影で $u^2$ の評価が接合像に入り第二方向の階数は高々一。重複度三の半単純枝に残るのは $q\ne0$ かつ $\operatorname{rank}P\le1$ の場合である。

命題 `prop:split-multiplicity-three-semisimple-no-forward-constraints` で重複度三・半単純の逆方向のみの枝を制約した。逆向き結合の階数一なら、零側は同一重み、一側は三つの連続する重み直線で $J-tF$ は階数一である。階数二なら $[J,F]$ の像は逆向き結合の像に入る。

定理 `thm:split-multiplicity-three-semisimple-reverse-only-rank-two` で逆方向のみで階数一の枝を両型で排除した。第一成分の中段評価が二固有直線で逆符号の条件を課し、一側の生成と矛盾する。逆向き結合が階数二の場合も、$\{1,3\}$ 型では零側が同一重みの枝を第二方向の接写像で排除した。

定理 `thm:split-multiplicity-three-semisimple-reverse-only-distinct` で $\{2,3\}$ 型でも逆方向のみの等重みを排除した。$V=0$ では第一または第二方向の評価が不足し、$V\ne0$ では残る一表示の接合階数十八、第二方向の剛性階数二十三を $\mathbb Q(t)$ 上で得る。

定理 `thm:split-multiplicity-three-semisimple-reverse-only-adjacent` は両型の逆方向のみの重み差二を排除する。零側成分を持つ右核は接合条件に反し、右核が一側だけなら接写像の階数が不足する。残る一側の重み次元は高い順に $(1,2)$ または $(1,1,1)$、後者の $Q$ は上二段である。

定理 `thm:split-multiplicity-three-semisimple-no-reverse-only` で重複度三・半単純の逆方向のみの結合を両型で全排除した。二段では右核に零側成分が現れず、二次評価で第一または第二方向の階数が不足する。三段では可換性が $J,F$ の比例を強制し、$J-tF$ の階数が二なら接合条件、零なら第二方向の剛性に反する。残るのは順向き結合が階数一で逆向き結合も非零の場合である。

命題 `prop:split-multiplicity-three-semisimple-two-way-support` により、重複度三・半単純枝の両方向結合では、順向き結合は零側の低い重みに、逆向き結合は高い重みにだけ支持する。両方とも階数一で、零側の重み差は一または二である。

定理 `thm:split-multiplicity-three-semisimple-two-way-adjacent` で重み差二を全排除した。重みが重複する枝と順向き結合が最下段にある三段は接合条件または跡変形で排除する。順向き結合が中段にある三段で残る四表示は、接合階数十八、第二方向剛性階数二十三または二十二である。

命題 `prop:split-multiplicity-three-semisimple-two-way-side-weights` で隣接重みの両方向結合を一側の重み $0,-1,-2$ の各一直線に絞った。非負の重み配置と最下段が二次元の配置は第一方向の評価の階数不足で排除される。

定理 `thm:split-nonmonomial-multiplicity-three-excluded` で両非単項式分裂商の重複度三を全排除した。半単純枝の残る三段で $V=J-tF$ の上段成分が零の枝を評価で排除し、非零の枝を十二表示に帰着した。接合階数は十八、第二方向剛性階数は二十一・二十二・二十三である。両型に残る重複度は二のみである。

命題 `prop:split-nonmonomial-multiplicity-two-length-three-no-terminal` は両非単項式分裂商の重複度二・長さ三の鎖における順向き終端結合を排除する。交換子像の零側への射影は $\mathbb C(b_1-2b_2)$ に限られ、$uw$ 型でも重み一の右核評価の $b_2$ 成分がこの直線の外に出る。

命題 `prop:split-nonmonomial-multiplicity-two-length-three-support` で重複度二・長さ三の鎖では終端からの逆向き結合だけが残ることを示した。一側は重み一、零の二直線で $J,F$ の少なくとも一方は非零である。

定理 `thm:split-nonmonomial-multiplicity-two-length-three-excluded` で重複度二の長さ三の鎖を両型で全排除した。交換子と $N_v$ の階数から始端・中間の固有値がともに $1/t$ となり、二つの右核評価が接合条件と両立しない。零側の残る Jordan 型は $(1,1,1)$ と $(2,1)$ である。

重複度二・半単純の両非単項式分裂商では順向き・逆向き結合の階数和は三以下（命題 `prop:split-nonmonomial-multiplicity-two-semisimple-ranks`）。$\{2,3\}$ 型では $J=tF$、$F\ne0$ で、右核の一側射影は上段を含み、非零の $q$ の像は上段直線に限られる（命題 `prop:split-two-three-multiplicity-two-semisimple-pencil`）。階数和三のときは接合の追加階数が零である。系 `cor:split-two-three-multiplicity-two-semisimple-mixed-rank-one` により、$q$ が非零なら順向き結合の階数は一以下である。

定理 `thm:split-two-three-multiplicity-two-semisimple-no-two-way` で $\{2,3\}$ 型の重複度二・半単純枝の両方向結合を全排除した。逆向き結合の支持空間が一次元なら、順向き結合の像の巡回性と右核評価が矛盾する。二次元なら第一成分の評価が階数一でなければならず、第二方向の剛性または第一成分の核条件に反する。

定理 `thm:split-two-three-multiplicity-two-semisimple-excluded` で $\{2,3\}$ 型の重複度二・半単純枝を全排除した。順方向のみなら接合余核で零側全体が消え、逆方向のみなら第一成分の評価の核に属する固有直線が非零の最下段成分を与える。重複度二の同型では零側 $(2,1)$ 型だけが残る。

命題 `prop:split-one-three-multiplicity-two-semisimple-one-way` により、$\{1,3\}$ 型の重複度二・半単純枝では順向き結合は非零、逆向き結合は階数一以下である。順方向のみなら $J-tF\ne0$ で $N_v$ は階数四である。$u^2$ または $w^2$ の右核評価が接合余核で消える場合を第二方向の剛性で排除した。

定理 `thm:split-one-three-multiplicity-two-semisimple-no-upper-only` で $\{1,3\}$ 型の重複度二・半単純枝の順方向のみを全排除した。右核での $w^2$ 評価により順向き結合の最下段の値が二固有値に成分を持ち、順向き結合の階数一・二ともに接合階数を保つ跡変形が存在する。半単純枝に残るのは両方向結合で、逆向き結合は階数一である。

命題 `prop:split-one-three-multiplicity-two-semisimple-side-action` により $\{1,3\}$ 型の重複度二・半単純枝で $J=F=0$ を排除した。また順向き結合が階数二なら $J-tF\ne0$ である。$J=tF\ne0$ で $q$ の像が上段なら第一成分の最下段評価で、最下段なら跡変形で矛盾する。

定理 `thm:split-one-three-multiplicity-two-semisimple-both-rank-one` で $\{1,3\}$ 型の重複度二・半単純枝の階数二の順向き結合を全排除した。逆向き結合の像が上段でも最下段でも、接合階数を保つ跡変形がある。残る両方向結合はともに階数一である。

定理 `thm:split-one-three-multiplicity-two-semisimple-excluded` で $\{1,3\}$ 型の重複度二・半単純枝を全排除した。$J-tF=0$ は接合評価または跡変形、非零の場合は接合階数を保つ係数比の変形または二つの正規形の剛性階数二十三で排除する。両分裂商の重複度二で残る零側 Jordan 型は $(2,1)$ のみである。

命題 `prop:split-nonmonomial-multiplicity-two-short-weight-reverse-only` は、重複度二の $(2,1)$ 型で $P=0$ の枝を制約する。両型で短鎖の重みは $0,1$ に限られる。$\{1,3\}$ 型では終端の $q$ が零の場合も重み別階数と二次評価で排除する。

命題 `prop:split-nonmonomial-multiplicity-two-short-one-reverse-rank` は、重複度二・$(2,1)$ 型で $P=0$、短鎖が重み一のとき $q|_{\ker L}$ の階数が一に限られることを両型で示す。階数零は接合余核、階数二は第二方向の評価と交換子階数で排除する。

命題 `prop:split-nonmonomial-multiplicity-two-short-one-reverse-kernel` により、重複度二・$(2,1)$ 型で $P=0$、短鎖が重み一、$V=J-tF\ne0$ なら長鎖始端の固有値は $1/t$ で、右核の始端射影は全射となる。$\{1,3\}$ 型では $V=0$ の場合も第二方向の評価で排除した。

定理 `thm:split-two-three-multiplicity-two-short-one-reverse-zero-v` で $\{2,3\}$ 型・重複度二・$(2,1)$ 型・$P=0$・短鎖重み一の $V\ne0$ を排除した。始端成分を持つ $w^2$ 評価で交換子階数二を排除し、階数一の二表示に接合階数十八と第二方向剛性階数十九を得る。この枝に残るのは $V=0$ のみである。

命題 `prop:split-two-three-multiplicity-two-short-one-reverse-no-common-kernel` により、$\{2,3\}$ 型・重複度二・$(2,1)$ 型・$P=0$・短鎖重み一では $\ker(I-tX_1)\cap\ker q=0$。共通核が一次元なら、最下段の $uw$ 評価が残るため接合像は終端・短鎖空間上のグラフとなる。始端が右核に入るかどうかに応じて、係数の矛盾または接合階数を保つ跡変形を得る。

定理 `thm:split-two-three-multiplicity-two-reverse-short-zero` で $\{2,3\}$ 型・重複度二・$(2,1)$ 型・$P=0$ の短鎖重み一を全排除した。接合像のグラフ条件を保つ跡変形で絞り、最後の二つの Jordan 表示の接合階数十八と第二方向剛性階数二十二を得た。逆方向のみの枝では短鎖重み零だけが残る。

定理 `thm:split-one-three-multiplicity-two-reverse-short-zero` で $\{1,3\}$ 型・重複度二・$(2,1)$ 型・$P=0$ の短鎖重み一を全排除した。接合像のグラフを保つ跡変形で絞り、最後の四表示の接合階数十八と第二方向剛性階数二十二、二十三を得た。両型の逆方向のみの枝では短鎖重み零だけが残る。

命題 `prop:split-nonmonomial-multiplicity-two-short-zero-terminal-nonzero` で、両型の重複度二・$(2,1)$ 型・逆向きのみ・短鎖重み零において、$J-tF\ne0$ なら長鎖終端で $q$ は非零となる。終端で零の場合、$\{2,3\}$ 型は $uw$ の評価、$\{1,3\}$ 型は接合階数を保つ跡変形で排除する。

定理 `thm:split-nonmonomial-multiplicity-two-reverse-short-zero-v` により、両型の重複度二・$(2,1)$ 型で逆方向のみなら $J=tF$ である。前の命題で得た終端結合の非零性のもと、重み零の右核次元を分け、交換子階数・右核評価・Schur 性で $J-tF\ne0$ を全排除した。

定理 `thm:split-one-three-multiplicity-two-two-one-no-reverse-only` で $\{1,3\}$ 型の重複度二・$(2,1)$ 型・逆方向のみを全排除した。$J=tF$ の残余枝では、右核の $u^2$ または $w^2$ 評価が接合余核で消えるか、接合階数を保つ跡変形がある。

命題 `prop:split-two-three-multiplicity-two-reverse-short-zero-side-kernel` により $\{2,3\}$ 型の重複度二・$(2,1)$ 型・逆方向のみでは $J=tF\ne0$ である。終端結合が零なら、始端・短鎖空間で $I-tX$ と $q$ の共通核は零に限る。評価の独立性または接合階数を保つ跡変形で排除する。

定理 `thm:split-two-three-multiplicity-two-reverse-short-zero-terminal` で $\{2,3\}$ 型の重複度二・$(2,1)$ 型・逆方向のみの残余枝でも終端結合の非零性を得た。始端・短鎖空間の共通核は既に零である。終端結合が零なら、接合評価の和で終端が消えるかに応じて、第一方向の階数不足または跡変形となる。

命題 `prop:split-two-three-multiplicity-two-reverse-short-zero-common-line` は、$\{2,3\}$ 型の逆方向のみの残余枝で始端・短鎖空間の $I-tX$ と $q$ の共通核が一次元となることを示す。共通核が零なら評価のグラフを保った跡変形、二次元なら終端評価と交換子像との不整合で排除する。

定理 `thm:split-two-three-multiplicity-two-two-one-no-reverse-only` で $\{2,3\}$ 型の重複度二・$(2,1)$ 型における逆方向のみの結合を全排除した。一次元の共通核が始端成分を持てばグラフ条件が矛盾し、短鎖直線なら跡変形がある。両分裂商の残余枝で順向き結合は非零である。

命題 `prop:split-nonmonomial-multiplicity-two-forward-nonzero-side` で、両分裂商の重複度二・$(2,1)$ 型で $q=J=F=0$ の枝を排除した。交換子平面と右核での平方評価を合わせると共通左固有行が得られ、第一方向の二次変形評価は階数一以下となる。

命題 `prop:split-nonmonomial-multiplicity-two-forward-short-weight` により、両分裂商の重複度二・$(2,1)$ 型で $q=0$ なら、短鎖の重みは零か一に限られる。異なる重みでは短鎖が交換子像に入り、第一変形評価の階数が高々一となる。さらに $\{2,3\}$ 型では接合像が純粋に零側にあるため $\operatorname{rank}N_v\ge3$ を得る。

定理 `thm:split-two-three-multiplicity-two-forward-short-zero-v` で、$\{2,3\}$ 型の重複度二・$(2,1)$ 型で順方向のみかつ短鎖重み零なら $J=tF$ であることを示した。非零 $J-tF$ の場合は $uw$ 評価から終端が接合余核に残り、$w^2$ 評価から短鎖が直和因子となる。

定理 `thm:split-two-three-multiplicity-two-forward-short-zero-excluded` で、$\{2,3\}$ 型の重複度二・$(2,1)$ 型の順方向のみ・短鎖重み零を全排除した。残余の $J=tF$ では零側接合余核が一次元で、二本の固有直線はいずれもそこに残る。交換子と最下段入力の平方評価から短鎖の直和分解が従う。

定理 `thm:split-two-three-multiplicity-two-forward-v` で、$\{2,3\}$ 型の重複度二・$(2,1)$ 型で順方向のみなら $J=tF$ であることを示した。非零 $J-tF$ では最下段の重みが零なら第一変形の階数不足または直和分解、重みが一なら右核の階数から得られる可逆性と商上の固有値が矛盾する。

定理 `thm:split-two-three-multiplicity-two-forward-normal-forms` で、$\{2,3\}$ 型の順方向のみの残余を、$f_t$ の二根の順序で得られる二表示に絞った。接合平面と右核上の平方評価で条件を線型化し、終端が固有直線でない枝を跡変形で除く。系 `cor:split-two-three-multiplicity-two-mixed-only` では両表示が第二方向の剛性に反することを有理関数体上の階数計算で示し、順方向のみの枝を全排除した。

命題 `prop:split-one-three-multiplicity-two-forward-terminal-side-weight` で、$\{1,3\}$ 型の重複度二・$(2,1)$ 型で順方向のみ・短鎖重み一なら、一側下段の重みは零であることを示した。下段が重み一の場合、接合階数を保ちながら固有値零の一般化固有空間で割った商上の比例比 $[j:m]$ を変えられるため、第二方向の剛性に反する。

系 `cor:split-one-three-multiplicity-two-forward-terminal-excluded` は、一側下段が重み零の場合も $uw$ の右核評価と交換子像から第一変形の階数不足を得て、短鎖重み一を全排除する。

定理 `thm:split-one-three-multiplicity-two-forward-side-weight` で、$\{1,3\}$ 型の重複度二・$(2,1)$ 型の順方向のみ・短鎖重み零では一側下段も重み零に限る。下段が重み一なら第一方向の剛性が短鎖の巡回性と $f_t(X_0)=0$ を強制し、接合階数を保つ一側作用の比例比の変形が存在する。

系 `cor:split-one-three-multiplicity-two-mixed-only` は、下段重み零の場合を、第一方向の剛性による終端の非消滅と $uw$ の右核評価による消滅の矛盾から排除する。これで両分裂商の残余は両方向結合に限られる。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-short-weight` で、両分裂商の重複度二・$(2,1)$ 型の両方向結合において、短鎖の重みを $-1,0,1,2$ に制限した。結合支持が与える範囲の両端 $-2,3$ は右核と接合評価、または接合階数を保つ跡変形で排除する。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-ranks` で、両分裂商の重複度二・$(2,1)$ 型における $(\operatorname{rank}P,\operatorname{rank}q)=(2,2)$ を排除した。$\{1,3\}$ 型で $q|_{\ker L}$ が全射の場合も、短鎖重み零・一側重み $-1,0$・$c=3$・$\operatorname{rank}N_v=2$・$\gamma=0$・$J-tF\ne0$ に限定した。

v0.196 の二系により、$\{1,3\}$ 型で $q|_{\ker L}$ が全射となる残余枝と、両型で $P$ が階数二・一側が単一重みとなる枝を排除した。前者は第一成分評価が交換子像に入ると短鎖が $\operatorname{im}P$ を張り、交換子像が一側全体を含むことを使う。

続く系 `cor:split-nonmonomial-multiplicity-two-mixed-distinct-side-weights` で、両型の単一重みの一側を全排除した。両結合が階数一なら一側作用が非零で、二重みが隣接することも Schur 性から従う。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-side-action` で、両型の残余の一側作用 $J,F$ は同時に零にならず、二重みが隣接すると示した。$J=tF$・結合階数和三では、交換子の一側入力または一側射影が階数低下を起こし、その条件を二つの支持配置に限定した。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-p-two-v` により、両分裂商で $P$ が階数二なら $J-tF\ne0$ である。比例枝の交換子階数低下条件から $\gamma=0$ を得て、上下段への $q$ の支持を分け、第一成分または右核での第二成分の評価が交換子像に入らないことを示す。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-q-two-v` により、両分裂商で $q$ が階数二の場合も $J-tF\ne0$ である。比例枝では交換子階数低下から $q(\ker L)$ が上段となる。短鎖の各重みで第一成分の評価が交換子像に入らないか、短鎖が直和因子となる。従って比例枝では両結合が階数一である。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-proportional-short-weight` により、両分裂商で $J=tF$ の候補は短鎖重み零または一に限る。長鎖と異なる短鎖の重みでは両結合が別々の鎖に支持し、右核・交換子・二次評価の次元が剛性または接合条件に反する。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-proportional-upper-p` で、比例枝・一側重み $\{0,1\}$・順向きが上段に支持する場合、両分裂商を全排除した。$\{1,3\}$ 型で残る固有値配置では、逆向き結合のスカラー倍が接合階数を保ち、一側上の $qP$ と $F$ の比例比を変える。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-proportional-lower-short-weight` で、比例枝かつ一側重み $\{0,1\}$ なら短鎖重み一に限られる。重み零では二本の固有直線が接合余核に残る必要があり、接合像が交換子像に等しくなる。しかし右核の第二成分評価は交換子像に入らない。

続く系 `cor:split-nonmonomial-multiplicity-two-mixed-proportional-side-zero-one` で短鎖重み一も排除した。右核での第二成分評価から終端が接合評価の和に入り、その次元条件から終端は第一方向の全評価で消える。従って比例枝の一側は重み $\{-1,0\}$ に限られる。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-proportional-upper-q` で、比例枝の逆向き結合の像は下段に限られると示した。上段を仮定すると、終端での逆向き結合が非零の場合は交換子階数が三となり、零の場合も右核と第一成分評価の寸法が両立しない。

系 `cor:split-nonmonomial-multiplicity-two-mixed-proportional-short-one` で比例枝の短鎖を重み零に限定した。短鎖重み一では右核の一側射影が下段に入り、零側成分は重み一の固有値 $1/t$ の部分空間に限られる。このため第二方向の評価が消えるか、第一成分の評価が接合次元と矛盾する。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-proportional-right-kernel` で比例枝の $\beta_v=c=2$、$\gamma=0$、終端固有値の二根条件を得た。続く定理 `thm:split-two-three-multiplicity-two-mixed-proportional-excluded` で $\{2,3\}$ 型の比例枝を全排除した。平方評価から右核の重み零直線と順向き結合像が一致し、跡または二写像の共役不変な比例係数が変わる。

定理 `thm:split-one-three-multiplicity-two-mixed-proportional-excluded` で $\{1,3\}$ 型の比例枝も排除した。接合評価を交換子像に入れる条件から、短鎖の対角係数を動かし非対角結合を更新する跡変形を得る。これで両型の残余はいずれも $J-tF\ne0$ である。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-outer-side-weights` により、両分裂商で短鎖重み $-1$ なら一側は重み $\{-1,0\}$ で短鎖への $P$ が非零、短鎖重み $2$ なら一側は重み $\{0,1\}$ で短鎖からの $q$ が非零である。外側の配置は第一方向の剛性または接合階数に反する。

系 `cor:split-nonmonomial-multiplicity-two-mixed-short-minus-one` により、短鎖重み $-1$ の残余も両分裂商で全排除した。右核次元と交換子階数がともに二に固定されるが、終端固有値が $1/t$ となり第一成分の評価が交換子像を出る。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-short-two` で短鎖重み二を両分裂商で全排除した。終端から下段への逆向き結合は剛性または接合階数に反する。終端で逆向き結合が零なら右核の上段成分は零となり、下段からの順向き結合の有無で分けて第二変形評価または跡変形から矛盾する。残る短鎖重みは零と一である。

定理 `thm:split-two-three-multiplicity-two-mixed-side-zero-one` で、$\{2,3\}$ 型の一側重み $\{0,1\}$ を全排除した。$uw$ 評価が非零であるため終端が接合余核に残る一方、終端を持つ右核元の平方評価は法接合像で $t^{-2}$ 倍の終端となる。

定理 `thm:split-one-three-multiplicity-two-mixed-side-zero-one` で、$\{1,3\}$ 型の一側重み $\{0,1\}$ も全排除した。終端と短鎖が同重みの残余は、$\psi(B_1^{-1}u)$ を固定しつつ一側での $qP$ と $V$ の比例係数を変える変形で排除する。
両型とも一側の重みは $\{-1,0\}$、零側の重みは $\{0,1\}$ なので、重みを保つ $P$ は上段からのみ非零で、階数一である。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-terminal-q-two` で短鎖が終端と同重みの場合は $q$ も階数一に限る。階数二なら交換子と右核から $\rho=j\kappa$ が必要となり、$\{1,3\}$ 型では $uw$ 評価、$\{2,3\}$ 型では第一成分の二次評価の係数が矛盾する。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-initial-q-two` で短鎖重み零でも逆向き結合の階数二を排除した。残る跡変形では $j/\nu=1\pm t$ が固定され、終端固有値と $qb_0$ の下段係数を動かして接合階数十八を保つ。従って両型の両結合は階数一である。

命題 `prop:split-nonmonomial-multiplicity-two-mixed-terminal-lower-q` により、短鎖重み一では逆向き結合は上段に限られる。下段を仮定すると終端側の $I-tX_1$ は可逆で $f_t(X_1)=0$ が必要となり、始端の固有値を動かしても接合階数十八が保たれる。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-terminal-excluded` で短鎖重み一を両型で全排除した。上段への逆向き結合は終端を殺す必要があり、${2,3}$ 型は $uw$ 評価から排除、${1,3}$ 型の二表示は第二方向の剛性階数21で排除する。

定理 `thm:split-nonmonomial-multiplicity-two-mixed-upper-q-excluded` で、両型に残る逆向き結合の像を下段に限定した。上段への結合では右核の零側成分が重み零に限られ、接合評価の和から $J=0$ が強制される一方、第一成分に非零の下段成分が現れる。

系 `cor:split-nonmonomial-multiplicity-two-mixed-lower-q-nullity` で残余を $\beta_v=c=2$、$\gamma=0$、$f_t(s)=0$ に制限した。終端が接合像に入ると第一変形の階数が不足し、右核を決める重み零の二次元行列が零の場合も短鎖評価が消えるため排除される。

定理 `thm:split-two-three-multiplicity-two-mixed-excluded` で $\{2,3\}$ 型の重複度二を全排除した。右核上の平方評価から重み零の右核直線と順向き結合の像が一致する。そこにおける固有値を動かし、逆向き結合と $X$ の非対角成分を更新すると接合階数十八を保つ跡変形になる。

定理 `thm:split-one-three-multiplicity-two-mixed-excluded` で $\{1,3\}$ 型の重複度二を全排除した。重み零右核直線の始端成分、順向き結合の始端成分、短鎖からの非対角成分を分ける。すべての残余で接合階数十八を保ちつつ、跡または $qP/V$ の比例係数が一次で変化する。分裂商三型の非零行列式枝はこれで全排除。

命題 `prop:cross-coupled-one-ga-normalization` は非分裂二直線商の $(v^2,u^2w),(v^2,uw^2)$ 型に対して、第二行列式を $cu^r w^{5-r}$（$1\le r\le4$）に限定し、二つの一般化固有空間と半単純重み、加法作用の方程式を与える。$\alpha=1$ の $r=5$ でも、重み零の $N_v$ の冪零性と $N_w$ の厳密な重み移動を合わせて Schur 性に反する。次はこれらの方程式と接合・剛性条件を併用する。

命題 `prop:cross-coupled-one-ga-incidence-tangent` で $(v^2,u^2w),(v^2,uw^2)$ 型における六拡大座標の接合写像を明示した。$P$ の最小多項式が三次以下なら $a_0=a_1=0$ の四方向に非自明な核があり、元の拡大方向と独立なので第一方向の剛性に反する。両一般化固有空間の最大鎖以外の次元は高々一である。

命題 `prop:cross-coupled-one-ga-weight-cover` で $(v^2,u^2w),(v^2,uw^2)$ 型の斉次 Jordan 基底の有限被覆を構成した。加法作用と $c+d\le3$ をイデアルに加え、剰余の一般自己準同型次元が一より大きい場合にだけ全特殊化を排除する。残る重み配置はそれぞれ76個と66個で、二次・階数条件を加えた剰余検査だけでは追加の配置を除けない。残余は完全な接合階数と両方向の剛性で調べる。

命題 `prop:cross-coupled-one-ga-compressed-rigidity` で二型の接合階数十八を階数三の十次行列に帰着した。四次小行列式の六拡大方向への微分は、階数三の局所で第一方向の剛性を測る。計算は全四次小行列式をイデアルに加え、微分係数の剰余で一般階数が五未満の場合にだけ全特殊化を排除する。

系 `cor:cross-coupled-alpha-two-four-chain` で $(v^2,uw^2)$ 型の長さ四の Jordan 鎖を排除した。線型条件の段階で残る四配置のうち二配置を接合条件、残りを第一方向の剛性で排除する。系 `cor:cross-coupled-alpha-two-one-layout` で $(v^2,u^2w)$ 型の長さ四も排除し、$(v^2,uw^2)$ 型の全配置を接合と第一方向の剛性で検査した。残余は最大鎖 $(2,2)$、追加の零側単鎖、重み $(0,-2,-1,1,-1)$ の一配置。定理 `thm:cross-coupled-alpha-two-exclusion` でその接合イデアルを因子で分岐し、全終端を Schur 性または第一方向の剛性で排除した。従って同型は非零・零行列式の両枝で全排除。

定理 `thm:cross-coupled-alpha-one-exclusion` で $(v^2,u^2w)$ 型も全排除した。全196配置のうち、第一方向の剛性の上界が五に届くのは重み $(0,0,1,2,-1)$ と $(0,1,2,3,1)$ の二配置のみで、接合イデアルの因子分岐後は全終端を排除する。

命題 `prop:cross-vw-u-cube-normalization` と `prop:cross-vw-u-cube-weight-cover` は $(vw,u^3)$ 型の非零枝の正規化と有限被覆を与える。第二行列式は $cv^r w^{5-r}$、$1\le r\le4$。第二 net を $uB+vP+wQ$ とすると接合の小行列は $[P,B]$、$PB$ と $PQ-B^3$ からなり、$P$ の最小多項式の次数は三以上。線型 Schur 検査後の170配置に接合を課すと162配置が残り、第一方向の剛性の上界検査で全排除した（定理 `thm:cross-vw-u-cube-exclusion`）。

命題 `prop:cross-vw-u-square-w-torus` と `prop:cross-vw-u-square-w-euler-one` では $(vw,u^2w)$ 型の重みを $(u,v,w)=(1,2,0)$ に取り、第二行列式の重みを一から九に限定した。全1,267配置から Euler 値一の627配置を反射・直和・厳密階数検査で全排除し、Euler 値零以下にも最初の二検査を課すと597配置を得る。命題 `prop:cross-vw-u-square-w-graded-ranks` はこの残余に接合階数と両方向の剛性の重み別条件を課して179配置に絞る。第一側と第二側の重み差が接合で保存される。各接合 block の階数上界はマッチングと記号階数で求め、核・余核の重み別次元から微分の階数上界を得る。命題 `prop:cross-vw-u-square-w-rank-ideals` は各接合 block の階数から得た単項式・一次式で第二行列式と階数下限、および第一の拡大方向 $a_1$ を検査する。179配置の854階数候補から128配置の412候補を残す。命題 `prop:cross-vw-u-square-w-rectangular-derivatives` は全階数層を覆う余因子ベクトルで残る四方向の接写像を評価し、102配置の297候補に限定する。命題 `prop:cross-vw-u-square-w-second-derivatives` は第二方向にも余因子による重み別階数検査を適用し、98配置の280候補に限定する。命題 `prop:cross-vw-u-square-w-binomial-derivatives` は接合小行列式の二項式を単項式順序に従って簡約し、85配置・219候補に絞る。命題 `prop:cross-vw-u-square-w-overlap-derivatives` では低次の重なりを一巡し、追加関係で階数と剛性を再検査し、84配置・216候補を残す。命題 `prop:cross-vw-u-square-w-multidegree` では、接合小行列式の行・列ごとの多重次数を使い、同一多重次数での有理線型計算により第二行列式・階数下限・第一方向を検査し、63配置・149候補を残す。命題 `prop:cross-vw-u-square-w-multidegree-second` は同じ簡約を両方向の微分に適用し、共通単項式因子を除いて分数体上で階数を比較し、47配置・103候補に限定する。命題 `prop:cross-vw-u-square-w-open-support` は指定階数に必要な非零小行列式、消滅小行列式と Schur 性に必要な連結性を変数の零・非零パターンで照合し、45配置・87候補に絞る。命題 `prop:cross-vw-u-square-w-laurent-support` は固定支持の全域木を正規化し、Laurent 二項式の係数比と一意な点での両方向の剛性を検査して33配置・60候補に限定する。命題 `prop:cross-vw-u-square-w-laurent-saturation` は小規模な固定支持の方程式系に Laurent 開条件を逆元で課し、32配置・59候補に絞る。残るうち33候補で固定支持の検査は保留。残余では第二方向の保留と階数方程式の全解の判定が残る。

命題 `prop:cross-vw-u-w-square-torus` と `prop:cross-vw-u-w-square-graded` は $(vw,uw^2)$ 型を扱う。重み $(1,1,0)$ から行列式は $w^{5-r}H_r(u,v)$ となる。平行な二本の矢を個別に扱い、反射・直和・接合と剛性の重み別検査で $r=1$ と Euler 値一を排除した。$r=2,3,4,5$ の配置数は順に $4,27,26,8$、階数候補数は $4,121,333,47$。これらは必要条件を通過した候補である。

命題 `prop:cross-vw-u-w-square-degree-two` は $r=2$ の四配置を $N_w$ の重み別階数で分ける。行列式が恒等的に零でない六場合のうち、上端の重みで二場合、下端で一場合に真の直和因子が生じる。下端に可逆な $N_w$ block を持つ一場合では、八次元の接合階数保存変形のうち基底変換で吸収できるのは高々六次元である。$r=2$ に残るのは二配置である。

命題 `prop:cross-vw-u-w-square-degree-two-top` では、残る第二配置の最上段と中間の矢を四通りに正規化した。接合イデアルから非 scalar 自己準同型または五次元以上の接合階数保存変形が生じる。基底変換の接像は高々四次元なので、この配置は全排除される。

定理 `thm:cross-vw-u-w-square-degree-two-exclusion` は、最後の一配置で重み二の $w$ の矢の核に二次行列束を制限する。行列束の正規化と接合イデアルにより、第二行列式の係数比または最下段の矢の係数比を変える一次変形が生じ、剛性に反する。これで $r=2$ は全排除となる。

命題 `prop:cross-vw-u-w-square-rank-strata` は $r=3,4,5$ の階数候補を検査する。拡大微分の非零性には、少なくとも一つの成分の両側で行・列の削除後も接合階数が変わらないことが必要である。これを支持と単項式・一次式のイデアルで検査した。接合階数と拡大方向の必要条件により、$r=3$ は23配置・138階数候補、$r=4$ は26配置・466階数候補、$r=5$ は6配置・75階数候補に絞った。

命題 `prop:cross-vw-u-w-square-cofactor-pairings` は、行と列の削除後に階数を保つことを調べた候補につき、余因子ベクトルの対に拡大微分を評価する。指定階数の全点で核と左核を張るので、イデアルによる簡約で全評価が消える方向は第一方向の剛性に反する。余因子による拡大微分の検査を加え、残余を $r=3$ で22配置・128候補、$r=4$ で26配置・419候補、$r=5$ で6配置・73候補に絞った。

命題 `prop:cross-vw-u-w-square-independent-extensions` は、合成重みを一つ下げる $a_0,b_1$ を共通の余因子ベクトルで評価する。二列の評価行列の二次小行列式が全て消えると、第二 net を固定した第一方向の剛性に反する。1候補を追加排除し、計算上限で保留した280候補を含む619候補を残した。

命題 `prop:cross-vw-u-w-square-second-support` は、第二方向の各変形を合成重みで分け、核・左核の座標の消滅を利用する。残る係数行列の階数と各組の核・余核の次元で制限した最大マッチング数を、剛性の必要階数と比較する。第二方向の接合微分を重み別に検査し、38候補を追加排除して581候補に絞った。

命題 `prop:cross-vw-u-w-square-second-pairings` では、各重みの第二方向の微分を余因子ベクトルで評価する。簡約後の余因子評価行列の分数体上の階数が必要階数に届かなければ、その階数候補の全点で剛性に反する。正規化後の連結性と第二方向の余因子検査で274候補を追加排除して307候補に絞った。

定理 `thm:cross-vw-u-w-square-degree-five-exclusion` では $r=5$ で行列式が各重みの正方行列束の積となることを使う。全接合小行列式での余因子検査、一次元行列束の独立な正規化、最後の二場合での接合イデアルと基底変換により全排除した。

命題 `prop:cross-vw-u-w-square-constant-pivot` は $r=3,4$ の残余で、定数ピボットを分離して小行列式の次数を下げる。この変換は多項式環上の可逆な操作であり、指定階数の同値を保つ。定数ピボットで接合の階数条件を圧縮して検査し、57候補を追加排除して237候補に絞った。

命題 `prop:cross-vw-u-w-square-common-factor` では、簡約後の行列式の係数に共通する因子は非零行列式の点で消えないことから、上限階数の小行列式の因子を除く。圧縮後の単項式・二項式と非零行列式と指定階数の小行列式の共通因子を使い、21候補を追加排除して216候補に絞った。

命題 `prop:cross-vw-u-w-square-joint-support` では、圧縮後の疎な上限階数の式と、行列式・指定階数・第一方向の剛性の非消滅条件に共通の支持を要求する。第一方向では接合 block から対応する列・行を一つ除いても階数を保つ項が必要となる。21候補を追加排除し、$r=3$ の21配置・30正規形・69候補、$r=4$ の24配置・38正規形・126候補が残る。

命題 `prop:cross-vw-u-w-square-joint-laurent` では、標準化した $w$ を固定したまま支持ごとに Laurent 二項式と開条件を調べる。固定支持上の Laurent 検査で9候補を追加排除し、45配置・68正規化ケース・186階数候補に絞った。残余は $r=3$ が68候補、$r=4$ が118候補。

命題 `prop:cross-vw-u-w-square-bounded-ideal` では、接合の小行列式から有限個の $S$ 多項式を作り、指定階数と行列式の開条件、第一方向の余因子評価を簡約する。接合イデアルの有限個の帰結を使い13候補を追加排除し、45配置・67正規化ケース・173階数候補に絞った。残余は $r=3$ が63候補、$r=4$ が110候補。

命題 `prop:cross-vw-u-w-square-bounded-derivatives` では、同じ接合イデアルの帰結を第二方向および第一方向の同重み二列の余因子評価に適用する。拡大微分の階数を接合イデアルで検査し1候補を追加排除し、44配置・66正規化ケース・172階数候補に絞った。残余は $r=3$ が63候補、$r=4$ が109候補。

残る172候補では、開条件の高々四組から一式ずつ選ぶ積とその平方を有限除算で再検査した。三十二選択・四千除算段階の上限では追加排除なし。第一方向の既知の排除例については、命題 `prop:cross-vw-u-w-square-bounded-derivatives` に小行列式の明示的な証明書を記した。

命題 `prop:cross-vw-u-w-square-extended-incidence` では、接合イデアルの疎な小行列式と次数六までの $S$ 多項式を追加し、行列式、指定階数、第一方向の剛性を再検査する。次数六までの接合イデアルの帰結を加え3候補を追加排除し、43配置・65正規化ケース・169階数候補に絞った。残余は $r=3$ が63候補、$r=4$ が106候補。

残る169候補に対し、接合イデアルの単項式に現れる変数の零・非零を深さ三まで分岐した。零の枝ではその変数を式のリストに加え、非零の枝では各式を割り切るその変数の最大べきで割って帰結を加える。両枝で非消滅条件が破れる場合だけ排除する。この上限での追加排除はなかった。

命題 `prop:cross-vw-u-w-square-a1-open` では、第一方向 $a_1$ の非消滅を余因子評価の組で表し、行列式係数および指定階数の小行列式との積を簡約する。第一方向の非消滅条件を指定階数と行列式に合わせ12候補を追加排除し、41配置・62正規化ケース・157階数候補に絞った。残余は $r=3$ が59候補、$r=4$ が98候補。

命題 `prop:cross-vw-u-w-square-first-direction-open` では、第一方向の残り四つでも余因子評価の非消滅を課し、共通因子による局所化と開条件間の積を調べる。第一方向の残り四つにも非消滅条件を課し24候補を追加排除し、37配置・55正規化ケース・133階数候補に絞った。残余は $r=3$ が45候補、$r=4$ が88候補。

命題 `prop:cross-vw-u-w-square-compressed-rigidity` では、圧縮した核の持ち上げを第二方向の重み別の列と第一方向の同重み二列に使用する。圧縮した接合微分の階数を検査し6候補を追加排除し、36配置・54正規化ケース・127階数候補に絞った。残余は $r=3$ が43候補、$r=4$ が84候補。

命題 `prop:cross-vw-u-w-square-joint-differential-open` では、微分の階数小行列式の共通因子による局所化と、他の開条件との積を調べる。接合微分の開条件を行列式・指定階数と組み合わせ4候補を追加排除し、34配置・52正規化ケース・123階数候補に絞った。残余は $r=3$ が42候補、$r=4$ が81候補。

命題 `prop:cross-vw-u-w-square-localized-differential-rank` では、局所化で得た消滅式から次数六以下の $S$ 多項式を作り、微分の評価と階数を再計算する。局所化後に接合微分の階数を再検査し1候補を追加排除し、34配置・52正規化ケース・122階数候補に絞った。残余は $r=3$ が42候補、$r=4$ が80候補。

命題 `prop:cross-vw-u-w-square-localized-schur` では、定数 $N_w$ との可換条件を重み別に解いた後、残る自己準同型方程式を局所化後の消滅式で簡約する。局所化後の重み別自己準同型方程式を使い9候補を追加排除し、33配置・50正規化ケース・113階数候補に絞った。残余は $r=3$ が34候補、$r=4$ が79候補。

命題 `prop:cross-vw-u-w-square-schur-components` では、重み別自己準同型方程式の支持の連結成分ごとに階数上界を求め、上界の達成を開条件に加える。自己準同型方程式の成分別階数を使い8候補を追加排除し、33配置・50正規化ケース・105階数候補に絞った。残余は $r=3$ が30候補、$r=4$ が75候補。

命題 `prop:cross-vw-u-w-square-schur-localized-incidence` では、Schur 開条件の局所化から得た式の $S$ 多項式を用いて、接合階数と両方向の剛性を再検査する。Schur 開条件上で接合と剛性を再検査し6候補を追加排除し、32配置・48正規化ケース・99階数候補に絞った。残余は $r=3$ が28候補、$r=4$ が71候補。

命題 `prop:cross-vw-u-w-square-nonrigid-family` では、既知の非剛性 Schur 接合点を一変数族に拡張した。接合階数は全点で十八、Schur 性は $t\ne0$ と同値である。固定した矢の座標で行列式の変分が基底変換に由来しないため、第二方向の剛性は全点で破れる。残る99候補で Schur 開条件と接合・剛性の開条件の積・平方を調べたが、この計算上限では追加排除なし。

系 `cor:cross-vw-u-w-square-fixed-first-determinant`では、第一 net の矢の安定化群が $u,v$ を共通倍率で動かすことを使い、第二行列式 $w^{5-r}H_r(u,v)$ の $r$ と $[H_r]$ が固定第一 net の二 net の組の不変量であることを示した。前版の非剛性一変数族のパラメータをこの不変量で区別できる。

系 `cor:cross-vw-u-w-square-moving-determinant-component`では、第二方向の剛性が開条件であり、その点で第二行列式の projective 微分が消えることを使う。標数零では、第二行列式の projective 類が動く既約成分には第二方向の剛性点がない。非剛性一変数族を含む成分に適用できる。命題 `prop:cross-vw-u-w-square-augmented-determinant`は同じ接空間条件を、固定した $N_w$ の下で接合微分と行列式微分を合わせた行列の小行列式で表す。

命題 `prop:cross-vw-u-w-square-family-stratum-exclusion`では、非剛性 Schur 一変数族を含む $(1,3,6,6,2,0)$ 階数層を全排除した。二つの12次元の既約枝では第二行列式が動き、他の分岐では重み別自己準同型方程式の階数が不足する。二枝は $V_{32}\ne0$ で十一次元の非 Schur な交わりを持つ。この配置の別の階数候補は残る。

命題 `prop:cross-vw-u-w-square-companion-stratum-exclusion`では、同じ配置の残る $(1,3,5,6,3,0)$ 階数層を五場合に分けた。第二 net の $v$ の第2・第3行第2・第3列の block が可逆であることから変数の比例条件を導き、全場合で Schur 性を排除した。この重み配置の残余はない。

命題 `prop:cross-vw-u-w-square-moving-quartic-exclusion` は $(0,1,2,2,3)$ から $(1,2,3,3,3)$ への接合階数 $(0,4,7,5,2,0)$ の層を二つの行列式成分に分け、双方で第二行列式の射影類が動くため排除する。残りは31配置・47正規化、階数候補は $r=3$ で28、$r=4$ で68。

命題 `prop:cross-vw-u-w-square-quartic-singular-tail` は同配置に残る二層 $(0,4,6,5,2,1),(0,4,6,5,3,0)$ を $V_{22}\ne0$ かつ $\det P=0$ に縮約する。可逆な $P$ の枝では第二行列式の二乗因子が動く。

命題 `prop:cross-vw-u-w-square-singular-tail-normal-forms` は前段の二層のうち $(0,4,6,5,2,1)$ を全排除し、$(0,4,6,5,3,0)$ を $c=0$、$P=\operatorname{diag}(1,0)$、$Q_{22}=0$、$\det Q\ne0$ に限定する。

命題 `prop:cross-vw-u-w-square-fixed-quartic-tail` は同配置の最後の枝で第二方向の接合微分の一般階数を22と求め、必要な26に届かないため排除する。残りは30配置・46正規化、階数候補は $r=3$ で28、$r=4$ で66。

命題 `prop:cross-vw-u-w-square-non-schur-quartic-layout` は $(0,0,1,2,3)$ から $(1,1,2,3,3)$ の最後の接合階数層 $(0,3,4,5,4,2)$ を七場合で覆い、全点で Schur 性を排除する。残りは29配置・45正規化・93階数候補。

命題 `prop:cross-vw-u-w-square-moving-pencil-quartic` は $(0,0,1,1,2)$ から $(0,1,2,2,3)$ の接合階数層 $(1,4,6,5,2,0)$ を第二行列式の変動で排除する。同配置の $(1,5,5,5,2,0)$ が残る。

命題 `prop:cross-vw-u-w-square-moving-pencil-companion` は同配置の最後の階数層 $(1,5,5,5,2,0)$ を行列式の変動と五枝の Schur 階数で排除する。残余は28配置・44正規化・91階数候補。

命題 `prop:cross-vw-u-w-square-moving-cubic-layout` は $(0,1,1,2,3)$ から $(1,2,2,2,3)$ の最後の接合階数層 $(0,2,5,7,3,1)$ を第二行列式の変動で排除する。残余は27配置・43正規化・90階数候補。

命題 `prop:cross-vw-u-w-square-parallel-tail-cubic` は $(0,1,2,2,3)$ から $(1,2,2,3,3)$ の三次接合階数層 $(0,3,6,5,3,1)$ を行列式の変動と三枝の Schur 階数で排除する。残余は26配置・42正規化・89階数候補。

命題 `prop:cross-vw-u-w-square-double-rank-two-cubic` は $(0,1,1,2,2)$ から $(1,1,2,2,3)$ の正規化 $(2,2)$ の階数層 $(1,5,7,4,1)$ を排除する。同配置には他の正規化の場合が残る。残余は26配置・41正規化・88階数候補。

命題 `prop:cross-vw-u-w-square-mixed-rank-cubic` は同じ重み配置の正規化 $(1,2)$ の階数層 $(1,5,7,4,1)$ を排除し、固定行列式の最終枝で第二方向の接合微分の一般階数を21と求める。残余は26配置・40正規化・87階数候補。

命題 `prop:cross-vw-u-w-square-reverse-mixed-cubic` は同じ重み配置の正規化 $(2,1)$ の二層を行列式の変動と Schur 階数で排除する。同配置には正規化 $(1,1)$ が残る。残余は26配置・39正規化・85階数候補。

命題 `prop:cross-vw-u-w-square-single-rank-cubic` は同じ重み配置の最後の正規化 $(1,1)$ を排除する。残余は25配置・38正規化・84階数候補。

命題 `prop:cross-vw-u-w-square-proportional-quartic` は $(0,1,1,2,3)$ から $(1,2,2,3,3)$ の四次接合階数層 $(0,3,5,6,4,0)$ を排除する。固定行列式の最終枝の第二方向微分階数は24。同じ配置には $(0,3,5,6,3,1)$ の層が残る。

命題 `prop:cross-vw-u-w-square-proportional-companion` は同じ重み配置の最後の四次層 $(0,3,5,6,3,1)$ を排除する。残余は24配置・37正規化・82階数候補。

命題 `prop:cross-vw-u-w-square-rank-one-pencil-quartic` は $(0,1,1,2,2)$ から $(1,2,2,2,3)$ の正規化 $(1,2)$ の四次階数層 $(1,6,8,3,0)$ を排除する。最後の二標準形の第二方向微分階数はともに16。

命題 `prop:cross-vw-u-w-square-rank-one-companion` は同じ正規化の四次階数層 $(1,7,7,3,0)$ を排除する。固定行列式の最後の枝で第二方向微分階数は21。

命題 `prop:cross-vw-u-w-square-tail-normal-form-quartic` は同じ正規化の四次階数層 $(1,6,7,4,0)$ を下端行の標準形で排除する。固定行列式の二枝で第二方向微分階数は20と22。

命題 `prop:cross-vw-u-w-square-zero-column-quartic` は同じ正規化の四次階数層 $(1,7,7,2,1)$ を排除する。零列条件により $U_{11}$ が非零の枝で第二行列式が動き、零の枝では二つの標準形の自己準同型階数が不足する。

命題 `prop:cross-vw-u-w-square-head-boundary-quartic` は同じ正規化の四次階数層 $(1,6,7,3,1)$ を左上係数の境界も含めて排除する。命題 `prop:cross-vw-u-w-square-lower-incidence-quartic` は同じ正規化の四次層 $(1,6,6,4,1)$ を Schur 条件と第二方向の接合微分階数24で排除する。命題 `prop:cross-vw-u-w-square-independent-rows-quartic` は同じ正規化の最後の四次層 $(1,7,6,3,1)$ を下端の独立な二行も含めて排除する。命題 `prop:cross-vw-u-w-square-rank-one-w-quartic` は同じ重み配置の正規化 $(1,1)$ の最後の四次層 $(1,6,7,3,1)$ を二標準形の自己準同型階数で排除する。命題 `prop:cross-vw-u-w-square-two-quadratics-quartic` は第二行列式に二つの二次因子を持つ四次配置を末端行列の列で分岐し、重み零の自己準同型階数で排除する。命題 `prop:cross-vw-u-w-square-cubic-factor-quartic` は第二行列式に三次因子を持つ四次配置を可逆な端点と両端が特異な場合に分け、Schur 条件と第二行列式の変動で全排除する。命題 `prop:cross-vw-u-w-square-invariant-line-quartic` は別の四次配置で $N_w$ の像の不変直線を得て、それを消す自己準同型により全排除する。命題 `prop:cross-vw-u-w-square-rectangular-invertible-ends` は長方形ブロックを持つ四次層 $(0,5,8,4,1)$ を両端が特異な境界に縮約する。$A+tB$ が可逆になる $t=1,2$ の二正規化で残余を覆う。命題 `prop:cross-vw-u-w-square-rectangular-cyclic-rows` は巡回部分空間の次元二・三を排除し、次元一に縮約する。命題 `prop:cross-vw-u-w-square-rectangular-eigenrow` は残る次元一の枝も排除し、長方形四次配置を全排除する。命題 `prop:cross-vw-u-w-square-complement-quadratic-cubic` は二次補行列束を持つ三次配置も全排除する。両端特異の正規形は $N_w$ の像の直線を保つ三形である。命題 `prop:cross-vw-u-w-square-two-column-complement-cubic` はこの三形を使い、二列を持つ別の三次配置を全排除する。命題 `prop:cross-vw-u-w-square-bordered-complement-cubic` は縁付き二次行列束の三次配置を全排除する。命題 `prop:cross-vw-u-w-square-full-w-cubic` は階数三の $N_w$ を持つ三次配置を先頭・末端の正規形で全排除する。命題 `prop:cross-vw-u-w-square-dual-full-w-cubic` はその双対配置を第二行列式の変動と二つの固定境界の微分階数20で全排除する。命題 `prop:cross-vw-u-w-square-jordan-complement-cubic` は三次補行列束を持つ三次配置を Jordan 標準形も含めて全排除する。命題 `prop:cross-vw-u-w-square-middle-rank-two-cubic` は別の三次配置の階数層 $(3,7,7,1,0)$ を排除する。命題 `prop:cross-vw-u-w-square-middle-rank-two-companion` は同じ正規化の最後の階数層 $(3,7,6,2,0)$ を排除する。命題 `prop:cross-vw-u-w-square-rank-one-middle-moving-cubic` は同じ配置の正規化 $(1,1)$ の階数層 $(2,7,7,2,0)$ を第二行列式の変動で排除する。命題 `prop:cross-vw-u-w-square-rank-one-middle-companion-cubic` は同じ正規化の階数層 $(3,7,6,2,0)$ も排除する。命題 `prop:cross-vw-u-w-square-rank-one-middle-final-cubic` は残る階数層 $(3,6,7,2,0)$ を排除し、この重み配置を全排除する。命題 `prop:cross-vw-u-w-square-both-bordered-cubic` は別の三次配置の正規化 $(1,1)$ の階数層 $(0,4,8,5,1)$ を全排除する。命題 `prop:cross-vw-u-w-square-both-bordered-companion-cubic` は同配置の正規化 $(1,1)$ の最後の階数層 $(0,5,8,4,1)$ を排除する。命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-cubic` は同配置の正規化 $(2,1)$ の階数層 $(0,4,9,4,1)$ を排除する。残余は12配置・22正規化・56階数候補。

命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-boundary` は同配置の正規化 $(2,1)$ の残余階数層 $(0,4,8,5,1)$ を、先頭列対が独立かつ末端列対が比例する二形 $(e_1,\ell e_1),(0,e_1)$ に縮約する。比例する先頭列対は非 Schur。独立な先頭・末端列対では第二行列式が動く。

命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-zero-tail` は $(0,e_1)$ を第二行列式の変動と固定二枝の接合微分階数二十二で排除する。残る標準形は $(e_1,\ell e_1)$ である。

命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-proportional-tail` は残る $(e_1,\ell e_1)$ の非零行列式点を五枝で覆い、第二行列式の変動と固定三枝の微分階数二十一・十九・二十一で排除する。この重み配置を全排除した後の残余は11配置・21正規化・55階数候補。

命題 `prop:cross-vw-u-w-square-last-cubic-first-endpoint` は残る三次配置の正規化 $(1,1)$ の二階数層で第一端点が可逆な開部分を排除する。必要十分な上限階数式は自由な二次行列束または階数一以下の行列で第二行列式の変動を与える。階数 $(0,4,7,6,1)$ では第二端点が可逆な枝も上限階数式に反する。次は第一端点が特異な境界と正規化 $(2,1)$。

命題 `prop:cross-vw-u-w-square-last-cubic-singular-endpoints` は両端特異の場合を両層で排除する。$(0,4,7,6,1)$ は全排除、$(0,3,7,6,2)$ は第一端点が特異かつ第二端点が可逆な部分のみ残る。残りは11配置・21正規化・54階数候補。

命題 `prop:cross-vw-u-w-square-last-cubic-second-endpoint` は第二端点が可逆な残余を三つの相似標準形で排除し、正規化 $(1,1)$ を全排除する。残りは11配置・20正規化・53階数候補。

命題 `prop:cross-vw-u-w-square-last-cubic-independent-rows` は正規化 $(2,1)$ の三階数層で独立な末端行対を排除し、階数 $(0,3,8,6,1)$ では先頭行対も比例に縮約する。残りは11配置・20正規化・53階数候補。

命題 `prop:cross-vw-u-w-square-last-cubic-proportional-rows` は比例行対の残余を第二行列式の変動と接合・微分階数で覆い、階数層 $(0,3,8,6,1)$ を全排除する。残りは11配置・20正規化・52階数候補。

命題 `prop:cross-vw-u-w-square-last-cubic-rank-seven` は階数層 $(0,3,7,6,2)$ を全排除する。残りは11配置・20正規化・51階数候補で、次数三では $(0,3,8,5,2),(0,4,8,5,1)$ の二層。

命題 `prop:cross-vw-u-w-square-last-cubic-rank-eight` は階数層 $(0,3,8,5,2)$ を全排除する。残りは11配置・20正規化・50階数候補で、三次は $(0,4,8,5,1)$ の一層。

命題 `prop:cross-vw-u-w-square-last-cubic-final` は最後の三次層 $(0,4,8,5,1)$ を排除し、次数三の全配置を覆う。残る10配置・19正規化・49階数候補はすべて次数四。この重み配置では最初の三行の非零行列式項に少なくとも一つの $w$ が必要で、第五列にも $w$ が必要である。従って四次の配置との重複はない。

命題 `prop:cross-vw-u-w-square-quartic-rank-two-quotient` は四次配置 $(0,0,0,1,1),(1,1,1,1,2)$ の正規化 $(2)$ の二候補 $(1,7,7,3),(1,7,8,2)$ を、比例する末端行対と共通核直線を持つ二次行列束に縮約する。第二行列式は $-w\det(K)RS$。$(1,7,8,2)$ では第二端点が階数二の枝も第二行列式の変動で排除する。階数候補数は49のまま。

命題 `prop:cross-vw-u-w-square-quartic-rank-two-quotient-companion` は残る端点の全てで第二行列式を動かし、四次階数層 $(1,7,8,2)$ を全排除する。残余は10配置・19正規化・48階数候補。

命題 `prop:cross-vw-u-w-square-quartic-rank-two-quotient-final` は四次階数層 $(1,7,7,3)$ を全排除する。この重み配置に残る他の正規化はない。残余は9配置・18正規化・47階数候補。

命題 `prop:cross-vw-u-w-square-quartic-two-pencil-endpoints` は配置 $(0,0,0,1,1),(0,1,1,2,2)$ の階数層 $(2,6,7,3,0)$ の可逆端点を調べる。正規化 $(1,2)$ は双方の第二端点が可逆な枝か全端点が特異な枝に縮約される。正規化 $(1,1)$ は三つの可逆端点の組を排除した。候補数は47のまま。

命題 `prop:cross-vw-u-w-square-quartic-two-pencil-rank-two-boundary` は正規化 $(1,2)$ の二境界を相似標準形での行列式の変動と接合階数不足で排除する。この配置には正規化 $(1,1)$ が残る。残余は9配置・17正規化・46階数候補。

命題 `prop:cross-vw-u-w-square-quartic-two-pencil-rank-one-boundary` は正規化 $(1,1)$ の残余を全排除する。二つの二次行列束を持つこの重み配置は全排除され、残りは8配置・16正規化・45階数候補。

命題 `prop:cross-vw-u-w-square-quartic-three-by-four-rank-one` は配置 $(0,1,1,1,1),(1,1,2,2,2)$ の三層を長方形行列束の共通核で縮約し、正規化 $(1)$ の階数層 $(3,8,6,1)$ を全排除する。正規化 $(2)$ には二層が残る。残余は8配置・15正規化・44階数候補。

命題 `prop:cross-vw-u-w-square-quartic-three-by-four-rank-two` は正規化 $(2)$ の二層を、共通核の標準形と像の次元、定義域の変形で排除する。この重み配置の四次候補は全排除され、残りは7配置・14正規化・42階数候補。

命題 `prop:cross-vw-u-w-square-quartic-three-rows-terminal-scalar` は四次配置 $(0,0,0,0,1),(0,1,1,1,2)$ の正規化 $(1,1)$ の三層を、末端係数が片方零の形と圧縮接合階数、行空間の変形で全排除する。残りは6配置・13正規化・39階数候補。

命題 `prop:cross-vw-u-w-square-quartic-bordered-terminal-scalar` は配置 $(0,0,1,1,2),(1,1,1,2,3)$ の正規化 $(2,1)$ の階数層 $(1,3,7,6,1)$ を全排除する。同じ正規化の $(1,4,7,5,1)$ と正規化 $(1,1)$ の $(1,4,6,5,2)$ が残る。残余は6配置・13正規化・38階数候補。

命題 `prop:cross-vw-u-w-square-quartic-bordered-terminal-companion` は階数層 $(1,4,7,5,1)$ を排除し、この配置の正規化 $(2,1)$ を全排除する。正規化 $(1,1)$ の $(1,4,6,5,2)$ のみ残る。残余は6配置・12正規化・37階数候補。

命題 `prop:cross-vw-u-w-square-quartic-bordered-rank-one-terminal` は正規化 $(1,1)$ の階数層 $(1,4,6,5,2)$ を全排除する。末端スカラーを持つ縁付き配置の残余はなく、四次候補は5配置・11正規化・36階数候補。

命題 `prop:cross-vw-u-w-square-quartic-two-linear-tail` は
$(0,0,1,2,2)\to(1,1,2,2,3)$ の正規化 $(1,1)$ の唯一の階数層
$(1,5,6,4,2)$ を排除する。比例する末端行対の第二行が非零なら
末端因子を動かす。零なら中間因子または左上二次因子を動かす。
この配置には正規化 $(1,2)$ の三層が残る。四次候補全体は
5配置・10正規化・35階数候補。

命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-open` は同配置の
正規化 $(1,2)$ の三層で、末端二行がともに非零の枝を排除する。
$(1,5,6,4,2),(1,5,6,5,1)$ には $E\ne0,F=0,E\cdot Q=0$ と
$E=0,F\cdot P=0$ が残る。$(1,6,6,4,1)$ には
$E\ne0,F=0,E\cdot P\ne0,E\cdot Q\ne0$ が残る。

命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-rank-two` は
$(1,6,6,4,1)$ の残る枝を、行列式の変動と重み $-2$ の自己準同型
で排除する。同じ正規化の残りは第二ブロックが階数一の二層。
四次候補全体は5配置・10正規化・34階数候補。

命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-invertible` は
$(1,5,6,4,2)$ の残る枝を、行列式の変動と重み零の自己準同型で
排除する。同じ正規化には $(1,5,6,5,1)$ のみ残る。
四次候補全体は5配置・10正規化・33階数候補。

命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-final` は
最後の階数層 $(1,5,6,5,1)$ を排除する。この重み配置に残余はなく、
四次候補全体は4配置・9正規化・32階数候補。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-lower-rank` は
$(0,0,1,1,2)\to(1,1,2,2,2)$ の正規化 $(2,1)$ の階数層
$(0,4,7,5,2),(0,4,8,4,2)$ で、下側第一係数 $C$ の階数を一に限る。
可逆枝は圧縮接合階数で、零行列枝は第二行列式の変動と負重みの
自己準同型で排除される。二層自体は残り、候補総数は32である。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-minimal-third` は
$(0,4,7,5,2)$ の階数一境界を全排除する。四次候補は4配置・9正規化・31層。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-fourth-two` は
$(0,4,8,4,2)$ を全排除する。正規化 $(2,1)$ には $(0,4,8,5,1)$ のみ残る。
四次候補は4配置・9正規化・30層。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-last-lower-rank` は
$(0,4,8,5,1)$ の下側第一係数 $C$ が可逆または零となる枝を排除する。
正規化 $(2,1)$ の残余はこの層の $C$ が階数一となる枝に限る。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-last` は
$(0,4,8,5,1)$ の下側第一係数が階数一の境界を全排除する。
この配置の残余は正規化 $(1,1)$ の三層。四次候補全体は4配置・8正規化・29層。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-fourth` は
同配置の正規化 $(1,1)$ の第四ブロックを、上側2行と残り3列の階数に分解する。
$(0,4,8,4,2)$ では $c=0$ の枝、$(0,4,7,5,2)$ では
$c,d$ が従属または $C$ が特異の枝に限る。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-fourth-three` は
$(0,4,8,4,2)$ の $c=0$ の枝を、$C$ の階数に応じた行列式の変形で全排除する。
同配置に残るのは正規化 $(1,1)$ の二層。四次候補は4配置・8正規化・28層。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-zero-row` は
$(0,4,8,5,1)$ の $c=0$ の枝を全排除し、$(0,4,7,5,2)$ の
$c=0$ の枝では $C$ の階数を一に限る。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-row-motion` と
`prop:cross-vw-u-w-square-quartic-double-pencil-one-one-third-four` は
$(0,4,7,5,2)$ を全排除する。同配置の残余は $(0,4,8,5,1)$ だけで、
$c,d$ が独立なら $A$ は階数一で $C$ は特異、従属なら $d=0$ に限る。
四次候補全体は4配置・8正規化・27層。

命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-final` は
$(0,4,8,5,1)$ の残りの枝を全排除し、この重み配置を除く。
四次候補全体は3配置・7正規化・26層。

命題 `prop:cross-vw-u-w-square-quartic-two-linear-head` は
$(0,1,2,2,2)\to(1,2,2,3,3)$ の正規化 $(1,1)$ の二層を
行列式の変動で排除する。同配置には正規化 $(1,2)$ の五層が残る。
四次候補全体は3配置・6正規化・24層。

命題 `prop:cross-vw-u-w-square-quartic-two-linear-head-rank-two` は
正規化 $(1,2)$ の四層で下端係数の共通核による三次因子の分解を与える。
$(2,6,6,3,1)$ では下端第一係数の階数は高々一。
$(3,7,5,3,0)$ では下端第二係数の最終列 $k$ が零である。
$(2,7,5,3,1)$ の $k\ne0$ の枝では下端第一係数が階数一で、
第二行列式は定数倍を除いて $wuv(u+v)^2$ である。

命題 `prop:cross-vw-u-w-square-quartic-head-third-one-fixed` は
$(3,7,5,3,0)$ を全排除し、$(2,7,5,3,1)$ では $k=0$ に限る。
両方の固定正規形は重み零の自己準同型階数十一で、必要階数十二を下回る。
四次候補は3配置・6正規化・23層。

命題 `prop:cross-vw-u-w-square-quartic-head-third-one-final` は
$(2,7,5,3,1)$ の $k=0$ の枝を全排除する。同配置には正規化 $(1,2)$ の
三層が残り、四次候補全体は3配置・6正規化・22層。

命題 `prop:cross-vw-u-w-square-quartic-head-second-two` は
$(2,6,6,3,1)$ を全排除する。同配置には正規化 $(1,2)$ の
$(2,7,6,2,1),(2,7,6,3,0)$ が残る。四次候補全体は3配置・6正規化・21層。

命題 `prop:cross-vw-u-w-square-quartic-head-final-two` は
最後の二層 $(2,7,6,2,1),(2,7,6,3,0)$ を全排除し、
この重み配置を除く。四次候補全体は2配置・5正規化・19層。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-third-three` と
`prop:cross-vw-u-w-square-quartic-bordered-two-zero-head` は
$(0,1,1,1,2)\to(1,1,2,2,3)$ の正規化 $(1,1)$ の
$(1,5,6,5,1),(1,5,7,5,0)$ を全排除する。
$(1,5,7,4,1)$ は末端係数 $e,f$ がともに非零の枝を除く。
四次候補全体は2配置・5正規化・17層。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-one-one-final` は
正規化 $(1,1)$ の残る二層 $(1,4,7,5,1),(1,5,7,4,1)$ を全排除する。
同配置には正規化 $(2,1)$ の五層が残る。四次候補は2配置・4正規化・15層。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-two-one-ranks` と
`prop:cross-vw-u-w-square-quartic-bordered-two-zero-central` は
同配置の正規化 $(2,1)$ の五層の圧縮式を与える。
$(1,4,7,5,1)$ で $f\ne0$ なら $E$ は階数一に限り、
$(1,5,8,3,1)$ では $c=F_3=0$ に限る。四次候補の総数は15層のままである。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-fourth-one` は
$(1,5,8,3,1)$ を全排除する。この配置の正規化 $(2,1)$ には四層が残る。
四次候補全体は2配置・4正規化・14層。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-zero-d` は
$(1,5,8,4,0)$ の $f=0$ の枝と、$f\ne0$、$\operatorname{rank}E=2$、
$E_3\ne0$ の枝を排除する。四次候補の総数は14層のままである。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-zero-d-final` は
$(1,5,8,4,0)$ の残余を全排除する。中央第一係数の最終列が零の固定枝は
負重み自己準同型で、中央第一係数が階数一の残る二固定枝は接合微分階数十九で排除する。
同重み配置には三層が残り、四次候補全体は2配置・4正規化・13層。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-third-two-boundary` は
$(1,4,7,5,1),(1,5,7,4,1)$ で $f\ne0$ なら $E_3=0$、
$\operatorname{rank}E\le1$ と示す。$F$ が階数二なら
$\operatorname{row}E\subseteq\operatorname{row}F$ である。
$(1,4,7,5,1)$ の $f=0$ と $(1,5,7,4,1)$ の $ef\ne0$ は排除される。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-second-third-two` は
$(1,4,7,5,1)$ の残余を全排除する。固定枝の第二接合微分の階数は
十九・二十・二十一である。同重み配置には二層が残り、四次候補全体は2配置・4正規化・12層。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-second-three-third-two` は
$(1,5,7,4,1)$ を全排除する。固定四枝の第二接合微分は階数十九または二十三。
同重み配置の残余は $(1,4,8,4,1)$ のみであり、四次候補全体は2配置・4正規化・11層。

命題 `prop:cross-vw-u-w-square-quartic-bordered-two-final` は
最後の $(1,4,8,4,1)$ を排除し、この重み配置を除く。
四次候補全体は1配置・3正規化・10層。

命題 `prop:cross-vw-u-w-square-quartic-final-layout-rank-one` は
$(0,0,1,1,1)\to(1,1,1,2,2)$ の正規化 $(1)$ の唯一の層 $(2,7,7,2)$
を全排除する。四次候補は1配置・2正規化・9層。

命題 `prop:cross-vw-u-w-square-quartic-final-layout-common-kernel` は
最後の九層の第二行列式を共通核で二つの二次因子に分解し、
階数三の正規化の圧縮接合階数を $C,D,M,N$ で表す。
命題 `prop:cross-vw-u-w-square-quartic-final-layout-first-invertible` は
$(2,8,6,2),(2,8,7,1)$ の $C$ 可逆枝を排除する。

命題 `prop:cross-vw-u-w-square-quartic-final-layout-second-two` は
階数三正規化の $(2,8,6,2),(2,8,7,1)$ の残余を全排除する。
固定五枝の第二接合微分階数は十七・二十三・二十・二十・二十二。
四次候補は1配置・2正規化・7層。

補題 `lem:cross-vw-u-w-square-quartic-final-layout-direct-summand` は、
上側二係数の像の和が二次元なら下側の共通核から一矢の直和因子が出ることを示す。
命題 `prop:cross-vw-u-w-square-quartic-final-layout-rank-three-final` は
階数三正規化の残る二層を全排除する。四次候補は1配置・1正規化・5層。

命題 `prop:cross-vw-u-w-square-quartic-final-layout-rank-two-blocks` は
階数二正規化を共通核基底に移し、第三ブロックの階数を簡約する。
命題 `prop:cross-vw-u-w-square-quartic-final-layout-rank-two-third-three` は
$(2,9,5,2)$ を全排除する。四次候補は1配置・1正規化・4層。

命題 `prop:cross-vw-u-w-square-quartic-final-layout-third-four-fourth-one` は
階数二正規化の $(2,9,6,1)$ を全排除する。固定正規形の第二接合微分は階数十九。
四次候補は1配置・1正規化・3層。

命題 `prop:cross-vw-u-w-square-quartic-final-layout-third-five-fourth-one` は
階数二正規化の $(2,8,7,1)$ を全排除する。固定正規形の第二接合微分は階数二十。
残りは1配置・1正規化の $(2,7,7,2),(2,8,6,2)$。

命題 `prop:cross-vw-u-w-square-quartic-final-layout-third-four-fourth-two` と
`prop:cross-vw-u-w-square-quartic-final-layout-last` は $(2,8,6,2),(2,7,7,2)$ を
接合階数を保つ変形で全排除する。これで $(vw,uw^2)$ 型の非零行列式枝が尽きる。
次の有限列挙は $(vw,u^2w)$ 型の32配置・59候補。

命題 `prop:cross-vw-u-square-w-two-dimensional-ends` では $(vw,u^2w)$ 型の
$(0,0,1,2,2)\to(1,2,2,3,3)$、階数 $(2,4,6,4,2,0)$ を全排除。
下端可逆係数の正規化後、直和因子、行列式の変動、固定三形の自己準同型階数
$44,45,47$ で覆う。残りは31配置・58階数候補。

命題 `prop:cross-vw-u-square-w-rank-one-tail-five` は
$(0,1,1,2,2)\to(1,2,2,3,3)$ の唯一の残余 $(1,5,6,4,2,0)$ を排除。
下端階数一と次数 $-1,1,2$ の条件から次数零は階数七となる。
残りは30配置・57階数候補。

命題 `prop:cross-vw-u-square-w-rectangular-rank-one-tail` は
$(0,1,1,1,2)\to(1,2,2,3,3)$ の唯一の残余 $(1,4,6,5,2,0)$ を全排除。
下側係数の階数で分け、直和因子または階数保存変形を得る。
残りは29配置・56階数候補。

命題 `prop:cross-vw-u-square-w-two-row-head` は
$(0,1,1,1,2)\to(1,1,2,3,3)$ の唯一の残余 $(1,4,5,6,2,0)$ を全排除。
末端係数零の枝は階数矛盾、非零の枝は共通核または直和因子で排除。
残りは28配置・55階数候補。

命題 `prop:cross-vw-u-square-w-three-row-middle` は
$(0,0,1,2,2)\to(1,2,2,2,3)$ の唯一の残余 $(1,3,6,5,3,0)$ を全排除。
下側の二次矢係数の零・非零にかかわらず中央の重み零係数は階数一となり、
接合階数を保って第二行列式の二係数の比が動く。残りは27配置・54階数候補。

命題 `prop:cross-vw-u-square-w-full-positive-block` は
$(0,0,1,1,2)\to(1,1,2,2,3)$ の $(1,2,5,7,3,0)$ を排除。
次数一の全行階数から上側の一枝を除き、残る枝では第二行列式の射影類が動く。
同配置には $(1,3,6,6,2,0)$ が残る。全体の残りは27配置・53階数候補。

命題 `prop:cross-vw-u-square-w-doubled-weight-final` は同配置の $(1,3,6,6,2,0)$
も全排除する。零上端、行列式変形、固定三形の自己準同型階数 $48,47,46$ で覆う。
残りは26配置・52階数候補。

命題 `prop:cross-vw-u-square-w-gap-weight` は $(0,2,2,3,3)\to(2,3,3,4,4)$ の
唯一の残余 $(1,5,6,4,1,1)$ を全排除する。上端行 $t=0$ なら行列式が動き、
$t\ne0$ なら $LA$ の零固有空間が直和因子を与える。残りは25配置・51階数候補。

命題 `prop:cross-vw-u-square-w-lowest-w-row` は $(0,0,1,1,2)\to(0,1,2,2,3)$ の
唯一の残余 $(1,3,5,6,3,0,0)$ を全排除する。両先頭行の独立・従属を覆い、
行列式変形、自己準同型階数と第二接合微分階数21で排除する。残りは24配置・50階数候補。

命題 `prop:cross-vw-u-square-w-separated-tails-five` は
$(0,1,1,2,2)\to(1,2,2,3,4)$ の $(0,2,5,5,4,2,0)$ を階数矛盾で排除する。
同配置には $(0,2,4,6,4,2,0)$ が残る。全体は24配置・49階数候補。

命題 `prop:cross-vw-u-square-w-separated-tails-six` は同配置の $(0,2,4,6,4,2,0)$
も排除する。行列式変形、階数矛盾、固定四形の自己準同型階数 $48,48,45,45$ で覆う。
残りは23配置・48階数候補。

命題 `prop:cross-vw-u-square-w-three-row-tail` は $(0,1,1,2,3)\to(1,2,3,3,3)$ の
$(0,2,5,5,5,1,0),(0,2,6,4,4,2,0)$ を全排除。
前者は固定境界の自己準同型階数47、後者は次数零の階数矛盾で排除。
残りは22配置・46階数候補。

命題 `prop:cross-vw-u-square-w-two-row-tail-five` は $(0,1,1,2,3)\to(1,2,2,3,3)$ の
$(0,1,5,5,5,2,0)$ を階数矛盾、直和因子、自己準同型階数48で排除する。
残りは22配置・45階数候補。

命題 `prop:cross-vw-u-square-w-two-row-tail-six` は同配置の $(0,1,5,6,4,2,0)$
を行列式変形と固定標準形で全排除。最後の固定形の第二接合微分は階数20。
残りは22配置・44階数候補。

命題 `prop:cross-vw-u-square-w-two-row-tail-four` は同配置の $(0,1,4,6,5,2,0)$
を五標準形で全排除。固定二形の第二接合微分は階数20,22。
同配置の従属末端は尽き、残りは22配置・43階数候補。

命題 `prop:cross-vw-u-square-w-two-row-tail-independent-four` は同配置の
$(0,2,4,6,5,1,0)$ を排除する。唯一の残る標準形の自己準同型階数47。
同配置には二層が残り、全体は22配置・42階数候補。

命題 `prop:cross-vw-u-square-w-two-row-tail-independent-five` は同配置の
$(0,2,5,5,5,1,0)$ を排除する。階数矛盾、直和因子、行列式変形と
固定四形の自己準同型階数 $46,47,47,45$ で覆う。
同配置の残りは $(0,2,5,6,4,1,0)$、全体は22配置・41階数候補。

命題 `prop:cross-vw-u-square-w-two-row-tail-independent-six` は同配置の
最後の $(0,2,5,6,4,1,0)$ を排除。固定七形の自己準同型階数は
$45,46,48,47,46,48,46$。全体の残りは21配置・40階数候補。

命題 `prop:cross-vw-u-square-w-one-middle-two-profiles` は
$(0,0,1,2,3)\to(1,2,2,3,3)$ の $(0,2,4,4,5,3,0),(0,2,4,5,4,3,0)$ を排除。
接合階数、第二行列式の変動、固定三形の自己準同型階数 $46,47,46$ で覆う。
同配置には一層が残り、全体は21配置・38階数候補。

命題 `prop:cross-vw-u-square-w-one-middle-final` は同配置の最後の
$(0,2,5,5,4,2,0)$ を排除。上側係数の可逆・階数一の両枝に真の直和因子が生じる。
全体の残りは20配置・37階数候補。

命題 `prop:cross-vw-u-square-w-staircase-independent-top` は
$(0,1,2,3,3)\to(2,2,3,3,4)$ の $(1,3,5,5,3,1),(1,3,6,4,3,1)$ を排除。
六標準形の自己準同型階数は $46,47,47,46,46,47$。
同配置の残りは $(1,3,6,5,2,1)$、全体は20配置・35階数候補。

命題 `prop:cross-vw-u-square-w-staircase-final` は同配置の $(1,3,6,5,2,1)$ を
全排除する。固定二形の自己準同型階数 $48,47$。残りは19配置・34階数候補。

命題 `prop:cross-vw-u-square-w-rectangular-staircase-two` は
$(0,1,2,2,3)\to(2,2,3,3,4)$ の $(1,2,5,6,3,1),(1,3,4,6,3,1)$ を排除する。
第二行列式の補正項は $HD+bT_2$。圧縮階数と固定四形の自己準同型階数
$46,46,46,47$ で覆う。残りは19配置・32階数候補。

命題 `prop:cross-vw-u-square-w-rectangular-staircase-five` は同配置の
$(1,3,5,5,3,1)$ を行列式変形と固定六形で排除する。
固定形の自己準同型階数は $47,45,45,46,47,43$、残りは19配置・31階数候補。

命題 `prop:cross-vw-u-square-w-rectangular-staircase-six` は同配置の
$(1,3,5,6,2,1)$ を全排除する。独立二形・従属九形の自己準同型階数は高々47。
同配置の残余は $(1,3,6,5,2,1)$、全体は19配置・30階数候補。

命題 `prop:cross-vw-u-square-w-rectangular-staircase-final` は同配置の
最後の $(1,3,6,5,2,1)$ を七標準形で排除。自己準同型階数はすべて高々47。
全体の残りは18配置・29階数候補。

命題 `prop:cross-vw-u-square-w-three-top-rows` は
$(0,1,2,2,3)\to(2,2,2,3,4)$ の唯一の残余 $(1,2,5,6,3,1)$ を排除。
固定二形の自己準同型階数は $47,46$。全体の残りは17配置・28階数候補。

命題 `prop:cross-vw-u-square-w-gap-split-tail` は
$(0,2,2,3,4)\to(2,3,3,4,4)$ の唯一の残余 $(0,2,5,4,5,1,1)$ を排除。
次数マイナス一から中央の列が零となり、直和因子が生じる。
全体の残りは16配置・27階数候補。

### v0.398 最低出側に独立行を持つ配置

入側重み $(0,1,2,2,3)$、出側重み $(0,2,3,3,4)$ の唯一の残存階数列
$(1,3,5,4,3,2,0,0)$ を次数一の階数から二分し、負次数と次数零の
圧縮で八場合に帰着した。自己準同型方程式の有理関数体上の階数は
順に $44,45,43,45,46,44,45,45$ で、Schur 条件の四十九に届かない。
$(vw,u^2w)$ 型の残りは15配置・26候補。

### v0.399 下側の中間重みが二重の配置

入側 $(0,1,1,2,3)$、出側 $(0,2,2,3,4)$ の階数列
$(1,2,4,5,4,2,0,0)$ では、次数マイナス一の圧縮で末端列を消し、
中央対角係数が非零の三場合と零の二場合を得る。
五場合とも有理関数体上の自己準同型方程式の階数は四十七であり、
Schur 条件に反する。$(vw,u^2w)$ 型の残りは14配置・25階数候補。

### v0.400 最低入側が二次元の配置

入側 $(0,0,1,2,3)$、出側 $(0,2,2,3,4)$ の階数列
$(1,2,4,4,4,3,0,0)$ を、末端二係数の積の消滅と次数マイナス一・零の
圧縮から七場合に分けた。自己準同型方程式の階数は
$48,45,47,47,46,47,47$ で、いずれも Schur 条件に届かない。
$(vw,u^2w)$ 型の残りは13配置・24階数候補。

### v0.401 最低出側が二次元の配置

入側 $(0,1,2,3,4)$、出側 $(2,2,3,4,5)$ の階数列
$(1,2,4,4,4,2,1)$ を、次数一の階数と次数マイナス一・零の
小行列式から六場合に分けた。自己準同型方程式の階数は
$48,44,47,48,47,47$ で、いずれも Schur 条件に届かない。
$(vw,u^2w)$ 型の残りは12配置・23階数候補。

### v0.402 二次元の末端出側を持つ二配置

入側 $(0,1,2,3,4)$ に対し、出側 $(2,3,3,4,4)$ の一層と
$(2,2,3,4,4)$ の一層を扱った。次数マイナス三の階数で末端の二列を
独立に取り、小行列式から第一配置を一場合、第二配置を三場合で覆った。
自己準同型方程式の階数は $47,47,48,45$ で、すべて Schur 性に反する。
$(vw,u^2w)$ 型の残りは10配置・21階数候補。

### v0.403 最低入側の次の重みが一段飛ぶ配置

入側 $(0,2,3,3,4)$、出側 $(2,3,4,4,5)$ の階数列
$(1,3,5,5,2,1,1)$ を、次数零と負次数の接合階数から八場合に分けた。
自己準同型方程式の階数は $47,47,47,46,47,47,47,47$ で、すべて
Schur 性に反する。$(vw,u^2w)$ 型の残りは9配置・20階数候補。

### v0.404 重み二の入側が二次元の配置

入側 $(0,2,2,3,4)$、出側 $(2,3,3,4,5)$ の二階数列を排除した。
中央係数が可逆な場合は四つの係数空間で自己準同型方程式の階数が四十八。
階数一の場合は次数マイナス一の五次小行列式で一層を排除し、
他方は次数マイナス二の小行列式から真の直和因子を得る。
$(vw,u^2w)$ 型の残りは8配置・18階数候補。

### v0.405 最高出側の手前で重みが一段飛ぶ配置

入側 $(0,1,1,2,3)$、出側 $(1,2,2,3,5)$ の階数列
$(0,1,2,4,5,4,2,0)$ では、中央の二列の従属関係と末端係数で分ける。
零列の枝は接合階数に反し、残る六場合は自己準同型階数が
$48,47,48,48,48,45$ で Schur 性に反する。
$(vw,u^2w)$ 型の残りは7配置・17階数候補。

### v0.406 最高入側が二次元で末端出側の重みが一段飛ぶ配置

入側 $(0,1,2,3,3)$、出側 $(1,2,3,3,5)$ の階数列
$(0,1,3,5,4,3,2,0)$ で、次数一の条件 $sB=0$ を負次数と次数零の
小行列式に組み合わせた。残る五場合の自己準同型方程式の階数は
$47,47,47,48,48$ で、Schur 性に反する。
$(vw,u^2w)$ 型の残りは6配置・16階数候補。

### v0.407 最高入側重みが四の残る二配置

入側 $(0,1,2,2,4)$・出側 $(1,2,3,3,4)$ と、入側 $(0,1,1,2,4)$・
出側 $(1,2,2,3,4)$ の各一層を排除した。次数二で最左列を二分し、
自己準同型方程式の階数は四場合とも四十八である。
$(vw,u^2w)$ 型の残りは4配置・14階数候補。

### v0.408 最低入側が二次元の最後の配置

入側 $(0,0,1,2,3)$、出側 $(1,2,2,3,4)$ の階数列
$(1,2,4,5,4,2,0)$ では、最初の $u$ の行係数が非零なら $v$ の
正方係数が階数一、零なら可逆である。次数零の六次小行列式と圧縮から
六場合の自己準同型方程式の階数上界 $48,48,46,47,47,47$ を得た。
$(vw,u^2w)$ 型の残りは3配置・13階数候補。

### v0.409 中央二重配置の一階数層と最初の係数零の枝

入側 $(0,1,2,2,3)$、出側 $(1,2,3,3,4)$ で
$(1,3,4,6,3,1,0)$ を全排除した。$(1,3,5,5,3,1,0)$ と
$(0,3,5,5,3,2,0)$ でも最初の $u$ 係数が零の枝を排除した。
六つの係数空間の自己準同型方程式の階数は $46,47,48,48,47,48$。
$(vw,u^2w)$ 型の残りは3配置・12階数候補。

### v0.410 中央二重配置の残る三層

入側 $(0,1,2,2,3)$、出側 $(1,2,3,3,4)$ の残りは、中央正方係数の
階数で分けて全排除した。ほとんどの枝は自己準同型方程式の階数が
四十八以下であり、残る固定形の接合階数は十九である。
$(vw,u^2w)$ 型の残りは2配置・9階数候補。

### v0.411 入側重み一と出側重み三が二重の配置

入側 $(0,1,1,2,3)$、出側 $(1,2,3,3,4)$ の三層を全排除した。
次数二で最初の二係数の零・非零を分け、接合小行列式から残る
係数空間の自己準同型方程式の階数が四十八以下であると示した。
$(vw,u^2w)$ 型の残りは1配置・6階数候補。

### v0.412 最後の配置の二層

入側・出側とも中間重みが二重の最後の配置で
$(1,2,4,5,5,1,0)$ と $(1,2,5,5,4,1,0)$ を全排除した。
次数零の六次小行列式で、末端の行が最上行に従属する枝の
中央係数の関係まで求めた。各係数空間の自己準同型階数は四十八以下。
$(vw,u^2w)$ 型の残りは1配置・4階数候補。

### v0.413 最後の配置で次数零が階数六の層

$(1,2,4,6,4,1,0)$ を排除した。行列式と接合小行列式で分岐し、
Schur 性を通過し得る係数空間でも第二接合微分の階数は
二十四であり、必要な二十六に達しない。
$(vw,u^2w)$ 型の残りは1配置・3階数候補。

### v0.414 $(vw,u^2w)$ 型の非零行列式枝の全排除

最後の三階数層 $(0,2,4,5,5,2,0)$、$(0,2,5,4,5,2,0)$、
$(0,2,5,5,4,2,0)$ では末端の $u$ の係数が零である。
接合小行列式と非零行列式で残る九係数空間の自己準同型階数は
四十八以下である。有限被覆に残る配置・階数候補はともに零。

### v0.415 節点値非零の三型・族の有限被覆

$(w^2,-w^2(w-u))$、$(w^2,-w(w-u)(w-\lambda u))$、
$(w(w-v),-w^3)$ に重み零の一矢と重み一の二矢を用いた。
接合階数と両方向の微分支持で行列式重み一は全排除。
最初の二型は各41配置・193階数候補、第三型は58配置・388階数候補である。
族の支持上界は全パラメータに共通する。

### v0.416 節点値非零三型・族の行列式支持

次数四までの接合小行列式から、零になる第二係数単項式を取り出した。
一変数族では係数の根が除外済みの $0,1$ に限られるものだけを使う。
第二行列式の全展開項がそれらで消える候補を排除し、最初の二型は
各39配置・144階数候補、第三型は58配置・278階数候補を残した。

### v0.417 節点値非零三型・族の射影と多項式検査

行・列を除いた接合ブロックの階数上界で、核・余核への射影により
消える微分成分を特定した。さらに零単項式と少数の二項以下の
接合小行列式のイデアルで第二行列式の係数を簡約した。
最初の二型は各36配置・127候補、第三型は49配置・206候補。

### v0.418 小行列式イデアルで簡約した後の射影

接合ブロックから行または列を除き、指定階数の小行列式が
イデアルを法として消える場合は対応する座標を微分支持から除いた。
最初の二型では各64候補、第三型では84候補を追加排除した。
残りは各23配置・63候補と23配置・122候補で、第三型の重み二は空。

### v0.419 第一拡大の五方向の支持と余因子

三型・族で共通の正規化 $a_2=1$ を保つ五方向は、
現拡大の scalar 倍を除いた方向である。第一方向の剛性が要求する
この五方向上の単射性を、微分支持と余因子対の評価で検査した。
最初の二型は各23配置・61候補、第三型は22配置・107候補。

### v0.420 接合小行列式イデアルの追加検査

前段を通過した三型・族の各候補に対し、接合の五次以下の小行列式を
最大三十六式選んだ別のイデアルを用いた。行列式係数と余因子評価を再検査し、
最初の二型は各23配置・60候補、第三型は22配置・102候補に絞った。命題 `prop:cross-nodal-value-expanded-cofactor` で第三型の行列式重み三の一配置・一候補を追加排除し、21配置・101候補とした。命題 `prop:cross-nodal-value-weight-two-normalized` では最初の二型の重み二の一配置・二候補を排除し、各22配置・58候補とした。系 `cor:cross-nodal-value-weight-two-excluded` で最後の一配置・一候補も排除し、重み二を全排除。命題 `prop:cross-nodal-value-weight-three-normalized` で最初の二型の重み三から各一配置・四候補を排除。命題 `prop:cross-nodal-split-weight-three-normalized` で第三型の重み三を2配置・8候補（正規化後17場合）に絞り、全重みは19配置・80候補。命題 `prop:cross-nodal-weight-three-localized` で非零行列式の開集合ごとに接合の厳密階数を検査し、最初の二型の重み三を各3配置・13候補、第三型を2配置・7候補（正規化後12場合）に絞った。命題 `prop:cross-nodal-weight-three-schur` は次数一の自己準同型で重み三を順に3配置・9候補、3配置・7候補、2配置・6候補（正規化後10場合）に絞る。命題 `prop:cross-nodal-weight-four-normalized` は重み四で順に10配置・25候補、10配置・25候補、12配置・51候補まで絞る。命題 `prop:cross-nodal-weight-five-normalized` では零重み係数の隣接ブロックの正階数を Schur 性から強制し、重み五の最初の二型・族を全排除して第三型を5配置・6候補に絞る。v0.506 で零次小行列式の値を1に修正した。旧実装では階数零のブロックに対する座標射影が過少評価され、旧被覆にない候補を確認した。この段落の旧数値と全排除は再検証中。命題 `prop:cross-nodal-connected-blocks` は節点値によらず矢の重みが $(0,1,1)$ の順列となる場合に、隣接ブロックが正階数であることを証明する。命題 `prop:cross-nodal-corrected-census` に訂正後の全初期被覆と重み二の残余を記録した。命題 `prop:cross-nodal-corrected-connected` に全重みの正規化後の被覆を記録した。命題 `prop:cross-nodal-corrected-localized-three` は行列式係数と四評価値の局所化で重み三の正規化39場合を排除する。命題 `prop:cross-nodal-higher-pencil-evaluations` は評価値の因子の局所化で重み四の正規化36場合と重み五の分裂二次型を全排除する。


### v0.511 節点値非零型の行列式重み二

二重根型・三根族・分裂二次型の重み二を全排除した。重み零の矢を正規化し、Schur 性が課す階数一のブロックと正方ブロックを検査する。二次行列式を三点で評価し、非零評価の開集合をすべて調べる。分裂二次型の最後のチャートでは次数二の自己準同型方程式の二次小行列式が共通因子を持つ。共通因子を可逆化し、接合の圧縮階数条件と評価の局所化を合わせて排除する。重み三・四の残余は未判定。

### v0.512 節点値非零の分裂二次型の重み三

次数二の正方な自己準同型方程式と三次行列式の四点評価を組み合わせ、三チャートを排除した。別の五チャートは必要階数の小行列式の全消滅または共通因子の局所化で排除した。8配置・28階数列・41正規化チャートが残る。

### v0.513 節点値非零型の重み四

項数四以下の圧縮接合条件、自己準同型方程式、四次行列式の五点評価で、二重根型・三根族の各一つと分裂二次型の六チャートを追加排除した。残りは各11配置・20階数列・23チャートと、分裂二次型の13配置・28階数列・33チャート。

### v0.514 節点値非零の分裂二次型の重み四

次数−2の圧縮接合ブロックで階数四を要求するチャートを、全四次小行列式の消滅で排除した。13配置・27階数列・32チャートとなる。行列式評価は源とずらした標的の累積次元が一致する箇所で分割する。

### v0.515 節点値非零型の重み四

圧縮接合小行列式を逐次簡約して加え、三型で合計四チャートを追加排除した。残りは配置・階数列・チャートの順に二重根型 (10,18,21)、三根族 (11,19,22)、分裂二次型 (12,26,31)。

### v0.516 節点値非零の三根族の重み四

圧縮接合階数上限と行列式の五点評価で、最後の一チャートしか持たない配置を排除した。五つの局所化すべてで射影微分の必要階数が不足する。残りは10配置・18階数列・21正規化チャート。

### v0.517 節点値非零型の重み三

二重根型と三根族の各二チャートでは、圧縮した核と余核に射影した次数一の微分の階数が四評価すべてで零となる。分裂二次型では項数八以下の圧縮接合条件と四点評価で別の二チャートを除き、次数−1の圧縮接合ブロックの階数下限からさらに一チャートを除いた。残りはそれぞれ (8,21,30) と (8,26,38)。

### v0.518 節点値非零型の重み三

項数八以下の圧縮接合小行列式と四点評価で二重根型・三根族の各二チャートを除いた。分裂二次型の二チャートは次数−3の圧縮接合ブロックの階数二から共通因子を可逆化し、四点評価で排除した。残りは各 (8,20,28) と分裂二次型 (8,25,36)。

### v0.519 節点値非零の分裂二次型の重み三

圧縮微分の次数一・二と四点評価により六チャートを追加排除した。次数二を使う三チャートの最後の評価では射影支持で排除される。残りは8配置・22階数列・30チャート。

### v0.520 節点値非零の分裂二次型の重み三

圧縮微分で二チャート、接合小行列式と自己準同型方程式の共通因子の局所化を加えて三チャートを排除した。残りは7配置・17階数列・25チャート。

### v0.521 節点値非零型の重み三・四

重み三では次数一の自己準同型方程式の七次小行列式と次数−3の圧縮微分で二重根型の二チャート、三根族の三チャートを除いた。残りは (8,19,26) と (8,18,25)。重み四の分裂二次型では次数二の圧縮微分で四チャートを除き、(11,23,27) となった。

### v0.522 節点値非零の分裂二次型の重み四

一配置の五チャートを、次数二の圧縮微分と次数零の自己準同型方程式の七次小行列式で全排除した。残りは10配置・18階数列・22チャート。

### v0.523 節点値非零の分裂二次型の重み四

評価開集合で接合行列を簡約し直して定数ピボットを除くと、次数−1または零に追加の階数零条件が得られる。次数二の圧縮微分と合わせて二配置の最後のチャートを排除し、8配置・16階数列・20チャートとなった。

### v0.524 節点値非零の分裂二次型の重み三・四

項数六以下の圧縮接合条件、行列式評価、圧縮微分を組み合わせ、重み三の一チャートと重み四の五チャートを除いた。残りはそれぞれ (7,17,24) と (7,11,15)。

### v0.525 節点値非零型の重み三・四

次数−2の上限階数二が次数−1の三列の階数を二以下に抑え、重み四の分裂二次型一チャートを排除する。評価後の接合再圧縮により分裂二次型の重み三の二チャートと二重根型と三根族の重み四の各一チャートも排除した。

### v0.526 節点値非零型の重み四

二重根型と三根族で接合階数列 (0,6,6,5,1) の各一チャートを、次数一の圧縮微分で排除した。三根族の四評価では局所接合条件を再圧縮して加える。残りは各 (9,16,19)。

### v0.527 一座標を除いた接合行列の圧縮

座標を一つ除いた行列も定数ピボットで圧縮すると、高階数のブロックで射影支持をさらに制限できる。重み四の二重根型・三根族の一配置と、重み三の分裂二次型の一チャートを排除した。

### v0.528 座標集合への核の射影

座標集合への射影次元は、除いた座標数から元の階数を引き、残した行列の階数を加えて求める。左右の射影次元の積で微分の像を抑える。分裂二次型の重み三を6配置・14階数列・20チャートに絞った。

v0.529 の命題 `prop:cross-nodal-joint-derivatives` では、同じ検査で四チャートを排除し、圧縮微分も組み合わせて四チャートを排除した。分裂二次型の重み三は4配置・9階数列・12チャートが残る。

v0.530 の命題 `prop:cross-nodal-split-cubic-weight-one-derivative` は、三次行列式の四評価で重み一の圧縮接合微分の消滅と、別チャートの射影微分の階数不足を確認し、各一チャートを排除する。残りは4配置・7階数列・10チャート。

v0.531 の命題 `prop:cross-nodal-split-cubic-two-middle-profiles` では、同じ四評価の微分階数検査を別配置の二つの接合階数列に適用して全排除した。残りは4配置・5階数列・8チャート。

v0.532 の命題 `prop:cross-nodal-split-cubic-full-derivative` は、全圧縮小行列式を課すことで一チャートを排除する。同じ接合階数列では零重みブロック階数 $(1,2)$ が残る。全体は4配置・5階数列・7チャート。

v0.533 の命題 `prop:cross-nodal-split-cubic-interval-cover` は、可逆な行列式評価で零重み矢と評価した重み一の矢を道型の偶数区間に同時正規化する。六チャートの全48正規形を排除し、重み三の分裂二次型は接合階数列 $(3,6,6,3,0)$、零重み階数 $(1,2)$ の一チャートが残る。

v0.534 の命題 `prop:cross-nodal-split-cubic-empty` は、その最後のチャートの評価正規形で接合微分の二次・四次小行列式まで検査し、分裂二次型の重み三を全排除する。残る節点値非零型では、同じ同時正規化を分裂二次型の重み四にも適用できる。

v0.535 の命題 `prop:cross-nodal-split-quartic-interval-empty` は、四次行列式の五評価の区間正規形で残り十四チャートの全80場合を排除する。これで節点値非零の分裂二次型の非零行列式枝を覆った。

v0.536 の命題 `prop:cross-nodal-double-quartic-interval` は、零重み矢を $v$ の係数に替えて同じ区間正規化を適用し、二重根型の重み四の十八チャートから十七を排除する。残余は接合階数列 $(0,10,7,1)$、零重みブロック階数 $(2)$。

v0.537 では二重根型の最後のチャートを一成分の二つの根で分けて排除し、重み四を全排除した。同じ重みの三根族はパラメータを変数に保つ区間正規化で十五チャートを排除し、三配置・三階数列・三チャートに絞った。

v0.538 では、二重根型と三根族の重み三に区間正規化を適用し、20チャートと19チャートをそれぞれ排除した。残る三配置・四階数列・六チャートは両型で一致する。

v0.539 では三根族の重み四の二チャートを $\lambda(\lambda-1)$ の可逆化後に排除した。残りは接合階数列 $(0,10,7,1)$、零重みブロック階数 $(2)$ の一チャート。

v0.540 は二重根型の重み三の三チャートを、区間正規形の自己準同型の階数条件を併用して排除した。残りは二配置・二階数列・三チャート。

v0.541 は三根族の重み四の最後のチャートで、第二行列式が $v(w^2-u^2)(w^2-4u^2)$ の非零定数倍に限られることを示す。この形が非零となる $(u,v,w)=(1,1,3)$ の区間正規形も排除し、三根族の重み四を覆った。

v0.542 は重み三の階数列 $(0,5,9,4,0)$、零重み階数 $(1,2)$ を両型で排除する。既知の行列式評価の消滅を別の区間正規形の接合イデアルに加える方法を用いた。二重根型に二チャート、三根族に五チャートが残る。

v0.543 は重み三の階数列 $(1,6,8,3)$ に残る二重根型の二チャートと三根族の一チャート、および三根族の階数列 $(1,8,7,2)$ の一チャートを、
接合イデアルの可約な基底要素で分岐して排除する。節点値非零の二重根型の非零行列式枝を覆い、
三根族の重み三には三配置・三階数列・三チャートが残る。

v0.544 は三根族のパラメータ反転 $\lambda\mapsto1/\lambda$ により、両軸と一つの非軸評価の消滅から四つ目の根を得る。二チャートを排除し、重み三は接合階数列 $(1,6,8,3)$、零重み階数 $(1,1)$ の一チャートが残る。

v0.545 は最後の三根族の重み三チャートで、区間正規化を保つ相似変換を上端二次ブロックに施して相似標準形を得た。両軸の消滅から各区間正規形を五場合に分けて排除した。これで節点値非零三型・族の非零第二行列式の枝をすべて覆った。
