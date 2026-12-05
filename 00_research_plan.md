# nc-v5：現行研究方針

2026-12-05 / v0.6。正本：このリポジトリの `main`。

## 1. 最優先目標

**AS-regular Z-algebra によって非可換 quintic del Pezzo 3-fold を定義し、分類する。**
標準型の乗法・同型、族・退化・成分を扱い、最後に標識を忘れた圏の分類へ進む。
標識は `E=(O(-1),U,Q^*,O)`、`E_(i+4)=E_i(2H)`。
同じ数値型の二次Koszul AS代数のgroupoid `A_5` を定め、左右noetherianな部分の
`qgr A` と標準tailsを非可換三様体とする。Euler degree40だけによる一般のminifoldとの同値は認識問題として残す。

**現在の優先経路は、quintic del Pezzo曲面からambient三様体を構成することである。**
固定した滑らかな `S⊂V5` に対して、Sを保つPoisson構造の制限が六次元の同型であることを証明した。
対数Lie algebroidのformalityを使い、Sの任意の標識付き形式的微分量子化を、
ambientな形式量子化の可逆両側イデアルによる商として実現する。
その逆イデアルを偏極とする切断環では、正則な中心的な次数一の元による商も全次数で構成した。
これにより切断を持つGrassmann型の構成を進める。全分類の既存成果は保持し、
一般第一netの有限認識と全成分分類は未解決の目標として残す。
形式的Cartier対の存在と、有限な乗法表示・複素繊維への代数化を区別することが方針の要点である。

**到達基準：** 構成データによる全対象の存在・AS性の必要十分条件、同型対応、成分と境界、分類の完全性を証明する。
現在は古典点の全次数形式分類、古典点を通る二つの実際の代数的成分、
両成分の非常に一般の複素点における左右noetherian AS代数の存在を得た。
小さい成分はJordanian開軌道の閉包で、大きい成分の一般軌道の余次元は8である。
任意の第一関係に対するAS completionは剛性を持ち、同型類は有限個である。
古典・非零Jordanianの両第一関係では、同変性を仮定せず全AS completionを各一同型類に分類し、
Schur性・相対剛性の階数49/26、または末端Serre複体の階数1/24/26を必要十分条件とした。
第一関係の量子化直線上では、基底変換を残したrigid Schur locusは `A1×PGL5` である。
一定階数4の第一netは、交代性を仮定せず古典型と認識できる。
Jordanian成分の半安定部分は古典・非零Jordanianの二軌道に分類済み。
閉flattening階数上界locusと古典テンソルのaffine GIT fiberとの交わりでは、
全複素点の左右noetherian AS性を証明し、
その中にJordanian成分外の点も存在する。一方、有限不変式生成元の実際の列挙は未了である。
Grassmann型Poissonデータは既知のWronski写像によりF10上の次数42の有限自由被覆で扱えるが、
これを実際の量子化モジュライや古典GIT fiberと同一視していない。
次の核心は、曲面とnormalな切断を保持した有限乗法データの構成・代数化である。
一般の第一関係での有限AS/noetherian認識、有限completionの選別、
不安定境界と古典点を通らない成分の分類も残り、元の全分類目標は未達である。

## 2. 現在の到達点と証明の状態

| 内容 | 状態・証明の所在 |
| --- | --- |
| 曲面の古典ambient拡大 | `prop:classical-surface-ambient`。固定したPlücker表示の双対切断は横断的五点。滑らかな拡大の空間はP3から五超平面を除いた開集合。抽象pairのS5商という同定は主張しない。 |
| 固定した滑らかな切断のPoisson拡張 | `thm:surface-poisson-restriction`。`H0(∧²T_X(-log S)) → H0(-K_S)` は六次元の同型で全元がPoisson、互いのSchouten括弧も零。制限の核はlog留数列から消滅。接するJacobi locusはschemeとしてA6、射影化はGr(2,7)内のP5。非零Jordanian型は滑らかなPoisson超平面を持たない。 |
| 任意の形式的曲面量子化のambient実現 | `thm:surface-formal-ambient`。標識付き微分量子化の同値類を対象とし、Calaque–Halboutの対数Lie algebroid formalityとH²(O_X)=0により実際の層の対を構成。六変数普遍族と形式逆写像により任意の形式変形を商として得る。イデアルは可逆両側、局所生成元は正則normal。各Artin商のambient圏は標準AS型。量子化の一意性・非形式的全対象の実現は主張しない。 |
| 形式的な次数付きcentral拡大 | `thm:surface-formal-central-extension`, `cor:surface-section-ring-hilbert`, `cor:surface-section-ring-qgr`。P=J^{-1}の切断環Cと曲面への制限Qの切断環Dは各次数で有限自由、包含J→Aから正則な中心的な次数一の元zを得てC/(z)=D。次数零はH0(J)=H1(J)=0を別に使用。次数一生成、自由階数7/6、古典Hilbert級数を保持し、完備Noetherian局所基底上の左右noetherian性と各Artin商のqgrによるcoh再構成を証明。偏極とquantum Serreの一致や有限型への代数化は未証明。 |
| 切断環の半古典的central pencil | `prop:surface-homogeneous-poisson`。modular接続の平方根によりR(X,H)へ次数零Poisson括弧を持ち上げ、s0,s1を同時にcentralにする。一般構成は既知、具体的central性は直接証明。二つの量子中心元の同時持上げは未証明。 |
| 古典helixはfull very strong、Koszul・AS型 `(4,4)`・左右noetherian、`qgr A^cl ≃ coh V5` | 既知定理の適用。`sec:helix`。生成数 `(5,3,5,7)`、関係数 `(5,10,5,10)`、Euler degree40は `sec:numerics`。 |
| 古典四重テンソル `w=((f0,f1)_1,(f2,f3)_3)_4` | `thm:classical-tensor`。SL2不変rank5 channelで同定。係数・階数・overlapを厳密検算。 |
| Artin近傍でrank条件と相対AS変形の同値 | `thm:formal-rank-as`。exact rank→有限自由Frobenius商→二次性→各内部次数のbar複体→flat/Koszul/相対AS。左右noetherianは有限m進filtration。非体上の絶対大域次元4は主張しない。 |
| Traceと自然同型を含めた形式groupoid比較 | `thm:formal-tensor-equivalence`。`[Dhat/(G1/K1)] ≃ Def_lin(A^cl)`、`K1≃(1+m)^3`。strict代数同型のgroupoidは別。DDLにより39次元thread・Qcohの変形とも同値。 |
| 古典点の全次数形式分類 | `thm:formal-poisson-classification`。既知の大域formalityを適用し `Def ≃ [Jacobi_hat/exp(m sl2)]`。特殊繊維を固定した可換局所Artin基底、圏同値の自然同型類が射。選択に依存する同値。 |
| 明示的な形式分類方程式 | `prop:obstruction-transvectants`, `cor:explicit-formal-model`。`F10⊕F6⊕F2` の21変数に `F12⊕F8⊕F0` の23二次式。Schur障害とPlücker射影の全係数を有理数で照合。実際のtensorへの全次数座標変換は未明示。 |
| 非被約miniversal base | `cor:formal-hull-nonreduced`, `cor:formal-components`。二次nilradical7、被約形式成分は次元11のGrassmann錐と次元2のconic錐。gauge後もArtin冪零情報は必要。universal baseとはしない。 |
| Jacobi idealの全radicalと射影スキーム | `thm:projective-jacobi-reduced`, `thm:jacobi-full-radical`。射影化は滑らかな `Gr(2,7)` とconicの非交和。全radicalの最小生成元は二次30個・三次3個で、四次以上の最小生成元はない。 |
| 二成分の交差と頂点のnilradicalの完全決定 | `prop:jacobi-cones-intersection`, `thm:jacobi-nilradical-complete`, `cor:jacobi-primary-decomposition`。被約錐の交差は長さ4。nilradicalのHilbert級数は `7t²+105t³+265t⁴+8t⁵`、全長385、`N³=0≠N²`。primary分解は `I=JG∩JC∩(I+m⁶)`。有理数上の有限証明書で次数6の消滅を保証。 |
| Jordanian代数的AS族 | `thm:jordanian-as-family`, `thm:jordanian-two-classes`。有限和の積、正の重みfiltrationで全複素fiberのAS/Koszul/左右noetherianを証明。添字付き同型類は古典と非零Jordanianの二つ。第一関係netとその行列式を明示。 |
| 局所基底と代数的曲線上の実際のAS構成 | `thm:local-noetherian-as`, `cor:component-generic-as`, `thm:algebraic-curve-approximation`。Noetherian局所基底上のdegreewise flatness・Koszul性・noetherian性、古典点に接する成分の一般繊維を証明。任意の形式Poisson方向の指定有限jetを代数的曲線で近似できる。 |
| 非常に一般の複素AS対象 | `thm:very-general-as`, `cor:poisson-algebraic-complex`。Rogalskiのstable noetherian定理と可算体への降下を用い、両成分と近似曲線の非常に一般の複素繊維に左右noetherian AS代数を得る。一つのZariski開集合上の全閉点とは主張しない。 |
| 古典点を通る二つの代数的成分 | `prop:classical-formal-product`, `thm:classical-algebraic-components`。四重テンソル空間の被約成分は正確に二つ、次元113と104。小さい成分は非零Jordanianの104次元開軌道の閉包。大きい成分の一般軌道は105次元、余次元8。 |
| 全noetherian型のtailsと標識復元 | `thm:as-tails-tilting`, `cor:marked-as-reconstruction`。既知ELO理論により四tailsはfull strong、Endは有限thread。全Aijの飽和性から標識を保つ圏同値とindexed同型の存在は同値。 |
| Jordanian圏の非古典性と剛性 | `thm:jordanian-hochschild`：非零threadのHH次元 `(1,1,0,4)`。有限複体の収縮と階数により証明。HH2=0とDDL比較からthread・indexed AS・Grothendieck tails圏の形式剛性、tiltingとHH不変性から無標識qgr・導来圏も古典V5と非同値。 |
| 一般Grassmann型の変形と無標識圏 | `prop:generic-grassmann-hh`, `cor:three-derived-types`。非常に一般の複素点でHH次元 `(1,0,8,13)`、miniversal baseは滑らかな8次元形式円板。古典型・Jordanian型の両方と無標識の導来圏・Abel圏が同値でない。 |
| 第一関係の行列式による局所座標 | `prop:net-determinant-coordinate`, `prop:tensor-net-tangent`。net変形75、軌道54、det微分21。tensor一次商から三変数五次式へ同型。一般のdet表現は線束も持つので大域完全不変量とはしない。 |
| 二つのnetによる大域的還元 | `thm:global-pair-classification`。二つの関係空間と七次元overlapから四重テンソルを復元。二netの25×25行列 `Φ=ΣM_i⊗N_i` のrank18と支持条件で有限incidenceを記述。39次元threadはAS対象のindexed同型類の完全不変量。全incidence点のAS性は未証明。 |
| Completionの局所一意性と代数的消去 | `thm:net-completion-elimination`, `cor:jordanian-open-tensor-orbit`。第一netを固定したcompletionは古典・Jordanian両点で形式的に一意。古典の21次元sliceのétale近傍上に23正則関数の表示を得る。Jordanianテンソル点の滑らかさと開軌道次元104を全行列検算。 |
| 全AS completionの剛性と有限性 | `prop:completion-module-rigid`, `thm:fixed-net-finite-completions`。三対象代数Cに対する接合加群Mの自己Ext次元は `(1,0,23)`。固定した第一関係に対するAS completionの同型類は有限個、形式fiberはscalarを除き自明。Noetherian性は不要。 |
| 古典・Jordanian第一関係の全AS completion | `prop:classical-rigid-schur-completion`, `thm:jordanian-net-unique-completion`。通常のSchur性と相対剛性を持つ全rank18 completionは各一軌道。同変性・Noetherian性・既知族への特殊化は仮定しない。AS completionはこれらに含まれ、唯一の既知モデルは左右noetherianである。 |
| 二つの第一関係上の有限認識と族 | `lem:completion-finite-gates`, `cor:jordanian-completion-line`, `cor:two-net-finite-serre-recognition`。Schur/相対接空間の階数49/26、末端複体1→25→50→49の階数1/24/26、U1、AS性が同値。第一関係の量子化直線上のrigid Schur locusはschemeとしてA1×PGL5。一般第一関係への十分性の拡張は未証明。 |
| 一定階数4のnetと古典型の有限認識 | `prop:constant-rank-four-net`, `cor:classical-net-finite-recognition`。任意の5×5一次netがP2全体で階数4なら古典と同値。detの21係数が零かつ四次minor係数行列15×25がrank15という有限条件と同値。行列の分類自体は既知文献に含まれ、本稿では必要な場合を自己完結に証明。 |
| Jordanian境界の半安定部分 | `thm:jordanian-sl-two-orbits`, `thm:jordanian-semistable-boundary`。特殊線型群の103次元閉包はJordanian103次元軌道と古典101次元閉軌道の二つだけ。横断曲面は正規conic錐。GL閉包の半安定部分も古典・非零Jordanianの二種類で、全点が左右noetherian AS。不安定AS境界の有無は未解決。 |
| 行列式とBezoutianの正確な比較 | `prop:determinant-bezout-transform`, `cor:determinant-integrability-test`。det微分は非零scalarを除き `(1−ΔL/24)B`。三既約成分の倍率は `(1,1/4,−1/6)`。逆補正後のbivectorの階数2からGrassmann方向とpencilを復元する。これは古典点の一次方向の認識で、大域構成ではない。 |
| AS条件の正確なSerre認識 | `thm:v5-as-serre-recognition`。標準AS性は39次元threadの3-representation-infiniteness、78次元higher zigzag代数のKoszul性、4-preprojective代数のbimodule4-CY性と同値。Noetherian性は別。 |
| 有限行列による可算個の開条件 | `prop:first-serre-rank-test`, `prop:as-countable-open-tests`。AS locusはinverse Serre複体の反復から作る減少開集合列U_mの共通部分。第一段の項次元は `(179,1608,3230,2898)`、階数条件は `(179,1429,1801)`。有限段階での安定化は未証明。 |
| 古典GIT fiberによる全複素点の正則性 | `prop:classical-orbit-generization-as`, `cor:classical-git-fiber-as`。閉flattening階数上界locusと古典点のaffine G_s商fiberとの交わりの全複素点は左右noetherian AS。有限個の不変式等式による十分条件の存在を証明したが、生成元は未計算。非定数斉次不変式の次数は105の倍数。 |
| 認識された非Jordanian AS点 | `cor:classical-git-fiber-grassmann`。上記GIT fiberと113次元成分の交わりは古典点で局所次元104以上。一方、Jordanian閉包との交わりは次元103以下なので、古典・Jordanian以外の実際の複素AS点を含む。fiberの正確な次元・成分・全軌道は未決。 |
| 全支持を保つ非AS境界 | `prop:classical-incidence-non-as-boundary`, `prop:bad-boundary-orbit-position`。古典第一関係を保つ34項の境界tensorは全一因子支持と二因子rankを保つが、巡回三次overlapは(7,6,3,5)で二次性を失う。接合加群Endは5次元、全Serre複体のExt次元は(0,72,510,1535)。古典・Jordanian閉包内の不安定な非AS点であり、二次Frobenius条件後の非Koszul反例ではない。 |
| Grassmann方向のWronski有限表示 | `prop:wronski-finite-free`。Grassmann錐→F10は次数42の有限自由写像、自由加群の次数別重複度は(1,10,20,10,1)。既知Wronski幾何の具体化。全Jacobi錐への有限性や実際の量子化分類は主張しない。 |
| 半古典的な不安定方向 | `prop:pencil-stability-wronski`。vanishing sequence(a,b)の和による安定性判定はWronskianと一致。Grassmann錐の被約nullconeは各6次元の三成分で一般型は(1,6),(2,5),(3,4)。固定六重根条件のscheme重複度5/9/5と、一般fiberの各型1/3/2点を区別する。実際の四重tensorのGIT fiberへの同定は未証明。 |
| 二次PBW方針の不可能性 | `prop:no-quadratic-pbw`。隣接矢のどの基底・admissible path orderについても、標準threadとそのFrobenius双対は二次Gröbner基底を持たない。合計5・10の三つ組の内積が7にならないことから証明。高次Gröbner基底や別filtrationは排除しない。 |

一般理論自体は既知。具体的適用・係数表示・Jacobiスキームの構造・AS族と成分・圏の不変量の先行性は未確認。
本文の証明を論理点検し、主要有限行列を有理数で検算した。形式証明器は使用していない。
実際の計算・組版・保存の確認範囲は [再現手順](docs/reproduction.md) に分けて記す。
「非常に一般」は可算個の真の閉部分集合を除いた点を意味し、有限な開条件とは区別する。
成分113・104は古典点を通る実際のテンソル成分であり、形式横断錐の次元11・2や、
大きい成分の一般軌道の余次元8とは異なる数値である。

## 3. 優先順位と次の具体的な着手

### P1：曲面とnormalな切断を保持したambient構成の明示化・代数化

まず `surface_ambient.tex`、`surface_poisson.tex`、`surface_quantization.tex`、`surface_section_ring.tex` を読む。
古典の選択は固定したPlücker表示上のP3から五超平面を除いた空間にあり、
一つの滑らかな `S⊂X` を選ぶとPoisson拡張は一意である。
曲面の標識付き形式変形は六次元形式円板で、対数量子化によるambient拡張は全次数で存在する。
次はこの存在証明から有限threadの乗法とCartierイデアルの作用を同時に取り出す。
既存のelliptic algebraによるdegree5曲面の表示と商の形式分類を照合し、
normalな局所生成元を標識付きAS表示へ移す際に必要なbimoduleデータを明示する。
その後、pairを保つ有限方程式を用意して代数化・有限jet近似を検討する。

通常のformalityの閉埋め込みに関する自然性は仮定しない。
`T_X(-log S)` のenveloping algebraを使ってイデアルの保存を確保し、
商の六次元形式円板への写像が接空間で同型であることを使う。
S5で割らない特殊繊維の標識、層の同値、ASの標識、ambientの選択を区別する。
可逆両側イデアルの逆を偏極に選んだ切断環では中心的な次数一元を得る。
局所関数のnormal性と、この次数付き切断のcentral性は両立する。
半古典的にはpencilの二切断を同時にcentralにできるが、二つの量子中心元の同時持上げは別の問題である。
非零Jordanian方向は滑らかな古典Poisson切断を持たないため、この方法の直接の対象はGrassmann側である。
この一次障害を、任意の非形式的Jordanian対象にあらゆるnc divisorが存在しないという主張へ拡大しない。

### P2：一般第一関係で有限AS/noetherian認識へ進む

古典・非零Jordanian第一関係のfiberでは有限認識が解決した。
`jordanian_completion.tex` の階数49/26、または `serre_obstruction.tex` の
末端複体の階数1/24/26だけで、既知の唯一のAS completionと判定できる。
一般の第一関係では、まずこの小さい必要条件を用いて候補を絞り、
`sec:as-recognition` の全inverse Serre反復 `F^mB` の次数零への集中を調べる。
対応する78次元代数は `Triv4(B!)`、折り畳んだ代数は `Π4(B)` である。
数値型の正のrankベクトル `(1,2,3,1)` は3-representation-finiteを排除するが、
3-hereditaryも全反復条件なので、Euler行列だけでは代用できない。
`check_serre_recognition.py` と `check_serre_obstruction.py` を入力として
第二段以降のU_mを構成し、小さい条件がどの範囲で完全性を伝播させるかを調べる。
一般RでSchur・剛性やU1が十分か、可算開条件が有限段で安定するかは未解決。

古典GIT fiber内の全複素点については、flatteningの階数上界と有限不変式の等式から
左右noetherian AS性が従う。ただし不変式環の生成元は実際には求めておらず、
非定数斉次不変式の次数は105の倍数である。
具体的な一径数群で古典点へ退化するtensorを構成する方法と、
必要な不変式の部分系を求める方法を比較する。
これは十分条件の明示化であり、全AS locusの必要十分条件との同一視はしない。

二次Gröbner/PBW表示はこの数値型で不可能なので候補から外す。
Serre複体、三次以上のGröbner基底、古典代数を随伴次数付きに持つfiltration、
幾何学的復元を使う。左右noetherian性は一般にはΠ4(B)の別条件として保つ。

### P3：第一netの型、不安定境界、八次元の幾何

固定第一関係の全AS completionは有限個であり、古典・Jordanianは各一個と解決した。
`net_geometry.tex` のdet恒等零・四次minorのrank15という有限判定で古典第一netを先に除く。
非古典netはdetが非零であるか、det恒等零でもP2のどこかでrank≤3に落ちる。
残る三対象代数Cのrigid brickを列挙し、AS性とNoetherian性を選別する。

Jordanian閉包の半安定部分は二軌道に分類済み。
不安定部分には全支持を持つ非AS境界を明示したが、この例は二次性を失うため、
二次Frobenius条件を保つ不安定境界、特にAS点の有無は残る。
新しいAS境界があれば第一関係は古典型でもJordanian型でもない。
34項の境界入力と `check_serre_obstruction.py` を基準に、
巡回二次性と末端Serre条件を保つ退化を探索する。

大きい成分では、第一netの平面五次曲線とcokernel線束を保持する。
古典GIT fiberにはJordanian成分外の実際のAS点が存在するが、
そのfiberの正確な次元・成分数・全軌道は未決である。
`determinant_geometry.tex` の逆補正からGrassmann pencilを取り出し、
`wronski_geometry.tex` の次数42の有限自由表示を半古典的な候補列挙に使う。
六重根の一般Wronskianの三型・計六点とscheme長、被約nullconeの三成分を
不安定なPoisson方向の探索範囲とする。
この半古典的nullconeを実際のG_s商fiberと同定するには別の同変比較・代数化が必要である。
pencilから関係式を出す一様な明示構成、指定した全形式級数の代数化、
全特殊繊維のAS性、point module schemeとの同定は引き続き未解決である。

### P4：古典点を含まない成分と無標識圏の全同値関係

古典点を通る二成分だけでは全AS locusを尽くすと証明していない。
有限incidence内の他成分を探索し、そのgenericなAS/noetherian性を検証する。
古典・非零Jordanian・非常に一般のGrassmann型の三者はHHによって導来非同値と分かったが、
大きい成分内の異なるパラメーター間の無標識Abel圏・導来圏の同値は未分類である。
indexed同型、trace、Zhang twist、thread/helix mutation、Abel圏同値、導来同値を区別して比較する。
Euler degree40から標準AS表示を認識する内在的問題も残す。

### P5：先行性と公表価値の確定

Loginov–Orlov `arXiv:2609.39766` の一次本文は未確認。
degree40の具体的な構成・分類の範囲を照合する。abstractは証明の入力にしない。
既知formalityの適用による形式分類自体、三つのtransvectant表示、Jacobiスキームのradicalと頂点の冪零構造、
実際のAS成分・一般Grassmann型のHH、Jordanian半安定境界、全completionの有限性、
古典・Jordanianの全fiberと量子化直線、det/Bezout補正、有限Serre認識と古典GIT fiberの
正則性、二netの復元と消去の先行性を調べ、公表の中心を確定する。
一定階数netの分類とWronski写像の有限性・次数・重根のSchubert幾何は既知結果として扱い、
本研究のAS認識への適用と区別する。
曲面からの一意的Poisson拡張と対数formalityによる形式ambient定理の先行性も確認する。
XieのGrassmann表示、Calaque–Halboutの量子化定理、RSS/Rainsのelliptic algebraは一次本文を照合した。
一般理論の適用と新しい具体的帰結を区別し、degree1–3のaffine del Pezzoの中央元商を
degree5曲面から指数二のFano三様体への拡大定理として引用しない。

## 4. 正本と他研究との関係

- [主原稿](papers/nc-v5.tex)：日本語LuaLaTeX、本文を `papers/sections/` に分割、著者欄空白。
- [研究ノート](notes/research_notes.md)：論文外の着想・障害・具体的再開手順。
- 曲面からの構成：[古典ambient](papers/sections/surface_ambient.tex)、[Poisson制限](papers/sections/surface_poisson.tex)、[形式量子化とCartier対](papers/sections/surface_quantization.tex)、[中心的な次数付き拡大](papers/sections/surface_section_ring.tex)。
- 有限認識の本文：[固定第一関係](papers/sections/jordanian_completion.tex)、[一定階数net](papers/sections/net_geometry.tex)、[Serre判定・GIT fiber・非AS境界](papers/sections/serre_obstruction.tex)。半古典的な有限データは [Wronski幾何](papers/sections/wronski_geometry.tex)。
- [文献確認](notes/literature.md)、[formalityの出典](notes/formality_sources.md)、[BibTeX](papers/references.bib)：定理・仮定・確認範囲。
- [再現手順](docs/reproduction.md)、`scripts/`：外部データなしで主要有限計算を生成。二net、古典・Jordanianのcompletionと相対逆twist、一定階数net、det/Bezout・Wronski比較、第一Serre反復と非AS境界、Jacobiのradicalと全nilradicalの証明書を含む。各スクリプトの役割と限界は再現手順の表を参照する。
- 全体入口は [research-hub](https://github.com/uedakazushi/research-hub)。この研究の保存後に要約を更新する。
- `nc-mukai-umemura` はdegree22、`nc-p3` はdegree64の別の型。方法は比較できるが、他repoの未公表定理を現行証明の入力にしない。次数1・2の `nc-del-pezzo`、次数3・4の研究とは対象・正本を分ける。

## 5. 一般研究原則・保存許可（研究固有の計画とは別）

1. 数学的重要性、新規性、理解、応用、正確性、実現可能性から研究価値を高める。重要な方針変更では、現在の理由と元の目標の解決・未解決部分を簡潔に明記する。
2. 証明済み、追加仮定付き、証明未完成、予想、計算的観察を区別し、仮定・依存・証明箇所を示す。既知結果と本研究の帰結を区別し、未確認の新規性を主張しない。
3. 主要主張は一次文献に遡り、Introductionで既存結果との差を説明する。誤りは依存する本文・要約・方針・hubまで訂正する。
4. 原稿は別指定がなければ日本語 LuaLaTeX。主原稿は本文のある `papers/nc-v5.tex`。独立稿が必要になれば役割を明記し、本文を複製しない。
5. 方針・ノート・論文を中心に、mainの現行資料だけで再開可能にする。ノートは日誌にせず、着想・補題・例・反例・障害・再取得困難な入力を整理する。
6. 日付・版・記法・参照を揃え、必要なソース・証明書・入力・再現手順を残す。旧ZIP、旧原稿、ログ、キャッシュ、大量の再生成可能出力を蓄積しない。有効な証明や必要な検証資産を軽量化だけの理由で削除しない。
7. **追加の承諾を求めず通常コミットとmainへのpushを行う。** 長時間作業は15〜30分を目安に保存する。他者の変更を保持し、force pushとGitHub Actionsの追加・起動はしない。
8. GitHub管理中は定常的なLibrary二重保存・ZIP作成をしない。push不可時の緊急保存または明示依頼にLibraryを使う。既存Libraryファイルは明示指示なしに削除しない。指定公開範囲を維持する。
9. PDF・SyncTeX・中間生成物はGit追跡しない。research-hubのテンプレートとビルド設定を用い、改名時はinput・文献・root・README・方針・エディタ設定を整合させる。
10. 区切りでは対象repoの現行資料を先に保存し、その確認結果からresearch-hubの概要・確実性・核心・次の一手・依存・再開先・確認日を更新する。他研究の記述と並行変更を保持する。
11. 生成、論理点検、計算、形式証明、組版、GitHub反映、hub更新の状態を別々に報告する。未実行・制約を正確に記す。共同編集権限は再開時に確認し、著者合意は推測しない。
