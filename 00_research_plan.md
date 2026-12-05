# nc-v5：完全分類の研究方針

2026-12-05 / v0.12。正本は本リポジトリの `main`。この文書を最初に読み、[AGENTS.md](AGENTS.md)、必要な本文・ノートへ進む。

## 1. 最優先目標と完了条件

**標準 V5 型 AS-regular Z-algebra の完全分類を最優先とする。**
標識は `(O(-1),U,Q^*,O)`、隣接生成数は `(5,3,5,7)`、二次関係数は `(5,10,5,10)`。
まず添字と標準 helix を保つ代数の同型類を分類し、左右 Noetherian な対象を特定する。
その後に標識を忘れた Abel 圏・導来圏の同値を扱う。
分類対象の正確な定義は主稿 `def:as-v5`、三様体の定義は `def:nc-v5`。
Euler degree 40 だけを仮定した全 minifold の分類とは区別する。

完了には、(i) 全対象を尽くす構成データ、(ii) AS 性と左右 Noetherian 性の必要十分条件、
(iii) 同型の必要十分条件、(iv) 全成分と退化境界の被覆、の四点を証明する。
古典点の形式分類、一般点の存在、有限個の必要条件の一致だけでは完了としない。
**現在、完全分類は未達である。**

## 2. 最短経路の判断

主軸は **二次性からのnetの制約 → 第一netの残余層 → 有限個の両方向rigid completion → 全次数AS認識 → 軌道分類** とする。
二netの有限 incidence は既に全AS対象を捉え、39次元threadが添字付き同型類を決める。
従って未知の対象を取りこぼさず、余分なambient・divisor・量子化の選択を導入せずに進められる。
全巡回の二次Frobenius条件を満たす非Koszulな有理数例を構成したため、
二次性だけを十分条件にする経路は閉じた。両方向の剛性を必須の選別にし、
その後の四次分配条件・上三角Serre条件・全反復の順に認識を進める。
線型核層では第一net自体の分類を終えたため、商と拡大の分類を繰り返さず、
得られた43型・3つの一変数族・1つの二変数族の全completionを調べる。
scalar商2型と交差商の(1,2)五型は全排除済みであり、まず残る(1,2)の一型を閉じる。
滑らかなconic商は、第二行列式が恒等零または非被約となる枝へ限定できたため、
被約五次曲線の一般点を探索せず、この退化条件に沿って候補を覆う。
rank18・両Schur・全支持を満たす非AS例も得たので、両方向剛性を省く排除は期待しない。

曲面からのambient構成は有効な補助構成として維持する。
固定した滑らかな切断へのPoisson制限同型、形式Cartier対、中心商の成果は本文に保持する。
ただし全AS対象がそのような切断を持つという必要性は未証明で、非零Jordanian方向は滑らかな古典Poisson切断を持たない。
さらに非形式的代数化とquantum Serre偏極の比較も要する。
このため、曲面拡張の明示化を全分類より先に完遂する方針は採らない。
全対象の被覆や一般のAS認識を実際に短縮すると分かった段階で補助構成を主軸へ戻す。

| 経路 | 既に保証された範囲 | 残る核心・役割 |
| --- | --- | --- |
| 第一netと有限completion | 全AS対象、有限候補の族、添字付き同型の還元 | **主軸。** 候補被覆の具体化、全次数AS性、Noetherian性、全軌道。 |
| 古典点の形式Jacobi分類 | 古典点の全次数・非被約変形、二つの局所成分 | 実際の大域成分と境界を調べる局所モデル。古典点を通らない成分は別に扱う。 |
| 古典GIT fiber | Jacobi nullconeの代数的付随束。四成分と全indexed同型類を決定 | 九つのGrassmann標準形族と古典・Jordanianの二点。このfiberを尽くすが全AS locusとの一致は未証明。 |
| 曲面からのambient構成 | 標識付き形式的微分量子化のCartier拡張・中心商 | Grassmann側の構成を支える補助経路。全分類の必要性・代数化は別問題。 |
| 二次PBW表示 | 標準矢基底とpath orderの範囲では不存在を証明済み | この形の単語還元を有限認識の主経路にしない。 |

### Cloud Codex での実行戦略（完全分類を最優先）

Cloud Codex を主たる実行環境とし、各タスクは最新 main の本方針から自律的に研究を再開する。個別計算だけに偏らず、以下の三方向を並行して検討し、最短経路に実質的な進展があれば方針を更新する。

- **即時の決着：** P1 の最後の (1,2) 型を六 chart・24 表示の全境界まで覆う。不存在または全 completion の明示的分類を目標とする。途中で得た共通の剛性補題を (1,3)・(2,2) へ適用する。
- **構造的短縮：** P2 の四次分配・上三角 Serre 条件、第一反復から全反復への伝播、左右 Noetherian 性を一般に研究する。成立しない含意は厳密な反例で切り分ける。有限候補数から一様停止を推論しない。
- **大域的な被覆と存在：** 非零 determinant の純層、特異・非被約支持、GIT 閉軌道代表の AS 性を扱い、大きな連続族の概念的認識を探す。Grassmann 型の明示的な関係式と AS 証明、古典点を通らない成分の有無は、全分類を短縮する範囲で優先する。

研究の各区切りで、全対象を尽くす理由・必要十分性・同型・全境界の四つの完了条件に照らして進展を判断する。既存の公表価値のある成果を維持する。計画だけで終えず証明または再現可能な実質的進展を残し、失敗した方法は本質的な障害のみをノートに統合する。自律実行の保存・停止・検証規則は AGENTS.md に従う。

## 3. 現在の確定した入口

詳細な証明・係数・検証資産をこの方針に重複させず、以下を参照する。

| 結果 | 証明と状態 |
| --- | --- |
| 二netによる大域復元 | `thm:global-pair-classification`。25×25行列Φのrank18、支持条件から四重tensorを復元。全AS同型類を捉えるが全incidence点のAS性は主張しない。 |
| 固定第一netの有限候補と全体の候補空間 | `thm:universal-finite-candidates`。rigid Schur locusのPGL5商 C→Gr(5,15) は有限型・準分離・準有限・非分岐。全AS対象を含む。 |
| 全候補点の23方程式と候補数の一様有限性 | `prop:all-candidates-twenty-three-equations`、`cor:candidate-finite-etale-strata`。50次元net chartのétale近傍で23正則関数。被約基底の有限層別化後は有限étale。層・次数・上界の実際の列挙は未了。候補空間の被約性や大域有限性を意味しない。 |
| 第一netの幾何データ | `prop:determinantal-acyclic-sheaf`。det≠0全域はP2上の純1次元acyclic層、χ(F(t))=5tで記述。smooth quinticではPic^5(C)\Theta。Beauvilleの既知対応の適用。 |
| 二次性からの両brick・半安定性 | `prop:quadratic-frobenius-two-bricks`、`lem:five-five-brick-semistable`。二次Frobenius locus全体で両netのEnd=C。次元(5,5)のEuler形式から縮小部分空間を排除。arrow群も含む半安定性とは区別。 |
| det=0境界の排除と残る五型 | `cor:first-net-generic-rank-at-least-four`、`cor:first-net-five-kernel-types`。Atkinson–Lloyd/Atkinsonの分類を適用して一般rank≤3を排除し、直和分解により(1,1)も排除。残る核次数は `(1,2),(2,1),(1,3),(3,1),(2,2)`。線型右核は3+2 blockとなりhはquotient conicを割る。 |
| 線型原始右核を持つ全Schur第一net | `thm:linear-kernel-first-net-classification`。商五型、Ext次元6と全群作用から43型・3つの一変数族・1つの二変数族に全分類。Jordan8、分裂10、非分裂二直線18＋2族、smooth conicは二元五次式。重複根も含む五点divisorがrank-drop schemeとなる。AS補完の分類とは区別する。 |
| scalar商を持つ線型核型の全排除 | `prop:scalar-quotient-two-orbits`、`thm:scalar-quotient-no-rigid-completion`。Q=ell I2のSchur拡大は基点なし・共通一次因子付きの二軌道で、両軌道ともrigid Schur/AS completionを持たない。後者は追加導分v∂uで第二detを零へ限定し、前者の原始核分類に戻して全排除。 |
| 交差商の五型の全排除と残余候補 | `thm:cross-five-no-rigid-completion`、`cor:linear-kernel-as-candidate-list`。非分裂二直線商の(1,2)六型のうち五型にはrigid Schur/AS completionがない。線型核候補は36型・3一変数族・1二変数族、(1,2)は `(0,uw(w−u))` 一型だけ。 |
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
今回の証明点検・計算・組版の範囲は [再現手順](docs/reproduction.md) に明記する。
原稿にある全証明を今回すべて独立に検証したとはしない。形式証明器は使用していない。

## 4. 次の課題と具体的な着手順

### P1：候補被覆を実際に決める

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
非分裂二直線商 `Q2=[[u,w],[0,v]]` の(1,2)六型のうち五型は全排除した。
最初に残る `(f,g)=(0,uw(w−u))` の全completionを決める。
`thm:cross-six-no-singular-completion` と `thm:cross-last-invertible-u-exclusion` により、
detN=0とN_u可逆は全排除済み。**detN≠0かつN_u非可逆**だけを残余として扱う。
その矢安定化から第二側には `v∂v` と `w∂v` が持ち上がる。
二係数の一般の和をIに正規化して重み付き表示を使う。N_u自体の可逆性を仮定しない。
具体的には `N_u+cN_w`、c=1,…,6の六chartと、Bの24個の斉次Jordan表示で全残余を覆う。
`check_cross_quotient_nonsingular.py --residual-models` から生成し、まず二段6表示を処理する。
生成された双線型系の全解・不存在は未証明であり、この有限化を分類完了としない。
個別の一般点でなく、原始核・重み付き表示による被覆と全階数低下境界を閉じる。
次に(1,3)の35個のパラメータを持たない型、3つの一変数族、1つの二変数族を処理する。
smooth商では二元五次式と `coker M=I_Z(3)` の表示を使い、重複を含む長さ5因子Zを保持する。
一般のblock条件 `κ+β−rankδ=7` と、第一方向の剛性条件
`rank(dδ)=6−dimEnd(Q2)` を先に課し、余分な拡大変形が残る枝を除く。
smooth商では単純非零スペクトルの全r/s支持とrank(I+BA)=2のCauchy枝を処理済み。
第二行列式が被約ならその表示を取れることも証明し、全被約枝を排除した。
残るdetN=0と非被約行列式について、一次・二次の原始核、
重複固有値のprimary分解、非半単純Jordan blockを保持して接合写像を調べる。
交差商・smooth商のdetN=0は、普遍的なblock下界により左右とも二次核の五成分が独立な場合だけ。
線型核と二次核span≤4を再探索せず、五次元核空間とその一次syzygyの行空間を扱う。
五次元核空間の双対二次形式のrank3は古典型、rank2は左線型核であり、残るrank1は
六次元syzygy空間の行超平面P5で表示できる。二つの異なるrank3基点を持つSchur例があるため、
この枝をM_cycだけに縮めない。一般表示と明示例は研究ノートの「五成分二次核」に置く。
非被約性を単なる固有値重複の標本検査に置き換えない。
M_cycの(2,2,0)・基点付き軌道も全排除済みである。これらを他の同次数型へ一般化したとはせず、未処理の各軌道を尽くす。
境界netでは、primitive kernelとstabilizerのLie持上げから全候補を覆う不変部分空間または重み付き表示を先に求める。
一般rank計算だけではrank-drop境界が残るので、minorと非scalar Endの恒等式で特殊点まで閉じる。
滑らかな五次曲線の線束だけに制限せず、特異・可約・非被約のFitting曲線も扱う。
層別化の存在定理を、その層の具体的な列挙と混同しない。

有理数の候補行列が得られたら `scripts/analyze_candidate.py --input candidate.json` を使う。
入力は15×5のRと15×10のS、係数は整数または分数字列。
rank18、支持、両方向rank49/26、巡回次数3–5の二次性、第一netの型と既知の排除条件を厳密判定する。
`--first-serre` で最初の全Serre複体も追加できる。
有限条件を通過した一般候補はAS未判定として残し、数値一致だけで採用しない。

### P2：残った候補のAS・Noetherian性を証明する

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
まず各具体的な候補族でgeometric helixの構成、古典モデルへのfiltration、
または全反復を伝播させる補題を狙う。左右Noetherian性は独立に確認する。

### P3：大域的な完全性を閉じる

古典GIT fiber内の全軌道は九つの標準形族と古典・Jordanianで確定した。
任意のAS閉軌道代表からも同じfiber全体のAS認識が得られるので、他fiberでは閉軌道代表をまず調べる。
次は、この既知の全分類と他の商fiberを比較し、どの候補がその外にあるかを決める。
全AS点のG_s半安定性と、その閉軌道代表へのAS性の特殊化は別々の未解決問題である。
非標準的な同変模型のテンソル係数表示は、他fiberの認識に必要な範囲で計算する。
古典第一netを保つ不安定非AS境界は二次性を失う。新しいM_cycの非Koszul例は二次性を保つが、
そのG_s不安定性や、両剛性を課したlocusの全境界についてはまだ結論していない。
古典点を通らない成分と、残るrank4の基点・因子退化を覆う。
Kronecker brickだけからarrow SL3を含む半安定性を結論してはならない。具体的反例は `prop:kronecker-brick-arrow-unstable`。
全第一netの分岐と全completionを覆ったことを示してから、標識忘却を扱う。
形式Wronskiの次数42やPoissonの二成分を、全量子化モジュライの次数・成分数と同一視しない。

## 5. 現行資料と他研究との分担

- [主原稿](papers/nc-v5.tex)：日本語LuaLaTeXの本文。定義・大域還元・形式分類・曲面構成を論理順に置き、全ての有効な証明を保持する。
- [研究ノート](notes/research_notes.md)：本文外の計算、例、障害、着手方法。作業日誌にしない。
- [文献](notes/literature.md)・[formality出典](notes/formality_sources.md)・[BibTeX](papers/references.bib)：一次資料・仮定・参照箇所。
- [再現手順](docs/reproduction.md)・`scripts/`：証明を支える厳密計算、候補判定、依存と実行範囲。
- 全体入口は [research-hub](https://github.com/uedakazushi/research-hub)。本repoを保存してから要約を更新する。
- nc-mukai-umemura、nc-p3、他次数のdel Pezzo研究は別の数値型。方法は比較するが他repoの未公表定理に依存しない。

## 6. 一般研究原則・保存許可（研究固有の計画とは別）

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
