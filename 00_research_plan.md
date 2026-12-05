# nc-v5：現行研究方針

2026-12-05 / v0.4。正本：このリポジトリの `main`。

## 1. 最優先目標

**AS-regular Z-algebra によって非可換 quintic del Pezzo 3-fold を定義し、分類する。**
標準型の乗法・同型、族・退化・成分を扱い、最後に標識を忘れた圏の分類へ進む。
標識は `E=(O(-1),U,Q^*,O)`、`E_(i+4)=E_i(2H)`。
同じ数値型の二次Koszul AS代数のgroupoid `A_5` を定め、左右noetherianな部分の
`qgr A` と標準tailsを非可換三様体とする。Euler degree40だけによる一般のminifoldとの同値は認識問題として残す。

**到達基準：** 構成データによる全対象の存在・AS性の必要十分条件、同型対応、成分と境界、分類の完全性を証明する。
現在は古典点の全次数形式分類、古典点を通る二つの実際の代数的成分、
両成分の非常に一般の複素点における左右noetherian AS代数の存在を得た。
小さい成分はJordanian開軌道の閉包で、大きい成分の一般軌道の余次元は8である。
任意の第一関係に対するAS completionは剛性を持ち、同型類は有限個である。
古典第一関係ではcompletionの大域一意性を証明した。
Jordanian成分の半安定部分は古典・非零Jordanianの二軌道に分類できた。
一般Grassmann方向の実際の存在が解決したため、最優先の核心は有限なAS/noetherian認識と
一般第一関係の有限個のcompletion、不安定な境界の分類へ移る。
古典点を通らない成分も未分類であり、元の目標の全達成とはしない。

## 2. 現在の到達点と証明の状態

| 内容 | 状態・証明の所在 |
| --- | --- |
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
| 古典第一関係の大域的認識 | `thm:classical-net-unique-completion`。剛性からSL2作用を持ち上げ、五次元表現の全候補を尽くして、古典第一関係のAS completionが古典型だけであると証明。 |
| Jordanian境界の半安定部分 | `thm:jordanian-sl-two-orbits`, `thm:jordanian-semistable-boundary`。特殊線型群の103次元閉包はJordanian103次元軌道と古典101次元閉軌道の二つだけ。横断曲面は正規conic錐。GL閉包の半安定部分も古典・非零Jordanianの二種類で、全点が左右noetherian AS。不安定AS境界の有無は未解決。 |
| 行列式とBezoutianの正確な比較 | `prop:determinant-bezout-transform`, `cor:determinant-integrability-test`。det微分は非零scalarを除き `(1−ΔL/24)B`。三既約成分の倍率は `(1,1/4,−1/6)`。逆補正後のbivectorの階数2からGrassmann方向とpencilを復元する。これは古典点の一次方向の認識で、大域構成ではない。 |
| AS条件の正確なSerre認識 | `thm:v5-as-serre-recognition`。標準AS性は39次元threadの3-representation-infiniteness、78次元higher zigzag代数のKoszul性、4-preprojective代数のbimodule4-CY性と同値。Noetherian性は別。 |
| 有限行列による可算個の開条件 | `prop:first-serre-rank-test`, `prop:as-countable-open-tests`。AS locusはinverse Serre複体の反復から作る減少開集合列U_mの共通部分。第一段の項次元は `(179,1608,3230,2898)`、階数条件は `(179,1429,1801)`。有限段階での安定化は未証明。 |
| 二次PBW方針の不可能性 | `prop:no-quadratic-pbw`。隣接矢のどの基底・admissible path orderについても、標準threadとそのFrobenius双対は二次Gröbner基底を持たない。合計5・10の三つ組の内積が7にならないことから証明。高次Gröbner基底や別filtrationは排除しない。 |

一般理論自体は既知。具体的適用・係数表示・Jacobiスキームの構造・AS族と成分・圏の不変量の先行性は未確認。
本文の証明を論理点検し、主要有限行列を有理数で検算した。形式証明器は使用していない。
実際の計算・組版・保存の確認範囲は [再現手順](docs/reproduction.md) に分けて記す。
「非常に一般」は可算個の真の閉部分集合を除いた点を意味し、有限な開条件とは区別する。
成分113・104は古典点を通る実際のテンソル成分であり、形式横断錐の次元11・2や、
大きい成分の一般軌道の余次元8とは異なる数値である。

## 3. 優先順位と次の具体的な着手

### P1：有限incidence上で全AS/noetherian locusを認識する

`sec:as-recognition` の同値定理により、二netのrank18と支持条件から得る
39次元thread Bに対し、全inverse Serre反復 `F^mB` の次数零への集中を判定すればよい。
対応する78次元Frobenius代数は `Triv4(B!)`、折り畳んだ代数は `Π4(B)` である。
数値型の正のrankベクトル `(1,2,3,1)` は3-representation-finiteを排除するため、
3-hereditaryまで示せれば3-RIになる。ただし3-hereditaryも全反復の条件である。
`scripts/check_serre_recognition.py` の第一段を入力として、第二段以降の
有限行列条件U_mを構成し、何段階で全反復を制御できるかを調べる。
可算共通部分の表示は証明済みだが、有限段階での安定化は未解決である。
二次Gröbner/PBWによる有限証明書はこの数値型では存在しないことが分かった。
従ってこの方法を候補から外し、Serre複体、三次以上のGröbner基底、
古典代数を随伴次数付きに持つfiltration、幾何学的復元を使う。
左右noetherian性はΠ4(B)の別の条件として認識する。元の完全分類目標は維持する。
局所基底・一般繊維・非常に一般の複素点での存在は証明済みだが、
一つのZariski開集合上の全点の正則性は別の課題として残す。

### P2：有限completion、不安定なJordanian境界と8次元の幾何

第一関係を固定した全AS completionは剛性を持ち有限個である。古典netの一意性は解決済み。
三対象代数Cの次元ベクトル `(7,5,5)` のrigid brickを列挙する方法と、
それらが標準AS completionを与える条件を具体化する。
Jordanian開軌道の閉包の半安定部分は二軌道に分類済みなので、
不変式が消える不安定部分にAS点が存在するかを二net表示で調べる。
大きい成分では、第一netの平面五次曲線とcokernel線束を保持し、
一般軌道の余次元8を記述する幾何学的データとその同型条件を探す。
`determinant_geometry.tex` の逆作用素 `1+ΔL/6−Δ²L²/24` とBezout逆写像を使うと、
古典点でのdet一次方向からGrassmann pencilを復元できる。
この一次の認識を、任意の具体的なpencilから関係式を出す明示構成へ進める。
一般の実際のGrassmann型の存在は解決済みだが、全形式級数の代数化・明示公式・
全特殊繊維のAS性を同じものとはしない。行列式の零点集合とpoint module schemeの同定は未証明。

### P3：古典点を含まない成分と無標識圏の全同値関係

古典点を通る二成分だけでは全AS locusを尽くすと証明していない。
有限incidence内の他成分を探索し、そのgenericなAS/noetherian性を検証する。
古典・非零Jordanian・非常に一般のGrassmann型の三者はHHによって導来非同値と分かったが、
大きい成分内の異なるパラメーター間の無標識Abel圏・導来圏の同値は未分類である。
indexed同型、trace、Zhang twist、thread/helix mutation、Abel圏同値、導来同値を区別して比較する。
Euler degree40から標準AS表示を認識する内在的問題も残す。

### P4：先行性と公表価値の確定

Loginov–Orlov `arXiv:2609.39766` の一次本文は未確認。
degree40の具体的な構成・分類の範囲を照合する。abstractは証明の入力にしない。
既知formalityの適用による形式分類自体、三つのtransvectant表示、Jacobiスキームのradicalと頂点の冪零構造、
実際のAS成分・一般Grassmann型のHH、Jordanian半安定境界、全completionの有限性と古典netの一意性、
det/Bezout補正、AS/3-RI認識、二netの復元と消去の
先行性を調べ、公表の中心を確定する。

## 4. 正本と他研究との関係

- [主原稿](papers/nc-v5.tex)：日本語LuaLaTeX、本文を `papers/sections/` に分割、著者欄空白。
- [研究ノート](notes/research_notes.md)：論文外の着想・障害・具体的再開手順。
- [文献確認](notes/literature.md)、[formalityの出典](notes/formality_sources.md)、[BibTeX](papers/references.bib)：定理・仮定・確認範囲。
- [再現手順](docs/reproduction.md)、`scripts/`：外部データなしで主要有限計算を生成。二net、固定第一関係のcompletion、det/Bezout比較、第一Serre反復、Jacobiのradicalと全nilradicalの証明書を含む。各スクリプトの役割と限界は再現手順の表を参照する。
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
