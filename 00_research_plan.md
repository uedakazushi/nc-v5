# nc-v5：現行研究方針

2026-12-05 / v0.2。正本：このリポジトリの `main`。

## 1. 最優先目標

**AS-regular Z-algebra によって非可換 quintic del Pezzo 3-fold を定義し、分類する。**
標準型の乗法・同型、族・退化・成分を扱い、最後に標識を忘れた圏の分類へ進む。
標識は `E=(O(-1),U,Q^*,O)`、`E_(i+4)=E_i(2H)`。
同じ数値型の二次Koszul AS代数のgroupoid `A_5` を定め、左右noetherianな部分の
`qgr A` と標準tailsを非可換三様体とする。Euler degree40だけによる一般のminifoldとの同値は認識問題として残す。

**到達基準：** 構成データによる全対象の存在・AS性の必要十分条件、同型対応、成分と境界、分類の完全性を証明する。
現在は古典点の全次数形式分類とJordanian代数的族を得た。次の優先課題は大きい形式成分の代数化と大域分類であり、元の目標の全達成とはしない。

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
| Jordanian代数的AS族 | `thm:jordanian-as-family`, `thm:jordanian-two-classes`。有限和の積、正の重みfiltrationで全複素fiberのAS/Koszul/左右noetherianを証明。添字付き同型類は古典と非零Jordanianの二つ。第一関係netとその行列式を明示。 |
| 全noetherian型のtailsと標識復元 | `thm:as-tails-tilting`, `cor:marked-as-reconstruction`。既知ELO理論により四tailsはfull strong、Endは有限thread。全Aijの飽和性から標識を保つ圏同値とindexed同型の存在は同値。 |
| Jordanian圏の非古典性と剛性 | `thm:jordanian-hochschild`：非零threadのHH次元 `(1,1,0,4)`。有限複体の収縮と階数により証明。HH2=0とDDL比較からthread・indexed AS・Grothendieck tails圏の形式剛性、tiltingとHH不変性から無標識qgr・導来圏も古典V5と非同値。 |
| 第一関係の行列式による局所座標 | `prop:net-determinant-coordinate`, `prop:tensor-net-tangent`。net変形75、軌道54、det微分21。tensor一次商から三変数五次式へ同型。一般のdet表現は線束も持つので大域完全不変量とはしない。 |

一般理論自体は既知。具体的適用・係数表示・非被約性・Jordanian族の先行性は未確認。
本文の証明を論理点検し、主要有限行列を有理数で検算した。形式証明器は使用していない。
実際の計算・組版・保存の確認範囲は [再現手順](docs/reproduction.md) に分けて記す。

## 3. 優先順位と次の具体的な着手

### P1：Grassmann側を実際のAS代数的族にする

全形式分類で `cone Gr(2,7)` の方向は量子化できるが、全てを代数化する構成は未了。
二つの `H0(O(H))=F6` の切断のpencilを入力とし、第一関係netの変形を構成する。
`scripts/check_relation_net.py` の21次元det座標と
`check_tensor_obstruction.py` の `F10⊕F6⊕F2` 座標を接続する。
平面五次曲線とcokernel線束を保持し、残りの関係・Frobenius条件を復元する。
まず明示的な一般pencilに対して有限二次表示を作り、PBW/filtrationまたは幾何学で
全次数Koszul性とnoetherian性を証明する。形式解だけで止めない。

### P2：局所モデルの幾何とJordanian表示を整理する

23二次式のnilradicalの台・冪零指数・全ideal、二成分のscheme-theoreticな交差を求める。
既存コードはdegree2と指定点のJacobianを計算するだけで、radical/saturation全体は未計算。
形式モデルから実際のtensorへの量子化写像をできるだけ具体化する。
Jordanianの無標識圏の非古典性はHHで判定できた。次はそのpoint/line moduleと、
第一関係の行列式が定める直線・二つのconicの幾何を比較する。行列式の零点集合を
point module schemeと未証明に同定しない。

### P3：全AS locusと標識忘却の分類

一般のrank条件の下で次数3/4/5のquadraticity判定に加え、Koszul/noetherian性の
有効な必要十分条件を求める。古典点を含まない正則成分と退化を調べる。
Artin近傍の証明は一つのZariski開集合上の全Koszul性を与えない。
indexed同型、trace、Zhang twist、thread/helix mutation、Abel圏同値、導来同値を区別して比較する。

### P4：先行性と公表価値の確定

Loginov–Orlov `arXiv:2609.39766` の一次本文は未確認。
degree40の具体的な構成・分類の範囲を照合する。abstractは証明の入力にしない。
既知formalityの適用による形式分類自体、三つのtransvectant表示、二次nilradical7、
Jordanian標準helix族、netのdet座標の先行性を調べ、公表の中心を確定する。

## 4. 正本と他研究との関係

- [主原稿](papers/nc-v5.tex)：日本語LuaLaTeX、本文を `papers/sections/` に分割、著者欄空白。
- [研究ノート](notes/research_notes.md)：論文外の着想・障害・具体的再開手順。
- [文献確認](notes/literature.md)、[formalityの出典](notes/formality_sources.md)、[BibTeX](papers/references.bib)：定理・仮定・確認範囲。
- [再現手順](docs/reproduction.md)、`scripts/`：外部データなしで主要有限計算を生成。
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
