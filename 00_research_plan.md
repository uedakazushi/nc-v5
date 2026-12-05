# nc-v5：完全分類の研究方針

2026-12-05 / v0.9。正本は本リポジトリの `main`。この文書を最初に読み、[AGENTS.md](AGENTS.md)、必要な本文・ノートへ進む。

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
| scalar商を持つ線型核型の全軌道 | `prop:scalar-quotient-two-orbits`。Q=ell I2のSchur拡大は二軌道。Ext1(Pell,K3)を二変数二次式に同定し、rank2のpencilを分類する。M_dropは基点なしの軌道。各AS completionは未決。 |
| 基点付き交代netの全completion排除 | `thm:cycle-no-rigid-completion`。M_cycのrigid Schur/AS completionは不存在。非零detを排除後、primitive kernelとstabilizerから候補を転置・交換を除き四つに尽くし、Φ18/19/20/22・唯一18でΨ20から全排除。二次Frobenius completionは存在する。 |
| M_dropの非零det枝の縮約 | `prop:mdrop-rigid-determinant-four-types`。rigid SchurならdetNは二直線の積 `(z0+i z1)^a(z0−i z1)^(5−a)`、a=1..4。N0=IでN2はrank2/3・四Jordan型の冪零行列。全completionの存在・不存在は未決。 |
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
`finite_candidate_space.tex` → `determinantal_sheaves.tex` → `first_net_stability.tex`。
第一netはdet≠0の純層locusと、det=0・一般rank4の五次数型に絞る。
一般rank≤3と(1,1)は二次Frobenius条件に反するため除外済みである。
古典の一定rank4と非零Jordanianは既知の一意性で先に確定する。
残る各層でrank18 incidence、両netのrank49、二方向のrank26、支持条件を解き、候補被覆の存在・次数・退化を求める。
線型核型では `[K3 C;0 Q2]` を使い、(1,2)ではdet Q2が可約・非被約conicとなる条件から着手する。
Q2=ell I2の枝は二軌道まで分類済みである。基点なしpencilのM_dropと共通一次因子を持つ第二代表のcompletionを調べる。
M_cycの(2,2,0)・基点付き型はrigid Schur/AS completionの全不存在を証明済みなので、
この軌道を残余候補から除く。その証明で用いたprimitive kernelと安定化群の持上げを、
他の境界netの有限候補分類へ適用する。
M_dropの二次Frobenius completionでdetN≠0ならNの五次曲線は指定点で重複度≥2となるため、滑らかな第二detは除外済み。
さらに剛性を課すと非零detは二直線 `(z0+i z1),(z0−i z1)` の積で、重複度はa=1..4に限定される。
N0=Iに正規化し、N1の二固有値とN2の四つの冪零Jordan型からincidenceを解く。
detN恒等零・rank4の枝も別に保持する。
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
