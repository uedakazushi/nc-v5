# nc-v5：現行研究方針

2026-12-05 / v0.1。正本：このリポジトリの `main`。

## 1. 最優先目標

**AS-regular Z-algebra によって非可換 quintic del Pezzo 3-fold を定義し、分類する。**
乗法の同型類、族・退化・既約成分、標識を忘れた圏の同値類を扱う。
Euler 行列の数値分類や Poisson 構造の被約分類の確認だけを、この目標の達成とはしない。

最初の標識は `E=(O(-1), U, Q^*, O)`、`E_{i+4}=E_i(2H)`。
この標準型の AS 正則 Z-algebra の groupoid `A_5` をまず分類し、
その noetherian locus から `qgr A` と標準 tails による非可換三様体を定義する。
一般の Euler degree 40 の minifold がこの型の表示を持つことは追加の認識問題である。

**到達基準：** 幾何学的構成データまたは有限テンソルの有効な条件により、対象の存在と AS 性の必要十分条件、同型対応、境界・成分と分類の完全性を証明する。最後に trace・helix 標識を忘れた分類を得る。

## 2. 現在の到達点と証明の状態

| 内容 | 状態・所在 |
| --- | --- |
| 標準 collection は full very strong、helix algebra は Koszul・AS-Gorenstein `(4,4)`・大域次元4・左右 noetherian、`qgr A^cl ≃ coh(V5)` | 既知定理の適用。一次資料と仮定を確認し、主稿 `sec:helix` に証明を記載。新規結果ではない。 |
| 隣接生成数 `(5,3,5,7)`、二次関係数 `(5,10,5,10)`、単純分解・Hilbert 行列・Euler degree 40 | 既知幾何からの計算。主稿 `sec:numerics`。有理数で独立な RR と行列計算を照合。 |
| AS 型の定義と trace 付き `5×3×5×7` quantum determinant への還元 | 主稿 `sec:definition`, `sec:tensor`。BP の一般対応を適用。quadraticity は次数3,4,5の有限検査に帰着。Koszul/noetherian の一般判定は未解決。 |
| 古典テンソル `w=((f0,f1)_1,(f2,f3)_3)_4` | 主稿 `thm:classical-tensor`。SL2 不変性と rank5 channel の一意性により古典モデルと同定。係数・flattening・overlap を厳密検算。新規性未確認。 |
| 二つの flattening 階数条件の古典点での一次商は21次元 | `sec:classical-tensor`。接空間123、基底変換軌道102を有理数で計算。HH2=21と数値的に整合。AS変形との自然な同値を証明済みとはしない。 |
| 自然な Jacobi スキームは原点で非被約、二次 nilradical は7次元 | `thm:poisson-nonreduced`, `prop:poisson-explicit`。少なくとも7の証明は既知分類と次元論のみ。正確に7と具体的元は公開式と独立局所 bracket 計算で照合。新規性未確認。 |
| `Def(Qcoh V5) ≃ Def(A^cl) ≃ Def(B^cl)`、`dim B^cl=39` | De Deken–Lowen の既知定理の適用、主稿 `sec:deformations`。可換Artin基底で圏同値の自然同型類を射とする形式変形比較。厳密な代数同型groupoid・大域的分類・代数化とは区別。 |

全 AS 正則代数の分類、全成分数、可換点を含まない成分、標識忘却は未解決。
自然な Poisson スキームと AS モジュライの完備化の同値も、現行原稿の結論には含めない。
原稿に証明があること、今回の論理点検、厳密計算、組版を区別し、実施範囲は [再現手順](docs/reproduction.md) に置く。

## 3. 優先順位と次の具体的な着手

### P1：古典テンソル近傍の AS 条件を決める

`scripts/check_classical_tensor.py` の transvectant テンソルを出発点にする。
`F01|23` の rank5、`F12|30` の rank10 の determinantal locus の
接空間と基底変換作用は計算済み。21次元の商方向に明示的な横断 slice を選び、
二次 obstruction を計算して Jacobi の23式と比較する。
低次数条件から AS 性を結論するための不足は、Frobenius 双対の quadraticity、
Koszul 複体の完全性、noetherian 性である。形式局所と一般の体上の判定を分ける。

### P2：量子化族と幾何学的な分類データを得る

被約 Poisson 錐は `cone Gr(2,7)` と `cone C` で、次元11と2。
自然な Jacobi ideal の原点の冪零を保持して、P1 の slice と比較する。
Rat(1,1) の del Pezzo 曲面 pencil、Aff の Borel/Jordanian 構成が、
AS テンソルのどの実際の族になるかを調べる。形式量子化を代数的族と同一視しない。

### P3：全 locus と標識忘却を分類する

各引数非退化、二つの2対2階数、次数3/4/5の quadraticity 判定を使い、
可換点を通らない正則領域の有無を調べる。一般の Koszul/noetherian 判定の
必要十分条件を作り、既約成分・境界を決定する。
indexed 同型、trace の選択、Zhang twist、helix の mutation、Abel 圏同値、導来同値の順に比較する。

### P4：先行研究と公表価値の確定

Loginov–Orlov `arXiv:2609.39766` は書誌と一次 abstract のみ確認できた。
本文、とくに degree40 の具体的な非可換族の範囲を取得して照合する。
数値型40は既知であり、本研究の新規性としない。
自然な Jacobi スキームの非被約性、明示的 transvectant と一次商計算の
先行性も確認する。独立した新規性を確定するまで公表完成稿とは扱わない。

## 4. 正本と他研究との関係

- 主原稿：[`papers/nc-v5.tex`](papers/nc-v5.tex)。本文は `papers/sections/` に分割。日本語 LuaLaTeX、著者欄空白。
- 研究ノート：[`notes/research_notes.md`](notes/research_notes.md)。論文外の着想・障害・次の計算を保持。
- 文献：[`notes/literature.md`](notes/literature.md) と [`papers/references.bib`](papers/references.bib)。一次資料・参照箇所・未確認範囲を明記。
- 再現：[`docs/reproduction.md`](docs/reproduction.md)、`scripts/` の3本。大きな出力や外部PDFは収録しない。
- 全体入口：[research-hub](https://github.com/uedakazushi/research-hub)。本研究の保存後に対応項目を更新する。
- `nc-mukai-umemura` は degree22 の別の minifold、`nc-p3` は degree64 の別の AS 型。
  方法を比較できるが、他repoの未公表定理を現行証明の入力には用いていない。
  次数1・2の `nc-del-pezzo`、次数3・4の研究とは対象と正本を分ける。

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
