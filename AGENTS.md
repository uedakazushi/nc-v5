# nc-v5 の作業指示

2026-12-05 / 数学的内容 v0.107

## 再開

[research-hub](https://github.com/uedakazushi/research-hub) の該当項目を確認し、[00_research_plan.md](00_research_plan.md) と本書から着手課題を選ぶ。正本は main。全 README・ノート・原稿を最初から通読しない。詳細は課題別に研究ノート・原稿・文献・再現手順を参照する。入口には目標・現状・次の一手だけを保ち、証明索引・計算・詳細 todo を重複記載しない。

## 研究

- Cloud Codex を主実行環境とし、完全分類を最優先。短い継続指示でも実際に証明・計算・検証を進める。個別排除と一般構造定理を並行して探り、より良い経路へ変更する。停止はタスクの時間・資源制約や重大障害による。計画だけで終わらず、有効な成果または障害と次の着手を残す。
- 証明、仮定付き主張、未完成、予想、計算観察を区別し、根拠と依存を記す。厳密計算・再現可能な証明書、全境界の被覆、独立した論理点検を重視する。必要条件の通過を AS 性の証明としない。一次資料を確認し、Introduction で既知結果との差を説明する。誤りは依存箇所と hub まで訂正する。
- 主原稿は本文を持つ `papers/nc-v5.tex`（日本語 LuaLaTeX、分割可）。独立稿は役割を README・方針に明記し、重複しない。著者表示は本人の指定を待つ。公表範囲を変更しない。
- ノートは現行知識（着想・補題・例・反例・障害・文献）を保持し、日誌や旧版を蓄積しない。公表価値のある証明と再現に不可欠な資産は削らない。再開時の必読量を増やさず、詳細は必要な課題に限って参照させる。

## 保存・検証

- 通常コミットと main への push は追加承諾不要。長時間は15〜30分を目安に保存。最新 main と他者の変更を保持し、force push・Actions の追加・起動は行わない。並行作業は同じファイルを競合編集しない。push 不可なら変更を保持し、必要な緊急保存と未反映理由を報告する。認証・ネット制限を回避しない。
- 定常 Library 二重保存・ZIP は不要。緊急時・明示依頼のみ Library を使用し、既存ファイルは明示指示なしに削除しない。PDF、SyncTeX、ログ、キャッシュ等を Git 追跡しない。
- 組版は [hubのテンプレート](https://github.com/uedakazushi/research-hub/blob/main/papers/paper-template.tex) と [手順](https://github.com/uedakazushi/research-hub/blob/main/papers/README.md)、現行 `.latexmkrc`・`.vscode/` を使用。LuaLaTeX/latexmk、出力先・SyncTeX、改名時の root・input・文献・README・設定の整合を確認する。
- [再現手順](docs/reproduction.md) に計算・組版・依存を管理。証明点検、計算、形式証明、組版、実際の UI 操作、GitHub反映を区別し、未実行を明記する。Cloud の初期 setup は README の必要箇所のみ参照。

## research-hub への反映

対象 repo の原稿・ノート・方針・README を先に現状へ更新し保存する。hub の最新 README と適用指示を読み、主要到達点、確実性、核心、次の一手、依存、正本・再開先、実際の資料確認日を必要な範囲だけ更新する。詳細 todo・証明・履歴は転記しない。実質的変化がなければ更新不要。他研究・並行変更を保持して通常コミットで main に反映し、対象 repo と hub の保存成否を個別確認する。共同編集権限を確認し、著者合意とは区別する。

共通原則：[research-hub の共通指示](https://github.com/uedakazushi/research-hub/blob/main/CHATGPT_CUSTOM_INSTRUCTIONS.md)。本書の規則は hub が参照不能でも適用する。
