# nc-v5：完全分類の研究方針

2026-12-05 / 数学的内容 v0.19。正本は main。再開時は本書と [AGENTS.md](AGENTS.md) を読み、着手課題の資料だけを開く。全ノート・全原稿の通読は不要。

## 目標と完了条件

標準 V5 型 AS-regular Z-algebra の完全分類を最優先とする。標準 helix は (O(-1),U,Q*,O)、隣接生成数 (5,3,5,7)、二次関係数 (5,10,5,10)。まず添字付き同型類と左右 Noetherian な対象、次に標識を忘れた圏の同値を決める。Euler degree 40 の全 minifold の内在的分類とは区別する。

完了には全対象の構成データ、AS 性・左右 Noetherian 性の必要十分条件、同型判定、全成分・全境界の被覆を要する。**完全分類は未達。**

## 現在地

- 二 net・rank18 incidence・支持条件から全対象を復元。固定第一 net の rigid Schur completion は有限個で、候補商は準有限・非分岐、有限 étale 層別と一様個数上界が存在する。実際の層・次数は未決定。
- 古典点の全形式分類、古典・非零 Jordanian 第一 net の一意 completion、古典 GIT fiber の全 indexed 分類（九 Grassmann 族と二点）は証明済み。Jordanian 全繊維・Grassmann の非常に一般の複素点・古典 GIT fiber 全点の AS 性と左右 Noetherian 性を得ている。
- 一般 rank≤3 と原始核次数 (1,1) を排除。線型右核の第一 net は43型・3一変数族・1二変数族に全分類し、7型の全 completion を排除。二次 Frobenius 性だけでは Koszul 性を保証しない明示反例がある。
- 一般 AS/Noetherian 認識、残余 net、古典点外の成分・他 fiber は未解決。新規性の最終確認は未了。

定理ラベル・残余枝・検算条件の索引は [研究ノート第8節](notes/research_notes.md#8-次の着手と避けるべき飛躍)。証明の正本は [主稿](papers/nc-v5.tex)。

## 次の一手（Cloud Codex 主体）

| 優先課題 | 着手 |
| --- | --- |
| P1：候補の全分類 | 最初に (1,2) の最後の型 (f,g)=(0,uw(w−u))。detN≠0・N_u非可逆・重み三段の次元列 (1,2,2)・(2,2,1) で二次元間の B block が階数一の枝が残る。`python scripts/check_cross_quotient_nonsingular.py --residual-models` の六 chart と残る4斉次 Jordan 表示を用い全境界を閉じる。その後 (1,3)・(2,2)・非零 det 純層へ。 |
| P2：構造的短縮 | P1 と並行して四次商次元83/183・上三角6corner・全 Serre 反復の伝播を研究。全次数 AS 性と Noetherian 性を別々に証明する。二次性・両剛性や第一反復の十分性は未証明。 |
| P3：大域的被覆 | 純層・GIT 閉軌道による短縮、全 AS 半安定性・閉軌道への AS 特殊化、Grassmann 型の明示関係式、古典点外の成分を研究する。 |

各課題の詳しい着手はノート第8節の P1/P2/P3 と対応する原稿節を参照する。場合分けより共通構造を優先し、より短い経路があれば方針を改める。曲面の形式 Cartier 拡張と中心商は補助経路として保持し、全対象に滑らかな Poisson 切断があるとは仮定しない。候補数の一様有限性を Serre の実効的一様停止と混同しない。

## 参照先（必要時のみ）

- [研究ノート](notes/research_notes.md)：例・反例・障害・定理索引・課題別の詳細。
- [文献](notes/literature.md)、[formality 出典](notes/formality_sources.md)、[BibTeX](papers/references.bib)。
- [再現手順](docs/reproduction.md)：厳密計算・LuaLaTeX・実際の検証範囲。候補判定は `scripts/analyze_candidate.py`。
- [research-hub](https://github.com/uedakazushi/research-hub)：研究全体の入口。他 repo の未公表定理には依存しない。

## 一般原則・保存許可（研究固有の計画とは別）

数学的重要性・新規性・理解・応用・正確性・実現可能性を総合し、目標・方法を改善する。証明済み・条件付き・未完成・予想・計算観察を区別し、仮定・出典・証明箇所を示す。一次文献と比較し、未確認の新規性は断言しない。誤りは依存主張、本文、要約、方針、hub まで訂正する。

主稿は日本語 LuaLaTeX の `papers/nc-v5.tex`。公表価値ある証明を保ち、ノートには現行の着想・例・障害・再現資産を整理する。旧版・作業ログ・重複・キャッシュは蓄積しない。main の現行資料だけで再開可能にし、必読の入口を短く維持する。

追加承諾なしで通常コミット・main push（長時間は15〜30分を目安に区切る）。並行変更を保ち、force push・GitHub Actions は禁止。PDF等の生成物は追跡せず、GitHub 管理中の定常 Library 二重保存・ZIP は不要。push不可時は緊急保存。既存 Library の削除や公開範囲変更はしない。対象 repo の保存後、実質的変化を research-hub に反映する。日付・版・参照・依存を揃え、証明点検、計算、形式検証、組版、保存の成否は区別する。詳しい実行規則は AGENTS.md。
