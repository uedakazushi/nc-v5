# nc-v5：完全分類の研究方針

2026-12-12 / 数学的内容 v0.612。正本は main。再開時は本書と [AGENTS.md](AGENTS.md) を読み、着手課題の資料だけを開く。全ノート・全原稿の通読は不要。

## 計算の訂正

v0.506 で零次小行列式を1とするよう修正した。節点値非零型の旧被覆は使用しない。訂正した被覆から三型・族の非零行列式枝を全排除した（主稿の `prop:cross-nodal-corrected-census` から `cor:cross-nodal-nonzero-value-nonsingular-empty`、[再現手順](docs/reproduction.md)）。

## 目標と完了条件

標準 V5 型 AS-regular Z-algebra の完全分類を最優先とする。標準 helix は (O(-1),U,Q*,O)、隣接生成数 (5,3,5,7)、二次関係数 (5,10,5,10)。まず添字付き同型類と左右 Noetherian な対象、次に標識を忘れた圏の同値を決める。Euler degree 40 の全 minifold の内在的分類とは区別する。

完了には全対象の構成データ、AS 性・左右 Noetherian 性の必要十分条件、同型判定、全成分・全境界の被覆を要する。**完全分類は未達。**

## 現在地

- 二 net・rank18 incidence・支持条件から全対象を復元。固定第一 net の rigid Schur completion は有限個で、候補商は準有限・非分岐、有限 étale 層別と一様個数上界が存在する。実際の層・次数は未決定。
- 古典点の全形式分類、古典・非零 Jordanian 第一 net の一意 completion、古典 GIT fiber の全 indexed 分類（九 Grassmann 族と二点）は証明済み。Jordanian 全繊維・Grassmann の非常に一般の複素点・古典 GIT fiber 全点の AS 性と左右 Noetherian 性を得ている。
- 両行列式が恒等的に零なら古典対の一軌道だけで、AS かつ左右 Noetherian。一般階数四・核次数 (2,2) で一方の核の五成分が独立な場合も古典型に限る。非古典対は少なくとも片側を純一次元層として扱える。
- 線型原始右核の第一 net の全分類（43型・3一変数族・1二変数族）から、AS 候補を分裂商の {3,3} と非分裂商の一型・一変数族に限定。相手の行列式は非零。各型の実現は未決定。
- 片側だけが特異なら、相手の可逆な評価を I としたとき交換子階数は2以上。線型核では交換子階数2、商の接合の核次元4、接続写像零。四成分二次核では両端の交換を除いて五つの階数の組に限定。
- 片側 Noetherian・反対側次数付き coherent な標準 AS の折り畳みは素で、古典商環は斜体上の七次行列環。頂点階数は (1,2,3,1)。二次 Frobenius 性だけでは Koszul 性を保証しない。
- 古典 GIT fiber 全体を含む飽和開近傍では既約成分が二つで、特異集合は古典軌道だけ。非古典 Grassmann 九族の全点の HH を決定し、この fiber 内に少なくとも四つの導来圏型を得た。正規化した GIT 粗商の被約形式 germ は一成分・八次元で、二次元の二乗零 socle が残る。
- 二 net の接合条件を perfect object の導来コホモロジーとして表し、相対剛性を Petri 写像へ移した。全 incidence の HH は項の次元 (4,59,100,49) の Koszul 複体で計算でき、Schur pair では正次数部分を (8,52,49) に縮約できる。全接合微分の余核が HH³ となる。
- 一般 AS/Noetherian 認識、残余 net、古典点外の成分・他 fiber は未解決。上の飽和開近傍を連結成分全体とは同一視しない。新規性の最終確認は未了。

定理ラベル・残余枝・検算条件の索引は [研究ノート第8節](notes/research_notes.md#8-次の着手と避けるべき飛躍)。証明の正本は [主稿](papers/nc-v5.tex)。

## 次の一手（Cloud Codex 主体）

| 優先課題 | 着手 |
| --- | --- |
| P1：候補の全分類 | 線型核の分裂商では係数階数 (3,3)、非分裂商では積 BA の階数1と拡大変形の独立性を使う。四成分二次核では15次行列の階数8を保つ変形を交換子階数2・3の各層で調べる。両行列式が非零なら純一次元層の対を扱う。 |
| P2：構造的短縮 | 右次数付き coherent な相対双対と、閉点での一頂点の整域性または左 Noetherian 性から、一様有限 Serre 停止を導く十分条件を得た。一般点が AS の各既約閉部分族の稠密開集合でこの仮定を示す。頂点0・3を経る積の非消滅を overlap の検査に使う。全候補の認識と実効上界は未証明。 |
| P3：大域的被覆 | `brill_noether_completion.tex` の表示を使い、滑らかな五次曲線上の trace-Petri の階数6、boundary-Petri の階数26が同時に可能な strata を調べる。全 Petri 微分の余核=HH³と二つの像の交わりから成分の変形を追う。古典 fiber の飽和近傍の外で閉軌道と特異 locus を調べる。全 AS 半安定性・閉軌道への AS 特殊化・連結成分全体の二成分性は未証明。 |

各課題の詳しい着手はノート第8節の P1/P2/P3 と対応する原稿節を参照する。場合分けより共通構造を優先し、より短い経路があれば方針を改める。曲面の形式 Cartier 拡張と中心商は補助経路として保持し、全対象に滑らかな Poisson 切断があるとは仮定しない。候補数の一様有限性を Serre の実効的一様停止と混同しない。

## 参照先（必要時のみ）

- [研究ノート](notes/research_notes.md)：例・反例・障害・定理索引・課題別の詳細。
- [文献](notes/literature.md)、[formality 出典](notes/formality_sources.md)、[BibTeX](papers/references.bib)。
- [再現手順](docs/reproduction.md)：厳密計算・LuaLaTeX・実際の検証範囲。候補判定は `scripts/analyze_candidate.py`。
- [research-hub](https://github.com/uedakazushi/research-hub) は全体の入口。有限認識と古典商環の一般論は [as-decidability の固定版](https://github.com/uedakazushi/as-decidability/tree/883b3fd411c189a763d6d8d7a671779fc76a417f/papers/sections) を参照し、適用条件と検証範囲を再現手順に記した。

## 一般原則・保存許可（研究固有の計画とは別）

数学的重要性・新規性・理解・応用・正確性・実現可能性を総合し、目標・方法を改善する。証明済み・条件付き・未完成・予想・計算観察を区別し、仮定・出典・証明箇所を示す。一次文献と比較し、未確認の新規性は断言しない。誤りは依存主張、本文、要約、方針、hub まで訂正する。

主稿は日本語 LuaLaTeX の `papers/nc-v5.tex`。公表価値ある証明を保ち、ノートには現行の着想・例・障害・再現資産を整理する。旧版・作業ログ・重複・キャッシュは蓄積しない。main の現行資料だけで再開可能にし、必読の入口を短く維持する。

追加承諾なしで通常コミット・main push（長時間は15〜30分を目安に区切る）。並行変更を保ち、force push・GitHub Actions は禁止。PDF等の生成物は追跡せず、GitHub 管理中の定常 Library 二重保存・ZIP は不要。push不可時は緊急保存。既存 Library の削除や公開範囲変更はしない。対象 repo の保存後、実質的変化を research-hub に反映する。日付・版・参照・依存を揃え、証明点検、計算、形式検証、組版、保存の成否は区別する。詳しい実行規則は AGENTS.md。
