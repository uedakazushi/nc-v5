# Noncommutative quintic del Pezzo threefolds

2026-12-06 / v0.409。日本語研究草稿。正本は `main`。

**最優先目標は、標準V5型AS-regular Z-algebraの完全分類です。**
再開は [研究方針](00_research_plan.md) から。分類対象は隣接生成数 `(5,3,5,7)`、
二次関係数 `(5,10,5,10)` の標準helix型です。
現在の主軸は、全対象を捉える二net表示から第一関係を固定し、有限個のrigid Schur completionを選別することです。
曲面からのambient構成は有効な補助構成として本文に保持します。

**完全分類は未完成です。** 古典点の形式分類、古典・Jordanian第一net上の全分類、古典GIT fiber内の全indexed同型類は得ていますが、
一般第一netでの候補被覆の具体化、全次数AS認識、左右Noetherian性、古典点を通らない成分と境界が残ります。

非分裂二直線商の $(v^2,u^2w)$ 型と $(v^2,uw^2)$ 型を、接合条件と第一方向の剛性で全排除しました。

$(vw,u^3)$ 型は、有限配置を接合条件と第一方向の剛性で全排除しました。

$(vw,u^2w)$ 型ではトーラス重みの配置を列挙し、Euler 値1の全配置を排除し、接合と両方向の剛性の重み別検査で残余を179配置に絞った後、階数層の多項式検査と非零重みの拡大方向の検査で102配置に限定し、第二方向の重み別検査と接合から得る二項式により、残余を85配置に絞り、さらに二項式の重なりから得た関係式で84配置に限定し、接合小行列式の多重斉次部分で63配置に絞り、同じ簡約を両方向の全係数の微分に適用して47配置に限定し、接合の開条件と零・非零パターンの両立を検査して45配置に絞り、固定支持上の Laurent 関係と一意な点の検査で33配置に限定し、Laurent 開条件の飽和検査で32配置に絞りました。 また、$(vw,u^2w)$ 型の両端二次元の配置、下端階数一の五配置、および重みが一段飛ぶ配置と最低出側に重み零の矢が入る配置を全排除し、16配置・27階数候補に絞りました。末端重みが異なる配置と下端出側三次元の配置も全排除しました。下端二列が従属する三層と独立な三層を全排除し、中央入側が一次元の別配置も全排除し、階段状配置の三層を全排除し、中央入側二次元の別配置と上端出側三次元の配置も全排除しました。末端重みが分かれる別配置も直和因子で排除しました。最低出側に独立行を持つ配置も八場合に分けて全排除し、15配置・26階数候補に絞りました。下側の中間重みが二重の配置も五場合で全排除し、14配置・25階数候補に絞りました。最低入側が二次元の別配置も七場合で全排除し、13配置・24階数候補に絞りました。最低出側が二次元の別配置も六場合で全排除し、12配置・23階数候補に絞りました。二次元の末端出側を持つ二配置も全排除し、10配置・21階数候補に絞りました。最低入側の次の重みが一段飛ぶ別配置も八場合で全排除し、9配置・20階数候補に絞りました。重み二の入側が二次元の配置の二層も全排除し、8配置・18階数候補に絞りました。最高出側の手前で重みが一段飛ぶ一配置も六場合で全排除し、7配置・17階数候補に絞りました。最高入側が二次元で末端出側の重みが一段飛ぶ別配置も全排除し、6配置・16階数候補に絞りました。最高入側重みが四の残る二配置も全排除し、4配置・14階数候補に絞りました。最低入側が二次元の最後の配置も六場合で全排除し、3配置・13階数候補に絞りました。中央二重配置の一層と別二層の最初の係数零の枝を排除し、3配置・12階数候補が残っています。

$(vw,uw^2)$ 型では第二行列式を $w^{5-r}H_r(u,v)$ に制限し、重み別の検査で137配置を65配置・505階数候補に絞った。続いて $r=2$ の四配置を重み別の階数で分け、直和因子で三場合、第二方向の剛性で一場合を排除して二配置に絞り、残る二配置も矢の正規化と第二方向の剛性で排除し、$r=2$ の全場合を覆った。接合階数と拡大方向の必要条件により、$r=3$ は23配置・138階数候補、$r=4$ は26配置・466階数候補、$r=5$ は6配置・75階数候補に絞った。余因子による拡大微分の検査を加え、残余を $r=3$ で22配置・128候補、$r=4$ で26配置・419候補、$r=5$ で6配置・73候補に絞った。さらに同重みの二方向の独立性を検査し、候補を1通り追加排除し、未判定の280通りを含む619通りを残した。第二方向の接合微分を重み別に検査し、38候補を追加排除して581候補に絞った。正規化後の連結性と第二方向の余因子検査で274候補を追加排除して307候補に絞った。$r=5$ の残る13候補を全排除した。接合イデアルと正規化後の剛性・Schur 性を検査し、$r=3,4$ の48配置・294候補が残る。定数ピボットで接合の階数条件を圧縮して検査し、57候補を追加排除して237候補に絞った。圧縮後の単項式・二項式と非零行列式と指定階数の小行列式の共通因子を使い、21候補を追加排除して216候補に絞った。
$(vw,uw^2)$ 型では非零行列式枝を全排除しました。最後の四次重み配置では共通核を使って第二行列式を二つの二次因子に分け、残る二層を接合階数を保つ変形で排除しました。

## Cloud Codex で研究を継続する

Cloud Codex を主たる実行環境とする。対象リポジトリは nc-v5、基準ブランチは main。
タスク開始時に [AGENTS.md](AGENTS.md) と [研究方針](00_research_plan.md) だけを必読とし、
[研究ノート第8節](notes/research_notes.md#8-次の着手と避けるべき飛躍) の着手課題に対応する詳細を参照する。
README・全ノート・全原稿の通読は不要。具体的な未解決問題の証明・計算・検証・保存まで行う。

環境の setup script には次を指定できる（リポジトリ直下で実行）。

```sh
python -m pip install -r requirements.txt
python scripts/analyze_candidate.py --self-check
```

Python 3 と requirements.txt の固定依存を使う。TeX 環境が利用できる場合は
[再現手順](docs/reproduction.md) の LuaLaTeX コマンドを実行する。
TeX 不足時も数学的作業を継続し、未組版と明記する。ネット接続・GitHub 書込み権限は
Cloud 環境側で別途確認し、main への直接反映ができない場合は差分を保持して報告する。
setup の成功は AS 性・証明・組版の検証を意味しない。

新規タスクの指示例：
「AGENTS.md と 00_research_plan.md に従い、標準V5型AS-regular Z-algebraの完全分類を最優先に研究を継続して下さい。既存結果を保ち、個別の排除と一般構造定理の双方を検討し、実質的な成果を証明・検算して現行資料に統合し、可能な範囲で main と research-hub に反映して下さい。」

## 分類の現在地

| 範囲 | 結果と限界 |
| --- | --- |
| 全対象の入口 | 二つの5×5 netと25×25行列のrank18、支持条件から全AS対象を復元。39次元threadが添字付き同型類を決めます。 |
| 全第一net上の候補 | rigid Schur locusのPGL5商はGr(5,15)上で準有限・非分岐。全ASを含み、各点で23方程式のétale局所表示を持ちます。 |
| 候補の有限性 | 被約基底を有限層別化すると候補被覆は有限étale。候補数に一様有限上界がありますが、その値・層・被覆は未列挙です。 |
| 第一netの幾何と排除 | 二次Frobenius条件から両netがbrick。この次元ではKronecker半安定となり、一般rank≤3と両側線型核型(1,1)を排除。det≠0のacyclic純層と、rank4の五型 `(1,2),(2,1),(1,3),(3,1),(2,2)` が残ります。 |
| 線型原始右核を持つ第一netの全分類 | 五つの商型の六次元拡大空間を解き、**43個のパラメータを持たない型・3つの一変数族・1つの二変数族**に分類。Jordan商8軌道、分裂商10軌道、非分裂二直線商18型と2族、滑らかなconic商は二元五次式の全軌道です。これは第一netの分類です。 |
| scalar商を持つ線型核型の全排除 | 商が `Q=ell I2` となるSchur第一netは正確に二軌道。二変数二次式のpencilの基点なし・共通一次因子ありに対応し、**両軌道ともrigid Schur/AS completionは不存在**です。非scalarな商は別に残ります。 |
| 核次数 `(1,2)` の全排除 | scalar商2型と非分裂二直線商6型の全rigid Schur/AS completionを排除。最後の交差商 `(f,g)=(0,uw(w−u))` は第二行列式の特異枝と非零枝の全正規化チャートを覆います。 |
| 線型核の残るAS候補 | 核次数 `(1,3)` の **10型・2つの一変数族**。残る候補のAS補完の存在は未判定です。 |
| 分裂商の非零行列式枝 | 三型で第二行列式は $u^rH(v,w)$。三型すべてで $r\ge4$ を排除し、$\{0,3\}$ 型は重複度零を含めて全排除しました。$\{1,3\},\{2,3\}$ 型では重複度零を全排除し、重複度一の零側の Jordan 型を $(3,1),(2,2),(2,1,1)$ に限定しました。両型の重複度一で $(2,2)$ を全排除し、$(2,1,1)$ の短い鎖の配置を $(0,0),(0,1)$ に限定しました。 |
| 二重直線商・分裂商の補完制約 | 18型の特異な補完を全排除。さらに二重直線商の第1・第2型と分裂商の `{0,0}` 型では非零行列式枝も排除。分裂商では第一方向の剛性から第二 net の u, v 係数がともに非可逆となります。 |
| 両 net が線型原始核を持つ枝 | **全排除。** 商の組合せを四通りに絞り、左右の核の向きを全て扱うと、階数十八と両方向の剛性は両立しません。 |
| 線型核を持つ第一 net の特異な相手 | **全排除。** 非分裂二直線商と滑らかな商でも、五成分独立な二次核を持つ相手を矩形階数で排除。非分裂二直線商の `(v²,u³)` 型は非零行列式枝も排除しました。 |
| 全対角作用を持つ8型 | **全補完を排除。** 二重直線商4・6、分裂商 `{0,1},{0,2},{1,1},{1,2},{2,2}`、非分裂商 `(w²,−w³)`。階数二ブロックの可逆縮約と、三次元重みの開軌道で残余を閉じました。 |
| 二重直線商の追加排除 | 第3・第5・第7型を全排除。第5・第7型に残った二つの単項式行列式について、重み付き Jordan 鎖から485配置を生成し、接合階数条件の全境界で非スカラー自己準同型が存在することを厳密に確認しました。 |
| 二重直線商の第8型 | 全排除。最後の Jordan 型 $(3,1)$ の枝では、交換子階数一を Schur 性または第二方向の剛性で、階数二を接合階数十八を保つ跡変形で排除しました。 |
| 滑らかなconic商の補完 | **全排除。** 積の偏差の像と核を用い、固有値の重なりを許す22次元族上で接合写像と両方向の剛性を判定。滑らかな商の5型・1つの一変数族・1つの二変数族を除外しました。 |
| rank条件だけでの排除の限界 | blockの接合写像からrank18と拡大接空間の剛性条件を得ました。一方、rank18・両Schur・全支持を満たしても両Ψ18/24・次数3 `(7,5,4,5)` となる非二次例があり、剛性を省いた全排除はできません。 |
| M_dropの全completion排除 | **rigid Schur/AS completionは不存在。** detN=0は原始核と不変拡大で全排除。detN≠0は250の重み付きJordan表示から全候補族を尽くし、相対剛性と、階数が下がる全境界上の非自明な可換射影で排除しました。 |
| 基点を持つ交代netの全排除 | **M_cycのrigid Schur completionは不存在。** 必要な対称性を持つ候補を転置・変数交換を除き四つに尽くし、Φ階数18/19/20/22と唯一18候補のΨ階数20から全て排除。二次Frobenius completionは存在します。 |
| 二次性だけの十分性 | **否定。** 全支持と巡回次数3–5の二次性を満たす78次元Frobenius代数で、非Koszulな有理数例を構成。両Θは49ですがΨは15/20、第一SerreのExt総次元は `(0,19,288,1366)` です。 |
| 解決済みのfiber | 古典・非零Jordanian第一netのAS completionは各一つ。rank49/26または末端Serre rank1/24/26が必要十分で、左右Noetherianです。 |
| 一般のAS判定 | 3-representation-infiniteness、78次元higher zigzagのKoszul性、4-preprojectiveのbimodule4-CY性と同値。固定netの有限候補ではSerre判定はある有限段で安定しますが、実効・一様上界は未証明です。 |
| 第一Serre条件の縮約 | 下三角6つは二次性、両端2つは二方向の剛性rank26で処理。四対角のExt0/1は自動消滅し、残る内部対角は四次商次元83/183の二条件。上三角6cornerと高次反復は残ります。 |
| 一般の閉軌道fiber | 閉軌道代表がKoszul–ASなら閉rank locus内の同じGIT fiberの全点がAS。代表が左右Noetherianなら全点もそうなります。全ASの半安定性・閉軌道代表へのAS性の特殊化は未証明です。 |
| 形式分類 | 古典点は21変数23二次式のJacobi完備錐の商。Grassmann錐とconic錐、nilradical長385・指数3、全radical・primary分解を決定。 |
| 実際の族・成分 | Jordanian全複素族、古典点を通る113/104次元成分、一般軌道余次元8。Jordanian半安定部分は古典・非零の二軌道。古典GIT fiberの全点に左右Noetherian AS性を得ています。 |
| 古典GIT fiberの全分類 | Jacobi nullconeの代数的付随束としてschemeを同定。被約成分は107次元三つ・103次元一つ。fiber内の全indexed同型類は九つのGrassmann標準形族と古典・非零Jordanianの二点で尽くされます。最大の三族は各A³。全AS locusの被覆やテンソル係数への明示写像は含みません。 |
| 曲面からの構成 | 滑らかな切断への六次元Poisson制限同型、任意の標識付き形式的微分量子化のCartier拡張、正則中心元による切断環の商。非形式的代数化・quantum Serreとの一致・二中心元の同時持上げは未証明です。 |

一般理論は既知です。各具体的帰結の証明・出典を [主稿](papers/nc-v5.tex) に置き、新規性の最終確認は未了としています。
有限条件を通過したこととAS性を区別し、全AS locusや無標識圏を分類済みとはしません。

## 現行資料

| 資料 | 役割 |
| --- | --- |
| [00_research_plan.md](00_research_plan.md) | 最優先目標、達成基準、最短経路、次の着手、一般原則と保存許可。 |
| [papers/nc-v5.tex](papers/nc-v5.tex) | 本文のある日本語LuaLaTeX主原稿。節は `papers/sections/`。 |
| [notes/research_notes.md](notes/research_notes.md) | 研究に有効な例・障害・具体的計算と再開情報。 |
| [notes/literature.md](notes/literature.md) | 一次文献、参照箇所、適用範囲、新規性の未確認点。 |
| [notes/formality_sources.md](notes/formality_sources.md) | 形式変形・量子化の依存と比較。 |
| [docs/reproduction.md](docs/reproduction.md) | 計算・組版方法と実際の検証範囲。 |
| [scripts/analyze_candidate.py](scripts/analyze_candidate.py) | 任意の有理数係数R,Sの有限必要条件・古典型認識。一般AS判定器ではありません。 |

## 再生成と候補の検査

Python 3と [requirements.txt](requirements.txt) の依存を使います。

```sh
python -m pip install -r requirements.txt
python scripts/check_first_net_stability.py
python scripts/check_linear_kernel_extensions.py
python scripts/check_linear_kernel_incidence.py
python scripts/check_serre_corners.py
python scripts/check_quadratic_boundary.py
python scripts/check_cycle_completion.py
python scripts/check_rank_drop_completion.py
python scripts/check_rank_drop_nonsingular.py
python scripts/check_scalar_quotient_completion.py
python scripts/check_cross_quotient_completion.py
python scripts/check_cross_quotient_nonsingular.py
python scripts/analyze_candidate.py --self-check
python scripts/analyze_candidate.py --demo classical
python scripts/analyze_candidate.py --demo quadratic-boundary --first-serre
python scripts/analyze_candidate.py --input candidate.json --first-serre
latexmk -norc -r .latexmkrc papers/nc-v5.tex
```

`candidate.json` は15×5行列 `R` と15×10行列 `S` をキーに持つJSONです。
行は道の順序 `(V0,V1)`、`(V1,V2)`、係数は整数または `"2/3"` のような分数字列を使います。
検査は有理数上で行い、rank18、支持、両netのSchur性と二方向の剛性、巡回次数3–5の二次性を調べます。
第一netの一般rank≤3、禁止された原始核次数型も除外理由として返します。
`--first-serre` は最初の全Serre判定を追加します。一般候補が合格しても高次反復・Noetherian性は未判定と表示します。

PDFとSyncTeXの出力先は `build/`。VS CodeのLaTeX Workshopも同じlatexmk設定を使います。
PDF・中間ファイル・計算ログをGitでは追跡しません。検証した証明と実行した計算の区別は再現手順を参照してください。

全体入口は [research-hub](https://github.com/uedakazushi/research-hub)。他次数のdel Pezzo研究、
nc-mukai-umemura、nc-p3とは分類対象を区別し、他repoの未公表定理への依存はありません。
