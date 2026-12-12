# Noncommutative quintic del Pezzo threefolds

大川新之介・植田一石の共同研究です。

2026-12-12 / v0.613。日本語研究草稿。正本は `main`。

**両方の net の行列式が恒等的に零の場合は、添字付き同型を除き古典型一つです。** 同基点の最後の候補は三重みで直和分解、四重みで非零の平方零自己準同型が生じます。四成分二次核どうしの接合階数は19以上となり、必要な18を満たせません。[証明](papers/sections/boundary_completions.tex) と [再現手順](docs/reproduction.md) を参照してください。

**どちらの net にも左右の線型原始核は現れません。** [主稿の定理 `thm:linear-kernel-complete-exclusion`](papers/sections/cross_quotient_completions.tex) で、分裂商と非分裂商の最後の候補を含む全軌道を排除しました。

片側だけの行列式が恒等的に零なら、その側では左右とも二次核の成分空間が四次元です。相手の可逆な評価を単位行列にすると、接合条件は15次行列の階数8に縮約でき、二係数と交換子の階数の組は、両端の交換を除いて五つに限られます。

**最優先目標は、標準V5型AS-regular Z-algebraの完全分類です。**
再開は [研究方針](00_research_plan.md) から。分類対象は隣接生成数 `(5,3,5,7)`、
二次関係数 `(5,10,5,10)` の標準helix型です。
現在の主軸は、全対象を捉える二net表示から第一関係を固定し、有限個のrigid Schur completionを選別することです。
曲面からのambient構成は有効な補助構成として本文に保持します。

**完全分類は未完成です。** 古典点の形式分類、古典・Jordanian第一net上の全分類、古典GIT fiber内の全indexed同型類は得ていますが、
一般第一netでの候補被覆の具体化、全次数AS認識、左右Noetherian性、古典点を通らない成分と境界が残ります。

異基点の E21・E22 型と同基点型は、第二行列式が零・非零の両方を含めて全排除しました。

## 構造研究の入口

古典GIT fiber全体を含む飽和開近傍では、既約成分はGrassmann型とJordanian型の二つで、特異集合は古典軌道だけです。第三成分はこのfiberのどの点にも接合できません。非零Grassmann九族のうち八族の全点でHH次元は `(1,0,8,13)`、(1,0)型で `(1,1,9,13)`、変形のminiversal baseはそれぞれ滑らかな8・9次元です。古典・Jordanianと合わせ、このfiber内だけで少なくとも四つの導来非同値なtailsを得ます。

一方、scalarを正規化したGIT粗商では、被約形式germはGrassmann錐のPGL2商という八次元の一成分で、二次元の二乗零socleが残ります。同型類の成分と粗商の成分を区別します。**可換点を含む連結成分全体の二成分性は未証明です。** 証明は [古典fiber周囲と粗商](papers/sections/structural_moduli.tex)。

一般AS認識については、構成可能性・Zariski開性・一様有限Serre停止が同値です。一般点がASの各既約閉部分族の稠密開集合で、相対二次双対が右次数付きcoherentで、各閉点で一頂点の整域性または左Noetherian性が成り立てば、一様有限判定が存在します。全候補での仮定の成立と実効上界は未証明です。

片側Noetherianで反対側が次数付きcoherentな標準ASでは、折り畳みは素で、古典商環は斜体上の七次行列環、頂点の階数は (1,2,3,1) です。頂点0または3を経由する非零経路の積は非零です。[一般論の固定版](https://github.com/uedakazushi/as-decidability/tree/883b3fd411c189a763d6d8d7a671779fc76a417f/papers/sections) を使った証明と適用条件は [主稿の有限認識の節](papers/sections/serre_finiteness.tex) にあります。

二netの接合条件は、射影平面上の二つのperfect objectの導来コホモロジーで表せます。全incidenceの有限threadについて、項の次元 `(4,59,100,49)` のKoszul複体がHHを計算します。両netがSchurなら正次数部分は `pgl₃ → Ext¹(F,F)⊕Ext¹(E,E) → Hom(K,Q)`、次元 `(8,52,49)` に縮まり、最後の全Petri写像の余核がHH³です。滑らかな五次曲線上では第二方向の剛性がboundary-Petriの全射性、第一方向の必要条件がtrace-Petriの全射性になります。証明と適用範囲は [Brill–Noether・Petri表示](papers/sections/brill_noether_completion.tex)。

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
| 特異な第一 net | 二次 Frobenius 条件から両 net が brick。一般階数は4以上です。非古典型の行列式零側は、左右の二次核の成分空間がともに四次元の場合に限られます。 |
| 線型原始右核を持つ第一 net | 五つの商型の六次元拡大空間から、43型・3一変数族・1二変数族に分類。接合階数18と両方向の剛性を満たす Schur 対は全ての型で存在しません。対の交換と同時転置で左右と第二 net にも適用できます。 |
| 線型核の最後の排除 | 非分裂二直線商では拡大変形の独立性と同時共役の次元を使います。分裂商の `{3,3}` 型では、二つの核を固定する変形と可換な部分商での次元評価を使います。 |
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
