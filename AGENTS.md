# nc-v5 の作業指示

2026-12-05 / v0.12

## Cloud Codex での自律研究

- Cloud Codex を主たる実行環境とし、完全分類を最優先に自律的に研究する。「続けて」の短い依頼でも最新 main の研究方針から具体的な未解決問題に着手し、計画の提示や既知結果の要約だけで終えない。Chat は独立評価・着想・文献比較の補助に使う。
- 研究の一単位では、着想→証明・厳密計算→反例・特殊境界の検査→独立した論理点検→現行資料への統合→保存を行う。障害があれば方法を変え、別の有効な分類課題も進める。時間・資源の制約や重大な権限・数学的障害で終了する場合は、実際の到達点と次の着手を方針に残す。無期限の実行や自動再起動は仮定しない。
- 個別の completion 排除と、全次数 AS/Noetherian 認識の一般定理、非零 determinant 純層・GIT による構造的短縮を並行して探る。詳細な優先順位は 00_research_plan.md を正本とする。場合分けを増やす前に、共通補題、対称性、反例、被覆の完全性を検討する。必要条件を通過した候補を AS の新例と呼ばない。
- 独立作業を分担できる場合は、数学的仮定と出力を明示して互いに検証させ、同じファイルへの並行書込みを避ける。計算は厳密演算と再生成可能な証明書を用いる。未解決の枝は正確に残し、空の検証や一般点の計算で全境界を処理したとしない。
- Cloud 環境の準備・検査は README の手順に従う。アクセス可能な最新 main を確認し、他の変更を保持する。通常の fast-forward push ができる場合のみ main に反映する。Cloud 側で push が許可されない場合は変更を保持して明示し、利用者が適用可能な差分・コミットを提示する。認証情報をコードやログに保存せず、権限・ネットワーク制限を回避しない。

## 入口と正本

- 全体の入口：[research-hub](https://github.com/uedakazushi/research-hub)。再開時に該当研究の概要、他研究との関係、再開先を確認する。
- 最初に読む研究方針：`00_research_plan.md`。続いて本AGENTS.mdの適用される指示と `notes/research_notes.md`、必要な原稿・検証記録を確認する。
- 主たる公表用原稿：`papers/nc-v5.tex`。リポジトリ直下からの相対パスであり、本文のある主原稿とする。節のソースを別ファイルから読み込んでもよい。独立した別論文には内容を表す名前を付け、役割をREADMEと研究方針に記す。
- 本研究の現行ソース・入力・再現資産の正本はGitHubの `main`。研究以外の日常todoは別に管理する。

共通原則の参照先は [CHATGPT_CUSTOM_INSTRUCTIONS.md](https://github.com/uedakazushi/research-hub/blob/main/CHATGPT_CUSTOM_INSTRUCTIONS.md)。実行に必要な規則は以下にも記載し、hubへ接続できない場合にも対象研究の既存資料に基づく作業と保存を進める。未確認のhub情報は推測しない。

## 研究と執筆

1. 数学的重要性、新規性、理解の深化、応用可能性、正確性、実現可能性から研究全体の価値を最大化する。方針は現在有効な目標、到達基準、成果、核心、次の具体的な課題へ書き換える。一般原則・保存許可と研究固有の計画を分ける。
2. 証明済み、追加仮定付き、証明未完成、予想、計算的観察を区別する。仮定、依存結果、証明の所在、未解決箇所を示す。原稿中の証明、今回の点検、計算、形式証明器、新規性の確認を混同しない。
3. 重要な既知結果と文献情報は一次資料で確認し、Introductionで既存結果との関係を具体的に説明する。他研究から用いる定理にも仮定と出典を付す。未確認の文献内容や新規性を推測しない。
4. 別指定がなければ日本語LuaLaTeXで書く。[論文テンプレート](https://github.com/uedakazushi/research-hub/blob/main/papers/paper-template.tex) と [導入手順](https://github.com/uedakazushi/research-hub/blob/main/papers/README.md) を参考にし、説明文・例を研究内容に置き換える。公表価値のある内容と十分な証明を現行論文に統合し、軽量化のために削らない。主原稿の改名・移動時は分割原稿のroot指定、input、文献、README、研究方針、ビルド・エディタ設定も更新する。
5. 研究ノートは現在有効な知識を整理する。論文外の着想、計算、例、反例、失敗した方法の本質的な障害、再取得困難な情報を保持し、論文の証明は参照する。旧会話、日誌、更新履歴、重複原稿を蓄積しない。
6. 誤りが判明したら、依存する主張と本文・要約・方針を訂正する。有用な反例や障害はノートに保持する。訂正をhubにも反映する。

## 保存と再現

- 現行資料だけで研究を再開できるようにする。必要なソース、入力、証明書、文献情報、依存関係、再現手順を保持する。元資料だけが持つ有用な内容を移行・検証前に失わない。
- 研究の区切りでは、追加の承諾を求めず、必要な通常コミットと `main` へのpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。最新内容と並行変更を保持し、force pushとGitHub Actionsの追加・起動は行わない。
- research-hubの [.latexmkrc](https://github.com/uedakazushi/research-hub/blob/main/.latexmkrc)、[settings.json](https://github.com/uedakazushi/research-hub/blob/main/.vscode/settings.json)、[extensions.json](https://github.com/uedakazushi/research-hub/blob/main/.vscode/extensions.json) を参考に、既存の有効な設定を保持して本研究に合わせる。LuaLaTeX・latexmkとVS CodeのLaTeX Workshopから組版できるようにし、PDFの出力先とSyncTeXを整合させる。program magic commentによるレシピの迂回にも注意する。設定の検査、レシピ相当コマンドの実行、VS Code UIの操作を区別して検証結果を報告する。生成PDF、組版の中間ファイル、キャッシュ、旧版ZIPは原則Gitで追跡しない。数学的内容や検証可能性を損なう削除はしない。
- GitHub管理中はLibraryへの定常的な二重保存やZIP作成は不要。pushできない場合は現行成果を失わないよう緊急保存し、未反映の変更と理由を報告する。Libraryへの別途保存依頼には従う。既存Libraryファイルの削除は明示的な指示なしには行わない。
- 日付・版、ファイル名、参照、記法、主張の状態を整合させる。必要な範囲の組版・検算・参照確認を行い、生成、論理点検、計算、組版、pushの成否を別々に報告する。

## 研究の区切りにresearch-hubを更新する

1. 先に本repoの原稿・研究ノート・研究方針・READMEを現在の内容へ更新して保存する。
2. [research-hub](https://github.com/uedakazushi/research-hub) の最新READMEと適用される指示を読み、本研究の該当項目を更新する。主要到達点、主張の確実性、未解決の核心、次の一手、依存関係、正本・再開先、実際の資料確認日を反映する。誤りの訂正や重要な障害の発見も対象とする。
3. 詳細なtodo・証明・作業履歴をhubへ重複させず、概要と参照先を保つ。実質的な変化がなければ形式的な書換えや日付だけの更新はしない。文書の編集日、コミット日、数学的な検証日を区別する。
4. 他研究の記述と並行変更を保持し、必要な範囲を通常コミットでhubの `main` に反映する。保存された本repoの内容とhubの要約を対応させ、未保存の成果を反映済みと記さない。
5. 本repoの保存とhub更新の成否を別々に確認する。hubにアクセスできない場合や更新が失敗した場合も研究成果を保存し、未反映項目と理由を報告する。指定された公開範囲を維持する。

## この研究固有の優先順位

- 最優先は AS-regular Z-algebra による非可換 quintic del Pezzo 3-fold の定義と分類。数値型の分類、Poisson 構造の分類、形式量子化を、乗法を持つ代数・qgr 圏の大域分類の代わりにしない。
- 完全分類への主軸は第一netと全rigid Schur completionの候補空間。`finite_candidate_space.tex` の準有限・非分岐な候補商と `determinantal_sheaves.tex` の純層・階数境界を入口に、全対象を覆う候補被覆と全次数AS/noetherian認識を進める。候補の有限層別化や一様個数上界の存在を、層・数値上界の列挙や一様Serre停止と混同しない。古典点を通らない成分も対象に含める。
- 二次Frobenius locusでは両netがbrickで、この(5,5)三矢型ではKronecker半安定。一般rank≤3と両側線型核(1,1)は排除済み。rank4の残る五型・非零det純層・両方向剛性rank26を入口にする。第一Serreの下三角6cornerと両端2cornerを処理した後、内部対角の四次商次元83/183と上三角6cornerが残る。U1と全反復を混同しない。
- 線型原始右核を持つSchur第一net自体は、linear_kernel_extensions.texで五商型の全拡大を解き、43個のパラメータを持たない型・3一変数族・1二変数族に完全分類済み。これはAS補完の分類ではない。scalar商2型と非分裂二直線商の(1,2)五型を全排除した後は36型と連続族が残る。まず(1,2)で唯一残る `(f,g)=(0,uw(w−u))` の全completionを処理し、(1,3)へ進む。交差商の証明はcross_quotient_completions.texに置く。拡大分類を繰り返さず、接合写像のblock式と両方向剛性を使う。
- smooth_quotient_completions.texでは単純非零スペクトルの全支持・Cauchy枝を処理し、第二方向の剛性階数が高々24となることを証明した。双対conic因子の排除と接線による正規化により、非零の第二行列式曲線は非被約であることが必要。残る恒等零・非被約の枝を扱い、この必要条件を全smooth商の排除へ一般化しない。rank18・両Schur・全支持でも非二次となる明示例がある。
- 最後の交差商 `(0,uw(w−u))` は、detN=0とN_u可逆の全枝を排除済み。残余はdetN≠0かつN_u非可逆である。第一netの安定化群が第二側のu軸を保つため、座標変更だけでN_u可逆と仮定してはならない。
- scalar商Q=ell I2の基点なし・共通一次因子付きの両軌道には、全rigid Schur/AS completionの不存在を証明済み。M_dropはdetN=0の原始核分類とdetN≠0の全重み付き表示・全成分・全rank-drop境界の排除で閉じている。共通因子付きの軌道は追加導分v∂uで全排除する。同じ次数型の全netへ一般化しない。基点付き交代net M_cycも全rigid Schur/AS completionを持たない。全排除の証明はboundary_completions.texに集約する。M_cycには二次Frobenius completionがあり、全二次条件を満たす非Koszulな有理数例により二次性だけの十分性は否定済み。ただし両剛性またはU1を課した十分性の反例ではない。
- 曲面からのambient構成は有効な補助構成として保持する。全AS対象に滑らかなPoisson切断があるとは仮定しない。形式Cartier対・一つの量子中心元による商と、非形式的代数化・quantum Serreとの比較・二つの量子中心元の同時持上げは別問題である。全分類の被覆・認識を短縮する場合に限って補助構成を優先する。
- 標準 helix (O(-1), U, Q^*, O) の標識を保った分類を先に扱い、その後に標識忘却・mutation・圏同値を扱う。noetherian 性、AS 性、Koszul 性、成長、形式変形、代数化を混同しない。
- papers/nc-v5.tex が本文のある主原稿。notes/literature.md は一次文献と参照箇所、docs/reproduction.md は現在の再現方法・実際の検証範囲を管理する。
- 既知の Poisson 多様体の二成分と自然な Jacobi 方程式のスキーム構造を区別する。形式 AS 比較で証明済みの範囲と大域分類を区別し、未確認の新規性を断言しない。
- 二つの net の有限 incidence は大域的な同型類の還元先であり、全点の AS/noetherian 性を自動的に保証しない。古典点を通る二成分の特定、非常に一般の複素 AS 繊維の存在、共通の Zariski 開集合上の全繊維の認識、全大域成分の分類を区別する。
- 古典・非零 Jordanian 第一関係では全 AS completion の一意性と有限 Serre 判定を得ている。一般第一関係に対する Schur 性・相対剛性・第一 Serre 条件の十分性は未証明であり、この二つの fiber の定理を一般化して使わない。第一関係の認識と、選んだ第二関係まで含む AS 認識を区別する。
- 古典 affine GIT fiber と閉 rank locus の交わりは全点が左右 Noetherian AS であり、equivariant_germ.tex の同変形式比較と自動代数化によりJacobi nullconeの付随束となる。被約成分107次元三つ・103次元一つ、および九つのGrassmann標準形族と古典・非零Jordanianの二点で、そのfiber内の添字付き同型類を尽くす。全AS locusの被覆、他のfiber、テンソル係数への明示写像は未解決である。古典第一netを保つ非二次境界と、M_cycの二次・非Koszul境界は異なる例として保持する。
- 任意のKoszul–AS閉軌道を代表とするGIT fiberは閉rank locus内の全点がASで、Noetherian性も代表の同仮定から従う。全ASの半安定性と閉軌道へのAS性の特殊化は未証明。Kronecker二頂点半安定性をarrow群を含むtensor半安定性に置き換えない。
- Wronski写像の次数42はGrassmann型Poissonデータの有限表示の次数であり、全量子化モジュライの次数ではない。三つの被約nullcone成分は上記の追加比較によって古典GIT fiberへ移せる。固定六重根条件の重複度5,9,5をscheme-theoretic nullconeの重複度と同一視しない。既知の行列・Wronski幾何と本研究の具体的適用を区別する。
- 著者表示は本人の指定を待つ。共同編集権限・公開範囲を数学的共同研究や著者の合意と同一視しない。

