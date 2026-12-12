# 再現手順と現在の検証範囲

2026-12-12 / v0.613。[研究方針](../00_research_plan.md) が再開の入口。

## 線型原始核の全排除（v0.613）

リポジトリ直下で固定依存の Python 3 を使い、assert を有効にして次を実行した。

```bash
python scripts/check_linear_final.py
python scripts/check_linear_kernel_extensions.py
python scripts/check_rank_one_reductions.py
python scripts/check_first_net_stability.py
python scripts/analyze_candidate.py --self-check
latexmk papers/nc-v5.tex
```

- `papers/sections/cross_quotient_completions.tex` の `thm:linear-nonsplit-final`、`thm:split-three-three-excluded`、`thm:linear-kernel-complete-exclusion` が証明の正本。前提は接合階数18、両 Schur、両方向の相対剛性。最後の二型一族までの排除先は `cor:linear-kernel-residual-two-and-one` と v0.506 訂正後の被覆を参照。
- 最初のスクリプトは分裂商と非分裂商の二重根・相異根（λ=3）の代表と転置について、Schur 階数、核次数、判定器の排除理由を検査する。非分裂商の二つの代入、分裂商の交換子と二次式の微分、次元評価も検算した。全パラメータと特殊化を覆う根拠は原稿の論証であり、代表例の判定は回帰テストである。判定器では第一 net の左右どちらかの原始核次数が1なら排除理由に加えた。
- 上記の検算は全て成功。分裂商では二核が交わる場合、可換な部分商での評価の上界と同時共役の可能性を別途点検した。LuaLaTeX で主稿705頁を生成し、SyncTeX の圧縮ファイルを検査した。未解決の参照・引用と欠字はなく、既存の Overfull 16件と hyperref の PDF 文字列警告が残る。旧計算の全再実行、形式証明器、VS Code UI、人による確認、新規性の最終確認は未了。

## 一方だけが特異な場合の交換子階数（v0.612）

リポジトリ直下で Python 3 と SymPy を用いて次の二つを実行した。assert を有効にする。

```bash
python scripts/check_rank_one_reductions.py
python scripts/check_singular_pair.py
```

- 前者は `thm:linear-residual-no-rank-one-commutator` の二つの次元上界列 (8,11,12,8) と (10,13,14,13)、唯一の等号候補 (e,s,t,p,q,z)=(2,3,2,1,2,1)、分裂商の二点での接続恒等式を検算する。角の次元と四成分側の五つの階数の組も列挙する。後者は前版の非可換消去式などの再検算。
- `papers/sections/boundary_completions.tex` の `lem:schur-rank-one-commutator` と `thm:quadratic-four-no-rank-one-commutator`、`papers/sections/cross_quotient_completions.tex` の上三行の変形から `thm:linear-residual-unique-ranks` までの論証を別途点検した。三角化は主稿の `lem:rank-one-commutator-triangularization` に証明がある。係数階数の系も含め、これらの排除は原稿の線形代数による。上記の有限検算だけで全ての候補の不存在や AS 性を判定するものではない。
- `latexmk papers/nc-v5.tex` で主稿700頁と SyncTeX を生成した。未解決の参照・引用と欠字はない。既存箇所の Overfull 16件と hyperref の PDF 文字列警告が残る。全旧計算の再実行、形式証明器、VS Code UI、人による確認、新規性の最終確認は未了。

## 両行列式零の分類と構造定理（v0.611）

リポジトリ直下で Python 3、SymPy、python-flint を使用し、次を実行した。assert を有効にする。

```bash
python scripts/check_coincident_basepoint_six_weights.py
python scripts/check_coincident_basepoint_five_weights.py
python scripts/check_coincident_basepoint_lower_mixed.py
python scripts/check_coincident_basepoint_lower_duality.py
python scripts/check_singular_pair.py
```

- 同基点の混合二階作用の検査に、転置前の59組が二つの次元列のいずれかであり、四重みでは両端の接合階数が2以下であることの照合を加えた。`thm:quadratic-coincident-empty` はこの段階から直接証明でき、後続の転置と個別のイデアル計算は不要である。
- 最後のスクリプトは `lem:quadratic-four-pair` の中央ブロックの行列式の絶対値2と19次小行列式 `(b, -2*a, -1)` を記号計算する。さらに `prop:quadratic-four-regular-compression` の二つの単位ブロックの消去を非可換記号で、Hilbert 行列の逆行列の行列式・対角余因子と t=1 の転置核を有理数上で検算した。
- 線型核の残余二型一族は `cor:linear-kernel-residual-two-and-one` の排除先を照合した。節点値非零の三型・族には v0.506 の訂正後の被覆を使う。従来の全排除の計算証明書を全て再実行したわけではない。
- [as-decidability 固定版 883b3fd411c189a763d6d8d7a671779fc76a417f](https://github.com/uedakazushi/as-decidability/tree/883b3fd411c189a763d6d8d7a671779fc76a417f/papers/sections) の `relative-flatness.tex`（rf-flat の設定）、`relative-cobar.tex`（rc-base）、`flat-one.tex`（fo-growth の前半、fo-quotient、fo-flat、fo-duality、fo-fractions）、`indexed-semiprime.tex`（is-concentration、is-semiprime の証明）を参照。一般論の該当箇所と本稿への適用を点検した。二項係数型だけの経路非消滅定理は適用しない。右次数付き coherent・相対完全性と閉点一頂点の整域性による平坦性、片側 Noetherian・反対側次数付き coherent な標準 AS の商環の証明は `papers/sections/serre_finiteness.tex`。一様有限認識は同節の族に関する仮定付きである。
- `latexmk papers/nc-v5.tex` で LuaLaTeX 組版、`build/nc-v5.pdf`（693頁）と SyncTeX を確認した。未解決参照・引用、欠字はない。既存箇所の Overfull と hyperref の PDF 文字列警告が残る。形式証明器と VS Code UI は未実行。人による確認と新規性の最終確認は未了。

## 既存の個別検査

v0.610 の追加排除はリポジトリ直下で `python scripts/check_coincident_basepoint_lower_incidence.py 0` を実行する。Python 3、SymPy、python-flint、Singular 4.4.1 を使用した。有理数上の Gröbner 基底で重み一の接合ブロックの八次小行列式が全消滅する。引数0で辞書式順序の最初の代表のみを検査する。本版の組版と残る29代表の通し検査は未実施。

v0.609 の同時転置による縮約は `python scripts/check_coincident_basepoint_lower_duality.py` で再現する。第一 net の行列恒等式と基底の重みを厳密に検算し、非半単純型の5組を排除する。残る54組は各型で三重み3代表と四重み7代表に縮約する。LuaLaTeX と latexmk は終了コード0で685頁の PDF と SyncTeX を生成した。最終ログの参照・引用は解決済みで、既存箇所に組版警告が残る。全研究計算の通し検証は未実施。

v0.608 の同基点型の零第二行列式枝の混合二階作用の検査は `python scripts/check_coincident_basepoint_lower_mixed.py` で再現する。二次式の係数行列を行簡約し、関数体上の自己準同型階数で100組を排除する。三型の順に8、9、8候補と18、23、18組を残す。最新版の組版と全研究計算の通し検証は未実施。

v0.607 の同基点型の零第二行列式枝の自己準同型検査は `python scripts/check_coincident_basepoint_lower_schur.py` で再現する。係数比較で34組、関数体階数で87組を排除し、三型の順に22、25、22候補と50、59、50組を残す。最新版の組版と全研究計算の通し検証は未実施。

v0.606 の同基点型の零第二行列式枝の三・四重みの区間被覆は `python scripts/check_coincident_basepoint_lower_weights.py` で再現する。対角一般型、非半単純型、$t=-1$ の順に32、38、30候補と90、110、80組を残す。最新版の組版と全研究計算の通し検証は未実施。

v0.605 の同基点型の零第二行列式枝の五重み排除は `python scripts/check_coincident_basepoint_five_weights.py` で再現する。19候補を区間表示に落とし、接合余次元で10候補、自己準同型の関数体階数で9候補を排除する。最新版の組版と全研究計算の通し検証は未実施。

v0.604 の同基点型の零第二行列式枝の六重み排除は `python scripts/check_coincident_basepoint_six_weights.py` で再現する。唯一の残余支持を定数基底変換で正規化し、接合階数21を検算する。最新版の組版と全研究計算の通し検証は未実施。

v0.603 の同基点型の零第二行列式枝の係数階数検査は `python scripts/check_coincident_basepoint_edge_ranks.py` で再現する。対角一般型、非半単純型、対角型のパラメータが $-1$ の場合で39、64、37候補を残す。共通の最大流検査の抽出後に異基点 E22 型の係数階数検査も再実行した。最新版の組版と全研究計算の通し検証は未実施。

v0.602 の同基点型の零第二行列式枝の重み検査は `python scripts/check_coincident_basepoint_singular_profiles.py` で再現する。対角一般型と非半単純型は各92候補、対角型のパラメータが $-1$ の場合は82候補を残す。共通列挙の変更後に異基点 E22 型の重み検査も再実行した。最新版の組版と全研究計算の通し検証は未実施。

v0.601 の定理 `thm:quadratic-distinct-e22-empty` の零第二行列式枝は `python scripts/check_e22_singular_last_slices.py` で再現する。接合と係数の余次元・必要階数、特殊化自己準同型、束の階数で最後の12組を排除する。`--last-only` は記録済み十二組を入力とする局所検査。v0.602 で候補再生成を含む異基点 E22 型零枝の通し検証を確認した。

v0.600 の異基点 E22 型の零第二行列式枝の自己準同型検査は `python scripts/check_e22_singular_lift_endomorphisms.py` で再現する。三・四重みで各6組、接合階数では2、3代表を残す。独立な束の階数検査は `python scripts/check_e22_singular_lift_pencil_minors.py` で再現する。最新版の組版と全計算の通し検証は未実施。

v0.599 の異基点 E22 型の零第二行列式枝の余次元検査は `python scripts/check_e22_singular_lift_codimension.py` で再現する。有理関数体上の階数と初項の台を計算し、三・四重みで75、37の区間対と階数の組、接合階数では26、13代表を残す。最新版の組版と全計算の通し検証は未実施。

v0.598 の異基点 E22 型の零第二行列式枝の区間分解と開軌道検査は `python scripts/check_e22_singular_lift_chains.py` で再現する。三・四重みで285、246の区間対と階数の組が残り、接合階数は47、29代表。最新版の組版と全計算の通し検証は未実施。

v0.597 の異基点 E22 型の零第二行列式枝の差行列階数検査は `python scripts/check_e22_singular_difference_ranks.py` で再現する。三・四重みで267、151階数割当て、接合階数の47、32代表を残す。最新版の組版と全計算の通し検証は未実施。

v0.596 の異基点 E22 型の零第二行列式枝の二重み排除は `python scripts/check_e22_singular_two_weights.py` で再現する。両端の縮約束と持上げの次元上界により、4代表の27階数割当てを全排除する。最新版の組版と全計算の通し検証は未実施。

v0.595 の行列束と加法持上げの同時次元検査は `python scripts/check_e22_singular_joint_dimensions.py` で再現する。二、三、四重みで27、681、438階数割当てが残り、接合階数代表は4、62、54。直前の個別上界は [v0.594 の保存版](https://github.com/uedakazushi/nc-v5/commit/6b2f44dbd4c06e2631542eafd0751b796b4612e9) で再現できる。最新版の組版・全計算の通し検証は未実施。

v0.593 の異基点 E22 型の零第二行列式枝の五重み排除は `python scripts/check_e22_singular_rank_charts.py` で再現する。五重みは接合余次元と係数支持で全排除し、連結条件後の二から四重みの代表数は6、69、69。最新版の組版と全計算の通し検証は未実施。

v0.592 の命題 `prop:quadratic-distinct-e22-singular-pencil-ranks` は `python scripts/check_e22_singular_pencil_ranks.py` で再現する。行列束、加法持上げ、Schur 条件により159代表が残る。最新版の組版と全計算の通し検証は未実施。

v0.591 の異基点 E22 型の零第二行列式枝の重み候補表と転置恒等式は `python scripts/check_e22_singular_profiles.py` で再現する。全計算と最新版の組版は未確認。

v0.590 の定理 `thm:quadratic-distinct-e21-empty` の零第二行列式枝は `python scripts/check_e21_singular_empty.py` で再現する。転置閉包の有限表を全生成し、その四残余を小行列式による余次元で排除した。

v0.588–0.589 の三重み・六重みの排除は `python scripts/check_e21_singular_extreme_weights.py` で再現する。三重みは一般 Schur 検査で4割当て、小行列式の余次元下界で1割当て、六重みは小行列式と Gröbner 基底の余次元下界で各3割当てを排除する。

v0.587 の命題 `prop:quadratic-distinct-e21-singular-profiles` は `python scripts/check_e21_singular_profiles.py` で再現する。零枝の有限検査は32配置・105階数候補を返し、従来の非零枝の重み検査も再実行した。形式証明器と全計算の通し再実行は未実施。
現在の再現方法と実際の確認範囲を記す。試行履歴は収録しない。

## 構造研究の再現と検証範囲（2026-12-06 / 第1版）

証明の正本は `papers/sections/structural_moduli.tex`、`brill_noether_completion.tex`、`serre_finiteness.tex`。飽和近傍と全九族のHH、粗商の分裂、有限認識の補題、二netの導来コホモロジー・Petri・小さいHH複体について、別担当による論理点検を実施した。これは形式証明器による検証ではなく、既存原稿の全結果を今回再検証したという意味でもない。

repo直下で、Python 3・SymPy・python-flintを用いて実行する。

```sh
python3 scripts/check_jacobi_quotient.py
python3 scripts/check_jacobi_nilpotents.py
python3 scripts/check_petri_hochschild.py
python3 scripts/check_global_recognition.py
```

最初の二本はこの構造研究で有理数上の計算を完走した。`check_jacobi_quotient.py` は次数2–5の重み0・2のMacaulay階数と、独立なSchur character計算から不変nilradicalのHilbert級数 `2t^4` を確認する。`check_jacobi_nilpotents.py` は既存の全重みの階数23/483/5060/33707、六次標準単項式60997、長さ385・冪零指数3の証明書を再検証する。六次以降の消滅への移行には本文のradical生成定理を合わせて使う。

`check_petri_hochschild.py` は古典・Jordanian・二次Frobenius非Koszul境界の三例について、複体の項の次元(4,59,100,49)、二つの複体恒等式、微分階数、および最後のKoszul微分と全接合微分の49×150行列の完全一致を基底変換と全体符号を含めて有理数上で検証する。検証結果は順に微分階数(3,53,26)/(3,55,45)/(3,52,26)、HH=(1,3,21,23)/(1,1,0,4)/(1,4,22,23)。この検算は一般定理の代わりではなく、証明で用いる対応・符号・数値の独立した照合である。既存の `check_global_recognition.py` も分担側で再実行し成功した。一般Grassmannの全Petri階数36は本文のHH定理から従い、今回一般点を数値生成した検算ではない。

構造三節と境界解析コミット `c7f3c66` までを統合した主稿（組版時の表示v0.478）に対し、既存設定の `latexmk papers/nc-v5.tex` が終了コード0で完了した。PDFは616頁、SyncTeXを生成しgzip整合も確認した。未定義参照・未定義引用・文字欠落・TeXエラー・underfullは零で、新三節には組版警告もない。既存 `cross_quotient_completions.tex` にはoverfull hbox七件、旧bf一件・hyperref二件の警告が残る。以後に通常統合した並行境界更新はこの通し組版の確認対象に含めない。

このChatの初期環境にはLaTeX formatと日本語依存がなかったため、既存の互換LuaHBTeX 1.18用format・LuaTeX-ja・HaranoAjiを含む汎用TeX資産を、TEXMF/TEXFORMATSとフォント探索変数で選択した。キャッシュ・出力はrepoのbuild以下に置き、リポジトリのエンジン・ビルド設定は変更していない。通常の整合したTeX Live環境では下記の標準手順を使う。VS CodeのUI操作および形式証明器による確認は実施していない。

## 境界解析の再現資産

v0.546 の命題 `prop:quadratic-basepoint-parabolic-orbits` の矢作用と基点での階数条件は
`PYTHONPATH=scripts python -c 'from check_cross_quotient_completion import check_two_basepoint_net; check_two_basepoint_net()'`
で再現する。行 syzygy の基底変換、二次行列の共役・加算、および跡零の階数二条件を
有理数上の多項式恒等式として検査する。軌道分類と同一基点での非零行列式枝の排除は本文の証明による。


v0.547 の命題 `prop:quadratic-distinct-e22-pencil-bound` の二つの局所 Smith 形も同じ検査で確認する。階数下界と Schur 性による一因子の場合の排除は本文で証明する。v0.548 の命題 `prop:quadratic-distinct-e22-compression` の接合圧縮式は、同じ検査で独立な二次ブロックの有理多項式恒等式として照合する。任意のブロック次元での消去は本文で証明する。v0.549 の系 `cor:quadratic-distinct-e22-saturated-third-root` に用いる二つのブロック恒等式も同じ検査で確認する。核への単射は本文で証明する。v0.550 の命題 `prop:quadratic-distinct-e22-saturated-invertible-u` は三次元補空間上の自己準同型を構成する解析的証明による。v0.551 の命題 `prop:quadratic-distinct-e22-saturated-endpoints-empty` の転置対称性も同じ検査で確認する。残る Jordan 型の自己準同型は本文で構成する。v0.552 の命題 `prop:quadratic-distinct-e22-simple-endpoints` は圧縮行列の二成分、直和分解、階数一自己準同型による解析的証明である。v0.554 の命題 `prop:quadratic-distinct-e22-one-simple-endpoint` では、圧縮行列の像条件と両端の Jordan 空間を用いて共通自己準同型を構成する。v0.555 の系 `cor:quadratic-distinct-e22-saturated-empty` の線型解と矛盾を与える Schur 補行列の成分は同じ検査で確認する。v0.556 の命題 `prop:quadratic-distinct-e22-rank-zero-empty` は二つの固有空間上の外積と階数下界による解析的証明である。v0.557 の命題 `prop:quadratic-distinct-e22-low-rank-cover` では、Jordan ブロックの階数公式、持上げ方程式、圧縮ピボットで有限被覆を証明する。v0.558 の命題 `prop:quadratic-distinct-e22-rank-one-exterior-empty` は係数の行・列階数と最後の直和分解による解析的証明である。v0.559 の命題 `prop:quadratic-distinct-e22-rank-one-empty` は `python scripts/check_e22_rank_one.py` で再現する。v0.560 の命題 `prop:quadratic-distinct-e22-rank-two-endpoints-empty` は `python scripts/check_e22_rank_two_endpoints.py` で再現する。v0.561 の命題 `prop:quadratic-distinct-e22-rank-two-exterior-line-empty` は `python scripts/check_e22_rank_two_exterior_line.py` で再現する。v0.562 の命題 `prop:quadratic-distinct-e22-exterior-jordan-bound` の支持と固有値の検査は `python scripts/check_e22_rank_two_exterior_jordan.py` で再現する。一方向型の変形は本文で構成する。v0.563 の命題 `prop:quadratic-distinct-e22-exterior-jordan-empty` の六固定形の階数は同じスクリプトで再現する。v0.564 の命題 `prop:quadratic-distinct-e22-exterior-repeated-empty` は `python scripts/check_e22_rank_two_exterior_repeated.py` で再現する。v0.565 の命題 `prop:quadratic-distinct-e22-exterior-distinct-bound` の係数イデアルの飽和は `python scripts/check_e22_rank_two_exterior_distinct.py` で再現する。v0.566 の命題 `prop:quadratic-distinct-e22-exterior-distinct-empty` の三多段支持の小行列式恒等式は同じスクリプトで再現する。一方向型の変形は本文で構成する。v0.567 の命題 `prop:quadratic-distinct-e21-v-pivot` の圧縮式は `check_two_basepoint_net()` で検算する。二重み以下の排除は本文の階数計算による。v0.568 の命題 `prop:quadratic-distinct-e21-v-pivot-empty` は圧縮行列の重み別階数と階数一自己準同型による解析的証明である。v0.569 の命題 `prop:quadratic-distinct-e21-weighted-profiles` の次元・階数候補は `python scripts/check_e21_weighted_profiles.py` で再現する。v0.570 の命題 `prop:quadratic-distinct-e21-differential-support` の成分支持検査も同じスクリプトで再現する。v0.571 の命題 `prop:quadratic-distinct-e21-determinant-minor-bounds` の混合行列式項と三角小行列の下界も同じスクリプトで再現する。v0.572 の命題 `prop:quadratic-distinct-e21-seven-weights-empty` は `python scripts/check_e21_seven_weights.py` で再現する。v0.573 の命題 `prop:quadratic-distinct-e21-six-weights-refined` は `python scripts/check_e21_six_weights.py` で再現する。v0.574 の命題 `prop:quadratic-distinct-e21-six-weights-empty` では、六残余支持の共通関係を同じ検査で確認し、二族の有理関数体上の微分階数を `python scripts/check_e21_six_tangent.py` で再現する。v0.575 の命題 `prop:quadratic-distinct-e21-open-orbits-empty` の整数接合階数は `python scripts/check_e21_open_orbits.py` で再現する。v0.576 の命題 `prop:quadratic-distinct-e21-coefficient-ranks` の係数ブロック階数の検査は `python scripts/check_e21_coefficient_ranks.py` で再現する。v0.577 の命題 `prop:quadratic-distinct-e21-rank-stratum-support` の零ブロック、階数層次元と微分支持の条件も同じスクリプトで再現する。v0.578 の命題 `prop:quadratic-distinct-e21-rank-stratum-open` の固定階数層上の有理数評価も同じスクリプトで再現する。v0.579 の命題 `prop:quadratic-distinct-e21-differential-capacities` の第二微分の容量検査も同じスクリプトで再現する。v0.580 の命題 `prop:quadratic-distinct-e21-transpose-symmetry` の定数行列恒等式と代表数は `python scripts/check_e21_transpose_symmetry.py` で再現する。v0.581 の命題 `prop:quadratic-distinct-e21-rank-stratum-endomorphism-bounds` の自己準同型方程式の階数上界は `python scripts/check_e21_rank_stratum_bounds.py` で再現する。v0.582 の命題 `prop:quadratic-distinct-e21-endomorphism-flow` の自己準同型方程式の最大流検査も同じスクリプトで再現する。v0.583 の命題 `prop:quadratic-distinct-e21-three-weights-empty` は `python scripts/check_e21_three_weights.py` で再現する。固定形だけなら同スクリプトの `check_fixed_form()` を実行する。v0.584 の命題 `prop:quadratic-distinct-e21-rank-stratum-schur` は `python scripts/check_e21_rank_stratum_schur.py` で再現する。v0.585 の命題 `prop:quadratic-distinct-e21-rank-chart-codimension` は `python scripts/check_e21_rank_chart_codimension.py` で再現する。v0.586 の命題 `prop:quadratic-distinct-e21-regular-empty` の最後の五割当ては `python scripts/check_e21_last_regular.py` で再現する。五割当ての完全な列挙は直前の余次元検査による。全計算・組版の再実行は行っていない。

v0.499 の命題 `prop:cross-nodal-value-weight-three-normalized` は `python scripts/check_cross_nodal_weight_three.py` で再現する。重み三の二配置について零重み係数を正規化し、圧縮接合小行列式と微分で全五十六場合を排除する。

v0.500 の命題 `prop:cross-nodal-split-weight-three-normalized` は同じスクリプトで再現する。分裂二次型の重み三を29プロファイルから8プロファイルまで絞り、残る17のブロック階数の場合を照合する。

v0.501 の命題 `prop:cross-nodal-weight-three-localized` は `python scripts/check_cross_nodal_weight_three_localized.py` で再現する。行列式の各係数を順に可逆化して接合階数を検査し、最初の二型・族の各一配置と、第三型の正規化四場合を排除する。v0.502 では第三型の正規化17場合に同じ検査を適用し、五場合の排除と残る12場合の配置・プロファイル・ブロック階数を照合する。v0.503 は最初の二型・族の重み三の各一候補を、四項以下の圧縮小行列式による部分イデアルの局所化で追加排除する。入力の候補は上記の重み三のスクリプトが検証する。

v0.504 の命題 `prop:cross-nodal-weight-three-schur` は `python scripts/check_cross_nodal_weight_three_schur.py` で再現する。零重み係数との可換条件の解空間に残る二矢の次数一の自己準同型方程式を課し、上側接合小行列式による簡約で正規化16場合を排除する。

v0.505 の命題 `prop:cross-nodal-weight-four-normalized` は `python scripts/check_cross_nodal_weight_four.py` で再現する。重み四の被覆を再集計し、零重み係数を正規化した接合ブロックと微分を簡約して、最初の二型・族の各八プロファイルおよび第三型の六プロファイルを排除する。

v0.505 の命題 `prop:cross-nodal-weight-five-normalized` は `python scripts/check_cross_nodal_weight_five.py` で再現する。重み五の零重み係数の全隣接ブロックを正階数に限定し、第一・第二型の残余が空で第三型が五配置・六プロファイルであることを照合する。

v0.545 の命題 `prop:cross-nodal-three-root-cubic-empty` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "three roots"` で再現する。
最後のチャートでは両軸での消滅を課し、可逆な非軸評価で上端二次ブロックを相似変換する。
二つの区間正規形の各五場合を検査し、パラメータ反転で残る評価も排除する。
三根族の重み三の被覆は `(0, 0, 0)`。

v0.544 の命題 `prop:cross-nodal-three-root-cubic-inversion` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "three roots"` で再現する。
パラメータ反転の行列恒等式を検算し、三評価の二区間正規形をそれぞれ因子分岐で検査する。
三根族の重み三の被覆上界は `(1, 1, 1)`。

v0.543 の命題 `prop:cross-nodal-first-cubic-factored` は同じ重み三の二型指定で再現する。
軸での消滅を課した区間正規形の接合イデアルを可約な基底要素の各因子で分岐し、
各葉を階数条件で検査する。二重根型の被覆は `(0, 0, 0)`、三根族は `(3, 3, 3)`。

v0.542 の命題 `prop:cross-nodal-first-cubic-axis-vanishing` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "double root" --model "three roots"` で再現する。
両軸での消滅を確定し、残る評価の区間正規形に既知の消滅条件を加える。
被覆上界は二重根型 `(1, 1, 2)`、三根族 `(3, 3, 5)`。

v0.541 の命題 `prop:cross-nodal-three-root-quartic-factors` と
系 `cor:cross-nodal-three-root-quartic-empty` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "three roots"` で再現する。
最後のチャートでは $u=1$ の五評価 $w=1,-1,2,-2,3$ の区間正規形を
$\lambda(\lambda-1)$ を可逆化して排除した。
三根族の重み四の被覆は `(0, 0, 0)`。

v0.540 の命題 `prop:cross-nodal-double-cubic-interval-schur` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "double root"` で再現する。
追加の三チャートの全24区間正規形で、自己準同型の階数開条件を接合条件に加えて検査した。
被覆上界は `(2, 2, 3)`。

v0.539 の命題 `prop:cross-nodal-three-root-quartic-parameter-open` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "three roots"` で再現する。
二チャートの十評価正規形を $\lambda(\lambda-1)$ の可逆化後に検査し、被覆を `(1, 1, 1)` に絞る。

v0.538 の命題 `prop:cross-nodal-first-cubic-interval` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "double root" --model "three roots"` で再現する。
区間正規化し、二重根型は148場合、三根族はパラメータを変数に含む140場合を有理数上で排除した。
各型の被覆上界は `(3, 4, 6)`。

v0.537 の命題 `prop:cross-nodal-double-quartic-empty` と `prop:cross-nodal-three-root-quartic-interval` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "double root" --model "three roots"` で再現する。
二重根型の最後のチャートは一成分の値を二通りに分けて排除した。
三根族の十五チャートの排除はパラメータを変数に含む有理数上の多項式計算であり、被覆上界は `(3, 3, 3)`。

v0.536 の命題 `prop:cross-nodal-double-quartic-interval` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "double root"` で再現する。
十七チャートの五評価を偶数区間に正規化した110場合を有理数上の Gröbner 基底で排除し、
二重根型の重み四は一チャートに限られる。

v0.535 の命題 `prop:cross-nodal-split-quartic-interval-empty` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "split quadratic"` で再現する。
残る十四チャートの五評価を偶数区間で正規化し、全80場合を SymPy と Singular の有理数上の計算で排除した。
分裂二次型の重み四の被覆は `(0, 0, 0)`。

v0.534 の命題 `prop:cross-nodal-split-cubic-empty` は同じ重み三のコマンドで再現する。
最後のチャートの八区間正規形を調べ、従来の検査で残る四場合では、
余因子で評価した圧縮接合微分の必要階数の小行列式を全て簡約する。
分裂二次型の重み三の被覆は `(0, 0, 0)`。

v0.533 の命題 `prop:cross-nodal-split-cubic-interval-cover` は同じ重み三のコマンドで再現する。
可逆な各評価で $N_0$ と評価した重み一の矢を道型の偶数区間の直和に同時正規化する。
追加排除は六チャートの四評価、各二区間正規形の全48場合で、SymPy と Singular の有理数上の計算で照合した。
残る被覆上界は `(1, 1, 1)`。

v0.532 の命題 `prop:cross-nodal-split-cubic-full-derivative` は同じ重み三のコマンドで再現する。
圧縮接合小行列式をすべて課した追加の一チャートについて、三つの評価では重み一の圧縮接合微分が零、
残る評価では射影微分の階数が不足することを有理数上の Gröbner 基底で確認した。被覆上界は `(4, 5, 7)`。

v0.531 の命題 `prop:cross-nodal-split-cubic-two-middle-profiles` は同じ重み三のコマンドで再現する。
追加の二チャートの四評価開集合を射影微分と圧縮接合微分の階数で検査した。
Singular の有理数上の Gröbner 基底による検算と既存一覧の照合で、被覆上界は `(4, 5, 8)`。

v0.530 の命題 `prop:cross-nodal-split-cubic-weight-one-derivative` は同じ重み三のコマンドで再現する。
第一の追加チャートでは三次行列式の四評価すべてで必要階数一の重み一の圧縮接合微分が消え、
第二の追加チャートでは射影微分が必要階数に達しない。有理数上の Gröbner 基底で確認した。被覆上界は `(4, 7, 10)`。

v0.529 の命題 `prop:cross-nodal-joint-derivatives` は同じ重み三のコマンドで再現する。
追加の八チャートを項数六以下の圧縮接合条件と三次行列式の四評価で調べ、
射影した微分の階数と圧縮微分を用いて排除する。
分裂二次型の被覆上界は `(4, 9, 12)`。八チャートの判定は Singular の有理数上の Gröbner 基底でも確認し、既存の候補一覧と照合した。

v0.528 の命題 `prop:cross-nodal-joint-coordinate-support` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "split quadratic"` で再現する。
分裂二次型の配置・接合階数列・正規化チャートの上界は `(6, 14, 20)`。
座標集合への核の射影次元の上限も使う。列挙時に組み立てた重み別行列と微分方向を
後続のチャート検査に渡す。重み二の12配置で個別構成と一致することを照合した。

v0.527 の命題 `prop:cross-nodal-compress-projected-coordinate` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "double root" --model "three roots"` と
`python scripts/check_cross_nodal_connected.py --weight 3 --model "split quadratic"` で再現する。
重み四の二重根型・三根族は各 `(8, 15, 18)`、重み三の分裂二次型は `(7, 15, 21)`。
前者は各評価開集合で一座標を除いた行列を圧縮し、射影座標の必要階数を調べる。

v0.526 の命題 `prop:cross-nodal-first-quartic-local-derivative` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "double root" --model "three roots"` で再現する。
二重根型と三根族の配置・接合階数列・正規化チャートの数は各 `(9, 16, 19)`。
追加チャートの五評価開集合を有理数上で確認した。三根族では接合行列を再圧縮する。

v0.525 の命題 `prop:cross-nodal-cross-degree-rank-bound` は
`python scripts/check_cross_nodal_connected.py --weight 3 --weight 4 --model "split quadratic"` と
`python scripts/check_cross_nodal_connected.py --weight 4` で再現する。
分裂二次型の重み三と四は順に `(7, 16, 22)`、`(7, 10, 14)`。二重根型と三根族の重み四は各 `(9, 17, 20)`。
重み四の分裂二次型では、次数−1のブロックの三列に関する三次小行列式を次数−2の上限条件と直接照合する。

v0.524 の命題 `prop:cross-nodal-split-six-term-local` は
`python scripts/check_cross_nodal_connected.py --weight 3 --weight 4 --model "split quadratic"` で再現する。
分裂二次型の配置・接合階数列・正規化チャートの数は、重み三で `(7, 17, 24)`、重み四で `(7, 11, 15)`。
項数六以下の圧縮接合小行列式、評価後の再圧縮、圧縮微分を検査する。

v0.523 の命題 `prop:cross-nodal-split-quartic-local-incidence` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "split quadratic"` で再現する。
分裂二次型の配置・接合階数列・正規化チャートの数は `(8, 16, 20)`。
評価開集合ごとに接合行列の成分を簡約して定数ピボットを再度除去し、残る小行列式を加えてから圧縮微分を検査する。

v0.522 の命題 `prop:cross-nodal-split-quartic-degree-zero-schur` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "split quadratic"` で再現する。
分裂二次型の配置・接合階数列・正規化チャートの上界は `(10, 18, 22)`。
追加の一配置では次数二の圧縮微分と、スカラーの自己準同型を残した次数零の必要階数七を検査する。

v0.521 の命題 `prop:cross-nodal-additional-graded-derivatives` は
`python scripts/check_cross_nodal_connected.py --weight 3` と
`python scripts/check_cross_nodal_connected.py --weight 4 --model "split quadratic"` で再現する。
重み三の二重根型と三根族はそれぞれ `(8, 19, 26)` と `(8, 18, 25)`。
重み四の分裂二次型は `(11, 23, 27)`。
次数一の自己準同型方程式の七次小行列式、および必要階数一の圧縮微分を検査する。

v0.520 の命題 `prop:cross-nodal-split-cubic-combined-opens` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "split quadratic"` で再現する。
分裂二次型の配置・接合階数列・正規化チャートの数は `(7, 17, 25)`。
接合小行列式の共通因子の割り切り、重み別 Schur 条件、四点評価における圧縮微分を検査する。

v0.519 の命題 `prop:cross-nodal-split-cubic-compressed-derivatives` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "split quadratic"` で再現する。
分裂二次型の配置・接合階数列・正規化チャートの数は `(8, 22, 30)`。
追加の六チャートでは圧縮した核と余核に微分を評価し、次数一または二で必要な階数一を検査する。

v0.518 の命題 `prop:cross-nodal-cubic-incidence-factor` は
`python scripts/check_cross_nodal_connected.py --weight 3` で再現する。
配置・接合階数列・正規化チャートの数は二重根型と三根族で各 `(8, 20, 28)`、分裂二次型で `(8, 25, 36)`。
分裂二次型の二チャートでは、次数−3の圧縮接合ブロックの必要階数の小行列式に共通する因子の割り切りを実行時に確認する。

v0.517 の命題 `prop:cross-nodal-cubic-compressed-derivative` は
`python scripts/check_cross_nodal_connected.py --weight 3` で再現する。
配置・接合階数列・正規化チャートの数は二重根型と三根族で各 `(8, 21, 30)`、分裂二次型 `(8, 26, 38)`。
二重根型と三根族の各二チャートでは次数一の微分を圧縮した核と余核で評価し、分裂二次型では二チャートに項数八以下の接合小行列式を用い、一チャートで階数下限を検査する。

v0.516 の命題 `prop:cross-nodal-quartic-three-roots-final-chart` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "three roots"` で再現する。
三根族の配置・接合階数列・正規化チャートの数は `(10, 18, 21)`。
追加チャートでは五点すべてで、圧縮接合階数の上限と非零評価を課した環で射影微分の必要条件を検査する。

v0.515 の命題 `prop:cross-nodal-quartic-full-rank` は
`python scripts/check_cross_nodal_connected.py --weight 4` で再現する。
二重根型、三根族、分裂二次型の順に `(10, 18, 21)`、`(11, 19, 22)`、`(12, 26, 31)`。
最初の二型では定数ピボット圧縮後の上限階数小行列式を全て加え、分裂二次型の一チャートでは項数六以下を用いる。
すべての計算は SymPy と有理数係数で再現できる。

v0.514 の命題 `prop:cross-nodal-quartic-rank-lower` は
`python scripts/check_cross_nodal_connected.py --weight 4 --model "split quadratic"` で再現する。
配置・接合階数列・正規化チャートの順に `(13, 27, 32)`。
同スクリプトは、累積源次元とずらした累積標的次元が一致する箇所で第二行列式を分割して評価する。

v0.513 の命題 `prop:cross-nodal-quartic-refined` は
`python scripts/check_cross_nodal_connected.py --weight 4` で再現する。
配置・接合階数列・正規化チャートの順に、二重根型と三根族は各 `(11, 20, 23)`、分裂二次型は `(13, 28, 33)`。

v0.512 の命題 `prop:cross-nodal-split-cubic-schur` は
`python scripts/check_cross_nodal_connected.py --weight 3 --model "split quadratic"` で再現する。
分裂二次型で `(8, 28, 41)` を得る。三チャートで次数二の正方ブロックの行列式を可逆化し、別の五チャートで必要階数の小行列式を簡約する。共通因子が得られた場合は可逆化し、三次行列式の四つの評価開集合を調べる。

v0.511 の命題 `prop:cross-nodal-connected-weight-two-empty` は
`python scripts/check_cross_nodal_connected.py --weight 2` で再現する。
三型・族とも出力の配置・階数列・チャート数は `(0, 0, 0)`。
最後の分裂二次型チャートで次数二の必要階数が2であること、および簡約した全二次小行列式が指定因子で割り切れることも実行時に確認する。

v0.506 では零次小行列式を1に修正した。旧版の節点値非零型の候補数を固定したスクリプトの一部は、修正版で旧被覆にない候補が現れるためアサーションが失敗する。旧被覆を使った全排除の再検証が必要である。重み五は再検証済みで、二重根型・三根族の初期被覆は3配置・6候補と3配置・7候補になり、いずれもその後の検査で全排除される。修正済みの被覆と命題 `prop:cross-nodal-connected-blocks` の適用は `python scripts/check_cross_nodal_connected.py` で調べられる。このスクリプトは冒頭で零次小行列式と階数零の座標射影の回帰を検査し、その後に修正済みの被覆を全列挙する。v0.507 は `python scripts/check_cross_nodal_torus.py` の全重みの初期被覆を更新した。重み二は `python scripts/check_cross_nodal_weight_two.py` で従来の個別排除を再証明し、`python scripts/check_cross_nodal_connected.py --weight 2` で訂正後の残余を照合する。v0.508 の命題 `prop:cross-nodal-corrected-connected` は `python scripts/check_cross_nodal_connected.py` で全重みを再計算する。最初の二型・族の重み三の個別排除は `python scripts/check_cross_nodal_weight_three_localized.py` で再検証する。指定した重みや型だけを検算する場合は `--weight`・`--model` を用いる。行列式係数で局所化した追加検査には `--localized` を用いる。v0.509 の命題 `prop:cross-nodal-corrected-localized-three` の指定した39場合は `python scripts/check_cross_nodal_connected.py --verify-localized-three` で再現する。v0.510 の命題 `prop:cross-nodal-higher-pencil-evaluations` は `python scripts/check_cross_nodal_connected.py --weight 4 --weight 5` で再現する。重み四・五の評価をそれぞれ五点・六点で行い、各評価値の因子を可逆化する。分裂二次型の重み五の最後の正規化では、次数−3の自己準同型方程式の行列式も可逆化する。

v0.498 の系 `cor:cross-nodal-value-weight-two-excluded` は `python scripts/check_cross_nodal_weight_two.py` で再現する。先頭列の比例と比例定数の条件を有理数上で検算し、前段に残った配置の全二十場合を排除する。

v0.497 の命題 `prop:cross-nodal-value-weight-two-normalized` は `python scripts/check_cross_nodal_weight_two.py` で再現する。重み二の候補を再集計し、正規化した小行列式から二枝への分割を検算し、全八場合を排除する。

v0.496 の命題 `prop:cross-nodal-value-expanded-cofactor` は
`python scripts/check_cross_nodal_torus.py` で再現する。先行する検査を通った候補で、
小行列式イデアルを拡張し、指定階数と第一拡大の余因子評価を再検査する。

v0.495 の系 `cor:cross-product-distinct-roots-excluded` は手計算で再現する。二次元の不変部分空間と商に圧縮接合を分け、接合を保ったまま係数二乗の跡を動かす。

v0.494 の命題 `prop:cross-product-distinct-roots-rank-two-noninvariant-primary` は手計算で再現する。非零固有値を動かす接合保持変形を元の混合点で再正規化し、係数と固有射影に関する跡の微分を評価する。

v0.493 の系 `cor:cross-product-distinct-roots-rank-two-invariant-excluded` は手計算で再現する。接合を係数の核の内部で表示し、交換子階数ごとに接合階数十八を保って $P$ の跡を動かす。

v0.492 の命題 `prop:cross-product-distinct-roots-rank-two-invariant-singular` は手計算で再現する。二次元商で接合を保つ列変形を行い、元の混合点で正規化し直した係数の跡・行列式を比較する。

v0.491 の系 `cor:cross-product-distinct-roots-regular-pencil-excluded` は手計算で再現する。核で割った二次元商で積の核を固定し、交換子像を保つ列変形と、圧縮接合の核での純粋方向を検査する。

v0.490 の系 `cor:cross-product-distinct-roots-rank-two-noninvariant-regular-excluded` は手計算で再現する。積像に値を取る階数一変形が積と接合階数を保ち、係数の跡を動かすことを確認する。

v0.489 の系 `cor:cross-product-distinct-roots-rank-three-all-excluded` は手計算で再現する。交換子像が生成する平面を係数が保つことを示し、その制限の階数で分岐する。接合を保つ二つの変形はいずれも $B$ の特性多項式を動かす。

v0.488 の系 `cor:cross-product-distinct-roots-three-two-semisimple-invariant-excluded` は手計算で再現する。交換子像とその $P$ による像が張る平面を使って正規形を得て、二次の行列式を固定しながら $P$ の跡を動かす。

v0.487 の命題 `prop:cross-product-distinct-roots-three-two-semisimple-structure` は手計算で再現する。巡回跡と積階数を使い、対角化可能な非零側では圧縮接合式を二つの固有空間に射影して固有値を動かす。

v0.486 の系 `cor:cross-product-distinct-roots-three-two-zero-pair-all` は手計算で再現する。非零側の $P$ の階数ごとに積の核を求め、圧縮接合を零側と非零側の一次元商で評価し、非零固有値を動かす。

v0.485 の系 `cor:cross-product-distinct-roots-three-two-zero-pair-mixed-excluded` は手計算で再現する。非零側の $P$ の像と核が等しい場合と異なる場合に分け、基底での接合式を保ちながら跡または同時共役で不変な比例係数を動かす。

v0.484 の系 `cor:cross-product-distinct-roots-three-two-zero-pair-mixed-vanishing` は手計算で再現する。非零側の二つの対角成分で分岐し、積の核の基底で圧縮接合を評価する。最後の枝で非零固有値を変形し跡を動かす。

v0.483 の系 `cor:cross-product-distinct-roots-three-two-zero-pair-nonzero-regular` は手計算で再現する。非零側の交換子像を法として圧縮接合を評価し、跡と行列式の一次条件に沿って特性多項式を変形する。

v0.482 の命題 `prop:cross-product-distinct-roots-three-two-zero-pair-mixed` は手計算で再現する。巡回跡と圧縮接合式を用い、交換子が非零一般化固有空間を消す場合に、その空間の $P$ による像を決定する。

v0.481 の系 `cor:cross-product-distinct-roots-three-two-zero-pair-invariant-excluded` は手計算で再現する。圧縮接合を零側と非零側の商に射影し、非零側の係数の跡を変える接合保持変形を構成する。

v0.479 の命題 `prop:cross-product-distinct-roots-three-two-zero-pair-invariant` は手計算で再現する。不変な交換子像に沿う商に微分を射影し、特異束では非零固有値を動かしてから元の混合点で正規化し直す。

v0.478 の系 `cor:cross-product-distinct-roots-three-two-zero-triple-all` は二枝を手計算の接合保持変形で排除し、残る正規形を `python scripts/check_cross_singular_middle_tangent.py` で検査する。零でない跡の微分を持つ接方向を混合直線の全百五組で有理数上で確認した。

v0.477 の系 `cor:cross-product-distinct-roots-three-two-middle-excluded` は `python scripts/check_cross_singular_middle_tangent.py` で再現する。二十五組で接合階数十八、右核から余核への微分零、係数 $B$ の跡の微分一を有理数上で確認した。

v0.476 の命題 `prop:cross-product-distinct-roots-three-two-middle-normal` は手計算で再現する。積の核で純粋な $b$ 方向と圧縮接合を評価し、零側の Jordan 基底変換で係数を正規化する。

v0.475 の系 `cor:cross-product-distinct-roots-three-two-zero-triple-regular` は手計算で再現する。積の核の三本の基底で圧縮接合を評価し、接合を保って非零固有値を動かす。跡の変化で基底変換の接方向を排除する。

v0.474 の命題 `prop:cross-product-distinct-roots-three-two-middle` は手計算で再現する。巡回跡で交換子が三次鎖の下二段を消すことを示し、積の階数と接合式を非零固有空間への成分ごとに評価する。

v0.473 の系 `cor:cross-product-distinct-roots-three-two-zero-triple` は手計算で再現する。零側の型 $(3,1)$ で交換子像が不変なら、零側と非零側の固有直線を別々に調べ、積の核で二つの純粋な $a$ 方向の独立性を検査する。

v0.472 の系 `cor:cross-product-distinct-roots-three-two-zero-double` は手計算で再現する。$B^2$ が階数一なら交換子像がその像と一致し、純粋な $a_0$ 方向の微分が零になる。

v0.471 の二つの系 `cor:cross-product-distinct-roots-three-one-left-kernel` と `cor:cross-product-distinct-roots-three-one-all-excluded` は手計算で再現する。圧縮接合式で積像を $I-sB$ の像に入れ、共通左核を強制する。逆順積と共通核の情報から積像の $B$ 不変性を得て矛盾を導く。

v0.470 の系 `cor:cross-product-distinct-roots-three-one-reverse-and-kernel` は手計算で再現する。純粋な $b$ 方向の値域から逆順積の像を直線に限定し、固有空間の単射性と両立しない枝を排除する。圧縮接合と二次元商で係数像の交わりを求める。

v0.469 の命題 `prop:cross-product-distinct-roots-three-one-pencil-kernel` は手計算で再現する。$P$ を $\ker B$ に値を取る項と階数一項に分け、特異束の有理関数体上の核を求める。固有空間が二次元の場合は左右の固有ベクトルと Schur 性を使う。

v0.468 の系 `cor:cross-product-distinct-roots-three-one-regular-excluded` は手計算で再現する。正則束で $B(\ker(BP))$ が $\operatorname{im}B$ に等しいことを使い、交換子像と二次元商を決めて純粋な $b$ 方向を消す。

v0.467 の系 `cor:cross-product-distinct-roots-three-one-excluded` は手計算で再現する。係数像の交わりが交換子像だけの場合は純粋な $a_1$ 方向を、それより大きい場合は二次元商の特性多項式で純粋な $b$ 方向を消す。

v0.466 の命題 `prop:cross-product-distinct-roots-three-one-singular` は手計算で再現する。係数像の交わりと Schur 性から零側の Jordan 型を絞り、圧縮接合の像の逆像に $B(I-sB)$ または $B^2$ が入る枝を排除する。

v0.465 の系 `cor:cross-product-distinct-roots-three-one-regular` は手計算で再現する。正則束で積像が $B$ の核に入る場合と入らない場合に分け、純粋な拡大方向を圧縮接合の核と余核で評価する。

v0.464 の命題 `prop:cross-product-distinct-roots-three-one-image` は手計算で再現する。積階数一で交換子の像を決め、共通自己準同型と接合の商への射影から零固有値部分を制約する。

v0.463 の系 `cor:cross-product-distinct-roots-rank-three-semisimple-zero` は手計算で再現する。積の核を非零固有値部分に射影し、二次元不変部分空間で交換子と拡大方向を評価する。

v0.462 の命題 `prop:cross-product-distinct-roots-rank-two-noninvariant` は手計算で再現する。積像の非不変性と $P$ の核への接合制限から逆順積の階数と核を求め、共通自己準同型から $P$ の階数を制限する。

v0.461 の命題 `prop:cross-product-distinct-roots-rank-two-product` は手計算で再現する。二つの純粋な拡大方向の始域と値域を比較し、積像の非不変性から交換子階数一を排除する。

v0.460 の系 `cor:cross-product-distinct-roots-nilpotent-three-one-reverse` と `cor:cross-product-distinct-roots-nilpotent-excluded` は手計算で再現する。逆順積の二階数層で接合を保つ変形を作り、基底変換の接方向と比較する。

v0.460 の命題 `prop:cross-product-distinct-roots-nilpotent-three-one-p-rank` は手計算で再現する。逆順積の二階数に分け、圧縮接合を $P$ の核または $B$ の核に制限する。

v0.458 の補題 `lem:cross-product-distinct-roots-invertible-kernel` と系 `cor:cross-product-distinct-roots-nilpotent-three-one-upper` は手計算で再現する。$P$ が $B$ の核を可逆に保つとき、純粋な拡大方向が接合の像に入ることを確認する。

v0.457 の命題 `prop:cross-product-distinct-roots-nilpotent-three-one` は手計算で再現する。積像の上段を交換子の行空間で排除し、下段では巡回跡と共通自己準同型を使う。

v0.456 の系 `cor:cross-product-distinct-roots-nilpotent-rank-three-excluded` は手計算で再現する。四次鎖における積の像を三位置に分け、圧縮接合と共通自己準同型の不存在を適用する。

v0.455 の系 `cor:cross-product-distinct-roots-nilpotent-three-two-excluded` は手計算で再現する。積の像を三つの位置に分け、共通自己準同型と圧縮接合を照合する。

v0.454 の系 `cor:cross-product-distinct-roots-nilpotent-three-commutator` は手計算で再現する。階数一交換子を二つの冪零 Jordan 型で調べ、四次鎖の場合は積の階数が一であることを各行に適用する。

v0.453 の系 `cor:cross-product-distinct-roots-nilpotent-four-excluded` の有限計算は `python scripts/check_cross_nilpotent_four_tangent.py` で再現する。十正規形で接合階数と、跡が非零の係数変形の左右核評価を有理数上で確認する。

v0.452 の命題 `prop:cross-product-distinct-roots-nilpotent-four-zero` は手計算で再現する。末端対角零の正規形で商の核を求め、拡大微分と接合条件を評価する。系 `cor:cross-product-distinct-roots-nilpotent-four-equal` では一致枝の共通自己準同型を直接検算する。

v0.451 の命題 `prop:cross-product-distinct-roots-nilpotent-four` は手計算で再現する。四次鎖上の交換子の位置を分け、積の階数と二次商上の巡回ベクトルで絞る。系 `cor:cross-product-distinct-roots-nilpotent-four-nonzero` では接合を保つ変形と基底変換の接方向を比較する。

v0.450 の系 `cor:cross-product-distinct-roots-nilpotent-rank-two` は手計算で再現する。三次 Jordan 鎖で積の核を求め、二つの純粋な拡大方向が交換子の余核で従属することを確認する。系 `cor:cross-product-distinct-roots-nilpotent-three-two` では型 $(3,2)$ の中心化代数に関する既出の議論を適用する。

v0.449 の命題 `prop:cross-product-distinct-roots-product-two-invariant` は手計算で再現する。二・三次元の核で純粋な拡大方向を評価し、階数一交換子から像の不変性を得る。

v0.448 の系 `cor:cross-product-distinct-roots-mixed-rank-four-excluded` は手計算で再現する。共通自己準同型の不存在で固有値と固有空間の次元を決め、交換子の成分と不変商の可逆性を比較する。

v0.447 の命題 `prop:cross-product-distinct-roots-rank-four-cyclic` は手計算で再現する。純粋な拡大方向で像の独立性を得て、圧縮接合の核で交換子の像を比較する。

v0.446 の系 `cor:cross-product-distinct-roots-zero-block-two-excluded` は手計算で再現する。純粋な拡大方向から三本の独立性を得て、巡回跡からの不変部分空間と比較する。

v0.445 の命題 `prop:cross-product-distinct-roots-zero-block` は手計算で再現する。圧縮接合を零一般化固有空間への商に射影し、一次・二次の係数形と行列式の分解を確認する。系 `cor:cross-product-distinct-roots-zero-block-invertible` では二次可逆枝の拡大微分が二次元空間を経由することを確認する。

v0.444 の命題 `prop:cross-product-distinct-roots-mixed-rank-four` は手計算で再現する。二つの拡大方向を交換子の余核で評価し、階数一の交換子の像を中心化代数との巡回跡で制限する。

v0.443 の系 `cor:cross-product-distinct-roots-mixed-zero` は手計算で再現する。特異束で積が零の場合を、$B$ の零固有値部分の半単純性により二分し、余分な拡大微分核を求める。

v0.442 の命題 `prop:cross-product-distinct-roots-mixed` は手計算で再現する。六点ずつの格子で可逆点を取り、左右核と六拡大方向を評価して圧縮式を導く。

v0.441 の系 `cor:cross-product-distinct-roots-rank-three-p` は手計算で再現する。圧縮接合を $P$ の核に制限し、共通自己準同型の消滅から係数の像の交差次元を求める。

v0.440 の系 `cor:cross-product-distinct-roots-zero-product` は手計算で再現する。積が零なら圧縮接合の核が $B^2$ の核に含まれることを使う。

v0.439 の系 `cor:cross-product-distinct-roots-rank-four` は手計算で再現する。階数四の場合に $P$ の核で圧縮接合を評価し、$B$ の核の包含から余分な拡大微分核を得る。系 `cor:cross-product-distinct-roots-rank-one` では階数一の係数を列と行の積に分け、拡大方向の従属性を調べる。

v0.438 の命題 `prop:cross-product-distinct-roots-initial` は手計算で再現する。商 block の右核と拡大 block の第二列を比較し、正則な $(u,w)$ 行列束では六拡大方向を圧縮して評価する。

v0.437 の系 `cor:cross-coupled-distinct-roots-excluded` は手計算で再現する。残る二つの積像の位置で拡大微分の余分な核をそれぞれ構成する。

v0.436 の命題 `prop:cross-coupled-distinct-roots-four-product` は手計算で再現する。積像を四次鎖の一段に正規化し、交換子の行空間と加法持上げの左固有汎関数を確認する。

v0.435 の命題 `prop:cross-coupled-distinct-roots-three-two-bottom` および系 `cor:cross-coupled-distinct-roots-three-two-excluded` は手計算で再現する。二本の Jordan 鎖の底に積像がある両場合を排除し、残る場合は交換子の行空間から二次元核の不変性を得る。

v0.434 の系 `cor:cross-coupled-distinct-roots-square-excluded` は手計算で再現する。鎖の二段目で接合を評価して積の核を求め、第一方向の剛性と照合する。$(3,2)$ には既出の階数一交換子の排除を再利用する。

v0.433 の系 `cor:cross-coupled-distinct-roots-four-upper` は手計算で再現する。三段目は積の核上で純粋な拡大方向を評価し、二段目の末端対角非零の場合は商の二次 Jordan 鎖に接合多項式を適用する。

v0.432 の命題 `prop:cross-coupled-distinct-roots-four-position` は手計算で再現する。交換子像を Jordan 鎖の一段に正規化し、底の場合を拡大微分で排除し、残る場合の超対角成分を Jacobi 恒等式から求める。

v0.431 の補題 `lem:cross-coupled-distinct-roots-small-invariant-kernel` と系 `cor:cross-coupled-distinct-roots-three-two-square` は手計算で再現する。二次元核の最小多項式で拡大微分の従属を示し、各 Jordan 鎖間の準同型で交換子の支持を調べる。

v0.430 の系 `cor:cross-coupled-distinct-roots-three-excluded` は手計算で再現する。共通自己準同型から $P$ の三次部分空間での可逆性を得て、四次部分空間上の核の包含と照合する。

v0.429 の系 `cor:cross-coupled-distinct-roots-mixed-excluded` と命題 `prop:cross-coupled-distinct-roots-bottom-product` は手計算で再現する。長さ三の鎖の底のベクトルを $P$ で逆像に持ち上げて接合条件と加法持上げを比較し、零枝では交換子の像と積の像を比較する。

v0.428 の系 `cor:cross-coupled-distinct-roots-product-kernel` は手計算で再現する。左固有汎関数の式で共通核直線を得て、接合条件と階数一の共通自己準同型の排除から像を決める。

v0.427 の命題 `prop:cross-coupled-distinct-roots-product-line` は手計算で再現する。Jordan 基底で積の像を正規化し、二つの積の持上げ交換子と行空間の階数を照合する。

v0.426 の系 `cor:cross-coupled-distinct-roots-kernel` は手計算で再現する。$P$ の核上での接合写像の値と純粋な拡大方向を比較し、直前の命題の可逆制限と合わせる。

v0.425 の命題 `prop:cross-coupled-distinct-roots-three-one` は手計算で再現する。混合成分が非零の枝で $P$ の像と $B$ の像を直和にし、圧縮接合の核で三つの純粋な拡大方向が従属することを確認する。

v0.424 の系 `cor:cross-coupled-distinct-roots-three-square` は手計算で再現する。中心化代数との巡回跡で階数一の交換子を第二行に絞り、二次部分空間への制限と純粋な拡大方向を照合する。

v0.423 の系 `cor:cross-coupled-distinct-roots-zero-product` は手計算で再現する。$BP=0$ のとき圧縮接合写像の像が $\ker B/\operatorname{im}[P,B]$ を満たすことと、純粋な $b_0$ 方向も同じ商に入ることを確認する。

v0.422 の系 `cor:cross-coupled-distinct-roots-regular` は手計算で再現する。階数一の交換子の支持を巡回跡で制限し、唯一の段差の両端二場合を四次 Jordan block 上の持上げ方程式で排除する。

v0.421 の命題 `prop:cross-coupled-distinct-roots` は手計算で再現する。六点での正規化、左右核による接合の圧縮、六拡大方向の評価、五次の冪零 Jordan 分割を順に確認する。

v0.420 の命題 `prop:cross-nodal-value-enlarged-minor-ideal` は
`python scripts/check_cross_nodal_torus.py` で再現する。最大三十六式を選んだ
接合小行列式イデアルで、前段を通過した候補を再検査する。

v0.419 の命題 `prop:cross-nodal-value-extension-cofactors` は
`python scripts/check_cross_nodal_torus.py` で再現する。第一拡大の五方向に
限定した支持と余因子評価の階数を検査する。

v0.418 の命題 `prop:cross-nodal-value-reduced-projection` は
`python scripts/check_cross_nodal_torus.py` で再現する。イデアル簡約後の
行・列削除と小行列式の消滅を両方向の微分支持に反映する。

v0.417 の命題 `prop:cross-nodal-value-projected-polynomial` は
`python scripts/check_cross_nodal_torus.py` で再現する。核・余核の座標別支持と
小行列式イデアルによる行列式係数の余りを検査する。

v0.416 の命題 `prop:cross-nodal-value-determinant-support` は
`python scripts/check_cross_nodal_torus.py` で再現する。接合小行列式から
得る零単項式で第二行列式の支持を検査する。

v0.415 の命題 `prop:cross-nodal-value-torus-cover` は
`python scripts/check_cross_nodal_torus.py` で再現する。
v0.414 の全配置の再集計も正常終了し、残余が零であることを確認した。

v0.414 の命題 `prop:cross-vw-u-square-w-final-layout-complete` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_final_layout_complete; check_final_layout_complete()'`
で最後の九係数空間の自己準同型階数を検算する。全配置の候補集計は
`python scripts/check_cross_vw_u_square_w_ideals.py` で再現し、残余は零である。

v0.413 の命題 `prop:cross-vw-u-square-w-final-layout-degree-zero-six` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_final_layout_degree_zero_six; check_final_layout_degree_zero_six()'`
で自己準同型階数と有理関数体上の第二接合微分の階数二十四を検算する。

v0.412 の命題 `prop:cross-vw-u-square-w-final-layout-degree-zero-five` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_final_layout_degree_zero_five; check_final_layout_degree_zero_five()'`
で各係数空間の自己準同型階数を検算する。

v0.411 の命題 `prop:cross-vw-u-square-w-early-source-late-target` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_early_source_late_target; check_early_source_late_target()'`
で各係数空間の自己準同型階数を検算する。

v0.410 の命題 `prop:cross-vw-u-square-w-central-double-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_central_double_final; check_central_double_final()'`
で係数空間の自己準同型階数と固定形の接合階数十九を検算する。

v0.409 の命題 `prop:cross-vw-u-square-w-central-double-extremes` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_central_double_extremes; check_central_double_extremes()'`
で次数マイナス一・零の小行列式と六場合の自己準同型階数を検算する。

v0.408 の命題 `prop:cross-vw-u-square-w-low-source-u-row` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_low_source_u_row; check_low_source_u_row()'`
で次数零の小行列式と圧縮式、六場合の自己準同型階数を検算する。

v0.407 の命題 `prop:cross-vw-u-square-w-gap-final-source-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_gap_final_source_two; check_gap_final_source_two()'`
で次数マイナス二の行列式と四場合の自己準同型階数を検算する。

v0.406 の命題 `prop:cross-vw-u-square-w-gap-double-last-source` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_gap_double_last_source; check_gap_double_last_source()'`
で接合小行列式、零枝の階数と五場合の自己準同型方程式の階数を検算する。

v0.405 の命題 `prop:cross-vw-u-square-w-gap-high-target` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_gap_high_target; check_gap_high_target()'`
で接合行列の圧縮と小行列式、六場合の自己準同型方程式の階数を検算する。

v0.404 の命題 `prop:cross-vw-u-square-w-gap-doubled-source` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_gap_doubled_source; check_gap_doubled_source()'`
で中央係数が可逆な四場合の自己準同型階数と、階数一の場合の小行列式を検算する。

v0.403 の命題 `prop:cross-vw-u-square-w-gap-low-source` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_gap_low_source; check_gap_low_source()'`
で次数マイナス二の圧縮式と八場合の自己準同型方程式の階数を検算する。

v0.402 の命題 `prop:cross-vw-u-square-w-two-doubled-targets` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_doubled_targets; check_two_doubled_targets()'`
で二配置の小行列式と四場合の自己準同型方程式の階数を検算する。

v0.401 の命題 `prop:cross-vw-u-square-w-doubled-low-target` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_doubled_low_target; check_doubled_low_target()'`
で次数マイナス二の圧縮、次数マイナス一・零の小行列式と六場合の自己準同型方程式の階数を検算する。

v0.400 の命題 `prop:cross-vw-u-square-w-doubled-low-source` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_doubled_low_source; check_doubled_low_source()'`
で次数マイナス一・零の圧縮式と七場合の自己準同型方程式の階数を検算する。

v0.399 の命題 `prop:cross-vw-u-square-w-doubled-low-middle` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_doubled_low_middle; check_doubled_low_middle()'`
で次数マイナス一の圧縮式と五場合の自己準同型方程式の階数を検算する。

v0.398 の命題 `prop:cross-vw-u-square-w-isolated-low-row` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_isolated_low_row; check_isolated_low_row()'`
で八場合の自己準同型方程式の階数を検算する。

v0.397 の命題 `prop:cross-vw-u-square-w-gap-split-tail` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_gap_split_tail; check_gap_split_tail()'`
で次数マイナス二・マイナス一の圧縮式を検算する。

v0.396 の命題 `prop:cross-vw-u-square-w-three-top-rows` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_three_top_rows; check_three_top_rows()'`
で次数マイナス一・零の圧縮式と固定二形の自己準同型階数を検算する。

v0.395 の命題 `prop:cross-vw-u-square-w-rectangular-staircase-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_rectangular_staircase_final; check_rectangular_staircase_final()'`
で固定七形の自己準同型階数を検算する。

v0.394 の命題 `prop:cross-vw-u-square-w-rectangular-staircase-six` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_rectangular_staircase_six; check_rectangular_staircase_six()'`
で上端二列の独立・従属を覆う十一標準形の自己準同型階数を検算する。

v0.393 の命題 `prop:cross-vw-u-square-w-rectangular-staircase-five` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_rectangular_staircase_five; check_rectangular_staircase_five()'`
で固定六形の自己準同型階数を検算する。

v0.392 の命題 `prop:cross-vw-u-square-w-rectangular-staircase-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_rectangular_staircase_two; check_rectangular_staircase_two()'`
で圧縮ブロック、第二行列式と固定四形の自己準同型階数を検算する。

v0.391 の命題 `prop:cross-vw-u-square-w-staircase-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_staircase_final; check_staircase_final()'`
で次数マイナス一の圧縮式と固定二形の自己準同型階数を検算する。

v0.390 の命題 `prop:cross-vw-u-square-w-staircase-independent-top` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_staircase_independent_top; check_staircase_independent_top()'`
で圧縮ブロックと固定六形の自己準同型階数を検算する。

v0.389 の命題 `prop:cross-vw-u-square-w-one-middle-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_one_middle_final; check_one_middle_final()'`
で次数零の二つの圧縮式と、上側係数が階数一の場合の第二行列式を検算する。

v0.388 の命題 `prop:cross-vw-u-square-w-one-middle-two-profiles` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_one_middle_two_profiles; check_one_middle_two_profiles()'`
で接合ブロック・第二行列式・固定三形の自己準同型階数を検算する。

v0.387 の命題 `prop:cross-vw-u-square-w-two-row-tail-independent-six` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_row_tail_independent_six; check_two_row_tail_independent_six()'`
で固定七形の自己準同型階数を検算する。

v0.386 の命題 `prop:cross-vw-u-square-w-two-row-tail-independent-five` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_row_tail_independent_five; check_two_row_tail_independent_five()'`
で固定四形の自己準同型階数を検算する。

v0.385 の命題 `prop:cross-vw-u-square-w-two-row-tail-independent-four` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_row_tail_independent_four; check_two_row_tail_independent_four()'`
で次数マイナス一の接合ブロックと標準形の自己準同型階数を検算する。

v0.384 の命題 `prop:cross-vw-u-square-w-two-row-tail-four` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_row_tail_four; check_two_row_tail_four()'`
で固定五形の自己準同型階数と第二接合微分階数を検算する。

v0.383 の命題 `prop:cross-vw-u-square-w-two-row-tail-six` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_row_tail_six; check_two_row_tail_six()'`
で固定形の自己準同型階数と第二接合微分階数を検算する。

v0.382 の命題 `prop:cross-vw-u-square-w-two-row-tail-five` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_row_tail_five; check_two_row_tail_five()'`
で次数零の接合ブロックと固定境界の自己準同型階数を検算する。

v0.381 の命題 `prop:cross-vw-u-square-w-three-row-tail` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_three_row_tail; check_three_row_tail()'`
で接合ブロックと固定境界の自己準同型階数を検算する。

v0.380 の命題 `prop:cross-vw-u-square-w-separated-tails-six` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_separated_tails_six; check_separated_tails_six()'`
で接合ブロックと固定四形の自己準同型階数を検算する。

v0.379 の命題 `prop:cross-vw-u-square-w-separated-tails-five` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_separated_tails_five; check_separated_tails_five()'`
で接合ブロックと第二行列式を検算する。

v0.378 の命題 `prop:cross-vw-u-square-w-lowest-w-row` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_lowest_w_row; check_lowest_w_row()'`
で五標準形の自己準同型階数と、最後の標準形の第二接合微分階数を検算する。

v0.377 の命題 `prop:cross-vw-u-square-w-gap-weight` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_gap_weight; check_gap_weight()'`
で接合ブロックと正規化後の第二行列式を検算する。

v0.376 の命題 `prop:cross-vw-u-square-w-doubled-weight-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_doubled_weight_final; check_doubled_weight_final()'`
で接合ブロックと固定三形の自己準同型階数を検算する。

v0.375 の命題 `prop:cross-vw-u-square-w-full-positive-block` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_full_positive_block; check_full_positive_block()'`
で五つの接合ブロックを検算する。

v0.374 の命題 `prop:cross-vw-u-square-w-three-row-middle` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_three_row_middle; check_three_row_middle()'`
で中央出側三次元の配置の五つの接合ブロックと第二行列式を検算する。

v0.373 の命題 `prop:cross-vw-u-square-w-two-row-head` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_rank_one_tail_five, TWO_ROW_HEAD; check_rank_one_tail_five(TWO_ROW_HEAD)'`
で上端二行の配置の五つの接合ブロックを検算する。

v0.372 の命題 `prop:cross-vw-u-square-w-rectangular-rank-one-tail` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_rank_one_tail_five, RECTANGULAR_RANK_ONE_TAIL; check_rank_one_tail_five(RECTANGULAR_RANK_ONE_TAIL)'`
で長方形係数の五つの接合ブロックを検算する。

v0.371 の命題 `prop:cross-vw-u-square-w-rank-one-tail-five` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_rank_one_tail_five; check_rank_one_tail_five()'`
で階数矛盾に使う五つの接合ブロックを検算する。

v0.370 の命題 `prop:cross-vw-u-square-w-two-dimensional-ends` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_square_w_ideals import check_two_dimensional_ends; check_two_dimensional_ends()'`
で圧縮ブロックと三標準形の自己準同型階数を検算する。

v0.369 の二命題 `prop:cross-vw-u-w-square-quartic-final-layout-third-four-fourth-two` と
`prop:cross-vw-u-w-square-quartic-final-layout-last` は、共通核基底における圧縮式を
`check_quartic_final_layout_rank_two_blocks` で検算する。対象二層の登録は
`scripts/check_cross_vw_u_w_square_rank_strata.py` の四次列挙に反映する。

v0.368 の命題 `prop:cross-vw-u-w-square-quartic-final-layout-third-five-fourth-one` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_final_layout_rank_two_third_five_fourth_one; check_quartic_final_layout_rank_two_third_five_fourth_one()'`
で固定枝の全係数方向の第二接合微分階数を検算する。

v0.367 の命題 `prop:cross-vw-u-w-square-quartic-final-layout-third-four-fourth-one` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_final_layout_rank_two_fourth_one; check_quartic_final_layout_rank_two_fourth_one()'`
で固定枝の全係数方向の第二接合微分階数を検算する。

v0.366 の命題 `prop:cross-vw-u-w-square-quartic-final-layout-rank-two-blocks` と
`prop:cross-vw-u-w-square-quartic-final-layout-rank-two-third-three` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_final_layout_rank_two_blocks; check_quartic_final_layout_rank_two_blocks()'`
で共通核基底における五層の圧縮式を検算する。

v0.365 の命題 `prop:cross-vw-u-w-square-quartic-final-layout-rank-three-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_final_layout_rank_three_final; check_quartic_final_layout_rank_three_final()'`
で、最後の固定形における全係数方向の第二接合微分の階数を検算する。

v0.364 の命題 `prop:cross-vw-u-w-square-quartic-final-layout-second-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_final_layout_second_two; check_quartic_final_layout_second_two()'`
で、固定五枝における全係数方向の第二接合微分の階数を検算する。

v0.363 の命題 `prop:cross-vw-u-w-square-quartic-final-layout-common-kernel` と
`prop:cross-vw-u-w-square-quartic-final-layout-first-invertible` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_final_layout_common_kernel; check_quartic_final_layout_common_kernel()'`
で、九層の共通核と階数三正規化の圧縮接合式を検算する。

v0.362 の命題 `prop:cross-vw-u-w-square-quartic-final-layout-rank-one` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_final_layout_rank_one; check_quartic_final_layout_rank_one()'`
で、階数一正規化の全圧縮ブロックと二つの二次因子への行列式の分解を検算する。

v0.361 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_final; check_quartic_bordered_two_final()'`
で、六つの固定正規形における全係数方向の第二接合微分の階数を検算する。

v0.360 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-second-three-third-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_second_three_third_two; check_quartic_bordered_two_second_three_third_two()'`
で、四つの固定正規形における全係数方向の第二接合微分の階数を検算する。

v0.359 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-second-third-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_second_third_two; check_quartic_bordered_two_second_third_two()'`
で、固定三正規形の全係数方向における第二接合微分の階数を検算する。

v0.358 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-third-two-boundary` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_two_one_ranks; check_quartic_bordered_two_two_one_ranks()'`
で検算した圧縮式から、中央第一係数の最終列と末端係数の制約を証明する。

v0.357 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-zero-d-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_zero_d_final; check_quartic_bordered_two_zero_d_final()'`
で、固定枝の負重み自己準同型方程式と、全係数方向における第二接合微分の階数を検算する。

v0.356 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-zero-d` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_two_one_ranks; check_quartic_bordered_two_two_one_ranks()'`
の圧縮式を使い、中央二次因子の係数比を保たない階数層内変形を証明する。

v0.355 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-fourth-one` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_fourth_one; check_quartic_bordered_two_fourth_one()'`
で、第三接合ブロックの射影と固定枝の重み $-2$ の自己準同型方程式を検算する。

v0.354 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-two-one-ranks` と
`prop:cross-vw-u-w-square-quartic-bordered-two-zero-central` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_two_one_ranks, check_quartic_bordered_two_zero_central; check_quartic_bordered_two_two_one_ranks(); check_quartic_bordered_two_zero_central()'`
で五層の圧縮接合ブロック、第二行列式、固定枝の負重み自己準同型方程式を検算する。

v0.353 の命題 `prop:cross-vw-u-w-square-quartic-bordered-two-one-one-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_one_one_final; check_quartic_bordered_two_one_one_final()'`
で、圧縮接合ブロックと固定正規形の負重み自己準同型方程式を検算する。

v0.352 の二命題 `prop:cross-vw-u-w-square-quartic-bordered-two-third-three` と
`prop:cross-vw-u-w-square-quartic-bordered-two-zero-head` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_bordered_two_third_three; check_quartic_bordered_two_third_three()'`
で、対象三層の圧縮ブロックと行列式を検算する。

v0.351 の命題 `prop:cross-vw-u-w-square-quartic-head-final-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_two_linear_head_final_two; check_quartic_two_linear_head_final_two()'`
で、最後の二層の比例中間係数による圧縮階数式を検算する。

v0.350 の命題 `prop:cross-vw-u-w-square-quartic-head-second-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_two_linear_head_second_two; check_quartic_two_linear_head_second_two()'`
で、中間係数が独立な場合の三つの固定正規形の重み零の自己準同型階数を検算する。

v0.349 の命題 `prop:cross-vw-u-w-square-quartic-head-third-one-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_two_linear_head_third_one_final; check_quartic_two_linear_head_third_one_final()'`
で、中間二列が独立となる二つの固定正規形の重み零の自己準同型階数を検算する。

v0.348 の命題 `prop:cross-vw-u-w-square-quartic-head-third-one-fixed` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_two_linear_head_third_one_fixed; check_quartic_two_linear_head_third_one_fixed()'`
で、第三ブロックが階数一である二つの固定枝の重み零の自己準同型方程式を検算する。

v0.347 の命題 `prop:cross-vw-u-w-square-quartic-two-linear-head-rank-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_two_linear_head_rank_two; check_quartic_two_linear_head_rank_two()'`
で、正規化 $(1,2)$ の五層の圧縮接合ブロックと第二行列式を検算する。

v0.346 の命題 `prop:cross-vw-u-w-square-quartic-two-linear-head` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_two_linear_head; check_quartic_two_linear_head()'`
で、二つの一次因子を持つ配置の正規化 $(1,1)$ の二層の圧縮接合ブロックと行列式を検算する。

v0.345 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_one_one_final; check_quartic_double_pencil_one_one_final()'`
で、最後の枝の圧縮式と重み $-1$ の自己準同型方程式を検算する。

v0.344 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-third-four` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_one_one_third_four; check_quartic_double_pencil_one_one_third_four()'`
で、下側第一係数が階数一の枝の第三ブロックをその核により圧縮する式を検算する。

v0.343 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-zero-row` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_one_one_zero_row; check_quartic_double_pencil_one_one_zero_row()'`
で、残る二層の第2行が零の枝の第三ブロックの射影を検算する。

v0.342 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-fourth-three` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_one_one_fourth_three; check_quartic_double_pencil_one_one_fourth_three()'`
で、第2行が零の境界での第三接合ブロックの射影を検算する。

v0.341 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-one-one-fourth` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_one_one_fourth; check_quartic_double_pencil_one_one_fourth()'`
で、正規化 $(1,1)$ の三層の圧縮接合ブロックと行列式を検算する。

v0.340 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-last` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_last; check_quartic_double_pencil_last()'`
で三つの固定枝の負重み自己準同型方程式を検算する。分母が現れる枝では
その分母が非零であることを証明中で確認する。

v0.339 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-last-lower-rank` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_last_lower_rank; check_quartic_double_pencil_last_lower_rank()'`
で圧縮ブロックと、下側第一係数が零である枝の負重み自己準同型を検算する。

v0.338 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-fourth-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_fourth_two; check_quartic_double_pencil_fourth_two()'`
で下側第二係数の可逆・特異の両固定枝の自己準同型方程式を検算する。

v0.337 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-minimal-third` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_minimal_third; check_quartic_double_pencil_minimal_third()'`
で下側第一係数が非零冪零となる固定枝の自己準同型方程式を検算する。

v0.336 の命題 `prop:cross-vw-u-w-square-quartic-double-pencil-lower-rank` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_double_pencil_lower_rank; check_quartic_double_pencil_lower_rank()'`
で二層の圧縮ブロック、行列式と、下側第一係数が零である固定枝の
自己準同型方程式の階数を検算する。

v0.335 の命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-final` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_proportional_tail_final; check_quartic_proportional_tail_final()'`
で、第一係数を単位行列にした二つの枝の自己準同型方程式の階数を検算する。

v0.334 の命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-invertible` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_proportional_tail_invertible; check_quartic_proportional_tail_invertible()'`
で、二つの固定枝の重み零の自己準同型方程式の階数を検算する。

v0.333 の命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-rank-two` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_proportional_tail_rank_two; check_quartic_proportional_tail_rank_two()'`
で、固定枝における重み $-2$ の自己準同型方程式の階数を検算する。

v0.332 の命題 `prop:cross-vw-u-w-square-quartic-proportional-tail-open` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_proportional_tail_open; check_quartic_proportional_tail_open()'`
で三つの圧縮接合階数層のブロックと行列式を検算する。

v0.331 の命題 `prop:cross-vw-u-w-square-quartic-two-linear-tail` は
`PYTHONPATH=scripts python -c 'from check_cross_vw_u_w_square_components import check_quartic_two_linear_tail; check_quartic_two_linear_tail()'`
で圧縮接合ブロックと行列式の二次・一次因子への分解を検算する。

v0.330 の命題 `prop:cross-vw-u-w-square-quartic-bordered-rank-one-terminal` は成分検算で確認する。末端スカラーを持つ階数一・一正規化の圧縮接合ブロックと行列式を検査する。

v0.329 の命題 `prop:cross-vw-u-w-square-quartic-bordered-terminal-companion` は成分検算で確認する。末端スカラーが自由な族を含め、局所化と逆代入、行列式および固定族の階数を検査する。

v0.328 の命題 `prop:cross-vw-u-w-square-quartic-bordered-terminal-scalar` は成分検算で確認する。先頭・末端行対の標準形、末端スカラー対の局所化、逆代入と固定族の階数を検査する。

v0.327 の命題 `prop:cross-vw-u-w-square-quartic-three-rows-terminal-scalar` は成分検算で確認する。末端スカラーを持つ三層の行列式と圧縮ブロックの等式を検査する。

v0.326 の命題 `prop:cross-vw-u-w-square-quartic-three-by-four-rank-two` は成分検算で確認する。共通核を持つ標準形で圧縮ブロックを算出し、第二行列の拡大が接合階数を保つことを検査する。

v0.325 の命題 `prop:cross-vw-u-w-square-quartic-three-by-four-rank-one` は成分検算で確認する。$3\times4$ 行列束の共通核、定数ピボット圧縮後のブロックと行列式の分解を検査する。

v0.324 の命題 `prop:cross-vw-u-w-square-quartic-two-pencil-rank-one-boundary` は成分検算で確認する。階数一の中間写像が定める直線を保つ標準形で、局所化、変形の逆代入、固定族の接合階数を検査する。

v0.323 の命題 `prop:cross-vw-u-w-square-quartic-two-pencil-rank-two-boundary` は成分検算で確認する。第二端点が可逆な場合の相似標準形と、全端点が特異な場合の階数上界を検査する。

v0.322 の命題 `prop:cross-vw-u-w-square-quartic-two-pencil-endpoints` は成分検算で確認する。二つの正規化で可逆端点を持つ枝の局所化、逆代入と階数を確認する。

v0.321 の命題 `prop:cross-vw-u-w-square-quartic-rank-two-quotient-final` は成分検算で確認する。共通核直線を持つ三つの端点形で、局所化、変形の逆代入、固定族の接合・微分階数を検査する。

v0.320 の命題 `prop:cross-vw-u-w-square-quartic-rank-two-quotient-companion` は成分検算で確認する。第一端点が階数二の各枝と両端点が階数一の場合について、局所化と上限階数式への逆代入を確認する。

v0.319 の命題 `prop:cross-vw-u-w-square-quartic-rank-two-quotient` は成分検算で確認する。四次二層の独立末端形と共通核条件を Gröbner 簡約し、行列式の分解を検査する。

v0.318 の命題 `prop:cross-vw-u-w-square-last-cubic-final` は成分検算で確認する。独立な末端行対を含む各標準形で、局所化、変形の代入と固定族の接合階数を検査する。

v0.317 の命題 `prop:cross-vw-u-w-square-last-cubic-rank-eight` は成分検算で確認する。先頭三形と末端二形の局所化、変形の代入、固定族の接合・微分階数を検査する。

v0.316 の命題 `prop:cross-vw-u-w-square-last-cubic-rank-seven` は成分検算で確認する。独立な先頭行対の局所化、四つの比例形の変形、固定二枝の接合微分階数を検査する。

v0.315 の命題 `prop:cross-vw-u-w-square-last-cubic-proportional-rows` は成分検算で確認する。比例行対の各標準形について、局所化、変形の逆代入と接合微分階数を検査する。

v0.314 の命題 `prop:cross-vw-u-w-square-last-cubic-independent-rows` は成分検算で確認する。独立な末端行対の局所化と、一層の独立な先頭行対で行列式・逆代入・微分階数を検査する。

v0.313 の命題 `prop:cross-vw-u-w-square-last-cubic-second-endpoint` は成分検算で確認する。第二端点が可逆な場合の三つの相似標準形を局所化と接合微分で検査する。

v0.312 の命題 `prop:cross-vw-u-w-square-last-cubic-singular-endpoints` は成分検算で確認する。両端特異の標準形で局所化、逆代入、接合階数と接合微分階数を検査する。

v0.311 の命題 `prop:cross-vw-u-w-square-last-cubic-first-endpoint` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。二階数層の三標準形で接合条件の必要性と十分性を確認する。

v0.310 の命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-proportional-tail` は同じ成分検算で確認する。残る五枝の局所化、変形の代入、固定三枝の微分階数を検査する。階数候補の集計は `python scripts/check_cross_vw_u_w_square_rank_strata.py`。

v0.309 の命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-zero-tail` は同じスクリプトで検算する。変形の代入と固定二枝の第二方向の接合微分階数を確認する。

v0.308 の命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-boundary` は同じスクリプトで検算する。比例する先頭列対の Schur 階数と、独立な末端列対の上限階数式・行列式を確認する。

v0.307 の命題 `prop:cross-vw-u-w-square-both-bordered-rank-two-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。先頭と末端の列対の各標準形で、上限階数式の帰結と自己準同型階数を確認する。

v0.306 の命題 `prop:cross-vw-u-w-square-both-bordered-companion-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。前命題と同じ標準形で、上限階数イデアルの等号、階数一の表示による行列式の変動、固定五枝の自己準同型階数を確認する。

v0.305 の命題 `prop:cross-vw-u-w-square-both-bordered-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。先頭列と末端行列束の標準形で、上限階数イデアルの等号、第二行列式を動かす代入、固定境界の自己準同型階数を確認する。

v0.304 の命題 `prop:cross-vw-u-w-square-rank-one-middle-final-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。先頭と末端の正規形でイデアルの等号、第二行列式の変動と固定二枝の自己準同型階数を確認する。

v0.303 の命題 `prop:cross-vw-u-w-square-rank-one-middle-companion-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。一次因子の係数を動かす際のイデアルの等号、末端の二次行列束を動かす代入、固定境界の自己準同型階数を確認する。v0.298 の変形についてもイデアルの等号を両方向から照合する。

v0.302 の命題 `prop:cross-vw-u-w-square-rank-one-middle-moving-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。二次行列束の可逆端点と両端特異の標準形で、第二行列式を動かすための接合式の因数分解を確認する。

v0.301 の命題 `prop:cross-vw-u-w-square-middle-rank-two-companion` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。先頭と末端の列対の標準形で接合条件、第二行列式を動かす代入と自己準同型階数を確認する。

v0.300 の命題 `prop:cross-vw-u-w-square-middle-rank-two-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。末端二列の標準形で接合条件、第二行列式の変動と固定境界の接合微分階数20・22を確認する。

v0.299 の命題 `prop:cross-vw-u-w-square-jordan-complement-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。三次補行列束の可逆端点と両端特異の Jordan 標準形で、接合条件・第二行列式の変動・自己準同型階数を確認する。

v0.298 の命題 `prop:cross-vw-u-w-square-dual-full-w-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。双対配置の標準形で接合条件と行列式を動かす代入を確認し、元の配置で固定境界の接合微分階数20を検査する。

v0.297 の命題 `prop:cross-vw-u-w-square-full-w-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。先頭と末端の列を各三形に正規化し、行列式の因子、局所化した接合条件と自己準同型階数を確認する。

v0.296 の命題 `prop:cross-vw-u-w-square-bordered-complement-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。縁付き二次行列束の正規形で、接合の上限階数式の帰結、第二行列式を動かす代入および自己準同型階数を確認する。

v0.295 の命題 `prop:cross-vw-u-w-square-two-column-complement-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。両端特異の場合は $N_w$ の像の直線を保つ三形を用いる。v0.294 の命題にもこの訂正を適用し、両配置の排除を確認する。

v0.294 の命題 `prop:cross-vw-u-w-square-complement-quadratic-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。二次補行列束の可逆端点と両端特異の標準形で、上限階数式の帰結、行列式を動かす代入および自己準同型階数を確認する。

v0.293 の命題 `prop:cross-vw-u-w-square-rectangular-eigenrow` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。共変ベクトルの固有値による分岐、自己準同型階数および行列式を動かす族の上限階数式を確認する。

v0.292 の命題 `prop:cross-vw-u-w-square-rectangular-cyclic-rows` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。巡回部分空間の次元二・三の標準形で、固有値が重なる枝も含めて上限階数式と自己準同型階数を確認する。

v0.291 の命題 `prop:cross-vw-u-w-square-rectangular-invertible-ends` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。片端可逆な正規形の上限階数式と自己準同型階数を確認する。

v0.290 の命題 `prop:cross-vw-u-w-square-invariant-line-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。三つの標準形で $A+tB=I$ とし、次数三以下の接合式から $B$ が $N_w$ の像の直線を保つことを確認する。

v0.289 の命題 `prop:cross-vw-u-w-square-cubic-factor-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。三次行列束の可逆端点での自己準同型階数と、両端が特異な積の上限階数式および第二行列式の変動を確認する。

v0.288 の命題 `prop:cross-vw-u-w-square-two-quadratics-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。第二行列式の二次因子、末端行列の列ごとの上限階数条件と重み零の自己準同型階数を確認する。

v0.287 の命題 `prop:cross-vw-u-w-square-rank-one-w-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。行列式を分解し、終端行の二標準形で重み別自己準同型階数を確認する。

v0.286 の命題 `prop:cross-vw-u-w-square-independent-rows-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。平行な下端行と独立な下端行の各標準形で、局所化帰結と自己準同型階数を確認する。

v0.285 の命題 `prop:cross-vw-u-w-square-lower-incidence-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。標準形の局所化帰結、自己準同型階数と残る枝の第二方向の接合微分階数24を確認する。

v0.284 の命題 `prop:cross-vw-u-w-square-head-boundary-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。標準形における局所化帰結、射影行列式が動く代入と自己準同型階数を確認する。

v0.283 の命題 `prop:cross-vw-u-w-square-zero-column-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。最後の圧縮ブロック、$V$ の部分行列の零列条件、行列式の分解と二つの自己準同型階数を確認する。

v0.282 の命題 `prop:cross-vw-u-w-square-tail-normal-form-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。下端行の標準形における局所化条件、自己準同型階数と二枝の第二方向微分階数20・22を確認する。

v0.281 の命題 `prop:cross-vw-u-w-square-rank-one-companion` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。局所化した階数条件、自己準同型階数と最後の枝の第二方向微分階数21を確認する。

v0.280 の命題 `prop:cross-vw-u-w-square-rank-one-pencil-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。係数の階数一条件、分数体上の自己準同型階数、二標準形の第二方向微分階数16を確認する。

v0.279 の命題 `prop:cross-vw-u-w-square-proportional-companion` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。最後の圧縮ブロック、局所化した上限階数条件、各変形と五枝の自己準同型階数を確認する。

v0.278 の命題 `prop:cross-vw-u-w-square-proportional-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。局所化した上限階数式、変形、自己準同型階数と最終枝の接合微分階数24を確認する。

v0.277 の命題 `prop:cross-vw-u-w-square-single-rank-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。正規化 $(1,1)$ の上限階数イデアル、行列式の変形と六枝の自己準同型階数を確認する。

v0.276 の命題 `prop:cross-vw-u-w-square-reverse-mixed-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。正規化 $(2,1)$ の二層について、局所化条件、行列式を動かす代入と自己準同型階数を確認する。

v0.275 の命題 `prop:cross-vw-u-w-square-mixed-rank-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。正規化 $(1,2)$ の局所化条件、自己準同型階数と最終枝の接合微分階数21を確認する。

v0.274 の命題 `prop:cross-vw-u-w-square-double-rank-two-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。局所化した接合イデアルの帰結、行列式の変動、および各枝の自己準同型階数を確認する。

v0.273 の命題 `prop:cross-vw-u-w-square-parallel-tail-cubic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。四つの変形と三つの非 Schur 枝の代入を確かめる。

v0.272 の命題 `prop:cross-vw-u-w-square-moving-cubic-layout` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。圧縮した上限階数式の全リストと第二行列式が動く族を確認する。

v0.271 の命題 `prop:cross-vw-u-w-square-moving-pencil-companion` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。第二行列式が動かない場合を五枝で覆い、分数体上の自己準同型階数を確認する。

v0.270 の命題 `prop:cross-vw-u-w-square-moving-pencil-quartic` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。下端の二次行列束による場合分けで上限階数式と各代入を確認する。

v0.269 の命題 `prop:cross-vw-u-w-square-non-schur-quartic-layout` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。七つの被覆集合で自己準同型方程式の階数上界を確かめる。

v0.268 の命題 `prop:cross-vw-u-w-square-fixed-quartic-tail` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。残った枝の接合行列の左右核から第二方向の接合微分を構成し、有理関数体上の階数22を確認する。

v0.267 の命題 `prop:cross-vw-u-w-square-singular-tail-normal-forms` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。特異下端の標準形で局所化イデアルの一致と自己準同型階数の上界を確認する。

v0.266 の命題 `prop:cross-vw-u-w-square-quartic-singular-tail` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。同じ重み配置の二階数層で、下端ブロックが可逆な枝の上限階数式と第二行列式を確認する。

v0.265 の命題 `prop:cross-vw-u-w-square-moving-quartic-exclusion` は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。上限階数式の特殊化と二つの行列式成分上の射影行列式の変化を確認する。

v0.264 の命題 `prop:cross-vw-u-w-square-companion-stratum-exclusion`は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。同じ重み配置に残る階数層を五場合で覆い、各場合の重み別自己準同型方程式の階数上界を有理関数体上で確認する。残余は31配置・47正規化ケース・97階数候補。

v0.263 の命題 `prop:cross-vw-u-w-square-family-stratum-exclusion`は `python scripts/check_cross_vw_u_w_square_components.py` で検算する。圧縮接合 block の式、二つの12次元成分上の階数と行列式、交わりと他の境界分岐での自己準同型行列の階数を有理数の分数体上で確認する。指定した階数層を全排除し、残余は98階数候補。

v0.262 の命題 `prop:cross-vw-u-w-square-augmented-determinant`の小行列式の検査は `python scripts/check_cross_vw_u_w_square_rank_strata.py --determinant-tangent` で実行する。既存の99候補からの再計算では追加排除0件。系 `cor:cross-vw-u-w-square-moving-determinant-component`は、第二行列式の projective 類が非定数の既約成分から第二方向の剛性点を排除する。

v0.261 では、命題 `prop:cross-vw-u-w-square-nonrigid-family`と系 `cor:cross-vw-u-w-square-fixed-first-determinant`に第一 net の安定化群から得る行列式の projective 不変量を記した。追加の `python scripts/check_cross_vw_u_w_square_rank_strata.py --determinant-tangent` は、余因子評価が全て消える座標方向について、行列式係数とその微分の二次小行列式を消滅式として加え、接合・剛性・Schur の開条件を再検査する。既存の99候補からの再計算では追加排除0件。

v0.260 の命題 `prop:cross-vw-u-w-square-nonrigid-family` の Smith 標準形と行列式は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で検算する。追加の `--schur-products` は、Schur 開条件と接合・剛性の開条件から一式ずつ選ぶ積と平方を、四十八通り以下の場合に簡約する。既存候補からの再計算では追加排除0件。

v0.259 の命題 `prop:cross-vw-u-w-square-schur-localized-incidence` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。Schur 開条件上で接合と剛性を再検査し6候補を追加排除し、32配置・48正規化ケース・99階数候補に絞った。残余は $r=3$ が28候補、$r=4$ が71候補。

v0.258 の命題 `prop:cross-vw-u-w-square-schur-components` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。自己準同型方程式の成分別階数を使い8候補を追加排除し、33配置・50正規化ケース・105階数候補に絞った。残余は $r=3$ が30候補、$r=4$ が75候補。

v0.257 の命題 `prop:cross-vw-u-w-square-localized-schur` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。局所化後の重み別自己準同型方程式を使い9候補を追加排除し、33配置・50正規化ケース・113階数候補に絞った。残余は $r=3$ が34候補、$r=4$ が79候補。

同じスクリプトは例 `ex:cross-vw-u-w-square-nonrigid-schur` の行列式、重み別接合階数、Schur 性、両方向の微分階数も有理数上で検算する。

v0.256 の命題 `prop:cross-vw-u-w-square-localized-differential-rank` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。局所化後に接合微分の階数を再検査し1候補を追加排除し、34配置・52正規化ケース・122階数候補に絞った。残余は $r=3$ が42候補、$r=4$ が80候補。

v0.255 の命題 `prop:cross-vw-u-w-square-joint-differential-open` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。接合微分の開条件を行列式・指定階数と組み合わせ4候補を追加排除し、34配置・52正規化ケース・123階数候補に絞った。残余は $r=3$ が42候補、$r=4$ が81候補。

v0.254 の命題 `prop:cross-vw-u-w-square-compressed-rigidity` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。圧縮した接合微分の階数を検査し6候補を追加排除し、36配置・54正規化ケース・127階数候補に絞った。残余は $r=3$ が43候補、$r=4$ が84候補。

v0.253 の命題 `prop:cross-vw-u-w-square-first-direction-open` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。第一方向の残り四つにも非消滅条件を課し24候補を追加排除し、37配置・55正規化ケース・133階数候補に絞った。残余は $r=3$ が45候補、$r=4$ が88候補。

v0.252 の命題 `prop:cross-vw-u-w-square-a1-open` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。第一方向の非消滅条件を指定階数と行列式に合わせ12候補を追加排除し、41配置・62正規化ケース・157階数候補に絞った。残余は $r=3$ が59候補、$r=4$ が98候補。

v0.251 では命題 `prop:cross-vw-u-w-square-extended-incidence` の三候補を重みと階数で特定し、いずれも第一方向の $a_1$ の余因子評価が消えることを確認した。任意の追加検査 `python scripts/check_cross_vw_u_w_square_rank_strata.py --split-factors` は、接合イデアルの単項式に現れる変数の零・非零で深さ三まで分岐し、行列式と指定階数の非消滅を調べる。既存候補からの再計算では追加排除0件。

v0.250 の命題 `prop:cross-vw-u-w-square-extended-incidence` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。次数六までの接合イデアルの帰結を加え3候補を追加排除し、43配置・65正規化ケース・169階数候補に絞った。残余は $r=3$ が63候補、$r=4$ が106候補。

v0.249 では命題 `prop:cross-vw-u-w-square-bounded-derivatives` の排除例に明示的な積の証明書を加えた。任意の追加検査 `python scripts/check_cross_vw_u_w_square_rank_strata.py --open-products` は、全列挙済みの高々四組の非消滅条件について積と平方を有限除算で検査する。既存候補からの再計算では追加排除0件。

v0.248 の命題 `prop:cross-vw-u-w-square-bounded-derivatives` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。拡大微分の階数を接合イデアルで検査し1候補を追加排除し、44配置・66正規化ケース・172階数候補に絞った。残余は $r=3$ が63候補、$r=4$ が109候補。

v0.247 の命題 `prop:cross-vw-u-w-square-bounded-ideal` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。接合イデアルの有限個の帰結を使い13候補を追加排除し、45配置・67正規化ケース・173階数候補に絞った。残余は $r=3$ が63候補、$r=4$ が110候補。

v0.246 の命題 `prop:cross-vw-u-w-square-joint-laurent` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。固定支持上の Laurent 検査で9候補を追加排除し、45配置・68正規化ケース・186階数候補に絞った。残余は $r=3$ が68候補、$r=4$ が118候補。

v0.245 の命題 `prop:cross-vw-u-w-square-joint-support` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。行列式・指定階数・第一方向の剛性に共通の支持を要求し、21候補を追加排除する。残余は $r=3$ で69候補、$r=4$ で126候補。

v0.244 の命題 `prop:cross-vw-u-w-square-common-factor` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。圧縮後の単項式・二項式と非零行列式と指定階数の小行列式の共通因子を使い、21候補を追加排除して216候補に絞った。

v0.243 の命題 `prop:cross-vw-u-w-square-constant-pivot` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。接合 block の非零定数を分離し、圧縮後の低次数小行列式で階数、行列式係数、第一方向の拡大微分の必要条件を検査する。定数ピボットで接合の階数条件を圧縮して検査し、57候補を追加排除して237候補に絞った。

v0.242 の定理 `thm:cross-vw-u-w-square-degree-five-exclusion` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。接合の上限階数の全イデアルで七候補を排除し、残る六候補の一次元行列束を四十八場合に正規化する。最後の二場合で逆元を加えたイデアルと標準形の自己準同型階数を検査する。$r=5$ の残る13候補を全排除した。接合イデアルと正規化後の剛性・Schur 性を検査し、$r=3,4$ の48配置・294候補が残る。

v0.241 の命題 `prop:cross-vw-u-w-square-second-pairings` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。正規化後の許容成分が非連結な場合を除き、第二方向の余因子評価行列を簡約し、多項式環の分数体上の階数を必要階数と比較する。正規化後の連結性と第二方向の余因子検査で274候補を追加排除して307候補に絞った。

v0.240 の命題 `prop:cross-vw-u-w-square-second-support` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。核・左核への寄与が消える座標を除き、重み別の微分の有理係数行列と核・余核の次元から階数上限を求める。第二方向の接合微分を重み別に検査し、38候補を追加排除して581候補に絞った。

v0.239 の命題 `prop:cross-vw-u-w-square-independent-extensions` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。共通の余因子ベクトルで $a_0,b_1$ の微分を評価し、二列の評価行列の二次小行列式を簡約する。1候補を追加排除し、計算上限で保留した280候補を含む619候補を残した。

v0.238 の命題 `prop:cross-vw-u-w-square-cofactor-pairings` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。指定階数から作った左右の余因子ベクトルで拡大微分を評価する。余因子による拡大微分の検査を加え、残余を $r=3$ で22配置・128候補、$r=4$ で26配置・419候補、$r=5$ で6配置・73候補に絞った。

v0.237 の命題 `prop:cross-vw-u-w-square-rank-strata` は `python scripts/check_cross_vw_u_w_square_rank_strata.py` で再現する。$N_w$ の各重みの階数を固定し、接合の支持と小行列式、行列式係数、第一方向の五つの拡大微分の必要条件を検査する。接合階数と拡大方向の必要条件により、$r=3$ は23配置・138階数候補、$r=4$ は26配置・466階数候補、$r=5$ は6配置・75階数候補に絞った。

v0.236 の命題 `prop:cross-vw-u-w-square-degree-two-top` は `python scripts/check_cross_vw_u_w_square_degree_two.py` で再現する。最上段と中間の矢を正規化した四場合で接合の階数上限イデアルを Gröbner 基底で照合し、残る二配置のうち一配置を排除する。定理 `thm:cross-vw-u-w-square-degree-two-exclusion` の二次行列束の各 chart のイデアルも同じスクリプトで検査し、$r=2$ を全排除する。

v0.235 の命題 `prop:cross-vw-u-w-square-degree-two` は `python scripts/check_cross_vw_u_w_square_degree_two.py` で再現する。$r=2$ の四配置を $N_w$ の階数で分け、行列式が恒等的に零でない六場合と、直和を強制する三場合と、第二方向の剛性に反する一場合を確認する。

v0.234 の命題 `prop:cross-vw-u-w-square-torus` と `prop:cross-vw-u-w-square-graded` は `python scripts/check_cross_vw_u_w_square.py` で再現する。二本の同重みの矢を区別し、完全マッチング、Euler 値、反射と直和、接合と剛性の重み別次元条件を検査する。137配置のうち65配置に505個の接合階数候補が残る。

v0.233 の命題 `prop:cross-vw-u-square-w-laurent-saturation` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。固定支持の変数と開条件の非零性を逆元の式で課し、60候補のうち1候補を排除する。

v0.232 の命題 `prop:cross-vw-u-square-w-laurent-support` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。固定支持の全域木を正規化し、Smith 分解による Laurent 簡約と、一意な点での接合・剛性検査を行う。87候補のうち27候補を排除し、33配置の60候補が残る。

v0.231 の命題 `prop:cross-vw-u-square-w-open-support` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。小行列式の非零条件と消滅条件、および非零係数のグラフの連結性を、変数の零・非零パターンの探索で検査する。103候補のうち16候補を排除し、45配置・87候補が残る。

v0.230 の命題 `prop:cross-vw-u-square-w-multidegree-second` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。両方向の微分係数を多重斉次簡約し、分数体上で共通の単項式因子を除いて重み別階数を検査する。149候補のうち第二方向で2候補、第一方向で44候補を排除し、47配置・103候補が残る。

v0.229 の命題 `prop:cross-vw-u-square-w-multidegree` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。各接合小行列式を同じ行・列多重次数の積へ広げ、有理数上の行消去で消滅を検査する。216候補から67候補を排除し、63配置・149候補が残る。

v0.228 の命題 `prop:cross-vw-u-square-w-overlap-derivatives` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。二項式の重なりを一巡し、追加関係で接合と両方向の剛性を再検査する。219候補から三候補を排除し、84配置の216候補が残る。

v0.227 の命題 `prop:cross-vw-u-square-w-binomial-derivatives` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。接合小行列式の二項式による簡約で61階数候補を追加排除し、85配置の219候補が残る。

v0.226 の命題 `prop:cross-vw-u-square-w-second-derivatives` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。第二方向の同じ重みの係数行列を余因子ベクトルから構成し、厳密な階数不足でのみ排除する。計算規模の上限に達した候補は保留する。第二方向の検査により17候補を排除し、98配置の280候補が残る。

v0.225 の命題 `prop:cross-vw-u-square-w-rectangular-derivatives` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。非零重みの四拡大方向を検査し、前命題の412階数候補から115候補を追加で排除する。

v0.224 の命題 `prop:cross-vw-u-square-w-rank-ideals` は `python scripts/check_cross_vw_u_square_w_ideals.py` で再現する。854階数候補に対し、第二行列式・階数の下限・第一方向の微分の順に排除を行い、128配置の412候補が残る。

v0.223 の命題 `prop:cross-vw-u-square-w-graded-ranks` は `python scripts/check_cross_vw_u_square_w_graded.py` で再現する。重み別の自己準同型、接合階数、両方向の微分階数の必要条件で597配置を179配置に絞る。

v0.222 の命題 `prop:cross-vw-u-square-w-torus` と `prop:cross-vw-u-square-w-euler-one` の配置列挙と検査は `python scripts/check_cross_vw_u_square_w.py` で再現する。Euler 値一の627配置を全排除し、Euler 値零以下のうち597配置を残す。整数代表は階数を厳密に検算し、代表を発見できなかったことからは排除しない。

v0.221 の命題 `prop:cross-vw-u-cube-normalization` と `prop:cross-vw-u-cube-weight-cover` に対応する線型集計は `python scripts/check_cross_vw_u_cube.py --linear-only` で再現する。重複を許す12,900配置から170配置を残す。引数なしでは定理 `thm:cross-vw-u-cube-exclusion` を検証し、接合条件後の162配置を第一方向の剛性で全排除する。

v0.220 の定理 `thm:cross-coupled-alpha-one-exclusion` は `python scripts/check_coupled_cross_incidence.py 1` で再現する。全196配置を検査し、残余の2配置では因数分解で全終端を排除する。多数の小行列式は低次数順にまとめて加え、既得のイデアルで各組を簡約する。

v0.219 の定理 `thm:cross-coupled-alpha-two-exclusion` は `python scripts/check_coupled_cross_incidence.py 2` で再現する。残余一配置のイデアルを因子で分岐し、全終端の排除を有理数上で照合する。

v0.218 の系 `cor:cross-coupled-alpha-two-one-layout` は `python scripts/check_coupled_cross_incidence.py 1 --extreme` と同スクリプトの引数 `2` で再現する。後者は接合条件後の64配置を第一方向の剛性で一配置に絞り、残余の重みも出力する。

v0.217 の命題 `prop:cross-coupled-one-ga-compressed-rigidity` は接合階数と第一方向の剛性を十次行列の四次小行列式とその微分に帰着する。検査は `python scripts/check_coupled_cross_incidence.py 2` または引数 `1` で型別に実行する。系 `cor:cross-coupled-alpha-two-four-chain` の長さ四の鎖の排除は `python scripts/check_coupled_cross_incidence.py 2 --extreme` で再現できる。
v0.216 の命題 `prop:cross-coupled-one-ga-weight-cover` の有限被覆と除外の集計は、`python scripts/check_coupled_cross_weight_supports.py` で再現する。残った配置の全特殊化に対する接合写像・剛性の検査は次の課題である。
v0.215 の命題 `prop:cross-coupled-one-ga-incidence-tangent` は、二型の接合写像を六つの拡大座標で明示し、第一方向の剛性から $P$ の最小多項式の次数を制限する。外部計算は不要。
v0.214 の命題 `prop:cross-coupled-one-ga-normalization` は、貼合せ座標 $(v^2,u^2w),(v^2,uw^2)$ の非零行列式と持上げ方程式を導出する。外部計算は不要。
v0.213 の定理 `thm:split-one-three-multiplicity-two-mixed-excluded` は、$\{1,3\}$ 型の重複度二の残余を、右核直線と接合階数十八を保つ共役不変量の変形により排除する。外部計算は不要。
v0.212 の定理 `thm:split-nonmonomial-multiplicity-two-mixed-upper-q-excluded` は、上段への逆向き結合を右核次元と第一成分の下段係数から排除する。続く系 `cor:split-nonmonomial-multiplicity-two-mixed-lower-q-nullity` は下段の残余の右核次元と終端固有値を制限する。定理 `thm:split-two-three-multiplicity-two-mixed-excluded` で $\{2,3\}$ 型の重複度二の残余を跡変形により排除する。外部計算は不要。
v0.211 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-terminal-lower-q` は、短鎖重み一で逆向き結合が下段に入る場合を、接合階数十八を保つ跡変形で排除する。続く定理 `thm:split-nonmonomial-multiplicity-two-mixed-terminal-excluded` は上段の残余も排除する。最後の二表示の接合階数18と第二方向の剛性階数21は `python scripts/check_split_one_three_terminal_upper.py` で再現できる。
v0.210 の定理 `thm:split-nonmonomial-multiplicity-two-mixed-initial-q-two` は、短鎖重み零で逆向き結合が階数二の枝を、右核行列の階数と二次評価、跡変形から排除する。外部計算は不要。
v0.209 の定理 `thm:split-nonmonomial-multiplicity-two-mixed-terminal-q-two` は、短鎖が終端と同重みの場合の階数二の逆向き結合を、右核方程式と接合評価の係数から排除する。外部計算は不要。
v0.208 の定理 `thm:split-one-three-multiplicity-two-mixed-side-zero-one` は、$\{1,3\}$ 型の一側重み $\{0,1\}$ を右核での評価と共役不変な比例係数を変える変形で排除する。外部計算は不要。
v0.207 の定理 `thm:split-two-three-multiplicity-two-mixed-side-zero-one` は、右核での $uw$ および $w^2$ 評価から $\{2,3\}$ 型の一側重み $\{0,1\}$ を排除する。外部計算は不要。
v0.206 の定理 `thm:split-nonmonomial-multiplicity-two-mixed-short-two` は、短鎖重み二を交換子列・右核評価・跡変形で排除する。外部計算は不要。
v0.205 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-outer-side-weights` は、短鎖重み $-1,2$ における一側の配置を、交換子階数と第一成分の評価から制限する。続く系 `cor:split-nonmonomial-multiplicity-two-mixed-short-minus-one` は短鎖重み $-1$ を全排除する。外部計算は不要。
v0.204 では比例枝を接合階数条件で $\beta_v=c=2$ に限定し、定理 `thm:split-two-three-multiplicity-two-mixed-proportional-excluded` で $\{2,3\}$ 型を右核上の平方と共役不変量を変える変形により排除する。定理 `thm:split-one-three-multiplicity-two-mixed-proportional-excluded` では $\{1,3\}$ 型も跡変形で排除する。外部計算は不要。
v0.203 の定理 `thm:split-nonmonomial-multiplicity-two-mixed-proportional-upper-q` は、$J=tF$ で上段に入る逆向き結合を、右核階数と二次評価で排除する。続く系 `cor:split-nonmonomial-multiplicity-two-mixed-proportional-short-one` は短鎖重み一を排除する。外部計算は不要。
v0.202 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-proportional-lower-short-weight` は、$J=tF$・一側重み $\{0,1\}$ で短鎖が始端と同じ重みの場合を、第一方向の剛性と右核上の第二成分の評価から排除する。続く系 `cor:split-nonmonomial-multiplicity-two-mixed-proportional-side-zero-one` は短鎖重み一も排除する。外部計算は不要。
v0.201 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-proportional-upper-p` は、$J=tF$・一側重み $\{0,1\}$・上段からの順向き結合を、右核での評価と、接合階数を保つ跡・比例比の変形で排除する。外部計算は不要。
v0.200 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-proportional-short-weight` は、$J=tF$ の残余で長鎖と異なる短鎖の重みを支持と二次評価により排除する。外部計算は不要。
v0.199 の定理 `thm:split-nonmonomial-multiplicity-two-mixed-q-two-v` は、$q$ の階数が二で $J=tF$ の枝を、右核と交換子像を比較して全排除する。外部計算は不要。
v0.198 の定理 `thm:split-nonmonomial-multiplicity-two-mixed-p-two-v` は、$P$ の階数が二で $J=tF$ の枝を接合評価と右核方程式で全排除する。外部計算は不要。
v0.197 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-side-action` は、一側作用が非零であることと、$J=tF$・結合階数和三の場合に必要な交換子列の階数低下を示す。外部計算は不要。
v0.196 の二系 `cor:split-one-three-multiplicity-two-mixed-q-kernel` と `cor:split-nonmonomial-multiplicity-two-mixed-p-two-weights` は、右核列の比例関係と交換子像から逆向き結合の全射枝と階数二の順向き結合の単一重み枝を排除する。続く系 `cor:split-nonmonomial-multiplicity-two-mixed-distinct-side-weights` は一側の単一重みの残余を Schur 性と接合階数で排除する。外部計算は不要。
v0.195 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-ranks` は、結合の重み支持、交換子の独立列、右核行列の射影から両結合階数の和を三以下に制限する。外部計算は不要。
v0.194 の命題 `prop:split-nonmonomial-multiplicity-two-mixed-short-weight` は、両方向結合で短鎖の重みを $-1,0,1,2$ に制限する。重みの支持で有限化し、両端の候補を接合評価と跡変形で排除する。外部計算は不要。
v0.193 の定理 `thm:split-one-three-multiplicity-two-forward-side-weight` は、短鎖が重み零の場合も一側作用の比例比を変える階数十八の変形で一側下段重み一を排除する。続く系 `cor:split-one-three-multiplicity-two-mixed-only` は下段重み零を右核の $uw$ 評価で排除する。外部計算は不要。
v0.192 の命題 `prop:split-one-three-multiplicity-two-forward-terminal-side-weight` は、短鎖重み一で一側の下段も重み一の場合を、一側作用の比例比を変える階数十八の変形で排除する。続く系 `cor:split-one-three-multiplicity-two-forward-terminal-excluded` で、下段重み零の場合も右核評価から排除する。外部計算は不要。
v0.191 の定理 `thm:split-two-three-multiplicity-two-forward-normal-forms` は、接合平面と階数十八を保つ跡変形で順方向のみの候補を二表示に絞る。続く系 `cor:split-two-three-multiplicity-two-mixed-only` の排除は、`python scripts/check_split_two_three_forward.py` で二表示の接合階数18・第二方向の剛性階数23を有理関数体上で再現できる。
v0.190 の定理 `thm:split-two-three-multiplicity-two-forward-v` は、終端と短鎖が同じ重みの場合、最下段の重みを分けて $J-tF\ne0$ を排除する。外部計算は不要。
v0.189 の定理 `thm:split-two-three-multiplicity-two-forward-short-zero-excluded` は、接合平面と最下段に持ち上がる右核元の平方評価から短鎖が直和因子となることを示す。外部計算は不要。
v0.188 の定理 `thm:split-two-three-multiplicity-two-forward-short-zero-v` は、右核での $uw,w^2$ 評価、交換子像、短鎖の直和分解から $J-tF\ne0$ を排除する。外部計算は不要。
v0.187 の命題 `prop:split-nonmonomial-multiplicity-two-forward-short-weight` は、順方向のみの場合の短鎖の重みを交換子像と第一方向の剛性から制限する。外部計算は不要。
v0.186 の命題 `prop:split-nonmonomial-multiplicity-two-forward-nonzero-side` は、交換子平面の定義行と右核上の平方評価から第一変形の階数を高々一に制限する。外部計算は不要。
v0.185 の定理 `thm:split-two-three-multiplicity-two-two-one-no-reverse-only` は、共通核が一次元の逆方向のみの残余枝を接合像のグラフ条件と跡変形で排除する。外部計算は不要。

v0.184 の命題 `prop:split-two-three-multiplicity-two-reverse-short-zero-common-line` は、{2,3} 型の逆方向のみの残余枝で始端・短鎖の共通核の次元を決定する。接合像のグラフと跡変形による。外部計算は不要。

v0.183 の定理 `thm:split-two-three-multiplicity-two-reverse-short-zero-terminal` は、{2,3} 型の逆方向のみの残余枝で終端結合が零の場合を、接合像の次元と跡変形で排除する。外部計算は不要。

v0.182 の命題 `prop:split-two-three-multiplicity-two-reverse-short-zero-side-kernel` は、{2,3} 型の逆方向のみの残余枝で一側の作用が零の場合を排除し、終端結合が零のときの共通核を制約する。外部計算は不要。

v0.181 の定理 `thm:split-one-three-multiplicity-two-two-one-no-reverse-only` は、{1,3} 型の逆方向のみの残余枝を第二方向の二次評価と跡変形で排除する。外部計算は不要。

v0.180 の定理 `thm:split-nonmonomial-multiplicity-two-reverse-short-zero-v` は、短鎖と始端が同重みの逆方向のみの枝で、重み零の右核次元を分けて $J-tF$ が非零の場合を排除する。外部計算は不要。

v0.179 の命題 `prop:split-nonmonomial-multiplicity-two-short-zero-terminal-nonzero` は、逆方向のみで短鎖と始端が同重み、$J-tF$ が非零の場合に、長鎖の終端からの結合が必要であることを示す。右核での第二成分の評価と跡変形による。外部計算は不要。

v0.178 の定理 `thm:split-one-three-multiplicity-two-reverse-short-zero` は、逆方向のみの {1,3} 型で短鎖重み一を全排除する。`python scripts/check_split_one_three_short_one_reverse.py` で最後の四表示の接合階数十八と第二方向剛性階数二十二、二十三を確認する。

v0.177 の定理 `thm:split-two-three-multiplicity-two-reverse-short-zero` は、逆方向のみの {2,3} 型で短鎖重み一を全排除する。`python scripts/check_split_two_three_short_one_jordan.py` で最後の二表示の接合階数十八と第二方向剛性階数二十二を確認する。

v0.176 の命題 `prop:split-two-three-multiplicity-two-short-one-reverse-no-common-kernel` は、同重みの逆向き結合のみの {2,3} 型で零側右核と逆向き結合の共通核を排除する。接合像のグラフ表示と跡変形による。外部計算は不要。

v0.175 の定理 `thm:split-two-three-multiplicity-two-short-one-reverse-zero-v` は、終端と短鎖が同重みで順向き結合が零の {2,3} 型において $J-tF\ne0$ を排除する。`python scripts/check_split_two_three_short_one_reverse.py` で最後の二表示の接合階数十八、第二方向剛性階数十九を確認する。

v0.174 の命題 `prop:split-nonmonomial-multiplicity-two-short-one-reverse-kernel` は、終端と短鎖が同重みで順向き結合が零の場合の始端固有値と右核を、第二方向の二次評価から制約する。外部計算は不要。

v0.173 の命題 `prop:split-nonmonomial-multiplicity-two-short-one-reverse-rank` は、終端と短鎖が同重みで順向き結合が零なら、零側の右核上の逆向き結合は階数一に限ることを示す。外部計算は不要。

v0.172 の命題 `prop:split-nonmonomial-multiplicity-two-short-weight-reverse-only` は、順向き結合が零の $(2,1)$ 型で短鎖の重みを交換子像と第二方向の評価で制約する。外部計算は不要。

v0.171 の定理 `thm:split-one-three-multiplicity-two-semisimple-excluded` は {1,3} 型の重複度二・半単純枝を全排除する。`python scripts/check_split_one_three_semisimple.py` で最後の二表示の接合階数十八、第二方向剛性階数二十三を確認する。

v0.170 の定理 `thm:split-one-three-multiplicity-two-semisimple-both-rank-one` は、逆向き結合の像の重みごとに接合階数十八を保つ跡変形を構成し、半単純枝の階数二の順向き結合を排除する。外部計算は不要。

v0.169 の命題 `prop:split-one-three-multiplicity-two-semisimple-side-action` は、一側の作用が零の半単純枝と、順向き結合が階数二で $J-tF=0$ の枝を、重み別の接合評価と跡変形で排除する。外部計算は不要。

v0.168 の定理 `thm:split-one-three-multiplicity-two-semisimple-no-upper-only` は、順向き結合のみの半単純枝を、二固有値での右核評価と接合階数を保つ跡変形で排除する。外部計算は不要。

v0.167 の命題 `prop:split-one-three-multiplicity-two-semisimple-one-way` は、第二方向の接写像から半単純枝の階数二の逆向き結合と、逆向き結合のみの枝を排除する。外部計算は不要。

v0.166 の定理 `thm:split-two-three-multiplicity-two-semisimple-excluded` は、半単純枝に残る一方向結合を接合余核と第一成分の評価の核により排除する。外部計算は不要。

v0.165 の定理 `thm:split-two-three-multiplicity-two-semisimple-no-two-way` は、零側の重み空間の次元ごとに接合評価を比較し、半単純枝の両方向結合を排除する。外部計算は不要。

v0.164 の二命題と系 `prop:split-nonmonomial-multiplicity-two-semisimple-ranks` と `prop:split-two-three-multiplicity-two-semisimple-pencil` は、半単純枝の交換子階数、分離表示の右核方程式、第二方向の $uw$ 評価と第一方向の最下段評価による。外部計算は不要。

v0.163 の定理 `thm:split-nonmonomial-multiplicity-two-length-three-excluded` は、残る終端逆向き結合の交換子階数と始端・中間の右核評価を比較し、長さ三の鎖を両型で全排除する。外部計算は不要。

v0.162 の命題 `prop:split-nonmonomial-multiplicity-two-length-three-support` は重複度二・長さ三の鎖の結合を終端からの逆方向のみに制限する。重み別階数、交換子像、右核評価による。外部計算は不要。

v0.161 の命題 `prop:split-nonmonomial-multiplicity-two-length-three-no-terminal` は両非単項式分裂商の重複度二・長さ三の鎖における順向き終端結合を、交換子と右核評価で排除する。外部計算は不要。

v0.160 の定理 `thm:split-nonmonomial-multiplicity-three-excluded` は、両非単項式分裂商の重複度三を全排除する。`python scripts/check_split_two_way_adjacent_weights.py` により最後の十二表示の接合階数十八と第二方向の剛性階数二十一・二十二・二十三を有理関数体上で確認する。

v0.159 の命題 `prop:split-multiplicity-three-semisimple-two-way-side-weights` は、隣接重みで一側の重み次元を三直線に制限する。重み別生成と右核の二次評価による証明で、外部計算は不要。

v0.158 の定理 `thm:split-multiplicity-three-semisimple-two-way-adjacent` は重み差二を排除する。`python scripts/check_split_two_way_weight_gap.py` で四つの正規形の接合階数十八と第二方向の剛性階数二十三（分裂商 {1,3}）または二十二（同 {2,3}）を有理関数体上で確認する。

v0.157 の命題 `prop:split-multiplicity-three-semisimple-two-way-support` は、Schur 性による重み別の生成、交換子と右核の階数、接合評価の比較による。外部計算は不要。

v0.156 の定理 `thm:split-multiplicity-three-semisimple-no-reverse-only` は、逆方向のみで残る二つの重み次元列を、右核評価と交換子の制約により排除する。外部計算は不要。

v0.155 の定理 `thm:split-multiplicity-three-semisimple-reverse-only-adjacent` は重み差二を、右核の零側成分と接合評価の比較で排除する。外部計算は不要。

v0.154 の定理 `thm:split-multiplicity-three-semisimple-reverse-only-distinct` は等重みの逆方向のみの枝を排除する。`python scripts/check_split_equal_weight_reverse.py` で残る正規形の接合階数十八と第二方向の剛性階数二十三を有理関数体上で確認する。

v0.153 の定理 `thm:split-multiplicity-three-semisimple-reverse-only-rank-two` は第一成分の中段評価を零側の二固有直線で比較し、逆方向のみで階数一の枝を排除する。外部計算は不要。

v0.152 の命題 `prop:split-multiplicity-three-semisimple-no-forward-constraints` は、一側の重み別生成、右核の二次評価、交換子階数条件による。外部計算は不要。

v0.151 の定理 `thm:split-multiplicity-three-semisimple-no-upper-only` は、重み次元 $(1,2)$ の枝で右核の次元と二次評価を比較する。外部計算は不要。

v0.150 の定理 `thm:split-multiplicity-three-semisimple-rank-one-upper-no-three-weights` は、右核の二次評価、重みを保つ同型の係数比、および第二方向の接写像による。外部計算は不要。

v0.149 の定理 `thm:split-multiplicity-three-semisimple-rank-two-exclusion` と命題 `prop:split-multiplicity-three-semisimple-rank-one-upper` は、交換子像で割った第一方向の評価と重み別の双対巡回性による。外部計算は不要。

v0.148 の定理 `thm:split-multiplicity-three-semisimple-rank-two-two-way-exclusion` は、重み基底での交換子と両接合評価の計算および接合階数を保つ跡変形による。二因子への分解は展開で照合でき、外部計算は不要。

v0.147 の命題 `prop:split-nonmonomial-multiplicity-three-semisimple-rank-two` は、交換子と右核の階数条件、重み別のグラフ表示、Schur 性による。系 `cor:split-multiplicity-three-semisimple-rank-two-gap-one` は第一成分の二次評価で重み差二を排除する。外部計算は不要。

v0.146 の定理 `thm:split-one-three-multiplicity-three-no-two-chain` は、重み基底での交換子と二つの接合評価の計算、二因子への分解、接合階数を保つ跡変形による。因数分解は原稿の $G_-G_+$ を展開して照合でき、証明に外部計算は不要。

v0.145 の命題 `prop:split-nonmonomial-multiplicity-three-terminal-weights` と定理 `thm:split-two-three-multiplicity-three-no-two-chain` は、分離表示の重み別階数と再正規化後の交換子像・右核評価の比較による。証明に外部計算は不要。

v0.144 の命題 `prop:split-nonmonomial-multiplicity-three-terminal-rank-one-excluded` は、階数一の重み別表示で交換子と二次評価を計算し、両分裂商で第一方向の剛性との矛盾を示す。

v0.143 の定理 `thm:split-two-three-multiplicity-three-no-start` は、第一成分の評価の重み $-1$ を比較し、始端結合が非零なら $J=tF$ と第一方向の階数矛盾を得る。

v0.142 の命題 `prop:split-two-three-multiplicity-three-start-no-top` は、重み一の右核元での $w^2$ 評価の零側成分から終端結合を制約する。

v0.141 の命題 `prop:split-one-three-multiplicity-three-no-start` は、重複度三・零側が長さ二の鎖を持つ場合に、重み零の右核元での $uw$ 評価が交換子像に入らないことを示す。

v0.140 の定理 `thm:split-nonmonomial-multiplicity-one-excluded` は、最後の終端固有値 $a$ の枝の跡変形により両非単項式分裂商の重複度一を全排除する。最後の変形の有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.139 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-forward-terminal-a` は終端固有値を $a$ に限る。六表示の接合階数十八、第二方向剛性階数十九・二十三を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.138 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-not-short-target` は、右核評価と $\operatorname{tr}(A^2)$ を変える変形で短鎖直線への結合を全排除する。有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.137 の定理 `thm:split-nonmonomial-multiplicity-one-three-one-middle-no-start-forward` は始端への順向き結合を全排除する。最後の二表示は `python scripts/check_split_zero_three_chain.py` で接合階数十八と第二方向剛性階数二十一を照合する。

v0.136 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-start-terminal-a` は、始端への順向き結合で終端固有値を $a$ に限る。最後の二表示は `python scripts/check_split_zero_three_chain.py` で接合階数十八、第二方向剛性階数二十二を照合する。

v0.135 の定理 `thm:split-nonmonomial-multiplicity-one-three-one-middle-no-reverse` は始端固有値の跡変形で逆向き結合を全排除する。有理数例は `python scripts/check_split_zero_three_chain.py` で照合する。

v0.134 の命題 `prop:split-one-three-multiplicity-one-three-one-middle-reverse` は、右核の次元別に重み一作用と逆向き結合を同時に動かし、第一成分の評価像を固定して排除する。有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.133 の命題 `prop:split-two-three-multiplicity-one-three-one-middle-reverse` の最後の二表示では、`python scripts/check_split_zero_three_chain.py` で接合階数十八と第二方向剛性階数十九を照合する。

v0.132 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-one-way` は、終端直線を法とする跡変形と右核評価により、短鎖が重み一の場合の一方向結合の支持を制約する。

v0.131 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-middle-no-two-way` は、一側の評価を残す条件と交換子階数から短鎖が直和因子になることを示し、重み一の両方向結合を排除する。

v0.130 の定理 `thm:split-nonmonomial-multiplicity-one-three-one-low` は、短鎖が重み零の最後の順向き結合を跡変形で排除する。二根の近傍の固有値を動かす場合も、接合像の重み零射影を結合直線に保つ。跡の最初の変化が二次で現れる有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.129 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-common-a` の最後の二表示は、`python scripts/check_split_zero_three_chain.py` で接合階数十八、第二方向剛性階数二十一を照合する。

v0.128 の定理 `thm:split-nonmonomial-multiplicity-one-three-one-low-no-reverse` は、右核評価と接合階数を保つ跡変形から短鎖が重み零の逆向き結合を全排除する。最後の跡変形の有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.127 の系 `cor:split-nonmonomial-multiplicity-one-three-one-low-equal-terminal` は、終端の固有値が $a$ で中間が異なる枝を、両方向それぞれの右核評価により排除する。

v0.126 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-terminal-values` は、終端直線または終端と中間の平面を法として接合階数が保存される跡変形から、終端固有値を制約する。

v0.125 の系 `cor:split-nonmonomial-multiplicity-one-three-one-low-forward-middle-excluded` は、同スクリプトで第一 net の全七十五方向を検査し、残る二表示で第一方向剛性階数が十六となることを確認する。

v0.124 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-forward-middle` の六表示は `python scripts/check_split_zero_three_chain.py` で検算する。四表示は第二方向剛性階数二十一または二十二、残る二表示は二十四で、第一 net の拡大方向四つの評価は独立である。

v0.123 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-forward-terminal` は、終端直線を法とした作用と右核評価を固定して終端固有値を変え、順向き結合の終端支持を排除する。両分裂商の有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.122 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-reverse-support` は、右核上の評価と交換子列により短い鎖が直和因子となることを示し、重み一に支持する逆向き結合を排除する。

v0.121 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-low-two-way` は、右核次元と交換子階数を比較し、右核上の二次評価から短鎖が重み零の両方向結合を排除する。

v0.120 の定理 `thm:split-one-three-multiplicity-one-three-one-top` は分裂商 $\{1,3\}$ の短鎖の重み二を全排除する。最後の四表示の接合階数十八、第二方向剛性階数二十二・二十三を `python scripts/check_split_zero_three_chain.py` で有理関数体上で照合する。

v0.119 の定理 `thm:split-two-three-multiplicity-one-three-one-top` は終端結合を排除する。右核の二次評価で結合直線が不変となり、商を固定して終端作用の跡を動かす。有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.118 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-top-forward-support` は右核次元と交換子列の比較で最高重み枝の順向き結合の値を終端に限定する。

v0.117 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-top-no-reverse` の二表示は、`python scripts/check_split_zero_three_chain.py` で接合階数十八、第二方向剛性階数二十一・二十を有理関数体上で照合する。

v0.116 の命題 `prop:split-nonmonomial-multiplicity-one-three-one-weights` は、交換子列、終端上の二次評価と右核次元から $(3,1)$ 型の短鎖の重みを制約し、最高重みの両方向結合を排除する。

v0.115 の定理 `thm:split-one-three-multiplicity-one-two-one-one` は残る重み $(0,0)$ の順向き結合を排除し、分裂商 $\{1,3\}$ の重複度一の $(2,1,1)$ 型を閉じる。接合像と交換子像の和の射影を使って跡変形を構成する。四場合の有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.114 の定理 `thm:split-one-three-multiplicity-one-two-one-one-mixed` は重み $(0,1)$ を全排除する。第一成分の評価の重み零への射影を固定し、終端作用の跡だけを変える。有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.113 の命題 `prop:split-one-three-multiplicity-one-mixed-upper-forward` は、重み $(0,1)$ で交換子像と接合像の和の重み一との交わりを調べ、跡変形で重み一への順向き結合を排除する。三場合の有理数例を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.112 の命題 `prop:split-one-three-multiplicity-one-two-one-one-low-terminal` は、重み零への二次評価の射影階数を保つ跡変形により終端結合を排除する。有理数上の二点を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.111 の定理 `thm:split-two-three-multiplicity-one-two-one-one` は、残った重み $(0,1)$ の順向き結合を始端への射影で分け、接合階数を保つ跡変形で排除する。各場合の有理数上の二点を `python scripts/check_split_zero_three_chain.py` で照合する。

v0.110 の定理 `thm:split-two-three-multiplicity-one-two-one-one-low` の二表示は、同じスクリプトで接合階数十八と第二方向剛性階数二十三を $\mathbb Q(t)$ 上で照合する。

v0.109 の定理 `thm:split-nonmonomial-multiplicity-one-two-one-one-no-reverse` の残る逆向き結合二表示は、`python scripts/check_split_zero_three_chain.py` で接合階数十八と第二方向剛性階数二十三を $\mathbb Q(t)$ 上で照合する。

v0.108 の命題 `prop:split-nonmonomial-multiplicity-one-two-one-one-reverse` は交換子列と右核上の二次評価から両方向結合を排除し、逆向き結合の必要条件を得る。

v0.107 の命題 `prop:split-two-three-multiplicity-one-mixed-upper-forward` は、接合像と交換子像の和の射影次元と右核の二次評価だけで証明する。

v0.106 の定理 `thm:split-nonmonomial-multiplicity-one-two-one-one-upper` は両分裂商の重複度一で $(2,1,1)$ 型の重み $(1,1)$ を排除する。順向き結合の支持ごとの跡変形を本文で計算する。検証スクリプトでは始端に値を持つ分裂商 $\{1,3\}$ と終端に値を持つ分裂商 $\{2,3\}$ の各二点で、接合階数18と跡の変化を有理数上で照合する。

v0.105 の命題 `prop:split-nonmonomial-multiplicity-one-two-one-one-weights` は両分裂商の重複度一の $(2,1,1)$ 型で短い鎖の重みと逆向き結合を制限する。右核・接合余核と跡変形を本文で計算する。`python scripts/check_split_zero_three_chain.py` で負の重みの最後の枝の跡変形を有理数上の二点で照合する。

v0.104 の定理 `thm:split-two-three-multiplicity-one-two-two` と系 `cor:split-nonmonomial-multiplicity-one-two-two-exclusion` は両分裂商の重複度一の $(2,2)$ 型を全排除する。`python scripts/check_split_zero_three_chain.py` で最終二表示の接合階数十八と第二方向の剛性階数二十三を確認する。

v0.103 の命題 `prop:split-nonmonomial-multiplicity-one-staggered-two-two-support` は両分裂商の重複度一の $(2,2)$ 型で始端の重みと両結合の支持を制限する。命題 `prop:split-nonmonomial-multiplicity-one-staggered-two-two-p` は順向き結合の重み一も排除する。交換子列と二次評価は本文で比較する。

v0.102 の命題 `prop:split-two-three-multiplicity-one-aligned-two-two` と命題 `prop:split-one-three-multiplicity-one-aligned-two-two` は、両分裂商の重複度一の $(2,2)$ 型で始端が揃う配置を排除する。右核と交換子像の各重みでの評価は本文で計算する。`python scripts/check_split_zero_three_chain.py` で $g=uw$ の階数一の跡変形を有理数上の二点で照合する。

v0.101 の命題 `prop:split-nonmonomial-multiplicity-one-jordan` は両分裂商の重複度一の零側から $(4)$ と半単純型を排除する。第一・第二方向の評価と、巡回行列の跡変形を本文で計算する。`python scripts/check_split_zero_three_chain.py` で半単純な枝の跡変形を有理数上の二点で照合する。

v0.100 の定理 `thm:split-nonmonomial-multiplicity-zero-exclusion` は両分裂商の重複度零を全排除する。`python scripts/check_split_zero_three_chain.py` で最後の十二表示の接合階数と第二方向の剛性階数を確認し、重み $(0,1)$ の跡変形を有理数上の二点で照合する。

v0.99 の命題 `prop:split-nonmonomial-multiplicity-zero-three-one-one-mixed-top` は両分裂商の重複度零で短い鎖の重み $(0,2),(1,2)$ を排除する。`python scripts/check_split_zero_three_chain.py` で $g=w^2$ の十三表示の接合階数と第二方向の剛性階数を確認し、$g=uw$ の二つの跡変形を各二点で照合する。

v0.98 の命題 `prop:split-nonmonomial-multiplicity-zero-three-one-one-extreme` は両分裂商の重複度零で $(3,1,1)$ 型の短い鎖の重み $(0,0),(2,2)$ を排除する。`python scripts/check_split_zero_three_chain.py` で五表示の接合階数十八と第二方向の剛性階数を確認する。

v0.97 の定理 `thm:split-nonmonomial-multiplicity-zero-four-one` は分裂商 $\{1,3\},\{2,3\}$ 型の重複度零で $(4,1)$ 型を全排除する。`python scripts/check_split_zero_three_chain.py` で $g=uw$ の六表示の接合階数十八と剛性階数二十二または二十三を確認する。

v0.96 の定理 `thm:split-nonmonomial-multiplicity-zero-three-two` は分裂商 $\{1,3\},\{2,3\}$ 型の重複度零の $(3,2)$ 型を全排除する。命題 `prop:split-nonmonomial-multiplicity-zero-four-one-top` は $(4,1)$ 型の重み三の短い鎖も排除する。交換子と二次評価の重み別比較は本文で行う。

v0.95 の命題 `prop:split-nonmonomial-multiplicity-zero-jordan` は分裂商 $\{1,3\},\{2,3\}$ 型で重複度零の Jordan 型と $(3,2)$ 型の相対重みを制限する。交換子と両二次評価を本文で計算する。`python scripts/check_split_zero_three_chain.py` で始端が揃う $g=uw$ の四表示の接合階数十八と第二方向の剛性階数二十四を有理関数体上で確認する。

v0.94 の定理 `thm:split-zero-three-exclusion` は分裂商 $\{0,3\}$ 型を全排除する。$(2,2,1)$ 型の右核、交換子余核、跡変形は本文で計算する。`python scripts/check_split_zero_three_chain.py` で始端が揃う二枝の跡変形を各二点で照合する。

v0.93 の定理 `thm:split-zero-three-multiplicity-zero-three-one-one` は $(3,1,1)$ 型を全排除する。最後の重み $(1,1)$ の枝は、接合余核を固定する階数一の跡変形により排除する。`python scripts/check_split_zero_three_chain.py` で重み $(1,2)$ と $(1,1)$ の三つの跡変形を各二点で照合する。

v0.92 の命題 `prop:split-zero-three-multiplicity-zero-three-one-one-extreme` は $(3,1,1)$ 型で短い鎖の少なくとも一本が重み一にあることを示す。`python scripts/check_split_zero_three_chain.py` で重み $(0,2)$ の最後の表示の剛性階数二十三を有理関数体上で確認する。

v0.91 の命題 `prop:split-zero-three-multiplicity-zero-three-two-weights` は重複度零の $(3,2)$ 型で両鎖の終端の重みが一致することを示し、定理 `thm:split-zero-three-multiplicity-zero-three-two` で残余も排除する。`python scripts/check_split_zero_three_chain.py` で二表示の接合階数と剛性階数を有理関数体上で確認し、二つの跡変形も各二点で照合する。

v0.90 の命題 `prop:split-zero-three-multiplicity-zero-four-one-initial` は重複度零の $(4,1)$ 型を全排除する。交換子、二次評価と跡変形は本文で計算する。`python scripts/check_split_zero_three_chain.py` で重み零の跡変形を有理数上の二点で照合する。

v0.89 の命題 `prop:split-zero-three-multiplicity-zero-jordan` は重複度零の Jordan 型を四型に限定する。右核と接合余核の計算および巡回行列の跡変形は本文に記す。`python scripts/check_split_zero_three_chain.py` でこの変形を有理数上の二点で照合する。

v0.88 の定理 `thm:split-zero-three-multiplicity-one-exclusion` は分裂商 $\{0,3\}$ 型の正の重複度を全排除する。`python scripts/check_split_zero_three_chain.py` で最後の二表示の接合階数十八と第二方向の剛性階数二十二を有理関数体上で確認する。

v0.87 の定理 `thm:split-zero-three-multiplicity-one-three-one-middle-p` は順向き結合が重み一に値を持つ枝を全排除する。二次評価、右核の次元、交換子列を本文で比較する。

v0.86 の定理 `thm:split-zero-three-multiplicity-one-three-one-lower` は $(3,1)$ 型の短い鎖の重み零を全排除する。`python scripts/check_split_zero_three_chain.py` で二表示の接合階数十八と第二方向の剛性階数二十三を有理関数体上で確認し、四つの跡変形を有理数上の各二点で照合する。

v0.85 の命題 `prop:split-zero-three-multiplicity-one-three-one-p-weights` は順向き結合の重みを短い鎖の重み以下に限定する。交換子列、右核、接合像の次元を本文で計算する。

v0.84 の命題 `prop:split-zero-three-multiplicity-one-three-one-q` は $(3,1)$ 型の逆向き結合だけの枝を絞る。定理 `thm:split-zero-three-multiplicity-one-three-one-p` で残余も排除する。右核、交換子、二次評価、および接合階数を固定する跡変形を本文で計算する。`python scripts/check_split_zero_three_chain.py` で最後の跡変形を有理数上の二点で照合する。

v0.83 の定理 `thm:split-zero-three-multiplicity-one-two-one-one-exclusion` は $(2,1,1)$ 型を全排除する。`python scripts/check_split_zero_three_chain.py` で最後の順向き結合六表示の接合階数と剛性階数を有理関数体上で確認し、両方向結合の三つの跡変形を有理数上の各二点で照合する。

v0.82 の命題 `prop:split-zero-three-multiplicity-one-two-one-one-mixed` は重み $(0,1)$ の順向き結合に長い鎖の始端成分が必要であることを示す。二次評価と直和分解は本文に記す。`python scripts/check_split_zero_three_chain.py` で、順向き結合が重み零の短い鎖だけに値を持つ二つの枝の跡変形を、それぞれ有理数上の二点で照合する。

v0.81 の定理 `thm:split-zero-three-multiplicity-one-two-one-one-lower` は重み $(0,0)$ を全排除する。`python scripts/check_split_zero_three_chain.py` で順向き結合の二表示の剛性階数を有理関数体上で確認し、両方向結合の跡変形を有理数上の二点で照合する。

v0.80 の定理 `thm:split-zero-three-multiplicity-one-two-one-one-upper` は重み $(1,1)$ を全排除する。`python scripts/check_split_zero_three_chain.py` で終端結合の二表示と始端結合の一表示の剛性階数を有理関数体上で確認する。一方向結合の跡変形も各方向で有理数上の二点を照合する。

v0.79 の定理 `thm:split-zero-three-multiplicity-one-two-one-one-upper-two-way` では、$(2,1,1)$ 型の重み $(1,1)$ の両方向結合を、接合階数十八を保つ跡変形で排除する。`python scripts/check_split_zero_three_chain.py` で三つの次元配置の変形をそれぞれ有理数上の二点で照合する。

v0.78 の定理 `thm:split-zero-three-multiplicity-one-two-one-one-weights` は、$(2,1,1)$ 型で長い鎖から外れる重みを排除する。右核と接合余核の計算、および跡変形は本文で再現できる。`python scripts/check_split_zero_three_chain.py` で重み二の二つの変形をそれぞれ有理数上の二点で照合する。

v0.77 の定理 `thm:split-zero-three-multiplicity-one-top-q` は、終端空間に支持する逆向き結合を排除する。定理 `thm:split-zero-three-multiplicity-one-top-exclusion` は順向き結合も排除する。接合階数を保ったまま終端ブロックの跡を変える計算は本文に記す。`python scripts/check_split_zero_three_chain.py` は順向き・逆向きの終端結合でそれぞれ有理数上の二点を照合する。

v0.76 の命題 `prop:split-zero-three-multiplicity-one-top-q` は逆向き結合の支持を始端と中間に分け、右核と接合余核での評価を比較する。始端の表示は `python scripts/check_split_zero_three_chain.py` で接合階数十八と第二方向の剛性階数十九を有理関数体上で確認できる。中間の枝は接合階数十八を保つ跡変形で排除し、その二点では有理数上で接合階数十八、跡 $4/3,19/12$ を確認した。

v0.75 の定理 `thm:split-zero-three-multiplicity-one-top-two-way` は、最高重みの短い鎖を持つ $(3,1)$ 型の両方向結合を全排除する。本文の交換子余核と二次評価の計算で再現できる。交わりが零の枝では、接合写像を零と仮定すると始端の $u^2$ 評価が非零となる。
v0.74 の命題 `prop:split-zero-three-multiplicity-one-top-chain` は、最高重みの短い鎖を持つ $(3,1)$ 型の両方向結合に対する必要条件である。右核の次元、交換子列、第一方向の接写像を本文で直接比較する。LuaLaTeX で297ページの PDF と SyncTeX を生成し、最終組版ログに警告、はみ出し・不足、欠落文字がないことを確認した。
v0.73 の重複度一・$(2,2)$ の全排除は定理 `thm:split-zero-three-multiplicity-one-two-two-exclusion` による。一段ずれた配置の接合階数を調べ、重み一の最後の枝の跡変形を有理数上の二点で照合した。latexmk で297ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.72 の重複度一・$(2,2)$ における同じ開始重みの排除は命題 `prop:split-zero-three-multiplicity-one-aligned-exclusion` による。`python scripts/check_split_zero_three_chain.py` で最後の表示の接合階数18と第二方向の剛性階数21を有理関数体上で確認した。latexmk で295ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.71 の重複度一・$(2,2)$ における両方向結合と鎖の重みの制約は定理 `thm:split-zero-three-multiplicity-one-two-two-coupling` による。$P=0$ の場合に右核と交換子像の零側射影を比較し、$q\ne0$ の跡変形を有理数上の二点で照合した。latexmk で294ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.70 の重複度一・$(2,2)$ における $q$ の非零性は定理 `thm:split-zero-three-multiplicity-one-two-two-q` による。二本の鎖が一段ずれる場合の交換子の列と接合階数を比較し、中間の重みの接合 block と交換子の列を記号行列で照合した。latexmk で293ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.69 の重複度一の制約は命題 `prop:split-zero-three-multiplicity-one-three-one` と `prop:split-zero-three-multiplicity-one-two-two` による。短い鎖の重みを調べ、$(2,2)$ の一方向結合で跡変形を構成し、その二点で接合階数十八と跡の変化を有理数上で照合した。latexmk で292ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.68 の $\{0,3\}$ 型の重複度一の Jordan 型の制約は命題 `prop:split-zero-three-multiplicity-one-length-four` と系 `cor:split-zero-three-multiplicity-one-jordan` による。$D^2$ の余核と第二成分の接写像を用い、鎖の交換子成分と $D^2$ の評価を記号行列で照合した。latexmk で291ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.67 の $\{0,3\}$ 型の重複度二の全排除は定理 `thm:split-zero-three-multiplicity-two-exclusion` による。$J-tF$ が非零の場合は相対係数の変形、零の場合は接合像の次元を用いる。変形で交換子と第一成分の零側への射影が固定されることを記号行列で照合した。latexmk で290ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.66 の結合支持の制約は命題 `prop:split-zero-three-multiplicity-two-support` による。交換子像と右核の零側への射影から、一側の配置を重み $-1,0$ に限定し、排除した重み $0,1$ の交換子列を記号行列で照合した。latexmk で289ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.65 の短い鎖の重み二の排除は定理 `thm:split-zero-three-multiplicity-two-short-weight-two` による。長い鎖の始端と終端への結合を分け、接合列と第二方向の剛性を比較し、短い鎖に残る成分を両根について記号行列で照合した。latexmk で288ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.64 の短い鎖の重みの制約は命題 `prop:split-zero-three-multiplicity-two-short-weight` による。負の二重みと重み三で、接合列および接空間条件を比較し、重み $-1,3$ の矛盾する成分を記号行列で照合した。latexmk で287ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.63 の逆向き結合の階数二の全排除は定理 `thm:split-zero-three-multiplicity-two-rank-one` による。右核の次元二・三それぞれについて、交換子像の純粋な一側部分と重みの制約を比較し、下側の交換子列と第二成分の二次評価を記号行列で照合した。latexmk で285ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.62 の階数二の逆向き結合の制約は命題 `prop:split-zero-three-multiplicity-two-rank-p` による。交換子の零側射影が階数一へ落ちる表示を取り、第二右核の次元二・三を比較し、交換子と短い鎖に残る評価を記号行列で照合した。latexmk で285ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.61 の重複度二の両方向結合での階数制約は命題 `prop:split-zero-three-multiplicity-two-rank-q` による。第二成分の接合階数下界が等号の場合に交換子像と右核の射影を比較し、最後の非零成分を両根について記号行列で照合した。latexmk で284ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.60 の $\{0,3\}$ 型の重複度二における両方向結合の必要性は定理 `thm:split-zero-three-multiplicity-two-both-directions` による。第二成分の $uw$ の評価と交換子像の零側への射影を比較し、記号行列でこれらの評価を照合した。latexmk で282ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.59 の逆向き一方向結合で $LP=0$ の場合の排除は命題 `prop:split-zero-three-multiplicity-two-reverse` による。`python scripts/check_split_zero_three_chain.py` で最後の表示の接合階数18と第二方向の剛性階数16を有理関数体上で照合した。latexmk で282ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.58 の $\{0,3\}$ 型の重複度二・$(2,1)$ 型の一方向結合の全排除は定理 `thm:split-zero-three-multiplicity-two-one-way-exclusion` による。`python scripts/check_split_zero_three_chain.py` で最後の表示の接合階数18と第二方向の剛性階数20を有理関数体上で照合した。latexmk で281ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.57 の $\{0,3\}$ 型の重複度二・長さ三の鎖の排除は定理 `thm:split-zero-three-multiplicity-two-length-three` による。交換子像の $D^2$ の余核への射影と第一成分の接写像を比較し、交換子と鎖の端での二次評価を記号行列で照合した。latexmk で279ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.56 の $\{0,3\}$ 型の重複度二・半単純零側の全排除は定理 `thm:split-zero-three-multiplicity-two-semisimple-exclusion` による。第二成分の $w^2$ 方向の評価が接写像で消えることを右核の分解から示す。有理数例で混合列と零側のみの列の評価を縮約行列と照合した。latexmk で278ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.55 の $\{0,3\}$ 型の重複度二・半単純零側の制約は命題 `prop:split-zero-three-multiplicity-two-semisimple` による。第二成分の $uw$ 方向の評価を接合余核で比較し、有理数例で交換子と第二成分の二列を縮約行列と照合した。latexmk で277ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.54 の $\{0,3\}$ 型の重複度三の全排除は定理 `thm:split-zero-three-multiplicity-three` による。第二成分の接合像を右核の一側射影で表して、両成分の接空間条件を比較する。交換子と第一成分の評価式を記号行列で照合した。latexmk で277ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.53 の両方向結合の制約は命題 `prop:split-multiplicity-three-two-way` による。第二拡大の像と交換子像の零側への射影を比較し、射影の式と二次評価の作用を記号行列で照合した。latexmk で275ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.52 の重複度三・長さ二の鎖における一方向結合の全排除は定理 `thm:split-multiplicity-three-one-way-exclusion` による。可換な一側の二作用で接合列を比較し、階数一の混合右核と接合列を記号行列で照合した。latexmk で274ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.51 の重複度三の一方向結合の制約は命題 `prop:split-multiplicity-three-one-way` による。正規化した pencil の交換子像と第二拡大成分の階数下界を用いる。鎖基底の記号行列で交換子と二つの接合列を照合した。latexmk で273ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.50 の重複度四の全排除は定理 `thm:split-nonmonomial-multiplicity-four-exclusion` による。第一・第二拡大成分の接合列を、重み付き巡回表示の交換子余核で比較し、一次元四段の有理数例で五つの接合列を縮約行列と照合した。latexmk で272ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.49 の分裂商の重複度制約は命題 `prop:split-nonmonomial-high-multiplicity` による。pencil の primary 分解と、二つの次数を下げる作用の共通核・共通像の余核から巡回表示を得る。有理数のブロック例で左核・接合列と二つの階数式を直接照合した。latexmk で271ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.48 では `python scripts/check_double_line_eighth.py` を実行し、第8型の最後の二表示の第二方向の剛性階数22を有理関数体 QQ(t) 上で照合した。交換子階数二では四通りの根の選択に対し跡変形の接合行列の恒等式を確認した。全排除は定理 `thm:double-line-eighth-exclusion` による。latexmk で270ページの PDF と SyncTeX を生成し、最終ログに警告、組版のはみ出し・不足、欠落文字がないことを確認した。

v0.47 の重みの排除は命題 `prop:double-line-eighth-length-three-weights` による。交換子像と接合像を鎖基底で比較し、重み三の場合は $Gd$ と $Gb_1$ の列から跡が変わる変形を得る。右核三次元枝の鎖座標を訂正し、残る二つの根の表示の非零冪零自己準同型を行列で照合した。論文を latexmk でビルドし、269ページの PDF と SyncTeX を生成した。最終ログに警告、組版のはみ出し・不足、欠落文字はない。

v0.46 では `python scripts/check_double_line_eighth.py` で第8型の単根・平方零枝の三つの跡が変わる族を検算した。最終の同一重み十表示とずれた重み二表示では、第二方向の剛性階数を有理関数体 QQ(t) 上で照合した。一般の排除は命題 `prop:double-line-eighth-squarezero-kernel-exclusion` と定理 `thm:double-line-eighth-squarezero-exclusion` による。

論文を latexmk でビルドし、268 ページの PDF と SyncTeX を生成した。最終ログに警告、組版のはみ出し・不足、欠落文字はない。

v0.45 では `python scripts/check_double_line_eighth.py` で第8型の単根・階数三の小さい右核に対する交換子の階数障害と、一固有値側の scalar を動かす二例を検算した。一般の排除は命題 `prop:double-line-eighth-simple-rankthree-kernel` による。
LuaLaTeX/latexmk は終了コード0で、264頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.44 では `python scripts/check_double_line_eighth.py` で、第8型の単根・階数二の最後の四つの変形族につき、各二点で接合階数十八と trace の変化を有理数上で照合した。全パラメータの排除は命題 `prop:double-line-eighth-simple-ranktwo-restrictions` と定理 `thm:double-line-eighth-simple-ranktwo-exclusion` の証明による。
LuaLaTeX/latexmk は終了コード0で、263頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.43 では `python scripts/check_double_line_eighth.py` で、第8型の重複度二の最後の四族につき、接合階数十八と第二方向の剛性階数二十二を有理関数体 QQ(t) 上で確認した。階数十八の全特殊点への上界の延長と残余族の被覆は定理 `thm:double-line-eighth-double-factor-exclusion` による。
LuaLaTeX/latexmk は終了コード0で、260頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.42 では `python scripts/check_double_line_eighth.py` を実行した。第8型の重複度二・交換子階数一で、結合階数一の四表示の自己準同型次元、結合階数二の直和例二例と最終二表示の剛性階数を有理数上で照合した。一般の排除は命題 `prop:double-line-eighth-double-commutator-one` による。
LuaLaTeX/latexmk は終了コード0で、259頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.41 では `python scripts/check_double_line_eighth.py` で、第8型の重複度二・非零固有値半単純の三例に対し、二方向結合での接写像の階数上界と、片方向結合の二つの重みでの直和分解を有理数上で照合した。一般の排除は命題 `prop:double-line-eighth-positive-defect-support` と系 `cor:double-line-eighth-double-eigenvalue-semisimple-exclusion` による。
LuaLaTeX/latexmk は終了コード0で、256頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.40 では `python scripts/check_double_line_eighth.py` で、第8型の重複度零・階数二の境界七例を有理数上で照合した。残る二重み型では、単射・全射の二つの変形について trace の変化と階数十八を確認した。一般の全排除は命題 `prop:double-line-eighth-binary-three-one-one`、系 `cor:double-line-eighth-binary-two-levels`、定理 `thm:double-line-eighth-binary-ranktwo-exclusion` による。
LuaLaTeX/latexmk は終了コード0で、254頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.39 では `python scripts/check_double_line_eighth.py` で、第8型の重複度零・階数三の最終二配置から得られる五通りの変形につき、trace の変化と階数十八を各二点で有理数上で照合した。全パラメータと重根境界を含む排除は定理 `thm:double-line-eighth-binary-rankthree-exclusion` の証明による。
LuaLaTeX/latexmk は終了コード0で、251頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.38 では `python scripts/check_double_line_eighth.py` で第8型の $(4,1)$ の最終二表示の両方向の剛性階数、二つの重みの trace が変化する族、$(3,2)$ の両端配置での接合写像を有理数上で照合した。全境界の解析は命題 `prop:double-line-eighth-binary-rankthree`、`prop:double-line-eighth-four-one-exclusion` と系 `cor:double-line-eighth-three-two-weights` による。
LuaLaTeX/latexmk は終了コード0で、249頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.37 では `python scripts/check_double_line_eighth.py` で第8型の境界五例につき、第二拡大成分の接合写像を元の接合写像の余核に射影し、その線型像の階数上界を有理数上で照合した。全排除は命題 `prop:double-line-eighth-binary-rankone` と系 `cor:double-line-eighth-rankone-exclusion` による。
LuaLaTeX/latexmk は終了コード0で、247頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.36 では `python scripts/check_double_line_eighth.py` で第8型の四つのブロック例につき、左右核と接合写像の圧縮式を元の縮約行列と有理数上で照合した。一般の重複度の上界と境界条件は命題 `prop:double-line-eighth-w-multiplicity`、`prop:double-line-eighth-ranktwo-bound` による。
LuaLaTeX/latexmk は終了コード0で、245頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.35 では `python scripts/check_double_line_mixed_completions.py` で二重直線商の第5・第7型を検証した。Jordan 鎖の四型から連結な485重み配置を再帰生成し、接合階数の ideal で自己準同型の小行列式が消えることを有理数上で確認した。各鎖型・第一 net 型の一例では、縮約階数を元の縮約行列の階数と直接照合した。全境界の被覆は主稿の定理 `thm:double-line-fifth-seventh-exclusion` にある。
LuaLaTeX/latexmk は終了コード0で、244頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.34 では `python scripts/check_double_line_zero_boundary.py` で、階数二の三つの次元分割につき階数一自己準同型を有理数上で照合した。階数三かつ零固有値が半単純な例では、二つの向きの接合写像も第5・第7型に対して検算した。第7型の可逆 $N_v$ 枝では二つの Jordan 型の交換子の対角成分と重みの互いに素な条件を照合した。一般の排除は主稿の命題 `prop:double-line-zero-semisimple-exclusion` と系 `cor:double-line-seventh-pure-v-exclusion` による。
LuaLaTeX/latexmk は終了コード0で、242頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.33 では `python scripts/check_double_line_lifts.py` で二重直線商の第3・第5・第7型の矢安定化作用を有理数上で照合した。第3型の全排除と第5・第7型の可逆チャートへの縮約は主稿の定理 `thm:double-line-third-exclusion` とその直後に証明を記す。
LuaLaTeX/latexmk は終了コード0で、241頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.32 では `python scripts/check_smooth_image_family.py` を実行し、偏差の像を固定する族の境界六例で、交換子の像と接合写像の階数を有理数上で照合した。固有値の重なり、特異な二次元 block、商の非巡回性を含む。一般の全排除は主稿の定理 `thm:smooth-quotient-no-rigid-completion` による。
LuaLaTeX/latexmk は終了コード0で、240頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.31 では `python scripts/check_smooth_two_nontangent_lines.py` を実行し、二次元・三次元の巡回 Jordan 型の組合せ六例で、Sylvester 方程式と接合写像の階数五を有理数上で確認した。全境界への階数上界と剛性による排除は主稿の定理 `thm:smooth-two-nontangent-lines-exclusion` で証明する。
LuaLaTeX/latexmk は終了コード0で、238頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.30 では `python scripts/check_smooth_rankone_jets.py` を実行し、交換子階数二の25個の巡回 Jordan 例で、接合写像の直接計算と Laurent 圧縮公式の六係数を有理数上で照合した。階数は3が9例、6が16例。全排除の一般証明は主稿の定理 `thm:smooth-rank-one-product-full-exclusion` にある。
LuaLaTeX/latexmk は終了コード0で、237頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.29 では `python scripts/check_smooth_repeated_factors.py` で19個の巡回 Jordan 例につき、指定直線の重複度と残余因子の交点における微分を厳密に照合した。一般の主張は主稿の行列式公式による。
LuaLaTeX/latexmk は終了コード0で、235頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.28 では `python scripts/check_diagonal_rank_two_blocks.py` で可逆ブロックを含む固定1674表示、一変数228表示、二変数6表示を検査した。
`python scripts/check_diagonal_large_weights.py` で三次元重みを含む75支持を生成し、非Schurの15支持の構造を照合し、60開軌道の代表と階数を厳密に検証した。
LuaLaTeX/latexmk は終了コード0で、233頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.27 では `python scripts/check_diagonal_rank_one_blocks.py` で重複重みを持つ階数一 block の全表示を生成した。非零行列式の固定2544表示と一変数165表示について、階数・特殊化・第二方向の剛性を厳密に照合した。
LuaLaTeX/latexmk は終了コード0で、232頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.26 では `python scripts/check_diagonal_thin_completions.py` で全対角矢作用がある8型を処理した。3732の完全マッチングを持つ木、300の一閉路支持、3の二閉路支持について、階数と係数の特殊化を厳密に照合した。
LuaLaTeX/latexmk は終了コード0で、231頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.25 では `python scripts/check_cross_smooth_singular.py` で非分裂二直線商・滑らかな商の矩形階数、十四の型・族の座標点、および族の例外値を厳密に照合した。共通計算を使う `check_jordan_split_singular.py` も再実行した。
LuaLaTeX/latexmk は終了コード0で、230頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.24 では `python scripts/check_jordan_split_singular.py` で二重直線商・分裂商の18型の矢安定化、矩形 incidence、各射影チャートの ideal と残存一次核を厳密に照合した。非零枝を全排除する三型の導分も確認した。
LuaLaTeX/latexmk は終了コード0で、228頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.23 では `python scripts/check_four_component_partner.py` で二重直線・分裂商の8係数層の pivot、隣接拡大の制限、最終 corner の恒等式を厳密に検証した。
LuaLaTeX/latexmk は終了コード0で、227頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.22 では `python scripts/check_paired_linear_kernels.py` で二商の組合せ四通りについて、両方の核の向きで対角階数・拡大の接合式を照合した。逆向きでは残る双線型 corner の恒等式を記号的に確認した。
LuaLaTeX/latexmk は終了コード0で、225頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.21 では二重直線商の八代表と分裂商の十代表について，Koszul block の incidence 階数13と商が零となる点の階数2/3を `check_linear_kernel_extensions.py` で検算した。
LuaLaTeX/latexmk は終了コード0で、224頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.20 では最後の交差商の全排除を証明した。
`check_cross_quotient_nonsingular.py --residual-models` で主稿が覆う24表示を再生成した。
LuaLaTeX/latexmk は終了コード0で、223頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.19 では二次元空間を結ぶ B block が可逆な二表示を排除した。
`check_cross_quotient_nonsingular.py --residual-models` で残余4表示の内訳を確認した。
LuaLaTeX/latexmk は終了コード0で、222頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.18 では三段の次元列 (1,3,1) を排除した。
`check_cross_quotient_nonsingular.py --residual-models` で残余6表示の内訳を確認した。
LuaLaTeX/latexmk は終了コード0で、220頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.17 では三段のうち次元列 (3,1,1)、(1,1,3)、(2,1,2) を排除した。
`check_cross_quotient_nonsingular.py --residual-models` で残余8表示の内訳を確認した。
LuaLaTeX/latexmk は終了コード0で、219頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.16 では四段の内点型も排除した。
`check_cross_quotient_nonsingular.py --residual-models` で残余11表示の内訳を確認した。
LuaLaTeX/latexmk は終了コード0で、218頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.15 では四段の両端点型を排除した。
`check_cross_quotient_nonsingular.py --residual-models` で残余15表示の内訳を確認した。
LuaLaTeX/latexmk は終了コード0で、217頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.14 では二段・五段の全排除の証明を主稿に収録した。
`check_cross_quotient_nonsingular.py --residual-models` で全24表示と残余17表示の内訳を確認した。
LuaLaTeX/latexmk は終了コード0で、216頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

v0.13 の最後の交差商の二命題は主稿に証明を置く。
`check_cross_quotient_nonsingular.py --residual-models` を再実行し、24表示を確認した。
`check_cross_quotient_nonsingular.py --residual-rankone-check` では、階数一の接合公式を六チャートと全四つの次元分割で、固有値を
0, 1, 1/(c+1), 2, 3 から重複を許して選んだ互いに素な巡回 block の
4,500 組について、有理数上で incidence 行列の階数と照合した。
この照合は証明の補助であり、形式証明器と先行性の最終確認は未実施。
LuaLaTeX/latexmk は終了コード0で、215頁のPDFとSyncTeXを生成した。最終ログに警告・欠字・はみ出しはない。

## 1. 数学的な点検と厳密計算

主稿の証明と下記の有限計算を区別する。全次数tensor/AS/Poisson比較、
局所AS性・左右Noetherian性、全completionの有限性、Serre反復による認識、
曲面からの構成は数学的論証による。有限個のrank一致から全次数の結論を推測しない。
自然Jacobi schemeのradical・nilradical、Jordanian族、Wronski幾何などの既存計算資産も維持する。

今回の研究継続では、二次Frobenius・非Koszul例、M_cycの全rigid Schur completion不存在、
scalar商を持つ線型核netの二軌道の全completion排除、四次Serre分配欠損を点検した。
M_cycの全排除は、primitive kernel成分spanの不変性、a=1商と六次元拡大空間、
二次kernelのspan三以下・四・五の全場合、syzygyへの誘導作用、転置・変数交換の保存を
別の担当が読み直し、最終四候補の階数も別の構成から照合した。
二次非Koszul例はQQの明示入力と別のQQ(i)表示で全16cornerを独立に計算した。
四対角の交差複体、分配欠損の符号、Hilbert基準値、両端Ψとの同定、
上隣接cornerのK5によるHom消滅も直接証明を点検した。
M_dropではdetN=0の全核次数と拡大、detN≠0のLie持上げ・半単純性・全二重重みの被覆を点検した。
250表示→32表示→204二重重み表示→40族という有限生成を再実行し、
二段16族と三・四段24系の全56成分を、全係数値を覆う形で排除した。
24系の全idealと全成分を本文の表に置き、表のidealとの同一性・成分間の相互非包含も別に検算した。
generic Φ19の八成分の境界は、minorの恒等式と全境界上の定数非scalar射影で検証した。
共通一次因子付きのscalar商軌道は、独立に求めたstabilizerと追加導分のsyzygy作用、
一次核の二商型・二次核span4/5の全場合、両転置の階数を点検した。
線型核第一netの全分類では、二次元商の五型、Hom/Ext/End、全群作用と有限同一視を直接点検した。
Jordan8・分裂10・非分裂二直線18型と2族・smooth五次式の全重複型を合わせた43/3/1の集約は、
別の担当による証明読解と独立実行でも照合した。五点ideal sheafの表示、block階数式、
拡大接空間から第一方向の剛性への単射、rank一摂動の開枝の全係数排除を点検した。
開枝の全排除は重み付き双線型式の論証による。二つの有理数例は証明の代用ではない。
Cauchy例の全支持・両Schur・Φ18・両Ψ18/24・非二次性・相異なる五点因子を厳密に検算した。
交差商では六型の全detN=0枝を、一次核のblock下界、二次核span≤3の縮小、
span4の二段scalar block構造、span5の全行空間の四場合で点検した。
M2,M3,M6の非零枝は538→64→328→88の生成から全有理chartを再実行し、
線型係数が零となる枝と19次minorの全零点を保持して、全rank18点でΨ_N<26を確認した。
最後のM4ではN_u可逆の全Jordan型を、rankB1のprimary分解、二段のSylvester写像、
三段のcyclic性と固定Mの変形により排除した。この部分は計算表でなく本文の構造的証明による。
交差商・smooth商の任意の拡大と線型核第二netの普遍排除も、三つの定数blockと全五商型から点検した。二次核span4にも、十五の先頭単項式集合と半安定性から普遍下界を得た。
smooth商ではrank一摂動の全支持とCauchy型の全対角係数を点検し、
後者の七変数の恒等式と全点での拡大核の直線性を記号計算した。
被約行列式からの接線正規化、rank一摂動の双対conic因子禁止のtrace論証、
既知の階数一交換子三角化の一次本文を確認した。新しい主要論証は別担当の独立読解でも照合した。
研究ノートの五成分二次核のrank1超平面表示も独立読解し、全Hのbrick性、
左右核の次数・span、右基点rank2の条件を確認した。二基点例とsyzygy恒等式は別に厳密計算した。
形式証明器による検証ではない。
既存の候補商・23方程式・有限étale層別、同変形式比較・自動代数化、
古典GIT fiberの四成分・九標準形族、曲面構成には本文に証明がある。
これらすべてを今回再検証したという意味ではない。
既知定理そのものの独立再証明や形式証明器による検証は行っていない。
新規性の網羅的確認は未了であり、一般の第一netを含む完全分類は未達である。

計算にはPython、SymPy、大規模線型計算にはpython-flintを使う。
有理数・整数による厳密計算が中心で、境界の係数族にはQQ(i)と有理関数体上の行消去を使う。
Serre複体では有限体での階数下限と整数上の複体恒等式から有理数上の階数を確定する。
浮動小数点のrank判定やパラメータの標本値からのgeneric rank推定は用いない。
依存は [requirements.txt](../requirements.txt)。

```sh
python -m pip install -r requirements.txt
python scripts/check_numerics.py
python scripts/check_classical_tensor.py
python scripts/check_poisson.py
python scripts/check_surface_extensions.py
python scripts/check_tensor_obstruction.py
python scripts/check_relation_net.py
python scripts/check_jordanian.py
python scripts/check_jacobi_scheme.py
python scripts/check_global_recognition.py
python scripts/check_completion_classification.py
python scripts/check_determinant_geometry.py
python scripts/check_serre_recognition.py
python scripts/check_jacobi_nilpotents.py
python scripts/check_jordanian_completion.py
python scripts/check_net_geometry.py
python scripts/check_wronski_geometry.py
python scripts/check_serre_obstruction.py
python scripts/check_serre_corners.py
python scripts/check_first_net_stability.py
python scripts/check_linear_kernel_extensions.py
python scripts/check_linear_kernel_incidence.py
python scripts/check_quadratic_boundary.py
python scripts/check_cycle_completion.py
python scripts/check_rank_drop_completion.py
python scripts/check_rank_drop_nonsingular.py
python scripts/check_scalar_quotient_completion.py
python scripts/check_cross_quotient_completion.py --invariant-table
python scripts/check_cross_quotient_nonsingular.py
python scripts/check_cross_quotient_nonsingular.py --residual-models
python scripts/analyze_candidate.py --self-check
```

v0.12で実施した以下の計算のPython資産は31ファイル（実行入口29本と共有モジュール2本）である。
v0.12の研究継続で実行し、終了コード0を確認した13本は次のとおり。
他の既存16本は今回再実行していない。

| 実行 | 実際に確認した結果 |
| --- | --- |
| `python scripts/check_first_net_stability.py` | 既存Euler表・境界・block恒等式に加え、scalar商の拡大商次元3と二代表、M_cycの三stabilizer恒等式、M_dropの五stabilizer・Ga指数・rotation cocharacter・det固有型をQQ/QQ(i)で確認。 |
| `python scripts/check_cycle_completion.py` | primitiveな不変二次単項式空間の全一覧、六syzygyと誘導作用・双対annihilator、Jordan商のgauge商18/12→6と全作用表、最終四候補のΘ49・Φ18/19/20/22・唯一18でΨ20、転置・変数交換を確認。 |
| `python scripts/check_quadratic_boundary.py` | 有理数入力からrankΦ18・全支持・全quad3/4/5・両gate(49,15)/(49,20)・全16cornerの複体恒等式とExt総(0,19,288,1366)を確認。 |
| `python scripts/check_serre_corners.py` | 古典/Jordanian/独立有理基底/旧非二次境界/新二次境界の5入力。両gate、EndのK4への像、両端・下三角・全対角、三関係配置からの四次商・欠損、K5と上隣接Homを確認。新二次例の四次商は(34,83,183,29)、欠損は(11,0,0,6)。 |
| `python scripts/analyze_candidate.py --self-check` | 古典・Jordanian・非二次境界・新二次境界、独立有理基底、入力rank、第一net診断を照合。別に `--demo quadratic-boundary --first-serre` も実行し、全quad通過とSerre失敗を同時に確認。 |
| `python scripts/check_net_geometry.py` | M_cycの入力を共通化した後も、古典/非交代の認識・Artin Hilbert関数・rank-drop境界の既存assertが成立することを確認。 |
| `python scripts/check_rank_drop_completion.py` | M_dropのdetN=0枝。一次核・二次核span4の拡大商と全候補、7代表の転置・変数交換を含む28階数、span5の全P1族の20次minorとt=1のΨ15を厳密に検証。 |
| `python scripts/check_rank_drop_nonsingular.py` | M_dropのdetN≠0枝。250→32→204→40の全生成、二段の独立D/S像一致、24二次系の全56成分被覆、generic Ψの全値、8成分の19次minorと各因子零超平面の可換射影を検証。 |
| `python scripts/check_scalar_quotient_completion.py` | 共通一次因子付きのscalar商代表。stabilizer、追加導分の作用、一次核の二商型、span5の全不変超平面、両転置のΦ/Ψを検証。全二軌道の不存在には本文のM_drop定理も用いる。 |
| `python scripts/check_linear_kernel_extensions.py` | 五商型のdet/End/両Hom/Ext、Jordan全群作用と8代表、分裂の独立Affine作用と16→10代表、crossの貼合せと18型・2族・S3恒等式、smoothのSL2作用・六係数五次式・普遍adjugateを検証。 |
| `python scripts/check_linear_kernel_incidence.py` | Laurent六係数とgauge、全961支持対・Schur支持241対・80個のnormal rank3、自由非可換代数の接合式、Cauchy七変数の恒等式と全点の核直線条件、四対角支持配置を検算。明示例のΦ18・全支持・両Θ49・両Ψ18/24・非二次性・五点因子も確認。 |
| `python scripts/check_cross_quotient_completion.py --invariant-table` | 六つの安定化Lie像、三つの定数Koszul block、span4のsyzygy上界に使う十五の単項式集合、36個のspan5矩形階数と十個の35×6単射を検算。補助の19+10拡大代表・全導分作用とΘ49も確認。五成分二次核の六行syzygy表示、双対rank2の左線型核、二基点Schur例のadjugate恒等式・両核span5・基点rank3・Θ49を厳密検算。 |
| `python scripts/check_cross_quotient_nonsingular.py` | 538→64→328→88の重み付き表示の全生成、二次式の全有理chartと全minor境界を再帰的に検証。M2/M3/M6の全rank18枝のΨ_N上界は23/21/24、未処理の非線型枝と残存候補は零。別に `--residual-models` でM4を覆う24表示・六chartの生成恒等式も確認。 |

nilpotentsと全Serre複体はpython-flintを用いて数分程度を要する。

| スクリプト | 再現資産の検証対象 | 計算だけでは結論しない内容 |
| --- | --- | --- |
| `check_numerics.py` | RR、Betti、Hilbert行列の両側逆、次数40までの漸化式、Euler degree40。 | 任意の関係空間のKoszul/AS性。 |
| `check_classical_tensor.py` | 525係数中48非零、SL2不変、一因子rank、二因子rank `(5,10,5,10)`、overlap7、接空間123、軌道102。 | 一般点のAS性、全形式比較。 |
| `check_poisson.py` | Jacobi23式、Plücker35式、conic制限rank5、二次radical30と差7、具体的nil類、A3局所bracketによる独立照合。 | 全radical/saturation、冪零指数・台、被約零点集合の大域分類の独立証明。 |
| `check_surface_extensions.py` | 任意の関数g(t,y,z)と可逆な体積密度uに対して、ambient Jacobi一成分、次数付き持上げのJacobi四成分、二つのpencil切断と四座標の八つの括弧、半modular係数と曲面制限を厳密記号計算。 | 大域コホモロジー、formality、全次数の量子積、代数化は本文と一次文献による。 |
| `check_tensor_obstruction.py` | 21次元slice、23次元余核、23×231二次係数行列のrank23、sl2三生成元と同変性、整数transvectant表示、Plücker射影との全係数恒等式。 | 線型tensor slice上の高次項消去。全形式比較は本文の別証明による。 |
| `check_relation_net.py` | 古典交代net、`adj(M0)=64qq^t`、quartic積rank15、det微分rank21、軌道rank54とminor `−2^90`、tensor一次商への誘導同型。 | 一般netをdetだけで分類すること、全AS locusの分類。 |
| `check_jordanian.py` | 四隣接表現でtwistの多項式両側逆、合成/道順序flip、SL2自己双対、古典関係空間との一致、全net行列と因数分解det。有限49組のVandermonde恒等式も照合。 | 全次数の結合律、AS/noetherian性、HH次元の独立した全行列計算。これらは本文の証明による。 |
| `check_jacobi_scheme.py` | GrassmannのBorel固定点でJacobi rank10とminor `−388800000`、conic代表点rank19、radicalの二次30個・追加三次3個、三次のrank483/585/588、98個のkernel三次式の包含、成分交差のHilbert関数 `(1,3)`、冪零元の二乗を加えたrank207→208。 | 射影全体への拡張とradical生成の全次数の証明は本文による。全nilradicalの追加計算は下記の別スクリプト。 |
| `check_global_recognition.py` | 古典点とJordanian点で25×25行列rank18、overlap7、復元tensorのrank `(5,10,5,10)`、Schur微分rank26/45、第一net固定の微分rank26、軌道rank103/105、縦軌道rank49、26次minor二つの厳密値。 | incidence全点のAS性、全軌道の分類、全点でのcompletion一意性。 |
| `check_completion_classification.py` | 中心作用が自明な五次元SL2表現の全候補、同変全射の列挙、古典候補のΦ階数18、可約候補の階数15・核10。 | Ext剛性、作用の持ち上げ、有限性は本文の証明による。 |
| `check_determinant_geometry.py` | Bezout降下、21×21のdet微分との恒等式、三既約成分の倍率 `(1,1/4,−1/6)`、逆作用素、補正なしの階数4反例。 | 高次量子化の明示公式、有限パラメーターでの全AS認識。 |
| `check_serre_recognition.py` | 古典とJordanianの双対Koszul複体を16cornerで構成し、整数上のd²=0とmod1000003の階数下限からQQ階数 `(179,1429,1801)`、Ext3の16corner・総次元1097を確定。3-RF排除の数値rank恒等式と、二次PBWを排除する全441組の単語計数も確認。 | 検算は最初のSerre反復だけ。全反復の消滅やNoetherian性はこの計算だけでは結論しない。PBW不可能性の対象は隣接矢基底とpath orderによる二次表示。 |
| `check_jacobi_nilpotents.py` | 次数2–5の全重みブロックのQQ階数23/483/5060/33707、666本のRREF初項、8個のS-pair、六次標準単項式60997、N²≠0の証明書。Hilbert級数・長さ385・指数3、primary商の長さ26507を照合。 | 全Gröbner基底は生成しない。六次の一致から全高次への移行は本文の次数2/3生成と合わせて証明。 |
| `check_jordanian_completion.py` | QQ[t]上の15×5第一関係のorientation gauge、exp/logとprimitive action、三因子twist恒等式、既知第二関係のuntwist、古典・Jordanianの有限gate `(49,26)`。冪零型 `(5),(3,2)` と冪零指数が変化するdual-number持上げも確認。 | 任意のrigid Schur加群の相対untwist・一意性は本文の証明。標本だけから全completionを分類しない。 |
| `check_net_geometry.py` | 古典netと非交代な基底変換についてdet=0、四次minor係数rank15。Artin Hilbert関数 `(1,3,1)` と乗法pairing、rank-drop例のrank5 inclusion・四次minor rank10。 | 一定階数netの全分類は本文の束とgraded resolutionの証明。M_dropの全AS completion排除は下記の二つのcompletion入口と本文による。 |
| `check_wronski_geometry.py` | 21個の単項式Wronskianとrank11、Hilbert多項式恒等式、tableau数42、最小不安定型三つ。六重根条件の重複度 `(5,9,5)`、被約被覆次数 `(1,3,2)` と総長さ42。九標準形のSL2 translation・monic reduction・Wronskian次数・全21 wedge係数のtorus作用・残余μ群の重み。 | 有限性・平坦性、全軌道を尽くすこと、古典GIT fiberへの同変代数化は本文と一次文献による。tensor不変式idealやnullcone重複度は計算していない。 |
| `check_serre_obstruction.py` | 古典・Jordanianのterminal複体rank `(1,24,26)`。34項の非AS境界で支持・pair rank、overlap `(7,6,3,5)`、第一Rの一致、SL不安定weights、End次元5、completion自己Ext `(5,10,29)`、terminal rank `(1,20,20)`、全Serre rank `(179,1357,1363)` とExt総次元 `(0,72,510,1535)`。 | この反例は二次Frobenius条件を満たさない。二つの既知fiber外で第一Serre条件の十分性は未証明。正のGIT認識証明書の不変式生成系は未計算。 |
| `check_serre_corners.py` | 両方向gate、End作用、両末端・下三角・四対角、三関係配置の分配欠損と四次Hilbert、上隣接Hom。古典/Jordanian/基底変換/非二次境界/二次境界の5入力。 | 一般恒等式は本文の証明による。内部対角二条件と上三角6cornerの自動性、U1から全反復への伝播は未解決。 |
| `check_first_net_stability.py` | Euler表、境界、scalar商の二軌道、普遍block恒等式、両境界のstabilizerとdet制約、arrow群不安定例。 | 一般排除・軌道の完全性は文献と本文による。各completion不存在の証明書は対応する別入口に置く。 |
| `check_linear_kernel_extensions.py` | 五商型の六次元拡大座標、全群作用、第一netの全標準形・adjugateと核次数。 | 全軌道の完全性・相異性は本文の証明と合わせる。第一netの分類をAS補完の存在判定とはしない。 |
| `check_linear_kernel_incidence.py` | Laurent拡大商、全支持の有限分割、全Cauchy有理恒等式、full-incidence非二次例。 | 全係数の被覆・接空間・接線正規化・trace矛盾は本文による。全非scalar商の補完排除を主張しない。 |
| `check_cross_quotient_completion.py` | 交差・smooth商の普遍的な相手排除に使う定数blockと十五の単項式集合、全6型の全超平面排除。任意で19+10不変拡大の詳細表。 | 原始核と不変部分空間による全被覆は本文による。非零detの全排除は別入口と構造的証明を用いる。 |
| `check_cross_quotient_nonsingular.py` | M2/M3/M6の全重み付きモデル、二次式と全階数低下境界の有理chart。 | Lie持上げ・半単純性・全域木の被覆・rank18開集合でのΨ上界は本文による。M4の残余には適用しない。 |
| `cross_quotient_models.py` | 非零枝の538入力と88線型族、およびM4の24必要表示の共有生成。Jordan/重みとexact rankは既存rank_drop_modelsを再使用。 | 補助生成モジュールであり、生成する必要条件の逆向きの十分性は主張しない。 |
| `check_cycle_completion.py` | 不変kernelとsyzygyの全有限一覧、Jordan拡大の商・作用、最終四候補の階数。 | M_cyc全排除の網羅論証は本文にある。他の基点付きnetの全排除を意味しない。 |
| `check_rank_drop_completion.py` | M_dropの第二det恒等零の全候補、拡大空間、P1族のminor・両転置の例外点。 | 原始核の全被覆とSchur性による排除の論証は本文による。 |
| `check_rank_drop_nonsingular.py` | M_dropの第二det非零の全重み付き表示・全二次系・全退化境界。 | Lie持上げ、半単純性、全域木の網羅性、rank一定開集合でのΨの全点上界は本文で証明する。 |
| `rank_drop_models.py` | 上の検算入口が使うJordan表示・二重重み・線型S空間・exact rankの共有生成。 | 単独実行入口ではない。静的な計算ログや外部JSONを入力としない。 |
| `check_scalar_quotient_completion.py` | tangent代表のstabilizer、追加導分の全作用、候補のΦ/Θ/Ψ。 | scalar商全体の排除には二軌道分類とM_dropの全不存在も用いる。非scalar商の全排除は含まない。 |
| `check_quadratic_boundary.py` | 78次元の二次Frobenius・非Koszul例を有理数から再構成し、支持・二次性・両gate・全第一Serreを検証。 | 非Koszul性は本文の双対・AS定理と合わせて結論する。両剛性またはU1の十分性への反例ではない。 |
| `analyze_candidate.py` | 有理数JSONの関係対を読み、relation rank、overlap、支持、両Schur・二方向rigidity、双対の次数3–5、第一netのdeterminantとprimitive kernel次数・既知の除外条件を判定。任意選択で第一inverse Serre複体を計算。古典第一netは本文の定理により正に認識する。 | 一般入力の有限条件通過はAS性・Noetherian性の証明ではない。高次Serre反復、候補被覆の全列挙、一般Jordanian第一netへの基底変換の探索は実装していない。 |

第一net単独の診断で `AS_necessary_exclusions` が空でも、実装された幾何条件を通ったことだけを意味する。
M_dropやscalar商二軌道への任意の基底変換を検出する一般的な軌道認識は実装していない。
これらの軌道の全不存在は本文と専用の検算入口によって確定している。

### 有理数候補の入力と出力

repo直下で次のように実行する。結果は標準出力へJSONとして出る。

```sh
python scripts/analyze_candidate.py --demo classical
python scripts/analyze_candidate.py --demo jordanian
python scripts/analyze_candidate.py --demo boundary
python scripts/analyze_candidate.py --demo quadratic-boundary --first-serre
python scripts/analyze_candidate.py --input /path/to/candidate.json
python scripts/analyze_candidate.py --input /path/to/candidate.json --first-serre
```

入力はキー `R` と `S` を持つJSON objectである。`R` は15行5列、`S` は15行10列の
二重配列とし、列を関係空間の基底とする。行順はpath orderで、Rでは
`V_0⊗V_1` の添字 `3i+j`、Sでは `V_1⊗V_2` の添字 `5j+k` を使う。
ここで `0≤i,k<5`, `0≤j<3`。各成分は整数、または `"2/3"`, `"-5/7"`
のような有理数文字列とし、浮動小数点を使わない。配列形状や成分型が不正なら入力エラー、
関係空間のrankが不正なら数学的な除外として返す。

`--input`、`--demo`、`--self-check` は互いに排他的で、いずれか一つを指定する。
`--first-serre` は `--input` または `--demo` に追加できる。
既知のJSON入力を新しく保存する場合も、有限gateを通過しただけでASと命名しない。

| 出力の `status` | 意味 |
| --- | --- |
| `excluded` | 少なくとも一つの必要条件を失う。理由は `reasons` に記す。早期終了後の未計算の条件を通過済みとは報告しない。 |
| `classical_AS_noetherian_by_theorem` | 第一netの古典型認識と全rigid Schur completionの一意性を適用し、AS性・左右Noetherian性を結論する。有限標本だけからの推測ではない。 |
| `finite_conditions_passed_AS_and_noetherianity_unresolved` | 実装した有限条件は通過したが、一般入力について全Serre反復とNoetherian性は未判定。Jordanian demoも自動認識の範囲を限定するためこの表示となり、そのAS性自体は本文の別定理で既知である。 |

出力 `bilateral_schur_rigidity_ranks` のfirstは `(rank Θ_M,rank Ψ_M)`、secondは `(rank Θ_N,rank Ψ_N)`。
両方の期待値は(49,26)である。Ψ_MはN固定、Ψ_NはM固定の方向を測る。
従来の `schur_rigidity_ranks` はsecondと同じ値を保持する。二次Frobenius locusで両Θのrank49は自動的だが、
二方向のrigidityは追加必要条件である。支持と双対のquadraticityも別に確認する。
新しい `quadratic-boundary` は全二次性を通過しても剛性・Serreで除外される基準入力である。
後者の期待値は、次数3で `(7,5,3,5)`、次数4で `(1,1,1,1)`、次数5で `(0,0,0,0)`。
`--first-serre` も最初の一反復の必要条件であり、一般の第一netで十分とはしない。
第一netの出力は、非零determinantのacyclic純層locus、generic rank4、generic rank3以下を分ける。
generic rank3以下、非brick、許されないkernel次数は `AS_necessary_exclusions` に列挙して除外する。
generic rank4ではprimitiveな左右kernelとrank-drop divisorの次数も返す。
`kronecker_semistable_by_brick_theorem` がfalseなら、この定理による認識を得ていないという意味であり、
半安定性そのものの否定ではない。arrow群を含む半安定性も出力しない。

固定第一netの候補は有限なので、本文 Proposition `prop:fixed-net-serre-termination` は
ある有限段階で全Serre条件の判定が安定することを保証する。ただし停止番号の計算法は
未完成であり、候補数の一様上界から反復回数の一様上界は従わない。
このスクリプトは非有効な存在証明を停止アルゴリズムとして実装していない。

### 有限計算と全次数の論証の関係

二次radical30は既知の被約分類と制限行列を合わせた帰結。
全radicalの三次までの生成はconic上の加群のpresentationと厳密線型計算を合わせて証明する。
Jacobiスキームの射影全体の滑らかさにはBorel不動点定理を用い、
有限個の標本だけを根拠にはしていない。
自然なJacobi錐とテンソル変形の全形式比較は、計算のrank一致だけに依存しない。
主稿のbar/Frobenius論証と一次文献のformalityによる。
JordanianのHH次元は有限複体の収縮と一次微分の階数から理論的に証明した。
元の全Hochschild行列を直接生成・消去したという意味ではない。
一般Grassmann型のHHは、実際のAS点での変形比較、成分の一般の滑らかさ、
安定化群、有限Hochschild複体のEuler標数から求めている。
形式Poisson cohomologyの値だけから実際の複素繊維のHHへ推測していない。
局所AS定理・Artin近似・stable noetherian性・可算体への降下は数学的論証であり、
プログラムによる全次数の証明でも形式証明器による認証でもない。
Nilradicalの証明書では全Macaulay階数と八つの還元を有理数上で計算し、
有限体の標本から消滅を推測しない。明示的なinitial idealの部分idealによる上界と、
既知の被約環のHilbert次元による下界が六次で一致することを使う。
Serre複体では各mod p階数がQQ階数の下界となり、d²=0と前段の完全性が上界を与える。
両者が一致するため厳密なQQ証明書である。一般の入力で一致しない場合はQQ階数へ戻る。
非AS境界の全Serre計算にはQQ階数へのfallbackを備える。
terminal複体は `1→25→50→49` で、古典・Jordanian第一net上に限って
二つのrank条件24・26が全AS性と同値になる。一般の第一netでは必要条件である。
古典GIT fiberのAS証明はLunaの商の性質と局所AS定理を用いる数学的論証である。
有限個の不変式生成元は存在するが具体的には計算しておらず、非定数斉次不変式の次数は
105の倍数となる。別の同変化・自動代数化の証明によって、古典fiber全体を
`G_s×^(PGL_2×μ_5) N_J` とschemeとして同定する。N_Jには自然Jacobi schemeの
冪零元を保ち、Wronski写像の零fiberと同一視しない。
被約四成分の次元 `107,107,107,103` と九族の軌道分類は本文の帰結であり、
有限個のtensor標本の計算で全軌道を尽くしたという意味ではない。
有限étale層別の存在も理論的な結果で、被覆の方程式・次数を全て計算したとはしない。

## 2. 組版と表示

主原稿は [papers/nc-v5.tex](../papers/nc-v5.tex)、分割原稿は `papers/sections/`、
文献は `papers/references.bib`。LuaLaTeX、LuaTeX-ja、AMS、BibTeX、latexmkを用いる。

```sh
latexmk -norc -r .latexmkrc papers/nc-v5.tex
```

`.latexmkrc` は主稿のディレクトリからinputと文献を解決し、
`build/nc-v5.pdf` と `build/nc-v5.synctex.gz` を出力する。
VS Codeではrepoをフォルダとして開き、LaTeX Workshopの `latexmk-project` を使う。

v0.12の検証では40個のTeXファイル・39個のinput節・491個のラベル・48件の文献を点検し、
全48件が引用され、input・参照・引用に欠落や重複がないことを確認した。
README・方針・ノート・再現手順のローカルリンクも点検した。
LuaLaTeX・BibTeX・latexmkは終了コード0で、213頁のPDFとSyncTeXを生成した。
最終ログにWarning、Overfull/Underfull box、Missing character、未定義参照・引用、
重複定義の報告はない。現行PDFの表紙、普遍的二段block下界、smooth商の非被約行列式定理、
非零det交差商の全chart集計表、最後の交差商の三段変形の計5頁
（1・72・85・114・118頁）を表示点検し、確認した頁に欠落・文字化け・重なりは認めなかった。
全213頁を目視確認したとはしない。`git diff --check` も成功した。

標準ホストではLuaLaTeX formatが不足していたため、整合したTeX runtimeで組版した。
再現にはLuaTeX-jaとHaranoAji明朝・ゴシックを含む整合したTeX Live環境を使う。
補充用の一時TeXツリーは研究入力ではない。
VS Code UIとeditor内のforward/inverse searchは未実施。

## 3. 保存と外部依存

正本はGitHub `main`。PDF、SyncTeX、中間ファイル、キャッシュ、外部文献PDFはGit追跡しない。
計算はネット接続なしで再実行できる。文献取得には接続を、GitHubへの書込みには権限を要する。
指定したambient形式族の全次数を保つ代数化、一般第一netの有効なAS/noetherian判定、
古典商fiber外の全成分・同型類、無標識圏の全分類は未解決。
有限jetを保つ代数曲線、関数体上および非常に一般の複素AS繊維の存在は証明済み。
Jordanian族は別の明示構成によって全複素パラメーターでAS/noetherian性を保証する。
古典・Jordanian第一netのcompletionは有限rank判定で完全に認識できる。
さらに古典GIT fiberと閉rank locusの交わりは全複素点でNoetherian ASであり、
非標準的な付随束のscheme表示、被約四成分、全添字付き同型類の標準形が得られた。
商が一点の同変形式同型の代数化は証明済みだが、任意の形式族の代数化とは区別する。
全第一net上の候補空間は有限型quasi-finite unramifiedで、候補数は一様有界である。
これらの十分条件・有限性を、全大域AS locusの必要十分な有効判定とはしない。
