# 再現手順と現在の検証範囲

2026-12-05 / v0.7。[研究方針](../00_research_plan.md) が再開の入口。
現在の再現方法と実際の確認範囲を記す。試行履歴は収録しない。

## 1. 数学的な点検と厳密計算

主稿の証明と下記の有限計算を区別する。全次数tensor/AS/Poisson比較、
局所AS性・左右Noetherian性、全completionの有限性、Serre反復による認識、
曲面からの構成は数学的論証による。有限個のrank一致から全次数の結論を推測しない。
自然Jacobi schemeのradical・nilradical、Jordanian族、Wronski幾何などの具体的な
有限計算は、既存17本のスクリプトを維持して再現できる。

v0.7では `finite_candidate_space.tex`、`determinantal_sheaves.tex`、
`equivariant_germ.tex` の論証を担当の異なるAIが独立に読み直した。
自由作用を任意の基底上で確認すること、quasi-finite射から大域的有限性を推論しないこと、
23式をregular sequenceと呼ばないこと、被約層別と非被約hullを区別することを点検した。
純一次元層の長さ一線型分解と射の一意な持上げ、非被約determinant、
primitive kernelの六次数型も点検した。
同変形式比較では実際に持ち上がる自己同型の像、線型還元性、
不変式と完備化の比較、商が一点の場合の自動代数化を確認した。
古典GIT fiberのscheme表示・四成分・GL軌道との一致、および九族の標準形は本文に証明がある。
これらは既知定理自体の独立再証明や形式証明器による検証ではない。
新規性の網羅的確認は未了であり、一般の第一netを含む完全分類は未達である。

計算にはPython、SymPy、大規模線型計算にはpython-flintを使う。
有理数・整数による厳密計算が中心で、Serre複体だけは有限体での階数下限と
整数上の複体恒等式から有理数上の階数を確定する。浮動小数点のrank判定は用いない。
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
python scripts/analyze_candidate.py --self-check
```

現行の計算資産は18本である。今回のv0.7作業で確認した実行結果は次のとおり。
他の既存15本は今回再実行していない。

| 実行 | 実際に確認した結果 |
| --- | --- |
| `python scripts/analyze_candidate.py --self-check` | 終了コード0。古典・Jordanian・非AS境界、有理数を含む独立な基底変換、関係rankの不正入力、`M_drop` のkernel次数 `(1,2)` とdivisor次数1、非被約支持の純層例を厳密に照合。 |
| `python scripts/analyze_candidate.py --demo classical --first-serre` | 終了コード0。項次元 `(179,1608,3230,2898)`、階数 `(179,1429,1801)`、コホモロジー次元 `(0,0,0,1097)`。 |
| `python scripts/analyze_candidate.py --input candidate.json` | 終了コード0。古典関係の一つの基底列を2/3倍した分数字列のJSONを読み込み、古典型の正認識とrank49/26を確認。入力は既存生成コードから再生成可能。 |
| `python scripts/check_jordanian_completion.py` | 終了コード0。相対twist・untwist、rigid Schur gate、Artin持上げの既存assertionを照合。 |
| `python scripts/check_wronski_geometry.py` | 終了コード0。Wronskiの既存計算に加え、九標準形のSL2 translation・monic row reduction・Wronskian消滅次数・torus作用の全21 wedge係数・残余有限群の重みを照合。 |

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
| `check_net_geometry.py` | 古典netと非交代な基底変換についてdet=0、四次minor係数rank15。Artin Hilbert関数 `(1,3,1)` と乗法pairing、rank-drop例のrank5 inclusion・四次minor rank10。 | 一定階数netの全分類は本文の束とgraded resolutionの証明。rank-drop例のAS性は判定していない。 |
| `check_wronski_geometry.py` | 21個の単項式Wronskianとrank11、Hilbert多項式恒等式、tableau数42、最小不安定型三つ。六重根条件の重複度 `(5,9,5)`、被約被覆次数 `(1,3,2)` と総長さ42。九標準形のSL2 translation・monic reduction・Wronskian次数・全21 wedge係数のtorus作用・残余μ群の重み。 | 有限性・平坦性、全軌道を尽くすこと、古典GIT fiberへの同変代数化は本文と一次文献による。tensor不変式idealやnullcone重複度は計算していない。 |
| `check_serre_obstruction.py` | 古典・Jordanianのterminal複体rank `(1,24,26)`。34項の非AS境界で支持・pair rank、overlap `(7,6,3,5)`、第一Rの一致、SL不安定weights、End次元5、completion自己Ext `(5,10,29)`、terminal rank `(1,20,20)`、全Serre rank `(179,1357,1363)` とExt総次元 `(0,72,510,1535)`。 | この反例は二次Frobenius条件を満たさない。二つの既知fiber外で第一Serre条件の十分性は未証明。正のGIT認識証明書の不変式生成系は未計算。 |
| `analyze_candidate.py` | 有理数JSONの関係対を読み、relation rank、overlap、支持、Schur・rigidity、双対の次数3–5、第一netのdeterminantとprimitive kernel次数を判定。任意選択で第一inverse Serre複体を計算。古典第一netは本文の定理により正に認識する。 | 一般入力の有限条件通過はAS性・Noetherian性の証明ではない。高次Serre反復、候補被覆の全列挙、一般Jordanian第一netへの基底変換の探索は実装していない。 |

### 有理数候補の入力と出力

repo直下で次のように実行する。結果は標準出力へJSONとして出る。

```sh
python scripts/analyze_candidate.py --demo classical
python scripts/analyze_candidate.py --demo jordanian
python scripts/analyze_candidate.py --demo boundary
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

有限gate `rank Θ=49`, `rank Ψ=26` はSchur性と固定第一net方向のrigidityであり、
候補空間への所属を与える必要条件である。支持と双対のquadraticityを別に確認する。
後者の期待値は、次数3で `(7,5,3,5)`、次数4で `(1,1,1,1)`、次数5で `(0,0,0,0)`。
`--first-serre` も最初の一反復の必要条件であり、一般の第一netで十分とはしない。
第一netの出力は、非零determinantのacyclic純層locus、generic rank4、generic rank3以下を分ける。
generic rank4ではprimitiveな左右kernelとrank-drop divisorの次数も返す。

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

現行v0.7では34個のTeXファイル・33個のinput節・312個のラベル・44件の文献を点検し、
全44件が引用され、input・参照・引用に欠落や重複がないことを確認した。
README・方針・ノート・再現手順のローカルリンクも点検した。
LuaLaTeX・BibTeX・latexmkは終了コード0で、130頁のPDFとSyncTeXを生成した。
最終ログにWarning、Overfull/Underfull box、Missing character、未定義参照・引用、
重複定義の報告はない。表紙、同変形式同型の自動代数化補題、九標準形の表と証明の
計4頁を表示点検し、確認した頁に欠落・文字化け・重なりは認めなかった。
全130頁を目視確認したとはしない。`git diff --check` も成功した。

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
