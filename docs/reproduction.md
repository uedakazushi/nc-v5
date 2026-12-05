# 再現手順と現在の検証範囲

2026-12-05 / v0.6。[研究方針](../00_research_plan.md) が再開の入口。
現在の再現方法と実際の確認範囲を記す。試行履歴は収録しない。

## 1. 数学的な点検と厳密計算

主稿には、古典ASモデルと再構成、有限テンソル還元、Artin rank変形の
相対AS/Koszul/左右noetherian性、traceと自然同型のgroupoid比較、
全次数形式Poisson分類、Jordanian代数的族、全noetherian標準型のtailsのtilting、
非零Jordanian圏のHH次元 `(1,1,0,4)` と形式剛性の証明がある。
さらに、射影Jacobiスキームの滑らかさ、全radicalの生成、頂点に支持される有限長の
nilradical、長さ4の成分交差、二つのnetの大域incidence、第一netのcompletionの
局所一意性、Noetherian局所基底上のAS定理、有限jetのArtin近似、
非常に一般の複素AS繊維、古典点を通る代数的成分の次元113と104、
大きい成分の一般軌道の余次元8とHH次元 `(1,0,8,13)` を証明している。
古典型・非零Jordanian型・一般Grassmann型の導来非同値も扱う。
固定第一関係の全AS completionの剛性・有限性、古典第一関係の大域一意性、
JordanianのSL軌道閉包とGL半安定部分の二軌道分類、正規conic横断曲面、
行列式微分とBezout写像の明示比較を追加し、論証を独立に点検した。
Jacobi nilradicalの全Hilbert級数・長さ385・指数3とprimary分解、
AS/3-RI/higher zigzag/preprojectiveの同値、第一Serre複体と可算個の開条件も
証明と有限証明書を独立に点検した。
`jordanian_completion.tex` は古典・非零Jordanian第一netの全rigid Schur completionを
分類し、`serre_obstruction.tex` はこの二つのfiberで第一Serre条件がAS性と同値となる
有限判定を証明した。`net_geometry.tex` は一般の一定階数4の5次正方netの古典型認識を、
`wronski_geometry.tex` は半古典pencilの有限自由次数42のWronski写像・不安定成分・
一般六重根fiberの局所長さを扱う。さらに、閉rank locusと古典GIT fiberとの交わりの全複素点のNoetherian AS性と
Jordanian閉包外のAS点の存在、およびfull incidence内の明示的な非AS境界を証明した。
これらの新しい論証も独立した読み直しを行い、有限体拡大によるNoetherian性の移行、
terminal cornerの添字、相対untwistの非制限Artin持上げを確認した。
これらの論理・添字・引用する仮定・groupoidの射を点検した。
形式比較、Jacobiスキーム、有限incidence、局所AS性、安定noetherian性の適用、
代数的成分と一般HHの論証は複数の独立した読み直しを行った。
曲面からの構成については、固定Plücker表示のP3と五超平面の判別、
log留数による消滅と六次元Poisson制限同型、対数formalityのideal保存・strictification、
曲面の六変数変形基底と形式逆写像、可逆idealの逆からのcentral切断環を主稿に証明した。
これらの追加証明は今回、担当の異なるAIによる独立の論理点検も実施した。
weak/actualの同値類、剰余体の標識、完備化の整合系、normal/centralの区別、
central商の次数零の消滅を確認した。半modular接続による二つの半古典中心切断の
局所符号・Jacobi恒等式は下記の記号計算でも確認した。
既知定理自体の独立再証明や形式証明器での検証ではない。新規性の網羅的確認は未了。

今回の二本はPython 3.12.16、SymPy 1.14.0で実行した。
既存の大規模線型計算の再現にはpython-flint 0.9.0も用いるが、今回の二本には不要である。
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
```

17本のうち、今回の変更範囲では `check_surface_extensions.py` と
既存の `check_poisson.py` を実行し、終了コード0を確認した。
他の既存15本は変更しておらず、同日の従前の終了コード0という確認を保持する。
今回それらを全件再実行したとはしない。
nilpotentsと全Serre複体はpython-flintを用いて数分程度を要する。

| スクリプト | 確認した内容 | 計算だけでは結論しない内容 |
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
| `check_wronski_geometry.py` | 21個の単項式Wronskianとrank11、Hilbert多項式恒等式、tableau数42、最小不安定型三つ。六重根条件の重複度 `(5,9,5)`、被約被覆次数 `(1,3,2)` と総長さ42。 | 有限性・平坦性は既知Wronski幾何と本文による。実際のtensor GIT fiberの成分や不変式idealは計算していない。 |
| `check_serre_obstruction.py` | 古典・Jordanianのterminal複体rank `(1,24,26)`。34項の非AS境界で支持・pair rank、overlap `(7,6,3,5)`、第一Rの一致、SL不安定weights、End次元5、completion自己Ext `(5,10,29)`、terminal rank `(1,20,20)`、全Serre rank `(179,1357,1363)` とExt総次元 `(0,72,510,1535)`。 | この反例は二次Frobenius条件を満たさない。二つの既知fiber外で第一Serre条件の十分性は未証明。正のGIT認識証明書の不変式生成系は未計算。 |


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
Nilradicalの新証明書では全Macaulay階数と八つの還元を有理数上で計算し、
有限体の標本から消滅を推測しない。明示的なinitial idealの部分idealによる上界と、
既知の被約環のHilbert次元による下界が六次で一致することを使う。
Serre複体では各mod p階数がQQ階数の下界となり、d²=0と前段の完全性が上界を与える。
両者が一致するため厳密なQQ証明書である。一般の入力で一致しない場合はQQ階数へ戻る。
新しい非AS境界の全Serre計算ではQQ階数へのfallbackを実行した。
terminal複体は `1→25→50→49` で、古典・Jordanian第一net上に限って
二つのrank条件24・26が全AS性と同値になる。一般の第一netでは必要条件である。
古典GIT fiberのAS証明はLunaの商の性質と局所AS定理を用いる数学的論証である。
有限個の不変式生成元は存在するが具体的には計算しておらず、非定数斉次不変式の次数は
105の倍数となる。半古典Wronski nullconeと実際のtensor GIT fiberを同一視していない。

## 2. 組版と表示

主原稿は [papers/nc-v5.tex](../papers/nc-v5.tex)、分割原稿は `papers/sections/`、
文献は `papers/references.bib`。LuaLaTeX、LuaTeX-ja、AMS、BibTeX、latexmkを用いる。

```sh
latexmk -norc -r .latexmkrc papers/nc-v5.tex
```

`.latexmkrc` は主稿のディレクトリからinputと文献を解決し、
`build/nc-v5.pdf` と `build/nc-v5.synctex.gz` を出力する。
VS Codeではrepoをフォルダとして開き、LaTeX Workshopの `latexmk-project` を使う。

v0.6の曲面からの構成を含むTeX参照点検では、31個のTeXファイル・280個のラベル・
42件の文献について未定義参照・引用と重複ラベルがないことを確認した。
README・方針・ノート・再現手順のローカルリンクとTeXのinputにも欠落はない。
LuaLaTeX・BibTeX・latexmkの終了コード0を確認し、現行v0.6の116頁のPDFとSyncTeXを生成した。
最終ログに警告・overfull/underfull boxはなく、PDFは全TeXソースより新しい。
全116頁の縮小一覧と、表紙、古典ambientの判別、Poisson制限同型、形式的なambient存在、
central切断環・Hilbert級数・Artin qgr比較、文献末尾の主要頁を目視した。
確認した表示に欠落・文字化け・重なりは認めなかった。

確認に使う環境はLuaHBTeX 1.18.0、LaTeX2e 2024-11-01 patch level2、
LuaTeX-ja 2025-02-08、HaranoAji明朝・ゴシック。
不足していたパッケージ・フォントはリポジトリ外の一時TeXツリーへ補った。
再現にはLuaTeX-jaを含む整合したTeX Live環境を使えばよく、一時ツリーは研究入力ではない。
VS Code UIとeditor内のforward/inverse searchは未実施。

## 3. 保存と外部依存

正本はGitHub `main`。PDF、SyncTeX、中間ファイル、キャッシュ、外部文献PDFはGit追跡しない。
計算はネット接続なしで再実行できる。文献取得には接続を、GitHubへの書込みには権限を要する。
指定した形式族の全次数を保つ代数化、共通のZariski開集合上の全繊維の
AS/noetherian判定、古典点を通らない大域成分、無標識圏の全分類は未解決。
有限jetを保つ代数曲線、関数体上および非常に一般の複素AS繊維の存在は証明済み。
Jordanian族は別の明示構成によって全複素パラメーターでAS/noetherian性を保証する。
古典・Jordanian第一netのcompletionは有限rank判定で完全に認識できる。
さらに古典GIT fiberと閉rank locusの交わりは全複素点でNoetherian ASであり、
Jordanian閉包外の点も含む。これらの十分条件を全大域AS locusの必要十分条件とはしない。
