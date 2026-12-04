# 再現手順と現在の検証範囲

2026-12-05 / v0.2。[研究方針](../00_research_plan.md) が再開の入口。
現在の再現方法と実際の確認範囲を記す。試行履歴は収録しない。

## 1. 数学的な点検と厳密計算

主稿には、古典ASモデルと再構成、有限テンソル還元、Artin rank変形の
相対AS/Koszul/左右noetherian性、traceと自然同型のgroupoid比較、
全次数形式Poisson分類、非被約miniversal base、Jordanian代数的族、全noetherian標準型のtailsのtilting、非零Jordanian圏の
HH次元 `(1,1,0,4)`、有限thread・添字付きAS代数・Grothendieck圏の形式剛性、
古典圏との導来非同値の証明がある。
これらの論理・添字・引用する仮定・groupoidの射を今回点検した。
新しい形式比較とJordanian構成は複数の独立した読み直しを行った。
既知定理自体の独立再証明や形式証明器での検証ではない。新規性の網羅的確認は未了。

Python 3.12.16、SymPy 1.14.0を用いる。有理数・整数による厳密計算であり、
浮動小数点のrank判定を用いない。依存は [requirements.txt](../requirements.txt)。

```sh
python -m pip install -r requirements.txt
python scripts/check_numerics.py
python scripts/check_classical_tensor.py
python scripts/check_poisson.py
python scripts/check_tensor_obstruction.py
python scripts/check_relation_net.py
python scripts/check_jordanian.py
```

上記6本は2026-12-05に全て終了コード0を確認した。

| スクリプト | 確認した内容 | 計算だけでは結論しない内容 |
| --- | --- | --- |
| `check_numerics.py` | RR、Betti、Hilbert行列の両側逆、次数40までの漸化式、Euler degree40。 | 任意の関係空間のKoszul/AS性。 |
| `check_classical_tensor.py` | 525係数中48非零、SL2不変、一因子rank、二因子rank `(5,10,5,10)`、overlap7、接空間123、軌道102。 | 一般点のAS性、全形式比較。 |
| `check_poisson.py` | Jacobi23式、Plücker35式、conic制限rank5、二次radical30と差7、具体的nil類、A3局所bracketによる独立照合。 | 全radical/saturation、冪零指数・台、被約零点集合の大域分類の独立証明。 |
| `check_tensor_obstruction.py` | 21次元slice、23次元余核、23×231二次係数行列のrank23、sl2三生成元と同変性、整数transvectant表示、Plücker射影との全係数恒等式。 | 線型tensor slice上の高次項消去。全形式比較は本文の別証明による。 |
| `check_relation_net.py` | 古典交代net、`adj(M0)=64qq^t`、quartic積rank15、det微分rank21、軌道rank54とminor `−2^90`、tensor一次商への誘導同型。 | 一般netをdetだけで分類すること、全AS locusの分類。 |
| `check_jordanian.py` | 四隣接表現でtwistの多項式両側逆、合成/道順序flip、SL2自己双対、古典関係空間との一致、全net行列と因数分解det。有限49組のVandermonde恒等式も照合。 | 全次数の結合律、AS/noetherian性、HH次元の独立した全行列計算。これらは本文の証明による。 |

二次radical30は既知の被約分類と制限行列を合わせた帰結。
自然なJacobi錐とテンソル変形の全形式比較は、計算のrank一致だけに依存しない。
主稿のbar/Frobenius論証と一次文献のformalityによる。
JordanianのHH次元は有限複体の収縮と一次微分の階数から理論的に証明した。
元の全Hochschild行列を直接生成・消去したという意味ではない。

## 2. 組版と表示

主原稿は [papers/nc-v5.tex](../papers/nc-v5.tex)、分割原稿は `papers/sections/`、
文献は `papers/references.bib`。LuaLaTeX、LuaTeX-ja、AMS、BibTeX、latexmkを用いる。

```sh
latexmk -norc -r .latexmkrc papers/nc-v5.tex
```

`.latexmkrc` は主稿のディレクトリからinputと文献を解決し、
`build/nc-v5.pdf` と `build/nc-v5.synctex.gz` を出力する。
VS Codeではrepoをフォルダとして開き、LaTeX Workshopの `latexmk-project` を使う。

2026-12-05に上記コマンド相当の組版を終了コード0で完了し、46頁のPDFと
SyncTeXを生成した。最終ログに未定義参照・引用、警告、overfull/underfull boxはない。
全46頁の縮小一覧と、表題・二次形式の同定・Jordanian関係行列と行列式・
形式剛性の証明を含む選択頁を拡大表示し、欠落やはみ出しがないことを確認した。
115個のTeXラベル、22件の文献、分割原稿のinput、Markdownの相対参照について、
重複・参照切れ・欠落がないことを確認した。

確認に使う環境はLuaHBTeX 1.18.0、LaTeX2e 2024-11-01 patch level2、
LuaTeX-ja 2025-02-08、HaranoAji明朝・ゴシック。
不足していたパッケージ・フォントはリポジトリ外の一時TeXツリーへ補った。
再現にはLuaTeX-jaを含む整合したTeX Live環境を使えばよく、一時ツリーは研究入力ではない。
VS Code UIとeditor内のforward/inverse searchは未実施。

## 3. 保存と外部依存

正本はGitHub `main`。PDF、SyncTeX、中間ファイル、キャッシュ、外部文献PDFはGit追跡しない。
計算はネット接続なしで再実行できる。文献取得には接続を、GitHubへの書込みには権限を要する。
一般の代数化・大域Koszul/noetherian判定・無標識圏の分類は未解決。
Jordanian族は別の明示構成によって実際の代数化を証明した範囲である。
