# 再現手順と現在の検証範囲

2026-12-05 / v0.1。[研究方針](../00_research_plan.md) が再開の入口。
この文書は現在の再現方法と実際の確認範囲を記す。試行履歴は収録しない。

## 1. 数学的な点検と計算の区別

主原稿には、古典 helix の AS 正則性・noetherian 性・qgr 再構成、数値型、
Frobenius テンソルへの還元、古典 transvectant の同定、Jacobi スキームの
非被約性の証明がある。使用した一次資料の定理と仮定、添字の向き、
古典テンソルの一意性、非被約性の論理を今回点検した。
既知定理の証明全体を独立に再証明したという意味ではない。
形式証明器による検証は行っていない。新規性の網羅的確認も未了である。

計算はPython 3.12.16、SymPy 1.14.0で実行した。
有理数・整数による厳密計算であり、浮動小数点のrank判定は用いない。
依存を固定するファイルは [requirements.txt](../requirements.txt)。

```sh
python -m pip install -r requirements.txt
python scripts/check_numerics.py
python scripts/check_classical_tensor.py
python scripts/check_poisson.py
```

3本とも2026-12-05に終了コード0を確認した。

| スクリプト | 実行して確認した内容 | 計算が証明しないこと |
| --- | --- | --- |
| `check_numerics.py` | RRによるHom行列、Betti数、Hilbert行列の有理式での両側逆、次数40までの漸化式、`(T-I)^4=0` と `N^3=40pr^t`。 | 任意の関係空間のKoszul性・AS性。 |
| `check_classical_tensor.py` | 525係数中48非零、共通整数因子27648、SL2不変性、一因子rank `(5,3,5,7)`、隣接二因子rank `(5,10,5,10)`、有限窓overlap7。接空間条件行列のrank402から接空間123、作用微分rank102、両者の合成零、一次商21。 | 近傍全体のAS条件、一次商とHH2の自然な同型、高次obstruction、全軌道の分類。 |
| `check_poisson.py` | Jacobi23式のrank23、Plücker35式のrank35、conic制限rank5、二次radical30と差7、具体的元 `alpha_2348` の非包含。A3 chartでのGaussian形式から公開23式の線形包を独立に再現。指定2点のJacobian rank。 | 零点集合の大域分類の独立証明、全radical/saturation、冪零指数・台、ASモジュライとの同値。 |

`dim(sqrt(I))_2=30` は既知の被約零点集合の分類と制限行列のrankを合わせた結論である。
コードが全イデアルのradicalを計算しているわけではない。
接空間・軌道の計算はminorスキームの古典点での計算であり、
そのスキーム全体をASモジュライと同定したわけではない。

## 2. 組版環境と手順

主原稿は [papers/nc-v5.tex](../papers/nc-v5.tex)。分割ファイルは
`papers/sections/`、文献データは `papers/references.bib` にある。
LuaLaTeX、LuaTeX-ja、標準AMSパッケージ、BibTeX、latexmkを用いる。

リポジトリ直下で次を実行する。

```sh
latexmk -norc -r .latexmkrc papers/nc-v5.tex
```

`.latexmkrc` は主稿のディレクトリを基準に入力と文献を解決し、
PDFとSyncTeXを `build/` に出す。root指定とLaTeX Workshop設定は
この配置に合わせてある。VS Codeでこのrepoをフォルダとして開き、
`latexmk-project` レシピを使う。

2026-12-05に上記レシピ相当コマンドによるLuaLaTeX・BibTeX・latexmkの
組版を実行し、終了コード0、**19頁のPDF**とSyncTeXの生成を確認した。
最終ログに未解決の参照・引用、欠字、overfull/underfull、その他の警告はない。
全19頁を画像へ描画し、全頁の縮小一覧と表紙・古典テンソル・接空間・
非被約性・形式変形比較の主要頁を表示確認した。

確認環境はLuaHBTeX 1.18.0、LaTeX2e 2024-11-01 patch level2、
LuaTeX-ja 2025-02-08、HaranoAji明朝・ゴシックである。
この作業環境では不足していたTeXパッケージとフォントをリポジトリ外の
一時TeXツリーへ補った。再現にはLuaTeX-jaを含む整合したTeX Live環境を用いればよく、
その一時ツリー自体を研究の入力や正本とはしない。
VS CodeのUI操作、editor上のforward/inverse searchは未実施である。

Markdownの相対リンク、TeXの50個のlabelと参照、12件の文献エントリと引用の
整合も確認した。

## 3. 保存と外部依存

正本はGitHub `main`。再生成可能なPDF、SyncTeX、中間生成物、キャッシュ、
外部文献PDFはGitで追跡しない。文献取得にはインターネット接続を要するが、
上記3本の計算は外部データを取得せずに再実行できる。
GitHubへの書込みには対象repoの権限が必要。

未確認の先行研究の本文・新規性、形式変形の代数化、一般のKoszul/noetherian判定、
無標識圏の分類は計算の成功によって解決済みとしない。
