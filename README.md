# 楕円境界を持つアフィン log Calabi–Yau 三次元多様体

2026-12-25 / v0.5　日本語研究草稿

[研究方針](00_research_plan.md) → [分類稿](papers/elliptic-logcy.tex) · [ミラー稿](papers/elliptic-logcy-mirror.tex) · [研究ノート](01_research_notes.md) · [作業指示](AGENTS.md)

滑らかな連結複素アフィン厳密 log CY 三次元多様体で、Picard 群が零、単元階数が一のものを扱う。原始単元の一般ファイバーの二次交叉形式の根基が階数二、第二 Betti 数が 8 または 7 のとき、周囲の多様体を指定せずに何が決まるかを問う。

## 主要な結果

[分類稿の定理1.1](papers/elliptic-logcy.tex) は $-\chi_c(U)=8n$ とし、任意の $n\ge0$ に対して二端の指数、方程式、逆構成、抽象同型判定を与える。$n=0$ は平面三次曲線の錐の補集合。最小正値 $n=1$ では次の三族が現れる。$\iota$ は三次ホモロジーの交叉形式の階数である。

| 開部分 | 一般ファイバーの次数 | パラメータ数 | $\iota$ | wrapped 圏の中心と区別 |
| --- | ---: | ---: | ---: | --- |
| $\mathbb A^3$ の通常三次型（Fermat 型を含む） | 3 | 7 | 0 | 多項式環、二次 Hochschild 捩れの台は一直線 |
| 滑らかな三次超曲面の二つの錐の補集合（混合型） | 3 | 4 | 6 | 三次 Veronese 環 |
| $\mathrm{SL}_2$ の楕円型 | 4 | 7 | 0 | 多項式環、同じ捩れの台は二直線 |

- [分類稿第7節](papers/sections/topology.tex) は $(b_2(S),-\chi_c(U),\iota)$ から順序を忘れた端の指数を復元する。この三数だけで各族内の同型類まで決まるわけではない。
- [分類稿定理9.1](papers/sections/lines.tex) は通常三次型と二次型で、単元を任意の非零整数冪で対応させても幾何学的一般ファイバー間に開埋め込みが存在しないことを示す。
- [ミラー稿定理1.1・命題5.1](papers/elliptic-logcy-mirror.tex) は三族の圏を区別し、通常三次型と混合型の特別な例を同じ三重被覆の二つの商として記述する。[定理6.1・系6.3](papers/sections/cover-center.tex) は $n>0$ の分類用被覆の中心 $AB=H^n$ と、$n=1$ での全 wrapped 圏の三つの森田同値類を与える。複素係数、対数体積形式による整数次数、背景類零を用いる。

## 混合型の全 wrapped HMS

[ミラー稿定理1.2](papers/elliptic-logcy-mirror.tex) に **追加仮定を置かない全同値の証明案** を収録した。$Q=\mu_3^3/\mu_{3,\mathrm{diag}}$ として

$$
\operatorname{Perf}\mathcal W(X_*)\simeq
\operatorname{Perf}\left[\{a^3+b^3+c^3+hzabc=0\}\subset\mathbb P^2\times\mathbb A^2\ \big/\ Q\right].
$$

$Q$ は射影座標に対角的に作用し、$h,z$ はともに三指標の積で変換される。

- [第7–9節](papers/sections/mixed-hms.tex)では底を切り、環帯の挿入と回転を決定し、八球面の標識 (M) から全同値を導く。命題7.1は下端の接触形式とパラメータ付き付着を同時に固定する。命題8.4は Viterbo 制限で一臨界点の挿入の右随伴を計算する。補題8.5は本稿の二例でその別証明を与え、正の戻り写像と標準次数を固定して全圏の捻りを比較する。命題8.7で (M) を使う。
- [第11節](papers/sections/marking.tex)は (M) の証明案。命題11.2では十二対の内外の円板に同時に消える原始形式を選び、停止と余芯を固定する。補題11.4の別証明では十二の枝を先に切り出し、端点での一交点から各枝の生成元を判定する。命題11.7は八球面の像を順序込みで決定する。

[Fermat 草稿 v0.6](https://github.com/uedakazushi/a3-logcy-mirror/tree/07af7471cebd1dc9a00e731704e4b980aa84cfd8/papers/sections)と共通する対象対応・順序の議論も本稿内に記した。二つの別証明は局所比較の検証であり、両者に共通する環帯のモノドロミー、消滅路の比較、代数側の貼合せを含む全体の独立検証は未了。

**定理10.1は (M) を使わない。** 両側の Hochschild コホモロジーの中心上の全捩れは次数三に限り、錐頂点の剰余体六個の直和となる。混合型では三次の交叉形式の像、ミラーでは六群元の固定点から生じる。各主張は原稿内の証明または証明案であり、独立査読・形式証明・網羅的な新規性判定は未了。

## 組版と検算

LuaTeX-ja と和文フォントを含む TeX Live または MacTeX、latexmk、Python 3.10 以上、SymPy（検算時 1.14.0）を用いる。追加の外部入力や認証は不要。リポジトリ直下から実行する。

```sh
latexmk
python -B checks/formulas.py
```

VS Code ではリポジトリ直下を開き、LaTeX Workshop の既定レシピを使う。各原稿を単独で組版する場合は次のとおり。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/elliptic-logcy.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/elliptic-logcy-mirror.tex"
```

出力は build/ の PDF と SyncTeX。LuaHBTeX 1.18.0 と latexmk 4.86 で分類稿 v0.1 は15頁、ミラー稿 v0.5 は35頁。ローカルの TeX Live に不足した LuaTeX-ja 等を TEXMF の追加設定で補った。分類稿は v0.1、ミラー稿は v0.5 でレシピ相当コマンド、未解決参照・引用と欠字・はみ出しがないこと、SyncTeX の生成と主原稿からの検索（ミラー稿は第7–11節の分割原稿からも検索）を確認した。VS Code UI は未操作。

[検算コード](checks/formulas.py) は Chern 数の記号計算、$1\le n\le60$ の係数・パラメータ数と交叉階数、$1\le n\le12$ の境界行列と細分例、Veronese 環の重み制約と標準単項式、二変数の三通りの指標での不変単項式数（全次数24まで）、六群元の接表現、摂動の座標変換と捩れ排除の重み差、腕の二指標、三項の全順序、八対象の Euler 行列と三乗回転、手術の特性方向の恒等式、図から入力した十二切断と八弧の端点の組合せを検算する。代数幾何の全称命題や Floer 理論の解析的基礎を機械検証するものではない。GitHub の main を正本とし、PDF と組版生成物は追跡しない。
