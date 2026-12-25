# 楕円境界を持つアフィン log Calabi–Yau 三次元多様体

2026-12-25 / v0.1　日本語研究草稿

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

いずれも原稿中の証明であり、独立査読・形式証明・網羅的な新規性判定は未了。**混合型の全 wrapped HMS は未解決**である。次は共通被覆上の二作用と合成の整合性をミラーに移す。特に、一般 $n$ の被覆の中心と商の中心を区別する。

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

出力は build/ の PDF と SyncTeX。v0.1 は LuaHBTeX 1.18.0 と latexmk 4.86 で分類稿15頁、ミラー稿9頁。ローカルの TeX Live に不足した LuaTeX-ja 等を TEXMF の追加設定で補った。両稿でレシピ相当コマンド、未解決参照・引用と欠字・はみ出しがないこと、SyncTeX の生成と主原稿からの検索を確認した。VS Code UI は未操作。

[検算コード](checks/formulas.py) は Chern 数の記号計算、$1\le n\le60$ の係数・パラメータ数と交叉階数、$1\le n\le12$ の境界行列と細分例、Veronese 環の重み制約と標準単項式を検算する。代数幾何の全称命題や Floer 理論の解析的基礎を機械検証するものではない。GitHub の main を正本とし、PDF と組版生成物は追跡しない。
