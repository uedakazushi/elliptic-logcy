# 楕円境界を持つアフィン log Calabi–Yau 三次元多様体

2026-12-26 / v0.11　日本語研究草稿

[研究方針](00_research_plan.md) → [分類稿](papers/elliptic-logcy.tex) · [ミラー稿](papers/elliptic-logcy-mirror.tex) · [研究ノート](01_research_notes.md) · [作業指示](AGENTS.md)

滑らかな連結複素アフィン厳密 log CY 三次元多様体で、Picard 群が零、単元階数が一のものを扱う。原始単元の一般ファイバーの二次交叉形式の根基が階数二、第二 Betti 数が 8 または 7 のとき、周囲の多様体を指定せずに何が決まるかを問う。

[先行研究との比較と公表価値の判定](01_research_notes.md#先行研究と公表価値の判定)　射影三様体の四次元族、物理の局所ミラーの単項式、曲面の球面対応と貼合せ原理には先例がある。本研究の焦点は抽象的な開三様体の復元、中心上の不変量、三族の整数次数付き全同値と混合型の局所化である。

[分類稿 v0.3](papers/elliptic-logcy.tex) の命題3.1は次数未定の楕円境界の鎖を、補題4.1・系4.2は次数三・四の切断の持ち上げを、命題5.1は次数四の判別式と Euler 数を扱う。[アフィン三空間](https://github.com/uedakazushi/a3-logcy) と [SL₂](https://github.com/uedakazushi/sl2-logcy) の分類で共通に使う証明をここに収めた。指定した零ファイバーを戻して周囲の座標を得る議論は各分類稿の対象である。

## 主要な結果

[分類稿の定理1.1](papers/elliptic-logcy.tex) は $-\chi_c(U)=8n$ とし、任意の $n\ge0$ に対して二端の指数、方程式、逆構成、抽象同型判定を与える。$n=0$ は平面三次曲線の錐の補集合。最小正値 $n=1$ では次の三族が現れる。$\iota$ は三次ホモロジーの交叉形式の階数である。

| 開部分 | 一般ファイバーの次数 | パラメータ数 | $\iota$ | wrapped 圏の中心と区別 |
| --- | ---: | ---: | ---: | --- |
| $\mathbb A^3$ の通常三次型（Fermat 型を含む） | 3 | 7 | 0 | 多項式環、二次 Hochschild 捩れの台は一直線 |
| 滑らかな三次超曲面の二つの錐の補集合（混合型） | 3 | 4 | 6 | 三次 Veronese 環 |
| $\mathrm{SL}_2$ の楕円型 | 4 | 7 | 0 | 多項式環、同じ捩れの台は二直線 |

- [分類稿第7節](papers/sections/topology.tex) は $(b_2(S),-\chi_c(U),\iota)$ から順序を忘れた端の指数を復元する。この三数だけで各族内の同型類まで決まるわけではない。
- [分類稿系8.1](papers/elliptic-logcy.tex) は混合型の開部分どうしの全ての同型が、除いた二つの錐を順序を忘れて保つ射影対の同型に一意に延びることを示す。
- [分類稿定理9.1](papers/sections/lines.tex) は通常三次型と二次型で、単元を任意の非零整数冪で対応させても幾何学的一般ファイバー間に開埋め込みが存在しないことを示す。
- [ミラー稿定理1.1・命題5.1](papers/elliptic-logcy-mirror.tex) は三族の圏を区別し、通常三次型と混合型の特別な例を同じ三重被覆の二つの商として記述する。[定理6.1・系6.3](papers/sections/cover-center.tex) は $n>0$ の分類用被覆の中心 $AB=H^n$ と、$n=1$ での全 wrapped 圏の三つの森田同値類を与える。複素係数、対数体積形式による整数次数、背景類零を用いる。

### 任意の正の $n$ に対する中心と森田同値類

[ミラー稿第6節後半](papers/sections/quotient-center.tex)の定理6.4は商自身の中心を計算する。$e=3,2$ をそれぞれ $d=3,4$ に対応させると、巻数 $\ell$ の基底は $p-q=n\ell,\ q\equiv-a_0\ell\bmod e$ を満たす単項式 $x^p y^q$（$p,q\ge0$）である。例6.5の $d=4,\ n=2,\ a_0=a_\infty=1$ は四次 Veronese 錐になる。

**定理6.8** には、正の $n$ を固定すると $(d,\{a_0,a_\infty\})$ で整数次数付き全 wrapped 圏を森田同値まで分類できるという証明を収めた。奇数なら三類、偶数なら四類で、巻数を忘れても、係数環上で二周期化しても区別できる。全 HMS に依存しない。特に補題6.7の被覆上の局所 Floer 計算は独立な検証が残る。異なる $n$ の間の判定は未完である。

## 三族の全 wrapped HMS

[ミラー稿 v0.11](papers/elliptic-logcy-mirror.tex) の **定理1.2** は三族それぞれの全同値を述べる。三項とも追加仮定を置かない証明案である。原稿中の証明と独立検証を区別し、検証の残る部分は[研究ノート](01_research_notes.md)に記す。分類稿は独立した主原稿である。

| 対象 | ミラー | 証明の所在 |
| --- | --- | --- |
| (i) 通常三次型 | Hesse 族の商、指標 $(\chi,1)$ | [定理15.2](papers/sections/fermat-order.tex) と[系6.3の証明の移送](papers/sections/cover-center.tex) |
| (ii) 混合型 | 同じ族の商、指標 $(\chi^{-1},\chi^{-1})$ | [第7–9節](papers/sections/mixed-hms.tex) と[命題10.7](papers/sections/marking.tex) |
| (iii) SL₂ 楕円型 | $y^2=x(x-p)^2+(pqx)^2$ の射影閉包の[クレパント解消](papers/quadric/resolution.tex) | [定理38.5・系38.9](papers/quadric/eighth.tex) |

二つの三次型に共通の三様体は $a^3+b^3+c^3+hzabc=0$ を満たす $\mathbb P^2\times\mathbb A^2$ の部分である。$Q=\mu_3^3/\mu_{3,\mathrm{diag}}$ は射影座標に対角的に作用し、$\chi$ は三指標の積の逆。表の二指標は $h,z$ への作用である。

- **第I部（第1–6節）**　正の対に沿う移送、二周期化、三族の区別と被覆を扱う。三つの森田同値類の区別には全同値を仮定しない。
- **第II部（第7–19節）**　[式 (7.1)](papers/sections/mixed-hms.tex) の二つの貼合せで、八球面の標識 (M) は共通である。環帯の遷移は通常三次型で恒等、混合型で三乗根の回転となる。注意8.3では挿入の向きを三重被覆上の Euler 数で検査した。[第10節](papers/sections/marking.tex)の命題10.7では標識を許す順序を分類した。十二余芯・八球面の同時移送は引き続き点検する。[第16節](papers/sections/fermat-cup.tex)に通常三次型の挿入の別証明がある。
- **第III部（第20–40節）**　[SL₂ 楕円型](papers/sections/quadric-intro.tex)では五余芯の高次積から四点付き種数一曲線を復元し、二つの特異模型で dg 商を使う。式 (38.4) と命題38.12が十四余芯の対応を与える。[第40節](papers/sections/synthesis.tex)で三族の結論をまとめる。
- **第IV部（第41–43節）**　[Fermat 代表の無限遠](papers/sections/fermat-metric.tex)で、特殊 Lagrange トーラス束と双対束、整アフィン構造と同時交換の障害を扱う。大域 SYZ は未解決で、局所計量の結果は全同値の証明に使わない。

### 個別の帰結と独立な検査

- 通常三次型では[定理11.3](papers/sections/fermat-intro.tex)に巻数付き環の比較、[定理18.3](papers/sections/fermat-marked.tex)に例外濾過の制約下での九十個の球面的対象の分類がある。
- 混合型の系9.3では八余芯は $z=0$ に台を持つ圏を厚生成し、商は $z^3$ の局所化となる。八余芯だけでは全圏を生成しない。同じ同値の下で、二端の核の交わりは $h=z=0$ に台を持つ完全圏となる。$z^3$ が巻数 $+3$ 側に対応するという符号は帯の比較射の持ち上げに関する条件付きである。
- [混合型の第19節](papers/sections/mixed-invariants.tex)では (M) と独立に、三次の錐頂点に六次元の捩れが現れること、整数交叉形式と台付き Euler 形式に非零基本因子 $1,3,3$ と階数二の根基があることを示す。命題19.4の三次サイクルの Lagrangian としての実現は未解決。
- [系40.1](papers/sections/synthesis.tex)は全同値に依存せず、三族とも中心上の Hochschild コホモロジーの一般階数が $(1,3,4,3,1)$ であることを示す。系19.6の仮定を満たす種数一の族には非定数の $j$ が必要となる。これだけでミラーは一意には決まらない。

## 組版と検算

LuaTeX-ja、BibTeX、etoolbox と和文フォントを含む TeX Live または MacTeX、latexmk、Python 3.10 以上、SymPy（検算時 1.14.0）を用いる。追加の外部入力や認証は不要。リポジトリ直下から実行する。

```sh
latexmk
python -B checks/fermat.py
python -B checks/quadric.py
python -B checks/formulas.py
python -B checks/ordering.py
```

VS Code ではリポジトリ直下を開き、LaTeX Workshop の既定レシピを使う。各原稿を単独で組版する場合は次のとおり。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/elliptic-logcy.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/elliptic-logcy-mirror.tex"
```

出力先は build/ で PDF と SyncTeX を同じ場所に置く。ミラー稿は [mirror.bib](papers/mirror.bib) を使う。LuaHBTeX 1.18.0、latexmk 4.86 で分類稿 v0.3 は19頁、ミラー稿 v0.11 は231頁。ローカルの TeX Live に不足した和文環境等は TEXMF の追加設定で補った。両稿の組版、参照・引用、欠字・はみ出しと SyncTeX を確認した。VS Code の画面操作は未実施。

[検算コード](checks/formulas.py) は Chern 数の記号計算、$1\le n\le60$ の係数・パラメータ数と交叉階数、商の中心の格子と同値類の個数、$1\le n\le12$ の境界行列と細分例、Veronese 環の重み制約と標準単項式、二変数の三通りの指標での不変単項式数（全次数24まで）、六群元の接表現、摂動の座標変換と捩れ排除の重み差、腕の二指標、三項の全順序、八対象の Euler 行列と三乗回転、右変異による双対基底、境界の Smith 標準形、整数交代形式の基底変換と絡み数に用いる行列恒等式、手術の特性方向の恒等式、図から入力した十二切断と八弧の端点の組合せ、局所ミラーの単項式と関係格子の飽和、形式的な転置と指標、Seifert 行列による比較、一般階数の多項式を検算する。代数幾何の全称命題や Floer 理論の解析的基礎を機械検証するものではない。GitHub の main を正本とし、PDF と組版生成物は追跡しない。

[八球面の順序の検算](checks/ordering.py) は表にある直交性を入力として、全40320順序を巡回移動と直交交換で八つの連結成分に分け、標識を許す成分の大きさが10080であることを確かめる。

[Fermat 代表の検算](checks/fermat.py)は SymPy 1.14 の Smith 分解と外積代数で、整数不変格子、式 (13.4) の微分と基底、整数モノドロミー、第一 Fourier 係数、作用微分の方程式、部分 Legendre 変換・障壁・周期計量の主項、重みの共役・第一余弦成分の消去に使う作用素・平均行列式の恒等式、八対象の Euler 行列と十二係数での整数核、符号を除く候補の全列挙、三点と直線・二次曲線の条件を確認する。Floer 理論や収束評価は計算の対象外である。

[SL₂ 楕円型の検算](checks/quadric.py)は D₆ 格子、解消の座標、周期、三球面、余芯の積、節点と McKay 対応の有限計算を扱う。

[分類の検算](checks/formulas.py) は重複度 1, 2, 3 の末端から鎖を細分して切断の係数を調べる。次数四の対角鉛筆について、判別式が次数 8 で零ファイバーが滑らかである例も含む。
