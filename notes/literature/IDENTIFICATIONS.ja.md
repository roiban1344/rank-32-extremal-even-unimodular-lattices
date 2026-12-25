# 文献とのさらなる同定

[English](IDENTIFICATIONS.md) | 日本語

位置づけ：研究ノート。この版の論文には入っていない。[P1, 付録 A, 表 A1] に同定を加えるもので、そこに挙げた 27 個の格子は変わらない。ノルムは長さの二乗。列の約束（g は x を g x に送る）。

## まとめ

| 出典 | 出典の対象 | S の格子 | 根拠 |
|---|---|---|---|
| Quebbemann [Que81, Beispiel (3.10) 3)] | 位数31の自己同型を持つ階数32の偶ユニモジュラー格子のうち極値のもの（ちょうど2個） | 32.48126558103142400.1（BW<sub>32</sub>）、32.975175680.1（QR 符号格子） | DB で 31 \| \|Aut L\| の格子はちょうど2個 |
| Chen [Che13, §§12–13] | 新しい可能性があるとされた極値格子4個 | Chen<sub>1</sub>, Chen<sub>2</sub> = 32.48126558103142400.1、Chen<sub>3</sub> = 32.74317824.1（Λ<sub>32</sub>）、Chen<sub>4</sub> = 32.1548288.1（[Hen13] 第74行） | 整数の等長写像 `data/T_chen*.json`、`scripts/check_chen.py` で検算 |
| Harada [Har11, Prop. 3.7] | 剰余符号 RM(1,5) を持つ極値 Type II Z<sub>4</sub> 符号の格子 | 32.48126558103142400.1 | `scripts/z4rm.py` で Gram 行列 `data/z4rm.json` を作り、bliss で等長写像（`scripts/iso.py`） |
| Harada [Har11, §3.3] | 80 個の符号 D<sub>32,i</sub> の格子 | 65 個は Aut L = {±1}、残り 15 個のうち 7 個を同定。表 `data/harada2011-D32.tsv` | `scripts/hg_z4.py`、`scripts/isopairs.py` |
| Coulangeon [Cou95]、Nebe [Neb13, §3.4] | 階数32の極値 icosian 格子 Λ<sub>1</sub>, Λ<sub>2</sub> | Λ<sub>1</sub> = 32.1244160000.1（Λ′<sub>32</sub>）、Λ<sub>2</sub> ∈ {32.48126558103142400.1, 32.91321742131200.1} | \|Aut L\| の整除性（下記） |
| 小関 [Oze86, Problem 3] | ルートを持たない階数32の偶ユニモジュラー格子の類をすべて求め、自己同型群を決めよ | — | [P1] の定理 A・B が、類の数と Aut L ≠ {±1} の格子について答える |

## 詳細

**位数31.** Quebbemann は素数位数 p の自己同型を持つ階数 p + 1 の偶ユニモジュラー格子を分類し、p = 31 では最小4のものはちょうど2個である。DB で 31 \| \|Aut L\| の格子はちょうど2個で、型は 31-(1,2)-1、質量は 4/31 [P1, 表 4]。定理 B の p = 31 の部分と独立に一致する。

**Chen.** 基底は arXiv:1306.1432v8 の TeX 原稿から読んだ（`scripts/chen_gram.py`、尺度 2/9, 2/9, 1/9, 1/9）。bliss で求めた |Aut| は 48126558103142400（2個）、74317824、1548288 で、どれも S で唯一の位数である。T<sup>T</sup> G<sub>Chen</sub> T = G<sub>D</sub> となる等長写像 T を保存している。

**Z<sub>4</sub> 符号.** Construction A<sub>4</sub>：L = ½{x ∈ Z<sup>32</sup> : x mod 4 ∈ D}。80 個の D<sub>32,i</sub> のすべてで格子は偶・ユニモジュラー・最小4である。生成行列のファイル `z4-32.txt` は著者のページにあり、ここには再配布しない。未同定の8個（|Aut L| = 4 または 8）は、群の元の（位数, 跡）の分布で絞っても DB に 93〜16775 個の候補が残る。定理 B によりどれも S に入っている。

**icosian 格子.** Coulangeon は icosian 環（Q(√5) 上の定符号四元数環の極大整環）上のユニモジュラー格子を32次元まで分類し、32次元で既約かつ最小4のものはちょうど2個で、[Neb13, §3.4] の Λ<sub>1</sub>, Λ<sub>2</sub> である。Aut<sub>Z[ϑ]</sub>(Λ<sub>1</sub>) = (⊗<sup>4</sup>SL<sub>2</sub>(5)):S<sub>4</sub> の位数は 622080000 = 2<sup>12</sup>3<sup>5</sup>5<sup>4</sup> で、S の位数のうちこれで割り切れるのは 1244160000 だけなので、Λ<sub>1</sub> = 32.1244160000.1。Aut<sub>Z[ϑ]</sub>(Λ<sub>2</sub>) = SL<sub>2</sub>(5) ⊗ 2<sup>1+6</sup><sub>−</sub>.O<sub>6</sub><sup>−</sup>(2) の位数 2<sup>16</sup>3<sup>5</sup>5<sup>2</sup> で割り切れるのは 32.91321742131200.1 と 32.48126558103142400.1 だけで、どちらが Λ<sub>2</sub> かは未決（GAP の部分群探索が終わらなかった）。icosian 構造の判定（`scripts/ico.g`：−1 を含む SL(2,5) で、位数 3, 5, 6, 10, 4 の元の跡が −16, −8, 16, 8, 0）を、群の小さい S の格子 34 個に行い、該当は 0 個だった（`data/icosian-results.txt`）。

## 文献

[English](IDENTIFICATIONS.md#references) と同じ。
