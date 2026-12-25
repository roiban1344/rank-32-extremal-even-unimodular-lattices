# notes/

[English](README.md) | 日本語

S の格子についての研究ノートのうち、この版の論文にまだ入っていないもの。各ノートは主張、その得方（計算機援用証明、同定、不変量の一致）、このリポジトリと release asset のファイルから再現する検算を述べる。論文の後の版に入れることを想定している。

| ノート | 内容 | 検算 |
|---|---|---|
| [order7/THEOREM.ja.md](order7/THEOREM.ja.md) | 位数7の自己同型を持つ極値格子：F は 1 つの 7-modular 格子 F<sub>7</sub>、Z は 3 つのエルミート Z[ζ<sub>7</sub>]-格子のどれか、18 個の対 (L, h) とその中心化群。定理 B の位数7の部分の独立な証明 | `python3 order7/verify_order7.py --db <database-v2> --largest data/largest-groups.jsonl --out results.json`（Python 3.12、numpy、cypari2、約1分）。出力は `order7/results.json`、`all_checks: true` |
| [literature/IDENTIFICATIONS.ja.md](literature/IDENTIFICATIONS.ja.md) | [P1, 表 A1] を超える同定：Quebbemann（位数31）、Chen、Harada（Z<sub>4</sub> 符号）、Coulangeon と Nebe（icosian 格子）、小関の Problem 3 | `python3 literature/scripts/check_chen.py <database-v2>`（標準ライブラリのみ）。他のスクリプトは `code/`（bliss）か GAP が要る |
