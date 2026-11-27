# ntwk_gen

## XRB 用 SMARAGD 反応率表

`network/qnet_xrb` で実行します。変換元は `in/rate-v3.z897c` と `in/part-v3.z897`、SMARAGD の入力は `../../lib_data/ra26/fits_{p,n,a}.dat` です。各ケースの `--output-dir` に `rate.dat`、`net_nz.dat`、置換ログと集計が出ます。

```sh
cd network/qnet_xrb
python3 astrog.py --output-dir out_ra26_th
python3 astrog.py --all-rates --output-dir out_ra26_all
python3 astrog.py --channels pg gp --output-dir out_ra26_th_pg
python3 astrog.py --all-rates --channels ng gn --z-range 30 40 --n-range 30 50 --output-dir out_ra26_ng_region
```

- 既定では元表の `rath`・`ths8`・`thra` を置換候補にします。`--all-rates` は元ラベルの制約と旧来の `--selection` を解除します。明示した `--channels`・`--z-range`・`--n-range` はどちらの場合にも適用されます。
- `--channels` は反応方向を指定します。例えば `pg` は (p,γ)、`gp` は (γ,p)、`ng` は (n,γ)、`gn` は (γ,n) です。順逆を更新する場合は両方を指定します。空白またはコンマで区切れます。選択肢は `pg gp ng gn ag ga pn np pa ap na an` です。
- `--z-range MIN MAX` と `--n-range MIN MAX` は両端を含みます。省略した軸には制限を設けません。`--region-on either`（既定）は標的核か生成核の少なくとも一方が範囲内なら選びます。`target`・`product` はそれぞれ指定した側、`both` は両方の核が範囲内のときに選びます。Z と N を同時に指定した場合は、同じ核が両方の条件を満たす必要があります。
- 対応する SMARAGD fit がある反応方向では、選別した元レコード群を最初のレコードの位置で1件の fit に置き換えます。未選別・対応なしのレコードは元の順序と内容で保持します。出力の Q は最初の置換レコードの値を使います。元レコードが `iaa` 温度表で Q 欄がない場合は分配関数ファイルの質量から求めます。
- `replacement_log.tsv` は置換・保持・重複除去を入力行ごとに記録します。`replacement_input_line` が採用した元レコードの行番号、`input_fit_terms` が各入力レコード内の fit 項数です。`summary.json` には選別条件、反応タイプ別内訳、生成した `rate.dat` の SHA-256 が入ります。
