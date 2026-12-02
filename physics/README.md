# physics-nondestructive — 物理計算モデルの非破壊レイヤー

## 構造
- 入力層（読み取り専用）: `../weather/raw/hiroshima_s47765_2020_hourly.csv`（気象CSV）、
  `params.yaml`（全パラメータに [source] / [rule+根拠] / [判断+根拠] の典拠タグ付き）
- 計算層: `kernel.jl`（Julia 1.13.4、依存: Thermodynamics.jl v1.3.0 + ClimaParams.jl v1.3.14、
  `Project.toml` / `Manifest.toml` で版固定。飽和水蒸気圧の正本は Thermodynamics.jl）
- 出力層: `outputs/scenarioB_2020.json`（入力ファイルへの書き戻しは禁止）

## 検証の仕組み
- 非破壊: カーネル冒頭と計算後に全入力の SHA-256 を照合し、変化があればエラーで停止。
  照合結果と入力ハッシュは出力JSONの `inputs` 節に記録される。
- 冪等: 出力JSONに時刻情報を入れず、キー順・数値書式を固定。
  `sh test_idempotency.sh` で2回実行のバイト一致を検証できる。

## 使い方
```
~/workspace/tools/julia-home/bin/julia kernel.jl            # 既定の出力先へ
~/workspace/tools/julia-home/bin/julia kernel.jl <出力パス>   # 出力先を指定
sh test_idempotency.sh                                       # 冪等性テスト
```

## 現在の計算（最小構成）
シナリオB室内変換（飽和水蒸気圧は Thermodynamics.jl、水蒸気圧保存、室温は暖房20℃/冷房26℃にクランプ。
Magnus式は `es_magnus_reference()` として照合用の参照に残置）
→ 月別RH分布（中央値・Q1・Q3・IQR・Sn・Qn）→ 閾値 RH40%/65% の横切り回数。
加えて屋外RHの箱ひげ統計、log10蒸気圧、日内振幅の月別分布も出力する。

> 注記（リポジトリ転記時）: カーネル出力の JSON 140 本（35 年×4 シナリオ）は再導出可能なため転記していない。原本はローカルの ~/workspace/music-box/physics-nondestructive/outputs/ にある。
