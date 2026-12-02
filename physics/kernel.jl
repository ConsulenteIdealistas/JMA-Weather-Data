# kernel.jl — 非破壊レイヤーの Julia カーネル
#
# 原則:
#   非破壊性 … 入力（気象CSV・params.yaml）は読み取りのみ。出力は outputs/ の別ファイルへ。
#              実行前後で入力の SHA-256 を照合し、変化していたらエラーで停止する。
#   冪等性   … 同一入力からはバイト一致の出力JSONを書く（時刻情報を出力に含めない、
#              キー順は固定、数値は書式を固定）。
#   追跡可能性 … 出力JSONに入力ハッシュと、採用したパラメータ＋典拠タグを記録する。
#
# 使い方: julia --project=<このディレクトリ> kernel.jl [出力JSONパス] [入力CSVパス] [シナリオ]
#   （Thermodynamics.jl / ClimaParams.jl に依存するため --project 指定が必須）
#   既定の出力先: <このディレクトリ>/outputs/scenarioB_2020.json
#   第2・第3引数を省略すると従来どおり 2020年・params.yaml のシナリオで実行し、
#   出力JSONは従来とバイト同一になる（拡張モードでのみ追加フィールドを出す）。
#   シナリオ: B=本命（暖房20℃/冷房26℃・水蒸気圧保存）
#             A=無冷暖房（室内=屋外）
#             C=冬暖房20℃＋加湿（暖房時 RH が45%未満なら45%まで加湿 [判断: 40–50%の中点]、冷房なし）
#             B60=B＋夏の除湿（冷房時 RH を60%にキャップ [判断: 感度用])

using SHA
using Printf
import Thermodynamics as TD
import ClimaParams as CP

const HERE = @__DIR__
const PARAMS_PATH = joinpath(HERE, "params.yaml")
const CSV_PATH = joinpath(HERE, "..", "weather", "raw", "hiroshima_s47765_2020_hourly.csv")

sha256_hex(path) = bytes2hex(open(sha256, path))

# ---------- 飽和水蒸気圧 es(T) [hPa]、T は ℃ ----------
# 正本 (2026-12-02 CliMA 置き換えバッチ): Thermodynamics.jl v1.3.0 の
# saturation_vapor_pressure（ClimaParams v1.3.14 既定値、水面 Liquid 相）。
# 温度依存の潜熱を入れた Clausius–Clapeyron 積分形。Pa → hPa に換算。
# 照合記録: ../weather/clima-collation.md（Magnus との最大相対差 0.396% @40℃）
const TD_PARAM_SET = TD.Parameters.ThermodynamicsParameters(CP.create_toml_dict(Float64))
es_td(T) = TD.saturation_vapor_pressure(TD_PARAM_SET, T + 273.15, TD.Liquid()) / 100.0

# 参照・照合用（旧正本）: Magnus 式。計算には使わず、クロスチェックのために残す。
# 係数は params.yaml の magnus 節（[source] 一般値）。
es_magnus_reference(T, a, b, c) = a * exp(b * T / (T + c))

# ---------- 最小 YAML 読み取り（このプロジェクトの params.yaml 専用） ----------
# 対応書式: トップレベルのキー、2スペース字下げのセクション配下キー、行末コメント内の [タグ]
function load_params(path)
    vals = Dict{String,Any}()
    tags = Dict{String,String}()
    section = ""
    for raw in eachline(path)
        line = rstrip(raw)
        isempty(strip(line)) && continue
        startswith(strip(line), "#") && continue
        # 典拠タグ（行末コメント内の [...]）
        tag = ""
        m = match(r"#.*\[([^\]]+)\]", line)
        m !== nothing && (tag = m.captures[1])
        body = split(line, "#")[1]
        isempty(strip(body)) && continue
        indent = length(line) - length(lstrip(line))
        kv = split(strip(body), ":"; limit=2)
        length(kv) < 2 && continue
        key = strip(kv[1]); vstr = strip(kv[2])
        if indent == 0 && isempty(vstr)
            section = key; continue
        end
        full = isempty(section) ? key : section * "." * key
        vals[full] = if vstr == "true"
            true
        elseif vstr == "false"
            false
        elseif tryparse(Float64, vstr) !== nothing && occursin(r"^[0-9.\-]+$", vstr)
            parse(Float64, vstr)
        else
            vstr
        end
        isempty(tag) || (tags[full] = tag)
    end
    return vals, tags
end

# ---------- 統計ユーティリティ ----------
function quantile7(xs, p)  # R 既定 (type 7) の線形補間
    s = sort(xs); n = length(s)
    h = (n - 1) * p + 1
    lo = clamp(floor(Int, h), 1, n); hi = clamp(lo + 1, 1, n)
    return s[lo] + (h - lo) * (s[hi] - s[lo])
end
median_(xs) = quantile7(xs, 0.5)

function sn_estimate(xs, c)
    n = length(xs)
    meds = [median_([abs(xs[i] - xs[j]) for j in 1:n]) for i in 1:n]
    return c * quantile7(meds, 0.5)  # low median の近似として中央値（n が大きい月別集計のため差は小さい）
end

function qn_estimate(xs, c)
    n = length(xs)
    diffs = Float64[]
    sizehint!(diffs, n * (n - 1) ÷ 2)
    for i in 1:n-1, j in i+1:n
        push!(diffs, abs(xs[i] - xs[j]))
    end
    sort!(diffs)
    h = n ÷ 2 + 1
    k = h * (h - 1) ÷ 2
    return c * diffs[k]
end

function crossings(xs, thr)
    cnt = 0; prev = 0
    for x in xs
        s = x > thr ? 1 : (x < thr ? -1 : 0)
        s == 0 && continue
        if prev != 0 && s != prev; cnt += 1; end
        prev = s
    end
    return cnt
end

boxstats(xs) = (median = median_(xs), q1 = quantile7(xs, 0.25), q3 = quantile7(xs, 0.75))

function outliers_count(xs, q1, q3)
    iqr = q3 - q1
    lo, hi = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    return count(x -> x < lo || x > hi, xs)
end

# ---------- メイン ----------
function indoor_transform(t, e, scen, heat, cool, es)
    # 戻り値: (室内温度, 室内水蒸気圧)
    if scen == "A"
        return t, e
    elseif scen == "C"
        Tin = t < heat ? heat : t
        if t < heat
            e = max(e, 0.45 * es(Tin))
        end
        return Tin, e
    elseif scen == "B60"
        Tin = t < heat ? heat : (t > cool ? cool : t)
        if t > cool && e / es(Tin) * 100.0 > 60.0
            e = 0.60 * es(Tin)
        end
        return Tin, e
    else  # B
        Tin = t < heat ? heat : (t > cool ? cool : t)
        return Tin, e
    end
end

function main()
    out_path = length(ARGS) >= 1 ? ARGS[1] : joinpath(HERE, "outputs", "scenarioB_2020.json")
    extended = length(ARGS) >= 2
    csv_path = extended ? ARGS[2] : CSV_PATH

    # 1) 実行前ハッシュ
    csv_hash_before = sha256_hex(csv_path)
    params_hash_before = sha256_hex(PARAMS_PATH)

    P, tags = load_params(PARAMS_PATH)
    scen = length(ARGS) >= 3 ? ARGS[3] : string(P["scenario"])
    heat = P["indoor.heating_setpoint_c"]; cool = P["indoor.cooling_setpoint_c"]
    rh_cap = P["indoor.rh_cap_percent"]
    # magnus.* は参照・照合用（es_magnus_reference）にのみ使う。計算の正本は es_td。
    a = P["magnus.a_hpa"]; b = P["magnus.b"]; cc = P["magnus.c_c"]
    _ = es_magnus_reference(0.0, a, b, cc)  # 参照関数の疎通確認（結果は使わない）
    thr_lo = P["thresholds.rh_low_percent"]; thr_hi = P["thresholds.rh_high_percent"]
    sn_c = P["robust.sn_constant"]; qn_c = P["robust.qn_constant"]
    es(T) = es_td(T)  # 正本: Thermodynamics.jl の飽和水蒸気圧 hPa

    # 2) CSV 読み取り（Shift_JIS は iconv で一時変換。原本は不変）
    tmp = mktempdir()
    utf8_csv = joinpath(tmp, "hourly_utf8.csv")
    run(pipeline(`iconv -f SHIFT_JIS -t UTF-8 $csv_path`, utf8_csv))
    lines = readlines(utf8_csv)
    # データ行は6行目以降（ヘッダ5行）。列: 1=年月日時, 2=気温, 5=蒸気圧, 8=相対湿度
    months = [Int[] for _ in 1:12]  # 行インデックス保持用ではなく値そのものを月別に持つ
    T_out = Float64[]; E_out = Float64[]; RH_out = Float64[]; MON = Int[]; DAY = Int[]
    rh_in_all = Float64[]
    monthly = Dict{Int,Dict{String,Vector{Float64}}}()
    for m in 1:12
        monthly[m] = Dict("t" => Float64[], "e" => Float64[], "rh_out" => Float64[], "rh_in" => Float64[], "log10e" => Float64[])
    end
    daily_amp_in = Dict{Int,Vector{Float64}}()
    n_skipped_missing = 0
    cur_day = ""; day_vals = Float64[]; cur_month = 0
    flush_day! = () -> begin
        if length(day_vals) >= 20
            push!(get!(daily_amp_in, cur_month, Float64[]), maximum(day_vals) - minimum(day_vals))
        end
        empty!(day_vals)
    end
    for ln in lines[6:end]
        isempty(strip(ln)) && continue
        f = split(ln, ",")
        length(f) < 8 && continue
        dt = f[1]  # "2020/1/1 1:00:00"
        dpart = split(dt, " ")[1]; ymd = split(dpart, "/")
        mo = parse(Int, ymd[2]); dy = parse(Int, ymd[3])
        tp = tryparse(Float64, f[2]); ep = tryparse(Float64, f[5]); rp = tryparse(Float64, f[8])
        if tp === nothing || ep === nothing || rp === nothing
            n_skipped_missing += 1
            continue
        end
        t = tp; e_out = ep; rh = rp
        # 室内変換（シナリオ別）: 既定はB = 水蒸気圧保存、室温は暖房/冷房設定値にクランプ
        Tin, e = indoor_transform(t, e_out, scen, heat, cool, es)
        rh_in = min(e / es(Tin) * 100.0, rh_cap)
        push!(T_out, t); push!(E_out, e_out); push!(RH_out, rh); push!(MON, mo); push!(DAY, dy)
        push!(rh_in_all, rh_in)
        mm = monthly[mo]
        push!(mm["t"], t); push!(mm["e"], e_out); push!(mm["rh_out"], rh); push!(mm["rh_in"], rh_in)
        push!(mm["log10e"], log10(e))
        daykey = dpart
        if daykey != cur_day
            cur_day != "" && flush_day!()
            cur_day = daykey; cur_month = mo
        end
        push!(day_vals, rh_in)
    end
    flush_day!()

    # 3) 実行後ハッシュ照合（非破壊検証）
    csv_hash_after = sha256_hex(csv_path)
    params_hash_after = sha256_hex(PARAMS_PATH)
    unchanged = (csv_hash_before == csv_hash_after) && (params_hash_before == params_hash_after)
    unchanged || error("INPUT CHANGED during run: non-destructive check failed")

    # 4) 決定的な JSON を手組みで書く（キー順固定・書式固定・時刻なし）
    fmt(x) = @sprintf("%.4f", x)
    io = IOBuffer()
    println(io, "{")
    println(io, "  \"layer\": \"physics-nondestructive\",")
    println(io, "  \"scenario\": \"$(scen)\",")
    println(io, "  \"inputs\": {")
    if extended
        println(io, "    \"weather_csv\": \"weather/raw/$(basename(csv_path))\",")
    else
        println(io, "    \"weather_csv\": \"weather/raw/hiroshima_s47765_2020_hourly.csv\",")
    end
    println(io, "    \"weather_csv_sha256\": \"$csv_hash_before\",")
    println(io, "    \"params_sha256\": \"$params_hash_before\",")
    println(io, "    \"inputs_unchanged_during_run\": $unchanged,")
    if extended
        println(io, "    \"n_hours\": $(length(RH_out)),")
        println(io, "    \"rows_skipped_missing\": $n_skipped_missing")
    else
        println(io, "    \"n_hours\": $(length(RH_out))")
    end
    println(io, "  },")
    println(io, "  \"crossings_per_year\": {")
    println(io, "    \"indoor_rh40\": $(crossings(rh_in_all, thr_lo)),")
    println(io, "    \"indoor_rh65\": $(crossings(rh_in_all, thr_hi)),")
    println(io, "    \"outdoor_rh40\": $(crossings(RH_out, thr_lo)),")
    println(io, "    \"outdoor_rh65\": $(crossings(RH_out, thr_hi))")
    println(io, "  },")
    println(io, "  \"monthly\": [")
    for m in 1:12
        mm = monthly[m]
        bo = boxstats(mm["rh_out"]); bi = boxstats(mm["rh_in"]); bl = boxstats(mm["log10e"])
        da = boxstats(daily_amp_in[m])
        oc = outliers_count(mm["rh_out"], bo.q1, bo.q3)
        print(io, "    {\"month\": $m, \"n\": $(length(mm["rh_in"]))")
        print(io, ", \"outdoor_rh\": {\"median\": $(fmt(bo.median)), \"q1\": $(fmt(bo.q1)), \"q3\": $(fmt(bo.q3)), \"iqr\": $(fmt(bo.q3 - bo.q1)), \"outliers\": $oc}")
        print(io, ", \"indoor_rh\": {\"median\": $(fmt(bi.median)), \"q1\": $(fmt(bi.q1)), \"q3\": $(fmt(bi.q3)), \"iqr\": $(fmt(bi.q3 - bi.q1)), \"min\": $(fmt(minimum(mm["rh_in"]))), \"max\": $(fmt(maximum(mm["rh_in"]))), \"sn\": $(fmt(sn_estimate(mm["rh_in"], sn_c))), \"qn\": $(fmt(qn_estimate(mm["rh_in"], qn_c)))}")
        print(io, ", \"log10_vapor_hpa\": {\"median\": $(fmt(bl.median)), \"q1\": $(fmt(bl.q1)), \"q3\": $(fmt(bl.q3))}")
        print(io, ", \"indoor_rh_daily_amplitude\": {\"median\": $(fmt(da.median)), \"q1\": $(fmt(da.q1)), \"q3\": $(fmt(da.q3))}")
        println(io, m < 12 ? "}," : "}")
    end
    println(io, "  ]")
    println(io, "}")
    mkpath(dirname(out_path))
    write(out_path, take!(io))
    println("wrote: ", out_path)
    println("inputs_unchanged: ", unchanged)
end

main()
