using DifferentialEquations, SciMLBase, DataFrames, CSV, Printf, Dates, Logging

# Suppresses per-solve "Interrupted. Larger maxiters is needed." warnings.
# These fire whenever Tsit5 hits maxiters=5_000 before t=120 -- which, by
# design, is how we fail non-converging combos fast rather than letting
# them run indefinitely. It's expected/normal, not an error, so it's
# silenced here to keep the log readable; solve_ok=false / peak_type=
# "FAILED" already records every one of these in the output CSV, and
# errors (e.g. a genuine DomainError) still print normally since this
# only raises the threshold to Error, not Off.
const SOLVE_LOGGER = SimpleLogger(devnull, Logging.Error)

# ════════════════════════════════════════════════════════════════
# LOGGING -- writes to output.log (thread-safe via a lock, since
# multiple threads report progress) and echoes to stdout too.
# ════════════════════════════════════════════════════════════════
OUTPUT_FOLDER = "/home/sxc240077/circadian"
LOG_PATH = joinpath(OUTPUT_FOLDER, "output.log")
const log_lock = ReentrantLock()

function log_msg(msg::String)
    line = "[$(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))] $(msg)"
    lock(log_lock) do
        open(LOG_PATH, "a") do io
            println(io, line)
        end
    end
    println(line)
    flush(stdout)
end

# ════════════════════════════════════════════════════════════════
# CONFIG
# ════════════════════════════════════════════════════════════════
PERIOD = 24.0
FLAT_FOLD_CHANGE = 1.5
N_SAMPLES = 1000

# Hump table for the 8/28 temperature cycle (written next to the main summary CSV)
HUMP_FILENAME = "hump_8x28_all.csv"

conds = [
    (1.0, 22.0, 22.0), (0.0, 22.0, 22.0),
    (1.0, 28.0, 8.0),  (0.0, 28.0, 8.0),
    (1.0, 22.0, 4.0),  (0.0, 22.0, 4.0),
    (1.0, 16.0, 4.0),  (0.0, 16.0, 4.0),
    (1.0, 8.0, 28.0),  (0.0, 8.0, 28.0)
]

# ════════════════════════════════════════════════════════════════
# ODE MODEL 
# ════════════════════════════════════════════════════════════════
mutable struct Switches
    ls::Float64
    ts::Float64
end
init_switches() = Switches(1.0, 0.0)

Sclock(t, cswitch, T) = cswitch == 0.0 ? 0.0 : (sin((t * 2π / T + 18.2)) + 1) * 0.5

function es6!(du, u, p, t)
    Iclock, Ilight, Itemp, es6, es6P = u
    s = p.switches
    Scl = Sclock(t, p.cswitch, p.T)

    # Two-Ktemp fix: Case A (cLL) and Case B (LD) get independently
    # fitted Ktemp values (Ktemp1 / Ktemp2) instead of sharing one Ktemp,
    # matching the same is_ld switch used for the light callbacks below.
    Ktemp = p.is_ld ? p.Ktemp2 : p.Ktemp1

    # Floor state variables against tiny negative overshoot right after a
    # ContinuousCallback reset (Ilight and Itemp are both reset
    # instantaneously by create_events; Iclock only relaxes continuously
    # toward Scl but is floored too for safety).
    safe_light = max(1e-8, Ilight)
    safe_temp  = max(1e-8, Itemp)
    safe_clock = clamp(Iclock, 0.0, 1.0)       # protects both bounds

    # --- shared activatory Hill curves, 0 -> 1 as the signal rises ---
    light_hill = (safe_light / p.Klight)^p.nlight / (1 + (safe_light / p.Klight)^p.nlight)
    temp_hill  = (safe_temp  / Ktemp)^p.ntemp  / (1 + (safe_temp  / Ktemp)^p.ntemp)

    # --- kinase-side terms: light activates, temp inhibits, clock inhibits ---
    kinase_light = p.wlight * light_hill
    kinase_temp  = 1 - temp_hill
    kinase_clock = p.wclock * (1 - safe_clock)

    # --- phosphatase-side terms: light inhibits, temp activates, clock activates ---
    phos_light = p.wlight * (1 - light_hill)
    phos_temp  = temp_hill
    phos_clock = p.wclock * safe_clock

    rate   = p.rate_fn(kinase_light, kinase_temp, kinase_clock)
    rate_p = p.ratep_fn(phos_light, phos_temp, phos_clock)

    du[1] = p.k1 * Scl  - p.k1 * Iclock
    du[2] = p.k1 * s.ls - p.k1 * Ilight
    du[3] = p.k1 * s.ts - p.k1 * Itemp
    du[4] = -((p.kf0 + p.kf * rate) * es6) + ((p.kr0 + p.kr * rate_p) * es6P)
    du[5] =  ((p.kf0 + p.kf * rate) * es6) - ((p.kr0 + p.kr * rate_p) * es6P)
end

function create_events(p, is_case_B)
    callbacks = []
    for n in 0:4
        push!(callbacks, ContinuousCallback(
            (u, t, integrator) -> t - (n * PERIOD),
            integrator -> begin
                integrator.p.switches.ts = p.temp_hi
                integrator.u[3] = p.temp_hi
                if is_case_B
                    integrator.p.switches.ls = 1.0
                    integrator.u[2] = 1.0
                end
            end
        ))
        push!(callbacks, ContinuousCallback(
            (u, t, integrator) -> t - (n * PERIOD + 16.0),
            integrator -> begin
                integrator.p.switches.ts = p.temp_lo
                integrator.u[3] = p.temp_lo
                if is_case_B
                    integrator.p.switches.ls = 0.0
                    integrator.u[2] = 0.0
                end
            end
        ))
    end
    return CallbackSet(callbacks...)
end

# ════════════════════════════════════════════════════════════════
# METRICS (unchanged)
# ════════════════════════════════════════════════════════════════
function extract_metrics(es6P, ts)
    metrics = []
    windows = [(40.0, 64.0), (64.0, 88.0), (88.0, 112.0)]
    for (t_start, t_end) in windows
        mask = (ts .>= t_start) .& (ts .< t_end)
        if !any(mask)
            push!(metrics, (amplitude=0.0, fold_change=1.0, peak_type="FLAT", width_half=0.0, weighted_phase=0.0))
            continue
        end
        cycle_t = ts[mask]
        cycle_y = es6P[mask]
        p_val, p_idx = findmax(cycle_y)
        tr_val = minimum(cycle_y)
        amplitude = p_val - tr_val
        fold_change = tr_val > 1e-8 ? p_val / tr_val : 1.0

        half_height = tr_val + (amplitude / 2.0)
        above_indices = findall(y -> y >= half_height, cycle_y)
        width_half = isempty(above_indices) ? 0.0 : cycle_t[last(above_indices)] - cycle_t[first(above_indices)]

        if fold_change < FLAT_FOLD_CHANGE
            push!(metrics, (amplitude=amplitude, fold_change=fold_change, peak_type="FLAT", width_half=width_half, weighted_phase=0.0))
        else
            peak_t = cycle_t[p_idx]
            zt_peak = mod(peak_t, 24.0)
            phase_sign = (zt_peak >= 16.0001) ? -1.0 : 1.0
            peak_type = (zt_peak >= 16.0001) ? "NIGHT" : "DAY"
            weighted_phase = phase_sign * (fold_change - 1.0)
            push!(metrics, (amplitude=amplitude, fold_change=fold_change, peak_type=peak_type, width_half=width_half, weighted_phase=weighted_phase))
        end
    end
    return metrics
end

# ════════════════════════════════════════════════════════════════
# HUMP of the 8/28 temperature cycle -- same definition as the
# plotting script (biggest local maximum of eS6-P in the night window
# ZT 16-24 of the steady-state cycle that starts at t = 72 h; size =
# prominence = peak height above the higher of its two bases).
# 0.0 means "no hump"; NaN is written when the solve failed.
# ════════════════════════════════════════════════════════════════
const HUMP_CYCLE0 = 72.0           # steady-state cycle starts at t = 72 h
const HUMP_NIGHT  = (16.0, 24.0)   # night window in ZT (hump measured here)
const HUMP_MIN    = 1e-4           # bumps smaller than this count as "no hump"
const HUMP_TOL    = 1e-6           # time tolerance (t has float noise at the switches)
const HUMP_TEMP   = (8.0, 28.0)    # (temp_hi, temp_lo) of the 8/28 cycle

# indices of ts inside [t0, t1]; drops the duplicated time stamp at each end
# that belongs to the other side of a temperature/light switch
function hump_window_rows(ts, t0, t1)
    idx = findall(t -> t0 - HUMP_TOL <= t <= t1 + HUMP_TOL, ts)
    length(idx) > 2 || return idx
    isapprox(ts[idx[1]],   ts[idx[2]];     atol = HUMP_TOL) && popfirst!(idx)
    isapprox(ts[idx[end]], ts[idx[end-1]]; atol = HUMP_TOL) && pop!(idx)
    return idx
end

function hump_prominence(y)
    best = 0.0
    n = length(y)
    for i in 2:n-1
        (y[i] > y[i-1] && y[i] >= y[i+1]) || continue
        l, lmin = i, y[i]
        while l > 1 && y[l-1] <= y[i]
            l -= 1; lmin = min(lmin, y[l])
        end
        r, rmin = i, y[i]
        while r < n && y[r+1] <= y[i]
            r += 1; rmin = min(rmin, y[r])
        end
        best = max(best, y[i] - max(lmin, rmin))
    end
    return best >= HUMP_MIN ? best : 0.0
end

function night_hump(es6P, ts)
    idx = hump_window_rows(ts, HUMP_CYCLE0 + HUMP_NIGHT[1], HUMP_CYCLE0 + HUMP_NIGHT[2])
    return hump_prominence(es6P[idx])
end

function load_samples(n)
    lhs_path = joinpath(OUTPUT_FOLDER, "samples.csv")
    isfile(lhs_path) || error("samples.csv not found at $lhs_path")
    df = CSV.read(lhs_path, DataFrame)
    "Ktemp1" in names(df) || error("samples.csv has no \"Ktemp1\" column.")
    "Ktemp2" in names(df) || error("samples.csv has no \"Ktemp2\" column.")
    return df[1:min(n, nrow(df)), :]
end

# ════════════════════════════════════════════════════════════════
# REGISTRY: read combinations_registry.csv directly, compile each
# unique formula string into a real (L,T,C)->Float64 function.
# No dependency on combinations_registry.jl at simulation time -- the
# CSV is the single source of truth. Run combinations_registry.jl's
# save_combinations_registry(...) separately, once, whenever the
# formula set itself changes, to regenerate that CSV.
# ════════════════════════════════════════════════════════════════
struct CombinationRow
    combination_id::Int
    campaign::String
    rate_label::String
    ratep_label::String
    rate_fn::Function
    ratep_fn::Function
end

function compile_formula(formula::AbstractString)
    # e.g. "(L+C)*T" -> a real callable (L,T,C) -> (L+C)*T
    expr = Meta.parse("(L, T, C) -> " * formula)
    return eval(expr)
end

function load_registry(campaign_filter::Symbol)
    reg_path = joinpath(OUTPUT_FOLDER, "combinations_registry.csv")
    isfile(reg_path) || error("combinations_registry.csv not found at $reg_path -- run combinations_registry.jl's save_combinations_registry(...) once first.")
    reg = CSV.read(reg_path, DataFrame)

    if campaign_filter != :all
        reg = filter(r -> r.campaign == String(campaign_filter), reg)
    end
    isempty(reg) && error("No rows in the registry match campaign=$(campaign_filter).")

    # compile each UNIQUE formula string once, cache by string -- the
    # current registry has 251 rows but only ~30 unique rate/ratep
    # formula strings (13 rate + 17 ratep, plus "1.0"), so this avoids
    # redundant eval() calls.
    cache = Dict{String, Function}()
    get_fn(formula) = get!(() -> compile_formula(formula), cache, formula)

    combos = CombinationRow[]
    for r in eachrow(reg)
        push!(combos, CombinationRow(
            r.combination_id, r.campaign, r.rate_label, r.ratep_label,
            get_fn(r.rate_formula), get_fn(r.ratep_formula)
        ))
    end
    log_msg("Loaded $(length(combos)) combinations from registry, compiled $(length(cache)) unique formulas.")
    return combos
end

# ════════════════════════════════════════════════════════════════
# MAIN SCREEN
# ════════════════════════════════════════════════════════════════
# Output columns match the baseline .dat convention directly (Case A/B,
# Clock On/Off, Temp "hi/lo") so scoring can join with no relabeling.
function run_all(combos::Vector{CombinationRow}, output_path::String)
    params_df = load_samples(N_SAMPLES)
    # Materialize as plain NamedTuples up front -- avoids any risk of
    # concurrent-read issues on the DataFrame while threads are running.
    param_rows = [NamedTuple(row) for row in eachrow(params_df)]
    n_samples  = length(param_rows)

    case_types = [:A, :B]
    n_cases  = length(case_types)
    n_conds  = length(conds)
    n_combos = length(combos)
    total_tasks = n_combos * n_cases * n_conds * n_samples

    log_msg("Running $(total_tasks) solves across $(n_combos) combinations using $(Threads.nthreads()) thread(s).")
    if Threads.nthreads() == 1
        log_msg("NOTE: Julia is running single-threaded, so this will NOT be faster.")
        log_msg("Start Julia with `julia --threads auto` (or set env var JULIA_NUM_THREADS)")
        log_msg("before launching your notebook/session, then rerun this script.")
    end

    # Flat task list, ordered exactly as the original nested loops were:
    # combo -> case -> condition -> sample. Task index t is fixed in advance,
    # so output_arrays[t] always means the same thing no matter which
    # thread computes it or in what order threads finish.
    tasks = Vector{NTuple{4,Int}}(undef, total_tasks)
    let idx = 1
        for ci in 1:n_combos, cai in 1:n_cases, coi in 1:n_conds, si in 1:n_samples
            tasks[idx] = (ci, cai, coi, si)
            idx += 1
        end
    end

    # Preallocated, index-addressed output columns. THIS is what makes the
    # write thread-safe: every thread writes only to its own task's index t
    # in each array -- no two threads ever touch the same memory location,
    # so no locks/atomics are needed for the actual data.
    out_combination_id = Vector{Int}(undef, total_tasks)
    out_sample_id       = Vector{Int}(undef, total_tasks)
    out_case            = Vector{String}(undef, total_tasks)
    out_clock           = Vector{String}(undef, total_tasks)
    out_temp            = Vector{String}(undef, total_tasks)
    out_solve_ok        = Vector{Bool}(undef, total_tasks)
    out_ktemp_used       = Vector{Float64}(undef, total_tasks)
    out_amp    = [Vector{Float64}(undef, total_tasks) for _ in 1:3]
    out_fold   = [Vector{Float64}(undef, total_tasks) for _ in 1:3]
    out_peak   = [Vector{String}(undef, total_tasks)  for _ in 1:3]
    out_width  = [Vector{Float64}(undef, total_tasks) for _ in 1:3]
    out_wphase = [Vector{Float64}(undef, total_tasks) for _ in 1:3]
    out_rate_label  = Vector{String}(undef, total_tasks)
    out_ratep_label = Vector{String}(undef, total_tasks)
    out_campaign    = Vector{String}(undef, total_tasks)
    out_error_msg   = Vector{String}(undef, total_tasks)   # records exception text, "" if none

    # Hump of the 8/28 cycle, one cell per (combination, sample, case/clock):
    #   slot 1 = cLL (Case A) clock On     slot 2 = cLL (Case A) clock Off
    #   slot 3 = LD  (Case B) clock On     slot 4 = LD  (Case B) clock Off
    # Each task writes only its own cell, so this is thread-safe like the
    # other output arrays. NaN = solve failed (or cell never written).
    hump_tab = fill(NaN, n_combos, n_samples, 4)

    # Atomic progress counter -- the only thing genuinely shared/contended
    # across threads, and atomic_add! is safe by design for exactly this.
    progress = Threads.Atomic{Int}(0)
    print_every = max(1, total_tasks ÷ 100)   # ~100 checkpoints, useful for long nohup runs
    start_time = time()

    Threads.@threads for t in 1:total_tasks
        ci, cai, coi, si = tasks[t]
        combo = combos[ci]
        case_type  = case_types[cai]
        case_label = case_type == :A ? "Case A" : "Case B"
        (cs, th, tl) = conds[coi]
        clock_label = cs > 0.5 ? "On" : "Off"
        temp_label  = "$(Int(th))x$(Int(tl))"
        row = param_rows[si]

        p = (k1=row.k1, kr=row.kr, kf=row.kf, kr0=row.kr0, kf0=row.kf0,
             wlight=row.wlight, wclock=row.wclock, Klight=row.Klight, nlight=row.nlight,
             Ktemp1=row.Ktemp1, Ktemp2=row.Ktemp2, ntemp=row.ntemp, T=PERIOD, cswitch=cs, temp_hi=th, temp_lo=tl,
             switches=init_switches(), rate_fn=combo.rate_fn, ratep_fn=combo.ratep_fn, is_ld=(case_type == :B))

        ktemp_used = case_type == :B ? row.Ktemp2 : row.Ktemp1

        u0 = [cs <= 0.5 ? 0.5 : 0.0, 1.0, tl, 1.0, 0.0]

        # FIX (2026-08-25): wrap the solve in try/catch. Previously a
        # single exception anywhere inside this loop (e.g. a DomainError
        # from a registry formula seeing an unexpected input) propagated
        # up through Threads.@threads as a TaskFailedException and killed
        # the ENTIRE run -- discarding every already-computed row, since
        # nothing is written to disk until the very end. Now a failing
        # task is just recorded as solve_ok=false / peak_type="FAILED"
        # with the exception text captured, and every other task keeps
        # running to completion. This remains useful even though the
        # current registry has no exponents (so the specific DomainError
        # that motivated it can't recur) -- it's still cheap insurance
        # against any other unexpected solver exception.
        local sol
        local ok
        local err_text = ""
        try
            sol = with_logger(SOLVE_LOGGER) do
                solve(ODEProblem(es6!, u0, (0.0, 120.0), p), Tsit5(),
                      callback=create_events(p, case_type == :B), saveat=0.5, verbose=false,
                      maxiters=5_000)
            end
            ok = SciMLBase.successful_retcode(sol) && (length(sol.t) > 0) && (sol.t[end] >= 119.0)
        catch e
            ok = false
            sol = nothing
            err_text = sprint(showerror, e)
            log_msg("WARNING: solve failed for combination_id=$(combo.combination_id) case=$(case_label) clock=$(clock_label) temp=$(temp_label) sample_id=$(Int(row.sample_id)): $(err_text)")
        end
        # each thread constructs its own fresh ODEProblem/integrator/Switches
        # instance here -- nothing mutable is shared across threads, which is
        # what makes calling solve() concurrently safe.

        out_combination_id[t] = combo.combination_id
        out_sample_id[t]      = Int(row.sample_id)
        out_case[t]            = case_label
        out_clock[t]           = clock_label
        out_temp[t]            = temp_label
        out_solve_ok[t]        = ok
        out_ktemp_used[t]      = ktemp_used
        out_rate_label[t]      = combo.rate_label
        out_ratep_label[t]     = combo.ratep_label
        out_campaign[t]        = combo.campaign
        out_error_msg[t]       = err_text

        if ok
            es6P_traj = sol[5, :]
            cm = extract_metrics(es6P_traj, sol.t)
            # hump of the 8/28 cycle: only these two conditions (clock On / Off)
            if (th, tl) == HUMP_TEMP
                slot = (cai - 1) * 2 + (cs > 0.5 ? 1 : 2)   # cai: 1 = Case A (cLL), 2 = Case B (LD)
                hump_tab[ci, si, slot] = night_hump(es6P_traj, sol.t)
            end
            for i in 1:3
                m = cm[i]
                out_amp[i][t]    = m.amplitude
                out_fold[i][t]   = m.fold_change
                out_peak[i][t]   = m.peak_type
                out_width[i][t]  = m.width_half
                out_wphase[i][t] = m.weighted_phase
            end
        else
            for i in 1:3
                out_amp[i][t]    = NaN
                out_fold[i][t]   = NaN
                out_peak[i][t]   = "FAILED"
                out_width[i][t]  = NaN
                out_wphase[i][t] = NaN
            end
        end

        p_now = Threads.atomic_add!(progress, 1) + 1
        if p_now % print_every == 0
            elapsed = time() - start_time
            rate = p_now / elapsed                      # tasks/sec
            remaining = (total_tasks - p_now) / rate      # sec
            pct = round(100 * p_now / total_tasks, digits=1)
            log_msg("progress: $(p_now)/$(total_tasks) ($(pct)%)  elapsed=$(round(elapsed/60, digits=1))min  ETA=$(round(remaining/60, digits=1))min  rate=$(round(rate, digits=1))/sec")
        end
    end

    results = DataFrame(
        combination_id = out_combination_id, sample_id = out_sample_id,
        Case = out_case, Clock = out_clock, Temp = out_temp, solve_ok = out_solve_ok, ktemp_used = out_ktemp_used,
        amplitude_1 = out_amp[1], fold_change_1 = out_fold[1], peak_type_1 = out_peak[1], width_1 = out_width[1], w_phase_1 = out_wphase[1],
        amplitude_2 = out_amp[2], fold_change_2 = out_fold[2], peak_type_2 = out_peak[2], width_2 = out_width[2], w_phase_2 = out_wphase[2],
        amplitude_3 = out_amp[3], fold_change_3 = out_fold[3], peak_type_3 = out_peak[3], width_3 = out_width[3], w_phase_3 = out_wphase[3],
        rate_label = out_rate_label, ratep_label = out_ratep_label,
        campaign = out_campaign, error_msg = out_error_msg
    )

    # Per-combination failure summary, computed after the fact from the
    # (now complete, order-preserved) output arrays -- printing this live
    # during a threaded run would just interleave garbage on stdout.
    total_failures = count(!, out_solve_ok)
    block = n_cases * n_conds * n_samples
    log_msg("--- per-combination summary ---")
    for ci in 1:n_combos
        combo = combos[ci]
        lo = (ci - 1) * block + 1
        hi = ci * block
        nfail = count(!, @view out_solve_ok[lo:hi])
        status = nfail > 0 ? "  ($(nfail) failed solves)" : ""
        log_msg("[$(ci)/$(n_combos)] combo $(combo.combination_id): rate=$(combo.rate_label) | ratep=$(combo.ratep_label)$(status)")
    end
    log_msg("Total failed solves: $(total_failures) out of $(total_tasks) (rows kept as peak_type=\"FAILED\", solve_ok=false)")

    d = dirname(output_path)
    isempty(d) || mkpath(d)
    CSV.write(output_path, results)
    log_msg("Saved -> $(output_path)  ($(nrow(results)) rows)")

    # ── hump table for the 8/28 cycle: one row per (model, parameter set),
    #    all rows kept (no ranking, no top/bottom selection)
    hump_model = Int[]
    hump_param = Int[]
    hump_cols  = [Float64[] for _ in 1:4]
    for ci in 1:n_combos, si in 1:n_samples
        push!(hump_model, combos[ci].combination_id)
        push!(hump_param, Int(param_rows[si].sample_id))
        for k in 1:4
            push!(hump_cols[k], hump_tab[ci, si, k])
        end
    end
    hump_df = DataFrame(
        model_id           = hump_model,
        param_id           = hump_param,
        hump_cLL_clock_on  = hump_cols[1],
        hump_cLL_clock_off = hump_cols[2],
        hump_LD_clock_on   = hump_cols[3],
        hump_LD_clock_off  = hump_cols[4],
    )
    hump_path = joinpath(d, HUMP_FILENAME)
    CSV.write(hump_path, hump_df)
    log_msg("Saved hump (8/28) -> $(hump_path)  ($(nrow(hump_df)) rows)")
end

# Which campaign to run: :rate_only, :ratep_only, :both, or :all (all 251 at once)
CAMPAIGN = :all

output_filenames = Dict(
    :rate_only  => "summary_rate_only.csv",
    :ratep_only => "summary_ratep_only.csv",
    :both       => "summary_both.csv",
    :all        => "combination_screen_summary_ALL.csv",
)
haskey(output_filenames, CAMPAIGN) || error("Unknown CAMPAIGN: $(CAMPAIGN)")

log_msg("Current working directory: $(pwd())")
combos = load_registry(CAMPAIGN)   # reads combinations_registry.csv directly, builds functions from the formula text
log_msg("Campaign: $(CAMPAIGN)  ($(length(combos)) combinations)")
run_all(combos, joinpath(OUTPUT_FOLDER, output_filenames[CAMPAIGN]))