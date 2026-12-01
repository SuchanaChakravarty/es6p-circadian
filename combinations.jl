using DataFrames, CSV

# ════════════════════════════════════════════════════════════════
# COMBINATIONS REGISTRY (kinase always requires light)
# ════════════════════════════════════════════════════════════════
# The model builds bounded, ALREADY-SIGNED terms directly from activatory
# Hill curves (light_hill, temp_hill in [0,1)), e.g.:
#     kinase_light = wlight * light_hill              (rises w/ light)
#     kinase_temp  = 1 - temp_hill                     (falls w/ temp)
#     kinase_clock = wclock * (1 - Iclock)              (falls w/ clock)
#     phos_light   = wlight * (1 - light_hill)          (falls w/ light)
#     phos_temp    = temp_hill                          (rises w/ temp)
#     phos_clock   = wclock * Iclock                    (rises w/ clock)
#
# All of these terms are bounded and non-negative, so there is no
# zero-crossing risk -- 1/x forms are DISALLOWED. Only + and * are
# allowed between terms (no other operators, no powers != 1).
#
# Biological direction rules (fixed, not swept -- these are asserted by
# construction upstream, not by the registry itself; see the wiring
# function `compute_rate_and_ratep` used elsewhere):
#   KINASE  (rate):    L = light  -> ACTIVATES
#                       T = temp   -> INHIBITS
#                       C = clock  -> INHIBITS  (mirrors temp)
#   PHOSPHATASE (rate_p): L = light -> INHIBITS
#                          T = temp  -> ACTIVATES
#                          C = clock -> ACTIVATES (mirrors temp)
#
# PRESENCE RULES:
#   KINASE:      light is MANDATORY, always -- no exceptions, no
#                fixed-at-1.0 kinase form exists anywhere in this
#                registry. temp, clock are each optional.
#                -> non-empty subsets of {T,C} unioned with {L}
#                -> {L}, {L,T}, {L,C}, {L,T,C}            = 4 patterns
#                -> forms per pattern: 1, 2, 2, 8          = 13 forms
#   PHOSPHATASE: light, temp, clock are ALL independently optional.
#                -> any non-empty subset of {L,T,C}
#                -> {L},{T},{C}, {L,T},{L,C},{T,C}, {L,T,C} = 7 patterns
#                -> forms per pattern: 1,1,1, 2,2,2, 8       = 17 forms
#
# Each form has a stable integer id -- "rate form 4" or "ratep form 11"
# always means the same formula, run to run, campaign to campaign.
# RATE ids and RATEP ids are two SEPARATE 1-based id spaces (they are
# looked up in different lists), so e.g. rate_id=5 and ratep_id=5 are
# unrelated formulas -- do not assume they match.

struct FormSpec
    id::Int
    label::String
    formula::String
    f::Function   # (L, T, C) -> Float64
end

# ───────────────────────── RATE (kinase) — 13 forms ─────────────────────
# L=kinase_light (mandatory, activates), T=kinase_temp (optional, inhibits),
# C=kinase_clock (optional, inhibits)
RATE_FORMS = FormSpec[
    FormSpec(1,  "L_only",              "L",           (L,T,C) -> L),
    FormSpec(2,  "add_LT",              "L+T",         (L,T,C) -> L+T),
    FormSpec(3,  "mult_LT",             "L*T",         (L,T,C) -> L*T),
    FormSpec(4,  "add_LC",              "L+C",         (L,T,C) -> L+C),
    FormSpec(5,  "mult_LC",             "L*C",         (L,T,C) -> L*C),
    FormSpec(6,  "add_LTC",             "L+T+C",       (L,T,C) -> L+T+C),
    FormSpec(7,  "mult_LTC",            "L*T*C",       (L,T,C) -> L*T*C),
    FormSpec(8,  "mixed_LTplus_x_C",    "(L+T)*C",     (L,T,C) -> (L+T)*C),
    FormSpec(9,  "mixed_LCplus_x_T",    "(L+C)*T",     (L,T,C) -> (L+C)*T),
    FormSpec(10, "mixed_TCplus_x_L",    "(T+C)*L",     (L,T,C) -> (T+C)*L),
    FormSpec(11, "mixed_LTmult_plusC",  "(L*T)+C",     (L,T,C) -> (L*T)+C),
    FormSpec(12, "mixed_LCmult_plusT",  "(L*C)+T",     (L,T,C) -> (L*C)+T),
    FormSpec(13, "mixed_TCmult_plusL",  "(T*C)+L",     (L,T,C) -> (T*C)+L),
]

# ─────────────────────── RATE_P (phosphatase) — 17 forms ────────────────
# L=phos_light (optional, inhibits), T=phos_temp (optional, activates),
# C=phos_clock (optional, activates).
RATEP_FORMS = FormSpec[
    # -- singles --
    FormSpec(1,  "L_only",              "L",           (L,T,C) -> L),
    FormSpec(2,  "T_only",              "T",           (L,T,C) -> T),
    FormSpec(3,  "C_only",              "C",           (L,T,C) -> C),
    # -- pairs --
    FormSpec(4,  "add_LT",              "L+T",         (L,T,C) -> L+T),
    FormSpec(5,  "mult_LT",             "L*T",         (L,T,C) -> L*T),
    FormSpec(6,  "add_LC",              "L+C",         (L,T,C) -> L+C),
    FormSpec(7,  "mult_LC",             "L*C",         (L,T,C) -> L*C),
    FormSpec(8,  "add_TC",              "T+C",         (L,T,C) -> T+C),
    FormSpec(9,  "mult_TC",             "T*C",         (L,T,C) -> T*C),
    # -- triple (all three present) --
    FormSpec(10, "add_LTC",             "L+T+C",       (L,T,C) -> L+T+C),
    FormSpec(11, "mult_LTC",            "L*T*C",       (L,T,C) -> L*T*C),
    FormSpec(12, "mixed_LTplus_x_C",    "(L+T)*C",     (L,T,C) -> (L+T)*C),
    FormSpec(13, "mixed_LCplus_x_T",    "(L+C)*T",     (L,T,C) -> (L+C)*T),
    FormSpec(14, "mixed_TCplus_x_L",    "(T+C)*L",     (L,T,C) -> (T+C)*L),
    FormSpec(15, "mixed_LTmult_plusC",  "(L*T)+C",     (L,T,C) -> (L*T)+C),
    FormSpec(16, "mixed_LCmult_plusT",  "(L*C)+T",     (L,T,C) -> (L*C)+T),
    FormSpec(17, "mixed_TCmult_plusL",  "(T*C)+L",     (L,T,C) -> (T*C)+L),
]

struct Combination
    combination_id::Int    # GLOBALLY unique across all campaigns
    campaign::String        # "rate_only", "both", or "benchmark"
    rate_id::Int
    ratep_id::Int
    rate_label::String
    ratep_label::String
    rate_formula::String
    ratep_formula::String
end

# ════════════════════════════════════════════════════════════════
# THREE CAMPAIGNS, ONE GLOBAL ID SPACE
# ════════════════════════════════════════════════════════════════
# "rate_only"   = kinase varies (13, always has L), phosphatase fixed at
#                 literal 1.0
# "both"        = full 13 x 17 cross. The one pairing rate = L+T, rate_p = (L+C)*T
#                 (the current es6! model) is placed LAST (id 234) instead of
#                 at its natural grid position, so the grid loop skips it and
#                 it is never double-counted. It uses the standard form labels
#                 (add_LT / mixed_LCplus_x_T) like every other row.
# "benchmark"   = single reference combination, rate = L, rate_p = (L+C)*T.
#                 It sits inside the grid at its natural position (id 26)
#                 and is labeled campaign "benchmark" instead of "both".
# IDs are assigned once, in this fixed order, and never overlap:
#   1..13      -> rate_only
#   14..233    -> both/benchmark (13*17 - 1 = 220 rows; id 26 is the "benchmark" row)
#   234        -> both           (rate L+T, rate_p (L+C)*T)
# "combo 87" therefore always means exactly one thing, in one file.
#
# TOTAL: 13 + 220 + 1 = 234 combinations.

FIXED_ONE = FormSpec(0, "fixed_one", "1.0", (L,T,C) -> 1.0)

# Benchmark reference forms (taken straight from the form lists):
#   rate   = L          (RATE form 1,   "L_only")
#   rate_p = (L+C)*T    (RATEP form 13, "mixed_LCplus_x_T")
BENCHMARK_RATE  = RATE_FORMS[1]
BENCHMARK_RATEP = RATEP_FORMS[13]

# Final row (id 234) -- exactly reproduces the current es6! model:
#   rate   = kinase_light + kinase_temp                = L+T      (RATE form 2,   "add_LT")
#   rate_p = (phos_light + phos_clock) * phos_temp      = (L+C)*T  (RATEP form 13, "mixed_LCplus_x_T")
LAST_RATE  = RATE_FORMS[2]
LAST_RATEP = RATEP_FORMS[13]

function get_rate_form(id::Int)
    # id == 0 (fixed kinase at 1.0) intentionally has no valid lookup here
    # any more -- kinase must always come from RATE_FORMS (always has L).
    id == 0 && error("rate_id = 0 (kinase fixed at 1.0) is no longer valid: kinase must always include light.")
    return RATE_FORMS[id]
end

function get_ratep_form(id::Int)
    id == 0 && return FIXED_ONE
    return RATEP_FORMS[id]
end

function build_rate_only_combinations(start_id::Int)
    combos = Combination[]
    for (i, rv) in enumerate(RATE_FORMS)
        push!(combos, Combination(start_id + i - 1, "rate_only", rv.id, 0, rv.label, FIXED_ONE.label, rv.formula, FIXED_ONE.formula))
    end
    return combos
end

function build_both_combinations(start_id::Int)
    combos = Combination[]
    offset = 0
    for rv in RATE_FORMS, pv in RATEP_FORMS
        # Skip the pairing that is placed last (id 234) -- it is represented
        # ONLY by that row, so it is never counted twice.
        if rv.formula == LAST_RATE.formula && pv.formula == LAST_RATEP.formula
            continue
        end
        # The benchmark pairing stays at its natural grid position (id 26),
        # just labeled with campaign "benchmark" instead of "both".
        is_benchmark = rv.formula == BENCHMARK_RATE.formula && pv.formula == BENCHMARK_RATEP.formula
        campaign = is_benchmark ? "benchmark" : "both"
        push!(combos, Combination(start_id + offset, campaign, rv.id, pv.id, rv.label, pv.label, rv.formula, pv.formula))
        offset += 1
    end
    return combos
end

function build_last_combination(id::Int)
    return Combination(id, "both", LAST_RATE.id, LAST_RATEP.id, LAST_RATE.label, LAST_RATEP.label, LAST_RATE.formula, LAST_RATEP.formula)
end

RATE_ONLY_COMBINATIONS = build_rate_only_combinations(1)                                    # ids 1..13
COMBINATIONS           = build_both_combinations(length(RATE_FORMS) + 1)                    # ids 14..233 (220 rows; id 26 = benchmark)
LAST_COMBINATION       = build_last_combination(length(RATE_FORMS) + length(COMBINATIONS) + 1) # id 234

ALL_COMBINATIONS = vcat(RATE_ONLY_COMBINATIONS, COMBINATIONS, [LAST_COMBINATION])  # 234 rows, one list

# Sanity checks:
#  (1) no (rate_formula, ratep_formula) pair should ever appear twice
#      across the "both" and "benchmark" campaigns.
#  (2) no kinase (rate) formula anywhere in the registry is ever "1.0" --
#      i.e. kinase always includes L, in every campaign, no exceptions.
let seen = Set{Tuple{String,String}}()
    for c in ALL_COMBINATIONS
        if c.campaign in ("both", "benchmark")
            key = (c.rate_formula, c.ratep_formula)
            if key in seen
                error("Duplicate combination detected: $(key) (id $(c.combination_id))")
            end
            push!(seen, key)
        end
        if c.rate_formula == "1.0"
            error("Kinase fixed at 1.0 found in combination_id $(c.combination_id) -- kinase must always include light.")
        end
    end
end

function save_registry_csv(combos::Vector{Combination}, path::String)
    d = dirname(path)
    isempty(d) || mkpath(d)
    df = DataFrame(
        combination_id = [c.combination_id for c in combos],
        campaign       = [c.campaign for c in combos],
        rate_id        = [c.rate_id for c in combos],
        ratep_id       = [c.ratep_id for c in combos],
        rate_label     = [c.rate_label for c in combos],
        ratep_label    = [c.ratep_label for c in combos],
        rate_formula   = [c.rate_formula for c in combos],
        ratep_formula  = [c.ratep_formula for c in combos],
    )
    CSV.write(path, df)
    println("Saved $(length(combos)) combinations -> $path")
end

function save_combinations_registry(path::String)
    save_registry_csv(ALL_COMBINATIONS, path)
end