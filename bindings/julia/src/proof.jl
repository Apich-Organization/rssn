"""
Idiomatic Julia wrappers for RSSN's deduction contexts, automated proving
(`PolySign`, predicate decisions), operator interchange checks, branch
reasoning, and open operator/axiom registration.
"""

mutable struct ProofContext
    ptr::Ptr{Cvoid}

    function ProofContext(ptr::Ptr{Cvoid})
        ptr == C_NULL && error("rssn_context_new returned null: $(last_error())")
        ctx = new(ptr)
        finalizer(close, ctx)
        return ctx
    end
end

ProofContext() = ProofContext(context_new())

function Base.close(ctx::ProofContext)
    if ctx.ptr != C_NULL
        context_free(ctx.ptr)
        ctx.ptr = C_NULL
    end
    return nothing
end

Base.isopen(ctx::ProofContext) = ctx.ptr != C_NULL

function Base.copy(ctx::ProofContext)
    ptr = context_clone(ctx.ptr)
    ptr == C_NULL && error("rssn_context_clone returned null")
    return ProofContext(ptr)
end

function assuming(f::Function)
    ctx = ProofContext()
    try
        return f(ctx)
    finally
        close(ctx)
    end
end

function assume_real!(ctx::ProofContext, name::AbstractString)
    _check(context_assume_real(ctx.ptr, name))
    return ctx
end

function assume_comparison!(ctx::ProofContext, lhs::AbstractString, rel::AbstractString, rhs)
    _check(context_assume_comparison(ctx.ptr, lhs, rel, string(rhs)))
    return ctx
end

function assume_analytic!(ctx::ProofContext, kind::AbstractString, fn_name::AbstractString)
    _check(context_assume_analytic(ctx.ptr, kind, fn_name))
    return ctx
end

function assume_predicate!(ctx::ProofContext, pred_name::AbstractString, args::AbstractString...)
    _check(context_assume_predicate(ctx.ptr, pred_name, json_encode(collect(args))))
    return ctx
end

function add_implication!(ctx::ProofContext, rule_name::AbstractString,
                          premise::AbstractDict, conclusion::AbstractDict)
    _check(context_add_implication(
        ctx.ptr, rule_name, json_encode(premise), json_encode(conclusion)
    ))
    return ctx
end

function add_commutativity_axiom!(ctx::ProofContext, name::AbstractString,
                                  outer_op::AbstractString, inner_op::AbstractString;
                                  required_predicates = Any[])
    payload = Dict(
        "name" => name,
        "outer_op" => outer_op,
        "inner_op" => inner_op,
        "required_predicates" => collect(required_predicates),
    )
    _check(context_add_commutativity_axiom(ctx.ptr, json_encode(payload)))
    return ctx
end

function with_context!(config::Config, ctx::ProofContext)
    _check(config_set_context(config.ptr, ctx.ptr))
    return config
end

function prove_poly_sign(terms, num_vars::Integer, relation::AbstractString = ">";
                         assumptions = Any[])
    payload = Dict(
        "terms" => collect(terms),
        "num_vars" => Int(num_vars),
        "relation" => relation,
        "assumptions" => collect(assumptions),
    )
    out = Ref{Ptr{UInt8}}(C_NULL)
    _check(prove_poly_sign_json(json_encode(payload), out))
    return json_decode(take_string(out[]))
end

function prove_predicate(ctx::ProofContext, predicate::AbstractDict)
    out = Ref{Ptr{UInt8}}(C_NULL)
    _check(prove_predicate_json(ctx.ptr, json_encode(predicate), out))
    return json_decode(take_string(out[]))
end

function decide_branch(ctx::ProofContext, predicate::AbstractDict)
    out = Ref{Ptr{UInt8}}(C_NULL)
    _check(decide_branch_json(ctx.ptr, json_encode(predicate), out))
    return json_decode(take_string(out[]))["decision"]
end

function check_interchange(ctx::ProofContext, kind::AbstractString; kwargs...)
    payload = Dict{String, Any}("kind" => kind)
    for (k, v) in kwargs
        payload[string(k)] = v
    end
    out = Ref{Ptr{UInt8}}(C_NULL)
    _check(check_interchange_json(ctx.ptr, json_encode(payload), out))
    return json_decode(take_string(out[]))
end

function analyze_integral(session::Session, t::Term, v::Term, config::Union{Config, Nothing} = nothing)
    out = Ref{Ptr{UInt8}}(C_NULL)
    cfg_ptr = config === nothing ? C_NULL : config.ptr
    _check(analyze_integral_json(session.ptr, t.handle, v.handle, cfg_ptr, out))
    return json_decode(take_string(out[]))
end

function explain_interchange(session::Session, t::Term, ctx::Union{ProofContext, Nothing} = nothing)
    out = Ref{Ptr{UInt8}}(C_NULL)
    ctx_ptr = ctx === nothing ? C_NULL : ctx.ptr
    _check(explain_interchange_json(session.ptr, t.handle, ctx_ptr, out))
    return json_decode(take_string(out[]))
end

function register_operator!(session::Session, name::AbstractString;
                            arity::Union{Int, Nothing} = nothing,
                            flags::Vector{String} = String[],
                            on_reals_facts::UInt8 = UInt8(0),
                            always_facts::UInt8 = UInt8(0),
                            doc::Union{String, Nothing} = nothing,
                            rewrites::Vector{String} = String[],
                            callback::Union{Function, Nothing} = nothing,
                            signature::Union{AbstractDict, Nothing} = nothing)
    payload = Dict{String, Any}(
        "name" => name,
        "flags" => flags,
        "on_reals_facts" => Int(on_reals_facts),
        "always_facts" => Int(always_facts),
        "rewrites" => rewrites,
    )
    arity !== nothing && (payload["arity"] = arity)
    doc !== nothing && (payload["doc"] = doc)
    cb_cell = UInt32(0)
    if callback !== nothing
        sig = signature === nothing ? Dict("params" => fill("float", something(arity, 1)), "ret" => "float") : signature
        cb = Callback(session, callback; signature = sig)
        cb_cell = cb.cell
    end
    _check(session_register_operator_json(session.ptr, json_encode(payload), cb_cell))
    return session
end

function register_rewrites!(session::Session, rules::AbstractVector{<:AbstractString};
                            tier::AbstractString = "normalize")
    _check(session_register_rewrites_json(session.ptr, tier, json_encode(collect(rules))))
    return session
end

function register_commutativity!(session::Session, name::AbstractString,
                                 outer_op::AbstractString, inner_op::AbstractString;
                                 required_predicates = Any[])
    payload = Dict(
        "name" => name,
        "outer_op" => outer_op,
        "inner_op" => inner_op,
        "required_predicates" => collect(required_predicates),
    )
    _check(session_register_commutativity_json(session.ptr, json_encode(payload)))
    return session
end
