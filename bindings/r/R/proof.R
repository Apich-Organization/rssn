# Idiomatic S3 wrappers for RSSN's deduction contexts, automated proving
# (PolySign, predicate decisions), operator interchange checks, branch
# reasoning, and open operator/axiom registration.

#' Create a scoped deduction context
#' @export
rssn_context <- function() {
    .rssn_require()
    structure(list(ptr = .Call(C_rssn_context_new)), class = "rssn_context")
}

.rssn_context_ptr <- function(ctx) {
    if (is.null(ctx)) return(NULL)
    if (!inherits(ctx, "rssn_context")) stop("expected an rssn_context")
    ctx$ptr
}

#' @export
print.rssn_context <- function(x, ...) {
    cat("<rssn context>\n")
    invisible(x)
}

#' @export
close.rssn_context <- function(con, ...) {
    if (inherits(con, "rssn_context") && !is.null(con$ptr)) {
        .Call(C_rssn_context_free, con$ptr)
        con$ptr <- NULL
    }
    invisible(NULL)
}

#' @export
ctx_assume_real <- function(ctx, name) {
    .Call(C_rssn_context_assume_real, .rssn_context_ptr(ctx), as.character(name))
    invisible(ctx)
}

#' @export
ctx_assume_comparison <- function(ctx, lhs, rel, rhs) {
    .Call(C_rssn_context_assume_comparison, .rssn_context_ptr(ctx),
          as.character(lhs), as.character(rel), as.character(rhs))
    invisible(ctx)
}

#' @export
ctx_assume_analytic <- function(ctx, kind, fn_name) {
    .Call(C_rssn_context_assume_analytic, .rssn_context_ptr(ctx),
          as.character(kind), as.character(fn_name))
    invisible(ctx)
}

#' @export
ctx_assume_predicate <- function(ctx, name, args = character(0)) {
    .Call(C_rssn_context_assume_predicate, .rssn_context_ptr(ctx),
          as.character(name), json_encode(as.list(as.character(args))))
    invisible(ctx)
}

#' @export
ctx_add_implication <- function(ctx, rule_name, premise, conclusion) {
    .Call(C_rssn_context_add_implication, .rssn_context_ptr(ctx),
          as.character(rule_name), json_encode(premise), json_encode(conclusion))
    invisible(ctx)
}

#' @export
ctx_add_commutativity_axiom <- function(ctx, name, outer_op, inner_op, required_predicates = list()) {
    payload <- list(
        name = as.character(name),
        outer_op = as.character(outer_op),
        inner_op = as.character(inner_op),
        required_predicates = required_predicates
    )
    .Call(C_rssn_context_add_commutativity_axiom, .rssn_context_ptr(ctx), json_encode(payload))
    invisible(ctx)
}

#' @export
cfg_context <- function(config, ctx) {
    .Call(C_rssn_config_set_context, config_ptr(config), .rssn_context_ptr(ctx))
    invisible(config)
}

#' @export
with_context <- function(ctx, code) {
    on.exit(close(ctx), add = TRUE)
    eval(substitute(code), envir = parent.frame())
}

#' @export
rssn_prove_poly_sign <- function(terms, num_vars, relation = ">", assumptions = list()) {
    payload <- list(
        terms = terms,
        num_vars = as.integer(num_vars),
        relation = as.character(relation),
        assumptions = assumptions
    )
    json_decode(.Call(C_rssn_prove_poly_sign_json, json_encode(payload)))
}

#' @export
rssn_prove_predicate <- function(ctx, predicate) {
    json_decode(.Call(C_rssn_prove_predicate_json, .rssn_context_ptr(ctx), json_encode(predicate)))
}

#' @export
rssn_decide_branch <- function(ctx, predicate) {
    json_decode(.Call(C_rssn_decide_branch_json, .rssn_context_ptr(ctx), json_encode(predicate)))$decision
}

#' @export
rssn_check_interchange <- function(ctx, request) {
    json_decode(.Call(C_rssn_check_interchange_json, .rssn_context_ptr(ctx), json_encode(request)))
}

#' @export
rssn_analyze_integral <- function(term, var, config = NULL, session = default_session()) {
    json_decode(.Call(C_rssn_analyze_integral_json, session_ptr(session),
                      .rssn_handle(term, session), .rssn_handle(var, session), .rssn_config_ptr(config)))
}

#' @export
rssn_explain_interchange <- function(term, ctx = NULL, session = default_session()) {
    json_decode(.Call(C_rssn_explain_interchange_json, session_ptr(session),
                      .rssn_handle(term, session), .rssn_context_ptr(ctx)))
}

#' @export
rssn_register_operator <- function(spec, callback = NULL, signature = NULL, session = default_session()) {
    cb_cell <- 0L
    if (!is.null(callback)) {
        if (is.null(signature)) {
            arity <- if (!is.null(spec$arity)) as.integer(spec$arity) else 1L
            signature <- list(params = as.list(rep("float", arity)), ret = "float")
        }
        cb <- rssn_callback(callback, session = session, signature = signature)
        # Registration borrows the callback cell until the session closes.
        # Release both the cell and the R closure if registration fails.
        registered <- FALSE
        on.exit(if (!registered) close(cb), add = TRUE)
        cb_cell <- as.integer(callback_cell(cb))
    }
    .Call(C_rssn_session_register_operator_json, session_ptr(session), json_encode(spec), cb_cell)
    if (!is.null(callback)) {
        session$operator_callbacks <- c(session$operator_callbacks, list(cb))
        registered <- TRUE
    }
    invisible(session)
}

#' @export
rssn_register_rewrites <- function(rules, tier = "normalize", session = default_session()) {
    .Call(C_rssn_session_register_rewrites_json, session_ptr(session),
          as.character(tier), json_encode(as.list(as.character(rules))))
    invisible(session)
}

#' @export
rssn_register_commutativity <- function(name, outer_op, inner_op, required_predicates = list(), session = default_session()) {
    payload <- list(
        name = as.character(name),
        outer_op = as.character(outer_op),
        inner_op = as.character(inner_op),
        required_predicates = required_predicates
    )
    .Call(C_rssn_session_register_commutativity_json, session_ptr(session), json_encode(payload))
    invisible(session)
}
