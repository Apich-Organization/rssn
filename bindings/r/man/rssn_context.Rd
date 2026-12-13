\name{rssn_context}
\alias{rssn_context}
\alias{print.rssn_context}
\alias{close.rssn_context}
\alias{ctx_assume_real}
\alias{ctx_assume_comparison}
\alias{ctx_assume_analytic}
\alias{ctx_assume_predicate}
\alias{ctx_add_implication}
\alias{ctx_add_commutativity_axiom}
\alias{cfg_context}
\alias{with_context}
\alias{rssn_prove_poly_sign}
\alias{rssn_prove_predicate}
\alias{rssn_decide_branch}
\alias{rssn_check_interchange}
\alias{rssn_analyze_integral}
\alias{rssn_explain_interchange}
\title{Deduction contexts, proof queries and operator interchange}
\description{
Record hypotheses, derive predicates, decide branch conditions and inspect
the evidence for interchanging operators. A context is local to the caller.
}
\usage{
rssn_context()
\method{print}{rssn_context}(x, ...)
\method{close}{rssn_context}(con, ...)
ctx_assume_real(ctx, name)
ctx_assume_comparison(ctx, lhs, rel, rhs)
ctx_assume_analytic(ctx, kind, fn_name)
ctx_assume_predicate(ctx, name, args = character(0))
ctx_add_implication(ctx, rule_name, premise, conclusion)
ctx_add_commutativity_axiom(ctx, name, outer_op, inner_op,
                            required_predicates = list())
cfg_context(config, ctx)
with_context(ctx, code)
rssn_prove_poly_sign(terms, num_vars, relation = ">", assumptions = list())
rssn_prove_predicate(ctx, predicate)
rssn_decide_branch(ctx, predicate)
rssn_check_interchange(ctx, request)
rssn_analyze_integral(term, var, config = NULL, session = default_session())
rssn_explain_interchange(term, ctx = NULL, session = default_session())
}
\arguments{
\item{ctx, x, con}{A live deduction context. Queries accept \code{NULL}
for an empty context.}
\item{...}{Ignored.}
\item{name, rule_name, fn_name}{Symbol, predicate, axiom, rule or function name.}
\item{lhs, rhs}{Symbol names or rational constants written as strings.}
\item{rel, relation}{One of \code{==}, \code{!=}, \code{<}, \code{<=},
\code{>} or \code{>=}. Polynomial relations compare the polynomial to zero.}
\item{kind}{An analytic property such as \code{"continuous"}, \code{"c1"},
\code{"measurable"}, \code{"nonnegative"} or \code{"absolutely_integrable"}.}
\item{args}{Character vector of arguments to a custom predicate.}
\item{premise, conclusion, predicate}{Named list with a \code{kind}.
Comparisons use \code{lhs}, \code{rel} and \code{rhs}. Analytic properties
use \code{name}. Custom predicates use \code{kind = "custom"}, a \code{name}
and a list of strings in \code{args}.}
\item{outer_op, inner_op}{Names of the nested operators.}
\item{required_predicates}{List of predicates required for the exchange.}
\item{config}{An \code{rssn_config}. Integral analysis can use the default
configuration by passing \code{NULL}.}
\item{code}{Expression evaluated in the calling environment.}
\item{terms}{List of monomials. Each contains \code{exponents}, a list of
zero-based variable index and exponent pairs. Integer \code{num} and
nonzero \code{den} give the rational coefficient and each defaults to one.}
\item{num_vars}{Number of polynomial variables.}
\item{assumptions}{List of additional polynomial constraints, each with
\code{terms} and \code{relation}.}
\item{request}{Named list with \code{kind} set to \code{"schwarz"},
\code{"dct"}, \code{"mct"}, \code{"improper_leibniz"} or \code{"custom"}
and the corresponding hypotheses. For Schwarz symmetry provide
\code{"function"}, \code{var_a} and \code{var_b}.}
\item{term, var}{Expression and integration variable as terms in the same session.}
\item{session}{The session that owns the terms.}
}
\details{
\code{cfg_context} copies the current hypotheses into the configuration.
Call it again to copy further changes. \code{with_context} closes the
supplied context even when evaluation raises an error. It does not install
the context globally. Otherwise call \code{close} when finished.
}
\value{
\code{rssn_context} creates a context. Mutators return the affected object
invisibly. \code{with_context} returns the value of \code{code}.
Predicate results carry a \code{status} and optional certificate. Branch
queries return \code{"ProvenTrue"}, \code{"ProvenFalse"} or \code{"Undecided"}.
Polynomial and interchange checks return lists with \code{proven} or
\code{verified} and supporting evidence. Analysis and explanation return
decoded reports. A failed proof alone does not establish a negation.
}
\examples{
ctx <- rssn_context()
with_context(ctx, {
    ctx_assume_comparison(ctx, "x", ">", "0")
    goal <- list(kind = "comparison", lhs = "x", rel = ">", rhs = "0")
    rssn_prove_predicate(ctx, goal)$status
})
square <- list(exponents = list(c(0L, 2L)))
rssn_prove_poly_sign(list(square), 1L, ">=")$proven
}
\seealso{\code{\link{rssn_config}}, \code{\link{rssn_register_operator}}}
