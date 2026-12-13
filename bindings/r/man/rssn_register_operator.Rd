\name{rssn_register_operator}
\alias{rssn_register_operator}
\alias{rssn_register_rewrites}
\alias{rssn_register_commutativity}
\title{Extend an rssn session}
\description{
Register a symbolic operator, rewrite rules or a conditional interchange
axiom in one session.
}
\usage{
rssn_register_operator(spec, callback = NULL, signature = NULL,
                       session = default_session())
rssn_register_rewrites(rules, tier = "normalize", session = default_session())
rssn_register_commutativity(name, outer_op, inner_op,
                            required_predicates = list(), session = default_session())
}
\arguments{
\item{spec}{Named list containing the operator \code{name}. Set \code{arity}
for a fixed argument count. Omit it for a variadic operator. Optional fields include \code{doc}, \code{flags} and
\code{rewrites}. Use lists for arrays, including one-element arrays.}
\item{callback}{Optional R function to implement numeric evaluation. The session
keeps its callback alive until \code{close(session)}.}
\item{signature}{A callback type accepted by \code{\link{rssn_callback}}.
The default takes one float per fixed argument and returns a float.
For variable arity supply the signature explicitly.}
\item{rules}{Character vector of rules in the form \code{name: lhs => rhs}.}
\item{tier}{Rewrite phase, one of \code{"normalize"}, \code{"reduce"}
or \code{"explore"}.}
\item{name}{A unique axiom name.}
\item{outer_op, inner_op}{Names of the nested operators to exchange.}
\item{required_predicates}{List of predicates as in \code{\link{rssn_context}}.
An empty list requires no additional hypotheses.}
\item{session}{The session receiving the extension. Close it after use.}
}
\value{The modified session, invisibly.}
\examples{
s <- rssn_session()
rssn_register_operator(list(name = "my_unary", arity = 1L), session = s)
close(s)
}
\seealso{\code{\link{rssn_session}}, \code{\link{rssn_context}}}
