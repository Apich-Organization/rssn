#pragma once

// Idiomatic C++17 RAII wrappers for RSSN's deduction contexts, automated
// proving (PolySign, predicate decisions), operator interchange checks,
// branch reasoning, and open operator/axiom registration.

#include "rssn/client.hpp"

namespace rssn {

/// Move-only RAII wrapper for `RssnContext *`.
class ProofContext {
public:
  ProofContext() : pointer_(rssn_context_new()) {
    if (pointer_ == nullptr) {
      throw Error(Status::Panic, "rssn_context_new returned null");
    }
  }

  explicit ProofContext(RssnContext *pointer) noexcept : pointer_(pointer) {}

  ~ProofContext() { release(); }

  ProofContext(const ProofContext &) = delete;
  ProofContext &operator=(const ProofContext &) = delete;

  ProofContext(ProofContext &&other) noexcept : pointer_(other.pointer_) {
    other.pointer_ = nullptr;
  }

  ProofContext &operator=(ProofContext &&other) noexcept {
    if (this != &other) {
      release();
      pointer_ = other.pointer_;
      other.pointer_ = nullptr;
    }
    return *this;
  }

  RssnContext *raw() const noexcept { return pointer_; }

  ProofContext clone() const {
    RssnContext *copy = rssn_context_clone(pointer_);
    if (copy == nullptr) {
      throw Error(Status::NullArgument, "rssn_context_clone returned null");
    }
    return ProofContext(copy);
  }

  ProofContext &assume_real(const std::string &name) {
    detail::check(rssn_context_assume_real(pointer_, detail::c_string(name)));
    return *this;
  }

  ProofContext &assume_comparison(const std::string &lhs,
                                  const std::string &rel,
                                  const std::string &rhs) {
    detail::check(rssn_context_assume_comparison(
        pointer_, detail::c_string(lhs), detail::c_string(rel),
        detail::c_string(rhs)));
    return *this;
  }

  ProofContext &assume_analytic(const std::string &kind,
                                const std::string &fn_name) {
    detail::check(rssn_context_assume_analytic(
        pointer_, detail::c_string(kind), detail::c_string(fn_name)));
    return *this;
  }

  ProofContext &assume_predicate(const std::string &pred_name,
                                 const std::string &args_json = "[]") {
    detail::check(rssn_context_assume_predicate(
        pointer_, detail::c_string(pred_name), detail::c_string(args_json)));
    return *this;
  }

  ProofContext &add_implication(const std::string &rule_name,
                                const std::string &premise_json,
                                const std::string &conclusion_json) {
    detail::check(rssn_context_add_implication(
        pointer_, detail::c_string(rule_name), detail::c_string(premise_json),
        detail::c_string(conclusion_json)));
    return *this;
  }

  ProofContext &add_commutativity_axiom(const std::string &axiom_json) {
    detail::check(rssn_context_add_commutativity_axiom(
        pointer_, detail::c_string(axiom_json)));
    return *this;
  }

  std::string prove_predicate_json(const std::string &pred_json) const {
    char *out = nullptr;
    detail::check(rssn_prove_predicate_json(
        pointer_, detail::c_string(pred_json), &out));
    return detail::take_string(out);
  }

  std::string decide_branch_json(const std::string &pred_json) const {
    char *out = nullptr;
    detail::check(
        rssn_decide_branch_json(pointer_, detail::c_string(pred_json), &out));
    return detail::take_string(out);
  }

  std::string check_interchange_json(const std::string &request_json) const {
    char *out = nullptr;
    detail::check(rssn_check_interchange_json(
        pointer_, detail::c_string(request_json), &out));
    return detail::take_string(out);
  }

private:
  void release() noexcept {
    if (pointer_ != nullptr) {
      rssn_context_free(pointer_);
      pointer_ = nullptr;
    }
  }

  RssnContext *pointer_ = nullptr;
};

inline Config &Config::with_context(const ProofContext &ctx) {
  detail::check(rssn_config_set_context(pointer_, ctx.raw()));
  return *this;
}

inline std::string prove_poly_sign_json(const std::string &request_json) {
  char *out = nullptr;
  detail::check(rssn_prove_poly_sign_json(detail::c_string(request_json), &out));
  return detail::take_string(out);
}

inline std::string analyze_integral_json(const Session &session,
                                         const Term &term,
                                         const Term &var,
                                         const Config &config) {
  char *out = nullptr;
  detail::check(rssn_analyze_integral_json(
      session.raw(), term.handle(), var.handle(), config.raw(), &out));
  return detail::take_string(out);
}

inline std::string explain_interchange_json(const Session &session,
                                            const Term &term,
                                            const ProofContext &ctx) {
  char *out = nullptr;
  detail::check(rssn_explain_interchange_json(
      session.raw(), term.handle(), ctx.raw(), &out));
  return detail::take_string(out);
}

inline void register_operator_json(const Session &session,
                                   const std::string &spec_json,
                                   std::uint32_t callback_cell_id = 0) {
  detail::check(rssn_session_register_operator_json(
      session.raw(), detail::c_string(spec_json), callback_cell_id));
}

inline void register_rewrites_json(const Session &session,
                                   const std::string &tier,
                                   const std::string &rules_json) {
  detail::check(rssn_session_register_rewrites_json(
      session.raw(), detail::c_string(tier), detail::c_string(rules_json)));
}

inline void register_commutativity_json(const Session &session,
                                        const std::string &axiom_json) {
  detail::check(rssn_session_register_commutativity_json(
      session.raw(), detail::c_string(axiom_json)));
}

} // namespace rssn
