#include <R_ext/Rdynload.h>
#include <metamats/common.h>
#include <metamats/models-growth.h>
#include <metamats/models-dissemination.h>
#include <metamats/FunctionSpec.h>

// [[Rcpp::export]]
SEXP register_model_functions() {
  // Gompertz growth (alpha, beta parametrization)
  R_RegisterCCallable("metamatsindiv", "growth_gompertz_alpha_beta", (DL_FUNC) metamats::growth_gompertz_alpha_beta);
  R_RegisterCCallable("metamatsindiv", "time_gompertz_alpha_beta", (DL_FUNC) metamats::time_gompertz_alpha_beta);

  // Gompertz growth (alpha, K parametrization)
  R_RegisterCCallable("metamatsindiv", "growth_gompertz_alpha_K", (DL_FUNC) metamats::growth_gompertz_alpha_K);
  R_RegisterCCallable("metamatsindiv", "time_gompertz_alpha_K", (DL_FUNC) metamats::time_gompertz_alpha_K);

  // Gompertz with dormancy
  R_RegisterCCallable("metamatsindiv", "growth_gompertz_dormancy_alpha_K_tau", (DL_FUNC) metamats::growth_gompertz_dormancy_alpha_K_tau);
  R_RegisterCCallable("metamatsindiv", "time_gompertz_dormancy_alpha_K_tau", (DL_FUNC) metamats::time_gompertz_dormancy_alpha_K_tau);

  // Gompertz with resection
  R_RegisterCCallable("metamatsindiv", "growth_gompertz_alpha_K_resection", (DL_FUNC) metamats::growth_gompertz_alpha_K_resection);
  R_RegisterCCallable("metamatsindiv", "time_gompertz_alpha_K_resection", (DL_FUNC) metamats::time_gompertz_alpha_K_resection);

  // Gompertz with partial resection
  R_RegisterCCallable("metamatsindiv", "growth_gompertz_alpha_K_partial_resection", (DL_FUNC) metamats::growth_gompertz_alpha_K_partial_resection);
  R_RegisterCCallable("metamatsindiv", "time_gompertz_alpha_K_partial_resection", (DL_FUNC) metamats::time_gompertz_alpha_K_partial_resection);

  // Gompertz with a pause of growth between two clinical times
  R_RegisterCCallable("metamatsindiv", "growth_gompertz_alpha_K_pause", (DL_FUNC) metamats::growth_gompertz_alpha_K_pause);
  R_RegisterCCallable("metamatsindiv", "time_gompertz_alpha_K_pause", (DL_FUNC) metamats::time_gompertz_alpha_K_pause);

  // Dissemination functions
  R_RegisterCCallable("metamatsindiv", "diss_proportional", (DL_FUNC) metamats::diss_proportional);
  R_RegisterCCallable("metamatsindiv", "diss_gamma", (DL_FUNC) metamats::diss_gamma);

  return R_NilValue;
}

// [[Rcpp::export(name="cpp_check_exported_function")]]
bool check_exported_function(std::string f_name, std::string pkg) {
  DL_FUNC func = R_GetCCallable(metamats::canonical_package(pkg).c_str(), f_name.c_str());
  return func != NULL;
}
