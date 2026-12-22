// [[Rcpp::depends(RcppArmadillo, BH)]]
#include <metamats/MetamatsModel.h>
#include <metamats/GompertzPowerLawModel.h>   // For make_metamats_model factory
#include <metamats/FunctionSpec.h>
#include <chrono>

// Default `create` paths use the factory so R-side callers (MetamatsBackend)
// transparently pick up the Gompertz × power-law closed form when the
// function symbols match. A parallel `_base` family bypasses the factory
// and is reserved for validation / benchmarking against the Simpson path.

// [[Rcpp::export(name="cpp_MetamatsModel_create")]]
SEXP MetamatsModel_create(
    std::string pt_growth_symbol,
    std::string pt_growth_package,
    bool pt_growth_is_c,
    std::string pt_time_symbol,
    std::string pt_time_package,
    bool pt_time_is_c,
    std::string meta_growth_symbol,
    std::string meta_growth_package,
    bool meta_growth_is_c,
    std::string meta_time_symbol,
    std::string meta_time_package,
    bool meta_time_is_c,
    std::string diss_symbol,
    std::string diss_package,
    bool diss_is_c,
    arma::vec params,
    arma::uvec pt_idx,
    arma::uvec meta_idx,
    arma::uvec diss_idx,
    double v_diag,
    double panel_width,
    double t_max
) {
    auto model = metamats::make_metamats_model(
        pt_growth_symbol, pt_growth_package, pt_growth_is_c,
        pt_time_symbol, pt_time_package, pt_time_is_c,
        meta_growth_symbol, meta_growth_package, meta_growth_is_c,
        meta_time_symbol, meta_time_package, meta_time_is_c,
        diss_symbol, diss_package, diss_is_c,
        params, pt_idx, meta_idx, diss_idx,
        v_diag, panel_width, t_max
    );
    Rcpp::XPtr<metamats::MetamatsModel> ptr(model.release(), true);
    return ptr;
}

// XPtr-based create: reuses FunctionImpl objects already resolved on the R
// side instead of re-resolving symbol/package strings. This is required for
// growth functions composed via with_resection()/with_dormancy(), which are
// backed by a runtime-built ResectionFunctionImpl/DormancyFunctionImpl with
// no registered C symbol to look up by name. The *_symbol/*_package/*_is_c
// arguments for pt_growth and diss are still used (only) to decide whether
// the closed-form GompertzPowerLawModel applies.
// [[Rcpp::export(name="cpp_MetamatsModel_create_xptr")]]
SEXP MetamatsModel_create_xptr(
    SEXP pt_growth_xptr,
    std::string pt_growth_symbol,
    std::string pt_growth_package,
    bool pt_growth_is_c,
    SEXP pt_time_xptr,
    SEXP meta_growth_xptr,
    SEXP meta_time_xptr,
    SEXP diss_xptr,
    std::string diss_symbol,
    std::string diss_package,
    bool diss_is_c,
    arma::vec params,
    arma::uvec pt_idx,
    arma::uvec meta_idx,
    arma::uvec diss_idx,
    double v_diag,
    double panel_width,
    double t_max
) {
    metamats::FunctionSpec pt_growth_spec(pt_growth_symbol, pt_growth_package, pt_growth_is_c);
    metamats::FunctionSpec diss_spec(diss_symbol, diss_package, diss_is_c);
    auto model = metamats::make_metamats_model(
        pt_growth_spec, pt_growth_xptr,
        pt_time_xptr,
        meta_growth_xptr,
        meta_time_xptr,
        diss_spec, diss_xptr,
        params, pt_idx, meta_idx, diss_idx,
        v_diag, panel_width, t_max
    );
    Rcpp::XPtr<metamats::MetamatsModel> ptr(model.release(), true);
    return ptr;
}

// [[Rcpp::export(name="cpp_MetamatsModel_create_spec")]]
SEXP MetamatsModel_create_spec(
    Rcpp::List pt_growth_spec,
    Rcpp::List pt_time_spec,
    Rcpp::List meta_growth_spec,
    Rcpp::List meta_time_spec,
    Rcpp::List diss_spec,
    arma::vec params,
    arma::uvec pt_idx,
    arma::uvec meta_idx,
    arma::uvec diss_idx,
    double v_diag,
    double panel_width,
    double t_max
) {
    auto model = metamats::make_metamats_model(
        Rcpp::as<metamats::FunctionSpec>(pt_growth_spec),
        Rcpp::as<metamats::FunctionSpec>(pt_time_spec),
        Rcpp::as<metamats::FunctionSpec>(meta_growth_spec),
        Rcpp::as<metamats::FunctionSpec>(meta_time_spec),
        Rcpp::as<metamats::FunctionSpec>(diss_spec),
        params, pt_idx, meta_idx, diss_idx,
        v_diag, panel_width, t_max
    );
    Rcpp::XPtr<metamats::MetamatsModel> ptr(model.release(), true);
    return ptr;
}

// Test-only: run find_threshold_time `n_iter` times in a tight C++ loop and
// return elapsed seconds. Avoids the Rcpp marshalling overhead that
// dominates per-call measurements taken from an R-side for loop. Used to
// estimate the real SAEM-internal cost of the integrator.
// [[Rcpp::export(name="cpp_MetamatsModel_bench_threshold")]]
double MetamatsModel_bench_threshold(SEXP xptr, double threshold, int n_iter) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    auto start = std::chrono::steady_clock::now();
    volatile double sink = 0.0;
    for (int i = 0; i < n_iter; ++i) {
        sink += model->find_threshold_time(threshold);
    }
    auto end = std::chrono::steady_clock::now();
    (void)sink;
    return std::chrono::duration<double>(end - start).count();
}

// Test-only: SAEM-realistic benchmark. Each iteration mimics what
// MetamatsPopModel::compute_TTR does — set_params + set_v_diag +
// find_threshold_time — so any per-parameter cache in the integrator
// (e.g. GompertzPowerLawModel's E_1 cache) is invalidated every call,
// matching the real hot-path cache-miss pattern.
// [[Rcpp::export(name="cpp_MetamatsModel_bench_saem_cycle")]]
double MetamatsModel_bench_saem_cycle(SEXP xptr, arma::vec params,
                                       double v_diag, double threshold,
                                       int n_iter) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    auto start = std::chrono::steady_clock::now();
    volatile double sink = 0.0;
    for (int i = 0; i < n_iter; ++i) {
        model->set_params(params);
        model->set_v_diag(v_diag);
        sink += model->find_threshold_time(threshold);
    }
    auto end = std::chrono::steady_clock::now();
    (void)sink;
    return std::chrono::duration<double>(end - start).count();
}

// Test-only: bypass the factory and force the base Simpson integrator.
// Used for validation against the closed-form path; not for production use.
// [[Rcpp::export(name="cpp_MetamatsModel_create_base")]]
SEXP MetamatsModel_create_base(
    std::string pt_growth_symbol,
    std::string pt_growth_package,
    bool pt_growth_is_c,
    std::string pt_time_symbol,
    std::string pt_time_package,
    bool pt_time_is_c,
    std::string meta_growth_symbol,
    std::string meta_growth_package,
    bool meta_growth_is_c,
    std::string meta_time_symbol,
    std::string meta_time_package,
    bool meta_time_is_c,
    std::string diss_symbol,
    std::string diss_package,
    bool diss_is_c,
    arma::vec params,
    arma::uvec pt_idx,
    arma::uvec meta_idx,
    arma::uvec diss_idx,
    double v_diag,
    double panel_width,
    double t_max
) {
    metamats::MetamatsModel* model = new metamats::MetamatsModel(
        pt_growth_symbol, pt_growth_package, pt_growth_is_c,
        pt_time_symbol, pt_time_package, pt_time_is_c,
        meta_growth_symbol, meta_growth_package, meta_growth_is_c,
        meta_time_symbol, meta_time_package, meta_time_is_c,
        diss_symbol, diss_package, diss_is_c,
        params, pt_idx, meta_idx, diss_idx,
        v_diag, panel_width, t_max
    );
    Rcpp::XPtr<metamats::MetamatsModel> ptr(model, true);
    return ptr;
}

// [[Rcpp::export(name="cpp_MetamatsModel_integrate_to")]]
double MetamatsModel_integrate_to(SEXP xptr, double stop_time) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->integrate_to(stop_time);
}

// [[Rcpp::export(name="cpp_MetamatsModel_compute_N")]]
arma::vec MetamatsModel_compute_N(SEXP xptr, arma::vec times) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->compute_N(times);
}

// [[Rcpp::export(name="cpp_MetamatsModel_compute_N_at")]]
double MetamatsModel_compute_N_at(SEXP xptr, double t) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->compute_N_at(t);
}

// [[Rcpp::export(name="cpp_MetamatsModel_find_threshold_time")]]
double MetamatsModel_find_threshold_time(SEXP xptr, double threshold) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->find_threshold_time(threshold);
}

// [[Rcpp::export(name="cpp_MetamatsModel_birth_times")]]
arma::vec MetamatsModel_birth_times(SEXP xptr, double T_end_sim) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->birth_times(T_end_sim);
}

// [[Rcpp::export(name="cpp_MetamatsModel_pt_volume_at")]]
double MetamatsModel_pt_volume_at(SEXP xptr, double t, double birth_time) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->pt_volume_at(t, birth_time);
}

// [[Rcpp::export(name="cpp_MetamatsModel_pt_time_to_volume")]]
double MetamatsModel_pt_time_to_volume(SEXP xptr, double V, double birth_time) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->pt_time_to_volume(V, birth_time);
}

// [[Rcpp::export(name="cpp_MetamatsModel_meta_volume_at")]]
double MetamatsModel_meta_volume_at(SEXP xptr, double t, double birth_time) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->meta_volume_at(t, birth_time);
}

// [[Rcpp::export(name="cpp_MetamatsModel_meta_time_to_volume")]]
double MetamatsModel_meta_time_to_volume(SEXP xptr, double V, double birth_time) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->meta_time_to_volume(V, birth_time);
}

// [[Rcpp::export(name="cpp_MetamatsModel_diss_rate")]]
double MetamatsModel_diss_rate(SEXP xptr, double V) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->diss_rate(V);
}

// [[Rcpp::export(name="cpp_MetamatsModel_set_params")]]
void MetamatsModel_set_params(SEXP xptr, arma::vec params) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    model->set_params(params);
}

// [[Rcpp::export(name="cpp_MetamatsModel_set_panel_width")]]
void MetamatsModel_set_panel_width(SEXP xptr, double step) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    model->set_panel_width(step);
}

// [[Rcpp::export(name="cpp_MetamatsModel_set_t_max")]]
void MetamatsModel_set_t_max(SEXP xptr, double t) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    model->set_t_max(t);
}

// [[Rcpp::export(name="cpp_MetamatsModel_set_v_diag")]]
void MetamatsModel_set_v_diag(SEXP xptr, double v_diag) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    model->set_v_diag(v_diag);
}

// [[Rcpp::export(name="cpp_MetamatsModel_validate")]]
bool MetamatsModel_validate(SEXP xptr) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->validate();
}

// [[Rcpp::export(name="cpp_MetamatsModel_to_string")]]
std::string MetamatsModel_to_string(SEXP xptr) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->to_string();
}

// [[Rcpp::export(name="cpp_MetamatsModel_panel_width")]]
double MetamatsModel_panel_width(SEXP xptr) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->panel_width();
}

// [[Rcpp::export(name="cpp_MetamatsModel_t_max")]]
double MetamatsModel_t_max(SEXP xptr) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->t_max();
}

// [[Rcpp::export(name="cpp_MetamatsModel_t_diag")]]
double MetamatsModel_t_diag(SEXP xptr) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->t_diag();
}

// [[Rcpp::export(name="cpp_MetamatsModel_params")]]
arma::vec MetamatsModel_params(SEXP xptr) {
    Rcpp::XPtr<metamats::MetamatsModel> model(xptr);
    return model->params();
}
