// [[Rcpp::depends(RcppEigen)]]
// Calibrated Gaussian regression for monthly consumption (identity link).
// The intercept can exceed RoCE's generic coefficient limit of 100 in dollar units.
// During cross-validation and refitting, use the quadratic loss to test descent
// and the KKT residual to check convergence. The penalty grid comes from RoCE.
#include <cv_utils.h>
using namespace CVUtils;
using namespace CVUtils::ProximalNewton;

namespace {
// For squared loss the Hessian is constant, including across the lambda path.
struct Gaussian {
    MatrixXd X, WX;
    VectorXd y, w, h;
    Gaussian(const MatrixXd& x, const VectorXd& response, const VectorXd& weight)
        : X(x), y(response), w(weight), h(x.cols()) {
        WX = (w / X.rows()).asDiagonal() * X;
        for (int j = 0; j < X.cols(); ++j) h[j] = WX.col(j).dot(X.col(j));
    }
    // Fit one penalty value, starting at the previous coefficients.
    GLMFitResult fit(VectorXd& b, double lambda, double tol, int limit) const {
        const int n = X.rows(), p = X.cols();
        const double floor_tol = std::max(0.1 * tol, 1e-12);
        double inner = std::max(inner_tol_initial, floor_tol), damping = damping_initial;
        VectorXd eta = X * b, g(p), d(p), z(n), r(n);
        GLMFitResult out;
        out.kkt_threshold = tol;
        for (int it = 1; it <= limit; ++it) {
            for (int i = 0; i < n; ++i) r[i] = w[i] * (eta[i] - y[i]) / n;
            for (int j = 0; j < p; ++j) {
                StableAccumulator sum;
                for (int i = 0; i < n; ++i) sum.add(X(i,j) * r[i]);
                g[j] = sum.value();
            }
            inner_coordinate_descent(d, z, b, g, h, X, WX, damping * h.maxCoeff(), lambda, inner);
            const bool stationary = d.isZero(0) || composite_linear_change(b, d, g, lambda) >= 0;
            const VectorXd old = b;
            if (!stationary) {
                // The quadratic model is the exact Gaussian objective plus a
                // positive ridge on the step. Check the full step before use.
                const VectorXd next = b + d;
                const double change = composite_linear_change(b, d, g, lambda);
                const double curvature = (w.array() * z.array().square()).sum() / (2.0 * n);
                if (!next.allFinite() || !std::isfinite(curvature) ||
                    change + curvature > armijo_constant * change + 1e-12 *
                        (1 + l1_penalty(b, lambda) + (w.array() * (y-eta).array().square()).sum() / (2.0*n)))
                    stop("Gaussian step failed the descent check");
                b = next;
                eta += z;
                damping = std::max(damping * damping_decay, damping_minimum);
            }
            out.iterations = it;
            out.max_update = (b - old).lpNorm<Eigen::Infinity>();
            out.convergence_threshold = convergence_threshold_cpp(b, tol);
            if (stationary || check_convergence_cpp(old, b, tol)) {
                out.kkt_residual = glm_score_residual(b, X, y, w, lambda, LinkFunction::IDENTITY);
                out.converged = out.kkt_residual <= tol;
                if (out.converged || (stationary && inner <= floor_tol)) break;
            }
            inner = std::min(inner_tol_initial, std::max(floor_tol, inner_tol_step_fraction * out.max_update));
        }
        return out;
    }
};
}

// Select the penalty by cross-validation, then refit on the full training sample.
// [[Rcpp::export]]
List graduation_gaussian(const Eigen::MatrixXd& X, const Eigen::VectorXd& y,
        const Eigen::VectorXd& arm, int a, const Eigen::MatrixXd& Z, const Eigen::VectorXd& gamma,
        double radius, const Eigen::VectorXd& grid, int folds, Eigen::VectorXd warm, double tol, int limit) {
    const int n = X.rows(), L = grid.size();
    if (y.size()!=n || arm.size()!=n || Z.rows()!=n || warm.size()!=X.cols()+1 ||
        !X.allFinite() || !y.allFinite() || !warm.allFinite() || folds<2 || L<2 ||
        !grid.allFinite() || grid.minCoeff()<0 || !(tol>0) || limit<1) stop("Invalid Gaussian inputs");
    auto rows = filter_treated(arm, a);
    const int m = rows.size();
    if (m < folds) stop("Too few arm observations for CV");
    MatrixXd x = prepend_intercept(subset_rows(X, rows));
    VectorXd v = subset_elements(y, rows);
    VectorXd w = compute_density_ratio_weights(prepend_intercept(subset_rows(Z, rows)), gamma, true, radius, true);
    if (!(w.sum()>0)) stop("No positive Gaussian weights");
    auto split = create_fold_splits(m, folds);
    auto order = sort_lambda_descending(grid);
    MatrixXd scores = MatrixXd::Constant(L, folds, INFINITY);
    int skipped = 0;
    for (int k = 0; k < folds; ++k) {
        const auto& tr = split.train[k]; const auto& va = split.val[k];
        Gaussian train(slice_rows(x,tr), slice_elements(v,tr), slice_elements(w,tr)*(double(m)/n));
        MatrixXd xv = slice_rows(x,va);
        VectorXd yv = slice_elements(v,va), wv = slice_elements(w,va)*(double(va.size())/n);
        VectorXd b = VectorXd::Zero(x.cols());
        int failures = 0;
        for (int j = 0; j < L; ++j) {
            int l = order[j];
            VectorXd candidate = b;
            auto f = train.fit(candidate, grid[l], std::max(tol, NumericalConstants::CV_TOL_FLOOR),
                               std::min(limit, NumericalConstants::CV_MAX_ITER));
            if (f.converged) {
                failures = 0;
                b = candidate;
                scores(l,k) = glm_val_loss(b,xv,yv,wv,GLMFamily::GAUSSIAN,LinkFunction::IDENTITY);
            } else {
                int tail = cv_path_tail_after_failure(failures,j,L);
                if (tail) { skipped += tail; break; }
            }
        }
    }
    List cv = aggregate_cv_results(scores,grid,L,folds,skipped);
    Gaussian full(x, v, w*(double(m)/n));
    auto f = full.fit(warm, as<double>(cv["lambda_min"]), tol, limit);
    if (!f.converged) stop("Gaussian refit failed its KKT or step criterion");
    return List::create(_["alpha"]=warm, _["cv"]=cv, _["solver"]="proximal_newton",
        _["converged"]=f.converged, _["iterations"]=f.iterations, _["max_update"]=f.max_update,
        _["convergence_threshold"]=f.convergence_threshold, _["line_search_failures"]=0,
        _["max_abs_coefficient"]=warm.lpNorm<Eigen::Infinity>(),
        _["kkt_residual"]=f.kkt_residual, _["kkt_threshold"]=tol);
}
