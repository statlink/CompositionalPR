// C++ engine of alfa.reg2(), ait.reg2(), bc.reg2() and chi.reg2().
//
// Each regression minimises || z(y) - z(mu) ||^2, with mu the inverse alr of
// X %*% B, where z(.) is one of four power transformations.
// The solver is Eigen's port of MINPACK's lmder, the routine behind
// minpack.lm::nls.lm(), with the same settings as in the functions alfa.reg(), etc.
// The parallelisation (OpenMP) is over the values of alpha. No R function is
// called inside the parallel region.

#define EIGEN_DONT_PARALLELIZE   // the only threads are the ones over alpha
#include <RcppEigen.h>
#include <unsupported/Eigen/NonLinearOptimization>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using Eigen::ArrayXd;
using Eigen::ArrayXXd;
using Eigen::Map;
using Eigen::MatrixXd;
using Eigen::VectorXd;

enum Transf { ALFA = 0, AIT = 1, BC = 2, CHI = 3 };

// alpha-transformation of compositions given on the log scale.
// lz is n x D (log of the parts, -Inf for zeros). It is overwritten.
static void transf(int type, double a, ArrayXXd &lz, const MatrixXd &tH, Map<MatrixXd> out) {
  const int D = lz.cols();
  const double n = lz.rows();

  if (a == 0) {
    if (type != BC) {                              // clr
      ArrayXd m = lz.rowwise().sum() / D;
      lz.colwise() -= m;
    }
    if (type == CHI)
      for (int j = 0; j < D; ++j)  lz.col(j) -= 0.5 * lz.col(j).sum() / n;
  } else {
    lz = (a * lz).exp();                           // power
    if (type == BC) {
      lz /= a;
    } else if (type == AIT) {
      ArrayXd m = lz.rowwise().sum() / D;
      lz.colwise() -= m;
      lz /= a;
    } else {                                       // closure after powering
      ArrayXd s = lz.rowwise().sum();
      lz.colwise() /= s;
      if (type == ALFA) {
        lz = D / a * lz - 1 / a;
      } else {
        for (int j = 0; j < D; ++j) {
          const double cj = std::sqrt(D / (lz.col(j).sum() / n));
          lz.col(j) = (cj * lz.col(j) - 1) / a;
        }
      }
    }
  }

  if (type == ALFA || type == AIT)  out.noalias() = lz.matrix() * tH;
  else                              out = lz.matrix();
}

// Residuals and Jacobian, in the form required by Eigen::LevenbergMarquardt
struct PowerReg {
  const Map<MatrixXd> &X;
  const MatrixXd &tH, &ya;
  const int type;
  const double a;
  const int n, p, D, d, q;
  mutable MatrixXd eta;
  mutable ArrayXXd L;
  mutable ArrayXd s, w;

  PowerReg(const Map<MatrixXd> &X_, const MatrixXd &tH_, const MatrixXd &ya_, int type_, double a_)
    : X(X_), tH(tH_), ya(ya_), type(type_), a(a_), n(X_.rows()), p(X_.cols()),
      D(tH_.rows()), d(tH_.rows() - 1), q(ya_.cols()), eta(n, d), L(n, D), s(n), w(n) {}

  int values() const { return n * q; }

  // L = log(mu)
  void logmu(const VectorXd &par) const {
    const double inf = std::numeric_limits<double>::infinity();
    eta.noalias() = X * Map<const MatrixXd>(par.data(), p, d);
    L.col(0).setZero();
    s.setOnes();
    for (int k = 0; k < d; ++k) {
      w = eta.col(k).array().exp();
      s += w;
      // exp() under/overflow must have the same effect as in exp(eta) / sum(exp(eta))
      L.col(k + 1) = (w > 0).select((w < inf).select(eta.col(k).array(), inf), -inf);
    }
    s = s.log();
    L.colwise() -= s;
  }

  // r = z(y) - z(mu), stacked by column
  int operator()(const VectorXd &par, VectorXd &r) const {
    logmu(par);
    Map<MatrixXd> R(r.data(), n, q);
    transf(type, a, L, tH, R);
    R = ya - R;
    return 0;
  }

  // Block of the Jacobian for response j and coefficients k: -w * x
  void put(MatrixXd &J, int j, int k) const {
    for (int l = 0; l < p; ++l)
      J.col(k * p + l).segment(j * n, n).array() = -w * X.col(l).array();
  }

  int df(const VectorXd &par, MatrixXd &J) const {
    if (type == ALFA) {
      logmu(par);
      ArrayXXd v = (a * L).exp();
      s = v.rowwise().sum();
      v.colwise() /= s;                             // closure of mu^a
      const MatrixXd vh = v.matrix() * tH;
      for (int k = 0; k < d; ++k)
        for (int j = 0; j < d; ++j) {
          w = D * v.col(k + 1) * (tH(k + 1, j) - vh.col(j).array());
          put(J, j, k);
        }

    } else if (type == AIT || type == BC) {
      logmu(par);
      const ArrayXXd mu = L.exp();
      const ArrayXXd mua = (a == 0) ? ArrayXXd(ArrayXXd::Ones(n, D)) : ArrayXXd((a * L).exp());
      if (type == BC) {
        for (int k = 0; k < d; ++k)
          for (int j = 0; j < D; ++j) {
            w = mua.col(j) * ((j == k + 1 ? 1.0 : 0.0) - mu.col(k + 1));
            put(J, j, k);
          }
      } else {
        const MatrixXd mh = mua.matrix() * tH;
        for (int k = 0; k < d; ++k)
          for (int j = 0; j < d; ++j) {
            w = mua.col(k + 1) * tH(k + 1, j) - mu.col(k + 1) * mh.col(j).array();
            put(J, j, k);
          }
      }

    } else {                                        // CHI
      eta.noalias() = X * Map<const MatrixXd>(par.data(), p, d);
      ArrayXXd u(n, D);
      u.col(0).setZero();
      u.rightCols(d) = a * eta.array();
      s = u.rowwise().maxCoeff();
      u.colwise() -= s;
      u = u.exp().eval();
      s = u.rowwise().sum();
      u.colwise() /= s;                             // closure of mu^a, 1/D if a = 0
      const ArrayXd mb = u.colwise().sum().transpose() / double(n);
      const ArrayXd cm = (D / mb).sqrt();
      ArrayXd g(n);
      for (int k = 0; k < d; ++k)
        for (int j = 0; j < D; ++j) {
          g = -u.col(j) * u.col(k + 1);
          if (j == k + 1)  g += u.col(j);
          const double c2 = cm[j] / (2.0 * n * mb[j]);
          for (int l = 0; l < p; ++l) {
            const double m = (g * X.col(l).array()).sum();
            J.col(k * p + l).segment(j * n, n).array() =
              c2 * m * u.col(j) - cm[j] * g * X.col(l).array();
          }
        }
    }
    return 0;
  }
};

struct Fit {
  MatrixXd be, est;
  double dev;
  int info;      // MINPACK's code; -1: maxiter reached, -10: bad start, -11: error
  Fit() : dev(NA_REAL), info(-11) {}
};

// Levenberg-Marquardt with the defaults of nls.lm.control() and maxiter = 1024.
// par: starting values on entry, estimates on exit. dev: sum of squares, or NaN
// if the residuals are not finite.
static int solve(PowerReg &f, VectorXd &par, double &dev) {
  Eigen::LevenbergMarquardt<PowerReg> lm(f);
  lm.parameters.factor = 100;
  lm.parameters.ftol = std::sqrt(std::numeric_limits<double>::epsilon());
  lm.parameters.xtol = lm.parameters.ftol;
  lm.parameters.gtol = 0;
  lm.parameters.maxfev = 100 * (par.size() + 1);
  const int maxiter = 1024;
  dev = std::numeric_limits<double>::quiet_NaN();

  int info = lm.minimizeInit(par);
  if (!lm.fvec.allFinite())  return -1;
  if (info != Eigen::LevenbergMarquardtSpace::ImproperInputParameters) {
    int it = 1;
    do {
      info = lm.minimizeOneStep(par);
      ++it;
    } while (info == Eigen::LevenbergMarquardtSpace::Running && it < maxiter);
  }
  if (par.allFinite())  dev = lm.fvec.squaredNorm();
  return info;
}

static void fit_one(int type, double a, const ArrayXXd &ly, const MatrixXd &tH,
                    const Map<MatrixXd> &X, const Map<MatrixXd> &xxinv,
                    const Map<MatrixXd> &Xnew, Fit &res) {
  const int n = X.rows(), p = X.cols(), D = ly.cols(), d = D - 1;
  const int q = (type == ALFA || type == AIT) ? d : D;

  if (type == ALFA && a == 0) {                     // OLS on the alr
    MatrixXd z(n, d);
    for (int k = 0; k < d; ++k)  z.col(k) = (ly.col(k + 1) - ly.col(0)).matrix();
    res.be = xxinv * (X.transpose() * z);
    res.info = res.be.allFinite() ? 1 : -10;
    MatrixXd ilr(n, d);
    ArrayXXd lz = ly;
    transf(type, a, lz, tH, Map<MatrixXd>(ilr.data(), n, d));
    VectorXd r(n * d);
    PowerReg(X, tH, ilr, type, a)(Map<VectorXd>(res.be.data(), p * d), r);
    res.dev = r.squaredNorm();

  } else {
    MatrixXd ya(n, q);
    ArrayXXd lz = ly;
    transf(type, a, lz, tH, Map<MatrixXd>(ya.data(), n, q));

    // OLS of the alr on x, or zero coefficients if y contains zeros
    VectorXd par0 = VectorXd::Zero(p * d), r(n * q);
    if (ly.allFinite()) {
      MatrixXd z(n, d);
      for (int k = 0; k < d; ++k)  z.col(k) = (ly.col(k + 1) - ly.col(0)).matrix();
      Map<MatrixXd>(par0.data(), p, d) = xxinv * (X.transpose() * z);
    }

    res.be = xxinv * (X.transpose() * ya.rightCols(d));
    VectorXd par = Map<VectorXd>(res.be.data(), p * d);
    if ((type == AIT || type == BC) && ly.allFinite())  par = par0;   // as in ait.reg() and bc.reg()
    if (!par.allFinite()) { res.info = -10;  return; }

    PowerReg f(X, tH, ya, type, a);
    int info = solve(f, par, res.dev);

    // The starting values are the OLS of z(y) on x, or of the alr for AIT and BC. The former can be
    // extreme (y^a / a with a close to 0, or a < 0 with small components), in which case
    // the algorithm overflows or stops far from the minimum. If the final sum of squares
    // is not even as good as that of the OLS on the alr (zero coefficients, if y contains
    // zeros), then restart from there and keep the best fit.
    f(par0, r);
    if (!(res.dev <= r.squaredNorm())) {
      double dev0;
      const int info0 = solve(f, par0, dev0);
      if (!(res.dev <= dev0)) { par = par0;  res.dev = dev0;  info = info0; }
    }
    res.be = Map<MatrixXd>(par.data(), p, d);
    res.info = info;
  }

  if (Xnew.rows() > 0) {
    MatrixXd est(Xnew.rows(), D);
    est.col(0).setOnes();
    est.rightCols(d) = (Xnew * res.be).array().exp().matrix();
    const ArrayXd s = est.rowwise().sum();
    est.array().colwise() /= s;
    res.est.swap(est);
  }
}

// [[Rcpp::export(".reg2_cpp")]]
Rcpp::List reg2_cpp(const int type, const Eigen::Map<Eigen::MatrixXd> y,
                     const Eigen::Map<Eigen::MatrixXd> x, const Eigen::Map<Eigen::MatrixXd> xxinv,
                     const Eigen::Map<Eigen::MatrixXd> ha, const Rcpp::NumericVector a,
                     const Eigen::Map<Eigen::MatrixXd> xnew, const int ncores) {
  const int la = a.size();
  const std::vector<double> av(a.begin(), a.end());
  const ArrayXXd ly = y.array().log();
  const MatrixXd tH = ha.transpose();
  std::vector<Fit> res(la);

#ifdef _OPENMP
  const int nth = std::max(1, std::min(ncores, la));
  #pragma omp parallel for num_threads(nth) schedule(dynamic) if (nth > 1)
#endif
  for (int i = 0; i < la; ++i) {
    try {
      fit_one(type, av[i], ly, tH, x, xxinv, xnew, res[i]);
    } catch (...) {
      res[i].info = -11;
    }
  }

  Rcpp::List out(la);
  for (int i = 0; i < la; ++i) {
    out[i] = Rcpp::List::create(Rcpp::_["be"] = res[i].be, Rcpp::_["est"] = res[i].est,
                                Rcpp::_["dev"] = res[i].dev, Rcpp::_["info"] = res[i].info);
  }
  return out;
}
