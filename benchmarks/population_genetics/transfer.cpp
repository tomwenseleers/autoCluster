// Transfer estimated sample scores to SNPs outside the 22,000-marker panel.
// Per-locus diploid logistic regression. The intercept is free. A fixed unit
// ridge on RMS-standardised, orthogonal score coordinates prevents separation.
// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(openmp)]]
#include <RcppEigen.h>
#include <cmath>
using Eigen::VectorXd;
using Eigen::MatrixXd;

// [[Rcpp::export]]
Rcpp::List transfer_panel(const Eigen::Map<MatrixXd> X, Rcpp::RawMatrix G,
                          Rcpp::IntegerVector held, int threads=1) {
    const int n=G.nrow(), p=G.ncol(), k=X.cols();
    if (X.rows()!=n || !k || !held.size() || threads<1)
        Rcpp::stop("Incompatible dimensions or invalid thread count.");
    std::vector<unsigned char> hide(n,0);
    for (int i:held) {
        if (i<1 || i>n || hide[i-1]) Rcpp::stop("Invalid held-out row");
        hide[i-1]=1;
    }
    const auto *calls=G.begin();
    const auto *test=held.begin();
    int nt=held.size();
    Rcpp::NumericMatrix yhat(nt,p), coefficients(k,p);
    Rcpp::NumericVector score(p);
    auto *prob=yhat.begin(),*betas=coefficients.begin(),*grad=score.begin();
    // Log(1+exp(x)) with no overflow. A1 dosage 3 denotes a missing call.
    #pragma omp parallel num_threads(threads)
    {
        MatrixXd A(n,k),H(k,k);
        VectorXd y(n),b(k),eta(n),g(k),delta(k),w(n);
        #pragma omp for schedule(dynamic,32)
        for (int j=0;j<p;++j) {
            const auto *obs=calls+size_t(j)*n;
            double sum=0;
            int m=0;
            for (int i=0;i<n;++i) {
                if (hide[i] || obs[i]>2) continue;
                sum+=obs[i]; ++m;
            }
            if (sum<=0 || sum>=2*m) { grad[j]=INFINITY;continue; }
            b.setZero();
            b[0]=std::log(sum/(2*m-sum));
            auto objective=[&](const VectorXd& beta) {
                eta.noalias()=X*beta;
                double z=0.5*beta.tail(k-1).squaredNorm();
                for(int i=0;i<n;++i)if(!hide[i] && obs[i]<3) {
                    const double v=eta[i];
                    z+=2*(std::max(v,0.)+std::log1p(std::exp(-std::abs(v))))-obs[i]*v;
                }
                return z;
            };
            for(int step=0;step<40;++step) {
                eta.noalias()=X*b;
                for (int i=0;i<n;++i) {
                    if(hide[i] || obs[i]>2) {y[i]=w[i]=0;continue;}
                    double u=1./(1.+std::exp(-eta[i]));
                    y[i]=obs[i]-2*u;
                    w[i]=2*u*(1-u);
                }
                g.noalias()=X.transpose()*y;
                g.tail(k-1)-=b.tail(k-1);
                grad[j]=g.lpNorm<Eigen::Infinity>();
                if (grad[j]<1.e-6 || step==39)break;
                A.noalias()=w.asDiagonal()*X;
                H.noalias()=X.transpose()*A;
                H.diagonal().tail(k-1).array()+=1.;
                delta=H.ldlt().solve(g);
                // Ordinary Newton steps near the solution, line search for long jumps.
                if (g.dot(delta)>0.1) {
                    double current=objective(b);
                    for (int h=0;h<24 && objective(b+delta)>current-1.e-4*g.dot(delta);++h)
                        delta*=0.5;
                }
                b+=delta;
            }
            for(int a=0;a<nt;++a)prob[size_t(j)*nt+a]=1./(1.+std::exp(-eta[test[a]-1]));
            for(int a=0;a<k;++a)betas[size_t(j)*k+a]=b[a];
        }
    }
    return Rcpp::List::create(Rcpp::Named("prob")=yhat,Rcpp::Named("coefs")=coefficients,Rcpp::Named("error")=score);
}
