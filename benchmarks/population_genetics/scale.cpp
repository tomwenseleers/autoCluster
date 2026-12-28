// Decode and standardise one SNP at a time to avoid multiple full matrices.
#include <Rcpp.h>
#include <cmath>
// [[Rcpp::export]]
Rcpp::List standardise_calls(Rcpp::RawVector calls, int n, int p) {
    if (n<2 || p<1 || calls.size()!=static_cast<R_xlen_t>(n)*p)
        Rcpp::stop("Inconsistent dimensions");
    Rcpp::NumericMatrix Z(n,p);
    Rcpp::NumericVector mu(p), sd(p);
    for (int j=0; j<p; ++j) {
        const auto *v=calls.begin()+static_cast<R_xlen_t>(n)*j;
        double total=0.;
        int count=0;
        for (int i=0; i<n; ++i) {
            if (v[i]>3) Rcpp::stop("Invalid dosage");
            if (v[i]!=3) {total+=v[i]; ++count;}
        }
        if (count<2 || total<=0 || total>=2.*count)
            Rcpp::stop("Monomorphic or unobserved SNP");
        mu[j]=total/count;
        sd[j]=std::sqrt(mu[j]*(1.-0.5*mu[j]));
        for (int i=0; i<n; ++i)
            Z(i,j)=v[i]==3 ? 0. : (v[i]-mu[j])/sd[j];
        if ((j&2047)==0) Rcpp::checkUserInterrupt();
    }
    return Rcpp::List::create(Rcpp::Named("Z")=Z,Rcpp::Named("mean")=mu,Rcpp::Named("sd")=sd);
}
