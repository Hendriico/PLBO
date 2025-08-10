#include <RcppArmadillo.h>
#include <mvnorm.h>
// [[Rcpp::depends(RcppArmadillo, RcppDist)]]


// [[Rcpp::export]]
double log_likelihood(const arma::vec& beta, 
                      const arma::vec& y,
                      const arma::mat& X) {
  int p = X.n_cols;
  double frho = sum(log(1-1/(1 + exp(-beta.t() * X.t()))));
  arma::vec suffi = arma::zeros(p);
  
  for(int k = 0; k<p; k++){
    suffi.at(k) = dot(y,X.col(k));
  }
  
  double ll = dot(beta, suffi) + frho;
  
  return ll;
  
}

// [[Rcpp::export]]
arma::vec proposal(arma::vec beta_old, 
                   arma::vec y,
                   arma::mat X) {
  
  arma::rowvec yhat = 1/(1 + exp(-beta_old.t() * X.t()));
  arma::rowvec weights = yhat % (1- yhat);
  arma::rowvec z = (y.t() - yhat) / weights;
  arma::mat W = arma::diagmat(weights);
  
  arma::mat C = inv_sympd(X.t()*W*X);
  
  arma::vec bnew = arma::mvnrnd(beta_old + C*X.t()*W*z.t(), C);
  
  
  return bnew;
  
}



// [[Rcpp::export]]
arma::mat power_posterior(arma::vec beta_0,
                          const arma::vec& low,
                          const arma::vec& upp,
                          const arma::vec& y,
                          const arma::mat& X,
                          const arma::vec& temps,
                          const int& MCMC = 100){
  
  int p = beta_0.n_elem;
  int temp_n = temps.n_elem;
  arma::mat betas(MCMC,p);
  arma::vec ll = arma::zeros(MCMC);
  
  betas.row(0) = beta_0.t();
  // ll[0] = log_likelihood(beta_0, y, X);
  
  int inside;
  double temp;
  double test;
  arma::vec explog = arma::zeros(temp_n);
  
  for(int t = 0; t<temp_n; t++){
    temp = temps[t];
    ll[0] = log_likelihood(betas.row(0).t(), y, X);
    for(int i = 1; i<MCMC; i++){
      // beta_0 = proposal(betas.row(i-1).t(), y, X);
      beta_0 = (betas.row(i-1).t() + arma::randn(p)*0.8);
      inside = 1;
      
      for(int j = 0; j< p; j++){
        if(beta_0[j] < low[j] | beta_0[j] > upp[j]){
          inside = 0;
        }
      }
      if(inside == 1){
        betas.row(i) = beta_0.t();
        ll[i] = log_likelihood(beta_0, y, X);
        test = temp*ll[i] - temp*ll[i-1];
        if(log(arma::randu(1)[0]) > test ){
          betas.row(i) = betas.row(i-1);
          ll[i] = ll[i-1];
        }
        
        
      } else{
        betas.row(i) = betas.row(i-1);
        ll[i] = ll[i-1];
      }
    }
    betas.row(0) = betas.row(MCMC-1);
    explog[t] = mean(ll);
  }
  
  
  
  // Rcpp::List out = Rcpp::List::create(ll, betas, explog, log(arma::randu(1)[0]));
  
  
  return explog;
}


// [[Rcpp::export]]
arma::vec power_posterior_test(arma::vec beta_0,
                               const arma::vec& low,
                               const arma::vec& upp,
                               const arma::vec& y,
                               const arma::mat& X,
                               const arma::vec& temps,
                               const int& MCMC = 100){
  
  int p = beta_0.n_elem;
  int temp_n = temps.n_elem;
  arma::mat betas(MCMC,p);
  arma::vec ll = arma::zeros(MCMC);
  
  betas.row(0) = beta_0.t();
  // ll[0] = log_likelihood(beta_0, y, X);
  
  int inside;
  double temp;
  double test;
  double q1;
  double q2;
  arma::vec explog = arma::zeros(temp_n);
  
  for(int t = 0; t<temp_n; t++){
    temp = temps[t];
    ll[0] = log_likelihood(betas.row(0).t(), y, X);
    
    arma::rowvec yhat = 1/(1 + exp(-betas.row(0)* X.t()));
    arma::rowvec weights = yhat % (1- yhat);
    arma::rowvec z = (y.t() - yhat) / weights;
    arma::mat W = arma::diagmat(weights);
    
    arma::mat C_old = inv(X.t()*W*X);
    
    arma::vec bmeanold = betas.row(0).t() + C_old*X.t()*W*z.t();
    
    // arma::vec bnew = arma::mvnrnd(betas.row(0).t() + C*X.t()*W*z.t(), C);
    
    for(int i = 1; i<MCMC; i++){
      
      // beta_0 = proposal(betas.row(i-1).t(), y, X);
      beta_0 = arma::mvnrnd(bmeanold, C_old);
      // beta_0 = (betas.row(i-1).t() + arma::randn(p)*0.8);
      inside = 1;
      
      for(int j = 0; j< p; j++){
        if(beta_0[j] < low[j] | beta_0[j] > upp[j]){
          inside = 0;
        }
      }
      
      if(inside == 1){
        q1 = dmvnorm(beta_0.t(),bmeanold, C_old, true)[0];
        
        arma::rowvec yhat = 1/(1 + exp(-beta_0.t()* X.t()));
        arma::rowvec weights = yhat % (1- yhat);
        arma::rowvec z = (y.t() - yhat) / weights;
        arma::mat W = arma::diagmat(weights);
        
        arma::mat C = inv(X.t()*W*X);
        arma::vec bmean = beta_0 + C*X.t()*W*z.t();
        
        q2 = dmvnorm(betas.row(i-1), bmean, C, true)[0];
        
        betas.row(i) = beta_0.t();
        ll[i] = log_likelihood(beta_0, y, X);
        test = temp*ll[i] - temp*ll[i-1] + q2 - q1;
        if(log(arma::randu(1)[0]) > test ){
          betas.row(i) = betas.row(i-1);
          ll[i] = ll[i-1];
        } else{
          bmeanold = bmean;
          C_old = C;
        }
        
        
      } else{
        betas.row(i) = betas.row(i-1);
        ll[i] = ll[i-1];
      }
    }
    betas.row(0) = betas.row(MCMC-1);
    explog[t] = mean(ll);
  }
  
  
  
  // Rcpp::List out = Rcpp::List::create(ll, betas, explog, log(arma::randu(1)[0]));
  
  
  return explog;
}



// [[Rcpp::export]]

arma::vec binom(arma::vec rho){
  int n = rho.n_elem;
  arma::vec y = arma::zeros(n);
  arma::vec prob = arma::randu(n);
  
  for(int i = 0; i<n; i++){
    if(prob[i] < rho[i]){
      y[i] = 1;
    }
  }  
  return y;
}

// [[Rcpp::export]]

arma::vec utilsig(arma::mat rho,
                  arma::vec low,
                  arma::vec upp,
                  arma::mat X,
                  arma::vec temps,
                  arma::vec beta_0,
                  int MCMC = 100
){
  arma::vec y;
  int B = rho.n_rows;
  int t = temps.n_elem-1;
  arma::vec ll;
  arma::vec res = arma::zeros(B);
  
  
  for(int b = 0; b<B; b++){
    y = binom(rho.row(b).t());
    ll = power_posterior(beta_0, low, upp, y, X, temps, MCMC);
    for(int i = 0; i<t; i++){
      res[b] += (temps[i+1]-temps[i])*(ll[i+1]+ll[i])/2;
    }
  }
  
  return res;
}


// [[Rcpp::export]]

arma::vec utilsigtest(arma::mat rho,
                      arma::vec low,
                      arma::vec upp,
                      arma::mat X,
                      arma::vec temps,
                      arma::vec beta_0,
                      int MCMC = 100
){
  arma::vec y;
  int B = rho.n_rows;
  int t = temps.n_elem-1;
  arma::vec ll;
  arma::vec res = arma::zeros(B);
  
  
  for(int b = 0; b<B; b++){
    y = binom(rho.row(b).t());
    ll = power_posterior_test(beta_0, low, upp, y, X, temps, MCMC);
    for(int i = 0; i<t; i++){
      res[b] += (temps[i+1]-temps[i])*(ll[i+1]+ll[i])/2;
    }
  }
  
  return res;
}
