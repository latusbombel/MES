// kappa(beta) at fixed d = 6 nm, N = 11, alpha = beta/d^2  ->  K_beta_11.dat : "beta  kappa"
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <Eigen/Dense>

int main(){
    const int n = 15;
    const double PI = 3.14159265358979323846;
    const double d = 6./0.05292;               
    std::ofstream f("K_beta_15.dat");
    f << std::setprecision(12);
    const int npts = 125;
    for (int it = 0; it < npts; it++){
        double beta = 0.01 + it*(1.25-0.01)/(npts-1);
        double alpha = beta/(d*d), p = 2*alpha;
        Eigen::MatrixXd S(n, n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++){
                double dx = (i-j)*d;           
                S(i,j) = std::sqrt(PI/p)*std::exp(-alpha*alpha/p*dx*dx);
            }
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(S);
        double smin = solver.eigenvalues()(0), smax = solver.eigenvalues()(n-1);
        f << beta << " " << std::fabs(smax/smin) << "\n";   
    }
    return 0;
}