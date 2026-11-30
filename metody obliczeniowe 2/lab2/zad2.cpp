#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <algorithm>
#include <Eigen/Dense>
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\solveGauss.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\scalarVectors.cpp"

#define M_PI 3.14159265358979323846

void solveGeneralizedEigen(int n, const std::vector<std::vector<double>>& A, const std::vector<std::vector<double>>& B, std::vector<double>& E, std::vector<std::vector<double>>& psi) {
    // GeneralizedSelfAdjointEigenSolver is optimized for symmetric A and positive-definite B
    
    Eigen::MatrixXd eigen_A(n, n);
    Eigen::MatrixXd eigen_B(n, n);

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
           eigen_A(i, j) = A[i][j];
           eigen_B(i, j) = B[i][j];
        }
    }

    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> solver(eigen_A, eigen_B);

    if (solver.info() != Eigen::Success) {
        std::cerr << "Solver failed to compute the eigenvalues." << std::endl;
        return;
    }

    for (int i = 0; i < n; ++i) {
        E[i] = solver.eigenvalues()(i);
        for (int j = 0; j < n; ++j) {
           psi[i][j] = solver.eigenvectors()(i, j) ;
        }
    }
}

void solveEigen(int n, const std::vector<std::vector<double>>& A, std::vector<double>& lambda) {
    // SelfAdjointEigenSolver is optimized for real symmetric (or complex hermitian) matrices
    
    Eigen::MatrixXd eigen_A(n, n);

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
           eigen_A(i, j) = A[i][j];
        }
    }

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(eigen_A);

    if (solver.info() != Eigen::Success) {
        std::cerr << "Solver failed to compute the eigenvalues." << std::endl;
        return;
    }

    for (int i = 0; i < n; ++i) {
        lambda[i] = solver.eigenvalues()(i);
    }
}

double phi_i(int i, double x, double alpha, double X_i){
    return exp(-alpha*(x-X_i)*(x-X_i));
}

int main(){
    const int n = 11;
    double d = 7./0.05292, beta = 0.25, m = 0.067, omega = 10./27211.6;
    double Xi_tab[n];

    double deltad = (12.-1.)/(120.-1.);
    std::ofstream E_file("E_11.dat");
    std::ofstream S_file("S_11.dat");
    for (int iterator = 0; iterator < 120; iterator++){
        d = (1 + iterator*deltad)/0.05292;
        double alpha = beta/(d*d);
        double p = 2*alpha;
        std::cout << std::endl << d << std::endl;

        for(int i=0; i<n; i++){
            Xi_tab[i] = (i+1-(n+1.)/2.)*d;
        }

        std::vector<std::vector<double>> S(n, std::vector<double>(n, 0));
        std::vector<std::vector<double>> T(n, std::vector<double>(n, 0));
        std::vector<std::vector<double>> P(n, std::vector<double>(n, 0));
        std::vector<std::vector<double>> V(n, std::vector<double>(n, 0));
        std::vector<std::vector<double>> H(n, std::vector<double>(n, 0));
        for (int i = 0; i<n; i++){
            for(int j = 0; j<n; j++){
                S[i][j] = sqrt(M_PI/p)*exp(-alpha*alpha/p*(Xi_tab[i]-Xi_tab[j])*(Xi_tab[i]-Xi_tab[j]));
                T[i][j] = 1./(2.*m)*S[i][j]*(2*alpha*alpha/p - 4*alpha*alpha*alpha*alpha*(Xi_tab[i]-Xi_tab[j])*(Xi_tab[i]-Xi_tab[j])/(p*p));
                P[i][j] = (alpha*Xi_tab[i]+alpha*Xi_tab[j])/p;
                V[i][j] = 0.5*m*omega*omega*S[i][j]*(P[i][j]*P[i][j]+1./(2.*p));
                H[i][j] = T[i][j] + V[i][j];
            }
        }

        std::cout << "\nMacierz H:\n";
        for(auto row : H){
            for(double val : row){
                std::cout << val << " ";
            }
            std::cout << std::endl;
        }

        std::vector<double> E(n,0);
        std::vector<std::vector<double>> psi(n, std::vector<double>(n,0));
        solveGeneralizedEigen(n, H, S, E, psi);

        for (int i = 0; i<5; i++){
            double E_ref = omega*(i+0.5)*27211.6;
            E[i] *= 27211.6;
            double d_E = E[i] - E_ref;
            E_file << E[i] << " " << d_E << std::endl; 
        }
        E_file << std::endl;
    }

        // ================= Funkcje falowe dla jednego, wybranego d =================
    {
        const double d_nm_psi = 5.8;                    // <-- wybrane d (nm) z obszaru dobrej zbieznosci
        double dd = d_nm_psi/0.05292;                   // a.u.
        double a  = beta/(dd*dd);
        double pp = 2*a;

        for (int i = 0; i<n; i++) Xi_tab[i] = (i+1-(n+1.)/2.)*dd;

        std::vector<std::vector<double>> S(n, std::vector<double>(n, 0));
        std::vector<std::vector<double>> H(n, std::vector<double>(n, 0));
        for (int i = 0; i<n; i++){
            for (int j = 0; j<n; j++){
                double dx = Xi_tab[i]-Xi_tab[j];
                S[i][j] = sqrt(M_PI/pp)*exp(-a*a/pp*dx*dx);
                double T = 1./(2.*m)*S[i][j]*(2*a*a/pp - 4*a*a*a*a*dx*dx/(pp*pp));
                double Pij = (a*Xi_tab[i]+a*Xi_tab[j])/pp;
                double V = 0.5*m*omega*omega*S[i][j]*(Pij*Pij + 1./(2.*pp));
                H[i][j] = T + V;
            }
        }

        std::vector<double> E(n, 0);
        std::vector<std::vector<double>> C(n, std::vector<double>(n, 0));   // C[i][k] = c_i^(k)
        solveGeneralizedEigen(n, H, S, E, C);

        // kontrola: C^T S C powinno byc ~ jednostkowe (normalizacja + ortogonalnosc)
        std::cout << "\nE[meV]: ";
        for (int k = 0; k<5; k++) std::cout << E[k]*27211.6 << " ";
        std::cout << "\nC^T S C (5x5):\n";
        for (int k = 0; k<5; k++){
            for (int l = 0; l<5; l++){
                double sum = 0;
                for (int i = 0; i<n; i++)
                    for (int j = 0; j<n; j++) sum += C[i][k]*S[i][j]*C[j][l];
                std::cout << sum << " ";
            }
            std::cout << std::endl;
        }

        // psi_k(x) na siatce x in [-70, 70] nm  ->  psi_11.dat: x[nm] psi0..psi4 [nm^-1/2]
        std::ofstream psi_file("psi_11.dat");
        for (int ix = 0; ix <= 2800; ix++){
            double x_nm = -70. + 0.05*ix;
            double x = x_nm/0.05292;                    // a.u.
            psi_file << x_nm;
            for (int k = 0; k<5; k++){
                double val = 0;
                for (int i = 0; i<n; i++) val += C[i][k]*exp(-a*(x-Xi_tab[i])*(x-Xi_tab[i]));
                psi_file << " " << val/sqrt(0.05292);   // a.u.^-1/2 -> nm^-1/2
            }
            psi_file << std::endl;
        }
    }

    return 0;
}