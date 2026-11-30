#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.h"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\solveGauss.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\scalarVectors.cpp"
#define M_PI 3.14159265358979323846

double phi(int i, double xi){
    switch (i){
        case 0:
            return xi*(xi-1)/2.;
        case 1:
            return (1. + xi)*(1 - xi);
        case 2: 
            return xi*(xi + 1)/2.;
    }
    return 0.0;
}

double u_dokladne(double x) {
    double sqrt60 = sqrt(60.0);
    double A = sqrt(M_PI) / (2.0 * sqrt60);
    auto G = [&](double t) {
        return t * std::erf(sqrt60 * t) + exp(-60.0 * t * t) / (sqrt60 * sqrt(M_PI));
    };
    return A * (G(1.0) - G(std::abs(x)));
}

double x_wspolrzedna(double xi, double x_up, double x_down){
    return (x_down+x_up)/2. + xi*(x_up - x_down)/2.;
}


int main(){
    const int l_wezlow = 5;
    double wezly[l_wezlow], wagi[l_wezlow];
    int N_tab[3] = {5, 10, 20};
    double x_down = -1., x_up = 1.;

    wiel_leg(l_wezlow, wagi, wezly);

    std::ofstream U_wyniki("U.dat");
    std::ofstream plik_energia("tabela_energii.csv");
    plik_energia << "N_e,S_n\n";
    for(int N:N_tab){
    // int N = 5;
        std::cout << "Liczba elementow = " << N << std::endl;
        double h_e = (x_up - x_down)/N;
        std::vector<std::vector<double>> K = 
                    {{7./(3.*h_e), -8./(3.*h_e), 1./(3.*h_e)}, 
                     {-8./(3.*h_e), 16./(3.*h_e), -8./(3.*h_e)}, 
                     {1./(3.*h_e), -8./(3.*h_e), 7./(3.*h_e)}};
        int N_wezlow = 2*N+1;
        std::vector<double> U_glob(N_wezlow, 0.);
        std::vector<double> F_glob(N_wezlow, 0.);
        std::vector<std::vector<double>> K_glob(N_wezlow, std::vector(N_wezlow,0.)); 

        for(int e=0; e<N; e++){
            std::vector<double> F(3,0);
            double x_L = x_down + e * h_e;
            double x_R = x_L + h_e;

            for (int i=0; i<3; i++){
                auto podcalkowa =[&] (double xi){
                    double x = x_wspolrzedna(xi, x_R, x_L);
                        return phi(i, xi)*exp(-60*x*x);
                    };
                F[i] = h_e/2.*kwad_gauss_leg(l_wezlow, -1., 1., podcalkowa, wezly, wagi);
            }

            for(int i=0; i<3; i++){
                int nlg_row = 2*e+i;
                F_glob[nlg_row] += F[i];
                for(int j=0; j<3; j++){
                    int ngl_col = 2*e+j;
                    K_glob[nlg_row][ngl_col] += K[i][j];
                }
            }
        }
        // std::vector<double> U_glob(N_wezlow, 0);
        for(int i=0; i<N_wezlow; i++){
            K_glob[0][i] = 0.;
            K_glob[N_wezlow-1][i] = 0.; 
        }
        K_glob[0][0] = 1.;
        K_glob[N_wezlow-1][N_wezlow-1] = 1.;
        F_glob[0] = 0.;
        F_glob[N_wezlow-1] = 0.;
        
        std::cout << "\nK globalne:\n";
        for(auto row: K_glob){
            for( double val: row){
                std::cout << val << " ";
            }
            std::cout << std::endl;
        }

        std::cout << "\nF globalne:\n";
        for(auto val :F_glob){
            std::cout << val << " ";
        }
        std::cout<<std::endl;

        gaussSolve(K_glob, F_glob, U_glob);
        std::cout << "\nU globalne:\n";
        for(auto val :U_glob){
            std::cout << val << " ";
            U_wyniki << val << " ";
        }
        double S = -0.5 * scalarVectors(U_glob, F_glob);
        // double S = -0.5 * scalarVectors(U_glob, F_glob);
plik_energia << N << "," << std::setprecision(10) << S << "\n";
std::cout << "Energia S_n dla N=" << N << " : " << S << std::endl;
        U_wyniki << S;
        std::cout<<std::endl;
        U_wyniki<<std::endl;

        std::string filename_nodes = "wezly_N" + std::to_string(N) + ".csv";
        std::ofstream file_nodes(filename_nodes);
        file_nodes << "x,U_MES,U_dokladne\n";
        for (int i = 0; i < N_wezlow; i++) {
            
            double x_i = x_down + i * (h_e / 2.0); 
            file_nodes << x_i << "," << U_glob[i] << "," << u_dokladne(x_i) << "\n";
        }
        file_nodes.close();

        
        std::string filename_dense = "geste_N" + std::to_string(N) + ".csv";
        std::ofstream file_dense(filename_dense);
        file_dense << "x,U_MES,U_dokladne,u_bis_MES,minus_rho\n";
        
        int n_probek = 20;
        for (int e = 0; e < N; e++) {
            double x_L = x_down + e * h_e;
            double x_R = x_L + h_e;
            
            for (int p = 0; p <= n_probek; p++) {
                
                double xi = -1.0 + 2.0 * p / n_probek;
                double x_glob = x_wspolrzedna(xi, x_R, x_L);
            
                double u_mes = U_glob[2*e]   * phi(0, xi) + 
                               U_glob[2*e+1] * phi(1, xi) + 
                               U_glob[2*e+2] * phi(2, xi);
                
    
                double d2u_dxi2 = U_glob[2*e]*1.0 + U_glob[2*e+1]*(-2.0) + U_glob[2*e+2]*1.0;
                double u_bis_mes = d2u_dxi2 * (4.0 / (h_e * h_e)); 
                double minus_rho = -exp(-60.0 * x_glob * x_glob);
                
                file_dense << x_glob << "," << u_mes << "," << u_dokladne(x_glob) 
                           << "," << u_bis_mes << "," << minus_rho << "\n";
            }
        }
        file_dense.close();
    }


    return 0;
}