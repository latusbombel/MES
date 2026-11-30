#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <complex>

#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.h"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\solveGauss.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\solveGeneralized.cpp"

#define M_PI 3.14159265358979323846


double phi(int i, double xi){
    switch (i){
        case 0: return xi*(xi-1)/2.0;
        case 1: return (1.0 + xi)*(1.0 - xi);
        case 2: return xi*(xi + 1)/2.0;
    }
    return 0.0;
}

double dphi(int i, double xi){
    switch (i){
        case 0: return xi - 0.5;
        case 1: return -2.0 * xi;
        case 2: return xi + 0.5;
    }
    return 0.0;
}

double x_wspolrzedna(double xi, double x_up, double x_down){
    return (x_down+x_up)/2. + xi*(x_up - x_down)/2.;
}

int main(){
    const int Nt = 700, l_wezlow = 4;
    double L = 80./0.05292;
    double x_down = -L, x_up = L;
    double omega = 10./27211.6;
    std::complex<double> z(0., 1.);
    double wezly[l_wezlow], wagi[l_wezlow];
    int N_tab[3] = {6, 24, 48};
    double dt_tab[3] = {256., };
    double dt;

    wiel_leg(l_wezlow, wagi, wezly); 
    
    // for (int N : N_tab){
        // std::ofstream file("result" + std::to_string(N) + ".dat");
    int N = 48;
        std::ofstream file("result2.dat");
        std::cout << "Liczba elementow = " << N << std::endl;
        
        double h_e = (x_up - x_down)/N;
        std::vector<std::vector<double>> T = 
                        {{7., -8., 1.}, 
                        {-8., 16., -8.}, 
                        {1., -8., 7.}};
        std::vector<std::vector<double>> S = 
                        {{4., 2., -1.}, 
                        {2., 16., 2.}, 
                        {-1., 2., 4.}};
        for(int i=0; i<3; i++){
            for(int j=0; j<3; j++){
                T[i][j] *= 1./(6*0.067*h_e);
                S[i][j] *= h_e/30.;
            }
        }

        int N_wezlow = 2*N+1;
        std::vector<std::vector<double>> S_glob(N_wezlow, std::vector<double>(N_wezlow,0.)); 
        std::vector<std::vector<double>> H_glob(N_wezlow, std::vector<double>(N_wezlow,0.));
        std::vector<std::vector<double>> V_glob(N_wezlow, std::vector<double>(N_wezlow,0.));
        std::vector<std::vector<double>> T_glob(N_wezlow, std::vector<double>(N_wezlow,0.)); 
        std::vector<std::vector<double>> X_glob(N_wezlow, std::vector<double>(N_wezlow,0.));

        for(int e=0; e<N; e++){
            std::vector<std::vector<double>> V(3, std::vector<double>(3,0.)); 
            std::vector<std::vector<double>> X_loc(3, std::vector<double>(3,0.)); 
            double x_L = x_down + e * h_e;
            double x_R = x_L + h_e;

            // Uzupełnienie potencjalnej częśći
            for (int i=0; i<3; i++){
                for(int j=0; j<3; j++){
                    auto podcalkowa =[=] (double xi){
                        double x = x_wspolrzedna(xi, x_R, x_L);
                        return phi(i, xi)*phi(j, xi)*0.5*0.067*x*x*omega*omega;
                    };
                    
                    V[i][j] = h_e/2.*kwad_gauss_leg(l_wezlow, -1., 1., podcalkowa, wezly, wagi);
                    
                    auto podcalkowa_X =[=] (double xi){
                        double x = x_wspolrzedna(xi, x_R, x_L);
                        return phi(i, xi)*phi(j, xi)*x;
                    };
                    X_loc[i][j] = h_e/2.*kwad_gauss_leg(l_wezlow, -1., 1., podcalkowa_X, wezly, wagi);
                }
            }

            for(int i=0; i<3; i++){
                int nlg_row = 2*e+i;
                for(int j=0; j<3; j++){
                    int nlg_col = 2*e+j;
                    H_glob[nlg_row][nlg_col] += T[i][j] + V[i][j];
                    S_glob[nlg_row][nlg_col] += S[i][j];
                    T_glob[nlg_row][nlg_col] += T[i][j];
                    V_glob[nlg_row][nlg_col] += V[i][j];
                    X_glob[nlg_row][nlg_col] += X_loc[i][j];

                    if(nlg_row==0 || nlg_row==N_wezlow-1 || nlg_col==0 || nlg_col==N_wezlow-1){
                        H_glob[nlg_row][nlg_col] = 0.;
                        S_glob[nlg_row][nlg_col] = 0.;
                        T_glob[nlg_row][nlg_col] = 0.;
                        V_glob[nlg_row][nlg_col] = 0.;
                        X_glob[nlg_row][nlg_col] = 0.;
                    } 
                }
            }
        }
        H_glob[0][0] = -10;
        H_glob[N_wezlow-1][N_wezlow-1] = -10.;
        S_glob[0][0] = 1.;
        S_glob[N_wezlow-1][N_wezlow-1] = 1.;

        std::vector<double> E(N_wezlow, 0); 
        std::vector<std::vector<double>> psi(N_wezlow, std::vector<double>(N_wezlow,0.)); 
        solveGeneralizedEigen(N_wezlow, H_glob, S_glob, E, psi);

        solveGeneralizedEigen(N_wezlow, H_glob, S_glob, E, psi);

        // Sortowanie wartości własnych wraz z zachowaniem ich pierwotnych indeksów
        std::vector<std::pair<double, int>> sorted_E;
        for (int i = 0; i < N_wezlow; ++i) {
            sorted_E.push_back({E[i], i});
        }
        std::sort(sorted_E.begin(), sorted_E.end());

        // Znajdź indeksy pierwszych 2 fizycznych stanów (odrzucamy -10 z brzegów)
        std::vector<int> state_idx;
        for (int i = 0; i < N_wezlow; ++i) {
            if (sorted_E[i].first * 27211.6 > 0.1) {
                state_idx.push_back(sorted_E[i].second);
                if (state_idx.size() == 3) break;
            }
        }

        int idx0 = state_idx[0];
        int idx1 = state_idx[1];
        int idx2 = state_idx[2];

        double E0 = sorted_E[idx0].first;
        double E1 = sorted_E[idx1].first;
        double T_okres = 2.0 * M_PI / (E1 - E0); // h_bar = 1 w j.a.
        
        dt = T_okres;
        int Nt_local = 20;

        // Obliczenie kwadratu normy względem macierzy przekrywania dla KOLUMN (psi[i][idx])
        double norm0 = 0.0, norm1 = 0.0, norm2 = 0.0;
        for (int i = 0; i < N_wezlow; ++i) {
            for (int j = 0; j < N_wezlow; ++j) {
                norm0 += psi[i][idx0] * S_glob[i][j] * psi[j][idx0];
                norm1 += psi[i][idx1] * S_glob[i][j] * psi[j][idx1];
                norm2 += psi[i][idx2] * S_glob[i][j] * psi[j][idx2];
            }
        }

        // Prawidłowa superpozycja unormowanych stanów kolumnowych
        std::vector<std::vector<std::complex<double>>> c(Nt_local, std::vector<std::complex<double>>(N_wezlow,0.));
        std::vector<std::complex<double>> T_t(Nt_local, 0.);
        std::vector<std::complex<double>> V_t(Nt_local, 0.);
        std::vector<std::complex<double>> X_t(Nt_local, 0.);
        for (int i = 0; i < N_wezlow; i++){
            c[0][i] = 1.0 / sqrt(2.0) * (psi[i][idx0] / sqrt(norm0) + psi[i][idx1] / sqrt(norm1));
            // c[0][i] = psi[i][idx1] / sqrt(norm1);
            // c[0][i] = 1.0 / sqrt(2.0) * (psi[i][idx0] / sqrt(norm0) + psi[i][idx2] / sqrt(norm2));
        }

        std::cout << "\n Norma dla kolejnych krokow czasowych:\n";
        std::complex<double> Norm(0.,0.);
        for(int i = 0; i < N_wezlow; i++){
            for(int j = 0; j < N_wezlow; j++){
                Norm += std::conj(c[0][i]) * S_glob[i][j] * c[0][j];
            }
        }
        
        // Następnie policz obserwable dzieląc na końcu
        for(int i = 0; i < N_wezlow; i++){
            for(int j = 0; j < N_wezlow; j++){
                X_t[0] += std::conj(c[0][i]) * X_glob[i][j] * c[0][j];
                T_t[0] += std::conj(c[0][i]) * T_glob[i][j] * c[0][j];
                V_t[0] += std::conj(c[0][i]) * V_glob[i][j] * c[0][j];
            }
        }
        X_t[0] /= Norm;
        T_t[0] /= Norm;
        V_t[0] /= Norm;
        file << real(Norm) << " " << imag(Norm) << " " << real(X_t[0]) << " " << imag(X_t[0]) << " " << real(T_t[0]) << " " << imag(T_t[0]) << " " << real(V_t[0]) << " " << imag(V_t[0]) << std::endl;

        // równanie (S+idt/2h_bar*H)*c(t+dt) = (S-idt/2h_bar)c(t)
        std::vector<std::vector<std::complex<double>>> A(N_wezlow, std::vector<std::complex<double>>(N_wezlow,0.)); 
        for(int it=1; it<Nt_local; it++){
        std::vector<std::complex<double>> b(N_wezlow, 0);
            for (int i=0; i<N_wezlow;i++){
                for (int j=0; j<N_wezlow;j++){
                    A[i][j]=S_glob[i][j] + 0.5*z*dt*H_glob[i][j];
                    b[i] += (S_glob[i][j] - 0.5*z*dt*H_glob[i][j])*c[it-1][j];
                }
            }
            gaussSolve(A, b, c[it]);
            
            // norma i potencjal i kinetyczna
            Norm = 0.;
            for(int i = 0; i < N_wezlow; i++){
                for(int j = 0; j < N_wezlow; j++){
                    Norm += std::conj(c[it][i]) * S_glob[i][j] * c[it][j];
                }
            }

            // Następnie policz obserwable
            for(int i = 0; i < N_wezlow; i++){
                for(int j = 0; j < N_wezlow; j++){
                    X_t[it] += std::conj(c[it][i]) * X_glob[i][j] * c[it][j];
                    T_t[it] += std::conj(c[it][i]) * T_glob[i][j] * c[it][j];
                    V_t[it] += std::conj(c[it][i]) * V_glob[i][j] * c[it][j];
                }
            }
            X_t[it] /= Norm;
            T_t[it] /= Norm;
            V_t[it] /= Norm;
            file << real(Norm) << " " << imag(Norm) << " " << real(X_t[it]) << " " << imag(X_t[it]) << " " << real(T_t[it]) << " " << imag(T_t[it]) << " " << real(V_t[it]) << " " << imag(V_t[it]) << std::endl;
        }
    // }
    return 0;
}