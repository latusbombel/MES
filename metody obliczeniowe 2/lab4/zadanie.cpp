#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>


#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.h"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\solveGeneralized.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\scalarVectors.cpp"

#define M_PI 3.14159265358979323846

// Funkcje kształtu Lagrange'a dla elementów kwadratowych
double phi(int i, double xi){
    switch (i){
        case 0: return xi*(xi-1)/2.0;
        case 1: return (1.0 + xi)*(1.0 - xi);
        case 2: return xi*(xi + 1)/2.0;
    }
    return 0.0;
}

// Pochodne funkcji kształtu dN/dxi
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
    const int l_wezlow = 4;
    double wezly[l_wezlow], wagi[l_wezlow];
    int N_tab[3] = {6, 24, 48};

    double L = 80./0.05292;
    double x_down = -L, x_up = L;
    double omega = 10./27211.6;

    wiel_leg(l_wezlow, wagi, wezly);

    std::ofstream e_file("tabela_energii_2.csv");
    // for (int N : N_tab){
    int N = 48;
        std::string N_str = std::to_string(N);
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
        
        for(int e=0; e<N; e++){
            std::vector<std::vector<double>> V(3, std::vector<double>(3,0.)); 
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
                }
            }

            // Wypełnienie Hamiltonianu globalnego
            for(int i=0; i<3; i++){
                int nlg_row = 2*e+i;
                for(int j=0; j<3; j++){
                    int nlg_col = 2*e+j;
                    H_glob[nlg_row][nlg_col] += T[i][j] + V[i][j];
                    S_glob[nlg_row][nlg_col] += S[i][j];
                    if(nlg_row==0 || nlg_row==N_wezlow-1 || nlg_col==0 || nlg_col==N_wezlow-1){
                        H_glob[nlg_row][nlg_col] = 0.;
                        S_glob[nlg_row][nlg_col] = 0.;
                    } 
                }
            }
        }
        
        for(int i=0; i<N_wezlow; i++){
            for(int j=0; j<N_wezlow; j++){
                if(i==0 || i==N_wezlow-1 || j==0 || j==N_wezlow-1){
                    H_glob[i][j] = 0.;
                    S_glob[i][j] = 0.;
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

        // Znajdź indeksy pierwszych 6 fizycznych stanów (E > 0)
        std::vector<int> state_idx;
        for (int i = 0; i < N_wezlow; ++i) {
            if (E[i] * 27211.6 > 0.1) { // Filtrowanie ujemnych dummy-stanów brzegowych
                state_idx.push_back(i);
                if (state_idx.size() == 6) break;
            }
        }

        // Zapis do narysowania w Pythonie - obliczanie ciągłego widma między węzłami
        std::ofstream psi_file("psi_dense2_" + N_str + ".csv");
        std::ofstream dpsi_file("dpsi_dense2_" + N_str + ".csv");
        
        psi_file << "x";
        dpsi_file << "x";
        for (size_t k = 0; k < state_idx.size(); ++k) {
            psi_file << ",psi_" << k;
            dpsi_file << ",dpsi_" << k;
        }
        psi_file << "\n";
        dpsi_file << "\n";

        int pts_per_elem = 20; // Liczba punktów wykresu NA ELEMENT, żeby narysować pełne parabole
        for (int e = 0; e < N; e++) {
            double x_L = x_down + e * h_e;
            double x_R = x_L + h_e;

            // Indeksy węzłów MES dla danego elementu kwadratowego
            int n1 = 2 * e;
            int n2 = 2 * e + 1;
            int n3 = 2 * e + 2;

            for (int p = 0; p <= pts_per_elem; p++) {
                // Zapobieganie powielaniu punktu styku elementów (wyjątek: ostatni węzeł ostatniego elementu)
                if (p == pts_per_elem && e != N - 1) continue;

                double xi = -1.0 + 2.0 * p / pts_per_elem;
                double x = x_wspolrzedna(xi, x_R, x_L);
                double dxi_dx = 2.0 / h_e;

                psi_file << x * 0.05292; // Powrót z a.u. na nm dla osi x wykresu
                dpsi_file << x * 0.05292;

                for (size_t k = 0; k < state_idx.size(); k++) {
                    int idx = state_idx[k];

                    // Wartości współczynników kombinacji z wektora własnego (zakładając kolumny jako wektory)
                    double c1 = psi[n1][idx];
                    double c2 = psi[n2][idx];
                    double c3 = psi[n3][idx];

                    // Obliczenie funkcji i jej pierwszej pochodnej z funkcji kształtu:
                    double psi_val = c1 * phi(0, xi) + c2 * phi(1, xi) + c3 * phi(2, xi);
                    double dpsi_val = (c1 * dphi(0, xi) + c2 * dphi(1, xi) + c3 * dphi(2, xi)) * dxi_dx;
                    
                    // Skalowanie pochodnej do przestrzeni nanometrów (dzielimy przez mnożnik a.u.->nm)
                    dpsi_val = dpsi_val / 0.05292;

                    psi_file << "," << psi_val;
                    dpsi_file << "," << dpsi_val;
                }
                psi_file << "\n";
                dpsi_file << "\n";
            }
        }

        // Zapis wszystkich wyliczonych energii z tego kroku (w meV)
        for(double val : E){
            e_file << val * 27211.6 << ",";
        }
        e_file << "\n";
    // }
    
    return 0;
}