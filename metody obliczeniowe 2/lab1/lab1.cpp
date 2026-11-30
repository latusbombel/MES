#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.h"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\gauss_leg.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\solveGauss.cpp"
#include "C:\Users\latus\OneDrive\Pulpit\studia\biblioteki\mytools\scalarVectors.cpp"

// Example function to integrate
double phi_i(int i, double x) {
    return pow(x, i+2)-pow(x, i);
}

int main() {
    const int l_wezlow = 25;
    int n_tab[8] = {0, 2, 4, 6, 8, 10, 12, 14};
    double wezly[l_wezlow];
    double wagi[l_wezlow];
    double S_tab[8];
    double u0[8];
    wiel_leg(l_wezlow, wagi, wezly);

    for (int n : n_tab){
        //  Uzupełnienie A
        std::vector<std::vector<double>> A(n, std::vector<double>(n, 0));
        for(int i= 0; i<n; i++){
            for(int j=0; j<n; j++){
                if((i+j)%2==0) A[i][j] = 8.0*(2.0*i*j+i+j-1)/((i+j-1.0)*(i+j+1.0)*(i+j+3.0));
            }
        }
        // Wypisanie A
        std::cout<< "Macierz A:\n";
        for (const auto& row : A){
            for(double val : row){
                std::cout<<val<<" ";
            }
            std::cout<<std::endl;
        }

        // Uzupełnienie b
        std::vector<double> b(n);
        for (int i=0; i<n; i++){
            auto podcalkowa_b =[&] (double x){
                return phi_i(i, x)*exp(-60*x*x);
            };
            b[i] = kwad_gauss_leg(l_wezlow, -1.0, 1.0, podcalkowa_b, wezly, wagi);
        }
        // Wypisanie b
        std::cout<< "Wektor b:\n";
        for (double val : b){
            std::cout << val << std::endl;
        }
        
        // Obliczenie A*c = b
        std::vector<double> c(n);
        gaussSolve(A, b, c);
        // wypisanie c
        std::cout<< "Wektor c:\n";
        for (double val : c){
            std::cout << val << std::endl;
        }

        // Obliczenie S = -1/2*c*b
        double S = -0.5*scalarVectors(b, c);
        std::cout << "S= " << S << std::endl;
        S_tab[n/2] = S;

        // Zdefiniowanie u_n(x) = sum_i=0^n[c_i*phi_i(x)]
        auto u =[&] (double x){
            double result = 0;
            for (int i=0; i<n; i++){
                result += c[i]*phi_i(i, x);
            }
            return result;
        };

        //  zapis u_n
        double x_min = -1.;
        double x_max = 1.;
        int rozdzielczosc = 1001;
        double dx = (x_max-x_min)/(rozdzielczosc-1.);
        std::string nazwa = "u_";
        std::string koniec = ".dat";
        std::ofstream u_n(nazwa+std::to_string(n)+koniec);
        for (int i=0; i<rozdzielczosc; i++){
            double x = x_min + i*dx;
            u_n << i << ' ' << x << ' ' << u(x) << std::endl;
        }
        u0[n/2] = u(0);
    }
    std::ofstream S_file("s.dat");
    for (double val : S_tab){
        S_file << val << std::endl;
    }
    std::ofstream u0_file("u0.dat");
    for (double val : u0){
        u0_file << val << std::endl;
    }
    
    return 0;
}