#include <iostream>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <filesystem>
#include <vector>
#include "gauss_leg.h"
#include "functions.h"

void solver(int N){
    // int N = 25;
    int stop_wielo = 4;
    double x_k[N];
    double x_max = 1., x_min = 0.;
    double dx = (x_max - x_min)/(N-1);
    double wezly[stop_wielo] = {0, 0, 0, 0};
    double wagi[stop_wielo] = {0, 0, 0, 0};
    wiel_leg(stop_wielo, wagi, wezly);
    
    double c[N];
    double b[N];
    for(int i =0; i<N; i++){
        x_k[i] = dx*i;
        b[i] = sin(x_k[i]);
    }

    double a[N][N];
    for (int i =0; i<N; i++){
        for (int j = 0; j<N; j++){
            a[i][j] = 0.;
        }
    }
    a[0][0] = 1.;
    // a[0][1] = 0.;
    a[N-1][N-1] = 1.;
    // a[N-1][N-2] = 0.;

    b[0] = 0;
    b[N-1] = 0;
    for (int i =1; i<N-1;i++){
        auto podcalkowa_b =[&] (double x){
            return sin(x)*phi(i, x, x_k, dx, N);
        };
        b[i] = kwad_gauss_leg(stop_wielo, x_k[i-1], x_k[i], podcalkowa_b, wezly, wagi) + kwad_gauss_leg(stop_wielo, x_k[i], x_k[i+1], podcalkowa_b, wezly, wagi);
        for(int j = 1; j<N-1; j++){
            auto podcalkowa_a =[&] (double x){
                return dphi(i, x, x_k, dx, N) * dphi(j,x,x_k, dx, N);
            };
            // a[i][j] = kwad_gauss_leg(5, x_k[j-1], x_k[j+1], podcalkowa_a, wezly, wagi);
            a[i][j] = kwad_gauss_leg(stop_wielo, x_k[j-1], x_k[j], podcalkowa_a, wezly, wagi)
         + kwad_gauss_leg(stop_wielo, x_k[j],   x_k[j+1], podcalkowa_a, wezly, wagi);
        }
    }
    

    std::cout << "Macierz A:\n";
    for (int i = 0; i<N; i++){
        for (int j = 0; j<N; j++){
            std::cout << a[i][j] << " ";
        }
        std::cout << std::endl;
    }
    std::cout << "Wektor B:\n";
    for (int i = 0; i<N; i++){    
        std::cout << b[i] << " ";
    }

    std::vector<double> diag(N), sup(N), sub(N), B(N);

    for (int i = 0; i<N; i++){
        diag[i] = a[i][i];
        if (i>0) sub[i] = a[i][i-1];
        if (i<N-1) sup[i] = a[i][i+1];
        B[i] = b[i];
    }

    std::vector<double> result = solveThomas(sub, diag, sup, B);

    std::cout << "\nWynik:\n";
    for (int i = 0; i<N; i++){    
        std::cout << result[i] << " ";
    }

    std::string nazwa ="wyniki_zad1/wynik_";
    std::string zakonczenie =".txt";
    std::ofstream wynik (nazwa+std::to_string(N)+zakonczenie);
    for (double res : result){
        wynik << std::fixed << std::setprecision(10) << std::setw(10) << res << std::endl;
    }
    wynik.close();
    // return 0;
}

int main(){
    std::filesystem::create_directories("wyniki_zad1");
    int N_tab[3] = {25, 50, 100};

    for(int N : N_tab){
        solver(N);
    }
    return 0;
}