#include <iostream>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <filesystem>
#include <vector>
#include "gauss_leg.h"
#include "functions.h"

double** stiffness_matrix(int N){
    int stop_wielo = 4;
    double x_k[N];
    double x_max = 1., x_min = 0.;
    double dx = (x_max - x_min)/(N-1);
    double wezly[stop_wielo] = {0, 0, 0, 0};
    double wagi[stop_wielo] = {0, 0, 0, 0};
    wiel_leg(stop_wielo, wagi, wezly);

    double** K = new double*[N];
    for (int i = 0; i < N; i++){
        K[i] = new double[N];
        x_k[i] = i * dx;
        for (int j = 0; j < N; j++){
            K[i][j] = 0.;
        }
    }

    for (int i = 0; i < N; i++){
        int j_start = (i == 0)   ? 0   : i-1;
        int j_end   = (i == N-1) ? N-1 : i+1;
        for(int j = j_start; j <= j_end; j++){
            auto podcalkowa_K = [&] (double x){
                return dphi(i, x, x_k, dx, N) * dphi(j, x, x_k, dx, N);
            };
            K[i][j] = kwad_gauss_leg(stop_wielo, x_k[i-1], x_k[i], podcalkowa_K, wezly, wagi)
                    + kwad_gauss_leg(stop_wielo, x_k[i], x_k[i+1], podcalkowa_K, wezly, wagi);
        }
    }

    return K;
}

double** mass_matrix(int N){
    int stop_wielo = 4;
    double x_k[N];
    double x_max = 1., x_min = 0.;
    double dx = (x_max - x_min)/(N-1);
    double wezly[stop_wielo] = {0, 0, 0, 0};
    double wagi[stop_wielo] = {0, 0, 0, 0};
    wiel_leg(stop_wielo, wagi, wezly);

    double** M = new double* [N];
    for (int i = 0; i < N; i++){
        M[i] = new double[N];
        x_k[i] = i * dx;
        for (int j = 0; j < N; j++){
            M[i][j] = 0.;
        }
    }

    for (int i = 0; i < N; i++){
        int j_start = (i == 0)   ? 0   : i-1;
        int j_end   = (i == N-1) ? N-1 : i+1;   
        for(int j = j_start; j <= j_end; j++){
            auto podcalkowa_M = [&] (double x){
                return phi(i, x, x_k, dx, N) * phi(j, x, x_k, dx, N);
            };
            // FIX: Integrate over bounds of i
            M[i][j] = kwad_gauss_leg(stop_wielo, x_k[i-1], x_k[i], podcalkowa_M, wezly, wagi)
                    + kwad_gauss_leg(stop_wielo, x_k[i], x_k[i+1], podcalkowa_M, wezly, wagi);
        }
    }
    return M;
}

void solver(const int N, const double* const* M, const double* const* K, double* c){
    double t_max = 1.;
    double dt = t_max / 1000;
    double t = 0;
    double b[N];
    double c_old[N];

    std::string nazwa = "wyniki_zad2/wynik_";
    std::string zakonczenie = ".txt";
    std::ofstream wynik(nazwa + std::to_string(N) + zakonczenie);
    
    double A[N][N];
    for(int i = 0; i < N; i++){
        wynik << c[i] << std::endl;
        b[i] = 0.;
        for(int j = 0; j < N; j++){
            A[i][j] = 0.;
        }
    }
    wynik << std::endl;

    do {
        for(int i = 0; i < N; i++){
            c_old[i] = c[i];
        }

        // Zeruj A na początku każdego kroku
        for(int i = 0; i < N; i++)
            for(int j = 0; j < N; j++)
                A[i][j] = 0.;

        for (int i = 0; i < N; i++){
        b[i] = 0.;
        if (i == 0){
            // tylko prawy przedział [x_0, x_1]
            for (int j = 0; j <= 1; j++){
                A[i][j] = M[i][j] + dt * K[i][j];
                b[i] += M[i][j] * c_old[j];
            }
        }
        else if (i == N-1){
            // tylko lewy przedział [x_{N-2}, x_{N-1}]
            for (int j = N-2; j <= N-1; j++){
                A[i][j] = M[i][j] + dt * K[i][j];
                b[i] += M[i][j] * c_old[j];
            }
        }
        else {
            for (int j = i-1; j <= i+1; j++){
                A[i][j] = M[i][j] + dt * K[i][j];
                b[i] += M[i][j] * c_old[j];
            }
        }
    }

        // Eigen::VectorXd diag(N);
        // Eigen::VectorXd sup(N);
        // Eigen::VectorXd sub(N);
        // Eigen::VectorXd B(N);

        std::vector<double> diag(N), sup(N), sub(N), B(N);

        for (int i = 0; i<N; i++){
            diag[i] = A[i][i];
            if (i>0) sub[i] = A[i][i-1];
            if (i<N-1) sup[i] = A[i][i+1];
            B[i] = b[i];
        }

        std::vector<double> result = solveThomas(sub, diag, sup, B);
        
        for(int i = 0; i < N; i++){
            c[i] = result[i];
            wynik << c[i] << std::endl;
        }
        wynik << std::endl;

        t += dt;
    } while(t <= t_max);
    
    wynik.close();
    std::cout << "Done Solving!\n";
}

int main(){
    int N[3] = {25, 50, 100}; 
    double x_max = 1., x_min = 0.;

    for(int n : N){
        double** M = mass_matrix(n);
        double** K = stiffness_matrix(n);

        std::filesystem::create_directories("wyniki_zad2");
        
        std::cout << "Macierz sztywności:\n";
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                std::cout << K[i][j] << " ";
            }
            std::cout << std::endl;
        }

        std::cout << "\nMacierz mas:\n";
        for (int i = 0; i < n; i++){
            for (int j = 0; j < n; j++){
                std::cout << M[i][j] << " ";
            }
            std::cout << std::endl;
        }


        double* c = new double[n];
        double dx = (x_max - x_min) / (n - 1);
        
        for(int i = 0; i < n; i++){
            double x = dx * i;
            if(x <= 0.5 * x_max) c[i] = 0.;
            else c[i] = 1.;
        }

        solver(n, M, K, c);
        for (int i = 0; i < n; i++){
            delete [] K[i];
            delete [] M[i];
        }
        delete [] K;
        delete [] M;
        delete [] c;
    }

    

    return 0;
}