#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>

#include "/mnt/c/Users/latus/OneDrive/Pulpit/studia/biblioteki/mytools/gauss_leg.h"
#include "/mnt/c/Users/latus/OneDrive/Pulpit/studia/biblioteki/mytools/gauss_leg.cpp"
#include "/mnt/c/Users/latus/OneDrive/Pulpit/studia/biblioteki/mytools/solveGeneralized.cpp"

#define M_PI 3.14159265358979323846

struct coord{
    double xi1;
    double xi2;
};

struct knot{
    int id;
    int idx;
    coord loc;
};

struct knot_match{
    int ele;
    int loc_idx;
    int glob_idx;
};

std::vector<knot> readKnotFile(const std::string& filename){
    std::vector<knot> wekt_wezlow;
    wekt_wezlow.reserve(400);
    std::ifstream knots_file(filename);
    if (!knots_file.is_open()) {
        std::cerr << "Nie udalo sie otworzyc pliku 11.dat!\n";
        return wekt_wezlow;
    }

    std::string line;
    while (getline(knots_file, line)){
        std::stringstream ss(line);
        knot knot_curr;
        if(ss >> knot_curr.id >> knot_curr.loc.xi1 >> knot_curr.loc.xi2 >> knot_curr.idx){
            wekt_wezlow.push_back(knot_curr);
        }
        else {
            std::cout << "Uwaga, pomijam linie: " << line << std::endl;
        }
    }
    return wekt_wezlow;
}

std::vector<knot_match> readKnotMatchFile(const std::string& filename){
    std::vector<knot_match> wekt_przypasowan;
    wekt_przypasowan.reserve(800);
    std::ifstream knots_file(filename);
    if (!knots_file.is_open()) {
        std::cerr << "Nie udalo sie otworzyc pliku 11.dat!\n";
        return wekt_przypasowan;
    }

    std::string line;
    while (getline(knots_file, line)){
        std::stringstream ss(line);
        knot_match match_curr;
        if(ss >> match_curr.ele >> match_curr.loc_idx >> match_curr.glob_idx){
            wekt_przypasowan.push_back(match_curr);
        }
        else {
            std::cout << "Uwaga, pomijam linie: " << line << std::endl;
        }
    }
    return wekt_przypasowan;
}

std::vector<double> readPotFile(const std::string& filename){
    std::vector<double> c;
    c.reserve(400);
    std::ifstream c_file(filename);
    if (!c_file.is_open()) {
        std::cerr << "Nie udalo sie otworzyc pliku 11.dat!\n";
        return c;
    }

    std::string line;
    while (getline(c_file, line)){
        std::stringstream ss(line);
        double c_curr;
        if(ss >> c_curr){
            c.push_back(c_curr);
        }
        else {
            std::cout << "Uwaga, pomijam linie: " << line << std::endl;
        }
    }
    return c;
}

double phi(int i, double xi){
    switch (i){
        case 0: return xi*(xi-1)/2.0;
        case 1: return (1.0 + xi)*(1.0 - xi);
        case 2: return xi*(xi + 1)/2.0;
    }
    return 1.0;
}

double h(int i, coord loc){
    switch (i){
        case 0: return phi(0, loc.xi1)*phi(0, loc.xi2);
        case 1: return phi(2, loc.xi1)*phi(0, loc.xi2);
        case 2: return phi(0, loc.xi1)*phi(2, loc.xi2);
        case 3: return phi(2, loc.xi1)*phi(2, loc.xi2);
        case 4: return phi(1, loc.xi1)*phi(0, loc.xi2);
        case 5: return phi(2, loc.xi1)*phi(1, loc.xi2);
        case 6: return phi(0, loc.xi1)*phi(1, loc.xi2);
        case 7: return phi(1, loc.xi1)*phi(2, loc.xi2);
        case 8: return phi(1, loc.xi1)*phi(1, loc.xi2);
    }
    return 1.0;
}

double dphi(int i, double xi){
    switch (i){
        case 0: return xi - 0.5;
        case 1: return -2.0 * xi;
        case 2: return xi + 0.5;
    }
    return 0.0;
}

double dh_dxi1(int i, coord loc){
    switch (i){
        case 0: return dphi(0, loc.xi1) * phi(0, loc.xi2);
        case 1: return dphi(2, loc.xi1) * phi(0, loc.xi2);
        case 2: return dphi(0, loc.xi1) * phi(2, loc.xi2);
        case 3: return dphi(2, loc.xi1) * phi(2, loc.xi2);
        case 4: return dphi(1, loc.xi1) * phi(0, loc.xi2);
        case 5: return dphi(2, loc.xi1) * phi(1, loc.xi2);
        case 6: return dphi(0, loc.xi1) * phi(1, loc.xi2);
        case 7: return dphi(1, loc.xi1) * phi(2, loc.xi2);
        case 8: return dphi(1, loc.xi1) * phi(1, loc.xi2);
    }
    return 0.0;
}

double dh_dxi2(int i, coord loc){
    switch (i){
        case 0: return phi(0, loc.xi1) * dphi(0, loc.xi2);
        case 1: return phi(2, loc.xi1) * dphi(0, loc.xi2);
        case 2: return phi(0, loc.xi1) * dphi(2, loc.xi2);
        case 3: return phi(2, loc.xi1) * dphi(2, loc.xi2);
        case 4: return phi(1, loc.xi1) * dphi(0, loc.xi2);
        case 5: return phi(2, loc.xi1) * dphi(1, loc.xi2);
        case 6: return phi(0, loc.xi1) * dphi(1, loc.xi2);
        case 7: return phi(1, loc.xi1) * dphi(2, loc.xi2);
        case 8: return phi(1, loc.xi1) * dphi(1, loc.xi2);
    }
    return 0.0;
}

double V_y(double y){
    double V_0 = 3.;
    double scale = V_0/50.;
    return V_0 + scale*y;
}

double f(int i, double x){
    switch(i){
        case 0: return (1.-x)/2.;
        case 1: return (1.+x)/2.;
    }
    return 1.;
}

double g(int i, coord loc){
    switch (i){
        case 0: return f(0, loc.xi1)*f(0, loc.xi2);
        case 1: return f(1, loc.xi1)*f(0, loc.xi2);
        case 2: return f(0, loc.xi1)*f(1, loc.xi2);
        case 3: return f(1, loc.xi1)*f(1, loc.xi2);
    }
    return 1.0;
}

int main(){
    const int N_gauss = 4;
    int l_elementow = 80;
    double V_0 = 100., m=0.067;
    double wagi[N_gauss], wezly[N_gauss];
    wiel_leg(N_gauss, wagi, wezly);

    auto wekt_wezlow = readKnotFile("11.dat");
    auto wekt_przypasowan = readKnotMatchFile("19.dat");
    int N_wezlow = wekt_wezlow.size();

    // lokalna macierz przekrywania i kinetyczna 
    double S_loc[9][9] = {0.0};
    double T_loc[9][9] = {0.0};
    for (int i = 0; i < 9; i++) {
        for (int j = 0; j < 9; j++) {
            S_loc[i][j] = kwad_gauss_leg(N_gauss, -1.0, 1.0, [&](double xi1) {
                return kwad_gauss_leg(N_gauss, -1.0, 1.0, [&](double xi2) {
                    coord p = {xi1, xi2};
                    return (12.5 * 12.5)/4.* h(i, p)*h(j, p);
                }, wezly, wagi);
            }, wezly, wagi);
            T_loc[i][j] = 38.1/m*kwad_gauss_leg(N_gauss, -1.0, 1.0, [&](double xi1) {
                return kwad_gauss_leg(N_gauss, -1.0, 1.0, [&](double xi2) {
                    coord p = {xi1, xi2};
                    double d1 = dh_dxi1(i, p) * dh_dxi1(j, p);
                    double d2 = dh_dxi2(i, p) * dh_dxi2(j, p);
                    return d1 + d2;
                }, wezly, wagi);
            }, wezly, wagi);
            // std::cout << S_loc[i][j] << " ";
        }
        // std::cout << std::endl;
    }

    // Wypełnienie lokalnej macierzy energii potencjalnej
    auto phi = readPotFile("c.dat");
    double V_loc[l_elementow][9][9] = {0.0};
    for(int e=0; e<l_elementow; e++){
        // std::cout << "Lokalna macierz e pot dla elementu: " << e << std::endl;
        for (int i = 0; i<9; i++){
            for (int j = 0; j < 9; j++) {
                V_loc[e][i][j] = kwad_gauss_leg(N_gauss, -1.0, 1.0, [&](double xi1) {
                return kwad_gauss_leg(N_gauss, -1.0, 1.0, [&](double xi2) {
                    coord p = {xi1, xi2};
                    double v_val=0.;
                    for(int k=0; k<9; k++){
                        int glob_match_idx = 9*e+k;
                        int glob_knot_idx = wekt_przypasowan.at(glob_match_idx).glob_idx - 1;
                        double c_val = std::real(phi.at(glob_knot_idx));
                        v_val += c_val*h(k,p);
                    }
                    return (12.5*12.5/4)*v_val*h(i, p)*h(j, p);
                    }, wezly, wagi);
                }, wezly, wagi);
                // std::cout << V_loc[e][i][j] << " ";
            }
            // std::cout << std::endl;
        }
    }

    // Wypełnienie macierzy globalnych
    std::vector<std::vector<double>> H_glob(N_wezlow, std::vector<double>(N_wezlow,0.)); 
    std::vector<std::vector<double>> S_glob(N_wezlow, std::vector<double>(N_wezlow,0.)); 
    for(int e = 0; e < l_elementow; e++) {
        for(int i = 0; i < 9; i++) {
            int nlg_row = wekt_przypasowan[9 * e + i].glob_idx - 1; 
            for(int j = 0; j < 9; j++) {
                int nlg_col = wekt_przypasowan[9 * e + j].glob_idx - 1;
                H_glob[nlg_row][nlg_col] += T_loc[i][j] + V_loc[e][i][j];
                S_glob[nlg_row][nlg_col] += S_loc[i][j];
            }
        }
    }
    // warunki brzegowe
    for(int n = 0; n < N_wezlow; n++) {
        if(wekt_wezlow[n].idx != 0) { 
            for(int j = 0; j < N_wezlow; j++) {
                H_glob[n][j] = 0.0;
                H_glob[j][n] = 0.0;
                S_glob[n][j] = 0.0;
                S_glob[j][n] = 0.0;
            }
            H_glob[n][n] = -1410.0;
            S_glob[n][n] = 1.0;
        }
    }

    std::vector<std::vector<double>> psi(N_wezlow, std::vector<double>(N_wezlow,0.)); 
    std::vector<double> E(N_wezlow, 0.);
    solveGeneralizedEigen(N_wezlow, H_glob, S_glob, E, psi);

    // wypisywanie
    // --- SORTOWANIE STANÓW WŁASNYCH ---
    std::vector<std::pair<double, int>> E_sorted;
    for(int i = 0; i < N_wezlow; i++){
        if(E[i] > 0.0) { // Odrzucamy sztuczne stany brzegowe (-1410)
            E_sorted.push_back({E[i], i});
        }
    }
    std::sort(E_sorted.begin(), E_sorted.end());

    std::cout << "\n4 najnizsze energie [meV]:\n";
    for(int s = 0; s < 4 && s < E_sorted.size(); s++){
        std::cout << "E_" << s << " = " << E_sorted[s].first << "\n";
    }

    // --- ZAPIS FUNKCJI FALOWYCH ---
    std::ofstream psi_file("psi.dat");
    psi_file << "x,y,psi0,psi1,psi2,psi3\n"; // Nagłówek dla łatwego czytania w Pythonie

    int pts_per_e = 20;
    for(int e=0; e<l_elementow; e++){
        for(int px=0; px<=pts_per_e; px++){
            for(int py=0; py<=pts_per_e; py++){
                double xi1 = -1. + 2.*px/pts_per_e;
                double xi2 = -1. + 2.*py/pts_per_e;
                coord loc = {xi1, xi2};

                double x_val = 0., y_val = 0.;
                double psi_vals[4] = {0.0}; // Tablica na 4 najniższe stany

                // Superpozycja funkcji kształtu
                for (int i = 0; i < 9; i++){
                    int glob_match_idx = 9*e+i;
                    int glob_knot_idx = wekt_przypasowan.at(glob_match_idx).glob_idx - 1;
                    double h_val = h(i, loc);
                    
                    for(int s = 0; s < 4; s++){
                        if(s < E_sorted.size()){
                            int state_idx = E_sorted[s].second;
                            psi_vals[s] += psi.at(glob_knot_idx).at(state_idx) * h_val;
                        }
                    }
                }
                
                // Mapowanie współrzędnych przestrzennych
                int corner_indices[4] = {0, 1, 2, 3};
                for(int i=0; i<4; i++){
                    int local_id = corner_indices[i];
                    int glob_knot_idx = wekt_przypasowan.at(9*e+local_id).glob_idx - 1;
                    knot curr = wekt_wezlow.at(glob_knot_idx);
                    x_val += curr.loc.xi1*g(i, loc);
                    y_val += curr.loc.xi2*g(i, loc);
                }
                
                // Zapisujemy: x, y, psi0, psi1, psi2, psi3
                psi_file << x_val << "," << y_val << "," 
                         << psi_vals[0] << "," << psi_vals[1] << "," 
                         << psi_vals[2] << "," << psi_vals[3] << "\n";
            }
        }
    }

    return 0;
}