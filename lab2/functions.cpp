#include "functions.h"
#include <vector>

double dphi(int i, double x, double x_k[], double dx, int N){
    double left_bound = (i == 0) ? x_k[0] - dx : x_k[i-1];
    double right_bound = (i == N-1) ? x_k[N-1] + dx : x_k[i+1];

    if (left_bound <= x && x < x_k[i]) return 1./dx; 
    else if (x_k[i] <= x && x <= right_bound) return -1./dx;
    else return 0.;
}

double phi(int i, double x, double x_k[], double dx, int N){
    double left_bound = (i == 0) ? x_k[0] - dx : x_k[i-1];
    double right_bound = (i == N-1) ? x_k[N-1] + dx : x_k[i+1];

    if (left_bound <= x && x < x_k[i]) return (x - left_bound)/dx; 
    else if (x_k[i] <= x && x <= right_bound) return (right_bound - x)/dx;
    else return 0.;
}

std::vector<double> solveThomas(const std::vector<double>& a,
                                const std::vector<double>& b,
                                const std::vector<double>& c,
                                std::vector<double> d) {
    int n = b.size();
    std::vector<double> x(n);
    std::vector<double> c_prime(n);
    
    c_prime[0] = c[0] / b[0];
    d[0] = d[0] / b[0];
    
    for (int i = 1; i < n; i++) {
        double m = 1.0 / (b[i] - a[i] * c_prime[i-1]);
        if (i < n-1) c_prime[i] = c[i] * m;
        d[i] = (d[i] - a[i] * d[i-1]) * m;
    }
    
    x[n-1] = d[n-1];
    for (int i = n-2; i >= 0; i--)
        x[i] = d[i] - c_prime[i] * x[i+1];
    
    return x;
}