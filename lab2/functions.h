#pragma once
#include <vector>

double dphi(int i, double x, double x_k[], double dx, int N);
double phi(int i, double x, double x_k[], double dx, int N);
std::vector<double> solveThomas(const std::vector<double>& a,
                                const std::vector<double>& b,
                                const std::vector<double>& c,
                                std::vector<double> d);