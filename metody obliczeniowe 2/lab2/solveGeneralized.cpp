#include <iostream>
#include <Eigen/Dense>

void solveGeneralizedEigen(int n, const std::vector& A, const std::vector& B) {
    // GeneralizedSelfAdjointEigenSolver is optimized for symmetric A and positive-definite B
    
    Eigen::MatrixXd eigen_A(n, n);
    Eigen::MatrixXd eigen_B(n, n);

    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
           eigen_A(i, j) = A[i][j];
           eigen_B(i, j) = B[i][j]
        }
    }

    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> solver(A, B);

    if (solver.info() != Eigen::Success) {
        std::cerr << "Solver failed to compute the eigenvalues." << std::endl;
        return;
    }

    std::cout << "Eigenvalues:\n" << solver.eigenvalues() << "\n\n";
    std::cout << "Eigenvectors (columns):\n" << solver.eigenvectors() << "\n";
}