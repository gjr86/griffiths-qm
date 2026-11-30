#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <iostream>
#include <fstream>
#include <cmath>
#include <complex>
#include <matplot/matplot.h>

using Eigen::MatrixXd;
using Eigen::MatrixXcd;
using cd = std::complex<double>;
using namespace matplot;

std::ofstream outfile("output.txt");

int potential(double x){
    if(x>0.25 && x <0.75)
        return -10;
    else    
        return 0;
}

MatrixXcd buildHamiltonian(int N, double qa){
    using cd = std::complex<double>;
    const cd I(0.0,1.0);

    double h = 1.0 / N;
    double N2 = 1.0/(h*h);      // = N^2
    double Nh = 1.0/(2.0*h);    // = N/2
    double q = qa;

    MatrixXcd H = MatrixXcd::Zero(N,N);

    for(int j=0; j<N; ++j){
        double x = (j+0.5)/double(N);
        double Vj = potential(x);

        // diagonal
        H(j,j) = cd(N2 + 0.5*q*q + Vj,0);

        // periodic neighbors
        int jp = (j+1)%N;
        int jm = (j-1+N)%N;

        cd upper = cd(-0.5*N2,0) - I*(q*Nh);
        cd lower = cd(-0.5*N2,0) + I*(q*Nh);

        H(j,jp) += upper;
        H(j,jm) += lower;
    }

    return H;
}

Eigen::VectorXd findEigenVectors(int N, double qa){
    outfile << std::endl << "N=" << N << ", qa=" << qa << std::endl;
    Eigen::MatrixXcd H = buildHamiltonian(N, qa);

    Eigen::ComplexEigenSolver<Eigen::MatrixXcd> ces;
    ces.compute(H);
    Eigen::MatrixXcd evector = ces.eigenvectors();
    Eigen::VectorXcd evalue = ces.eigenvalues();
    Eigen::VectorXd evalue_real = evalue.real();

    outfile << "Eigenvalues [hbar^2/ma^2]: \n " << evalue_real << std::endl;
    outfile << "Eigenvectors: \n " << evector << std::endl;
    return evalue_real;
}

int main(){
    // prepare a file for output
    if (!outfile.is_open()) {
        std::cerr << "Error opening output file." << std::endl;
        return 1;
    }
    outfile << "Bloch" << std::endl;
    
    // get eigenvectors
    double qas[] = {-M_PI, -M_PI/2, 0, M_PI/2, M_PI};
    for (int i=0; i<5; i++){
        findEigenVectors(100, qas[i]);
    }

    // get eigenvectors
    double E1[100], E2[100], x[100];
    for (int i=0; i<100; i++){
        double qa = M_PI * (2.0 * rand() / (double)RAND_MAX - 1.0);
        Eigen::VectorXd evalue_real = findEigenVectors(100, qa);
        std::vector<double> evals(evalue_real.data(), evalue_real.data() + evalue_real.size());
        std::sort(evals.begin(), evals.end());
        E1[i] = evals[0];
        E2[i] = evals[1];
        x[i] = qa;
    }

    // plot first and second eigenstates
    figure();
    std::vector<double> x_vec(x, x + 100);
    std::vector<double> E1_vec(E1, E1 + 100);
    std::vector<double> E2_vec(E2, E2 + 100);
    plot(x_vec, E1_vec, "o", x_vec, E2_vec, "o");
    auto l = ::matplot::legend({"E_{1}", "E_{2}"});
    title("1st and 2nd Eigenstates");
    show();

    outfile.close();
    return 0;
}