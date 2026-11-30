#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <iostream>
#include <fstream>
#include <cmath>
#include <matplot/matplot.h>

using Eigen::MatrixXd;
using namespace matplot;

std::ofstream outfile("output.txt");

double hbar = 1, a = 1, m = 1;
double g = hbar * hbar / (m * a * a);

double potential(double x){ 
    if (x < 0 || x > 1){
        return inf;
    }
    return 100 * g * x;
}

double phi(int n, double x){
    if (x < 0 || x > 1){
        return 0;
    }
    return sqrt(2) * sin(n * x * pi / a);
}

double Hmatrixelement(int m, int n){
    double sum = 0;
    for(double i=0; i<1000; i++){ // i = x/a
        sum += (1/1000.0) * phi(m, (i/1000.0)) * potential(i/1000.0) * phi(n, (i/1000.0));
    }
    return sum;
}

struct eigenpair{
    Eigen::MatrixXd evector;
    Eigen::VectorXd evalue;
};

MatrixXd buildHamiltonian(int N){
    Eigen::MatrixXd H(N, N);
    for(int i=0; i<N; i++){
        for(int j=0; j<N; j++){
            if (i==j)
                H(i,j) = Hmatrixelement(i+1,j+1) + (i+1)*(i+1)*pi*pi/2;
            else
                H(i,j) = Hmatrixelement(i+1,j+1);
        }
    }
    std::cout << H << std::endl;
    return H;
}
eigenpair findEigenVectors(int N){
        outfile << std::endl << "N=" << N << std::endl;

        Eigen::MatrixXd H = buildHamiltonian(N);
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigensolver(H);
        if (eigensolver.info() != Eigen::Success) abort();
        Eigen::MatrixXd evector = eigensolver.eigenvectors();
        Eigen::VectorXd evalue = eigensolver.eigenvalues();

        outfile << "Eigenvalues [hbar^2/ma^2]: \n " << evalue << std::endl;
        outfile << "Eigenvectors: \n " << evector << std::endl;

        eigenpair output = {evector, evalue};

        return output;
}

int main(){
    if (!outfile.is_open()) {
        std::cerr << "Error opening output file." << std::endl;
        return 1;
    }
    outfile << "---1D Schrodinger Equation Numerical Solution---" << std::endl;

    struct eigenpair ep = findEigenVectors(10);
    Eigen::MatrixXd evectors = ep.evector;
    Eigen::VectorXd evalues = ep.evalue;
    double eigvalue = evalues(0);
    Eigen::VectorXd eigvector = evectors.col(0);
    eigvector.normalize();
    double* ev = eigvector.data();

    outfile << std::endl;
    outfile << "First Eigenvalue " << eigvalue << std::endl;

    std::vector<double> x = linspace(0, 1);
    std::vector<double> psi = transform(x, [ev](auto x) { 
        double sum = 0;
            for(int i=0; i<10; i++){
                sum += ev[i] * phi(i+1, x);
            }
        return sum;
    });
    
    figure();
    plot(x, psi, "-o");
    title("Trial Wave Function");
    show();

    outfile.close();
    return 0;
}