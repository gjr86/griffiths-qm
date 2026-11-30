#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <iostream>
#include <fstream>
#include <cmath>
#include <matplot/matplot.h>

using Eigen::MatrixXd;
using namespace matplot;

std::ofstream outfile("output.txt");

MatrixXd buildHamiltonian(int N){
    Eigen::MatrixXd H(N, N);
    for(int i=0; i<N; i++){
        for(int j=0; j<N; j++){
            if(i==j){
                H(i,j) = 2;
            }
            else if(i==j+1||i==j-1){    
                H(i,j) = -1;
            }
            else{
                H(i,j) = 0;
            }
        }
    }
    return H;
}
Eigen::MatrixXd findEigenVectors(int N){
        outfile << std::endl << "N=" << N << std::endl;

        Eigen::MatrixXd H = buildHamiltonian(N);
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigensolver(H);
        if (eigensolver.info() != Eigen::Success) abort();
        Eigen::MatrixXd evector = eigensolver.eigenvectors();
        Eigen::VectorXd evalue = eigensolver.eigenvalues();
        double alpha = (N+1)*(N+1)/2.0; // [hbar^2/ma^2]
        evalue *= alpha;

        outfile << "Eigenvalues [hbar^2/ma^2]: \n " << evalue << std::endl;
        outfile << "Eigenvectors: \n " << evector << std::endl;

        return evector;
}

int main(){
    // prepare a file for output
    if (!outfile.is_open()) {
        std::cerr << "Error opening output file." << std::endl;
        return 1;
    }
    outfile << "---1D Schrodinger Equation Numerical Solution---" << std::endl;

    // get eigenvalues and eigenvectors
    findEigenVectors(1);
    findEigenVectors(2);
    findEigenVectors(3);
    Eigen::MatrixXd ten = findEigenVectors(10);
    Eigen::MatrixXd hun = findEigenVectors(100);

    std::vector<double> x_10, x_100;
    std::vector<double> y1_10, y1_100, y2_10, y2_100, y3_10, y3_100;
    
    // get the eigenvectors
    y1_10.push_back(0);
    y1_100.push_back(0);
    y2_10.push_back(0);
    y2_100.push_back(0);
    y3_10.push_back(0);
    y3_100.push_back(0);
    for(int i=0; i<ten.rows(); i++){
        x_10.push_back(i/(double)(ten.rows()+1));
        y1_10.push_back(-1*ten(i, 0));
        y2_10.push_back(-1*ten(i, 1));
        y3_10.push_back(-1*ten(i, 2));
    }
    for(int i=0; i<hun.rows(); i++){
        x_100.push_back(i/(double)(hun.rows()+1));
        y1_100.push_back(-1*hun(i, 0));
        y2_100.push_back(-1*hun(i, 1));
        y3_100.push_back(-1*hun(i, 2));
    }
    x_10.push_back(10.0/11.0);
    x_100.push_back(100.0/101.0);
    x_10.push_back(1);
    x_100.push_back(1);
    y1_10.push_back(0);
    y1_100.push_back(0);
    y2_10.push_back(0);
    y2_100.push_back(0);
    y3_10.push_back(0);
    y3_100.push_back(0);


    // plot first eigenvector
    figure();
    std::vector<double> x1 = linspace(0, 1);
    std::vector<double> y1 = transform(x1, [](auto x) { return sqrt(2)*sin(pi*x); });

    plot(x1, y1, x_10, y1_10, "-o", x_100, y1_100, "-o");
    auto l = ::matplot::legend({"sin(πx)", "N=10", "N=100"});
    title("1st Eigenvector");
    show();

    // plot second eigenvector
    figure();
    std::vector<double> x2 = linspace(0, 1);
    std::vector<double> y2 = transform(x2, [](auto x) { return sqrt(2)*sin(2*pi*x); });
    plot(x2, y2, x_10, y2_10, "-o", x_100, y2_100, "-o");
    auto m = ::matplot::legend({"sin(2πx)", "N=10", "N=100"});
    title("2nd Eigenvector");
    show();

    // plot third eigenvector
    figure();
    std::vector<double> x3 = linspace(0, 1);
    std::vector<double> y3 = transform(x3, [](auto x) { return sqrt(2)*sin(3*pi*x); });
    plot(x3, y3, x_10, y3_10, "-o", x_100, y3_100, "-o");
    auto n = ::matplot::legend({"sin(3πx)", "N=10", "N=100"});
    title("3rd Eigenvector");
    show();


    outfile.close();
    return 0;
}