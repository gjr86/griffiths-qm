#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <iostream>
#include <fstream>
#include <cmath>
#include <matplot/matplot.h>

using Eigen::MatrixXd;
using namespace matplot;

std::ofstream outfile("output.txt");

struct eigenpair{
    Eigen::MatrixXd evector;
    Eigen::VectorXd evalue;
};

MatrixXd buildHamiltonian(int N){
    Eigen::MatrixXd H(N, N);
    for(int i=0; i<N; i++){
        for(int j=0; j<N; j++){
            if(i==j){
                if(j<(N/2)){
                    H(i,j) = 2 + 8.0/((N+1)*(N+1));
                }
                else{
                    H(i,j) = 2;
                }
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
    // prepare a file for output
    if (!outfile.is_open()) {
        std::cerr << "Error opening output file." << std::endl;
        return 1;
    }
    outfile << "---1D Schrodinger Equation Numerical Solution---" << std::endl;

    // get eigenvalues and eigenvectors
    Eigen::MatrixXd evectors = findEigenVectors(100).evector;
    Eigen::VectorXd evalues = findEigenVectors(100).evalue;
    double eigstate = evalues(0);

    outfile << std::endl;
    outfile << "First Eigenstate: " << eigstate << std::endl;
    double V = eigstate*101*101/8;
    outfile << "                  = " << V << "V_0" << std::endl;

    // normalize the wave function
    std::vector<double> x_1, y_1;
    for(int i=0; i<=101; i++){
        x_1.push_back(100.0*i/(double)(101));
    }
    y_1.push_back(0);
    double sum = 0;
    for(int i=0; i<100; i++){
        sum += 100*evectors(i,0)*evectors(i,0)/101.0;
        y_1.push_back(-1*evectors(i,0));
    }
    y_1.push_back(0);
    for (auto& val : y_1) {
        val /= sum;
    }




    // plot
    figure();
    std::vector<double> x01 = linspace(0, 100);
    std::vector<double> y01 = transform(x01, [](auto x) { return sqrt(2.0/100)*sin(pi*x/100.0); });
    std::vector<double> y1 = transform(x01, [](auto x) { return sqrt(2.0/100)*sin(pi*x/100.0) + sqrt(2.0/100)*(8.0/(pi*pi*pi))*((-4.0/9)*sin(2*pi*x/100) + (8.0/(15*15))*sin(4*pi*x/100) + (-12.0/(35*35))*sin(6*pi*x/100)); });

    plot(x01, y01, x_1, y_1, "-o", x01, y1, "g");
    auto l = ::matplot::legend({"Unperturbed Ground State", "Numerical Ground State", "First-Order Correction to the Ground State"});
    title("Wave Functions");
    show();


    outfile.close();
    return 0;
}