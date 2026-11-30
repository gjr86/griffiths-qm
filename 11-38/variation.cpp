#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <iostream>
#include <fstream>
#include <cmath>
#include <complex>
#include <matplot/matplot.h>

#include <sstream>
#include <iomanip>

using Eigen::MatrixXd;
using namespace matplot;

std::ofstream outfile("output.txt");

int N = 100;
double hbar = 1, m = 1, omega = 1;
double xmax = 10, xmin = -10, dx = ((xmax-xmin) / N);
using cdouble = std::complex<double>;
const cdouble I(0,1);

struct eigenpair{
    Eigen::MatrixXd evector;
    Eigen::VectorXd evalue;
};

double potential(double x){ 
    return m * omega * omega * x * x / 2;
}

MatrixXd buildHamiltonian(int N){
    // H = -hbar^2 / 2m (d/dx)^2 + V(x)
    Eigen::MatrixXd H(N, N);
    for(int i=0; i<N; i++){
        for(int j=0; j<N; j++){
            if(i==j){
                H(i,j) = 1/(dx*dx) + potential(xmin + dx * i);
            }
            else if(i==j+1||i==j-1){    
                H(i,j) = -1/(2*dx*dx);
            }
            else{
                H(i,j) = 0;
            }
        }
    }
    //std::cout << H << std::endl;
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

    struct eigenpair ep = findEigenVectors(N);
    Eigen::MatrixXd evectors = ep.evector;
    Eigen::VectorXd evalues = ep.evalue;
    Eigen::VectorXd eigvector1 = evectors.col(0);
    eigvector1.normalize();
    Eigen::VectorXd eigvector2 = evectors.col(1);
    eigvector2.normalize();

    outfile << std::endl;
    outfile << "First Eigenvalue: " << evalues(0) << std::endl;
    outfile << "Second Eigenvalue: " << evalues(1) << std::endl;
    outfile << std::endl << "These are both really close to the expected values of 0.5 and 1.5 respectively." << std::endl;
    

    std::vector<double> x, y1, y2, x2;
    for(int i=0; i<N; i++){
        x.push_back(i);
        x2.push_back(xmin + i*dx);
        y1.push_back(-1 * eigvector1(i) / std::sqrt((long double)dx));
        y2.push_back(-1 * eigvector2(i) / std::sqrt((long double)dx));
    }
      
    figure();
    plot(x, y1, "b", x, y2, "r");
    title("First and Second Eigenstates");
    auto l = ::matplot::legend({"First Eigenstate", "Second Eigenstate"});
    save("graphs/FirstTwoEigenstates.png");
    show();

    double tmin = 0, tmax = (4*pi/omega), dt = (tmax-tmin)/N;
    MatrixXd H = buildHamiltonian(N);
    Eigen::MatrixXcd Uplus = Eigen::MatrixXcd::Identity(N, N) + I * dt * 0.5 * H;
    Eigen::MatrixXcd Uminus = Eigen::MatrixXcd::Identity(N, N) - I * dt * 0.5 * H;

    // Initial state as complex vector
    Eigen::VectorXcd psi_0 = (eigvector1.cast<cdouble>() + eigvector2.cast<cdouble>()) / std::sqrt((long double)2*dx);
    for(int i=0; i<N; i++){
        double t = i * dt;

        Eigen::VectorXcd psi = Uplus.lu().solve((Uminus * psi_0));
        psi_0 = psi;

        std::vector<double> abs_psi, re_psi, im_psi;
        for(int j=0; j<N; j++){
            abs_psi.push_back(std::abs(psi(j)));
            re_psi.push_back(std::real(psi(j)));
            im_psi.push_back(std::imag(psi(j)));
        }

        figure();
        plot(x2, abs_psi, "b", x2, re_psi, "r", x2, im_psi, "g");
        xlim({-3, 3});
        ylim({-1, 1});
        title("Wavefunction at t = " + std::to_string(t));
        auto l = ::matplot::legend({"|Psi|", "Re(Psi)", "Im(Psi)"});
        std::ostringstream ss;
        ss << std::setw(3) << std::setfill('0') << i;
        save("graphs/gifframes/frame" + ss.str() + ".png");
    }

    outfile.close();
    return 0;
}