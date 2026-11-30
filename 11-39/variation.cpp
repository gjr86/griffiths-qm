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

const int N = 100;
const double m = 1, omega = 1, A = 1;
const double xmax = 10, xmin = -10, dx = ((xmax-xmin) / N);
using cdouble = std::complex<double>;
const cdouble I(0,1);

double OMEGA;

struct eigenpair{
    Eigen::MatrixXd evector;
    Eigen::VectorXd evalue;
};

double potential(double x){ 
    return m * omega * omega * x * x / 2;
}

double f(double t){
    return (A * sin(OMEGA*t));
}

MatrixXd buildHamiltonian(int N, double t){
    // H = -hbar^2 / 2m (d/dx)^2 + V(x) - m(w^2)xf(t)
    Eigen::MatrixXd H(N, N);
    for(int i=0; i<N; i++){
        for(int j=0; j<N; j++){
            double x = (xmin + dx * i);
            if(i==j){
                H(i,j) = 1/(dx*dx) + potential(x) - m*omega*omega*x*f(t);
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

        Eigen::MatrixXd H = buildHamiltonian(N, 0);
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

    std::vector<double> x;
    for(int i=0; i<N; i++){
        x.push_back(xmin + i*dx);
    }
    const double O[3] = {omega/5.0, 5.0*omega, 6.0*omega/5.0};
    const char abc[] = "abc";
    for(int k=0;k<3;k++){
        // Initial state as complex vector
        OMEGA = O[k];
        Eigen::VectorXcd psi_0 = eigvector1.cast<cdouble>();
        double tmin = 0, tmax = (2*pi/OMEGA), dt = (tmax-tmin)/1000;
        for(int i=0; i<1000; i++){
            double t = i * dt;

            MatrixXd H = buildHamiltonian(N, t);
            Eigen::MatrixXcd Uplus = Eigen::MatrixXcd::Identity(N, N) + I * dt * 0.5 * H;
            Eigen::MatrixXcd Uminus = Eigen::MatrixXcd::Identity(N, N) - I * dt * 0.5 * H;

            Eigen::VectorXcd psi = Uplus.lu().solve((Uminus * psi_0));
            psi_0 = psi;

            std::vector<double> abs_psi, re_psi, im_psi;
            for(int j=0; j<100; j++){
                abs_psi.push_back(std::abs(psi(j)));
                re_psi.push_back(std::real(psi(j)));
                im_psi.push_back(std::imag(psi(j)));
            }

            std::vector<double> exact = transform(x, [t](auto x) {                
                return 0; // fix this
            });
            if (i%10==0){
                auto f = figure(true);
                hold(true);
                plot(x, abs_psi, "b", x, re_psi, "r", x, im_psi, "g", x, exact, "k");
                xlim({-3, 3});
                ylim({-1, 1});
                title("Wavefunction at t = " + std::to_string(t));
                auto l = ::matplot::legend({"|Psi|", "Re(Psi)", "Im(Psi)", "Exact Solution"});
                std::ostringstream ss;
                ss << std::setw(4) << std::setfill('0') << i;
                f->save("graphs/gifframes/frame" + ss.str() + "_"+abc[k]+".png");
                hold(false);
            }
        }
    }

    outfile.close();
    return 0;
}