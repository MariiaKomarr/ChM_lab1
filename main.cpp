#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
using namespace std;

double f(double x){ return x*x*x - 3*x*x - 14*x - 8; }
double df(double x){ return 3*x*x - 6*x - 14; }
double d2f(double x){ return 6*x - 6; }

// phi(x) для простої ітерації
double phi(double x){ return cbrt(3*x*x + 14*x + 8); }

// Апріорна для простої ітерації
int apriori_simple(double a, double b, double eps, double q){
    if(q <= 0.0 || q >= 1.0) return -1;
    double x0 = 0.5*(a+b);
    double x1 = phi(x0);
    int n = (int)ceil( log( eps*(1.0 - q) / fabs(x1 - x0) ) / log(q) );
    return max(n, 1);
}

// Апріорна для Ньютона
int apriori_newton_local(double a, double b, double eps, double xstar=-2.0){
    double C = fabs(d2f(xstar)) / (2.0 * fabs(df(xstar))); // ~0.9 для x*=-2
    double e = 0.5*(b-a); // старт із середини
    int k = 0;
    while(e > eps && k < 100){ e = C*e*e; ++k; }
    return k;
}

// --- Проста ітерація ---
void run_simple_iteration(double a, double b, double x0, double eps, double q){
    cout.setf(std::ios::fixed); cout << setprecision(6);

    int n_apr = apriori_simple(a,b,eps,q);


    cout << "SIMPLE ITERATION on ["<<a<<","<<b<<"]  x0="<<x0<<"  eps="<<eps<<"\n";
    if(n_apr < 0){
        cout << "q is invalid (q must be in (0,1)). Apriori not guaranteed.\n";
    } else {
        cout << "q = " << q << "   apriori n >= " << n_apr << "\n";
    }

    cout << "Table (Simple Iteration)\n";
    cout << "k\t" << setw(14) << "x_k" << "\t" << setw(14) << "phi(x_k)"
         << "\t" << setw(14) << "|phi(x_k)-x_k|" << "\n";

    int k = 0;
    int iters = 0;          // фактична кількість кроків (апостеріорна)
    double xk = x0;

    while(true){
        double phik = phi(xk);              // x_{k+1}
        double diff = fabs(phik - xk);      // |phi(x_k)-x_k|

        cout << k << "\t" << setw(14) << xk
             << "\t" << setw(14) << phik
             << "\t" << setw(14) << diff << "\n";

        ++iters;
        if( diff <= eps ) {
            xk = phik;
            break;
        }

        xk = phik;
        ++k;

        if(k > 1000){ cerr<<"Safety stop.\n"; break; }
    }

    cout << "Result (Simple): x = " << xk << ", f(x) = " << f(xk)
         << ", steps(aposteriori) = " << iters << "\n\n";
}

// --- Ньютон ---
void run_newton(double a, double b, double x0, double eps){
    cout.setf(std::ios::fixed); cout << setprecision(6);
    int n_apr = apriori_newton_local(a,b,eps,-2.0);

    cout << "NEWTON on ["<<a<<","<<b<<"]  x0="<<x0<<"  eps="<<eps
         << "   (apriori ~ "<<n_apr<<" steps)\n";

    cout << "Table (Newton)\n";
    cout << "k\t" << setw(14) << "x_k" << "\t" << setw(14) << "f(x_k)"
         << "\t" << setw(14) << "x_{k+1}" << "\t" << setw(14) << "|x_{k+1}-x_k|" << "\n";

    int k = 0;
    int iters = 0;
    double xk = x0;

    while(true){
        double dfx = df(xk);
        if(fabs(dfx) < 1e-14){ cerr<<"Derivative too small.\n"; break; }

        double xnext = xk - f(xk)/dfx;
        double diff  = fabs(xnext - xk);

        cout << k << "\t" << setw(14) << xk
             << "\t" << setw(14) << f(xk)
             << "\t" << setw(14) << xnext
             << "\t" << setw(14) << diff << "\n";

        ++iters;           
        xk = xnext;
        if(diff <= eps) break;

        ++k;
        if(k > 100){ cerr<<"Safety stop.\n"; break; }
    }

    cout << "Result (Newton): x = " << xk << ", f(x) = " << f(xk)
         << ", steps(aposteriori) = " << iters << "\n\n";
}

int main(){
    const double a = -2.2, b = -1.5;
    const double x0 = 0.5*(a+b);         // -1.85
    const double eps = 1e-4;
    const double q   = 0.491204;

    run_simple_iteration(a, b, x0, eps, q);
    run_newton(a, b, x0, eps);
    return 0;
}
