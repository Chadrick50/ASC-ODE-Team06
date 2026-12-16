// for chapter 21:  track energy of the pendulum over about 1000 periods
// for explicit Euler, implicit Euler, Crank-Nicolson and Stoermer-Verlet
// writes pendulum_energy_<method>.txt with columns t, E(t)/E(0)

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <verlet.hpp>

using namespace ASC_ode;

// pendulum alpha'' = -g/l sin(alpha) as first order system y = (alpha, alpha')
class Pendulum : public NonlinearFunction
{
  double m_gl;
public:
  Pendulum(double g, double l) : m_gl(g/l) { }
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  void evaluate(VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -m_gl * std::sin(x(0));
  }
  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -m_gl * std::cos(x(0));
  }
};

template <typename TStepper>
void run(const std::string &name, double g, double l, double alpha0,
         double tend, int steps, int every)
{
  auto rhs = std::make_shared<Pendulum>(g, l);
  TStepper stepper(rhs);
  Vector<> y = { alpha0, 0.0 };
  double tau = tend / steps;
  auto energy = [&]() { return 0.5*l*l*y(1)*y(1) + g*l*(1 - std::cos(y(0))); };
  double E0 = energy();

  std::ofstream out("pendulum_energy_" + name + ".txt");
  out << std::setprecision(12);
  out << 0.0 << " " << 1.0 << "\n";
  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);
    if ((i + 1) % every == 0)
      out << (i + 1) * tau << " " << energy() / E0 << "\n";
  }
  std::cout << std::setw(16) << name << ": E(T)/E(0) = " << energy() / E0 << std::endl;
}

int main()
{
  double g = 9.81, l = 1.0, alpha0 = 1.0;                    
  double period = 2 * std::numbers::pi * std::sqrt(l / g);   
  double tend = 1000 * period;
  int steps = 200000;                                       
  int every = 20;                                            

  std::cout << "T = " << tend << ", tau = " << tend / steps << std::endl;
  run<ExplicitEuler>  ("explicitEuler",  g, l, alpha0, tend, steps, every);
  run<ImplicitEuler>  ("implicitEuler",  g, l, alpha0, tend, steps, every);
  run<CrankNicolson>  ("crankNicolson",  g, l, alpha0, tend, steps, every);
  run<StoermerVerlet> ("stoermerVerlet", g, l, alpha0, tend, steps, every);
}